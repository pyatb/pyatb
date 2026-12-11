#include "optical_cuda.h"
#include "transition_deltas.cuh"

#include <cublas_v2.h>
#include <cuda_runtime.h>
#include <cusolverDn.h>
#include <nvtx3/nvToolsExt.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>

namespace pyatb::cuda_optics {
namespace {

using Z = cuDoubleComplex;
using Count = detail::PairCount;
using Size = std::size_t;

constexpr double two_pi = 6.283185307179586476925286766559;
constexpr int threads = 128;
constexpr int warp = 32;
constexpr int frequencies_per_block = 4;
constexpr int direct_frequency_tile = 32;
// Reduce launch count for the verified long-grid preweighted response.
// The allocator can still shrink this workspace without changing sums.
constexpr int preweighted_frequency_tile = 256;
constexpr int direct_pair_shards = 128;
constexpr int preweighted_pair_shards = 64;
constexpr int components = 9;
constexpr int dynamic_width = 2 * components;
// Automatic routing covers the measured long-grid case; explicit overrides
// are available for other shapes. This is not an inferred crossover.
constexpr int tested_long_grid_frequencies = 3001;

bool enabled(const char* key)
{
    const char* value = std::getenv(key);
    return value != nullptr && std::strcmp(value, "1") == 0;
}

int requested_k_lanes()
{
    const char* value = std::getenv("PYATB_CUDA_K_LANES");
    if (value == nullptr || std::strcmp(value, "1") == 0) return 1;
    if (std::strcmp(value, "2") == 0) return 2;
    throw std::invalid_argument("PYATB_CUDA_K_LANES must be 1 or 2");
}

void validate_lane_request(int lanes, Response response, int frequencies)
{
    if (lanes == 2 && (response != Response::dynamic || frequencies < tested_long_grid_frequencies))
        throw std::invalid_argument("PYATB_CUDA_K_LANES=2 requires a long dynamic grid (at least 3001 frequencies)");
}

void validate_lane_modes(int lanes, bool profile, bool debug)
{
    if (profile && debug)
        throw std::invalid_argument("PYATB_CUDA_PROFILE=1 and PYATB_CUDA_DEBUG=1 are mutually exclusive");
    if (lanes == 2 && debug)
        throw std::invalid_argument("PYATB_CUDA_K_LANES=2 does not support debug; use one lane");
}

enum class ResponseImpl { automatic, direct, preweighted };

ResponseImpl requested_response_impl()
{
    const char* value = std::getenv("PYATB_CUDA_RESPONSE_IMPL");
    if (value == nullptr || *value == '\0' || std::strcmp(value, "auto") == 0)
        return ResponseImpl::automatic;
    if (std::strcmp(value, "direct") == 0) return ResponseImpl::direct;
    if (std::strcmp(value, "preweighted") == 0) return ResponseImpl::preweighted;
    throw std::invalid_argument("PYATB_CUDA_RESPONSE_IMPL must be auto, direct or preweighted");
}

void check(cudaError_t result, const char* operation);
void launch_check(const char* operation);

std::string device_uuid(int device)
{
    cudaDeviceProp props{};
    check(cudaGetDeviceProperties(&props, device), "query CUDA device UUID");
    std::string result = "GPU-";
    const char* hex = "0123456789abcdef";
    for (int i = 0; i < 16; ++i) {
        if (i == 4 || i == 6 || i == 8 || i == 10) result += '-';
        const auto byte = static_cast<unsigned char>(props.uuid.bytes[i]);
        result += hex[byte >> 4];
        result += hex[byte & 15];
    }
    return result;
}

void check(cudaError_t result, const char* operation)
{
    if (result != cudaSuccess)
        throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(result));
}

void check(cublasStatus_t result, const char* operation)
{
    if (result != CUBLAS_STATUS_SUCCESS)
        throw std::runtime_error(std::string(operation) + ": cuBLAS status " + std::to_string(result));
}

void check(cusolverStatus_t result, const char* operation)
{
    if (result != CUSOLVER_STATUS_SUCCESS)
        throw std::runtime_error(std::string(operation) + ": cuSOLVER status " + std::to_string(result));
}

Size product(Size a, Size b)
{
    if (b != 0 && a > std::numeric_limits<Size>::max() / b)
        throw std::overflow_error("CUDA optical buffer size overflow");
    return a * b;
}

int blocks(Size count, int block_size = threads)
{
    return static_cast<int>(std::min<Size>(1 + (count - 1) / block_size, 65535));
}

struct DeviceGuard {
    int previous;
    explicit DeviceGuard(int target)
    {
        check(cudaGetDevice(&previous), "get current CUDA device");
        if (previous != target) check(cudaSetDevice(target), "bind CUDA device");
    }
    ~DeviceGuard() { (void)cudaSetDevice(previous); }
};

struct Stream {
    cudaStream_t value = nullptr;
    Stream() { check(cudaStreamCreateWithFlags(&value, cudaStreamNonBlocking), "create CUDA stream"); }
    ~Stream() { (void)cudaStreamDestroy(value); }
};

struct Solver {
    cusolverDnHandle_t value = nullptr;
    Solver() { check(cusolverDnCreate(&value), "create cuSOLVER handle"); }
    ~Solver() { (void)cusolverDnDestroy(value); }
};

struct Blas {
    cublasHandle_t value = nullptr;
    Blas() { check(cublasCreate(&value), "create cuBLAS handle"); }
    ~Blas() { (void)cublasDestroy(value); }
};

struct Event {
    cudaEvent_t value = nullptr;
    explicit Event(unsigned flags = cudaEventDefault)
    { check(cudaEventCreateWithFlags(&value, flags), "create CUDA optical event"); }
    ~Event() { (void)cudaEventDestroy(value); }
};

// A CPU annotation on the same launch thread; Nsight Systems correlates its
// CUDA API calls to device kernel activity. Disabled means no NVTX API call.
struct Mark {
    bool active;
    Mark(bool on, const char* name) : active(on)
    {
        if (active) (void)nvtxRangePushA(name);
    }
    ~Mark() { if (active) (void)nvtxRangePop(); }
};

struct StageTimer {
    Event start, stop;

    template <class Work>
    void run(cudaStream_t stream, const char* name, double& seconds, Work execute)
    {
        const Mark mark(true, name);
        check(cudaEventRecord(start.value, stream), "record CUDA stage start");
        execute();
        check(cudaEventRecord(stop.value, stream), "record CUDA stage stop");
        // Profile only: this changes launch timing intentionally; never use
        // these runs for a formal uninstrumented end-to-end comparison.
        check(cudaEventSynchronize(stop.value), "complete CUDA profile stage");
        float ms = 0;
        check(cudaEventElapsedTime(&ms, start.value, stop.value), "read CUDA profile stage");
        seconds += static_cast<double>(ms) / 1000.;
    }
};

template <class T>
struct Buffer {
    T* data = nullptr;
    Size count = 0;
    Buffer() = default;
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    ~Buffer() { if (data != nullptr) (void)cudaFree(data); }

    bool resize(Size n, const char* name, bool allow_allocation_oom = false)
    {
        if (n == count) return true;
        if (data != nullptr) {
            check(cudaFree(data), "free old CUDA buffer");
            data = nullptr;
            count = 0;
        }
        if (n != 0) {
            const Size nbytes = product(sizeof(T), n);
            void* next = nullptr;
            const auto result = cudaMalloc(&next, nbytes);
            if (result != cudaSuccess) {
                if (allow_allocation_oom && result == cudaErrorMemoryAllocation) {
                    // A handled runtime allocation error must not survive
                    // into the next launch_check on this host thread.
                    (void)cudaGetLastError();
                    return false;
                }
                throw std::runtime_error(std::string("allocate ") + name + " (" +
                                         std::to_string(nbytes) + " bytes): " +
                                         cudaGetErrorString(result));
            }
            data = static_cast<T*>(next);
            count = n;
        }
        return true;
    }

    Size bytes() const { return count * sizeof(T); }
};

template <class T>
void upload(Buffer<T>& dst, const std::vector<T>& src, cudaStream_t stream,
            Diagnostics& diag, const char* name)
{
    dst.resize(src.size(), name);
    try {
        check(cudaMemcpyAsync(dst.data, src.data(), dst.bytes(), cudaMemcpyHostToDevice, stream), name);
        diag.h2d_bytes += dst.bytes();
        ++diag.h2d_copies;
        // The caller can reuse/release its pageable staging vector after return.
        check(cudaStreamSynchronize(stream), name);
    } catch (...) {
        (void)cudaStreamSynchronize(stream);
        throw;
    }
}

bool finite_point(const KPoint& r)
{
    return std::all_of(r.begin(), r.end(), [](double x) { return std::isfinite(x); });
}

struct PositionFields {
    double volume = 0;
    Buffer<double> r_cart;
    std::array<Buffer<Z>, 3> r;
    Size bytes() const { return r_cart.bytes() + r[0].bytes() + r[1].bytes() + r[2].bytes(); }
};

// Coordinates are xyz per R. H/S and the optional r fields use R-major
// packed-upper data. Both lanes read this one immutable model.
struct DeviceModel {
    int n = 0;
    int n_r = 0;
    Size n_upper = 0;
    Buffer<double> r_direct;
    std::vector<KPoint> layout; // host identity for same-layout position updates
    std::array<Buffer<Z>, 2> x;
    std::unique_ptr<const PositionFields> position;
    Size bytes() const
    {
        return r_direct.bytes() + x[0].bytes() + x[1].bytes() + (position ? position->bytes() : 0);
    }
};

enum class FullSolve { values, pairs };

cusolverEigMode_t eigen_job(FullSolve mode)
{
    return mode == FullSolve::values ? CUSOLVER_EIG_MODE_NOVECTOR : CUSOLVER_EIG_MODE_VECTOR;
}

// Column-major H/S upper triangles, overwritten by either solve. VECTOR
// additionally publishes C in the same H allocation. No per-k ownership.
struct ElectronicWork {
    FullSolve mode;
    int n, n_r;
    Buffer<Z> phase, h, s, workspace;
    Buffer<double> energies;
    Buffer<int> status;

    ElectronicWork(const DeviceModel& model, FullSolve solve, cusolverDnHandle_t solver)
        : mode(solve), n(model.n), n_r(model.n_r)
    {
        const Size square = product(n, n);
        phase.resize(n_r, "R phases");
        h.resize(square, "H / eigenvectors");
        s.resize(square, "overlap");
        energies.resize(n, "eigenvalues");
        status.resize(mode == FullSolve::values ? 1 : 2, "Zhegvd status");
        int lwork = 0;
        check(cusolverDnZhegvd_bufferSize(solver, CUSOLVER_EIG_TYPE_1, eigen_job(mode),
              CUBLAS_FILL_MODE_UPPER, n, h.data, n, s.data, n, energies.data, &lwork), "query Zhegvd workspace");
        if (lwork < 0) throw std::runtime_error("Zhegvd returned a negative workspace size");
        // A null CUDA pointer might still be rejected for a trivial problem
        // even if the library reports zero required scratch.
        workspace.resize(static_cast<Size>(std::max(1, lwork)), "Zhegvd workspace");
    }

    Size bytes() const
    {
        return phase.bytes() + h.bytes() + s.bytes() + workspace.bytes() + energies.bytes() + status.bytes();
    }
};

// Three optical operators reuse one scratch per Cartesian axis.
struct OpticalOperators {
    Buffer<Z> dh, ds, r;
    explicit OpticalOperators(int n)
    {
        const Size square = product(n, n);
        dh.resize(square, "Hamiltonian derivative");
        ds.resize(square, "overlap derivative");
        r.resize(square, "position");
    }
    Size bytes() const
    {
        return dh.bytes() + ds.bytes() + r.bytes();
    }
};

__device__ Z scale(Z a, double b) { return make_cuDoubleComplex(a.x * b, a.y * b); }
__device__ Z times_i(Z a) { return make_cuDoubleComplex(-a.y, a.x); }

__global__ void phases(const double* r, int n_r, double kx, double ky, double kz, Z* out)
{
    for (Size i = blockIdx.x * blockDim.x + threadIdx.x;
         i < static_cast<Size>(n_r); i += gridDim.x * blockDim.x) {
        double s, c;
        sincos(two_pi * (kx * r[3 * i] + ky * r[3 * i + 1] + kz * r[3 * i + 2]), &s, &c);
        out[i] = make_cuDoubleComplex(c, s);
    }
}

__device__ Size packed_index(Size row, Size col, Size n)
{
    return row * (2 * n - row + 1) / 2 + col - row;
}

__global__ void assemble_hs(int n, int n_r, Size n_upper, const Z* phase,
                            const Z* h_r, const Z* s_r, Z* h, Z* s)
{
    for (Size index = blockIdx.x * blockDim.x + threadIdx.x;
         index < static_cast<Size>(n) * n; index += gridDim.x * blockDim.x) {
        const Size row = index % n, col = index / n;
        if (row > col) continue;
        const Size packed = packed_index(row, col, n);
        Z hh = {}, ss = {};
        for (int r = 0; r < n_r; ++r) {
            hh = cuCadd(hh, cuCmul(phase[r], h_r[r * n_upper + packed]));
            ss = cuCadd(ss, cuCmul(phase[r], s_r[r * n_upper + packed]));
        }
        // Zhegvd(UPLO=U) reads only this triangle. H/S are Hermitian.
        h[index] = hh;
        s[index] = ss;
    }
}

__global__ void assemble_ops(int n, int n_r, Size n_upper, int axis, const Z* phase,
                             const double* r_cart, const Z* h_r, const Z* s_r, const Z* r_r,
                             Z* dh, Z* ds, Z* pos)
{
    for (Size index = blockIdx.x * blockDim.x + threadIdx.x;
         index < static_cast<Size>(n) * n; index += gridDim.x * blockDim.x) {
        const Size row = index % n, col = index / n;
        if (row > col) continue;
        const Size packed = packed_index(row, col, n);
        Z hh = {}, ss = {}, rr = {};
        for (int r = 0; r < n_r; ++r) {
            const Z p = phase[r], dp = scale(times_i(p), r_cart[3 * static_cast<Size>(r) + axis]);
            const Size x = r * n_upper + packed;
            hh = cuCadd(hh, cuCmul(dp, h_r[x]));
            ss = cuCadd(ss, cuCmul(dp, s_r[x]));
            rr = cuCadd(rr, cuCmul(p, r_r[x]));
        }
        const Size lower = col + row * n;
        dh[index] = hh;
        ds[index] = ss;
        if (row != col) {
            dh[lower] = cuConj(hh);
            ds[lower] = cuConj(ss);
            pos[index] = rr;
        }
        // Including the diagonal: this is not a plain Hermitian completion.
        pos[lower] = cuConj(cuCadd(rr, times_i(ss)));
    }
}

__global__ void check_optical_energies(const double* energies, int n, int nocc, int* status)
{
    status[1] = 0;
    if (status[0] != 0) return; // Zhegvd reported an error.
    for (int i = 0; i < n; ++i)
        if (!isfinite(energies[i])) {
            status[1] = 1;
            return;
        }
    if (!(energies[nocc] > energies[nocc - 1])) status[1] = 2;
}

void assemble_hs_for_k(const DeviceModel& m, ElectronicWork& w, const KPoint& k, cudaStream_t stream)
{
    phases<<<blocks(m.n_r), threads, 0, stream>>>(m.r_direct.data, m.n_r, k[0], k[1], k[2], w.phase.data);
    launch_check("launch k phases");
    assemble_hs<<<blocks(product(m.n, m.n)), threads, 0, stream>>>(m.n, m.n_r, m.n_upper,
        w.phase.data, m.x[0].data, m.x[1].data, w.h.data, w.s.data);
    launch_check("assemble H(k)/S(k)");
}

void solve_full_generalized(cusolverDnHandle_t solver, ElectronicWork& w)
{
    const int n = w.n;
    check(cusolverDnZhegvd(solver, CUSOLVER_EIG_TYPE_1, eigen_job(w.mode),
        CUBLAS_FILL_MODE_UPPER, n, w.h.data, n, w.s.data, n, w.energies.data, w.workspace.data,
        static_cast<int>(w.workspace.count), w.status.data), "solve Zhegvd");
}

void check_solver_info(int info, int n)
{
    if (info > n)
        throw std::runtime_error("S(k) is not positive definite (Zhegvd info=" + std::to_string(info) + ")");
    if (info != 0)
        throw std::runtime_error("Zhegvd failed (info=" + std::to_string(info) + ")");
}

__global__ void velocities(Size pair_count, int nocc, const double* energies,
                           const Z* dh, const Z* ds, const Z* position, Z* v)
{
    for (Size i = blockIdx.x * blockDim.x + threadIdx.x;
         i < pair_count; i += gridDim.x * blockDim.x) {
        const double ev = energies[i % nocc], ec = energies[nocc + i / nocc];
        v[i] = cuCadd(cuCsub(dh[i], scale(ds[i], ev)), scale(times_i(position[i]), ev - ec));
    }
}

__device__ Z warp_sum(Z a)
{
    for (int offset = warp / 2; offset != 0; offset /= 2) {
        a.x += __shfl_down_sync(0xffffffff, a.x, offset);
        a.y += __shfl_down_sync(0xffffffff, a.y, offset);
    }
    return a;
}

// One warp handles one frequency in one pair shard, reusing both frequency
// denominators for all nine tensor elements and both spectra. At most
// direct_pair_shards * direct_frequency_tile * 18 complex partials are materialized.
__global__ void dynamic_partials(Size pairs, const double* delta, const Z* velocities,
                                 int frequency_offset, int nfrequencies, double start,
                                 double step, double eta, Z* partial)
{
    const int frequency = blockIdx.y * frequencies_per_block + threadIdx.y;
    if (frequency >= nfrequencies) return; // uniform for this warp
    const double omega = start + (frequency_offset + frequency) * step;
    Z sigma[components] = {}, chi[components] = {};
    for (Size p = blockIdx.x * warp + threadIdx.x; p < pairs; p += gridDim.x * warp) {
        const double d = delta[p];
        if (d == 0.0) continue;
        const double ap = d + omega, am = -d + omega;
        const double fp = (1.0 / d) / (ap * ap + eta * eta);
        const double fm = (1.0 / d) / (am * am + eta * eta);
        const Z sp = make_cuDoubleComplex(-fp * eta, -fp * ap);
        const Z sm = make_cuDoubleComplex(-fm * eta, -fm * am);
        // Matches the two terms in native LorentianFunction_ik:
        // chi = (i*fac1 - fac2) vv/d - (i*fac3 - fac4) conj(vv)/d.
        const Z cp = make_cuDoubleComplex(-fp * ap / d, fp * eta / d);
        const Z cm = make_cuDoubleComplex(fm * am / d, -fm * eta / d);
        const Z v[3] = {velocities[p], velocities[p + pairs], velocities[p + 2 * pairs]};
        #pragma unroll
        for (int i = 0; i < 3; ++i) {
            #pragma unroll
            for (int j = 0; j < 3; ++j) {
                const int c = 3 * i + j;
                const Z vv = cuCmul(v[i], cuConj(v[j]));
                sigma[c] = cuCadd(sigma[c], cuCadd(cuCmul(sp, vv), cuCmul(sm, cuConj(vv))));
                chi[c] = cuCadd(chi[c], cuCadd(cuCmul(cp, vv), cuCmul(cm, cuConj(vv))));
            }
        }
    }
    for (int c = 0; c < components; ++c) {
        const Z s = warp_sum(sigma[c]), e = warp_sum(chi[c]);
        if (threadIdx.x == 0) {
            const Size out = (static_cast<Size>(frequency) * dynamic_width + c) * gridDim.x + blockIdx.x;
            partial[out] = s;
            partial[out + components * gridDim.x] = e;
        }
    }
}

// For each included pair, vv_ji=conj(vv_ij). Six real upper-triangle weights
// and three imaginary strict-upper weights suffice for all frequencies.
// Each column contains one component for all pairs (coalesced reads).
__global__ void pair_weights(Size pairs, const double* delta, const Z* velocities, double* weights)
{
    for (Size p = blockIdx.x * blockDim.x + threadIdx.x; p < pairs; p += gridDim.x * blockDim.x) {
        if (delta[p] == 0.) continue;
        const Z x = velocities[p], y = velocities[p + pairs], z = velocities[p + 2 * pairs];
        const Z xy = cuCmul(x, cuConj(y)), xz = cuCmul(x, cuConj(z)), yz = cuCmul(y, cuConj(z));
        weights[p]             = x.x * x.x + x.y * x.y;
        weights[p + pairs]     = xy.x;
        weights[p + 2 * pairs] = xz.x;
        weights[p + 3 * pairs] = y.x * y.x + y.y * y.y;
        weights[p + 4 * pairs] = yz.x;
        weights[p + 5 * pairs] = z.x * z.x + z.y * z.y;
        weights[p + 6 * pairs] = xy.y;
        weights[p + 7 * pairs] = xz.y;
        weights[p + 8 * pairs] = yz.y;
    }
}

__device__ Z multiply_add(Z coefficient, double weight, Z accumulator)
{
    return make_cuDoubleComplex(fma(coefficient.x, weight, accumulator.x),
                                fma(coefficient.y, weight, accumulator.y));
}

// Reuse denominators separately in each of the two direct spectra:
// a*w + b*conj(w) = (a+b)*Re(w) + i*(a-b)*Im(w).
// The first six reduced channels are symmetric, the last three antisymmetric.
// Expand the compact final dot products on the host after the sole final copy.
__global__ void preweighted_partials(Size pairs, const double* delta, const double* weights,
                                     int frequency_offset, int nfrequencies, double start,
                                     double step, double eta, Z* partial)
{
    const int frequency = blockIdx.y * frequencies_per_block + threadIdx.y;
    if (frequency >= nfrequencies) return;
    const double omega = start + (frequency_offset + frequency) * step;
    const double eta2 = eta * eta;
    Z sigma[components] = {}, chi[components] = {};
    for (Size p = blockIdx.x * warp + threadIdx.x; p < pairs; p += gridDim.x * warp) {
        const double d = delta[p];
        if (d == 0.0) continue;
        const double inv_d = 1.0 / d;
        const double ap = d + omega, am = -d + omega;
        const double fp = inv_d / (ap * ap + eta2);
        const double fm = inv_d / (am * am + eta2);
        const double rp = fp * eta, ip = fp * ap, rm = fm * eta, im = fm * am;
        const double re_sum = rp + rm, re_diff = rp - rm;
        const double im_sum = ip + im, im_diff = ip - im;
        const Z sig_real = make_cuDoubleComplex(-re_sum, -im_sum);
        const Z sig_imag = make_cuDoubleComplex(im_diff, -re_diff);
        const Z chi_real = make_cuDoubleComplex(-im_diff * inv_d, re_diff * inv_d);
        const Z chi_imag = make_cuDoubleComplex(-re_sum * inv_d, -im_sum * inv_d);
        #pragma unroll
        for (int i = 0; i < 6; ++i) {
            const double w = weights[i * pairs + p];
            sigma[i] = multiply_add(sig_real, w, sigma[i]);
            chi[i] = multiply_add(chi_real, w, chi[i]);
        }
        #pragma unroll
        for (int i = 6; i < 9; ++i) {
            const double w = weights[i * pairs + p];
            sigma[i] = multiply_add(sig_imag, w, sigma[i]);
            chi[i] = multiply_add(chi_imag, w, chi[i]);
        }
    }
    for (int c = 0; c < components; ++c) {
        const Z s = warp_sum(sigma[c]), e = warp_sum(chi[c]);
        if (threadIdx.x == 0) {
            const Size out = (static_cast<Size>(frequency) * dynamic_width + c) * gridDim.x + blockIdx.x;
            partial[out] = s;
            partial[out + components * gridDim.x] = e;
        }
    }
}

__global__ void static_partials(Size pairs, const double* delta, const Z* velocities, Z* partial)
{
    double chi[components] = {};
    for (Size p = blockIdx.x * warp + threadIdx.x; p < pairs; p += gridDim.x * warp) {
        const double d = delta[p];
        const double factor = (-2.0 / d) / d / d;
        const Z v[3] = {velocities[p], velocities[p + pairs], velocities[p + 2 * pairs]};
        #pragma unroll
        for (int i = 0; i < 3; ++i)
            #pragma unroll
            for (int j = 0; j < 3; ++j)
                chi[3 * i + j] += factor * (v[i].x * v[j].x + v[i].y * v[j].y);
    }
    for (int c = 0; c < components; ++c) {
        const Z result = warp_sum(make_cuDoubleComplex(chi[c], 0));
        if (threadIdx.x == 0) partial[c * gridDim.x + blockIdx.x] = result;
    }
}

__global__ void reduce_shards(int output_count, int shards, const Z* partial, double weight, Z* result)
{
    const int index = blockIdx.x * blockDim.x + threadIdx.x;
    if (index >= output_count) return;
    Z sum = {};
    for (int j = 0; j < shards; ++j) sum = cuCadd(sum, partial[index * shards + j]);
    result[index] = cuCadd(result[index], scale(sum, weight));
}

void launch_check(const char* operation) { check(cudaGetLastError(), operation); }

// The source spectrum/counter have completed via a stream event; no host
// staging or model-specific state participates in this final merge.
__global__ void merge_response(Size count, Z* dst, const Z* src, Count* pairs, const Count* other_pairs)
{
    for (Size i = blockIdx.x * blockDim.x + threadIdx.x;
         i < count; i += gridDim.x * blockDim.x) {
        dst[i] = cuCadd(dst[i], src[i]);
        if (i == 0) *pairs += *other_pairs;
    }
}

struct Lane {
    Stream stream;
    Solver solver;
    std::unique_ptr<Blas> blas;
    std::unique_ptr<ElectronicWork> work;
    std::unique_ptr<OpticalOperators> operators;
    Buffer<Z> projection_tmp, projected, velocity, partial, accumulator;
    Buffer<double> delta, weights;
    Buffer<Count> admitted;
    Request req{};
    Diagnostics diag;
    std::unique_ptr<StageTimer> timer;
    KPoint last_k{};
    bool last_k_valid = false;
    Size pairs = 0;
    int frequency_tile = 0;
    int shards = 0;
    double cutoff = 0.0;
    bool preweighted = false;

    Lane()
    {
        check(cusolverDnSetStream(solver.value, stream.value), "set cuSOLVER stream");
    }

    void configure_optical(bool profile, bool debug)
    {
        if (!blas) {
            auto handle = std::make_unique<Blas>();
            check(cublasSetStream(handle->value, stream.value), "set cuBLAS stream");
            check(cublasSetMathMode(handle->value, CUBLAS_DEFAULT_MATH), "set cuBLAS FP64 math mode");
            blas = std::move(handle);
        }
        if (!profile) timer.reset();
        else if (!timer) timer = std::make_unique<StageTimer>();
        if (diag.debug_enabled != debug) last_k_valid = false;
        diag.debug_enabled = debug;
    }

    bool optical_ready(bool profile, bool debug) const noexcept
    {
        return blas && static_cast<bool>(timer) == profile && diag.debug_enabled == debug;
    }

    void release_optical()
    {
        last_k_valid = false;
        operators.reset();
        timer.reset();
        blas.reset();
        projection_tmp.resize(0, "release optical projection workspace");
        projected.resize(0, "release optical projected operators");
        velocity.resize(0, "release optical velocities");
        partial.resize(0, "release optical partials");
        accumulator.resize(0, "release optical accumulator");
        delta.resize(0, "release optical transition energies");
        weights.resize(0, "release optical weights");
        admitted.resize(0, "release optical pair counter");
    }

    Size optical_bytes() const
    {
        return (operators ? operators->bytes() : 0) +
               projection_tmp.bytes() + projected.bytes() + velocity.bytes() + partial.bytes() +
               accumulator.bytes() + delta.bytes() + weights.bytes() + admitted.bytes();
    }

    Size owned_bytes() const { return (work ? work->bytes() : 0) + optical_bytes(); }

    template <class Work>
    void stage(const char* name, double& seconds, Work execute)
    {
        if (timer) timer->run(stream.value, name, seconds, execute);
        else execute();
    }

    void download(void* dest, const void* src, Size bytes, const char* name)
    {
        check(cudaMemcpyAsync(dest, src, bytes, cudaMemcpyDeviceToHost, stream.value), name);
        diag.d2h_bytes += bytes;
        ++diag.d2h_copies;
    }

    void project(int n, const Z* x, Z* out)
    {
        const int o = req.occupied, u = n - o;
        const Z alpha = make_cuDoubleComplex(1, 0), beta = make_cuDoubleComplex(0, 0);
        const Z* c = work->h.data;
        // Cocc^H X (o x n), followed by that rectangular product times Cunocc.
        check(cublasZgemm(blas->value, CUBLAS_OP_C, CUBLAS_OP_N, o, n, n,
                          &alpha, c, n, x, n, &beta, projection_tmp.data, o), "cuBLAS Cocc^H X");
        check(cublasZgemm(blas->value, CUBLAS_OP_N, CUBLAS_OP_N, o, u, n,
                          &alpha, projection_tmp.data, o, c + static_cast<Size>(o) * n, n,
                          &beta, out, o), "cuBLAS (Cocc^H X) Cunocc");
    }
};

} // namespace

struct Session::Impl {
    const int device;
    ResponseImpl response_impl = ResponseImpl::automatic;
    std::unique_ptr<DeviceModel> model;
    Lane primary;
    std::unique_ptr<Lane> secondary;
    std::unique_ptr<Event> second_done;
    Diagnostics diag;
    Size position_uploads = 0;
    // Optical configuration is request intent, not current residency. The
    // NOVECTOR task may release these resources without changing the intent.
    int optical_lanes = 1;
    bool optical_profile = false, optical_debug = false;
    bool active = false;

    explicit Impl(int device_) : device(device_)
    {
        diag.visible_device = device;
        diag.gpu_uuid = device_uuid(device);
    }

    Size owned_bytes() const
    {
        return (model ? model->bytes() : 0) + primary.owned_bytes() +
               (secondary ? secondary->owned_bytes() : 0);
    }

    void update_peak(Size extra = 0)
    {
        diag.peak_owned_bytes = std::max(diag.peak_owned_bytes, owned_bytes() + extra);
    }

    void drain() noexcept
    {
        (void)cudaStreamSynchronize(primary.stream.value);
        if (secondary) (void)cudaStreamSynchronize(secondary->stream.value);
    }

    void invalidate() noexcept
    {
        active = false;
        primary.last_k_valid = false;
        drain();
    }

    void begin_lane(Lane& ctx, const Request& request, ResponseImpl selection, double cutoff);
    void prepare_work(Lane& lane, FullSolve mode);
    void prepare_optical_lanes();
    bool optical_lanes_ready() const noexcept
    {
        if (!primary.optical_ready(optical_profile, optical_debug)) return false;
        if (optical_lanes == 1) return !secondary && !second_done;
        return secondary && second_done && secondary->optical_ready(optical_profile, false);
    }
};

Session::Session(int visible_device, Purpose purpose)
{
    const int lanes = purpose == Purpose::optical ? requested_k_lanes() : 1;
    if (purpose == Purpose::optical)
        validate_lane_modes(lanes, enabled("PYATB_CUDA_PROFILE"), enabled("PYATB_CUDA_DEBUG"));
    int count;
    check(cudaGetDeviceCount(&count), "enumerate visible CUDA devices");
    if (visible_device < 0 || visible_device >= count)
        throw std::invalid_argument("CUDA device is not visible");
    const DeviceGuard guard(visible_device);
    // Destroy partial construction while this thread is bound to the device.
    try {
        impl_ = std::make_unique<Impl>(visible_device);
        if (purpose == Purpose::optical) configure_optical(lanes);
    } catch (...) {
        impl_.reset();
        throw;
    }
}

int Session::validate_k_lane_request(Response response, int frequencies)
{
    const int lanes = requested_k_lanes();
    validate_lane_modes(lanes, enabled("PYATB_CUDA_PROFILE"), enabled("PYATB_CUDA_DEBUG"));
    validate_lane_request(lanes, response, frequencies);
    return lanes;
}

void Session::configure_optical(int lanes)
{
    auto& ctx = *impl_;
    if (ctx.active) throw std::logic_error("optical response already active");
    const bool profile = enabled("PYATB_CUDA_PROFILE"), debug = enabled("PYATB_CUDA_DEBUG");
    if (lanes != 1 && lanes != 2) throw std::invalid_argument("optical lane count must be 1 or 2");
    validate_lane_modes(lanes, profile, debug);
    const auto selection = requested_response_impl();
    const DeviceGuard guard(ctx.device);
    ctx.optical_lanes = lanes;
    ctx.optical_profile = profile;
    ctx.optical_debug = debug;
    ctx.response_impl = selection;
    ctx.prepare_optical_lanes();
}

void Session::Impl::prepare_optical_lanes()
{
    primary.configure_optical(optical_profile, optical_debug);
    if (optical_lanes == 2 && !secondary) {
        auto second = std::make_unique<Lane>();
        second->configure_optical(optical_profile, false);
        auto event = std::make_unique<Event>(cudaEventDisableTiming);
        secondary = std::move(second);
        second_done = std::move(event);
    } else if (optical_lanes == 1 && secondary) {
        // Previous operations are complete before reconfiguration.
        diag.d2h_bytes += secondary->diag.d2h_bytes;
        diag.d2h_copies += secondary->diag.d2h_copies;
        secondary.reset();
        second_done.reset();
    } else if (secondary) {
        secondary->configure_optical(optical_profile, false);
    }
    if (!optical_lanes_ready())
        throw std::logic_error("CUDA optical resources do not match the requested lane/profile configuration");
    diag.profile_enabled = optical_profile;
    diag.debug_enabled = optical_debug;
    diag.k_lanes = optical_lanes;
}

Session::~Session()
{
    if (!impl_) return;
    int previous = -1;
    (void)cudaGetDevice(&previous);
    (void)cudaSetDevice(impl_->device);
    impl_->drain();
    impl_.reset();
    if (previous >= 0) (void)cudaSetDevice(previous);
}

void Session::prepare(const DenseModel& m) { prepare_fields(m, true, true); }
void Session::prepare_hs(const DenseModel& m) { prepare_fields(m, true, false); }
void Session::prepare_position(const DenseModel& m) { prepare_fields(m, false, true); }

void Session::prepare_fields(const DenseModel& m, bool replace_hs, bool positions)
{
    auto& ctx = *impl_;
    if (ctx.active) throw std::logic_error("cannot change model during active optical response");
    if (m.bands < 1 || m.r_direct.empty() ||
        m.r_direct.size() > static_cast<Size>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("invalid CUDA model dimensions");
    if (!replace_hs && (!ctx.model || ctx.model->n != m.bands || ctx.model->layout != m.r_direct))
        throw std::invalid_argument("position fields must match the prepared H/S model R layout");
    if (positions && (m.r_cartesian.size() != m.r_direct.size() ||
        !std::isfinite(m.volume_angstrom3) || m.volume_angstrom3 <= 0.0))
        throw std::invalid_argument("invalid CUDA optical model dimensions or volume");
    if (!std::all_of(m.r_direct.begin(), m.r_direct.end(), finite_point) ||
        (positions && !std::all_of(m.r_cartesian.begin(), m.r_cartesian.end(), finite_point)))
        throw std::invalid_argument("model R coordinates must be finite");
    const Size n = m.bands, nr = m.r_direct.size();
    const Size n_upper = product(n, n + 1) / 2, count = product(nr, n_upper);
    const Size first = replace_hs ? 0 : 2, last = positions ? m.packed.size() : 2;
    for (Size f = first; f < last; ++f) {
        const auto& field = m.packed[f];
        if (field.size() != count)
            throw std::invalid_argument("CUDA model field length != nR * nUpper");
        for (const auto& z : field)
            if (!std::isfinite(z.real()) || !std::isfinite(z.imag()))
                throw std::invalid_argument("CUDA model field contains non-finite values");
    }
    const DeviceGuard guard(ctx.device);
    std::unique_ptr<DeviceModel> next;
    std::unique_ptr<PositionFields> position;
    if (replace_hs) {
        next = std::make_unique<DeviceModel>();
        next->n = m.bands;
        next->n_r = static_cast<int>(nr);
        next->n_upper = n_upper;
        next->layout = m.r_direct;
    }
    if (positions) {
        position = std::make_unique<PositionFields>();
        position->volume = m.volume_angstrom3;
    }
    const auto stream = ctx.primary.stream.value;
    const auto upload_coords = [&](Buffer<double>& dest, const std::vector<KPoint>& coords) {
        std::vector<double> r;
        r.reserve(product(nr, 3));
        for (const auto& xyz : coords) r.insert(r.end(), xyz.begin(), xyz.end());
        upload(dest, r, stream, ctx.diag, "upload model R coordinates");
    };
    if (replace_hs) upload_coords(next->r_direct, m.r_direct);
    if (positions) upload_coords(position->r_cart, m.r_cartesian);
    // Explicit conversion; no assumption about the two complex host ABIs.
    std::vector<Z> packed(count);
    for (Size f = first; f < last; ++f) {
        for (Size i = 0; i < count; ++i)
            packed[i] = make_cuDoubleComplex(m.packed[f][i].real(), m.packed[f][i].imag());
        upload(f < 2 ? next->x[f] : position->r[f - 2], packed, stream, ctx.diag, "upload packed model field");
    }
    ctx.update_peak((next ? next->bytes() : 0) + (position ? position->bytes() : 0));
    if (replace_hs) {
        ctx.model = std::move(next);
        ++ctx.diag.model_uploads;
    }
    if (position) {
        ctx.model->position = std::move(position);
        ++ctx.position_uploads;
    }
    ctx.primary.last_k_valid = false;
}

void Session::Impl::prepare_work(Lane& lane, FullSolve mode)
{
    if (!lane.work || lane.work->mode != mode || lane.work->n != model->n || lane.work->n_r != model->n_r) {
        // Shape/mode scratch never stores a persistent model or result. Free
        // before reallocating so workspace changes need not fit two arenas.
        lane.last_k_valid = false;
        lane.work.reset();
        lane.work = std::make_unique<ElectronicWork>(*model, mode, lane.solver.value);
        update_peak();
    }
    if (mode == FullSolve::pairs && (!lane.operators || lane.operators->r.count != product(model->n, model->n))) {
        lane.operators.reset();
        lane.operators = std::make_unique<OpticalOperators>(model->n);
        update_peak();
    }
}

ResidentModel Session::resident_model() const
{
    const auto& ctx = *impl_;
    return {static_cast<bool>(ctx.model), ctx.model && ctx.model->position, ctx.position_uploads,
            ctx.primary.optical_bytes() + (ctx.secondary ? ctx.secondary->optical_bytes() : 0)};
}

EigenvalueDiagnostics Session::eigenvalues(const std::vector<KPoint>& points, double* output)
{
    auto& ctx = *impl_;
    if (ctx.active) throw std::logic_error("cannot solve eigenvalues during active optical response");
    if (!ctx.model) throw std::logic_error("prepare CUDA H/S model before solving eigenvalues");
    if (points.empty()) return {};
    if (!output) throw std::invalid_argument("missing CUDA eigenvalue result buffer");
    const Size n = ctx.model->n;
    const Size result_bytes = product(sizeof(double), product(n, points.size()));
    const Size status_bytes = product(sizeof(int), points.size());
    const DeviceGuard guard(ctx.device);
    if (ctx.secondary) {
        ctx.diag.d2h_bytes += ctx.secondary->diag.d2h_bytes;
        ctx.diag.d2h_copies += ctx.secondary->diag.d2h_copies;
        ctx.secondary.reset();
        ctx.second_done.reset();
    }
    auto& lane = ctx.primary;
    lane.release_optical();
    ctx.diag.k_lanes = 1;
    ctx.diag.profile_enabled = ctx.diag.debug_enabled = false;
    lane.diag.debug_enabled = false;
    ctx.prepare_work(lane, FullSolve::values);
    auto& work = *lane.work;
    const auto stream = lane.stream.value;
    int info = 0; // Must outlive the exception-path stream drain below.
    Size row = 0;
    try {
        for (; row < points.size(); ++row) {
            if (!finite_point(points[row])) throw std::invalid_argument("k coordinates must be finite");
            assemble_hs_for_k(*ctx.model, work, points[row], stream);
            solve_full_generalized(lane.solver.value, work);
            lane.download(&info, work.status.data, sizeof(info), "download Zhegvd info");
            double* result = output + row * n;
            lane.download(result, work.energies.data, work.energies.bytes(), "download eigenvalues");
            check(cudaStreamSynchronize(stream), "complete CUDA eigenvalue row");
            check_solver_info(info, work.n);
            if (!std::all_of(result, result + n, [](double value) { return std::isfinite(value); }))
                throw std::runtime_error("non-finite eigenvalues from Zhegvd");
        }
    } catch (const std::exception& e) {
        ctx.invalidate();
        throw std::runtime_error("CUDA eigenvalues batch row " + std::to_string(row) + ": " + e.what());
    } catch (...) {
        ctx.invalidate();
        throw;
    }
    return {true, points.size(), result_bytes, status_bytes};
}

void Session::begin(const Request& request)
{
    auto& ctx = *impl_;
    if (ctx.active) throw std::logic_error("optical response already active");
    if (!ctx.model || !ctx.model->position) throw std::logic_error("prepare CUDA optical H/S and position model before begin");
    const DeviceGuard guard(ctx.device);
    const int n = ctx.model->n, o = request.occupied;
    double cutoff = 0.;
    const bool dynamic = request.response == Response::dynamic;
    if (!dynamic && request.response != Response::static_dielectric)
        throw std::invalid_argument("unsupported CUDA optical response");
    if (o <= 0 || o >= n || !std::isfinite(request.total_k_weight) || request.total_k_weight <= 0.0)
        throw std::invalid_argument("invalid fixed occupation or total k weight");
    if (dynamic) {
        if (request.frequencies <= 0 || request.frequencies > std::numeric_limits<int>::max() / 2 ||
            !std::isfinite(request.start_ev) || request.start_ev < 0 ||
            !std::isfinite(request.step_ev) || request.step_ev <= 0 ||
            !std::isfinite(request.eta_ev) || request.eta_ev <= 0)
            throw std::invalid_argument("invalid Lorentz frequency grid or eta");
        cutoff = request.start_ev + static_cast<int>(1.5 * request.frequencies) * request.step_ev;
        if (!std::isfinite(cutoff)) throw std::invalid_argument("non-finite dynamic cutoff");
    }
    validate_lane_request(ctx.optical_lanes, request.response, request.frequencies);
    try {
        // Prepare both bounded arenas before sizing optional response
        // partials, so lane 1 sees the same available budget as before.
        if (!ctx.optical_lanes_ready()) ctx.prepare_optical_lanes();
        ctx.prepare_work(ctx.primary, FullSolve::pairs);
        if (ctx.secondary) {
            try { ctx.prepare_work(*ctx.secondary, FullSolve::pairs); }
            catch (const std::exception& e) {
                throw std::runtime_error(std::string("CUDA optical lane 2 model workspace: ") + e.what());
            }
        }
        ctx.begin_lane(ctx.primary, request, ctx.response_impl, cutoff);
        if (ctx.secondary) {
            // Require identical spectrum encoding. An auto first lane may
            // use device direct; the second cannot silently choose a
            // different encoding or fall back to a one-lane session.
            const auto selection = ctx.primary.preweighted ? ResponseImpl::preweighted : ResponseImpl::direct;
            try { ctx.begin_lane(*ctx.secondary, request, selection, cutoff); }
            catch (const std::exception& e) {
                throw std::runtime_error(std::string("CUDA optical lane 2 response workspace: ") + e.what());
            }
        }
    } catch (...) {
        ctx.invalidate();
        throw;
    }
    ctx.diag.admitted_pairs = 0;
    ctx.active = true;
}

void Session::Impl::begin_lane(Lane& ctx, const Request& request, ResponseImpl selection, double cutoff)
{
    const int n = model->n, o = request.occupied;
    const bool dynamic = request.response == Response::dynamic;
    ctx.cutoff = cutoff;
    ctx.pairs = product(o, n - o);
    const bool force_weights = dynamic && selection == ResponseImpl::preweighted;
    const bool prefer_weights = force_weights ||
        (dynamic && selection == ResponseImpl::automatic &&
         request.frequencies >= tested_long_grid_frequencies);
    ctx.preweighted = false;
    const auto reserve = [&](auto& buffer, Size size, const char* label) {
        buffer.resize(size, label);
        update_peak();
    };
    // Arenas from a completed response are not mandatory for a new one.
    // Reclaim them before allocating required buffers, then work directly
    // with free bytes rather than adding back possibly stale arena sizes.
    ctx.weights.resize(0, "release old pair weights");
    ctx.partial.resize(0, "release old response partials");
    reserve(ctx.projection_tmp, product(o, n), "Cocc^H X workspace");
    reserve(ctx.projected, product(3, ctx.pairs), "projected derivatives and position");
    reserve(ctx.velocity, product(3, ctx.pairs), "three occupied-to-empty velocities");
    reserve(ctx.delta, ctx.pairs, "transition energy differences");
    reserve(ctx.admitted, 1, "admitted pair count");
    reserve(ctx.accumulator, dynamic ? product(dynamic_width, request.frequencies) : components, "device spectrum");
    const int width = dynamic ? dynamic_width : components;
    const Size full_shards = 1 + (ctx.pairs - 1) / warp;
    const bool tuned_grid = dynamic && request.frequencies >= tested_long_grid_frequencies;
    const int direct_shards = static_cast<int>(std::min<Size>(full_shards, direct_pair_shards));
    const int weighted_shards = tuned_grid ?
        static_cast<int>(std::min<Size>(full_shards, preweighted_pair_shards)) : direct_shards;
    const Size weighted_minimum = product(sizeof(Z), product(width, weighted_shards));
    Size available, total;
    check(cudaMemGetInfo(&available, &total), "query free device memory for optical response");
    if (prefer_weights) {
        const Size n_weights = product(components, ctx.pairs);
        const Size weight_bytes = product(sizeof(double), n_weights);
        if (available >= weighted_minimum && weight_bytes <= available - weighted_minimum) {
            ctx.preweighted = ctx.weights.resize(n_weights, "preweighted frequency-independent pair weights",
                                                  !force_weights);
            update_peak();
            if (ctx.preweighted) available -= weight_bytes;
            else check(cudaMemGetInfo(&available, &total), "refresh optical budget after optional allocation OOM");
        } else if (force_weights) {
            throw std::runtime_error("insufficient device memory for explicit preweighted pair weights "
                                     "plus one frequency of response partials");
        }
    }
    const auto reserve_partials = [&] {
        // Always recompute geometry after a possible auto fallback: the
        // direct minimum is 128 shards, not the long-grid weighted 64.
        ctx.shards = ctx.preweighted ? weighted_shards : direct_shards;
        const Size per_frequency = product(width, ctx.shards);
        const Size minimum_partials = product(sizeof(Z), per_frequency);
        ctx.frequency_tile = dynamic ? std::min(request.frequencies,
            ctx.preweighted && tuned_grid ? preweighted_frequency_tile : direct_frequency_tile) : 1;
        // Division limits the tile without overflowing a byte sum. Keep the
        // same tile sequence as the unconstrained engine. If the allocator
        // rejects a candidate, shrink on allocation OOM only.
        const Size fitting_frequencies = available / minimum_partials;
        while (static_cast<Size>(ctx.frequency_tile) > fitting_frequencies)
            ctx.frequency_tile /= 2;
        while (ctx.frequency_tile > 0) {
            if (ctx.partial.resize(product(per_frequency, ctx.frequency_tile),
                                   "bounded response partials", true)) {
                update_peak();
                return true;
            }
            ctx.frequency_tile /= 2;
        }
        return false;
    };
    if (!reserve_partials()) {
        // If reported free bytes overstated an actual reservation, retry
        // once without optional weights. Never change explicit requests.
        if (!ctx.preweighted || force_weights)
            throw std::runtime_error("insufficient device memory for one frequency of response partials");
        ctx.weights.resize(0, "release optional pair weights");
        ctx.preweighted = false;
        check(cudaMemGetInfo(&available, &total), "refresh direct optical budget");
        if (!reserve_partials())
            throw std::runtime_error("insufficient device memory for one frequency of response partials");
    }
    check(cudaMemsetAsync(ctx.accumulator.data, 0, ctx.accumulator.bytes(), ctx.stream.value),
          "clear device spectrum");
    check(cudaMemsetAsync(ctx.admitted.data, 0, ctx.admitted.bytes(), ctx.stream.value),
          "reset admitted pair count");
    ctx.req = request;
    ctx.diag.response_impl = ctx.preweighted ? "preweighted" : "direct";
    ctx.diag.accumulated_k_points = 0;
    ctx.diag.assembly_seconds = ctx.diag.eigen_seconds = ctx.diag.projection_seconds = ctx.diag.response_seconds = 0;
    ctx.last_k_valid = false;
}

namespace {
void accumulate_lane(Lane& ctx, int device, const DeviceModel& m, const KPoint& k, double weight)
{
    // Scope outlives the catch/drain, including a failed async submission.
    int status[2];
    try {
        if (!finite_point(k) || !std::isfinite(weight) || weight <= 0.0)
            throw std::invalid_argument("k and positive per-point weight must be finite");
        auto& w = *ctx.work;
        auto& ops = *ctx.operators;
        const auto& pos = *m.position;
        const auto stream = ctx.stream.value;
        const int n = m.n;
        const int nsquare = blocks(product(n, n));
        const std::string label = ctx.timer ? "pyATB k#" + std::to_string(ctx.diag.accumulated_k_points) : "";
        const Mark point(ctx.timer != nullptr, label.c_str());
        ctx.stage("pyATB assembly", ctx.diag.assembly_seconds, [&] {
            assemble_hs_for_k(m, w, k, stream);
        });
        ctx.stage("pyATB eigen", ctx.diag.eigen_seconds, [&] {
            solve_full_generalized(ctx.solver.value, w);
            check_optical_energies<<<1, 1, 0, stream>>>(w.energies.data, n, ctx.req.occupied, w.status.data);
            launch_check("validate Zhegvd eigenvalues and occupation gap");
        });
        ctx.download(status, w.status.data, sizeof(status), "download Zhegvd/gap status");
        check(cudaStreamSynchronize(stream), "complete Zhegvd/gap check");
        check_solver_info(status[0], n);
        if (status[1] == 1) throw std::runtime_error("non-finite eigenvalues from Zhegvd");
        if (status[1] == 2) throw std::runtime_error("non-positive occupied-to-empty energy gap");

        const int npair_blocks = blocks(ctx.pairs);
        for (int a = 0; a < 3; ++a) {
            ctx.stage("pyATB assembly", ctx.diag.assembly_seconds, [&] {
                assemble_ops<<<nsquare, threads, 0, stream>>>(n, m.n_r, m.n_upper, a, w.phase.data,
                    pos.r_cart.data, m.x[0].data, m.x[1].data, pos.r[a].data, ops.dh.data, ops.ds.data, ops.r.data);
                launch_check("assemble position and derivative matrices");
            });
            ctx.stage("pyATB projection", ctx.diag.projection_seconds, [&] {
                const Size p = ctx.pairs;
                ctx.project(n, ops.dh.data, ctx.projected.data);
                ctx.project(n, ops.ds.data, ctx.projected.data + p);
                ctx.project(n, ops.r.data, ctx.projected.data + 2 * p);
                velocities<<<npair_blocks, threads, 0, stream>>>(p, ctx.req.occupied, w.energies.data,
                    ctx.projected.data, ctx.projected.data + p, ctx.projected.data + 2 * p,
                    ctx.velocity.data + a * p);
                launch_check("combine occupied-to-empty velocity blocks");
            });
        }
        ctx.stage("pyATB response", ctx.diag.response_seconds, [&] {
            const bool dynamic = ctx.req.response == Response::dynamic;
            detail::transition_deltas<<<npair_blocks, threads, 0, stream>>>(ctx.pairs, ctx.req.occupied,
                w.energies.data, dynamic, ctx.cutoff, ctx.delta.data, ctx.admitted.data);
            launch_check("build transition energy differences");
            if (dynamic) {
                if (ctx.preweighted) {
                    pair_weights<<<npair_blocks, threads, 0, stream>>>(
                        ctx.pairs, ctx.delta.data, ctx.velocity.data, ctx.weights.data);
                    launch_check("form frequency-independent pair weights");
                }
                for (int start = 0; start < ctx.req.frequencies; start += ctx.frequency_tile) {
                    const int length = std::min(ctx.req.frequencies - start, ctx.frequency_tile);
                    const dim3 grid(ctx.shards, (length + frequencies_per_block - 1) / frequencies_per_block);
                    const dim3 block(warp, frequencies_per_block);
                    if (ctx.preweighted)
                        preweighted_partials<<<grid, block, 0, stream>>>(
                            ctx.pairs, ctx.delta.data, ctx.weights.data, start, length, ctx.req.start_ev,
                            ctx.req.step_ev, ctx.req.eta_ev, ctx.partial.data);
                    else
                        dynamic_partials<<<grid, block, 0, stream>>>(
                            ctx.pairs, ctx.delta.data, ctx.velocity.data, start, length, ctx.req.start_ev,
                            ctx.req.step_ev, ctx.req.eta_ev, ctx.partial.data);
                    launch_check("accumulate Lorentz spectrum partials");
                    reduce_shards<<<blocks(length * dynamic_width), threads, 0, stream>>>(length * dynamic_width,
                        ctx.shards, ctx.partial.data, weight, ctx.accumulator.data + static_cast<Size>(start) * dynamic_width);
                    launch_check("reduce Lorentz spectrum partials");
                }
            } else {
                static_partials<<<ctx.shards, warp, 0, stream>>>(ctx.pairs, ctx.delta.data,
                    ctx.velocity.data, ctx.partial.data);
                launch_check("accumulate static response partials");
                reduce_shards<<<1, threads, 0, stream>>>(components, ctx.shards, ctx.partial.data,
                    weight, ctx.accumulator.data);
                launch_check("reduce static response partials");
            }
        });
        ++ctx.diag.accumulated_k_points;
        if (ctx.diag.debug_enabled) {
            ctx.last_k = k;
            ctx.last_k_valid = true;
        }
    } catch (const std::exception& e) {
        // `status` is local to this call. If enqueue or a subsequent wait
        // failed it still has to outlive the outstanding download.
        (void)cudaStreamSynchronize(ctx.stream.value);
        std::ostringstream msg;
        msg << "CUDA optical device " << device << " k=(" << k[0] << ',' << k[1] << ',' << k[2]
            << "): " << e.what();
        throw std::runtime_error(msg.str());
    } catch (...) {
        (void)cudaStreamSynchronize(ctx.stream.value);
        throw;
    }
}

} // namespace

void Session::accumulate(const KPoint& k, double weight)
{
    auto& ctx = *impl_;
    if (!ctx.active) throw std::logic_error("no active optical response");
    const DeviceGuard guard(ctx.device);
    try { accumulate_lane(ctx.primary, ctx.device, *ctx.model, k, weight); }
    catch (...) {
        ctx.invalidate();
        throw;
    }
}

void Session::accumulate_batch(const std::vector<KPoint>& k)
{
    auto& ctx = *impl_;
    if (!ctx.active) throw std::logic_error("no active optical response");
    if (k.empty()) return;
    const DeviceGuard guard(ctx.device);
    struct Failure { Size row = 0; std::exception_ptr error; };
    const auto run = [&](Lane& lane, Size begin, Size end) {
        for (Size row = begin; row < end; ++row) {
            try { accumulate_lane(lane, ctx.device, *ctx.model, k[row], 1.0); }
            catch (...) { return Failure{row, std::current_exception()}; }
        }
        return Failure{};
    };
    try {
        Failure first, second;
        if (ctx.secondary && k.size() > 1) {
            const Size split = k.size() - k.size() / 2;
            // The calling thread and one worker own distinct CUDA handles
            // and scratch. Only read immutable model/request data here.
            const auto other = [&] {
                try {
                    // A newly spawned thread defaults to device zero. Set
                    // its target once, never restore an unrelated device.
                    check(cudaSetDevice(ctx.device), "bind CUDA lane 2 worker to device");
                    second = run(*ctx.secondary, split, k.size());
                } catch (...) { second = Failure{split, std::current_exception()}; }
            };
            std::thread worker(other);
            first = run(ctx.primary, 0, split);
            worker.join();
        } else first = run(ctx.primary, 0, k.size());
        const auto& fail = first.error ? first : second;
        if (fail.error) {
            try { std::rethrow_exception(fail.error); }
            catch (const std::exception& e) {
                throw std::runtime_error("CUDA optical batch row " + std::to_string(fail.row) + ": " + e.what());
            }
        }
    } catch (...) {
        ctx.invalidate();
        throw;
    }
}

Spectrum Session::finish()
{
    auto& session = *impl_;
    auto& ctx = session.primary;
    if (!session.active) throw std::logic_error("no active optical response to finish");
    const DeviceGuard guard(session.device);
    // Mark consumed before any transfer: a failed finalization cannot be
    // retried as a successful partial result.
    session.active = false;
    std::vector<Z> response;
    Count admitted = 0;
    try {
        response.resize(ctx.accumulator.count);
        if (session.secondary) {
            const auto& second = *session.secondary;
            check(cudaEventRecord(session.second_done->value, second.stream.value), "record CUDA lane 2 completion");
            check(cudaStreamWaitEvent(ctx.stream.value, session.second_done->value, 0), "wait for CUDA lane 2");
            merge_response<<<blocks(ctx.accumulator.count), threads, 0, ctx.stream.value>>>(
                ctx.accumulator.count, ctx.accumulator.data, second.accumulator.data,
                ctx.admitted.data, second.admitted.data);
            launch_check("merge CUDA lane spectra and admitted pair counts");
        }
        ctx.download(response.data(), ctx.accumulator.data, ctx.accumulator.bytes(),
                     "download final optical spectrum");
        ctx.download(&admitted, ctx.admitted.data, sizeof(admitted), "download admitted pair count");
        check(cudaStreamSynchronize(ctx.stream.value), "complete optical response");
        const double sigma_unit = 2 * two_pi / 25812.80745 / session.model->position->volume /
                                  ctx.req.total_k_weight * 1.0e10;
        const double chi_unit = sigma_unit * (1.05457182e-34 / 8.854187817e-12 / 1.60217662e-19);
        const auto convert = [](Z z, double unit) {
            const Complex value(z.x * unit, z.y * unit);
            if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
                throw std::runtime_error("non-finite optical response");
            return value;
        };
        Spectrum result;
        if (ctx.req.response == Response::dynamic) {
            result.sigma.resize(product(ctx.req.frequencies, components));
            result.chi.resize(result.sigma.size());
            for (int iw = 0; iw < ctx.req.frequencies; ++iw) {
                const Size in = static_cast<Size>(iw) * dynamic_width, out = static_cast<Size>(iw) * components;
                for (int i = 0; i < components; ++i) {
                    if (!ctx.preweighted) {
                        result.sigma[out + i] = convert(response[in + i], sigma_unit);
                        result.chi[out + i] = convert(response[in + components + i], chi_unit);
                        continue;
                    }
                    constexpr int symmetric[] = {0, 1, 2, 1, 3, 4, 2, 4, 5};
                    constexpr int antisymmetric[] = {0, 6, 7, -6, 0, 8, -7, -8, 0};
                    const auto combine = [&](Size spectrum) {
                        const Z a = response[spectrum + symmetric[i]];
                        const int anti = antisymmetric[i];
                        if (anti == 0) return a;
                        const Z b = response[spectrum + std::abs(anti)];
                        return anti > 0 ? cuCadd(a, b) : cuCsub(a, b);
                    };
                    result.sigma[out + i] = convert(combine(in), sigma_unit);
                    result.chi[out + i] = convert(combine(in + components), chi_unit);
                }
            }
        } else {
            result.static_chi.resize(components);
            for (int i = 0; i < components; ++i) result.static_chi[i] = convert(response[i], chi_unit).real();
        }
        session.diag.admitted_pairs = admitted;
        return result;
    } catch (...) {
        // Destinations live through the drain. Reject debug data from any
        // consumed response that failed transfer or host conversion.
        session.invalidate();
        throw;
    }
}

Diagnostics Session::diagnostics() const
{
    const auto& ctx = *impl_;
    Diagnostics d = ctx.diag;
    d.device_bytes = ctx.owned_bytes();
    d.response_impl = ctx.primary.diag.response_impl;
    const auto collect = [&](const Lane& lane, Size i) {
        const auto& ld = lane.diag;
        if (lane.work) d.workspace_bytes += lane.work->workspace.bytes();
        d.lane_k_points[i] = ld.accumulated_k_points;
        d.accumulated_k_points += ld.accumulated_k_points;
        d.d2h_bytes += ld.d2h_bytes;
        d.d2h_copies += ld.d2h_copies;
        d.assembly_seconds += ld.assembly_seconds;
        d.eigen_seconds += ld.eigen_seconds;
        d.projection_seconds += ld.projection_seconds;
        d.response_seconds += ld.response_seconds;
    };
    collect(ctx.primary, 0);
    if (ctx.secondary) collect(*ctx.secondary, 1);
    return d;
}

DebugEigenpairs Session::debug_eigenpairs()
{
    auto& session = *impl_;
    auto& ctx = session.primary;
    if (!ctx.diag.debug_enabled)
        throw std::logic_error("debug_eigenpairs requires PYATB_CUDA_DEBUG=1");
    if (session.active || !ctx.last_k_valid)
        throw std::logic_error("debug_eigenpairs requires a finished response with at least one successful k");
    const DeviceGuard guard(session.device);
    const auto& m = *session.model;
    auto& w = *ctx.work;
    auto& ops = *ctx.operators;
    const auto stream = ctx.stream.value;
    const Size n = m.n, count = product(n, n);
    std::vector<Z> h(count), s(count), c(count);
    DebugEigenpairs result;
    result.bands = m.n;
    result.k_direct = ctx.last_k;
    result.energies.resize(n);
    try {
        // Use available scratch, preserving the most recent device C/E and
        // avoiding any allocations or extra work during normal accumulate.
        assemble_hs<<<blocks(count), threads, 0, stream>>>(m.n, m.n_r, m.n_upper, w.phase.data,
            m.x[0].data, m.x[1].data, ops.dh.data, ops.ds.data);
        launch_check("rebuild debug H(k)/S(k)");
        ctx.download(h.data(), ops.dh.data, ops.dh.bytes(), "download debug H");
        ctx.download(s.data(), ops.ds.data, ops.ds.bytes(), "download debug S");
        ctx.download(c.data(), w.h.data, w.h.bytes(), "download debug eigenvectors");
        ctx.download(result.energies.data(), w.energies.data, w.energies.bytes(), "download debug eigenvalues");
        check(cudaStreamSynchronize(stream), "complete CUDA debug download");
    } catch (...) {
        (void)cudaStreamSynchronize(stream);
        throw;
    }
    result.h.resize(count);
    result.s.resize(count);
    result.c.resize(count);
    for (Size i = 0; i < count; ++i) result.c[i] = {c[i].x, c[i].y};
    for (Size col = 0; col < n; ++col) {
        for (Size row = 0; row <= col; ++row) {
            const Size upper = row + col * n, lower = col + row * n;
            const bool diagonal = row == col;
            result.h[upper] = {h[upper].x, diagonal ? 0.0 : h[upper].y};
            result.s[upper] = {s[upper].x, diagonal ? 0.0 : s[upper].y};
            if (!diagonal) {
                result.h[lower] = std::conj(result.h[upper]);
                result.s[lower] = std::conj(result.s[upper]);
            }
        }
    }
    return result;
}

} // namespace pyatb::cuda_optics
