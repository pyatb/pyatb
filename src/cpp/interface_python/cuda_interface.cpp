#include "interface_python.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#ifdef PYATB_ENABLE_CUDA
#include <cuda_runtime_api.h>
#include <cstdio>
#include <limits>
#endif

void interface_python::require_inactive_cuda_model() const
{
#ifdef PYATB_ENABLE_CUDA
    if (cuda_active_) throw std::logic_error("cannot change model during an active CUDA optical response");
#endif
}

void interface_python::invalidate_cuda_model()
{
#ifdef PYATB_ENABLE_CUDA
    cuda_hs_dirty_ = cuda_position_dirty_ = true;
    cuda_eigenvalue_receipt_ = {};
#endif
}

void interface_python::invalidate_cuda_position()
{
#ifdef PYATB_ENABLE_CUDA
    cuda_position_dirty_ = true;
#endif
}

void interface_python::expose_matrix_view()
{
#ifdef PYATB_ENABLE_CUDA
    // Keep the legacy getter's writable reference for CPU callers. Python
    // views can outlive this call, so a subsequent CUDA upload cannot establish
    // that the model stays unchanged. Use setters on a fresh solver for CUDA.
    if (cuda_active_) throw std::logic_error("cannot borrow model views during an active CUDA optical response");
    mutable_view_exposed_ = true;
#endif
}

void interface_python::require_layout(bool sparse) const
{
    if (!hsr_ready_) throw std::invalid_argument("set HSR before setting rR or updating model matrices");
    if (Base_Data.use_XR_sparse != sparse)
        throw std::invalid_argument("matrix layout must match the current HSR");
}

void interface_python::require_packed_shape(Eigen::Index rows, Eigen::Index cols) const
{
    const auto n = static_cast<Eigen::Index>(Base_Data.basis_num);
    if (rows != Base_Data.R_num || cols != n * (n + 1) / 2)
        throw std::invalid_argument("matrix shape must match the current HSR [R, packed-upper] shape");
}

#ifdef PYATB_ENABLE_CUDA

namespace {
namespace optics = pyatb::cuda_optics;

void check_cuda(cudaError_t status, const char *operation)
{
    if (status != cudaSuccess)
        throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(status));
}

std::string format_uuid(const cudaUUID_t &uuid)
{
    std::string text = "GPU-";
    for (std::size_t i = 0; i < sizeof(uuid.bytes); ++i) {
        if (i == 4 || i == 6 || i == 8 || i == 10) text += '-';
        char hex[3];
        std::snprintf(hex, sizeof(hex), "%02x",
                      static_cast<unsigned>(static_cast<unsigned char>(uuid.bytes[i])));
        text += hex;
    }
    return text;
}

void pack_dense(const MatrixXcd &source, std::vector<optics::Complex> &dest)
{
    dest.resize(static_cast<std::size_t>(source.size()));
    using RowMajorMatrix = Eigen::Matrix<optics::Complex, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    Eigen::Map<RowMajorMatrix> packed(dest.data(), source.rows(), source.cols());
    packed = source;
}

void pack_csc(const SparseMatrixXcdC &source, std::vector<optics::Complex> &dest)
{
    // At this boundary only: the current GPU layout is dense packed; iterate
    // stored CSC entries without allocating a separate dense Eigen matrix.
    const auto width = static_cast<std::size_t>(source.cols());
    dest.assign(static_cast<std::size_t>(source.rows()) * width, optics::Complex{});
    for (Eigen::Index col = 0; col < source.outerSize(); ++col)
        for (SparseMatrixXcdC::InnerIterator entry(source, col); entry; ++entry)
            dest[static_cast<std::size_t>(entry.row()) * width + entry.col()] = entry.value();
}

py::array_t<optics::Complex> dynamic_tensor(const std::vector<optics::Complex> &source)
{
    constexpr py::ssize_t components = 9;
    const auto frequencies = static_cast<py::ssize_t>(source.size() / components);
    py::array_t<optics::Complex> output({components, frequencies});
    auto out = output.mutable_unchecked<2>();
    for (py::ssize_t component = 0; component < components; ++component)
        for (py::ssize_t w = 0; w < frequencies; ++w)
            out(component, w) = source[components * w + component];
    return output;
}

py::array_t<optics::Complex> debug_matrix(const std::vector<optics::Complex> &source, py::ssize_t size)
{
    py::array_t<optics::Complex> output({size, size});
    auto out = output.mutable_unchecked<2>();
    for (py::ssize_t row = 0; row < size; ++row)
        for (py::ssize_t col = 0; col < size; ++col)
            out(row, col) = source[row + col * size];
    return output;
}
} // namespace

optics::DenseModel interface_python::make_cuda_model(bool hs, bool positions) const
{
    optics::DenseModel result;
    result.bands = Base_Data.basis_num;
    if (positions) {
        // get_primitiveCell_volume currently is non-const.
        const double a = Base_Data.lattice_constant;
        result.volume_angstrom3 = Base_Data.lattice_vector.determinant() * a * a * a;
        result.r_cartesian.resize(Base_Data.R_num);
    }
    result.r_direct.resize(Base_Data.R_num);
    for (int r = 0; r < Base_Data.R_num; ++r) {
        for (int axis = 0; axis < 3; ++axis) {
            result.r_direct[r][axis] = Base_Data.R_direct_coor(r, axis);
            if (positions) result.r_cartesian[r][axis] = Base_Data.R_cartesian_coor(r, axis);
        }
    }
    if (Base_Data.use_XR_sparse) {
        if (hs) {
            pack_csc(Base_Data.HR_upperTriangleOfSparseMatrix, result.packed[0]);
            pack_csc(Base_Data.SR_upperTriangleOfSparseMatrix, result.packed[1]);
        }
        if (positions)
            for (int axis = 0; axis < 3; ++axis)
                pack_csc(Base_Data.rR_upperTriangleOfSparseMatrix[axis], result.packed[2 + axis]);
    } else {
        if (hs) {
            pack_dense(Base_Data.HR_upperTriangleOfDenseMatrix, result.packed[0]);
            pack_dense(Base_Data.SR_upperTriangleOfDenseMatrix, result.packed[1]);
        }
        if (positions)
            for (int axis = 0; axis < 3; ++axis)
                pack_dense(Base_Data.rR_upperTriangleOfDenseMatrix[axis], result.packed[2 + axis]);
    }
    return result;
}

bool interface_python::cuda_available() const noexcept { return true; }

int interface_python::cuda_device_count() const
{
    int count = 0;
    const auto status = cudaGetDeviceCount(&count);
    if (status == cudaErrorNoDevice) return 0;
    check_cuda(status, "enumerate visible CUDA devices");
    return count;
}

py::list interface_python::cuda_device_inventory() const
{
    py::list devices;
    const auto count = cuda_device_count();
    for (int i = 0; i < count; ++i) {
        cudaDeviceProp property{};
        check_cuda(cudaGetDeviceProperties(&property, i), "query CUDA device properties");
        py::dict entry;
        entry["visible_device"] = i;
        entry["uuid"] = format_uuid(property.uuid);
        devices.append(entry);
    }
    return devices;
}

void interface_python::bind_cuda_device(int device)
{
    if (cuda_session_ && cuda_device_ == device) return;
    // Preserve S08's one-device-at-a-time policy. A failed rebind does
    // not subsequently label the former snapshot as a different device.
    cuda_session_.reset();
    cuda_device_ = -1;
    invalidate_cuda_model();
    cuda_session_ = std::make_unique<optics::Session>(device, optics::Session::Purpose::eigenvalues);
    cuda_device_ = device;
}

py::array_t<double> interface_python::cuda_eigenvalues_batch(const MatrixXd &k_direct, int device, int nspin)
{
    cuda_eigenvalue_receipt_ = {};
    require_inactive_cuda_model();
    if (nspin != 1) throw std::invalid_argument("CUDA full-spectrum eigenvalues currently require nspin=1");
    if (!hsr_ready_) throw std::logic_error("CUDA eigenvalues require an H/S model (set HSR)");
    if (mutable_view_exposed_)
        throw std::logic_error("mutable matrix view already exposed; use setters on a new solver for CUDA");
    if (k_direct.cols() != 3) throw std::invalid_argument("CUDA eigenvalue k batch must have shape [K, 3]");
    if (!k_direct.allFinite()) throw std::invalid_argument("CUDA eigenvalue k batch must be finite");
    if (device < 0 || (device != cuda_device_ && device >= cuda_device_count()))
        throw std::invalid_argument("CUDA device is not visible");
    // Allocate only the caller-visible E array. In an exception it never escapes.
    py::array_t<double> output({static_cast<py::ssize_t>(k_direct.rows()),
                                static_cast<py::ssize_t>(Base_Data.basis_num)});
    if (k_direct.rows() == 0) return output;
    std::vector<optics::KPoint> points;
    points.reserve(static_cast<std::size_t>(k_direct.rows()));
    for (Eigen::Index row = 0; row < k_direct.rows(); ++row)
        points.push_back({k_direct(row, 0), k_direct(row, 1), k_direct(row, 2)});
    bind_cuda_device(device);
    if (cuda_hs_dirty_) {
        cuda_session_->prepare_hs(make_cuda_model(true, false));
        cuda_hs_dirty_ = false;
    }
    cuda_eigenvalue_receipt_ = cuda_session_->eigenvalues(points, output.mutable_data());
    return output;
}

py::dict interface_python::cuda_eigenvalues_diagnostics() const
{
    const auto d = cuda_session_ ? cuda_session_->diagnostics() : optics::Diagnostics{};
    const auto m = cuda_session_ ? cuda_session_->resident_model() : optics::ResidentModel{};
    const auto& last = cuda_eigenvalue_receipt_;
    py::dict result;
    result["solver_mode"] = last.solved ? "novector" : "none";
    result["evaluated_kpoints"] = last.evaluated_kpoints;
    result["result_d2h_bytes"] = last.result_d2h_bytes;
    result["status_d2h_bytes"] = last.status_d2h_bytes;
    result["model_uploads"] = d.model_uploads;
    result["position_uploads"] = m.position_uploads;
    result["model_fields"] = m.position ? py::make_tuple("h", "s", "r_x", "r_y", "r_z")
        : m.hs ? py::make_tuple("h", "s") : py::tuple();
    result["workspace_bytes"] = d.workspace_bytes;
    result["device_bytes"] = d.device_bytes;
    result["optical_scratch_bytes"] = m.optical_scratch_bytes;
    result["h2d_bytes"] = d.h2d_bytes;
    result["h2d_copies"] = d.h2d_copies;
    result["visible_device"] = d.visible_device;
    result["device_uuid"] = d.gpu_uuid;
    return result;
}

void interface_python::cuda_begin_response(int device, int nspin, int occupied, double total_k_weight,
                                           int omega_num, double start, double domega, double eta,
                                           bool static_only, int method, bool use_fermi)
{
    require_inactive_cuda_model();
    if (nspin != 1) throw std::invalid_argument("CUDA optical backend requires nspin=1");
    if (use_fermi || occupied <= 0)
        throw std::invalid_argument("CUDA optical backend requires a fixed positive occupied band count");
    if (!static_only && method != 1)
        throw std::invalid_argument("CUDA optical backend supports dynamic method=1 only");
    if (!hsr_ready_ || !rr_ready_)
        throw std::logic_error("CUDA optical backend requires complete HSR and rR for the current model");
    if (mutable_view_exposed_)
        throw std::logic_error("mutable matrix view already exposed; use setters on a new solver for CUDA");
    if (occupied >= Base_Data.basis_num || !std::isfinite(total_k_weight) || total_k_weight <= 0)
        throw std::invalid_argument("invalid fixed occupation or total k weight");
    if (!static_only && (omega_num <= 0 || omega_num > std::numeric_limits<int>::max() / 2
            || !std::isfinite(start) || start < 0 || !std::isfinite(domega) || domega <= 0
            || !std::isfinite(eta) || eta <= 0
            || !std::isfinite(start + static_cast<int>(1.5 * omega_num) * domega)))
        throw std::invalid_argument("invalid CUDA Lorentz frequency grid or eta");

    const auto kind = static_only ? optics::Response::static_dielectric : optics::Response::dynamic;
    const int lanes = optics::Session::validate_k_lane_request(kind, omega_num);
    bind_cuda_device(device);
    cuda_session_->configure_optical(lanes);
    if (cuda_hs_dirty_) {
        cuda_session_->prepare(make_cuda_model(true, true));
        cuda_hs_dirty_ = cuda_position_dirty_ = false;
    } else if (cuda_position_dirty_) {
        cuda_session_->prepare_position(make_cuda_model(false, true));
        cuda_position_dirty_ = false;
    }
    cuda_session_->begin({kind, occupied, total_k_weight, omega_num, start, domega, eta});
    cuda_active_ = true;
}

void interface_python::cuda_accumulate(const MatrixXd &k_batch)
{
    if (!cuda_active_) throw std::logic_error("no active CUDA optical response");
    if (k_batch.cols() != 3) {
        cuda_abort_response();
        throw std::invalid_argument("CUDA optical k batch must have shape [N, 3]");
    }
    try {
        std::vector<optics::KPoint> points;
        points.reserve(static_cast<std::size_t>(k_batch.rows()));
        for (Eigen::Index row = 0; row < k_batch.rows(); ++row)
            points.push_back({k_batch(row, 0), k_batch(row, 1), k_batch(row, 2)});
        cuda_session_->accumulate_batch(points);
    } catch (...) {
        // Workers only read this C++ copy. The native call joins them and
        // preserves the earliest original row, before any Python cleanup.
        cuda_abort_response();
        throw;
    }
}

py::dict interface_python::cuda_finish()
{
    if (!cuda_active_) throw std::logic_error("no active CUDA optical response");
    optics::Spectrum spectrum;
    try {
        spectrum = cuda_session_->finish();
    } catch (...) {
        cuda_abort_response();
        throw;
    }
    cuda_active_ = false;
    py::dict result;
    if (!spectrum.static_chi.empty()) {
        py::array_t<double> response(static_cast<py::ssize_t>(spectrum.static_chi.size()));
        std::copy(spectrum.static_chi.begin(), spectrum.static_chi.end(), response.mutable_data());
        result["static_chi"] = std::move(response);
    } else {
        result["sigma"] = dynamic_tensor(spectrum.sigma);
        result["chi"] = dynamic_tensor(spectrum.chi);
    }
    return result;
}

py::dict interface_python::cuda_debug_eigenpairs()
{
    if (!cuda_session_ || cuda_hs_dirty_ || cuda_position_dirty_)
        throw std::logic_error("debug_eigenpairs requires a finished response for the current model");
    const auto data = cuda_session_->debug_eigenpairs();
    py::array_t<double> energies(data.bands);
    std::copy(data.energies.begin(), data.energies.end(), energies.mutable_data());
    py::array_t<double> k_direct(static_cast<py::ssize_t>(data.k_direct.size()));
    std::copy(data.k_direct.begin(), data.k_direct.end(), k_direct.mutable_data());
    py::dict result;
    result["k_direct"] = std::move(k_direct);
    result["energies"] = std::move(energies);
    result["h"] = debug_matrix(data.h, data.bands);
    result["s"] = debug_matrix(data.s, data.bands);
    result["c"] = debug_matrix(data.c, data.bands);
    return result;
}

py::dict interface_python::cuda_diagnostics() const
{
    const auto data = cuda_session_ ? cuda_session_->diagnostics() : optics::Diagnostics{};
    py::dict result;
    result["model_uploads"] = data.model_uploads;
    result["workspace_bytes"] = data.workspace_bytes;
    result["device_bytes"] = data.device_bytes;
    result["accumulated_k_points"] = data.accumulated_k_points;
    result["k_lanes"] = data.k_lanes;
    result["lane_k_points"] = py::make_tuple(data.lane_k_points[0], data.lane_k_points[1]);
    result["admitted_pairs"] = data.admitted_pairs;
    result["visible_device"] = data.visible_device;
    result["device_uuid"] = data.gpu_uuid;
    result["response_impl"] = data.response_impl;
    result["host_layout"] = !hsr_ready_ ? "unset" :
        (Base_Data.use_XR_sparse ? "csc_to_dense_packed" : "dense_packed");
    result["profile_enabled"] = data.profile_enabled;
    result["debug_enabled"] = data.debug_enabled;
    result["peak_owned_bytes"] = data.peak_owned_bytes;
    result["h2d_bytes"] = data.h2d_bytes;
    result["h2d_copies"] = data.h2d_copies;
    result["d2h_bytes"] = data.d2h_bytes;
    result["d2h_copies"] = data.d2h_copies;
    result["assembly_seconds"] = data.assembly_seconds;
    result["eigen_seconds"] = data.eigen_seconds;
    result["projection_seconds"] = data.projection_seconds;
    result["response_seconds"] = data.response_seconds;
    result["stage_time_scope"] = "sum_of_lane_device_events";
    return result;
}

void interface_python::cuda_abort_response()
{
    if (!cuda_active_) return;
    cuda_active_ = false;
    cuda_session_.reset();
    cuda_device_ = -1;
    invalidate_cuda_model();
}

#else // CPU wheel: no CUDA imports, symbols, toolkit need, or silent fallback.

namespace {
[[noreturn]] void cuda_not_built()
{
    throw std::runtime_error("pyATB extension was not built with CUDA (PYATB_ENABLE_CUDA=1)");
}
} // namespace

bool interface_python::cuda_available() const noexcept { return false; }
int interface_python::cuda_device_count() const { return 0; }
py::list interface_python::cuda_device_inventory() const { cuda_not_built(); }
py::array_t<double> interface_python::cuda_eigenvalues_batch(const MatrixXd &, int, int) { cuda_not_built(); }
py::dict interface_python::cuda_eigenvalues_diagnostics() const { cuda_not_built(); }
void interface_python::cuda_begin_response(int, int, int, double, int, double, double, double,
                                           bool, int, bool) { cuda_not_built(); }
void interface_python::cuda_accumulate(const MatrixXd &) { cuda_not_built(); }
py::dict interface_python::cuda_finish() { cuda_not_built(); }
py::dict interface_python::cuda_debug_eigenpairs() { cuda_not_built(); }
py::dict interface_python::cuda_diagnostics() const { cuda_not_built(); }
void interface_python::cuda_abort_response() {}

#endif
