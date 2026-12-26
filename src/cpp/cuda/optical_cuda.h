#ifndef PYATB_OPTICAL_CUDA_H
#define PYATB_OPTICAL_CUDA_H

#include <array>
#include <complex>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace pyatb::cuda_optics {

using KPoint = std::array<double, 3>;
using Complex = std::complex<double>;

// Dense ABACUS-style data after the CPU parser/unit conversion/R alignment.
// Five matrices (H[eV], S, r_x/r_y/r_z[Angstrom]), storage [R][upper].
// Within each R row the upper triangle is packed row by row including the
// diagonal. r's lower triangle is reconstructed with the overlap derivative.
struct DenseModel {
    int bands = 0;
    double volume_angstrom3 = 0.0;
    std::vector<KPoint> r_direct;
    std::vector<KPoint> r_cartesian;
    std::array<std::vector<Complex>, 5> packed;
};

enum class Response { dynamic, static_dielectric };

// Always nspin=1 and fixed occupations. Dynamic means method=1 (Lorentz).
// Static uses all band pairs and ignores the dynamic frequency parameters.
struct Request {
    Response response;
    int occupied;
    double total_k_weight;
    int frequencies;
    double start_ev;
    double step_ev;
    double eta_ev;
};

struct Spectrum {
    // Frequency-major, component 3*i+j (same order as contiguous Eigen 9 x Nw).
    std::vector<Complex> sigma; // (ohm m)^-1
    std::vector<Complex> chi;   // Relative dielectric response without identity.
    std::vector<double> static_chi;
};

struct Diagnostics {
    std::size_t model_uploads = 0;
    std::size_t workspace_bytes = 0; // actual allocated cuSOLVER workspace
    std::size_t device_bytes = 0;    // owned buffers (not CUDA context/library internals)
    std::size_t accumulated_k_points = 0;
    int k_lanes = 1; // actual prepared lane configuration, not the number of active k points
    std::array<std::size_t, 2> lane_k_points{}; // reset at begin; second entry is zero for one lane
    std::size_t admitted_pairs = 0; // sum over calls (not multiplied by weights)
    int visible_device = -1;
    std::string gpu_uuid; // physical CUDA UUID, formatted as GPU-...
    bool profile_enabled = false;
    bool debug_enabled = false;
    std::string response_impl = "direct"; // dynamic implementation used by the current request
    std::size_t peak_owned_bytes = 0; // session lifetime; excludes CUDA/library internals
    std::size_t h2d_bytes = 0, h2d_copies = 0, d2h_bytes = 0, d2h_copies = 0;
    // Device-stream event intervals summed across lanes, reset at begin and
    // populated only with PYATB_CUDA_PROFILE=1. Overlapping intervals can
    // count twice: these are not end-to-end host wall times.
    double assembly_seconds = 0, eigen_seconds = 0, projection_seconds = 0, response_seconds = 0;
};

struct DebugEigenpairs {
    int bands = 0;
    KPoint k_direct{};
    std::vector<Complex> h, s, c; // column-major
    std::vector<double> energies;
};

struct EigenvalueDiagnostics {
    bool solved = false; // actual NOVECTOR work in the last successful batch
    std::size_t evaluated_kpoints = 0, result_d2h_bytes = 0, status_d2h_bytes = 0;
};

struct ResidentModel {
    bool hs = false, position = false;
    std::size_t position_uploads = 0, optical_scratch_bytes = 0;
};

// One native execution context/visible device; not independently thread-safe.
// Model fields are immutable during execution. `prepare` replaces H/S and r
// together; `prepare_hs` invalidates r; `prepare_position` replaces only r and
// R_cartesian for the currently aligned model (the caller owns its R layout).
// H/S work arrays hold column-major upper triangles, overwritten by Zhegvd.
// C (if requested) and E are scratch views until the next solve or rebind.
class Session {
public:
    enum class Purpose { optical, eigenvalues };
    explicit Session(int visible_device, Purpose = Purpose::optical);
    ~Session();
    Session(const Session&) = delete;
    Session& operator=(const Session&) = delete;

    // Host-only preflight for adapters that need to reject unsupported lane
    // requests before constructing a Session or uploading its model.
    static int validate_k_lane_request(Response response, int frequencies);
    void configure_optical(int lanes);
    void prepare(const DenseModel& model);
    void prepare_hs(const DenseModel& model);
    void prepare_position(const DenseModel& model);
    // Output is row-major [number of k rows, N] in eV. The caller owns an
    // unpublished result buffer, which must be discarded if this throws.
    EigenvalueDiagnostics eigenvalues(const std::vector<KPoint>& k_direct, double* output);
    ResidentModel resident_model() const;
    void begin(const Request& request);
    void accumulate(const KPoint& k_direct, double weight = 1.0);
    // Same ordering contract as the Python [N,3] batch. With two lanes,
    // process contiguous halves and synchronize the host threads before
    // return. The earliest failing row invalidates the entire response.
    void accumulate_batch(const std::vector<KPoint>& k_direct);
    Spectrum finish();
    Diagnostics diagnostics() const;
    // Available only with PYATB_CUDA_DEBUG=1, for the latest successful
    // accumulate in a finished response. Reassemble H/S and download with C/E.
    DebugEigenpairs debug_eigenpairs();

private:
    void prepare_fields(const DenseModel& model, bool replace_hs, bool positions);
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace pyatb::cuda_optics

#endif
