# CUDA optical response

The default build uses CPU BLAS/LAPACK. Build a CUDA wheel explicitly with a CUDA Toolkit, CMake 3.18 or later, and a host compiler supported by your toolkit. Initialize the pinned Eigen submodule before building from a Git checkout.

```sh
git submodule update --init -- eigen
python -m pip wheel --no-deps . -w dist/cpu
PYATB_ENABLE_CUDA=1 CUDA_HOME=/path/to/cuda PYATB_CUDA_ARCHITECTURES=80 \
    python -m pip wheel --no-deps . -w dist/cuda
```

Set the architecture for your GPU. Provide CUDA shared libraries through the runtime library search path when running the CUDA wheel. For BLAS/LAPACK outside the compiler's default search path, set `PYATB_BLAS_INCLUDE_DIR` and `PYATB_BLAS_LIBRARY_DIR`.

Install the chosen wheel along with the Python dependencies and a compatible MPI installation. From the directory containing `Input` and the model matrices, run the CPU implementation with `pyatb`. To select CUDA, set `PYATB_BACKEND=cuda`.

```sh
CUDA_VISIBLE_DEVICES=0 PYATB_BACKEND=cuda pyatb
CUDA_VISIBLE_DEVICES=0,1 PYATB_BACKEND=cuda mpiexec -n 2 pyatb
```

CUDA supports `OPTICAL_CONDUCTIVITY` with `nspin=1`, a positive fixed `occ_band`, and `method=1`. It requires aligned H, S and position matrices, positive-definite overlap, a positive occupied-to-empty gap at the evaluated k points, and a right-handed lattice. The same input block with `static_dielectric_only=1` computes the static response. Each MPI rank uses a distinct physical GPU. Failed CUDA requests exit with an error. Set optical `grid` and band `mp_grid` to exactly three positive integers, such as `1 1 5`.

CUDA optical output uses a fresh `Out/Optical_Conductivity` directory. After the ranks solve and reduce the response, publishing fails if that directory or the requested FP64 file already exists. A failed solve preserves any existing spectra and FP64 file.

Set `PYATB_FP64_OUTPUT_PATH` to a new file with the suffix `.npz`, such as `Out/Optical_Conductivity/response.npz`, for the full-precision NumPy spectrum on either backend. The dynamic arrays are angular frequency in eV (`energy_ev`), optical conductivity (`sigma`, in S/m), susceptibility (`chi`) and relative dielectric function (`epsilon`). The static arrays are `static_chi` and `static_epsilon`. Set `PYATB_OPTICAL_DIAGNOSTICS_DIR` to an existing empty directory for per-rank work, GPU identity and timing records.

## Energy-only band structure

With `PYATB_BACKEND=cuda`, `BAND_STRUCTURE` supports `nspin=1`, a numeric Fermi energy in `INPUT_PARAMETERS`, and `wf_collect=0`. Use the default full range or set `band_range 1 N`, where `N` is the basis size. The solver uses H and S with positive-definite overlap. Bands can cross or be degenerate. The output preserves k-point order and repeated coordinates for direct input, paths, and Monkhorst–Pack grids. CUDA writes the usual band files and a `complete.json` marker once all ranks finish. Use a fresh output directory for each CUDA run.

An input may request both ordinary optical response and energy-only band structure. CUDA reuses the same H/S model on each rank across the two calculations.
