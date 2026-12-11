"""Validate explicit backend requests before opening model matrices."""

def validate_backend_name(backend):
    if backend not in ("cpu", "cuda"):
        raise ValueError("PYATB_BACKEND must be cpu or cuda")


def validate_mpi_backend(backend, comm, size):
    if size > 1 and any(other != backend for other in comm.allgather(backend)):
        raise ValueError("MPI ranks disagree on backend selection (cpu/cuda)")


def validate_backend(backend, inputs, switches):
    validate_backend_name(backend)
    if backend == "cpu":
        return
    requests = {name for name, active in switches.items() if active} - {"INPUT_PARAMETERS", "LATTICE"}
    if not requests:
        raise ValueError("CUDA requires at least one supported calculation block")
    unsupported = requests - {"OPTICAL_CONDUCTIVITY"}
    if unsupported:
        raise ValueError(
            "CUDA request includes unsupported blocks: "
            + ", ".join(sorted(unsupported))
        )
    nspin = inputs["INPUT_PARAMETERS"]["nspin"]
    for name in requests:
        if name not in inputs:
            raise ValueError(f"CUDA request is missing parameters for {name}")
    if "OPTICAL_CONDUCTIVITY" in requests:
        optical = inputs["OPTICAL_CONDUCTIVITY"]
        if nspin != 1 or optical["occ_band"] < 1 or optical["method"] != 1:
            raise ValueError(
                "CUDA requires nspin=1, positive fixed occ_band and method=1; "
                "no CPU or method fallback is permitted"
            )
