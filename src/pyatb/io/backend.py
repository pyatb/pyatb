"""Validate explicit backend requests before opening model matrices."""

import math
from numbers import Integral, Real


def validate_backend_name(backend):
    if backend not in ("cpu", "cuda"):
        raise ValueError("PYATB_BACKEND must be cpu or cuda")


def validate_mpi_backend(backend, comm, size):
    if size > 1 and any(other != backend for other in comm.allgather(backend)):
        raise ValueError("MPI ranks disagree on backend selection (cpu/cuda)")


def validate_cuda_band_request(nspin, *, wf_collect=False, band_range=(-1, -1), basis_num=None):
    """Check the full-spectrum values capability, with N optional at preflight."""
    if not isinstance(nspin, Integral) or isinstance(nspin, bool) or nspin != 1:
        raise ValueError("CUDA band structure requires explicit nspin=1")
    if wf_collect:
        raise ValueError("CUDA band structure supports eigenvalues only (wf_collect=0)")
    try:
        lower, upper = band_range
    except (TypeError, ValueError) as exc:
        raise ValueError("CUDA band structure requires a full band range") from exc
    if not all(isinstance(index, Integral) and not isinstance(index, bool) for index in (lower, upper)):
        raise ValueError("CUDA band structure requires a full integer band range")
    if (lower, upper) != (-1, -1) and (
            lower != 1 or upper < 1 or (basis_num is not None and upper != basis_num)):
        raise ValueError("CUDA band structure requires the full band range [-1,-1] or [1,N]")


def validate_cuda_band_fermi_energy(fermi_energy):
    if (not isinstance(fermi_energy, Real) or isinstance(fermi_energy, bool)
            or not math.isfinite(fermi_energy)):
        raise ValueError("CUDA band structure requires a finite numeric Fermi energy; Auto is unsupported")


def validate_backend(backend, inputs, switches, *, basis_num=None):
    validate_backend_name(backend)
    if backend == "cpu":
        return
    requests = {name for name, active in switches.items() if active} - {"INPUT_PARAMETERS", "LATTICE"}
    if not requests:
        raise ValueError("CUDA requires at least one supported calculation block")
    unsupported = requests - {"OPTICAL_CONDUCTIVITY", "BAND_STRUCTURE"}
    if unsupported:
        raise ValueError(
            "CUDA request includes unsupported blocks: "
            + ", ".join(sorted(unsupported))
        )
    nspin = inputs["INPUT_PARAMETERS"]["nspin"]
    for name in requests:
        if name not in inputs:
            raise ValueError(f"CUDA request is missing parameters for {name}")
    if "BAND_STRUCTURE" in requests:
        band = inputs["BAND_STRUCTURE"]
        validate_cuda_band_request(
            nspin, wf_collect=band["wf_collect"], band_range=band["band_range"], basis_num=basis_num,
        )
        validate_cuda_band_fermi_energy(inputs["INPUT_PARAMETERS"].get("fermi_energy"))
    if "OPTICAL_CONDUCTIVITY" in requests:
        optical = inputs["OPTICAL_CONDUCTIVITY"]
        if nspin != 1 or optical["occ_band"] < 1 or optical["method"] != 1:
            raise ValueError(
                "CUDA requires nspin=1, positive fixed occ_band and method=1; "
                "no CPU or method fallback is permitted"
            )
