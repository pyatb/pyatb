import pytest

from pyatb.io.backend import validate_backend


def inputs(nspin=1, occupied=2, method=1):
    return {
        "INPUT_PARAMETERS": {"nspin": nspin},
        "OPTICAL_CONDUCTIVITY": {"occ_band": occupied, "method": method},
    }


def test_cpu_does_not_restrict_legacy_calculations():
    validate_backend("cpu", {}, {"BAND_STRUCTURE": True, "COHP": True})


def test_explicit_cuda_accepts_its_supported_optical_contract():
    validate_backend("cuda", inputs(), {"OPTICAL_CONDUCTIVITY": True})


@pytest.mark.parametrize("parameters", [
    inputs(nspin=4), inputs(nspin=2), inputs(occupied=-1), inputs(occupied=0),
    inputs(method=0),
])
def test_cuda_rejects_unsupported_semantics(parameters):
    with pytest.raises(ValueError, match="no CPU or method fallback"):
        validate_backend("cuda", parameters, {"OPTICAL_CONDUCTIVITY": True})


@pytest.mark.parametrize(("switches", "reason"), [
    ({"OPTICAL_CONDUCTIVITY": True, "BAND_STRUCTURE": True}, "missing parameters for BAND_STRUCTURE"),
    ({"COHP": True}, "unsupported blocks: COHP"),
    ({}, "at least one supported calculation"),
])
def test_cuda_rejects_unsupported_or_incomplete_calculations_before_matrix_reading(switches, reason):
    with pytest.raises(ValueError, match=reason):
        validate_backend("cuda", inputs(), switches)


def test_invalid_backend_never_selects_cpu():
    with pytest.raises(ValueError, match="cpu or cuda"):
        validate_backend("automatic", inputs(), {"OPTICAL_CONDUCTIVITY": True})
