"""Installed-wheel contract. Required mode: PYATB_TEST_ELECTRONIC_NATIVE=cpu|cuda.

Run explicitly with ``pytest --noconftest``. The repository-wide test suite
uses a dummy extension and must never be credited for this contract.
"""

import hashlib
from importlib.machinery import EXTENSION_SUFFIXES
import os
from pathlib import Path
import re
import sys

import numpy as np
import pytest
from scipy.linalg import eigh
from scipy.sparse import csc_matrix


BUILD = os.environ.get("PYATB_TEST_ELECTRONIC_NATIVE")
# The CPU wheel exercises both its legacy solver and the explicit CUDA
# refusal. Device numerical tests require the CUDA wheel.
if BUILD is None:
    pytest.skip("only for the installed-wheel contract; select its explicit mode",
                allow_module_level=True)
if BUILD not in {"cpu", "cuda"}:
    raise ValueError("PYATB_TEST_ELECTRONIC_NATIVE must be cpu or cuda")

K_POINTS = np.array([[.137, .246, .179], [0., 0., 0.],
                     [.331, -.219, .283], [.137, .246, .179]])
CELL = np.array([[3., 0., 0.], [.233, 2.8, 0.], [.531, .316, 4.]])
# Fixed before the CUDA candidate: 3x3, O(eV), near-identity SPD model with
# eigenvalue uncertainty near float64 rounding, no tolerance on row order.
ATOL_EV = 2e-12
RTOL = 1e-12


@pytest.fixture(scope="module")
def installed():
    from mpi4py import MPI
    from pyatb import interface_python as module

    path = Path(module.__file__).resolve(strict=True)
    assert path.name.endswith(tuple(EXTENSION_SUFFIXES)), "must import the compiled installed extension"
    assert path.is_relative_to(Path(sys.prefix).resolve()), "extension is not in the requested wheel environment"
    assert getattr(MPI, "__file__", None)
    assert MPI.COMM_WORLD.Get_size() == 1, "run one real MPI process"
    expected = os.environ["PYATB_TEST_ELECTRONIC_EXTENSION_SHA256"]
    assert re.fullmatch(r"[a-f0-9]{64}", expected), "explicit wheel-extension hash required"
    with path.open("rb") as file:
        assert hashlib.file_digest(file, "sha256").hexdigest() == expected
    solver = module.interface_python(1., CELL.copy())
    assert solver.cuda_available() is (BUILD == "cuda"), "wrong installed CPU/CUDA build"
    if BUILD == "cuda":
        inventory = solver.cuda_device_inventory()
        assert len(inventory) == solver.cuda_device_count() >= 1, "real CUDA device required"
        assert re.fullmatch(r"GPU-[0-9a-f-]{36}", inventory[0]["uuid"])
        assert inventory[0]["visible_device"] == 0
    else:
        assert solver.cuda_device_count() == 0
    print(f"NATIVE_ELECTRONIC_PREFLIGHT_OK build={BUILD} extension_sha256={expected}"
          f" device={inventory[0]['uuid'] if BUILD == 'cuda' else 'none'}")
    return module


def new_solver(installed):
    return installed.interface_python(1., CELL.copy())


def general_model():
    """Complex upper-triangle packed H/S with general k and nonorthogonal S."""
    r = np.array([[0., 0., 0.], [1., -1., 1.], [-1., 1., -1.]])
    h = np.array([[-1.3, .21+.09j, .12-.065j, .41, -.22+.13j, 2.37],
                  [.08, -.04+.08j, .025j, -.08, .13-.08j, .12],
                  [.08, .02+.03j, -.14j, -.08, -.025-.01j, .12]], dtype=np.complex128)
    s = np.array([[1.12, .07+.03j, .045, 1.2, -.09+.02j, 1.35],
                  [.02, .007, -.009j, -.012, .01, -.03],
                  [.02, .016j, .016, -.012, .014j, -.03]], dtype=np.complex128)
    return r, h, s, 3


def set_hs(obj, model, sparse=False):
    r, h, s, basis = model
    if sparse:
        obj.set_HSR_sparse(len(r), r.copy(), basis, csc_matrix(h), csc_matrix(s))
    else:
        obj.set_HSR(len(r), r.copy(), basis, h.copy(), s.copy())


def independent_values(model, points):
    """Reconstruct H(k)/S(k) independently of native assembly and diagonalize."""
    r, h, s, basis = model
    tri = np.triu_indices(basis)
    result = []
    for k in points:
        phase = np.exp(2j * np.pi * (r @ k))
        matrices = []
        for packed in (h, s):
            upper = np.zeros((basis, basis), dtype=np.complex128)
            upper[tri] = phase @ packed
            m = np.triu(upper, 1)
            matrices.append(m + m.conj().T + np.diag(upper.diagonal().real))
        result.append(eigh(*matrices, eigvals_only=True, driver="gvd"))
    return np.array(result, dtype=np.float64).reshape(len(points), basis)


def legacy_values(obj, points, basis):
    out = np.full((len(points), basis), np.nan, dtype=np.float64)
    obj.diago_H_eigenvaluesOnly(points, out)
    return out


def candidate_call(obj):
    # A dedicated, exact RED marker: preflight, model setup and CPU oracle
    # must have succeeded before this assertion in the handshake test.
    method = getattr(obj, "cuda_eigenvalues_batch", None)
    assert callable(method), "S08_RED_EXPECTED_MISSING_CUDA_EIGENVALUES_BATCH"
    return method


def gpu_values(obj, points, *, nspin=1):
    return candidate_call(obj)(points, device=0, nspin=nspin)


def assert_values(got, expected):
    assert isinstance(got, np.ndarray)
    assert got.shape == expected.shape and got.dtype == np.dtype("float64")
    assert np.isfinite(got).all()
    np.testing.assert_allclose(got, expected, atol=ATOL_EV, rtol=RTOL)


def diagnostics(obj):
    return obj.cuda_eigenvalues_diagnostics()


def hs_receipt(receipt, *, count, basis=3, uploads=1):
    assert receipt["solver_mode"] == ("novector" if count else "none")
    assert receipt["evaluated_kpoints"] == count
    assert receipt["model_uploads"] == uploads
    assert receipt["position_uploads"] == 0
    assert receipt["optical_scratch_bytes"] == 0
    assert set(receipt["model_fields"]) == ({"h", "s"} if uploads else set())
    # Check the useful energy payload, not library status or transfer geometry.
    assert receipt["result_d2h_bytes"] == count * basis * np.dtype("float64").itemsize
    if count:
        assert receipt["visible_device"] == 0


def test_legacy_cpu_native_hs_only(installed):
    """Must pass on both old and new installs, without any r setters."""
    obj = new_solver(installed)
    model = general_model()
    set_hs(obj, model)
    expected = independent_values(model, K_POINTS)
    assert not np.allclose(expected[0], expected[1])  # discriminates reordering
    assert_values(legacy_values(obj, K_POINTS, 3), expected)
    assert_values(legacy_values(obj, K_POINTS[:0], 3), np.empty((0, 3)))


def test_native_m1_hs_only_handshake(installed):
    """Both wheel variants preserve CPU energies and report their CUDA capability."""
    obj = new_solver(installed)
    model = general_model()
    set_hs(obj, model, sparse=True)
    expected = independent_values(model, K_POINTS)
    assert_values(legacy_values(obj, K_POINTS, 3), expected)
    if BUILD == "cpu":
        with pytest.raises(RuntimeError, match=r"(?i)not built with CUDA"):
            gpu_values(obj, K_POINTS)
        with pytest.raises(RuntimeError, match=r"(?i)not built with CUDA"):
            diagnostics(obj)
    else:
        actual = gpu_values(obj, K_POINTS)
        assert_values(actual, expected)
        np.testing.assert_allclose(actual[3], actual[0], atol=ATOL_EV, rtol=RTOL)
        receipt = diagnostics(obj)
        hs_receipt(receipt, count=4)
        assert receipt["device_uuid"] == obj.cuda_device_inventory()[0]["uuid"]


@pytest.mark.skipif(BUILD != "cuda", reason="requires CUDA-enabled native wheel")
def test_cuda_crossing_and_exact_degeneracy_without_occupation(installed):
    # Two decoupled levels cross at kx=1/4. H/S are Hermitian and SPD
    # respectively; k=(1/4,0,0) has degenerate zero eigenvalues up to IEEE cos.
    obj = new_solver(installed)
    r = np.array([[0., 0., 0.], [1., 0., 0.], [-1., 0., 0.]])
    h = np.array([[0., 0., 0.], [.5, 0., -.5], [.5, 0., -.5]], dtype=np.complex128)
    s = np.array([[1., .17, 1.3], [0., 0., 0.], [0., 0., 0.]], dtype=np.complex128)
    points = np.array([[.48, 0., 0.], [.25, 0., 0.], [.05, 0., 0.]])
    set_hs(obj, (r, h, s, 2))
    expected = independent_values((r, h, s, 2), points)
    np.testing.assert_allclose(expected[1], [0., 0.], atol=1e-15, rtol=0.)
    assert expected[0, 0] < 0 < expected[0, 1]
    assert expected[2, 0] < 0 < expected[2, 1]
    assert_values(gpu_values(obj, points), expected)
    hs_receipt(diagnostics(obj), count=3, basis=2)

    # Exactly degenerate all-zero H (not just near-degenerate) with the
    # same nonorthogonal positive S. No occupied-to-empty gap exists.
    set_hs(obj, (r, np.zeros_like(h), s, 2))
    assert_values(gpu_values(obj, points), np.zeros((3, 2)))
    hs_receipt(diagnostics(obj), count=3, basis=2, uploads=2)


@pytest.mark.skipif(BUILD != "cuda", reason="requires CUDA-enabled native wheel")
def test_cuda_empty_repeated_batches_and_model_generations(installed):
    obj = new_solver(installed)
    model = general_model()
    set_hs(obj, model)
    assert_values(gpu_values(obj, K_POINTS[:0]), np.empty((0, 3)))
    initial = diagnostics(obj)
    hs_receipt(initial, count=0, uploads=0)
    assert initial["h2d_bytes"] == initial["workspace_bytes"] == 0

    first = gpu_values(obj, K_POINTS[::2])
    assert_values(first, independent_values(model, K_POINTS[::2]))
    hs_receipt(diagnostics(obj), count=2)
    assert_values(gpu_values(obj, K_POINTS[:0]), np.empty((0, 3)))
    hs_receipt(diagnostics(obj), count=0)

    # Reject a malformed setter proposing both a different R count and N.
    # The former model and its warm device allocation stay valid.
    with pytest.raises((ValueError, RuntimeError), match=r"(?i)shape|dimension|packed|HSR"):
        obj.set_HSR(1, np.zeros((1, 3)), 4,
                    np.zeros((1, 9), dtype=complex), np.zeros((1, 10), dtype=complex))
    rows = np.array([3, 1, 0])
    assert_values(gpu_values(obj, K_POINTS[rows]), independent_values(model, K_POINTS[rows]))
    hs_receipt(diagnostics(obj), count=3)

    replacement = (np.zeros((1, 3)), np.array([[-2., .04j, 4.]], complex),
                   np.array([[1., .07, 1.]], complex), 2)
    set_hs(obj, replacement, sparse=True)
    assert_values(gpu_values(obj, K_POINTS), independent_values(replacement, K_POINTS))
    hs_receipt(diagnostics(obj), count=4, uploads=2, basis=2)


@pytest.mark.skipif(BUILD != "cuda", reason="requires CUDA-enabled native wheel")
def test_cuda_explicit_eligibility_and_failure_recovers(installed):
    obj = new_solver(installed)
    call = candidate_call(obj)
    with pytest.raises((RuntimeError, ValueError), match=r"(?i)H/S|HSR|model"):
        call(K_POINTS, device=0, nspin=1)
    # S(\Gamma)>0; S((1/2,0,0)) has one negative diagonal.
    r = np.array([[0., 0., 0.], [1., 0., 0.], [-1., 0., 0.]])
    h = np.array([[-1., .09j, 2.], [0., 0., 0.], [0., 0., 0.]], dtype=np.complex128)
    s = np.array([[.3, 0., 1.], [.23, 0., 0.], [.23, 0., 0.]], dtype=np.complex128)
    model = r, h, s, 2
    set_hs(obj, model)
    with pytest.raises(TypeError, match="nspin"):
        call(K_POINTS, device=0)
    for nspin in (0, 2, 4):
        with pytest.raises((ValueError, RuntimeError), match=r"(?i)nspin|spin"):
            call(K_POINTS, device=0, nspin=nspin)
    with pytest.raises((ValueError, RuntimeError), match=r"(?i)device|ordinal"):
        call(K_POINTS, device=-1, nspin=1)
    with pytest.raises((ValueError, RuntimeError), match=r"(?i)shape|column|K.3"):
        gpu_values(obj, np.ones((2, 2)))
    with pytest.raises((ValueError, RuntimeError), match=r"(?i)finite|nan"):
        gpu_values(obj, np.array([[0., 0., 0.], [0., np.nan, 0.]]))
    good = np.array([[0., 0., 0.]])
    assert_values(gpu_values(obj, good), independent_values(model, good))
    hs_receipt(diagnostics(obj), count=1, basis=2)
    with pytest.raises(ValueError, match="shape"):
        gpu_values(obj, np.ones((2, 2)))
    rejected = diagnostics(obj)
    assert rejected["solver_mode"] == "none"
    assert rejected["evaluated_kpoints"] == rejected["result_d2h_bytes"] == 0
    marker = object()
    result = marker
    with pytest.raises(RuntimeError, match=r"(?i)positive def|non.?SPD|solver|devinfo") as failure:
        result = gpu_values(obj, np.array([[0., 0., 0.], [.5, 0., 0.]]))
    assert result is marker, "a later solve failure must not publish the valid earlier row"
    assert re.search(r"(?i)\b(?:row|index|k(?: point)?)\s*[=#:]?\s*1\b", str(failure.value))
    # Recovery may legally rebuild a failed execution context; a second
    # successful request should then reuse the recovered generation.
    assert_values(gpu_values(obj, good), independent_values(model, good))
    recovered_uploads = diagnostics(obj)["model_uploads"]
    assert recovered_uploads >= 1
    hs_receipt(diagnostics(obj), count=1, basis=2, uploads=recovered_uploads)
    assert_values(gpu_values(obj, good), independent_values(model, good))
    hs_receipt(diagnostics(obj), count=1, basis=2, uploads=recovered_uploads)


@pytest.mark.skipif(BUILD != "cuda", reason="requires CUDA-enabled native wheel")
def test_cuda_rejects_legacy_writable_view_even_for_hs(installed):
    obj = new_solver(installed)
    set_hs(obj, general_model())
    h = obj.get_HR()
    h[0, 0] = -5.
    assert obj.get_HR()[0, 0] == -5.
    with pytest.raises((ValueError, RuntimeError), match=r"(?i)mutable|writable|view"):
        gpu_values(obj, K_POINTS)
