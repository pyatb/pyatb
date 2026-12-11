"""Native wheel tests. Run with ``pytest --noconftest`` on a compute node.

Set PYATB_TEST_CUDA_BINDING=cpu for the default build or cuda for the
CUDA-enabled build. No fake pybind or MPI modules are allowed here.
"""

from importlib.machinery import EXTENSION_SUFFIXES
import os
import re

import numpy as np
import pytest
from scipy.sparse import csc_matrix


BUILD = os.environ.get("PYATB_TEST_CUDA_BINDING")
pytestmark = pytest.mark.skipif(BUILD not in {"cpu", "cuda"}, reason="requires native wheel")
KPOINTS = np.array([[0., 0., 0.], [.137, .246, .179]])
N_FREQ = 31


def solver():
    from pyatb import interface_python as native

    assert native.__file__.endswith(tuple(EXTENSION_SUFFIXES))
    return native.interface_python(1.0, np.diag([3., 4., 5.]))


def model():
    # [R][packed upper], n=2. Include overlap and nonzero r to exercise
    # conversion of the real native dense/CSC matrices into the CUDA model.
    coords = np.array([[0., 0., 0.], [1., 1., 0.], [-1., -1., 0.]])
    h = np.array([[-1., .2, 2.], [.05, -.01, .07], [.05, .02, .07]], complex)
    s = np.array([[1., .1, 1.], [.02, .001, -.01], [.02, -.002, -.01]], complex)
    r = [np.array([[0., p, .1], [.01, .03, -.02], [.01, .01, -.02]], complex)
         for p in (.2, -.15, .33)]
    return coords, h, s, r


def hsr(obj, sparse=False, h_scale=1.):
    coords, h, s, _ = model()
    if sparse:
        obj.set_HSR_sparse(len(coords), coords, 2, csc_matrix(h * h_scale), csc_matrix(s))
    else:
        obj.set_HSR(len(coords), coords, 2, h * h_scale, s)


def rr(obj, sparse=False):
    *_, r = model()
    if sparse:
        obj.set_rR_sparse(*(csc_matrix(a) for a in r))
    else:
        obj.set_rR(*r)


def begin(obj, **overrides):
    request = {"device": 0, "nspin": 1, "occupied": 1, "total_k_weight": 2.,
               "omega_num": N_FREQ, "start": .125, "domega": .2, "eta": .15,
               "static_only": False}
    request.update(overrides)
    return obj.cuda_begin_response(**request)


def reference(obj, static=False, *, omega_num=N_FREQ):
    if static:
        expected = np.zeros(9, dtype=np.float64)
        obj.get_static_dielectric_function_by_kubo(1, 1, False, 0., KPOINTS, 2, expected)
        return {"static_chi": expected}
    sigma = np.zeros((9, omega_num), dtype=np.complex128)
    chi = np.zeros_like(sigma)
    obj.get_optical_conductivity_by_kubo(1, omega_num, .2, .125, .15, 1, False, 0., KPOINTS,
                                        2, 1, sigma, chi)
    return {"sigma": sigma, "chi": chi}


def response(obj, static=False, *, omega_num=N_FREQ):
    begin(obj, static_only=static, omega_num=omega_num)
    obj.cuda_accumulate(KPOINTS[:1])
    obj.cuda_accumulate(KPOINTS[1:])
    got = obj.cuda_finish()
    expected = reference(obj, static, omega_num=omega_num)
    assert got.keys() == expected.keys()
    for name in expected:
        assert got[name].shape == expected[name].shape
        assert got[name].dtype == expected[name].dtype
        np.testing.assert_allclose(got[name], expected[name], atol=2e-10, rtol=5e-11)
    return got


def test_capability_and_default_cpu_abi():
    obj = solver()
    assert obj.cuda_available() is (BUILD == "cuda")
    hsr(obj)
    rr(obj)
    expected = reference(obj)
    assert np.isfinite(expected["sigma"]).all()
    assert np.any(abs(expected["sigma"]) > 0.)
    if BUILD == "cpu":
        assert obj.cuda_device_count() == 0
        with pytest.raises(RuntimeError, match="not built with CUDA"):
            begin(obj)
        # The old CPU-only getter still exposes a mutable reference.
        hr = obj.get_HR()
        hr[0, 0] = 0.25
        assert obj.get_HR()[0, 0] == 0.25
    else:
        inventory = obj.cuda_device_inventory()
        assert len(inventory) == obj.cuda_device_count() >= 1
        uuids = [entry["uuid"] for entry in inventory]
        assert len(uuids) == len(set(uuids))
        assert re.fullmatch(r"GPU-[0-9a-f-]{36}", uuids[0])


@pytest.mark.skipif(BUILD != "cuda", reason="requires CUDA-enabled native wheel")
def test_dense_sparse_generations_and_reused_workspace():
    obj = solver()
    hsr(obj, sparse=True)
    rr(obj, sparse=True)
    first = response(obj)
    assert obj.cuda_diagnostics()["model_uploads"] == 1
    assert obj.cuda_diagnostics()["host_layout"] == "csc_to_dense_packed"
    response(obj, static=True)
    again = response(obj)
    np.testing.assert_array_equal(again["sigma"], first["sigma"])
    assert obj.cuda_diagnostics()["model_uploads"] == 1
    assert obj.cuda_diagnostics()["accumulated_k_points"] == len(KPOINTS)
    assert obj.cuda_diagnostics()["device_uuid"] == obj.cuda_device_inventory()[0]["uuid"]

    hsr(obj, h_scale=1.05)
    # A complete rR for the old generation cannot silently be used.
    with pytest.raises(RuntimeError, match="HSR.+rR|rR.+HSR"):
        begin(obj)
    with pytest.raises(ValueError, match="layout"):
        rr(obj, sparse=True)
    rr(obj)
    changed = response(obj)
    assert not np.allclose(changed["sigma"], first["sigma"])
    assert obj.cuda_diagnostics()["host_layout"] == "dense_packed"
    assert obj.cuda_diagnostics()["model_uploads"] == 2


@pytest.mark.skipif(BUILD != "cuda", reason="requires CUDA-enabled native wheel")
def test_explicit_failures_are_not_partial_or_silent_cpu_responses():
    obj = solver()
    hsr(obj)
    rr(obj)
    for params, msg in [
        ({"nspin": 4}, "nspin"), ({"method": 0}, "method"),
        ({"use_fermi": True}, "fixed"), ({"occupied": -1}, "fixed"),
    ]:
        with pytest.raises(ValueError, match=msg):
            begin(obj, **params)
    assert obj.cuda_diagnostics()["model_uploads"] == 0
    begin(obj)
    with pytest.raises(RuntimeError, match="active"):
        hsr(obj)
    with pytest.raises(RuntimeError, match="active"):
        rr(obj)
    with pytest.raises(RuntimeError, match="active"):
        obj.get_HR()

    # Validate mid-batch errors cannot expose a partial response via finish.
    k_bad = KPOINTS.copy()
    k_bad[1, 0] = np.nan
    with pytest.raises(RuntimeError, match="batch row 1"):
        obj.cuda_accumulate(k_bad)
    with pytest.raises(RuntimeError, match="active"):
        obj.cuda_finish()
    obj.cuda_abort_response()
    response(obj)

    begin(obj)
    obj.cuda_abort_response()
    obj.cuda_abort_response()
    with pytest.raises(RuntimeError, match="active"):
        obj.cuda_finish()
    response(obj)


@pytest.mark.skipif(BUILD != "cuda", reason="requires CUDA-enabled native wheel")
def test_legacy_cpu_mutable_alias_cannot_invalidate_cuda_snapshot():
    obj = solver()
    hsr(obj)
    rr(obj)
    hr_np_view = obj.get_HR()
    hr_np_view[0, 0] = -.8
    assert obj.get_HR()[0, 0] == -.8
    with pytest.raises(RuntimeError, match="mutable.*view"):
        begin(obj)


@pytest.mark.skipif(BUILD != "cuda", reason="requires CUDA-enabled native wheel")
def test_sparse_updates_require_complete_model_and_cannot_mutate_active_snapshot():
    obj = solver()
    hsr(obj, sparse=True)
    rr(obj, sparse=True)
    _, h, s, r = model()
    begin(obj)
    for method, args in (
        (obj.update_HR_sparse, (csc_matrix(h),)),
        (obj.update_SR_sparse, (csc_matrix(s),)),
        (obj.update_rR_sparse, (0, csc_matrix(r[0]))),
    ):
        with pytest.raises(RuntimeError, match="active"):
            method(*args)
    obj.cuda_accumulate(KPOINTS)
    original = obj.cuda_finish()["sigma"]

    obj.update_HR_sparse(csc_matrix(h * 1.05))
    obj.update_rR_sparse(0, csc_matrix(r[0]))
    with pytest.raises(RuntimeError, match="HSR.+rR"):
        begin(obj)
    rr(obj, sparse=True)
    assert not np.allclose(response(obj)["sigma"], original)
    assert obj.cuda_diagnostics()["model_uploads"] == 2


@pytest.mark.skipif(BUILD != "cuda", reason="requires CUDA-enabled native wheel")
@pytest.mark.parametrize(("requested", "grid_and_implementation"), [
    (None, [(3000, "direct"), (3001, "preweighted")]),
    ("auto", [(3001, "preweighted"), (3000, "direct")]),
    ("direct", [(3001, "direct")]),
    ("preweighted", [(N_FREQ, "preweighted")]),
])
def test_response_implementation_diagnostic_matches_request(monkeypatch, requested,
                                                            grid_and_implementation):
    key = "PYATB_CUDA_RESPONSE_IMPL"
    if requested is None:
        monkeypatch.delenv(key, raising=False)
    else:
        monkeypatch.setenv(key, requested)
    obj = solver()
    hsr(obj)
    rr(obj)
    for omega_num, implementation in grid_and_implementation:
        response(obj, omega_num=omega_num)
        assert obj.cuda_diagnostics()["response_impl"] == implementation
    response(obj, static=True)
    assert obj.cuda_diagnostics()["response_impl"] == "direct"
    assert obj.cuda_diagnostics()["model_uploads"] == 1


@pytest.mark.skipif(BUILD != "cuda", reason="requires CUDA-enabled native wheel")
def test_opt_in_debug_eigenpair_buffers_match_native_h_s_and_residual(monkeypatch):
    monkeypatch.delenv("PYATB_CUDA_PROFILE", raising=False)
    monkeypatch.delenv("PYATB_CUDA_DEBUG", raising=False)
    normal = solver()
    hsr(normal)
    rr(normal)
    begin(normal)
    normal.cuda_accumulate(KPOINTS)
    normal.cuda_finish()
    with pytest.raises(RuntimeError, match="PYATB_CUDA_DEBUG=1"):
        normal.cuda_debug_eigenpairs()

    monkeypatch.setenv("PYATB_CUDA_DEBUG", "1")
    obj = solver()
    hsr(obj, sparse=True)
    rr(obj, sparse=True)
    begin(obj)
    obj.cuda_accumulate(KPOINTS)
    with pytest.raises(RuntimeError, match="finished response"):
        obj.cuda_debug_eigenpairs()
    obj.cuda_finish()
    pair = obj.cuda_debug_eigenpairs()
    np.testing.assert_array_equal(pair["k_direct"], KPOINTS[-1])
    h, s, c, energies = (pair[key] for key in ("h", "s", "c", "energies"))
    h_ref = np.zeros((1, 2, 2), dtype=np.complex128)
    s_ref = np.zeros_like(h_ref)
    obj.get_Hk(KPOINTS[-1:], h_ref)
    obj.get_Sk(KPOINTS[-1:], s_ref)
    np.testing.assert_allclose(h, h_ref[0], rtol=0, atol=2e-14)
    np.testing.assert_allclose(s, s_ref[0], rtol=0, atol=2e-14)
    np.testing.assert_allclose(h @ c, (s @ c) * energies, rtol=0, atol=3e-13)
    np.testing.assert_allclose(c.conj().T @ s @ c, np.eye(2), rtol=0, atol=3e-13)


@pytest.mark.skipif(BUILD != "cuda", reason="requires CUDA-enabled native wheel")
def test_two_lane_binding_empty_batch_merge_and_rebind(monkeypatch):
    monkeypatch.setenv("PYATB_CUDA_K_LANES", "1")
    monkeypatch.delenv("PYATB_CUDA_PROFILE", raising=False)
    monkeypatch.delenv("PYATB_CUDA_DEBUG", raising=False)
    monkeypatch.setenv("PYATB_CUDA_RESPONSE_IMPL", "auto")
    nw = 3001
    one = solver()
    hsr(one, sparse=True)
    rr(one, sparse=True)
    ref = response(one, omega_num=nw)
    d1 = one.cuda_diagnostics()

    monkeypatch.setenv("PYATB_CUDA_K_LANES", "2")
    two = solver()
    hsr(two, sparse=True)
    rr(two, sparse=True)
    begin(two, omega_num=nw)
    two.cuda_accumulate(KPOINTS[:0])
    got = two.cuda_finish()
    assert np.count_nonzero(got["sigma"]) == np.count_nonzero(got["chi"]) == 0
    empty = two.cuda_diagnostics()
    assert empty["k_lanes"] == 2 and empty["lane_k_points"] == (0, 0)
    assert empty["model_uploads"] == 1 and empty["d2h_copies"] == 2

    begin(two, omega_num=nw)
    two.cuda_accumulate(KPOINTS)
    got = two.cuda_finish()
    for name, atol in [("sigma", 1e-8), ("chi", 1e-12)]:
        for get in (np.real, np.imag):
            np.testing.assert_allclose(get(got[name]), get(ref[name]), atol=atol, rtol=5e-11)
    d2 = two.cuda_diagnostics()
    assert d2["lane_k_points"] == (1, 1) and d2["accumulated_k_points"] == 2
    assert d2["admitted_pairs"] == d1["admitted_pairs"]
    assert d2["h2d_bytes"] == d1["h2d_bytes"] and d2["h2d_copies"] == d1["h2d_copies"] == 7
    assert d2["d2h_copies"] == empty["d2h_copies"] + d1["d2h_copies"]
    assert d2["workspace_bytes"] == 2 * d1["workspace_bytes"]
    assert d2["stage_time_scope"] == "sum_of_lane_device_events"
    assert d2["response_impl"] == "preweighted"

    # A failed rebind must not retain the preceding visible-device snapshot.
    with pytest.raises(ValueError, match="device.*visible"):
        begin(two, device=two.cuda_device_count(), omega_num=nw)
    begin(two, omega_num=nw)
    two.cuda_accumulate(KPOINTS)
    again = two.cuda_finish()
    for name in got:
        np.testing.assert_array_equal(again[name], got[name])
    assert two.cuda_diagnostics()["model_uploads"] == 1


@pytest.mark.skipif(BUILD != "cuda", reason="requires CUDA-enabled native wheel")
def test_two_lane_binding_earliest_failure_and_unsupported_modes(monkeypatch):
    monkeypatch.setenv("PYATB_CUDA_K_LANES", "3")
    monkeypatch.delenv("PYATB_CUDA_PROFILE", raising=False)
    monkeypatch.delenv("PYATB_CUDA_DEBUG", raising=False)
    obj = solver()
    hsr(obj)
    rr(obj)
    with pytest.raises(ValueError, match="PYATB_CUDA_K_LANES"):
        begin(obj, omega_num=3001)
    monkeypatch.setenv("PYATB_CUDA_K_LANES", "2")
    monkeypatch.setenv("PYATB_CUDA_DEBUG", "1")
    with pytest.raises(ValueError, match="debug"):
        begin(obj, omega_num=3001)
    monkeypatch.delenv("PYATB_CUDA_DEBUG")
    with pytest.raises(ValueError, match="long dynamic"):
        begin(obj, static_only=True, omega_num=3001)
    with pytest.raises(ValueError, match="long dynamic"):
        begin(obj, omega_num=3000)
    assert obj.cuda_diagnostics()["model_uploads"] == 0
    begin(obj, omega_num=3001)
    k = np.concatenate((KPOINTS, KPOINTS))
    k[1, 0] = k[2, 0] = np.nan
    with pytest.raises(RuntimeError, match=r"batch row 1:.*finite"):
        obj.cuda_accumulate(k)
    with pytest.raises(RuntimeError, match="no active"):
        obj.cuda_finish()
    begin(obj, omega_num=3001)
    obj.cuda_accumulate(KPOINTS)
    assert np.isfinite(obj.cuda_finish()["sigma"]).all()
    assert obj.cuda_diagnostics()["k_lanes"] == 2

    # Invalid configuration must not destroy the last valid native session.
    monkeypatch.setenv("PYATB_CUDA_K_LANES", "invalid")
    with pytest.raises(ValueError, match="PYATB_CUDA_K_LANES"):
        begin(obj, omega_num=3001)
    assert obj.cuda_diagnostics()["k_lanes"] == 2
    monkeypatch.setenv("PYATB_CUDA_K_LANES", "1")
    begin(obj)
    obj.cuda_accumulate(KPOINTS)
    obj.cuda_finish()
    assert obj.cuda_diagnostics()["k_lanes"] == 1
