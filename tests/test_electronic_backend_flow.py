"""Frontend dispatch tests; a fake native object is not GPU numerical evidence."""

from importlib import import_module
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from pyatb.io.backend import validate_backend
from pyatb.tb.solver import solver
from pyatb.tb.tb import tb


def band_input(*, nspin=1, wf_collect=0, band_range=(-1, -1), fermi_energy=0.0):
    return {
        "INPUT_PARAMETERS": {"nspin": nspin, "fermi_energy": fermi_energy},
        "BAND_STRUCTURE": {"wf_collect": wf_collect, "band_range": np.array(band_range)},
    }


@pytest.mark.parametrize("window", [(-1, -1), (1, 4)])
def test_cli_accepts_supported_band_request_before_basis_is_known(window):
    validate_backend("cuda", band_input(band_range=window), {"BAND_STRUCTURE": True})


def test_explicit_band_window_is_checked_against_loaded_basis():
    inputs = band_input(band_range=(1, 3))
    with pytest.raises(ValueError, match="full band range"):
        validate_backend("cuda", inputs, {"BAND_STRUCTURE": True}, basis_num=4)


def test_cli_accepts_mixed_request_only_when_each_block_is_supported():
    inputs = band_input()
    inputs["OPTICAL_CONDUCTIVITY"] = {"occ_band": 2, "method": 1}
    switches = {"BAND_STRUCTURE": True, "OPTICAL_CONDUCTIVITY": True}
    validate_backend("cuda", inputs, switches)
    inputs["BAND_STRUCTURE"]["wf_collect"] = 1
    with pytest.raises(ValueError, match="values.only"):
        validate_backend("cuda", inputs, switches)


@pytest.mark.parametrize(("overrides", "reason"), [
    ({"nspin": 4}, "nspin=1"),
    ({"nspin": 2}, "nspin=1"),
    ({"wf_collect": 1}, "values.only"),
    ({"band_range": (2, 4)}, "full"),
    ({"band_range": (1, -1)}, "full"),
    ({"fermi_energy": "Auto"}, "Fermi"),
    ({"fermi_energy": np.nan}, "Fermi"),
])
def test_cli_rejects_unsupported_band_request_without_model(overrides, reason):
    with pytest.raises(ValueError, match=reason):
        validate_backend("cuda", band_input(**overrides), {"BAND_STRUCTURE": True})


def test_cli_rejects_implicit_fermi_calculation_before_matrix_reading(monkeypatch):
    monkeypatch.setenv("PYATB_SKIP_RUNTIME_INIT", "1")
    monkeypatch.setenv("PYATB_BACKEND", "cuda")
    main = import_module("pyatb.main")
    inputs = band_input(fermi_energy="Auto")
    switches = {"BAND_STRUCTURE": True, "FERMI_ENERGY": True}
    monkeypatch.setattr(main, "read_input", lambda path: (inputs, switches, False))

    def not_reached(*args, **kwargs):
        pytest.fail("unsupported CUDA request reached model creation or matrix reading")

    monkeypatch.setattr(main, "tb", not_reached)
    monkeypatch.setattr(main, "abacus_readHR", not_reached)
    with pytest.raises(ValueError, match="FERMI_ENERGY|Fermi"):
        main._main()


class NativeRecorder:
    def __init__(self):
        self.calls = []

    def set_HSR(self, r_num, coordinates, basis_num, hr, sr):
        pass

    def diago_H_eigenvaluesOnly(self, k, out):
        self.calls.append(("cpu",))
        out[:] = np.arange(out.shape[1])

    def cuda_eigenvalues_batch(self, k, *, device, nspin):
        self.calls.append(("cuda", k.copy(), device, nspin))
        return k[:, :1] + np.arange(4, dtype=np.float64)

    def cuda_eigenvalues_diagnostics(self):
        return {"solver_mode": "novector"}

    def cuda_available(self):
        return True

    def cuda_device_inventory(self):
        return [{"visible_device": 0, "uuid": "GPU-fake"}]


def attach_hs_only(wrapper):
    recorder = NativeRecorder()
    wrapper.tb_solver = recorder
    wrapper.set_HSR(1, np.zeros((1, 3), dtype=np.int32), 4,
                    np.empty((1, 10), dtype=np.complex128),
                    np.empty((1, 10), dtype=np.complex128))
    return recorder


def test_cpu_two_argument_solver_preserves_default_call(monkeypatch):
    # Existing callers that explicitly request no new backend remain CPU.
    monkeypatch.setenv("PYATB_BACKEND", "cuda")
    wrapper = solver(1.0, np.eye(3))
    native = attach_hs_only(wrapper)
    np.testing.assert_array_equal(wrapper.diago_H_eigenvaluesOnly(np.zeros((1, 3))),
                                  np.arange(4)[None, :])
    assert native.calls == [("cpu",)]


@pytest.mark.parametrize("full_window", [False, True])
@pytest.mark.parametrize("empty", [False, True])
def test_values_only_routes_to_native_with_real_spin_context(full_window, empty):
    wrapper = tb(1, 1.0, np.eye(3)).tb_solver
    native = attach_hs_only(wrapper)
    k = np.array([[0.4, 0.2, 0.1], [0.1, -0.2, 0.0], [0.4, 0.2, 0.1]])
    if empty:
        k = k[:0]
    if full_window:
        got = wrapper.diago_H_eigenvaluesOnly_range(k, 1, 4, backend="cuda", device=2)
    else:
        got = wrapper.diago_H_eigenvaluesOnly(k, backend="cuda", device=2)
    assert got.shape == (len(k), 4) and got.dtype == np.float64
    np.testing.assert_array_equal(got, k[:, :1] + np.arange(4, dtype=np.float64))
    name, seen, device, nspin = native.calls[0]
    assert (name, device, nspin) == ("cuda", 2, 1)
    assert len(native.calls) == 1
    np.testing.assert_array_equal(seen, k)


@pytest.mark.parametrize(("kind", "reason"), [
    ("vectors", "values.only"),
    ("vectors_range", "values.only"),
    ("partial", "full"),
    ("spin", "nspin=1"),
    ("missing_spin", "nspin"),
    ("missing_device", "device"),
    ("range_sentinel", "counting from 1"),
])
def test_direct_solver_does_not_fall_back_to_cpu(kind, reason):
    if kind == "missing_spin":
        wrapper = solver(1.0, np.eye(3))
    else:
        wrapper = tb(4 if kind == "spin" else 1, 1.0, np.eye(3)).tb_solver
    native = attach_hs_only(wrapper)
    k = np.zeros((1, 3))
    kwargs = {"backend": "cuda", "device": 0} if kind != "missing_device" else {"backend": "cuda"}
    with pytest.raises(ValueError, match=reason):
        if kind == "vectors":
            wrapper.diago_H(k, **kwargs)
        elif kind == "vectors_range":
            wrapper.diago_H_range(k, 1, 4, **kwargs)
        elif kind == "partial":
            wrapper.diago_H_eigenvaluesOnly_range(k, 1, 3, **kwargs)
        elif kind == "range_sentinel":
            wrapper.diago_H_eigenvaluesOnly_range(k, -1, -1, **kwargs)
        else:
            wrapper.diago_H_eigenvaluesOnly(k, **kwargs)
    assert native.calls == []


@pytest.mark.parametrize("backend", ["cpu", "cuda"])
def test_band_consumer_keeps_input_order_and_output_contract(backend, monkeypatch, tmp_path):
    band = import_module("pyatb.fermi.band_structure")
    monkeypatch.setattr(band, "OUTPUT_PATH", str(tmp_path))
    monkeypatch.setattr(band, "RUNNING_LOG", str(tmp_path / "running.log"))
    monkeypatch.setattr(band, "SIZE", 1)
    monkeypatch.setattr(band, "RANK", 0)
    monkeypatch.setattr(band, "COMM", SimpleNamespace(
        Barrier=lambda: None, reduce=lambda value, **kwargs: value, gather=lambda value, root: [value],
    ))
    # CPU stays CPU even when the CLI selector is present in the environment.
    monkeypatch.setenv("PYATB_BACKEND", "cuda")
    model = tb(1, 1.0, np.eye(3), max_kpoint_num=2)
    native = attach_hs_only(model.tb_solver)
    model.basis_num = model.tb_solver.basis_num
    task = band.Band_Structure(model, wf_collect=False, backend=backend)
    k = np.array([[0.4, 0.2, 0.1], [0.1, -0.2, 0.0], [0.4, 0.2, 0.1]])
    assert task.calculate_band_structure(fermi_energy=0.0, kpoint_mode="direct", band_range=(1, 4),
                                         kpoint_direct_coor=k) is None

    out = tmp_path / "Band_Structure"
    expected = {"kpt.dat", "band.dat", "band_info.dat"}
    if backend == "cuda":
        expected.add("complete.json")
    assert {path.name for path in out.iterdir()} == expected
    np.testing.assert_array_equal(np.loadtxt(out / "kpt.dat"), k)
    if backend == "cuda":
        assert [row[0] for row in native.calls] == ["cuda", "cuda"]
        assert all(row[2:] == (0, 1) for row in native.calls)
        np.testing.assert_array_equal(np.concatenate([row[1] for row in native.calls]), k)
        np.testing.assert_allclose(np.loadtxt(out / "band.dat"), k[:, :1] + np.arange(4))
        assert (tmp_path / "running.log").read_text().count(" >> band cuda device : 0 GPU-fake\n") == 1
    else:
        assert native.calls == [("cpu",), ("cpu",)]
        np.testing.assert_array_equal(np.loadtxt(out / "band.dat"), np.tile(np.arange(4), (len(k), 1)))


def test_empty_band_rank_joins_device_initialization_before_gather(monkeypatch, tmp_path):
    band = import_module("pyatb.fermi.band_structure")
    cuda_control = import_module("pyatb.cuda_runtime")
    monkeypatch.setattr(band, "OUTPUT_PATH", str(tmp_path))
    monkeypatch.setattr(band, "RUNNING_LOG", str(tmp_path / "running-1.log"))
    monkeypatch.setattr(band, "SIZE", 2)
    monkeypatch.setattr(band, "RANK", 1)
    monkeypatch.setattr(cuda_control, "MPI", SimpleNamespace(COMM_TYPE_SHARED=1))
    calls = []

    def split(shared, key):
        assert (shared, key) == (1, 1)
        calls.append("split")
        return SimpleNamespace(Get_rank=lambda: 1, Get_size=lambda: 2, Free=lambda: None)

    def allgather(uuid):
        if uuid == "cuda" or isinstance(uuid, tuple):
            calls.append("request")
            return [uuid, uuid]
        assert uuid == "GPU-fake"
        calls.append("uuid")
        return ["GPU-other", uuid]

    def collect(value, *, root):
        indices, eig = value
        assert root == 0
        assert indices.shape == (0,) and indices.dtype == np.int64
        assert eig.shape == (0, 4) and eig.dtype == np.float64
        calls.append("results")

    monkeypatch.setattr(band, "COMM", SimpleNamespace(
        Barrier=lambda: None, Split_type=split, allgather=allgather, gather=collect,
    ))
    model = tb(1, 1.0, np.eye(3))
    native = attach_hs_only(model.tb_solver)
    model.basis_num = model.tb_solver.basis_num
    task = band.Band_Structure(model, backend="cuda")
    task.calculate_band_structure(fermi_energy=0.0, kpoint_mode="direct", band_range=(-1, -1),
                                  kpoint_direct_coor=np.zeros((1, 3)))
    assert calls == ["request", "request", "split", "uuid", "results"]
    assert native.calls == []
    assert "local_kpoints=0" in (tmp_path / "running-1.log").read_text()
    assert not list(tmp_path.glob("*Band_Structure*"))


def mock_band_world(monkeypatch, tmp_path, *, ranks, gather):
    band = import_module("pyatb.fermi.band_structure")
    monkeypatch.setattr(band, "OUTPUT_PATH", str(tmp_path))
    monkeypatch.setattr(band, "RUNNING_LOG", str(tmp_path / "running.log"))
    monkeypatch.setattr(band, "RANK", 0)
    monkeypatch.setattr(band, "SIZE", ranks)
    monkeypatch.setattr(band, "COMM", SimpleNamespace(
        Barrier=lambda: None, gather=gather, reduce=lambda value, **kwargs: value,
        allgather=lambda value: [value] * ranks,
    ))
    model = tb(1, 1.0, np.eye(3), max_kpoint_num=3)
    native = attach_hs_only(model.tb_solver)
    model.basis_num = model.tb_solver.basis_num
    return band, model, native


def calculate_direct(task, k):
    return task.calculate_band_structure(
        fermi_energy=0.0, kpoint_mode="direct", band_range=(-1, -1), kpoint_direct_coor=k,
    )


def test_cuda_failed_late_batch_never_publishes_final_band_output(monkeypatch, tmp_path):
    band, model, native = mock_band_world(monkeypatch, tmp_path, ranks=1, gather=lambda value, root: [value])
    task = band.Band_Structure(model, backend="cuda")
    original = native.cuda_eigenvalues_batch

    def fail_second(k, **kwargs):
        if native.calls:
            raise RuntimeError("second batch failed")
        return original(k, **kwargs)

    monkeypatch.setattr(native, "cuda_eigenvalues_batch", fail_second)
    with pytest.raises(RuntimeError, match="second batch failed"):
        calculate_direct(task, np.zeros((4, 3)))
    assert len(native.calls) == 1
    assert not (tmp_path / "Band_Structure").exists()
    pending, = tmp_path.glob(".Band_Structure-*")
    assert np.loadtxt(pending / "band.dat").shape == (3, 4)
    assert not (pending / "complete.json").exists()


def test_cuda_does_not_remove_existing_final_band_output(monkeypatch, tmp_path):
    band, model, native = mock_band_world(monkeypatch, tmp_path, ranks=1, gather=lambda value, root: [value])
    final = tmp_path / "Band_Structure"
    final.mkdir()
    sentinel = final / "band.dat"
    sentinel.write_bytes(b"existing output\n")
    task = band.Band_Structure(model, backend="cuda")
    with pytest.raises(FileExistsError, match="Band_Structure"):
        calculate_direct(task, np.zeros((1, 3)))
    assert sentinel.read_bytes() == b"existing output\n"
    assert not native.calls


@pytest.mark.parametrize("duplicate_index", [False, True])
def test_cuda_gather_covers_global_indices_and_preserves_repeat_coordinates(
    duplicate_index, monkeypatch, tmp_path,
):
    k = np.array([[0.40, 0.2, 0.1], [0.10, -0.2, 0.0], [0.40, 0.2, 0.1],
                  [0.79, 0.0, 0.1], [0.22, 0.3, 0.4], [0.34, 0.2, 0.1], [0.22, 0.3, 0.4]])
    final = tmp_path / "Band_Structure"
    batches = []
    gathered = []

    class PeerAborted(Exception):
        pass

    def abort(code):
        assert code == 1
        raise PeerAborted

    def gather(value, *, root):
        local, eig = value
        assert root == 0 and not final.exists()
        offset = 3 * len(gathered)
        indices = np.arange(offset, min(offset + 3, len(k)), dtype=np.int64)
        np.testing.assert_array_equal(local, indices[indices % 2 == 0])
        peer = indices[indices % 2 == 1]
        peer_values = k[peer, :1] + np.arange(4)
        gathered.append((local, eig))
        if duplicate_index and offset == 3:
            peer[0] = local[0]  # Right total length, but a missing/duplicated index.
        # Deliberately not in input order. The gather's indices determine order.
        return [(peer[::-1], peer_values[::-1]), (local[::-1], eig[::-1])]

    band, model, native = mock_band_world(monkeypatch, tmp_path, ranks=2, gather=gather)
    selected = []

    def select(_native, _comm, rank, size, _operation):
        selected.append((rank, size))
        return 0, "GPU-fake"

    monkeypatch.setattr(band, "select_cuda_device", select)
    band.COMM.Abort = abort
    task = band.Band_Structure(model, backend="cuda")
    write = task.print_data

    def record_write(**kwargs):
        batches.append(task.eig.copy())
        assert not final.exists()
        return write(**kwargs)

    monkeypatch.setattr(task, "print_data", record_write)
    if duplicate_index:
        with pytest.raises(PeerAborted) as info:
            calculate_direct(task, k)
        assert "exactly once" in str(info.value.__context__)
        assert not final.exists()
        assert len(batches) == 1
        return

    calculate_direct(task, k)
    assert selected == [(0, 2)]
    assert len(gathered) == len(batches) == len(native.calls) == 3
    np.testing.assert_array_equal(np.concatenate(batches), k[:, :1] + np.arange(4))
    np.testing.assert_array_equal(np.loadtxt(final / "kpt.dat"), k)
    np.testing.assert_allclose(np.loadtxt(final / "band.dat"), k[:, :1] + np.arange(4))
    assert not list(tmp_path.glob(".Band_Structure-*"))
    assert json.loads((final / "complete.json").read_text()) == {
        "schema_version": 1, "complete": True, "backend": "cuda", "total_kpoints": 7,
        "basis_num": 4, "mpi_ranks": 2, "kpoint_mode": "direct",
    }
    log = (tmp_path / "running.log").read_text()
    assert "local_kpoints=4" in log and "mpi_gather_payload_bytes=160" in log


@pytest.mark.parametrize("plot_succeeded", [False, True])
def test_cuda_line_plot_is_part_of_atomic_publication(plot_succeeded, monkeypatch, tmp_path):
    subprocess = import_module("subprocess")
    band, model, _ = mock_band_world(monkeypatch, tmp_path, ranks=1, gather=lambda value, root: [value])
    final = tmp_path / "Band_Structure"

    def render(argv, *, cwd, **kwargs):
        stage = Path(cwd)
        assert not final.exists() and not (stage / "complete.json").exists()
        assert (stage / argv[-1]).is_file()
        assert (stage / "band_info.dat").is_file()
        if plot_succeeded:
            (stage / "band.pdf").write_bytes(b"fake plot artifact")
        return SimpleNamespace(returncode=0 if plot_succeeded else 1, stderr="plot failed")

    monkeypatch.setattr(subprocess, "run", render)
    task = band.Band_Structure(model, backend="cuda")
    kwargs = dict(fermi_energy=0.0, kpoint_mode="line", band_range=(-1, -1),
                  high_symmetry_kpoint=np.array([[0., 0., 0.], [0.4, 0., 0.]]),
                  kpoint_num_in_line=np.array([2, 0]), kpoint_label=np.array(["G", "X"]))
    if not plot_succeeded:
        with pytest.raises(RuntimeError, match="plot failed"):
            task.calculate_band_structure(**kwargs)
        assert not final.exists()
        return

    task.calculate_band_structure(**kwargs)
    assert {path.name for path in final.iterdir()} == {
        "kpt.dat", "band.dat", "band_info.dat", "complete.json", "plot_band.py", "band.pdf",
        "high_symmetry_kpoint.dat", "x_coor_array.dat",
    }
