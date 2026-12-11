"""Exercise Python coordination and output contracts with process-local stand-ins."""

import json
from types import SimpleNamespace

import numpy as np
import pytest

from pyatb.berry import optical_conductivity as oc
from pyatb.berry import cuda_response


class LocalComm:
    def __init__(self, rank, size):
        self.rank = rank
        self.size = size
        self.freed = False

    def Get_rank(self):
        return self.rank

    def Get_size(self):
        return self.size

    def Free(self):
        self.freed = True


class GroupAborted(Exception):
    pass


class Comm:
    def __init__(self, rank=0, size=1, local_rank=0, local_size=None):
        self.rank = rank
        self.size = size
        self.local = LocalComm(local_rank, size if local_size is None else local_size)
        self.reductions = []
        self.barriers = 0
        self.collectives = []
        self.duplicate = False
        self.peer_response = 0

    def Get_rank(self):
        return self.rank

    def Get_size(self):
        return self.size

    def Split_type(self, split_type, key):
        assert split_type == self.COMM_TYPE_SHARED and key == self.rank
        return self.local

    def allgather(self, uuid):
        self.collectives.append("allgather")
        if isinstance(uuid, tuple):
            return [uuid] * self.size
        peers = [f"GPU-peer-{rank}" for rank in range(self.size)]
        peers[self.rank] = uuid
        if self.duplicate:
            peers[(self.rank + 1) % self.size] = uuid
        return peers

    def Reduce(self, values, result, op, root):
        assert op == oc.op_sum and root == 0
        self.reductions.append(values.copy())
        if self.rank == root:
            result[:] = values + self.peer_response
        else:
            assert result is None

    def Barrier(self):
        self.barriers += 1
        self.collectives.append("barrier")

    def reduce(self, values, op, root):
        assert op == oc.op_sum and root == 0
        return values + self.peer_response if self.rank == root else None

    def Abort(self, code):
        raise GroupAborted(code)


class Native:
    def __init__(self, visible=1):
        self.visible = visible
        self.events = []
        self.calls = []
        self.error = False
        self.response_impl = "direct"
        self.k_lanes = 1
        self.diagnostic_calls = 0

    def cuda_available(self):
        return True

    def cuda_device_inventory(self):
        return [{"visible_device": i, "uuid": f"GPU-{i}"} for i in range(self.visible)]

    def cuda_begin_response(self, device, nspin, occupied, total_k_weight, omega_num,
                            start, domega, eta, static_only, method=1, use_fermi=False):
        self.events.append("begin")
        self.device, self.static_only, self.frequencies = device, static_only, omega_num
        self.calls.clear()
        self.request = (nspin, occupied, total_k_weight, start, domega, eta, method, use_fermi)

    def cuda_accumulate(self, batch):
        self.events.append("accumulate")
        if self.error:
            raise RuntimeError("CUDA optical batch row 1: solver failed")
        self.calls.append(batch.copy())

    def cuda_finish(self):
        self.events.append("finish")
        n = sum(len(batch) for batch in self.calls)
        if self.static_only:
            return {"static_chi": np.full(9, n / 8, dtype=np.float64)}
        sigma = np.full((9, self.frequencies), n * (1 + 2j), dtype=np.complex128)
        return {"sigma": sigma, "chi": sigma / 8}

    def cuda_diagnostics(self):
        self.diagnostic_calls += 1
        return {"visible_device": self.device, "device_uuid": f"GPU-{self.device}",
                "response_impl": self.response_impl, "k_lanes": self.k_lanes,
                "model_uploads": 1, "workspace_bytes": 1024}

    def cuda_abort_response(self):
        self.events.append("abort")


@pytest.fixture
def setup_optical(tmp_path, monkeypatch):
    counter = 0

    def setup(comm, native, nspin=1, batch=3, backend="cuda", cpu_wrapper=None):
        nonlocal counter
        counter += 1
        root = tmp_path / str(counter)
        root.mkdir()
        if backend is None:
            monkeypatch.delenv("PYATB_BACKEND", raising=False)
        else:
            monkeypatch.setenv("PYATB_BACKEND", backend)
        monkeypatch.delenv("PYATB_FP64_OUTPUT_PATH", raising=False)
        monkeypatch.delenv("PYATB_OPTICAL_DIAGNOSTICS_DIR", raising=False)
        monkeypatch.setattr(oc, "COMM", comm)
        monkeypatch.setattr(oc, "SIZE", comm.size)
        monkeypatch.setattr(oc, "RANK", comm.rank)
        monkeypatch.setattr(oc, "RUNNING_LOG", str(root / "running.log"))
        monkeypatch.setattr(oc, "OUTPUT_PATH", str(root))
        if comm.size > 1:
            # pytest's project conftest substitutes MPI only for unit tests.
            from pyatb import cuda_runtime
            monkeypatch.setattr(cuda_runtime, "MPI", SimpleNamespace(COMM_TYPE_SHARED=1))
            comm.COMM_TYPE_SHARED = 1
        tb = SimpleNamespace(
            nspin=nspin, max_kpoint_num=batch,
            tb_solver=cpu_wrapper if cpu_wrapper is not None else SimpleNamespace(tb_solver=native),
        )
        return oc.Optical_Conductivity(tb), root

    return setup


def params(points=100, static=False, occupied=2, method=1):
    return dict(occ_band=occupied, omega=[0.0, 0.25], domega=.125, eta=.1,
                grid=[1, 1, points], method=method, static_dielectric_only=static)


@pytest.mark.parametrize("rank, actual, lanes", [(0, "preweighted", 2), (1, "direct", 1)])
def test_native_implementation_and_lanes_are_logged_without_diagnostics(
    setup_optical, monkeypatch, rank, actual, lanes
):
    comm, native = Comm(rank, 2, local_rank=rank), Native(2)
    native.response_impl = actual
    native.k_lanes = lanes
    response, root = setup_optical(comm, native)
    monkeypatch.setenv("PYATB_CUDA_RESPONSE_IMPL", "auto")
    # The stand-in deliberately reports a different value than the selector;
    # verify that the normal log reports native metadata rather than the env.
    monkeypatch.setenv("PYATB_CUDA_K_LANES", str(3 - lanes))
    response.calculate_optical_conductivity(**params(points=2))
    text = (root / "running.log").read_text()
    selection = [line.strip() for line in text.splitlines()
                 if "optical cuda response implementation" in line]
    assert selection == [f">> optical cuda response implementation : {actual}"]
    assert [line.strip() for line in text.splitlines() if "optical cuda k lanes" in line] == [
        f">> optical cuda k lanes : {lanes}"
    ]
    assert native.diagnostic_calls == 1
    assert not list(root.glob("optical-rank-*.json"))
    assert not list(root.glob("*.npz"))


@pytest.mark.parametrize("invalid", [None, 0, 3, True, 2.0, "2"])
def test_missing_or_invalid_native_lane_count_fails_before_reduction(setup_optical, invalid):
    comm, native = Comm(), Native()
    valid_diagnostics = native.cuda_diagnostics

    def malformed_diagnostics():
        details = valid_diagnostics()
        if invalid is None:
            del details["k_lanes"]
        else:
            details["k_lanes"] = invalid
        return details

    native.cuda_diagnostics = malformed_diagnostics
    response, root = setup_optical(comm, native)
    with pytest.raises(RuntimeError, match="CUDA optical response did not report a valid k lane count"):
        response.calculate_optical_conductivity(**params(points=1))
    assert not comm.reductions
    assert "optical cuda k lanes" not in (root / "running.log").read_text()
    assert native.events[-2:] == ["finish", "abort"]


def test_global_k_interval_keeps_balance_across_small_batches(setup_optical):
    all_points = []
    for rank in range(4):
        comm, native = Comm(rank, 4, local_rank=rank), Native(4)
        response, _ = setup_optical(comm, native)
        response.calculate_optical_conductivity(**params())
        assert native.device == rank
        assert comm.local.freed
        assert native.events.count("begin") == native.events.count("finish") == 1
        assert native.request[2] == 100
        assert comm.barriers == 0
        assert len(comm.reductions) == 1
        points = np.concatenate(native.calls)
        assert points.shape == (25, 3)
        all_points.extend(points[:, 2])
    np.testing.assert_array_equal(all_points, np.arange(100) / 100)


def test_empty_rank_finishes_zero_without_spurious_accumulation(setup_optical):
    comm, native = Comm(3, 4, local_rank=3), Native()
    response, root = setup_optical(comm, native)
    assert response.calculate_optical_conductivity(**params(points=2)) is None
    assert native.device == 0
    assert native.events == ["begin", "finish"]
    assert len(comm.reductions) == 1
    np.testing.assert_array_equal(comm.reductions[0], 0)
    text = (root / "running.log").read_text()
    assert text.count(">> optical cuda response implementation : direct\n") == 1
    assert text.count(">> optical cuda k lanes : 1\n") == 1


@pytest.mark.parametrize("static", [False, True])
def test_identity_is_added_after_reduction_and_fp64_keeps_chi(
    setup_optical, monkeypatch, static
):
    comm, native = Comm(), Native()
    response, root = setup_optical(comm, native, batch=1)
    comm.peer_response = 0.25  # Make a separate nonzero contribution visible.
    artifact = root / "optics-fp64.npz"
    monkeypatch.setenv("PYATB_FP64_OUTPUT_PATH", str(artifact))
    monkeypatch.setenv("PYATB_OPTICAL_DIAGNOSTICS_DIR", str(root))
    got = response.calculate_optical_conductivity(**params(points=2, static=static))
    expected_identity = np.eye(3).ravel()
    with np.load(artifact) as fp64:
        assert fp64["backend"].item() == "cuda"
        if static:
            assert comm.reductions[0].shape == (9,)
            np.testing.assert_array_equal(comm.reductions[0], 0.25)
            np.testing.assert_array_equal(fp64["static_chi"], 0.5)
            np.testing.assert_array_equal(got, 0.5 + expected_identity)
            np.testing.assert_array_equal(fp64["static_epsilon"], got)
        else:
            assert comm.reductions[0].shape == (2, 9, 3)
            sigma, epsilon = got
            chi = (2 + 4j) / 8 + 0.25
            np.testing.assert_array_equal(comm.reductions[0][1], (2 + 4j) / 8)
            np.testing.assert_array_equal(fp64["chi"], chi)
            np.testing.assert_array_equal(fp64["sigma"], sigma)
            np.testing.assert_array_equal(fp64["epsilon"], epsilon)
            np.testing.assert_array_equal(epsilon, np.full((9, 3), chi) + expected_identity[:, None])
            np.testing.assert_array_equal(fp64["energy_ev"], [0.0, 0.125, 0.25])
    diagnostic = json.loads((root / "optical-rank-00000.json").read_text())
    assert diagnostic["backend"] == "cuda"
    assert diagnostic["local_kpoints"] == 2
    assert diagnostic["device_uuid"] == "GPU-0"
    assert diagnostic["native"]["model_uploads"] == 1
    assert diagnostic["native"]["k_lanes"] == 1


@pytest.mark.parametrize("override", [{"occupied": -1}, {"method": 0}])
def test_unsupported_cuda_request_never_starts_session(setup_optical, override):
    native = Native()
    response, _ = setup_optical(Comm(), native)
    with pytest.raises(ValueError, match="CUDA optical"):
        response.calculate_optical_conductivity(**params(**override))
    assert "begin" not in native.events


def test_duplicate_physical_gpu_rejected_before_upload(setup_optical, capsys):
    comm, native = Comm(1, 2, local_rank=1), Native()
    comm.duplicate = True
    response, _ = setup_optical(comm, native)
    with pytest.raises(GroupAborted):
        response.calculate_optical_conductivity(**params(points=2))
    assert "UUID" in capsys.readouterr().err
    assert "begin" not in native.events
    assert not comm.reductions


def test_failed_local_k_diagnoses_global_index_and_aborts_group(setup_optical, capsys):
    comm, native = Comm(1, 2, local_rank=1), Native(2)
    native.error = True
    response, root = setup_optical(comm, native, batch=9)
    with pytest.raises(GroupAborted):
        response.calculate_optical_conductivity(**params(points=8))
    error = capsys.readouterr().err
    assert "rank=1" in error and "GPU-1" in error and "k_index=5" in error
    assert native.events == ["begin", "accumulate"]
    assert not comm.reductions
    assert not (root / "Optical_Conductivity").exists()


def test_cpu_default_has_no_cuda_dependency_and_preserves_weak_chi(
    setup_optical, monkeypatch
):
    comm = Comm()
    chi = np.full((9, 3), np.finfo(float).eps / 8, dtype=np.complex128)
    sigma = np.arange(27).reshape(9, 3).astype(np.complex128)
    wrapper = SimpleNamespace(get_optical_conductivity=lambda *args: (sigma, chi))
    response, root = setup_optical(comm, Native(), backend=None, cpu_wrapper=wrapper)
    artifact = root / "cpu.npz"
    monkeypatch.setenv("PYATB_FP64_OUTPUT_PATH", str(artifact))
    actual_sigma, epsilon = response.calculate_optical_conductivity(**params(points=1))
    assert comm.barriers > 0  # Legacy orchestration remains the default.
    with np.load(artifact) as fp64:
        assert fp64["backend"].item() == "cpu"
        np.testing.assert_array_equal(fp64["sigma"], actual_sigma)
        np.testing.assert_array_equal(fp64["epsilon"], epsilon)
        np.testing.assert_array_equal(fp64["chi"], chi)
        # Subtracting identity after rounding would lose these diagonal values.
        assert epsilon[0, 0] == 1.0 and fp64["chi"][0, 0] != 0.0


@pytest.mark.parametrize("static", [False, True])
def test_cpu_native_failure_aborts_other_ranks_before_the_next_barrier(
    setup_optical, capsys, static
):
    def bad_s(*args):
        raise RuntimeError("S(k) not positive definite")

    comm = Comm(1, 2, local_rank=1)
    wrapper = SimpleNamespace(get_optical_conductivity=bad_s, get_static_dielectric_function=bad_s)
    response, _ = setup_optical(comm, Native(), backend="cpu", cpu_wrapper=wrapper)
    with pytest.raises(GroupAborted):
        response.calculate_optical_conductivity(**params(points=2, static=static))
    # Request agreement precedes the CPU entry and pre-batch barriers.
    assert comm.collectives == ["allgather", "barrier", "barrier"]
    error = capsys.readouterr().err
    assert "rank=1" in error and "CPU" in error and "k_indices=[1,2)" in error


def test_mpi_aborts_even_when_rank_diagnostic_cannot_be_written(monkeypatch):
    from pyatb import cuda_runtime

    def bad_stderr(*args, **kwargs):
        raise OSError("broken diagnostic stream")

    monkeypatch.setattr(cuda_runtime, "print", bad_stderr, raising=False)
    with pytest.raises(GroupAborted):
        cuda_response.rank_failure(Comm(1, 2), 1, 2, "accumulate", RuntimeError("bad overlap"))


@pytest.mark.parametrize("quantity", ["sigma", "chi", "static_chi"])
@pytest.mark.parametrize("size", [1, 2])
def test_nonfinite_cpu_reduction_stops_before_writing_optical_output(
    setup_optical, monkeypatch, capsys, quantity, size
):
    sigma = np.ones((9, 3), dtype=np.complex128)
    chi = np.ones((9, 3), dtype=np.complex128)
    static_chi = np.ones(9, dtype=np.float64)
    static = quantity == "static_chi"
    if static:
        static_chi[4] = np.nan
    else:
        (sigma if quantity == "sigma" else chi)[4, 0] = np.inf
    wrapper = SimpleNamespace(get_optical_conductivity=lambda *args: (sigma, chi),
                              get_static_dielectric_function=lambda *args: static_chi)
    comm = Comm(size=size)
    response, root = setup_optical(comm, Native(), backend="cpu", cpu_wrapper=wrapper)
    artifact = root / "cpu.npz"
    monkeypatch.setenv("PYATB_FP64_OUTPUT_PATH", str(artifact))

    if size == 1:
        with pytest.raises(RuntimeError, match=f"{quantity} contains nonfinite"):
            response.calculate_optical_conductivity(**params(points=2, static=static))
    else:
        with pytest.raises(GroupAborted):
            response.calculate_optical_conductivity(**params(points=2, static=static))
        error = capsys.readouterr().err
        assert "rank=0 output finalization" in error
        assert f"{quantity} contains nonfinite" in error
    assert not artifact.exists()
    assert not any((root / "Optical_Conductivity").iterdir())


def test_mpi_response_mismatch_aborts_before_backend_collectives(setup_optical, monkeypatch, capsys):
    comm = Comm(size=2)
    native = Native()
    response, _ = setup_optical(comm, native)
    monkeypatch.setattr(comm, "allgather", lambda request: [request, ("cpu", *request[1:])])
    with pytest.raises(GroupAborted):
        response.calculate_optical_conductivity(**params())
    assert "MPI ranks disagree on backend, grid or response parameters" in capsys.readouterr().err
    assert native.events == []
    assert comm.reductions == []



@pytest.mark.parametrize("target", ["directory", "fp64", "dangling-link"])
def test_cuda_rejects_existing_outputs_after_solving(setup_optical, monkeypatch, target):
    native = Native()
    response, root = setup_optical(Comm(), native)
    output = root / "Optical_Conductivity"
    fp64 = root / "response.npz"
    monkeypatch.setenv("PYATB_FP64_OUTPUT_PATH", str(fp64))
    if target == "directory":
        output.mkdir()
        old = output / "dielectric_function_real_part.dat"
    elif target == "fp64":
        old = fp64
    else:
        output.symlink_to(root / "missing", target_is_directory=True)
        old = None
    if old is not None:
        old.write_bytes(b"earlier result")

    expected = "FP64 output path" if target == "fp64" else "output directory"
    with pytest.raises(FileExistsError, match=f"CUDA optical {expected} already exists"):
        response.calculate_optical_conductivity(**params(points=1))
    assert native.events == ["begin", "accumulate", "finish"]
    if old is None:
        assert output.is_symlink()
    else:
        assert old.read_bytes() == b"earlier result"
    assert fp64.exists() is (target == "fp64")
    if target == "fp64":
        assert not output.exists()


def test_mpi_root_publication_conflict_aborts_group_and_keeps_spectrum(setup_optical, capsys):
    comm, native = Comm(0, 2), Native(2)
    response, root = setup_optical(comm, native)
    directory = root / "Optical_Conductivity"
    directory.mkdir()
    old = directory / "dielectric_function_real_part.dat"
    old.write_bytes(b"earlier result")
    with pytest.raises(GroupAborted):
        response.calculate_optical_conductivity(**params(points=2))
    assert len(comm.reductions) == 1
    assert old.read_bytes() == b"earlier result"
    assert "output finalization: CUDA optical output directory already exists" in capsys.readouterr().err


def test_cuda_solve_failure_keeps_same_output_targets(setup_optical, monkeypatch):
    native = Native()
    native.error = True
    response, root = setup_optical(Comm(), native)
    directory = root / "Optical_Conductivity"
    directory.mkdir()
    spectra = directory / "dielectric_function_real_part.dat"
    fp64 = root / "response.npz"
    for path in (spectra, fp64):
        path.write_bytes(b"earlier result")
    monkeypatch.setenv("PYATB_FP64_OUTPUT_PATH", str(fp64))
    with pytest.raises(RuntimeError, match="CUDA optical batch row"):
        response.calculate_optical_conductivity(**params(points=2))
    assert native.events == ["begin", "accumulate", "abort"]
    assert all(path.read_bytes() == b"earlier result" for path in (spectra, fp64))


def test_cuda_without_native_capability_keeps_existing_outputs(setup_optical, monkeypatch):
    native = Native()
    native.cuda_available = lambda: False
    response, root = setup_optical(Comm(), native)
    output = root / "Optical_Conductivity"
    output.mkdir()
    spectra = output / "dielectric_function_real_part.dat"
    fp64 = root / "response.npz"
    for path in (spectra, fp64):
        path.write_bytes(b"earlier result")
    monkeypatch.setenv("PYATB_FP64_OUTPUT_PATH", str(fp64))
    with pytest.raises(RuntimeError, match="built without CUDA"):
        response.calculate_optical_conductivity(**params(points=1))
    assert native.events == ["abort"]
    assert all(path.read_bytes() == b"earlier result" for path in (spectra, fp64))


def test_cuda_publishes_new_fp64_inside_new_output_directory(setup_optical, monkeypatch):
    response, root = setup_optical(Comm(), Native())
    output = root / "Optical_Conductivity"
    fp64 = output / "response.npz"
    monkeypatch.setenv("PYATB_FP64_OUTPUT_PATH", str(fp64))
    assert not output.exists()
    response.calculate_optical_conductivity(**params(points=1))
    with np.load(fp64) as spectra:
        assert spectra["backend"].item() == "cuda"
    assert (output / "dielectric_function_real_part.dat").exists()


@pytest.mark.parametrize("backend", ["cpu", "cuda"])
@pytest.mark.parametrize(("filename", "static"), [
    ("dielectric_function_real_part.dat", False),
    ("static_dielectric_function.dat", True),
    ("plot_optical.py", False),
])
def test_fp64_path_rejects_standard_output_names(
    setup_optical, monkeypatch, backend, filename, static
):
    wrapper = SimpleNamespace(
        get_optical_conductivity=lambda *args: (np.zeros((9, 3)), np.zeros((9, 3))),
        get_static_dielectric_function=lambda *args: np.zeros(9),
    )
    response, root = setup_optical(
        Comm(), Native(), backend=backend, cpu_wrapper=wrapper if backend == "cpu" else None
    )
    output = root / "Optical_Conductivity"
    path = output / filename
    monkeypatch.setenv("PYATB_FP64_OUTPUT_PATH", str(path))
    with pytest.raises(ValueError, match=r"PYATB_FP64_OUTPUT_PATH.*\.npz") as error:
        response.calculate_optical_conductivity(**params(points=1, static=static))
    assert str(path) in str(error.value)
    assert not list(output.glob("*"))
    if backend == "cuda":
        assert not output.exists()
