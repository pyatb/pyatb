"""Rank-local CUDA optical response and one final host MPI reduction."""

import re
import time

import numpy as np

from pyatb.cuda_runtime import abort_if_rank_failed, select_cuda_device


def rank_failure(comm, rank, size, phase, error):
    """Stop peers even if some have already entered a collective.

    There is no in-loop error collective: a rank with no more k points
    may already be waiting in Reduce when another rank's device fails.
    The single-process API raises the original error instead.
    """
    abort_if_rank_failed(comm, rank, size, "optical", phase, error)


def _require_tensor(values, dtype, shape, name):
    if not isinstance(values, np.ndarray) or values.dtype != dtype or values.shape != shape:
        raise RuntimeError(f"CUDA optical {name} does not have native shape {shape} and dtype {dtype}")
    return values


def run_cuda_response(native, comm, mpi_sum, rank, size, k_generator, *,
                      nspin, occupied, use_fermi, method, omega_num,
                      start, domega, eta, static_only, log_selection, diagnostic=None):
    """Accumulate distinct k points on each device, without per-batch collectives.

    The grid order stays that of the native k generator. Each rank owns one
    continuous interval in the full grid, even when Python batches are smaller
    than the rank count. A rank with no points still contributes a zero tensor.
    """
    phase = "device preflight"
    try:
        if nspin != 1 or use_fermi or occupied < 1 or not (static_only or method == 1):
            raise ValueError("CUDA optical response requires nspin=1, fixed occupations and dynamic method=1")
        total = int(k_generator.total_kpoint_num)
        if total < 1 or k_generator.max_kpoint_num < 1:
            raise ValueError("CUDA optical response requires a positive k grid and batch size")

        if diagnostic is not None:
            started = time.perf_counter()
        device, uuid = select_cuda_device(native, comm, rank, size, "optical response")
        if diagnostic is not None:
            diagnostic["seconds"]["device_preflight"] = time.perf_counter() - started
            diagnostic.update(visible_device=device, device_uuid=uuid, total_kpoints=total)
        phase = f"device={device} uuid={uuid} begin_response"
        if diagnostic is not None:
            started = time.perf_counter()
        native.cuda_begin_response(device, nspin, int(occupied), float(total),
                                   int(omega_num), float(start), float(domega), float(eta),
                                   bool(static_only), int(method), bool(use_fermi))
        if diagnostic is not None:
            diagnostic["seconds"]["begin_response"] = time.perf_counter() - started

        quotient, remainder = divmod(total, size)
        first = rank * quotient + min(rank, remainder)
        stop = first + quotient + int(rank < remainder)
        if diagnostic is not None:
            diagnostic.update(k_index_start=first, k_index_stop=stop)
            diagnostic["seconds"]["device_accumulate"] = 0.0
        offset = 0
        if first < stop:
            for batch in k_generator:
                left, right = max(first, offset), min(stop, offset + len(batch))
                if left < right:
                    phase = f"device={device} uuid={uuid} k_indices=[{left},{right})"
                    if diagnostic is not None:
                        started = time.perf_counter()
                    try:
                        native.cuda_accumulate(batch[left - offset:right - offset])
                    except Exception as exc:
                        match = re.search(r"\bCUDA optical batch row (\d+):", str(exc))
                        if match:
                            phase += f" k_index={left + int(match[1])}"
                        raise
                    if diagnostic is not None:
                        diagnostic["local_kpoints"] += right - left
                        diagnostic["seconds"]["device_accumulate"] += time.perf_counter() - started
                offset += len(batch)
                if offset >= stop:
                    break
            if offset < stop:
                raise RuntimeError("CUDA optical k generator ended before the assigned interval")

        phase = f"device={device} uuid={uuid} finish"
        if diagnostic is not None:
            started = time.perf_counter()
        response = native.cuda_finish()
        if diagnostic is not None:
            diagnostic["seconds"]["finish"] = time.perf_counter() - started
        phase = f"device={device} uuid={uuid} response metadata"
        # This is a host-side snapshot; it does not enable profiling or download
        # device data. Automatic selection can differ from the requested mode.
        details = native.cuda_diagnostics()
        if details.get("device_uuid") != uuid or details.get("visible_device") != device:
            raise RuntimeError("CUDA optical response device differs from checked inventory")
        implementation = details.get("response_impl")
        if implementation not in ("direct", "preweighted"):
            raise RuntimeError("CUDA optical response did not report its implementation")
        k_lanes = details.get("k_lanes")
        if type(k_lanes) is not int or k_lanes not in (1, 2):
            raise RuntimeError("CUDA optical response did not report a valid k lane count")
        log_selection(device, uuid, implementation, k_lanes)
        if diagnostic is not None:
            diagnostic["native"] = details
        if static_only:
            values = np.ascontiguousarray(
                _require_tensor(response["static_chi"], np.dtype("float64"), (9,), "static_chi")
            )
        else:
            shape = (9, omega_num)
            values = np.stack((
                _require_tensor(response["sigma"], np.dtype("complex128"), shape, "sigma"),
                _require_tensor(response["chi"], np.dtype("complex128"), shape, "chi"),
            ))
            values = np.ascontiguousarray(values)
        phase = f"device={device} uuid={uuid} final spectrum reduction"
        result = np.empty_like(values) if rank == 0 else None
        if diagnostic is not None:
            started = time.perf_counter()
        comm.Reduce(values, result, op=mpi_sum, root=0)
        if diagnostic is not None:
            diagnostic["seconds"]["mpi_reduce"] = time.perf_counter() - started
        return result
    except Exception as exc:
        rank_failure(comm, rank, size, phase, exc)
        # Restore an object that can be reused after a failed single-rank solve.
        try:
            native.cuda_abort_response()
        except (AttributeError, RuntimeError):
            pass
        raise
