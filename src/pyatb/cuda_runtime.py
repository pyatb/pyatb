"""MPI control shared by CUDA consumers; numerical collectives stay separate."""

import sys

from mpi4py import MPI


def abort_if_rank_failed(comm, rank, size, operation, phase, error):
    """Abort rather than rendezvous: another rank may already be in a collective."""
    if size > 1:
        try:
            print(f"pyATB {operation} rank={rank} {phase}: {error}", file=sys.stderr, flush=True)
        finally:
            comm.Abort(1)


def select_cuda_device(native, comm, rank, size, operation):
    """Select one physical GPU per MPI rank, before any rank skips local work.

    The caller must invoke this on all ranks and abort peers on local failure.
    The native inventory describes what is visible after scheduler masking.
    """
    if not native.cuda_available():
        raise RuntimeError(f"CUDA {operation} was requested but pyATB was built without CUDA")

    local_rank, local_size = 0, 1
    if size > 1:
        node_comm = comm.Split_type(MPI.COMM_TYPE_SHARED, key=rank)
        try:
            local_rank, local_size = node_comm.Get_rank(), node_comm.Get_size()
        finally:
            node_comm.Free()

    inventory = native.cuda_device_inventory()
    if len(inventory) == 1:
        # A scheduler can mask each rank to a different GPU numbered zero.
        selected = inventory[0]
    elif len(inventory) >= local_size:
        selected = inventory[local_rank]
    else:
        raise RuntimeError(
            f"CUDA {operation} has {len(inventory)} visible devices for {local_size} local ranks"
        )
    device, uuid = selected["visible_device"], selected["uuid"]
    if not uuid:
        raise RuntimeError(f"CUDA {operation} could not identify the physical GPU UUID")
    if size > 1:
        uuids = comm.allgather(uuid)
        if len(set(uuids)) != size:
            raise RuntimeError(f"CUDA {operation} ranks mapped to a duplicate physical GPU UUID: {uuids}")
    return device, uuid
