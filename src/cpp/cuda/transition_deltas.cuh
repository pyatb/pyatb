#ifndef PYATB_CUDA_TRANSITION_DELTAS_CUH
#define PYATB_CUDA_TRANSITION_DELTAS_CUH

#include <cuda_runtime.h>

#include <cstddef>

namespace pyatb::cuda_optics::detail {

using PairCount = unsigned long long;

// Zero is a safe sentinel: the full-spectrum solve and gap check guarantee
// that every occupied-to-empty energy difference is strictly negative.
// Caller launches 1D blocks that contain only full warps.
static __global__ void transition_deltas(std::size_t pairs, int nocc, const double* energies,
                                         bool dynamic, double cutoff, double* delta, PairCount* admitted)
{
    for (std::size_t base = blockIdx.x * blockDim.x; base < pairs; base += gridDim.x * blockDim.x) {
        const std::size_t p = base + threadIdx.x;
        bool keep = false;
        if (p < pairs) {
            const double d = energies[p % nocc] - energies[nocc + p / nocc];
            keep = !dynamic || !(fabs(d) > cutoff);
            delta[p] = keep ? d : 0.0;
        }
        const int count = __popc(__ballot_sync(0xffffffff, keep));
        if (threadIdx.x % warpSize == 0 && count) atomicAdd(admitted, static_cast<PairCount>(count));
    }
}

} // namespace pyatb::cuda_optics::detail

#endif
