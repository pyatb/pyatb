// Exercise the actual pair-filter kernel without eigensolver rounding.
#include "transition_deltas.cuh"

#include <cmath>
#include <iostream>
#include <stdexcept>

using pyatb::cuda_optics::detail::PairCount;
using pyatb::cuda_optics::detail::transition_deltas;

void check(cudaError_t status)
{
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}

int main()
try {
    const double cut = 45.01;
    const double energies[4] = {0.0, std::nextafter(cut, 0.), cut, std::nextafter(cut, 100.)};
    double *e, *delta;
    PairCount* admitted;
    check(cudaMalloc(&e, sizeof(energies)));
    check(cudaMalloc(&delta, 3 * sizeof(double)));
    check(cudaMalloc(&admitted, sizeof(PairCount)));
    check(cudaMemcpy(e, energies, sizeof(energies), cudaMemcpyHostToDevice));
    for (bool dynamic : {true, false}) {
        check(cudaMemset(admitted, 0, sizeof(PairCount)));
        transition_deltas<<<1, 32>>>(3, 1, e, dynamic, cut, delta, admitted);
        check(cudaGetLastError());
        double result[3];
        PairCount count;
        check(cudaMemcpy(result, delta, sizeof(result), cudaMemcpyDeviceToHost));
        check(cudaMemcpy(&count, admitted, sizeof(count), cudaMemcpyDeviceToHost));
        if (result[0] != -energies[1] || result[1] != -energies[2] ||
            result[2] != (dynamic ? 0.0 : -energies[3]) || count != (dynamic ? 2u : 3u))
            throw std::runtime_error("unexpected cutoff boundary or static admission");
    }
    check(cudaFree(admitted));
    check(cudaFree(delta));
    check(cudaFree(e));
    std::cout << "cutoff: below/equal kept, above dynamic excluded, all static kept\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << "optical_cuda_cutoff_smoke: " << e.what() << '\n';
    return 1;
}
