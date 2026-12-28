// The kernels of the common functionals, those of excgrid/vector/catalogue.inc, for one
// order of derivatives: one kernel evaluates the whole sum. The including file defines
// EXCGRID_ORDER and EXCGRID_LAUNCH, the name of the function.

#include "excgrid/vector/catalogue.hpp"
#include "functional_kernels.hpp"
#include "kernel_support.hpp"

#include <cuda_runtime.h>

namespace excgrid::device {

namespace {

template <int kOrder, bool kPolarized, class F>
__global__ void FunctionalKernel(const F functional, const FunctionalRequest request) {
    const std::size_t index = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;

    if (index >= request.count)
    {
        return;
    }

    PointValues point;
    ReadPoint(request, index, point);

    if (!AcceptPoint(request, index, point))
    {
        return;
    }

    constexpr int kColumns = vector::ColumnCount(vector::QuantityCount(F::kLevel, kPolarized), kOrder);
    double results[kColumns];
    EvaluatePoint<kOrder, kPolarized>(functional, point, results);

    for (int i = 0; i < kColumns; ++i)
    {
        if (request.columns[i] != nullptr)
        {
            request.columns[i][index] = results[i];
        }
    }

    WriteZeros(request, index);
}

} // namespace

bool EXCGRID_LAUNCH(int functional, bool isPolarized, const FunctionalRequest& request, void* stream) {
    const auto blocks = BlockCount(request.count);
    const auto cudaStream = static_cast<cudaStream_t>(stream);
    int index = 0;

#define EXCGRID_VECTOR_ENTRY(NAME, EXACT, ...)                                                     \
    if (index++ == functional)                                                                     \
    {                                                                                              \
        using namespace vector;                                                                    \
        const auto object = __VA_ARGS__;                                                           \
                                                                                                   \
        if (isPolarized)                                                                           \
        {                                                                                          \
            FunctionalKernel<EXCGRID_ORDER, true><<<blocks, kThreads, 0, cudaStream>>>(object,     \
                                                                                       request);   \
        } else                                                                                     \
        {                                                                                          \
            FunctionalKernel<EXCGRID_ORDER, false><<<blocks, kThreads, 0, cudaStream>>>(object,    \
                                                                                        request);  \
        }                                                                                          \
    }
#include "excgrid/vector/catalogue.inc"
#undef EXCGRID_VECTOR_ENTRY

    return cudaGetLastError() == cudaSuccess;
}

} // namespace excgrid::device
