// The kernels of all functionals for one order of derivatives. The including file
// defines EXCGRID_ORDER and EXCGRID_LAUNCH, the name of the function.

#include "functional_kernels.hpp"

#include "excgrid/vector/catalogue.hpp"

#include <cuda_runtime.h>

namespace excgrid::device {

namespace {

constexpr int kThreads = 256;

/// The check of EvaluatePointChecked, for one point.
__device__ KernelStatus CheckPoint(std::uint32_t mask, const double* v) noexcept {
    for (int i = 0; i < kMostInputs; ++i)
    {
        if (!(fabs(v[i]) <= 1.7976931348623157e308))
        {
            return KernelStatus::kRefusedOutOfDomain;
        }
    }

    if (v[0] < 0.0 || v[1] < 0.0)
    {
        return KernelStatus::kRefusedOutOfDomain;
    }

    constexpr std::uint32_t kGradients = 0b11100;

    if ((mask & kGradients) == 0)
    {
        return KernelStatus::kOk;
    }

    if ((mask & kGradients) != kGradients)
    {
        return KernelStatus::kRefusedUnsupportedCombination;
    }

    // As on the host: an underflowed square may be too small by a few subnormal steps.
    constexpr double kUnderflowAllowance = 8.0 * 4.9406564584124654e-324;
    constexpr double kGramTolerance = 64.0 * 2.2204460492503131e-16;

    if (v[2] < 0.0 || v[4] < 0.0 ||
        fabs(v[3]) > sqrt(v[2] + kUnderflowAllowance) * sqrt(v[4] + kUnderflowAllowance) *
                         (1.0 + kGramTolerance))
    {
        return KernelStatus::kRefusedOutOfDomain;
    }

    return KernelStatus::kOk;
}

template <int kOrder, bool kPolarized, class F>
__global__ void FunctionalKernel(const F functional, const FunctionalRequest request) {
    const std::size_t index = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;

    if (index >= request.count)
    {
        return;
    }

    double values[kMostInputs];
    const double* inputs[kMostInputs];

    for (int i = 0; i < kMostInputs; ++i)
    {
        values[i] = request.inputs[i] != nullptr ? request.inputs[i][index] : 0.0;
        inputs[i] = &values[i];
    }

    if (request.status != nullptr)
    {
        const KernelStatus status = CheckPoint(request.mask, values);
        request.status[index] = status;

        if (status != KernelStatus::kOk)
        {
            return;
        }
    }

    constexpr int kColumns = vector::ColumnCount(vector::QuantityCount(F::kLevel, kPolarized), kOrder);
    double results[kColumns];

    if constexpr (kPolarized)
    {
        vector::EvaluateOpenShell<kOrder, vector::ScalarPack>(functional, inputs,
                                                              vector::Block{results, 1}, 1);
    } else
    {
        vector::EvaluateClosedShell<kOrder, vector::ScalarPack>(functional, inputs,
                                                                vector::Block{results, 1}, 1);
    }

    for (int i = 0; i < kColumns; ++i)
    {
        if (request.columns[i] != nullptr)
        {
            request.columns[i][index] = results[i];
        }
    }

    for (int i = 0; i < kMostInputs; ++i)
    {
        if (request.zeros[i] != nullptr)
        {
            request.zeros[i][index] = 0.0;
        }
    }
}

} // namespace

bool EXCGRID_LAUNCH(int functional, bool isPolarized, const FunctionalRequest& request, void* stream) {
    const auto blocks = static_cast<unsigned int>((request.count + kThreads - 1) / kThreads);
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
