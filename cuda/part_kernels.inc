// The kernels of the formulas in src/functional_parts.inc for one order of derivatives: a
// functional of excgrid/vector/catalogue_more.inc is evaluated term by term. The including
// file defines EXCGRID_ORDER and EXCGRID_SHARD, the number of its part of the formulas.

#include "evaluators.hpp"
#include "excgrid/vector/kinetic_correlation.hpp"
#include "excgrid/vector/kinetic_exchange.hpp"
#include "functional_kernels.hpp"
#include "kernel_support.hpp"

#include <cuda_runtime.h>

#include <cstring>

namespace excgrid::device {

namespace {

/// Evaluates one term. With request.isAdding the results are added to the columns, else
/// they replace them and the point is checked here.
template <int kOrder, bool kPolarized, class F>
__global__ void PartKernel(const F functional, const FunctionalRequest request) {
    const std::size_t index = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;

    if (index >= request.count)
    {
        return;
    }

    PointValues point;
    ReadPoint(request, index, point);

    if (request.isAdding)
    {
        if (request.status != nullptr && request.status[index] != KernelStatus::kOk)
        {
            return;
        }
    } else
    {
        if (!AcceptPoint(request, index, point))
        {
            return;
        }

        WriteZeros(request, index);
    }

    constexpr int kColumns = vector::ColumnCount(vector::QuantityCount(F::kLevel, kPolarized), kOrder);
    double results[kColumns];
    EvaluatePoint<kOrder, kPolarized>(functional, point, results);

    for (int i = 0; i < kColumns; ++i)
    {
        if (request.columns[i] != nullptr)
        {
            double& target = request.columns[i][index];
            target = request.isAdding ? target + request.weight * results[i] : results[i];
        }
    }
}

/// The type of the host has the same members, but is another type, so its bytes are copied.
template <class F>
bool LaunchPart(const void* object,
                bool isPolarized,
                const FunctionalRequest& request,
                cudaStream_t stream) {
    alignas(F) unsigned char bytes[sizeof(F)];
    std::memcpy(bytes, object, sizeof(F));
    const F& functional = *reinterpret_cast<const F*>(bytes);
    const unsigned int blocks = BlockCount(request.count);

    if (isPolarized)
    {
        PartKernel<EXCGRID_ORDER, true><<<blocks, kThreads, 0, stream>>>(functional, request);
    } else
    {
        PartKernel<EXCGRID_ORDER, false><<<blocks, kThreads, 0, stream>>>(functional, request);
    }

    return cudaGetLastError() == cudaSuccess;
}

/// Starts nothing for a formula of another shard, so that no kernel is made for it.
template <internal::Part kPart, class F>
bool LaunchPartOfShard(const void* object,
                       bool isPolarized,
                       const FunctionalRequest& request,
                       cudaStream_t stream) {
    if constexpr (static_cast<int>(kPart) % kPartShardCount == EXCGRID_SHARD)
    {
        return LaunchPart<F>(object, isPolarized, request, stream);
    } else
    {
        return false;
    }
}

} // namespace

template <>
bool LaunchPartShard<EXCGRID_ORDER, EXCGRID_SHARD>(int part,
                                                   const void* object,
                                                   bool isPolarized,
                                                   const FunctionalRequest& request,
                                                   void* stream) {
    using namespace vector;
    const auto cudaStream = static_cast<cudaStream_t>(stream);

    switch (static_cast<internal::Part>(part))
    {
#define EXCGRID_PART(NAME, ...)                                                                    \
    case internal::Part::NAME:                                                                     \
        return LaunchPartOfShard<internal::Part::NAME, __VA_ARGS__>(                               \
            object, isPolarized, request, cudaStream);
#include "functional_parts.inc"
#undef EXCGRID_PART
    default:
        return false;
    }
}

} // namespace excgrid::device
