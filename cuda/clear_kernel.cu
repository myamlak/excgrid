// The start of a sum: checks the points and sets the columns to zero.

#include "kernel_support.hpp"

namespace excgrid::device {

namespace {

__global__ void ClearKernel(const FunctionalRequest request) {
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

    for (int i = 0; i < kMostColumns; ++i)
    {
        if (request.columns[i] != nullptr)
        {
            request.columns[i][index] = 0.0;
        }
    }

    WriteZeros(request, index);
}

} // namespace

bool LaunchClear(const FunctionalRequest& request, void* stream) {
    ClearKernel<<<BlockCount(request.count), kThreads, 0, static_cast<cudaStream_t>(stream)>>>(
        request);
    return cudaGetLastError() == cudaSuccess;
}

} // namespace excgrid::device
