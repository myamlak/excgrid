#include "partition_kernel.hpp"

#include <cuda_runtime.h>

namespace excgrid::device {

namespace {

__global__ void PartitionKernel(const PartitionRequest request) {
    const std::size_t index = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;

    if (index < request.count)
    {
        request.weights[index] *= PartitionWeight(request.molecule,
                                                  request.owners[index],
                                                  request.points[3 * index],
                                                  request.points[3 * index + 1],
                                                  request.points[3 * index + 2]);
    }
}

} // namespace

bool LaunchPartition(const PartitionRequest& request, void* stream) {
    constexpr int kThreads = 256;
    const auto blocks = static_cast<unsigned int>((request.count + kThreads - 1) / kThreads);
    PartitionKernel<<<blocks, kThreads, 0, static_cast<cudaStream_t>(stream)>>>(request);
    return cudaGetLastError() == cudaSuccess;
}

} // namespace excgrid::device
