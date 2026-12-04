// The device batch kernel and its launch wrapper: one thread per grid point,
// the functional composed through the generated dispatch, the eight
// first-tier outputs written back.  A component the batch mask does not carry
// reads as exact zero, exactly the point contract's Get(); a point whose
// inputs are outside the scalar contract produces the scalar path's own
// value, because the composition runs the same generated expressions.

#include "xc_dispatch.cuh"

#include <cuda_runtime.h>

#include <cstddef>

namespace excgrid::device {

namespace {

constexpr std::uint32_t MaskBit(Component component) noexcept {
    return 1U << static_cast<std::uint32_t>(component);
}

} // namespace

__global__ void EvaluateBatchKernel(int functionalId, unsigned int maskBits, const double* rhoA,
                                    const double* rhoB, const double* sigmaAa,
                                    const double* sigmaAb, const double* sigmaBb,
                                    const double* tauA, const double* tauB, double* exc,
                                    double* vrhoA, double* vrhoB, double* vsigmaAa,
                                    double* vsigmaAb, double* vsigmaBb, double* vtauA,
                                    double* vtauB, std::size_t count) {
    const std::size_t index = blockIdx.x * blockDim.x + threadIdx.x;

    if (index >= count) {
        return;
    }

    const auto active = [maskBits](Component component, double value) {
        return (maskBits & MaskBit(component)) != 0 ? value : 0.0;
    };

    const XcKernelValue value = EvaluateFunctionalDevice(
        functionalId, active(Component::RhoA, rhoA[index]),
        active(Component::RhoB, rhoB[index]), active(Component::SigmaAa, sigmaAa[index]),
        active(Component::SigmaAb, sigmaAb[index]), active(Component::SigmaBb, sigmaBb[index]),
        active(Component::TauA, tauA[index]), active(Component::TauB, tauB[index]));

    exc[index] = value.exc;
    vrhoA[index] = value.vrhoA;
    vrhoB[index] = value.vrhoB;
    vsigmaAa[index] = value.vsigmaAa;
    vsigmaAb[index] = value.vsigmaAb;
    vsigmaBb[index] = value.vsigmaBb;
    vtauA[index] = value.vtauA;
    vtauB[index] = value.vtauB;
}

// 0 success, 2 allocation, 3 launch, 4 runtime; the host wrapper maps them.
int LaunchEvaluateBatch(int functionalId, unsigned int maskBits, const double* const* inputs,
                        double* const* outputs, std::size_t count) {
    constexpr int kInputs = 7;
    constexpr int kOutputs = 8;
    double* deviceInputs[kInputs] = {};
    double* deviceOutputs[kOutputs] = {};

    for (int i = 0; i < kInputs; ++i) {
        if (cudaMalloc(&deviceInputs[i], count * sizeof(double)) != cudaSuccess
            || cudaMemcpy(deviceInputs[i], inputs[i], count * sizeof(double),
                          cudaMemcpyHostToDevice) != cudaSuccess) {
            return 2;
        }
    }

    for (int i = 0; i < kOutputs; ++i) {
        if (cudaMalloc(&deviceOutputs[i], count * sizeof(double)) != cudaSuccess) {
            return 2;
        }
    }

    constexpr int kThreads = 256;
    const unsigned int blocks =
        static_cast<unsigned int>((count + kThreads - 1) / kThreads);
    EvaluateBatchKernel<<<blocks, kThreads>>>(
        functionalId, maskBits, deviceInputs[0], deviceInputs[1], deviceInputs[2],
        deviceInputs[3], deviceInputs[4], deviceInputs[5], deviceInputs[6], deviceOutputs[0],
        deviceOutputs[1], deviceOutputs[2], deviceOutputs[3], deviceOutputs[4],
        deviceOutputs[5], deviceOutputs[6], deviceOutputs[7], count);

    if (cudaGetLastError() != cudaSuccess) {
        return 3;
    }

    if (cudaDeviceSynchronize() != cudaSuccess) {
        return 4;
    }

    for (int i = 0; i < kOutputs; ++i) {
        if (cudaMemcpy(outputs[i], deviceOutputs[i], count * sizeof(double),
                       cudaMemcpyDeviceToHost) != cudaSuccess) {
            return 4;
        }
    }

    for (int i = 0; i < kInputs; ++i) {
        cudaFree(deviceInputs[i]);
    }

    for (int i = 0; i < kOutputs; ++i) {
        cudaFree(deviceOutputs[i]);
    }

    return 0;
}

} // namespace excgrid::device
