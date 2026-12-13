// The device batch kernels and their launch wrappers: one thread per grid
// point, the functional composed through the generated dispatch, the eight
// first-tier outputs written back and, for the second-derivative call, the
// packed upper triangle of the functional's tier.  A component the batch mask
// does not carry reads as exact zero, exactly the point contract's Get(); a
// point whose inputs are outside the scalar contract produces the scalar
// path's own value, because the composition runs the same generated
// expressions.

#include "xc_dispatch.cuh"

#include <cuda_runtime.h>

#include <cstddef>

namespace excgrid::device {

namespace {

constexpr int kInputs = 7;
constexpr int kOutputs = 8;
constexpr int kSecondEntries = 28;

constexpr std::uint32_t MaskBit(Component component) noexcept {
    return 1U << static_cast<std::uint32_t>(component);
}

EXCGRID_HD double ActiveComponent(unsigned int maskBits, Component component,
                                  double value) noexcept {
    return (maskBits & MaskBit(component)) != 0 ? value : 0.0;
}

int Allocate(double** pointer, std::size_t elements) noexcept {
    return cudaMalloc(pointer, elements * sizeof(double)) == cudaSuccess ? 0 : 2;
}

int Upload(const double* host, double* device, std::size_t elements) noexcept {
    return cudaMemcpy(device, host, elements * sizeof(double), cudaMemcpyHostToDevice)
                   == cudaSuccess
               ? 0
               : 2;
}

int Download(double* host, const double* device, std::size_t elements) noexcept {
    return cudaMemcpy(host, device, elements * sizeof(double), cudaMemcpyDeviceToHost)
                   == cudaSuccess
               ? 0
               : 4;
}

void FreeAll(double** pointers, int count) noexcept {
    for (int i = 0; i < count; ++i) {
        if (pointers[i] != nullptr) {
            cudaFree(pointers[i]);
            pointers[i] = nullptr;
        }
    }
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

    const XcKernelValue value = EvaluateFunctionalDevice(
        functionalId, ActiveComponent(maskBits, Component::RhoA, rhoA[index]),
        ActiveComponent(maskBits, Component::RhoB, rhoB[index]),
        ActiveComponent(maskBits, Component::SigmaAa, sigmaAa[index]),
        ActiveComponent(maskBits, Component::SigmaAb, sigmaAb[index]),
        ActiveComponent(maskBits, Component::SigmaBb, sigmaBb[index]),
        ActiveComponent(maskBits, Component::TauA, tauA[index]),
        ActiveComponent(maskBits, Component::TauB, tauB[index]));

    exc[index] = value.exc;
    vrhoA[index] = value.vrhoA;
    vrhoB[index] = value.vrhoB;
    vsigmaAa[index] = value.vsigmaAa;
    vsigmaAb[index] = value.vsigmaAb;
    vsigmaBb[index] = value.vsigmaBb;
    vtauA[index] = value.vtauA;
    vtauB[index] = value.vtauB;
}

__global__ void EvaluateBatchSecondDerivativeKernel(
    int functionalId, unsigned int maskBits, const double* rhoA, const double* rhoB,
    const double* sigmaAa, const double* sigmaAb, const double* sigmaBb, const double* tauA,
    const double* tauB, double* exc, double* vrhoA, double* vrhoB, double* vsigmaAa,
    double* vsigmaAb, double* vsigmaBb, double* vtauA, double* vtauB, double* upper,
    std::size_t count, int entries) {
    const std::size_t index = blockIdx.x * blockDim.x + threadIdx.x;

    if (index >= count) {
        return;
    }

    const double activeRhoA = ActiveComponent(maskBits, Component::RhoA, rhoA[index]);
    const double activeRhoB = ActiveComponent(maskBits, Component::RhoB, rhoB[index]);
    const double activeSigmaAa = ActiveComponent(maskBits, Component::SigmaAa, sigmaAa[index]);
    const double activeSigmaAb = ActiveComponent(maskBits, Component::SigmaAb, sigmaAb[index]);
    const double activeSigmaBb = ActiveComponent(maskBits, Component::SigmaBb, sigmaBb[index]);
    const double activeTauA = ActiveComponent(maskBits, Component::TauA, tauA[index]);
    const double activeTauB = ActiveComponent(maskBits, Component::TauB, tauB[index]);

    const XcKernelValue value = EvaluateFunctionalDevice(
        functionalId, activeRhoA, activeRhoB, activeSigmaAa, activeSigmaAb, activeSigmaBb,
        activeTauA, activeTauB);

    exc[index] = value.exc;
    vrhoA[index] = value.vrhoA;
    vrhoB[index] = value.vrhoB;
    vsigmaAa[index] = value.vsigmaAa;
    vsigmaAb[index] = value.vsigmaAb;
    vsigmaBb[index] = value.vsigmaBb;
    vtauA[index] = value.vtauA;
    vtauB[index] = value.vtauB;

    // The generated functions leave the array untouched at a guarded point, so
    // it starts zeroed - the scalar matrix's default-initialised upper().
    double local[kSecondEntries] = {};
    EvaluateFunctionalSecondDerivativesDevice(functionalId, activeRhoA, activeRhoB,
                                              activeSigmaAa, activeSigmaAb, activeSigmaBb,
                                              activeTauA, activeTauB, local);

    for (int k = 0; k < entries; ++k) {
        upper[static_cast<std::size_t>(k) * count + index] = local[k];
    }
}

// 0 success, 2 allocation, 3 launch, 4 runtime; the host wrapper maps them.
int LaunchEvaluateBatch(int functionalId, unsigned int maskBits, const double* const* inputs,
                        double* const* outputs, std::size_t count) {
    double* deviceInputs[kInputs] = {};
    double* deviceOutputs[kOutputs] = {};
    int status = 0;

    for (int i = 0; i < kInputs; ++i) {
        if (Allocate(&deviceInputs[i], count) != 0 || Upload(inputs[i], deviceInputs[i], count) != 0) {
            status = 2;
            goto cleanup;
        }
    }

    for (int i = 0; i < kOutputs; ++i) {
        if (Allocate(&deviceOutputs[i], count) != 0) {
            status = 2;
            goto cleanup;
        }
    }

    {
        constexpr int kThreads = 256;
        const unsigned int blocks = static_cast<unsigned int>((count + kThreads - 1) / kThreads);
        EvaluateBatchKernel<<<blocks, kThreads>>>(
            functionalId, maskBits, deviceInputs[0], deviceInputs[1], deviceInputs[2],
            deviceInputs[3], deviceInputs[4], deviceInputs[5], deviceInputs[6],
            deviceOutputs[0], deviceOutputs[1], deviceOutputs[2], deviceOutputs[3],
            deviceOutputs[4], deviceOutputs[5], deviceOutputs[6], deviceOutputs[7], count);
    }

    if (cudaGetLastError() != cudaSuccess) {
        status = 3;
        goto cleanup;
    }

    if (cudaDeviceSynchronize() != cudaSuccess) {
        status = 4;
        goto cleanup;
    }

    for (int i = 0; i < kOutputs; ++i) {
        if (Download(outputs[i], deviceOutputs[i], count) != 0) {
            status = 4;
            goto cleanup;
        }
    }

cleanup:
    FreeAll(deviceInputs, kInputs);
    FreeAll(deviceOutputs, kOutputs);
    return status;
}

// The second-derivative call: the same point kernel plus the tier's packed
// upper triangle, written entry-major so consecutive threads write consecutive
// addresses.
int LaunchEvaluateBatchSecondDerivatives(int functionalId, unsigned int maskBits,
                                         const double* const* inputs, double* const* outputs,
                                         double* upper, std::size_t count, int entries) {
    double* deviceInputs[kInputs] = {};
    double* deviceOutputs[kOutputs] = {};
    double* deviceUpper = nullptr;
    int status = 0;

    for (int i = 0; i < kInputs; ++i) {
        if (Allocate(&deviceInputs[i], count) != 0 || Upload(inputs[i], deviceInputs[i], count) != 0) {
            status = 2;
            goto cleanup;
        }
    }

    for (int i = 0; i < kOutputs; ++i) {
        if (Allocate(&deviceOutputs[i], count) != 0) {
            status = 2;
            goto cleanup;
        }
    }

    if (Allocate(&deviceUpper, count * static_cast<std::size_t>(entries)) != 0) {
        status = 2;
        goto cleanup;
    }

    {
        constexpr int kThreads = 256;
        const unsigned int blocks = static_cast<unsigned int>((count + kThreads - 1) / kThreads);
        EvaluateBatchSecondDerivativeKernel<<<blocks, kThreads>>>(
            functionalId, maskBits, deviceInputs[0], deviceInputs[1], deviceInputs[2],
            deviceInputs[3], deviceInputs[4], deviceInputs[5], deviceInputs[6],
            deviceOutputs[0], deviceOutputs[1], deviceOutputs[2], deviceOutputs[3],
            deviceOutputs[4], deviceOutputs[5], deviceOutputs[6], deviceOutputs[7],
            deviceUpper, count, entries);
    }

    if (cudaGetLastError() != cudaSuccess) {
        status = 3;
        goto cleanup;
    }

    if (cudaDeviceSynchronize() != cudaSuccess) {
        status = 4;
        goto cleanup;
    }

    for (int i = 0; i < kOutputs; ++i) {
        if (Download(outputs[i], deviceOutputs[i], count) != 0) {
            status = 4;
            goto cleanup;
        }
    }

    if (Download(upper, deviceUpper, count * static_cast<std::size_t>(entries)) != 0) {
        status = 4;
        goto cleanup;
    }

cleanup:
    FreeAll(deviceInputs, kInputs);
    FreeAll(deviceOutputs, kOutputs);

    if (deviceUpper != nullptr) {
        cudaFree(deviceUpper);
    }

    return status;
}

} // namespace excgrid::device
