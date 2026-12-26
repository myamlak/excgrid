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

EXCGRID_HD constexpr std::uint32_t MaskBit(Component component) noexcept {
    return 1U << static_cast<std::uint32_t>(component);
}

EXCGRID_HD double ActiveComponent(unsigned int maskBits, Component component,
                                  double value) noexcept {
    return (maskBits & MaskBit(component)) != 0 ? value : 0.0;
}

__device__ bool IsFiniteDouble(double value) noexcept {
    const unsigned long long bits = __double_as_longlong(value);
    return (bits & 0x7FF0000000000000ULL) != 0x7FF0000000000000ULL;
}

__device__ KernelStatus ValidateDevicePoint(unsigned int maskBits, double rhoA, double rhoB,
                                            double sigmaAa, double sigmaAb, double sigmaBb,
                                            double tauA, double tauB) noexcept {
    if (!IsFiniteDouble(rhoA) || !IsFiniteDouble(rhoB) || !IsFiniteDouble(sigmaAa) ||
        !IsFiniteDouble(sigmaAb) || !IsFiniteDouble(sigmaBb) || !IsFiniteDouble(tauA) ||
        !IsFiniteDouble(tauB))
    {
        return KernelStatus::kRefusedOutOfDomain;
    }
    if (!(rhoA >= 0.0) || !(rhoB >= 0.0))
    {
        return KernelStatus::kRefusedOutOfDomain;
    }
    const bool hasAa = (maskBits & MaskBit(Component::SigmaAa)) != 0;
    const bool hasAb = (maskBits & MaskBit(Component::SigmaAb)) != 0;
    const bool hasBb = (maskBits & MaskBit(Component::SigmaBb)) != 0;
    if (hasAa || hasAb || hasBb)
    {
        if (!(hasAa && hasAb && hasBb))
        {
            return KernelStatus::kRefusedUnsupportedCombination;
        }
        if (!(sigmaAa >= 0.0) || !(sigmaBb >= 0.0))
        {
            return KernelStatus::kRefusedOutOfDomain;
        }
        const double scale = sqrt(sigmaAa) * sqrt(sigmaBb);
        const double absoluteAb = sigmaAb < 0.0 ? -sigmaAb : sigmaAb;
        double normalized = 0.0;
        if (scale == 0.0)
        {
            if (absoluteAb != 0.0)
            {
                return KernelStatus::kRefusedOutOfDomain;
            }
        } else
        {
            normalized = absoluteAb / scale;
        }
        constexpr double kGramTolerance = 64.0 * 2.2204460492503131e-16;
        if (!IsFiniteDouble(normalized) || normalized > 1.0 + kGramTolerance)
        {
            return KernelStatus::kRefusedOutOfDomain;
        }
    }
    return KernelStatus::kOk;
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
                                    double* vtauB, excgrid::KernelStatus* pointStatus,
                                    std::size_t count) {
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
    const KernelStatus domain =
        ValidateDevicePoint(maskBits, activeRhoA, activeRhoB, activeSigmaAa, activeSigmaAb,
                            activeSigmaBb, activeTauA, activeTauB);
    if (domain != KernelStatus::kOk)
    {
        if (pointStatus != nullptr)
        {
            pointStatus[index] = domain;
        }
        return;
    }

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

    if (pointStatus != nullptr) {
        pointStatus[index] = excgrid::KernelStatus::kOk;
    }
}

__global__ void EvaluateBatchSecondDerivativeKernel(
    int functionalId, unsigned int maskBits, const double* rhoA, const double* rhoB,
    const double* sigmaAa, const double* sigmaAb, const double* sigmaBb, const double* tauA,
    const double* tauB, double* exc, double* vrhoA, double* vrhoB, double* vsigmaAa,
    double* vsigmaAb, double* vsigmaBb, double* vtauA, double* vtauB, double* upper,
    excgrid::KernelStatus* pointStatus, std::size_t count, int entries) {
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
    const KernelStatus domain =
        ValidateDevicePoint(maskBits, activeRhoA, activeRhoB, activeSigmaAa, activeSigmaAb,
                            activeSigmaBb, activeTauA, activeTauB);
    if (domain != KernelStatus::kOk)
    {
        if (pointStatus != nullptr)
        {
            pointStatus[index] = domain;
        }
        return;
    }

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

    if (pointStatus != nullptr) {
        pointStatus[index] = excgrid::KernelStatus::kOk;
    }
}

__global__ void FillStatusKernel(excgrid::KernelStatus* pointStatus, std::size_t count,
                                 excgrid::KernelStatus value) {
    const std::size_t index = blockIdx.x * blockDim.x + threadIdx.x;

    if (index >= count) {
        return;
    }

    pointStatus[index] = value;
}

// 0 success, 2 allocation, 3 launch, 4 runtime; the host wrapper maps them.
int LaunchEvaluateBatch(int functionalId, unsigned int maskBits, const double* const* inputs,
                        double* const* outputs, KernelStatus* hostStatus, std::size_t count) {
    double* deviceInputs[kInputs] = {};
    double* deviceOutputs[kOutputs] = {};
    KernelStatus* deviceStatus = nullptr;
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

    if (hostStatus != nullptr && count > 0) {
        if (cudaMalloc(&deviceStatus, count * sizeof(KernelStatus)) != cudaSuccess) {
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
            deviceOutputs[4], deviceOutputs[5], deviceOutputs[6], deviceOutputs[7],
            deviceStatus, count);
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

    if (hostStatus != nullptr && count > 0 &&
        cudaMemcpy(hostStatus, deviceStatus, count * sizeof(KernelStatus),
                   cudaMemcpyDeviceToHost) != cudaSuccess) {
        status = 4;
        goto cleanup;
    }

cleanup:
    FreeAll(deviceInputs, kInputs);
    FreeAll(deviceOutputs, kOutputs);
    if (deviceStatus != nullptr) {
        cudaFree(deviceStatus);
    }
    return status;
}

// The second-derivative call: the same point kernel plus the tier's packed
// upper triangle, written entry-major so consecutive threads write consecutive
// addresses.
int LaunchEvaluateBatchSecondDerivatives(int functionalId, unsigned int maskBits,
                                         const double* const* inputs, double* const* outputs,
                                         double* upper, KernelStatus* hostStatus, std::size_t count,
                                         int entries) {
    double* deviceInputs[kInputs] = {};
    double* deviceOutputs[kOutputs] = {};
    double* deviceUpper = nullptr;
    KernelStatus* deviceStatus = nullptr;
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

    if (hostStatus != nullptr && count > 0) {
        if (cudaMalloc(&deviceStatus, count * sizeof(KernelStatus)) != cudaSuccess) {
            status = 2;
            goto cleanup;
        }
    }

    {
        constexpr int kThreads = 256;
        const unsigned int blocks = static_cast<unsigned int>((count + kThreads - 1) / kThreads);
        EvaluateBatchSecondDerivativeKernel<<<blocks, kThreads>>>(
            functionalId, maskBits, deviceInputs[0], deviceInputs[1], deviceInputs[2],
            deviceInputs[3], deviceInputs[4], deviceInputs[5], deviceInputs[6],
            deviceOutputs[0], deviceOutputs[1], deviceOutputs[2], deviceOutputs[3],
            deviceOutputs[4], deviceOutputs[5], deviceOutputs[6], deviceOutputs[7],
            deviceUpper, deviceStatus, count, entries);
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

    if (hostStatus != nullptr && count > 0 &&
        cudaMemcpy(hostStatus, deviceStatus, count * sizeof(KernelStatus),
                   cudaMemcpyDeviceToHost) != cudaSuccess) {
        status = 4;
        goto cleanup;
    }

cleanup:
    FreeAll(deviceInputs, kInputs);
    FreeAll(deviceOutputs, kOutputs);

    if (deviceUpper != nullptr) {
        cudaFree(deviceUpper);
    }
    if (deviceStatus != nullptr) {
        cudaFree(deviceStatus);
    }

    return status;
}

// The resident launches: the same point kernel on caller-owned device
// buffers, on the caller's stream, with no allocation, copy or synchronisation.
// 0 success, 3 launch; the host wrapper maps them.
int LaunchEvaluateBatchResident(int functionalId, unsigned int maskBits,
                                const double* const* inputs, double* const* outputs,
                                excgrid::KernelStatus* pointStatus, std::size_t count,
                                void* stream) {
    if (count == 0) {
        return 0;
    }

    constexpr int kThreads = 256;
    const unsigned int blocks = static_cast<unsigned int>((count + kThreads - 1) / kThreads);
    cudaStream_t cudaStream = static_cast<cudaStream_t>(stream);
    EvaluateBatchKernel<<<blocks, kThreads, 0, cudaStream>>>(
        functionalId, maskBits, inputs[0], inputs[1], inputs[2], inputs[3], inputs[4], inputs[5],
        inputs[6], outputs[0], outputs[1], outputs[2], outputs[3], outputs[4], outputs[5],
        outputs[6], outputs[7], pointStatus, count);

    return cudaGetLastError() == cudaSuccess ? 0 : 3;
}

int LaunchEvaluateBatchResidentSecondDerivatives(int functionalId, unsigned int maskBits,
                                                 const double* const* inputs,
                                                 double* const* outputs, double* upper,
                                                 excgrid::KernelStatus* pointStatus,
                                                 std::size_t count, int entries, void* stream) {
    if (count == 0) {
        return 0;
    }

    constexpr int kThreads = 256;
    const unsigned int blocks = static_cast<unsigned int>((count + kThreads - 1) / kThreads);
    cudaStream_t cudaStream = static_cast<cudaStream_t>(stream);
    EvaluateBatchSecondDerivativeKernel<<<blocks, kThreads, 0, cudaStream>>>(
        functionalId, maskBits, inputs[0], inputs[1], inputs[2], inputs[3], inputs[4], inputs[5],
        inputs[6], outputs[0], outputs[1], outputs[2], outputs[3], outputs[4], outputs[5],
        outputs[6], outputs[7], upper, pointStatus, count, entries);

    return cudaGetLastError() == cudaSuccess ? 0 : 3;
}

int LaunchFillStatus(excgrid::KernelStatus* pointStatus, std::size_t count,
                     excgrid::KernelStatus value, void* stream) {
    if (count == 0) {
        return 0;
    }

    constexpr int kThreads = 256;
    const unsigned int blocks = static_cast<unsigned int>((count + kThreads - 1) / kThreads);
    cudaStream_t cudaStream = static_cast<cudaStream_t>(stream);
    FillStatusKernel<<<blocks, kThreads, 0, cudaStream>>>(pointStatus, count, value);

    return cudaGetLastError() == cudaSuccess ? 0 : 3;
}

} // namespace excgrid::device
