// The CUDA build's device entry: host-side validation, the functional's
// stable device identifier, the launch wrappers and the status mapping.  It
// answers a named failure for every step and never falls back to the host
// evaluator.

#include "excgrid/cuda/xc_batch.hpp"

#include <cuda_runtime.h>

#include <cstddef>

#include "xc_dispatch.cuh"

namespace excgrid::device {

int LaunchEvaluateBatch(int functionalId, unsigned int maskBits, const double* const* inputs,
                        double* const* outputs, std::size_t count);

int LaunchEvaluateBatchSecondDerivatives(int functionalId, unsigned int maskBits,
                                         const double* const* inputs, double* const* outputs,
                                         double* upper, std::size_t count, int entries);

int LaunchEvaluateBatchResident(int functionalId, unsigned int maskBits,
                                const double* const* inputs, double* const* outputs,
                                excgrid::KernelStatus* pointStatus, std::size_t count,
                                void* stream);

int LaunchEvaluateBatchResidentSecondDerivatives(int functionalId, unsigned int maskBits,
                                                 const double* const* inputs,
                                                 double* const* outputs, double* upper,
                                                 excgrid::KernelStatus* pointStatus,
                                                 std::size_t count, int entries, void* stream);

int LaunchFillStatus(excgrid::KernelStatus* pointStatus, std::size_t count,
                     excgrid::KernelStatus value, void* stream);

} // namespace excgrid::device

namespace excgrid::xc {

namespace {

bool ShapeIsValid(const BatchPointInputs& inputs, const BatchPointOutputs& outputs,
                  ComponentMask required) noexcept {
    const std::size_t count = inputs.rhoA.size();
    const bool lengths =
        inputs.rhoB.size() == count && inputs.sigmaAa.size() == count
        && inputs.sigmaAb.size() == count && inputs.sigmaBb.size() == count
        && inputs.tauA.size() == count && inputs.tauB.size() == count
        && outputs.exc.size() == count && outputs.vrhoA.size() == count
        && outputs.vrhoB.size() == count && outputs.vsigmaAa.size() == count
        && outputs.vsigmaAb.size() == count && outputs.vsigmaBb.size() == count
        && outputs.vtauA.size() == count && outputs.vtauB.size() == count
        && outputs.pointStatus.size() == count;

    return lengths && (inputs.mask.bits & required.bits) == required.bits;
}

bool DeviceShapeIsValid(const DeviceBatchPointInputs& inputs,
                        const DeviceBatchPointOutputs& outputs,
                        ComponentMask required) noexcept {
    if ((inputs.mask.bits & required.bits) != required.bits)
    {
        return false;
    }

    if (inputs.count == 0)
    {
        return true;
    }

    const bool inputsPresent = inputs.rhoA != nullptr && inputs.rhoB != nullptr &&
                               inputs.sigmaAa != nullptr && inputs.sigmaAb != nullptr &&
                               inputs.sigmaBb != nullptr && inputs.tauA != nullptr &&
                               inputs.tauB != nullptr;
    const bool outputsPresent = outputs.exc != nullptr && outputs.vrhoA != nullptr &&
                                outputs.vrhoB != nullptr && outputs.vsigmaAa != nullptr &&
                                outputs.vsigmaAb != nullptr && outputs.vsigmaBb != nullptr &&
                                outputs.vtauA != nullptr && outputs.vtauB != nullptr &&
                                outputs.pointStatus != nullptr;

    return inputsPresent && outputsPresent;
}

int ResolveFunctionalId(const XcFunctional& functional) noexcept {
    const std::string_view registryName = FunctionalNameOf(functional);

    if (registryName.empty()) {
        return -1;
    }

    char name[64] = {};

    for (std::size_t i = 0; i < registryName.size() && i + 1 < sizeof(name); ++i) {
        name[i] = registryName[i];
    }

    return device::FindDeviceFunctionalId(name);
}

XcStatus MapLaunchStatus(int status) noexcept {
    switch (status) {
    case 0:
        return XcStatus::kSuccess;
    case 2:
        return XcStatus::kAllocationFailure;
    case 3:
        return XcStatus::kLaunchFailure;
    default:
        return XcStatus::kDeviceRuntimeFailure;
    }
}

} // namespace

XcStatus EvaluateBatchCuda(const XcFunctional& functional, const BatchPointInputs& inputs,
                           BatchPointOutputs& outputs) noexcept {
    if (!ShapeIsValid(inputs, outputs, functional.RequiredMask())) {
        return XcStatus::kInvalidSpan;
    }

    const int functionalId = ResolveFunctionalId(functional);

    // A host-only row has no device arm: refused by name, never fallen back.
    if (functionalId < 0 || device::DeviceIsHostOnly(functionalId)) {
        return XcStatus::kInvalidFunctional;
    }

    int deviceCount = 0;
    if (cudaGetDeviceCount(&deviceCount) != cudaSuccess || deviceCount <= 0) {
        return XcStatus::kNoDevice;
    }

    if (inputs.size() == 0) {
        return XcStatus::kSuccess;
    }

    const double* deviceInputs[7] = {inputs.rhoA.data(),    inputs.rhoB.data(),
                                     inputs.sigmaAa.data(), inputs.sigmaAb.data(),
                                     inputs.sigmaBb.data(), inputs.tauA.data(),
                                     inputs.tauB.data()};
    double* deviceOutputs[8] = {outputs.exc.data(),    outputs.vrhoA.data(),
                                outputs.vrhoB.data(),  outputs.vsigmaAa.data(),
                                outputs.vsigmaAb.data(), outputs.vsigmaBb.data(),
                                outputs.vtauA.data(),  outputs.vtauB.data()};

    const XcStatus status = MapLaunchStatus(device::LaunchEvaluateBatch(
        functionalId, inputs.mask.bits, deviceInputs, deviceOutputs, inputs.size()));

    if (status != XcStatus::kSuccess) {
        return status;
    }

    for (std::size_t i = 0; i < inputs.size(); ++i) {
        outputs.pointStatus[i] = KernelStatus::kOk;
    }

    return XcStatus::kSuccess;
}

XcStatus EvaluateBatchCudaSecondDerivatives(const XcFunctional& functional,
                                            const BatchPointInputs& inputs,
                                            BatchPointOutputs& outputs,
                                            BatchSecondDerivativeOutputs& second) noexcept {
    if (!ShapeIsValid(inputs, outputs, functional.RequiredMask())) {
        return XcStatus::kInvalidSpan;
    }

    const ComponentMask active{inputs.mask.bits & functional.SecondDerivativeMask().bits};
    const std::size_t components = active.ActiveCount();
    const std::size_t entries = components * (components + 1) / 2;

    if (second.upper.size() != entries * inputs.size()) {
        return XcStatus::kInvalidSpan;
    }

    const int functionalId = ResolveFunctionalId(functional);

    // A host-only row has no device arm: refused by name, never fallen back.
    if (functionalId < 0 || device::DeviceIsHostOnly(functionalId)) {
        return XcStatus::kInvalidFunctional;
    }

    if (device::DeviceSecondDerivativeEntries(functionalId) != static_cast<int>(entries)) {
        return XcStatus::kUnsupportedDerivativeOrder;
    }

    second.mask = active;
    second.entries = entries;

    // The scalar coverage refusal is a per-point outcome, not a launch failure;
    // the host path answers the same statuses from the same rule.
    const KernelStatus coverage =
        SecondDerivativeStatus(inputs.mask, functional.RequiredMask(),
                               functional.SecondDerivativeMask());

    if (coverage != KernelStatus::kOk) {
        for (std::size_t i = 0; i < inputs.size(); ++i) {
            outputs.pointStatus[i] = coverage;
        }

        return XcStatus::kSuccess;
    }

    int deviceCount = 0;
    if (cudaGetDeviceCount(&deviceCount) != cudaSuccess || deviceCount <= 0) {
        return XcStatus::kNoDevice;
    }

    if (inputs.size() == 0) {
        return XcStatus::kSuccess;
    }

    const double* deviceInputs[7] = {inputs.rhoA.data(),    inputs.rhoB.data(),
                                     inputs.sigmaAa.data(), inputs.sigmaAb.data(),
                                     inputs.sigmaBb.data(), inputs.tauA.data(),
                                     inputs.tauB.data()};
    double* deviceOutputs[8] = {outputs.exc.data(),    outputs.vrhoA.data(),
                                outputs.vrhoB.data(),  outputs.vsigmaAa.data(),
                                outputs.vsigmaAb.data(), outputs.vsigmaBb.data(),
                                outputs.vtauA.data(),  outputs.vtauB.data()};

    const XcStatus status = MapLaunchStatus(device::LaunchEvaluateBatchSecondDerivatives(
        functionalId, inputs.mask.bits, deviceInputs, deviceOutputs, second.upper.data(),
        inputs.size(), static_cast<int>(entries)));

    if (status != XcStatus::kSuccess) {
        return status;
    }

    for (std::size_t i = 0; i < inputs.size(); ++i) {
        outputs.pointStatus[i] = KernelStatus::kOk;
    }

    return XcStatus::kSuccess;
}

XcStatus EvaluateBatchCudaResident(const XcFunctional& functional,
                                   const DeviceBatchPointInputs& inputs,
                                   DeviceBatchPointOutputs& outputs, void* stream) noexcept {
    if (!DeviceShapeIsValid(inputs, outputs, functional.RequiredMask()))
    {
        return XcStatus::kInvalidSpan;
    }

    const int functionalId = ResolveFunctionalId(functional);

    if (functionalId < 0 || device::DeviceIsHostOnly(functionalId))
    {
        return XcStatus::kInvalidFunctional;
    }

    int deviceCount = 0;
    if (cudaGetDeviceCount(&deviceCount) != cudaSuccess || deviceCount <= 0)
    {
        return XcStatus::kNoDevice;
    }

    if (inputs.count == 0)
    {
        return XcStatus::kSuccess;
    }

    const double* deviceInputs[7] = {inputs.rhoA,     inputs.rhoB,     inputs.sigmaAa,
                                     inputs.sigmaAb,  inputs.sigmaBb,  inputs.tauA,
                                     inputs.tauB};
    double* deviceOutputs[8] = {outputs.exc,      outputs.vrhoA,    outputs.vrhoB,
                                outputs.vsigmaAa, outputs.vsigmaAb, outputs.vsigmaBb,
                                outputs.vtauA,    outputs.vtauB};

    return MapLaunchStatus(device::LaunchEvaluateBatchResident(
        functionalId, inputs.mask.bits, deviceInputs, deviceOutputs, outputs.pointStatus,
        inputs.count, stream));
}

XcStatus EvaluateBatchCudaResidentSecondDerivatives(
    const XcFunctional& functional, const DeviceBatchPointInputs& inputs,
    DeviceBatchPointOutputs& outputs, DeviceBatchSecondDerivativeOutputs& second,
    void* stream) noexcept {
    if (!DeviceShapeIsValid(inputs, outputs, functional.RequiredMask()))
    {
        return XcStatus::kInvalidSpan;
    }

    const ComponentMask active{inputs.mask.bits & functional.SecondDerivativeMask().bits};
    const std::size_t components = active.ActiveCount();
    const std::size_t entries = components * (components + 1) / 2;

    if (entries != 0 && inputs.count != 0 && second.upper == nullptr)
    {
        return XcStatus::kInvalidSpan;
    }

    const int functionalId = ResolveFunctionalId(functional);

    if (functionalId < 0 || device::DeviceIsHostOnly(functionalId))
    {
        return XcStatus::kInvalidFunctional;
    }

    if (device::DeviceSecondDerivativeEntries(functionalId) != static_cast<int>(entries))
    {
        return XcStatus::kUnsupportedDerivativeOrder;
    }

    second.mask = active;
    second.entries = entries;

    const KernelStatus coverage =
        SecondDerivativeStatus(inputs.mask, functional.RequiredMask(),
                               functional.SecondDerivativeMask());

    if (coverage != KernelStatus::kOk)
    {
        int deviceCount = 0;
        if (cudaGetDeviceCount(&deviceCount) != cudaSuccess || deviceCount <= 0)
        {
            return XcStatus::kNoDevice;
        }

        if (inputs.count == 0)
        {
            return XcStatus::kSuccess;
        }

        return MapLaunchStatus(
            device::LaunchFillStatus(outputs.pointStatus, inputs.count, coverage, stream));
    }

    int deviceCount = 0;
    if (cudaGetDeviceCount(&deviceCount) != cudaSuccess || deviceCount <= 0)
    {
        return XcStatus::kNoDevice;
    }

    if (inputs.count == 0)
    {
        return XcStatus::kSuccess;
    }

    const double* deviceInputs[7] = {inputs.rhoA,     inputs.rhoB,     inputs.sigmaAa,
                                     inputs.sigmaAb,  inputs.sigmaBb,  inputs.tauA,
                                     inputs.tauB};
    double* deviceOutputs[8] = {outputs.exc,      outputs.vrhoA,    outputs.vrhoB,
                                outputs.vsigmaAa, outputs.vsigmaAb, outputs.vsigmaBb,
                                outputs.vtauA,    outputs.vtauB};

    return MapLaunchStatus(device::LaunchEvaluateBatchResidentSecondDerivatives(
        functionalId, inputs.mask.bits, deviceInputs, deviceOutputs, second.upper,
        outputs.pointStatus, inputs.count, static_cast<int>(entries), stream));
}

} // namespace excgrid::xc
