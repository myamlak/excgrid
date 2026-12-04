// The CUDA build's device entry: host-side validation, the functional's
// stable device identifier, the launch wrapper and the status mapping.  It
// answers a named failure for every step and never falls back to the host
// evaluator.

#include "excgrid/cuda/xc_batch.hpp"

#include <cuda_runtime.h>

#include <cstddef>

#include "xc_dispatch.cuh"

namespace excgrid::device {

int LaunchEvaluateBatch(int functionalId, unsigned int maskBits, const double* const* inputs,
                        double* const* outputs, std::size_t count);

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

} // namespace

XcStatus EvaluateBatchCuda(const XcFunctional& functional, const BatchPointInputs& inputs,
                           BatchPointOutputs& outputs) noexcept {
    if (!ShapeIsValid(inputs, outputs, functional.RequiredMask())) {
        return XcStatus::kInvalidSpan;
    }

    const std::string_view registryName = FunctionalNameOf(functional);

    if (registryName.empty()) {
        return XcStatus::kInvalidFunctional;
    }

    char name[64] = {};

    for (std::size_t i = 0; i < registryName.size() && i + 1 < sizeof(name); ++i) {
        name[i] = registryName[i];
    }

    const int functionalId = device::FindDeviceFunctionalId(name);

    if (functionalId < 0) {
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

    switch (device::LaunchEvaluateBatch(functionalId, inputs.mask.bits, deviceInputs,
                                        deviceOutputs, inputs.size())) {
    case 0:
        break;
    case 2:
        return XcStatus::kAllocationFailure;
    case 3:
        return XcStatus::kLaunchFailure;
    default:
        return XcStatus::kDeviceRuntimeFailure;
    }

    for (std::size_t i = 0; i < inputs.size(); ++i) {
        outputs.pointStatus[i] = KernelStatus::kOk;
    }

    return XcStatus::kSuccess;
}

} // namespace excgrid::xc
