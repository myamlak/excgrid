// The host batch evaluation: a loop over the scalar evaluator, the semantic
// reference every functional and the device path follow.  It runs in every
// build.  The shape is validated before any point is written; each point's
// outcome is recorded in its pointStatus and a refused point's slots are left
// untouched, exactly the batch contract.

#include "excgrid/cuda/xc_batch.hpp"

#include <array>

namespace excgrid::xc {

namespace {

constexpr std::array<Component, 7> kComponents = {
    Component::RhoA,    Component::RhoB,    Component::SigmaAa, Component::SigmaAb,
    Component::SigmaBb, Component::TauA,    Component::TauB,
};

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

void WritePoint(const PointResult& result, BatchPointOutputs& outputs,
                std::size_t index) noexcept {
    outputs.exc[index] = result.exc;
    outputs.vrhoA[index] = result.first[IndexOf(Component::RhoA)];
    outputs.vrhoB[index] = result.first[IndexOf(Component::RhoB)];
    outputs.vsigmaAa[index] = result.first[IndexOf(Component::SigmaAa)];
    outputs.vsigmaAb[index] = result.first[IndexOf(Component::SigmaAb)];
    outputs.vsigmaBb[index] = result.first[IndexOf(Component::SigmaBb)];
    outputs.vtauA[index] = result.first[IndexOf(Component::TauA)];
    outputs.vtauB[index] = result.first[IndexOf(Component::TauB)];
}

} // namespace

XcStatus EvaluateBatchHost(const XcFunctional& functional, const BatchPointInputs& inputs,
                           BatchPointOutputs& outputs) noexcept {
    if (!ShapeIsValid(inputs, outputs, functional.RequiredMask())) {
        return XcStatus::kInvalidSpan;
    }

    for (std::size_t i = 0; i < inputs.size(); ++i) {
        PointInputs point;
        point.Set(Component::RhoA, inputs.rhoA[i]);
        point.Set(Component::RhoB, inputs.rhoB[i]);

        if (inputs.mask.Test(Component::SigmaAa)) {
            point.Set(Component::SigmaAa, inputs.sigmaAa[i]);
        }

        if (inputs.mask.Test(Component::SigmaAb)) {
            point.Set(Component::SigmaAb, inputs.sigmaAb[i]);
        }

        if (inputs.mask.Test(Component::SigmaBb)) {
            point.Set(Component::SigmaBb, inputs.sigmaBb[i]);
        }

        if (inputs.mask.Test(Component::TauA)) {
            point.Set(Component::TauA, inputs.tauA[i]);
        }

        if (inputs.mask.Test(Component::TauB)) {
            point.Set(Component::TauB, inputs.tauB[i]);
        }

        PointResult result;
        const KernelStatus status = functional.EvaluatePoint(point, result);

        if (status != KernelStatus::kOk) {
            outputs.pointStatus[i] = status;
            continue;
        }

        WritePoint(result, outputs, i);
        outputs.pointStatus[i] = KernelStatus::kOk;
    }

    return XcStatus::kSuccess;
}

} // namespace excgrid::xc
