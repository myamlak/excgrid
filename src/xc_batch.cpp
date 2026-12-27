// The host batch evaluations: loops over the scalar evaluator, the semantic
// reference every functional and the device path follow.  They run in every
// build.  The shape is validated before any point is written; each point's
// outcome is recorded in its pointStatus and a refused point's slots are left
// untouched, exactly the batch contract.

#include "excgrid/cuda/xc_batch.hpp"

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

PointInputs MakePoint(const BatchPointInputs& inputs, std::size_t index) noexcept {
    PointInputs point;
    point.Set(Component::RhoA, inputs.rhoA[index]);
    point.Set(Component::RhoB, inputs.rhoB[index]);

    if (inputs.mask.Test(Component::SigmaAa)) {
        point.Set(Component::SigmaAa, inputs.sigmaAa[index]);
    }

    if (inputs.mask.Test(Component::SigmaAb)) {
        point.Set(Component::SigmaAb, inputs.sigmaAb[index]);
    }

    if (inputs.mask.Test(Component::SigmaBb)) {
        point.Set(Component::SigmaBb, inputs.sigmaBb[index]);
    }

    if (inputs.mask.Test(Component::TauA)) {
        point.Set(Component::TauA, inputs.tauA[index]);
    }

    if (inputs.mask.Test(Component::TauB)) {
        point.Set(Component::TauB, inputs.tauB[index]);
    }

    return point;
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
        PointResult result;
        const PointInputs point = MakePoint(inputs, i);
        const KernelStatus domain = ValidatePointDomain(point, functional.RequiredMask());
        if (domain != KernelStatus::kOk) {
            outputs.pointStatus[i] = domain;
            continue;
        }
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

XcStatus EvaluateBatchHostSecondDerivatives(const XcFunctional& functional,
                                            const BatchPointInputs& inputs,
                                            BatchPointOutputs& outputs,
                                            BatchSecondDerivativeOutputs& second) noexcept {
    if (!ShapeIsValid(inputs, outputs, functional.RequiredMask())) {
        return XcStatus::kInvalidSpan;
    }

    const ComponentMask active{inputs.mask.bits & functional.SecondDerivativeMask().bits};
    const std::size_t components = active.ActiveCount();
    const std::size_t entries = components * (components + 1) / 2;
    const std::size_t count = inputs.size();

    if (second.upper.size() != entries * count) {
        return XcStatus::kInvalidSpan;
    }

    second.mask = active;
    second.entries = entries;

    const KernelStatus coverage =
        SecondDerivativeStatus(inputs.mask, functional.RequiredMask(),
                               functional.SecondDerivativeMask());

    if (coverage != KernelStatus::kOk) {
        for (std::size_t i = 0; i < count; ++i) {
            outputs.pointStatus[i] = coverage;
        }

        return XcStatus::kSuccess;
    }

    for (std::size_t i = 0; i < count; ++i) {
        PointResult result;
        PointSecondDerivativeMatrix matrix;
        const PointInputs point = MakePoint(inputs, i);
        const KernelStatus domain = ValidatePointDomain(point, functional.RequiredMask());
        if (domain != KernelStatus::kOk) {
            outputs.pointStatus[i] = domain;
            continue;
        }
        const KernelStatus status =
            functional.EvaluatePointMaterialising(point, result, matrix);

        if (status != KernelStatus::kOk) {
            outputs.pointStatus[i] = status;
            continue;
        }

        WritePoint(result, outputs, i);

        for (std::size_t k = 0; k < entries; ++k) {
            second.upper[k * count + i] = matrix.upper[k];
        }

        outputs.pointStatus[i] = KernelStatus::kOk;
    }

    return XcStatus::kSuccess;
}

} // namespace excgrid::xc
