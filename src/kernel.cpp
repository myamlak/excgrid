#include "excgrid/kernel.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace excgrid {

namespace {

constexpr double kGramRelativeTolerance = 64.0 * std::numeric_limits<double>::epsilon();

// Each sigma is a sum of three products, and each product may lose up to half the
// smallest subnormal number to underflow, whatever its size.
constexpr double kUnderflowAllowance = 8.0 * std::numeric_limits<double>::denorm_min();

// The largest |sigmaAb| that the two other invariants allow.
double GramLimit(double sigmaAa, double sigmaBb) noexcept {
    return std::sqrt(sigmaAa + kUnderflowAllowance) * std::sqrt(sigmaBb + kUnderflowAllowance);
}

constexpr std::uint32_t KnownComponentMask() noexcept {
    return static_cast<std::uint32_t>((std::uint64_t{1} << kComponentCapacity) - 1U);
}

} // namespace

std::string_view DescribeStatus(KernelStatus status) noexcept {
    switch (status)
    {
    case KernelStatus::kOk:
        return "ok";
    case KernelStatus::kRefusedUnsupportedCapability:
        return "refused: this build does not implement the functional or the requested tier";
    case KernelStatus::kRefusedMissingProvider:
        return "refused: this capability needs a provider that is not present";
    case KernelStatus::kRefusedExhaustedCapacity:
        return "refused: the request needs more components than the capacity allows";
    case KernelStatus::kRefusedVersionMismatch:
        return "refused: the caller's schema version does not match this build's";
    case KernelStatus::kRefusedUnsupportedCombination:
        return "refused: this combination is not one this library answers";
    case KernelStatus::kRefusedSecondDerivativeCoverage:
        return "refused: the second-derivative tier does not span the components requested";
    case KernelStatus::kRefusedThirdDerivativeCoverage:
        return "refused: the third-derivative tier does not span the components requested";
    case KernelStatus::kRefusedOutOfDomain:
        return "refused: XC inputs are non-finite or outside the physical input domain";
    }
    return "refused: unrecognised status";
}

KernelStatus ValidatePointDomain(const PointInputs& inputs, ComponentMask required) noexcept {
    if ((inputs.mask.bits & ~KnownComponentMask()) != 0U ||
        (inputs.mask.bits & required.bits) != required.bits)
    {
        return KernelStatus::kRefusedUnsupportedCombination;
    }

    for (std::size_t i = 0; i < kComponentCapacity; ++i)
    {
        const Component id = static_cast<Component>(i);
        if (inputs.mask.Test(id) && !std::isfinite(inputs.values[i]))
        {
            return KernelStatus::kRefusedOutOfDomain;
        }
    }

    if (!(inputs.Get(Component::RhoA) >= 0.0) || !(inputs.Get(Component::RhoB) >= 0.0))
    {
        return KernelStatus::kRefusedOutOfDomain;
    }

    const bool hasSigmaAa = inputs.mask.Test(Component::SigmaAa);
    const bool hasSigmaAb = inputs.mask.Test(Component::SigmaAb);
    const bool hasSigmaBb = inputs.mask.Test(Component::SigmaBb);
    if (hasSigmaAa || hasSigmaAb || hasSigmaBb)
    {
        if (!(hasSigmaAa && hasSigmaAb && hasSigmaBb))
        {
            return KernelStatus::kRefusedUnsupportedCombination;
        }
        const double aa = inputs.Get(Component::SigmaAa);
        const double ab = inputs.Get(Component::SigmaAb);
        const double bb = inputs.Get(Component::SigmaBb);
        if (!(aa >= 0.0) || !(bb >= 0.0))
        {
            return KernelStatus::kRefusedOutOfDomain;
        }
        if (std::abs(ab) > GramLimit(aa, bb) * (1.0 + kGramRelativeTolerance))
        {
            return KernelStatus::kRefusedOutOfDomain;
        }
    }

    return KernelStatus::kOk;
}

KernelStatus RoundPointIntoDomain(PointInputs& inputs, double densityTolerance) noexcept {
    struct Spin {
        Component rho;
        Component sigma;
        Component tau;
    };

    constexpr Spin spins[] = {{Component::RhoA, Component::SigmaAa, Component::TauA},
                              {Component::RhoB, Component::SigmaBb, Component::TauB}};
    constexpr double crossTolerance = 1e-10;

    PointInputs rounded = inputs;
    const auto value = [&rounded](Component id) -> double& { return rounded.values[IndexOf(id)]; };
    bool empty = false;

    for (const Spin& spin : spins)
    {
        const double rho = value(spin.rho);

        if (!(rho >= -densityTolerance) || !(value(spin.sigma) >= 0.0) ||
            !(value(spin.tau) >= -densityTolerance))
        {
            return KernelStatus::kRefusedOutOfDomain;
        }

        if (rho <= 0.0)
        {
            value(spin.rho) = 0.0;
            value(spin.sigma) = 0.0;
            value(spin.tau) = 0.0;
            empty = true;
        }

        value(spin.tau) = std::max(value(spin.tau), 0.0);
    }

    double& cross = value(Component::SigmaAb);
    const double limit = GramLimit(value(Component::SigmaAa), value(Component::SigmaBb));

    if (empty)
    {
        cross = 0.0;
    } else if (!(std::abs(cross) <= limit * (1.0 + crossTolerance)))
    {
        return KernelStatus::kRefusedOutOfDomain;
    } else
    {
        cross = std::clamp(cross, -limit, limit);
    }

    inputs = rounded;
    return KernelStatus::kOk;
}

KernelStatus XcFunctional::EvaluatePointChecked(const PointInputs& inputs,
                                                PointResult& result) const {
    const KernelStatus valid = ValidatePointDomain(inputs, RequiredMask());
    if (valid != KernelStatus::kOk)
    {
        return valid;
    }
    return EvaluatePoint(inputs, result);
}

SchemaVersion ContractVersion() noexcept {
    return kSchemaVersion;
}

void FoldIntoResult(const XcKernelValue& value,
                    const ComponentMask& mask,
                    PointResult& result) noexcept {
    result.version = kSchemaVersion;
    result.mask = mask;
    result.exc = value.exc;

    // A slot the mask does not name keeps its zero.
    const std::array<std::pair<Component, double>, 8> named{{
        {Component::RhoA, value.vrhoA},
        {Component::RhoB, value.vrhoB},
        {Component::SigmaAa, value.vsigmaAa},
        {Component::SigmaAb, value.vsigmaAb},
        {Component::SigmaBb, value.vsigmaBb},
        {Component::TauA, value.vtauA},
        {Component::TauB, value.vtauB},
        {Component::Rho, 0.0},
    }};

    for (const auto& [id, number] : named)
    {
        const std::size_t index = IndexOf(id);
        result.first[index] = mask.Test(id) ? number : 0.0;
    }
}

ComponentMask XcFunctional::SecondDerivativeMask() const noexcept {
    return {};
}

ExactExchange XcFunctional::ExactExchangeParts() const noexcept {
    return {ExchangeFraction(), 0.0, 0.0};
}

NonlocalCorrelation XcFunctional::NonlocalCorrelationPart() const noexcept {
    return {};
}

KernelStatus XcFunctional::EvaluatePointWithSecondDerivatives(const PointInputs&,
                                                              std::span<const double>,
                                                              PointResult&,
                                                              PointSecondDerivative&) const {
    return KernelStatus::kRefusedUnsupportedCapability;
}

KernelStatus XcFunctional::EvaluatePointMaterialising(const PointInputs&,
                                                      PointResult&,
                                                      PointSecondDerivativeMatrix&) const {
    return KernelStatus::kRefusedUnsupportedCapability;
}

KernelStatus XcFunctional::EvaluatePointWithThirdDerivatives(const PointInputs&,
                                                             std::span<const double>,
                                                             PointResult&,
                                                             std::span<double>) const {
    return KernelStatus::kRefusedUnsupportedCapability;
}

ComponentMask XcFunctional::ThirdDerivativeMask() const noexcept {
    return {};
}

KernelStatus XcFunctional::EvaluatePointMaterialisingThirdDerivatives(
    const PointInputs&, PointResult&, PointThirdDerivativeTensor&) const {
    return KernelStatus::kRefusedUnsupportedCapability;
}

KernelStatus XcFunctional::EvaluateBatch(const BatchPointInputs&, BatchPointOutputs&) const {
    return KernelStatus::kRefusedUnsupportedCapability;
}

XcKernelValue XcFunctional::Evaluate(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) const noexcept {
    PointInputs inputs;
    inputs.Set(Component::RhoA, rhoA);
    inputs.Set(Component::RhoB, rhoB);
    inputs.Set(Component::SigmaAa, sigmaAa);
    inputs.Set(Component::SigmaAb, sigmaAb);
    inputs.Set(Component::SigmaBb, sigmaBb);

    PointResult result;
    if (EvaluatePoint(inputs, result) != KernelStatus::kOk)
    {
        return {};
    }

    XcKernelValue value;
    value.exc = result.exc;
    value.vrhoA = result.first[IndexOf(Component::RhoA)];
    value.vrhoB = result.first[IndexOf(Component::RhoB)];
    value.vsigmaAa = result.first[IndexOf(Component::SigmaAa)];
    value.vsigmaAb = result.first[IndexOf(Component::SigmaAb)];
    value.vsigmaBb = result.first[IndexOf(Component::SigmaBb)];
    value.vtauA = result.first[IndexOf(Component::TauA)];
    value.vtauB = result.first[IndexOf(Component::TauB)];

    return value;
}

} // namespace excgrid
