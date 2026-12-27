#include "excgrid/kernel.hpp"
#include "excgrid/kernels.hpp"

#include <array>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <span>
#include <string_view>
#include <vector>

namespace excgrid {

// The tau tier's hand-written reference, defined in meta_gga_reference.cpp and
// declared at namespace scope so its definition keeps external linkage.
const XcFunctional& MetaGgaReferenceFunctional() noexcept;

// The tau tier's generated kernel and its second-derivative tier, from generated/tau_x.cpp.
XcKernelValue TauXExchange(double rhoA,
                           double rhoB,
                           double sigmaAa,
                           double sigmaAb,
                           double sigmaBb,
                           double tauA,
                           double tauB);
void TauXExchangeSecondDerivatives(double rhoA,
                                   double rhoB,
                                   double sigmaAa,
                                   double sigmaAb,
                                   double sigmaBb,
                                   double tauA,
                                   double tauB,
                                   PointSecondDerivativeMatrix& matrix);

// The TPSS halves' generated kernels and tiers, from generated/tpss_exchange.cpp and
// generated/tpss_correlation.cpp.
XcKernelValue TpssExchange(double rhoA,
                           double rhoB,
                           double sigmaAa,
                           double sigmaAb,
                           double sigmaBb,
                           double tauA,
                           double tauB);
void TpssExchangeSecondDerivatives(double rhoA,
                                   double rhoB,
                                   double sigmaAa,
                                   double sigmaAb,
                                   double sigmaBb,
                                   double tauA,
                                   double tauB,
                                   PointSecondDerivativeMatrix& matrix);
XcKernelValue TpssCorrelation(double rhoA,
                              double rhoB,
                              double sigmaAa,
                              double sigmaAb,
                              double sigmaBb,
                              double tauA,
                              double tauB);
void TpssCorrelationSecondDerivatives(double rhoA,
                                      double rhoB,
                                      double sigmaAa,
                                      double sigmaAb,
                                      double sigmaBb,
                                      double tauA,
                                      double tauB,
                                      PointSecondDerivativeMatrix& matrix);

// The r2SCAN and SCAN halves, from generated/r2scan_exchange.cpp,
// generated/r2scan_correlation.cpp, generated/scan_exchange.cpp and
// generated/scan_correlation.cpp.
XcKernelValue R2ScanExchange(double rhoA,
                             double rhoB,
                             double sigmaAa,
                             double sigmaAb,
                             double sigmaBb,
                             double tauA,
                             double tauB);
void R2ScanExchangeSecondDerivatives(double rhoA,
                                     double rhoB,
                                     double sigmaAa,
                                     double sigmaAb,
                                     double sigmaBb,
                                     double tauA,
                                     double tauB,
                                     PointSecondDerivativeMatrix& matrix);
XcKernelValue R2ScanCorrelation(double rhoA,
                                double rhoB,
                                double sigmaAa,
                                double sigmaAb,
                                double sigmaBb,
                                double tauA,
                                double tauB);
void R2ScanCorrelationSecondDerivatives(double rhoA,
                                        double rhoB,
                                        double sigmaAa,
                                        double sigmaAb,
                                        double sigmaBb,
                                        double tauA,
                                        double tauB,
                                        PointSecondDerivativeMatrix& matrix);
XcKernelValue ScanExchange(double rhoA,
                           double rhoB,
                           double sigmaAa,
                           double sigmaAb,
                           double sigmaBb,
                           double tauA,
                           double tauB);
void ScanExchangeSecondDerivatives(double rhoA,
                                   double rhoB,
                                   double sigmaAa,
                                   double sigmaAb,
                                   double sigmaBb,
                                   double tauA,
                                   double tauB,
                                   PointSecondDerivativeMatrix& matrix);
XcKernelValue ScanCorrelation(double rhoA,
                              double rhoB,
                              double sigmaAa,
                              double sigmaAb,
                              double sigmaBb,
                              double tauA,
                              double tauB);
void ScanCorrelationSecondDerivatives(double rhoA,
                                      double rhoB,
                                      double sigmaAa,
                                      double sigmaAb,
                                      double sigmaBb,
                                      double tauA,
                                      double tauB,
                                      PointSecondDerivativeMatrix& matrix);

namespace {
// The components each tier spans: a prefix of the identifier table, in identifier
// order, so a component's kernel slot is its own identifier value.
constexpr std::size_t kLdaTierComponents = 2;
constexpr std::size_t kGgaTierComponents = 5;
constexpr std::size_t kTauTierComponents = 7;

static_assert(static_cast<std::size_t>(Component::RhoB) == kLdaTierComponents - 1,
              "an LDA tier is emitted over (rhoA, rhoB) in identifier order");
static_assert(static_cast<std::size_t>(Component::SigmaBb) == kGgaTierComponents - 1,
              "a GGA tier is emitted over rhoA..sigmaBb in identifier order");
static_assert(ComponentMask::Collinear().ActiveCount() == kTauTierComponents,
              "the tau tier's kernels are emitted over the seven collinear components; the "
              "collinear set has changed, so the tau-tier .ey files (tau_x, tpss_exchange, "
              "tpss_correlation) must be regenerated against it");
static_assert(static_cast<std::size_t>(Component::RhoA) == 0 &&
                  static_cast<std::size_t>(Component::TauB) == kTauTierComponents - 1,
              "the tau tier's kernel argument order is the identifier order RhoA..TauB");
static_assert(kTauTierComponents <= kSecondDerivativeCapacity,
              "the tau tier's packing is wider than the contract's second-derivative capacity");

[[nodiscard]] constexpr ComponentMask TierMask(std::size_t components) noexcept {
    ComponentMask mask;

    for (std::size_t component = 0; component < components; ++component)
    {
        mask.Set(static_cast<Component>(component));
    }

    return mask;
}

// The contract's upper-triangle index over `active` components: (i, j), i <= j,
// at i*active - i*(i-1)/2 + (j-i).
[[nodiscard]] constexpr std::size_t PackedIndex(std::size_t i,
                                                std::size_t j,
                                                std::size_t active) noexcept {
    return i * active - i * (i - 1) / 2 + (j - i);
}

// The caller's mask restricted to the tier's components, with each one's kernel argument slot.
template <std::size_t Components> struct TierSlots {
    ComponentMask mask{}; ///< The intersection: what a result or matrix is over.
    std::size_t active = 0; ///< Its active-component count.
    std::array<std::size_t, Components> slot{}; ///< Kernel slot, per active component.
};

// Reads a caller's mask onto the generated kernel's argument order.
template <std::size_t Components>
[[nodiscard]] constexpr TierSlots<Components> TierSlotsOf(const ComponentMask& caller) noexcept {
    TierSlots<Components> slots;

    for (std::size_t component = 0; component < Components; ++component)
    {
        const auto id = static_cast<Component>(component);

        if (caller.Test(id))
        {
            slots.mask.Set(id);
            slots.slot[slots.active] = component;
            ++slots.active;
        }
    }

    return slots;
}

// One entry of the generated tier's upper-triangle packing, read at (min, max).
template <std::size_t Components>
[[nodiscard]] constexpr double GeneratedEntry(const PointSecondDerivativeMatrix& matrix,
                                              std::size_t a,
                                              std::size_t b) noexcept {
    return matrix.upper[PackedIndex(a < b ? a : b, a < b ? b : a, Components)];
}

// The contracted entry point, taken from the materialised matrix so that the two
// entry points cannot disagree.
template <std::size_t Components>
[[nodiscard]] KernelStatus ContractFromMatrix(const TierSlots<Components>& slots,
                                              const PointSecondDerivativeMatrix& generated,
                                              std::span<const double> rightHandSide,
                                              PointSecondDerivative& second) noexcept {
    if (slots.active == 0 || rightHandSide.size() % slots.active != 0)
    {
        return KernelStatus::kRefusedUnsupportedCombination;
    }

    if (rightHandSide.size() > kSecondDerivativeCapacity)
    {
        return KernelStatus::kRefusedExhaustedCapacity;
    }

    const std::size_t rightHandSides = rightHandSide.size() / slots.active;
    second.mask = slots.mask;
    second.rightHandSides = rightHandSides;

    for (std::size_t side = 0; side < rightHandSides; ++side)
    {
        for (std::size_t i = 0; i < slots.active; ++i)
        {
            double contracted = 0.0;

            for (std::size_t j = 0; j < slots.active; ++j)
            {
                contracted += GeneratedEntry<Components>(generated, slots.slot[i], slots.slot[j]) *
                              rightHandSide[side * slots.active + j];
            }

            second.contracted[side * slots.active + i] = contracted;
        }
    }

    return KernelStatus::kOk;
}

// The contract's upper-simplex index over the active components: entry
// (i, j, k), i <= j <= k, at k(k+1)(k+2)/6 + j(j+1)/2 + i.  The index depends
// only on the three components, so a narrow tier's tensor is a prefix of a
// wider one's packing.
[[nodiscard]] constexpr std::size_t ThirdTensorIndex(std::size_t a,
                                                     std::size_t b,
                                                     std::size_t c) noexcept {
    const std::size_t low = a < b ? (a < c ? a : c) : (b < c ? b : c);
    const std::size_t high = a > b ? (a > c ? a : c) : (b > c ? b : c);
    const std::size_t middle = a + b + c - low - high;

    return high * (high + 1) * (high + 2) / 6 + middle * (middle + 1) / 2 + low;
}

// How many entries a symmetric third tensor over `active` components carries.
[[nodiscard]] constexpr std::size_t ThirdTensorEntryCount(std::size_t active) noexcept {
    return active * (active + 1) * (active + 2) / 6;
}

// One entry of the generated tensor, read at its slot triple.
[[nodiscard]] constexpr double GeneratedThirdEntry(const PointThirdDerivativeTensor& tensor,
                                                   std::size_t a,
                                                   std::size_t b,
                                                   std::size_t c) noexcept {
    return tensor.upper[ThirdTensorIndex(a, b, c)];
}

// The contracted entry point, taken from the materialised tensor so that the
// two cannot disagree.  `rightHandSide` holds K pairs (u, v) back to back.
template <std::size_t Components>
[[nodiscard]] KernelStatus ContractFromThirdTensor(const TierSlots<Components>& slots,
                                                   const PointThirdDerivativeTensor& generated,
                                                   std::span<const double> rightHandSide,
                                                   std::span<double> contracted) noexcept {
    if (slots.active == 0)
    {
        return KernelStatus::kRefusedUnsupportedCombination;
    }

    const std::size_t pairWidth = 2 * slots.active;

    if (rightHandSide.size() % pairWidth != 0)
    {
        return KernelStatus::kRefusedUnsupportedCombination;
    }

    const std::size_t pairs = rightHandSide.size() / pairWidth;

    if (contracted.size() < pairs * slots.active)
    {
        return KernelStatus::kRefusedUnsupportedCombination;
    }

    for (std::size_t pair = 0; pair < pairs; ++pair)
    {
        const double* u = rightHandSide.data() + pair * pairWidth;
        const double* v = u + slots.active;

        for (std::size_t i = 0; i < slots.active; ++i)
        {
            double value = 0.0;

            for (std::size_t j = 0; j < slots.active; ++j)
            {
                for (std::size_t l = 0; l < slots.active; ++l)
                {
                    value += GeneratedThirdEntry(generated, slots.slot[i], slots.slot[j],
                                                 slots.slot[l]) *
                             u[j] * v[l];
                }
            }

            contracted[pair * slots.active + i] = value;
        }
    }

    return KernelStatus::kOk;
}

// Re-packs the generated matrix onto the caller's mask; an entry with no value is a zero.
template <std::size_t Components>
[[nodiscard]] constexpr PointSecondDerivativeMatrix RepackMatrix(
    const TierSlots<Components>& slots,
    const PointSecondDerivativeMatrix& generated) noexcept {
    PointSecondDerivativeMatrix matrix;
    matrix.mask = slots.mask;

    for (std::size_t i = 0; i < slots.active; ++i)
    {
        for (std::size_t j = i; j < slots.active; ++j)
        {
            matrix.upper[PackedIndex(i, j, slots.active)] =
                GeneratedEntry<Components>(generated, slots.slot[i], slots.slot[j]);
        }
    }

    return matrix;
}

// Re-packs the generated third tensor onto the caller's mask; an entry with no
// value is a zero.
template <std::size_t Components>
[[nodiscard]] PointThirdDerivativeTensor RepackThirdTensor(
    const TierSlots<Components>& slots,
    const PointThirdDerivativeTensor& generated) noexcept {
    PointThirdDerivativeTensor tensor;
    tensor.mask = slots.mask;

    for (std::size_t i = 0; i < slots.active; ++i)
    {
        for (std::size_t j = i; j < slots.active; ++j)
        {
            for (std::size_t k = j; k < slots.active; ++k)
            {
                tensor.upper[ThirdTensorIndex(i, j, k)] =
                    GeneratedThirdEntry(generated, slots.slot[i], slots.slot[j], slots.slot[k]);
            }
        }
    }

    return tensor;
}

// A two-wide LDA tier's matrix placed in the five-wide GGA packing; the rest stays zero.
[[nodiscard]] constexpr PointSecondDerivativeMatrix WidenLdaMatrix(
    const PointSecondDerivativeMatrix& narrow) noexcept {
    PointSecondDerivativeMatrix wide;

    for (std::size_t i = 0; i < kLdaTierComponents; ++i)
    {
        for (std::size_t j = i; j < kLdaTierComponents; ++j)
        {
            wide.upper[PackedIndex(i, j, kGgaTierComponents)] =
                narrow.upper[PackedIndex(i, j, kLdaTierComponents)];
        }
    }

    return wide;
}

// A pure functional: one generated kernel, no exact-exchange fraction, and its
// optional second-derivative tier.
// The batch contract's structural check: every input and output span, and the
// per-point status, has the batch's length, and the uniform mask contains the
// functional's required components.  Nothing is written on a refusal.
[[nodiscard]] KernelStatus ValidateBatchShape(const BatchPointInputs& inputs,
                                              const BatchPointOutputs& outputs,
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

    if (!lengths || (inputs.mask.bits & required.bits) != required.bits)
    {
        return KernelStatus::kRefusedUnsupportedCombination;
    }

    return KernelStatus::kOk;
}

// One kernel value written into the batch's eight arrays at point i.
void WriteBatchPoint(const XcKernelValue& value, BatchPointOutputs& outputs,
                     std::size_t i) noexcept {
    outputs.exc[i] = value.exc;
    outputs.vrhoA[i] = value.vrhoA;
    outputs.vrhoB[i] = value.vrhoB;
    outputs.vsigmaAa[i] = value.vsigmaAa;
    outputs.vsigmaAb[i] = value.vsigmaAb;
    outputs.vsigmaBb[i] = value.vsigmaBb;
    outputs.vtauA[i] = value.vtauA;
    outputs.vtauB[i] = value.vtauB;
}

class PureFunctional final : public XcFunctional {
public:
    PureFunctional(std::string_view name,
                   bool usesGradient,
                   LdaKernel lda,
                   GgaKernel gga,
                   LdaSecondDerivative ldaSecondDerivative = nullptr,
                   GgaSecondDerivative ggaSecondDerivative = nullptr,
                   LdaThirdDerivative ldaThirdDerivative = nullptr,
                   GgaThirdDerivative ggaThirdDerivative = nullptr) noexcept :
        _name(name), _usesGradient(usesGradient), _lda(lda), _gga(gga),
        _ldaSecondDerivative(ldaSecondDerivative), _ggaSecondDerivative(ggaSecondDerivative),
        _ldaThirdDerivative(ldaThirdDerivative), _ggaThirdDerivative(ggaThirdDerivative) {}

    [[nodiscard]] bool UsesGradient() const override {
        return _usesGradient;
    }

    [[nodiscard]] double ExchangeFraction() const override {
        return 0.0;
    }

    [[nodiscard]] ComponentMask RequiredMask() const override {
        ComponentMask mask;
        mask.Set(Component::RhoA);
        mask.Set(Component::RhoB);
        if (_usesGradient)
        {
            mask.Set(Component::SigmaAa);
            mask.Set(Component::SigmaAb);
            mask.Set(Component::SigmaBb);
        }
        return mask;
    }

    [[nodiscard]] KernelStatus EvaluatePoint(const PointInputs& inputs,
                                             PointResult& result) const override {
        XcKernelValue value;
        if (_usesGradient)
        {
            value = _gga(inputs.Get(Component::RhoA),
                         inputs.Get(Component::RhoB),
                         inputs.Get(Component::SigmaAa),
                         inputs.Get(Component::SigmaAb),
                         inputs.Get(Component::SigmaBb));
        } else
        {
            value = _lda(inputs.Get(Component::RhoA), inputs.Get(Component::RhoB));
        }

        FoldIntoResult(value, inputs.mask, result);
        return KernelStatus::kOk;
    }

    /// One batch over the uniform SoA view: the static kernel pointer is called
    /// per point, so no virtual call sits in the loop.
    [[nodiscard]] KernelStatus EvaluateBatch(const BatchPointInputs& inputs,
                                             BatchPointOutputs& outputs) const override {
        const KernelStatus validation = ValidateBatchShape(inputs, outputs, RequiredMask());

        if (validation != KernelStatus::kOk)
        {
            return validation;
        }

        for (std::size_t i = 0; i < inputs.size(); ++i)
        {
            const XcKernelValue value =
                _usesGradient
                    ? _gga(inputs.rhoA[i], inputs.rhoB[i], inputs.sigmaAa[i],
                           inputs.sigmaAb[i], inputs.sigmaBb[i])
                    : _lda(inputs.rhoA[i], inputs.rhoB[i]);
            WriteBatchPoint(value, outputs, i);
            outputs.pointStatus[i] = KernelStatus::kOk;
        }

        return KernelStatus::kOk;
    }

    /// The tier spans the kernel's own components: two for LDA, five for GGA.
    [[nodiscard]] ComponentMask SecondDerivativeMask() const noexcept override {
        if (_usesGradient ? _ggaSecondDerivative == nullptr : _ldaSecondDerivative == nullptr)
        {
            return {};
        }

        return TierMask(_usesGradient ? kGgaTierComponents : kLdaTierComponents);
    }

    [[nodiscard]] KernelStatus EvaluatePointWithSecondDerivatives(
        const PointInputs& inputs,
        std::span<const double> rightHandSide,
        PointResult& result,
        PointSecondDerivative& second) const override {
        const KernelStatus coverage =
            SecondDerivativeStatus(inputs.mask, RequiredMask(), SecondDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        PointSecondDerivativeMatrix generated;

        if (_usesGradient)
        {
            const TierSlots<kGgaTierComponents> slots =
                TierSlotsOf<kGgaTierComponents>(inputs.mask);
            _ggaSecondDerivative(inputs.Get(Component::RhoA), inputs.Get(Component::RhoB),
                                 inputs.Get(Component::SigmaAa), inputs.Get(Component::SigmaAb),
                                 inputs.Get(Component::SigmaBb), generated);

            const KernelStatus contracted = ContractFromMatrix<kGgaTierComponents>(
                slots, generated, rightHandSide, second);

            if (contracted != KernelStatus::kOk)
            {
                return contracted;
            }
        } else
        {
            const TierSlots<kLdaTierComponents> slots =
                TierSlotsOf<kLdaTierComponents>(inputs.mask);
            _ldaSecondDerivative(inputs.Get(Component::RhoA), inputs.Get(Component::RhoB),
                                 generated);

            const KernelStatus contracted = ContractFromMatrix<kLdaTierComponents>(
                slots, generated, rightHandSide, second);

            if (contracted != KernelStatus::kOk)
            {
                return contracted;
            }
        }

        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] KernelStatus EvaluatePointMaterialising(
        const PointInputs& inputs,
        PointResult& result,
        PointSecondDerivativeMatrix& matrix) const override {
        const KernelStatus coverage =
            SecondDerivativeStatus(inputs.mask, RequiredMask(), SecondDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        PointSecondDerivativeMatrix generated;

        if (_usesGradient)
        {
            _ggaSecondDerivative(inputs.Get(Component::RhoA), inputs.Get(Component::RhoB),
                                 inputs.Get(Component::SigmaAa), inputs.Get(Component::SigmaAb),
                                 inputs.Get(Component::SigmaBb), generated);
            matrix = RepackMatrix<kGgaTierComponents>(TierSlotsOf<kGgaTierComponents>(inputs.mask),
                                                      generated);
        } else
        {
            _ldaSecondDerivative(inputs.Get(Component::RhoA), inputs.Get(Component::RhoB),
                                 generated);
            matrix = RepackMatrix<kLdaTierComponents>(TierSlotsOf<kLdaTierComponents>(inputs.mask),
                                                      generated);
        }

        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

    /// The third tier spans the kernel's own components, when it carries one.
    [[nodiscard]] ComponentMask ThirdDerivativeMask() const noexcept override {
        if (_usesGradient ? _ggaThirdDerivative == nullptr : _ldaThirdDerivative == nullptr)
        {
            return {};
        }

        return TierMask(_usesGradient ? kGgaTierComponents : kLdaTierComponents);
    }

    [[nodiscard]] KernelStatus EvaluatePointWithThirdDerivatives(
        const PointInputs& inputs,
        std::span<const double> rightHandSide,
        PointResult& result,
        std::span<double> contracted) const override {
        const KernelStatus coverage =
            ThirdDerivativeStatus(inputs.mask, RequiredMask(), ThirdDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        PointThirdDerivativeTensor generated;
        KernelStatus status = KernelStatus::kOk;

        if (_usesGradient)
        {
            const TierSlots<kGgaTierComponents> slots =
                TierSlotsOf<kGgaTierComponents>(inputs.mask);
            _ggaThirdDerivative(inputs.Get(Component::RhoA), inputs.Get(Component::RhoB),
                                inputs.Get(Component::SigmaAa), inputs.Get(Component::SigmaAb),
                                inputs.Get(Component::SigmaBb), generated);
            status = ContractFromThirdTensor<kGgaTierComponents>(slots, generated, rightHandSide,
                                                                 contracted);
        } else
        {
            const TierSlots<kLdaTierComponents> slots =
                TierSlotsOf<kLdaTierComponents>(inputs.mask);
            _ldaThirdDerivative(inputs.Get(Component::RhoA), inputs.Get(Component::RhoB),
                                generated);
            status = ContractFromThirdTensor<kLdaTierComponents>(slots, generated, rightHandSide,
                                                                 contracted);
        }

        if (status != KernelStatus::kOk)
        {
            return status;
        }

        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] KernelStatus EvaluatePointMaterialisingThirdDerivatives(
        const PointInputs& inputs,
        PointResult& result,
        PointThirdDerivativeTensor& tensor) const override {
        const KernelStatus coverage =
            ThirdDerivativeStatus(inputs.mask, RequiredMask(), ThirdDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        PointThirdDerivativeTensor generated;

        if (_usesGradient)
        {
            _ggaThirdDerivative(inputs.Get(Component::RhoA), inputs.Get(Component::RhoB),
                                inputs.Get(Component::SigmaAa), inputs.Get(Component::SigmaAb),
                                inputs.Get(Component::SigmaBb), generated);
            tensor = RepackThirdTensor<kGgaTierComponents>(
                TierSlotsOf<kGgaTierComponents>(inputs.mask), generated);
        } else
        {
            _ldaThirdDerivative(inputs.Get(Component::RhoA), inputs.Get(Component::RhoB),
                                generated);
            tensor = RepackThirdTensor<kLdaTierComponents>(
                TierSlotsOf<kLdaTierComponents>(inputs.mask), generated);
        }

        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

private:
    /// The generated kernel's value at the point.
    [[nodiscard]] XcKernelValue Value(const PointInputs& inputs) const noexcept {
        if (_usesGradient)
        {
            return _gga(inputs.Get(Component::RhoA), inputs.Get(Component::RhoB),
                        inputs.Get(Component::SigmaAa), inputs.Get(Component::SigmaAb),
                        inputs.Get(Component::SigmaBb));
        }

        return _lda(inputs.Get(Component::RhoA), inputs.Get(Component::RhoB));
    }

    std::string_view _name;
    bool _usesGradient;
    LdaKernel _lda;
    GgaKernel _gga;
    LdaSecondDerivative _ldaSecondDerivative;
    GgaSecondDerivative _ggaSecondDerivative;
    LdaThirdDerivative _ldaThirdDerivative;
    GgaThirdDerivative _ggaThirdDerivative;
};

// The tau tier: one generated meta-GGA kernel and its second-derivative tier, packed
// over the kernel's seven argument slots and intersected with the caller's mask.  The
// seven-argument shape has no pointer type in kernel.hpp; these two do.
using TauKernel = XcKernelValue (*)(double rhoA,
                                    double rhoB,
                                    double sigmaAa,
                                    double sigmaAb,
                                    double sigmaBb,
                                    double tauA,
                                    double tauB);
using TauSecondDerivative = void (*)(double rhoA,
                                     double rhoB,
                                     double sigmaAa,
                                     double sigmaAb,
                                     double sigmaBb,
                                     double tauA,
                                     double tauB,
                                     PointSecondDerivativeMatrix& matrix);
using TauThirdDerivative = void (*)(double rhoA,
                                    double rhoB,
                                    double sigmaAa,
                                    double sigmaAb,
                                    double sigmaBb,
                                    double tauA,
                                    double tauB,
                                    PointThirdDerivativeTensor& tensor);

class TauTierFunctional final : public XcFunctional {
public:
    constexpr TauTierFunctional(std::string_view name,
                                TauKernel kernel,
                                TauSecondDerivative secondDerivative,
                                TauThirdDerivative thirdDerivative) noexcept :
        _name(name), _kernel(kernel), _secondDerivative(secondDerivative),
        _thirdDerivative(thirdDerivative) {}

    [[nodiscard]] bool UsesGradient() const override {
        return true;
    }

    [[nodiscard]] double ExchangeFraction() const override {
        return 0.0;
    }

    [[nodiscard]] ComponentMask RequiredMask() const override {
        return ComponentMask::Collinear();
    }

    [[nodiscard]] ComponentMask SecondDerivativeMask() const noexcept override {
        return TierMask(kTauTierComponents);
    }

    [[nodiscard]] KernelStatus EvaluatePoint(const PointInputs& inputs,
                                             PointResult& result) const override {
        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] KernelStatus EvaluatePointWithSecondDerivatives(
        const PointInputs& inputs,
        std::span<const double> rightHandSide,
        PointResult& result,
        PointSecondDerivative& second) const override {
        const KernelStatus coverage =
            SecondDerivativeStatus(inputs.mask, RequiredMask(), SecondDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        const TierSlots<kTauTierComponents> slots = TierSlotsOf<kTauTierComponents>(inputs.mask);

        PointSecondDerivativeMatrix generated;
        FillGeneratedMatrix(inputs, generated);

        const KernelStatus contracted =
            ContractFromMatrix<kTauTierComponents>(slots, generated, rightHandSide, second);

        if (contracted != KernelStatus::kOk)
        {
            return contracted;
        }

        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] KernelStatus EvaluatePointMaterialising(
        const PointInputs& inputs,
        PointResult& result,
        PointSecondDerivativeMatrix& matrix) const override {
        const KernelStatus coverage =
            SecondDerivativeStatus(inputs.mask, RequiredMask(), SecondDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        PointSecondDerivativeMatrix generated;
        FillGeneratedMatrix(inputs, generated);

        matrix = RepackMatrix<kTauTierComponents>(
            TierSlotsOf<kTauTierComponents>(inputs.mask), generated);

        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] ComponentMask ThirdDerivativeMask() const noexcept override {
        return _thirdDerivative == nullptr ? ComponentMask{} : TierMask(kTauTierComponents);
    }

    [[nodiscard]] KernelStatus EvaluatePointWithThirdDerivatives(
        const PointInputs& inputs,
        std::span<const double> rightHandSide,
        PointResult& result,
        std::span<double> contracted) const override {
        const KernelStatus coverage =
            ThirdDerivativeStatus(inputs.mask, RequiredMask(), ThirdDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        const TierSlots<kTauTierComponents> slots = TierSlotsOf<kTauTierComponents>(inputs.mask);

        PointThirdDerivativeTensor generated;
        FillGeneratedTensor(inputs, generated);

        const KernelStatus status = ContractFromThirdTensor<kTauTierComponents>(
            slots, generated, rightHandSide, contracted);

        if (status != KernelStatus::kOk)
        {
            return status;
        }

        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] KernelStatus EvaluatePointMaterialisingThirdDerivatives(
        const PointInputs& inputs,
        PointResult& result,
        PointThirdDerivativeTensor& tensor) const override {
        const KernelStatus coverage =
            ThirdDerivativeStatus(inputs.mask, RequiredMask(), ThirdDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        PointThirdDerivativeTensor generated;
        FillGeneratedTensor(inputs, generated);

        tensor = RepackThirdTensor<kTauTierComponents>(
            TierSlotsOf<kTauTierComponents>(inputs.mask), generated);

        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

private:
    /// The generated kernel's value at the point.
    [[nodiscard]] XcKernelValue Value(const PointInputs& inputs) const noexcept {
        return _kernel(inputs.Get(Component::RhoA),
                       inputs.Get(Component::RhoB),
                       inputs.Get(Component::SigmaAa),
                       inputs.Get(Component::SigmaAb),
                       inputs.Get(Component::SigmaBb),
                       inputs.Get(Component::TauA),
                       inputs.Get(Component::TauB));
    }

    /// The generated matrix, in the generated tier's own packing.
    void FillGeneratedMatrix(const PointInputs& inputs,
                             PointSecondDerivativeMatrix& matrix) const noexcept {
        _secondDerivative(inputs.Get(Component::RhoA),
                          inputs.Get(Component::RhoB),
                          inputs.Get(Component::SigmaAa),
                          inputs.Get(Component::SigmaAb),
                          inputs.Get(Component::SigmaBb),
                          inputs.Get(Component::TauA),
                          inputs.Get(Component::TauB),
                          matrix);
    }

    /// The generated tensor, in the generated tier's own packing.
    void FillGeneratedTensor(const PointInputs& inputs,
                             PointThirdDerivativeTensor& tensor) const noexcept {
        _thirdDerivative(inputs.Get(Component::RhoA),
                         inputs.Get(Component::RhoB),
                         inputs.Get(Component::SigmaAa),
                         inputs.Get(Component::SigmaAb),
                         inputs.Get(Component::SigmaBb),
                         inputs.Get(Component::TauA),
                         inputs.Get(Component::TauB),
                         tensor);
    }

    std::string_view _name;
    TauKernel _kernel;
    TauSecondDerivative _secondDerivative;
    TauThirdDerivative _thirdDerivative;
};

// A tau-tier recipe: a weighted sum of meta-GGA kernels, each with its own
// second-derivative tier.  The combined TPSS entry is its only shipped member.
class TauRecipeFunctional final : public XcFunctional {
public:
    /// One weighted kernel of the recipe, with its second- and third-derivative tiers.
    struct Term {
        TauKernel kernel;
        TauSecondDerivative secondDerivative;
        TauThirdDerivative thirdDerivative;
        double weight;
    };

    template <std::size_t N>
    TauRecipeFunctional(std::string_view name, const std::array<Term, N>& terms) noexcept :
        _name(name), _terms(terms.begin(), terms.end()) {}

    [[nodiscard]] bool UsesGradient() const override {
        return true;
    }

    [[nodiscard]] double ExchangeFraction() const override {
        return 0.0;
    }

    [[nodiscard]] ComponentMask RequiredMask() const override {
        return ComponentMask::Collinear();
    }

    [[nodiscard]] ComponentMask SecondDerivativeMask() const noexcept override {
        return TierMask(kTauTierComponents);
    }

    [[nodiscard]] KernelStatus EvaluatePoint(const PointInputs& inputs,
                                             PointResult& result) const override {
        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] KernelStatus EvaluatePointWithSecondDerivatives(
        const PointInputs& inputs,
        std::span<const double> rightHandSide,
        PointResult& result,
        PointSecondDerivative& second) const override {
        const KernelStatus coverage =
            SecondDerivativeStatus(inputs.mask, RequiredMask(), SecondDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        const TierSlots<kTauTierComponents> slots = TierSlotsOf<kTauTierComponents>(inputs.mask);
        const KernelStatus contracted = ContractFromMatrix<kTauTierComponents>(
            slots, GeneratedMatrix(inputs), rightHandSide, second);

        if (contracted != KernelStatus::kOk)
        {
            return contracted;
        }

        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] KernelStatus EvaluatePointMaterialising(
        const PointInputs& inputs,
        PointResult& result,
        PointSecondDerivativeMatrix& matrix) const override {
        const KernelStatus coverage =
            SecondDerivativeStatus(inputs.mask, RequiredMask(), SecondDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        matrix = RepackMatrix<kTauTierComponents>(
            TierSlotsOf<kTauTierComponents>(inputs.mask), GeneratedMatrix(inputs));

        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] ComponentMask ThirdDerivativeMask() const noexcept override {
        if (!ThirdTierIsComplete())
        {
            return {};
        }

        return TierMask(kTauTierComponents);
    }

    [[nodiscard]] KernelStatus EvaluatePointWithThirdDerivatives(
        const PointInputs& inputs,
        std::span<const double> rightHandSide,
        PointResult& result,
        std::span<double> contracted) const override {
        const KernelStatus coverage =
            ThirdDerivativeStatus(inputs.mask, RequiredMask(), ThirdDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        const KernelStatus status = ContractFromThirdTensor<kTauTierComponents>(
            TierSlotsOf<kTauTierComponents>(inputs.mask), GeneratedTensor(inputs), rightHandSide,
            contracted);

        if (status != KernelStatus::kOk)
        {
            return status;
        }

        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] KernelStatus EvaluatePointMaterialisingThirdDerivatives(
        const PointInputs& inputs,
        PointResult& result,
        PointThirdDerivativeTensor& tensor) const override {
        const KernelStatus coverage =
            ThirdDerivativeStatus(inputs.mask, RequiredMask(), ThirdDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        tensor = RepackThirdTensor<kTauTierComponents>(
            TierSlotsOf<kTauTierComponents>(inputs.mask), GeneratedTensor(inputs));

        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

private:
    /// Whether every term carries a third-derivative tier.
    [[nodiscard]] bool ThirdTierIsComplete() const noexcept {
        for (const Term& term : _terms)
        {
            if (term.thirdDerivative == nullptr)
            {
                return false;
            }
        }

        return !_terms.empty();
    }

    /// The weighted sum of the terms' kernels at the point.
    [[nodiscard]] XcKernelValue Value(const PointInputs& inputs) const noexcept {
        XcKernelValue value;

        for (const Term& term : _terms)
        {
            const XcKernelValue part =
                term.kernel(inputs.Get(Component::RhoA),
                            inputs.Get(Component::RhoB),
                            inputs.Get(Component::SigmaAa),
                            inputs.Get(Component::SigmaAb),
                            inputs.Get(Component::SigmaBb),
                            inputs.Get(Component::TauA),
                            inputs.Get(Component::TauB));
            value += term.weight * part;
        }

        return value;
    }

    /// The weighted sum of the terms' generated matrices, in the tau packing.
    [[nodiscard]] PointSecondDerivativeMatrix GeneratedMatrix(
        const PointInputs& inputs) const noexcept {
        PointSecondDerivativeMatrix sum;

        for (const Term& term : _terms)
        {
            PointSecondDerivativeMatrix part;
            term.secondDerivative(inputs.Get(Component::RhoA),
                                  inputs.Get(Component::RhoB),
                                  inputs.Get(Component::SigmaAa),
                                  inputs.Get(Component::SigmaAb),
                                  inputs.Get(Component::SigmaBb),
                                  inputs.Get(Component::TauA),
                                  inputs.Get(Component::TauB),
                                  part);

            for (std::size_t k = 0; k < part.upper.size(); ++k)
            {
                sum.upper[k] += term.weight * part.upper[k];
            }
        }

        return sum;
    }

    /// The weighted sum of the terms' generated tensors, in the tau packing.
    [[nodiscard]] PointThirdDerivativeTensor GeneratedTensor(
        const PointInputs& inputs) const noexcept {
        PointThirdDerivativeTensor sum;
        const std::size_t entries = ThirdTensorEntryCount(kTauTierComponents);

        for (const Term& term : _terms)
        {
            PointThirdDerivativeTensor part;
            term.thirdDerivative(inputs.Get(Component::RhoA),
                                 inputs.Get(Component::RhoB),
                                 inputs.Get(Component::SigmaAa),
                                 inputs.Get(Component::SigmaAb),
                                 inputs.Get(Component::SigmaBb),
                                 inputs.Get(Component::TauA),
                                 inputs.Get(Component::TauB),
                                 part);

            for (std::size_t k = 0; k < entries; ++k)
            {
                sum.upper[k] += term.weight * part.upper[k];
            }
        }

        return sum;
    }

    std::string_view _name;
    std::vector<Term> _terms;
};

// The folding rule, checked by the compiler for every recipe below.  A recipe's
// DFT exchange closes two sums on FULL kernels, so a published LSDA coefficient
// is folded down by the GGA one:
//     (LSDA-exchange weight) + (summed full-range GGA-exchange weights)
//         = 1 - fullRange - longRange
//     (summed short-range GGA-exchange weights) = longRange
// and every short-range term carries the functional's own omega bitwise.

/// The role a recipe term's kernel plays.  It travels WITH the weight because
/// the rule reads the two together.
enum class TermRole {
    kLdaExchange, ///< The LSDA exchange kernel - the base the GGA kernels contain.
    kGgaExchange, ///< A FULL GGA exchange kernel (contains its own LSDA part).
    kShortRangeGgaExchange, ///< A FULL short-range GGA exchange kernel at the term's omega.
    kCorrelation, ///< Any correlation kernel: outside the folding rule.
};

/// The rule's tolerance: four orders above the double noise, eleven below the defect.
constexpr double kFoldingRuleTolerance = 1e-12;

/// The full-range DFT exchange a recipe's terms carry: the LSDA and full GGA
/// exchange roles, never a correlation one.
/// \returns The summed full-range exchange weight.
template <typename TermList>
constexpr double FullRangeExchangeWeight(const TermList& terms) noexcept {
    double weight = 0.0;

    for (const auto& term : terms)
    {
        if (term.role == TermRole::kLdaExchange || term.role == TermRole::kGgaExchange)
        {
            weight += term.weight;
        }
    }

    return weight;
}

/// The short-range DFT exchange a recipe's terms carry.
/// \returns The summed short-range exchange weight.
template <typename TermList>
constexpr double ShortRangeExchangeWeight(const TermList& terms) noexcept {
    double weight = 0.0;

    for (const auto& term : terms)
    {
        if (term.role == TermRole::kShortRangeGgaExchange)
        {
            weight += term.weight;
        }
    }

    return weight;
}

/// Every short-range term carries the functional's omega bitwise.
/// \returns True when they do.
template <typename TermList>
constexpr bool ShortRangeOmegaMatches(const TermList& terms, double omega) noexcept {
    for (const auto& term : terms)
    {
        if (term.role == TermRole::kShortRangeGgaExchange && term.omega != omega)
        {
            return false;
        }
    }

    return true;
}

/// The folding rule, over the one term list the compiler checks and the functional
/// is built from.
/// \returns True when both exchange partitions close at the functional's omega.
template <typename TermList>
constexpr bool FoldingRuleHolds(const TermList& terms, ExactExchange exactExchange) noexcept {
    const double fullRangeDifference =
        FullRangeExchangeWeight(terms) - (1.0 - exactExchange.fullRange - exactExchange.longRange);
    const double shortRangeDifference = ShortRangeExchangeWeight(terms) - exactExchange.longRange;

    return fullRangeDifference > -kFoldingRuleTolerance
           && fullRangeDifference < kFoldingRuleTolerance
           && shortRangeDifference > -kFoldingRuleTolerance
           && shortRangeDifference < kFoldingRuleTolerance
           && ShortRangeOmegaMatches(terms, exactExchange.omega);
}

/// A global hybrid's declaration: longRange zero and omega zero.
/// \returns True when the recipe's exchange partition closes.
template <typename TermList>
constexpr bool FoldingRuleHolds(const TermList& terms, double exchangeFraction) noexcept {
    return FoldingRuleHolds(terms, ExactExchange{exchangeFraction, 0.0, 0.0});
}

/// The construction-time half of the guard: a recipe reaching a hybrid's constructor
/// without its own static_assert is refused by name and aborted.
template <typename TermList>
[[noreturn]] void RefuseFoldedRecipe(std::string_view name,
                                     ExactExchange exactExchange,
                                     const TermList& terms) noexcept {
    // The C `stderr` macro, not std::stderr: MSVC defines it as a function-like macro.
    std::fprintf(stderr,
                 "excgrid: the folding rule is violated by the hybrid '%.*s' - its full-range DFT "
                 "exchange weights sum to %.17g and its short-range weights to %.17g, but exact "
                 "exchange {fullRange %.17g, longRange %.17g, omega %.17g} requires %.17g and "
                 "%.17g with every short-range term at the same omega.  A published "
                 "correction-form LSDA coefficient multiplied onto a FULL GGA kernel double "
                 "counts the LSDA exchange; see the HybridFunctional note in "
                 "src/kernels_registry.cpp.\n",
                 static_cast<int>(name.size()),
                 name.data(),
                 FullRangeExchangeWeight(terms),
                 ShortRangeExchangeWeight(terms),
                 exactExchange.fullRange,
                 exactExchange.longRange,
                 exactExchange.omega,
                 1.0 - exactExchange.fullRange - exactExchange.longRange,
                 exactExchange.longRange);
    std::abort();
}

// A hybrid: a weighted sum of kernels plus the exact-exchange fraction.  B3LYP is
// published as 0.80 E_x^LSDA + 0.72 dE_x^B88, dE_x^B88 = E_x^B88 - E_x^LSDA; against
// this file's FULL kernels that is 0.08 LDA_X + 0.72 GGA_X_B88.
class HybridFunctional final : public XcFunctional {
public:
    /// One weighted kernel of a recipe, with its role and its second-derivative tier.
    /// `omega` is the range-separation parameter of a short-range kernel and is
    /// zero for every other role.
    struct Term {
        TermRole role;
        LdaKernel lda;
        GgaKernel gga;
        double weight;
        LdaSecondDerivative ldaSecondDerivative = nullptr;
        GgaSecondDerivative ggaSecondDerivative = nullptr;
        LdaThirdDerivative ldaThirdDerivative = nullptr;
        GgaThirdDerivative ggaThirdDerivative = nullptr;
        double omega = 0.0;
    };

    template <std::size_t N>
    HybridFunctional(std::string_view name,
                     ExactExchange exactExchange,
                     bool usesGradient,
                     const std::array<Term, N>& terms) noexcept :
        _name(name), _exactExchange(exactExchange), _usesGradient(usesGradient),
        _terms(terms.begin(), terms.end()) {
        if (!FoldingRuleHolds(terms, exactExchange))
        {
            RefuseFoldedRecipe(name, exactExchange, terms);
        }
    }

    [[nodiscard]] bool UsesGradient() const override {
        return _usesGradient;
    }

    [[nodiscard]] double ExchangeFraction() const override {
        return _exactExchange.fullRange;
    }

    [[nodiscard]] ExactExchange ExactExchangeParts() const noexcept override {
        return _exactExchange;
    }

    [[nodiscard]] ComponentMask RequiredMask() const override {
        ComponentMask mask;
        mask.Set(Component::RhoA);
        mask.Set(Component::RhoB);
        if (_usesGradient)
        {
            mask.Set(Component::SigmaAa);
            mask.Set(Component::SigmaAb);
            mask.Set(Component::SigmaBb);
        }
        return mask;
    }

    [[nodiscard]] KernelStatus EvaluatePoint(const PointInputs& inputs,
                                             PointResult& result) const override {
        const double rhoA = inputs.Get(Component::RhoA);
        const double rhoB = inputs.Get(Component::RhoB);
        const double sigmaAa = inputs.Get(Component::SigmaAa);
        const double sigmaAb = inputs.Get(Component::SigmaAb);
        const double sigmaBb = inputs.Get(Component::SigmaBb);

        XcKernelValue value;
        for (const Term& term : _terms)
        {
            const XcKernelValue part = term.gga != nullptr
                                           ? term.gga(rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb)
                                           : term.lda(rhoA, rhoB);
            value += term.weight * part;
        }

        FoldIntoResult(value, inputs.mask, result);
        return KernelStatus::kOk;
    }

    /// One batch over the uniform SoA view: the terms accumulate in registry
    /// order into per-point scratch, and a point is committed only when every
    /// term succeeded, so a partial sum cannot leak into the outputs.
    [[nodiscard]] KernelStatus EvaluateBatch(const BatchPointInputs& inputs,
                                             BatchPointOutputs& outputs) const override {
        const KernelStatus validation = ValidateBatchShape(inputs, outputs, RequiredMask());

        if (validation != KernelStatus::kOk)
        {
            return validation;
        }

        const std::size_t count = inputs.size();
        std::vector<XcKernelValue> scratch(count);
        std::vector<KernelStatus> status(count, KernelStatus::kOk);

        for (const Term& term : _terms)
        {
            for (std::size_t i = 0; i < count; ++i)
            {
                if (status[i] != KernelStatus::kOk)
                {
                    continue;
                }

                const XcKernelValue part =
                    term.gga != nullptr
                        ? term.gga(inputs.rhoA[i], inputs.rhoB[i], inputs.sigmaAa[i],
                                   inputs.sigmaAb[i], inputs.sigmaBb[i])
                        : term.lda(inputs.rhoA[i], inputs.rhoB[i]);
                scratch[i] += term.weight * part;
            }
        }

        for (std::size_t i = 0; i < count; ++i)
        {
            if (status[i] == KernelStatus::kOk)
            {
                WriteBatchPoint(scratch[i], outputs, i);
            }

            outputs.pointStatus[i] = status[i];
        }

        return KernelStatus::kOk;
    }

    /// The weighted sum of the terms' tiers, spanning the recipe only when every term has one.
    [[nodiscard]] ComponentMask SecondDerivativeMask() const noexcept override {
        if (!TierIsComplete())
        {
            return {};
        }

        return TierMask(Width());
    }

    [[nodiscard]] KernelStatus EvaluatePointWithSecondDerivatives(
        const PointInputs& inputs,
        std::span<const double> rightHandSide,
        PointResult& result,
        PointSecondDerivative& second) const override {
        const KernelStatus coverage =
            SecondDerivativeStatus(inputs.mask, RequiredMask(), SecondDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        PointSecondDerivativeMatrix generated;
        FillGeneratedMatrix(inputs, generated);

        const KernelStatus contracted =
            Width() == kGgaTierComponents
                ? ContractFromMatrix<kGgaTierComponents>(
                      TierSlotsOf<kGgaTierComponents>(inputs.mask), generated, rightHandSide, second)
                : ContractFromMatrix<kLdaTierComponents>(
                      TierSlotsOf<kLdaTierComponents>(inputs.mask), generated, rightHandSide, second);

        if (contracted != KernelStatus::kOk)
        {
            return contracted;
        }

        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] KernelStatus EvaluatePointMaterialising(
        const PointInputs& inputs,
        PointResult& result,
        PointSecondDerivativeMatrix& matrix) const override {
        const KernelStatus coverage =
            SecondDerivativeStatus(inputs.mask, RequiredMask(), SecondDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        PointSecondDerivativeMatrix generated;
        FillGeneratedMatrix(inputs, generated);

        matrix = Width() == kGgaTierComponents
                     ? RepackMatrix<kGgaTierComponents>(TierSlotsOf<kGgaTierComponents>(inputs.mask),
                                                        generated)
                     : RepackMatrix<kLdaTierComponents>(TierSlotsOf<kLdaTierComponents>(inputs.mask),
                                                        generated);

        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

    /// The weighted sum of the terms' third tiers, spanning the recipe only
    /// when every term has one.
    [[nodiscard]] ComponentMask ThirdDerivativeMask() const noexcept override {
        if (!ThirdTierIsComplete())
        {
            return {};
        }

        return TierMask(Width());
    }

    [[nodiscard]] KernelStatus EvaluatePointWithThirdDerivatives(
        const PointInputs& inputs,
        std::span<const double> rightHandSide,
        PointResult& result,
        std::span<double> contracted) const override {
        const KernelStatus coverage =
            ThirdDerivativeStatus(inputs.mask, RequiredMask(), ThirdDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        const PointThirdDerivativeTensor generated = FillGeneratedTensor(inputs);

        const KernelStatus status =
            Width() == kGgaTierComponents
                ? ContractFromThirdTensor<kGgaTierComponents>(
                      TierSlotsOf<kGgaTierComponents>(inputs.mask), generated, rightHandSide,
                      contracted)
                : ContractFromThirdTensor<kLdaTierComponents>(
                      TierSlotsOf<kLdaTierComponents>(inputs.mask), generated, rightHandSide,
                      contracted);

        if (status != KernelStatus::kOk)
        {
            return status;
        }

        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] KernelStatus EvaluatePointMaterialisingThirdDerivatives(
        const PointInputs& inputs,
        PointResult& result,
        PointThirdDerivativeTensor& tensor) const override {
        const KernelStatus coverage =
            ThirdDerivativeStatus(inputs.mask, RequiredMask(), ThirdDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        const PointThirdDerivativeTensor generated = FillGeneratedTensor(inputs);

        tensor = Width() == kGgaTierComponents
                     ? RepackThirdTensor<kGgaTierComponents>(
                           TierSlotsOf<kGgaTierComponents>(inputs.mask), generated)
                     : RepackThirdTensor<kLdaTierComponents>(
                           TierSlotsOf<kLdaTierComponents>(inputs.mask), generated);

        FoldIntoResult(Value(inputs), inputs.mask, result);
        return KernelStatus::kOk;
    }

private:
    /// Whether every term carries the third tier its width needs.
    [[nodiscard]] bool ThirdTierIsComplete() const noexcept {
        for (const Term& term : _terms)
        {
            const bool absent = term.gga != nullptr ? term.ggaThirdDerivative == nullptr
                                                    : term.ldaThirdDerivative == nullptr;

            if (absent)
            {
                return false;
            }
        }

        return !_terms.empty();
    }

    /// The packing width: five for a GGA recipe, two for an LDA one.
    [[nodiscard]] std::size_t Width() const noexcept {
        return _usesGradient ? kGgaTierComponents : kLdaTierComponents;
    }

    /// Whether every term carries the tier its width needs; an LDA term in a GGA
    /// recipe needs its two-wide tier to place.
    [[nodiscard]] bool TierIsComplete() const noexcept {
        for (const Term& term : _terms)
        {
            const bool absent = term.gga != nullptr ? term.ggaSecondDerivative == nullptr
                                                    : term.ldaSecondDerivative == nullptr;

            if (absent)
            {
                return false;
            }
        }

        return !_terms.empty();
    }

    /// The generated kernel's value at the point.
    [[nodiscard]] XcKernelValue Value(const PointInputs& inputs) const noexcept {
        const double rhoA = inputs.Get(Component::RhoA);
        const double rhoB = inputs.Get(Component::RhoB);
        const double sigmaAa = inputs.Get(Component::SigmaAa);
        const double sigmaAb = inputs.Get(Component::SigmaAb);
        const double sigmaBb = inputs.Get(Component::SigmaBb);

        XcKernelValue value;
        for (const Term& term : _terms)
        {
            const XcKernelValue part = term.gga != nullptr
                                           ? term.gga(rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb)
                                           : term.lda(rhoA, rhoB);
            value += term.weight * part;
        }

        return value;
    }

    /// The recipe's matrix, in the width's own packing, an LDA term's widened.
    void FillGeneratedMatrix(const PointInputs& inputs,
                             PointSecondDerivativeMatrix& generated) const noexcept {
        const double rhoA = inputs.Get(Component::RhoA);
        const double rhoB = inputs.Get(Component::RhoB);
        const double sigmaAa = inputs.Get(Component::SigmaAa);
        const double sigmaAb = inputs.Get(Component::SigmaAb);
        const double sigmaBb = inputs.Get(Component::SigmaBb);

        generated = {};

        for (const Term& term : _terms)
        {
            PointSecondDerivativeMatrix part;

            if (term.gga != nullptr)
            {
                term.ggaSecondDerivative(rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, part);
            } else
            {
                PointSecondDerivativeMatrix narrow;
                term.ldaSecondDerivative(rhoA, rhoB, narrow);
                part = Width() == kGgaTierComponents ? WidenLdaMatrix(narrow) : narrow;
            }

            const std::size_t entries = PackedIndex(Width() - 1, Width() - 1, Width()) + 1;

            for (std::size_t k = 0; k < entries; ++k)
            {
                generated.upper[k] += term.weight * part.upper[k];
            }
        }
    }

    /// The recipe's tensor, in the width's own packing.  An LDA term's
    /// four-entry tensor occupies the same prefix of the GGA packing, because
    /// the tensor index depends only on the three components.
    [[nodiscard]] PointThirdDerivativeTensor FillGeneratedTensor(
        const PointInputs& inputs) const noexcept {
        const double rhoA = inputs.Get(Component::RhoA);
        const double rhoB = inputs.Get(Component::RhoB);
        const double sigmaAa = inputs.Get(Component::SigmaAa);
        const double sigmaAb = inputs.Get(Component::SigmaAb);
        const double sigmaBb = inputs.Get(Component::SigmaBb);

        PointThirdDerivativeTensor generated;
        const std::size_t entries = ThirdTensorEntryCount(Width());

        for (const Term& term : _terms)
        {
            PointThirdDerivativeTensor part;

            if (term.gga != nullptr)
            {
                term.ggaThirdDerivative(rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, part);
            } else
            {
                term.ldaThirdDerivative(rhoA, rhoB, part);
            }

            for (std::size_t k = 0; k < entries; ++k)
            {
                generated.upper[k] += term.weight * part.upper[k];
            }
        }

        return generated;
    }

    std::string_view _name;
    ExactExchange _exactExchange;
    bool _usesGradient;
    std::vector<Term> _terms;
};

// The shipped registry: name string to functional.
const PureFunctional kSlater("slater", false, &SlaterExchange, nullptr,
                             &SlaterExchangeSecondDerivatives, nullptr,
                             &SlaterExchangeThirdDerivatives, nullptr);
const PureFunctional kVwn5("vwn5", false, &Vwn5Correlation, nullptr,
                           &Vwn5CorrelationSecondDerivatives, nullptr,
                           &Vwn5CorrelationThirdDerivatives, nullptr);
const PureFunctional kVwn3("vwn3", false, &Vwn3Correlation, nullptr,
                           &Vwn3CorrelationSecondDerivatives, nullptr,
                           &Vwn3CorrelationThirdDerivatives, nullptr);
const PureFunctional kPw92("pw92", false, &Pw92Correlation, nullptr,
                           &Pw92CorrelationSecondDerivatives, nullptr,
                           &Pw92CorrelationThirdDerivatives, nullptr);

// Each hybrid: a named term list, the folding static_assert on that list, and the
// object built from it.
constexpr std::array<HybridFunctional::Term, 2> kSvwnTerms = {{
    {TermRole::kLdaExchange, &SlaterExchange, nullptr, 1.0, &SlaterExchangeSecondDerivatives,
     nullptr, &SlaterExchangeThirdDerivatives, nullptr},
    {TermRole::kCorrelation, &Vwn5Correlation, nullptr, 1.0,
     &Vwn5CorrelationSecondDerivatives, nullptr, &Vwn5CorrelationThirdDerivatives, nullptr},
}};
static_assert(FoldingRuleHolds(kSvwnTerms, 0.0),
              "svwn: the folding rule is violated - the DFT exchange weights must sum to "
              "1 - exchangeFraction, with the LSDA weight FOLDED against the full GGA kernels");
const HybridFunctional kSvwn("svwn", {0.0, 0.0, 0.0}, false, kSvwnTerms);

constexpr std::array<HybridFunctional::Term, 2> kSpw92Terms = {{
    {TermRole::kLdaExchange, &SlaterExchange, nullptr, 1.0, &SlaterExchangeSecondDerivatives,
     nullptr, &SlaterExchangeThirdDerivatives, nullptr},
    {TermRole::kCorrelation, &Pw92Correlation, nullptr, 1.0,
     &Pw92CorrelationSecondDerivatives, nullptr, &Pw92CorrelationThirdDerivatives, nullptr},
}};
static_assert(FoldingRuleHolds(kSpw92Terms, 0.0),
              "spw92: the folding rule is violated - the DFT exchange weights must sum to "
              "1 - exchangeFraction, with the LSDA weight FOLDED against the full GGA kernels");
const HybridFunctional kSpw92("spw92", {0.0, 0.0, 0.0}, false, kSpw92Terms);

const PureFunctional kBecke88("becke88", true, nullptr, &Becke88Exchange, nullptr,
                             &Becke88ExchangeSecondDerivatives, nullptr,
                             &Becke88ExchangeThirdDerivatives);
// The short-range B88 exchange at omega = 0.33 bohr^-1 on its own: the
// range-separated partner CAM-B3LYP weights at 0.46.  Registered so the probe,
// the numeric contract and the oracle scripts reach it by name; host-only on
// the device until erf bounds are measured.
const PureFunctional kSrBecke88W033("sr_becke88_w033", true, nullptr, &SrBecke88ExchangeW033,
                                    nullptr, &SrBecke88ExchangeW033SecondDerivatives, nullptr,
                                    &SrBecke88ExchangeW033ThirdDerivatives);
const PureFunctional kPw91X("pw91_x", true, nullptr, &Pw91Exchange, nullptr,
                            &Pw91ExchangeSecondDerivatives, nullptr,
                            &Pw91ExchangeThirdDerivatives);
const PureFunctional kPbeX("pbe_x", true, nullptr, &PbeExchange, nullptr,
                          &PbeExchangeSecondDerivatives, nullptr,
                          &PbeExchangeThirdDerivatives);
const PureFunctional kRevPbeX("revpbe_x", true, nullptr, &RevPbeExchange, nullptr,
                             &RevPbeExchangeSecondDerivatives, nullptr,
                             &RevPbeExchangeThirdDerivatives);
const PureFunctional kRpbeX("rpbe_x", true, nullptr, &RpbeExchange, nullptr,
                           &RpbeExchangeSecondDerivatives, nullptr,
                           &RpbeExchangeThirdDerivatives);
const PureFunctional kMPw91X("mpw91_x", true, nullptr, &MPw91Exchange, nullptr,
                            &MPw91ExchangeSecondDerivatives, nullptr,
                            &MPw91ExchangeThirdDerivatives);
const PureFunctional kPbeSolX("pbesol_x", true, nullptr, &PbeSolExchange, nullptr,
                             &PbeSolExchangeSecondDerivatives, nullptr,
                             &PbeSolExchangeThirdDerivatives);

const PureFunctional kLyp("lyp", true, nullptr, &LypCorrelation, nullptr,
                         &LypCorrelationSecondDerivatives, nullptr,
                         &LypCorrelationThirdDerivatives);
const PureFunctional kPbeC("pbe_c", true, nullptr, &PbeCorrelation, nullptr,
                          &PbeCorrelationSecondDerivatives, nullptr,
                          &PbeCorrelationThirdDerivatives);
const PureFunctional kPw91c("pw91_c", true, nullptr, &Pw91Correlation, nullptr,
                           &Pw91CorrelationSecondDerivatives, nullptr,
                           &Pw91CorrelationThirdDerivatives);
const PureFunctional kP86("p86", true, nullptr, &P86Correlation, nullptr,
                         &P86CorrelationSecondDerivatives, nullptr,
                         &P86CorrelationThirdDerivatives);

// A functional family name means the full functional (R14).  The exchange-only
// entries above carry the `_x` names; each family below is the full exchange
// plus its published correlation partner at unit weight.
constexpr std::array<HybridFunctional::Term, 2> kPbeFamilyTerms = {{
    {TermRole::kGgaExchange, nullptr, &PbeExchange, 1.0, nullptr,
     &PbeExchangeSecondDerivatives, nullptr, &PbeExchangeThirdDerivatives},
    {TermRole::kCorrelation, nullptr, &PbeCorrelation, 1.0, nullptr,
     &PbeCorrelationSecondDerivatives, nullptr, &PbeCorrelationThirdDerivatives},
}};
static_assert(FoldingRuleHolds(kPbeFamilyTerms, 0.0),
              "pbe: the folding rule is violated - the DFT exchange weights must sum to "
              "1 - exchangeFraction, with the LSDA weight FOLDED against the full GGA kernels");
const HybridFunctional kPbe("pbe", {0.0, 0.0, 0.0}, true, kPbeFamilyTerms);

constexpr std::array<HybridFunctional::Term, 2> kPw91FamilyTerms = {{
    {TermRole::kGgaExchange, nullptr, &Pw91Exchange, 1.0, nullptr,
     &Pw91ExchangeSecondDerivatives, nullptr, &Pw91ExchangeThirdDerivatives},
    {TermRole::kCorrelation, nullptr, &Pw91Correlation, 1.0, nullptr,
     &Pw91CorrelationSecondDerivatives, nullptr, &Pw91CorrelationThirdDerivatives},
}};
static_assert(FoldingRuleHolds(kPw91FamilyTerms, 0.0),
              "pw91: the folding rule is violated - the DFT exchange weights must sum to "
              "1 - exchangeFraction, with the LSDA weight FOLDED against the full GGA kernels");
const HybridFunctional kPw91("pw91", {0.0, 0.0, 0.0}, true, kPw91FamilyTerms);

constexpr std::array<HybridFunctional::Term, 2> kRevPbeFamilyTerms = {{
    {TermRole::kGgaExchange, nullptr, &RevPbeExchange, 1.0, nullptr,
     &RevPbeExchangeSecondDerivatives, nullptr, &RevPbeExchangeThirdDerivatives},
    {TermRole::kCorrelation, nullptr, &PbeCorrelation, 1.0, nullptr,
     &PbeCorrelationSecondDerivatives, nullptr, &PbeCorrelationThirdDerivatives},
}};
static_assert(FoldingRuleHolds(kRevPbeFamilyTerms, 0.0),
              "revpbe: the folding rule is violated - the DFT exchange weights must sum to "
              "1 - exchangeFraction, with the LSDA weight FOLDED against the full GGA kernels");
const HybridFunctional kRevPbe("revpbe", {0.0, 0.0, 0.0}, true, kRevPbeFamilyTerms);

constexpr std::array<HybridFunctional::Term, 2> kRpbeFamilyTerms = {{
    {TermRole::kGgaExchange, nullptr, &RpbeExchange, 1.0, nullptr,
     &RpbeExchangeSecondDerivatives, nullptr, &RpbeExchangeThirdDerivatives},
    {TermRole::kCorrelation, nullptr, &PbeCorrelation, 1.0, nullptr,
     &PbeCorrelationSecondDerivatives, nullptr, &PbeCorrelationThirdDerivatives},
}};
static_assert(FoldingRuleHolds(kRpbeFamilyTerms, 0.0),
              "rpbe: the folding rule is violated - the DFT exchange weights must sum to "
              "1 - exchangeFraction, with the LSDA weight FOLDED against the full GGA kernels");
const HybridFunctional kRpbe("rpbe", {0.0, 0.0, 0.0}, true, kRpbeFamilyTerms);

constexpr std::array<HybridFunctional::Term, 2> kMPw91FamilyTerms = {{
    {TermRole::kGgaExchange, nullptr, &MPw91Exchange, 1.0, nullptr,
     &MPw91ExchangeSecondDerivatives, nullptr, &MPw91ExchangeThirdDerivatives},
    {TermRole::kCorrelation, nullptr, &Pw91Correlation, 1.0, nullptr,
     &Pw91CorrelationSecondDerivatives, nullptr, &Pw91CorrelationThirdDerivatives},
}};
static_assert(FoldingRuleHolds(kMPw91FamilyTerms, 0.0),
              "mpw91: the folding rule is violated - the DFT exchange weights must sum to "
              "1 - exchangeFraction, with the LSDA weight FOLDED against the full GGA kernels");
const HybridFunctional kMPw91("mpw91", {0.0, 0.0, 0.0}, true, kMPw91FamilyTerms);

constexpr std::array<HybridFunctional::Term, 2> kPbeSolFamilyTerms = {{
    {TermRole::kGgaExchange, nullptr, &PbeSolExchange, 1.0, nullptr,
     &PbeSolExchangeSecondDerivatives, nullptr, &PbeSolExchangeThirdDerivatives},
    {TermRole::kCorrelation, nullptr, &PbeCorrelation, 1.0, nullptr,
     &PbeCorrelationSecondDerivatives, nullptr, &PbeCorrelationThirdDerivatives},
}};
static_assert(FoldingRuleHolds(kPbeSolFamilyTerms, 0.0),
              "pbesol: the folding rule is violated - the DFT exchange weights must sum to "
              "1 - exchangeFraction, with the LSDA weight FOLDED against the full GGA kernels");
const HybridFunctional kPbeSol("pbesol", {0.0, 0.0, 0.0}, true, kPbeSolFamilyTerms);

// The tau-tier family: TPSS is the meta-GGA pair's full functional.
const std::array<TauRecipeFunctional::Term, 2> kTpssTerms = {{
    {&TpssExchange, &TpssExchangeSecondDerivatives, nullptr, 1.0},
    {&TpssCorrelation, &TpssCorrelationSecondDerivatives, nullptr, 1.0},
}};
const TauRecipeFunctional kTpss("tpss", kTpssTerms);

const std::array<TauRecipeFunctional::Term, 2> kR2ScanTerms = {{
    {&R2ScanExchange, &R2ScanExchangeSecondDerivatives, nullptr, 1.0},
    {&R2ScanCorrelation, &R2ScanCorrelationSecondDerivatives, nullptr, 1.0},
}};
const TauRecipeFunctional kR2Scan("r2scan", kR2ScanTerms);

const std::array<TauRecipeFunctional::Term, 2> kScanTerms = {{
    {&ScanExchange, &ScanExchangeSecondDerivatives, nullptr, 1.0},
    {&ScanCorrelation, &ScanCorrelationSecondDerivatives, nullptr, 1.0},
}};
const TauRecipeFunctional kScan("scan", kScanTerms);

// 0.08, not the published 0.80: the Slater weight folded against a FULL B88 kernel.
constexpr std::array<HybridFunctional::Term, 4> kB3LypTerms = {{
    {TermRole::kLdaExchange, &SlaterExchange, nullptr, 0.08, &SlaterExchangeSecondDerivatives,
     nullptr, &SlaterExchangeThirdDerivatives, nullptr},
    {TermRole::kGgaExchange, nullptr, &Becke88Exchange, 0.72, nullptr,
     &Becke88ExchangeSecondDerivatives, nullptr, &Becke88ExchangeThirdDerivatives},
    {TermRole::kCorrelation, &Vwn5Correlation, nullptr, 0.19,
     &Vwn5CorrelationSecondDerivatives, nullptr, &Vwn5CorrelationThirdDerivatives, nullptr},
    {TermRole::kCorrelation, nullptr, &LypCorrelation, 0.81, nullptr,
     &LypCorrelationSecondDerivatives, nullptr, &LypCorrelationThirdDerivatives},
}};
static_assert(FoldingRuleHolds(kB3LypTerms, 0.20),
              "b3lyp: the folding rule is violated - the DFT exchange weights must sum to "
              "1 - exchangeFraction, with the LSDA weight FOLDED against the full GGA kernels");
const HybridFunctional kB3Lyp("b3lyp", {0.20, 0.0, 0.0}, true, kB3LypTerms);

// CAM-B3LYP: Yanai, Tew, Handy, Chem. Phys. Lett. 393, 51 (2004); Libxc id 433.
// Published on FULL kernels: 0.35 B88 + 0.46 short-range B88 (ITYH, omega = 0.33)
// + 0.19 VWN5 + 0.81 LYP.  Its exact exchange is 0.19 K[1/r] + 0.46 K[erf(0.33 r)/r],
// which is Libxc's cam_alpha 0.65, cam_beta -0.46, cam_omega 0.33.  CAM-B3LYP's
// VWN is VWN5 (Libxc 433); Libxc's own B3LYP (402) uses VWN3 instead.
constexpr ExactExchange kCamB3LypExactExchange{0.19, 0.46, 0.33};
constexpr std::array<HybridFunctional::Term, 4> kCamB3LypTerms = {{
    {TermRole::kGgaExchange, nullptr, &Becke88Exchange, 0.35, nullptr,
     &Becke88ExchangeSecondDerivatives, nullptr, &Becke88ExchangeThirdDerivatives},
    {TermRole::kShortRangeGgaExchange, nullptr, &SrBecke88ExchangeW033, 0.46, nullptr,
     &SrBecke88ExchangeW033SecondDerivatives, nullptr, &SrBecke88ExchangeW033ThirdDerivatives,
     0.33},
    {TermRole::kCorrelation, &Vwn5Correlation, nullptr, 0.19,
     &Vwn5CorrelationSecondDerivatives, nullptr, &Vwn5CorrelationThirdDerivatives, nullptr},
    {TermRole::kCorrelation, nullptr, &LypCorrelation, 0.81, nullptr,
     &LypCorrelationSecondDerivatives, nullptr, &LypCorrelationThirdDerivatives},
}};
static_assert(FoldingRuleHolds(kCamB3LypTerms, kCamB3LypExactExchange),
              "cam_b3lyp: the folding rule is violated - the full-range DFT exchange weights must "
              "sum to 1 - fullRange - longRange, the short-range weights to longRange, at the "
              "functional's own omega");
const HybridFunctional kCamB3Lyp("cam_b3lyp", kCamB3LypExactExchange, true, kCamB3LypTerms);

// LC-BLYP at the conventional omega = 0.33 bohr^-1: 100% long-range HF
// exchange K[erf(0.33 r)/r], SR-B88(0.33) exchange and full LYP correlation,
// with no full-range B88, no short-range HF, and no VWN term.  Its exact
// exchange split is fullRange 0, longRange 1, omega 0.33; Libxc's equivalent
// (cam_alpha, cam_beta, cam_omega) is (1, -1, 0.33).
constexpr ExactExchange kLcBlypExactExchange{0.0, 1.0, 0.33};
constexpr std::array<HybridFunctional::Term, 2> kLcBlypTerms = {{
    {TermRole::kShortRangeGgaExchange, nullptr, &SrBecke88ExchangeW033, 1.0, nullptr,
     &SrBecke88ExchangeW033SecondDerivatives, nullptr, &SrBecke88ExchangeW033ThirdDerivatives,
     0.33},
    {TermRole::kCorrelation, nullptr, &LypCorrelation, 1.0, nullptr,
     &LypCorrelationSecondDerivatives, nullptr, &LypCorrelationThirdDerivatives},
}};
static_assert(FoldingRuleHolds(kLcBlypTerms, kLcBlypExactExchange),
              "lc_blyp: the folding rule is violated - the full-range DFT exchange weights must "
              "sum to 1 - fullRange - longRange, the short-range weights to longRange, at the "
              "functional's own omega");
const HybridFunctional kLcBlyp("lc_blyp", kLcBlypExactExchange, true, kLcBlypTerms);

constexpr std::array<HybridFunctional::Term, 2> kPbe0Terms = {{
    {TermRole::kGgaExchange, nullptr, &PbeExchange, 0.75, nullptr, &PbeExchangeSecondDerivatives,
     nullptr, &PbeExchangeThirdDerivatives},
    {TermRole::kCorrelation, nullptr, &PbeCorrelation, 1.0, nullptr,
     &PbeCorrelationSecondDerivatives, nullptr, &PbeCorrelationThirdDerivatives},
}};
static_assert(FoldingRuleHolds(kPbe0Terms, 0.25),
              "pbe0: the folding rule is violated - the DFT exchange weights must sum to "
              "1 - exchangeFraction, with the LSDA weight FOLDED against the full GGA kernels");
const HybridFunctional kPbe0("pbe0", {0.25, 0.0, 0.0}, true, kPbe0Terms);

constexpr std::array<HybridFunctional::Term, 4> kB3Pw91Terms = {{
    {TermRole::kLdaExchange, &SlaterExchange, nullptr, 0.08, &SlaterExchangeSecondDerivatives,
     nullptr, &SlaterExchangeThirdDerivatives, nullptr},
    {TermRole::kGgaExchange, nullptr, &Becke88Exchange, 0.72, nullptr,
     &Becke88ExchangeSecondDerivatives, nullptr, &Becke88ExchangeThirdDerivatives},
    {TermRole::kCorrelation, &Vwn5Correlation, nullptr, 0.19,
     &Vwn5CorrelationSecondDerivatives, nullptr, &Vwn5CorrelationThirdDerivatives, nullptr},
    {TermRole::kCorrelation, nullptr, &Pw91Correlation, 0.81, nullptr,
     &Pw91CorrelationSecondDerivatives, nullptr, &Pw91CorrelationThirdDerivatives},
}};
static_assert(FoldingRuleHolds(kB3Pw91Terms, 0.20),
              "b3pw91: the folding rule is violated - the DFT exchange weights must sum to "
              "1 - exchangeFraction, with the LSDA weight FOLDED against the full GGA kernels");
const HybridFunctional kB3Pw91("b3pw91", {0.20, 0.0, 0.0}, true, kB3Pw91Terms);

constexpr std::array<HybridFunctional::Term, 2> kMPw1Pw91Terms = {{
    {TermRole::kGgaExchange, nullptr, &MPw91Exchange, 0.75, nullptr,
     &MPw91ExchangeSecondDerivatives, nullptr, &MPw91ExchangeThirdDerivatives},
    {TermRole::kCorrelation, nullptr, &Pw91Correlation, 1.0, nullptr,
     &Pw91CorrelationSecondDerivatives, nullptr, &Pw91CorrelationThirdDerivatives},
}};
static_assert(FoldingRuleHolds(kMPw1Pw91Terms, 0.25),
              "mpw1pw91: the folding rule is violated - the DFT exchange weights must sum to "
              "1 - exchangeFraction, with the LSDA weight FOLDED against the full GGA kernels");
const HybridFunctional kMPw1Pw91("mpw1pw91", {0.25, 0.0, 0.0}, true, kMPw1Pw91Terms);

// BHandHLYP: 0.50 HF + 0.50 E_x^LSDA + 0.50 dE_x^B88 + E_c^LYP; the LSDA terms
// cancel against a FULL B88, leaving 0.50 becke88.
constexpr std::array<HybridFunctional::Term, 2> kBHandHLypTerms = {{
    {TermRole::kGgaExchange, nullptr, &Becke88Exchange, 0.50, nullptr,
     &Becke88ExchangeSecondDerivatives, nullptr, &Becke88ExchangeThirdDerivatives},
    {TermRole::kCorrelation, nullptr, &LypCorrelation, 1.0, nullptr,
     &LypCorrelationSecondDerivatives, nullptr, &LypCorrelationThirdDerivatives},
}};
static_assert(FoldingRuleHolds(kBHandHLypTerms, 0.50),
              "bhandhlyp: the folding rule is violated - the DFT exchange weights must sum to "
              "1 - exchangeFraction, with the LSDA weight FOLDED against the full GGA kernels");
const HybridFunctional kBHandHLyp("bhandhlyp", {0.50, 0.0, 0.0}, true, kBHandHLypTerms);

constexpr std::array<HybridFunctional::Term, 4> kB3P86Terms = {{
    {TermRole::kLdaExchange, &SlaterExchange, nullptr, 0.08, &SlaterExchangeSecondDerivatives,
     nullptr, &SlaterExchangeThirdDerivatives, nullptr},
    {TermRole::kGgaExchange, nullptr, &Becke88Exchange, 0.72, nullptr,
     &Becke88ExchangeSecondDerivatives, nullptr, &Becke88ExchangeThirdDerivatives},
    {TermRole::kCorrelation, &Vwn5Correlation, nullptr, 0.19,
     &Vwn5CorrelationSecondDerivatives, nullptr, &Vwn5CorrelationThirdDerivatives, nullptr},
    {TermRole::kCorrelation, nullptr, &P86Correlation, 0.81, nullptr,
     &P86CorrelationSecondDerivatives, nullptr, &P86CorrelationThirdDerivatives},
}};
static_assert(FoldingRuleHolds(kB3P86Terms, 0.20),
              "b3p86: the folding rule is violated - the DFT exchange weights must sum to "
              "1 - exchangeFraction, with the LSDA weight FOLDED against the full GGA kernels");
// Known open defect: the b3p86 composition leaves a 0.146 Ha residual against libxc 403.
const HybridFunctional kB3P86("b3p86", {0.20, 0.0, 0.0}, true, kB3P86Terms);

// The tau tier: the entries here that read the kinetic-energy densities.
const TauTierFunctional kTauX("tau_x", &TauXExchange, &TauXExchangeSecondDerivatives, nullptr);
const TauTierFunctional kTpssX("tpss_x", &TpssExchange, &TpssExchangeSecondDerivatives, nullptr);
const TauTierFunctional kTpssC("tpss_c", &TpssCorrelation, &TpssCorrelationSecondDerivatives,
                               nullptr);
const TauTierFunctional kR2ScanX("r2scan_x", &R2ScanExchange, &R2ScanExchangeSecondDerivatives,
                                 nullptr);
const TauTierFunctional kR2ScanC("r2scan_c", &R2ScanCorrelation,
                                 &R2ScanCorrelationSecondDerivatives, nullptr);
const TauTierFunctional kScanX("scan_x", &ScanExchange, &ScanExchangeSecondDerivatives, nullptr);
const TauTierFunctional kScanC("scan_c", &ScanCorrelation, &ScanCorrelationSecondDerivatives,
                               nullptr);

const std::array<const XcFunctional*, 42> kRegistry = {
    &kSlater, &kVwn5,     &kVwn3,  &kPw92,   &kSvwn,     &kSpw92,      &kBecke88, &kSrBecke88W033,
    &kPw91X,  &kPbeX,     &kRevPbeX, &kRpbeX, &kMPw91X, &kPbeSolX,    &kLyp,     &kPbeC,
    &kPw91c,  &kP86,      &kPbe,   &kPw91,   &kRevPbe,   &kRpbe,       &kMPw91,   &kPbeSol,
    &kB3Lyp,  &kCamB3Lyp, &kLcBlyp, &kPbe0, &kB3Pw91,  &kMPw1Pw91,   &kBHandHLyp, &kB3P86,
    &kTauX,   &kTpssX,    &kTpssC, &kTpss,   &kR2ScanX,  &kR2ScanC,    &kR2Scan,   &kScanX,
    &kScanC,  &kScan,
};

const std::array<std::string_view, kRegistry.size()> kNames = {
    "slater", "vwn5",     "vwn3",  "pw92",   "svwn",     "spw92",      "becke88",
    "sr_becke88_w033", "pw91_x", "pbe_x", "revpbe_x", "rpbe_x", "mpw91_x", "pbesol_x", "lyp",
    "pbe_c",  "pw91_c",   "p86",   "pbe",    "pw91",     "revpbe",     "rpbe",    "mpw91",
    "pbesol", "b3lyp",    "cam_b3lyp", "lc_blyp", "pbe0", "b3pw91", "mpw1pw91", "bhandhlyp",
    "b3p86",  "tau_x",    "tpss_x", "tpss_c", "tpss", "r2scan_x", "r2scan_c", "r2scan",
    "scan_x", "scan_c",   "scan",
};

} // namespace

namespace {

const XcFunctional* LookupFunctional(std::string_view name) noexcept {
    for (std::size_t i = 0; i < kRegistry.size(); ++i)
    {
        if (name == kNames[i])
        {
            return kRegistry[i];
        }
    }

    return nullptr;
}

} // namespace

Result<const XcFunctional*> ResolveFunctional(std::string_view name,
                                              ConsumerSupport support) noexcept {
    const XcFunctional* functional = LookupFunctional(name);

    if (functional == nullptr)
    {
        return std::unexpected(ErrorCode::kUnknownFunctional);
    }

    if (functional->IsRangeSeparated() && !support.rangeSeparatedExchange)
    {
        return std::unexpected(ErrorCode::kUnsupported);
    }

    return functional;
}

const XcFunctional* FindFunctional(std::string_view name) noexcept {
    const XcFunctional* functional = LookupFunctional(name);

    if (functional != nullptr && functional->IsRangeSeparated())
    {
        return nullptr;
    }

    return functional;
}

std::span<const std::string_view> FunctionalNames() noexcept {
    return kNames;
}

std::string_view FunctionalNameOf(const XcFunctional& functional) noexcept {
    for (std::size_t i = 0; i < kRegistry.size(); ++i)
    {
        if (kRegistry[i] == &functional)
        {
            return kNames[i];
        }
    }

    return {};
}

} // namespace excgrid
