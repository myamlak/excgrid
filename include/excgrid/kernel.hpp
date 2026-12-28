#pragma once

#include "excgrid/components.hpp"
#include "excgrid/xc_export.h"

#include <array>
#include <cstdint>
#include <span>
#include <string_view>
// CUDA translation units compile as C++20 (CMakeLists.txt CUDA_STANDARD 20), where
// std::expected does not exist; the device path never resolves names at runtime.
#if !defined(__CUDACC__)
#include "excgrid/error.hpp"
#endif

namespace excgrid {

/// \defgroup excgrid-kernel The per-point XC kernel API
///
/// Inputs cross by identifier through a mask; units are the component table's.

/// Which components a caller supplies, or a result publishes: one bit per
/// identifier.
/// \ingroup excgrid-kernel
struct ComponentMask {
    std::uint32_t bits = 0; ///< One bit per Component, by its value.

    /// Whether a component is in the mask.
    /// \param id The identifier.
    /// \returns True when its bit is set.
    /// \ingroup excgrid-kernel
    [[nodiscard]] constexpr bool Test(Component id) const noexcept {
        return (bits & (1U << static_cast<std::uint32_t>(id))) != 0;
    }

    /// Adds a component.
    /// \param id The identifier.
    /// \ingroup excgrid-kernel
    constexpr void Set(Component id) noexcept {
        bits |= 1U << static_cast<std::uint32_t>(id);
    }

    /// Removes a component.
    /// \param id The identifier.
    /// \ingroup excgrid-kernel
    constexpr void Clear(Component id) noexcept {
        bits &= ~(1U << static_cast<std::uint32_t>(id));
    }

    /// How many components are active.
    /// \returns The population count.
    /// \ingroup excgrid-kernel
    [[nodiscard]] constexpr std::size_t ActiveCount() const noexcept {
        std::uint32_t rest = bits;
        std::size_t count = 0;
        while (rest != 0)
        {
            count += rest & 1U;
            rest >>= 1U;
        }
        return count;
    }

    /// The mask a collinear functional consumes.
    /// \returns Densities, gradient invariants and kinetic-energy densities.
    /// \ingroup excgrid-kernel
    [[nodiscard]] static constexpr ComponentMask Collinear() noexcept {
        ComponentMask mask;
        for (std::uint8_t i = 0; i <= static_cast<std::uint8_t>(Component::TauB); ++i)
        {
            mask.Set(static_cast<Component>(i));
        }
        return mask;
    }
};

/// One grid point's inputs.
///
/// The raw point-evaluator domain is: every active input finite; rhoA and rhoB
/// non-negative; sigmaAa and sigmaBb non-negative; the spin-gradient Gram
/// matrix positive semidefinite, sigmaAb^2 <= sigmaAa * sigmaBb up to a
/// documented floating-point tolerance; sigmaAb may have either sign; tau
/// inputs finite (no extra non-negativity is imposed here).  A domain
/// violation returns kRefusedOutOfDomain from the checked entry; it is not a
/// missing capability.
/// \ingroup excgrid-kernel
struct PointInputs {
    std::array<double, kComponentCapacity> values{}; ///< Indexed by Component.
    ComponentMask mask{}; ///< Which of them are supplied.

    /// Reads one component.
    /// \param id The identifier.
    /// \returns Its value, or zero when it is not in the mask.
    /// \ingroup excgrid-kernel
    [[nodiscard]] constexpr double Get(Component id) const noexcept {
        return mask.Test(id) ? values[IndexOf(id)] : 0.0;
    }

    /// Writes one component and adds it to the mask.
    /// \param id The identifier.
    /// \param value Its value.
    /// \ingroup excgrid-kernel
    constexpr void Set(Component id, double value) noexcept {
        values[IndexOf(id)] = value;
        mask.Set(id);
    }
};

/// What an evaluation is asked to produce.
/// \ingroup excgrid-kernel
enum class Request : std::uint8_t {
    kFirstDerivatives = 0, ///< The energy density and the first derivatives.
    kSecondDerivativeContraction = 1, ///< Additionally the second derivatives, contracted.
    kSecondDerivativeMatrix = 2, ///< Additionally the second derivatives, materialised.
    kThirdDerivativeContraction = 3, ///< Additionally the third derivatives, contracted.
};

/// One status's name, for a refusal message.
/// \param status The status.
/// \returns A short human-readable description.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT std::string_view DescribeStatus(KernelStatus status) noexcept;

/// What the generated kernels return and what composition is written in; not
/// the type a consumer receives.
/// \ingroup excgrid-kernel
struct XcKernelValue {
    double exc = 0.0; ///< Energy density e(r).
    double vrhoA = 0.0; ///< de/d rhoA.
    double vrhoB = 0.0; ///< de/d rhoB.
    double vsigmaAa = 0.0; ///< de/d sigmaAa.
    double vsigmaAb = 0.0; ///< de/d sigmaAb.
    double vsigmaBb = 0.0; ///< de/d sigmaBb.
    double vtauA = 0.0; ///< de/d tauA; zero from every shipped LDA/GGA kernel.
    double vtauB = 0.0; ///< de/d tauB; zero from every shipped LDA/GGA kernel.
};

/// Componentwise addition.
/// \param a The first summand.
/// \param b The second summand.
/// \returns The componentwise sum.
/// \ingroup excgrid-kernel
constexpr XcKernelValue operator+(const XcKernelValue& a, const XcKernelValue& b) noexcept {
    return {a.exc + b.exc,
            a.vrhoA + b.vrhoA,
            a.vrhoB + b.vrhoB,
            a.vsigmaAa + b.vsigmaAa,
            a.vsigmaAb + b.vsigmaAb,
            a.vsigmaBb + b.vsigmaBb,
            a.vtauA + b.vtauA,
            a.vtauB + b.vtauB};
}

/// Componentwise accumulation.
/// \param a The accumulator (updated).
/// \param b The addend.
/// \returns The updated accumulator.
/// \ingroup excgrid-kernel
constexpr XcKernelValue& operator+=(XcKernelValue& a, const XcKernelValue& b) noexcept {
    a = a + b;
    return a;
}

/// Scalar weighting.
/// \param weight The scalar weight.
/// \param v The weighted value.
/// \returns The componentwise product.
/// \ingroup excgrid-kernel
constexpr XcKernelValue operator*(double weight, const XcKernelValue& v) noexcept {
    return {weight * v.exc,
            weight * v.vrhoA,
            weight * v.vrhoB,
            weight * v.vsigmaAa,
            weight * v.vsigmaAb,
            weight * v.vsigmaBb,
            weight * v.vtauA,
            weight * v.vtauB};
}

/// Scalar weighting, mirrored order.
/// \param v The weighted value.
/// \param weight The scalar weight.
/// \returns The componentwise product.
/// \ingroup excgrid-kernel
constexpr XcKernelValue operator*(const XcKernelValue& v, double weight) noexcept {
    return weight * v;
}

/// LDA kernel: the energy density and its spin-density derivatives.
/// \ingroup excgrid-kernel
using LdaKernel = XcKernelValue (*)(double rhoA, double rhoB);

/// GGA kernel: additionally consumes the three sigma inputs.
/// \ingroup excgrid-kernel
using GgaKernel =
    XcKernelValue (*)(double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb);

/// One grid point's result on the first-derivative tier.
/// \ingroup excgrid-kernel
struct PointResult {
    SchemaVersion version = kSchemaVersion; ///< The version that produced it.
    ComponentMask mask{}; ///< Which components the first-derivative array carries.
    double exc = 0.0; ///< Energy density, Hartree / Bohr^3.
    std::array<double, kComponentCapacity> first{}; ///< d exc / d x_i, by Component.
};

/// Folds a named kernel value into a schema result; slots the mask does not name
/// are left at zero.
/// \param value The named per-point value.
/// \param mask Which identifiers the result should carry.
/// \param result The result to fill.
/// \ingroup excgrid-kernel
EXCGRID_XC_EXPORT void FoldIntoResult(const XcKernelValue& value,
                                      const ComponentMask& mask,
                                      PointResult& result) noexcept;

/// The second-derivative work for one point, contracted: the matrix times the
/// caller's right-hand side.
/// \ingroup excgrid-kernel
struct PointSecondDerivative {
    ComponentMask mask{}; ///< Which components the contraction is over.
    std::size_t rightHandSides = 0; ///< How many right-hand sides were supplied.
    /// One value per active component per right-hand side, in identifier order.
    std::array<double, kSecondDerivativeCapacity> contracted{};
};

/// The second derivatives of one point, materialised.  Debug only.
/// \ingroup excgrid-kernel
struct PointSecondDerivativeMatrix {
    ComponentMask mask{}; ///< Which components the matrix is over.
    /// The upper triangle, row-major over the active components in identifier
    /// order: entry (i,j), i <= j, at i*active - i*(i-1)/2 + (j-i).
    std::array<double, kSecondDerivativeCapacity * kSecondDerivativeCapacity> upper{};
};

/// LDA second-derivative tier: the upper triangle over (rhoA, rhoB), row-major.
/// Left untouched at a point the kernel's own guards do not answer.
/// \ingroup excgrid-kernel
using LdaSecondDerivative = void (*)(double rhoA, double rhoB, PointSecondDerivativeMatrix& matrix);

/// GGA second-derivative tier: the upper triangle over the five GGA components.
/// \ingroup excgrid-kernel
using GgaSecondDerivative = void (*)(double rhoA,
                                     double rhoB,
                                     double sigmaAa,
                                     double sigmaAb,
                                     double sigmaBb,
                                     PointSecondDerivativeMatrix& matrix);

/// The symmetric third derivatives of one point, materialised, as the
/// generated kernels write them.
/// \ingroup excgrid-kernel
struct PointThirdDerivativeTensor {
    ComponentMask mask{}; ///< Which components the tensor is over.
    /// The upper simplex, grouped by the largest component: entry (i, j, k),
    /// i <= j <= k, over the active components in identifier order, at
    /// k(k+1)(k+2)/6 + j(j+1)/2 + i.
    std::array<double, kThirdDerivativeTensorCapacity> upper{};
};

/// LDA third-derivative tier: the upper simplex over (rhoA, rhoB).
/// \ingroup excgrid-kernel
using LdaThirdDerivative = void (*)(double rhoA, double rhoB, PointThirdDerivativeTensor& tensor);

/// GGA third-derivative tier: the upper simplex over the five GGA components.
/// \ingroup excgrid-kernel
using GgaThirdDerivative = void (*)(double rhoA,
                                    double rhoB,
                                    double sigmaAa,
                                    double sigmaAb,
                                    double sigmaBb,
                                    PointThirdDerivativeTensor& tensor);

/// Which of a caller's components a functional's derivative tier does not
/// span: the components the functional reads and the tier leaves out.
/// \param requested The caller's mask.
/// \param required The components the functional reads.
/// \param spanned The components its derivative tier covers.
/// \returns The uncovered components of the request.
/// \ingroup excgrid-kernel
[[nodiscard]] constexpr ComponentMask UnspannedRequestComponents(
    const ComponentMask& requested,
    const ComponentMask& required,
    const ComponentMask& spanned) noexcept {
    return ComponentMask{requested.bits & required.bits & ~spanned.bits};
}

/// The refusal a second-derivative request earns, or kOk.
/// \param requested The caller's mask.
/// \param required The components the functional reads.
/// \param spanned The components its second-derivative tier covers.
/// \returns kOk, or the named refusal.
/// \ingroup excgrid-kernel
[[nodiscard]] constexpr KernelStatus SecondDerivativeStatus(const ComponentMask& requested,
                                                            const ComponentMask& required,
                                                            const ComponentMask& spanned) noexcept {
    if (spanned.bits == 0)
    {
        return KernelStatus::kRefusedUnsupportedCapability;
    }

    if (UnspannedRequestComponents(requested, required, spanned).bits != 0)
    {
        return KernelStatus::kRefusedSecondDerivativeCoverage;
    }

    return KernelStatus::kOk;
}

/// The refusal a third-derivative request earns, or kOk.
/// \param requested The caller's mask.
/// \param required The components the functional reads.
/// \param spanned The components its third-derivative tier covers.
/// \returns kOk, or the named refusal.
/// \ingroup excgrid-kernel
[[nodiscard]] constexpr KernelStatus ThirdDerivativeStatus(const ComponentMask& requested,
                                                           const ComponentMask& required,
                                                           const ComponentMask& spanned) noexcept {
    if (spanned.bits == 0)
    {
        return KernelStatus::kRefusedUnsupportedCapability;
    }

    if (UnspannedRequestComponents(requested, required, spanned).bits != 0)
    {
        return KernelStatus::kRefusedThirdDerivativeCoverage;
    }

    return KernelStatus::kOk;
}

/// The uniform-mask SoA view of one batch's inputs: seven component arrays of
/// equal length, shared by every point in the batch.  The mask must contain
/// the functional's RequiredMask(); it may be a superset.
/// \ingroup excgrid-kernel
struct BatchPointInputs {
    std::span<const double> rhoA; ///< Alpha-spin density, per point.
    std::span<const double> rhoB; ///< Beta-spin density, per point.
    std::span<const double> sigmaAa; ///< grad(rhoA) . grad(rhoA), per point.
    std::span<const double> sigmaAb; ///< grad(rhoA) . grad(rhoB), per point.
    std::span<const double> sigmaBb; ///< grad(rhoB) . grad(rhoB), per point.
    std::span<const double> tauA; ///< Alpha kinetic-energy density, per point.
    std::span<const double> tauB; ///< Beta kinetic-energy density, per point.
    ComponentMask mask{}; ///< The request's mask, uniform for the batch.

    /// \returns The batch's point count.
    [[nodiscard]] std::size_t size() const noexcept {
        return rhoA.size();
    }
};

/// The SoA view of one batch's outputs: eight derivative arrays and the
/// per-point status, each of the batch's length.  A successful point has all
/// eight values written (unused derivatives as exact zero); a refused point's
/// slots are untouched and its status carries the refusal.
/// \ingroup excgrid-kernel
struct BatchPointOutputs {
    std::span<double> exc; ///< Energy density, per point.
    std::span<double> vrhoA; ///< de/d rhoA, per point.
    std::span<double> vrhoB; ///< de/d rhoB, per point.
    std::span<double> vsigmaAa; ///< de/d sigmaAa, per point.
    std::span<double> vsigmaAb; ///< de/d sigmaAb, per point.
    std::span<double> vsigmaBb; ///< de/d sigmaBb, per point.
    std::span<double> vtauA; ///< de/d tauA, per point.
    std::span<double> vtauB; ///< de/d tauB, per point.
    std::span<KernelStatus> pointStatus; ///< The per-point outcome.

    /// \returns The batch's point count.
    [[nodiscard]] std::size_t size() const noexcept {
        return exc.size();
    }
};

/// The exact (Hartree-Fock-like) exchange a functional requires the consumer to build:
///     K_total = fullRange * K[1/r] + longRange * K[erf(omega r)/r].
/// A global hybrid has longRange == 0 and omega == 0.  The consumer builds both
/// operators from these three numbers and never derives a coefficient itself.
/// Libxc's (cam_alpha, cam_beta, cam_omega) is (fullRange + longRange, -longRange, omega).
/// \ingroup excgrid-kernel
struct ExactExchange {
    double fullRange = 0.0; ///< Fraction of full-range 1/r exchange.
    double longRange = 0.0; ///< Extra fraction of long-range erf(omega r)/r exchange.
    double omega = 0.0; ///< Range-separation parameter, bohr^-1; 0 iff longRange == 0.
};

/// The nonlocal correlation of Vydrov and Van Voorhis, J. Chem. Phys. 133, 244103 (2010),
/// that belongs to a functional.  The consumer computes it: its energy is a double integral
/// over the density and not a function of one point.
/// \ingroup excgrid-kernel
struct NonlocalCorrelation {
    double b = 0.0; ///< The parameter b; zero without nonlocal correlation.
    double c = 0.0; ///< The parameter C.
};

/// What the consumer can build.  A consumer that does not declare
/// rangeSeparatedExchange never receives a range-separated functional, and one that
/// does not declare nonlocalCorrelation never receives a functional with VV10.
/// \ingroup excgrid-kernel
struct ConsumerSupport {
    bool rangeSeparatedExchange = false; ///< Can build K[erf(omega r)/r].
    bool nonlocalCorrelation = false; ///< Can compute the VV10 energy.
};

/// A named, composed XC functional.
/// \ingroup excgrid-kernel
class EXCGRID_XC_EXPORT XcFunctional {
public:
    virtual ~XcFunctional() = default;

    /// Whether the kernel consumes the gradient invariants.
    /// \returns True when sigma terms are present.
    [[nodiscard]] virtual bool UsesGradient() const = 0;

    /// The exact-exchange fraction the consumer routes through its own
    /// Hartree-Fock path: the full-range part of ExactExchangeParts().
    /// A range-separated functional's long-range part is not in this scalar;
    /// read ExactExchangeParts() instead of reconstructing it.
    /// \returns The full-range exact-exchange fraction in [0, 1].
    [[nodiscard]] virtual double ExchangeFraction() const = 0;

    /// The exact exchange this functional's semilocal part was fitted with:
    /// a global hybrid has longRange == 0 and omega == 0.  The default
    /// implementation returns {ExchangeFraction(), 0, 0}.
    /// \returns The three coefficients the consumer builds its exchange from.
    [[nodiscard]] virtual ExactExchange ExactExchangeParts() const noexcept;

    /// Whether the functional needs the long-range operator K[erf(omega r)/r].
    /// \returns True when longRange != 0.
    [[nodiscard]] bool IsRangeSeparated() const noexcept {
        return ExactExchangeParts().longRange != 0.0;
    }

    /// The nonlocal correlation the consumer adds.  The default implementation returns
    /// zeros.
    /// \returns The parameters of VV10.
    [[nodiscard]] virtual NonlocalCorrelation NonlocalCorrelationPart() const noexcept;

    /// Whether the functional needs the nonlocal correlation VV10.
    /// \returns True when b != 0.
    [[nodiscard]] bool HasNonlocalCorrelation() const noexcept {
        return NonlocalCorrelationPart().b != 0.0;
    }

    /// The components this functional reads.
    /// \returns Its required mask.
    [[nodiscard]] virtual ComponentMask RequiredMask() const = 0;

    /// The components this functional's second-derivative tier covers; an empty
    /// mask means no tier.  The default returns an empty mask.
    /// \returns The spanned components.
    [[nodiscard]] virtual ComponentMask SecondDerivativeMask() const noexcept;

    /// Checked one-point entry: validates required-mask coverage and the
    /// physical input-domain contract before dispatching to EvaluatePoint.
    /// Capability refusals from the virtual evaluator remain capability
    /// refusals; invalid input returns kRefusedOutOfDomain.
    /// \param inputs The point's components and mask.
    /// \param result Filled on kOk; untouched otherwise.
    /// \returns kOk, or a named refusal.
    [[nodiscard]] KernelStatus EvaluatePointChecked(const PointInputs& inputs,
                                                    PointResult& result) const;

    /// Raw per-point evaluation on the first-derivative tier.  The caller must
    /// satisfy RequiredMask() and the PointInputs physical domain contract;
    /// implementations and tightly controlled kernels use this directly.
    /// New code should use EvaluatePointChecked.
    /// \param inputs The point's components and mask.
    /// \param result Filled on kOk; untouched otherwise.
    /// \returns kOk, or a named refusal.
    [[nodiscard]] virtual KernelStatus EvaluatePoint(const PointInputs& inputs,
                                                     PointResult& result) const = 0;

    /// One per-point evaluation including a second-derivative contraction; the
    /// default refuses with kRefusedUnsupportedCapability.
    /// \param inputs The point's components.
    /// \param rightHandSide The vector to contract with, by active component.
    /// \param result Filled on kOk; untouched otherwise.
    /// \param second Filled on kOk; untouched otherwise.
    /// \returns kOk, or a named refusal.
    [[nodiscard]] virtual KernelStatus EvaluatePointWithSecondDerivatives(
        const PointInputs& inputs,
        std::span<const double> rightHandSide,
        PointResult& result,
        PointSecondDerivative& second) const;

    /// One per-point evaluation materialising the second-derivative matrix; the
    /// debug path, whose default refuses with kRefusedUnsupportedCapability.
    /// \param inputs The point's components.
    /// \param result Filled on kOk; untouched otherwise.
    /// \param matrix Filled on kOk; untouched otherwise.
    /// \returns kOk, or a named refusal.
    [[nodiscard]] virtual KernelStatus EvaluatePointMaterialising(
        const PointInputs& inputs, PointResult& result, PointSecondDerivativeMatrix& matrix) const;

    /// One per-point evaluation including a third-derivative contraction; the
    /// default refuses with kRefusedUnsupportedCapability.
    ///
    /// For a point with m active components (the caller's mask intersected
    /// with ThirdDerivativeMask(), in identifier order) and K right-hand-side
    /// pairs, `rightHandSide` holds the pairs back to back,
    /// [u_0(m), v_0(m), u_1(m), v_1(m), ...], so its size is 2*K*m, and
    /// `contracted[k*m + i]` is the sum over j and l of
    /// (d^3 e / dq_i dq_j dq_l) u_k[j] v_k[l].  A right-hand side that is not
    /// a whole number of pairs, or a contracted span shorter than K*m, is
    /// kRefusedUnsupportedCombination.
    /// \param inputs The point's components.
    /// \param rightHandSide The pairs to contract with, by active component.
    /// \param result Filled on kOk; untouched otherwise.
    /// \param contracted The contracted output, K*m values; the rest is left
    /// untouched.
    /// \returns kOk, or a named refusal.
    [[nodiscard]] virtual KernelStatus EvaluatePointWithThirdDerivatives(
        const PointInputs& inputs,
        std::span<const double> rightHandSide,
        PointResult& result,
        std::span<double> contracted) const;

    /// The components this functional's third-derivative tier covers; an empty
    /// mask means no tier.  The default returns an empty mask.
    /// \returns The spanned components.
    [[nodiscard]] virtual ComponentMask ThirdDerivativeMask() const noexcept;

    /// One per-point evaluation materialising the third-derivative tensor; the
    /// evidence and debug path, outside the consumer guarantee surface.  The
    /// hot path is EvaluatePointWithThirdDerivatives; this twin exists so the
    /// tier's tensor can be compared entry by entry (a contraction cannot be
    /// used at a non-finite corner, where inf * 0 poisons the sum).
    ///
    /// The tensor is the upper simplex over the caller's active components (its
    /// mask intersected with ThirdDerivativeMask(), identifier order).
    /// ThirdDerivativeMask() reports the contracted tier, and this entry point
    /// is served for exactly the same components.  Its default refuses with
    /// kRefusedUnsupportedCapability.
    /// \param inputs The point's components.
    /// \param result Filled on kOk; untouched otherwise.
    /// \param tensor Filled on kOk; untouched otherwise.
    /// \returns kOk, or a named refusal.
    [[nodiscard]] virtual KernelStatus EvaluatePointMaterialisingThirdDerivatives(
        const PointInputs& inputs, PointResult& result, PointThirdDerivativeTensor& tensor) const;

    /// One batch evaluation over a uniform-mask SoA view; the default refuses
    /// with kRefusedUnsupportedCapability.  Structural failures — span lengths
    /// that disagree, or a mask that does not contain RequiredMask() — refuse
    /// the whole batch before any output is written, with
    /// kRefusedUnsupportedCombination; per-point failures are reported in
    /// pointStatus[i] and leave that point's outputs untouched.  The point API
    /// remains the semantic reference; an empty batch is a valid no-op.
    /// \param inputs The batch's component arrays and mask.
    /// \param outputs The batch's output arrays and per-point status.
    /// \returns kOk for a structurally valid batch (per-point outcomes in
    /// pointStatus), or a named structural refusal.
    [[nodiscard]] virtual KernelStatus EvaluateBatch(const BatchPointInputs& inputs,
                                                     BatchPointOutputs& outputs) const;

    /// Legacy positional adapter: a refusal is reported as a zero-filled value
    /// with the status lost.  New code must use EvaluatePointChecked.
    /// \param rhoA The alpha-spin density.
    /// \param rhoB The beta-spin density.
    /// \param sigmaAa grad(rhoA) . grad(rhoA).
    /// \param sigmaAb grad(rhoA) . grad(rhoB).
    /// \param sigmaBb grad(rhoB) . grad(rhoB).
    /// \returns The energy density and first derivatives.
    /// \ingroup excgrid-kernel
    [[deprecated("status-losing legacy adapter; use EvaluatePointChecked")]]
    XcKernelValue Evaluate(
        double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) const noexcept;
};

/// Validates a point input against the raw point-evaluator domain.
/// Missing required components return kRefusedUnsupportedCombination;
/// non-finite or physically inadmissible inputs return kRefusedOutOfDomain.
/// \param inputs The point's components and mask.
/// \param required The components the functional reads.
/// \returns kOk, kRefusedUnsupportedCombination or kRefusedOutOfDomain.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT KernelStatus ValidatePointDomain(const PointInputs& inputs,
                                                                 ComponentMask required) noexcept;

/// Moves a point that rounding put just outside the domain back into it, for use
/// before EvaluatePointChecked. A density computed from a density matrix can come
/// out as -1e-18 where it is zero in exact arithmetic, and a kernel answers NaN to
/// that.
///
/// A density in [-densityTolerance, 0] becomes 0, together with the gradient
/// invariants and the kinetic energy density of its spin. A kinetic energy density
/// in the same interval becomes 0. A sigmaAb that exceeds
/// sqrt(sigmaAa sigmaBb) by less than one part in 1e10 becomes that limit.
/// Anything farther outside, or non-finite, is not a rounding error: it is refused
/// and \p inputs stays as it was.
/// \param inputs The point; components absent from its mask must be zero, as in a
/// new PointInputs.
/// \param densityTolerance The largest negative density taken as a rounding error.
/// \returns kOk or kRefusedOutOfDomain.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT KernelStatus
RoundPointIntoDomain(PointInputs& inputs, double densityTolerance = 1e-12) noexcept;

/// Resolves a functional that the consumer can build.  A range-separated name
/// needs ConsumerSupport::rangeSeparatedExchange; without it the name is
/// refused, so a consumer that reads only ExchangeFraction() cannot silently
/// build the wrong exchange.
/// \param name The functional name.
/// \param support What the consumer can build.
/// \returns The functional, kUnknownFunctional for a name not in the registry,
/// or kUnsupported for a range-separated name the consumer cannot build.
/// \ingroup excgrid-kernel
#if !defined(__CUDACC__)
[[nodiscard]] EXCGRID_XC_EXPORT Result<const XcFunctional*> ResolveFunctional(
    std::string_view name, ConsumerSupport support) noexcept;
#endif

/// Resolves a functional by its shipped name for a consumer that builds
/// full-range exchange only: a name that needs range-separated exchange or nonlocal
/// correlation is refused (nullptr), so a consumer that does not know of these parts
/// cannot receive one.
/// \param name The functional name.
/// \returns The functional, or nullptr when unknown or refused.
/// \ingroup excgrid-kernel
EXCGRID_XC_EXPORT const XcFunctional* FindFunctional(std::string_view name) noexcept;

/// All shipped functional names, registry order.
/// \returns The name span (owned by the registry).
/// \ingroup excgrid-kernel
EXCGRID_XC_EXPORT std::span<const std::string_view> FunctionalNames() noexcept;

/// The registered name of a functional object, or an empty view for an
/// object the registry does not own.
/// \param functional The functional.
/// \returns Its name.
/// \ingroup excgrid-kernel
EXCGRID_XC_EXPORT std::string_view FunctionalNameOf(const XcFunctional& functional) noexcept;

/// The schema version this build speaks.
/// \returns The version.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT SchemaVersion ContractVersion() noexcept;

} // namespace excgrid
