#pragma once

#include "excgrid/error.hpp"
#include "excgrid/interval/interval.hpp"
#include "excgrid/xc_export.h"
#include "excgrid/xc_remainder.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <string_view>

namespace excgrid {

/// Per-spin direction ranges for an open-shell perturbation path.
/// The two density ranges are asymmetric in general: r_A in [-aAminus, aAplus]
/// and r_B in [-aBminus, aBplus].  The per-spin gradient-change balls have
/// radii bA and bB.  The total gradient-change radius is b = bA + bB, so with
/// gammaGrad = |grad rho_A + grad rho_B|^2 the path invariants satisfy
/// x in [-sqrt(gammaGrad) b, sqrt(gammaGrad) b] and y in [0, b^2].  gammaGrad
/// is the authoritative invariant; gradNormTotal is the redundant supplied
/// norm and must agree with sqrt(gammaGrad) within a tight rounding tolerance
/// (otherwise the call returns kInvalidArgument).  A structurally empty spin
/// channel must have zero density and zero direction radii.
/// \ingroup excgrid-kernel
struct SpinRemainderDirection {
    double aAminus = 0.0; ///< r_A lower bound magnitude: r_A >= -aAminus.
    double aAplus = 0.0; ///< r_A upper bound: r_A <= aAplus.
    double aBminus = 0.0; ///< r_B lower bound magnitude: r_B >= -aBminus.
    double aBplus = 0.0; ///< r_B upper bound: r_B <= aBplus.
    double bA = 0.0; ///< ||h_A||_2 <= bA.
    double bB = 0.0; ///< ||h_B||_2 <= bB.
    double gradNormTotal = 0.0; ///< |grad rho_A + grad rho_B|; must match sqrt(gammaGrad).
};

/// Occupancy and spin-edge data for an open-shell point.
/// A non-empty channel (rank > 0) needs rho_s > 0 and the strict spin-edge
/// condition S |psi_s| < sqrt(rho_s), where S is perturbationScale; equality or
/// a larger amplitude refuses the point with xc.remainder.spin-edge.A or .B.
/// On a path the same condition is checked at the minimum channel density
/// rho_s - a_s^- over the density box, and rho_s - a_s^- > 0 is required
/// separately.  A structural empty channel (rank == 0) must have rho_s == 0
/// and zero path radii; it routes to the explicit fully-polarised one-spin
/// program.
/// \ingroup excgrid-kernel
struct SpinEdgeGuard {
    int rankA = 1; ///< Occupied rank n_A; 0 means structurally empty.
    int rankB = 1; ///< Occupied rank n_B; 0 means structurally empty.
    double perturbationScale = 0.0; ///< S = sqrt(s_A^2 + s_B^2).
    double psiNormA = 0.0; ///< |psi_A| = ||S^{-1/2} phi_A||_2.
    double psiNormB = 0.0; ///< |psi_B| = ||S^{-1/2} phi_B||_2.
};

/// The spin branch selected for a point evaluation.
/// \ingroup excgrid-kernel
inline constexpr std::uint8_t kXcSpinBranchTwoSpin = 0; ///< Both channels populated.
inline constexpr std::uint8_t kXcSpinBranchOneSpinA = 1; ///< Only channel A populated.
inline constexpr std::uint8_t kXcSpinBranchOneSpinB = 2; ///< Only channel B populated.
inline constexpr std::uint8_t kXcSpinBranchEmpty = 3; ///< Both channels structurally empty.

/// Named refusal strings for spin-edge failures.
/// \ingroup excgrid-kernel
inline constexpr std::string_view kXcSpinEdgeRefusalA = "xc.remainder.spin-edge.A";
inline constexpr std::string_view kXcSpinEdgeRefusalB = "xc.remainder.spin-edge.B";

/// Additional RemainderBound reason codes for non-empty spin-channel edges.
/// \ingroup excgrid-kernel
inline constexpr std::uint8_t kRemainderReasonSpinEdgeA = 3;
inline constexpr std::uint8_t kRemainderReasonSpinEdgeB = 4;

/// Zero-width interval point bounds for an open-shell energy density in the
/// canonical variables q = (rho_A, rho_B, gamma), gamma = sigma_AA + 2 sigma_AB
/// + sigma_BB.  Energy and all first and second derivatives are enclosures of
/// the straight-line spin interval program evaluated by three pairwise
/// Taylor2<Interval, 2> passes: (rho_A, rho_B), (rho_A, gamma) and
/// (rho_B, gamma), with repeated entries intersected when they overlap.
/// For a one-spin branch the populated channel slot carries the one-spin
/// density derivative and the absent-channel derivative slots are zero-filled;
/// spinBranch identifies the branch.  For the both-empty branch all entries
/// are zero.
/// \ingroup excgrid-kernel
struct XcSpinEvaluationBounds {
    numeric::Interval energyDensity; ///< Enclosure of e_xc.
    numeric::Interval vRhoA; ///< Enclosure of de/drho_A.
    numeric::Interval vRhoB; ///< Enclosure of de/drho_B.
    numeric::Interval vGamma; ///< Enclosure of de/dgamma.
    numeric::Interval fRhoARhoA; ///< Enclosure of d2e/drho_A^2.
    numeric::Interval fRhoARhoB; ///< Enclosure of d2e/drho_A drho_B.
    numeric::Interval fRhoBRhoB; ///< Enclosure of d2e/drho_B^2.
    numeric::Interval fRhoAGamma; ///< Enclosure of d2e/drho_A dgamma.
    numeric::Interval fRhoBGamma; ///< Enclosure of d2e/drho_B dgamma.
    numeric::Interval fGammaGamma; ///< Enclosure of d2e/dgamma^2.
    std::uint8_t spinBranch = kXcSpinBranchTwoSpin; ///< Selected spin branch.
};

/// The same point bounds mapped linearly to s = (rho_A, rho_B, sigma_AA,
/// sigma_AB, sigma_BB) with weights (1, 2, 1): v_sigma = J^T v_q and
/// H_sigma = J^T H_q J, where J maps the three sigma variables to gamma.
/// \ingroup excgrid-kernel
struct XcSpinSigmaEvaluationBounds {
    numeric::Interval energyDensity; ///< Enclosure of e_xc.
    numeric::Interval vRhoA; ///< Enclosure of de/drho_A.
    numeric::Interval vRhoB; ///< Enclosure of de/drho_B.
    numeric::Interval vSigmaAA; ///< Enclosure of de/dsigma_AA.
    numeric::Interval vSigmaAB; ///< Enclosure of de/dsigma_AB.
    numeric::Interval vSigmaBB; ///< Enclosure of de/dsigma_BB.
    numeric::Interval fRhoARhoA; ///< Enclosure of d2e/drho_A^2.
    numeric::Interval fRhoARhoB; ///< Enclosure of d2e/drho_A drho_B.
    numeric::Interval fRhoBRhoB; ///< Enclosure of d2e/drho_B^2.
    numeric::Interval fRhoASigmaAA; ///< Enclosure of d2e/drho_A dsigma_AA.
    numeric::Interval fRhoASigmaAB; ///< Enclosure of d2e/drho_A dsigma_AB.
    numeric::Interval fRhoASigmaBB; ///< Enclosure of d2e/drho_A dsigma_BB.
    numeric::Interval fRhoBSigmaAA; ///< Enclosure of d2e/drho_B dsigma_AA.
    numeric::Interval fRhoBSigmaAB; ///< Enclosure of d2e/drho_B dsigma_AB.
    numeric::Interval fRhoBSigmaBB; ///< Enclosure of d2e/drho_B dsigma_BB.
    numeric::Interval fSigmaAASigmaAA; ///< Enclosure of d2e/dsigma_AA^2.
    numeric::Interval fSigmaAASigmaAB; ///< Enclosure of d2e/dsigma_AA dsigma_AB.
    numeric::Interval fSigmaAASigmaBB; ///< Enclosure of d2e/dsigma_AA dsigma_BB.
    numeric::Interval fSigmaABSigmaAA; ///< Enclosure of d2e/dsigma_AB dsigma_AA.
    numeric::Interval fSigmaABSigmaAB; ///< Enclosure of d2e/dsigma_AB^2.
    numeric::Interval fSigmaABSigmaBB; ///< Enclosure of d2e/dsigma_AB dsigma_BB.
    numeric::Interval fSigmaBBSigmaAA; ///< Enclosure of d2e/dsigma_BB dsigma_AA.
    numeric::Interval fSigmaBBSigmaAB; ///< Enclosure of d2e/dsigma_BB dsigma_AB.
    numeric::Interval fSigmaBBSigmaBB; ///< Enclosure of d2e/dsigma_BB^2.
    std::uint8_t spinBranch = kXcSpinBranchTwoSpin; ///< Selected spin branch.
};

/// Maps canonical (rho_A, rho_B, gamma) point bounds to the five-variable
/// spin-sigma convention with sigma weights (1, 2, 1).
/// \param canonical The canonical point bounds.
/// \returns The sigma-mapped bounds.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT XcSpinSigmaEvaluationBounds
XcSpinSigmaBounds(const XcSpinEvaluationBounds& canonical) noexcept;

/// Point evaluation-error bounds for an open-shell functional by zero-width
/// interval evaluation.  A non-empty spin channel requires the strict point
/// guard S |psi_s| < sqrt(rho_s); the path API checks the same inequality at
/// the minimum channel density rho_s - a_s^- over its path box.  The supported
/// spin programs cover the LDA names "slater", "vwn5", "vwn3", "pw92", "svwn",
/// "spw92" and the PBE correlation name "pbe_c".  The PBE exchange ("pbe_x")
/// and total PBE ("pbe") names are known registry names without a spin interval
/// program and return kUnsupported; exchange is composed separately by the
/// exact spin-scaling identity.
/// \param functional The shipped functional name.
/// \param rhoA Spin-A density.
/// \param rhoB Spin-B density.
/// \param sigmaAA |grad rho_A|^2.
/// \param sigmaAB grad rho_A . grad rho_B.
/// \param sigmaBB |grad rho_B|^2.
/// \param guard Occupancy and spin-edge data.
/// \returns The canonical point bounds, or a named refusal.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT Result<XcSpinEvaluationBounds> XcSpinPointEvaluationBounds(
    std::string_view functional,
    double rhoA,
    double rhoB,
    double sigmaAA,
    double sigmaAB,
    double sigmaBB,
    const SpinEdgeGuard& guard = {}) noexcept;

/// Open-shell two-sided-safe lower bound of the beyond-quadratic correlation
/// remainder R3 along the spin-resolved path rho_A(t) = rho_A + t r_A,
/// rho_B(t) = rho_B + t r_B, gamma(t) = gamma0 + 2 t x + t^2 y.  With the
/// default path-jet method routes 3 (path jet) return a certified lower bound
/// lower <= R3 valid over the asymmetric direction ranges and the coupled
/// spin-gradient domain; route 2 (refused) returns placeholder 0.0 and claims
/// no bound.  A non-empty spin channel failing S |psi| < sqrt(rho_s - a_s^-)
/// at the minimum density of its box, or reaching zero density
/// (rho_s - a_s^- <= 0), is refused with reason 3 (A) or 4 (B); a structurally
/// empty channel routes to the explicit fully-polarised one-spin program.
/// gammaGrad is the authoritative gradient invariant and is used for the x
/// enclosure; direction.gradNormTotal must match sqrt(gammaGrad) within a
/// tight rounding tolerance or the call returns kInvalidArgument.  Of the
/// RemainderBoundOptions fields, topOrder, method, pathSegments and
/// maxPathSegments are used; densityFloor, fallbackPathPieces and
/// fallbackLadderRungs are validated for contract compatibility but unused by
/// the spin route (the spin density box is guarded explicitly and a non-finite
/// spin jet refuses rather than falling back).  Centred method results are
/// non-certified comparison values.  Supported functional names are those of
/// XcSpinPointEvaluationBounds.
/// \param functional The shipped functional name.
/// \param rhoA Spin-A density at the point.
/// \param rhoB Spin-B density at the point.
/// \param gammaGrad |grad rho_A + grad rho_B|^2 at the point.
/// \param direction Per-spin direction ranges.
/// \param guard Occupancy and spin-edge data.
/// \param options Enclosure options.
/// \returns The lower bound, route and reason, or a named refusal.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT Result<RemainderBound> XcSpinRemainderLowerBound(
    std::string_view functional,
    double rhoA,
    double rhoB,
    double gammaGrad,
    const SpinRemainderDirection& direction,
    const SpinEdgeGuard& guard = {},
    const RemainderBoundOptions& options = {}) noexcept;

/// Batched form of XcSpinRemainderLowerBound over the same point arrays.
/// \param functional The shipped functional name.
/// \param rhoA Spin-A point densities.
/// \param rhoB Spin-B point densities.
/// \param gammaGrad Point |grad rho_A + grad rho_B|^2 values.
/// \param direction Per-spin direction ranges.
/// \param guard Per-point occupancy and spin-edge data.
/// \param options Enclosure options.
/// \param out Receives one RemainderBound per point.
/// \returns Success, or a named refusal when a shape or functional is invalid.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT Result<void> XcSpinRemainderLowerBoundBatch(
    std::string_view functional,
    std::span<const double> rhoA,
    std::span<const double> rhoB,
    std::span<const double> gammaGrad,
    std::span<const SpinRemainderDirection> direction,
    std::span<const SpinEdgeGuard> guard,
    const RemainderBoundOptions& options,
    std::span<RemainderBound> out) noexcept;

/// The refusal name of a spin remainder reason code.
/// \param reason A RemainderBound reason value.
/// \returns The stable refusal name, or an empty view for an unknown value.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT std::string_view XcSpinRemainderReasonName(
    std::uint8_t reason) noexcept;

/// The stable refusal name of a spin-edge error code.
/// \param error An error code returned by the spin API.
/// \returns xc.remainder.spin-edge.A or .B for kSpinEdgeA/kSpinEdgeB, otherwise empty.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT std::string_view XcSpinEdgeRefusalName(ErrorCode error) noexcept;

} // namespace excgrid
