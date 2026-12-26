#pragma once

#include "excgrid/error.hpp"
#include "excgrid/xc_export.h"

#include <cstddef>
#include <cstdint>
#include <span>
#include <string_view>

namespace excgrid {

/// Per-point direction ranges from the S-metric bound.
/// The certified domain is the geometric gradient-perturbation set: every
/// admissible path has |delta rho| <= a and comes from a gradient change
/// vector delta g with Euclidean norm <= b, so the scalar path invariants
/// X = g . delta g and Y = ||delta g||^2 satisfy |X| <= gradNorm b,
/// 0 <= Y <= b^2 and the Cauchy coupling X^2 <= gradNorm^2 Y.  The
/// independent box over (delta rho, X, Y) is only a conservative outer
/// enclosure used inside the interval arithmetic.
/// \ingroup excgrid-kernel
struct RemainderDirection {
    double a = 0.0;        ///< |delta rho| <= a.
    double b = 0.0;        ///< Euclidean norm ||delta grad rho||_2 <= b.
    double gradNorm = 0.0; ///< |grad rho_0|.
};

/// The enclosure method selected in RemainderBoundOptions.
/// \ingroup excgrid-kernel
inline constexpr std::uint8_t kRemainderMethodCentred = 0; ///< Legacy non-certified bivariate box baseline.
inline constexpr std::uint8_t kRemainderMethodPathJet = 1; ///< Path-conditioned Taylor1 jet (default; certified method).

/// Options for the remainder enclosure.
/// \ingroup excgrid-kernel
struct RemainderBoundOptions {
    int topOrder = 6;            ///< N in the Lagrange form; recorded.
    double densityFloor = 1e-14; ///< Diagnostic/work trigger for low-density boxes; recorded.
    int fallbackPathPieces = 8;  ///< Path pieces for the fallback enclosure.
    int fallbackLadderRungs = 8; ///< Radius rungs (ratio 2) for the fallback enclosure.
    std::uint8_t method = kRemainderMethodPathJet; ///< Enclosure method; recorded.
    int pathSegments = 4;        ///< Initial equal t-segments of the path-jet route.
    int maxPathSegments = 4;     ///< Maximum t-segments; above pathSegments enables bisection.
};

/// The route a per-point bound was produced by.
/// \ingroup excgrid-kernel
inline constexpr std::uint8_t kRemainderRouteCentred = 0; ///< Legacy centred box; non-certified comparison value regardless of method.
inline constexpr std::uint8_t kRemainderRouteFallback = 1; ///< Value-only or path-piece fallback; certified under the path-jet method only.
inline constexpr std::uint8_t kRemainderRouteRefused = 2;  ///< Refused; no bound is claimed.
inline constexpr std::uint8_t kRemainderRoutePathJet = 3;  ///< Path-conditioned Taylor1 route; certified under the path-jet method.

/// Why a bound took its route; zero when the route is not a refusal.
/// \ingroup excgrid-kernel
inline constexpr std::uint8_t kRemainderReasonNone = 0;
inline constexpr std::uint8_t kRemainderReasonDensityBoundary = 1; ///< Path reaches rho = 0.
inline constexpr std::uint8_t kRemainderReasonNonFinite = 2;       ///< Interval enclosure non-finite.

/// A per-point lower bound of the beyond-quadratic XC energy remainder R3.
/// \ingroup excgrid-kernel
struct RemainderBound {
    /// For a kRemainderMethodPathJet result, routes kRemainderRoutePathJet
    /// and kRemainderRouteFallback return a certified lower bound R3 >= lower
    /// (lower <= 0) valid for s <= s_box; kRemainderRouteRefused uses the
    /// placeholder 0.0 and claims no bound.  A kRemainderMethodCentred result
    /// is a non-certified comparison value regardless of its route (including
    /// kRemainderRouteFallback).
    double lower = 0.0;
    std::uint8_t route = kRemainderRouteCentred; ///< 0 centred, 1 fallback, 2 refused, 3 path jet.
    std::uint8_t reason = kRemainderReasonNone;  ///< 0 none, 1 density boundary, 2 non-finite;
                                                  ///< spin codes 3/4 (spin-edge A/B) are in xc_spin_remainder.hpp.
    int segments = 0;     ///< t-segments evaluated by the path-jet route; 0 otherwise.
};

/// The interval tier version string; recorded with every bound gate.
/// \returns The interval tier version string.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT std::string_view XcIntervalTierVersion() noexcept;

/// Lower bound of the beyond-quadratic remainder of the closed-shell functional's
/// energy density along every admissible geometric perturbation path at one point.
/// The direction ranges are those computed at radius s_box; the bound covers
/// s <= s_box and the coupled direction domain described by RemainderDirection.
/// With the default method kRemainderMethodPathJet, routes kRemainderRoutePathJet
/// and kRemainderRouteFallback return a certified bound R3 >= lower; route
/// kRemainderRouteRefused (route 2) returns the placeholder 0.0 and no bound is
/// claimed.  With method kRemainderMethodCentred every result is a non-certified
/// comparison value regardless of route (including its fallback route).  The
/// default method evaluates the path-conditioned Taylor1 top coefficient over
/// the segmented Taylor-Lagrange weights; a path reaching rho = 0 is refused
/// with kRemainderReasonDensityBoundary, and a strictly positive path whose jet
/// is non-finite uses the value-only / path-piece fallback or refuses with
/// kRemainderReasonNonFinite.
/// The shipped interval-tier programs cover the closed-shell LDA names "slater",
/// "vwn5", "vwn3", "pw92", "svwn" and "spw92" and the PBE-family names "pbe",
/// "pbe_x" and "pbe_c".  Other known registry names return kUnsupported and
/// unknown names kUnknownFunctional.
/// \param functional The shipped functional name.
/// \param rho The closed-shell density at the point.
/// \param sigma |grad rho|^2 at the point.
/// \param direction The S-metric direction ranges.
/// \param options Enclosure options.
/// \returns The lower bound and its route, or a named refusal.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT Result<RemainderBound> XcRemainderLowerBound(
    std::string_view functional, double rho, double sigma,
    const RemainderDirection& direction, const RemainderBoundOptions& options = {}) noexcept;

/// Batched form of XcRemainderLowerBound over the same point arrays.
/// \param functional The shipped functional name.
/// \param rho Point densities.
/// \param sigma Point |grad rho|^2 values.
/// \param direction Point direction ranges.
/// \param options Enclosure options.
/// \param out Receives one RemainderBound per point.
/// \returns Success, or a named refusal when the shape or functional is invalid.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT Result<void> XcRemainderLowerBoundBatch(
    std::string_view functional, std::span<const double> rho, std::span<const double> sigma,
    std::span<const RemainderDirection> direction, const RemainderBoundOptions& options,
    std::span<RemainderBound> out) noexcept;

} // namespace excgrid
