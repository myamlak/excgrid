#pragma once

#include "excgrid/error.hpp"
#include "excgrid/xc_export.h"

#include <cstddef>
#include <cstdint>
#include <span>
#include <string_view>

namespace excgrid {

/// Per-point direction ranges from the S-metric bound.
/// \ingroup excgrid-kernel
struct RemainderDirection {
    double a = 0.0;        ///< |delta rho| <= a.
    double b = 0.0;        ///< |delta grad rho| <= b.
    double gradNorm = 0.0; ///< |grad rho_0|.
};

/// The enclosure method selected in RemainderBoundOptions.
/// \ingroup excgrid-kernel
inline constexpr std::uint8_t kRemainderMethodCentred = 0; ///< Legacy bivariate box.
inline constexpr std::uint8_t kRemainderMethodPathJet = 1; ///< Path-conditioned Taylor1 jet (default).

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
inline constexpr std::uint8_t kRemainderRouteCentred = 0; ///< Legacy bivariate centred box.
inline constexpr std::uint8_t kRemainderRouteFallback = 1; ///< Value-only or path-piece fallback.
inline constexpr std::uint8_t kRemainderRouteRefused = 2;  ///< No certified lower bound.
inline constexpr std::uint8_t kRemainderRoutePathJet = 3;  ///< Path-conditioned Taylor1 route.

/// Why a bound took its route; zero when the route is certified without a refusal.
/// \ingroup excgrid-kernel
inline constexpr std::uint8_t kRemainderReasonNone = 0;
inline constexpr std::uint8_t kRemainderReasonDensityBoundary = 1; ///< Path reaches rho = 0.
inline constexpr std::uint8_t kRemainderReasonNonFinite = 2;       ///< Interval enclosure non-finite.

/// A per-point lower bound of the beyond-quadratic XC energy remainder R3.
/// \ingroup excgrid-kernel
struct RemainderBound {
    double lower = 0.0;   ///< R3 >= lower at this point (lower <= 0); valid for s <= s_box.
    std::uint8_t route = kRemainderRouteCentred; ///< 0 centred, 1 fallback, 2 refused, 3 path jet.
    std::uint8_t reason = kRemainderReasonNone;  ///< 0 none, 1 density boundary, 2 non-finite.
    int segments = 0;     ///< t-segments evaluated by the path-jet route; 0 otherwise.
};

/// The interval tier version string; recorded with every bound gate.
/// \returns The interval tier version string.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT std::string_view XcIntervalTierVersion() noexcept;

/// Lower bound of the beyond-quadratic remainder of the closed-shell functional's
/// energy density along every admissible perturbation path at one point.  The
/// direction ranges are those computed at radius s_box; the bound covers s <= s_box.
/// The default method evaluates the path-conditioned Taylor1 top coefficient over
/// the segmented Taylor-Lagrange weights; a path reaching rho = 0 is refused with
/// kRemainderReasonDensityBoundary, and a strictly positive path whose jet is
/// non-finite uses the value-only/path-piece fallback or refuses with
/// kRemainderReasonNonFinite.  Setting method to kRemainderMethodCentred selects
/// the legacy bivariate box as a comparison baseline.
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
