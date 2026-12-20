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

/// Options for the centred remainder enclosure.
/// \ingroup excgrid-kernel
struct RemainderBoundOptions {
    int topOrder = 6;           ///< N in the centred Lagrange form; recorded.
    double densityFloor = 1e-14; ///< Boxes whose lower edge reaches this use the fallback; recorded.
    int fallbackPathPieces = 8; ///< Path pieces for the fallback enclosure.
    int fallbackLadderRungs = 8; ///< Radius rungs (ratio 2) for the fallback enclosure.
};

/// The route a per-point bound was produced by.
/// \ingroup excgrid-kernel
inline constexpr std::uint8_t kRemainderRouteCentred = 0;
inline constexpr std::uint8_t kRemainderRouteFallback = 1;
inline constexpr std::uint8_t kRemainderRouteRefused = 2;

/// A per-point lower bound of the beyond-quadratic XC energy remainder R3.
/// \ingroup excgrid-kernel
struct RemainderBound {
    double lower = 0.0;   ///< R3 >= lower at this point (lower <= 0); valid for s <= s_box.
    std::uint8_t route = kRemainderRouteCentred; ///< 0 centred, 1 fallback, 2 refused (non-finite).
};

/// The interval tier version string; recorded with every bound gate.
/// \returns The interval tier version string.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT std::string_view XcIntervalTierVersion() noexcept;

/// Lower bound of the beyond-quadratic remainder of the closed-shell functional's
/// energy density along every admissible perturbation path at one point.  The
/// direction ranges are those computed at radius s_box; the bound covers s <= s_box.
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
