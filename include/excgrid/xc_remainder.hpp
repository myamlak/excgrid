#pragma once

#include "excgrid/error.hpp"
#include "excgrid/interval/interval.hpp"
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
/// The base sigma passed to the bound API is authoritative for |grad rho|^2:
/// gradNorm must agree with sqrt(sigma) to within
/// 64 epsilon max(1, sqrt(sigma)); disagreement returns kInvalidArgument and an
/// accepted value is canonicalised to sqrt(sigma) before outward widening.
/// \ingroup excgrid-kernel
struct RemainderDirection {
    double a = 0.0;        ///< |delta rho| <= a.
    double b = 0.0;        ///< Euclidean norm ||delta grad rho||_2 <= b.
    double gradNorm = 0.0; ///< |grad rho_0|; must match sqrt(sigma) as above.
    /// Optional C2 diagonal-block data.  All five fields default to zero,
    /// which reproduces the R3-only API and returns c2 = 0.  Nonzero C2 data
    /// require a positive-density point (rho > 0); at rho = 0 a C2 request
    /// returns kInvalidArgument.  For the closed-shell C2 term,
    /// y1Density/y1Gradient are the first-order radii y1 of (density,
    /// gradient), y2Density/y2Gradient are the second-order radii y2, and
    /// radius is the perturbation radius s; the diagonal radius is
    /// e = y2 + s^2 y1.  All C2 radii, a, b and radius s must describe the
    /// same physical perturbation scale; the API cannot infer that provenance.
    double y1Density = 0.0;  ///< y1 density radius.
    double y1Gradient = 0.0; ///< y1 gradient radius.
    double y2Density = 0.0;  ///< y2 density radius.
    double y2Gradient = 0.0; ///< y2 gradient radius.
    double radius = 0.0;     ///< s: diagonal radius e = y2 + s^2 y1.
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
    /// Upper bound R3 <= upper for the same routes and domain as lower.
    /// For a refused route this is the placeholder 0.0 and claims no bound.
    double upper = 0.0;
    /// Non-negative upper bound on the diagonal-block second-order energy
    /// density coefficient, using absolute block norms
    /// N11 = |f_rr|/2, N12 = |f_rs| |grad rho|, N22 = max(|f_s|,
    /// |f_s + 2 f_ss |grad rho|^2|): c2 = N11 (2 y1r er + er^2)
    /// + 2 N12 (y1r eh + er y1h + er eh) + N22 (2 y1h eh + eh^2), with
    /// e = y2 + s^2 y1.  The caller multiplies by |w| and divides by s^2.
    /// Zero when the direction's C2 fields are all zero or the route is refused.
    /// Nonzero C2 data are only accepted at rho > 0; at rho = 0 the call
    /// returns kInvalidArgument instead of returning a zero coefficient.
    double c2 = 0.0;
};

/// The interval tier version string; recorded with every bound gate.
/// \returns The interval tier version string.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT std::string_view XcIntervalTierVersion() noexcept;

/// Two-sided bounds of the beyond-quadratic remainder of the closed-shell
/// functional's energy density along every admissible geometric perturbation
/// path at one point.  The direction ranges are those computed at radius
/// s_box; the bounds cover s <= s_box and the coupled direction domain
/// described by RemainderDirection.  With the default method
/// kRemainderMethodPathJet, routes kRemainderRoutePathJet and
/// kRemainderRouteFallback return certified lower <= R3 <= upper and the
/// non-negative C2 coefficient; route kRemainderRouteRefused (route 2) returns
/// the placeholder 0.0 and no bound is claimed.  With method kRemainderMethodCentred every result is a non-certified
/// comparison value regardless of route (including its fallback route).  The
/// default method evaluates the path-conditioned Taylor1 top coefficient over
/// the segmented Taylor-Lagrange weights; a path reaching rho = 0 is refused
/// with kRemainderReasonDensityBoundary, and a strictly positive path whose jet
/// is non-finite uses the value-only / path-piece fallback or refuses with
/// kRemainderReasonNonFinite.
/// The base sigma is authoritative for |grad rho|^2: direction.gradNorm must
/// agree with sqrt(sigma) to within 64 epsilon max(1, sqrt(sigma)), or the call
/// returns kInvalidArgument; an accepted value is canonicalised to sqrt(sigma)
/// before outward widening.  Nonzero C2 fields require rho > 0 and otherwise
/// return kInvalidArgument.  At rho = 0 the legacy all-zero direction
/// (a = b = 0 and no C2 data) still returns the zero remainder result with
/// c2 = 0, while a nonzero direction is refused with
/// kRemainderReasonDensityBoundary.  All supplied C2 radii, a, b and s must
/// describe the same physical perturbation scale.
/// The shipped interval-tier programs cover the closed-shell LDA names "slater",
/// "vwn5", "vwn3", "pw92", "svwn" and "spw92" and the PBE-family names "pbe",
/// "pbe_x" and "pbe_c".  Other known registry names return kUnsupported and
/// unknown names kUnknownFunctional.
/// \param functional The shipped functional name.
/// \param rho The closed-shell density at the point.
/// \param sigma |grad rho|^2 at the point.
/// \param direction The S-metric direction ranges.
/// \param options Enclosure options.
/// \returns The two-sided bound, C2 coefficient and route, or a named refusal.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT Result<RemainderBound> XcRemainderLowerBound(
    std::string_view functional, double rho, double sigma,
    const RemainderDirection& direction, const RemainderBoundOptions& options = {}) noexcept;

/// Batched form of XcRemainderLowerBound over the same point arrays.
/// Each point is validated exactly as in XcRemainderLowerBound.
/// \param functional The shipped functional name.
/// \param rho Point densities.
/// \param sigma Point |grad rho|^2 values.
/// \param direction Point direction ranges.
/// \param options Enclosure options.
/// \param out Receives one RemainderBound per point.
/// \returns Success, or a named refusal when the shape, functional or a point is invalid.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT Result<void> XcRemainderLowerBoundBatch(
    std::string_view functional, std::span<const double> rho, std::span<const double> sigma,
    std::span<const RemainderDirection> direction, const RemainderBoundOptions& options,
    std::span<RemainderBound> out) noexcept;

/// Point evaluation bounds by zero-width interval evaluation of a closed-shell
/// energy-density program at one point: an enclosure of e_xc,
/// v_xc = (de/drho, de/dsigma) and
/// f_xc = (d2e/drho2, d2e/drho dsigma, d2e/dsigma2).  The input point box has
/// zero width; outward-rounded interval arithmetic and libm calls make each
/// result interval have a small nonzero width that bounds the point evaluation
/// error (the width is zero only at exact zero operations).  The same shipped
/// closed-shell LDA and PBE names as the remainder API are supported; other
/// known registry names return kUnsupported and unknown names
/// kUnknownFunctional.
/// \ingroup excgrid-kernel
struct XcEvaluationBounds {
    numeric::Interval energyDensity; ///< Enclosure of e_xc(rho, sigma).
    numeric::Interval vRho;          ///< Enclosure of de/drho.
    numeric::Interval vSigma;        ///< Enclosure of de/dsigma.
    numeric::Interval fRhoRho;       ///< Enclosure of d2e/drho2.
    numeric::Interval fRhoSigma;     ///< Enclosure of d2e/drho dsigma.
    numeric::Interval fSigmaSigma;   ///< Enclosure of d2e/dsigma2.
};

/// Point evaluation-error bounds over a zero-width input point box.
/// The point must have rho > 0 and sigma >= 0; zero density returns
/// kInvalidArgument.  All six returned intervals are finite; a non-finite
/// point evaluation returns kInvalidArgument.
/// \param functional The shipped closed-shell functional name.
/// \param rho The closed-shell density at the point (strictly positive).
/// \param sigma |grad rho|^2 at the point (non-negative).
/// \returns The six finite enclosures, or a named refusal.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT Result<XcEvaluationBounds> XcPointEvaluationBounds(
    std::string_view functional, double rho, double sigma) noexcept;

/// Transcendental backend used by the box evaluation API.
/// \ingroup excgrid-kernel
enum class XcTranscendentalBackend : std::uint8_t {
    /// Host libm widened by the documented ULP allowances (8 ulps for exp,
    /// log, log1p, expm1, atan and real pow; 2 ulps for sqrt).  This is a
    /// platform contract: it is certified only for a host whose libm meets
    /// those allowances.
    kPlatformLibm = 0,
    /// MPFR directed rounding for every transcendental operation, independent
    /// of the host libm.  Available when excgrid was built with
    /// EXCGRID_WITH_MPFR; otherwise requests return kMathBackendUnavailable.
    kDirectedMpfr = 1,
};

/// Provenance recorded with a box evaluation result.
/// \ingroup excgrid-kernel
struct XcEvaluationProvenance {
    std::string_view intervalProgramVersion; ///< Interval tier version string.
    XcTranscendentalBackend transcendentalBackend =
        XcTranscendentalBackend::kPlatformLibm; ///< Backend used by the evaluation.
    std::string_view transcendentalBackendVersion; ///< Backend version, empty when unavailable.
};

/// Box evaluation bounds: the six point-evaluation enclosures evaluated over
/// a nonzero-width input box, with the provenance needed to record the
/// interval-program version and transcendental backend.
/// \ingroup excgrid-kernel
struct XcEvaluationBoxBounds : XcEvaluationBounds {
    XcEvaluationProvenance provenance; ///< Interval-program and backend provenance.
};

/// Reports whether a transcendental backend is available in this build.
/// \param backend The requested backend.
/// \returns True when the backend can be used; false for an unavailable or
/// unknown backend.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT bool XcTranscendentalBackendAvailable(
    XcTranscendentalBackend backend) noexcept;

/// Version string of a transcendental backend.
/// \param backend The requested backend.
/// \returns A static version string (for example "platform-libm" or
/// "mpfr-<version>-directed"), or an empty view when the backend is unknown or
/// unavailable.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT std::string_view XcTranscendentalBackendVersion(
    XcTranscendentalBackend backend) noexcept;

/// Box evaluation bounds over an input box in (rho, sigma), using the
/// platform-libm transcendental backend.
/// Both intervals must be finite and ordered, with rho.lo > 0 and
/// sigma.lo >= 0; a box reaching or crossing zero density, a negative sigma
/// or a non-finite result returns kInvalidArgument.  The six returned
/// intervals enclose the energy density, its first derivatives and its second
/// derivatives throughout every point of the input box, using the generated
/// interval programs and Taylor2 derivative machinery and the shipped
/// closed-shell names as XcPointEvaluationBounds; other known registry names
/// return kUnsupported and unknown names kUnknownFunctional.  The returned
/// provenance records the interval-program version and the platform-libm
/// backend; low-density or otherwise unresolved points are refused, never
/// clamped or silently dropped.  This overload uses the platform-libm
/// contract; a caller that needs a platform-independent transcendental
/// certificate must use the overload selecting kDirectedMpfr.
/// \param functional The shipped closed-shell functional name.
/// \param rho The closed-shell density interval (strictly positive).
/// \param sigma The |grad rho|^2 interval (non-negative).
/// \returns The six finite box enclosures with provenance, or a named refusal.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT Result<XcEvaluationBoxBounds> XcEvaluationBoundsBox(
    std::string_view functional, numeric::Interval rho, numeric::Interval sigma) noexcept;

/// Box evaluation bounds over an input box in (rho, sigma) with an explicit
/// transcendental backend.
/// The input domain, supported names and refusal conditions are those of the
/// three-argument overload.  A backend that is unknown or unavailable in this
/// build returns kMathBackendUnavailable.
/// \param functional The shipped closed-shell functional name.
/// \param rho The closed-shell density interval (strictly positive).
/// \param sigma The |grad rho|^2 interval (non-negative).
/// \param backend The transcendental backend to use.
/// \returns The six finite box enclosures with provenance, or a named refusal.
/// \ingroup excgrid-kernel
[[nodiscard]] EXCGRID_XC_EXPORT Result<XcEvaluationBoxBounds> XcEvaluationBoundsBox(
    std::string_view functional, numeric::Interval rho, numeric::Interval sigma,
    XcTranscendentalBackend backend) noexcept;

} // namespace excgrid
