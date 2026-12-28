// The interval-tier remainder enclosure: path-conditioned Taylor1 jets over
// segmented Taylor-Lagrange weights (tier 2), with the legacy centred
// bivariate box selectable for comparison and a value-only / path-piece
// fallback for strictly positive boxes whose path jet is non-finite.

#if defined(__FAST_MATH__)
#error "excgrid interval evaluation requires IEEE floating-point semantics"
#endif

#include "excgrid/xc_remainder.hpp"

#include "../generated/lda_energy.hpp"
#include "../generated/pbe_energy.hpp"
#include "excgrid/interval/taylor1.hpp"
#include "excgrid/interval/taylor2.hpp"
#include "excgrid/kernel.hpp"

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <string_view>

namespace excgrid {

namespace {

using numeric::Interval;
using numeric::PowInt;
using numeric::Taylor1;
using numeric::Taylor2;

[[nodiscard]] constexpr RemainderBound MakeBound(double lower,
                                                 std::uint8_t route,
                                                 std::uint8_t reason = kRemainderReasonNone,
                                                 int segments = 0,
                                                 double upper = 0.0,
                                                 double c2 = 0.0) noexcept {
    return RemainderBound{lower, route, reason, segments, upper, c2};
}

// The radii enter the path boxes and the C2 diagonal radii as non-negative
// bounds.  Widen every non-negative input by one ulp upward so a computed
// boundary double encloses its real value before any interval operation.
[[nodiscard]] RemainderDirection RoundDirectionOutward(
    const RemainderDirection& direction) noexcept {
    RemainderDirection out = direction;
    const auto up = [](double value) noexcept {
        return value > 0.0 ? numeric::detail::RoundUp(value, 1) : value;
    };
    out.a = up(direction.a);
    out.b = up(direction.b);
    out.gradNorm = up(direction.gradNorm);
    out.y1Density = up(direction.y1Density);
    out.y1Gradient = up(direction.y1Gradient);
    out.y2Density = up(direction.y2Density);
    out.y2Gradient = up(direction.y2Gradient);
    out.radius = up(direction.radius);
    return out;
}

[[nodiscard]] bool HasC2Data(const RemainderDirection& direction) noexcept {
    return direction.y1Density != 0.0 || direction.y1Gradient != 0.0 ||
           direction.y2Density != 0.0 || direction.y2Gradient != 0.0 || direction.radius != 0.0;
}

enum class ProgramKind { kPbe, kPbeX, kPbeC, kSlater, kVwn5, kVwn3, kPw92, kSvwn, kSpw92 };

template <ProgramKind K> struct Program {
    template <class Num> [[nodiscard]] static Num Evaluate(const Num& rho, const Num& sigma) {
        (void)sigma;
        if constexpr (K == ProgramKind::kPbe)
        {
            return generated::PbeEnergy(rho, sigma);
        } else if constexpr (K == ProgramKind::kPbeX)
        {
            return generated::PbeExchangeEnergy(rho, sigma);
        } else if constexpr (K == ProgramKind::kPbeC)
        {
            return generated::PbeCorrelationEnergy(rho, sigma);
        } else if constexpr (K == ProgramKind::kSlater)
        {
            return generated::SlaterExchangeEnergy(rho);
        } else if constexpr (K == ProgramKind::kVwn5)
        {
            return generated::Vwn5CorrelationEnergy(rho);
        } else if constexpr (K == ProgramKind::kVwn3)
        {
            return generated::Vwn3CorrelationEnergy(rho);
        } else if constexpr (K == ProgramKind::kPw92)
        {
            return generated::Pw92CorrelationEnergy(rho);
        } else if constexpr (K == ProgramKind::kSvwn)
        {
            return generated::SvwnEnergy(rho);
        } else
        {
            return generated::Spw92Energy(rho);
        }
    }
};

[[nodiscard]] double Binomial(int n, int k) noexcept {
    double value = 1.0;
    for (int i = 1; i <= k; ++i)
    {
        value *= static_cast<double>(n - k + i) / static_cast<double>(i);
    }
    return value;
}

/// Taylor coefficient h_k along the path for a tensor of c_ij = f_ij/(i!j!).
template <int N>
[[nodiscard]] Interval PathCoefficient(const Taylor2<Interval, N>& coefficients,
                                       int k,
                                       const Interval& dr,
                                       const Interval& q,
                                       const Interval& y) noexcept {
    Interval sum(0.0);
    for (int i = 0; i <= k; ++i)
    {
        for (int j = 0; i + j <= k; ++j)
        {
            const int m = k - i - j;
            if (m > j)
            {
                continue;
            }
            Interval term = coefficients.c[Taylor2<Interval, N>::Index(i, j)];
            term = term * Interval(Binomial(j, m));
            if (i > 0)
            {
                term = term * PowInt(dr, i);
            }
            if (j - m > 0)
            {
                term = term * PowInt(q, j - m);
            }
            if (m > 0)
            {
                term = term * PowInt(y, m);
            }
            sum = sum + term;
        }
    }
    return sum;
}

struct PointDerivatives {
    Interval e0;
    Interval er;
    Interval es;
    Interval err;
    Interval ers;
    Interval ess;
};

template <int N>
[[nodiscard]] PointDerivatives ExtractPoint(const Taylor2<Interval, N>& point) noexcept {
    PointDerivatives out;
    out.e0 = point.c[0];
    out.er = point.c[Taylor2<Interval, N>::Index(1, 0)];
    out.es = point.c[Taylor2<Interval, N>::Index(0, 1)];
    out.err = 2.0 * point.c[Taylor2<Interval, N>::Index(2, 0)];
    out.ers = point.c[Taylor2<Interval, N>::Index(1, 1)];
    out.ess = 2.0 * point.c[Taylor2<Interval, N>::Index(0, 2)];
    return out;
}

[[nodiscard]] Interval AbsUpperInterval(const Interval& value) noexcept {
    if (!value.IsFinite())
    {
        return Interval(0.0, std::numeric_limits<double>::quiet_NaN());
    }
    const double magnitude = std::max(std::abs(value.lo), std::abs(value.hi));
    return Interval(0.0, numeric::detail::RoundUp(magnitude, 1));
}

// The closed-shell second-order diagonal-block term C2.  The block norms use absolute values, so
// the returned coefficient is non-negative and bounds the mismatch from both signs.
template <ProgramKind K>
[[nodiscard]] bool ComputeC2(double rho,
                             double sigma,
                             const RemainderDirection& direction,
                             double& c2) noexcept {
    c2 = 0.0;
    if (!HasC2Data(direction))
    {
        return true;
    }
    using T = Taylor2<Interval, 2>;
    const T rhoPoint = T::Variable(Interval::Point(rho), 0);
    const T sigmaPoint = T::Variable(Interval::Point(sigma), 1);
    const T pointTensor = Program<K>::Evaluate(rhoPoint, sigmaPoint);
    const PointDerivatives point = ExtractPoint(pointTensor);
    if (!point.es.IsFinite() || !point.err.IsFinite() || !point.ers.IsFinite() ||
        !point.ess.IsFinite())
    {
        return false;
    }
    // |grad rho| is bounded by the outward-rounded direction value and by
    // the square root enclosure of sigma; their hull encloses the point value.
    const Interval sigmaRoot = numeric::sqrt(Interval::Point(sigma));
    const Interval gradPoint(direction.gradNorm);
    if (!sigmaRoot.IsFinite() || !gradPoint.IsFinite())
    {
        return false;
    }
    const Interval grad(std::min(sigmaRoot.lo, gradPoint.lo), std::max(sigmaRoot.hi, gradPoint.hi));
    if (!(grad.hi >= 0.0))
    {
        return false;
    }

    const Interval n11 = AbsUpperInterval(Interval(0.5) * point.err);
    const Interval n12 = AbsUpperInterval(point.ers) * grad;
    const Interval fsPlus = point.es + Interval(2.0) * point.ess * (grad * grad);
    const Interval absFs = AbsUpperInterval(point.es);
    const Interval absFsPlus = AbsUpperInterval(fsPlus);
    if (!n11.IsFinite() || !n12.IsFinite() || !absFs.IsFinite() || !absFsPlus.IsFinite())
    {
        return false;
    }
    const Interval n22(0.0, std::max(absFs.hi, absFsPlus.hi));

    const Interval y1r(0.0, direction.y1Density);
    const Interval y1h(0.0, direction.y1Gradient);
    const Interval y2r(0.0, direction.y2Density);
    const Interval y2h(0.0, direction.y2Gradient);
    const Interval radius(0.0, direction.radius);
    const Interval radiusSquared = radius * radius;
    const Interval er0 = y2r + radiusSquared * y1r;
    const Interval eh0 = y2h + radiusSquared * y1h;
    if (!er0.IsFinite() || !eh0.IsFinite())
    {
        return false;
    }
    const Interval er(0.0, er0.hi);
    const Interval eh(0.0, eh0.hi);

    const Interval c2Interval = n11 * (Interval(2.0) * y1r * er + er * er) +
                                Interval(2.0) * n12 * (y1r * eh + er * y1h + er * eh) +
                                n22 * (Interval(2.0) * y1h * eh + eh * eh);
    if (!c2Interval.IsFinite())
    {
        return false;
    }
    c2 = std::max(0.0, c2Interval.hi);
    return true;
}

// The box of path densities rho + t dr, |dr| <= a, 0 <= t <= tHigh, rounded
// outward and cut at zero.
[[nodiscard]] Interval DensityBox(double rho, double a, double tHigh) noexcept {
    const Interval reach = Interval(tHigh) * Interval(a);
    const Interval box(numeric::detail::RoundDown(rho - reach.hi),
                       numeric::detail::RoundUp(rho + reach.hi));
    return Interval(std::max(box.lo, 0.0), box.hi);
}

// The box of sigma = |grad rho + t dg|^2, |dg| <= b, 0 <= t <= tHigh, rounded
// outward.  gradNorm is the outward-rounded norm, so the lower end starts two
// ulps below it to stay below the exact norm.
[[nodiscard]] Interval SigmaBox(double gradNorm, double b, double tHigh) noexcept {
    const Interval reach = Interval(tHigh) * Interval(b);
    const double low = std::max(numeric::detail::RoundDown(gradNorm, 2), 0.0);
    const Interval norm(std::max(numeric::detail::RoundDown(low - reach.hi), 0.0),
                        numeric::detail::RoundUp(gradNorm + reach.hi));
    return numeric::Square(norm);
}

// The symmetric range |grad rho . dg| <= gradNorm b.
[[nodiscard]] Interval GradientProjection(double gradNorm, double b) noexcept {
    const double reach = (Interval(gradNorm) * Interval(b)).hi;
    return Interval(-reach, reach);
}

// The range of |dg|^2.
[[nodiscard]] Interval GradientChangeSquared(double b) noexcept {
    return Interval(0.0, numeric::Square(Interval(b)).hi);
}

// The range of sigma'(t) = 2 grad rho . dg + 2 t |dg|^2 for 0 <= t <= 1.
[[nodiscard]] Interval SigmaSlope(double gradNorm, double b) noexcept {
    return 2.0 * GradientProjection(gradNorm, b) + 2.0 * GradientChangeSquared(b);
}

// The integral of 1 - t over [previous, next].
[[nodiscard]] Interval SecondOrderWeight(double previous, double next) noexcept {
    const Interval length = Interval(next) - Interval(previous);
    return length - 0.5 * (numeric::Square(Interval(next)) - numeric::Square(Interval(previous)));
}

struct BoxDerivatives {
    Interval e;
    Interval es;
    Interval err;
    Interval ers;
    Interval ess;
};

template <ProgramKind K>
[[nodiscard]] Taylor2<Interval, 2> BoxTensor(
    double rho, double a, double b, double gradNorm, double tHigh) noexcept {
    const Interval rhoBox = DensityBox(rho, a, tHigh);
    const Interval sigmaBox = SigmaBox(gradNorm, b, tHigh);
    const Taylor2<Interval, 2> rhoVar = Taylor2<Interval, 2>::Variable(rhoBox, 0);
    const Taylor2<Interval, 2> sigmaVar = Taylor2<Interval, 2>::Variable(sigmaBox, 1);
    return Program<K>::Evaluate(rhoVar, sigmaVar);
}

template <ProgramKind K>
[[nodiscard]] BoxDerivatives ExtractBox(const Taylor2<Interval, 2>& box) noexcept {
    BoxDerivatives out;
    out.e = box.c[0];
    out.es = box.c[Taylor2<Interval, 2>::Index(0, 1)];
    out.err = 2.0 * box.c[Taylor2<Interval, 2>::Index(2, 0)];
    out.ers = box.c[Taylor2<Interval, 2>::Index(1, 1)];
    out.ess = 2.0 * box.c[Taylor2<Interval, 2>::Index(0, 2)];
    return out;
}

[[nodiscard]] Interval SecondOrderDifference(const BoxDerivatives& box,
                                             const PointDerivatives& point,
                                             double a,
                                             double b,
                                             double gradNorm,
                                             double tLow,
                                             double tHigh) noexcept {
    const Interval dr(-a, a);
    const Interval x = GradientProjection(gradNorm, b);
    const Interval y = GradientChangeSquared(b);
    const Interval t(tLow, tHigh);
    const Interval qs = 2.0 * x + 2.0 * (t * y);
    const Interval dS = box.es - point.es;
    const Interval dRR = box.err - point.err;
    const Interval dRS = box.ers - point.ers;
    const Interval dSS = box.ess - point.ess;
    const Interval term =
        dRR * (dr * dr) + 2.0 * (dRS * (dr * qs)) + dSS * (qs * qs) + 2.0 * (dS * y);
    const Interval curvature =
        2.0 * (point.ers * (dr * (2.0 * (t * y)))) + point.ess * (qs * qs - (2.0 * x) * (2.0 * x));
    return term + curvature;
}

[[nodiscard]] Interval ZerothOrderDifference(const Interval& fBox,
                                             const PointDerivatives& point,
                                             double a,
                                             double b,
                                             double gradNorm) noexcept {
    const Interval dr(-a, a);
    const Interval x = GradientProjection(gradNorm, b);
    const Interval y = GradientChangeSquared(b);
    const Interval h1 = point.er * dr + point.es * (2.0 * x);
    const Interval h2 = point.err * (dr * dr) + 2.0 * (point.ers * (dr * (2.0 * x))) +
                        point.ess * ((2.0 * x) * (2.0 * x)) + 2.0 * (point.es * y);
    return (fBox - point.e0) - h1 - 0.5 * h2;
}

// Upper ends of -R3 and R3; infinity where nothing is known.
struct FallbackSides {
    double below = std::numeric_limits<double>::infinity();
    double above = std::numeric_limits<double>::infinity();
};

[[nodiscard]] FallbackSides SidesOf(const Interval& enclosure) noexcept {
    if (!enclosure.IsFinite())
    {
        return {};
    }
    return {std::max(-enclosure.lo, 0.0), std::max(enclosure.hi, 0.0)};
}

// The remainder from the second derivatives over path pieces.  The bound is
// proportional to the squared radius, so it also covers every smaller radius.
template <ProgramKind K>
[[nodiscard]] FallbackSides PathPieceSides(const PointDerivatives& point,
                                           double rho,
                                           double a,
                                           double b,
                                           double gradNorm,
                                           int pathPieces) noexcept {
    Interval total(0.0);
    double previous = 0.0;
    for (int p = 1; p <= pathPieces; ++p)
    {
        const double next = (p == pathPieces) ? 1.0 : 1.0 - std::ldexp(1.0, -p);
        const Taylor2<Interval, 2> box = BoxTensor<K>(rho, a, b, gradNorm, next);
        const Interval difference =
            SecondOrderDifference(ExtractBox<K>(box), point, a, b, gradNorm, previous, next);
        total = total + SecondOrderWeight(previous, next) * difference;
        if (!total.IsFinite())
        {
            return {};
        }
        previous = next;
    }
    return SidesOf(total);
}

// The remainder from the range of the energy density alone.
template <ProgramKind K>
[[nodiscard]] FallbackSides ValueSides(
    const PointDerivatives& point, double rho, double a, double b, double gradNorm) noexcept {
    const Interval box = Program<K>::Evaluate(DensityBox(rho, a, 1.0), SigmaBox(gradNorm, b, 1.0));
    return SidesOf(ZerothOrderDifference(box, point, a, b, gradNorm));
}

// The value-only bound does not shrink with the radius.  Rung k therefore
// covers the radii in (2^-(k+1), 2^-k] times s_box, where the squared-radius
// scaling costs a factor of at most 4^(k+1); the last rung covers all smaller
// radii with the path pieces alone.
template <ProgramKind K>
[[nodiscard]] FallbackSides FallbackBound(const PointDerivatives& point,
                                          double rho,
                                          double a,
                                          double b,
                                          double gradNorm,
                                          int pathPieces,
                                          int ladderRungs) noexcept {
    FallbackSides worst{0.0, 0.0};
    for (int k = 0; k < ladderRungs; ++k)
    {
        const double factor = std::ldexp(1.0, -k);
        const double scale = std::ldexp(1.0, 2 * k);
        const FallbackSides path =
            PathPieceSides<K>(point, rho, a * factor, b * factor, gradNorm, pathPieces);
        FallbackSides rung{path.below * scale, path.above * scale};
        if (k + 1 < ladderRungs)
        {
            const FallbackSides value = ValueSides<K>(point, rho, a * factor, b * factor, gradNorm);
            rung.below = std::min(rung.below, value.below * (4.0 * scale));
            rung.above = std::min(rung.above, value.above * (4.0 * scale));
        }
        worst.below = std::max(worst.below, rung.below);
        worst.above = std::max(worst.above, rung.above);
        if (!std::isfinite(worst.below) || !std::isfinite(worst.above))
        {
            return {};
        }
    }
    return worst;
}

template <ProgramKind K, int N>
[[nodiscard]] Interval PathSegmentCoefficient(double rho,
                                              double sigma,
                                              double a,
                                              double b,
                                              double gradNorm,
                                              double tLow,
                                              double tHigh) noexcept {
    using Jet = Taylor1<Interval, N>;
    const Jet d(Interval(-a, a));
    const Jet x(GradientProjection(gradNorm, b));
    const Jet y(GradientChangeSquared(b));
    const Jet t = Jet::Variable(Interval(tLow, tHigh));
    const Jet rhoPath = Jet(Interval::Point(rho)) + t * d;
    const Jet sigmaPath = Jet(Interval::Point(sigma)) + 2.0 * (t * x) + (t * t) * y;
    const Jet h = Program<K>::Evaluate(rhoPath, sigmaPath);
    return h.c[static_cast<std::size_t>(N)];
}

template <int N> [[nodiscard]] Interval PathWeight(double tLow, double tHigh) noexcept {
    return numeric::TaylorLagrangeWeight<N>(tLow, tHigh);
}

struct PathPiece {
    double tLow = 0.0;
    double tHigh = 0.0;
    Interval coefficient;
    Interval weight;
};

template <ProgramKind K, int N>
[[nodiscard]] bool ComputePathLower(const std::array<PathPiece, 32>& pieces,
                                    int count,
                                    const Interval& pointLower,
                                    Interval& total) noexcept {
    total = pointLower;
    for (int i = 0; i < count; ++i)
    {
        total = total + pieces[static_cast<std::size_t>(i)].weight *
                            pieces[static_cast<std::size_t>(i)].coefficient;
        if (!total.IsFinite())
        {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool IntersectEnclosures(const Interval& pathCoefficient,
                                       const Interval& boxCoefficient,
                                       Interval& out) noexcept {
    // A non-finite path coefficient is a failure of the path jet: the caller
    // must take Case B (fallback or kRemainderReasonNonFinite), never silently
    // substitute a finite legacy box coefficient.  A non-finite box coefficient
    // only disables the optional intersection and keeps the finite path jet.
    if (!pathCoefficient.IsFinite())
    {
        return false;
    }
    if (!boxCoefficient.IsFinite())
    {
        out = pathCoefficient;
        return true;
    }
    out = Interval(std::max(pathCoefficient.lo, boxCoefficient.lo),
                   std::min(pathCoefficient.hi, boxCoefficient.hi));
    return out.IsFinite() && out.lo <= out.hi;
}

template <ProgramKind K, int N>
[[nodiscard]] bool EvaluatePathPieces(double rho,
                                      double sigma,
                                      double a,
                                      double b,
                                      double gradNorm,
                                      int initialSegments,
                                      int maxSegments,
                                      const Interval& pointLower,
                                      const Interval& boxTop,
                                      double& lowerOut,
                                      double& upperOut,
                                      int& segmentsUsed) noexcept {
    if (!pointLower.IsFinite())
    {
        return false;
    }
    std::array<PathPiece, 32> pieces{};
    const int start = initialSegments;
    for (int i = 0; i < start; ++i)
    {
        const double tLow = (i == 0) ? 0.0 : static_cast<double>(i) / static_cast<double>(start);
        const double tHigh =
            (i + 1 == start) ? 1.0 : static_cast<double>(i + 1) / static_cast<double>(start);
        const Interval pathCoefficient =
            PathSegmentCoefficient<K, N>(rho, sigma, a, b, gradNorm, tLow, tHigh);
        Interval coefficient;
        if (!IntersectEnclosures(pathCoefficient, boxTop, coefficient) || !coefficient.IsFinite())
        {
            return false;
        }
        const Interval weight = PathWeight<N>(tLow, tHigh);
        if (!weight.IsFinite())
        {
            return false;
        }
        pieces[static_cast<std::size_t>(i)] = PathPiece{tLow, tHigh, coefficient, weight};
    }
    Interval total;
    if (!ComputePathLower<K, N>(pieces, start, pointLower, total))
    {
        return false;
    }
    double bestLower = total.lo;
    double bestUpper = total.hi;
    int count = start;
    while (count < maxSegments)
    {
        int best = -1;
        double bestScore = 0.0;
        for (int i = 0; i < count; ++i)
        {
            const PathPiece& piece = pieces[static_cast<std::size_t>(i)];
            const double width = piece.coefficient.hi - piece.coefficient.lo;
            const double score = std::max(0.0, piece.weight.hi) * width;
            if (score > bestScore)
            {
                bestScore = score;
                best = i;
            }
        }
        if (best < 0 || !(bestScore > 0.0))
        {
            break;
        }
        const PathPiece parent = pieces[static_cast<std::size_t>(best)];
        const double mid = 0.5 * (parent.tLow + parent.tHigh);
        if (!(parent.tLow < mid && mid < parent.tHigh))
        {
            break;
        }
        const Interval leftPath =
            PathSegmentCoefficient<K, N>(rho, sigma, a, b, gradNorm, parent.tLow, mid);
        const Interval rightPath =
            PathSegmentCoefficient<K, N>(rho, sigma, a, b, gradNorm, mid, parent.tHigh);
        Interval leftCoefficient;
        Interval rightCoefficient;
        if (!IntersectEnclosures(leftPath, boxTop, leftCoefficient) ||
            !IntersectEnclosures(rightPath, boxTop, rightCoefficient) ||
            !leftCoefficient.IsFinite() || !rightCoefficient.IsFinite())
        {
            break;
        }
        const Interval leftWeight = PathWeight<N>(parent.tLow, mid);
        const Interval rightWeight = PathWeight<N>(mid, parent.tHigh);
        if (!leftWeight.IsFinite() || !rightWeight.IsFinite())
        {
            break;
        }
        std::array<PathPiece, 32> next = pieces;
        next[static_cast<std::size_t>(best)] =
            PathPiece{parent.tLow, mid, leftCoefficient, leftWeight};
        next[static_cast<std::size_t>(count)] =
            PathPiece{mid, parent.tHigh, rightCoefficient, rightWeight};
        Interval nextTotal;
        if (!ComputePathLower<K, N>(next, count + 1, pointLower, nextTotal))
        {
            break;
        }
        pieces = next;
        ++count;
        // The maximum of valid lower bounds and the minimum of valid upper
        // bounds are both valid; every total encloses the same remainder.
        bestLower = std::max(bestLower, nextTotal.lo);
        bestUpper = std::min(bestUpper, nextTotal.hi);
    }
    lowerOut = std::min(bestLower, 0.0);
    upperOut = bestUpper;
    segmentsUsed = count;
    return true;
}

template <ProgramKind K, int N>
[[nodiscard]] RemainderBound PathJetBoundAtOrder(double rho,
                                                 double sigma,
                                                 const RemainderDirection& direction,
                                                 const RemainderBoundOptions& options) noexcept {
    const double a = direction.a;
    const double b = direction.b;
    const double gradNorm = direction.gradNorm;

    // Case C: the admissible density path reaches or crosses rho = 0.  The
    // symmetric direction contract cannot express a one-sided boundary proof.
    if (a >= rho)
    {
        return MakeBound(0.0, kRemainderRouteRefused, kRemainderReasonDensityBoundary, 0);
    }

    using T = Taylor2<Interval, N>;
    const T rhoPoint = T::Variable(Interval::Point(rho), 0);
    const T sigmaPoint = T::Variable(Interval::Point(sigma), 1);
    const T pointTensor = Program<K>::Evaluate(rhoPoint, sigmaPoint);
    const PointDerivatives point = ExtractPoint(pointTensor);
    const Interval dr(-a, a);
    const Interval x = GradientProjection(gradNorm, b);
    const Interval q = 2.0 * x;
    const Interval y = GradientChangeSquared(b);
    Interval pointLower(0.0);
    bool pointFinite = true;
    for (int k = 3; k < N; ++k)
    {
        pointLower = pointLower + PathCoefficient<N>(pointTensor, k, dr, q, y);
        if (!pointLower.IsFinite())
        {
            pointFinite = false;
            break;
        }
    }
    if (pointFinite)
    {
        // The legacy full-box top coefficient uses the geometric-coupling
        // admissible domain documented on RemainderDirection: for a gradient
        // change vector delta g with |delta g| <= b, the path gradient norm
        // ranges over [max(gradNorm - b, 0), gradNorm + b] and sigma'(t) over
        // qPrime.  The path pieces enclose the larger independent box; their
        // intersection with this geometric box still encloses every admissible
        // geometric path.
        const T boxRho = T::Variable(DensityBox(rho, a, 1.0), 0);
        const T boxSigma = T::Variable(SigmaBox(gradNorm, b, 1.0), 1);
        const T boxTensor = Program<K>::Evaluate(boxRho, boxSigma);
        const Interval qPrime = SigmaSlope(gradNorm, b);
        const Interval boxTop = PathCoefficient<N>(boxTensor, N, dr, qPrime, y);
        double pathLower = 0.0;
        double pathUpper = 0.0;
        int segments = 0;
        if (EvaluatePathPieces<K, N>(rho,
                                     sigma,
                                     a,
                                     b,
                                     gradNorm,
                                     options.pathSegments,
                                     options.maxPathSegments,
                                     pointLower,
                                     boxTop,
                                     pathLower,
                                     pathUpper,
                                     segments))
        {
            // The full-box top coefficient is an independently valid enclosure;
            // keep the larger of the two certified lower bounds and the smaller
            // of the two certified upper bounds so the path jet is never looser
            // than the legacy centred box.
            const Interval legacyInterval = pointLower + boxTop;
            if (legacyInterval.IsFinite())
            {
                pathLower = std::max(pathLower, std::min(legacyInterval.lo, 0.0));
                pathUpper = std::min(pathUpper, legacyInterval.hi);
            }
            // A remainder bound above the energy density itself means that the
            // jet is finite but useless; the fallback is then usually tighter.
            if (std::max(-pathLower, pathUpper) > point.e0.Magnitude())
            {
                const FallbackSides fallback = FallbackBound<K>(point,
                                                                rho,
                                                                a,
                                                                b,
                                                                gradNorm,
                                                                options.fallbackPathPieces,
                                                                options.fallbackLadderRungs);
                if (fallback.below < -pathLower || fallback.above < pathUpper)
                {
                    return MakeBound(std::max(pathLower, -fallback.below),
                                     kRemainderRouteFallback,
                                     kRemainderReasonNone,
                                     segments,
                                     std::min(pathUpper, fallback.above));
                }
            }
            return MakeBound(
                pathLower, kRemainderRoutePathJet, kRemainderReasonNone, segments, pathUpper);
        }
    }

    // Case B: the derivative jet is non-finite; the value-only fallback uses
    // the energy range directly and the point second derivatives.
    const FallbackSides fallback = FallbackBound<K>(
        point, rho, a, b, gradNorm, options.fallbackPathPieces, options.fallbackLadderRungs);
    if (std::isfinite(fallback.below))
    {
        return MakeBound(
            -fallback.below, kRemainderRouteFallback, kRemainderReasonNone, 0, fallback.above);
    }
    return MakeBound(0.0, kRemainderRouteRefused, kRemainderReasonNonFinite, 0);
}

template <ProgramKind K, int N>
[[nodiscard]] RemainderBound BoundAtOrder(double rho,
                                          double sigma,
                                          const RemainderDirection& direction,
                                          const RemainderBoundOptions& options) noexcept {
    const double a = direction.a;
    const double b = direction.b;
    const double gradNorm = direction.gradNorm;
    const double floor = options.densityFloor;

    using T = Taylor2<Interval, N>;
    const T rhoPoint = T::Variable(Interval::Point(rho), 0);
    const T sigmaPoint = T::Variable(Interval::Point(sigma), 1);
    const T pointTensor = Program<K>::Evaluate(rhoPoint, sigmaPoint);
    const PointDerivatives point = ExtractPoint(pointTensor);

    const Interval dr(-a, a);
    const Interval x = GradientProjection(gradNorm, b);
    const Interval q = 2.0 * x;
    const Interval y = GradientChangeSquared(b);
    const Interval qPrime = SigmaSlope(gradNorm, b);

    // A box whose lower edge reaches the density floor (or zero) takes the
    // fallback, whose boxes run down to max(rho - t a, 0) rather than stopping
    // at the floor; the centred box is never clamped above the path.
    const bool floorReached = (rho - a) <= floor;
    if (!floorReached)
    {
        const T rhoBox = T::Variable(DensityBox(rho, a, 1.0), 0);
        const T sigmaBox = T::Variable(SigmaBox(gradNorm, b, 1.0), 1);
        const T boxTensor = Program<K>::Evaluate(rhoBox, sigmaBox);

        bool centredFinite = true;
        Interval lowered(0.0);
        for (int k = 3; k < N; ++k)
        {
            const Interval hk = PathCoefficient<N>(pointTensor, k, dr, q, y);
            lowered = lowered + hk;
            if (!lowered.IsFinite())
            {
                centredFinite = false;
                break;
            }
        }
        if (centredFinite)
        {
            const Interval hTop = PathCoefficient<N>(boxTensor, N, dr, qPrime, y);
            lowered = lowered + hTop;
            centredFinite = lowered.IsFinite();
        }

        if (centredFinite)
        {
            return MakeBound(std::min(lowered.lo, 0.0),
                             kRemainderRouteCentred,
                             kRemainderReasonNone,
                             0,
                             lowered.hi);
        }
    }

    const FallbackSides fallback = FallbackBound<K>(
        point, rho, a, b, gradNorm, options.fallbackPathPieces, options.fallbackLadderRungs);
    if (std::isfinite(fallback.below))
    {
        return MakeBound(
            -fallback.below, kRemainderRouteFallback, kRemainderReasonNone, 0, fallback.above);
    }

    return MakeBound(0.0, kRemainderRouteRefused, kRemainderReasonNonFinite, 0);
}

[[nodiscard]] bool ProgramFor(std::string_view functional, ProgramKind& kind) noexcept {
    if (functional == "pbe")
    {
        kind = ProgramKind::kPbe;
        return true;
    }
    if (functional == "pbe_x")
    {
        kind = ProgramKind::kPbeX;
        return true;
    }
    if (functional == "pbe_c")
    {
        kind = ProgramKind::kPbeC;
        return true;
    }
    if (functional == "slater")
    {
        kind = ProgramKind::kSlater;
        return true;
    }
    if (functional == "vwn5")
    {
        kind = ProgramKind::kVwn5;
        return true;
    }
    if (functional == "vwn3")
    {
        kind = ProgramKind::kVwn3;
        return true;
    }
    if (functional == "pw92")
    {
        kind = ProgramKind::kPw92;
        return true;
    }
    if (functional == "svwn")
    {
        kind = ProgramKind::kSvwn;
        return true;
    }
    if (functional == "spw92")
    {
        kind = ProgramKind::kSpw92;
        return true;
    }
    return false;
}

[[nodiscard]] bool KnownFunctional(std::string_view functional) noexcept {
    for (const std::string_view name : FunctionalNames())
    {
        if (name == functional)
        {
            return true;
        }
    }
    return false;
}

[[nodiscard]] Result<void> ValidateOptions(const RemainderBoundOptions& options) noexcept {
    if (options.topOrder < 3 || options.topOrder > 6 || !(options.densityFloor >= 0.0) ||
        !std::isfinite(options.densityFloor) || options.fallbackPathPieces < 1 ||
        options.fallbackLadderRungs < 1 || options.fallbackPathPieces > 32 ||
        options.fallbackLadderRungs > 32 ||
        (options.method != kRemainderMethodCentred && options.method != kRemainderMethodPathJet) ||
        options.pathSegments < 1 || options.maxPathSegments < options.pathSegments ||
        options.maxPathSegments > 32)
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    return {};
}

[[nodiscard]] Result<RemainderBound> BoundDispatch(ProgramKind kind,
                                                   double rho,
                                                   double sigma,
                                                   const RemainderDirection& direction,
                                                   const RemainderBoundOptions& options) noexcept {
    if (!(rho >= 0.0) || !(sigma >= 0.0) || !std::isfinite(rho) || !std::isfinite(sigma) ||
        !(direction.a >= 0.0) || !(direction.b >= 0.0) || !(direction.gradNorm >= 0.0) ||
        !std::isfinite(direction.a) || !std::isfinite(direction.b) ||
        !std::isfinite(direction.gradNorm) || !(direction.y1Density >= 0.0) ||
        !(direction.y1Gradient >= 0.0) || !(direction.y2Density >= 0.0) ||
        !(direction.y2Gradient >= 0.0) || !(direction.radius >= 0.0) ||
        !std::isfinite(direction.y1Density) || !std::isfinite(direction.y1Gradient) ||
        !std::isfinite(direction.y2Density) || !std::isfinite(direction.y2Gradient) ||
        !std::isfinite(direction.radius))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    const double sigmaNorm = std::sqrt(sigma);
    const double normTolerance =
        64.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, sigmaNorm);
    if (std::abs(direction.gradNorm - sigmaNorm) > normTolerance)
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    if (rho == 0.0)
    {
        if (HasC2Data(direction))
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }
        // At zero density only the trivial constant path leaves R3 == 0; any
        // non-zero direction can leave rho = 0 and is refused explicitly.
        if (direction.a == 0.0 && direction.b == 0.0)
        {
            const std::uint8_t route = options.method == kRemainderMethodPathJet
                                           ? kRemainderRoutePathJet
                                           : kRemainderRouteCentred;
            return MakeBound(0.0, route);
        }
        return MakeBound(0.0, kRemainderRouteRefused, kRemainderReasonDensityBoundary, 0);
    }
    // sigma is the scalar invariant used by the functional.  Canonicalise the
    // redundant norm to sqrt(sigma), then widen it with the other radii.
    RemainderDirection consistent = direction;
    consistent.gradNorm = sigmaNorm;
    const RemainderDirection rounded = RoundDirectionOutward(consistent);
    const auto run = [&]<ProgramKind K>() -> Result<RemainderBound> {
        const bool pathJet = options.method == kRemainderMethodPathJet;
        Result<RemainderBound> result = std::unexpected(ErrorCode::kInvalidArgument);
        switch (options.topOrder)
        {
        case 3:
            result = pathJet ? PathJetBoundAtOrder<K, 3>(rho, sigma, rounded, options)
                             : BoundAtOrder<K, 3>(rho, sigma, rounded, options);
            break;
        case 4:
            result = pathJet ? PathJetBoundAtOrder<K, 4>(rho, sigma, rounded, options)
                             : BoundAtOrder<K, 4>(rho, sigma, rounded, options);
            break;
        case 5:
            result = pathJet ? PathJetBoundAtOrder<K, 5>(rho, sigma, rounded, options)
                             : BoundAtOrder<K, 5>(rho, sigma, rounded, options);
            break;
        default:
            result = pathJet ? PathJetBoundAtOrder<K, 6>(rho, sigma, rounded, options)
                             : BoundAtOrder<K, 6>(rho, sigma, rounded, options);
            break;
        }
        if (!result)
        {
            return result;
        }
        if (result->route != kRemainderRouteRefused)
        {
            double c2 = 0.0;
            if (!ComputeC2<K>(rho, sigma, rounded, c2))
            {
                return MakeBound(0.0, kRemainderRouteRefused, kRemainderReasonNonFinite, 0);
            }
            result->c2 = c2;
        }
        return result;
    };
    switch (kind)
    {
    case ProgramKind::kPbe:
        return run.template operator()<ProgramKind::kPbe>();
    case ProgramKind::kPbeX:
        return run.template operator()<ProgramKind::kPbeX>();
    case ProgramKind::kPbeC:
        return run.template operator()<ProgramKind::kPbeC>();
    case ProgramKind::kSlater:
        return run.template operator()<ProgramKind::kSlater>();
    case ProgramKind::kVwn5:
        return run.template operator()<ProgramKind::kVwn5>();
    case ProgramKind::kVwn3:
        return run.template operator()<ProgramKind::kVwn3>();
    case ProgramKind::kPw92:
        return run.template operator()<ProgramKind::kPw92>();
    case ProgramKind::kSvwn:
        return run.template operator()<ProgramKind::kSvwn>();
    default:
        return run.template operator()<ProgramKind::kSpw92>();
    }
}

template <ProgramKind K>
[[nodiscard]] Result<XcEvaluationBounds> EvaluationBoundsOnBox(const Interval& rho,
                                                              const Interval& sigma) noexcept {
    using T = Taylor2<Interval, 2>;
    const T rhoPoint = T::Variable(rho, 0);
    const T sigmaPoint = T::Variable(sigma, 1);
    const PointDerivatives point = ExtractPoint(Program<K>::Evaluate(rhoPoint, sigmaPoint));
    const XcEvaluationBounds out{
        point.e0, point.er, point.es, point.err, point.ers, point.ess};
    if (!out.energyDensity.IsFinite() || !out.vRho.IsFinite() ||
        !out.vSigma.IsFinite() || !out.fRhoRho.IsFinite() ||
        !out.fRhoSigma.IsFinite() || !out.fSigmaSigma.IsFinite())
    {
        numeric::detail::MarkNonFinite();
        return std::unexpected(ErrorCode::kNonFiniteResult);
    }
    return out;
}

[[nodiscard]] Result<XcEvaluationBounds> EvaluationBoundsDispatch(
    ProgramKind kind, const Interval& rho, const Interval& sigma) noexcept {
    switch (kind)
    {
    case ProgramKind::kPbe:
        return EvaluationBoundsOnBox<ProgramKind::kPbe>(rho, sigma);
    case ProgramKind::kPbeX:
        return EvaluationBoundsOnBox<ProgramKind::kPbeX>(rho, sigma);
    case ProgramKind::kPbeC:
        return EvaluationBoundsOnBox<ProgramKind::kPbeC>(rho, sigma);
    case ProgramKind::kSlater:
        return EvaluationBoundsOnBox<ProgramKind::kSlater>(rho, sigma);
    case ProgramKind::kVwn5:
        return EvaluationBoundsOnBox<ProgramKind::kVwn5>(rho, sigma);
    case ProgramKind::kVwn3:
        return EvaluationBoundsOnBox<ProgramKind::kVwn3>(rho, sigma);
    case ProgramKind::kPw92:
        return EvaluationBoundsOnBox<ProgramKind::kPw92>(rho, sigma);
    case ProgramKind::kSvwn:
        return EvaluationBoundsOnBox<ProgramKind::kSvwn>(rho, sigma);
    default:
        return EvaluationBoundsOnBox<ProgramKind::kSpw92>(rho, sigma);
    }
}

[[nodiscard]] bool BoxProgramFor(std::string_view functional, ProgramKind& kind) noexcept {
    if (functional == "pbe_x")
    {
        return false;
    }
    return ProgramFor(functional, kind);
}

[[nodiscard]] bool Binary64ArithmeticContractVerified() noexcept {
#if defined(__FAST_MATH__)
    return false;
#else
    if (!std::numeric_limits<double>::is_iec559 ||
        std::numeric_limits<double>::radix != 2 || std::numeric_limits<double>::digits != 53)
    {
        return false;
    }
    const double denorm = std::numeric_limits<double>::denorm_min();
    if (!(denorm > 0.0) || !(denorm < std::numeric_limits<double>::min()))
    {
        return false;
    }
    if (std::fegetround() != FE_TONEAREST)
    {
        return false;
    }
    volatile double d = denorm;
    volatile double one = 1.0;
    volatile double preserved = d * one;
    return preserved == d && std::fpclassify(preserved) == FP_SUBNORMAL;
#endif
}

[[nodiscard]] Result<XcEvaluationBounds> EvaluateBoundsBoxImpl(
    std::string_view functional, numeric::Interval rho, numeric::Interval sigma,
    const XcEvaluationBoundsOptions& options, bool boxContractOnly) noexcept {
    if (!rho.IsFinite() || !sigma.IsFinite() || !(rho.lo <= rho.hi) ||
        !(sigma.lo <= sigma.hi))
    {
        return std::unexpected(ErrorCode::kInvalidBox);
    }
    if (!(rho.lo > 0.0) || !(sigma.lo >= 0.0))
    {
        return std::unexpected(ErrorCode::kOutOfDomain);
    }

    ProgramKind kind = ProgramKind::kPbe;
    const bool selected =
        boxContractOnly ? BoxProgramFor(functional, kind) : ProgramFor(functional, kind);
    if (!selected)
    {
        if (!KnownFunctional(functional))
        {
            return std::unexpected(ErrorCode::kUnknownFunctional);
        }
        return std::unexpected(ErrorCode::kUnsupported);
    }

    numeric::detail::MathBackendState state;
    if (options.mathBackend == XcMathBackend::kRequireMpfrDirected)
    {
        state.backend = numeric::detail::MpfrDirectedBackend();
        if (!state.backend || !state.backend->correctlyRounded)
        {
            return std::unexpected(ErrorCode::kMathBackendUnverified);
        }
    } else if (options.mathBackend == XcMathBackend::kLibmPlatformContract)
    {
        state.backend = nullptr;
    } else
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    const bool strict = options.mathBackend == XcMathBackend::kRequireMpfrDirected;
    if (strict && !Binary64ArithmeticContractVerified())
    {
        return std::unexpected(ErrorCode::kMathBackendUnverified);
    }

    numeric::detail::ScopedMathBackend scope(state);
    Result<XcEvaluationBounds> result = EvaluationBoundsDispatch(kind, rho, sigma);
    if (state.outOfDomain)
    {
        return std::unexpected(ErrorCode::kOutOfDomain);
    }
    if (state.nonFinite)
    {
        return std::unexpected(ErrorCode::kNonFiniteResult);
    }
    if (!result)
    {
        return std::unexpected(ErrorCode::kNumericalFailure);
    }

    const auto finite = [](const numeric::Interval& value) {
        return value.IsFinite() && value.lo <= value.hi;
    };
    if (!finite(result->energyDensity) || !finite(result->vRho) ||
        !finite(result->vSigma) || !finite(result->fRhoRho) ||
        !finite(result->fRhoSigma) || !finite(result->fSigmaSigma))
    {
        return std::unexpected(ErrorCode::kNonFiniteResult);
    }

    XcEvaluationBoundsProvenance provenance;
    provenance.intervalProgramVersion = std::string(XcIntervalTierVersion());
    if (strict)
    {
        provenance.transcendentalBackend = state.backend->id;
        provenance.transcendentalLibraryVersion = state.backend->version;
        provenance.precisionBits = state.backend->precisionBits;
        provenance.correctlyRoundedTranscendentals = state.backend->correctlyRounded;
        provenance.ieeeArithmeticContractVerified = true;
        provenance.certificateCapable = true;
    } else
    {
        provenance.transcendentalBackend = "libm-8ulp-empirical";
        provenance.transcendentalLibraryVersion = "platform-libm-unpinned";
        provenance.precisionBits = 0;
        provenance.correctlyRoundedTranscendentals = false;
        provenance.ieeeArithmeticContractVerified = false;
        provenance.certificateCapable = false;
    }
    result->provenance = provenance;
    return result;
}

} // namespace

std::string_view XcIntervalTierVersion() noexcept {
    return "excgrid-interval-tier-3";
}

Result<RemainderBound> XcRemainderLowerBound(std::string_view functional,
                                             double rho,
                                             double sigma,
                                             const RemainderDirection& direction,
                                             const RemainderBoundOptions& options) noexcept {
    ProgramKind kind = ProgramKind::kPbe;
    if (!ProgramFor(functional, kind))
    {
        if (!KnownFunctional(functional))
        {
            return std::unexpected(ErrorCode::kUnknownFunctional);
        }
        return std::unexpected(ErrorCode::kUnsupported);
    }
    const Result<void> valid = ValidateOptions(options);
    if (!valid)
    {
        return std::unexpected(valid.error());
    }
    return BoundDispatch(kind, rho, sigma, direction, options);
}

Result<void> XcRemainderLowerBoundBatch(std::string_view functional,
                                        std::span<const double> rho,
                                        std::span<const double> sigma,
                                        std::span<const RemainderDirection> direction,
                                        const RemainderBoundOptions& options,
                                        std::span<RemainderBound> out) noexcept {
    ProgramKind kind = ProgramKind::kPbe;
    if (!ProgramFor(functional, kind))
    {
        if (!KnownFunctional(functional))
        {
            return std::unexpected(ErrorCode::kUnknownFunctional);
        }
        return std::unexpected(ErrorCode::kUnsupported);
    }
    const Result<void> valid = ValidateOptions(options);
    if (!valid)
    {
        return std::unexpected(valid.error());
    }
    if (rho.size() != sigma.size() || rho.size() != direction.size() || rho.size() != out.size())
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    for (std::size_t i = 0; i < rho.size(); ++i)
    {
        const Result<RemainderBound> bound =
            BoundDispatch(kind, rho[i], sigma[i], direction[i], options);
        if (!bound)
        {
            return std::unexpected(bound.error());
        }
        out[i] = *bound;
    }
    return {};
}

Result<XcEvaluationBoxBounds> XcEvaluationBoundsBox(
    std::string_view functional, numeric::Interval rho, numeric::Interval sigma,
    const XcEvaluationBoundsOptions& options) noexcept {
    return EvaluateBoundsBoxImpl(functional, rho, sigma, options, true);
}

Result<XcEvaluationBounds> XcPointEvaluationBounds(
    std::string_view functional, double rho, double sigma,
    const XcEvaluationBoundsOptions& options) noexcept {
    return EvaluateBoundsBoxImpl(functional, numeric::Interval::Point(rho),
                                 numeric::Interval::Point(sigma), options, false);
}

Result<XcEvaluationBounds> XcPointEvaluationBounds(std::string_view functional, double rho,
                                                    double sigma) noexcept {
    XcEvaluationBoundsOptions legacy;
    legacy.mathBackend = XcMathBackend::kLibmPlatformContract;
    return EvaluateBoundsBoxImpl(functional, numeric::Interval::Point(rho),
                                 numeric::Interval::Point(sigma), legacy, false);
}

} // namespace excgrid
