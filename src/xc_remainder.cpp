// The interval-tier remainder enclosure: path-conditioned Taylor1 jets over
// segmented Taylor-Lagrange weights (tier 2), with the legacy centred
// bivariate box selectable for comparison and a value-only / path-piece
// fallback for strictly positive boxes whose path jet is non-finite.

#include "excgrid/xc_remainder.hpp"

#include "excgrid/interval/taylor1.hpp"
#include "excgrid/interval/taylor2.hpp"
#ifdef EXCGRID_WITH_MPFR
#include "interval_mpfr.hpp"
#endif
#include "../generated/lda_energy.hpp"
#include "../generated/pbe_energy.hpp"
#include "excgrid/kernel.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string_view>

namespace excgrid {

namespace {

using numeric::Interval;
using numeric::PowInt;
using numeric::Taylor1;
using numeric::Taylor2;

[[nodiscard]] constexpr RemainderBound MakeBound(double lower, std::uint8_t route,
                                                 std::uint8_t reason = kRemainderReasonNone,
                                                 int segments = 0, double upper = 0.0,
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
           direction.y2Density != 0.0 || direction.y2Gradient != 0.0 ||
           direction.radius != 0.0;
}

enum class ProgramKind {
    kPbe,
    kPbeX,
    kPbeC,
    kSlater,
    kVwn5,
    kVwn3,
    kPw92,
    kSvwn,
    kSpw92
};

template <ProgramKind K>
struct Program {
    template <class Num>
    [[nodiscard]] static Num Evaluate(const Num& rho, const Num& sigma) {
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
[[nodiscard]] Interval PathCoefficient(const Taylor2<Interval, N>& coefficients, int k,
                                       const Interval& dr, const Interval& q,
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

// The closed-shell second-order diagonal-block term C2.  The block norms use absolute values, so the returned coefficient is
// non-negative and bounds the mismatch from both signs.
template <ProgramKind K>
[[nodiscard]] bool ComputeC2(double rho, double sigma,
                             const RemainderDirection& direction, double& c2) noexcept {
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
    const Interval grad(std::min(sigmaRoot.lo, gradPoint.lo),
                        std::max(sigmaRoot.hi, gradPoint.hi));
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

    const Interval c2Interval =
        n11 * (Interval(2.0) * y1r * er + er * er) +
        Interval(2.0) * n12 * (y1r * eh + er * y1h + er * eh) +
        n22 * (Interval(2.0) * y1h * eh + eh * eh);
    if (!c2Interval.IsFinite())
    {
        return false;
    }
    c2 = std::max(0.0, c2Interval.hi);
    return true;
}

struct BoxDerivatives {
    Interval e;
    Interval es;
    Interval err;
    Interval ers;
    Interval ess;
};

template <ProgramKind K>
[[nodiscard]] Taylor2<Interval, 2> BoxTensor(double rho, double a, double b, double gradNorm,
                                             double tHigh) noexcept {
    const double rhoLow = std::max(rho - tHigh * a, 0.0);
    const double rhoHigh = rho + tHigh * a;
    const double gradLow = std::max(gradNorm - tHigh * b, 0.0);
    const double gradHigh = gradNorm + tHigh * b;
    const Interval rhoBox(rhoLow, rhoHigh);
    const Interval sigmaBox(gradLow * gradLow, gradHigh * gradHigh);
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

[[nodiscard]] Interval SecondOrderLower(const BoxDerivatives& box, const PointDerivatives& point,
                                        double a, double b, double gradNorm, double tLow,
                                        double tHigh) noexcept {
    const Interval dr(-a, a);
    const Interval x(-gradNorm * b, gradNorm * b);
    const Interval y(0.0, b * b);
    const Interval t(tLow, tHigh);
    const Interval qs = 2.0 * x + 2.0 * (t * y);
    const Interval dS = box.es - point.es;
    const Interval dRR = box.err - point.err;
    const Interval dRS = box.ers - point.ers;
    const Interval dSS = box.ess - point.ess;
    const Interval term = dRR * (dr * dr) + 2.0 * (dRS * (dr * qs)) + dSS * (qs * qs) +
                          2.0 * (dS * y);
    const Interval curvature = 2.0 * (point.ers * (dr * (2.0 * (t * y)))) +
                               point.ess * (qs * qs - (2.0 * x) * (2.0 * x));
    return term + curvature;
}

[[nodiscard]] Interval ZerothOrderLower(const Interval& fBox, const PointDerivatives& point,
                                        double a, double b, double gradNorm) noexcept {
    const Interval dr(-a, a);
    const Interval x(-gradNorm * b, gradNorm * b);
    const Interval y(0.0, b * b);
    const Interval h1 = point.er * dr + point.es * (2.0 * x);
    const Interval h2 = point.err * (dr * dr) + 2.0 * (point.ers * (dr * (2.0 * x))) +
                        point.ess * ((2.0 * x) * (2.0 * x)) + 2.0 * (point.es * y);
    return (fBox - point.e0) - h1 - 0.5 * h2;
}

template <ProgramKind K>
struct FallbackRung {
    double path = 0.0; // B2: summed path-piece bound (energy), inf if non-finite
    double zero = 0.0; // B0: zeroth-order bound (energy), inf if non-finite
};

template <ProgramKind K>
[[nodiscard]] FallbackRung<K> FallbackAtScale(const PointDerivatives& point, double rho,
                                              double a, double b, double gradNorm, double factor,
                                              int pathPieces) noexcept {
    const double ak = a * factor;
    const double bk = b * factor;
    const double inf = std::numeric_limits<double>::infinity();
    double total = 0.0;
    const int pieces = std::max(1, pathPieces);
    double previous = 0.0;
    for (int p = 1; p <= pieces; ++p)
    {
        const double next = (p == pieces) ? 1.0 : 1.0 - std::ldexp(1.0, -p);
        const Taylor2<Interval, 2> box = BoxTensor<K>(rho, ak, bk, gradNorm, next);
        const Interval difference = SecondOrderLower(ExtractBox<K>(box), point, ak, bk, gradNorm,
                                                     previous, next);
        double value = -difference.lo;
        if (!std::isfinite(value))
        {
            value = inf;
        } else
        {
            value = std::max(value, 0.0);
        }
        const double weight = (next - previous) - 0.5 * (next * next - previous * previous);
        total += weight * value;
        if (!std::isfinite(total))
        {
            total = inf;
        }
        previous = next;
    }
    const Interval rhoBox(std::max(rho - ak, 0.0), rho + ak);
    const double gradLow = std::max(gradNorm - bk, 0.0);
    const double gradHigh = gradNorm + bk;
    const Interval sigmaBox(gradLow * gradLow, gradHigh * gradHigh);
    const Interval fBox = Program<K>::Evaluate(rhoBox, sigmaBox);
    const Interval zeroDifference = ZerothOrderLower(fBox, point, ak, bk, gradNorm);
    double zero = -zeroDifference.lo;
    if (!std::isfinite(zero))
    {
        zero = inf;
    } else
    {
        zero = std::max(zero, 0.0);
    }
    return {total, zero};
}

template <ProgramKind K>
[[nodiscard]] bool FallbackLower(const PointDerivatives& point, double rho, double a, double b,
                                 double gradNorm, int pathPieces,
                                 int ladderRungs, double& lower) noexcept {
    const int rungs = std::max(1, ladderRungs);
    const double inf = std::numeric_limits<double>::infinity();
    double result = inf;
    for (int k = 0; k < rungs; ++k)
    {
        const double factor = std::ldexp(1.0, -k);
        const FallbackRung<K> rung = FallbackAtScale<K>(point, rho, a, b, gradNorm, factor, pathPieces);
        const double scale = std::ldexp(1.0, 2 * k); // (s_box / s_k)^2 = 4^k
        const double lowerPath = -rung.path * scale;
        const double lowerZero = -rung.zero * (4.0 * scale);
        double rungLower = std::max(lowerPath, lowerZero);
        if (k == rungs - 1)
        {
            rungLower = lowerPath; // the last rung's piece is k2 alone
        }
        result = std::min(result, rungLower);
    }
    if (!std::isfinite(result))
    {
        return false;
    }
    lower = std::min(result, 0.0);
    return true;
}

template <ProgramKind K>
[[nodiscard]] bool FallbackUpper(const PointDerivatives& point, double rho, double a, double b,
                                 double gradNorm, int pathPieces, double& upper) noexcept {
    const int pieces = std::max(1, pathPieces);
    bool pathValid = true;
    Interval pathTotal(0.0);
    double previous = 0.0;
    for (int p = 1; p <= pieces; ++p)
    {
        const double next = (p == pieces) ? 1.0 : 1.0 - std::ldexp(1.0, -p);
        const Taylor2<Interval, 2> box = BoxTensor<K>(rho, a, b, gradNorm, next);
        const Interval difference = SecondOrderLower(ExtractBox<K>(box), point, a, b, gradNorm,
                                                     previous, next);
        if (!difference.IsFinite())
        {
            pathValid = false;
            break;
        }
        const double weight = (next - previous) - 0.5 * (next * next - previous * previous);
        pathTotal = pathTotal + Interval(weight) * Interval(difference.hi);
        if (!pathTotal.IsFinite())
        {
            pathValid = false;
            break;
        }
        previous = next;
    }
    bool zeroValid = false;
    double zeroUpper = 0.0;
    const Interval rhoBox(std::max(rho - a, 0.0), rho + a);
    const double gradLow = std::max(gradNorm - b, 0.0);
    const double gradHigh = gradNorm + b;
    const Interval sigmaBox(gradLow * gradLow, gradHigh * gradHigh);
    const Interval fBox = Program<K>::Evaluate(rhoBox, sigmaBox);
    const Interval zeroDifference = ZerothOrderLower(fBox, point, a, b, gradNorm);
    if (fBox.IsFinite() && zeroDifference.IsFinite())
    {
        zeroUpper = zeroDifference.hi;
        zeroValid = true;
    }
    if (pathValid && zeroValid)
    {
        upper = std::min(pathTotal.hi, zeroUpper);
        return true;
    }
    if (pathValid)
    {
        upper = pathTotal.hi;
        return true;
    }
    if (zeroValid)
    {
        upper = zeroUpper;
        return true;
    }
    return false;
}

template <ProgramKind K, int N>
[[nodiscard]] Interval PathSegmentCoefficient(double rho, double sigma, double a, double b,
                                              double gradNorm, double tLow,
                                              double tHigh) noexcept {
    using Jet = Taylor1<Interval, N>;
    const Jet d(Interval(-a, a));
    const Jet x(Interval(-gradNorm * b, gradNorm * b));
    const Jet y(Interval(0.0, b * b));
    const Jet t = Jet::Variable(Interval(tLow, tHigh));
    const Jet rhoPath = Jet(Interval::Point(rho)) + t * d;
    const Jet sigmaPath = Jet(Interval::Point(sigma)) + 2.0 * (t * x) + (t * t) * y;
    const Jet h = Program<K>::Evaluate(rhoPath, sigmaPath);
    return h.c[static_cast<std::size_t>(N)];
}

template <int N>
[[nodiscard]] Interval PathWeight(double tLow, double tHigh) noexcept {
    return numeric::TaylorLagrangeWeight<N>(tLow, tHigh);
}

struct PathPiece {
    double tLow = 0.0;
    double tHigh = 0.0;
    Interval coefficient;
    Interval weight;
};

template <ProgramKind K, int N>
[[nodiscard]] bool ComputePathLower(const std::array<PathPiece, 32>& pieces, int count,
                                    const Interval& pointLower, Interval& total) noexcept {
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
                                       const Interval& boxCoefficient, Interval& out) noexcept {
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
[[nodiscard]] bool EvaluatePathPieces(double rho, double sigma, double a, double b, double gradNorm,
                                      int initialSegments, int maxSegments,
                                      const Interval& pointLower, const Interval& boxTop,
                                      double& lowerOut, double& upperOut,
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
        if (!IntersectEnclosures(pathCoefficient, boxTop, coefficient) ||
            !coefficient.IsFinite())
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
[[nodiscard]] RemainderBound PathJetBoundAtOrder(double rho, double sigma,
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
    const Interval x(-gradNorm * b, gradNorm * b);
    const Interval q = 2.0 * x;
    const Interval y(0.0, b * b);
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
        const double rhoLow = rho - a;
        const double rhoHigh = rho + a;
        // The legacy full-box top coefficient uses the geometric-coupling
        // admissible domain documented on RemainderDirection: for a gradient
        // change vector delta g with |delta g| <= b, the path gradient norm
        // ranges over [max(gradNorm - b, 0), gradNorm + b] and sigma'(t) over
        // qPrime.  The path pieces enclose the larger independent box; their
        // intersection with this geometric box still encloses every admissible
        // geometric path.
        const double gradLow = std::max(gradNorm - b, 0.0);
        const double gradHigh = gradNorm + b;
        const T boxRho = T::Variable(Interval(rhoLow, rhoHigh), 0);
        const T boxSigma = T::Variable(Interval(gradLow * gradLow, gradHigh * gradHigh), 1);
        const T boxTensor = Program<K>::Evaluate(boxRho, boxSigma);
        const Interval qPrime(-2.0 * gradNorm * b, 2.0 * gradNorm * b + 2.0 * b * b);
        const Interval boxTop = PathCoefficient<N>(boxTensor, N, dr, qPrime, y);
        double pathLower = 0.0;
        double pathUpper = 0.0;
        int segments = 0;
        if (EvaluatePathPieces<K, N>(rho, sigma, a, b, gradNorm, options.pathSegments,
                                     options.maxPathSegments, pointLower, boxTop, pathLower,
                                     pathUpper, segments))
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
            return MakeBound(pathLower, kRemainderRoutePathJet, kRemainderReasonNone, segments,
                             pathUpper);
        }
    }

    // Case B: the derivative jet is non-finite; the value-only fallback uses
    // the energy range directly and the point second derivatives.
    double fallbackLower = 0.0;
    if (FallbackLower<K>(point, rho, a, b, gradNorm, options.fallbackPathPieces,
                         options.fallbackLadderRungs, fallbackLower))
    {
        double fallbackUpper = 0.0;
        if (FallbackUpper<K>(point, rho, a, b, gradNorm, options.fallbackPathPieces,
                             fallbackUpper))
        {
            return MakeBound(fallbackLower, kRemainderRouteFallback, kRemainderReasonNone, 0,
                             fallbackUpper);
        }
    }
    return MakeBound(0.0, kRemainderRouteRefused, kRemainderReasonNonFinite, 0);
}

template <ProgramKind K, int N>
[[nodiscard]] RemainderBound BoundAtOrder(double rho, double sigma,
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
    const Interval x(-gradNorm * b, gradNorm * b);
    const Interval q = 2.0 * x;
    const Interval y(0.0, b * b);
    const Interval qPrime(-2.0 * gradNorm * b, 2.0 * gradNorm * b + 2.0 * b * b);

    // A box whose lower edge reaches the density floor (or zero) takes the
    // fallback, whose boxes run down to max(rho - t a, 0) rather than stopping
    // at the floor; the centred box is never clamped above the path.
    const bool floorReached = (rho - a) <= floor;
    if (!floorReached)
    {
        const double rhoLow = std::max(rho - a, 0.0);
        const double rhoHigh = rho + a;
        const double gradLow = std::max(gradNorm - b, 0.0);
        const double gradHigh = gradNorm + b;
        const T rhoBox = T::Variable(Interval(rhoLow, rhoHigh), 0);
        const T sigmaBox = T::Variable(Interval(gradLow * gradLow, gradHigh * gradHigh), 1);
        const T boxTensor = Program<K>::Evaluate(rhoBox, sigmaBox);

        bool centredFinite = true;
        Interval lowered(0.0);
        for (int k = 3; k < N; ++k)
        {
            const Interval hk = PathCoefficient< N >(pointTensor, k, dr, q, y);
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
            return MakeBound(std::min(lowered.lo, 0.0), kRemainderRouteCentred,
                             kRemainderReasonNone, 0, lowered.hi);
        }
    }

    double fallbackLower = 0.0;
    if (FallbackLower<K>(point, rho, a, b, gradNorm, options.fallbackPathPieces,
                         options.fallbackLadderRungs, fallbackLower))
    {
        double fallbackUpper = 0.0;
        if (FallbackUpper<K>(point, rho, a, b, gradNorm, options.fallbackPathPieces,
                             fallbackUpper))
        {
            return MakeBound(fallbackLower, kRemainderRouteFallback, kRemainderReasonNone, 0,
                             fallbackUpper);
        }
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
        (options.method != kRemainderMethodCentred &&
         options.method != kRemainderMethodPathJet) ||
        options.pathSegments < 1 || options.maxPathSegments < options.pathSegments ||
        options.maxPathSegments > 32)
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    return {};
}

[[nodiscard]] Result<RemainderBound> BoundDispatch(ProgramKind kind, double rho, double sigma,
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

template <class IntervalT>
[[nodiscard]] Interval ToInterval(const IntervalT& value) noexcept {
    return Interval(value.lo, value.hi);
}

template <class IntervalT, ProgramKind K>
[[nodiscard]] Result<XcEvaluationBounds> EvaluationBoundsOnBox(const IntervalT& rho,
                                                              const IntervalT& sigma) noexcept {
    using T = Taylor2<IntervalT, 2>;
    const T rhoPoint = T::Variable(rho, 0);
    const T sigmaPoint = T::Variable(sigma, 1);
    const T tensor = Program<K>::Evaluate(rhoPoint, sigmaPoint);
    const XcEvaluationBounds out{
        ToInterval(tensor.c[0]),
        ToInterval(tensor.c[T::Index(1, 0)]),
        ToInterval(tensor.c[T::Index(0, 1)]),
        ToInterval(IntervalT(2.0) * tensor.c[T::Index(2, 0)]),
        ToInterval(tensor.c[T::Index(1, 1)]),
        ToInterval(IntervalT(2.0) * tensor.c[T::Index(0, 2)])};
    if (!out.energyDensity.IsFinite() || !out.vRho.IsFinite() ||
        !out.vSigma.IsFinite() || !out.fRhoRho.IsFinite() ||
        !out.fRhoSigma.IsFinite() || !out.fSigmaSigma.IsFinite())
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    return out;
}

template <class IntervalT>
[[nodiscard]] Result<XcEvaluationBounds> EvaluationBoundsDispatchKind(
    ProgramKind kind, const IntervalT& rho, const IntervalT& sigma) noexcept {
    switch (kind)
    {
    case ProgramKind::kPbe:
        return EvaluationBoundsOnBox<IntervalT, ProgramKind::kPbe>(rho, sigma);
    case ProgramKind::kPbeX:
        return EvaluationBoundsOnBox<IntervalT, ProgramKind::kPbeX>(rho, sigma);
    case ProgramKind::kPbeC:
        return EvaluationBoundsOnBox<IntervalT, ProgramKind::kPbeC>(rho, sigma);
    case ProgramKind::kSlater:
        return EvaluationBoundsOnBox<IntervalT, ProgramKind::kSlater>(rho, sigma);
    case ProgramKind::kVwn5:
        return EvaluationBoundsOnBox<IntervalT, ProgramKind::kVwn5>(rho, sigma);
    case ProgramKind::kVwn3:
        return EvaluationBoundsOnBox<IntervalT, ProgramKind::kVwn3>(rho, sigma);
    case ProgramKind::kPw92:
        return EvaluationBoundsOnBox<IntervalT, ProgramKind::kPw92>(rho, sigma);
    case ProgramKind::kSvwn:
        return EvaluationBoundsOnBox<IntervalT, ProgramKind::kSvwn>(rho, sigma);
    default:
        return EvaluationBoundsOnBox<IntervalT, ProgramKind::kSpw92>(rho, sigma);
    }
}

[[nodiscard]] Result<XcEvaluationBounds> EvaluationBoundsDispatch(
    ProgramKind kind, const Interval& rho, const Interval& sigma) noexcept {
    return EvaluationBoundsDispatchKind(kind, rho, sigma);
}

#ifdef EXCGRID_WITH_MPFR
void HullSlot(Interval& target, const Interval& other) noexcept {
    target = Interval(std::min(target.lo, other.lo), std::max(target.hi, other.hi));
}

void HullWithPlatformPoint(XcEvaluationBounds& target,
                           const XcEvaluationBounds& platform) noexcept {
    HullSlot(target.energyDensity, platform.energyDensity);
    HullSlot(target.vRho, platform.vRho);
    HullSlot(target.vSigma, platform.vSigma);
    HullSlot(target.fRhoRho, platform.fRhoRho);
    HullSlot(target.fRhoSigma, platform.fRhoSigma);
    HullSlot(target.fSigmaSigma, platform.fSigmaSigma);
}
#endif

[[nodiscard]] XcEvaluationBoxBounds WithProvenance(const XcEvaluationBounds& bounds,
                                                   XcTranscendentalBackend backend) noexcept {
    XcEvaluationBoxBounds out{};
    static_cast<XcEvaluationBounds&>(out) = bounds;
    out.provenance = XcEvaluationProvenance{XcIntervalTierVersion(), backend,
                                            XcTranscendentalBackendVersion(backend)};
    return out;
}

[[nodiscard]] Result<XcEvaluationBoxBounds> EvaluationBoundsBoxDispatch(
    ProgramKind kind, const Interval& rho, const Interval& sigma,
    XcTranscendentalBackend backend) noexcept {
    if (backend == XcTranscendentalBackend::kPlatformLibm)
    {
        const Result<XcEvaluationBounds> bounds = EvaluationBoundsDispatch(kind, rho, sigma);
        if (!bounds)
        {
            return std::unexpected(bounds.error());
        }
        return WithProvenance(*bounds, backend);
    }
#ifdef EXCGRID_WITH_MPFR
    if (backend == XcTranscendentalBackend::kDirectedMpfr)
    {
        const numeric::CertifiedInterval directedRho(rho.lo, rho.hi);
        const numeric::CertifiedInterval directedSigma(sigma.lo, sigma.hi);
        const Result<XcEvaluationBounds> bounds =
            EvaluationBoundsDispatchKind(kind, directedRho, directedSigma);
        if (!bounds)
        {
            return std::unexpected(bounds.error());
        }
        XcEvaluationBounds hulled = *bounds;
        if (rho.lo == rho.hi && sigma.lo == sigma.hi)
        {
            const Result<XcEvaluationBounds> platform =
                EvaluationBoundsDispatch(kind, rho, sigma);
            if (platform)
            {
                HullWithPlatformPoint(hulled, *platform);
            }
        }
        return WithProvenance(hulled, backend);
    }
#endif
    return std::unexpected(ErrorCode::kMathBackendUnavailable);
}

} // namespace

std::string_view XcIntervalTierVersion() noexcept {
    return "excgrid-interval-tier-2";
}

bool XcTranscendentalBackendAvailable(XcTranscendentalBackend backend) noexcept {
    switch (backend)
    {
    case XcTranscendentalBackend::kPlatformLibm:
        return true;
    case XcTranscendentalBackend::kDirectedMpfr:
#ifdef EXCGRID_WITH_MPFR
        return numeric::directed_mpfr::Available();
#else
        return false;
#endif
    }
    return false;
}

std::string_view XcTranscendentalBackendVersion(XcTranscendentalBackend backend) noexcept {
    switch (backend)
    {
    case XcTranscendentalBackend::kPlatformLibm:
        return "platform-libm";
    case XcTranscendentalBackend::kDirectedMpfr:
#ifdef EXCGRID_WITH_MPFR
        return numeric::directed_mpfr::Version();
#else
        return {};
#endif
    }
    return {};
}

Result<RemainderBound> XcRemainderLowerBound(std::string_view functional, double rho,
                                             double sigma, const RemainderDirection& direction,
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

Result<void> XcRemainderLowerBoundBatch(std::string_view functional, std::span<const double> rho,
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
    if (rho.size() != sigma.size() || rho.size() != direction.size() ||
        rho.size() != out.size())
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

Result<XcEvaluationBounds> XcPointEvaluationBounds(std::string_view functional, double rho,
                                                    double sigma) noexcept {
    if (!(rho > 0.0) || !(sigma >= 0.0) || !std::isfinite(rho) || !std::isfinite(sigma))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    ProgramKind kind = ProgramKind::kPbe;
    if (!ProgramFor(functional, kind))
    {
        if (!KnownFunctional(functional))
        {
            return std::unexpected(ErrorCode::kUnknownFunctional);
        }
        return std::unexpected(ErrorCode::kUnsupported);
    }
    return EvaluationBoundsDispatch(kind, Interval::Point(rho), Interval::Point(sigma));
}

Result<XcEvaluationBoxBounds> XcEvaluationBoundsBox(std::string_view functional,
                                                    numeric::Interval rho,
                                                    numeric::Interval sigma) noexcept {
    return XcEvaluationBoundsBox(functional, rho, sigma,
                                 XcTranscendentalBackend::kPlatformLibm);
}

Result<XcEvaluationBoxBounds> XcEvaluationBoundsBox(
    std::string_view functional, numeric::Interval rho, numeric::Interval sigma,
    XcTranscendentalBackend backend) noexcept {
    if (!rho.IsFinite() || !sigma.IsFinite() || !(rho.lo <= rho.hi) ||
        !(sigma.lo <= sigma.hi) || !(rho.lo > 0.0) || !(sigma.lo >= 0.0))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    ProgramKind kind = ProgramKind::kPbe;
    if (!ProgramFor(functional, kind))
    {
        if (!KnownFunctional(functional))
        {
            return std::unexpected(ErrorCode::kUnknownFunctional);
        }
        return std::unexpected(ErrorCode::kUnsupported);
    }
    if (!XcTranscendentalBackendAvailable(backend))
    {
        return std::unexpected(ErrorCode::kMathBackendUnavailable);
    }
    return EvaluationBoundsBoxDispatch(kind, rho, sigma, backend);
}

} // namespace excgrid
