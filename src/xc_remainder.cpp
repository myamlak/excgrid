// The interval-tier remainder enclosure: centred Lagrange form with bivariate
// Taylor coefficients over intervals; the path-piece and zeroth-order fallback
// is used when the box lower edge reaches the density floor or the centred
// top-order enclosure is non-finite.

#include "excgrid/xc_remainder.hpp"

#include "../generated/lda_energy.hpp"
#include "../generated/pbe_energy.hpp"
#include "excgrid/interval/taylor2.hpp"
#include "excgrid/kernel.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string_view>

namespace excgrid {

namespace {

using numeric::Interval;
using numeric::PowInt;
using numeric::Taylor2;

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
    const Taylor2<Interval, 2> fullBox = BoxTensor<K>(rho, ak, bk, gradNorm, 1.0);
    const Interval zeroDifference = ZerothOrderLower(fullBox.c[0], point, ak, bk, gradNorm);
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
            return {std::min(lowered.lo, 0.0), kRemainderRouteCentred};
        }
    }

    double fallbackLower = 0.0;
    if (FallbackLower<K>(point, rho, a, b, gradNorm, options.fallbackPathPieces,
                         options.fallbackLadderRungs, fallbackLower))
    {
        return {fallbackLower, kRemainderRouteFallback};
    }

    return {0.0, kRemainderRouteRefused};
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
        options.fallbackLadderRungs > 32)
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
        !std::isfinite(direction.gradNorm))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    if (rho == 0.0)
    {
        // At zero density only the trivial constant path leaves R3 == 0; any
        // non-zero direction can leave rho = 0 and is refused explicitly.
        if (direction.a == 0.0 && direction.b == 0.0)
        {
            return RemainderBound{0.0, kRemainderRouteCentred};
        }
        return RemainderBound{0.0, kRemainderRouteRefused};
    }
    const auto run = [&]<ProgramKind K>() -> Result<RemainderBound> {
        switch (options.topOrder)
        {
        case 3:
            return BoundAtOrder<K, 3>(rho, sigma, direction, options);
        case 4:
            return BoundAtOrder<K, 4>(rho, sigma, direction, options);
        case 5:
            return BoundAtOrder<K, 5>(rho, sigma, direction, options);
        default:
            return BoundAtOrder<K, 6>(rho, sigma, direction, options);
        }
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

} // namespace

std::string_view XcIntervalTierVersion() noexcept {
    return "excgrid-interval-tier-1";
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

} // namespace excgrid
