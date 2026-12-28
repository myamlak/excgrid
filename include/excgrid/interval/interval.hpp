#pragma once

// Outward-rounded interval arithmetic for the XC remainder enclosure.
// Every operation is separately rounded in round-to-nearest mode and then
// widened by std::nextafter; no rounding-mode control is required, so the
// type is valid on device translation units too.

#include "excgrid/interval/certified_math.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <type_traits>

namespace excgrid::numeric {

/// A closed real interval [lo, hi] with outward-rounded operations.
struct Interval {
    double lo = 0.0;
    double hi = 0.0;

    constexpr Interval() noexcept = default;

    constexpr Interval(double value) noexcept : lo(value), hi(value) {}

    constexpr Interval(double lower, double upper) noexcept : lo(lower), hi(upper) {}

    /// A degenerate interval at one value.
    [[nodiscard]] static constexpr Interval Point(double value) noexcept {
        return Interval(value, value);
    }

    [[nodiscard]] constexpr bool IsFinite() const noexcept {
        return std::isfinite(lo) && std::isfinite(hi);
    }

    /// Whether either end is not a number.  Every operation returns NaN for such
    /// an operand, so an undefined intermediate never becomes a finite result.
    [[nodiscard]] constexpr bool IsNaN() const noexcept {
        return lo != lo || hi != hi;
    }

    [[nodiscard]] constexpr double Mid() const noexcept {
        return 0.5 * (lo + hi);
    }

    [[nodiscard]] constexpr double Magnitude() const noexcept {
        return std::max(std::abs(lo), std::abs(hi));
    }
};

namespace detail {

[[nodiscard]] constexpr Interval Undefined() noexcept {
    return Interval(std::numeric_limits<double>::quiet_NaN());
}

/// Alias for Undefined() used when a strict or malformed operation fails closed.
[[nodiscard]] constexpr Interval InvalidInterval() noexcept {
    return Undefined();
}

/// Enclose a monotone unary operation through the active strict backend.
[[nodiscard]] inline Interval UnaryInterval(UnaryOp op, const Interval& a,
                                            bool domainOk) noexcept {
    const auto* backend = ActiveBackend();
    if (!domainOk)
    {
        MarkOutOfDomain();
        return InvalidInterval();
    }
    if (!backend)
    {
        return InvalidInterval();
    }
    double lowLower = 0.0;
    double lowUpper = 0.0;
    double highLower = 0.0;
    double highUpper = 0.0;
    if (!backend->unaryBounds(op, a.lo, lowLower, lowUpper) ||
        !backend->unaryBounds(op, a.hi, highLower, highUpper))
    {
        MarkNonFinite();
        return InvalidInterval();
    }
    const Interval out(lowLower, highUpper);
    if (!out.IsFinite())
    {
        MarkNonFinite();
    }
    return out;
}

// Outward rounding by adjacent IEEE doubles; equivalent to std::nextafter
// but without a library call per operation.  sqrt is correctly rounded and widened
// by 2 ulps; log, log1p, exp, expm1, pow and atan are widened by 8 ulps, because the
// usual libraries have errors of 1 to 2 ulps.
inline double NextUp(double value) noexcept {
    if (value == 0.0)
    {
        return std::numeric_limits<double>::denorm_min();
    }
    if (value == std::numeric_limits<double>::infinity() || std::isnan(value))
    {
        return value;
    }
    std::uint64_t bits = std::bit_cast<std::uint64_t>(value);
    if (value > 0.0)
    {
        bits += 1;
    } else
    {
        bits -= 1;
    }
    return std::bit_cast<double>(bits);
}

inline double NextDown(double value) noexcept {
    if (value == 0.0)
    {
        return -std::numeric_limits<double>::denorm_min();
    }
    if (value == -std::numeric_limits<double>::infinity() || std::isnan(value))
    {
        return value;
    }
    std::uint64_t bits = std::bit_cast<std::uint64_t>(value);
    if (value > 0.0)
    {
        bits -= 1;
    } else
    {
        bits += 1;
    }
    return std::bit_cast<double>(bits);
}

inline double RoundDown(double value, int steps = 1) noexcept {
    if (!(value == value))
    {
        return value;
    }
    const std::uint64_t bits = std::bit_cast<std::uint64_t>(value);
    const std::uint64_t exponent = (bits >> 52) & 0x7ffU;
    if ((bits << 1) != 0 && exponent > 1 && exponent < 0x7ff) // normal, nonzero
    {
        if (value > 0.0)
        {
            const std::uint64_t next = bits - static_cast<std::uint64_t>(steps);
            if (((next >> 52) & 0x7ffU) > 1)
            {
                return std::bit_cast<double>(next);
            }
        } else
        {
            const std::uint64_t next = bits + static_cast<std::uint64_t>(steps);
            if (((next >> 52) & 0x7ffU) < 0x7ff)
            {
                return std::bit_cast<double>(next);
            }
        }
    }
    for (int i = 0; i < steps; ++i)
    {
        value = NextDown(value);
    }
    return value;
}

inline double RoundUp(double value, int steps = 1) noexcept {
    if (!(value == value))
    {
        return value;
    }
    const std::uint64_t bits = std::bit_cast<std::uint64_t>(value);
    const std::uint64_t exponent = (bits >> 52) & 0x7ffU;
    if ((bits << 1) != 0 && exponent > 1 && exponent < 0x7ff) // normal, nonzero
    {
        if (value > 0.0)
        {
            const std::uint64_t next = bits + static_cast<std::uint64_t>(steps);
            if (((next >> 52) & 0x7ffU) < 0x7ff)
            {
                return std::bit_cast<double>(next);
            }
        } else
        {
            const std::uint64_t next = bits - static_cast<std::uint64_t>(steps);
            if (((next >> 52) & 0x7ffU) > 1)
            {
                return std::bit_cast<double>(next);
            }
        }
    }
    for (int i = 0; i < steps; ++i)
    {
        value = NextUp(value);
    }
    return value;
}

// Enclose x^t over x in base (non-negative branch) and t in [tlo, thi].
// Positive-base powers are monotone in each variable, so the extrema sit at
// the four rectangle corners; 8 ulps widen the libm results.
[[nodiscard]] inline Interval EncloseRealPower(const Interval& base,
                                               double tlo,
                                               double thi) noexcept {
    if (std::isnan(base.lo) || std::isnan(base.hi) || base.hi < 0.0)
    {
        return Undefined();
    }
    const double xlo = std::max(base.lo, 0.0);
    const double xhi = base.hi;
    const auto corner = [](double x, double t) noexcept {
        if (x == 0.0)
        {
            if (t < 0.0)
            {
                return std::numeric_limits<double>::infinity();
            }
            return t == 0.0 ? 1.0 : 0.0;
        }
        return std::pow(x, t);
    };
    const double values[4] = {
        corner(xlo, tlo), corner(xlo, thi), corner(xhi, tlo), corner(xhi, thi)};
    double low = values[0];
    double high = values[0];
    for (int i = 1; i < 4; ++i)
    {
        low = std::min(low, values[i]);
        high = std::max(high, values[i]);
    }
    Interval out{RoundDown(low, 8), RoundUp(high, 8)};
    if (low >= 0.0)
    {
        out.lo = std::max(out.lo, 0.0);
    }
    return out;
}

// Encloses the real quotient numerator / denominator.
[[nodiscard]] inline Interval RationalExponent(std::int64_t numerator,
                                               std::int64_t denominator) noexcept {
    const double quotient = static_cast<double>(numerator) / static_cast<double>(denominator);
    return {RoundDown(quotient), RoundUp(quotient)};
}

} // namespace detail

[[nodiscard]] inline Interval operator+(const Interval& a, const Interval& b) noexcept {
    return {detail::RoundDown(a.lo + b.lo), detail::RoundUp(a.hi + b.hi)};
}

[[nodiscard]] inline Interval operator-(const Interval& a, const Interval& b) noexcept {
    return {detail::RoundDown(a.lo - b.hi), detail::RoundUp(a.hi - b.lo)};
}

[[nodiscard]] inline Interval operator-(const Interval& a) noexcept {
    return {-a.hi, -a.lo};
}

[[nodiscard]] inline Interval operator*(const Interval& a, const Interval& b) noexcept {
    double products[4] = {a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi};
    double low = std::numeric_limits<double>::infinity();
    double high = -std::numeric_limits<double>::infinity();
    for (double& product : products)
    {
        if (std::isnan(product))
        {
            if (a.IsNaN() || b.IsNaN())
            {
                if (detail::gActiveMathState != nullptr)
                {
                    detail::MarkNonFinite();
                }
                return detail::Undefined();
            }
            // Inside an evaluation scope an indeterminate endpoint product is
            // sticky poison; outside it retain the legacy interval convention
            // that zero times an infinite endpoint lies in the product set.
            if (detail::gActiveMathState != nullptr)
            {
                detail::MarkNonFinite();
                return detail::InvalidInterval();
            }
            product = 0.0;
        }
        low = std::min(low, product);
        high = std::max(high, product);
    }
    return {detail::RoundDown(low), detail::RoundUp(high)};
}

[[nodiscard]] inline Interval Reciprocal(const Interval& a) noexcept {
    if (a.IsNaN())
    {
        if (detail::gActiveMathState != nullptr)
        {
            detail::MarkNonFinite();
        }
        return detail::Undefined();
    }
    if (a.lo <= 0.0 && a.hi >= 0.0)
    {
        if (detail::ActiveBackend())
        {
            detail::MarkOutOfDomain();
        }
        return {-std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
    }
    return {detail::RoundDown(1.0 / a.hi), detail::RoundUp(1.0 / a.lo)};
}

[[nodiscard]] inline Interval operator/(const Interval& a, const Interval& b) noexcept {
    return a * Reciprocal(b);
}

[[nodiscard]] inline Interval Square(const Interval& a) noexcept {
    if (a.IsNaN())
    {
        return detail::Undefined();
    }
    const double lowSquare = a.lo * a.lo;
    const double highSquare = a.hi * a.hi;
    const double low = (a.lo <= 0.0 && a.hi >= 0.0) ? 0.0 : std::min(lowSquare, highSquare);
    return {std::max(detail::RoundDown(low), 0.0),
            detail::RoundUp(std::max(lowSquare, highSquare))};
}

[[nodiscard]] inline Interval PowInt(const Interval& a, int exponent) noexcept {
    if (a.IsNaN())
    {
        if (detail::gActiveMathState != nullptr)
        {
            detail::MarkNonFinite();
        }
        return detail::Undefined();
    }
    if (exponent == 0)
    {
        return {1.0, 1.0};
    }
    if (exponent < 0)
    {
        if (a.lo <= 0.0 && a.hi >= 0.0 && detail::ActiveBackend())
        {
            detail::MarkOutOfDomain();
        }
        const int positive = exponent == std::numeric_limits<int>::min()
                                 ? std::numeric_limits<int>::max()
                                 : -exponent;
        if (positive % 2 == 0 && a.lo <= 0.0 && a.hi >= 0.0)
        {
            // An even inverse power is non-negative: over an interval reaching
            // zero the reciprocal ranges from 1 / max|x|^p to +infinity.
            const double magnitude = std::max(-a.lo, a.hi);
            if (!(magnitude > 0.0) || !std::isfinite(magnitude))
            {
                return {magnitude > 0.0 ? 0.0 : std::numeric_limits<double>::infinity(),
                        std::numeric_limits<double>::infinity()};
            }
            const Interval upperPower = PowInt(Interval(magnitude), positive);
            const double low = std::isfinite(upperPower.hi)
                                   ? detail::RoundDown(1.0 / upperPower.hi, 2)
                                   : 0.0;
            return {low, std::numeric_limits<double>::infinity()};
        }
        return Reciprocal(PowInt(a, positive));
    }
    unsigned int remaining = static_cast<unsigned int>(exponent);
    Interval base = a;
    Interval result(1.0);
    while (remaining != 0U)
    {
        if ((remaining & 1U) != 0U)
        {
            result = result * base;
        }
        remaining >>= 1U;
        if (remaining != 0U)
        {
            base = Square(base);
        }
    }
    return result;
}

/// Power with an integer exponent (including negative and zero).
[[nodiscard]] inline Interval powi(const Interval& a, int exponent) noexcept {
    return PowInt(a, exponent);
}

/// Real power for a non-negative base interval; the callers' boxes keep rho
/// strictly positive, and sigma's powers are integer.
[[nodiscard]] inline Interval PowValue(const Interval& a, double exponent) noexcept {
    if (exponent == 0.0)
    {
        return {1.0, 1.0};
    }
    if (std::floor(exponent) == exponent && std::abs(exponent) < 1024.0)
    {
        return PowInt(a, static_cast<int>(exponent));
    }
    if (const auto* backend = detail::ActiveBackend())
    {
        if (!(a.lo > 0.0) || !a.IsFinite())
        {
            detail::MarkOutOfDomain();
            return detail::InvalidInterval();
        }
        double l0 = 0.0;
        double u0 = 0.0;
        double l1 = 0.0;
        double u1 = 0.0;
        if (!backend->realPowerBounds(a.lo, exponent, l0, u0) ||
            !backend->realPowerBounds(a.hi, exponent, l1, u1))
        {
            detail::MarkNonFinite();
            return detail::InvalidInterval();
        }
        return {std::min(l0, l1), std::max(u0, u1)};
    }
    return detail::EncloseRealPower(a, exponent, exponent);
}

[[nodiscard]] inline double PowValue(double value, double exponent) noexcept {
    return std::pow(value, exponent);
}

[[nodiscard]] inline Interval log(const Interval& a) noexcept {
    if (detail::ActiveBackend())
    {
        return detail::UnaryInterval(detail::UnaryOp::kLog, a, a.lo > 0.0);
    }
    return {detail::RoundDown(std::log(a.lo), 8), detail::RoundUp(std::log(a.hi), 8)};
}

/// The part of the argument below -1 is rounding or a wide enclosure and is left
/// out: log1p has no value there.
[[nodiscard]] inline Interval log1p(const Interval& a) noexcept {
    if (detail::ActiveBackend())
    {
        return detail::UnaryInterval(detail::UnaryOp::kLog1p, a, a.lo > -1.0);
    }
    const double low = a.lo < -1.0 && a.hi >= -1.0 ? -1.0 : a.lo;
    return {detail::RoundDown(std::log1p(low), 8), detail::RoundUp(std::log1p(a.hi), 8)};
}

[[nodiscard]] inline Interval exp(const Interval& a) noexcept {
    if (detail::ActiveBackend())
    {
        return detail::UnaryInterval(detail::UnaryOp::kExp, a, a.IsFinite());
    }
    return {detail::RoundDown(std::exp(a.lo), 8), detail::RoundUp(std::exp(a.hi), 8)};
}

[[nodiscard]] inline Interval expm1(const Interval& a) noexcept {
    if (detail::ActiveBackend())
    {
        return detail::UnaryInterval(detail::UnaryOp::kExpm1, a, a.IsFinite());
    }
    return {detail::RoundDown(std::expm1(a.lo), 8), detail::RoundUp(std::expm1(a.hi), 8)};
}

// Enclose both the compiled binary64 literal and the exact real 1 - 1e-16 for
// interval-valued number types; scalar and double-coefficient types return the
// compiled binary64 literal.
template <class Num> [[nodiscard]] inline Num spin_guard() noexcept {
    constexpr double compiled = 1.0 - 1e-16;
    if constexpr (std::is_same_v<Num, double>)
    {
        return compiled;
    } else if constexpr (std::is_constructible_v<Num, Interval>)
    {
        return Num(Interval(compiled, 1.0));
    } else
    {
        return Num(compiled);
    }
}

[[nodiscard]] inline Interval atan(const Interval& a) noexcept {
    if (detail::ActiveBackend())
    {
        return detail::UnaryInterval(detail::UnaryOp::kAtan, a, a.IsFinite());
    }
    return {detail::RoundDown(std::atan(a.lo), 8), detail::RoundUp(std::atan(a.hi), 8)};
}

[[nodiscard]] inline Interval sqrt(const Interval& a) noexcept {
    if (detail::ActiveBackend())
    {
        return detail::UnaryInterval(detail::UnaryOp::kSqrt, a, a.lo >= 0.0);
    }
    return {detail::RoundDown(std::sqrt(std::max(a.lo, 0.0)), 2),
            detail::RoundUp(std::sqrt(std::max(a.hi, 0.0)), 2)};
}

[[nodiscard]] inline Interval abs(const Interval& a) noexcept {
    if (a.IsNaN())
    {
        return detail::Undefined();
    }
    if (a.hi < 0.0)
    {
        return {-a.hi, -a.lo};
    }
    if (a.lo > 0.0)
    {
        return a;
    }
    return {0.0, std::max(-a.lo, a.hi)};
}

// Scalar overloads so one generated program can also be instantiated with
// double for the consistency check against the first-tier kernels.
[[nodiscard]] inline double log(double a) noexcept {
    return std::log(a);
}

[[nodiscard]] inline double log1p(double a) noexcept {
    return std::log1p(a);
}

[[nodiscard]] inline double exp(double a) noexcept {
    return std::exp(a);
}

[[nodiscard]] inline double expm1(double a) noexcept {
    return std::expm1(a);
}

[[nodiscard]] inline double atan(double a) noexcept {
    return std::atan(a);
}

[[nodiscard]] inline double sqrt(double a) noexcept {
    return std::sqrt(a);
}

[[nodiscard]] inline double abs(double a) noexcept {
    return std::fabs(a);
}

[[nodiscard]] inline double powr(double value, int numerator, int denominator) noexcept {
    return std::pow(value, static_cast<double>(numerator) / static_cast<double>(denominator));
}

/// Enclose an exact rational constant as an interval.
[[nodiscard]] inline Interval RationalInterval(std::int64_t numerator,
                                               std::int64_t denominator) noexcept {
    if (denominator == 0)
    {
        if (detail::ActiveBackend())
        {
            detail::MarkOutOfDomain();
        }
        return detail::InvalidInterval();
    }
    if (const auto* backend = detail::ActiveBackend())
    {
        double lo = 0.0;
        double hi = 0.0;
        if (!backend->rationalBounds(numerator, denominator, lo, hi))
        {
            detail::MarkNonFinite();
            return detail::InvalidInterval();
        }
        return {lo, hi};
    }
    return Interval(static_cast<double>(numerator) / static_cast<double>(denominator));
}

[[nodiscard]] inline Interval powr(const Interval& value, std::int64_t numerator,
                                   std::int64_t denominator) noexcept {
    if (denominator == 0)
    {
        if (detail::ActiveBackend())
        {
            detail::MarkOutOfDomain();
        }
        return detail::InvalidInterval();
    }
    std::int64_t p = numerator;
    std::int64_t q = denominator;
    if (q < 0)
    {
        if (q == std::numeric_limits<std::int64_t>::min() ||
            p == std::numeric_limits<std::int64_t>::min())
        {
            if (detail::ActiveBackend())
            {
                detail::MarkOutOfDomain();
            }
            return detail::InvalidInterval();
        }
        p = -p;
        q = -q;
    }
    if (const auto* backend = detail::ActiveBackend())
    {
        if (!(value.lo > 0.0) || !value.IsFinite())
        {
            detail::MarkOutOfDomain();
            return detail::InvalidInterval();
        }
        if (p == 0)
        {
            return Interval(1.0);
        }
        double l0 = 0.0;
        double u0 = 0.0;
        double l1 = 0.0;
        double u1 = 0.0;
        if (!backend->rationalPowerBounds(value.lo, p, q, l0, u0) ||
            !backend->rationalPowerBounds(value.hi, p, q, l1, u1))
        {
            detail::MarkNonFinite();
            return detail::InvalidInterval();
        }
        return {std::min(l0, l1), std::max(u0, u1)};
    }
    if (q == 1)
    {
        return PowInt(value, static_cast<int>(p));
    }
    if (p == 0)
    {
        return Interval(1.0);
    }
    const Interval exponent = detail::RationalExponent(p, q);
    return detail::EncloseRealPower(value, exponent.lo, exponent.hi);
}

} // namespace excgrid::numeric
