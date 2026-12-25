#pragma once

// Outward-rounded interval arithmetic for the XC remainder enclosure.
// Every operation is separately rounded in round-to-nearest mode and then
// widened by std::nextafter; no rounding-mode control is required, so the
// type is valid on device translation units too.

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

    [[nodiscard]] constexpr double Mid() const noexcept { return 0.5 * (lo + hi); }
    [[nodiscard]] constexpr double Magnitude() const noexcept {
        return std::max(std::abs(lo), std::abs(hi));
    }
};

namespace detail {

// Outward rounding by adjacent IEEE doubles; equivalent to std::nextafter
// but without a library call per operation.  sqrt is assumed correctly
// rounded and widened by 2 ulps; log, log1p, exp, expm1 and real pow are widened by
// 8 ulps (recorded and measured in docs/records/xc-interval-tier-0.29.0.md),
// and atan by 8 ulps (recorded and measured in
// docs/records/xc-interval-lda-0.30.0.md), to cover libm results within the
// usual <= 1-2 ulp implementations.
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
[[nodiscard]] inline Interval EncloseRealPower(const Interval& base, double tlo, double thi) noexcept {
    if (std::isnan(base.lo) || std::isnan(base.hi) || base.hi < 0.0)
    {
        return {std::numeric_limits<double>::quiet_NaN(),
                std::numeric_limits<double>::quiet_NaN()};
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
    const double values[4] = {corner(xlo, tlo), corner(xlo, thi), corner(xhi, tlo),
                              corner(xhi, thi)};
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
            product = 0.0; // 0 * inf is 0 in the product set
        }
        low = std::min(low, product);
        high = std::max(high, product);
    }
    return {detail::RoundDown(low), detail::RoundUp(high)};
}

[[nodiscard]] inline Interval Reciprocal(const Interval& a) noexcept {
    if (a.lo <= 0.0 && a.hi >= 0.0)
    {
        return {-std::numeric_limits<double>::infinity(),
                std::numeric_limits<double>::infinity()};
    }
    return {detail::RoundDown(1.0 / a.hi), detail::RoundUp(1.0 / a.lo)};
}

[[nodiscard]] inline Interval operator/(const Interval& a, const Interval& b) noexcept {
    return a * Reciprocal(b);
}

[[nodiscard]] inline Interval Square(const Interval& a) noexcept {
    const double lowSquare = a.lo * a.lo;
    const double highSquare = a.hi * a.hi;
    const double low = (a.lo <= 0.0 && a.hi >= 0.0) ? 0.0 : std::min(lowSquare, highSquare);
    return {std::max(detail::RoundDown(low), 0.0), detail::RoundUp(std::max(lowSquare, highSquare))};
}

[[nodiscard]] inline Interval PowInt(const Interval& a, int exponent) noexcept {
    if (exponent == 0)
    {
        return {1.0, 1.0};
    }
    if (exponent < 0)
    {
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
            const double upperPower =
                detail::RoundUp(std::pow(magnitude, static_cast<double>(positive)), 2);
            const double low = std::isfinite(upperPower)
                                   ? detail::RoundDown(1.0 / upperPower, 2)
                                   : 0.0;
            return {low, std::numeric_limits<double>::infinity()};
        }
        return Reciprocal(PowInt(a, positive));
    }
    if (exponent == 1)
    {
        return a;
    }
    if (exponent == 2)
    {
        return Square(a);
    }
    const double first = std::pow(a.lo, static_cast<double>(exponent));
    const double second = std::pow(a.hi, static_cast<double>(exponent));
    double low = std::min(first, second);
    const double high = std::max(first, second);
    if (exponent % 2 == 0)
    {
        if (a.lo <= 0.0 && a.hi >= 0.0)
        {
            low = 0.0;
        }
        return {std::max(0.0, detail::RoundDown(low, 2)), detail::RoundUp(high, 2)};
    }
    return {detail::RoundDown(low, 2), detail::RoundUp(high, 2)};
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
    if (exponent == std::floor(exponent) && std::abs(exponent) < 1024.0)
    {
        return PowInt(a, static_cast<int>(exponent));
    }
    return detail::EncloseRealPower(a, exponent, exponent);
}

[[nodiscard]] inline double PowValue(double value, double exponent) noexcept {
    return std::pow(value, exponent);
}

[[nodiscard]] inline Interval log(const Interval& a) noexcept {
    return {detail::RoundDown(std::log(a.lo), 8), detail::RoundUp(std::log(a.hi), 8)};
}

[[nodiscard]] inline Interval log1p(const Interval& a) noexcept {
    return {detail::RoundDown(std::log1p(a.lo), 8), detail::RoundUp(std::log1p(a.hi), 8)};
}

[[nodiscard]] inline Interval exp(const Interval& a) noexcept {
    return {detail::RoundDown(std::exp(a.lo), 8), detail::RoundUp(std::exp(a.hi), 8)};
}

[[nodiscard]] inline Interval expm1(const Interval& a) noexcept {
    return {detail::RoundDown(std::expm1(a.lo), 8), detail::RoundUp(std::expm1(a.hi), 8)};
}

// Enclose both the compiled binary64 literal and the exact real 1 - 1e-16 for
// interval-valued number types; scalar and double-coefficient types return the
// compiled binary64 literal.
template <class Num>
[[nodiscard]] inline Num spin_guard() noexcept {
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

// Encloses both the exact real 1e-16 and its binary64 literal by one ulp on
// either side for interval-valued number types; scalar and double-coefficient
// types return the compiled literal.
template <class Num>
[[nodiscard]] inline Num spin_tiny() noexcept {
    constexpr double compiled = 1e-16;
    if constexpr (std::is_same_v<Num, double>)
    {
        return compiled;
    } else if constexpr (std::is_constructible_v<Num, Interval>)
    {
        return Num(Interval(detail::RoundDown(compiled, 1), detail::RoundUp(compiled, 1)));
    } else
    {
        return Num(compiled);
    }
}

[[nodiscard]] inline Interval atan(const Interval& a) noexcept {
    return {detail::RoundDown(std::atan(a.lo), 8), detail::RoundUp(std::atan(a.hi), 8)};
}

[[nodiscard]] inline Interval sqrt(const Interval& a) noexcept {
    return {detail::RoundDown(std::sqrt(std::max(a.lo, 0.0)), 2),
            detail::RoundUp(std::sqrt(std::max(a.hi, 0.0)), 2)};
}

[[nodiscard]] inline Interval abs(const Interval& a) noexcept {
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
[[nodiscard]] inline double log(double a) noexcept { return std::log(a); }
[[nodiscard]] inline double log1p(double a) noexcept { return std::log1p(a); }
[[nodiscard]] inline double exp(double a) noexcept { return std::exp(a); }
[[nodiscard]] inline double expm1(double a) noexcept { return std::expm1(a); }
[[nodiscard]] inline double atan(double a) noexcept { return std::atan(a); }
[[nodiscard]] inline double sqrt(double a) noexcept { return std::sqrt(a); }
[[nodiscard]] inline double abs(double a) noexcept { return std::fabs(a); }

[[nodiscard]] inline double powr(double value, int numerator, int denominator) noexcept {
    return std::pow(value, static_cast<double>(numerator) / static_cast<double>(denominator));
}

[[nodiscard]] inline Interval powr(const Interval& value, int numerator, int denominator) noexcept {
    if (denominator == 0)
    {
        return {std::numeric_limits<double>::quiet_NaN(),
                std::numeric_limits<double>::quiet_NaN()};
    }
    if (denominator < 0)
    {
        numerator = -numerator;
        denominator = -denominator;
    }
    if (denominator == 1)
    {
        return PowInt(value, numerator);
    }
    const double exponent = static_cast<double>(numerator) / static_cast<double>(denominator);
    const double up = std::nextafter(exponent, std::numeric_limits<double>::infinity()) - exponent;
    const double down = exponent - std::nextafter(exponent, -std::numeric_limits<double>::infinity());
    const double delta = 0.5 * std::max(up, down);
    return detail::EncloseRealPower(value, exponent - delta, exponent + delta);
}

} // namespace excgrid::numeric
