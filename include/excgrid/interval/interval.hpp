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
// but without a library call per operation.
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
        return Reciprocal(PowInt(a, -exponent));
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
    return {detail::RoundDown(std::min(first, second), 2),
            detail::RoundUp(std::max(first, second), 2)};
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
    if (std::isnan(a.lo) || std::isnan(a.hi) || a.hi < 0.0)
    {
        return {std::numeric_limits<double>::quiet_NaN(),
                std::numeric_limits<double>::quiet_NaN()};
    }
    const double lowBase = std::max(a.lo, 0.0);
    const double first = std::pow(lowBase, exponent);
    const double second = std::pow(a.hi, exponent);
    const double low = exponent > 0.0 ? first : second;
    const double high = exponent > 0.0 ? second : first;
    return {detail::RoundDown(low, 4), detail::RoundUp(high, 4)};
}

[[nodiscard]] inline double PowValue(double value, double exponent) noexcept {
    return std::pow(value, exponent);
}

[[nodiscard]] inline Interval log(const Interval& a) noexcept {
    return {detail::RoundDown(std::log(a.lo), 4), detail::RoundUp(std::log(a.hi), 4)};
}

[[nodiscard]] inline Interval log1p(const Interval& a) noexcept {
    return {detail::RoundDown(std::log1p(a.lo), 4), detail::RoundUp(std::log1p(a.hi), 4)};
}

[[nodiscard]] inline Interval exp(const Interval& a) noexcept {
    return {detail::RoundDown(std::exp(a.lo), 4), detail::RoundUp(std::exp(a.hi), 4)};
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
[[nodiscard]] inline double sqrt(double a) noexcept { return std::sqrt(a); }
[[nodiscard]] inline double abs(double a) noexcept { return std::fabs(a); }

[[nodiscard]] inline double powr(double value, int numerator, int denominator) noexcept {
    return std::pow(value, static_cast<double>(numerator) / static_cast<double>(denominator));
}

[[nodiscard]] inline Interval powr(const Interval& value, int numerator, int denominator) noexcept {
    return PowValue(value, static_cast<double>(numerator) / static_cast<double>(denominator));
}

} // namespace excgrid::numeric
