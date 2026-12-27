#pragma once

// Directed-rounding interval coefficient type for the certified MPFR
// transcendental backend.  This header is private to the excgrid-xc
// translation unit and is compiled only when EXCGRID_WITH_MPFR is defined.

#include "excgrid/interval/taylor2.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string_view>

namespace excgrid::numeric {

namespace directed_mpfr {

[[nodiscard]] bool Available() noexcept;
[[nodiscard]] std::string_view Version() noexcept;

[[nodiscard]] Interval Exp(double lower, double upper) noexcept;
[[nodiscard]] Interval Log(double lower, double upper) noexcept;
[[nodiscard]] Interval Log1p(double lower, double upper) noexcept;
[[nodiscard]] Interval Expm1(double lower, double upper) noexcept;
[[nodiscard]] Interval Atan(double lower, double upper) noexcept;
[[nodiscard]] Interval Sqrt(double lower, double upper) noexcept;
[[nodiscard]] Interval Pow(double baseLow,
                           double baseHigh,
                           double exponentLow,
                           double exponentHigh) noexcept;

} // namespace directed_mpfr

/// An interval whose transcendental operations are enclosed with MPFR
/// directed rounding.  Basic arithmetic uses the same outward-rounded
/// binary64 operations as Interval.
struct CertifiedInterval {
    double lo = 0.0;
    double hi = 0.0;

    constexpr CertifiedInterval() noexcept = default;

    constexpr CertifiedInterval(double value) noexcept : lo(value), hi(value) {}

    constexpr CertifiedInterval(double lower, double upper) noexcept : lo(lower), hi(upper) {}

    [[nodiscard]] static constexpr CertifiedInterval Point(double value) noexcept {
        return CertifiedInterval(value, value);
    }

    [[nodiscard]] constexpr bool IsFinite() const noexcept {
        return std::isfinite(lo) && std::isfinite(hi);
    }

    [[nodiscard]] constexpr double Mid() const noexcept {
        return 0.5 * (lo + hi);
    }

    [[nodiscard]] constexpr double Magnitude() const noexcept {
        return std::max(std::abs(lo), std::abs(hi));
    }
};

[[nodiscard]] inline Interval AsInterval(const CertifiedInterval& value) noexcept {
    return Interval(value.lo, value.hi);
}

[[nodiscard]] inline CertifiedInterval FromInterval(const Interval& value) noexcept {
    return CertifiedInterval(value.lo, value.hi);
}

[[nodiscard]] inline CertifiedInterval NaNInterval() noexcept {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    return CertifiedInterval(nan, nan);
}

[[nodiscard]] inline bool HasNaN(const CertifiedInterval& value) noexcept {
    return std::isnan(value.lo) || std::isnan(value.hi);
}

[[nodiscard]] inline CertifiedInterval operator+(const CertifiedInterval& a,
                                                 const CertifiedInterval& b) noexcept {
    if (HasNaN(a) || HasNaN(b))
    {
        return NaNInterval();
    }
    return FromInterval(AsInterval(a) + AsInterval(b));
}

[[nodiscard]] inline CertifiedInterval operator-(const CertifiedInterval& a,
                                                 const CertifiedInterval& b) noexcept {
    if (HasNaN(a) || HasNaN(b))
    {
        return NaNInterval();
    }
    return FromInterval(AsInterval(a) - AsInterval(b));
}

[[nodiscard]] inline CertifiedInterval operator-(const CertifiedInterval& a) noexcept {
    if (HasNaN(a))
    {
        return NaNInterval();
    }
    return CertifiedInterval(-a.hi, -a.lo);
}

[[nodiscard]] inline CertifiedInterval operator*(const CertifiedInterval& a,
                                                 const CertifiedInterval& b) noexcept {
    if (HasNaN(a) || HasNaN(b))
    {
        return NaNInterval();
    }
    return FromInterval(AsInterval(a) * AsInterval(b));
}

[[nodiscard]] inline CertifiedInterval Reciprocal(const CertifiedInterval& a) noexcept {
    if (HasNaN(a))
    {
        return NaNInterval();
    }
    return FromInterval(Reciprocal(AsInterval(a)));
}

[[nodiscard]] inline CertifiedInterval operator/(const CertifiedInterval& a,
                                                 const CertifiedInterval& b) noexcept {
    if (HasNaN(a) || HasNaN(b))
    {
        return NaNInterval();
    }
    return FromInterval(AsInterval(a) / AsInterval(b));
}

[[nodiscard]] inline CertifiedInterval Square(const CertifiedInterval& a) noexcept {
    if (HasNaN(a))
    {
        return NaNInterval();
    }
    return FromInterval(Square(AsInterval(a)));
}

[[nodiscard]] inline CertifiedInterval PowInt(const CertifiedInterval& a, int exponent) noexcept {
    if (HasNaN(a))
    {
        return NaNInterval();
    }
    if (exponent == 0)
    {
        return CertifiedInterval(1.0, 1.0);
    }
    if (exponent < 0)
    {
        const int positive = exponent == std::numeric_limits<int>::min()
                                 ? std::numeric_limits<int>::max()
                                 : -exponent;
        if (positive % 2 == 0 && a.lo <= 0.0 && a.hi >= 0.0)
        {
            const double magnitude = std::max(-a.lo, a.hi);
            if (!(magnitude > 0.0) || !std::isfinite(magnitude))
            {
                return CertifiedInterval(magnitude > 0.0 ? 0.0
                                                         : std::numeric_limits<double>::infinity(),
                                         std::numeric_limits<double>::infinity());
            }
            const CertifiedInterval upperPower =
                PowInt(CertifiedInterval(magnitude, magnitude), positive);
            const double lower =
                std::isfinite(upperPower.hi) ? detail::RoundDown(1.0 / upperPower.hi, 2) : 0.0;
            return CertifiedInterval(lower, std::numeric_limits<double>::infinity());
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
    CertifiedInterval result(1.0, 1.0);
    CertifiedInterval base = a;
    int remaining = exponent;
    while (remaining > 0)
    {
        if ((remaining & 1) != 0)
        {
            result = result * base;
        }
        remaining >>= 1;
        if (remaining > 0)
        {
            base = Square(base);
        }
    }
    return result;
}

[[nodiscard]] inline CertifiedInterval powi(const CertifiedInterval& a, int exponent) noexcept {
    return PowInt(a, exponent);
}

[[nodiscard]] inline CertifiedInterval EncloseRealPowerCertified(const CertifiedInterval& base,
                                                                 double exponentLow,
                                                                 double exponentHigh) noexcept {
    if (std::isnan(base.lo) || std::isnan(base.hi) || base.hi < 0.0)
    {
        return NaNInterval();
    }
    const double baseLow = std::max(base.lo, 0.0);
    return FromInterval(directed_mpfr::Pow(baseLow, base.hi, exponentLow, exponentHigh));
}

[[nodiscard]] inline CertifiedInterval PowValue(const CertifiedInterval& a,
                                                double exponent) noexcept {
    if (exponent == 0.0)
    {
        return CertifiedInterval(1.0, 1.0);
    }
    if (std::floor(exponent) == exponent && std::abs(exponent) < 1024.0)
    {
        return PowInt(a, static_cast<int>(exponent));
    }
    return EncloseRealPowerCertified(a, exponent, exponent);
}

[[nodiscard]] inline CertifiedInterval powr(const CertifiedInterval& value,
                                            int numerator,
                                            int denominator) noexcept {
    if (denominator == 0)
    {
        return NaNInterval();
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
    const double down =
        exponent - std::nextafter(exponent, -std::numeric_limits<double>::infinity());
    const double delta = 0.5 * std::max(up, down);
    return EncloseRealPowerCertified(value, exponent - delta, exponent + delta);
}

[[nodiscard]] inline CertifiedInterval log(const CertifiedInterval& a) noexcept {
    if (!(a.lo > 0.0))
    {
        return NaNInterval();
    }
    return FromInterval(directed_mpfr::Log(a.lo, a.hi));
}

[[nodiscard]] inline CertifiedInterval log1p(const CertifiedInterval& a) noexcept {
    if (!(a.lo > -1.0))
    {
        return NaNInterval();
    }
    return FromInterval(directed_mpfr::Log1p(a.lo, a.hi));
}

[[nodiscard]] inline CertifiedInterval exp(const CertifiedInterval& a) noexcept {
    return FromInterval(directed_mpfr::Exp(a.lo, a.hi));
}

[[nodiscard]] inline CertifiedInterval expm1(const CertifiedInterval& a) noexcept {
    return FromInterval(directed_mpfr::Expm1(a.lo, a.hi));
}

[[nodiscard]] inline CertifiedInterval atan(const CertifiedInterval& a) noexcept {
    return FromInterval(directed_mpfr::Atan(a.lo, a.hi));
}

[[nodiscard]] inline CertifiedInterval sqrt(const CertifiedInterval& a) noexcept {
    if (a.lo < 0.0)
    {
        return NaNInterval();
    }
    return FromInterval(directed_mpfr::Sqrt(a.lo, a.hi));
}

[[nodiscard]] inline CertifiedInterval abs(const CertifiedInterval& a) noexcept {
    if (a.hi < 0.0)
    {
        return CertifiedInterval(-a.hi, -a.lo);
    }
    if (a.lo > 0.0)
    {
        return a;
    }
    return CertifiedInterval(0.0, std::max(-a.lo, a.hi));
}

/// Traits of the directed MPFR CertifiedInterval coefficient type.
/// \ingroup excgrid-kernel
template <> struct Taylor2IntervalTraits<CertifiedInterval> {
    static constexpr bool kIsInterval = true; ///< Interval-valued coefficient type.

    /// \param value Argument interval.
    /// \returns Whether value has a strictly positive lower endpoint.
    [[nodiscard]] static inline bool IsPositive(const CertifiedInterval& value) noexcept {
        return value.lo > 0.0;
    }

    /// Enclose x^t over the base and exponent rectangle with MPFR directed rounding.
    /// \param base Base interval.
    /// \param exponentLow Lower exponent endpoint.
    /// \param exponentHigh Upper exponent endpoint.
    /// \returns Enclosure of x^t.
    [[nodiscard]] static inline CertifiedInterval EncloseRealPower(const CertifiedInterval& base,
                                                                   double exponentLow,
                                                                   double exponentHigh) noexcept {
        return EncloseRealPowerCertified(base, exponentLow, exponentHigh);
    }
};

} // namespace excgrid::numeric
