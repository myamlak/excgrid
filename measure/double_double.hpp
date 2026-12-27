#pragma once

// Numbers of about 32 digits, as sums of two doubles, with the functions that the
// functional templates call. A functional evaluated with this type is the reference for
// its rounding errors in double precision: the templates and all constants are the same.
//
// The arithmetic is that of Dekker, Numer. Math. 18, 224 (1971), and Hida, Li and Bailey,
// Proc. 15th IEEE Symposium on Computer Arithmetic (2001), without fused multiply-add.

#include "excgrid/vector.hpp"

#include <cmath>
#include <cstddef>

// Nothing here is inlined by force, for a short compilation.
#if !defined(EXCGRID_VECTOR_PLAIN_INLINE)
#error "Define EXCGRID_VECTOR_PLAIN_INLINE for the files that measure the accuracy."
#endif

#if defined(_MSC_VER) && !defined(__clang__)
#define EXCGRID_MEASURE_CALL __declspec(noinline) inline
#else
#define EXCGRID_MEASURE_CALL __attribute__((noinline)) inline
#endif

namespace excgrid::measure {

/// An unevaluated sum high + low with |low| at most half a unit in the last place of high.
struct DoubleDouble {
    static constexpr std::size_t kWidth = 1; ///< Values per pack.
    using Mask = bool; ///< Result of a comparison.

    double high = 0.0; ///< The leading part.
    double low = 0.0; ///< The rest.

    DoubleDouble() = default;

    DoubleDouble(double number) noexcept : high(number) {}

    DoubleDouble(double first, double second) noexcept : high(first), low(second) {}

    static DoubleDouble Load(const double* from) noexcept {
        return *from;
    }

    void Store(double* to) const noexcept {
        *to = high;
    }
};

namespace detail {

/// a + b for |a| >= |b|.
inline DoubleDouble QuickSum(double a, double b) noexcept {
    const double sum = a + b;
    return {sum, b - (sum - a)};
}

inline DoubleDouble Sum(double a, double b) noexcept {
    const double sum = a + b;
    const double part = sum - a;
    return {sum, (a - (sum - part)) + (b - part)};
}

inline DoubleDouble Product(double a, double b) noexcept {
    const auto split = [](double x) {
        const double t = 134217729.0 * x;
        const double high = t - (t - x);
        return DoubleDouble{high, x - high};
    };
    const double product = a * b;
    const DoubleDouble x = split(a);
    const DoubleDouble y = split(b);
    return {product,
            ((x.high * y.high - product) + x.high * y.low + x.low * y.high) + x.low * y.low};
}

} // namespace detail

inline DoubleDouble operator-(DoubleDouble a) noexcept {
    return {-a.high, -a.low};
}

EXCGRID_MEASURE_CALL DoubleDouble operator+(DoubleDouble a, DoubleDouble b) noexcept {
    DoubleDouble s = detail::Sum(a.high, b.high);
    const DoubleDouble t = detail::Sum(a.low, b.low);
    s = detail::QuickSum(s.high, s.low + t.high);
    return detail::QuickSum(s.high, s.low + t.low);
}

EXCGRID_MEASURE_CALL DoubleDouble operator-(DoubleDouble a, DoubleDouble b) noexcept {
    return a + (-b);
}

EXCGRID_MEASURE_CALL DoubleDouble operator*(DoubleDouble a, DoubleDouble b) noexcept {
    const DoubleDouble p = detail::Product(a.high, b.high);
    return detail::QuickSum(p.high, p.low + (a.high * b.low + a.low * b.high));
}

EXCGRID_MEASURE_CALL DoubleDouble operator/(DoubleDouble a, DoubleDouble b) noexcept {
    const double q1 = a.high / b.high;
    DoubleDouble rest = a - b * q1;
    const double q2 = rest.high / b.high;
    rest = rest - b * q2;
    const double q3 = rest.high / b.high;
    return detail::QuickSum(q1, q2) + q3;
}

inline bool operator<(DoubleDouble a, DoubleDouble b) noexcept {
    return a.high < b.high || (a.high == b.high && a.low < b.low);
}

inline DoubleDouble Select(bool condition, DoubleDouble yes, DoubleDouble no) noexcept {
    return condition ? yes : no;
}

inline DoubleDouble Abs(DoubleDouble a) noexcept {
    return a.high < 0.0 ? -a : a;
}

EXCGRID_MEASURE_CALL DoubleDouble Sqrt(DoubleDouble a) noexcept {
    if (a.high == 0.0)
    {
        return a;
    }

    const double root = std::sqrt(a.high);
    return detail::QuickSum(root, (a - detail::Product(root, root)).high / (2.0 * root));
}

/// exp(x) = scale (1 + value).
struct ReducedExponential {
    double scale; ///< A power of two.
    DoubleDouble value; ///< Between -0.3 and 0.42.
};

inline ReducedExponential ReduceExponential(DoubleDouble x) noexcept {
    const DoubleDouble ln2{6.931471805599452862e-01, 2.319046813846299558e-17};
    constexpr int kHalvings = 9;
    const double k = std::floor(x.high / ln2.high + 0.5);
    const DoubleDouble r = (x - ln2 * k) * std::ldexp(1.0, -kHalvings);

    // exp(r) - 1 by its series, then nine times (e + 1)^2 - 1 = 2 e + e^2.
    DoubleDouble term = r;
    DoubleDouble value = r;

    for (int n = 2; n < 12; ++n)
    {
        term = term * r / static_cast<double>(n);
        value = value + term;
    }

    for (int i = 0; i < kHalvings; ++i)
    {
        value = value * 2.0 + value * value;
    }

    return {std::ldexp(1.0, static_cast<int>(k)), value};
}

/// exp(x) - 1.
EXCGRID_MEASURE_CALL DoubleDouble Expm1(DoubleDouble x) noexcept {
    const auto [scale, value] = ReduceExponential(x);
    return value * scale + (DoubleDouble(scale) - 1.0);
}

EXCGRID_MEASURE_CALL DoubleDouble Exp(DoubleDouble x) noexcept {
    if (x.high < -700.0)
    {
        return 0.0;
    }

    const auto [scale, value] = ReduceExponential(x);
    return (value + 1.0) * scale;
}

EXCGRID_MEASURE_CALL DoubleDouble Log(DoubleDouble x) noexcept {
    // Halley's step triples the digits of the double value.
    const DoubleDouble start = std::log(x.high);
    const DoubleDouble e = Exp(start);
    return start + ((x - e) / (x + e)) * 2.0;
}

EXCGRID_MEASURE_CALL DoubleDouble Log1p(DoubleDouble x) noexcept {
    if (std::abs(x.high) > 1e-3)
    {
        return Log(x + 1.0);
    }

    // 2 artanh(t) with t = x / (2 + x).
    const DoubleDouble t = x / (x + 2.0);
    const DoubleDouble square = t * t;
    DoubleDouble sum = 0.0;

    for (int n = 13; n >= 1; n -= 2)
    {
        sum = sum * square + DoubleDouble(1.0) / static_cast<double>(n);
    }

    return t * sum * 2.0;
}

EXCGRID_MEASURE_CALL DoubleDouble Cbrt(DoubleDouble x) noexcept {
    if (x.high == 0.0)
    {
        return x;
    }

    const DoubleDouble y = std::cbrt(x.high);
    return y + (x - y * y * y) / (y * y * 3.0);
}

EXCGRID_MEASURE_CALL DoubleDouble Atan(DoubleDouble x) noexcept {
    // atan(x) = 2 atan(x / (1 + sqrt(1 + x^2))), four times, then the series.
    constexpr int kHalvings = 4;

    for (int i = 0; i < kHalvings; ++i)
    {
        x = x / (Sqrt(x * x + 1.0) + 1.0);
    }

    const DoubleDouble square = x * x;
    DoubleDouble sum = 0.0;

    for (int n = 31; n >= 1; n -= 2)
    {
        sum = DoubleDouble(1.0) / static_cast<double>(n) - sum * square;
    }

    return x * sum * std::ldexp(1.0, kHalvings);
}

/// arsinh(sqrt(u)) / sqrt(u) and its derivatives.
EXCGRID_MEASURE_CALL vector::Derivatives<DoubleDouble> ArsinhRatio(DoubleDouble u) noexcept {
    vector::Derivatives<DoubleDouble> result;

    if (u.high < 0.05)
    {
        // The Taylor series; its coefficients are (-1)^n (2n - 1)!! / ((2n)!! (2n + 1)).
        DoubleDouble power[4] = {1.0, 1.0, 1.0, 1.0}; // u^(n - k).
        DoubleDouble factor = 1.0;
        result = {0.0, 0.0, 0.0, 0.0};
        DoubleDouble* const entries[4] = {
            &result.value, &result.first, &result.second, &result.third};

        for (int n = 0; n < 30; ++n)
        {
            const DoubleDouble coefficient = factor / (2.0 * n + 1.0);
            double falling = 1.0;

            for (int k = 0; k < 4 && k <= n; ++k)
            {
                *entries[k] = *entries[k] + coefficient * power[k] * falling;
                power[k] = power[k] * u;
                falling *= n - k;
            }

            factor = -factor * (2.0 * n + 1.0) / (2.0 * n + 2.0);
        }

        return result;
    }

    // 2 u g' + g = (1 + u)^(-1/2), and the derivatives of this equation.
    const DoubleDouble root = Sqrt(u);
    const DoubleDouble inverse = DoubleDouble(1.0) / (u + 1.0);
    const DoubleDouble inverseRoot = Sqrt(inverse);
    const DoubleDouble twice = u * 2.0;
    result.value = Log(root + Sqrt(u + 1.0)) / root;
    result.first = (inverseRoot - result.value) / twice;
    result.second = (inverseRoot * inverse * -0.5 - result.first * 3.0) / twice;
    result.third = (inverseRoot * inverse * inverse * 0.75 - result.second * 5.0) / twice;
    return result;
}

/// The attenuation a^2 F(a) of short-range exchange and its derivatives.
EXCGRID_MEASURE_CALL vector::Derivatives<DoubleDouble> ShortRangeAttenuation(
    DoubleDouble a) noexcept {
    vector::Derivatives<DoubleDouble> result{0.0, 0.0, 0.0, 0.0};
    DoubleDouble* const entries[4] = {&result.value, &result.first, &result.second, &result.third};

    if (!(a.high < 0.5))
    {
        // a^2 F(a) = sum over n >= 0 of c_n (2a)^(-2n), with
        // 4 c_n = (-1)^n 2 / ((n+1)! (n+2) (n+3) (2n+3)).
        const DoubleDouble square = DoubleDouble(0.25) / (a * a);
        DoubleDouble power = 1.0;
        double factorial = 1.0;

        for (int n = 0; n < 34; ++n)
        {
            factorial *= n + 1.0;
            DoubleDouble term = power * 0.5 / factorial / ((n + 2.0) * (n + 3.0) * (2.0 * n + 3.0));

            for (int k = 0; k < 4; ++k)
            {
                *entries[k] = *entries[k] + term;
                term = term * (-(2.0 * n + k)) / a;
            }

            power = -power * square;
        }

        return result;
    }

    // F(a) = 1 - (8/3) a g(a), g = sqrt(pi) erf(b) + (2a - 4a^3) exp(-b^2) - 3a + 4a^3,
    // b = 1/(2a).
    const DoubleDouble b = DoubleDouble(0.5) / a;
    const DoubleDouble decay = Exp(-(b * b));
    const DoubleDouble rootPi{1.7724538509055161039, -7.6665864998257986868e-17};
    DoubleDouble erf = 1.0; // sqrt(pi) erf(b) / sqrt(pi); 1 to 32 digits for b > 9.

    if (b.high < 9.0)
    {
        // erf(b) = (2 / sqrt(pi)) exp(-b^2) sum of 2^n b^(2n+1) / (2n+1)!!.
        DoubleDouble term = b;
        DoubleDouble sum = b;

        for (int n = 1; term.high > 1e-34 * sum.high; ++n)
        {
            term = term * (b * b) * 2.0 / (2.0 * n + 1.0);
            sum = sum + term;
        }

        erf = sum * decay * 2.0 / rootPi;
    }

    const DoubleDouble a2 = a * a;
    const DoubleDouble a3 = a2 * a;
    const DoubleDouble rest = DoubleDouble(1.0) - decay;
    const DoubleDouble g = rootPi * erf + a * decay * 2.0 - a * 3.0 + a3 * rest * 4.0;
    const DoubleDouble g1 = a2 * rest * 12.0 - 3.0;
    const DoubleDouble g2 = a * rest * 24.0 - decay * 6.0 / a;
    const DoubleDouble g3 = rest * 24.0 - decay / a2 * (DoubleDouble(3.0) / a2 + 6.0);
    const DoubleDouble scale = DoubleDouble(-8.0) / 3.0;
    result.value = a2 + scale * a3 * g;
    result.first = a * 2.0 + scale * (a2 * g * 3.0 + a3 * g1);
    result.second = scale * (a * g * 6.0 + a2 * g1 * 6.0 + a3 * g2) + 2.0;
    result.third = scale * (g * 6.0 + a * g1 * 18.0 + a2 * g2 * 9.0 + a3 * g3);
    return result;
}

} // namespace excgrid::measure
