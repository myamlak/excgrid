#pragma once

// Bivariate truncated Taylor arithmetic over a coefficient type T.
//
// Taylor2<T, N> represents sum_{i+j<=N} c[i,j] u^i v^j.  For T = Interval and
// inputs whose constant coefficient is an interval range, every coefficient
// encloses the corresponding partial derivative divided by (i! j!) over that
// range: the unary functions compose f(u0 + d) with f^(k) evaluated over the
// constant term's range (the prototype's "range-aware composition").

#include "excgrid/interval/interval.hpp"

#include <array>
#include <concepts>
#include <cstddef>
#include <type_traits>

namespace excgrid::numeric {

template <class T, int N>
struct Taylor2 {
    static_assert(N >= 0, "Taylor order must be non-negative");
    static constexpr std::size_t kSize = static_cast<std::size_t>((N + 1) * (N + 2) / 2);
    std::array<T, kSize> c{};

    Taylor2() noexcept = default;

    template <class U>
        requires std::convertible_to<U, T> &&
                 (!std::same_as<std::remove_cvref_t<U>, Taylor2>)
    Taylor2(const U& value) noexcept : c{} {
        c[0] = T(value);
    }

    [[nodiscard]] static constexpr std::size_t Index(int i, int j) noexcept {
        const auto degree = static_cast<std::size_t>(i + j);
        return degree * (degree + 1) / 2 + static_cast<std::size_t>(j);
    }

    [[nodiscard]] static Taylor2 Variable(const T& centre, int which) noexcept {
        Taylor2 out;
        out.c[0] = centre;
        out.c[Index(which == 0 ? 1 : 0, which == 0 ? 0 : 1)] = T(1.0);
        return out;
    }

    [[nodiscard]] Taylor2& operator+=(const Taylor2& other) noexcept {
        for (std::size_t k = 0; k < kSize; ++k)
        {
            c[k] = c[k] + other.c[k];
        }
        return *this;
    }

    [[nodiscard]] Taylor2& operator-=(const Taylor2& other) noexcept {
        for (std::size_t k = 0; k < kSize; ++k)
        {
            c[k] = c[k] - other.c[k];
        }
        return *this;
    }
};

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> operator+(const Taylor2<T, N>& a,
                                             const Taylor2<T, N>& b) noexcept {
    Taylor2<T, N> out;
    for (std::size_t k = 0; k < Taylor2<T, N>::kSize; ++k)
    {
        out.c[k] = a.c[k] + b.c[k];
    }
    return out;
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> operator-(const Taylor2<T, N>& a,
                                             const Taylor2<T, N>& b) noexcept {
    Taylor2<T, N> out;
    for (std::size_t k = 0; k < Taylor2<T, N>::kSize; ++k)
    {
        out.c[k] = a.c[k] - b.c[k];
    }
    return out;
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> operator-(const Taylor2<T, N>& a) noexcept {
    Taylor2<T, N> out;
    for (std::size_t k = 0; k < Taylor2<T, N>::kSize; ++k)
    {
        out.c[k] = -a.c[k];
    }
    return out;
}

// Truncated product, skipping coefficients below the known lowest total
// degrees of the two factors (the zero coefficients carry no information and
// skipping them is exact).
template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> MultiplyRestricted(const Taylor2<T, N>& a,
                                                      const Taylor2<T, N>& b, int minDegreeA,
                                                      int minDegreeB) noexcept {
    using Jet = Taylor2<T, N>;
    Jet out;
    const int firstDegree = minDegreeA + minDegreeB;
    for (int d = firstDegree; d <= N; ++d)
    {
        for (int j = 0; j <= d; ++j)
        {
            const int i = d - j;
            T acc(0.0);
            for (int ia = 0; ia <= i; ++ia)
            {
                for (int jb = 0; jb <= j; ++jb)
                {
                    const int degreeA = ia + jb;
                    const int degreeB = d - degreeA;
                    if (degreeA < minDegreeA || degreeB < minDegreeB)
                    {
                        continue;
                    }
                    acc = acc + a.c[Jet::Index(ia, jb)] * b.c[Jet::Index(i - ia, j - jb)];
                }
            }
            out.c[Jet::Index(i, j)] = acc;
        }
    }
    return out;
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> operator*(const Taylor2<T, N>& a,
                                             const Taylor2<T, N>& b) noexcept {
    return MultiplyRestricted(a, b, 0, 0);
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> Scale(const Taylor2<T, N>& a, const T& scalar) noexcept {
    Taylor2<T, N> out;
    for (std::size_t k = 0; k < Taylor2<T, N>::kSize; ++k)
    {
        out.c[k] = a.c[k] * scalar;
    }
    return out;
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> operator*(const Taylor2<T, N>& a, double value) noexcept {
    return Scale(a, T(value));
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> operator*(double value, const Taylor2<T, N>& a) noexcept {
    return Scale(a, T(value));
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> operator/(const Taylor2<T, N>& a, double value) noexcept {
    return Scale(a, T(1.0) / T(value));
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> operator+(const Taylor2<T, N>& a, double value) noexcept {
    Taylor2<T, N> out = a;
    out.c[0] = out.c[0] + T(value);
    return out;
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> operator+(double value, const Taylor2<T, N>& a) noexcept {
    return a + value;
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> operator-(const Taylor2<T, N>& a, double value) noexcept {
    Taylor2<T, N> out = a;
    out.c[0] = out.c[0] - T(value);
    return out;
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> operator-(double value, const Taylor2<T, N>& a) noexcept {
    Taylor2<T, N> out = -a;
    out.c[0] = out.c[0] + T(value);
    return out;
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> ComposeUnary(
    const Taylor2<T, N>& x, const std::array<T, static_cast<std::size_t>(N + 1)>& derivatives) noexcept {
    Taylor2<T, N> d = x;
    d.c[0] = T(0.0);
    Taylor2<T, N> out;
    out.c[0] = derivatives[0];
    Taylor2<T, N> power;
    power.c[0] = T(1.0);
    double factorial = 1.0;
    int minPowerDegree = 0;
    for (int k = 1; k <= N; ++k)
    {
        power = MultiplyRestricted(power, d, minPowerDegree, 1);
        minPowerDegree = k;
        factorial *= static_cast<double>(k);
        const T factor = derivatives[static_cast<std::size_t>(k)] * T(1.0 / factorial);
        for (std::size_t idx = static_cast<std::size_t>(Taylor2<T, N>::Index(k, 0));
             idx < Taylor2<T, N>::kSize; ++idx)
        {
            out.c[idx] = out.c[idx] + power.c[idx] * factor;
        }
    }
    return out;
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> Recip(const Taylor2<T, N>& x) noexcept {
    const T u = x.c[0];
    const T inv = T(1.0) / u;
    std::array<T, static_cast<std::size_t>(N + 1)> derivatives{};
    derivatives[0] = inv;
    double coefficient = 1.0;
    T power = inv;
    for (int k = 1; k <= N; ++k)
    {
        coefficient *= -static_cast<double>(k);
        power = power * inv;
        derivatives[static_cast<std::size_t>(k)] = T(coefficient) * power;
    }
    return ComposeUnary(x, derivatives);
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> operator/(const Taylor2<T, N>& a,
                                             const Taylor2<T, N>& b) noexcept {
    using Jet = Taylor2<T, N>;
    Jet out;
    const T inv = T(1.0) / b.c[0];
    for (int d = 0; d <= N; ++d)
    {
        for (int j = 0; j <= d; ++j)
        {
            const int i = d - j;
            T acc = a.c[Jet::Index(i, j)];
            for (int ia = 0; ia <= i; ++ia)
            {
                for (int jb = 0; jb <= j; ++jb)
                {
                    if (ia == 0 && jb == 0)
                    {
                        continue;
                    }
                    acc = acc - b.c[Jet::Index(ia, jb)] * out.c[Jet::Index(i - ia, j - jb)];
                }
            }
            out.c[Jet::Index(i, j)] = acc * inv;
        }
    }
    return out;
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> operator/(double value, const Taylor2<T, N>& a) noexcept {
    return Taylor2<T, N>(value) / a;
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> log(const Taylor2<T, N>& x) noexcept {
    const T u = x.c[0];
    const T inv = PowValue(u, -1.0);
    std::array<T, static_cast<std::size_t>(N + 1)> derivatives{};
    derivatives[0] = log(u);
    double factorial = 1.0;
    T power = inv;
    for (int k = 1; k <= N; ++k)
    {
        const double sign = (k % 2 == 1) ? 1.0 : -1.0;
        derivatives[static_cast<std::size_t>(k)] = T(sign * factorial) * power;
        factorial *= static_cast<double>(k);
        power = power * inv;
    }
    return ComposeUnary(x, derivatives);
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> log1p(const Taylor2<T, N>& x) noexcept {
    const T u = x.c[0];
    const T inv = PowValue(T(1.0) + u, -1.0);
    std::array<T, static_cast<std::size_t>(N + 1)> derivatives{};
    derivatives[0] = log1p(u);
    double factorial = 1.0;
    T power = inv;
    for (int k = 1; k <= N; ++k)
    {
        const double sign = (k % 2 == 1) ? 1.0 : -1.0;
        derivatives[static_cast<std::size_t>(k)] = T(sign * factorial) * power;
        factorial *= static_cast<double>(k);
        power = power * inv;
    }
    return ComposeUnary(x, derivatives);
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> exp(const Taylor2<T, N>& x) noexcept {
    const T e = exp(x.c[0]);
    std::array<T, static_cast<std::size_t>(N + 1)> derivatives{};
    for (int k = 0; k <= N; ++k)
    {
        derivatives[static_cast<std::size_t>(k)] = e;
    }
    return ComposeUnary(x, derivatives);
}

/// Composes a bivariate jet with expm1(x) = exp(x) - 1.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param x The inner jet.
/// \returns The Taylor polynomial of expm1(x(u)).
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> expm1(const Taylor2<T, N>& x) noexcept {
    const T e = exp(x.c[0]);
    std::array<T, static_cast<std::size_t>(N + 1)> derivatives{};
    derivatives[0] = expm1(x.c[0]);
    for (int k = 1; k <= N; ++k)
    {
        derivatives[static_cast<std::size_t>(k)] = e;
    }
    return ComposeUnary(x, derivatives);
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> atan(const Taylor2<T, N>& x) noexcept {
    const T u = x.c[0];
    const T inv = T(1.0) / (T(1.0) + u * u);
    std::array<T, static_cast<std::size_t>(N + 1)> derivatives{};
    derivatives[0] = atan(u);
    if (N >= 1)
    {
        derivatives[1] = inv;
    }
    for (int k = 2; k <= N; ++k)
    {
        const T first = T(2.0 * static_cast<double>(k - 1)) * u *
                        derivatives[static_cast<std::size_t>(k - 1)];
        const T second = T(static_cast<double>((k - 1) * (k - 2))) *
                         derivatives[static_cast<std::size_t>(k - 2)];
        derivatives[static_cast<std::size_t>(k)] = T(-1.0) * (first + second) * inv;
    }
    return ComposeUnary(x, derivatives);
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> PowTaylor(const Taylor2<T, N>& x, double exponent) noexcept {
    const T u = x.c[0];
    std::array<T, static_cast<std::size_t>(N + 1)> derivatives{};
    derivatives[0] = PowValue(u, exponent);
    double coefficient = 1.0;
    bool positiveBase = false;
    if constexpr (std::same_as<T, Interval>)
    {
        positiveBase = u.lo > 0.0;
    } else
    {
        positiveBase = u > 0.0;
    }
    if (positiveBase)
    {
        const T inv = PowValue(u, -1.0);
        T power = derivatives[0] * inv;
        for (int k = 1; k <= N; ++k)
        {
            coefficient *= exponent - static_cast<double>(k - 1);
            derivatives[static_cast<std::size_t>(k)] =
                coefficient == 0.0 ? T(0.0) : T(coefficient) * power;
            power = power * inv;
        }
    } else
    {
        for (int k = 1; k <= N; ++k)
        {
            coefficient *= exponent - static_cast<double>(k - 1);
            derivatives[static_cast<std::size_t>(k)] =
                coefficient == 0.0 ? T(0.0)
                                   : T(coefficient) *
                                         PowValue(u, exponent - static_cast<double>(k));
        }
    }
    return ComposeUnary(x, derivatives);
}

namespace detail {

// Compute p - k*q without signed-overflow undefined behaviour. k is a
// non-negative Taylor derivative order and the result is exact when true.
inline bool CheckedSubMul(std::int64_t p, std::int64_t k, std::int64_t q,
                          std::int64_t& out) noexcept {
    if (k < 0)
    {
        return false;
    }
    if (k != 0 && ((q > 0 && q > std::numeric_limits<std::int64_t>::max() / k) ||
                   (q < 0 && q < std::numeric_limits<std::int64_t>::min() / k)))
    {
        return false;
    }
    const std::int64_t product = k * q;
    if ((product > 0 && p < std::numeric_limits<std::int64_t>::min() + product) ||
        (product < 0 && p > std::numeric_limits<std::int64_t>::max() + product))
    {
        return false;
    }
    out = p - product;
    return true;
}

} // namespace detail

template <int N>
[[nodiscard]] inline Taylor2<Interval, N> PowTaylorRational(const Taylor2<Interval, N>& x,
                                                            std::int64_t numerator,
                                                            std::int64_t denominator) noexcept {
    if (denominator == 0)
    {
        if (detail::ActiveBackend())
        {
            detail::MarkOutOfDomain();
        }
        return Taylor2<Interval, N>(Interval(std::numeric_limits<double>::quiet_NaN()));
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
            return Taylor2<Interval, N>(Interval(std::numeric_limits<double>::quiet_NaN()));
        }
        p = -p;
        q = -q;
    }
    if (detail::ActiveBackend())
    {
        const Interval u = x.c[0];
        const auto invalidTaylor = [] {
            const double nan = std::numeric_limits<double>::quiet_NaN();
            return Taylor2<Interval, N>(Interval(nan, nan));
        };
        if (!(u.lo > 0.0) || !u.IsFinite())
        {
            detail::MarkOutOfDomain();
            return invalidTaylor();
        }
        std::array<Interval, static_cast<std::size_t>(N + 1)> derivatives{};
        derivatives[0] = numeric::powr(u, p, q);
        Interval falling(1.0);
        for (int k = 1; k <= N; ++k)
        {
            std::int64_t factorNumerator = 0;
            std::int64_t powerNumerator = 0;
            if (!detail::CheckedSubMul(p, static_cast<std::int64_t>(k - 1), q,
                                       factorNumerator) ||
                !detail::CheckedSubMul(p, static_cast<std::int64_t>(k), q, powerNumerator))
            {
                detail::MarkOutOfDomain();
                return invalidTaylor();
            }
            falling = falling * numeric::RationalInterval(factorNumerator, q);
            derivatives[static_cast<std::size_t>(k)] =
                falling * numeric::powr(u, powerNumerator, q);
        }
        return ComposeUnary(x, derivatives);
    }
    if (q == 1)
    {
        return PowTaylor(x, static_cast<double>(p));
    }
    const Interval u = x.c[0];
    const double exponent = static_cast<double>(p) / static_cast<double>(q);
    const double up = std::nextafter(exponent, std::numeric_limits<double>::infinity()) - exponent;
    const double down =
        exponent - std::nextafter(exponent, -std::numeric_limits<double>::infinity());
    const double delta = 0.5 * std::max(up, down);
    const double eLow = exponent - delta;
    const double eHigh = exponent + delta;
    std::array<Interval, static_cast<std::size_t>(N + 1)> derivatives{};
    derivatives[0] = detail::EncloseRealPower(u, eLow, eHigh);
    Interval falling(1.0);
    for (int k = 1; k <= N; ++k)
    {
        falling = falling * Interval(eLow - static_cast<double>(k - 1),
                                     eHigh - static_cast<double>(k - 1));
        const Interval power =
            detail::EncloseRealPower(u, eLow - static_cast<double>(k),
                                     eHigh - static_cast<double>(k));
        derivatives[static_cast<std::size_t>(k)] = falling * power;
    }
    return ComposeUnary(x, derivatives);
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> sqrt(const Taylor2<T, N>& x) noexcept {
    if constexpr (std::same_as<T, Interval>)
    {
        return PowTaylorRational(x, 1, 2);
    } else
    {
        return PowTaylor(x, 0.5);
    }
}

template <class T, int N>
[[nodiscard]] inline Taylor2<T, N> powr(const Taylor2<T, N>& x, std::int64_t numerator,
                                        std::int64_t denominator) noexcept {
    if constexpr (std::same_as<T, Interval>)
    {
        return PowTaylorRational(x, numerator, denominator);
    } else
    {
        return PowTaylor(x, static_cast<double>(numerator) / static_cast<double>(denominator));
    }
}

} // namespace excgrid::numeric
