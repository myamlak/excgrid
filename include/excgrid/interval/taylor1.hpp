#pragma once

// Univariate truncated Taylor arithmetic over a coefficient type T.
//
// Taylor1<T, N> represents sum_{k=0}^N c[k] u^k.  For T = Interval and an
// input whose constant coefficient is an interval range, every coefficient
// encloses the corresponding derivative divided by k! over that range: the
// unary functions compose f(u0 + d) with f^(k) evaluated over the constant
// term's range (the same range-aware composition as Taylor2).
//
// The path-conditioned remainder evaluates a scalar path h(t) = F(rho + t D,
// sigma + 2 t X + t^2 Y) with this jet so that the common parameter t is
// carried through both density arguments before any interval range is taken.
//
// The admissible direction domain is the coupled geometric set: X and Y come
// from a gradient change vector delta g with norm <= b, so X^2 <= g^2 Y.
// Independent component boxes are conservative outer enclosures of that set.

#include "excgrid/interval/interval.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <limits>
#include <type_traits>

namespace excgrid::numeric {

/// Univariate truncated Taylor polynomial of degree N over coefficient type T.
/// \tparam T Coefficient type (for example Interval or double).
/// \tparam N Maximum polynomial degree.
/// \ingroup excgrid-kernel
template <class T, int N>
struct Taylor1 {
    static_assert(N >= 0, "Taylor order must be non-negative");
    static constexpr std::size_t kSize = static_cast<std::size_t>(N + 1); ///< Number of stored coefficients.
    std::array<T, kSize> c{}; ///< Coefficients c[k] of the monomials u^k.

    /// Constructs the zero polynomial.
    Taylor1() noexcept = default;

    /// Constructs a constant polynomial from a convertible value.
    /// \tparam U A type convertible to T.
    /// \param value The constant coefficient.
    template <class U>
        requires std::convertible_to<U, T> &&
                 (!std::same_as<std::remove_cvref_t<U>, Taylor1>)
    Taylor1(const U& value) noexcept : c{} {
        c[0] = T(value);
    }

    /// Constructs the linear variable u with constant coefficient \p centre.
    /// \param centre The constant term of the variable.
    /// \returns The jet (centre, 1, 0, ...).
    [[nodiscard]] static Taylor1 Variable(const T& centre) noexcept {
        Taylor1 out;
        out.c[0] = centre;
        if constexpr (N >= 1)
        {
            out.c[1] = T(1.0);
        }
        return out;
    }

    /// Adds another Taylor polynomial coefficientwise.
    /// \param other The jet to add.
    /// \returns This jet after addition.
    [[nodiscard]] Taylor1& operator+=(const Taylor1& other) noexcept {
        for (std::size_t k = 0; k < kSize; ++k)
        {
            c[k] = c[k] + other.c[k];
        }
        return *this;
    }

    /// Subtracts another Taylor polynomial coefficientwise.
    /// \param other The jet to subtract.
    /// \returns This jet after subtraction.
    [[nodiscard]] Taylor1& operator-=(const Taylor1& other) noexcept {
        for (std::size_t k = 0; k < kSize; ++k)
        {
            c[k] = c[k] - other.c[k];
        }
        return *this;
    }
};

/// Adds two univariate Taylor polynomials coefficientwise.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param a Left summand.
/// \param b Right summand.
/// \returns The coefficientwise sum.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> operator+(const Taylor1<T, N>& a,
                                             const Taylor1<T, N>& b) noexcept {
    Taylor1<T, N> out;
    for (std::size_t k = 0; k < Taylor1<T, N>::kSize; ++k)
    {
        out.c[k] = a.c[k] + b.c[k];
    }
    return out;
}

/// Subtracts one univariate Taylor polynomial from another.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param a Minuend.
/// \param b Subtrahend.
/// \returns The coefficientwise difference.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> operator-(const Taylor1<T, N>& a,
                                             const Taylor1<T, N>& b) noexcept {
    Taylor1<T, N> out;
    for (std::size_t k = 0; k < Taylor1<T, N>::kSize; ++k)
    {
        out.c[k] = a.c[k] - b.c[k];
    }
    return out;
}

/// Negates a univariate Taylor polynomial coefficientwise.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param a The jet to negate.
/// \returns The coefficientwise negation.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> operator-(const Taylor1<T, N>& a) noexcept {
    Taylor1<T, N> out;
    for (std::size_t k = 0; k < Taylor1<T, N>::kSize; ++k)
    {
        out.c[k] = -a.c[k];
    }
    return out;
}

// Truncated product, skipping coefficients below the known lowest degrees of
// the two factors (the zero coefficients carry no information and skipping
// them is exact).
/// Truncated product skipping coefficients below known lowest degrees.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param a First factor.
/// \param b Second factor.
/// \param minDegreeA Known lowest nonzero degree of \p a.
/// \param minDegreeB Known lowest nonzero degree of \p b.
/// \returns The product truncated at degree N.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> MultiplyRestricted(const Taylor1<T, N>& a,
                                                      const Taylor1<T, N>& b, int minDegreeA,
                                                      int minDegreeB) noexcept {
    using Jet = Taylor1<T, N>;
    Jet out;
    const int firstDegree = minDegreeA + minDegreeB;
    for (int degree = firstDegree; degree <= N; ++degree)
    {
        T acc(0.0);
        for (int ia = 0; ia <= degree; ++ia)
        {
            const int ib = degree - ia;
            if (ia < minDegreeA || ib < minDegreeB)
            {
                continue;
            }
            acc = acc + a.c[static_cast<std::size_t>(ia)] * b.c[static_cast<std::size_t>(ib)];
        }
        out.c[static_cast<std::size_t>(degree)] = acc;
    }
    return out;
}

/// Multiplies two univariate Taylor polynomials, truncated at degree N.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param a Left factor.
/// \param b Right factor.
/// \returns The truncated product.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> operator*(const Taylor1<T, N>& a,
                                             const Taylor1<T, N>& b) noexcept {
    return MultiplyRestricted(a, b, 0, 0);
}

/// Scales every coefficient of a Taylor polynomial by a coefficient value.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param a The jet to scale.
/// \param scalar The multiplicative scalar.
/// \returns The scaled jet.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> Scale(const Taylor1<T, N>& a, const T& scalar) noexcept {
    Taylor1<T, N> out;
    for (std::size_t k = 0; k < Taylor1<T, N>::kSize; ++k)
    {
        out.c[k] = a.c[k] * scalar;
    }
    return out;
}

/// Scales a Taylor polynomial by a double value.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param a The jet to scale.
/// \param value The scalar multiplier.
/// \returns The scaled jet.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> operator*(const Taylor1<T, N>& a, double value) noexcept {
    return Scale(a, T(value));
}

/// Scales a Taylor polynomial by a double value on the left.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param value The scalar multiplier.
/// \param a The jet to scale.
/// \returns The scaled jet.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> operator*(double value, const Taylor1<T, N>& a) noexcept {
    return Scale(a, T(value));
}

/// Divides every coefficient of a Taylor polynomial by a double value.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param a The numerator jet.
/// \param value The nonzero scalar denominator.
/// \returns The scaled jet.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> operator/(const Taylor1<T, N>& a, double value) noexcept {
    return Scale(a, T(1.0) / T(value));
}

/// Adds a constant to the zeroth coefficient of a Taylor polynomial.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param a The jet.
/// \param value The constant term to add.
/// \returns The shifted jet.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> operator+(const Taylor1<T, N>& a, double value) noexcept {
    Taylor1<T, N> out = a;
    out.c[0] = out.c[0] + T(value);
    return out;
}

/// Adds a constant on the left of a Taylor polynomial.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param value The constant term to add.
/// \param a The jet.
/// \returns The shifted jet.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> operator+(double value, const Taylor1<T, N>& a) noexcept {
    return a + value;
}

/// Subtracts a constant from the zeroth coefficient of a Taylor polynomial.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param a The jet.
/// \param value The constant term to subtract.
/// \returns The shifted jet.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> operator-(const Taylor1<T, N>& a, double value) noexcept {
    Taylor1<T, N> out = a;
    out.c[0] = out.c[0] - T(value);
    return out;
}

/// Subtracts a Taylor polynomial from a constant.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param value The constant minuend.
/// \param a The jet subtrahend.
/// \returns The shifted negated jet plus \p value.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> operator-(double value, const Taylor1<T, N>& a) noexcept {
    Taylor1<T, N> out = -a;
    out.c[0] = out.c[0] + T(value);
    return out;
}

/// Composes a univariate jet with a scalar function given by derivatives.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param x The inner jet whose constant term is the expansion range.
/// \param derivatives f^(k) evaluated over x.c[0], for k = 0..N.
/// \returns The composed Taylor polynomial of f(x(u)).
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> ComposeUnary(
    const Taylor1<T, N>& x,
    const std::array<T, static_cast<std::size_t>(N + 1)>& derivatives) noexcept {
    Taylor1<T, N> d = x;
    d.c[0] = T(0.0);
    Taylor1<T, N> out;
    out.c[0] = derivatives[0];
    Taylor1<T, N> power;
    power.c[0] = T(1.0);
    double factorial = 1.0;
    int minPowerDegree = 0;
    for (int k = 1; k <= N; ++k)
    {
        power = MultiplyRestricted(power, d, minPowerDegree, 1);
        minPowerDegree = k;
        factorial *= static_cast<double>(k);
        const T factor = derivatives[static_cast<std::size_t>(k)] * T(1.0 / factorial);
        for (int degree = k; degree <= N; ++degree)
        {
            const auto index = static_cast<std::size_t>(degree);
            out.c[index] = out.c[index] + power.c[index] * factor;
        }
    }
    return out;
}

/// Returns the reciprocal 1 / x of a univariate Taylor polynomial.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param x The jet to invert (x.c[0] must not contain zero).
/// \returns The truncated reciprocal jet.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> Recip(const Taylor1<T, N>& x) noexcept {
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

/// Divides one univariate Taylor polynomial by another.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param a Numerator jet.
/// \param b Denominator jet (b.c[0] must not contain zero).
/// \returns The truncated quotient jet.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> operator/(const Taylor1<T, N>& a,
                                             const Taylor1<T, N>& b) noexcept {
    using Jet = Taylor1<T, N>;
    Jet out;
    const T inv = T(1.0) / b.c[0];
    for (int degree = 0; degree <= N; ++degree)
    {
        T acc = a.c[static_cast<std::size_t>(degree)];
        for (int ia = 1; ia <= degree; ++ia)
        {
            acc = acc - b.c[static_cast<std::size_t>(ia)] *
                            out.c[static_cast<std::size_t>(degree - ia)];
        }
        out.c[static_cast<std::size_t>(degree)] = acc * inv;
    }
    return out;
}

/// Divides a scalar by a univariate Taylor polynomial.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param value The scalar numerator.
/// \param a Denominator jet (a.c[0] must not contain zero).
/// \returns The truncated quotient jet.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> operator/(double value, const Taylor1<T, N>& a) noexcept {
    return Taylor1<T, N>(value) / a;
}

/// Composes a univariate jet with the natural logarithm.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param x Positive-base jet.
/// \returns The Taylor polynomial of log(x(u)).
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> log(const Taylor1<T, N>& x) noexcept {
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

/// Composes a univariate jet with log(1 + x).
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param x Jet with 1 + x.c[0] bounded away from zero.
/// \returns The Taylor polynomial of log1p(x(u)).
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> log1p(const Taylor1<T, N>& x) noexcept {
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

/// Composes a univariate jet with the exponential function.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param x The inner jet.
/// \returns The Taylor polynomial of exp(x(u)).
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> exp(const Taylor1<T, N>& x) noexcept {
    const T e = exp(x.c[0]);
    std::array<T, static_cast<std::size_t>(N + 1)> derivatives{};
    for (int k = 0; k <= N; ++k)
    {
        derivatives[static_cast<std::size_t>(k)] = e;
    }
    return ComposeUnary(x, derivatives);
}

/// Composes a univariate jet with expm1(x) = exp(x) - 1.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param x The inner jet.
/// \returns The Taylor polynomial of expm1(x(u)).
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> expm1(const Taylor1<T, N>& x) noexcept {
    const T e = exp(x.c[0]);
    std::array<T, static_cast<std::size_t>(N + 1)> derivatives{};
    derivatives[0] = expm1(x.c[0]);
    for (int k = 1; k <= N; ++k)
    {
        derivatives[static_cast<std::size_t>(k)] = e;
    }
    return ComposeUnary(x, derivatives);
}

/// Composes a univariate jet with the arctangent function.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param x The inner jet.
/// \returns The Taylor polynomial of atan(x(u)).
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> atan(const Taylor1<T, N>& x) noexcept {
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

/// Composes a univariate jet with a real power x^exponent.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param x The base jet.
/// \param exponent The real exponent.
/// \returns The Taylor polynomial of x(u)^exponent.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> PowTaylor(const Taylor1<T, N>& x, double exponent) noexcept {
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

/// Composes an interval jet with a rational power x^(numerator/denominator).
/// The exponent is widened to enclose the real quotient and the falling
/// derivatives are enclosed over that widened exponent range.
/// \tparam N Polynomial degree.
/// \param x The base jet (positive base for non-integer exponents).
/// \param numerator The exponent numerator.
/// \param denominator The nonzero exponent denominator.
/// \returns The enclosed Taylor polynomial.
/// \ingroup excgrid-kernel
template <int N>
[[nodiscard]] inline Taylor1<Interval, N> PowTaylorRational(const Taylor1<Interval, N>& x,
                                                            int numerator,
                                                            int denominator) noexcept {
    if (denominator == 0)
    {
        return Taylor1<Interval, N>(Interval(std::numeric_limits<double>::quiet_NaN()));
    }
    if (denominator < 0)
    {
        numerator = -numerator;
        denominator = -denominator;
    }
    if (denominator == 1)
    {
        return PowTaylor(x, static_cast<double>(numerator));
    }
    const Interval u = x.c[0];
    const double exponent = static_cast<double>(numerator) / static_cast<double>(denominator);
    const double up = std::nextafter(exponent, std::numeric_limits<double>::infinity()) - exponent;
    const double down = exponent - std::nextafter(exponent, -std::numeric_limits<double>::infinity());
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
            detail::EncloseRealPower(u, eLow - static_cast<double>(k), eHigh - static_cast<double>(k));
        derivatives[static_cast<std::size_t>(k)] = falling * power;
    }
    return ComposeUnary(x, derivatives);
}

/// Enclosure of the exact Taylor-Lagrange weight
/// (1 - tLow)^N - (1 - tHigh)^N on a segment [tLow, tHigh] of [0, 1].
/// \tparam N Taylor-Lagrange order.
/// \param tLow Segment lower endpoint in [0, 1].
/// \param tHigh Segment upper endpoint in [0, 1].
/// \returns The non-negative weight enclosure.
/// \ingroup excgrid-kernel
template <int N>
[[nodiscard]] inline Interval TaylorLagrangeWeight(double tLow, double tHigh) noexcept {
    const Interval one(1.0);
    const Interval upper = PowInt(one - Interval(tLow), N);
    const Interval lower = PowInt(one - Interval(tHigh), N);
    Interval weight = upper - lower;
    // The exact weight is non-negative; replacing an outward-rounded negative
    // lower endpoint by zero stays an enclosure.
    weight.lo = std::max(weight.lo, 0.0);
    return weight;
}

/// Composes a univariate jet with the square root.
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param x Non-negative-base jet.
/// \returns The Taylor polynomial of sqrt(x(u)).
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> sqrt(const Taylor1<T, N>& x) noexcept {
    return PowTaylor(x, 0.5);
}

/// Composes a univariate jet with the rational power x^(numerator/denominator).
/// \tparam T Coefficient type.
/// \tparam N Polynomial degree.
/// \param x The base jet.
/// \param numerator The exponent numerator.
/// \param denominator The nonzero exponent denominator.
/// \returns The Taylor polynomial of the rational power.
/// \ingroup excgrid-kernel
template <class T, int N>
[[nodiscard]] inline Taylor1<T, N> powr(const Taylor1<T, N>& x, int numerator,
                                        int denominator) noexcept {
    if constexpr (std::same_as<T, Interval>)
    {
        return PowTaylorRational<N>(x, numerator, denominator);
    } else
    {
        return PowTaylor(x, static_cast<double>(numerator) / static_cast<double>(denominator));
    }
}

} // namespace excgrid::numeric
