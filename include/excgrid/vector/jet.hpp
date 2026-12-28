#pragma once

/// \file
/// Numbers that carry their derivatives.
///
/// A Jet holds a value and all its derivatives up to a given order with respect to
/// a set of variables. The set is part of the type: a quantity that depends on the
/// density only has no entries for the gradient. Products, quotients and functions
/// of jets follow the rules of differentiation exactly, so a functional written
/// once, for its value, also gives its derivatives.

#include "excgrid/vector/math.hpp"

#include <utility>

namespace excgrid::vector {
inline namespace EXCGRID_VECTOR_ABI {

namespace detail {

[[nodiscard]] EXCGRID_VECTOR_INLINE constexpr int CountBits(unsigned mask) noexcept {
    int count = 0;

    for (; mask != 0; mask >>= 1U)
    {
        count += static_cast<int>(mask & 1U);
    }

    return count;
}

/// How many derivatives of one variable set exist up to an order, the value included.
[[nodiscard]] EXCGRID_VECTOR_INLINE constexpr int EntryCount(int variables, int order) noexcept {
    int count = 1;

    if (order >= 1)
    {
        count += variables;
    }

    if (order >= 2)
    {
        count += variables * (variables + 1) / 2;
    }

    if (order >= 3)
    {
        count += variables * (variables + 1) * (variables + 2) / 6;
    }

    return count;
}

/// Which derivative an entry holds: up to three variables, given by their bit
/// numbers in ascending order.
struct EntryLabel {
    int order = 0; ///< How many derivatives are taken.
    int variables[3] = {-1, -1, -1}; ///< The variables.
};

/// The bit number of the variable at a position of a set.
[[nodiscard]] EXCGRID_VECTOR_INLINE constexpr int VariableAt(unsigned mask, int position) noexcept {
    int bit = 0;

    for (;; ++bit)
    {
        if ((mask >> static_cast<unsigned>(bit) & 1U) != 0 && position-- == 0)
        {
            return bit;
        }
    }
}

/// The position of a variable in a set.
[[nodiscard]] EXCGRID_VECTOR_INLINE constexpr int PositionOf(unsigned mask, int bit) noexcept {
    return CountBits(mask & ((1U << static_cast<unsigned>(bit)) - 1U));
}

/// The label of an entry.
[[nodiscard]] EXCGRID_VECTOR_INLINE constexpr EntryLabel LabelOf(unsigned mask,
                                                                 int entry) noexcept {
    const int count = CountBits(mask);

    if (entry == 0)
    {
        return {};
    }

    int rest = entry - 1;

    if (rest < count)
    {
        return {1, {VariableAt(mask, rest), -1, -1}};
    }

    rest -= count;

    if (rest < count * (count + 1) / 2)
    {
        int j = 0;

        while ((j + 1) * (j + 2) / 2 <= rest)
        {
            ++j;
        }

        return {2, {VariableAt(mask, rest - j * (j + 1) / 2), VariableAt(mask, j), -1}};
    }

    rest -= count * (count + 1) / 2;
    int k = 0;

    while ((k + 1) * (k + 2) * (k + 3) / 6 <= rest)
    {
        ++k;
    }

    rest -= k * (k + 1) * (k + 2) / 6;
    int j = 0;

    while ((j + 1) * (j + 2) / 2 <= rest)
    {
        ++j;
    }

    return {3,
            {VariableAt(mask, rest - j * (j + 1) / 2), VariableAt(mask, j), VariableAt(mask, k)}};
}

/// The entry of a derivative, or -1 when the set lacks one of its variables. The
/// variables may come in any order; -1 stands for none.
[[nodiscard]] EXCGRID_VECTOR_INLINE constexpr int EntryOf(unsigned mask,
                                                          int first,
                                                          int second = -1,
                                                          int third = -1) noexcept {
    const int bits[3] = {first, second, third};
    int positions[3] = {-1, -1, -1};
    int order = 0;

    for (int i = 0; i < 3; ++i)
    {
        if (bits[i] < 0)
        {
            continue;
        }

        if ((mask >> static_cast<unsigned>(bits[i]) & 1U) == 0)
        {
            return -1;
        }

        const int position = PositionOf(mask, bits[i]);
        int place = order++;

        for (; place > 0 && positions[place - 1] > position; --place)
        {
            positions[place] = positions[place - 1];
        }

        positions[place] = position;
    }

    const int count = CountBits(mask);

    if (order == 0)
    {
        return 0;
    }

    if (order == 1)
    {
        return 1 + positions[0];
    }

    if (order == 2)
    {
        return 1 + count + positions[1] * (positions[1] + 1) / 2 + positions[0];
    }

    return 1 + count + count * (count + 1) / 2 +
           positions[2] * (positions[2] + 1) * (positions[2] + 2) / 6 +
           positions[1] * (positions[1] + 1) / 2 + positions[0];
}

/// A derivative that vanishes by construction; products and sums with it cost nothing.
struct Zero {};

EXCGRID_VECTOR_INLINE Zero operator+(Zero /*a*/, Zero /*b*/) noexcept {
    return {};
}

EXCGRID_VECTOR_INLINE Zero operator-(Zero /*a*/, Zero /*b*/) noexcept {
    return {};
}

EXCGRID_VECTOR_INLINE Zero operator*(Zero /*a*/, Zero /*b*/) noexcept {
    return {};
}

template <class T> EXCGRID_VECTOR_INLINE T operator+(T a, Zero /*b*/) noexcept {
    return a;
}

template <class T> EXCGRID_VECTOR_INLINE T operator+(Zero /*a*/, T b) noexcept {
    return b;
}

template <class T> EXCGRID_VECTOR_INLINE T operator-(T a, Zero /*b*/) noexcept {
    return a;
}

template <class T> EXCGRID_VECTOR_INLINE T operator-(Zero /*a*/, T b) noexcept {
    return -b;
}

template <class T> EXCGRID_VECTOR_INLINE Zero operator*(T /*a*/, Zero /*b*/) noexcept {
    return {};
}

template <class T> EXCGRID_VECTOR_INLINE Zero operator*(Zero /*a*/, T /*b*/) noexcept {
    return {};
}

/// Turns a vanishing derivative into the number zero.
template <class T> EXCGRID_VECTOR_INLINE T Number(Zero /*zero*/) noexcept {
    return T(0.0);
}

template <class T> EXCGRID_VECTOR_INLINE T Number(T value) noexcept {
    return value;
}

} // namespace detail

/// A value with its derivatives.
/// \tparam T The pack type.
/// \tparam kOrder The highest order of derivatives, 0 to 3.
/// \tparam kMask The variables, one bit each.
/// \ingroup excgrid-vector
template <class T, int kOrder, unsigned kMask> struct Jet {
    static constexpr int kVariables = detail::CountBits(kMask); ///< The number of variables.
    static constexpr int kEntries =
        detail::EntryCount(kVariables, kOrder); ///< Value and derivatives.
    static constexpr int kHighestOrder = kOrder; ///< The highest order of derivatives.
    using Pack = T; ///< The pack type.

    /// The value, the first derivatives by variable, the second by (i <= j) at
    /// j(j+1)/2 + i, the third by (i <= j <= k) at k(k+1)(k+2)/6 + j(j+1)/2 + i.
    T entries[kEntries];

    /// \returns The value.
    [[nodiscard]] EXCGRID_VECTOR_INLINE T Value() const noexcept {
        return entries[0];
    }

    /// One derivative; zero when the jet does not depend on one of the variables.
    /// \tparam kFirst The first variable's bit number.
    /// \tparam kSecond The second one's, or -1.
    /// \tparam kThird The third one's, or -1.
    /// \returns The derivative.
    template <int kFirst, int kSecond = -1, int kThird = -1>
    [[nodiscard]] EXCGRID_VECTOR_INLINE auto Get() const noexcept {
        constexpr int kEntry = detail::EntryOf(kMask, kFirst, kSecond, kThird);

        if constexpr (kEntry < 0)
        {
            return detail::Zero{};
        } else
        {
            return entries[kEntry];
        }
    }
};

namespace detail {

template <class T, int kOrder, unsigned kMask, int kEntry, class Rule, class... Operands>
EXCGRID_VECTOR_INLINE void FillOne(Jet<T, kOrder, kMask>& result,
                                   const Operands&... operands) noexcept {
    constexpr EntryLabel kLabel = LabelOf(kMask, kEntry);

    if constexpr (kLabel.order == 1)
    {
        result.entries[kEntry] =
            Number<T>(Rule::template First<kLabel.variables[0]>(result, operands...));
    } else if constexpr (kLabel.order == 2)
    {
        result.entries[kEntry] = Number<T>(
            Rule::template Second<kLabel.variables[0], kLabel.variables[1]>(result, operands...));
    } else
    {
        result.entries[kEntry] = Number<T>(
            Rule::template Third<kLabel.variables[0], kLabel.variables[1], kLabel.variables[2]>(
                result, operands...));
    }
}

template <class Rule, class T, int kOrder, unsigned kMask, int... kIndices, class... Operands>
EXCGRID_VECTOR_INLINE void FillAll(Jet<T, kOrder, kMask>& result,
                                   std::integer_sequence<int, kIndices...> /*indices*/,
                                   const Operands&... operands) noexcept {
    (FillOne<T, kOrder, kMask, kIndices + 1, Rule>(result, operands...), ...);
}

/// Fills the derivatives of a result, in ascending order, by a rule.
template <class Rule, class T, int kOrder, unsigned kMask, class... Operands>
EXCGRID_VECTOR_INLINE void Fill(Jet<T, kOrder, kMask>& result,
                                const Operands&... operands) noexcept {
    FillAll<Rule>(result,
                  std::make_integer_sequence<int, Jet<T, kOrder, kMask>::kEntries - 1>{},
                  operands...);
}

struct SumRule {
    template <int i, class R, class A, class B>
    static EXCGRID_VECTOR_INLINE auto First(const R& /*r*/, const A& a, const B& b) noexcept {
        return a.template Get<i>() + b.template Get<i>();
    }

    template <int i, int j, class R, class A, class B>
    static EXCGRID_VECTOR_INLINE auto Second(const R& /*r*/, const A& a, const B& b) noexcept {
        return a.template Get<i, j>() + b.template Get<i, j>();
    }

    template <int i, int j, int k, class R, class A, class B>
    static EXCGRID_VECTOR_INLINE auto Third(const R& /*r*/, const A& a, const B& b) noexcept {
        return a.template Get<i, j, k>() + b.template Get<i, j, k>();
    }
};

struct DifferenceRule {
    template <int i, class R, class A, class B>
    static EXCGRID_VECTOR_INLINE auto First(const R& /*r*/, const A& a, const B& b) noexcept {
        return a.template Get<i>() - b.template Get<i>();
    }

    template <int i, int j, class R, class A, class B>
    static EXCGRID_VECTOR_INLINE auto Second(const R& /*r*/, const A& a, const B& b) noexcept {
        return a.template Get<i, j>() - b.template Get<i, j>();
    }

    template <int i, int j, int k, class R, class A, class B>
    static EXCGRID_VECTOR_INLINE auto Third(const R& /*r*/, const A& a, const B& b) noexcept {
        return a.template Get<i, j, k>() - b.template Get<i, j, k>();
    }
};

/// a_i b_j + a_j b_i, which is 2 a_i b_i for equal variables.
template <int i, int j, class A, class B>
EXCGRID_VECTOR_INLINE auto CrossTerm(const A& a, const B& b) noexcept {
    if constexpr (i == j)
    {
        using T = typename A::Pack;
        return T(2.0) * (a.template Get<i>() * b.template Get<i>());
    } else
    {
        return a.template Get<i>() * b.template Get<j>() +
               a.template Get<j>() * b.template Get<i>();
    }
}

/// a_i b_jk + a_j b_ik + a_k b_ij.
template <int i, int j, int k, class A, class B>
EXCGRID_VECTOR_INLINE auto MixedTerm(const A& a, const B& b) noexcept {
    return a.template Get<i>() * b.template Get<j, k>() +
           a.template Get<j>() * b.template Get<i, k>() +
           a.template Get<k>() * b.template Get<i, j>();
}

struct ProductRule {
    template <int i, class R, class A, class B>
    static EXCGRID_VECTOR_INLINE auto First(const R& /*r*/, const A& a, const B& b) noexcept {
        return a.Value() * b.template Get<i>() + a.template Get<i>() * b.Value();
    }

    template <int i, int j, class R, class A, class B>
    static EXCGRID_VECTOR_INLINE auto Second(const R& /*r*/, const A& a, const B& b) noexcept {
        return a.Value() * b.template Get<i, j>() + a.template Get<i, j>() * b.Value() +
               CrossTerm<i, j>(a, b);
    }

    template <int i, int j, int k, class R, class A, class B>
    static EXCGRID_VECTOR_INLINE auto Third(const R& /*r*/, const A& a, const B& b) noexcept {
        return a.Value() * b.template Get<i, j, k>() + a.template Get<i, j, k>() * b.Value() +
               (MixedTerm<i, j, k>(a, b) + MixedTerm<i, j, k>(b, a));
    }
};

/// q = a / b from a = q b: each derivative of q follows from the lower ones.
struct QuotientRule {
    template <int i, class R, class A, class B, class T>
    static EXCGRID_VECTOR_INLINE auto First(const R& q,
                                            const A& a,
                                            const B& b,
                                            T inverse) noexcept {
        return (a.template Get<i>() - q.Value() * b.template Get<i>()) * inverse;
    }

    template <int i, int j, class R, class A, class B, class T>
    static EXCGRID_VECTOR_INLINE auto Second(const R& q,
                                             const A& a,
                                             const B& b,
                                             T inverse) noexcept {
        return (a.template Get<i, j>() -
                (q.Value() * b.template Get<i, j>() + CrossTerm<i, j>(q, b))) *
               inverse;
    }

    template <int i, int j, int k, class R, class A, class B, class T>
    static EXCGRID_VECTOR_INLINE auto Third(const R& q,
                                            const A& a,
                                            const B& b,
                                            T inverse) noexcept {
        return (a.template Get<i, j, k>() -
                (q.Value() * b.template Get<i, j, k>() +
                 (MixedTerm<i, j, k>(q, b) + MixedTerm<i, j, k>(b, q)))) *
               inverse;
    }
};

/// f(u) from the derivatives of f.
struct ChainRule {
    template <int i, class R, class U, class T>
    static EXCGRID_VECTOR_INLINE auto First(const R& /*r*/,
                                            const U& u,
                                            const Derivatives<T>& f) noexcept {
        return f.first * u.template Get<i>();
    }

    template <int i, int j, class R, class U, class T>
    static EXCGRID_VECTOR_INLINE auto Second(const R& /*r*/,
                                             const U& u,
                                             const Derivatives<T>& f) noexcept {
        return f.first * u.template Get<i, j>() +
               f.second * (u.template Get<i>() * u.template Get<j>());
    }

    template <int i, int j, int k, class R, class U, class T>
    static EXCGRID_VECTOR_INLINE auto Third(const R& /*r*/,
                                            const U& u,
                                            const Derivatives<T>& f) noexcept {
        return f.first * u.template Get<i, j, k>() + f.second * MixedTerm<i, j, k>(u, u) +
               f.third * (u.template Get<i>() * u.template Get<j>() * u.template Get<k>());
    }
};

struct ScaleRule {
    template <int i, class R, class A, class T>
    static EXCGRID_VECTOR_INLINE auto First(const R& /*r*/, const A& a, T factor) noexcept {
        return factor * a.template Get<i>();
    }

    template <int i, int j, class R, class A, class T>
    static EXCGRID_VECTOR_INLINE auto Second(const R& /*r*/, const A& a, T factor) noexcept {
        return factor * a.template Get<i, j>();
    }

    template <int i, int j, int k, class R, class A, class T>
    static EXCGRID_VECTOR_INLINE auto Third(const R& /*r*/, const A& a, T factor) noexcept {
        return factor * a.template Get<i, j, k>();
    }
};

struct SelectRule {
    template <int i, class R, class M, class A, class B>
    static EXCGRID_VECTOR_INLINE auto First(const R& /*r*/,
                                            M mask,
                                            const A& a,
                                            const B& b) noexcept {
        using T = typename R::Pack;
        return Select(mask, Number<T>(a.template Get<i>()), Number<T>(b.template Get<i>()));
    }

    template <int i, int j, class R, class M, class A, class B>
    static EXCGRID_VECTOR_INLINE auto Second(const R& /*r*/,
                                             M mask,
                                             const A& a,
                                             const B& b) noexcept {
        using T = typename R::Pack;
        return Select(mask, Number<T>(a.template Get<i, j>()), Number<T>(b.template Get<i, j>()));
    }

    template <int i, int j, int k, class R, class M, class A, class B>
    static EXCGRID_VECTOR_INLINE auto Third(const R& /*r*/,
                                            M mask,
                                            const A& a,
                                            const B& b) noexcept {
        using T = typename R::Pack;
        return Select(
            mask, Number<T>(a.template Get<i, j, k>()), Number<T>(b.template Get<i, j, k>()));
    }
};

} // namespace detail

/// An independent variable.
/// \tparam kOrder The highest order of derivatives.
/// \tparam kVariable The variable's bit number.
/// \param value Its value.
/// \param slope Its first derivative; -1 describes, for example, 1 - z as a
/// function of z.
/// \returns The jet of the variable.
/// \ingroup excgrid-vector
template <int kOrder, int kVariable, class T>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, (1U << static_cast<unsigned>(kVariable))> Variable(
    T value, double slope = 1.0) noexcept {
    Jet<T, kOrder, (1U << static_cast<unsigned>(kVariable))> result;
    result.entries[0] = value;

    if constexpr (kOrder >= 1)
    {
        result.entries[1] = T(slope);
    }

    if constexpr (kOrder >= 2)
    {
        result.entries[2] = T(0.0);
    }

    if constexpr (kOrder >= 3)
    {
        result.entries[3] = T(0.0);
    }

    return result;
}

/// A quantity without derivatives.
/// \param value Its value.
/// \returns The jet of a constant.
/// \ingroup excgrid-vector
template <int kOrder, class T> EXCGRID_VECTOR_INLINE Jet<T, kOrder, 0U> Constant(T value) noexcept {
    Jet<T, kOrder, 0U> result;
    result.entries[0] = value;
    return result;
}

/// f(u) from the derivatives of f at the value of u.
/// \param u The inner function.
/// \param f The outer function's derivatives.
/// \returns The composition.
/// \ingroup excgrid-vector
template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> Compose(const Jet<T, kOrder, kMask>& u,
                                                    const Derivatives<T>& f) noexcept {
    Jet<T, kOrder, kMask> result;
    result.entries[0] = f.value;
    detail::Fill<detail::ChainRule>(result, u, f);
    return result;
}

template <class T, int kOrder, unsigned kA, unsigned kB>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kA | kB> operator+(const Jet<T, kOrder, kA>& a,
                                                        const Jet<T, kOrder, kB>& b) noexcept {
    Jet<T, kOrder, kA | kB> result;
    result.entries[0] = a.Value() + b.Value();
    detail::Fill<detail::SumRule>(result, a, b);
    return result;
}

template <class T, int kOrder, unsigned kA, unsigned kB>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kA | kB> operator-(const Jet<T, kOrder, kA>& a,
                                                        const Jet<T, kOrder, kB>& b) noexcept {
    Jet<T, kOrder, kA | kB> result;
    result.entries[0] = a.Value() - b.Value();
    detail::Fill<detail::DifferenceRule>(result, a, b);
    return result;
}

template <class T, int kOrder, unsigned kA, unsigned kB>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kA | kB> operator*(const Jet<T, kOrder, kA>& a,
                                                        const Jet<T, kOrder, kB>& b) noexcept {
    Jet<T, kOrder, kA | kB> result;
    result.entries[0] = a.Value() * b.Value();
    detail::Fill<detail::ProductRule>(result, a, b);
    return result;
}

template <class T, int kOrder, unsigned kA, unsigned kB>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kA | kB> operator/(const Jet<T, kOrder, kA>& a,
                                                        const Jet<T, kOrder, kB>& b) noexcept {
    Jet<T, kOrder, kA | kB> result;
    const T inverse = T(1.0) / b.Value();
    result.entries[0] = a.Value() * inverse;
    detail::Fill<detail::QuotientRule>(result, a, b, inverse);
    return result;
}

template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> operator*(double factor,
                                                      const Jet<T, kOrder, kMask>& a) noexcept {
    Jet<T, kOrder, kMask> result;
    const T pack(factor);
    result.entries[0] = pack * a.Value();
    detail::Fill<detail::ScaleRule>(result, a, pack);
    return result;
}

template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> operator+(double number,
                                                      Jet<T, kOrder, kMask> a) noexcept {
    a.entries[0] = T(number) + a.entries[0];
    return a;
}

template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> operator-(const Jet<T, kOrder, kMask>& a) noexcept {
    return -1.0 * a;
}

template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> operator-(double number,
                                                      const Jet<T, kOrder, kMask>& a) noexcept {
    return number + (-1.0 * a);
}

template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> operator-(Jet<T, kOrder, kMask> a,
                                                      double number) noexcept {
    a.entries[0] = a.entries[0] - T(number);
    return a;
}

/// 1 / u.
/// \param u The argument.
/// \returns The reciprocal.
/// \ingroup excgrid-vector
template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> Reciprocal(const Jet<T, kOrder, kMask>& u) noexcept {
    const T r = T(1.0) / u.Value();
    const T first = -(r * r);
    const T second = T(-2.0) * first * r;
    return Compose(u, {r, first, second, T(-3.0) * second * r});
}

/// u^2.
/// \param u The argument.
/// \returns The square.
/// \ingroup excgrid-vector
template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> Square(const Jet<T, kOrder, kMask>& u) noexcept {
    return Compose(u, {u.Value() * u.Value(), T(2.0) * u.Value(), T(2.0), T(0.0)});
}

/// u^3.
/// \param u The argument.
/// \returns The cube.
/// \ingroup excgrid-vector
template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> Cube(const Jet<T, kOrder, kMask>& u) noexcept {
    const T square = u.Value() * u.Value();
    return Compose(u, {square * u.Value(), T(3.0) * square, T(6.0) * u.Value(), T(6.0)});
}

/// The derivatives of a power, given its value.
/// \param u The base, positive.
/// \param power u^exponent.
/// \param exponent The exponent.
/// \returns The power and its derivatives by u.
/// \ingroup excgrid-vector
template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> PowerWithValue(const Jet<T, kOrder, kMask>& u,
                                                           T power,
                                                           double exponent) noexcept {
    const T inverse = T(1.0) / u.Value();
    const T first = T(exponent) * power * inverse;
    const T second = T(exponent - 1.0) * first * inverse;
    return Compose(u, {power, first, second, T(exponent - 2.0) * second * inverse});
}

/// The square root.
/// \param u The argument, positive.
/// \returns sqrt(u).
/// \ingroup excgrid-vector
template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> Sqrt(const Jet<T, kOrder, kMask>& u) noexcept {
    return PowerWithValue(u, Sqrt(u.Value()), 0.5);
}

/// The cube root.
/// \param u The argument, positive.
/// \returns u^(1/3).
/// \ingroup excgrid-vector
template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> Cbrt(const Jet<T, kOrder, kMask>& u) noexcept {
    return PowerWithValue(u, Cbrt(u.Value()), 1.0 / 3.0);
}

/// A power with any exponent, by exponential and logarithm.
/// \param u The base, positive.
/// \param exponent The exponent.
/// \returns u^exponent.
/// \ingroup excgrid-vector
template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> Power(const Jet<T, kOrder, kMask>& u,
                                                  double exponent) noexcept {
    // The logarithm of something that is not a number is a number; the zero passes it on.
    const T zero = u.Value() - u.Value();
    return PowerWithValue(u, Exp(T(exponent) * Log(u.Value()) + zero), exponent);
}

/// The exponential function.
/// \param u The argument.
/// \returns exp(u).
/// \ingroup excgrid-vector
template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> Exp(const Jet<T, kOrder, kMask>& u) noexcept {
    const T value = Exp(u.Value());
    return Compose(u, {value, value, value, value});
}

/// exp(u) - 1, accurate for small u as well.
/// \param u The argument.
/// \returns exp(u) - 1.
/// \ingroup excgrid-vector
template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> Expm1(const Jet<T, kOrder, kMask>& u) noexcept {
    const T value = Expm1(u.Value());
    const T slope = Exp(u.Value());
    return Compose(u, {value, slope, slope, slope});
}

/// The natural logarithm.
/// \param u The argument, positive.
/// \returns ln(u).
/// \ingroup excgrid-vector
template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> Log(const Jet<T, kOrder, kMask>& u) noexcept {
    const T r = T(1.0) / u.Value();
    const T second = -(r * r);
    return Compose(u, {Log(u.Value()), r, second, T(-2.0) * second * r});
}

/// ln(1 + u), accurate for small u as well.
/// \param u The argument, not negative.
/// \returns ln(1 + u).
/// \ingroup excgrid-vector
template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> Log1p(const Jet<T, kOrder, kMask>& u) noexcept {
    const T r = T(1.0) / (T(1.0) + u.Value());
    const T second = -(r * r);
    return Compose(u, {Log1p(u.Value()), r, second, T(-2.0) * second * r});
}

/// The inverse tangent.
/// \param u The argument, not negative.
/// \returns arctan(u).
/// \ingroup excgrid-vector
template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> Atan(const Jet<T, kOrder, kMask>& u) noexcept {
    const T x = u.Value();
    const T first = T(1.0) / (T(1.0) + x * x);
    const T square = first * first;
    return Compose(
        u, {Atan(x), first, T(-2.0) * x * square, (T(6.0) * x * x - T(2.0)) * square * first});
}

/// Chooses between two jets, value by value.
/// \param condition The mask.
/// \param yes Taken where the mask is set.
/// \param no Taken elsewhere.
/// \returns The chosen values and derivatives.
/// \ingroup excgrid-vector
template <class T, int kOrder, unsigned kA, unsigned kB>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kA | kB> Select(typename T::Mask condition,
                                                     const Jet<T, kOrder, kA>& yes,
                                                     const Jet<T, kOrder, kB>& no) noexcept {
    Jet<T, kOrder, kA | kB> result;
    result.entries[0] = Select(condition, yes.Value(), no.Value());
    detail::Fill<detail::SelectRule>(result, condition, yes, no);
    return result;
}

/// Raises a value to a lower limit and keeps its derivatives, so that functions
/// that are singular below the limit stay finite.
/// \param u The argument.
/// \param limit The limit.
/// \returns The limited jet.
/// \ingroup excgrid-vector
template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE Jet<T, kOrder, kMask> AtLeast(Jet<T, kOrder, kMask> u,
                                                    double limit) noexcept {
    u.entries[0] = Max(u.entries[0], T(limit));
    return u;
}

} // namespace EXCGRID_VECTOR_ABI
} // namespace excgrid::vector
