#pragma once

/// \file
/// Evaluation of functionals over arrays of grid points.

#include "excgrid/vector/functionals.hpp"

#include <type_traits>

namespace excgrid::vector {
inline namespace EXCGRID_VECTOR_ABI {

/// A functional: an object with a form and a level, or a sum of such objects.
/// \ingroup excgrid-vector
template <class F>
concept Functional = requires { F::kLevel; };

/// A functional with a factor.
/// \ingroup excgrid-vector
template <Functional F> struct Scaled {
    static constexpr Level kLevel = F::kLevel; ///< What it reads.
    double factor; ///< The factor.
    F functional; ///< The functional.
};

/// The sum of two functionals.
/// \ingroup excgrid-vector
template <Functional A, Functional B> struct Sum {
    /// What it reads.
    static constexpr Level kLevel = A::kLevel < B::kLevel ? B::kLevel : A::kLevel;
    A first; ///< The first summand.
    B second; ///< The second summand.
};

/// Scales a functional.
/// \param factor The factor.
/// \param functional The functional.
/// \returns The scaled functional.
/// \ingroup excgrid-vector
template <Functional F>
EXCGRID_VECTOR_INLINE constexpr Scaled<F> operator*(double factor, F functional) noexcept {
    return {factor, functional};
}

/// Adds two functionals.
/// \param first The first summand.
/// \param second The second summand.
/// \returns The sum.
/// \ingroup excgrid-vector
template <Functional A, Functional B>
EXCGRID_VECTOR_INLINE constexpr Sum<A, B> operator+(A first, B second) noexcept {
    return {first, second};
}

/// How many quantities a point has: 1, 2 or 3 without polarisation (density, square
/// of its gradient, kinetic energy density) and 2, 5 or 7 with it (in the order of
/// excgrid::Component).
/// \param level What the functional reads.
/// \param polarized Whether the two spins may differ.
/// \returns The number of quantities.
/// \ingroup excgrid-vector
[[nodiscard]] EXCGRID_VECTOR_INLINE constexpr int QuantityCount(Level level,
                                                                bool polarized) noexcept {
    if (polarized)
    {
        return level == Level::kDensity ? 2 : level == Level::kGradient ? 5 : 7;
    }

    return 1 + static_cast<int>(level);
}

/// How many numbers one point gives: the energy density and its derivatives.
/// \param quantities The number of quantities, from QuantityCount.
/// \param order The highest order of derivatives.
/// \returns The number of columns of the output.
/// \ingroup excgrid-vector
[[nodiscard]] EXCGRID_VECTOR_INLINE constexpr int ColumnCount(int quantities, int order) noexcept {
    return detail::EntryCount(quantities, order);
}

/// The output column of a derivative.
///
/// Column 0 is the energy density; the first derivatives follow, then the second
/// ones, by i and within it by j >= i, then the third ones in the order of
/// PointThirdDerivativeTensor.
/// \param quantities The number of quantities.
/// \param i The first quantity.
/// \param j The second one, or -1.
/// \param k The third one, or -1.
/// \returns The column; the quantities may come in any order.
/// \ingroup excgrid-vector
[[nodiscard]] EXCGRID_VECTOR_INLINE constexpr int ColumnOf(int quantities,
                                                           int i,
                                                           int j = -1,
                                                           int k = -1) noexcept {
    const unsigned all = (1U << static_cast<unsigned>(quantities)) - 1U;

    if (j < 0 || k >= 0)
    {
        return detail::EntryOf(all, i, j, k);
    }

    const int low = i < j ? i : j;
    const int high = i < j ? j : i;
    return 1 + quantities + low * quantities - low * (low - 1) / 2 + (high - low);
}

/// Where the results go: one column per number, or no address for a column that is
/// not wanted.
/// \ingroup excgrid-vector
struct Columns {
    double* const* addresses; ///< One address per column; each may be nullptr.
};

/// Where the results go: one array with a fixed distance between columns.
/// \ingroup excgrid-vector
struct Block {
    double* values; ///< The first column.
    std::size_t stride; ///< The distance of two columns, at least the number of points.
};

namespace detail {

EXCGRID_VECTOR_INLINE double* ColumnAddress(const Columns& columns, int column) noexcept {
    return columns.addresses[column];
}

EXCGRID_VECTOR_INLINE double* ColumnAddress(const Block& block, int column) noexcept {
    return block.values + static_cast<std::size_t>(column) * block.stride;
}

/// Replaces the value and all derivatives by zero where the mask is set.
template <class T, int kOrder, unsigned kMask>
EXCGRID_VECTOR_INLINE void ClearWhere(typename T::Mask condition,
                                      Jet<T, kOrder, kMask>& jet) noexcept {
    for (T& entry : jet.entries)
    {
        entry = Select(condition, T(0.0), entry);
    }
}

/// Adds a scaled jet to the result.
struct AccumulateRule {
    template <int i, class R, class A, class T>
    static EXCGRID_VECTOR_INLINE auto First(const R& r, const A& a, T factor) noexcept {
        return r.template Get<i>() + factor * a.template Get<i>();
    }

    template <int i, int j, class R, class A, class T>
    static EXCGRID_VECTOR_INLINE auto Second(const R& r, const A& a, T factor) noexcept {
        return r.template Get<i, j>() + factor * a.template Get<i, j>();
    }

    template <int i, int j, int k, class R, class A, class T>
    static EXCGRID_VECTOR_INLINE auto Third(const R& r, const A& a, T factor) noexcept {
        return r.template Get<i, j, k>() + factor * a.template Get<i, j, k>();
    }
};

template <class T, int kOrder, unsigned kAll, unsigned kMask>
EXCGRID_VECTOR_INLINE void Accumulate(Jet<T, kOrder, kAll>& result,
                                      const Jet<T, kOrder, kMask>& jet,
                                      T factor) noexcept {
    result.entries[0] = result.entries[0] + factor * jet.entries[0];
    Fill<AccumulateRule>(result, jet, factor);
}

/// One pack of points without polarisation: density, gradient square, kinetic energy
/// density.
template <class T> struct ClosedShellPack {
    static constexpr bool kPolarized = false; ///< Whether the two spins may differ.
    T values[3]; ///< The quantities; those that are not read are zero.
};

/// One pack of points with polarisation, in the order of excgrid::Component.
template <class T> struct OpenShellPack {
    static constexpr bool kPolarized = true; ///< Whether the two spins may differ.
    T values[7]; ///< The quantities; those that are not read are zero.
};

/// Exchange of one spin. kRho, kSigma and kTau are the variables' bit numbers, and
/// share is the part of the total density this spin has.
template <int kOrder, int kRho, int kSigma, int kTau, class T, class F>
EXCGRID_VECTOR_INLINE auto EvaluateChannel(
    const F& functional, T rho, T sigma, T tau, double share) noexcept {
    const auto energy = [&](const auto& s, const auto& t) noexcept {
        return functional.Channel(
            Variable<kOrder, kRho>(Max(rho, T(kSmallestDensity)), share), s, t);
    };
    const auto constant = Constant<kOrder>(T(0.0));
    const auto evaluate = [&]() noexcept {
        if constexpr (F::kLevel == Level::kDensity)
        {
            return energy(constant, constant);
        } else if constexpr (F::kLevel == Level::kGradient)
        {
            return energy(Variable<kOrder, kSigma>(sigma, share * share), constant);
        } else
        {
            return energy(Variable<kOrder, kSigma>(sigma, share * share),
                          Variable<kOrder, kTau>(tau, share));
        }
    };
    auto result = evaluate();
    ClearWhere(rho < T(kSmallestDensity), result);
    return result;
}

template <class T, int kOrder, unsigned kAll, class F>
EXCGRID_VECTOR_INLINE void AddClosedShell(Jet<T, kOrder, kAll>& result,
                                          const F& functional,
                                          const ClosedShellPack<T>& point,
                                          double factor) noexcept {
    const T half(0.5);
    const T quarter(0.25);
    const T n = point.values[0];
    const T safe = Max(n, T(kSmallestDensity));

    if constexpr (F::kForm == Form::kExchange)
    {
        const auto jet = EvaluateChannel<kOrder, 0, 1, 2>(
            functional, half * n, quarter * point.values[1], half * point.values[2], 0.5);
        Accumulate(result, jet, T(2.0 * factor));
    } else if constexpr (F::kForm == Form::kTotal)
    {
        const auto one = Constant<kOrder>(T(1.0));
        const auto density = Variable<kOrder, 0>(safe);
        const auto gamma = Variable<kOrder, 1>(point.values[1]);
        const auto tau = Variable<kOrder, 2>(point.values[2]);
        const TotalPoint<false,
                         std::remove_cv_t<decltype(density)>,
                         std::remove_cv_t<decltype(one)>,
                         std::remove_cv_t<decltype(one)>,
                         std::remove_cv_t<decltype(gamma)>,
                         std::remove_cv_t<decltype(tau)>>
            total{density, one, one, gamma, tau};
        auto jet = functional.Total(total);
        ClearWhere(n < T(kSmallestDensity), jet);
        Accumulate(result, jet, T(factor));
    } else
    {
        const auto rho = Variable<kOrder, 0>(half * safe, 0.5);
        const auto sigma = Variable<kOrder, 1>(quarter * point.values[1], 0.25);
        const auto tau = Variable<kOrder, 2>(half * point.values[2], 0.5);
        using Rho = std::remove_cv_t<decltype(rho)>;
        using Sigma = std::remove_cv_t<decltype(sigma)>;
        using Tau = std::remove_cv_t<decltype(tau)>;
        const SpinPoint<false, Rho, Rho, Sigma, Sigma, Sigma, Tau, Tau> spins{
            rho, rho, sigma, sigma, sigma, tau, tau};
        auto jet = functional.Spin(spins);
        ClearWhere(n < T(kSmallestDensity), jet);
        Accumulate(result, jet, T(factor));
    }
}

template <class T, int kOrder, unsigned kAll, class F>
EXCGRID_VECTOR_INLINE void AddOpenShell(Jet<T, kOrder, kAll>& result,
                                        const F& functional,
                                        const OpenShellPack<T>& point,
                                        double factor) noexcept {
    const auto& v = point.values;

    if constexpr (F::kForm == Form::kExchange)
    {
        Accumulate(result,
                   EvaluateChannel<kOrder, 0, 2, 5>(functional, v[0], v[2], v[5], 1.0) +
                       EvaluateChannel<kOrder, 1, 4, 6>(functional, v[1], v[4], v[6], 1.0),
                   T(factor));
    } else
    {
        const T smallest(kSmallestDensity);
        const T a = Max(v[0], T(0.0));
        const T b = Max(v[1], T(0.0));
        const auto isEmpty = (a + b) < smallest;

        if constexpr (F::kForm == Form::kTotal)
        {
            const T n = Max(a + b, smallest);
            const T inverse = T(2.0) / n;
            // 1 + z and 1 - z from the densities, which keeps the digits of a small one;
            // the addend keeps the derivatives at zero finite.
            const T up = a * inverse + T(1e-16);
            const T down = b * inverse + T(1e-16);
            const auto density = Variable<kOrder, 0>(n);
            const auto onePlus = Variable<kOrder, 1>(up);
            const auto oneMinus = Variable<kOrder, 1>(down, -1.0);
            const auto gamma = Variable<kOrder, 2>(Max(v[2] + T(2.0) * v[3] + v[4], T(0.0)));
            const auto tau = Variable<kOrder, 3>(v[5] + v[6]);
            const TotalPoint<true,
                             std::remove_cv_t<decltype(density)>,
                             std::remove_cv_t<decltype(onePlus)>,
                             std::remove_cv_t<decltype(oneMinus)>,
                             std::remove_cv_t<decltype(gamma)>,
                             std::remove_cv_t<decltype(tau)>>
                total{density, onePlus, oneMinus, gamma, tau};
            auto jet = ToSpins(functional.Total(total), n, up, down);
            ClearWhere(isEmpty, jet);
            Accumulate(result, jet, T(factor));
        } else
        {
            const auto rhoA = Variable<kOrder, 0>(Max(a, smallest));
            const auto rhoB = Variable<kOrder, 1>(Max(b, smallest));
            const auto sigmaAa = Variable<kOrder, 2>(v[2]);
            const auto sigmaAb = Variable<kOrder, 3>(v[3]);
            const auto sigmaBb = Variable<kOrder, 4>(v[4]);
            const auto tauA = Variable<kOrder, 5>(v[5]);
            const auto tauB = Variable<kOrder, 6>(v[6]);
            const SpinPoint<true,
                            std::remove_cv_t<decltype(rhoA)>,
                            std::remove_cv_t<decltype(rhoB)>,
                            std::remove_cv_t<decltype(sigmaAa)>,
                            std::remove_cv_t<decltype(sigmaAb)>,
                            std::remove_cv_t<decltype(sigmaBb)>,
                            std::remove_cv_t<decltype(tauA)>,
                            std::remove_cv_t<decltype(tauB)>>
                spins{rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB};
            auto jet = functional.Spin(spins);
            ClearWhere(isEmpty, jet);
            Accumulate(result, jet, T(factor));
        }
    }
}

template <class F> inline constexpr bool kIsSum = false;

template <class A, class B> inline constexpr bool kIsSum<Sum<A, B>> = true;

template <class F> inline constexpr bool kIsScaled = false;

template <class F> inline constexpr bool kIsScaled<Scaled<F>> = true;

/// Adds a functional's jet to the result, summand by summand.
template <class R, class F, class P>
EXCGRID_VECTOR_INLINE void AddTo(R& result,
                                 const F& functional,
                                 const P& point,
                                 double factor) noexcept {
    if constexpr (kIsSum<F>)
    {
        AddTo(result, functional.first, point, factor);
        AddTo(result, functional.second, point, factor);
    } else if constexpr (kIsScaled<F>)
    {
        AddTo(result, functional.functional, point, factor * functional.factor);
    } else if constexpr (P::kPolarized)
    {
        AddOpenShell(result, functional, point, factor);
    } else
    {
        AddClosedShell(result, functional, point, factor);
    }
}

template <class T, int kOrder, bool kPolarized, class F>
using ResultOf =
    Jet<T, kOrder, (1U << static_cast<unsigned>(QuantityCount(F::kLevel, kPolarized))) - 1U>;

/// The column of an entry of the result.
template <int kQuantities> EXCGRID_VECTOR_INLINE constexpr int ColumnOfEntry(int entry) noexcept {
    const EntryLabel label = LabelOf((1U << static_cast<unsigned>(kQuantities)) - 1U, entry);
    return label.order == 2 ? ColumnOf(kQuantities, label.variables[0], label.variables[1]) : entry;
}

template <int kEntry, class T, int kOrder, unsigned kMask, class Output>
EXCGRID_VECTOR_INLINE void StoreEntry(const Jet<T, kOrder, kMask>& jet,
                                      const Output& output,
                                      std::size_t index,
                                      std::size_t count) noexcept {
    constexpr int kColumn = ColumnOfEntry<CountBits(kMask)>(kEntry);
    double* const column = ColumnAddress(output, kColumn);

    if (column == nullptr)
    {
        return;
    }

    if (count == T::kWidth)
    {
        jet.entries[kEntry].Store(column + index);
        return;
    }

    if constexpr (requires { jet.entries[kEntry].StorePartial(column + index, count); })
    {
        jet.entries[kEntry].StorePartial(column + index, count);
    } else
    {
        double rest[T::kWidth];
        jet.entries[kEntry].Store(rest);

        for (std::size_t i = 0; i < count; ++i)
        {
            column[index + i] = rest[i];
        }
    }
}

template <class T, int kOrder, unsigned kMask, class Output, int... kEntries>
EXCGRID_VECTOR_INLINE void StoreAll(const Jet<T, kOrder, kMask>& jet,
                                    const Output& output,
                                    std::size_t index,
                                    std::size_t count,
                                    std::integer_sequence<int, kEntries...> /*entries*/) noexcept {
    (StoreEntry<kEntries>(jet, output, index, count), ...);
}

/// Reads one pack, or the rest of the points; the free places repeat the last point.
template <class T>
EXCGRID_VECTOR_INLINE T LoadPoints(const double* column,
                                   std::size_t index,
                                   std::size_t count) noexcept {
    if (count == T::kWidth)
    {
        return T::Load(column + index);
    }

    double rest[T::kWidth];

    for (std::size_t i = 0; i < T::kWidth; ++i)
    {
        rest[i] = column[index + (i < count ? i : count - 1)];
    }

    return T::Load(rest);
}

template <class T, int kOrder, bool kPolarized, class F, class Output>
EXCGRID_VECTOR_INLINE void EvaluatePack(const F& functional,
                                        const double* const* inputs,
                                        const Output& output,
                                        std::size_t index,
                                        std::size_t count) noexcept {
    constexpr int kQuantities = QuantityCount(F::kLevel, kPolarized);
    std::conditional_t<kPolarized, OpenShellPack<T>, ClosedShellPack<T>> point{};

    for (int i = 0; i < kQuantities; ++i)
    {
        point.values[i] = LoadPoints<T>(inputs[i], index, count);
    }

    ResultOf<T, kOrder, kPolarized, F> result;

    for (T& entry : result.entries)
    {
        entry = T(0.0);
    }

    AddTo(result, functional, point, 1.0);
    StoreAll(result,
             output,
             index,
             count,
             std::make_integer_sequence<int, ResultOf<T, kOrder, kPolarized, F>::kEntries>{});
}

template <class T, int kOrder, bool kPolarized, class F, class Output>
EXCGRID_VECTOR_INLINE void EvaluateRange(const F& functional,
                                         const double* const* inputs,
                                         const Output& output,
                                         std::size_t count) noexcept {
    for (std::size_t index = 0; index < count; index += T::kWidth)
    {
        const std::size_t left = count - index;
        EvaluatePack<T, kOrder, kPolarized>(
            functional, inputs, output, index, left < T::kWidth ? left : T::kWidth);
    }
}

} // namespace detail

/// Evaluates a functional for a density without polarisation.
///
/// The quantities are the total density n, gamma = |grad n|^2 and the total kinetic
/// energy density tau = (1/2) sum |grad phi_i|^2, as many of them as the functional
/// reads. The results are the energy density per volume and its derivatives by
/// these quantities. Points with a density below kSmallestDensity give zero.
/// \tparam kOrder The highest order of derivatives, 0 to 3.
/// \tparam T The pack type; the default is the widest of the instruction set this
/// file is compiled for.
/// \param functional The functional.
/// \param inputs One array per quantity.
/// \param output A Block or Columns with ColumnCount(quantities, kOrder) columns.
/// \param count The number of points.
/// \ingroup excgrid-vector
template <int kOrder, class T = NativePack, Functional F, class Output>
EXCGRID_VECTOR_INLINE void EvaluateClosedShell(const F& functional,
                                               const double* const* inputs,
                                               const Output& output,
                                               std::size_t count) noexcept {
    detail::EvaluateRange<T, kOrder, false>(functional, inputs, output, count);
}

/// Evaluates a functional for a spin-polarised density.
///
/// The quantities are those of excgrid::Component in its order: both densities, the
/// three products of their gradients, both kinetic energy densities.
/// \tparam kOrder The highest order of derivatives, 0 to 3.
/// \tparam T The pack type.
/// \param functional The functional.
/// \param inputs One array per quantity.
/// \param output A Block or Columns with ColumnCount(quantities, kOrder) columns.
/// \param count The number of points.
/// \ingroup excgrid-vector
template <int kOrder, class T = NativePack, Functional F, class Output>
EXCGRID_VECTOR_INLINE void EvaluateOpenShell(const F& functional,
                                             const double* const* inputs,
                                             const Output& output,
                                             std::size_t count) noexcept {
    detail::EvaluateRange<T, kOrder, true>(functional, inputs, output, count);
}

} // namespace EXCGRID_VECTOR_ABI
} // namespace excgrid::vector
