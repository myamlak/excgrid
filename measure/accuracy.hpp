#pragma once

// The rounding errors of a functional: the double precision result of the templates
// against the same templates with 32 digits.

#include "double_double.hpp"
#include "excgrid/vector.hpp"
#include "random_points.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace excgrid::measure {

/// The largest errors at a set of points, for the energy density and the derivatives of
/// order 1, 2 and 3.
///
/// The error of a derivative is multiplied by the quantities it is taken by and divided
/// by the energy density. The number says how much a relative change of the quantities
/// by one would change the energy because of the error; it has no units and does not
/// depend on the size of the density.
struct Errors {
    std::array<double, 4> largest{}; ///< By order.
};

namespace detail {

template <bool kPolarized, class T, class F>
void EvaluatePoint(const F& functional, const double* const* inputs, double* results) noexcept {
    constexpr int kOrder = 3;

    if constexpr (kPolarized)
    {
        vector::EvaluateOpenShell<kOrder, T>(functional, inputs, vector::Block{results, 1}, 1);
    } else
    {
        vector::EvaluateClosedShell<kOrder, T>(functional, inputs, vector::Block{results, 1}, 1);
    }
}

} // namespace detail

/// Measures a functional.
/// \param functional An object of excgrid/vector/functionals.hpp or an own one.
/// \param count The number of random points.
/// \param seed The seed of the points.
/// \returns The largest errors.
template <bool kPolarized, class F>
Errors MeasureErrors(const F& functional, std::size_t count, unsigned seed = 1) {
    constexpr int kQuantities = vector::QuantityCount(F::kLevel, kPolarized);
    constexpr int kColumns = vector::ColumnCount(kQuantities, 3);
    const RandomPoints points = MakeRandomPoints(count, kPolarized, seed);
    Errors errors;

    for (std::size_t p = 0; p < count; ++p)
    {
        std::array<const double*, kMostQuantities> inputs{};
        std::array<double, kMostQuantities> size{};

        for (int q = 0; q < kQuantities; ++q)
        {
            inputs[q] = points.addresses[q] + p;
            size[q] = std::abs(*inputs[q]);
        }

        if (kPolarized && kQuantities > 2)
        {
            size[3] = std::sqrt(size[2] * size[4]);
        }

        std::array<double, kColumns> value{};
        std::array<double, kColumns> reference{};
        detail::EvaluatePoint<kPolarized, vector::ScalarPack>(
            functional, inputs.data(), value.data());
        detail::EvaluatePoint<kPolarized, DoubleDouble>(
            functional, inputs.data(), reference.data());
        const auto add = [&](int order, int column, double weight) {
            const double error =
                std::abs((value[column] - reference[column]) * weight / reference[0]);
            errors.largest[order] = std::max(errors.largest[order], error);
        };
        add(0, 0, 1.0);

        for (int i = 0; i < kQuantities; ++i)
        {
            add(1, vector::ColumnOf(kQuantities, i), size[i]);

            for (int j = i; j < kQuantities; ++j)
            {
                add(2, vector::ColumnOf(kQuantities, i, j), size[i] * size[j]);

                for (int k = j; k < kQuantities; ++k)
                {
                    add(3, vector::ColumnOf(kQuantities, i, j, k), size[i] * size[j] * size[k]);
                }
            }
        }
    }

    return errors;
}

} // namespace excgrid::measure
