#pragma once

// The weighted sums behind the functional names, as plain data: the registry and the
// GPU code read them. The data come from the objects in excgrid/vector/catalogue.inc.

#include "evaluators.hpp"
#include "excgrid/vector/catalogue.hpp"

#include <array>
#include <cstddef>

namespace excgrid::internal {

inline constexpr std::size_t kMostTerms = 4;

/// One summand of a functional.
struct Term {
    Part part = Part::kCount; ///< The compiled functional.
    double weight = 0.0; ///< Its factor.
    vector::Level level = vector::Level::kDensity; ///< What it reads.
    bool isExchange = false; ///< Whether it is an exchange functional.
    double omega = 0.0; ///< The range parameter of short-range exchange, else zero.
};

/// A functional as a weighted sum.
struct Recipe {
    std::array<Term, kMostTerms> terms{}; ///< The summands.
    std::size_t count = 0; ///< How many there are.
    vector::Level level = vector::Level::kDensity; ///< What the functional reads.
    vector::HybridExchange exactExchange{}; ///< The caller's part of a hybrid.
};

/// The identifier of a functional object; kCount when the library does not compile it.
template <class F> [[nodiscard]] constexpr Part PartOf(const F& functional) noexcept {
    using namespace vector;
#define EXCGRID_PART(NAME, ...)                                                                    \
    if constexpr (std::is_same_v<F, std::remove_cvref_t<decltype(__VA_ARGS__)>>)                   \
    {                                                                                              \
        if (functional == __VA_ARGS__)                                                             \
        {                                                                                          \
            return Part::NAME;                                                                     \
        }                                                                                          \
    }
#include "functional_parts.inc"
#undef EXCGRID_PART
    return Part::kCount;
}

/// Splits a functional object into its summands.
template <class F>
constexpr void AppendTerms(const F& functional, double weight, Recipe& recipe) noexcept {
    if constexpr (vector::detail::kIsSum<F>)
    {
        AppendTerms(functional.first, weight, recipe);
        AppendTerms(functional.second, weight, recipe);
    } else if constexpr (vector::detail::kIsScaled<F>)
    {
        AppendTerms(functional.functional, weight * functional.factor, recipe);
    } else
    {
        Term& term = recipe.terms[recipe.count++];
        term.part = PartOf(functional);
        term.weight = weight;
        term.level = F::kLevel;
        term.isExchange = F::kForm == vector::Form::kExchange;

        if constexpr (std::is_same_v<F, vector::ShortRangeBecke88Exchange>)
        {
            term.omega = functional.omega;
        }

        recipe.level = recipe.level < F::kLevel ? F::kLevel : recipe.level;
    }
}

} // namespace excgrid::internal
