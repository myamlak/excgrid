#pragma once

// The weighted sums behind the functional names, as plain data: the registry and the
// GPU code read them. The data come from the objects in excgrid/vector/catalogue.inc and
// excgrid/vector/catalogue_more.inc.

#include "evaluators.hpp"
#include "excgrid/arrays.hpp"
#include "excgrid/vector/catalogue.hpp"

#include <array>
#include <cstddef>
#include <string_view>
#include <type_traits>

namespace excgrid::internal {

inline constexpr std::size_t kMostTerms = 8;

/// One summand of a functional.
struct Term {
    Part part = Part::kCount; ///< The compiled formula.
    const void* functional = nullptr; ///< The object with its parameters.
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

/// How many quantities a level has.
[[nodiscard]] constexpr std::size_t CountQuantities(vector::Level level,
                                                    bool isPolarized) noexcept {
    return static_cast<std::size_t>(vector::QuantityCount(level, isPolarized));
}

/// The column of a functional's derivative that a summand with fewer quantities
/// contributes to.
[[nodiscard]] constexpr std::size_t WiderColumn(std::size_t column,
                                                std::size_t quantities,
                                                std::size_t widerQuantities) noexcept {
    if (column <= quantities)
    {
        return column;
    }

    for (std::size_t i = 0; i < quantities; ++i)
    {
        for (std::size_t j = i; j < quantities; ++j)
        {
            if (ArrayColumn(quantities, i, j) == column)
            {
                return ArrayColumn(widerQuantities, i, j);
            }
        }
    }

    // The order of the third derivatives does not depend on the number of quantities.
    return ArrayColumnCount(widerQuantities, 2) + (column - ArrayColumnCount(quantities, 2));
}

/// The identifier of a formula; kCount when the library does not compile it.
template <class F> [[nodiscard]] constexpr Part PartOf() noexcept {
    using namespace vector;
#define EXCGRID_PART(NAME, ...)                                                                    \
    if constexpr (std::is_same_v<F, __VA_ARGS__>)                                                  \
    {                                                                                              \
        return Part::NAME;                                                                         \
    }
#include "functional_parts.inc"
#undef EXCGRID_PART
    return Part::kCount;
}

/// Splits a functional object into its summands. The recipe keeps addresses inside the
/// object, which must be a constant that is never destroyed.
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
        term.part = PartOf<F>();
        term.functional = &functional;
        term.weight = weight;
        term.level = F::kLevel;
        term.isExchange = F::kForm == vector::Form::kExchange;

        if constexpr (requires { functional.omega; })
        {
            term.omega = functional.omega;
        }

        recipe.level = recipe.level < F::kLevel ? F::kLevel : recipe.level;
    }
}

/// A name with its functional.
struct NamedRecipe {
    std::string_view name; ///< The name.
    Recipe recipe; ///< The functional.
};

/// The objects of the two catalogues, one constant for each line of the file.
namespace common {

using namespace vector;

#define EXCGRID_VECTOR_ENTRY(NAME, EXACT, ...)                                                     \
    inline constexpr auto EXCGRID_ENTRY_CONSTANT(__LINE__) = __VA_ARGS__;
#define EXCGRID_ENTRY_CONSTANT(LINE) EXCGRID_ENTRY_CONSTANT_OF(LINE)
#define EXCGRID_ENTRY_CONSTANT_OF(LINE) kEntry##LINE
#include "excgrid/vector/catalogue.inc"

} // namespace common

#if !defined(EXCGRID_COMMON_FUNCTIONALS)

namespace more {

using namespace vector;

#include "excgrid/vector/catalogue_more.inc"

} // namespace more

#endif

#undef EXCGRID_VECTOR_ENTRY

template <class F>
[[nodiscard]] constexpr NamedRecipe MakeRecipe(std::string_view name,
                                               const vector::HybridExchange& exact,
                                               const F& functional) noexcept {
    NamedRecipe entry{name, {}};
    entry.recipe.exactExchange = exact;
    AppendTerms(functional, 1.0, entry.recipe);
    return entry;
}

#define EXCGRID_VECTOR_ENTRY(NAME, EXACT, ...)                                                     \
    MakeRecipe(NAME,                                                                               \
               vector::detail::MakeHybridExchange EXACT,                                           \
               EXCGRID_ENTRY_SPACE::EXCGRID_ENTRY_CONSTANT(__LINE__)),

/// Every functional, in the order of FunctionalNames().
inline constexpr NamedRecipe kRecipes[] = {
#define EXCGRID_ENTRY_SPACE common
#include "excgrid/vector/catalogue.inc"
#undef EXCGRID_ENTRY_SPACE
#if !defined(EXCGRID_COMMON_FUNCTIONALS)
#define EXCGRID_ENTRY_SPACE more
#include "excgrid/vector/catalogue_more.inc"
#undef EXCGRID_ENTRY_SPACE
#endif
};

#undef EXCGRID_VECTOR_ENTRY

/// How many functionals catalogue.inc has. They come first.
inline constexpr std::size_t kCommonCount = 0
#define EXCGRID_VECTOR_ENTRY(NAME, EXACT, ...) +1
#include "excgrid/vector/catalogue.inc"
#undef EXCGRID_VECTOR_ENTRY
    ;

#undef EXCGRID_ENTRY_CONSTANT
#undef EXCGRID_ENTRY_CONSTANT_OF

} // namespace excgrid::internal
