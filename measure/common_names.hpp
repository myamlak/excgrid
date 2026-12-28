#pragma once

// The names of the common functionals, those of excgrid/vector/catalogue.inc.

#include "excgrid/kernel.hpp"

#include <cstddef>
#include <span>
#include <string_view>

namespace excgrid::measure {

/// How many common functionals there are. They come first in FunctionalNames().
inline constexpr std::size_t kCommonCount = 0
#define EXCGRID_VECTOR_ENTRY(NAME, EXACT, ...) +1
#include "excgrid/vector/catalogue.inc"
#undef EXCGRID_VECTOR_ENTRY
    ;

/// \returns The names of the common functionals.
inline std::span<const std::string_view> CommonNames() noexcept {
    return FunctionalNames().first(kCommonCount);
}

/// Declares everything a functional can ask for.
inline constexpr ConsumerSupport kFullSupport{.rangeSeparatedExchange = true,
                                              .nonlocalCorrelation = true};

} // namespace excgrid::measure
