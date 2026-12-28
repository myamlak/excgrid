#pragma once

// The measurement of accuracy.hpp for every formula the library compiles, divided into
// shards as in src/evaluators.hpp, because the types with 32 digits compile slowly.

#include "accuracy.hpp"
#include "evaluators.hpp"

#include <array>
#include <cstddef>

namespace excgrid::measure {

/// The errors of one functional.
struct PartErrors {
    Errors closed; ///< For a closed shell.
    Errors open; ///< For spin densities.
};

/// Measures the formula whose object with the parameters has the address.
using MeasurePart = PartErrors (*)(const void* functional, std::size_t points, unsigned seed);

/// The formulas of one shard, at i / kShardCount.
using MeasureShard = std::array<MeasurePart, std::tuple_size_v<internal::EvaluatorShard>>;

/// The shards, instantiated in one source file each.
template <std::size_t kShard> [[nodiscard]] const MeasureShard& PartsOfShard() noexcept;

} // namespace excgrid::measure
