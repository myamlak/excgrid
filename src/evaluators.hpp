#pragma once

// The compiled evaluators: one table of functions per instruction set. Each table
// comes from src/evaluators.inc, compiled with the options of its instruction set. A
// table is divided into shards, one source file each, so that they compile in parallel.

#include <array>
#include <cstddef>
#include <cstdint>

namespace excgrid::internal {

/// The formulas the library compiles.
enum class Part : std::uint8_t {
#define EXCGRID_PART(NAME, ...) NAME,
#include "functional_parts.inc"
#undef EXCGRID_PART
    kCount,
};

inline constexpr std::size_t kPartCount = static_cast<std::size_t>(Part::kCount);

/// Evaluates one formula over arrays; see vector::EvaluateOpenShell. The first argument is
/// the address of the object with the parameters. Its type has the same members in every
/// instruction set, but is another type, so the evaluator copies its bytes. A column whose
/// address is null is not written.
using Evaluator = void (*)(const void* functional,
                           const double* const* inputs,
                           double* const* columns,
                           std::size_t count) noexcept;

inline constexpr std::size_t kHighestOrder = 3;

/// The evaluators of one formula, by order of derivatives minus one.
struct PartEvaluators {
    std::array<Evaluator, kHighestOrder> closedShell{}; ///< Without polarisation.
    std::array<Evaluator, kHighestOrder> openShell{}; ///< With polarisation.
};

/// The number of source files one instruction set is divided into; part i belongs to
/// shard i % kShardCount. CMakeLists.txt has the same number.
inline constexpr std::size_t kShardCount = 16;

/// The evaluators of one shard, at i / kShardCount.
using EvaluatorShard = std::array<PartEvaluators, (kPartCount + kShardCount - 1) / kShardCount>;

/// The shards, defined in src/evaluators.inc and instantiated in one source file each.
template <std::size_t kShard> [[nodiscard]] const EvaluatorShard& BaselineShard() noexcept;
#if defined(EXCGRID_HAS_AVX_EVALUATORS)
template <std::size_t kShard> [[nodiscard]] const EvaluatorShard& Avx2Shard() noexcept;
template <std::size_t kShard> [[nodiscard]] const EvaluatorShard& Avx512Shard() noexcept;
#endif

} // namespace excgrid::internal
