#pragma once

// The compiled evaluators: one table of functions per instruction set. Each table
// comes from src/evaluators.inc, compiled with the options of its instruction set.

#include <array>
#include <cstddef>
#include <cstdint>

namespace excgrid::internal {

/// The functionals the library compiles.
enum class Part : std::uint8_t {
#define EXCGRID_PART(NAME, ...) NAME,
#include "functional_parts.inc"
#undef EXCGRID_PART
    kCount,
};

inline constexpr std::size_t kPartCount = static_cast<std::size_t>(Part::kCount);
/// Evaluates one functional over arrays; see vector::EvaluateOpenShell. A column
/// whose address is null is not written.
using Evaluator = void (*)(const double* const* inputs,
                           double* const* columns,
                           std::size_t count) noexcept;

inline constexpr std::size_t kHighestOrder = 3;

/// The evaluators of one functional, by order of derivatives minus one.
struct PartEvaluators {
    std::array<Evaluator, kHighestOrder> closedShell{}; ///< Without polarisation.
    std::array<Evaluator, kHighestOrder> openShell{}; ///< With polarisation.
};

using EvaluatorTable = std::array<PartEvaluators, kPartCount>;

extern const EvaluatorTable kBaselineEvaluators;
#if defined(EXCGRID_HAS_AVX_EVALUATORS)
extern const EvaluatorTable kAvx2Evaluators;
extern const EvaluatorTable kAvx512Evaluators;
#endif

} // namespace excgrid::internal
