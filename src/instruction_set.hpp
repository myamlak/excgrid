#pragma once

#include "evaluators.hpp"
#include "excgrid/arrays.hpp"

namespace excgrid::internal {

/// The evaluators of the instruction set in use.
[[nodiscard]] const EvaluatorTable& UsedEvaluators() noexcept;

} // namespace excgrid::internal
