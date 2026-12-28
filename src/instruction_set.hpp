#pragma once

#include "evaluators.hpp"
#include "excgrid/arrays.hpp"

namespace excgrid::internal {

/// The evaluators of a formula for the instruction set in use.
[[nodiscard]] const PartEvaluators& UsedEvaluators(Part part) noexcept;

} // namespace excgrid::internal
