// The evaluators of one instruction set. The including file defines
// EXCGRID_EVALUATOR_TABLE, the name of its table.

#include "evaluators.hpp"
#include "excgrid/vector/evaluate.hpp"

namespace excgrid::internal {

namespace {

using namespace vector;

template <Part kPart>
struct PartObject;

#define EXCGRID_PART(NAME, ...)                                                                    \
    template <>                                                                                    \
    struct PartObject<Part::NAME> {                                                                \
        static constexpr auto kObject = __VA_ARGS__;                                               \
    };
#include "functional_parts.inc"
#undef EXCGRID_PART

template <Part kPart, int kOrder>
void ClosedShell(const double* const* inputs, double* const* columns, std::size_t count) noexcept {
    EvaluateClosedShell<kOrder>(PartObject<kPart>::kObject, inputs, Columns{columns}, count);
}

template <Part kPart, int kOrder>
void OpenShell(const double* const* inputs, double* const* columns, std::size_t count) noexcept {
    EvaluateOpenShell<kOrder>(PartObject<kPart>::kObject, inputs, Columns{columns}, count);
}

template <Part kPart>
constexpr PartEvaluators MakePart() noexcept {
    return {{&ClosedShell<kPart, 1>, &ClosedShell<kPart, 2>, &ClosedShell<kPart, 3>},
            {&OpenShell<kPart, 1>, &OpenShell<kPart, 2>, &OpenShell<kPart, 3>}};
}

} // namespace

const EvaluatorTable EXCGRID_EVALUATOR_TABLE = {{
#define EXCGRID_PART(NAME, ...) MakePart<Part::NAME>(),
#include "functional_parts.inc"
#undef EXCGRID_PART
}};

} // namespace excgrid::internal
