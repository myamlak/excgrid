// The evaluators of one shard for one instruction set. The including file defines
// EXCGRID_SHARD_FUNCTION, the function that returns the shard, and EXCGRID_SHARD, its
// number.

#include "evaluators.hpp"
#include "excgrid/vector/evaluate.hpp"
#include "excgrid/vector/kinetic_correlation.hpp"
#include "excgrid/vector/kinetic_exchange.hpp"

#include <array>
#include <bit>
#include <cstddef>
#include <cstring>
#include <utility>

namespace excgrid::internal {

namespace {

using namespace vector;

template <Part kPart> struct PartType;

#define EXCGRID_PART(NAME, ...)                                                                    \
    template <> struct PartType<Part::NAME> {                                                      \
        using Type = __VA_ARGS__;                                                                  \
    };
#include "functional_parts.inc"
#undef EXCGRID_PART

template <Part kPart> auto LoadFunctional(const void* functional) noexcept {
    using F = typename PartType<kPart>::Type;
    std::array<std::byte, sizeof(F)> bytes;
    std::memcpy(bytes.data(), functional, sizeof(F));
    return std::bit_cast<F>(bytes);
}

template <Part kPart, int kOrder>
void ClosedShell(const void* functional,
                 const double* const* inputs,
                 double* const* columns,
                 std::size_t count) noexcept {
    EvaluateClosedShell<kOrder>(LoadFunctional<kPart>(functional), inputs, Columns{columns}, count);
}

template <Part kPart, int kOrder>
void OpenShell(const void* functional,
               const double* const* inputs,
               double* const* columns,
               std::size_t count) noexcept {
    EvaluateOpenShell<kOrder>(LoadFunctional<kPart>(functional), inputs, Columns{columns}, count);
}

template <std::size_t kIndex> constexpr PartEvaluators MakePart() noexcept {
    if constexpr (kIndex < kPartCount)
    {
        constexpr Part kPart = static_cast<Part>(kIndex);
        return {{&ClosedShell<kPart, 1>, &ClosedShell<kPart, 2>, &ClosedShell<kPart, 3>},
                {&OpenShell<kPart, 1>, &OpenShell<kPart, 2>, &OpenShell<kPart, 3>}};
    } else
    {
        return {};
    }
}

template <std::size_t kShard, std::size_t... kPlaces>
constexpr EvaluatorShard MakeShard(std::index_sequence<kPlaces...> /*places*/) noexcept {
    return {MakePart<kShard + kPlaces * kShardCount>()...};
}

} // namespace

template <std::size_t kShard> const EvaluatorShard& EXCGRID_SHARD_FUNCTION() noexcept {
    static constexpr EvaluatorShard kShardEvaluators =
        MakeShard<kShard>(std::make_index_sequence<std::tuple_size_v<EvaluatorShard>>{});
    return kShardEvaluators;
}

template const EvaluatorShard& EXCGRID_SHARD_FUNCTION<EXCGRID_SHARD>() noexcept;

} // namespace excgrid::internal
