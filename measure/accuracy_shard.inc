// One shard of measure/accuracy_parts.hpp. The including file defines EXCGRID_SHARD.

#include "accuracy_parts.hpp"

#include <bit>
#include <cstring>
#include <utility>

namespace excgrid::measure {

namespace {

using namespace vector;

template <internal::Part kPart> struct PartType;

#define EXCGRID_PART(NAME, ...)                                                                    \
    template <> struct PartType<internal::Part::NAME> {                                            \
        using Type = __VA_ARGS__;                                                                  \
    };
#include "functional_parts.inc"
#undef EXCGRID_PART

template <internal::Part kPart>
PartErrors Measure(const void* object, std::size_t points, unsigned seed) {
    using F = typename PartType<kPart>::Type;
    std::array<std::byte, sizeof(F)> bytes;
    std::memcpy(bytes.data(), object, sizeof(F));
    const F functional = std::bit_cast<F>(bytes);
    return {MeasureErrors<false>(functional, points, seed),
            MeasureErrors<true>(functional, points, seed)};
}

template <std::size_t kIndex> constexpr MeasurePart MakePart() noexcept {
    if constexpr (kIndex < internal::kPartCount)
    {
        return &Measure<static_cast<internal::Part>(kIndex)>;
    } else
    {
        return nullptr;
    }
}

template <std::size_t kShard, std::size_t... kPlaces>
constexpr MeasureShard MakeShard(std::index_sequence<kPlaces...> /*places*/) noexcept {
    return {MakePart<kShard + kPlaces * internal::kShardCount>()...};
}

} // namespace

template <std::size_t kShard> const MeasureShard& PartsOfShard() noexcept {
    static constexpr MeasureShard kParts =
        MakeShard<kShard>(std::make_index_sequence<std::tuple_size_v<MeasureShard>>{});
    return kParts;
}

template const MeasureShard& PartsOfShard<EXCGRID_SHARD>() noexcept;

} // namespace excgrid::measure
