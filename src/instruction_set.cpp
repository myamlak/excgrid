#include "instruction_set.hpp"

#include <array>
#include <atomic>
#include <cstddef>
#include <utility>

#if defined(EXCGRID_HAS_AVX_EVALUATORS)
#if defined(_MSC_VER)
#include <intrin.h>
#else
#include <cpuid.h>
#endif
#endif

namespace excgrid {

namespace {

#if defined(EXCGRID_HAS_AVX_EVALUATORS)

struct CpuRegisters {
    unsigned eax = 0;
    unsigned ebx = 0;
    unsigned ecx = 0;
    unsigned edx = 0;
};

CpuRegisters QueryCpu(unsigned leaf) noexcept {
    CpuRegisters registers;
#if defined(_MSC_VER)
    int values[4] = {};
    __cpuid(values, 0);

    if (static_cast<unsigned>(values[0]) >= leaf)
    {
        __cpuidex(values, static_cast<int>(leaf), 0);
        registers = {static_cast<unsigned>(values[0]),
                     static_cast<unsigned>(values[1]),
                     static_cast<unsigned>(values[2]),
                     static_cast<unsigned>(values[3])};
    }
#else
    __get_cpuid_count(leaf, 0, &registers.eax, &registers.ebx, &registers.ecx, &registers.edx);
#endif
    return registers;
}

/// The registers the operating system saves when it changes between programs.
unsigned long long SavedRegisters() noexcept {
    constexpr unsigned kOsxsave = 1U << 27U;

    if ((QueryCpu(1).ecx & kOsxsave) == 0)
    {
        return 0;
    }

#if defined(_MSC_VER)
    return _xgetbv(0);
#else
    unsigned low = 0;
    unsigned high = 0;
    __asm__ volatile("xgetbv" : "=a"(low), "=d"(high) : "c"(0));
    return static_cast<unsigned long long>(high) << 32U | low;
#endif
}

#endif

bool QuerySupport(InstructionSet set) noexcept {
#if defined(EXCGRID_HAS_AVX_EVALUATORS)
    constexpr unsigned long long kAvxRegisters = 0x6;
    constexpr unsigned long long kAvx512Registers = 0xE6;
    constexpr unsigned kAvx2Bit = 1U << 5U;
    constexpr unsigned kAvx512FoundationBit = 1U << 16U;

    if (set == InstructionSet::kAvx2)
    {
        return (SavedRegisters() & kAvxRegisters) == kAvxRegisters &&
               (QueryCpu(7).ebx & kAvx2Bit) != 0;
    }

    if (set == InstructionSet::kAvx512)
    {
        return (SavedRegisters() & kAvx512Registers) == kAvx512Registers &&
               (QueryCpu(7).ebx & kAvx512FoundationBit) != 0;
    }
#endif
    return set == InstructionSet::kBaseline;
}

InstructionSet BestInstructionSet() noexcept {
    if (QuerySupport(InstructionSet::kAvx512))
    {
        return InstructionSet::kAvx512;
    }

    return QuerySupport(InstructionSet::kAvx2) ? InstructionSet::kAvx2 : InstructionSet::kBaseline;
}

std::atomic<InstructionSet>& Choice() noexcept {
    static std::atomic<InstructionSet> choice{BestInstructionSet()};
    return choice;
}

} // namespace

std::string_view DescribeInstructionSet(InstructionSet set) noexcept {
    switch (set)
    {
    case InstructionSet::kAvx2:
        return "avx2";
    case InstructionSet::kAvx512:
        return "avx512";
    case InstructionSet::kBaseline:
        break;
    }

    return "baseline";
}

bool SupportsInstructionSet(InstructionSet set) noexcept {
    return QuerySupport(set);
}

InstructionSet UsedInstructionSet() noexcept {
    return Choice().load(std::memory_order_relaxed);
}

bool UseInstructionSet(InstructionSet set) noexcept {
    if (!QuerySupport(set))
    {
        return false;
    }

    Choice().store(set, std::memory_order_relaxed);
    return true;
}

namespace internal {

namespace {

using ShardFunction = const EvaluatorShard& (*)() noexcept;
using ShardTable = std::array<ShardFunction, kShardCount>;

template <std::size_t... kShards>
constexpr ShardTable BaselineShards(std::index_sequence<kShards...> /*shards*/) noexcept {
    return {&BaselineShard<kShards>...};
}

constexpr ShardTable kBaselineShards = BaselineShards(std::make_index_sequence<kShardCount>{});

#if defined(EXCGRID_HAS_AVX_EVALUATORS)

template <std::size_t... kShards>
constexpr ShardTable Avx2Shards(std::index_sequence<kShards...> /*shards*/) noexcept {
    return {&Avx2Shard<kShards>...};
}

template <std::size_t... kShards>
constexpr ShardTable Avx512Shards(std::index_sequence<kShards...> /*shards*/) noexcept {
    return {&Avx512Shard<kShards>...};
}

constexpr ShardTable kAvx2Shards = Avx2Shards(std::make_index_sequence<kShardCount>{});
constexpr ShardTable kAvx512Shards = Avx512Shards(std::make_index_sequence<kShardCount>{});

#endif

const ShardTable& UsedShards() noexcept {
#if defined(EXCGRID_HAS_AVX_EVALUATORS)
    switch (UsedInstructionSet())
    {
    case InstructionSet::kAvx512:
        return kAvx512Shards;
    case InstructionSet::kAvx2:
        return kAvx2Shards;
    case InstructionSet::kBaseline:
        break;
    }
#endif
    return kBaselineShards;
}

} // namespace

const PartEvaluators& UsedEvaluators(Part part) noexcept {
    const auto index = static_cast<std::size_t>(part);
    return UsedShards()[index % kShardCount]()[index / kShardCount];
}

} // namespace internal

} // namespace excgrid
