#pragma once

// The connection between the host code of the CUDA part and its kernels.

#include "excgrid/components.hpp"

#include <cstddef>
#include <cstdint>

namespace excgrid::device {

/// The most quantities of a point.
inline constexpr int kMostInputs = 7;

/// The most columns: seven quantities with all derivatives up to the third order.
inline constexpr int kMostColumns = 120;

/// One evaluation. All addresses are device addresses.
struct FunctionalRequest {
    const double* inputs[kMostInputs] = {}; ///< The quantities; null reads as zero.
    double* columns[kMostColumns] = {}; ///< The results; null skips a column.
    double* zeros[kMostInputs] = {}; ///< Arrays to fill with zero, for unread quantities.
    KernelStatus* status = nullptr; ///< Outcome per point; null leaves out the check.
    std::uint32_t mask = 0; ///< The components the check looks at.
    std::size_t count = 0; ///< The number of points.
    double weight = 1.0; ///< The factor of a term that is added.
    bool isAdding = false; ///< Whether a term is added to the columns or replaces them.
};

/// Starts the kernel of one common functional.
/// \param functional The index of the functional in FunctionalNames().
/// \param isPolarized Whether the inputs are spin quantities.
/// \param request The arrays.
/// \param stream A cudaStream_t.
/// \returns False when CUDA reports an error.
bool LaunchFirstOrder(int functional,
                      bool isPolarized,
                      const FunctionalRequest& request,
                      void* stream);

/// As LaunchFirstOrder, with second derivatives.
bool LaunchSecondOrder(int functional,
                       bool isPolarized,
                       const FunctionalRequest& request,
                       void* stream);

/// As LaunchFirstOrder, with second and third derivatives.
bool LaunchThirdOrder(int functional,
                      bool isPolarized,
                      const FunctionalRequest& request,
                      void* stream);

/// The number of source files the kernels of one order are divided into. CMakeLists.txt has
/// the same number.
inline constexpr int kPartShardCount = 8;

/// Starts the kernel of one formula; defined in cuda/part_kernels.inc for each order and
/// shard.
/// \tparam kOrder The highest order of derivatives.
/// \tparam kShard The remainder of part by kPartShardCount.
/// \param part The number of the formula, an internal::Part.
/// \param object The address of the object with its parameters, on the host.
/// \param isPolarized Whether the inputs are spin quantities.
/// \param request The arrays; the columns are those of the formula.
/// \param stream A cudaStream_t.
/// \returns False when CUDA reports an error.
template <int kOrder, int kShard>
bool LaunchPartShard(
    int part, const void* object, bool isPolarized, const FunctionalRequest& request, void* stream);

#define EXCGRID_PART_SHARD(ORDER, SHARD)                                                           \
    template <>                                                                                    \
    bool LaunchPartShard<ORDER, SHARD>(int part,                                                   \
                                       const void* object,                                         \
                                       bool isPolarized,                                           \
                                       const FunctionalRequest& request,                           \
                                       void* stream);
#define EXCGRID_PART_SHARDS(ORDER)                                                                 \
    EXCGRID_PART_SHARD(ORDER, 0)                                                                   \
    EXCGRID_PART_SHARD(ORDER, 1)                                                                   \
    EXCGRID_PART_SHARD(ORDER, 2)                                                                   \
    EXCGRID_PART_SHARD(ORDER, 3)                                                                   \
    EXCGRID_PART_SHARD(ORDER, 4)                                                                   \
    EXCGRID_PART_SHARD(ORDER, 5)                                                                   \
    EXCGRID_PART_SHARD(ORDER, 6)                                                                   \
    EXCGRID_PART_SHARD(ORDER, 7)
EXCGRID_PART_SHARDS(1)
EXCGRID_PART_SHARDS(2)
EXCGRID_PART_SHARDS(3)
#undef EXCGRID_PART_SHARDS
#undef EXCGRID_PART_SHARD

/// Starts a sum of terms: checks the points and sets the columns to zero.
/// \param request The arrays; the columns are those of the sum.
/// \param stream A cudaStream_t.
/// \returns False when CUDA reports an error.
bool LaunchClear(const FunctionalRequest& request, void* stream);

} // namespace excgrid::device
