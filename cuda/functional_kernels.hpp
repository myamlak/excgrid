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
};

/// Starts the kernel of one functional.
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

} // namespace excgrid::device
