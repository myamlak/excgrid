#pragma once

#include "excgrid/kernel.hpp"
#include "excgrid/xc_export.h"

#include <cstddef>
#include <cstdint>
#include <span>
#include <string_view>

namespace excgrid {

/// \defgroup excgrid-arrays Functionals over arrays of points
///
/// The fastest way to evaluate a functional chosen at run time: the library takes
/// the best instruction set of the processor. Code that knows its functional at
/// compile time can use the header-only kernels of excgrid/vector.hpp instead.

/// How many numbers one point gives: the energy density and all derivatives.
///
/// Without polarisation a point has 1, 2 or 3 quantities: the density n,
/// gamma = |grad n|^2 and tau. With polarisation it has 2, 5 or 7, in the order of
/// Component. RequiredMask().ActiveCount() is the number for a polarised point.
/// \param quantities The number of quantities.
/// \param order The highest order of derivatives, 1 to 3.
/// \returns The number of columns.
/// \ingroup excgrid-arrays
[[nodiscard]] constexpr std::size_t ArrayColumnCount(std::size_t quantities, int order) noexcept {
    std::size_t count = 1 + quantities;

    if (order >= 2)
    {
        count += quantities * (quantities + 1) / 2;
    }

    if (order >= 3)
    {
        count += quantities * (quantities + 1) * (quantities + 2) / 6;
    }

    return count;
}

/// The column of a second derivative.
/// \param quantities The number of quantities.
/// \param i The first quantity.
/// \param j The second quantity, not smaller than \p i.
/// \returns The column.
/// \ingroup excgrid-arrays
[[nodiscard]] constexpr std::size_t ArrayColumn(std::size_t quantities,
                                                std::size_t i,
                                                std::size_t j) noexcept {
    return 1 + quantities + i * quantities - i * (i + 1) / 2 + j;
}

/// The column of a third derivative.
/// \param quantities The number of quantities.
/// \param i The first quantity.
/// \param j The second quantity, not smaller than \p i.
/// \param k The third quantity, not smaller than \p j.
/// \returns The column.
/// \ingroup excgrid-arrays
[[nodiscard]] constexpr std::size_t ArrayColumn(std::size_t quantities,
                                                std::size_t i,
                                                std::size_t j,
                                                std::size_t k) noexcept {
    return ArrayColumnCount(quantities, 2) + k * (k + 1) * (k + 2) / 6 + j * (j + 1) / 2 + i;
}

/// Evaluates a functional for a density without polarisation.
///
/// Column 0 is the energy density per volume, columns 1 to m are its first
/// derivatives by the m quantities, and ArrayColumn gives the places of the higher
/// ones. The points are not checked: densities below 1e-15 give zero, and a value
/// that is not a number gives results that are not numbers.
/// \param functional A functional of the registry.
/// \param inputs One array per quantity, as many as the functional reads.
/// \param columns ArrayColumnCount(m, order) addresses; a null address skips a column.
/// \param count The number of points.
/// \param order The highest order of derivatives, 1 to 3.
/// \returns kOk; kRefusedUnsupportedCombination for a wrong number of arrays or
/// another order; kRefusedUnsupportedCapability for a functional that is not in the
/// registry.
/// \ingroup excgrid-arrays
[[nodiscard]] EXCGRID_XC_EXPORT KernelStatus
EvaluateClosedShellArrays(const XcFunctional& functional,
                          std::span<const double* const> inputs,
                          std::span<double* const> columns,
                          std::size_t count,
                          int order) noexcept;

/// Evaluates a functional for a spin-polarised density; see
/// EvaluateClosedShellArrays.
/// \param functional A functional of the registry.
/// \param inputs One array per component, in the order of Component.
/// \param columns ArrayColumnCount(m, order) addresses; a null address skips a column.
/// \param count The number of points.
/// \param order The highest order of derivatives, 1 to 3.
/// \returns As EvaluateClosedShellArrays.
/// \ingroup excgrid-arrays
[[nodiscard]] EXCGRID_XC_EXPORT KernelStatus
EvaluateOpenShellArrays(const XcFunctional& functional,
                        std::span<const double* const> inputs,
                        std::span<double* const> columns,
                        std::size_t count,
                        int order) noexcept;

/// An instruction set the library has compiled code for.
/// \ingroup excgrid-arrays
enum class InstructionSet : std::uint8_t {
    kBaseline = 0, ///< SSE2 on x86-64, Advanced SIMD on arm64: two numbers at once.
    kAvx2 = 1, ///< AVX2: four numbers at once.
    kAvx512 = 2, ///< AVX-512F: eight numbers at once.
};

/// The name of an instruction set.
/// \param set The instruction set.
/// \returns "baseline", "avx2" or "avx512".
/// \ingroup excgrid-arrays
[[nodiscard]] EXCGRID_XC_EXPORT std::string_view DescribeInstructionSet(
    InstructionSet set) noexcept;

/// Whether this build has code for an instruction set and this processor runs it.
/// \param set The instruction set.
/// \returns True when UseInstructionSet accepts it.
/// \ingroup excgrid-arrays
[[nodiscard]] EXCGRID_XC_EXPORT bool SupportsInstructionSet(InstructionSet set) noexcept;

/// The instruction set in use. At the start it is the best supported one.
/// \returns The instruction set.
/// \ingroup excgrid-arrays
[[nodiscard]] EXCGRID_XC_EXPORT InstructionSet UsedInstructionSet() noexcept;

/// Chooses the instruction set, for measurements and tests. The results have the
/// same bits for all of them.
/// \param set The instruction set.
/// \returns False when it is not supported; the choice stays as it was.
/// \ingroup excgrid-arrays
EXCGRID_XC_EXPORT bool UseInstructionSet(InstructionSet set) noexcept;

} // namespace excgrid
