#pragma once

#include <expected>

namespace excgrid {

/// \defgroup excgrid-error Error reporting
///
/// Fallible construction returns `Result<T>`; consumers translate the codes.
/// \{

/// The error codes the library reports.
/// \ingroup excgrid-error
enum class ErrorCode {
    kInvalidArgument, ///< A parameter or input value is out of contract.
    kUnsupported, ///< A requested size/feature is not shipped.
    kUnknownLevel, ///< A level assignment names a definition that is not in the set.
    kAngularSizeUnavailable, ///< A level requests an angular count the build does not ship.
    kMissingBraggSlaterRadius, ///< An atom's Z has no tabulated Bragg-Slater radius: refused,
                               ///< never a silent 1.0 A fallback.
    kUnknownFunctional, ///< The functional name is not in the registry.
    kNumericalFailure, ///< A generated numerical object is non-finite or outside its positive
                       ///< domain.
    kSpinEdgeA, ///< The open-shell spin edge was reached in channel A (xc.remainder.spin-edge.A).
    kSpinEdgeB, ///< The open-shell spin edge was reached in channel B (xc.remainder.spin-edge.B).
    kDeviceFailure, ///< No GPU, no CUDA in this build, or an error reported by CUDA.
    kInvalidBox, ///< An input box in (rho, sigma) is non-finite, reversed or malformed.
    kOutOfDomain, ///< An input box or intermediate value leaves the positive density domain.
    kNonFiniteResult, ///< An evaluation produced a non-finite intermediate or result.
    kMathBackendUnverified, ///< The strict transcendental backend or arithmetic contract is
                             ///< unverified.
};

/// The library's result type.
/// \ingroup excgrid-error
template <typename T> using Result = std::expected<T, ErrorCode>;

} // namespace excgrid
