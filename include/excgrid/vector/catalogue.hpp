#pragma once

/// \file
/// The functionals of the registry, by name, as objects of the vector kernels.

#include "excgrid/vector/evaluate.hpp"

#include <string_view>

namespace excgrid::vector {
inline namespace EXCGRID_VECTOR_ABI {

/// The exact exchange a hybrid functional needs besides its semilocal part:
/// fullRange K[1/r] + longRange K[erf(omega r) / r].
/// \ingroup excgrid-vector
struct HybridExchange {
    double fullRange = 0.0; ///< The fraction of exchange at all distances.
    double longRange = 0.0; ///< The extra fraction of long-range exchange.
    double omega = 0.0; ///< The range parameter in 1/Bohr.
};

namespace detail {

[[nodiscard]] constexpr HybridExchange MakeHybridExchange(double fullRange = 0.0,
                                                          double longRange = 0.0,
                                                          double omega = 0.0) noexcept {
    return {fullRange, longRange, omega};
}

} // namespace detail

/// Calls a visitor for every functional, in the order of FunctionalNames().
/// \param visitor Called with the name, the HybridExchange and the object of the
/// semilocal part, whose type differs from name to name.
/// \ingroup excgrid-vector
template <class Visitor> constexpr void VisitAllFunctionals(Visitor&& visitor) {
#define EXCGRID_VECTOR_ENTRY(NAME, EXACT, ...)                                                     \
    visitor(std::string_view(NAME), detail::MakeHybridExchange EXACT, __VA_ARGS__);
#include "excgrid/vector/catalogue.inc"
#undef EXCGRID_VECTOR_ENTRY
}

/// Calls a visitor with the functional of a name.
/// \param name A name of FunctionalNames().
/// \param visitor Called with the object of the semilocal part; its type differs from
/// name to name.
/// \returns False when the name is unknown; the visitor is not called then.
/// \ingroup excgrid-vector
template <class Visitor> constexpr bool VisitFunctional(std::string_view name, Visitor&& visitor) {
#define EXCGRID_VECTOR_ENTRY(NAME, EXACT, ...)                                                     \
    if (name == NAME)                                                                              \
    {                                                                                              \
        visitor(__VA_ARGS__);                                                                      \
        return true;                                                                               \
    }
#include "excgrid/vector/catalogue.inc"
#undef EXCGRID_VECTOR_ENTRY
    return false;
}

} // namespace EXCGRID_VECTOR_ABI
} // namespace excgrid::vector
