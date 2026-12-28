#pragma once

/// \file
/// The functionals of the registry, by name, as objects of the vector kernels.

#include "excgrid/vector/evaluate.hpp"
#include "excgrid/vector/kinetic_correlation.hpp"
#include "excgrid/vector/kinetic_exchange.hpp"

#include <string_view>

namespace excgrid::vector {
inline namespace EXCGRID_VECTOR_ABI {

/// What a functional needs besides its semilocal part: the exact exchange
/// fullRange K[1/r] + longRange K[erf(omega r) / r] and the nonlocal correlation VV10.
/// \ingroup excgrid-vector
struct HybridExchange {
    double fullRange = 0.0; ///< The fraction of exchange at all distances.
    double longRange = 0.0; ///< The extra fraction of long-range exchange.
    double omega = 0.0; ///< The range parameter in 1/Bohr.
    double nonlocalB = 0.0; ///< The parameter b of VV10; zero without nonlocal correlation.
    double nonlocalC = 0.0; ///< The parameter C of VV10.
};

namespace detail {

[[nodiscard]] constexpr HybridExchange MakeHybridExchange(double fullRange = 0.0,
                                                          double longRange = 0.0,
                                                          double omega = 0.0,
                                                          double nonlocalB = 0.0,
                                                          double nonlocalC = 0.0) noexcept {
    return {fullRange, longRange, omega, nonlocalB, nonlocalC};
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
#include "excgrid/vector/catalogue_more.inc"
#undef EXCGRID_VECTOR_ENTRY
}

/// Calls a visitor with a common functional, one of excgrid/vector/catalogue.inc. The
/// visitor is compiled for each of them; VisitFunctional compiles it for all functionals.
/// \param name A name of FunctionalNames().
/// \param visitor Called with the object of the semilocal part; its type differs from
/// name to name.
/// \returns False when no common functional has the name; the visitor is not called then.
/// \ingroup excgrid-vector
template <class Visitor>
constexpr bool VisitCommonFunctional(std::string_view name, Visitor&& visitor) {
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
#include "excgrid/vector/catalogue_more.inc"
#undef EXCGRID_VECTOR_ENTRY
    return VisitCommonFunctional(name, visitor);
}

} // namespace EXCGRID_VECTOR_ABI
} // namespace excgrid::vector
