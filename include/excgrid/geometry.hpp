#pragma once

#include <array>
#include <cstddef>
#include <vector>

namespace excgrid {

/// \defgroup excgrid-geometry The minimal geometry aggregate
///
/// The library's own plain-data atom and geometry types, in Bohr.

/// One atom: the element and its position.
/// \ingroup excgrid-geometry
struct Atom {
    int atomicNumber; ///< Z in 1..118; invalid values are refused by the grid input gate.
    std::array<double, 3> position; ///< Finite Bohr coordinates.
};

/// A molecular geometry: atoms in input order.
/// \ingroup excgrid-geometry
struct Geometry {
    std::vector<Atom> atoms; ///< The atoms.
};

} // namespace excgrid
