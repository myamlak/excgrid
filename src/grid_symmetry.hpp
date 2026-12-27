// The reduction of a molecular grid by the symmetry of the molecule.

#pragma once

#include "excgrid/error.hpp"
#include "excgrid/geometry.hpp"
#include "excgrid/grid.hpp"

#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace excgrid::internal {

/// What the symmetry operations say about one atom.
struct AtomSymmetry {
    /// The number of atoms equivalent to this one, itself included, when this
    /// atom stands for them; zero when another atom does.
    std::size_t equivalentAtoms = 1;
    std::size_t representative = 0; ///< The atom that stands for this one, or this one.
    /// The orientation of the atom's angular rule: the columns are the images
    /// of the axes of the rule.
    std::array<double, 9> orientation = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    bool oriented = false; ///< Whether the orientation is not the identity.
    /// The operations that keep the atom in place, seen from the axes of the
    /// rule; the identity is among them.
    std::vector<std::array<double, 9>> siteOperations;
};

/// Checks the operations against the molecule and finds the equivalent atoms
/// and the orientation of each angular rule.
/// \param geometry The molecule.
/// \param symmetry The operations; without any, every atom stands for itself.
/// \param orientRules Whether a rule may be turned. With false the site
///        operations are those that hold for the rule as it is.
/// \returns One entry per atom, or kInvalidArgument when an operation is not
///          orthogonal, the operations are not a group, or one of them does not
///          map the molecule to itself.
[[nodiscard]] Result<std::vector<AtomSymmetry>> ResolveSymmetry(const Geometry& geometry,
                                                                const GridSymmetry& symmetry,
                                                                bool orientRules);

/// One node of an angular rule that stands for all nodes equivalent to it.
struct UniqueNode {
    std::size_t index = 0; ///< The node in the rule.
    std::size_t multiplicity = 1; ///< The number of equivalent nodes, itself included.
};

/// Reduces an angular rule by those site operations that map it to itself.
/// \param nodes The unit vectors of the rule, not turned.
/// \param weights One weight per node.
/// \param siteOperations The operations, seen from the axes of the rule.
/// \returns The unique nodes in ascending order.
[[nodiscard]] std::vector<UniqueNode> UniqueNodes(
    std::span<const std::array<double, 3>> nodes,
    std::span<const double> weights,
    std::span<const std::array<double, 9>> siteOperations);

} // namespace excgrid::internal
