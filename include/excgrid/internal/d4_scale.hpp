#pragma once

#include "excgrid/geometry.hpp"

#include <cstddef>

namespace excgrid::internal {

/// The counted work of one D4 evaluation, for the scale record.
///
/// The pair and triple counts come from the evaluation's own geometric rules:
/// every unordered pair, and every triple whose three pair distances are each
/// below the model's 40 Bohr three-body cutoff.  The charge, solve and memory
/// figures are the sizes the evaluation works in: the bordered charge system
/// is (n + 1) square, the Cholesky factorisation costs one (n + 1)^3/3
/// multiply order, and the Hessian result is 9 n^2 doubles.  Nothing here is a
/// timing claim.
/// \ingroup excgrid-d4
struct D4CountedScale {
    std::size_t atoms = 0;              ///< n.
    std::size_t pairs = 0;              ///< n (n - 1) / 2, the unordered pairs.
    std::size_t countedTriples = 0;     ///< Triples the three-pair cutoff admits.
    std::size_t chargeSystemRows = 0;   ///< n + 1, the constraint row included.
    std::size_t factorisations = 0;     ///< Cholesky factorisations per evaluation.
    /// One adjoint solve for the gradient; the adjoint plus three n charge
    /// solves for the Hessian.
    std::size_t triangularSolves = 0;
    std::size_t factorMultiplies = 0;   ///< (n + 1)^3 / 3, the factorisation's order.
    std::size_t coreBytes = 0;          ///< The O(n^2) pair arrays (D4Core).
    std::size_t tripleScratchBytes = 0; ///< The O(n^2) triple-loop scratch.
    std::size_t resultBytes = 0;        ///< The gradient (3 n doubles) or Hessian (9 n^2 doubles).
    std::size_t peakBytes = 0;          ///< coreBytes + tripleScratchBytes + resultBytes.
};

/// Counts a D4 evaluation's work for a geometry.
/// \param geometry The molecule, its positions in Bohr.
/// \param derivativeOrder 2 counts the Hessian result; any lower order counts
/// the gradient result.
/// \returns The counted scale; all zero for an empty geometry.
/// \ingroup excgrid-d4
D4CountedScale CountD4Scale(const Geometry& geometry, int derivativeOrder);

} // namespace excgrid::internal
