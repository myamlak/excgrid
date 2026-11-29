#pragma once

#include "excgrid/d4.hpp"

namespace excgrid::internal {

/// Test-only switches over the D4 Hessian's blocks.
///
/// The public evaluation turns every block on.  A switch turns its block off
/// so a test can show that the block is load-bearing: the energy and the
/// gradient are the full evaluation's in every combination, and only the
/// second derivatives change.
/// \ingroup excgrid-d4
struct D4HessianTerms {
    /// E_Rv J + J^T E_vR + J^T E_vv J: the coupling between the coordinates
    /// and the internal variables (CN, q).  Off leaves the fixed-coefficient
    /// Hessian plus the curvature sums that are still on.
    bool variableCoupling = true;
    /// C9's coefficient curvature, d^2E3/dC6_p dC6_q, in E_vv.  The pair C6
    /// curvature stays on.
    bool threeBodyCoefficientCurvature = true;
    /// The weight coordination numbers' second-derivative sum.
    bool coordinationCurvature = true;
    /// The charge second-derivative sum: the saddle-point curvature of the
    /// constrained charge solve, all four of its blocks together.
    bool chargeSecondDerivative = true;
};

/// The D4 analytic Hessian with the selected blocks.
/// \param geometry The molecule, its positions in Bohr.
/// \param parameters The functional's parameter set.
/// \param request The three-body switch and the total charge; the derivative
/// order is the caller's promise that this is a Hessian request.
/// \param terms The blocks to include.
/// \returns The same energy and gradient as the public order-2 evaluation,
/// with the Hessian of the selected blocks; or the public evaluation's
/// refusals.
/// \ingroup excgrid-d4
Result<D4Result> D4HessianWithTerms(const Geometry& geometry, const D4Parameters& parameters,
                                    const D4Request& request, const D4HessianTerms& terms);

} // namespace excgrid::internal
