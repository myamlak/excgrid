
// excgrid codegen source: the Slater (Dirac) LDA exchange functional.
// Formula from the published spin-scaled Dirac exchange.

// Auto-generated file, do not modify
#include "excgrid/kernel.hpp"

// The excgrid LDA kernel skeleton (fresh authorship; BSD-3-Clause).  Emits one
// XcKernelValue function per LDA functional, with its spin-zero limit branches.
// It also emits the functional's SECOND- and THIRD-DERIVATIVE tiers: one
// function each, filling the contract's materialised matrix and symmetric
// third tensor from the same expression as the kernel.
// The matrix is the contract's upper triangle, row-major over the two
// densities in identifier order, which is the LDA tier's whole span - an LDA
// energy density reads no other component, so the gradient and
// kinetic-energy-density rows and columns are not emitted at all rather than
// emitted as zeros.  A tier is taken from the guarded expression, not from
// the limit branches above: the Tiny guards already keep it finite at the
// spin edges, which is what makes it a straight-line form where the order-1
// kernel is not.
// The banner and the kernel.hpp include are emitted by the calling .ey, which
// always precedes this skeleton, so they are not repeated here.

#include "excgrid/internal/xc_math.hpp"
#include "excgrid/xc_device_qualifiers.hpp"

#include <cmath>
#include <limits>

namespace excgrid::device::kernels {

EXCGRID_HD XcKernelValue SlaterExchange(double rhoA, double rhoB) {
    constexpr double eps = std::numeric_limits<double>::epsilon();
    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;

    XcKernelValue result;

    if (rhoA + rhoB < 2. * eps)
    {
        return result;
    }

    if (rhoA >= eps && rhoB >= eps)
    {
        const double C51 = 4. / 3.;

        result.exc = -0.9305257363491 * (xc_math::pow(rhoA, C51) + xc_math::pow(rhoB, C51));
    } else if (rhoA < eps)
    {
        result.exc = -0.9305257363491 * xc_math::pow(rhoB, 4. / 3.);
    } else
    {
        result.exc = -0.9305257363491 * xc_math::pow(rhoA, 4. / 3.);
    }

    if (rhoA >= eps)
    {
        const double C51 = 4. / 3.;

        result.vrhoA = -0.9305257363491 * C51 * xc_math::pow(rhoA, C51 - 1);
    }

    if (rhoB >= eps)
    {
        const double C51 = 4. / 3.;

        result.vrhoB = -0.9305257363491 * C51 * xc_math::pow(rhoB, C51 - 1);
    }

    return result;
}

EXCGRID_HD void SlaterExchangeSecondDerivatives(double rhoA,
                                                double rhoB,
                                                PointSecondDerivativeMatrix& matrix) {
    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;

    if (rhoA + rhoB < 2. * std::numeric_limits<double>::epsilon())
    {
        return;
    }

    const double C44 = 4. / 3.;
    const double C49 = 0.9305257363491 * C44 * (C44 - 1) * xc_math::pow(rhoA, C44 - 2);
    matrix.upper[0] = -C49;

    matrix.upper[1] = 0.;

    const double C50 = 0.9305257363491 * C44 * (C44 - 1) * xc_math::pow(rhoB, C44 - 2);
    matrix.upper[2] = -C50;
}

EXCGRID_HD void SlaterExchangeThirdDerivatives(double rhoA,
                                               double rhoB,
                                               PointThirdDerivativeTensor& tensor) {
    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;

    if (rhoA + rhoB < 2. * std::numeric_limits<double>::epsilon())
    {
        return;
    }

    const double C55 = 4. / 3.;
    const double C58 = 0.9305257363491 * C55 * (C55 - 1) * (C55 - 2) * xc_math::pow(rhoA, C55 - 3);
    tensor.upper[0] = -C58;

    const double C59 = 0.;
    tensor.upper[1] = -C59;

    tensor.upper[2] = 0;

    const double C61 = 0.9305257363491 * C55 * (C55 - 1) * (C55 - 2) * xc_math::pow(rhoB, C55 - 3);
    tensor.upper[3] = -C61;
}

} // namespace excgrid::device::kernels
