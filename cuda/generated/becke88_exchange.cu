
// excgrid codegen source: the Becke 1988 GGA exchange functional.
// Formula from the B88 paper.

// Auto-generated file, do not modify
#include "excgrid/kernel.hpp"

// The excgrid GGA kernel skeleton (fresh authorship; BSD-3-Clause).
// Emits one excgrid::XcKernelValue function per GGA functional: the energy
// density, the spin-density derivatives, and the three sigma derivatives.
// It also emits the functional's SECOND- and THIRD-DERIVATIVE tiers: one
// function each, filling the contract's materialised matrix and symmetric
// third tensor from the same expression as the kernel.
// The matrix is the contract's upper triangle, row-major over the five
// components the kernel takes, in identifier order - the GGA tier's whole
// span.  The tensor is the same span's upper simplex (i <= j <= k), grouped
// by the largest component.  Which of them a caller's result is over is the
// caller's mask, and the registry re-packs the two; the kinetic-energy-density
// rows and columns are not emitted at all, because a GGA energy density does
// not read tau.
// No spin-edge branches: the definitions' Tiny guards keep every expression
// finite at the spin and gamma edges (the LDA skeleton's exact-limit
// machinery is not needed for the gradient-corrected forms, whose edge
// contributions vanish with the spin density).
// The banner and the kernel.hpp include are emitted by the calling .ey, which
// always precedes this skeleton, so they are not repeated here.

#include "excgrid/internal/asinh_over_x.hpp"
#include "excgrid/internal/xc_math.hpp"
#include "excgrid/xc_device_qualifiers.hpp"

#include <cmath>
#include <limits>

namespace excgrid::device::kernels {

EXCGRID_HD XcKernelValue
Becke88Exchange(double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
    (void)sigmaAb;

    constexpr double eps = std::numeric_limits<double>::epsilon();
    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;
    // The generator's sigma-edge guard.  Written here, not injected: the printer renders
    // a number below 1e-16 as "0.", and 1e-300 leaves sigma + guard == sigma.
    [[maybe_unused]] constexpr double SigmaGuard = 1e-300;

    XcKernelValue result;

    if (rhoA + rhoB < 2. * eps)
    {
        return result;
    }

    const double C589 = 4. * Pi;
    const double C590 = rhoA + 1e-16;
    const double C591 = rhoB + 1e-16;
    const double C592 = 1. / 3.;
    const double C593 = 4. / 3.;
    const double C594 = xc_math::sqrt(sigmaAa + SigmaGuard);
    const double C595 = xc_math::sqrt(sigmaBb + SigmaGuard);
    const double C596 = 3. / C589;
    const double C597 = xc_math::pow(C590, C593);
    const double C598 = xc_math::pow(C591, C593);
    const double C599 = C594 / C597;
    const double C600 = C595 / C598;
    const double C601 = xc_math::pow(C596, C592);
    const double C602 = 3. * C601;
    const double C603 = xc_math::pow(C599, 2);
    const double C604 = xc_math::pow(C600, 2);
    const double C605 = C602 / 2.;

    result.exc =
        -(xc_math::pow(rhoB, C593) *
              (C605 +
               0.0042 * C604 /
                   (xc_math::log(C600 + xc_math::sqrt(C604 + 1.)) * 0.0252 * C595 / C598 + 1.)) +
          xc_math::pow(rhoA, C593) *
              (C605 +
               0.0042 * C603 /
                   (xc_math::log(C599 + xc_math::sqrt(C603 + 1.)) * 0.0252 * C594 / C597 + 1.)));

    const double C609 = 1;
    const double C610 = C593 * xc_math::pow(C590, C593 - 1) * C609;
    const double C611 = (-C610 * xc_math::sqrt(sigmaAa + SigmaGuard)) / xc_math::pow(C597, 2);
    const double C612 = 2 * C599 * C611;

    result.vrhoA =
        (C611 * xc_math::pow(rhoA, C593) * 0.0042 * C603 * 0.0252 *
             xc_math::sqrt(sigmaAa + SigmaGuard) /
             ((C599 + xc_math::sqrt(C603 + 1.)) * C597 *
              xc_math::pow(xc_math::log(C599 + xc_math::sqrt(C603 + 1.)) * 0.0252 *
                                   xc_math::sqrt(sigmaAa + SigmaGuard) / C597 +
                               1.,
                           2)) -
         (C612 * xc_math::pow(rhoA, C593) *
              (0.0042 * (xc_math::log(C599 + xc_math::sqrt(C603 + 1.)) * 0.0252 *
                             xc_math::sqrt(sigmaAa + SigmaGuard) / C597 +
                         1.) -
               0.0042 * C603 * 0.0252 * xc_math::sqrt(sigmaAa + SigmaGuard) /
                   (2 * xc_math::sqrt(C603 + 1.) * (C599 + xc_math::sqrt(C603 + 1.)) * C597)) /
              xc_math::pow(xc_math::log(C599 + xc_math::sqrt(C603 + 1.)) * 0.0252 *
                                   xc_math::sqrt(sigmaAa + SigmaGuard) / C597 +
                               1.,
                           2) +
          C593 * xc_math::pow(rhoA, C593 - 1) *
              (C605 + 0.0042 * C603 /
                          (xc_math::log(C599 + xc_math::sqrt(C603 + 1.)) * 0.0252 *
                               xc_math::sqrt(sigmaAa + SigmaGuard) / C597 +
                           1.)))) +
        C610 * xc_math::pow(rhoA, C593) * -0.0042 * C603 *
            xc_math::log(C599 + xc_math::sqrt(C603 + 1.)) * 0.0252 *
            xc_math::sqrt(sigmaAa + SigmaGuard) /
            (xc_math::pow(C597, 2) *
             xc_math::pow(xc_math::log(C599 + xc_math::sqrt(C603 + 1.)) * 0.0252 *
                                  xc_math::sqrt(sigmaAa + SigmaGuard) / C597 +
                              1.,
                          2));

    const double C618 = 1;
    const double C619 = C593 * xc_math::pow(C591, C593 - 1) * C618;
    const double C620 = (-C619 * xc_math::sqrt(sigmaBb + SigmaGuard)) / xc_math::pow(C598, 2);
    const double C621 = 2 * C600 * C620;

    result.vrhoB =
        (C620 * xc_math::pow(rhoB, C593) * 0.0042 * C604 * 0.0252 *
             xc_math::sqrt(sigmaBb + SigmaGuard) /
             ((C600 + xc_math::sqrt(C604 + 1.)) * C598 *
              xc_math::pow(xc_math::log(C600 + xc_math::sqrt(C604 + 1.)) * 0.0252 *
                                   xc_math::sqrt(sigmaBb + SigmaGuard) / C598 +
                               1.,
                           2)) -
         (C621 * xc_math::pow(rhoB, C593) *
              (0.0042 * (xc_math::log(C600 + xc_math::sqrt(C604 + 1.)) * 0.0252 *
                             xc_math::sqrt(sigmaBb + SigmaGuard) / C598 +
                         1.) -
               0.0042 * C604 * 0.0252 * xc_math::sqrt(sigmaBb + SigmaGuard) /
                   (2 * xc_math::sqrt(C604 + 1.) * (C600 + xc_math::sqrt(C604 + 1.)) * C598)) /
              xc_math::pow(xc_math::log(C600 + xc_math::sqrt(C604 + 1.)) * 0.0252 *
                                   xc_math::sqrt(sigmaBb + SigmaGuard) / C598 +
                               1.,
                           2) +
          C593 * xc_math::pow(rhoB, C593 - 1) *
              (C605 + 0.0042 * C604 /
                          (xc_math::log(C600 + xc_math::sqrt(C604 + 1.)) * 0.0252 *
                               xc_math::sqrt(sigmaBb + SigmaGuard) / C598 +
                           1.)))) +
        C619 * xc_math::pow(rhoB, C593) * -0.0042 * C604 *
            xc_math::log(C600 + xc_math::sqrt(C604 + 1.)) * 0.0252 *
            xc_math::sqrt(sigmaBb + SigmaGuard) /
            (xc_math::pow(C598, 2) *
             xc_math::pow(xc_math::log(C600 + xc_math::sqrt(C604 + 1.)) * 0.0252 *
                                  xc_math::sqrt(sigmaBb + SigmaGuard) / C598 +
                              1.,
                          2));

    const double C627 = 1 / (2 * xc_math::sqrt(sigmaAa + SigmaGuard) * C597);
    const double C628 = 2 * C599 * C627;

    result.vsigmaAa =
        (xc_math::pow(rhoA, C593) * 0.0042 * C603 * 0.0252 *
             xc_math::log(C599 + xc_math::sqrt(C603 + 1.)) /
             (2 * xc_math::sqrt(sigmaAa + SigmaGuard) * C597 *
              xc_math::pow(xc_math::log(C599 + xc_math::sqrt(C603 + 1.)) * 0.0252 *
                                   xc_math::sqrt(sigmaAa + SigmaGuard) / C597 +
                               1.,
                           2)) -
         C628 * xc_math::pow(rhoA, C593) *
             (0.0042 * (xc_math::log(C599 + xc_math::sqrt(C603 + 1.)) * 0.0252 *
                            xc_math::sqrt(sigmaAa + SigmaGuard) / C597 +
                        1.) -
              0.0042 * C603 * 0.0252 * xc_math::sqrt(sigmaAa + SigmaGuard) /
                  (2 * xc_math::sqrt(C603 + 1.) * (C599 + xc_math::sqrt(C603 + 1.)) * C597)) /
             xc_math::pow(xc_math::log(C599 + xc_math::sqrt(C603 + 1.)) * 0.0252 *
                                  xc_math::sqrt(sigmaAa + SigmaGuard) / C597 +
                              1.,
                          2)) +
        C627 * xc_math::pow(rhoA, C593) * 0.0042 * C603 * 0.0252 *
            xc_math::sqrt(sigmaAa + SigmaGuard) /
            ((C599 + xc_math::sqrt(C603 + 1.)) * C597 *
             xc_math::pow(xc_math::log(C599 + xc_math::sqrt(C603 + 1.)) * 0.0252 *
                                  xc_math::sqrt(sigmaAa + SigmaGuard) / C597 +
                              1.,
                          2));

    result.vsigmaAb = 0;

    const double C629 = 1 / (2 * xc_math::sqrt(sigmaBb + SigmaGuard) * C598);
    const double C630 = 2 * C600 * C629;

    result.vsigmaBb =
        (xc_math::pow(rhoB, C593) * 0.0042 * C604 * 0.0252 *
             xc_math::log(C600 + xc_math::sqrt(C604 + 1.)) /
             (2 * xc_math::sqrt(sigmaBb + SigmaGuard) * C598 *
              xc_math::pow(xc_math::log(C600 + xc_math::sqrt(C604 + 1.)) * 0.0252 *
                                   xc_math::sqrt(sigmaBb + SigmaGuard) / C598 +
                               1.,
                           2)) -
         C630 * xc_math::pow(rhoB, C593) *
             (0.0042 * (xc_math::log(C600 + xc_math::sqrt(C604 + 1.)) * 0.0252 *
                            xc_math::sqrt(sigmaBb + SigmaGuard) / C598 +
                        1.) -
              0.0042 * C604 * 0.0252 * xc_math::sqrt(sigmaBb + SigmaGuard) /
                  (2 * xc_math::sqrt(C604 + 1.) * (C600 + xc_math::sqrt(C604 + 1.)) * C598)) /
             xc_math::pow(xc_math::log(C600 + xc_math::sqrt(C604 + 1.)) * 0.0252 *
                                  xc_math::sqrt(sigmaBb + SigmaGuard) / C598 +
                              1.,
                          2)) +
        C629 * xc_math::pow(rhoB, C593) * 0.0042 * C604 * 0.0252 *
            xc_math::sqrt(sigmaBb + SigmaGuard) /
            ((C600 + xc_math::sqrt(C604 + 1.)) * C598 *
             xc_math::pow(xc_math::log(C600 + xc_math::sqrt(C604 + 1.)) * 0.0252 *
                                  xc_math::sqrt(sigmaBb + SigmaGuard) / C598 +
                              1.,
                          2));

    return result;
}

EXCGRID_HD void Becke88ExchangeSecondDerivatives(double rhoA,
                                                 double rhoB,
                                                 double sigmaAa,
                                                 double sigmaAb,
                                                 double sigmaBb,
                                                 PointSecondDerivativeMatrix& matrix) {
    (void)sigmaAb;

    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;
    [[maybe_unused]] constexpr double SigmaGuard = 1e-300;

    if (rhoA + rhoB < 2. * std::numeric_limits<double>::epsilon())
    {
        return;
    }

    const double C46 = 4. * Pi;
    const double C47 = rhoA + 1e-16;
    const double C49 = sigmaAa + SigmaGuard;
    const double C51 = 1. / 3.;
    const double C52 = 4. / 3.;
    const double C53 = 3. / C46;
    const double C54 = xc_math::sqrt(C49);
    const double C56 = xc_math::pow(C47, C52);
    const double C58 = C54 / C56;
    const double C60 = xc_math::pow(C53, C51);
    const double C61 = 3. * C60;
    const double C62 = xc_math::pow(C58, 2);
    const double C64 = C61 / 2.;
    const double C69 = 1;
    const double C70 = C52 * xc_math::pow(C47, C52 - 1) * C69;
    const double C71 = (-C70 * xc_math::sqrt(C49)) / xc_math::pow(C56, 2);
    const double C72 = 2 * C58 * C71;
    const double C83 = C52 * (C52 - 1) * xc_math::pow(C47, C52 - 2) * xc_math::pow(C69, 2);
    const double C84 = C70 * C70 * xc_math::sqrt(C49) * 2 * C56 / xc_math::pow(C56, 4) -
                       C83 * xc_math::sqrt(C49) / xc_math::pow(C56, 2);
    const double C85 = 2 * xc_math::pow(C71, 2) + 2 * C58 * C84;
    const double C86 =
        C52 * xc_math::pow(rhoA, C52 - 1) * 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49);
    const double C87 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C88 =
        C71 * C86 / ((C58 + xc_math::sqrt(C62 + 1.)) * C56 * xc_math::pow(C87 + 1., 2));
    const double C89 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C90 = 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49) /
                       (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C91 = C52 * xc_math::pow(rhoA, C52 - 1) * (0.0042 * (C89 + 1.) - C90);
    const double C92 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C93 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C94 =
        C52 * (C52 - 1) * xc_math::pow(rhoA, C52 - 2) * (C64 + 0.0042 * C62 / (C93 + 1.));
    const double C95 =
        C62 * xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49);
    const double C96 = C70 * C52 * xc_math::pow(rhoA, C52 - 1) * -0.0042 * C95;
    const double C97 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C98 = (C88 - (C72 * C91 / xc_math::pow(C92 + 1., 2) + C94)) +
                       C96 / (xc_math::pow(C56, 2) * xc_math::pow(C97 + 1., 2));
    const double C99 = xc_math::pow(rhoA, C52) * 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49);
    const double C100 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C101 =
        C84 * C99 / ((C58 + xc_math::sqrt(C62 + 1.)) * C56 * xc_math::pow(C100 + 1., 2));
    const double C102 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C103 = (C58 + xc_math::sqrt(C62 + 1.)) * C56 * xc_math::pow(C102 + 1., 2) * C71 *
                        xc_math::pow(rhoA, C52) * 0.00010584 * xc_math::sqrt(C49);
    const double C104 = xc_math::pow(rhoA, C52) * 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49);
    const double C105 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C106 =
        (C58 + xc_math::sqrt(C62 + 1.)) * C56 * (C105 + 1.) * 0.0504 * xc_math::sqrt(C49);
    const double C107 =
        C106 / (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C108 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C109 = C107 + xc_math::pow(C108 + 1., 2) * C56 / (2 * xc_math::sqrt(C62 + 1.));
    const double C110 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C111 =
        xc_math::pow((C58 + xc_math::sqrt(C62 + 1.)) * C56 * xc_math::pow(C110 + 1., 2), 2);
    const double C112 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C113 = 0.00010584 * xc_math::sqrt(C49) /
                        (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C114 = xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56 *
                        0.00010584 * xc_math::sqrt(C49);
    const double C115 = C62 * 0.0252 * xc_math::sqrt(C49) * C56 *
                        (xc_math::sqrt(C62 + 1.) + (C58 + xc_math::sqrt(C62 + 1.)));
    const double C116 =
        xc_math::pow(2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56, 2);
    const double C117 = (2 * C114 - 0.0042 * C115 / xc_math::sqrt(C62 + 1.)) / C116;
    const double C118 = xc_math::pow(C112 + 1., 2) * C72 * xc_math::pow(rhoA, C52) * (C113 - C117);
    const double C119 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C120 = 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49) /
                        (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C121 = C72 * xc_math::pow(rhoA, C52) * (0.0042 * (C119 + 1.) - C120);
    const double C122 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C123 = C121 * (C122 + 1.) * 0.0504 * xc_math::sqrt(C49) /
                        (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C124 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C125 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C126 = 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49) /
                        (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C127 = C52 * xc_math::pow(rhoA, C52 - 1) * (0.0042 * (C125 + 1.) - C126);
    const double C128 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C129 =
        (C118 - C123) / xc_math::pow(C124 + 1., 4) + C127 / xc_math::pow(C128 + 1., 2);
    const double C130 = (C103 - C71 * C104 * C109) / C111 - C129;
    const double C131 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C132 = C62 * 0.0252 * xc_math::sqrt(C49) /
                        (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)));
    const double C133 = -0.0042 * (C132 + xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 *
                                              xc_math::sqrt(C49));
    const double C134 =
        xc_math::pow(C56, 2) * xc_math::pow(C131 + 1., 2) * C70 * xc_math::pow(rhoA, C52) * C133;
    const double C135 =
        C62 * xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49);
    const double C136 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C137 = C70 * xc_math::pow(rhoA, C52) * -0.0042 * C135 * xc_math::pow(C56, 2) *
                        (C136 + 1.) * 0.0504 * xc_math::sqrt(C49);
    const double C138 =
        C137 / (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C139 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C140 =
        (C134 - C138) / xc_math::pow(xc_math::pow(C56, 2) * xc_math::pow(C139 + 1., 2), 2);
    const double C141 = xc_math::pow(rhoA, C52) * 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49);
    const double C142 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C143 =
        (C58 + xc_math::sqrt(C62 + 1.)) * C56 * (C142 + 1.) * 0.0504 * xc_math::sqrt(C49);
    const double C144 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C145 =
        C143 / ((C58 + xc_math::sqrt(C62 + 1.)) * C56) + C56 * xc_math::pow(C144 + 1., 2);
    const double C146 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C147 =
        xc_math::pow((C58 + xc_math::sqrt(C62 + 1.)) * C56 * xc_math::pow(C146 + 1., 2), 2);
    const double C148 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C149 = C62 * 0.0252 * xc_math::sqrt(C49) * 2 * xc_math::sqrt(C62 + 1.) * C56;
    const double C150 =
        xc_math::pow(2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56, 2);
    const double C151 = 0.00010584 * xc_math::sqrt(C49) / ((C58 + xc_math::sqrt(C62 + 1.)) * C56) -
                        (-0.0042 * C149) / C150;
    const double C152 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C153 = 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49) /
                        (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C154 = C72 * xc_math::pow(rhoA, C52) * (0.0042 * (C152 + 1.) - C153);
    const double C155 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C156 =
        C154 * (C155 + 1.) * 0.0504 * xc_math::sqrt(C49) / ((C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C157 = xc_math::pow(C148 + 1., 2) * C72 * xc_math::pow(rhoA, C52) * C151 - C156;
    const double C158 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C159 =
        C52 * xc_math::pow(rhoA, C52 - 1) * 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49);
    const double C160 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C161 = C159 / ((C58 + xc_math::sqrt(C62 + 1.)) * C56 * xc_math::pow(C160 + 1., 2));
    const double C162 = (-C71 * C141 * C145) / C147 - (C157 / xc_math::pow(C158 + 1., 4) - C161);
    const double C163 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C164 = xc_math::pow(rhoA, C52) * -0.0042 * C62 * 0.0252 * xc_math::sqrt(C49);
    const double C165 = xc_math::pow(C56, 2) * xc_math::pow(C163 + 1., 2) * C70 * C164 /
                        (C58 + xc_math::sqrt(C62 + 1.));
    const double C166 =
        C62 * xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49);
    const double C167 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C168 = C70 * xc_math::pow(rhoA, C52) * -0.0042 * C166 * xc_math::pow(C56, 2) *
                        (C167 + 1.) * 0.0504 * xc_math::sqrt(C49);
    const double C169 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C170 = (C165 - C168 / ((C58 + xc_math::sqrt(C62 + 1.)) * C56)) /
                        xc_math::pow(xc_math::pow(C56, 2) * xc_math::pow(C169 + 1., 2), 2);
    const double C171 = xc_math::pow(rhoA, C52) * 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49);
    const double C172 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C173 =
        -2 * xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49);
    const double C174 =
        (C58 + xc_math::sqrt(C62 + 1.)) * C56 * (C172 + 1.) * C173 / xc_math::pow(C56, 2);
    const double C175 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C176 =
        C71 * C171 * (C174 + (C58 + xc_math::sqrt(C62 + 1.)) * xc_math::pow(C175 + 1., 2));
    const double C177 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C178 =
        xc_math::pow((C58 + xc_math::sqrt(C62 + 1.)) * C56 * xc_math::pow(C177 + 1., 2), 2);
    const double C179 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C180 =
        -0.0042 * xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49);
    const double C181 = C62 * 0.0252 * xc_math::sqrt(C49) * 2 * xc_math::sqrt(C62 + 1.) *
                        (C58 + xc_math::sqrt(C62 + 1.));
    const double C182 =
        xc_math::pow(2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56, 2);
    const double C183 = C180 / xc_math::pow(C56, 2) - (-0.0042 * C181) / C182;
    const double C184 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C185 = 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49) /
                        (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C186 = C72 * xc_math::pow(rhoA, C52) * (0.0042 * (C184 + 1.) - C185);
    const double C187 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C188 =
        -2 * xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49);
    const double C189 = xc_math::pow(C179 + 1., 2) * C72 * xc_math::pow(rhoA, C52) * C183 -
                        C186 * (C187 + 1.) * C188 / xc_math::pow(C56, 2);
    const double C190 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C191 =
        C62 * xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49);
    const double C192 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C193 = C52 * xc_math::pow(rhoA, C52 - 1) * -0.0042 * C191 /
                        (xc_math::pow(C56, 2) * xc_math::pow(C192 + 1., 2));
    const double C194 = (-C176) / C178 - (C189 / xc_math::pow(C190 + 1., 4) - C193);
    const double C195 =
        C62 * xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49);
    const double C196 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C197 =
        -2 * xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49);
    const double C198 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C199 = xc_math::pow(C56, 2) * (C196 + 1.) * C197 / xc_math::pow(C56, 2) +
                        2 * C56 * xc_math::pow(C198 + 1., 2);
    const double C200 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C201 = C70 * xc_math::pow(rhoA, C52) * -0.0042 * C195 * C199 /
                        xc_math::pow(xc_math::pow(C56, 2) * xc_math::pow(C200 + 1., 2), 2);
    const double C202 =
        (((C98 + C101) + (C130 + C140) * C72) + (C162 + C170) * C71) + (C194 - C201) * C70;
    const double C203 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C204 = 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49) /
                        (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C205 = C85 * xc_math::pow(rhoA, C52) * (0.0042 * (C203 + 1.) - C204);
    const double C206 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C207 =
        C62 * xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49);
    const double C208 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C209 = C83 * xc_math::pow(rhoA, C52) * -0.0042 * C207 /
                        (xc_math::pow(C56, 2) * xc_math::pow(C208 + 1., 2));
    matrix.upper[0] = (C202 - C205 / xc_math::pow(C206 + 1., 2)) + C209;

    matrix.upper[1] = 0;

    const double C77 = 1;
    const double C78 = C77 / (2 * xc_math::sqrt(C49) * C56);
    const double C79 = 2 * C58 * C78;
    const double C210 =
        (-C70 * C77 * 2 * xc_math::sqrt(C49)) / xc_math::pow(2 * xc_math::sqrt(C49) * C56, 2);
    const double C211 = 2 * C78 * C71 + 2 * C58 * C210;
    const double C212 =
        C52 * xc_math::pow(rhoA, C52 - 1) * 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49);
    const double C213 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C214 =
        C78 * C212 / ((C58 + xc_math::sqrt(C62 + 1.)) * C56 * xc_math::pow(C213 + 1., 2));
    const double C215 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C216 = 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49) /
                        (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C217 = C52 * xc_math::pow(rhoA, C52 - 1) * (0.0042 * (C215 + 1.) - C216);
    const double C218 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C219 = C52 * xc_math::pow(rhoA, C52 - 1) * 0.0042 * C62 * 0.0252 *
                        xc_math::log(C58 + xc_math::sqrt(C62 + 1.));
    const double C220 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C221 = C77 * C219 / (2 * xc_math::sqrt(C49) * C56 * xc_math::pow(C220 + 1., 2));
    const double C222 = xc_math::pow(rhoA, C52) * 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49);
    const double C223 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C224 =
        C210 * C222 / ((C58 + xc_math::sqrt(C62 + 1.)) * C56 * xc_math::pow(C223 + 1., 2));
    const double C225 = ((C214 - C79 * C217 / xc_math::pow(C218 + 1., 2)) + C221) + C224;
    const double C226 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C227 = (C58 + xc_math::sqrt(C62 + 1.)) * C56 * xc_math::pow(C226 + 1., 2) * C78 *
                        xc_math::pow(rhoA, C52) * 0.00010584 * xc_math::sqrt(C49);
    const double C228 = xc_math::pow(rhoA, C52) * 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49);
    const double C229 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C230 =
        (C58 + xc_math::sqrt(C62 + 1.)) * C56 * (C229 + 1.) * 0.0504 * xc_math::sqrt(C49);
    const double C231 =
        C230 / (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C232 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C233 = C231 + xc_math::pow(C232 + 1., 2) * C56 / (2 * xc_math::sqrt(C62 + 1.));
    const double C234 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C235 =
        xc_math::pow((C58 + xc_math::sqrt(C62 + 1.)) * C56 * xc_math::pow(C234 + 1., 2), 2);
    const double C236 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C237 = 0.00010584 * xc_math::sqrt(C49) /
                        (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C238 = xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56 *
                        0.00010584 * xc_math::sqrt(C49);
    const double C239 = C62 * 0.0252 * xc_math::sqrt(C49) * C56 *
                        (xc_math::sqrt(C62 + 1.) + (C58 + xc_math::sqrt(C62 + 1.)));
    const double C240 =
        xc_math::pow(2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56, 2);
    const double C241 = (2 * C238 - 0.0042 * C239 / xc_math::sqrt(C62 + 1.)) / C240;
    const double C242 = xc_math::pow(C236 + 1., 2) * C79 * xc_math::pow(rhoA, C52) * (C237 - C241);
    const double C243 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C244 = 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49) /
                        (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C245 = C79 * xc_math::pow(rhoA, C52) * (0.0042 * (C243 + 1.) - C244);
    const double C246 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C247 = C245 * (C246 + 1.) * 0.0504 * xc_math::sqrt(C49) /
                        (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C248 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C249 =
        (C227 - C78 * C228 * C233) / C235 - (C242 - C247) / xc_math::pow(C248 + 1., 4);
    const double C250 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C251 =
        0.0252 * C62 / (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)));
    const double C252 = xc_math::pow(rhoA, C52) * 0.0042 *
                        (C251 + 0.0252 * xc_math::log(C58 + xc_math::sqrt(C62 + 1.)));
    const double C253 = xc_math::sqrt(C49) * C56 * xc_math::pow(C250 + 1., 2) * C77 * C252;
    const double C254 = xc_math::pow(rhoA, C52) * 0.0042 * C62 * 0.0252 *
                        xc_math::log(C58 + xc_math::sqrt(C62 + 1.));
    const double C255 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C256 = xc_math::sqrt(C49) * C56 * (C255 + 1.) * 0.0504 * xc_math::sqrt(C49);
    const double C257 =
        C77 * C254 * C256 / (xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C258 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C259 = xc_math::pow(2 * xc_math::sqrt(C49) * C56 * xc_math::pow(C258 + 1., 2), 2);
    const double C260 = xc_math::pow(rhoA, C52) * 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49);
    const double C261 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C262 =
        (C58 + xc_math::sqrt(C62 + 1.)) * C56 * (C261 + 1.) * 0.0504 * xc_math::sqrt(C49);
    const double C263 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C264 =
        C262 / ((C58 + xc_math::sqrt(C62 + 1.)) * C56) + C56 * xc_math::pow(C263 + 1., 2);
    const double C265 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C266 =
        xc_math::pow((C58 + xc_math::sqrt(C62 + 1.)) * C56 * xc_math::pow(C265 + 1., 2), 2);
    const double C267 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C268 = C62 * 0.0252 * xc_math::sqrt(C49) * 2 * xc_math::sqrt(C62 + 1.) * C56;
    const double C269 =
        xc_math::pow(2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56, 2);
    const double C270 = 0.00010584 * xc_math::sqrt(C49) / ((C58 + xc_math::sqrt(C62 + 1.)) * C56) -
                        (-0.0042 * C268) / C269;
    const double C271 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C272 = 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49) /
                        (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C273 = C79 * xc_math::pow(rhoA, C52) * (0.0042 * (C271 + 1.) - C272);
    const double C274 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C275 =
        C273 * (C274 + 1.) * 0.0504 * xc_math::sqrt(C49) / ((C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C276 = xc_math::pow(C267 + 1., 2) * C79 * xc_math::pow(rhoA, C52) * C270 - C275;
    const double C277 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C278 = (-C78 * C260 * C264) / C266 - C276 / xc_math::pow(C277 + 1., 4);
    const double C279 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C280 = xc_math::sqrt(C49) * C56 * xc_math::pow(C279 + 1., 2) * C77 *
                        xc_math::pow(rhoA, C52) * 0.00010584 * C62;
    const double C281 = xc_math::pow(rhoA, C52) * 0.0042 * C62 * 0.0252 *
                        xc_math::log(C58 + xc_math::sqrt(C62 + 1.));
    const double C282 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C283 = xc_math::sqrt(C49) * C56 * (C282 + 1.) * 0.0504 * xc_math::sqrt(C49);
    const double C284 = C77 * C281 * 2 * C283 / ((C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C285 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C286 = xc_math::pow(2 * xc_math::sqrt(C49) * C56 * xc_math::pow(C285 + 1., 2), 2);
    const double C287 = (2 * C280 / (C58 + xc_math::sqrt(C62 + 1.)) - C284) / C286;
    const double C288 = (C225 + (C249 + (2 * C253 - C257) / C259) * C72) + (C278 + C287) * C71;
    const double C289 = xc_math::pow(rhoA, C52) * 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49);
    const double C290 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C291 =
        -2 * xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49);
    const double C292 =
        (C58 + xc_math::sqrt(C62 + 1.)) * C56 * (C290 + 1.) * C291 / xc_math::pow(C56, 2);
    const double C293 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C294 =
        C78 * C289 * (C292 + (C58 + xc_math::sqrt(C62 + 1.)) * xc_math::pow(C293 + 1., 2));
    const double C295 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C296 =
        xc_math::pow((C58 + xc_math::sqrt(C62 + 1.)) * C56 * xc_math::pow(C295 + 1., 2), 2);
    const double C297 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C298 =
        -0.0042 * xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49);
    const double C299 = C62 * 0.0252 * xc_math::sqrt(C49) * 2 * xc_math::sqrt(C62 + 1.) *
                        (C58 + xc_math::sqrt(C62 + 1.));
    const double C300 =
        xc_math::pow(2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56, 2);
    const double C301 = C298 / xc_math::pow(C56, 2) - (-0.0042 * C299) / C300;
    const double C302 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C303 = 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49) /
                        (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C304 = C79 * xc_math::pow(rhoA, C52) * (0.0042 * (C302 + 1.) - C303);
    const double C305 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C306 =
        -2 * xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49);
    const double C307 = xc_math::pow(C297 + 1., 2) * C79 * xc_math::pow(rhoA, C52) * C301 -
                        C304 * (C305 + 1.) * C306 / xc_math::pow(C56, 2);
    const double C308 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C309 = xc_math::pow(rhoA, C52) * 0.0042 * C62 * 0.0252 *
                        xc_math::log(C58 + xc_math::sqrt(C62 + 1.));
    const double C310 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C311 =
        -2 * xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49);
    const double C312 = xc_math::sqrt(C49) * C56 * (C310 + 1.) * C311 / xc_math::pow(C56, 2);
    const double C313 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C314 = C77 * C309 * 2 * (C312 + xc_math::sqrt(C49) * xc_math::pow(C313 + 1., 2));
    const double C315 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C316 = xc_math::pow(2 * xc_math::sqrt(C49) * C56 * xc_math::pow(C315 + 1., 2), 2);
    const double C317 = ((-C294) / C296 - C307 / xc_math::pow(C308 + 1., 4)) - C314 / C316;
    const double C318 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    const double C319 = 0.0042 * C62 * 0.0252 * xc_math::sqrt(C49) /
                        (2 * xc_math::sqrt(C62 + 1.) * (C58 + xc_math::sqrt(C62 + 1.)) * C56);
    const double C320 = C211 * xc_math::pow(rhoA, C52) * (0.0042 * (C318 + 1.) - C319);
    const double C321 =
        xc_math::log(C58 + xc_math::sqrt(C62 + 1.)) * 0.0252 * xc_math::sqrt(C49) / C56;
    matrix.upper[2] = (C288 + C317 * C70) - C320 / xc_math::pow(C321 + 1., 2);

    matrix.upper[3] = 0;

    matrix.upper[4] = 0;

    const double C48 = rhoB + 1e-16;
    const double C50 = sigmaBb + SigmaGuard;
    const double C55 = xc_math::sqrt(C50);
    const double C57 = xc_math::pow(C48, C52);
    const double C59 = C55 / C57;
    const double C63 = xc_math::pow(C59, 2);
    const double C73 = 1;
    const double C74 = C52 * xc_math::pow(C48, C52 - 1) * C73;
    const double C75 = (-C74 * xc_math::sqrt(C50)) / xc_math::pow(C57, 2);
    const double C76 = 2 * C59 * C75;
    const double C322 = C52 * (C52 - 1) * xc_math::pow(C48, C52 - 2) * xc_math::pow(C73, 2);
    const double C323 = C74 * C74 * xc_math::sqrt(C50) * 2 * C57 / xc_math::pow(C57, 4) -
                        C322 * xc_math::sqrt(C50) / xc_math::pow(C57, 2);
    const double C324 = 2 * xc_math::pow(C75, 2) + 2 * C59 * C323;
    const double C325 =
        C52 * xc_math::pow(rhoB, C52 - 1) * 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50);
    const double C326 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C327 =
        C75 * C325 / ((C59 + xc_math::sqrt(C63 + 1.)) * C57 * xc_math::pow(C326 + 1., 2));
    const double C328 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C329 = 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50) /
                        (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C330 = C52 * xc_math::pow(rhoB, C52 - 1) * (0.0042 * (C328 + 1.) - C329);
    const double C331 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C332 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C333 =
        C52 * (C52 - 1) * xc_math::pow(rhoB, C52 - 2) * (C64 + 0.0042 * C63 / (C332 + 1.));
    const double C334 =
        C63 * xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50);
    const double C335 = C74 * C52 * xc_math::pow(rhoB, C52 - 1) * -0.0042 * C334;
    const double C336 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C337 = (C327 - (C76 * C330 / xc_math::pow(C331 + 1., 2) + C333)) +
                        C335 / (xc_math::pow(C57, 2) * xc_math::pow(C336 + 1., 2));
    const double C338 = xc_math::pow(rhoB, C52) * 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50);
    const double C339 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C340 =
        C323 * C338 / ((C59 + xc_math::sqrt(C63 + 1.)) * C57 * xc_math::pow(C339 + 1., 2));
    const double C341 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C342 = (C59 + xc_math::sqrt(C63 + 1.)) * C57 * xc_math::pow(C341 + 1., 2) * C75 *
                        xc_math::pow(rhoB, C52) * 0.00010584 * xc_math::sqrt(C50);
    const double C343 = xc_math::pow(rhoB, C52) * 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50);
    const double C344 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C345 =
        (C59 + xc_math::sqrt(C63 + 1.)) * C57 * (C344 + 1.) * 0.0504 * xc_math::sqrt(C50);
    const double C346 =
        C345 / (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C347 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C348 = C346 + xc_math::pow(C347 + 1., 2) * C57 / (2 * xc_math::sqrt(C63 + 1.));
    const double C349 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C350 =
        xc_math::pow((C59 + xc_math::sqrt(C63 + 1.)) * C57 * xc_math::pow(C349 + 1., 2), 2);
    const double C351 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C352 = 0.00010584 * xc_math::sqrt(C50) /
                        (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C353 = xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57 *
                        0.00010584 * xc_math::sqrt(C50);
    const double C354 = C63 * 0.0252 * xc_math::sqrt(C50) * C57 *
                        (xc_math::sqrt(C63 + 1.) + (C59 + xc_math::sqrt(C63 + 1.)));
    const double C355 =
        xc_math::pow(2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57, 2);
    const double C356 = (2 * C353 - 0.0042 * C354 / xc_math::sqrt(C63 + 1.)) / C355;
    const double C357 = xc_math::pow(C351 + 1., 2) * C76 * xc_math::pow(rhoB, C52) * (C352 - C356);
    const double C358 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C359 = 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50) /
                        (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C360 = C76 * xc_math::pow(rhoB, C52) * (0.0042 * (C358 + 1.) - C359);
    const double C361 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C362 = C360 * (C361 + 1.) * 0.0504 * xc_math::sqrt(C50) /
                        (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C363 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C364 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C365 = 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50) /
                        (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C366 = C52 * xc_math::pow(rhoB, C52 - 1) * (0.0042 * (C364 + 1.) - C365);
    const double C367 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C368 =
        (C357 - C362) / xc_math::pow(C363 + 1., 4) + C366 / xc_math::pow(C367 + 1., 2);
    const double C369 = (C342 - C75 * C343 * C348) / C350 - C368;
    const double C370 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C371 = C63 * 0.0252 * xc_math::sqrt(C50) /
                        (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)));
    const double C372 = -0.0042 * (C371 + xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 *
                                              xc_math::sqrt(C50));
    const double C373 =
        xc_math::pow(C57, 2) * xc_math::pow(C370 + 1., 2) * C74 * xc_math::pow(rhoB, C52) * C372;
    const double C374 =
        C63 * xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50);
    const double C375 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C376 = C74 * xc_math::pow(rhoB, C52) * -0.0042 * C374 * xc_math::pow(C57, 2) *
                        (C375 + 1.) * 0.0504 * xc_math::sqrt(C50);
    const double C377 =
        C376 / (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C378 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C379 =
        (C373 - C377) / xc_math::pow(xc_math::pow(C57, 2) * xc_math::pow(C378 + 1., 2), 2);
    const double C380 = xc_math::pow(rhoB, C52) * 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50);
    const double C381 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C382 =
        (C59 + xc_math::sqrt(C63 + 1.)) * C57 * (C381 + 1.) * 0.0504 * xc_math::sqrt(C50);
    const double C383 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C384 =
        C382 / ((C59 + xc_math::sqrt(C63 + 1.)) * C57) + C57 * xc_math::pow(C383 + 1., 2);
    const double C385 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C386 =
        xc_math::pow((C59 + xc_math::sqrt(C63 + 1.)) * C57 * xc_math::pow(C385 + 1., 2), 2);
    const double C387 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C388 = C63 * 0.0252 * xc_math::sqrt(C50) * 2 * xc_math::sqrt(C63 + 1.) * C57;
    const double C389 =
        xc_math::pow(2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57, 2);
    const double C390 = 0.00010584 * xc_math::sqrt(C50) / ((C59 + xc_math::sqrt(C63 + 1.)) * C57) -
                        (-0.0042 * C388) / C389;
    const double C391 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C392 = 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50) /
                        (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C393 = C76 * xc_math::pow(rhoB, C52) * (0.0042 * (C391 + 1.) - C392);
    const double C394 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C395 =
        C393 * (C394 + 1.) * 0.0504 * xc_math::sqrt(C50) / ((C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C396 = xc_math::pow(C387 + 1., 2) * C76 * xc_math::pow(rhoB, C52) * C390 - C395;
    const double C397 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C398 =
        C52 * xc_math::pow(rhoB, C52 - 1) * 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50);
    const double C399 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C400 = C398 / ((C59 + xc_math::sqrt(C63 + 1.)) * C57 * xc_math::pow(C399 + 1., 2));
    const double C401 = (-C75 * C380 * C384) / C386 - (C396 / xc_math::pow(C397 + 1., 4) - C400);
    const double C402 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C403 = xc_math::pow(rhoB, C52) * -0.0042 * C63 * 0.0252 * xc_math::sqrt(C50);
    const double C404 = xc_math::pow(C57, 2) * xc_math::pow(C402 + 1., 2) * C74 * C403 /
                        (C59 + xc_math::sqrt(C63 + 1.));
    const double C405 =
        C63 * xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50);
    const double C406 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C407 = C74 * xc_math::pow(rhoB, C52) * -0.0042 * C405 * xc_math::pow(C57, 2) *
                        (C406 + 1.) * 0.0504 * xc_math::sqrt(C50);
    const double C408 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C409 = (C404 - C407 / ((C59 + xc_math::sqrt(C63 + 1.)) * C57)) /
                        xc_math::pow(xc_math::pow(C57, 2) * xc_math::pow(C408 + 1., 2), 2);
    const double C410 = xc_math::pow(rhoB, C52) * 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50);
    const double C411 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C412 =
        -2 * xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50);
    const double C413 =
        (C59 + xc_math::sqrt(C63 + 1.)) * C57 * (C411 + 1.) * C412 / xc_math::pow(C57, 2);
    const double C414 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C415 =
        C75 * C410 * (C413 + (C59 + xc_math::sqrt(C63 + 1.)) * xc_math::pow(C414 + 1., 2));
    const double C416 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C417 =
        xc_math::pow((C59 + xc_math::sqrt(C63 + 1.)) * C57 * xc_math::pow(C416 + 1., 2), 2);
    const double C418 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C419 =
        -0.0042 * xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50);
    const double C420 = C63 * 0.0252 * xc_math::sqrt(C50) * 2 * xc_math::sqrt(C63 + 1.) *
                        (C59 + xc_math::sqrt(C63 + 1.));
    const double C421 =
        xc_math::pow(2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57, 2);
    const double C422 = C419 / xc_math::pow(C57, 2) - (-0.0042 * C420) / C421;
    const double C423 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C424 = 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50) /
                        (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C425 = C76 * xc_math::pow(rhoB, C52) * (0.0042 * (C423 + 1.) - C424);
    const double C426 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C427 =
        -2 * xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50);
    const double C428 = xc_math::pow(C418 + 1., 2) * C76 * xc_math::pow(rhoB, C52) * C422 -
                        C425 * (C426 + 1.) * C427 / xc_math::pow(C57, 2);
    const double C429 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C430 =
        C63 * xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50);
    const double C431 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C432 = C52 * xc_math::pow(rhoB, C52 - 1) * -0.0042 * C430 /
                        (xc_math::pow(C57, 2) * xc_math::pow(C431 + 1., 2));
    const double C433 = (-C415) / C417 - (C428 / xc_math::pow(C429 + 1., 4) - C432);
    const double C434 =
        C63 * xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50);
    const double C435 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C436 =
        -2 * xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50);
    const double C437 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C438 = xc_math::pow(C57, 2) * (C435 + 1.) * C436 / xc_math::pow(C57, 2) +
                        2 * C57 * xc_math::pow(C437 + 1., 2);
    const double C439 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C440 = C74 * xc_math::pow(rhoB, C52) * -0.0042 * C434 * C438 /
                        xc_math::pow(xc_math::pow(C57, 2) * xc_math::pow(C439 + 1., 2), 2);
    const double C441 =
        (((C337 + C340) + (C369 + C379) * C76) + (C401 + C409) * C75) + (C433 - C440) * C74;
    const double C442 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C443 = 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50) /
                        (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C444 = C324 * xc_math::pow(rhoB, C52) * (0.0042 * (C442 + 1.) - C443);
    const double C445 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C446 =
        C63 * xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50);
    const double C447 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C448 = C322 * xc_math::pow(rhoB, C52) * -0.0042 * C446 /
                        (xc_math::pow(C57, 2) * xc_math::pow(C447 + 1., 2));
    matrix.upper[5] = (C441 - C444 / xc_math::pow(C445 + 1., 2)) + C448;

    matrix.upper[6] = 0;

    matrix.upper[7] = 0;

    const double C80 = 1;
    const double C81 = C80 / (2 * xc_math::sqrt(C50) * C57);
    const double C82 = 2 * C59 * C81;
    const double C449 =
        (-C74 * C80 * 2 * xc_math::sqrt(C50)) / xc_math::pow(2 * xc_math::sqrt(C50) * C57, 2);
    const double C450 = 2 * C81 * C75 + 2 * C59 * C449;
    const double C451 =
        C52 * xc_math::pow(rhoB, C52 - 1) * 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50);
    const double C452 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C453 =
        C81 * C451 / ((C59 + xc_math::sqrt(C63 + 1.)) * C57 * xc_math::pow(C452 + 1., 2));
    const double C454 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C455 = 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50) /
                        (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C456 = C52 * xc_math::pow(rhoB, C52 - 1) * (0.0042 * (C454 + 1.) - C455);
    const double C457 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C458 = C52 * xc_math::pow(rhoB, C52 - 1) * 0.0042 * C63 * 0.0252 *
                        xc_math::log(C59 + xc_math::sqrt(C63 + 1.));
    const double C459 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C460 = C80 * C458 / (2 * xc_math::sqrt(C50) * C57 * xc_math::pow(C459 + 1., 2));
    const double C461 = xc_math::pow(rhoB, C52) * 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50);
    const double C462 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C463 =
        C449 * C461 / ((C59 + xc_math::sqrt(C63 + 1.)) * C57 * xc_math::pow(C462 + 1., 2));
    const double C464 = ((C453 - C82 * C456 / xc_math::pow(C457 + 1., 2)) + C460) + C463;
    const double C465 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C466 = (C59 + xc_math::sqrt(C63 + 1.)) * C57 * xc_math::pow(C465 + 1., 2) * C81 *
                        xc_math::pow(rhoB, C52) * 0.00010584 * xc_math::sqrt(C50);
    const double C467 = xc_math::pow(rhoB, C52) * 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50);
    const double C468 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C469 =
        (C59 + xc_math::sqrt(C63 + 1.)) * C57 * (C468 + 1.) * 0.0504 * xc_math::sqrt(C50);
    const double C470 =
        C469 / (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C471 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C472 = C470 + xc_math::pow(C471 + 1., 2) * C57 / (2 * xc_math::sqrt(C63 + 1.));
    const double C473 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C474 =
        xc_math::pow((C59 + xc_math::sqrt(C63 + 1.)) * C57 * xc_math::pow(C473 + 1., 2), 2);
    const double C475 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C476 = 0.00010584 * xc_math::sqrt(C50) /
                        (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C477 = xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57 *
                        0.00010584 * xc_math::sqrt(C50);
    const double C478 = C63 * 0.0252 * xc_math::sqrt(C50) * C57 *
                        (xc_math::sqrt(C63 + 1.) + (C59 + xc_math::sqrt(C63 + 1.)));
    const double C479 =
        xc_math::pow(2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57, 2);
    const double C480 = (2 * C477 - 0.0042 * C478 / xc_math::sqrt(C63 + 1.)) / C479;
    const double C481 = xc_math::pow(C475 + 1., 2) * C82 * xc_math::pow(rhoB, C52) * (C476 - C480);
    const double C482 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C483 = 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50) /
                        (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C484 = C82 * xc_math::pow(rhoB, C52) * (0.0042 * (C482 + 1.) - C483);
    const double C485 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C486 = C484 * (C485 + 1.) * 0.0504 * xc_math::sqrt(C50) /
                        (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C487 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C488 =
        (C466 - C81 * C467 * C472) / C474 - (C481 - C486) / xc_math::pow(C487 + 1., 4);
    const double C489 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C490 =
        0.0252 * C63 / (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)));
    const double C491 = xc_math::pow(rhoB, C52) * 0.0042 *
                        (C490 + 0.0252 * xc_math::log(C59 + xc_math::sqrt(C63 + 1.)));
    const double C492 = xc_math::sqrt(C50) * C57 * xc_math::pow(C489 + 1., 2) * C80 * C491;
    const double C493 = xc_math::pow(rhoB, C52) * 0.0042 * C63 * 0.0252 *
                        xc_math::log(C59 + xc_math::sqrt(C63 + 1.));
    const double C494 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C495 = xc_math::sqrt(C50) * C57 * (C494 + 1.) * 0.0504 * xc_math::sqrt(C50);
    const double C496 =
        C80 * C493 * C495 / (xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C497 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C498 = xc_math::pow(2 * xc_math::sqrt(C50) * C57 * xc_math::pow(C497 + 1., 2), 2);
    const double C499 = xc_math::pow(rhoB, C52) * 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50);
    const double C500 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C501 =
        (C59 + xc_math::sqrt(C63 + 1.)) * C57 * (C500 + 1.) * 0.0504 * xc_math::sqrt(C50);
    const double C502 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C503 =
        C501 / ((C59 + xc_math::sqrt(C63 + 1.)) * C57) + C57 * xc_math::pow(C502 + 1., 2);
    const double C504 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C505 =
        xc_math::pow((C59 + xc_math::sqrt(C63 + 1.)) * C57 * xc_math::pow(C504 + 1., 2), 2);
    const double C506 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C507 = C63 * 0.0252 * xc_math::sqrt(C50) * 2 * xc_math::sqrt(C63 + 1.) * C57;
    const double C508 =
        xc_math::pow(2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57, 2);
    const double C509 = 0.00010584 * xc_math::sqrt(C50) / ((C59 + xc_math::sqrt(C63 + 1.)) * C57) -
                        (-0.0042 * C507) / C508;
    const double C510 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C511 = 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50) /
                        (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C512 = C82 * xc_math::pow(rhoB, C52) * (0.0042 * (C510 + 1.) - C511);
    const double C513 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C514 =
        C512 * (C513 + 1.) * 0.0504 * xc_math::sqrt(C50) / ((C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C515 = xc_math::pow(C506 + 1., 2) * C82 * xc_math::pow(rhoB, C52) * C509 - C514;
    const double C516 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C517 = (-C81 * C499 * C503) / C505 - C515 / xc_math::pow(C516 + 1., 4);
    const double C518 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C519 = xc_math::sqrt(C50) * C57 * xc_math::pow(C518 + 1., 2) * C80 *
                        xc_math::pow(rhoB, C52) * 0.00010584 * C63;
    const double C520 = xc_math::pow(rhoB, C52) * 0.0042 * C63 * 0.0252 *
                        xc_math::log(C59 + xc_math::sqrt(C63 + 1.));
    const double C521 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C522 = xc_math::sqrt(C50) * C57 * (C521 + 1.) * 0.0504 * xc_math::sqrt(C50);
    const double C523 = C80 * C520 * 2 * C522 / ((C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C524 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C525 = xc_math::pow(2 * xc_math::sqrt(C50) * C57 * xc_math::pow(C524 + 1., 2), 2);
    const double C526 = (2 * C519 / (C59 + xc_math::sqrt(C63 + 1.)) - C523) / C525;
    const double C527 = (C464 + (C488 + (2 * C492 - C496) / C498) * C76) + (C517 + C526) * C75;
    const double C528 = xc_math::pow(rhoB, C52) * 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50);
    const double C529 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C530 =
        -2 * xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50);
    const double C531 =
        (C59 + xc_math::sqrt(C63 + 1.)) * C57 * (C529 + 1.) * C530 / xc_math::pow(C57, 2);
    const double C532 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C533 =
        C81 * C528 * (C531 + (C59 + xc_math::sqrt(C63 + 1.)) * xc_math::pow(C532 + 1., 2));
    const double C534 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C535 =
        xc_math::pow((C59 + xc_math::sqrt(C63 + 1.)) * C57 * xc_math::pow(C534 + 1., 2), 2);
    const double C536 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C537 =
        -0.0042 * xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50);
    const double C538 = C63 * 0.0252 * xc_math::sqrt(C50) * 2 * xc_math::sqrt(C63 + 1.) *
                        (C59 + xc_math::sqrt(C63 + 1.));
    const double C539 =
        xc_math::pow(2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57, 2);
    const double C540 = C537 / xc_math::pow(C57, 2) - (-0.0042 * C538) / C539;
    const double C541 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C542 = 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50) /
                        (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C543 = C82 * xc_math::pow(rhoB, C52) * (0.0042 * (C541 + 1.) - C542);
    const double C544 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C545 =
        -2 * xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50);
    const double C546 = xc_math::pow(C536 + 1., 2) * C82 * xc_math::pow(rhoB, C52) * C540 -
                        C543 * (C544 + 1.) * C545 / xc_math::pow(C57, 2);
    const double C547 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C548 = xc_math::pow(rhoB, C52) * 0.0042 * C63 * 0.0252 *
                        xc_math::log(C59 + xc_math::sqrt(C63 + 1.));
    const double C549 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C550 =
        -2 * xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50);
    const double C551 = xc_math::sqrt(C50) * C57 * (C549 + 1.) * C550 / xc_math::pow(C57, 2);
    const double C552 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C553 = C80 * C548 * 2 * (C551 + xc_math::sqrt(C50) * xc_math::pow(C552 + 1., 2));
    const double C554 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C555 = xc_math::pow(2 * xc_math::sqrt(C50) * C57 * xc_math::pow(C554 + 1., 2), 2);
    const double C556 = ((-C533) / C535 - C546 / xc_math::pow(C547 + 1., 4)) - C553 / C555;
    const double C557 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    const double C558 = 0.0042 * C63 * 0.0252 * xc_math::sqrt(C50) /
                        (2 * xc_math::sqrt(C63 + 1.) * (C59 + xc_math::sqrt(C63 + 1.)) * C57);
    const double C559 = C450 * xc_math::pow(rhoB, C52) * (0.0042 * (C557 + 1.) - C558);
    const double C560 =
        xc_math::log(C59 + xc_math::sqrt(C63 + 1.)) * 0.0252 * xc_math::sqrt(C50) / C57;
    matrix.upper[8] = (C527 + C556 * C74) - C559 / xc_math::pow(C560 + 1., 2);

    const double C561 = rhoA + 1e-16;
    const double C562 = 4. / 3.;
    const double C563 = xc_math::sqrt(sigmaAa);
    const double C564 = xc_math::pow(C561, C562);
    const double C565 = C563 / C564;
    const double C566 = excgrid::internal::AsinhOverX(C565);
    const double C567 = xc_math::pow(C565, 2);
    const double C568 = C567 * C566;
    const double C569 = C567 + 1;
    const double C570 = 0.0252 * C568;
    const double C571 = xc_math::sqrt(C569);
    const double C572 = C570 + 1;
    const double C573 = 1 / C571;
    const double C574 = C566 + C573;
    matrix.upper[9] = xc_math::pow(rhoA, C562) * 0.00010584 *
                      ((C572 * (C567 + 2) * xc_math::pow(C573, 3) + 3 * C572 * C574) -
                       0.0504 * C567 * xc_math::pow(C574, 2)) /
                      (xc_math::pow(C572, 3) * 4 * xc_math::pow(C561, 16. / 3.));

    matrix.upper[10] = 0;

    matrix.upper[11] = 0;

    matrix.upper[12] = 0;

    matrix.upper[13] = 0;

    const double C575 = rhoB + 1e-16;
    const double C576 = 4. / 3.;
    const double C577 = xc_math::sqrt(sigmaBb);
    const double C578 = xc_math::pow(C575, C576);
    const double C579 = C577 / C578;
    const double C580 = excgrid::internal::AsinhOverX(C579);
    const double C581 = xc_math::pow(C579, 2);
    const double C582 = C581 * C580;
    const double C583 = C581 + 1;
    const double C584 = 0.0252 * C582;
    const double C585 = xc_math::sqrt(C583);
    const double C586 = C584 + 1;
    const double C587 = 1 / C585;
    const double C588 = C580 + C587;
    matrix.upper[14] = xc_math::pow(rhoB, C576) * 0.00010584 *
                       ((C586 * (C581 + 2) * xc_math::pow(C587, 3) + 3 * C586 * C588) -
                        0.0504 * C581 * xc_math::pow(C588, 2)) /
                       (xc_math::pow(C586, 3) * 4 * xc_math::pow(C575, 16. / 3.));
}

EXCGRID_HD void Becke88ExchangeThirdDerivatives(double rhoA,
                                                double rhoB,
                                                double sigmaAa,
                                                double sigmaAb,
                                                double sigmaBb,
                                                PointThirdDerivativeTensor& tensor) {
    (void)sigmaAb;

    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;
    // The third tier differentiates the guarded radical three times; its s^4
    // chains underflow a 1e-300 guard, so this function uses a larger one,
    // still invisible above sigma ~ 1e-29.
    [[maybe_unused]] constexpr double SigmaGuard = 1e-45;

    if (rhoA + rhoB < 2. * std::numeric_limits<double>::epsilon())
    {
        return;
    }

    const double C631 = 4. * Pi;
    const double C632 = rhoA + 1e-16;
    const double C634 = sigmaAa + SigmaGuard;
    const double C636 = 1. / 3.;
    const double C637 = 4. / 3.;
    const double C638 = 3. / C631;
    const double C639 = xc_math::sqrt(C634);
    const double C641 = xc_math::pow(C632, C637);
    const double C643 = C639 / C641;
    const double C645 = xc_math::pow(C638, C636);
    const double C646 = 3. * C645;
    const double C647 = xc_math::pow(C643, 2);
    const double C649 = C646 / 2.;
    const double C651 = 1;
    const double C652 = C637 * xc_math::pow(C632, C637 - 1) * C651;
    const double C653 = (-C652 * xc_math::sqrt(C634)) / xc_math::pow(C641, 2);
    const double C654 = 2 * C643 * C653;
    const double C793 = C637 * (C637 - 1) * xc_math::pow(C632, C637 - 2) * xc_math::pow(C651, 2);
    const double C794 = C652 * C652 * xc_math::sqrt(C634) * 2 * C641 / xc_math::pow(C641, 4) -
                        C793 * xc_math::sqrt(C634) / xc_math::pow(C641, 2);
    const double C795 = 2 * xc_math::pow(C653, 2) + 2 * C643 * C794;
    const double C665 = C637 * (C637 - 1) * xc_math::pow(C632, C637 - 2) * xc_math::pow(C651, 2);
    const double C666 = C652 * C652 * xc_math::sqrt(C634) * 2 * C641 / xc_math::pow(C641, 4) -
                        C665 * xc_math::sqrt(C634) / xc_math::pow(C641, 2);
    const double C667 = 2 * xc_math::pow(C653, 2) + 2 * C643 * C666;
    const double C668 =
        C637 * xc_math::pow(rhoA, C637 - 1) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634);
    const double C669 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C671 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C672 = 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) /
                        (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C673 = C637 * xc_math::pow(rhoA, C637 - 1) * (0.0042 * (C671 + 1.) - C672);
    const double C674 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C675 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C677 =
        C647 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634);
    const double C678 = C652 * C637 * xc_math::pow(rhoA, C637 - 1) * -0.0042 * C677;
    const double C679 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C681 = xc_math::pow(rhoA, C637) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634);
    const double C682 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C684 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C685 = (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C684 + 1., 2) *
                        C653 * xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634);
    const double C686 = xc_math::pow(rhoA, C637) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634);
    const double C687 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C688 =
        (C643 + xc_math::sqrt(C647 + 1.)) * C641 * (C687 + 1.) * 0.0504 * xc_math::sqrt(C634);
    const double C689 =
        C688 / (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C690 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C691 = C689 + xc_math::pow(C690 + 1., 2) * C641 / (2 * xc_math::sqrt(C647 + 1.));
    const double C692 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C693 =
        xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C692 + 1., 2), 2);
    const double C694 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C695 = 0.00010584 * xc_math::sqrt(C634) /
                        (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C696 = xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 *
                        0.00010584 * xc_math::sqrt(C634);
    const double C697 = C647 * 0.0252 * xc_math::sqrt(C634) * C641 *
                        (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.)));
    const double C698 =
        xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641, 2);
    const double C699 = (2 * C696 - 0.0042 * C697 / xc_math::sqrt(C647 + 1.)) / C698;
    const double C700 =
        xc_math::pow(C694 + 1., 2) * C654 * xc_math::pow(rhoA, C637) * (C695 - C699);
    const double C701 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C702 = 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) /
                        (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C703 = C654 * xc_math::pow(rhoA, C637) * (0.0042 * (C701 + 1.) - C702);
    const double C704 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C705 = C703 * (C704 + 1.) * 0.0504 * xc_math::sqrt(C634) /
                        (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C706 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C707 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C708 = 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) /
                        (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C709 = C637 * xc_math::pow(rhoA, C637 - 1) * (0.0042 * (C707 + 1.) - C708);
    const double C710 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C711 =
        (C700 - C705) / xc_math::pow(C706 + 1., 4) + C709 / xc_math::pow(C710 + 1., 2);
    const double C712 = (C685 - C653 * C686 * C691) / C693 - C711;
    const double C713 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C714 = C647 * 0.0252 * xc_math::sqrt(C634) /
                        (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)));
    const double C715 =
        C714 + xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634);
    const double C716 = xc_math::pow(C641, 2) * xc_math::pow(C713 + 1., 2) * C652 *
                        xc_math::pow(rhoA, C637) * -0.0042 * C715;
    const double C717 =
        C647 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634);
    const double C718 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C719 = C652 * xc_math::pow(rhoA, C637) * -0.0042 * C717 * xc_math::pow(C641, 2) *
                        (C718 + 1.) * 0.0504 * xc_math::sqrt(C634);
    const double C720 =
        C719 / (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C721 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C722 =
        (C716 - C720) / xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C721 + 1., 2), 2);
    const double C723 = xc_math::pow(rhoA, C637) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634);
    const double C724 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C725 =
        (C643 + xc_math::sqrt(C647 + 1.)) * C641 * (C724 + 1.) * 0.0504 * xc_math::sqrt(C634);
    const double C726 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C727 =
        C725 / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) + C641 * xc_math::pow(C726 + 1., 2);
    const double C728 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C729 =
        xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C728 + 1., 2), 2);
    const double C730 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C731 =
        0.00010584 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C732 = C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C641;
    const double C733 =
        xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641, 2);
    const double C734 = xc_math::pow(rhoA, C637) * (C731 - (-0.0042 * C732) / C733);
    const double C735 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C736 = 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) /
                        (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C737 = C654 * xc_math::pow(rhoA, C637) * (0.0042 * (C735 + 1.) - C736);
    const double C738 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C739 = C737 * (C738 + 1.) * 0.0504 * xc_math::sqrt(C634) /
                        ((C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C740 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C741 =
        (xc_math::pow(C730 + 1., 2) * C654 * C734 - C739) / xc_math::pow(C740 + 1., 4);
    const double C742 =
        C637 * xc_math::pow(rhoA, C637 - 1) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634);
    const double C743 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C744 =
        C742 / ((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C743 + 1., 2));
    const double C745 = (-C653 * C723 * C727) / C729 - (C741 - C744);
    const double C746 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C747 = xc_math::pow(rhoA, C637) * -0.0042 * C647 * 0.0252 * xc_math::sqrt(C634);
    const double C748 = xc_math::pow(C641, 2) * xc_math::pow(C746 + 1., 2) * C652 * C747 /
                        (C643 + xc_math::sqrt(C647 + 1.));
    const double C749 =
        C647 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634);
    const double C750 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C751 = C652 * xc_math::pow(rhoA, C637) * -0.0042 * C749 * xc_math::pow(C641, 2) *
                        (C750 + 1.) * 0.0504 * xc_math::sqrt(C634);
    const double C752 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C753 = (C748 - C751 / ((C643 + xc_math::sqrt(C647 + 1.)) * C641)) /
                        xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C752 + 1., 2), 2);
    const double C754 = xc_math::pow(rhoA, C637) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634);
    const double C755 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C756 =
        -2 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634);
    const double C757 =
        (C643 + xc_math::sqrt(C647 + 1.)) * C641 * (C755 + 1.) * C756 / xc_math::pow(C641, 2);
    const double C758 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C759 =
        C653 * C754 * (C757 + (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C758 + 1., 2));
    const double C760 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C761 =
        xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C760 + 1., 2), 2);
    const double C762 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C763 =
        -0.0042 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634);
    const double C764 = C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
                        (C643 + xc_math::sqrt(C647 + 1.));
    const double C765 =
        xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641, 2);
    const double C766 = C763 / xc_math::pow(C641, 2) - (-0.0042 * C764) / C765;
    const double C767 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C768 = 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) /
                        (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C769 = C654 * xc_math::pow(rhoA, C637) * (0.0042 * (C767 + 1.) - C768);
    const double C770 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C771 =
        -2 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634);
    const double C772 = xc_math::pow(C762 + 1., 2) * C654 * xc_math::pow(rhoA, C637) * C766 -
                        C769 * (C770 + 1.) * C771 / xc_math::pow(C641, 2);
    const double C773 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C774 =
        C647 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634);
    const double C775 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C776 = C637 * xc_math::pow(rhoA, C637 - 1) * -0.0042 * C774 /
                        (xc_math::pow(C641, 2) * xc_math::pow(C775 + 1., 2));
    const double C777 = (-C759) / C761 - (C772 / xc_math::pow(C773 + 1., 4) - C776);
    const double C778 =
        C647 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634);
    const double C779 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C780 =
        -2 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634);
    const double C781 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C782 = xc_math::pow(C641, 2) * (C779 + 1.) * C780 / xc_math::pow(C641, 2) +
                        2 * C641 * xc_math::pow(C781 + 1., 2);
    const double C783 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C784 = C652 * xc_math::pow(rhoA, C637) * -0.0042 * C778 * C782 /
                        xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C783 + 1., 2), 2);
    const double C786 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C787 = 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) /
                        (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C788 = C667 * xc_math::pow(rhoA, C637) * (0.0042 * (C786 + 1.) - C787);
    const double C789 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C790 =
        C647 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634);
    const double C791 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C799 = C637 * (C637 - 1) * (C637 - 2) * xc_math::pow(C632, C637 - 3) *
                        xc_math::pow(C651, 2) * C651;
    const double C800 =
        (C793 * (C652 * xc_math::sqrt(C634) * 2 * C641 + C652 * xc_math::sqrt(C634) * 2 * C641) /
             xc_math::pow(C641, 4) +
         ((xc_math::pow(C641, 4) * C652 * 2 * C652 * xc_math::sqrt(C634) -
           C652 * C652 * xc_math::sqrt(C634) * 2 * C641 * 4 * xc_math::pow(C641, 3)) /
              xc_math::pow(C641, 8) -
          (-C665 * xc_math::sqrt(C634) * 2 * C641) / xc_math::pow(C641, 4)) *
             C652) -
        C799 * xc_math::sqrt(C634) / xc_math::pow(C641, 2);
    const double C801 = (4 * C653 * C794 + 2 * C666 * C653) + 2 * C643 * C800;
    const double C802 =
        C637 * (C637 - 1) * xc_math::pow(rhoA, C637 - 2) * 0.0042 * C647 * 0.0252 *
            xc_math::sqrt(C634) +
        C637 * xc_math::pow(rhoA, C637 - 1) * 0.00010584 * xc_math::sqrt(C634) * C654;
    const double C803 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C804 =
        ((((C794 * C668 + C802 * C653) /
               ((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C669 + 1., 2)) -
           C653 * C653 * C668 * C641 * xc_math::pow(C669 + 1., 2) /
               xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C669 + 1., 2),
                            2)) -
          C654 * C653 * C668 * xc_math::pow(C669 + 1., 2) * C641 /
              (2 * xc_math::sqrt(C647 + 1.) *
               xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C669 + 1., 2),
                            2))) -
         C652 * C653 * C668 * (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C669 + 1., 2) /
             xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C669 + 1., 2),
                          2)) -
        C803 * C653 * C668 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * (C669 + 1.) /
            xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C669 + 1., 2), 2);
    const double C805 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C806 =
        (C654 *
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 0.00010584 *
                  xc_math::sqrt(C634) -
              0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * C641 *
                  (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
                  xc_math::sqrt(C647 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2) -
         C653 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C641 /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2)) -
        C652 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C807 =
        (C637 * (C637 - 1) * xc_math::pow(rhoA, C637 - 2) * (0.0042 * (C671 + 1.) - C672) +
         0.0042 * C637 * xc_math::pow(rhoA, C637 - 1) * C805) -
        C637 * xc_math::pow(rhoA, C637 - 1) * C806;
    const double C808 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C809 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C810 =
        (C637 * (C637 - 1) * (C637 - 2) * xc_math::pow(rhoA, C637 - 3) *
             (C649 + 0.0042 * C647 / (C675 + 1.)) +
         C654 * 0.0042 * C637 * (C637 - 1) * xc_math::pow(rhoA, C637 - 2) / (C675 + 1.)) -
        C809 * C637 * (C637 - 1) * xc_math::pow(rhoA, C637 - 2) * 0.0042 * C647 /
            xc_math::pow(C675 + 1., 2);
    const double C811 =
        (C647 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.))) +
         xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634)) *
            C654 +
        C653 * C647 * 0.0252 * xc_math::sqrt(C634) / (C643 + xc_math::sqrt(C647 + 1.));
    const double C812 = (C652 * C637 * (C637 - 1) * xc_math::pow(rhoA, C637 - 2) * -0.0042 * C677 +
                         C637 * xc_math::pow(rhoA, C637 - 1) * -0.0042 * C677 * C793) +
                        C652 * -0.0042 * C637 * xc_math::pow(rhoA, C637 - 1) * C811;
    const double C813 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C814 = ((((((C804 - C795 * C673 / xc_math::pow(C674 + 1., 2)) -
                             C807 * C654 / xc_math::pow(C674 + 1., 2)) +
                            C808 * C654 * C673 * 2 * (C674 + 1.) / xc_math::pow(C674 + 1., 4)) -
                           C810) +
                          C812 / (xc_math::pow(C641, 2) * xc_math::pow(C679 + 1., 2))) -
                         C652 * C678 * 2 * C641 * xc_math::pow(C679 + 1., 2) /
                             xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C679 + 1., 2), 2)) -
                        C813 * C678 * xc_math::pow(C641, 2) * 2 * (C679 + 1.) /
                            xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C679 + 1., 2), 2);
    const double C815 =
        C637 * xc_math::pow(rhoA, C637 - 1) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) +
        xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634) * C654;
    const double C816 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C817 =
        ((((C800 * C681 + C815 * C666) /
               ((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C682 + 1., 2)) -
           C653 * C666 * C681 * C641 * xc_math::pow(C682 + 1., 2) /
               xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C682 + 1., 2),
                            2)) -
          C654 * C666 * C681 * xc_math::pow(C682 + 1., 2) * C641 /
              (2 * xc_math::sqrt(C647 + 1.) *
               xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C682 + 1., 2),
                            2))) -
         C652 * C666 * C681 * (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C682 + 1., 2) /
             xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C682 + 1., 2),
                          2)) -
        C816 * C666 * C681 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * (C682 + 1.) /
            xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C682 + 1., 2), 2);
    const double C818 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C819 =
        (((((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C684 + 1., 2) * C653 * C637 *
                xc_math::pow(rhoA, C637 - 1) * 0.00010584 * xc_math::sqrt(C634) +
            C641 * xc_math::pow(C684 + 1., 2) * C653 * xc_math::pow(rhoA, C637) * 0.00010584 *
                xc_math::sqrt(C634) * C653) +
           C654 * C653 * xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634) *
               xc_math::pow(C684 + 1., 2) * C641 / (2 * xc_math::sqrt(C647 + 1.))) +
          (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C684 + 1., 2) * C653 *
              xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634) * C652) +
         (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * (C684 + 1.) * C653 *
             xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634) * C818) +
        (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C684 + 1., 2) *
            xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634) * C794;
    const double C820 =
        C637 * xc_math::pow(rhoA, C637 - 1) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) +
        xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634) * C654;
    const double C821 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C822 =
        ((C641 * (C687 + 1.) * 0.0504 * xc_math::sqrt(C634) * C653 +
          C654 * (C687 + 1.) * 0.0504 * xc_math::sqrt(C634) * C641 /
              (2 * xc_math::sqrt(C647 + 1.))) +
         (C643 + xc_math::sqrt(C647 + 1.)) * (C687 + 1.) * 0.0504 * xc_math::sqrt(C634) * C652) +
        (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 0.0504 * xc_math::sqrt(C634) * C821;
    const double C823 =
        ((C822 / (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641) -
          C654 * C688 * C641 * (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
              (xc_math::sqrt(C647 + 1.) *
               xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                            2))) -
         C653 * C688 * 2 * xc_math::sqrt(C647 + 1.) * C641 /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2)) -
        C652 * C688 * 2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C824 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C825 =
        ((C823 + C824 * (C690 + 1.) * C641 / xc_math::sqrt(C647 + 1.)) +
         C652 * xc_math::pow(C690 + 1., 2) / (2 * xc_math::sqrt(C647 + 1.))) -
        C654 * xc_math::pow(C690 + 1., 2) * C641 /
            (xc_math::sqrt(C647 + 1.) * xc_math::pow(2 * xc_math::sqrt(C647 + 1.), 2));
    const double C826 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C827 =
        ((2 * C641 * xc_math::pow(C692 + 1., 2) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 *
              xc_math::pow(C692 + 1., 2) * C653 +
          C654 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C692 + 1., 2) *
              xc_math::pow(C692 + 1., 2) * C641 / xc_math::sqrt(C647 + 1.)) +
         2 * (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C692 + 1., 2) *
             (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C692 + 1., 2) * C652) +
        2 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * (C692 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C692 + 1., 2) * C826;
    const double C828 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C829 =
        ((-C653 * 0.00010584 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C641) /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2) -
         C654 * 0.00010584 * xc_math::sqrt(C634) * C641 *
             (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
             (xc_math::sqrt(C647 + 1.) *
              xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                           2))) -
        C652 * 0.00010584 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C830 =
        (C654 * 0.00010584 * xc_math::sqrt(C634) * C641 *
             (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
             (2 * xc_math::sqrt(C647 + 1.)) +
         xc_math::sqrt(C647 + 1.) * C641 * 0.00010584 * xc_math::sqrt(C634) * C653) +
        xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * 0.00010584 *
            xc_math::sqrt(C634) * C652;
    const double C831 =
        ((C647 * 0.0252 * xc_math::sqrt(C634) * C641 / xc_math::sqrt(C647 + 1.) +
          0.0252 * xc_math::sqrt(C634) * C641 *
              (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.)))) *
             C654 +
         C647 * 0.0252 * xc_math::sqrt(C634) *
             (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) * C652) +
        C647 * 0.0252 * xc_math::sqrt(C634) * C641 * C653;
    const double C832 =
        (C654 * 2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * C641 *
             (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
             xc_math::sqrt(C647 + 1.) +
         4 * xc_math::sqrt(C647 + 1.) * C641 * 2 * xc_math::sqrt(C647 + 1.) *
             (C643 + xc_math::sqrt(C647 + 1.)) * C641 * C653) +
        4 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * 2 *
            xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * C652;
    const double C833 =
        ((2 * C830 / C698 + -0.0042 * C831 / (xc_math::sqrt(C647 + 1.) * C698)) +
         C654 * 0.0042 * C697 / (2 * xc_math::sqrt(C647 + 1.) * (C647 + 1.) * C698)) +
        C832 * (0.0042 * C697 / xc_math::sqrt(C647 + 1.) - 2 * C696) / xc_math::pow(C698, 2);
    const double C834 =
        (((xc_math::pow(C694 + 1., 2) * C654 * C637 * xc_math::pow(rhoA, C637 - 1) * (C695 - C699) +
           2 * (C694 + 1.) * C654 * xc_math::pow(rhoA, C637) * (C695 - C699) * C828) +
          xc_math::pow(C694 + 1., 2) * xc_math::pow(rhoA, C637) * (C695 - C699) * C795) +
         xc_math::pow(C694 + 1., 2) * C654 * xc_math::pow(rhoA, C637) * C829) -
        xc_math::pow(C694 + 1., 2) * C654 * xc_math::pow(rhoA, C637) * C833;
    const double C835 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C836 =
        (C654 *
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 0.00010584 *
                  xc_math::sqrt(C634) -
              0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * C641 *
                  (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
                  xc_math::sqrt(C647 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2) -
         C653 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C641 /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2)) -
        C652 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C837 =
        ((C654 * C637 * xc_math::pow(rhoA, C637 - 1) * (0.0042 * (C701 + 1.) - C702) +
          xc_math::pow(rhoA, C637) * (0.0042 * (C701 + 1.) - C702) * C795) +
         C654 * 0.0042 * xc_math::pow(rhoA, C637) * C835) -
        C654 * xc_math::pow(rhoA, C637) * C836;
    const double C838 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C839 =
        (((C837 * (C704 + 1.) * 0.0504 * xc_math::sqrt(C634) +
           C838 * C703 * 0.0504 * xc_math::sqrt(C634)) /
              (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641) -
          C654 * C703 * (C704 + 1.) * 0.0504 * xc_math::sqrt(C634) * C641 *
              (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
              (xc_math::sqrt(C647 + 1.) *
               xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                            2))) -
         C653 * C703 * (C704 + 1.) * 0.0504 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
             C641 /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2)) -
        C652 * C703 * (C704 + 1.) * 0.0504 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C840 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C841 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C842 =
        (C654 *
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 0.00010584 *
                  xc_math::sqrt(C634) -
              0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * C641 *
                  (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
                  xc_math::sqrt(C647 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2) -
         C653 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C641 /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2)) -
        C652 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C843 =
        (C637 * (C637 - 1) * xc_math::pow(rhoA, C637 - 2) * (0.0042 * (C707 + 1.) - C708) +
         0.0042 * C637 * xc_math::pow(rhoA, C637 - 1) * C841) -
        C637 * xc_math::pow(rhoA, C637 - 1) * C842;
    const double C844 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C845 =
        (((C834 / xc_math::pow(C706 + 1., 4) - C839 / xc_math::pow(C706 + 1., 4)) -
          C840 * (C700 - C705) * 4 * xc_math::pow(C706 + 1., 3) / xc_math::pow(C706 + 1., 8)) +
         C843 / xc_math::pow(C710 + 1., 2)) -
        C844 * C709 * 2 * (C710 + 1.) / xc_math::pow(C710 + 1., 4);
    const double C846 = ((((C819 / C693 - C794 * C686 * C691 / C693) - C820 * C653 * C691 / C693) -
                          C825 * C653 * C686 / C693) +
                         C827 * (C653 * C686 * C691 - C685) / xc_math::pow(C693, 2)) -
                        C845;
    const double C847 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C848 =
        C654 *
            (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 *
                 xc_math::sqrt(C634) -
             C647 * 0.0252 * xc_math::sqrt(C634) *
                 (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
                 xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)), 2) -
        C653 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)), 2);
    const double C849 =
        (C848 + C653 * 0.0252 * xc_math::sqrt(C634) / (C643 + xc_math::sqrt(C647 + 1.))) +
        C654 * 0.0252 * xc_math::sqrt(C634) /
            (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)));
    const double C850 = (((xc_math::pow(C641, 2) * xc_math::pow(C713 + 1., 2) * C652 * C637 *
                               xc_math::pow(rhoA, C637 - 1) * -0.0042 * C715 +
                           2 * C641 * xc_math::pow(C713 + 1., 2) * C652 * xc_math::pow(rhoA, C637) *
                               -0.0042 * C715 * C652) +
                          xc_math::pow(C641, 2) * 2 * (C713 + 1.) * C652 *
                              xc_math::pow(rhoA, C637) * -0.0042 * C715 * C847) +
                         xc_math::pow(C641, 2) * xc_math::pow(C713 + 1., 2) *
                             xc_math::pow(rhoA, C637) * -0.0042 * C715 * C793) +
                        xc_math::pow(C641, 2) * xc_math::pow(C713 + 1., 2) * C652 * -0.0042 *
                            xc_math::pow(rhoA, C637) * C849;
    const double C851 =
        (C647 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.))) +
         xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634)) *
            C654 +
        C653 * C647 * 0.0252 * xc_math::sqrt(C634) / (C643 + xc_math::sqrt(C647 + 1.));
    const double C852 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C853 = (((C652 * C637 * xc_math::pow(rhoA, C637 - 1) * -0.0042 * C717 *
                               xc_math::pow(C641, 2) * (C718 + 1.) * 0.0504 * xc_math::sqrt(C634) +
                           xc_math::pow(rhoA, C637) * -0.0042 * C717 * xc_math::pow(C641, 2) *
                               (C718 + 1.) * 0.0504 * xc_math::sqrt(C634) * C793) +
                          C652 * -0.0042 * xc_math::pow(rhoA, C637) * xc_math::pow(C641, 2) *
                              (C718 + 1.) * 0.0504 * xc_math::sqrt(C634) * C851) +
                         C652 * xc_math::pow(rhoA, C637) * -0.0042 * C717 * 2 * C641 * (C718 + 1.) *
                             0.0504 * xc_math::sqrt(C634) * C652) +
                        C652 * xc_math::pow(rhoA, C637) * -0.0042 * C717 * xc_math::pow(C641, 2) *
                            0.0504 * xc_math::sqrt(C634) * C852;
    const double C854 =
        ((C853 / (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641) -
          C654 * C719 * C641 * (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
              (xc_math::sqrt(C647 + 1.) *
               xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                            2))) -
         C653 * C719 * 2 * xc_math::sqrt(C647 + 1.) * C641 /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2)) -
        C652 * C719 * 2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C855 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C856 =
        ((C850 / xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C721 + 1., 2), 2) -
          C854 / xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C721 + 1., 2), 2)) -
         C652 * (C716 - C720) * 4 * C641 * xc_math::pow(C721 + 1., 2) * xc_math::pow(C641, 2) *
             xc_math::pow(C721 + 1., 2) /
             xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C721 + 1., 2), 4)) -
        C855 * (C716 - C720) * 2 * xc_math::pow(C641, 2) * 2 * (C721 + 1.) * xc_math::pow(C641, 2) *
            xc_math::pow(C721 + 1., 2) /
            xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C721 + 1., 2), 4);
    const double C857 =
        C637 * xc_math::pow(rhoA, C637 - 1) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) +
        xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634) * C654;
    const double C858 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C859 =
        ((C641 * (C724 + 1.) * 0.0504 * xc_math::sqrt(C634) * C653 +
          C654 * (C724 + 1.) * 0.0504 * xc_math::sqrt(C634) * C641 /
              (2 * xc_math::sqrt(C647 + 1.))) +
         (C643 + xc_math::sqrt(C647 + 1.)) * (C724 + 1.) * 0.0504 * xc_math::sqrt(C634) * C652) +
        (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 0.0504 * xc_math::sqrt(C634) * C858;
    const double C860 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C861 =
        (((C859 / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) -
           C653 * C725 * C641 / xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2)) -
          C654 * C725 * C641 /
              (2 * xc_math::sqrt(C647 + 1.) *
               xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2))) +
         (xc_math::pow(C726 + 1., 2) -
          C725 * (C643 + xc_math::sqrt(C647 + 1.)) /
              xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2)) *
             C652) +
        C641 * 2 * (C726 + 1.) * C860;
    const double C862 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C863 =
        ((2 * C641 * xc_math::pow(C728 + 1., 2) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 *
              xc_math::pow(C728 + 1., 2) * C653 +
          C654 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C728 + 1., 2) *
              xc_math::pow(C728 + 1., 2) * C641 / xc_math::sqrt(C647 + 1.)) +
         2 * (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C728 + 1., 2) *
             (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C728 + 1., 2) * C652) +
        2 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * (C728 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C728 + 1., 2) * C862;
    const double C864 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C865 =
        ((-C654 * 0.00010584 * xc_math::sqrt(C634) * C641 / (2 * xc_math::sqrt(C647 + 1.))) /
             xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2) -
         C653 * 0.00010584 * xc_math::sqrt(C634) * C641 /
             xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2)) -
        C652 * 0.00010584 * xc_math::sqrt(C634) * (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2);
    const double C866 = (C647 * 0.0252 * xc_math::sqrt(C634) * C641 / xc_math::sqrt(C647 + 1.) +
                         0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C641) *
                            C654 +
                        C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C652;
    const double C867 =
        (C654 * 2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * C641 *
             (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
             xc_math::sqrt(C647 + 1.) +
         4 * xc_math::sqrt(C647 + 1.) * C641 * 2 * xc_math::sqrt(C647 + 1.) *
             (C643 + xc_math::sqrt(C647 + 1.)) * C641 * C653) +
        4 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * 2 *
            xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * C652;
    const double C868 = ((C637 * xc_math::pow(rhoA, C637 - 1) * (C731 - (-0.0042 * C732) / C733) +
                          xc_math::pow(rhoA, C637) * C865) +
                         C866 * 0.0042 * xc_math::pow(rhoA, C637) / C733) -
                        C867 * xc_math::pow(rhoA, C637) * 0.0042 * C732 / xc_math::pow(C733, 2);
    const double C869 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C870 =
        (C654 *
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 0.00010584 *
                  xc_math::sqrt(C634) -
              0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * C641 *
                  (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
                  xc_math::sqrt(C647 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2) -
         C653 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C641 /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2)) -
        C652 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C871 =
        ((C654 * C637 * xc_math::pow(rhoA, C637 - 1) * (0.0042 * (C735 + 1.) - C736) +
          xc_math::pow(rhoA, C637) * (0.0042 * (C735 + 1.) - C736) * C795) +
         C654 * 0.0042 * xc_math::pow(rhoA, C637) * C869) -
        C654 * xc_math::pow(rhoA, C637) * C870;
    const double C872 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C873 = (((C871 * (C738 + 1.) * 0.0504 * xc_math::sqrt(C634) +
                           C872 * C737 * 0.0504 * xc_math::sqrt(C634)) /
                              ((C643 + xc_math::sqrt(C647 + 1.)) * C641) -
                          C653 * C737 * (C738 + 1.) * 0.0504 * xc_math::sqrt(C634) * C641 /
                              xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2)) -
                         C654 * C737 * (C738 + 1.) * 0.0504 * xc_math::sqrt(C634) * C641 /
                             (2 * xc_math::sqrt(C647 + 1.) *
                              xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2))) -
                        C652 * C737 * (C738 + 1.) * 0.0504 * xc_math::sqrt(C634) *
                            (C643 + xc_math::sqrt(C647 + 1.)) /
                            xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2);
    const double C874 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C875 =
        (((C864 * 2 * (C730 + 1.) * C654 * C734 + C795 * xc_math::pow(C730 + 1., 2) * C734) +
          C868 * xc_math::pow(C730 + 1., 2) * C654) /
             xc_math::pow(C740 + 1., 4) -
         C873 / xc_math::pow(C740 + 1., 4)) -
        C874 * (xc_math::pow(C730 + 1., 2) * C654 * C734 - C739) * 4 * xc_math::pow(C740 + 1., 3) /
            xc_math::pow(C740 + 1., 8);
    const double C876 =
        C637 * (C637 - 1) * xc_math::pow(rhoA, C637 - 2) * 0.0042 * C647 * 0.0252 *
            xc_math::sqrt(C634) +
        C637 * xc_math::pow(rhoA, C637 - 1) * 0.00010584 * xc_math::sqrt(C634) * C654;
    const double C877 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C878 =
        (((C876 / ((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C743 + 1., 2)) -
           C653 * C742 * C641 * xc_math::pow(C743 + 1., 2) /
               xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C743 + 1., 2),
                            2)) -
          C654 * C742 * xc_math::pow(C743 + 1., 2) * C641 /
              (2 * xc_math::sqrt(C647 + 1.) *
               xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C743 + 1., 2),
                            2))) -
         C652 * C742 * (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C743 + 1., 2) /
             xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C743 + 1., 2),
                          2)) -
        C877 * C742 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * (C743 + 1.) /
            xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C743 + 1., 2), 2);
    const double C879 =
        (((((-C857 * C653 * C727) / C729 - C794 * C723 * C727 / C729) - C861 * C653 * C723 / C729) +
          C863 * C653 * C723 * C727 / xc_math::pow(C729, 2)) -
         C875) +
        C878;
    const double C880 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C881 =
        C637 * xc_math::pow(rhoA, C637 - 1) * -0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) +
        xc_math::pow(rhoA, C637) * -0.00010584 * xc_math::sqrt(C634) * C654;
    const double C882 =
        ((((C652 * 2 * C641 * xc_math::pow(C746 + 1., 2) * C652 * C747 +
            C880 * xc_math::pow(C641, 2) * 2 * (C746 + 1.) * C652 * C747) +
           C793 * xc_math::pow(C641, 2) * xc_math::pow(C746 + 1., 2) * C747) +
          C881 * xc_math::pow(C641, 2) * xc_math::pow(C746 + 1., 2) * C652) /
             (C643 + xc_math::sqrt(C647 + 1.)) -
         C653 * xc_math::pow(C641, 2) * xc_math::pow(C746 + 1., 2) * C652 * C747 /
             xc_math::pow(C643 + xc_math::sqrt(C647 + 1.), 2)) -
        C654 * xc_math::pow(C641, 2) * xc_math::pow(C746 + 1., 2) * C652 * C747 /
            (2 * xc_math::sqrt(C647 + 1.) * xc_math::pow(C643 + xc_math::sqrt(C647 + 1.), 2));
    const double C883 =
        (C647 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.))) +
         xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634)) *
            C654 +
        C653 * C647 * 0.0252 * xc_math::sqrt(C634) / (C643 + xc_math::sqrt(C647 + 1.));
    const double C884 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C885 = (((C652 * C637 * xc_math::pow(rhoA, C637 - 1) * -0.0042 * C749 *
                               xc_math::pow(C641, 2) * (C750 + 1.) * 0.0504 * xc_math::sqrt(C634) +
                           xc_math::pow(rhoA, C637) * -0.0042 * C749 * xc_math::pow(C641, 2) *
                               (C750 + 1.) * 0.0504 * xc_math::sqrt(C634) * C793) +
                          C652 * -0.0042 * xc_math::pow(rhoA, C637) * xc_math::pow(C641, 2) *
                              (C750 + 1.) * 0.0504 * xc_math::sqrt(C634) * C883) +
                         C652 * xc_math::pow(rhoA, C637) * -0.0042 * C749 * 2 * C641 * (C750 + 1.) *
                             0.0504 * xc_math::sqrt(C634) * C652) +
                        C652 * xc_math::pow(rhoA, C637) * -0.0042 * C749 * xc_math::pow(C641, 2) *
                            0.0504 * xc_math::sqrt(C634) * C884;
    const double C886 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C887 =
        ((((C882 / xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C752 + 1., 2), 2) -
            C885 / ((C643 + xc_math::sqrt(C647 + 1.)) * C641 *
                    xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C752 + 1., 2), 2))) +
           C653 * C751 * C641 /
               (xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2) *
                xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C752 + 1., 2), 2))) +
          C654 * C751 * C641 /
              (2 * xc_math::sqrt(C647 + 1.) *
               xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2) *
               xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C752 + 1., 2), 2))) +
         C652 *
             (xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C752 + 1., 2), 2) * C751 *
                  (C643 + xc_math::sqrt(C647 + 1.)) /
                  xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2) -
              (C748 - C751 / ((C643 + xc_math::sqrt(C647 + 1.)) * C641)) * 4 * C641 *
                  xc_math::pow(C752 + 1., 2) * xc_math::pow(C641, 2) * xc_math::pow(C752 + 1., 2)) /
             xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C752 + 1., 2), 4)) -
        C886 * (C748 - C751 / ((C643 + xc_math::sqrt(C647 + 1.)) * C641)) * 2 *
            xc_math::pow(C641, 2) * 2 * (C752 + 1.) * xc_math::pow(C641, 2) *
            xc_math::pow(C752 + 1., 2) /
            xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C752 + 1., 2), 4);
    const double C888 =
        C637 * xc_math::pow(rhoA, C637 - 1) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) +
        xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634) * C654;
    const double C889 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C890 = C653 * -0.0504 * xc_math::sqrt(C634) / (C643 + xc_math::sqrt(C647 + 1.)) +
                        C654 * -0.0504 * xc_math::sqrt(C634) /
                            (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)));
    const double C891 =
        (((C653 * C641 * (C755 + 1.) * C756 / xc_math::pow(C641, 2) +
           C654 * (C755 + 1.) * C756 * C641 /
               (2 * xc_math::sqrt(C647 + 1.) * xc_math::pow(C641, 2))) +
          C652 *
              (xc_math::pow(C641, 2) * (C643 + xc_math::sqrt(C647 + 1.)) * (C755 + 1.) * C756 -
               (C643 + xc_math::sqrt(C647 + 1.)) * C641 * (C755 + 1.) * C756 * 2 * C641) /
              xc_math::pow(C641, 4)) +
         C889 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * C756 / xc_math::pow(C641, 2)) +
        C890 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * (C755 + 1.) / xc_math::pow(C641, 2);
    const double C892 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C893 =
        ((((C754 * (C757 + (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C758 + 1., 2)) * C794 +
            C653 * (C757 + (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C758 + 1., 2)) * C888) +
           C653 * C754 * C891) +
          C653 * C754 * xc_math::pow(C758 + 1., 2) * C653) +
         C654 * C653 * C754 * xc_math::pow(C758 + 1., 2) / (2 * xc_math::sqrt(C647 + 1.))) +
        C653 * C754 * (C643 + xc_math::sqrt(C647 + 1.)) * 2 * (C758 + 1.) * C892;
    const double C894 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C895 =
        ((2 * C641 * xc_math::pow(C760 + 1., 2) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 *
              xc_math::pow(C760 + 1., 2) * C653 +
          C654 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C760 + 1., 2) *
              xc_math::pow(C760 + 1., 2) * C641 / xc_math::sqrt(C647 + 1.)) +
         2 * (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C760 + 1., 2) *
             (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C760 + 1., 2) * C652) +
        2 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * (C760 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C760 + 1., 2) * C894;
    const double C896 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C897 =
        C653 * -0.00010584 * xc_math::sqrt(C634) / (C643 + xc_math::sqrt(C647 + 1.)) +
        C654 * -0.00010584 * xc_math::sqrt(C634) /
            (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)));
    const double C898 = (C647 * 0.0252 * xc_math::sqrt(C634) *
                             (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
                             xc_math::sqrt(C647 + 1.) +
                         0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
                             (C643 + xc_math::sqrt(C647 + 1.))) *
                            C654 +
                        C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C653;
    const double C899 =
        (C654 * 2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * C641 *
             (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
             xc_math::sqrt(C647 + 1.) +
         4 * xc_math::sqrt(C647 + 1.) * C641 * 2 * xc_math::sqrt(C647 + 1.) *
             (C643 + xc_math::sqrt(C647 + 1.)) * C641 * C653) +
        4 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * 2 *
            xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * C652;
    const double C900 =
        ((C897 / xc_math::pow(C641, 2) - C652 * C763 * 2 * C641 / xc_math::pow(C641, 4)) +
         0.0042 * C898 / C765) -
        C899 * 0.0042 * C764 / xc_math::pow(C765, 2);
    const double C901 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C902 =
        (C654 *
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 0.00010584 *
                  xc_math::sqrt(C634) -
              0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * C641 *
                  (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
                  xc_math::sqrt(C647 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2) -
         C653 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C641 /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2)) -
        C652 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C903 =
        ((C654 * C637 * xc_math::pow(rhoA, C637 - 1) * (0.0042 * (C767 + 1.) - C768) +
          xc_math::pow(rhoA, C637) * (0.0042 * (C767 + 1.) - C768) * C795) +
         C654 * 0.0042 * xc_math::pow(rhoA, C637) * C901) -
        C654 * xc_math::pow(rhoA, C637) * C902;
    const double C904 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C905 = C653 * -0.0504 * xc_math::sqrt(C634) / (C643 + xc_math::sqrt(C647 + 1.)) +
                        C654 * -0.0504 * xc_math::sqrt(C634) /
                            (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)));
    const double C906 =
        ((((((xc_math::pow(C762 + 1., 2) * C654 * C637 * xc_math::pow(rhoA, C637 - 1) * C766 +
              2 * (C762 + 1.) * C654 * xc_math::pow(rhoA, C637) * C766 * C896) +
             xc_math::pow(C762 + 1., 2) * xc_math::pow(rhoA, C637) * C766 * C795) +
            xc_math::pow(C762 + 1., 2) * C654 * xc_math::pow(rhoA, C637) * C900) -
           C903 * (C770 + 1.) * C771 / xc_math::pow(C641, 2)) -
          C904 * C769 * C771 / xc_math::pow(C641, 2)) -
         C905 * C769 * (C770 + 1.) / xc_math::pow(C641, 2)) +
        C652 * C769 * (C770 + 1.) * C771 * 2 * C641 / xc_math::pow(C641, 4);
    const double C907 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C908 =
        (C647 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.))) +
         xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634)) *
            C654 +
        C653 * C647 * 0.0252 * xc_math::sqrt(C634) / (C643 + xc_math::sqrt(C647 + 1.));
    const double C909 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C910 = ((C637 * (C637 - 1) * xc_math::pow(rhoA, C637 - 2) * -0.0042 * C774 +
                          C908 * -0.0042 * C637 * xc_math::pow(rhoA, C637 - 1)) /
                             (xc_math::pow(C641, 2) * xc_math::pow(C775 + 1., 2)) -
                         C652 * C637 * xc_math::pow(rhoA, C637 - 1) * -0.0042 * C774 * 2 * C641 *
                             xc_math::pow(C775 + 1., 2) /
                             xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C775 + 1., 2), 2)) -
                        C909 * C637 * xc_math::pow(rhoA, C637 - 1) * -0.0042 * C774 *
                            xc_math::pow(C641, 2) * 2 * (C775 + 1.) /
                            xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C775 + 1., 2), 2);
    const double C911 =
        (((C895 * C759 / xc_math::pow(C761, 2) - C893 / C761) - C906 / xc_math::pow(C773 + 1., 4)) +
         C907 * C772 * 4 * xc_math::pow(C773 + 1., 3) / xc_math::pow(C773 + 1., 8)) +
        C910;
    const double C912 =
        (C647 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.))) +
         xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634)) *
            C654 +
        C653 * C647 * 0.0252 * xc_math::sqrt(C634) / (C643 + xc_math::sqrt(C647 + 1.));
    const double C913 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C914 = C653 * -0.0504 * xc_math::sqrt(C634) / (C643 + xc_math::sqrt(C647 + 1.)) +
                        C654 * -0.0504 * xc_math::sqrt(C634) /
                            (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)));
    const double C915 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C916 = ((((xc_math::pow(C641, 2) * 2 * C641 * (C779 + 1.) * C780 -
                            xc_math::pow(C641, 2) * (C779 + 1.) * C780 * 2 * C641) /
                               xc_math::pow(C641, 4) +
                           2 * xc_math::pow(C781 + 1., 2)) *
                              C652 +
                          C913 * xc_math::pow(C641, 2) * C780 / xc_math::pow(C641, 2)) +
                         C914 * xc_math::pow(C641, 2) * (C779 + 1.) / xc_math::pow(C641, 2)) +
                        2 * C641 * 2 * (C781 + 1.) * C915;
    const double C917 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C918 =
        ((((C652 * C637 * xc_math::pow(rhoA, C637 - 1) * -0.0042 * C778 * C782 +
            C793 * xc_math::pow(rhoA, C637) * -0.0042 * C778 * C782) +
           C912 * C652 * -0.0042 * xc_math::pow(rhoA, C637) * C782) +
          C916 * C652 * xc_math::pow(rhoA, C637) * -0.0042 * C778) /
             xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C783 + 1., 2), 2) -
         C652 * C652 * xc_math::pow(rhoA, C637) * -0.0042 * C778 * C782 * 4 * C641 *
             xc_math::pow(C783 + 1., 2) * xc_math::pow(C641, 2) * xc_math::pow(C783 + 1., 2) /
             xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C783 + 1., 2), 4)) -
        C917 * C652 * xc_math::pow(rhoA, C637) * -0.0042 * C778 * C782 * 2 * xc_math::pow(C641, 2) *
            2 * (C783 + 1.) * xc_math::pow(C641, 2) * xc_math::pow(C783 + 1., 2) /
            xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C783 + 1., 2), 4);
    const double C919 =
        (((((((((C814 + C817) + C654 * C846) + C654 * C856) + (C712 + C722) * C795) + C653 * C879) +
            C653 * C887) +
           (C745 + C753) * C794) +
          C652 * C911) -
         C652 * C918) +
        (C777 - C784) * C793;
    const double C920 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C921 =
        (C654 *
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 0.00010584 *
                  xc_math::sqrt(C634) -
              0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * C641 *
                  (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
                  xc_math::sqrt(C647 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2) -
         C653 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C641 /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2)) -
        C652 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C922 =
        ((C667 * C637 * xc_math::pow(rhoA, C637 - 1) * (0.0042 * (C786 + 1.) - C787) +
          xc_math::pow(rhoA, C637) * (0.0042 * (C786 + 1.) - C787) * C801) +
         C667 * 0.0042 * xc_math::pow(rhoA, C637) * C920) -
        C667 * xc_math::pow(rhoA, C637) * C921;
    const double C923 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C924 =
        (C647 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.))) +
         xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634)) *
            C654 +
        C653 * C647 * 0.0252 * xc_math::sqrt(C634) / (C643 + xc_math::sqrt(C647 + 1.));
    const double C925 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C926 = (((C665 * C637 * xc_math::pow(rhoA, C637 - 1) * -0.0042 * C790 +
                           C799 * xc_math::pow(rhoA, C637) * -0.0042 * C790) +
                          C924 * C665 * -0.0042 * xc_math::pow(rhoA, C637)) /
                             (xc_math::pow(C641, 2) * xc_math::pow(C791 + 1., 2)) -
                         C652 * C665 * xc_math::pow(rhoA, C637) * -0.0042 * C790 * 2 * C641 *
                             xc_math::pow(C791 + 1., 2) /
                             xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C791 + 1., 2), 2)) -
                        C925 * C665 * xc_math::pow(rhoA, C637) * -0.0042 * C790 *
                            xc_math::pow(C641, 2) * 2 * (C791 + 1.) /
                            xc_math::pow(xc_math::pow(C641, 2) * xc_math::pow(C791 + 1., 2), 2);
    tensor.upper[0] = ((C919 - C922 / xc_math::pow(C789 + 1., 2)) +
                       C923 * C788 * 2 * (C789 + 1.) / xc_math::pow(C789 + 1., 4)) +
                      C926;

    tensor.upper[1] = 0;

    const double C659 = 1;
    const double C660 = C659 / (2 * xc_math::sqrt(C634) * C641);
    const double C661 = 2 * C643 * C660;
    const double C1040 =
        (-C652 * C659 * 2 * xc_math::sqrt(C634)) / xc_math::pow(2 * xc_math::sqrt(C634) * C641, 2);
    const double C1041 = 2 * C660 * C653 + 2 * C643 * C1040;
    const double C1042 = C637 * (C637 - 1) * xc_math::pow(C632, C637 - 2) * xc_math::pow(C651, 2);
    const double C1043 = C652 * C652 * xc_math::sqrt(C634) * 2 * C641 / xc_math::pow(C641, 4) -
                         C1042 * xc_math::sqrt(C634) / xc_math::pow(C641, 2);
    const double C1044 = 2 * xc_math::pow(C653, 2) + 2 * C643 * C1043;
    const double C927 =
        (-C652 * C659 * 2 * xc_math::sqrt(C634)) / xc_math::pow(2 * xc_math::sqrt(C634) * C641, 2);
    const double C928 = 2 * C660 * C653 + 2 * C643 * C927;
    const double C929 =
        C637 * xc_math::pow(rhoA, C637 - 1) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634);
    const double C930 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C932 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C933 = 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) /
                        (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C934 = C637 * xc_math::pow(rhoA, C637 - 1) * (0.0042 * (C932 + 1.) - C933);
    const double C935 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C936 = C637 * xc_math::pow(rhoA, C637 - 1) * 0.0042 * C647 * 0.0252 *
                        xc_math::log(C643 + xc_math::sqrt(C647 + 1.));
    const double C937 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C939 = xc_math::pow(rhoA, C637) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634);
    const double C940 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C943 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C944 = (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C943 + 1., 2) *
                        C660 * xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634);
    const double C945 = xc_math::pow(rhoA, C637) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634);
    const double C946 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C947 =
        (C643 + xc_math::sqrt(C647 + 1.)) * C641 * (C946 + 1.) * 0.0504 * xc_math::sqrt(C634);
    const double C948 =
        C947 / (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C949 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C950 = C948 + xc_math::pow(C949 + 1., 2) * C641 / (2 * xc_math::sqrt(C647 + 1.));
    const double C951 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C952 =
        xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C951 + 1., 2), 2);
    const double C953 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C954 = 0.00010584 * xc_math::sqrt(C634) /
                        (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C955 = xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 *
                        0.00010584 * xc_math::sqrt(C634);
    const double C956 = C647 * 0.0252 * xc_math::sqrt(C634) * C641 *
                        (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.)));
    const double C957 =
        xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641, 2);
    const double C958 = (2 * C955 - 0.0042 * C956 / xc_math::sqrt(C647 + 1.)) / C957;
    const double C959 =
        xc_math::pow(C953 + 1., 2) * C661 * xc_math::pow(rhoA, C637) * (C954 - C958);
    const double C960 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C961 = 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) /
                        (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C962 = C661 * xc_math::pow(rhoA, C637) * (0.0042 * (C960 + 1.) - C961);
    const double C963 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C964 = C962 * (C963 + 1.) * 0.0504 * xc_math::sqrt(C634) /
                        (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C965 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C966 =
        (C944 - C660 * C945 * C950) / C952 - (C959 - C964) / xc_math::pow(C965 + 1., 4);
    const double C967 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C968 =
        0.0252 * C647 / (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)));
    const double C969 = xc_math::pow(rhoA, C637) * 0.0042 *
                        (C968 + 0.0252 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)));
    const double C970 = xc_math::sqrt(C634) * C641 * xc_math::pow(C967 + 1., 2) * C659 * C969;
    const double C971 = xc_math::pow(rhoA, C637) * 0.0042 * C647 * 0.0252 *
                        xc_math::log(C643 + xc_math::sqrt(C647 + 1.));
    const double C972 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C973 = xc_math::sqrt(C634) * C641 * (C972 + 1.) * 0.0504 * xc_math::sqrt(C634);
    const double C974 =
        C659 * C971 * C973 / (xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C975 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C976 =
        xc_math::pow(2 * xc_math::sqrt(C634) * C641 * xc_math::pow(C975 + 1., 2), 2);
    const double C977 = xc_math::pow(rhoA, C637) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634);
    const double C978 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C979 =
        (C643 + xc_math::sqrt(C647 + 1.)) * C641 * (C978 + 1.) * 0.0504 * xc_math::sqrt(C634);
    const double C980 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C981 =
        C979 / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) + C641 * xc_math::pow(C980 + 1., 2);
    const double C982 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C983 =
        xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C982 + 1., 2), 2);
    const double C984 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C985 =
        0.00010584 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C986 = C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C641;
    const double C987 =
        xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641, 2);
    const double C988 = xc_math::pow(rhoA, C637) * (C985 - (-0.0042 * C986) / C987);
    const double C989 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C990 = 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) /
                        (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C991 = C661 * xc_math::pow(rhoA, C637) * (0.0042 * (C989 + 1.) - C990);
    const double C992 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C993 = C991 * (C992 + 1.) * 0.0504 * xc_math::sqrt(C634) /
                        ((C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C994 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C995 =
        (xc_math::pow(C984 + 1., 2) * C661 * C988 - C993) / xc_math::pow(C994 + 1., 4);
    const double C996 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C997 = xc_math::sqrt(C634) * C641 * xc_math::pow(C996 + 1., 2) * C659 *
                        xc_math::pow(rhoA, C637) * 0.00010584 * C647;
    const double C998 = xc_math::pow(rhoA, C637) * 0.0042 * C647 * 0.0252 *
                        xc_math::log(C643 + xc_math::sqrt(C647 + 1.));
    const double C999 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C1000 = xc_math::sqrt(C634) * C641 * (C999 + 1.) * 0.0504 * xc_math::sqrt(C634);
    const double C1001 = C659 * C998 * 2 * C1000 / ((C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C1002 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C1003 =
        xc_math::pow(2 * xc_math::sqrt(C634) * C641 * xc_math::pow(C1002 + 1., 2), 2);
    const double C1004 = (2 * C997 / (C643 + xc_math::sqrt(C647 + 1.)) - C1001) / C1003;
    const double C1005 = ((-C660 * C977 * C981) / C983 - C995) + C1004;
    const double C1007 = xc_math::pow(rhoA, C637) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634);
    const double C1008 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C1009 =
        -2 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634);
    const double C1010 =
        (C643 + xc_math::sqrt(C647 + 1.)) * C641 * (C1008 + 1.) * C1009 / xc_math::pow(C641, 2);
    const double C1011 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C1012 =
        C660 * C1007 * (C1010 + (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C1011 + 1., 2));
    const double C1013 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C1014 =
        xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C1013 + 1., 2), 2);
    const double C1015 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C1016 =
        -0.0042 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634);
    const double C1017 = C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
                         (C643 + xc_math::sqrt(C647 + 1.));
    const double C1018 =
        xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641, 2);
    const double C1019 = C1016 / xc_math::pow(C641, 2) - (-0.0042 * C1017) / C1018;
    const double C1020 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C1021 = 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) /
                         (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C1022 = C661 * xc_math::pow(rhoA, C637) * (0.0042 * (C1020 + 1.) - C1021);
    const double C1023 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C1024 =
        -2 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634);
    const double C1025 = xc_math::pow(C1015 + 1., 2) * C661 * xc_math::pow(rhoA, C637) * C1019 -
                         C1022 * (C1023 + 1.) * C1024 / xc_math::pow(C641, 2);
    const double C1026 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C1027 = xc_math::pow(rhoA, C637) * 0.0042 * C647 * 0.0252 *
                         xc_math::log(C643 + xc_math::sqrt(C647 + 1.));
    const double C1028 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C1029 =
        -2 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634);
    const double C1030 = xc_math::sqrt(C634) * C641 * (C1028 + 1.) * C1029 / xc_math::pow(C641, 2);
    const double C1031 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C1032 =
        C659 * C1027 * 2 * (C1030 + xc_math::sqrt(C634) * xc_math::pow(C1031 + 1., 2));
    const double C1033 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C1034 =
        xc_math::pow(2 * xc_math::sqrt(C634) * C641 * xc_math::pow(C1033 + 1., 2), 2);
    const double C1035 = ((-C1012) / C1014 - C1025 / xc_math::pow(C1026 + 1., 4)) - C1032 / C1034;
    const double C1036 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C1037 = 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) /
                         (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641);
    const double C1038 = C928 * xc_math::pow(rhoA, C637) * (0.0042 * (C1036 + 1.) - C1037);
    const double C1039 =
        xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) / C641;
    const double C1045 =
        C652 * C652 * C659 * 2 * xc_math::sqrt(C634) * 4 * xc_math::sqrt(C634) * 2 *
            xc_math::sqrt(C634) * C641 / xc_math::pow(2 * xc_math::sqrt(C634) * C641, 4) -
        C1042 * C659 * 2 * xc_math::sqrt(C634) / xc_math::pow(2 * xc_math::sqrt(C634) * C641, 2);
    const double C1046 =
        ((2 * C653 * C1040 + 2 * C660 * C1043) + 2 * C927 * C653) + 2 * C643 * C1045;
    const double C1047 =
        C637 * (C637 - 1) * xc_math::pow(rhoA, C637 - 2) * 0.0042 * C647 * 0.0252 *
            xc_math::sqrt(C634) +
        C637 * xc_math::pow(rhoA, C637 - 1) * 0.00010584 * xc_math::sqrt(C634) * C654;
    const double C1048 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1049 =
        ((((C1040 * C929 + C1047 * C660) /
               ((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C930 + 1., 2)) -
           C653 * C660 * C929 * C641 * xc_math::pow(C930 + 1., 2) /
               xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C930 + 1., 2),
                            2)) -
          C654 * C660 * C929 * xc_math::pow(C930 + 1., 2) * C641 /
              (2 * xc_math::sqrt(C647 + 1.) *
               xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C930 + 1., 2),
                            2))) -
         C652 * C660 * C929 * (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C930 + 1., 2) /
             xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C930 + 1., 2),
                          2)) -
        C1048 * C660 * C929 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * (C930 + 1.) /
            xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C930 + 1., 2), 2);
    const double C1050 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1051 =
        (C654 *
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 0.00010584 *
                  xc_math::sqrt(C634) -
              0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * C641 *
                  (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
                  xc_math::sqrt(C647 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2) -
         C653 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C641 /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2)) -
        C652 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C1052 =
        (C637 * (C637 - 1) * xc_math::pow(rhoA, C637 - 2) * (0.0042 * (C932 + 1.) - C933) +
         0.0042 * C637 * xc_math::pow(rhoA, C637 - 1) * C1050) -
        C637 * xc_math::pow(rhoA, C637 - 1) * C1051;
    const double C1053 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1054 =
        (C637 * (C637 - 1) * xc_math::pow(rhoA, C637 - 2) * 0.0042 * C647 * 0.0252 *
             xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) +
         C637 * xc_math::pow(rhoA, C637 - 1) * 0.0042 *
             (0.0252 * C647 / (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.))) +
              0.0252 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.))) *
             C654) +
        C653 * C637 * xc_math::pow(rhoA, C637 - 1) * 0.00010584 * C647 /
            (C643 + xc_math::sqrt(C647 + 1.));
    const double C1055 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1056 =
        (C1054 * C659 / (2 * xc_math::sqrt(C634) * C641 * xc_math::pow(C937 + 1., 2)) -
         C652 * C659 * C936 * 2 * xc_math::sqrt(C634) * xc_math::pow(C937 + 1., 2) /
             xc_math::pow(2 * xc_math::sqrt(C634) * C641 * xc_math::pow(C937 + 1., 2), 2)) -
        C1055 * C659 * C936 * 2 * xc_math::sqrt(C634) * C641 * 2 * (C937 + 1.) /
            xc_math::pow(2 * xc_math::sqrt(C634) * C641 * xc_math::pow(C937 + 1., 2), 2);
    const double C1057 =
        C637 * xc_math::pow(rhoA, C637 - 1) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) +
        xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634) * C654;
    const double C1058 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1059 =
        ((((C1045 * C939 + C1057 * C927) /
               ((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C940 + 1., 2)) -
           C653 * C927 * C939 * C641 * xc_math::pow(C940 + 1., 2) /
               xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C940 + 1., 2),
                            2)) -
          C654 * C927 * C939 * xc_math::pow(C940 + 1., 2) * C641 /
              (2 * xc_math::sqrt(C647 + 1.) *
               xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C940 + 1., 2),
                            2))) -
         C652 * C927 * C939 * (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C940 + 1., 2) /
             xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C940 + 1., 2),
                          2)) -
        C1058 * C927 * C939 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * (C940 + 1.) /
            xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C940 + 1., 2), 2);
    const double C1060 = ((((C1049 - C1041 * C934 / xc_math::pow(C935 + 1., 2)) -
                            C1052 * C661 / xc_math::pow(C935 + 1., 2)) +
                           C1053 * C661 * C934 * 2 * (C935 + 1.) / xc_math::pow(C935 + 1., 4)) +
                          C1056) +
                         C1059;
    const double C1061 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1062 =
        (((((C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C943 + 1., 2) * C660 * C637 *
                xc_math::pow(rhoA, C637 - 1) * 0.00010584 * xc_math::sqrt(C634) +
            C641 * xc_math::pow(C943 + 1., 2) * C660 * xc_math::pow(rhoA, C637) * 0.00010584 *
                xc_math::sqrt(C634) * C653) +
           C654 * C660 * xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634) *
               xc_math::pow(C943 + 1., 2) * C641 / (2 * xc_math::sqrt(C647 + 1.))) +
          (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C943 + 1., 2) * C660 *
              xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634) * C652) +
         (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * (C943 + 1.) * C660 *
             xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634) * C1061) +
        (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C943 + 1., 2) *
            xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634) * C1040;
    const double C1063 =
        C637 * xc_math::pow(rhoA, C637 - 1) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) +
        xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634) * C654;
    const double C1064 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1065 =
        ((C641 * (C946 + 1.) * 0.0504 * xc_math::sqrt(C634) * C653 +
          C654 * (C946 + 1.) * 0.0504 * xc_math::sqrt(C634) * C641 /
              (2 * xc_math::sqrt(C647 + 1.))) +
         (C643 + xc_math::sqrt(C647 + 1.)) * (C946 + 1.) * 0.0504 * xc_math::sqrt(C634) * C652) +
        (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 0.0504 * xc_math::sqrt(C634) * C1064;
    const double C1066 =
        ((C1065 / (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641) -
          C654 * C947 * C641 * (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
              (xc_math::sqrt(C647 + 1.) *
               xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                            2))) -
         C653 * C947 * 2 * xc_math::sqrt(C647 + 1.) * C641 /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2)) -
        C652 * C947 * 2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C1067 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1068 =
        ((C1066 + C1067 * (C949 + 1.) * C641 / xc_math::sqrt(C647 + 1.)) +
         C652 * xc_math::pow(C949 + 1., 2) / (2 * xc_math::sqrt(C647 + 1.))) -
        C654 * xc_math::pow(C949 + 1., 2) * C641 /
            (xc_math::sqrt(C647 + 1.) * xc_math::pow(2 * xc_math::sqrt(C647 + 1.), 2));
    const double C1069 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1070 =
        ((2 * C641 * xc_math::pow(C951 + 1., 2) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 *
              xc_math::pow(C951 + 1., 2) * C653 +
          C654 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C951 + 1., 2) *
              xc_math::pow(C951 + 1., 2) * C641 / xc_math::sqrt(C647 + 1.)) +
         2 * (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C951 + 1., 2) *
             (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C951 + 1., 2) * C652) +
        2 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * (C951 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C951 + 1., 2) * C1069;
    const double C1071 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1072 =
        ((-C653 * 0.00010584 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C641) /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2) -
         C654 * 0.00010584 * xc_math::sqrt(C634) * C641 *
             (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
             (xc_math::sqrt(C647 + 1.) *
              xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                           2))) -
        C652 * 0.00010584 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C1073 =
        (C654 * 0.00010584 * xc_math::sqrt(C634) * C641 *
             (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
             (2 * xc_math::sqrt(C647 + 1.)) +
         xc_math::sqrt(C647 + 1.) * C641 * 0.00010584 * xc_math::sqrt(C634) * C653) +
        xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * 0.00010584 *
            xc_math::sqrt(C634) * C652;
    const double C1074 =
        ((C647 * 0.0252 * xc_math::sqrt(C634) * C641 / xc_math::sqrt(C647 + 1.) +
          0.0252 * xc_math::sqrt(C634) * C641 *
              (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.)))) *
             C654 +
         C647 * 0.0252 * xc_math::sqrt(C634) *
             (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) * C652) +
        C647 * 0.0252 * xc_math::sqrt(C634) * C641 * C653;
    const double C1075 =
        (C654 * 2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * C641 *
             (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
             xc_math::sqrt(C647 + 1.) +
         4 * xc_math::sqrt(C647 + 1.) * C641 * 2 * xc_math::sqrt(C647 + 1.) *
             (C643 + xc_math::sqrt(C647 + 1.)) * C641 * C653) +
        4 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * 2 *
            xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * C652;
    const double C1076 =
        ((2 * C1073 / C957 + -0.0042 * C1074 / (xc_math::sqrt(C647 + 1.) * C957)) +
         C654 * 0.0042 * C956 / (2 * xc_math::sqrt(C647 + 1.) * (C647 + 1.) * C957)) +
        C1075 * (0.0042 * C956 / xc_math::sqrt(C647 + 1.) - 2 * C955) / xc_math::pow(C957, 2);
    const double C1077 =
        (((xc_math::pow(C953 + 1., 2) * C661 * C637 * xc_math::pow(rhoA, C637 - 1) * (C954 - C958) +
           2 * (C953 + 1.) * C661 * xc_math::pow(rhoA, C637) * (C954 - C958) * C1071) +
          xc_math::pow(C953 + 1., 2) * xc_math::pow(rhoA, C637) * (C954 - C958) * C1041) +
         xc_math::pow(C953 + 1., 2) * C661 * xc_math::pow(rhoA, C637) * C1072) -
        xc_math::pow(C953 + 1., 2) * C661 * xc_math::pow(rhoA, C637) * C1076;
    const double C1078 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1079 =
        (C654 *
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 0.00010584 *
                  xc_math::sqrt(C634) -
              0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * C641 *
                  (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
                  xc_math::sqrt(C647 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2) -
         C653 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C641 /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2)) -
        C652 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C1080 =
        ((C661 * C637 * xc_math::pow(rhoA, C637 - 1) * (0.0042 * (C960 + 1.) - C961) +
          xc_math::pow(rhoA, C637) * (0.0042 * (C960 + 1.) - C961) * C1041) +
         C661 * 0.0042 * xc_math::pow(rhoA, C637) * C1078) -
        C661 * xc_math::pow(rhoA, C637) * C1079;
    const double C1081 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1082 =
        (((C1080 * (C963 + 1.) * 0.0504 * xc_math::sqrt(C634) +
           C1081 * C962 * 0.0504 * xc_math::sqrt(C634)) /
              (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641) -
          C654 * C962 * (C963 + 1.) * 0.0504 * xc_math::sqrt(C634) * C641 *
              (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
              (xc_math::sqrt(C647 + 1.) *
               xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                            2))) -
         C653 * C962 * (C963 + 1.) * 0.0504 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
             C641 /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2)) -
        C652 * C962 * (C963 + 1.) * 0.0504 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C1083 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1084 =
        ((((((C1062 / C952 - C1040 * C945 * C950 / C952) - C1063 * C660 * C950 / C952) -
            C1068 * C660 * C945 / C952) +
           C1070 * (C660 * C945 * C950 - C944) / xc_math::pow(C952, 2)) -
          C1077 / xc_math::pow(C965 + 1., 4)) +
         C1082 / xc_math::pow(C965 + 1., 4)) +
        C1083 * (C959 - C964) * 4 * xc_math::pow(C965 + 1., 3) / xc_math::pow(C965 + 1., 8);
    const double C1085 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1086 =
        C654 *
            (0.0504 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) -
             0.0252 * C647 * (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
                 xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)), 2) -
        C653 * 0.0252 * C647 * 2 * xc_math::sqrt(C647 + 1.) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)), 2);
    const double C1087 =
        ((C637 * xc_math::pow(rhoA, C637 - 1) * 0.0042 *
              (C968 + 0.0252 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.))) +
          0.0042 * xc_math::pow(rhoA, C637) * C1086) +
         C653 * 0.00010584 * xc_math::pow(rhoA, C637) / (C643 + xc_math::sqrt(C647 + 1.))) +
        C654 * 0.00010584 * xc_math::pow(rhoA, C637) /
            (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)));
    const double C1088 = (xc_math::sqrt(C634) * xc_math::pow(C967 + 1., 2) * C659 * C969 * C652 +
                          xc_math::sqrt(C634) * C641 * 2 * (C967 + 1.) * C659 * C969 * C1085) +
                         xc_math::sqrt(C634) * C641 * xc_math::pow(C967 + 1., 2) * C659 * C1087;
    const double C1089 =
        (C637 * xc_math::pow(rhoA, C637 - 1) * 0.0042 * C647 * 0.0252 *
             xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) +
         xc_math::pow(rhoA, C637) * 0.0042 *
             (0.0252 * C647 / (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.))) +
              0.0252 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.))) *
             C654) +
        C653 * xc_math::pow(rhoA, C637) * 0.00010584 * C647 / (C643 + xc_math::sqrt(C647 + 1.));
    const double C1090 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1091 = xc_math::sqrt(C634) * (C972 + 1.) * 0.0504 * xc_math::sqrt(C634) * C652 +
                         xc_math::sqrt(C634) * C641 * 0.0504 * xc_math::sqrt(C634) * C1090;
    const double C1092 =
        (((C1089 * C659 * C973 + C1091 * C659 * C971) /
              (xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641) -
          C654 * C659 * C971 * C973 * C641 *
              (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
              (2 * xc_math::sqrt(C647 + 1.) *
               xc_math::pow(xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                            2))) -
         C653 * C659 * C971 * C973 * xc_math::sqrt(C647 + 1.) * C641 /
             xc_math::pow(xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641, 2)) -
        C652 * C659 * C971 * C973 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641, 2);
    const double C1093 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1094 = 4 * xc_math::sqrt(C634) * xc_math::pow(C975 + 1., 2) * 2 *
                             xc_math::sqrt(C634) * C641 * xc_math::pow(C975 + 1., 2) * C652 +
                         4 * xc_math::sqrt(C634) * C641 * 2 * (C975 + 1.) * 2 *
                             xc_math::sqrt(C634) * C641 * xc_math::pow(C975 + 1., 2) * C1093;
    const double C1095 =
        C637 * xc_math::pow(rhoA, C637 - 1) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) +
        xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634) * C654;
    const double C1096 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1097 =
        ((C641 * (C978 + 1.) * 0.0504 * xc_math::sqrt(C634) * C653 +
          C654 * (C978 + 1.) * 0.0504 * xc_math::sqrt(C634) * C641 /
              (2 * xc_math::sqrt(C647 + 1.))) +
         (C643 + xc_math::sqrt(C647 + 1.)) * (C978 + 1.) * 0.0504 * xc_math::sqrt(C634) * C652) +
        (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 0.0504 * xc_math::sqrt(C634) * C1096;
    const double C1098 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1099 =
        (((C1097 / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) -
           C653 * C979 * C641 / xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2)) -
          C654 * C979 * C641 /
              (2 * xc_math::sqrt(C647 + 1.) *
               xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2))) +
         (xc_math::pow(C980 + 1., 2) -
          C979 * (C643 + xc_math::sqrt(C647 + 1.)) /
              xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2)) *
             C652) +
        C641 * 2 * (C980 + 1.) * C1098;
    const double C1100 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1101 =
        ((2 * C641 * xc_math::pow(C982 + 1., 2) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 *
              xc_math::pow(C982 + 1., 2) * C653 +
          C654 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C982 + 1., 2) *
              xc_math::pow(C982 + 1., 2) * C641 / xc_math::sqrt(C647 + 1.)) +
         2 * (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C982 + 1., 2) *
             (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C982 + 1., 2) * C652) +
        2 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * (C982 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C982 + 1., 2) * C1100;
    const double C1102 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1103 =
        ((-C654 * 0.00010584 * xc_math::sqrt(C634) * C641 / (2 * xc_math::sqrt(C647 + 1.))) /
             xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2) -
         C653 * 0.00010584 * xc_math::sqrt(C634) * C641 /
             xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2)) -
        C652 * 0.00010584 * xc_math::sqrt(C634) * (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2);
    const double C1104 = (C647 * 0.0252 * xc_math::sqrt(C634) * C641 / xc_math::sqrt(C647 + 1.) +
                          0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C641) *
                             C654 +
                         C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C652;
    const double C1105 =
        (C654 * 2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * C641 *
             (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
             xc_math::sqrt(C647 + 1.) +
         4 * xc_math::sqrt(C647 + 1.) * C641 * 2 * xc_math::sqrt(C647 + 1.) *
             (C643 + xc_math::sqrt(C647 + 1.)) * C641 * C653) +
        4 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * 2 *
            xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * C652;
    const double C1106 = ((C637 * xc_math::pow(rhoA, C637 - 1) * (C985 - (-0.0042 * C986) / C987) +
                           xc_math::pow(rhoA, C637) * C1103) +
                          C1104 * 0.0042 * xc_math::pow(rhoA, C637) / C987) -
                         C1105 * xc_math::pow(rhoA, C637) * 0.0042 * C986 / xc_math::pow(C987, 2);
    const double C1107 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1108 =
        (C654 *
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 0.00010584 *
                  xc_math::sqrt(C634) -
              0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * C641 *
                  (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
                  xc_math::sqrt(C647 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2) -
         C653 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C641 /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2)) -
        C652 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C1109 =
        ((C661 * C637 * xc_math::pow(rhoA, C637 - 1) * (0.0042 * (C989 + 1.) - C990) +
          xc_math::pow(rhoA, C637) * (0.0042 * (C989 + 1.) - C990) * C1041) +
         C661 * 0.0042 * xc_math::pow(rhoA, C637) * C1107) -
        C661 * xc_math::pow(rhoA, C637) * C1108;
    const double C1110 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1111 = (((C1109 * (C992 + 1.) * 0.0504 * xc_math::sqrt(C634) +
                            C1110 * C991 * 0.0504 * xc_math::sqrt(C634)) /
                               ((C643 + xc_math::sqrt(C647 + 1.)) * C641) -
                           C653 * C991 * (C992 + 1.) * 0.0504 * xc_math::sqrt(C634) * C641 /
                               xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2)) -
                          C654 * C991 * (C992 + 1.) * 0.0504 * xc_math::sqrt(C634) * C641 /
                              (2 * xc_math::sqrt(C647 + 1.) *
                               xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2))) -
                         C652 * C991 * (C992 + 1.) * 0.0504 * xc_math::sqrt(C634) *
                             (C643 + xc_math::sqrt(C647 + 1.)) /
                             xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2);
    const double C1112 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1113 =
        (((C1102 * 2 * (C984 + 1.) * C661 * C988 + C1041 * xc_math::pow(C984 + 1., 2) * C988) +
          C1106 * xc_math::pow(C984 + 1., 2) * C661) /
             xc_math::pow(C994 + 1., 4) -
         C1111 / xc_math::pow(C994 + 1., 4)) -
        C1112 * (xc_math::pow(C984 + 1., 2) * C661 * C988 - C993) * 4 * xc_math::pow(C994 + 1., 3) /
            xc_math::pow(C994 + 1., 8);
    const double C1114 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1115 = ((xc_math::sqrt(C634) * C641 * xc_math::pow(C996 + 1., 2) * C659 * C637 *
                               xc_math::pow(rhoA, C637 - 1) * 0.00010584 * C647 +
                           xc_math::sqrt(C634) * xc_math::pow(C996 + 1., 2) * C659 *
                               xc_math::pow(rhoA, C637) * 0.00010584 * C647 * C652) +
                          xc_math::sqrt(C634) * C641 * 2 * (C996 + 1.) * C659 *
                              xc_math::pow(rhoA, C637) * 0.00010584 * C647 * C1114) +
                         xc_math::sqrt(C634) * C641 * xc_math::pow(C996 + 1., 2) * C659 *
                             0.00010584 * xc_math::pow(rhoA, C637) * C654;
    const double C1116 =
        (C637 * xc_math::pow(rhoA, C637 - 1) * 0.0042 * C647 * 0.0252 *
             xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) +
         xc_math::pow(rhoA, C637) * 0.0042 *
             (0.0252 * C647 / (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.))) +
              0.0252 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.))) *
             C654) +
        C653 * xc_math::pow(rhoA, C637) * 0.00010584 * C647 / (C643 + xc_math::sqrt(C647 + 1.));
    const double C1117 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1118 = xc_math::sqrt(C634) * (C999 + 1.) * 0.0504 * xc_math::sqrt(C634) * C652 +
                         xc_math::sqrt(C634) * C641 * 0.0504 * xc_math::sqrt(C634) * C1117;
    const double C1119 = (((C1116 * C659 * 2 * C1000 + C1118 * 2 * C659 * C998) /
                               ((C643 + xc_math::sqrt(C647 + 1.)) * C641) -
                           C653 * C659 * C998 * 2 * C1000 * C641 /
                               xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2)) -
                          C654 * C659 * C998 * 2 * C1000 * C641 /
                              (2 * xc_math::sqrt(C647 + 1.) *
                               xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2))) -
                         C652 * C659 * C998 * 2 * C1000 * (C643 + xc_math::sqrt(C647 + 1.)) /
                             xc_math::pow((C643 + xc_math::sqrt(C647 + 1.)) * C641, 2);
    const double C1120 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1121 = 4 * xc_math::sqrt(C634) * xc_math::pow(C1002 + 1., 2) * 2 *
                             xc_math::sqrt(C634) * C641 * xc_math::pow(C1002 + 1., 2) * C652 +
                         4 * xc_math::sqrt(C634) * C641 * 2 * (C1002 + 1.) * 2 *
                             xc_math::sqrt(C634) * C641 * xc_math::pow(C1002 + 1., 2) * C1120;
    const double C1122 =
        (((2 * C1115 / ((C643 + xc_math::sqrt(C647 + 1.)) * C1003) -
           C653 * 2 * C997 / (xc_math::pow(C643 + xc_math::sqrt(C647 + 1.), 2) * C1003)) -
          C654 * C997 /
              (xc_math::sqrt(C647 + 1.) * xc_math::pow(C643 + xc_math::sqrt(C647 + 1.), 2) *
               C1003)) -
         C1119 / C1003) +
        C1121 * (C1001 - 2 * C997 / (C643 + xc_math::sqrt(C647 + 1.))) / xc_math::pow(C1003, 2);
    const double C1123 = (((((-C1095 * C660 * C981) / C983 - C1040 * C977 * C981 / C983) -
                            C1099 * C660 * C977 / C983) +
                           C1101 * C660 * C977 * C981 / xc_math::pow(C983, 2)) -
                          C1113) +
                         C1122;
    const double C1124 =
        ((((((C1060 + C654 * C1084) + C1088 * 2 * C654 / C976) - C1092 * C654 / C976) +
           C1094 * C654 * (C974 - 2 * C970) / xc_math::pow(C976, 2)) +
          (C966 + (2 * C970 - C974) / C976) * C1044) +
         C653 * C1123) +
        C1005 * C1043;
    const double C1125 =
        C637 * xc_math::pow(rhoA, C637 - 1) * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) +
        xc_math::pow(rhoA, C637) * 0.00010584 * xc_math::sqrt(C634) * C654;
    const double C1126 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1127 = C653 * -0.0504 * xc_math::sqrt(C634) / (C643 + xc_math::sqrt(C647 + 1.)) +
                         C654 * -0.0504 * xc_math::sqrt(C634) /
                             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)));
    const double C1128 =
        (((C653 * C641 * (C1008 + 1.) * C1009 / xc_math::pow(C641, 2) +
           C654 * (C1008 + 1.) * C1009 * C641 /
               (2 * xc_math::sqrt(C647 + 1.) * xc_math::pow(C641, 2))) +
          C652 *
              (xc_math::pow(C641, 2) * (C643 + xc_math::sqrt(C647 + 1.)) * (C1008 + 1.) * C1009 -
               (C643 + xc_math::sqrt(C647 + 1.)) * C641 * (C1008 + 1.) * C1009 * 2 * C641) /
              xc_math::pow(C641, 4)) +
         C1126 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * C1009 / xc_math::pow(C641, 2)) +
        C1127 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * (C1008 + 1.) / xc_math::pow(C641, 2);
    const double C1129 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1130 =
        ((((C1007 * (C1010 + (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C1011 + 1., 2)) *
                C1040 +
            C660 * (C1010 + (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C1011 + 1., 2)) *
                C1125) +
           C660 * C1007 * C1128) +
          C660 * C1007 * xc_math::pow(C1011 + 1., 2) * C653) +
         C654 * C660 * C1007 * xc_math::pow(C1011 + 1., 2) / (2 * xc_math::sqrt(C647 + 1.))) +
        C660 * C1007 * (C643 + xc_math::sqrt(C647 + 1.)) * 2 * (C1011 + 1.) * C1129;
    const double C1131 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1132 =
        ((2 * C641 * xc_math::pow(C1013 + 1., 2) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 *
              xc_math::pow(C1013 + 1., 2) * C653 +
          C654 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C1013 + 1., 2) *
              xc_math::pow(C1013 + 1., 2) * C641 / xc_math::sqrt(C647 + 1.)) +
         2 * (C643 + xc_math::sqrt(C647 + 1.)) * xc_math::pow(C1013 + 1., 2) *
             (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C1013 + 1., 2) * C652) +
        2 * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * (C1013 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) * C641 * xc_math::pow(C1013 + 1., 2) * C1131;
    const double C1133 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1134 =
        C653 * -0.00010584 * xc_math::sqrt(C634) / (C643 + xc_math::sqrt(C647 + 1.)) +
        C654 * -0.00010584 * xc_math::sqrt(C634) /
            (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)));
    const double C1135 = (C647 * 0.0252 * xc_math::sqrt(C634) *
                              (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
                              xc_math::sqrt(C647 + 1.) +
                          0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
                              (C643 + xc_math::sqrt(C647 + 1.))) *
                             C654 +
                         C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C653;
    const double C1136 =
        (C654 * 2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 2 * C641 *
             (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
             xc_math::sqrt(C647 + 1.) +
         4 * xc_math::sqrt(C647 + 1.) * C641 * 2 * xc_math::sqrt(C647 + 1.) *
             (C643 + xc_math::sqrt(C647 + 1.)) * C641 * C653) +
        4 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * 2 *
            xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * C652;
    const double C1137 =
        ((C1134 / xc_math::pow(C641, 2) - C652 * C1016 * 2 * C641 / xc_math::pow(C641, 4)) +
         0.0042 * C1135 / C1018) -
        C1136 * 0.0042 * C1017 / xc_math::pow(C1018, 2);
    const double C1138 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1139 =
        (C654 *
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 0.00010584 *
                  xc_math::sqrt(C634) -
              0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * C641 *
                  (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
                  xc_math::sqrt(C647 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2) -
         C653 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C641 /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2)) -
        C652 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C1140 =
        ((C661 * C637 * xc_math::pow(rhoA, C637 - 1) * (0.0042 * (C1020 + 1.) - C1021) +
          xc_math::pow(rhoA, C637) * (0.0042 * (C1020 + 1.) - C1021) * C1041) +
         C661 * 0.0042 * xc_math::pow(rhoA, C637) * C1138) -
        C661 * xc_math::pow(rhoA, C637) * C1139;
    const double C1141 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1142 = C653 * -0.0504 * xc_math::sqrt(C634) / (C643 + xc_math::sqrt(C647 + 1.)) +
                         C654 * -0.0504 * xc_math::sqrt(C634) /
                             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)));
    const double C1143 =
        ((((((xc_math::pow(C1015 + 1., 2) * C661 * C637 * xc_math::pow(rhoA, C637 - 1) * C1019 +
              2 * (C1015 + 1.) * C661 * xc_math::pow(rhoA, C637) * C1019 * C1133) +
             xc_math::pow(C1015 + 1., 2) * xc_math::pow(rhoA, C637) * C1019 * C1041) +
            xc_math::pow(C1015 + 1., 2) * C661 * xc_math::pow(rhoA, C637) * C1137) -
           C1140 * (C1023 + 1.) * C1024 / xc_math::pow(C641, 2)) -
          C1141 * C1022 * C1024 / xc_math::pow(C641, 2)) -
         C1142 * C1022 * (C1023 + 1.) / xc_math::pow(C641, 2)) +
        C652 * C1022 * (C1023 + 1.) * C1024 * 2 * C641 / xc_math::pow(C641, 4);
    const double C1144 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1145 =
        (C637 * xc_math::pow(rhoA, C637 - 1) * 0.0042 * C647 * 0.0252 *
             xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) +
         xc_math::pow(rhoA, C637) * 0.0042 *
             (0.0252 * C647 / (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.))) +
              0.0252 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.))) *
             C654) +
        C653 * xc_math::pow(rhoA, C637) * 0.00010584 * C647 / (C643 + xc_math::sqrt(C647 + 1.));
    const double C1146 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1147 = C653 * -0.0504 * xc_math::sqrt(C634) / (C643 + xc_math::sqrt(C647 + 1.)) +
                         C654 * -0.0504 * xc_math::sqrt(C634) /
                             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)));
    const double C1148 = (C652 *
                              (xc_math::pow(C641, 2) * xc_math::sqrt(C634) * (C1028 + 1.) * C1029 -
                               xc_math::sqrt(C634) * C641 * (C1028 + 1.) * C1029 * 2 * C641) /
                              xc_math::pow(C641, 4) +
                          C1146 * xc_math::sqrt(C634) * C641 * C1029 / xc_math::pow(C641, 2)) +
                         C1147 * xc_math::sqrt(C634) * C641 * (C1028 + 1.) / xc_math::pow(C641, 2);
    const double C1149 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1150 =
        (C659 * 2 * (C1030 + xc_math::sqrt(C634) * xc_math::pow(C1031 + 1., 2)) * C1145 +
         2 * C659 * C1027 * C1148) +
        C659 * C1027 * 2 * xc_math::sqrt(C634) * 2 * (C1031 + 1.) * C1149;
    const double C1151 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1152 = 4 * xc_math::sqrt(C634) * xc_math::pow(C1033 + 1., 2) * 2 *
                             xc_math::sqrt(C634) * C641 * xc_math::pow(C1033 + 1., 2) * C652 +
                         4 * xc_math::sqrt(C634) * C641 * 2 * (C1033 + 1.) * 2 *
                             xc_math::sqrt(C634) * C641 * xc_math::pow(C1033 + 1., 2) * C1151;
    const double C1153 =
        ((((C1132 * C1012 / xc_math::pow(C1014, 2) - C1130 / C1014) -
           C1143 / xc_math::pow(C1026 + 1., 4)) +
          C1144 * C1025 * 4 * xc_math::pow(C1026 + 1., 3) / xc_math::pow(C1026 + 1., 8)) -
         C1150 / C1034) +
        C1152 * C1032 / xc_math::pow(C1034, 2);
    const double C1154 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    const double C1155 =
        (C654 *
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641 * 0.00010584 *
                  xc_math::sqrt(C634) -
              0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * C641 *
                  (xc_math::sqrt(C647 + 1.) + (C643 + xc_math::sqrt(C647 + 1.))) /
                  xc_math::sqrt(C647 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2) -
         C653 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) * C641 /
             xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                          2)) -
        C652 * 0.0042 * C647 * 0.0252 * xc_math::sqrt(C634) * 2 * xc_math::sqrt(C647 + 1.) *
            (C643 + xc_math::sqrt(C647 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641,
                         2);
    const double C1156 =
        ((C928 * C637 * xc_math::pow(rhoA, C637 - 1) * (0.0042 * (C1036 + 1.) - C1037) +
          xc_math::pow(rhoA, C637) * (0.0042 * (C1036 + 1.) - C1037) * C1046) +
         C928 * 0.0042 * xc_math::pow(rhoA, C637) * C1154) -
        C928 * xc_math::pow(rhoA, C637) * C1155;
    const double C1157 =
        (C653 * 0.0252 * xc_math::sqrt(C634) / ((C643 + xc_math::sqrt(C647 + 1.)) * C641) +
         C654 * 0.0252 * xc_math::sqrt(C634) /
             (2 * xc_math::sqrt(C647 + 1.) * (C643 + xc_math::sqrt(C647 + 1.)) * C641)) -
        C652 * xc_math::log(C643 + xc_math::sqrt(C647 + 1.)) * 0.0252 * xc_math::sqrt(C634) /
            xc_math::pow(C641, 2);
    tensor.upper[4] =
        (((C1124 + C652 * C1153) + C1035 * C1042) - C1156 / xc_math::pow(C1039 + 1., 2)) +
        C1157 * C1038 * 2 * (C1039 + 1.) / xc_math::pow(C1039 + 1., 4);

    tensor.upper[10] = 0;

    tensor.upper[20] = 0;

    tensor.upper[2] = 0;

    tensor.upper[5] = 0;

    tensor.upper[11] = 0;

    tensor.upper[21] = 0;

    const double C1169 = rhoA + 1e-16;
    const double C1170 = 1. / 3.;
    const double C1171 = 4. / 3.;
    const double C1172 = 8. / 3.;
    const double C1173 = 12. / 3.;
    const double C1174 = 16. / 3.;
    const double C1175 = xc_math::sqrt(sigmaAa);
    const double C1176 = 2 * C1175;
    const double C1177 = xc_math::pow(C1169, C1170);
    const double C1178 = xc_math::pow(C1169, C1171);
    const double C1179 = xc_math::pow(C1169, C1172);
    const double C1180 = xc_math::pow(C1169, C1173);
    const double C1181 = xc_math::pow(C1169, C1174);
    const double C1182 = xc_math::pow(rhoA, C1171);
    const double C1183 = 3. * C1179;
    const double C1184 = 4. * C1177;
    const double C1185 = 4 * C1181;
    const double C1186 = C1177 * sigmaAa;
    const double C1187 = C1175 / C1178;
    const double C1188 = -8. * C1186;
    const double C1189 = C1175 * C1184;
    const double C1190 = C1178 * C1183;
    const double C1191 = excgrid::internal::AsinhOverX(C1187);
    const double C1192 = excgrid::internal::AsinhOverXDerivX2(C1187);
    const double C1193 = xc_math::pow(C1187, 2);
    const double C1194 = C1191 * C1188;
    const double C1195 = C1192 * C1176;
    const double C1196 = C1193 * C1191;
    const double C1197 = C1193 + 1;
    const double C1198 = C1193 + 2;
    const double C1199 = 0.0252 * C1196;
    const double C1200 = C1195 * C1189;
    const double C1201 = C1194 / C1190;
    const double C1202 = xc_math::sqrt(C1197);
    const double C1203 = 2 * C1202;
    const double C1204 = C1199 + 1;
    const double C1205 = 1 / C1202;
    const double C1206 = C1200 / 3.;
    const double C1207 = C1190 * C1203;
    const double C1208 = C1204 * C1198;
    const double C1209 = C1191 + C1205;
    const double C1210 = -C1206;
    const double C1211 = xc_math::pow(C1204, 3);
    const double C1212 = xc_math::pow(C1205, 3);
    const double C1213 = C1204 * C1209;
    const double C1214 = C1207 * C1197;
    const double C1215 = C1208 * C1212;
    const double C1216 = C1211 * C1185;
    const double C1217 = C1210 / C1180;
    const double C1218 = xc_math::pow(C1209, 2);
    const double C1219 = 3 * C1213;
    const double C1220 = C1193 * C1217;
    const double C1221 = C1193 * C1218;
    const double C1222 = C1188 / C1214;
    const double C1223 = 0.0504 * C1221;
    const double C1224 = C1215 + C1219;
    const double C1225 = C1220 + C1201;
    const double C1226 = C1217 - C1222;
    const double C1227 = C1224 - C1223;
    tensor.upper[7] = (C1216 * (C1182 * 0.00010584 *
                                    (((C1208 * xc_math::pow(C1205, 2) * 24. * C1186 / C1214 +
                                       (C1204 * C1188 / C1190 + 0.0252 * C1225 * C1198) * C1212) +
                                      3 * (C1204 * C1226 + 0.0252 * C1225 * C1209)) -
                                     0.0504 * (C1193 * 2 * C1226 * C1209 + C1218 * C1188 / C1190)) +
                                0.00010584 * C1227 * 4. * xc_math::pow(rhoA, C1170) / 3.) -
                       C1182 * 0.00010584 * C1227 *
                           (C1211 * 64. * xc_math::pow(C1169, 13. / 3.) / 3. +
                            0.0756 * C1225 * xc_math::pow(C1204, 2) * C1185)) /
                      xc_math::pow(C1216, 2);

    tensor.upper[13] = 0;

    tensor.upper[23] = 0;

    tensor.upper[16] = 0;

    tensor.upper[26] = 0;

    const double C1232 = rhoB + 1e-16;
    const double C1233 = 4. / 3.;
    const double C1234 = xc_math::sqrt(sigmaBb);
    const double C1235 = xc_math::pow(C1232, C1233);
    const double C1236 = C1234 / C1235;
    tensor.upper[30] =
        xc_math::pow(rhoB, C1233) * 0.00010584 *
        ((0.0252 * xc_math::pow(C1236, 2) * 0 * (xc_math::pow(C1236, 2) + 2) *
              xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C1236, 2) + 1), 3) +
          3 * ((0.0252 * xc_math::pow(C1236, 2) * excgrid::internal::AsinhOverX(C1236) + 1) * 0 +
               0.0252 * xc_math::pow(C1236, 2) * 0 *
                   (excgrid::internal::AsinhOverX(C1236) +
                    1 / xc_math::sqrt(xc_math::pow(C1236, 2) + 1)))) -
         0.0504 * xc_math::pow(C1236, 2) * 2 * 0 *
             (excgrid::internal::AsinhOverX(C1236) +
              1 / xc_math::sqrt(xc_math::pow(C1236, 2) + 1))) /
        (xc_math::pow(0.0252 * xc_math::pow(C1236, 2) * excgrid::internal::AsinhOverX(C1236) + 1,
                      3) *
         4 * xc_math::pow(C1232, 16. / 3.));

    const double C633 = rhoB + 1e-16;
    const double C635 = sigmaBb + SigmaGuard;
    const double C640 = xc_math::sqrt(C635);
    const double C642 = xc_math::pow(C633, C637);
    const double C644 = C640 / C642;
    const double C648 = xc_math::pow(C644, 2);
    const double C655 = 1;
    const double C656 = C637 * xc_math::pow(C633, C637 - 1) * C655;
    const double C657 = (-C656 * xc_math::sqrt(C635)) / xc_math::pow(C642, 2);
    const double C658 = 2 * C644 * C657;
    const double C1365 = C637 * (C637 - 1) * xc_math::pow(C633, C637 - 2) * xc_math::pow(C655, 2);
    const double C1366 = C656 * C656 * xc_math::sqrt(C635) * 2 * C642 / xc_math::pow(C642, 4) -
                         C1365 * xc_math::sqrt(C635) / xc_math::pow(C642, 2);
    const double C1367 = 2 * xc_math::pow(C657, 2) + 2 * C644 * C1366;
    const double C1237 = C637 * (C637 - 1) * xc_math::pow(C633, C637 - 2) * xc_math::pow(C655, 2);
    const double C1238 = C656 * C656 * xc_math::sqrt(C635) * 2 * C642 / xc_math::pow(C642, 4) -
                         C1237 * xc_math::sqrt(C635) / xc_math::pow(C642, 2);
    const double C1239 = 2 * xc_math::pow(C657, 2) + 2 * C644 * C1238;
    const double C1240 =
        C637 * xc_math::pow(rhoB, C637 - 1) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635);
    const double C1241 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1243 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1244 = 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) /
                         (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1245 = C637 * xc_math::pow(rhoB, C637 - 1) * (0.0042 * (C1243 + 1.) - C1244);
    const double C1246 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1247 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1249 =
        C648 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635);
    const double C1250 = C656 * C637 * xc_math::pow(rhoB, C637 - 1) * -0.0042 * C1249;
    const double C1251 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1253 = xc_math::pow(rhoB, C637) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635);
    const double C1254 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1256 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1257 = (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1256 + 1., 2) *
                         C657 * xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635);
    const double C1258 = xc_math::pow(rhoB, C637) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635);
    const double C1259 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1260 =
        (C644 + xc_math::sqrt(C648 + 1.)) * C642 * (C1259 + 1.) * 0.0504 * xc_math::sqrt(C635);
    const double C1261 =
        C1260 / (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1262 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1263 =
        C1261 + xc_math::pow(C1262 + 1., 2) * C642 / (2 * xc_math::sqrt(C648 + 1.));
    const double C1264 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1265 =
        xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1264 + 1., 2), 2);
    const double C1266 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1267 = 0.00010584 * xc_math::sqrt(C635) /
                         (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1268 = xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 *
                         0.00010584 * xc_math::sqrt(C635);
    const double C1269 = C648 * 0.0252 * xc_math::sqrt(C635) * C642 *
                         (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.)));
    const double C1270 =
        xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642, 2);
    const double C1271 = (2 * C1268 - 0.0042 * C1269 / xc_math::sqrt(C648 + 1.)) / C1270;
    const double C1272 =
        xc_math::pow(C1266 + 1., 2) * C658 * xc_math::pow(rhoB, C637) * (C1267 - C1271);
    const double C1273 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1274 = 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) /
                         (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1275 = C658 * xc_math::pow(rhoB, C637) * (0.0042 * (C1273 + 1.) - C1274);
    const double C1276 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1277 = C1275 * (C1276 + 1.) * 0.0504 * xc_math::sqrt(C635) /
                         (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1278 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1279 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1280 = 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) /
                         (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1281 = C637 * xc_math::pow(rhoB, C637 - 1) * (0.0042 * (C1279 + 1.) - C1280);
    const double C1282 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1283 =
        (C1272 - C1277) / xc_math::pow(C1278 + 1., 4) + C1281 / xc_math::pow(C1282 + 1., 2);
    const double C1284 = (C1257 - C657 * C1258 * C1263) / C1265 - C1283;
    const double C1285 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1286 = C648 * 0.0252 * xc_math::sqrt(C635) /
                         (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)));
    const double C1287 =
        C1286 + xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635);
    const double C1288 = xc_math::pow(C642, 2) * xc_math::pow(C1285 + 1., 2) * C656 *
                         xc_math::pow(rhoB, C637) * -0.0042 * C1287;
    const double C1289 =
        C648 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635);
    const double C1290 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1291 = C656 * xc_math::pow(rhoB, C637) * -0.0042 * C1289 * xc_math::pow(C642, 2) *
                         (C1290 + 1.) * 0.0504 * xc_math::sqrt(C635);
    const double C1292 =
        C1291 / (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1293 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1294 =
        (C1288 - C1292) / xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1293 + 1., 2), 2);
    const double C1295 = xc_math::pow(rhoB, C637) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635);
    const double C1296 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1297 =
        (C644 + xc_math::sqrt(C648 + 1.)) * C642 * (C1296 + 1.) * 0.0504 * xc_math::sqrt(C635);
    const double C1298 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1299 =
        C1297 / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) + C642 * xc_math::pow(C1298 + 1., 2);
    const double C1300 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1301 =
        xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1300 + 1., 2), 2);
    const double C1302 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1303 =
        0.00010584 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1304 = C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C642;
    const double C1305 =
        xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642, 2);
    const double C1306 = xc_math::pow(rhoB, C637) * (C1303 - (-0.0042 * C1304) / C1305);
    const double C1307 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1308 = 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) /
                         (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1309 = C658 * xc_math::pow(rhoB, C637) * (0.0042 * (C1307 + 1.) - C1308);
    const double C1310 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1311 = C1309 * (C1310 + 1.) * 0.0504 * xc_math::sqrt(C635) /
                         ((C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1312 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1313 =
        (xc_math::pow(C1302 + 1., 2) * C658 * C1306 - C1311) / xc_math::pow(C1312 + 1., 4);
    const double C1314 =
        C637 * xc_math::pow(rhoB, C637 - 1) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635);
    const double C1315 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1316 =
        C1314 / ((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1315 + 1., 2));
    const double C1317 = (-C657 * C1295 * C1299) / C1301 - (C1313 - C1316);
    const double C1318 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1319 = xc_math::pow(rhoB, C637) * -0.0042 * C648 * 0.0252 * xc_math::sqrt(C635);
    const double C1320 = xc_math::pow(C642, 2) * xc_math::pow(C1318 + 1., 2) * C656 * C1319 /
                         (C644 + xc_math::sqrt(C648 + 1.));
    const double C1321 =
        C648 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635);
    const double C1322 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1323 = C656 * xc_math::pow(rhoB, C637) * -0.0042 * C1321 * xc_math::pow(C642, 2) *
                         (C1322 + 1.) * 0.0504 * xc_math::sqrt(C635);
    const double C1324 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1325 = (C1320 - C1323 / ((C644 + xc_math::sqrt(C648 + 1.)) * C642)) /
                         xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1324 + 1., 2), 2);
    const double C1326 = xc_math::pow(rhoB, C637) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635);
    const double C1327 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1328 =
        -2 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635);
    const double C1329 =
        (C644 + xc_math::sqrt(C648 + 1.)) * C642 * (C1327 + 1.) * C1328 / xc_math::pow(C642, 2);
    const double C1330 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1331 =
        C657 * C1326 * (C1329 + (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1330 + 1., 2));
    const double C1332 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1333 =
        xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1332 + 1., 2), 2);
    const double C1334 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1335 =
        -0.0042 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635);
    const double C1336 = C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
                         (C644 + xc_math::sqrt(C648 + 1.));
    const double C1337 =
        xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642, 2);
    const double C1338 = C1335 / xc_math::pow(C642, 2) - (-0.0042 * C1336) / C1337;
    const double C1339 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1340 = 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) /
                         (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1341 = C658 * xc_math::pow(rhoB, C637) * (0.0042 * (C1339 + 1.) - C1340);
    const double C1342 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1343 =
        -2 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635);
    const double C1344 = xc_math::pow(C1334 + 1., 2) * C658 * xc_math::pow(rhoB, C637) * C1338 -
                         C1341 * (C1342 + 1.) * C1343 / xc_math::pow(C642, 2);
    const double C1345 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1346 =
        C648 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635);
    const double C1347 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1348 = C637 * xc_math::pow(rhoB, C637 - 1) * -0.0042 * C1346 /
                         (xc_math::pow(C642, 2) * xc_math::pow(C1347 + 1., 2));
    const double C1349 = (-C1331) / C1333 - (C1344 / xc_math::pow(C1345 + 1., 4) - C1348);
    const double C1350 =
        C648 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635);
    const double C1351 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1352 =
        -2 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635);
    const double C1353 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1354 = xc_math::pow(C642, 2) * (C1351 + 1.) * C1352 / xc_math::pow(C642, 2) +
                         2 * C642 * xc_math::pow(C1353 + 1., 2);
    const double C1355 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1356 = C656 * xc_math::pow(rhoB, C637) * -0.0042 * C1350 * C1354 /
                         xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1355 + 1., 2), 2);
    const double C1358 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1359 = 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) /
                         (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1360 = C1239 * xc_math::pow(rhoB, C637) * (0.0042 * (C1358 + 1.) - C1359);
    const double C1361 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1362 =
        C648 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635);
    const double C1363 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1371 = C637 * (C637 - 1) * (C637 - 2) * xc_math::pow(C633, C637 - 3) *
                         xc_math::pow(C655, 2) * C655;
    const double C1372 =
        (C1365 * (C656 * xc_math::sqrt(C635) * 2 * C642 + C656 * xc_math::sqrt(C635) * 2 * C642) /
             xc_math::pow(C642, 4) +
         ((xc_math::pow(C642, 4) * C656 * 2 * C656 * xc_math::sqrt(C635) -
           C656 * C656 * xc_math::sqrt(C635) * 2 * C642 * 4 * xc_math::pow(C642, 3)) /
              xc_math::pow(C642, 8) -
          (-C1237 * xc_math::sqrt(C635) * 2 * C642) / xc_math::pow(C642, 4)) *
             C656) -
        C1371 * xc_math::sqrt(C635) / xc_math::pow(C642, 2);
    const double C1373 = (4 * C657 * C1366 + 2 * C1238 * C657) + 2 * C644 * C1372;
    const double C1374 =
        C637 * (C637 - 1) * xc_math::pow(rhoB, C637 - 2) * 0.0042 * C648 * 0.0252 *
            xc_math::sqrt(C635) +
        C637 * xc_math::pow(rhoB, C637 - 1) * 0.00010584 * xc_math::sqrt(C635) * C658;
    const double C1375 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1376 =
        ((((C1366 * C1240 + C1374 * C657) /
               ((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1241 + 1., 2)) -
           C657 * C657 * C1240 * C642 * xc_math::pow(C1241 + 1., 2) /
               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1241 + 1., 2),
                            2)) -
          C658 * C657 * C1240 * xc_math::pow(C1241 + 1., 2) * C642 /
              (2 * xc_math::sqrt(C648 + 1.) *
               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1241 + 1., 2),
                            2))) -
         C656 * C657 * C1240 * (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1241 + 1., 2) /
             xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1241 + 1., 2),
                          2)) -
        C1375 * C657 * C1240 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * (C1241 + 1.) /
            xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1241 + 1., 2), 2);
    const double C1377 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1378 =
        (C658 *
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 0.00010584 *
                  xc_math::sqrt(C635) -
              0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * C642 *
                  (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
                  xc_math::sqrt(C648 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2) -
         C657 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C642 /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2)) -
        C656 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1379 =
        (C637 * (C637 - 1) * xc_math::pow(rhoB, C637 - 2) * (0.0042 * (C1243 + 1.) - C1244) +
         0.0042 * C637 * xc_math::pow(rhoB, C637 - 1) * C1377) -
        C637 * xc_math::pow(rhoB, C637 - 1) * C1378;
    const double C1380 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1381 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1382 =
        (C637 * (C637 - 1) * (C637 - 2) * xc_math::pow(rhoB, C637 - 3) *
             (C649 + 0.0042 * C648 / (C1247 + 1.)) +
         C658 * 0.0042 * C637 * (C637 - 1) * xc_math::pow(rhoB, C637 - 2) / (C1247 + 1.)) -
        C1381 * C637 * (C637 - 1) * xc_math::pow(rhoB, C637 - 2) * 0.0042 * C648 /
            xc_math::pow(C1247 + 1., 2);
    const double C1383 =
        (C648 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.))) +
         xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635)) *
            C658 +
        C657 * C648 * 0.0252 * xc_math::sqrt(C635) / (C644 + xc_math::sqrt(C648 + 1.));
    const double C1384 =
        (C656 * C637 * (C637 - 1) * xc_math::pow(rhoB, C637 - 2) * -0.0042 * C1249 +
         C637 * xc_math::pow(rhoB, C637 - 1) * -0.0042 * C1249 * C1365) +
        C656 * -0.0042 * C637 * xc_math::pow(rhoB, C637 - 1) * C1383;
    const double C1385 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1386 =
        ((((((C1376 - C1367 * C1245 / xc_math::pow(C1246 + 1., 2)) -
             C1379 * C658 / xc_math::pow(C1246 + 1., 2)) +
            C1380 * C658 * C1245 * 2 * (C1246 + 1.) / xc_math::pow(C1246 + 1., 4)) -
           C1382) +
          C1384 / (xc_math::pow(C642, 2) * xc_math::pow(C1251 + 1., 2))) -
         C656 * C1250 * 2 * C642 * xc_math::pow(C1251 + 1., 2) /
             xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1251 + 1., 2), 2)) -
        C1385 * C1250 * xc_math::pow(C642, 2) * 2 * (C1251 + 1.) /
            xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1251 + 1., 2), 2);
    const double C1387 =
        C637 * xc_math::pow(rhoB, C637 - 1) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) +
        xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635) * C658;
    const double C1388 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1389 =
        ((((C1372 * C1253 + C1387 * C1238) /
               ((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1254 + 1., 2)) -
           C657 * C1238 * C1253 * C642 * xc_math::pow(C1254 + 1., 2) /
               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1254 + 1., 2),
                            2)) -
          C658 * C1238 * C1253 * xc_math::pow(C1254 + 1., 2) * C642 /
              (2 * xc_math::sqrt(C648 + 1.) *
               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1254 + 1., 2),
                            2))) -
         C656 * C1238 * C1253 * (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1254 + 1., 2) /
             xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1254 + 1., 2),
                          2)) -
        C1388 * C1238 * C1253 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * (C1254 + 1.) /
            xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1254 + 1., 2), 2);
    const double C1390 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1391 =
        (((((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1256 + 1., 2) * C657 * C637 *
                xc_math::pow(rhoB, C637 - 1) * 0.00010584 * xc_math::sqrt(C635) +
            C642 * xc_math::pow(C1256 + 1., 2) * C657 * xc_math::pow(rhoB, C637) * 0.00010584 *
                xc_math::sqrt(C635) * C657) +
           C658 * C657 * xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635) *
               xc_math::pow(C1256 + 1., 2) * C642 / (2 * xc_math::sqrt(C648 + 1.))) +
          (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1256 + 1., 2) * C657 *
              xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635) * C656) +
         (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * (C1256 + 1.) * C657 *
             xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635) * C1390) +
        (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1256 + 1., 2) *
            xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635) * C1366;
    const double C1392 =
        C637 * xc_math::pow(rhoB, C637 - 1) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) +
        xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635) * C658;
    const double C1393 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1394 =
        ((C642 * (C1259 + 1.) * 0.0504 * xc_math::sqrt(C635) * C657 +
          C658 * (C1259 + 1.) * 0.0504 * xc_math::sqrt(C635) * C642 /
              (2 * xc_math::sqrt(C648 + 1.))) +
         (C644 + xc_math::sqrt(C648 + 1.)) * (C1259 + 1.) * 0.0504 * xc_math::sqrt(C635) * C656) +
        (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 0.0504 * xc_math::sqrt(C635) * C1393;
    const double C1395 =
        ((C1394 / (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642) -
          C658 * C1260 * C642 * (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
              (xc_math::sqrt(C648 + 1.) *
               xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                            2))) -
         C657 * C1260 * 2 * xc_math::sqrt(C648 + 1.) * C642 /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2)) -
        C656 * C1260 * 2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1396 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1397 =
        ((C1395 + C1396 * (C1262 + 1.) * C642 / xc_math::sqrt(C648 + 1.)) +
         C656 * xc_math::pow(C1262 + 1., 2) / (2 * xc_math::sqrt(C648 + 1.))) -
        C658 * xc_math::pow(C1262 + 1., 2) * C642 /
            (xc_math::sqrt(C648 + 1.) * xc_math::pow(2 * xc_math::sqrt(C648 + 1.), 2));
    const double C1398 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1399 =
        ((2 * C642 * xc_math::pow(C1264 + 1., 2) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 *
              xc_math::pow(C1264 + 1., 2) * C657 +
          C658 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1264 + 1., 2) *
              xc_math::pow(C1264 + 1., 2) * C642 / xc_math::sqrt(C648 + 1.)) +
         2 * (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1264 + 1., 2) *
             (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1264 + 1., 2) * C656) +
        2 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * (C1264 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1264 + 1., 2) * C1398;
    const double C1400 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1401 =
        ((-C657 * 0.00010584 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C642) /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2) -
         C658 * 0.00010584 * xc_math::sqrt(C635) * C642 *
             (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
             (xc_math::sqrt(C648 + 1.) *
              xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                           2))) -
        C656 * 0.00010584 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1402 =
        (C658 * 0.00010584 * xc_math::sqrt(C635) * C642 *
             (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
             (2 * xc_math::sqrt(C648 + 1.)) +
         xc_math::sqrt(C648 + 1.) * C642 * 0.00010584 * xc_math::sqrt(C635) * C657) +
        xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * 0.00010584 *
            xc_math::sqrt(C635) * C656;
    const double C1403 =
        ((C648 * 0.0252 * xc_math::sqrt(C635) * C642 / xc_math::sqrt(C648 + 1.) +
          0.0252 * xc_math::sqrt(C635) * C642 *
              (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.)))) *
             C658 +
         C648 * 0.0252 * xc_math::sqrt(C635) *
             (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) * C656) +
        C648 * 0.0252 * xc_math::sqrt(C635) * C642 * C657;
    const double C1404 =
        (C658 * 2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * C642 *
             (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
             xc_math::sqrt(C648 + 1.) +
         4 * xc_math::sqrt(C648 + 1.) * C642 * 2 * xc_math::sqrt(C648 + 1.) *
             (C644 + xc_math::sqrt(C648 + 1.)) * C642 * C657) +
        4 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * 2 *
            xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * C656;
    const double C1405 =
        ((2 * C1402 / C1270 + -0.0042 * C1403 / (xc_math::sqrt(C648 + 1.) * C1270)) +
         C658 * 0.0042 * C1269 / (2 * xc_math::sqrt(C648 + 1.) * (C648 + 1.) * C1270)) +
        C1404 * (0.0042 * C1269 / xc_math::sqrt(C648 + 1.) - 2 * C1268) / xc_math::pow(C1270, 2);
    const double C1406 =
        (((xc_math::pow(C1266 + 1., 2) * C658 * C637 * xc_math::pow(rhoB, C637 - 1) *
               (C1267 - C1271) +
           2 * (C1266 + 1.) * C658 * xc_math::pow(rhoB, C637) * (C1267 - C1271) * C1400) +
          xc_math::pow(C1266 + 1., 2) * xc_math::pow(rhoB, C637) * (C1267 - C1271) * C1367) +
         xc_math::pow(C1266 + 1., 2) * C658 * xc_math::pow(rhoB, C637) * C1401) -
        xc_math::pow(C1266 + 1., 2) * C658 * xc_math::pow(rhoB, C637) * C1405;
    const double C1407 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1408 =
        (C658 *
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 0.00010584 *
                  xc_math::sqrt(C635) -
              0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * C642 *
                  (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
                  xc_math::sqrt(C648 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2) -
         C657 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C642 /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2)) -
        C656 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1409 =
        ((C658 * C637 * xc_math::pow(rhoB, C637 - 1) * (0.0042 * (C1273 + 1.) - C1274) +
          xc_math::pow(rhoB, C637) * (0.0042 * (C1273 + 1.) - C1274) * C1367) +
         C658 * 0.0042 * xc_math::pow(rhoB, C637) * C1407) -
        C658 * xc_math::pow(rhoB, C637) * C1408;
    const double C1410 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1411 =
        (((C1409 * (C1276 + 1.) * 0.0504 * xc_math::sqrt(C635) +
           C1410 * C1275 * 0.0504 * xc_math::sqrt(C635)) /
              (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642) -
          C658 * C1275 * (C1276 + 1.) * 0.0504 * xc_math::sqrt(C635) * C642 *
              (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
              (xc_math::sqrt(C648 + 1.) *
               xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                            2))) -
         C657 * C1275 * (C1276 + 1.) * 0.0504 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
             C642 /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2)) -
        C656 * C1275 * (C1276 + 1.) * 0.0504 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1412 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1413 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1414 =
        (C658 *
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 0.00010584 *
                  xc_math::sqrt(C635) -
              0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * C642 *
                  (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
                  xc_math::sqrt(C648 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2) -
         C657 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C642 /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2)) -
        C656 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1415 =
        (C637 * (C637 - 1) * xc_math::pow(rhoB, C637 - 2) * (0.0042 * (C1279 + 1.) - C1280) +
         0.0042 * C637 * xc_math::pow(rhoB, C637 - 1) * C1413) -
        C637 * xc_math::pow(rhoB, C637 - 1) * C1414;
    const double C1416 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1417 =
        (((C1406 / xc_math::pow(C1278 + 1., 4) - C1411 / xc_math::pow(C1278 + 1., 4)) -
          C1412 * (C1272 - C1277) * 4 * xc_math::pow(C1278 + 1., 3) / xc_math::pow(C1278 + 1., 8)) +
         C1415 / xc_math::pow(C1282 + 1., 2)) -
        C1416 * C1281 * 2 * (C1282 + 1.) / xc_math::pow(C1282 + 1., 4);
    const double C1418 =
        ((((C1391 / C1265 - C1366 * C1258 * C1263 / C1265) - C1392 * C657 * C1263 / C1265) -
          C1397 * C657 * C1258 / C1265) +
         C1399 * (C657 * C1258 * C1263 - C1257) / xc_math::pow(C1265, 2)) -
        C1417;
    const double C1419 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1420 =
        C658 *
            (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 *
                 xc_math::sqrt(C635) -
             C648 * 0.0252 * xc_math::sqrt(C635) *
                 (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
                 xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)), 2) -
        C657 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)), 2);
    const double C1421 =
        (C1420 + C657 * 0.0252 * xc_math::sqrt(C635) / (C644 + xc_math::sqrt(C648 + 1.))) +
        C658 * 0.0252 * xc_math::sqrt(C635) /
            (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)));
    const double C1422 = (((xc_math::pow(C642, 2) * xc_math::pow(C1285 + 1., 2) * C656 * C637 *
                                xc_math::pow(rhoB, C637 - 1) * -0.0042 * C1287 +
                            2 * C642 * xc_math::pow(C1285 + 1., 2) * C656 *
                                xc_math::pow(rhoB, C637) * -0.0042 * C1287 * C656) +
                           xc_math::pow(C642, 2) * 2 * (C1285 + 1.) * C656 *
                               xc_math::pow(rhoB, C637) * -0.0042 * C1287 * C1419) +
                          xc_math::pow(C642, 2) * xc_math::pow(C1285 + 1., 2) *
                              xc_math::pow(rhoB, C637) * -0.0042 * C1287 * C1365) +
                         xc_math::pow(C642, 2) * xc_math::pow(C1285 + 1., 2) * C656 * -0.0042 *
                             xc_math::pow(rhoB, C637) * C1421;
    const double C1423 =
        (C648 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.))) +
         xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635)) *
            C658 +
        C657 * C648 * 0.0252 * xc_math::sqrt(C635) / (C644 + xc_math::sqrt(C648 + 1.));
    const double C1424 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1425 =
        (((C656 * C637 * xc_math::pow(rhoB, C637 - 1) * -0.0042 * C1289 * xc_math::pow(C642, 2) *
               (C1290 + 1.) * 0.0504 * xc_math::sqrt(C635) +
           xc_math::pow(rhoB, C637) * -0.0042 * C1289 * xc_math::pow(C642, 2) * (C1290 + 1.) *
               0.0504 * xc_math::sqrt(C635) * C1365) +
          C656 * -0.0042 * xc_math::pow(rhoB, C637) * xc_math::pow(C642, 2) * (C1290 + 1.) *
              0.0504 * xc_math::sqrt(C635) * C1423) +
         C656 * xc_math::pow(rhoB, C637) * -0.0042 * C1289 * 2 * C642 * (C1290 + 1.) * 0.0504 *
             xc_math::sqrt(C635) * C656) +
        C656 * xc_math::pow(rhoB, C637) * -0.0042 * C1289 * xc_math::pow(C642, 2) * 0.0504 *
            xc_math::sqrt(C635) * C1424;
    const double C1426 =
        ((C1425 / (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642) -
          C658 * C1291 * C642 * (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
              (xc_math::sqrt(C648 + 1.) *
               xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                            2))) -
         C657 * C1291 * 2 * xc_math::sqrt(C648 + 1.) * C642 /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2)) -
        C656 * C1291 * 2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1427 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1428 =
        ((C1422 / xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1293 + 1., 2), 2) -
          C1426 / xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1293 + 1., 2), 2)) -
         C656 * (C1288 - C1292) * 4 * C642 * xc_math::pow(C1293 + 1., 2) * xc_math::pow(C642, 2) *
             xc_math::pow(C1293 + 1., 2) /
             xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1293 + 1., 2), 4)) -
        C1427 * (C1288 - C1292) * 2 * xc_math::pow(C642, 2) * 2 * (C1293 + 1.) *
            xc_math::pow(C642, 2) * xc_math::pow(C1293 + 1., 2) /
            xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1293 + 1., 2), 4);
    const double C1429 =
        C637 * xc_math::pow(rhoB, C637 - 1) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) +
        xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635) * C658;
    const double C1430 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1431 =
        ((C642 * (C1296 + 1.) * 0.0504 * xc_math::sqrt(C635) * C657 +
          C658 * (C1296 + 1.) * 0.0504 * xc_math::sqrt(C635) * C642 /
              (2 * xc_math::sqrt(C648 + 1.))) +
         (C644 + xc_math::sqrt(C648 + 1.)) * (C1296 + 1.) * 0.0504 * xc_math::sqrt(C635) * C656) +
        (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 0.0504 * xc_math::sqrt(C635) * C1430;
    const double C1432 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1433 =
        (((C1431 / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) -
           C657 * C1297 * C642 / xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2)) -
          C658 * C1297 * C642 /
              (2 * xc_math::sqrt(C648 + 1.) *
               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2))) +
         (xc_math::pow(C1298 + 1., 2) -
          C1297 * (C644 + xc_math::sqrt(C648 + 1.)) /
              xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2)) *
             C656) +
        C642 * 2 * (C1298 + 1.) * C1432;
    const double C1434 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1435 =
        ((2 * C642 * xc_math::pow(C1300 + 1., 2) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 *
              xc_math::pow(C1300 + 1., 2) * C657 +
          C658 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1300 + 1., 2) *
              xc_math::pow(C1300 + 1., 2) * C642 / xc_math::sqrt(C648 + 1.)) +
         2 * (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1300 + 1., 2) *
             (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1300 + 1., 2) * C656) +
        2 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * (C1300 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1300 + 1., 2) * C1434;
    const double C1436 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1437 =
        ((-C658 * 0.00010584 * xc_math::sqrt(C635) * C642 / (2 * xc_math::sqrt(C648 + 1.))) /
             xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2) -
         C657 * 0.00010584 * xc_math::sqrt(C635) * C642 /
             xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2)) -
        C656 * 0.00010584 * xc_math::sqrt(C635) * (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2);
    const double C1438 = (C648 * 0.0252 * xc_math::sqrt(C635) * C642 / xc_math::sqrt(C648 + 1.) +
                          0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C642) *
                             C658 +
                         C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C656;
    const double C1439 =
        (C658 * 2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * C642 *
             (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
             xc_math::sqrt(C648 + 1.) +
         4 * xc_math::sqrt(C648 + 1.) * C642 * 2 * xc_math::sqrt(C648 + 1.) *
             (C644 + xc_math::sqrt(C648 + 1.)) * C642 * C657) +
        4 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * 2 *
            xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * C656;
    const double C1440 =
        ((C637 * xc_math::pow(rhoB, C637 - 1) * (C1303 - (-0.0042 * C1304) / C1305) +
          xc_math::pow(rhoB, C637) * C1437) +
         C1438 * 0.0042 * xc_math::pow(rhoB, C637) / C1305) -
        C1439 * xc_math::pow(rhoB, C637) * 0.0042 * C1304 / xc_math::pow(C1305, 2);
    const double C1441 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1442 =
        (C658 *
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 0.00010584 *
                  xc_math::sqrt(C635) -
              0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * C642 *
                  (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
                  xc_math::sqrt(C648 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2) -
         C657 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C642 /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2)) -
        C656 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1443 =
        ((C658 * C637 * xc_math::pow(rhoB, C637 - 1) * (0.0042 * (C1307 + 1.) - C1308) +
          xc_math::pow(rhoB, C637) * (0.0042 * (C1307 + 1.) - C1308) * C1367) +
         C658 * 0.0042 * xc_math::pow(rhoB, C637) * C1441) -
        C658 * xc_math::pow(rhoB, C637) * C1442;
    const double C1444 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1445 = (((C1443 * (C1310 + 1.) * 0.0504 * xc_math::sqrt(C635) +
                            C1444 * C1309 * 0.0504 * xc_math::sqrt(C635)) /
                               ((C644 + xc_math::sqrt(C648 + 1.)) * C642) -
                           C657 * C1309 * (C1310 + 1.) * 0.0504 * xc_math::sqrt(C635) * C642 /
                               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2)) -
                          C658 * C1309 * (C1310 + 1.) * 0.0504 * xc_math::sqrt(C635) * C642 /
                              (2 * xc_math::sqrt(C648 + 1.) *
                               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2))) -
                         C656 * C1309 * (C1310 + 1.) * 0.0504 * xc_math::sqrt(C635) *
                             (C644 + xc_math::sqrt(C648 + 1.)) /
                             xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2);
    const double C1446 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1447 =
        (((C1436 * 2 * (C1302 + 1.) * C658 * C1306 + C1367 * xc_math::pow(C1302 + 1., 2) * C1306) +
          C1440 * xc_math::pow(C1302 + 1., 2) * C658) /
             xc_math::pow(C1312 + 1., 4) -
         C1445 / xc_math::pow(C1312 + 1., 4)) -
        C1446 * (xc_math::pow(C1302 + 1., 2) * C658 * C1306 - C1311) * 4 *
            xc_math::pow(C1312 + 1., 3) / xc_math::pow(C1312 + 1., 8);
    const double C1448 =
        C637 * (C637 - 1) * xc_math::pow(rhoB, C637 - 2) * 0.0042 * C648 * 0.0252 *
            xc_math::sqrt(C635) +
        C637 * xc_math::pow(rhoB, C637 - 1) * 0.00010584 * xc_math::sqrt(C635) * C658;
    const double C1449 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1450 =
        (((C1448 / ((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1315 + 1., 2)) -
           C657 * C1314 * C642 * xc_math::pow(C1315 + 1., 2) /
               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1315 + 1., 2),
                            2)) -
          C658 * C1314 * xc_math::pow(C1315 + 1., 2) * C642 /
              (2 * xc_math::sqrt(C648 + 1.) *
               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1315 + 1., 2),
                            2))) -
         C656 * C1314 * (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1315 + 1., 2) /
             xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1315 + 1., 2),
                          2)) -
        C1449 * C1314 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * (C1315 + 1.) /
            xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1315 + 1., 2), 2);
    const double C1451 = (((((-C1429 * C657 * C1299) / C1301 - C1366 * C1295 * C1299 / C1301) -
                            C1433 * C657 * C1295 / C1301) +
                           C1435 * C657 * C1295 * C1299 / xc_math::pow(C1301, 2)) -
                          C1447) +
                         C1450;
    const double C1452 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1453 =
        C637 * xc_math::pow(rhoB, C637 - 1) * -0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) +
        xc_math::pow(rhoB, C637) * -0.00010584 * xc_math::sqrt(C635) * C658;
    const double C1454 =
        ((((C656 * 2 * C642 * xc_math::pow(C1318 + 1., 2) * C656 * C1319 +
            C1452 * xc_math::pow(C642, 2) * 2 * (C1318 + 1.) * C656 * C1319) +
           C1365 * xc_math::pow(C642, 2) * xc_math::pow(C1318 + 1., 2) * C1319) +
          C1453 * xc_math::pow(C642, 2) * xc_math::pow(C1318 + 1., 2) * C656) /
             (C644 + xc_math::sqrt(C648 + 1.)) -
         C657 * xc_math::pow(C642, 2) * xc_math::pow(C1318 + 1., 2) * C656 * C1319 /
             xc_math::pow(C644 + xc_math::sqrt(C648 + 1.), 2)) -
        C658 * xc_math::pow(C642, 2) * xc_math::pow(C1318 + 1., 2) * C656 * C1319 /
            (2 * xc_math::sqrt(C648 + 1.) * xc_math::pow(C644 + xc_math::sqrt(C648 + 1.), 2));
    const double C1455 =
        (C648 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.))) +
         xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635)) *
            C658 +
        C657 * C648 * 0.0252 * xc_math::sqrt(C635) / (C644 + xc_math::sqrt(C648 + 1.));
    const double C1456 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1457 =
        (((C656 * C637 * xc_math::pow(rhoB, C637 - 1) * -0.0042 * C1321 * xc_math::pow(C642, 2) *
               (C1322 + 1.) * 0.0504 * xc_math::sqrt(C635) +
           xc_math::pow(rhoB, C637) * -0.0042 * C1321 * xc_math::pow(C642, 2) * (C1322 + 1.) *
               0.0504 * xc_math::sqrt(C635) * C1365) +
          C656 * -0.0042 * xc_math::pow(rhoB, C637) * xc_math::pow(C642, 2) * (C1322 + 1.) *
              0.0504 * xc_math::sqrt(C635) * C1455) +
         C656 * xc_math::pow(rhoB, C637) * -0.0042 * C1321 * 2 * C642 * (C1322 + 1.) * 0.0504 *
             xc_math::sqrt(C635) * C656) +
        C656 * xc_math::pow(rhoB, C637) * -0.0042 * C1321 * xc_math::pow(C642, 2) * 0.0504 *
            xc_math::sqrt(C635) * C1456;
    const double C1458 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1459 =
        ((((C1454 / xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1324 + 1., 2), 2) -
            C1457 / ((C644 + xc_math::sqrt(C648 + 1.)) * C642 *
                     xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1324 + 1., 2), 2))) +
           C657 * C1323 * C642 /
               (xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2) *
                xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1324 + 1., 2), 2))) +
          C658 * C1323 * C642 /
              (2 * xc_math::sqrt(C648 + 1.) *
               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2) *
               xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1324 + 1., 2), 2))) +
         C656 *
             (xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1324 + 1., 2), 2) * C1323 *
                  (C644 + xc_math::sqrt(C648 + 1.)) /
                  xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2) -
              (C1320 - C1323 / ((C644 + xc_math::sqrt(C648 + 1.)) * C642)) * 4 * C642 *
                  xc_math::pow(C1324 + 1., 2) * xc_math::pow(C642, 2) *
                  xc_math::pow(C1324 + 1., 2)) /
             xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1324 + 1., 2), 4)) -
        C1458 * (C1320 - C1323 / ((C644 + xc_math::sqrt(C648 + 1.)) * C642)) * 2 *
            xc_math::pow(C642, 2) * 2 * (C1324 + 1.) * xc_math::pow(C642, 2) *
            xc_math::pow(C1324 + 1., 2) /
            xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1324 + 1., 2), 4);
    const double C1460 =
        C637 * xc_math::pow(rhoB, C637 - 1) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) +
        xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635) * C658;
    const double C1461 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1462 = C657 * -0.0504 * xc_math::sqrt(C635) / (C644 + xc_math::sqrt(C648 + 1.)) +
                         C658 * -0.0504 * xc_math::sqrt(C635) /
                             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)));
    const double C1463 =
        (((C657 * C642 * (C1327 + 1.) * C1328 / xc_math::pow(C642, 2) +
           C658 * (C1327 + 1.) * C1328 * C642 /
               (2 * xc_math::sqrt(C648 + 1.) * xc_math::pow(C642, 2))) +
          C656 *
              (xc_math::pow(C642, 2) * (C644 + xc_math::sqrt(C648 + 1.)) * (C1327 + 1.) * C1328 -
               (C644 + xc_math::sqrt(C648 + 1.)) * C642 * (C1327 + 1.) * C1328 * 2 * C642) /
              xc_math::pow(C642, 4)) +
         C1461 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * C1328 / xc_math::pow(C642, 2)) +
        C1462 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * (C1327 + 1.) / xc_math::pow(C642, 2);
    const double C1464 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1465 =
        ((((C1326 * (C1329 + (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1330 + 1., 2)) *
                C1366 +
            C657 * (C1329 + (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1330 + 1., 2)) *
                C1460) +
           C657 * C1326 * C1463) +
          C657 * C1326 * xc_math::pow(C1330 + 1., 2) * C657) +
         C658 * C657 * C1326 * xc_math::pow(C1330 + 1., 2) / (2 * xc_math::sqrt(C648 + 1.))) +
        C657 * C1326 * (C644 + xc_math::sqrt(C648 + 1.)) * 2 * (C1330 + 1.) * C1464;
    const double C1466 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1467 =
        ((2 * C642 * xc_math::pow(C1332 + 1., 2) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 *
              xc_math::pow(C1332 + 1., 2) * C657 +
          C658 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1332 + 1., 2) *
              xc_math::pow(C1332 + 1., 2) * C642 / xc_math::sqrt(C648 + 1.)) +
         2 * (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1332 + 1., 2) *
             (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1332 + 1., 2) * C656) +
        2 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * (C1332 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1332 + 1., 2) * C1466;
    const double C1468 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1469 =
        C657 * -0.00010584 * xc_math::sqrt(C635) / (C644 + xc_math::sqrt(C648 + 1.)) +
        C658 * -0.00010584 * xc_math::sqrt(C635) /
            (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)));
    const double C1470 = (C648 * 0.0252 * xc_math::sqrt(C635) *
                              (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
                              xc_math::sqrt(C648 + 1.) +
                          0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
                              (C644 + xc_math::sqrt(C648 + 1.))) *
                             C658 +
                         C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C657;
    const double C1471 =
        (C658 * 2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * C642 *
             (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
             xc_math::sqrt(C648 + 1.) +
         4 * xc_math::sqrt(C648 + 1.) * C642 * 2 * xc_math::sqrt(C648 + 1.) *
             (C644 + xc_math::sqrt(C648 + 1.)) * C642 * C657) +
        4 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * 2 *
            xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * C656;
    const double C1472 =
        ((C1469 / xc_math::pow(C642, 2) - C656 * C1335 * 2 * C642 / xc_math::pow(C642, 4)) +
         0.0042 * C1470 / C1337) -
        C1471 * 0.0042 * C1336 / xc_math::pow(C1337, 2);
    const double C1473 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1474 =
        (C658 *
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 0.00010584 *
                  xc_math::sqrt(C635) -
              0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * C642 *
                  (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
                  xc_math::sqrt(C648 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2) -
         C657 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C642 /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2)) -
        C656 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1475 =
        ((C658 * C637 * xc_math::pow(rhoB, C637 - 1) * (0.0042 * (C1339 + 1.) - C1340) +
          xc_math::pow(rhoB, C637) * (0.0042 * (C1339 + 1.) - C1340) * C1367) +
         C658 * 0.0042 * xc_math::pow(rhoB, C637) * C1473) -
        C658 * xc_math::pow(rhoB, C637) * C1474;
    const double C1476 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1477 = C657 * -0.0504 * xc_math::sqrt(C635) / (C644 + xc_math::sqrt(C648 + 1.)) +
                         C658 * -0.0504 * xc_math::sqrt(C635) /
                             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)));
    const double C1478 =
        ((((((xc_math::pow(C1334 + 1., 2) * C658 * C637 * xc_math::pow(rhoB, C637 - 1) * C1338 +
              2 * (C1334 + 1.) * C658 * xc_math::pow(rhoB, C637) * C1338 * C1468) +
             xc_math::pow(C1334 + 1., 2) * xc_math::pow(rhoB, C637) * C1338 * C1367) +
            xc_math::pow(C1334 + 1., 2) * C658 * xc_math::pow(rhoB, C637) * C1472) -
           C1475 * (C1342 + 1.) * C1343 / xc_math::pow(C642, 2)) -
          C1476 * C1341 * C1343 / xc_math::pow(C642, 2)) -
         C1477 * C1341 * (C1342 + 1.) / xc_math::pow(C642, 2)) +
        C656 * C1341 * (C1342 + 1.) * C1343 * 2 * C642 / xc_math::pow(C642, 4);
    const double C1479 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1480 =
        (C648 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.))) +
         xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635)) *
            C658 +
        C657 * C648 * 0.0252 * xc_math::sqrt(C635) / (C644 + xc_math::sqrt(C648 + 1.));
    const double C1481 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1482 =
        ((C637 * (C637 - 1) * xc_math::pow(rhoB, C637 - 2) * -0.0042 * C1346 +
          C1480 * -0.0042 * C637 * xc_math::pow(rhoB, C637 - 1)) /
             (xc_math::pow(C642, 2) * xc_math::pow(C1347 + 1., 2)) -
         C656 * C637 * xc_math::pow(rhoB, C637 - 1) * -0.0042 * C1346 * 2 * C642 *
             xc_math::pow(C1347 + 1., 2) /
             xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1347 + 1., 2), 2)) -
        C1481 * C637 * xc_math::pow(rhoB, C637 - 1) * -0.0042 * C1346 * xc_math::pow(C642, 2) * 2 *
            (C1347 + 1.) / xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1347 + 1., 2), 2);
    const double C1483 =
        (((C1467 * C1331 / xc_math::pow(C1333, 2) - C1465 / C1333) -
          C1478 / xc_math::pow(C1345 + 1., 4)) +
         C1479 * C1344 * 4 * xc_math::pow(C1345 + 1., 3) / xc_math::pow(C1345 + 1., 8)) +
        C1482;
    const double C1484 =
        (C648 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.))) +
         xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635)) *
            C658 +
        C657 * C648 * 0.0252 * xc_math::sqrt(C635) / (C644 + xc_math::sqrt(C648 + 1.));
    const double C1485 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1486 = C657 * -0.0504 * xc_math::sqrt(C635) / (C644 + xc_math::sqrt(C648 + 1.)) +
                         C658 * -0.0504 * xc_math::sqrt(C635) /
                             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)));
    const double C1487 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1488 = ((((xc_math::pow(C642, 2) * 2 * C642 * (C1351 + 1.) * C1352 -
                             xc_math::pow(C642, 2) * (C1351 + 1.) * C1352 * 2 * C642) /
                                xc_math::pow(C642, 4) +
                            2 * xc_math::pow(C1353 + 1., 2)) *
                               C656 +
                           C1485 * xc_math::pow(C642, 2) * C1352 / xc_math::pow(C642, 2)) +
                          C1486 * xc_math::pow(C642, 2) * (C1351 + 1.) / xc_math::pow(C642, 2)) +
                         2 * C642 * 2 * (C1353 + 1.) * C1487;
    const double C1489 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1490 =
        ((((C656 * C637 * xc_math::pow(rhoB, C637 - 1) * -0.0042 * C1350 * C1354 +
            C1365 * xc_math::pow(rhoB, C637) * -0.0042 * C1350 * C1354) +
           C1484 * C656 * -0.0042 * xc_math::pow(rhoB, C637) * C1354) +
          C1488 * C656 * xc_math::pow(rhoB, C637) * -0.0042 * C1350) /
             xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1355 + 1., 2), 2) -
         C656 * C656 * xc_math::pow(rhoB, C637) * -0.0042 * C1350 * C1354 * 4 * C642 *
             xc_math::pow(C1355 + 1., 2) * xc_math::pow(C642, 2) * xc_math::pow(C1355 + 1., 2) /
             xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1355 + 1., 2), 4)) -
        C1489 * C656 * xc_math::pow(rhoB, C637) * -0.0042 * C1350 * C1354 * 2 *
            xc_math::pow(C642, 2) * 2 * (C1355 + 1.) * xc_math::pow(C642, 2) *
            xc_math::pow(C1355 + 1., 2) /
            xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1355 + 1., 2), 4);
    const double C1491 =
        (((((((((C1386 + C1389) + C658 * C1418) + C658 * C1428) + (C1284 + C1294) * C1367) +
             C657 * C1451) +
            C657 * C1459) +
           (C1317 + C1325) * C1366) +
          C656 * C1483) -
         C656 * C1490) +
        (C1349 - C1356) * C1365;
    const double C1492 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1493 =
        (C658 *
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 0.00010584 *
                  xc_math::sqrt(C635) -
              0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * C642 *
                  (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
                  xc_math::sqrt(C648 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2) -
         C657 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C642 /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2)) -
        C656 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1494 =
        ((C1239 * C637 * xc_math::pow(rhoB, C637 - 1) * (0.0042 * (C1358 + 1.) - C1359) +
          xc_math::pow(rhoB, C637) * (0.0042 * (C1358 + 1.) - C1359) * C1373) +
         C1239 * 0.0042 * xc_math::pow(rhoB, C637) * C1492) -
        C1239 * xc_math::pow(rhoB, C637) * C1493;
    const double C1495 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1496 =
        (C648 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.))) +
         xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635)) *
            C658 +
        C657 * C648 * 0.0252 * xc_math::sqrt(C635) / (C644 + xc_math::sqrt(C648 + 1.));
    const double C1497 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1498 =
        (((C1237 * C637 * xc_math::pow(rhoB, C637 - 1) * -0.0042 * C1362 +
           C1371 * xc_math::pow(rhoB, C637) * -0.0042 * C1362) +
          C1496 * C1237 * -0.0042 * xc_math::pow(rhoB, C637)) /
             (xc_math::pow(C642, 2) * xc_math::pow(C1363 + 1., 2)) -
         C656 * C1237 * xc_math::pow(rhoB, C637) * -0.0042 * C1362 * 2 * C642 *
             xc_math::pow(C1363 + 1., 2) /
             xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1363 + 1., 2), 2)) -
        C1497 * C1237 * xc_math::pow(rhoB, C637) * -0.0042 * C1362 * xc_math::pow(C642, 2) * 2 *
            (C1363 + 1.) / xc_math::pow(xc_math::pow(C642, 2) * xc_math::pow(C1363 + 1., 2), 2);
    tensor.upper[3] = ((C1491 - C1494 / xc_math::pow(C1361 + 1., 2)) +
                       C1495 * C1360 * 2 * (C1361 + 1.) / xc_math::pow(C1361 + 1., 4)) +
                      C1498;

    tensor.upper[6] = 0;

    tensor.upper[12] = 0;

    const double C662 = 1;
    const double C663 = C662 / (2 * xc_math::sqrt(C635) * C642);
    const double C664 = 2 * C644 * C663;
    const double C1618 =
        (-C656 * C662 * 2 * xc_math::sqrt(C635)) / xc_math::pow(2 * xc_math::sqrt(C635) * C642, 2);
    const double C1619 = 2 * C663 * C657 + 2 * C644 * C1618;
    const double C1620 = C637 * (C637 - 1) * xc_math::pow(C633, C637 - 2) * xc_math::pow(C655, 2);
    const double C1621 = C656 * C656 * xc_math::sqrt(C635) * 2 * C642 / xc_math::pow(C642, 4) -
                         C1620 * xc_math::sqrt(C635) / xc_math::pow(C642, 2);
    const double C1622 = 2 * xc_math::pow(C657, 2) + 2 * C644 * C1621;
    const double C1505 =
        (-C656 * C662 * 2 * xc_math::sqrt(C635)) / xc_math::pow(2 * xc_math::sqrt(C635) * C642, 2);
    const double C1506 = 2 * C663 * C657 + 2 * C644 * C1505;
    const double C1507 =
        C637 * xc_math::pow(rhoB, C637 - 1) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635);
    const double C1508 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1510 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1511 = 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) /
                         (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1512 = C637 * xc_math::pow(rhoB, C637 - 1) * (0.0042 * (C1510 + 1.) - C1511);
    const double C1513 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1514 = C637 * xc_math::pow(rhoB, C637 - 1) * 0.0042 * C648 * 0.0252 *
                         xc_math::log(C644 + xc_math::sqrt(C648 + 1.));
    const double C1515 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1517 = xc_math::pow(rhoB, C637) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635);
    const double C1518 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1521 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1522 = (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1521 + 1., 2) *
                         C663 * xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635);
    const double C1523 = xc_math::pow(rhoB, C637) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635);
    const double C1524 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1525 =
        (C644 + xc_math::sqrt(C648 + 1.)) * C642 * (C1524 + 1.) * 0.0504 * xc_math::sqrt(C635);
    const double C1526 =
        C1525 / (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1527 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1528 =
        C1526 + xc_math::pow(C1527 + 1., 2) * C642 / (2 * xc_math::sqrt(C648 + 1.));
    const double C1529 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1530 =
        xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1529 + 1., 2), 2);
    const double C1531 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1532 = 0.00010584 * xc_math::sqrt(C635) /
                         (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1533 = xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 *
                         0.00010584 * xc_math::sqrt(C635);
    const double C1534 = C648 * 0.0252 * xc_math::sqrt(C635) * C642 *
                         (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.)));
    const double C1535 =
        xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642, 2);
    const double C1536 = (2 * C1533 - 0.0042 * C1534 / xc_math::sqrt(C648 + 1.)) / C1535;
    const double C1537 =
        xc_math::pow(C1531 + 1., 2) * C664 * xc_math::pow(rhoB, C637) * (C1532 - C1536);
    const double C1538 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1539 = 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) /
                         (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1540 = C664 * xc_math::pow(rhoB, C637) * (0.0042 * (C1538 + 1.) - C1539);
    const double C1541 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1542 = C1540 * (C1541 + 1.) * 0.0504 * xc_math::sqrt(C635) /
                         (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1543 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1544 =
        (C1522 - C663 * C1523 * C1528) / C1530 - (C1537 - C1542) / xc_math::pow(C1543 + 1., 4);
    const double C1545 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1546 =
        0.0252 * C648 / (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)));
    const double C1547 = xc_math::pow(rhoB, C637) * 0.0042 *
                         (C1546 + 0.0252 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)));
    const double C1548 = xc_math::sqrt(C635) * C642 * xc_math::pow(C1545 + 1., 2) * C662 * C1547;
    const double C1549 = xc_math::pow(rhoB, C637) * 0.0042 * C648 * 0.0252 *
                         xc_math::log(C644 + xc_math::sqrt(C648 + 1.));
    const double C1550 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1551 = xc_math::sqrt(C635) * C642 * (C1550 + 1.) * 0.0504 * xc_math::sqrt(C635);
    const double C1552 = C662 * C1549 * C1551 /
                         (xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1553 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1554 =
        xc_math::pow(2 * xc_math::sqrt(C635) * C642 * xc_math::pow(C1553 + 1., 2), 2);
    const double C1555 = xc_math::pow(rhoB, C637) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635);
    const double C1556 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1557 =
        (C644 + xc_math::sqrt(C648 + 1.)) * C642 * (C1556 + 1.) * 0.0504 * xc_math::sqrt(C635);
    const double C1558 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1559 =
        C1557 / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) + C642 * xc_math::pow(C1558 + 1., 2);
    const double C1560 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1561 =
        xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1560 + 1., 2), 2);
    const double C1562 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1563 =
        0.00010584 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1564 = C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C642;
    const double C1565 =
        xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642, 2);
    const double C1566 = xc_math::pow(rhoB, C637) * (C1563 - (-0.0042 * C1564) / C1565);
    const double C1567 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1568 = 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) /
                         (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1569 = C664 * xc_math::pow(rhoB, C637) * (0.0042 * (C1567 + 1.) - C1568);
    const double C1570 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1571 = C1569 * (C1570 + 1.) * 0.0504 * xc_math::sqrt(C635) /
                         ((C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1572 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1573 =
        (xc_math::pow(C1562 + 1., 2) * C664 * C1566 - C1571) / xc_math::pow(C1572 + 1., 4);
    const double C1574 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1575 = xc_math::sqrt(C635) * C642 * xc_math::pow(C1574 + 1., 2) * C662 *
                         xc_math::pow(rhoB, C637) * 0.00010584 * C648;
    const double C1576 = xc_math::pow(rhoB, C637) * 0.0042 * C648 * 0.0252 *
                         xc_math::log(C644 + xc_math::sqrt(C648 + 1.));
    const double C1577 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1578 = xc_math::sqrt(C635) * C642 * (C1577 + 1.) * 0.0504 * xc_math::sqrt(C635);
    const double C1579 = C662 * C1576 * 2 * C1578 / ((C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1580 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1581 =
        xc_math::pow(2 * xc_math::sqrt(C635) * C642 * xc_math::pow(C1580 + 1., 2), 2);
    const double C1582 = (2 * C1575 / (C644 + xc_math::sqrt(C648 + 1.)) - C1579) / C1581;
    const double C1583 = ((-C663 * C1555 * C1559) / C1561 - C1573) + C1582;
    const double C1585 = xc_math::pow(rhoB, C637) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635);
    const double C1586 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1587 =
        -2 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635);
    const double C1588 =
        (C644 + xc_math::sqrt(C648 + 1.)) * C642 * (C1586 + 1.) * C1587 / xc_math::pow(C642, 2);
    const double C1589 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1590 =
        C663 * C1585 * (C1588 + (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1589 + 1., 2));
    const double C1591 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1592 =
        xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1591 + 1., 2), 2);
    const double C1593 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1594 =
        -0.0042 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635);
    const double C1595 = C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
                         (C644 + xc_math::sqrt(C648 + 1.));
    const double C1596 =
        xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642, 2);
    const double C1597 = C1594 / xc_math::pow(C642, 2) - (-0.0042 * C1595) / C1596;
    const double C1598 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1599 = 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) /
                         (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1600 = C664 * xc_math::pow(rhoB, C637) * (0.0042 * (C1598 + 1.) - C1599);
    const double C1601 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1602 =
        -2 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635);
    const double C1603 = xc_math::pow(C1593 + 1., 2) * C664 * xc_math::pow(rhoB, C637) * C1597 -
                         C1600 * (C1601 + 1.) * C1602 / xc_math::pow(C642, 2);
    const double C1604 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1605 = xc_math::pow(rhoB, C637) * 0.0042 * C648 * 0.0252 *
                         xc_math::log(C644 + xc_math::sqrt(C648 + 1.));
    const double C1606 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1607 =
        -2 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635);
    const double C1608 = xc_math::sqrt(C635) * C642 * (C1606 + 1.) * C1607 / xc_math::pow(C642, 2);
    const double C1609 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1610 =
        C662 * C1605 * 2 * (C1608 + xc_math::sqrt(C635) * xc_math::pow(C1609 + 1., 2));
    const double C1611 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1612 =
        xc_math::pow(2 * xc_math::sqrt(C635) * C642 * xc_math::pow(C1611 + 1., 2), 2);
    const double C1613 = ((-C1590) / C1592 - C1603 / xc_math::pow(C1604 + 1., 4)) - C1610 / C1612;
    const double C1614 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1615 = 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) /
                         (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642);
    const double C1616 = C1506 * xc_math::pow(rhoB, C637) * (0.0042 * (C1614 + 1.) - C1615);
    const double C1617 =
        xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) / C642;
    const double C1623 =
        C656 * C656 * C662 * 2 * xc_math::sqrt(C635) * 4 * xc_math::sqrt(C635) * 2 *
            xc_math::sqrt(C635) * C642 / xc_math::pow(2 * xc_math::sqrt(C635) * C642, 4) -
        C1620 * C662 * 2 * xc_math::sqrt(C635) / xc_math::pow(2 * xc_math::sqrt(C635) * C642, 2);
    const double C1624 =
        ((2 * C657 * C1618 + 2 * C663 * C1621) + 2 * C1505 * C657) + 2 * C644 * C1623;
    const double C1625 =
        C637 * (C637 - 1) * xc_math::pow(rhoB, C637 - 2) * 0.0042 * C648 * 0.0252 *
            xc_math::sqrt(C635) +
        C637 * xc_math::pow(rhoB, C637 - 1) * 0.00010584 * xc_math::sqrt(C635) * C658;
    const double C1626 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1627 =
        ((((C1618 * C1507 + C1625 * C663) /
               ((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1508 + 1., 2)) -
           C657 * C663 * C1507 * C642 * xc_math::pow(C1508 + 1., 2) /
               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1508 + 1., 2),
                            2)) -
          C658 * C663 * C1507 * xc_math::pow(C1508 + 1., 2) * C642 /
              (2 * xc_math::sqrt(C648 + 1.) *
               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1508 + 1., 2),
                            2))) -
         C656 * C663 * C1507 * (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1508 + 1., 2) /
             xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1508 + 1., 2),
                          2)) -
        C1626 * C663 * C1507 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * (C1508 + 1.) /
            xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1508 + 1., 2), 2);
    const double C1628 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1629 =
        (C658 *
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 0.00010584 *
                  xc_math::sqrt(C635) -
              0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * C642 *
                  (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
                  xc_math::sqrt(C648 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2) -
         C657 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C642 /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2)) -
        C656 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1630 =
        (C637 * (C637 - 1) * xc_math::pow(rhoB, C637 - 2) * (0.0042 * (C1510 + 1.) - C1511) +
         0.0042 * C637 * xc_math::pow(rhoB, C637 - 1) * C1628) -
        C637 * xc_math::pow(rhoB, C637 - 1) * C1629;
    const double C1631 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1632 =
        (C637 * (C637 - 1) * xc_math::pow(rhoB, C637 - 2) * 0.0042 * C648 * 0.0252 *
             xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) +
         C637 * xc_math::pow(rhoB, C637 - 1) * 0.0042 *
             (0.0252 * C648 / (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.))) +
              0.0252 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.))) *
             C658) +
        C657 * C637 * xc_math::pow(rhoB, C637 - 1) * 0.00010584 * C648 /
            (C644 + xc_math::sqrt(C648 + 1.));
    const double C1633 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1634 =
        (C1632 * C662 / (2 * xc_math::sqrt(C635) * C642 * xc_math::pow(C1515 + 1., 2)) -
         C656 * C662 * C1514 * 2 * xc_math::sqrt(C635) * xc_math::pow(C1515 + 1., 2) /
             xc_math::pow(2 * xc_math::sqrt(C635) * C642 * xc_math::pow(C1515 + 1., 2), 2)) -
        C1633 * C662 * C1514 * 2 * xc_math::sqrt(C635) * C642 * 2 * (C1515 + 1.) /
            xc_math::pow(2 * xc_math::sqrt(C635) * C642 * xc_math::pow(C1515 + 1., 2), 2);
    const double C1635 =
        C637 * xc_math::pow(rhoB, C637 - 1) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) +
        xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635) * C658;
    const double C1636 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1637 =
        ((((C1623 * C1517 + C1635 * C1505) /
               ((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1518 + 1., 2)) -
           C657 * C1505 * C1517 * C642 * xc_math::pow(C1518 + 1., 2) /
               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1518 + 1., 2),
                            2)) -
          C658 * C1505 * C1517 * xc_math::pow(C1518 + 1., 2) * C642 /
              (2 * xc_math::sqrt(C648 + 1.) *
               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1518 + 1., 2),
                            2))) -
         C656 * C1505 * C1517 * (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1518 + 1., 2) /
             xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1518 + 1., 2),
                          2)) -
        C1636 * C1505 * C1517 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * (C1518 + 1.) /
            xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1518 + 1., 2), 2);
    const double C1638 = ((((C1627 - C1619 * C1512 / xc_math::pow(C1513 + 1., 2)) -
                            C1630 * C664 / xc_math::pow(C1513 + 1., 2)) +
                           C1631 * C664 * C1512 * 2 * (C1513 + 1.) / xc_math::pow(C1513 + 1., 4)) +
                          C1634) +
                         C1637;
    const double C1639 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1640 =
        (((((C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1521 + 1., 2) * C663 * C637 *
                xc_math::pow(rhoB, C637 - 1) * 0.00010584 * xc_math::sqrt(C635) +
            C642 * xc_math::pow(C1521 + 1., 2) * C663 * xc_math::pow(rhoB, C637) * 0.00010584 *
                xc_math::sqrt(C635) * C657) +
           C658 * C663 * xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635) *
               xc_math::pow(C1521 + 1., 2) * C642 / (2 * xc_math::sqrt(C648 + 1.))) +
          (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1521 + 1., 2) * C663 *
              xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635) * C656) +
         (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * (C1521 + 1.) * C663 *
             xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635) * C1639) +
        (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1521 + 1., 2) *
            xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635) * C1618;
    const double C1641 =
        C637 * xc_math::pow(rhoB, C637 - 1) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) +
        xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635) * C658;
    const double C1642 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1643 =
        ((C642 * (C1524 + 1.) * 0.0504 * xc_math::sqrt(C635) * C657 +
          C658 * (C1524 + 1.) * 0.0504 * xc_math::sqrt(C635) * C642 /
              (2 * xc_math::sqrt(C648 + 1.))) +
         (C644 + xc_math::sqrt(C648 + 1.)) * (C1524 + 1.) * 0.0504 * xc_math::sqrt(C635) * C656) +
        (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 0.0504 * xc_math::sqrt(C635) * C1642;
    const double C1644 =
        ((C1643 / (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642) -
          C658 * C1525 * C642 * (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
              (xc_math::sqrt(C648 + 1.) *
               xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                            2))) -
         C657 * C1525 * 2 * xc_math::sqrt(C648 + 1.) * C642 /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2)) -
        C656 * C1525 * 2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1645 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1646 =
        ((C1644 + C1645 * (C1527 + 1.) * C642 / xc_math::sqrt(C648 + 1.)) +
         C656 * xc_math::pow(C1527 + 1., 2) / (2 * xc_math::sqrt(C648 + 1.))) -
        C658 * xc_math::pow(C1527 + 1., 2) * C642 /
            (xc_math::sqrt(C648 + 1.) * xc_math::pow(2 * xc_math::sqrt(C648 + 1.), 2));
    const double C1647 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1648 =
        ((2 * C642 * xc_math::pow(C1529 + 1., 2) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 *
              xc_math::pow(C1529 + 1., 2) * C657 +
          C658 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1529 + 1., 2) *
              xc_math::pow(C1529 + 1., 2) * C642 / xc_math::sqrt(C648 + 1.)) +
         2 * (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1529 + 1., 2) *
             (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1529 + 1., 2) * C656) +
        2 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * (C1529 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1529 + 1., 2) * C1647;
    const double C1649 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1650 =
        ((-C657 * 0.00010584 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C642) /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2) -
         C658 * 0.00010584 * xc_math::sqrt(C635) * C642 *
             (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
             (xc_math::sqrt(C648 + 1.) *
              xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                           2))) -
        C656 * 0.00010584 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1651 =
        (C658 * 0.00010584 * xc_math::sqrt(C635) * C642 *
             (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
             (2 * xc_math::sqrt(C648 + 1.)) +
         xc_math::sqrt(C648 + 1.) * C642 * 0.00010584 * xc_math::sqrt(C635) * C657) +
        xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * 0.00010584 *
            xc_math::sqrt(C635) * C656;
    const double C1652 =
        ((C648 * 0.0252 * xc_math::sqrt(C635) * C642 / xc_math::sqrt(C648 + 1.) +
          0.0252 * xc_math::sqrt(C635) * C642 *
              (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.)))) *
             C658 +
         C648 * 0.0252 * xc_math::sqrt(C635) *
             (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) * C656) +
        C648 * 0.0252 * xc_math::sqrt(C635) * C642 * C657;
    const double C1653 =
        (C658 * 2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * C642 *
             (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
             xc_math::sqrt(C648 + 1.) +
         4 * xc_math::sqrt(C648 + 1.) * C642 * 2 * xc_math::sqrt(C648 + 1.) *
             (C644 + xc_math::sqrt(C648 + 1.)) * C642 * C657) +
        4 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * 2 *
            xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * C656;
    const double C1654 =
        ((2 * C1651 / C1535 + -0.0042 * C1652 / (xc_math::sqrt(C648 + 1.) * C1535)) +
         C658 * 0.0042 * C1534 / (2 * xc_math::sqrt(C648 + 1.) * (C648 + 1.) * C1535)) +
        C1653 * (0.0042 * C1534 / xc_math::sqrt(C648 + 1.) - 2 * C1533) / xc_math::pow(C1535, 2);
    const double C1655 =
        (((xc_math::pow(C1531 + 1., 2) * C664 * C637 * xc_math::pow(rhoB, C637 - 1) *
               (C1532 - C1536) +
           2 * (C1531 + 1.) * C664 * xc_math::pow(rhoB, C637) * (C1532 - C1536) * C1649) +
          xc_math::pow(C1531 + 1., 2) * xc_math::pow(rhoB, C637) * (C1532 - C1536) * C1619) +
         xc_math::pow(C1531 + 1., 2) * C664 * xc_math::pow(rhoB, C637) * C1650) -
        xc_math::pow(C1531 + 1., 2) * C664 * xc_math::pow(rhoB, C637) * C1654;
    const double C1656 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1657 =
        (C658 *
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 0.00010584 *
                  xc_math::sqrt(C635) -
              0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * C642 *
                  (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
                  xc_math::sqrt(C648 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2) -
         C657 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C642 /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2)) -
        C656 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1658 =
        ((C664 * C637 * xc_math::pow(rhoB, C637 - 1) * (0.0042 * (C1538 + 1.) - C1539) +
          xc_math::pow(rhoB, C637) * (0.0042 * (C1538 + 1.) - C1539) * C1619) +
         C664 * 0.0042 * xc_math::pow(rhoB, C637) * C1656) -
        C664 * xc_math::pow(rhoB, C637) * C1657;
    const double C1659 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1660 =
        (((C1658 * (C1541 + 1.) * 0.0504 * xc_math::sqrt(C635) +
           C1659 * C1540 * 0.0504 * xc_math::sqrt(C635)) /
              (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642) -
          C658 * C1540 * (C1541 + 1.) * 0.0504 * xc_math::sqrt(C635) * C642 *
              (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
              (xc_math::sqrt(C648 + 1.) *
               xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                            2))) -
         C657 * C1540 * (C1541 + 1.) * 0.0504 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
             C642 /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2)) -
        C656 * C1540 * (C1541 + 1.) * 0.0504 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1661 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1662 =
        ((((((C1640 / C1530 - C1618 * C1523 * C1528 / C1530) - C1641 * C663 * C1528 / C1530) -
            C1646 * C663 * C1523 / C1530) +
           C1648 * (C663 * C1523 * C1528 - C1522) / xc_math::pow(C1530, 2)) -
          C1655 / xc_math::pow(C1543 + 1., 4)) +
         C1660 / xc_math::pow(C1543 + 1., 4)) +
        C1661 * (C1537 - C1542) * 4 * xc_math::pow(C1543 + 1., 3) / xc_math::pow(C1543 + 1., 8);
    const double C1663 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1664 =
        C658 *
            (0.0504 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) -
             0.0252 * C648 * (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
                 xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)), 2) -
        C657 * 0.0252 * C648 * 2 * xc_math::sqrt(C648 + 1.) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)), 2);
    const double C1665 =
        ((C637 * xc_math::pow(rhoB, C637 - 1) * 0.0042 *
              (C1546 + 0.0252 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.))) +
          0.0042 * xc_math::pow(rhoB, C637) * C1664) +
         C657 * 0.00010584 * xc_math::pow(rhoB, C637) / (C644 + xc_math::sqrt(C648 + 1.))) +
        C658 * 0.00010584 * xc_math::pow(rhoB, C637) /
            (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)));
    const double C1666 = (xc_math::sqrt(C635) * xc_math::pow(C1545 + 1., 2) * C662 * C1547 * C656 +
                          xc_math::sqrt(C635) * C642 * 2 * (C1545 + 1.) * C662 * C1547 * C1663) +
                         xc_math::sqrt(C635) * C642 * xc_math::pow(C1545 + 1., 2) * C662 * C1665;
    const double C1667 =
        (C637 * xc_math::pow(rhoB, C637 - 1) * 0.0042 * C648 * 0.0252 *
             xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) +
         xc_math::pow(rhoB, C637) * 0.0042 *
             (0.0252 * C648 / (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.))) +
              0.0252 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.))) *
             C658) +
        C657 * xc_math::pow(rhoB, C637) * 0.00010584 * C648 / (C644 + xc_math::sqrt(C648 + 1.));
    const double C1668 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1669 = xc_math::sqrt(C635) * (C1550 + 1.) * 0.0504 * xc_math::sqrt(C635) * C656 +
                         xc_math::sqrt(C635) * C642 * 0.0504 * xc_math::sqrt(C635) * C1668;
    const double C1670 =
        (((C1667 * C662 * C1551 + C1669 * C662 * C1549) /
              (xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642) -
          C658 * C662 * C1549 * C1551 * C642 *
              (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
              (2 * xc_math::sqrt(C648 + 1.) *
               xc_math::pow(xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                            2))) -
         C657 * C662 * C1549 * C1551 * xc_math::sqrt(C648 + 1.) * C642 /
             xc_math::pow(xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642, 2)) -
        C656 * C662 * C1549 * C1551 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642, 2);
    const double C1671 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1672 = 4 * xc_math::sqrt(C635) * xc_math::pow(C1553 + 1., 2) * 2 *
                             xc_math::sqrt(C635) * C642 * xc_math::pow(C1553 + 1., 2) * C656 +
                         4 * xc_math::sqrt(C635) * C642 * 2 * (C1553 + 1.) * 2 *
                             xc_math::sqrt(C635) * C642 * xc_math::pow(C1553 + 1., 2) * C1671;
    const double C1673 =
        C637 * xc_math::pow(rhoB, C637 - 1) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) +
        xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635) * C658;
    const double C1674 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1675 =
        ((C642 * (C1556 + 1.) * 0.0504 * xc_math::sqrt(C635) * C657 +
          C658 * (C1556 + 1.) * 0.0504 * xc_math::sqrt(C635) * C642 /
              (2 * xc_math::sqrt(C648 + 1.))) +
         (C644 + xc_math::sqrt(C648 + 1.)) * (C1556 + 1.) * 0.0504 * xc_math::sqrt(C635) * C656) +
        (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 0.0504 * xc_math::sqrt(C635) * C1674;
    const double C1676 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1677 =
        (((C1675 / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) -
           C657 * C1557 * C642 / xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2)) -
          C658 * C1557 * C642 /
              (2 * xc_math::sqrt(C648 + 1.) *
               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2))) +
         (xc_math::pow(C1558 + 1., 2) -
          C1557 * (C644 + xc_math::sqrt(C648 + 1.)) /
              xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2)) *
             C656) +
        C642 * 2 * (C1558 + 1.) * C1676;
    const double C1678 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1679 =
        ((2 * C642 * xc_math::pow(C1560 + 1., 2) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 *
              xc_math::pow(C1560 + 1., 2) * C657 +
          C658 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1560 + 1., 2) *
              xc_math::pow(C1560 + 1., 2) * C642 / xc_math::sqrt(C648 + 1.)) +
         2 * (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1560 + 1., 2) *
             (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1560 + 1., 2) * C656) +
        2 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * (C1560 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1560 + 1., 2) * C1678;
    const double C1680 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1681 =
        ((-C658 * 0.00010584 * xc_math::sqrt(C635) * C642 / (2 * xc_math::sqrt(C648 + 1.))) /
             xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2) -
         C657 * 0.00010584 * xc_math::sqrt(C635) * C642 /
             xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2)) -
        C656 * 0.00010584 * xc_math::sqrt(C635) * (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2);
    const double C1682 = (C648 * 0.0252 * xc_math::sqrt(C635) * C642 / xc_math::sqrt(C648 + 1.) +
                          0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C642) *
                             C658 +
                         C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C656;
    const double C1683 =
        (C658 * 2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * C642 *
             (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
             xc_math::sqrt(C648 + 1.) +
         4 * xc_math::sqrt(C648 + 1.) * C642 * 2 * xc_math::sqrt(C648 + 1.) *
             (C644 + xc_math::sqrt(C648 + 1.)) * C642 * C657) +
        4 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * 2 *
            xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * C656;
    const double C1684 =
        ((C637 * xc_math::pow(rhoB, C637 - 1) * (C1563 - (-0.0042 * C1564) / C1565) +
          xc_math::pow(rhoB, C637) * C1681) +
         C1682 * 0.0042 * xc_math::pow(rhoB, C637) / C1565) -
        C1683 * xc_math::pow(rhoB, C637) * 0.0042 * C1564 / xc_math::pow(C1565, 2);
    const double C1685 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1686 =
        (C658 *
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 0.00010584 *
                  xc_math::sqrt(C635) -
              0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * C642 *
                  (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
                  xc_math::sqrt(C648 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2) -
         C657 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C642 /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2)) -
        C656 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1687 =
        ((C664 * C637 * xc_math::pow(rhoB, C637 - 1) * (0.0042 * (C1567 + 1.) - C1568) +
          xc_math::pow(rhoB, C637) * (0.0042 * (C1567 + 1.) - C1568) * C1619) +
         C664 * 0.0042 * xc_math::pow(rhoB, C637) * C1685) -
        C664 * xc_math::pow(rhoB, C637) * C1686;
    const double C1688 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1689 = (((C1687 * (C1570 + 1.) * 0.0504 * xc_math::sqrt(C635) +
                            C1688 * C1569 * 0.0504 * xc_math::sqrt(C635)) /
                               ((C644 + xc_math::sqrt(C648 + 1.)) * C642) -
                           C657 * C1569 * (C1570 + 1.) * 0.0504 * xc_math::sqrt(C635) * C642 /
                               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2)) -
                          C658 * C1569 * (C1570 + 1.) * 0.0504 * xc_math::sqrt(C635) * C642 /
                              (2 * xc_math::sqrt(C648 + 1.) *
                               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2))) -
                         C656 * C1569 * (C1570 + 1.) * 0.0504 * xc_math::sqrt(C635) *
                             (C644 + xc_math::sqrt(C648 + 1.)) /
                             xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2);
    const double C1690 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1691 =
        (((C1680 * 2 * (C1562 + 1.) * C664 * C1566 + C1619 * xc_math::pow(C1562 + 1., 2) * C1566) +
          C1684 * xc_math::pow(C1562 + 1., 2) * C664) /
             xc_math::pow(C1572 + 1., 4) -
         C1689 / xc_math::pow(C1572 + 1., 4)) -
        C1690 * (xc_math::pow(C1562 + 1., 2) * C664 * C1566 - C1571) * 4 *
            xc_math::pow(C1572 + 1., 3) / xc_math::pow(C1572 + 1., 8);
    const double C1692 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1693 = ((xc_math::sqrt(C635) * C642 * xc_math::pow(C1574 + 1., 2) * C662 * C637 *
                               xc_math::pow(rhoB, C637 - 1) * 0.00010584 * C648 +
                           xc_math::sqrt(C635) * xc_math::pow(C1574 + 1., 2) * C662 *
                               xc_math::pow(rhoB, C637) * 0.00010584 * C648 * C656) +
                          xc_math::sqrt(C635) * C642 * 2 * (C1574 + 1.) * C662 *
                              xc_math::pow(rhoB, C637) * 0.00010584 * C648 * C1692) +
                         xc_math::sqrt(C635) * C642 * xc_math::pow(C1574 + 1., 2) * C662 *
                             0.00010584 * xc_math::pow(rhoB, C637) * C658;
    const double C1694 =
        (C637 * xc_math::pow(rhoB, C637 - 1) * 0.0042 * C648 * 0.0252 *
             xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) +
         xc_math::pow(rhoB, C637) * 0.0042 *
             (0.0252 * C648 / (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.))) +
              0.0252 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.))) *
             C658) +
        C657 * xc_math::pow(rhoB, C637) * 0.00010584 * C648 / (C644 + xc_math::sqrt(C648 + 1.));
    const double C1695 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1696 = xc_math::sqrt(C635) * (C1577 + 1.) * 0.0504 * xc_math::sqrt(C635) * C656 +
                         xc_math::sqrt(C635) * C642 * 0.0504 * xc_math::sqrt(C635) * C1695;
    const double C1697 = (((C1694 * C662 * 2 * C1578 + C1696 * 2 * C662 * C1576) /
                               ((C644 + xc_math::sqrt(C648 + 1.)) * C642) -
                           C657 * C662 * C1576 * 2 * C1578 * C642 /
                               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2)) -
                          C658 * C662 * C1576 * 2 * C1578 * C642 /
                              (2 * xc_math::sqrt(C648 + 1.) *
                               xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2))) -
                         C656 * C662 * C1576 * 2 * C1578 * (C644 + xc_math::sqrt(C648 + 1.)) /
                             xc_math::pow((C644 + xc_math::sqrt(C648 + 1.)) * C642, 2);
    const double C1698 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1699 = 4 * xc_math::sqrt(C635) * xc_math::pow(C1580 + 1., 2) * 2 *
                             xc_math::sqrt(C635) * C642 * xc_math::pow(C1580 + 1., 2) * C656 +
                         4 * xc_math::sqrt(C635) * C642 * 2 * (C1580 + 1.) * 2 *
                             xc_math::sqrt(C635) * C642 * xc_math::pow(C1580 + 1., 2) * C1698;
    const double C1700 =
        (((2 * C1693 / ((C644 + xc_math::sqrt(C648 + 1.)) * C1581) -
           C657 * 2 * C1575 / (xc_math::pow(C644 + xc_math::sqrt(C648 + 1.), 2) * C1581)) -
          C658 * C1575 /
              (xc_math::sqrt(C648 + 1.) * xc_math::pow(C644 + xc_math::sqrt(C648 + 1.), 2) *
               C1581)) -
         C1697 / C1581) +
        C1699 * (C1579 - 2 * C1575 / (C644 + xc_math::sqrt(C648 + 1.))) / xc_math::pow(C1581, 2);
    const double C1701 = (((((-C1673 * C663 * C1559) / C1561 - C1618 * C1555 * C1559 / C1561) -
                            C1677 * C663 * C1555 / C1561) +
                           C1679 * C663 * C1555 * C1559 / xc_math::pow(C1561, 2)) -
                          C1691) +
                         C1700;
    const double C1702 =
        ((((((C1638 + C658 * C1662) + C1666 * 2 * C658 / C1554) - C1670 * C658 / C1554) +
           C1672 * C658 * (C1552 - 2 * C1548) / xc_math::pow(C1554, 2)) +
          (C1544 + (2 * C1548 - C1552) / C1554) * C1622) +
         C657 * C1701) +
        C1583 * C1621;
    const double C1703 =
        C637 * xc_math::pow(rhoB, C637 - 1) * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) +
        xc_math::pow(rhoB, C637) * 0.00010584 * xc_math::sqrt(C635) * C658;
    const double C1704 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1705 = C657 * -0.0504 * xc_math::sqrt(C635) / (C644 + xc_math::sqrt(C648 + 1.)) +
                         C658 * -0.0504 * xc_math::sqrt(C635) /
                             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)));
    const double C1706 =
        (((C657 * C642 * (C1586 + 1.) * C1587 / xc_math::pow(C642, 2) +
           C658 * (C1586 + 1.) * C1587 * C642 /
               (2 * xc_math::sqrt(C648 + 1.) * xc_math::pow(C642, 2))) +
          C656 *
              (xc_math::pow(C642, 2) * (C644 + xc_math::sqrt(C648 + 1.)) * (C1586 + 1.) * C1587 -
               (C644 + xc_math::sqrt(C648 + 1.)) * C642 * (C1586 + 1.) * C1587 * 2 * C642) /
              xc_math::pow(C642, 4)) +
         C1704 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * C1587 / xc_math::pow(C642, 2)) +
        C1705 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * (C1586 + 1.) / xc_math::pow(C642, 2);
    const double C1707 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1708 =
        ((((C1585 * (C1588 + (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1589 + 1., 2)) *
                C1618 +
            C663 * (C1588 + (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1589 + 1., 2)) *
                C1703) +
           C663 * C1585 * C1706) +
          C663 * C1585 * xc_math::pow(C1589 + 1., 2) * C657) +
         C658 * C663 * C1585 * xc_math::pow(C1589 + 1., 2) / (2 * xc_math::sqrt(C648 + 1.))) +
        C663 * C1585 * (C644 + xc_math::sqrt(C648 + 1.)) * 2 * (C1589 + 1.) * C1707;
    const double C1709 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1710 =
        ((2 * C642 * xc_math::pow(C1591 + 1., 2) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 *
              xc_math::pow(C1591 + 1., 2) * C657 +
          C658 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1591 + 1., 2) *
              xc_math::pow(C1591 + 1., 2) * C642 / xc_math::sqrt(C648 + 1.)) +
         2 * (C644 + xc_math::sqrt(C648 + 1.)) * xc_math::pow(C1591 + 1., 2) *
             (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1591 + 1., 2) * C656) +
        2 * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * (C1591 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) * C642 * xc_math::pow(C1591 + 1., 2) * C1709;
    const double C1711 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1712 =
        C657 * -0.00010584 * xc_math::sqrt(C635) / (C644 + xc_math::sqrt(C648 + 1.)) +
        C658 * -0.00010584 * xc_math::sqrt(C635) /
            (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)));
    const double C1713 = (C648 * 0.0252 * xc_math::sqrt(C635) *
                              (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
                              xc_math::sqrt(C648 + 1.) +
                          0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
                              (C644 + xc_math::sqrt(C648 + 1.))) *
                             C658 +
                         C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C657;
    const double C1714 =
        (C658 * 2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 2 * C642 *
             (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
             xc_math::sqrt(C648 + 1.) +
         4 * xc_math::sqrt(C648 + 1.) * C642 * 2 * xc_math::sqrt(C648 + 1.) *
             (C644 + xc_math::sqrt(C648 + 1.)) * C642 * C657) +
        4 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * 2 *
            xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * C656;
    const double C1715 =
        ((C1712 / xc_math::pow(C642, 2) - C656 * C1594 * 2 * C642 / xc_math::pow(C642, 4)) +
         0.0042 * C1713 / C1596) -
        C1714 * 0.0042 * C1595 / xc_math::pow(C1596, 2);
    const double C1716 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1717 =
        (C658 *
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 0.00010584 *
                  xc_math::sqrt(C635) -
              0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * C642 *
                  (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
                  xc_math::sqrt(C648 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2) -
         C657 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C642 /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2)) -
        C656 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1718 =
        ((C664 * C637 * xc_math::pow(rhoB, C637 - 1) * (0.0042 * (C1598 + 1.) - C1599) +
          xc_math::pow(rhoB, C637) * (0.0042 * (C1598 + 1.) - C1599) * C1619) +
         C664 * 0.0042 * xc_math::pow(rhoB, C637) * C1716) -
        C664 * xc_math::pow(rhoB, C637) * C1717;
    const double C1719 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1720 = C657 * -0.0504 * xc_math::sqrt(C635) / (C644 + xc_math::sqrt(C648 + 1.)) +
                         C658 * -0.0504 * xc_math::sqrt(C635) /
                             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)));
    const double C1721 =
        ((((((xc_math::pow(C1593 + 1., 2) * C664 * C637 * xc_math::pow(rhoB, C637 - 1) * C1597 +
              2 * (C1593 + 1.) * C664 * xc_math::pow(rhoB, C637) * C1597 * C1711) +
             xc_math::pow(C1593 + 1., 2) * xc_math::pow(rhoB, C637) * C1597 * C1619) +
            xc_math::pow(C1593 + 1., 2) * C664 * xc_math::pow(rhoB, C637) * C1715) -
           C1718 * (C1601 + 1.) * C1602 / xc_math::pow(C642, 2)) -
          C1719 * C1600 * C1602 / xc_math::pow(C642, 2)) -
         C1720 * C1600 * (C1601 + 1.) / xc_math::pow(C642, 2)) +
        C656 * C1600 * (C1601 + 1.) * C1602 * 2 * C642 / xc_math::pow(C642, 4);
    const double C1722 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1723 =
        (C637 * xc_math::pow(rhoB, C637 - 1) * 0.0042 * C648 * 0.0252 *
             xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) +
         xc_math::pow(rhoB, C637) * 0.0042 *
             (0.0252 * C648 / (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.))) +
              0.0252 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.))) *
             C658) +
        C657 * xc_math::pow(rhoB, C637) * 0.00010584 * C648 / (C644 + xc_math::sqrt(C648 + 1.));
    const double C1724 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1725 = C657 * -0.0504 * xc_math::sqrt(C635) / (C644 + xc_math::sqrt(C648 + 1.)) +
                         C658 * -0.0504 * xc_math::sqrt(C635) /
                             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)));
    const double C1726 = (C656 *
                              (xc_math::pow(C642, 2) * xc_math::sqrt(C635) * (C1606 + 1.) * C1607 -
                               xc_math::sqrt(C635) * C642 * (C1606 + 1.) * C1607 * 2 * C642) /
                              xc_math::pow(C642, 4) +
                          C1724 * xc_math::sqrt(C635) * C642 * C1607 / xc_math::pow(C642, 2)) +
                         C1725 * xc_math::sqrt(C635) * C642 * (C1606 + 1.) / xc_math::pow(C642, 2);
    const double C1727 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1728 =
        (C662 * 2 * (C1608 + xc_math::sqrt(C635) * xc_math::pow(C1609 + 1., 2)) * C1723 +
         2 * C662 * C1605 * C1726) +
        C662 * C1605 * 2 * xc_math::sqrt(C635) * 2 * (C1609 + 1.) * C1727;
    const double C1729 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1730 = 4 * xc_math::sqrt(C635) * xc_math::pow(C1611 + 1., 2) * 2 *
                             xc_math::sqrt(C635) * C642 * xc_math::pow(C1611 + 1., 2) * C656 +
                         4 * xc_math::sqrt(C635) * C642 * 2 * (C1611 + 1.) * 2 *
                             xc_math::sqrt(C635) * C642 * xc_math::pow(C1611 + 1., 2) * C1729;
    const double C1731 =
        ((((C1710 * C1590 / xc_math::pow(C1592, 2) - C1708 / C1592) -
           C1721 / xc_math::pow(C1604 + 1., 4)) +
          C1722 * C1603 * 4 * xc_math::pow(C1604 + 1., 3) / xc_math::pow(C1604 + 1., 8)) -
         C1728 / C1612) +
        C1730 * C1610 / xc_math::pow(C1612, 2);
    const double C1732 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    const double C1733 =
        (C658 *
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642 * 0.00010584 *
                  xc_math::sqrt(C635) -
              0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * C642 *
                  (xc_math::sqrt(C648 + 1.) + (C644 + xc_math::sqrt(C648 + 1.))) /
                  xc_math::sqrt(C648 + 1.)) /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2) -
         C657 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) * C642 /
             xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                          2)) -
        C656 * 0.0042 * C648 * 0.0252 * xc_math::sqrt(C635) * 2 * xc_math::sqrt(C648 + 1.) *
            (C644 + xc_math::sqrt(C648 + 1.)) /
            xc_math::pow(2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642,
                         2);
    const double C1734 =
        ((C1506 * C637 * xc_math::pow(rhoB, C637 - 1) * (0.0042 * (C1614 + 1.) - C1615) +
          xc_math::pow(rhoB, C637) * (0.0042 * (C1614 + 1.) - C1615) * C1624) +
         C1506 * 0.0042 * xc_math::pow(rhoB, C637) * C1732) -
        C1506 * xc_math::pow(rhoB, C637) * C1733;
    const double C1735 =
        (C657 * 0.0252 * xc_math::sqrt(C635) / ((C644 + xc_math::sqrt(C648 + 1.)) * C642) +
         C658 * 0.0252 * xc_math::sqrt(C635) /
             (2 * xc_math::sqrt(C648 + 1.) * (C644 + xc_math::sqrt(C648 + 1.)) * C642)) -
        C656 * xc_math::log(C644 + xc_math::sqrt(C648 + 1.)) * 0.0252 * xc_math::sqrt(C635) /
            xc_math::pow(C642, 2);
    tensor.upper[22] =
        (((C1702 + C656 * C1731) + C1613 * C1620) - C1734 / xc_math::pow(C1617 + 1., 2)) +
        C1735 * C1616 * 2 * (C1617 + 1.) / xc_math::pow(C1617 + 1., 4);

    const double C1736 = rhoA + 1e-16;
    const double C1737 = 4. / 3.;
    const double C1738 = xc_math::sqrt(sigmaAa);
    const double C1739 = xc_math::pow(C1736, C1737);
    const double C1740 = C1738 / C1739;
    tensor.upper[8] =
        xc_math::pow(rhoA, C1737) * 0.00010584 *
        ((0.0252 * xc_math::pow(C1740, 2) * 0 * (xc_math::pow(C1740, 2) + 2) *
              xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C1740, 2) + 1), 3) +
          3 * ((0.0252 * xc_math::pow(C1740, 2) * excgrid::internal::AsinhOverX(C1740) + 1) * 0 +
               0.0252 * xc_math::pow(C1740, 2) * 0 *
                   (excgrid::internal::AsinhOverX(C1740) +
                    1 / xc_math::sqrt(xc_math::pow(C1740, 2) + 1)))) -
         0.0504 * xc_math::pow(C1740, 2) * 2 * 0 *
             (excgrid::internal::AsinhOverX(C1740) +
              1 / xc_math::sqrt(xc_math::pow(C1740, 2) + 1))) /
        (xc_math::pow(0.0252 * xc_math::pow(C1740, 2) * excgrid::internal::AsinhOverX(C1740) + 1,
                      3) *
         4 * xc_math::pow(C1736, 16. / 3.));

    tensor.upper[14] = 0;

    tensor.upper[24] = 0;

    tensor.upper[17] = 0;

    tensor.upper[27] = 0;

    const double C1745 = rhoB + 1e-16;
    const double C1746 = 1. / 3.;
    const double C1747 = 4. / 3.;
    const double C1748 = 8. / 3.;
    const double C1749 = 12. / 3.;
    const double C1750 = 16. / 3.;
    const double C1751 = xc_math::sqrt(sigmaBb);
    const double C1752 = 2 * C1751;
    const double C1753 = xc_math::pow(C1745, C1746);
    const double C1754 = xc_math::pow(C1745, C1747);
    const double C1755 = xc_math::pow(C1745, C1748);
    const double C1756 = xc_math::pow(C1745, C1749);
    const double C1757 = xc_math::pow(C1745, C1750);
    const double C1758 = xc_math::pow(rhoB, C1747);
    const double C1759 = 3. * C1755;
    const double C1760 = 4. * C1753;
    const double C1761 = 4 * C1757;
    const double C1762 = C1753 * sigmaBb;
    const double C1763 = C1751 / C1754;
    const double C1764 = -8. * C1762;
    const double C1765 = C1751 * C1760;
    const double C1766 = C1754 * C1759;
    const double C1767 = excgrid::internal::AsinhOverX(C1763);
    const double C1768 = excgrid::internal::AsinhOverXDerivX2(C1763);
    const double C1769 = xc_math::pow(C1763, 2);
    const double C1770 = C1767 * C1764;
    const double C1771 = C1768 * C1752;
    const double C1772 = C1769 * C1767;
    const double C1773 = C1769 + 1;
    const double C1774 = C1769 + 2;
    const double C1775 = 0.0252 * C1772;
    const double C1776 = C1771 * C1765;
    const double C1777 = C1770 / C1766;
    const double C1778 = xc_math::sqrt(C1773);
    const double C1779 = 2 * C1778;
    const double C1780 = C1775 + 1;
    const double C1781 = 1 / C1778;
    const double C1782 = C1776 / 3.;
    const double C1783 = C1766 * C1779;
    const double C1784 = C1780 * C1774;
    const double C1785 = C1767 + C1781;
    const double C1786 = -C1782;
    const double C1787 = xc_math::pow(C1780, 3);
    const double C1788 = xc_math::pow(C1781, 3);
    const double C1789 = C1780 * C1785;
    const double C1790 = C1783 * C1773;
    const double C1791 = C1784 * C1788;
    const double C1792 = C1787 * C1761;
    const double C1793 = C1786 / C1756;
    const double C1794 = xc_math::pow(C1785, 2);
    const double C1795 = 3 * C1789;
    const double C1796 = C1769 * C1793;
    const double C1797 = C1769 * C1794;
    const double C1798 = C1764 / C1790;
    const double C1799 = 0.0504 * C1797;
    const double C1800 = C1791 + C1795;
    const double C1801 = C1796 + C1777;
    const double C1802 = C1793 - C1798;
    const double C1803 = C1800 - C1799;
    tensor.upper[31] =
        (C1792 * (C1758 * 0.00010584 *
                      (((C1784 * xc_math::pow(C1781, 2) * 24. * C1762 / C1790 +
                         (C1780 * C1764 / C1766 + 0.0252 * C1801 * C1774) * C1788) +
                        3 * (C1780 * C1802 + 0.0252 * C1801 * C1785)) -
                       0.0504 * (C1769 * 2 * C1802 * C1785 + C1794 * C1764 / C1766)) +
                  0.00010584 * C1803 * 4. * xc_math::pow(rhoB, C1746) / 3.) -
         C1758 * 0.00010584 * C1803 *
             (C1787 * 64. * xc_math::pow(C1745, 13. / 3.) / 3. +
              0.0756 * C1801 * xc_math::pow(C1780, 2) * C1761)) /
        xc_math::pow(C1792, 2);

    const double C1804 = rhoA + 1e-16;
    const double C1805 = sigmaAa + SigmaGuard;
    const double C1806 = 4. / 3.;
    const double C1807 = 8. / 3.;
    const double C1808 = 16. / 3.;
    const double C1809 = xc_math::sqrt(C1805);
    const double C1810 = xc_math::pow(C1804, C1806);
    const double C1811 = xc_math::pow(C1804, C1807);
    const double C1812 = xc_math::pow(C1804, C1808);
    const double C1813 = xc_math::pow(rhoA, C1806);
    const double C1814 = 2 * C1809;
    const double C1815 = 4 * C1812;
    const double C1816 = C1809 * C1811;
    const double C1817 = C1809 / C1810;
    const double C1818 = 2 * C1816;
    const double C1819 = excgrid::internal::AsinhOverX(C1817);
    const double C1820 = excgrid::internal::AsinhOverXDerivX2(C1817);
    const double C1821 = xc_math::pow(C1817, 2);
    const double C1822 = C1819 * C1809;
    const double C1823 = C1820 * C1814;
    const double C1824 = C1821 * C1819;
    const double C1825 = C1821 + 1;
    const double C1826 = C1821 + 2;
    const double C1827 = 0.0252 * C1824;
    const double C1828 = C1822 / C1816;
    const double C1829 = C1823 / C1818;
    const double C1830 = xc_math::sqrt(C1825);
    const double C1831 = 2 * C1830;
    const double C1832 = C1821 * C1829;
    const double C1833 = C1827 + 1;
    const double C1834 = 1 / C1830;
    const double C1835 = C1816 * C1831;
    const double C1836 = C1833 * C1826;
    const double C1837 = C1819 + C1834;
    const double C1838 = C1832 + C1828;
    const double C1839 = xc_math::pow(C1833, 3);
    const double C1840 = xc_math::pow(C1834, 3);
    const double C1841 = C1835 * C1825;
    const double C1842 = C1839 * C1815;
    const double C1843 = xc_math::pow(C1837, 2);
    const double C1844 = C1809 / C1841;
    const double C1845 = C1829 - C1844;
    tensor.upper[9] =
        (C1842 * C1813 * 0.00010584 *
             (((C1836 * xc_math::pow(C1834, 2) * -3 * C1809 / C1841 +
                (C1833 * C1809 / C1816 + 0.0252 * C1838 * C1826) * C1840) +
               3 * (C1833 * C1845 + 0.0252 * C1838 * C1837)) -
              0.0504 * (C1821 * 2 * C1845 * C1837 + C1843 * C1809 / C1816)) -
         C1813 * 0.00010584 * ((C1836 * C1840 + 3 * C1833 * C1837) - 0.0504 * C1821 * C1843) *
             0.0756 * C1838 * xc_math::pow(C1833, 2) * C1815) /
        xc_math::pow(C1842, 2);

    const double C1846 = rhoA + 1e-16;
    const double C1847 = 4. / 3.;
    const double C1848 = xc_math::sqrt(sigmaAa);
    const double C1849 = xc_math::pow(C1846, C1847);
    const double C1850 = C1848 / C1849;
    tensor.upper[15] =
        xc_math::pow(rhoA, C1847) * 0.00010584 *
        ((0.0252 * xc_math::pow(C1850, 2) * 0 * (xc_math::pow(C1850, 2) + 2) *
              xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C1850, 2) + 1), 3) +
          3 * ((0.0252 * xc_math::pow(C1850, 2) * excgrid::internal::AsinhOverX(C1850) + 1) * 0 +
               0.0252 * xc_math::pow(C1850, 2) * 0 *
                   (excgrid::internal::AsinhOverX(C1850) +
                    1 / xc_math::sqrt(xc_math::pow(C1850, 2) + 1)))) -
         0.0504 * xc_math::pow(C1850, 2) * 2 * 0 *
             (excgrid::internal::AsinhOverX(C1850) +
              1 / xc_math::sqrt(xc_math::pow(C1850, 2) + 1))) /
        (xc_math::pow(0.0252 * xc_math::pow(C1850, 2) * excgrid::internal::AsinhOverX(C1850) + 1,
                      3) *
         4 * xc_math::pow(C1846, 16. / 3.));

    const double C1851 = rhoA + 1e-16;
    const double C1852 = 4. / 3.;
    const double C1853 = xc_math::sqrt(sigmaAa);
    const double C1854 = xc_math::pow(C1851, C1852);
    const double C1855 = C1853 / C1854;
    tensor.upper[25] =
        xc_math::pow(rhoA, C1852) * 0.00010584 *
        ((0.0252 * xc_math::pow(C1855, 2) * 0 * (xc_math::pow(C1855, 2) + 2) *
              xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C1855, 2) + 1), 3) +
          3 * ((0.0252 * xc_math::pow(C1855, 2) * excgrid::internal::AsinhOverX(C1855) + 1) * 0 +
               0.0252 * xc_math::pow(C1855, 2) * 0 *
                   (excgrid::internal::AsinhOverX(C1855) +
                    1 / xc_math::sqrt(xc_math::pow(C1855, 2) + 1)))) -
         0.0504 * xc_math::pow(C1855, 2) * 2 * 0 *
             (excgrid::internal::AsinhOverX(C1855) +
              1 / xc_math::sqrt(xc_math::pow(C1855, 2) + 1))) /
        (xc_math::pow(0.0252 * xc_math::pow(C1855, 2) * excgrid::internal::AsinhOverX(C1855) + 1,
                      3) *
         4 * xc_math::pow(C1851, 16. / 3.));

    tensor.upper[18] = 0;

    tensor.upper[28] = 0;

    const double C1856 = rhoB + 1e-16;
    const double C1857 = 4. / 3.;
    const double C1858 = xc_math::sqrt(sigmaBb);
    const double C1859 = xc_math::pow(C1856, C1857);
    const double C1860 = C1858 / C1859;
    tensor.upper[32] =
        xc_math::pow(rhoB, C1857) * 0.00010584 *
        ((0.0252 * xc_math::pow(C1860, 2) * 0 * (xc_math::pow(C1860, 2) + 2) *
              xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C1860, 2) + 1), 3) +
          3 * ((0.0252 * xc_math::pow(C1860, 2) * excgrid::internal::AsinhOverX(C1860) + 1) * 0 +
               0.0252 * xc_math::pow(C1860, 2) * 0 *
                   (excgrid::internal::AsinhOverX(C1860) +
                    1 / xc_math::sqrt(xc_math::pow(C1860, 2) + 1)))) -
         0.0504 * xc_math::pow(C1860, 2) * 2 * 0 *
             (excgrid::internal::AsinhOverX(C1860) +
              1 / xc_math::sqrt(xc_math::pow(C1860, 2) + 1))) /
        (xc_math::pow(0.0252 * xc_math::pow(C1860, 2) * excgrid::internal::AsinhOverX(C1860) + 1,
                      3) *
         4 * xc_math::pow(C1856, 16. / 3.));

    tensor.upper[19] = 0;

    tensor.upper[29] = 0;

    const double C1861 = rhoB + 1e-16;
    const double C1862 = 4. / 3.;
    const double C1863 = xc_math::sqrt(sigmaBb);
    const double C1864 = xc_math::pow(C1861, C1862);
    const double C1865 = C1863 / C1864;
    tensor.upper[33] =
        xc_math::pow(rhoB, C1862) * 0.00010584 *
        ((0.0252 * xc_math::pow(C1865, 2) * 0 * (xc_math::pow(C1865, 2) + 2) *
              xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C1865, 2) + 1), 3) +
          3 * ((0.0252 * xc_math::pow(C1865, 2) * excgrid::internal::AsinhOverX(C1865) + 1) * 0 +
               0.0252 * xc_math::pow(C1865, 2) * 0 *
                   (excgrid::internal::AsinhOverX(C1865) +
                    1 / xc_math::sqrt(xc_math::pow(C1865, 2) + 1)))) -
         0.0504 * xc_math::pow(C1865, 2) * 2 * 0 *
             (excgrid::internal::AsinhOverX(C1865) +
              1 / xc_math::sqrt(xc_math::pow(C1865, 2) + 1))) /
        (xc_math::pow(0.0252 * xc_math::pow(C1865, 2) * excgrid::internal::AsinhOverX(C1865) + 1,
                      3) *
         4 * xc_math::pow(C1861, 16. / 3.));

    const double C1866 = rhoB + 1e-16;
    const double C1867 = sigmaBb + SigmaGuard;
    const double C1868 = 4. / 3.;
    const double C1869 = 8. / 3.;
    const double C1870 = 16. / 3.;
    const double C1871 = xc_math::sqrt(C1867);
    const double C1872 = xc_math::pow(C1866, C1868);
    const double C1873 = xc_math::pow(C1866, C1869);
    const double C1874 = xc_math::pow(C1866, C1870);
    const double C1875 = xc_math::pow(rhoB, C1868);
    const double C1876 = 2 * C1871;
    const double C1877 = 4 * C1874;
    const double C1878 = C1871 * C1873;
    const double C1879 = C1871 / C1872;
    const double C1880 = 2 * C1878;
    const double C1881 = excgrid::internal::AsinhOverX(C1879);
    const double C1882 = excgrid::internal::AsinhOverXDerivX2(C1879);
    const double C1883 = xc_math::pow(C1879, 2);
    const double C1884 = C1881 * C1871;
    const double C1885 = C1882 * C1876;
    const double C1886 = C1883 * C1881;
    const double C1887 = C1883 + 1;
    const double C1888 = C1883 + 2;
    const double C1889 = 0.0252 * C1886;
    const double C1890 = C1884 / C1878;
    const double C1891 = C1885 / C1880;
    const double C1892 = xc_math::sqrt(C1887);
    const double C1893 = 2 * C1892;
    const double C1894 = C1883 * C1891;
    const double C1895 = C1889 + 1;
    const double C1896 = 1 / C1892;
    const double C1897 = C1878 * C1893;
    const double C1898 = C1895 * C1888;
    const double C1899 = C1881 + C1896;
    const double C1900 = C1894 + C1890;
    const double C1901 = xc_math::pow(C1895, 3);
    const double C1902 = xc_math::pow(C1896, 3);
    const double C1903 = C1897 * C1887;
    const double C1904 = C1901 * C1877;
    const double C1905 = xc_math::pow(C1899, 2);
    const double C1906 = C1871 / C1903;
    const double C1907 = C1891 - C1906;
    tensor.upper[34] =
        (C1904 * C1875 * 0.00010584 *
             (((C1898 * xc_math::pow(C1896, 2) * -3 * C1871 / C1903 +
                (C1895 * C1871 / C1878 + 0.0252 * C1900 * C1888) * C1902) +
               3 * (C1895 * C1907 + 0.0252 * C1900 * C1899)) -
              0.0504 * (C1883 * 2 * C1907 * C1899 + C1905 * C1871 / C1878)) -
         C1875 * 0.00010584 * ((C1898 * C1902 + 3 * C1895 * C1899) - 0.0504 * C1883 * C1905) *
             0.0756 * C1900 * xc_math::pow(C1895, 2) * C1877) /
        xc_math::pow(C1904, 2);
}

} // namespace excgrid::device::kernels
