
// excgrid codegen source: the Perdew-Burke-Ernzerhof 1996 GGA exchange
// functional.  Formula from the PBE paper.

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

#include "excgrid/internal/xc_math.hpp"
#include "excgrid/xc_device_qualifiers.hpp"

#include <cmath>
#include <limits>

namespace excgrid::device::kernels {

EXCGRID_HD XcKernelValue
PbeExchange(double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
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

    const double C356 = 2. * rhoA;
    const double C357 = 2. * rhoB;
    const double C358 = 1. / 3.;
    const double C359 = xc_math::pow(Pi, 2);
    const double C360 = C359 * C356;
    const double C361 = C359 * C357;
    const double C362 = 3. * C360;
    const double C363 = 3. * C361;
    const double C364 = xc_math::pow(C362, C358);
    const double C365 = xc_math::pow(C363, C358);

    result.exc =
        -((1.804 - 0.804 / (0.2195149727645171 *
                                xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                 (2. * (C365 * C357 + 1e-16)),
                                             2) /
                                0.804 +
                            1.)) *
              rhoB * 3. * C365 +
          (1.804 - 0.804 / (0.2195149727645171 *
                                xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                 (2. * (C364 * C356 + 1e-16)),
                                             2) /
                                0.804 +
                            1.)) *
              rhoA * 3. * C364) /
        (4. * Pi);

    const double C367 = 2.;
    const double C368 = C359 * C367;
    const double C369 = 3. * C368;
    const double C370 =
        C358 * xc_math::pow(C362 + 6. * xc_math::pow(Pi, 2) * SigmaGuard, C358 - 1) * C369;

    result.vrhoA = -(
        C367 * rhoA * 3. * C364 * -0.705960152410687 * C364 * (4. * sigmaAa + 4. * SigmaGuard) /
            (1.608 * (C364 * C356 + 1e-16) * xc_math::pow(2. * (C364 * C356 + 1e-16), 2) *
             xc_math::pow(0.2195149727645171 *
                                  xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                   (2. * (C364 * C356 + 1e-16)),
                                               2) /
                                  0.804 +
                              1.,
                          2) *
             4. * Pi) +
        (C370 *
             ((1.804 - 0.804 / (0.2195149727645171 *
                                    xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                     (2. * (C364 * C356 + 1e-16)),
                                                 2) /
                                    0.804 +
                                1.)) *
                  3. * rhoA +
              rhoA * 3. * C364 * -0.705960152410687 * C356 * (4. * sigmaAa + 4. * SigmaGuard) /
                  (1.608 * (C364 * C356 + 1e-16) * xc_math::pow(2. * (C364 * C356 + 1e-16), 2) *
                   xc_math::pow(0.2195149727645171 *
                                        xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                         (2. * (C364 * C356 + 1e-16)),
                                                     2) /
                                        0.804 +
                                    1.,
                                2))) +
         (1.804 - 0.804 / (0.2195149727645171 *
                               xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                (2. * (C364 * C356 + 1e-16)),
                                            2) /
                               0.804 +
                           1.)) *
             3. * C364) /
            (4. * Pi));

    const double C373 = 2.;
    const double C374 = C359 * C373;
    const double C375 = 3. * C374;
    const double C376 =
        C358 * xc_math::pow(C363 + 6. * xc_math::pow(Pi, 2) * SigmaGuard, C358 - 1) * C375;

    result.vrhoB = -(
        C373 * rhoB * 3. * C365 * -0.705960152410687 * C365 * (4. * sigmaBb + 4. * SigmaGuard) /
            (1.608 * (C365 * C357 + 1e-16) * xc_math::pow(2. * (C365 * C357 + 1e-16), 2) *
             xc_math::pow(0.2195149727645171 *
                                  xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                   (2. * (C365 * C357 + 1e-16)),
                                               2) /
                                  0.804 +
                              1.,
                          2) *
             4. * Pi) +
        (C376 *
             ((1.804 - 0.804 / (0.2195149727645171 *
                                    xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                     (2. * (C365 * C357 + 1e-16)),
                                                 2) /
                                    0.804 +
                                1.)) *
                  3. * rhoB +
              rhoB * 3. * C365 * -0.705960152410687 * C357 * (4. * sigmaBb + 4. * SigmaGuard) /
                  (1.608 * (C365 * C357 + 1e-16) * xc_math::pow(2. * (C365 * C357 + 1e-16), 2) *
                   xc_math::pow(0.2195149727645171 *
                                        xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                         (2. * (C365 * C357 + 1e-16)),
                                                     2) /
                                        0.804 +
                                    1.,
                                2))) +
         (1.804 - 0.804 / (0.2195149727645171 *
                               xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                (2. * (C365 * C357 + 1e-16)),
                                            2) /
                               0.804 +
                           1.)) *
             3. * C365) /
            (4. * Pi));

    result.vsigmaAa =
        -1.4119203048213739 * C364 * 3. * rhoA /
        (Pi * 4. *
         xc_math::pow(0.2195149727645171 *
                              xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                               (2. * (C364 * C356 + 1e-16)),
                                           2) /
                              0.804 +
                          1.,
                      2) *
         (C364 * C356 + 1e-16) * 2. * 2 * (C364 * C356 + 1e-16) * 1.608);

    result.vsigmaAb = 0;

    result.vsigmaBb =
        -1.4119203048213739 * C365 * 3. * rhoB /
        (Pi * 4. *
         xc_math::pow(0.2195149727645171 *
                              xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                               (2. * (C365 * C357 + 1e-16)),
                                           2) /
                              0.804 +
                          1.,
                      2) *
         (C365 * C357 + 1e-16) * 2. * 2 * (C365 * C357 + 1e-16) * 1.608);

    return result;
}

EXCGRID_HD void PbeExchangeSecondDerivatives(double rhoA,
                                             double rhoB,
                                             double sigmaAa,
                                             double sigmaAb,
                                             double sigmaBb,
                                             PointSecondDerivativeMatrix& matrix) {
    (void)sigmaAb;

    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;

    if (rhoA + rhoB < 2. * std::numeric_limits<double>::epsilon())
    {
        return;
    }

    const double C46 = 2. * rhoA;
    const double C48 = 1. / 3.;
    const double C49 = xc_math::pow(Pi, 2);
    const double C50 = C49 * C46;
    const double C52 = 3. * C50;
    const double C54 = xc_math::pow(C52, C48);
    const double C60 = 2.;
    const double C61 = C49 * C60;
    const double C62 = 3. * C61;
    const double C63 = C48 * xc_math::pow(C52, C48 - 1) * C62;
    const double C68 = C48 * (C48 - 1) * xc_math::pow(C52, C48 - 2) * xc_math::pow(C62, 2);
    const double C69 = rhoA * 3. * C54 * -0.705960152410687 * C54 * 4. * sigmaAa;
    const double C70 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C71 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C72 =
        (0.2195149727645171 * C71 / 0.804 + 1.) * -1.7561197821161368 * C54 * 4. * sigmaAa;
    const double C73 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C74 = (C54 * C46 + 1e-16) * 4. * C54 * 2. * (C54 * C46 + 1e-16);
    const double C75 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C76 = (C74 + C54 * xc_math::pow(2. * (C54 * C46 + 1e-16), 2)) *
                       xc_math::pow(0.2195149727645171 * C75 / 0.804 + 1., 2);
    const double C77 = (C70 * C72 / (1.608 * C73) + C76) * 4. * Pi;
    const double C78 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C79 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C80 = C78 * xc_math::pow(0.2195149727645171 * C79 / 0.804 + 1., 2) * 4. * Pi;
    const double C81 = C60 * C69 * 1.608 * C77 / xc_math::pow(1.608 * C80, 2);
    const double C82 = 3. * rhoA * -0.705960152410687 * C54 * 4. * sigmaAa;
    const double C83 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C84 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C85 = 1.608 * C83 * xc_math::pow(0.2195149727645171 * C84 / 0.804 + 1., 2);
    const double C86 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C87 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C88 = C86 * xc_math::pow(0.2195149727645171 * C87 / 0.804 + 1., 2) * rhoA * 3. *
                       C54 * -2.8238406096427479 * sigmaAa;
    const double C89 = rhoA * 3. * C54 * -0.705960152410687 * C46 * 4. * sigmaAa;
    const double C90 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C91 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C92 =
        (0.2195149727645171 * C91 / 0.804 + 1.) * -1.7561197821161368 * C54 * 4. * sigmaAa;
    const double C93 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C94 = (C54 * C46 + 1e-16) * 4. * C54 * 2. * (C54 * C46 + 1e-16);
    const double C95 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C96 = (C94 + C54 * xc_math::pow(2. * (C54 * C46 + 1e-16), 2)) *
                       xc_math::pow(0.2195149727645171 * C95 / 0.804 + 1., 2);
    const double C97 = C89 * 1.608 * (C90 * C92 / (1.608 * C93) + C96);
    const double C98 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C99 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C100 = 1.608 * C98 * xc_math::pow(0.2195149727645171 * C99 / 0.804 + 1., 2);
    const double C101 = C82 / C85 + (1.608 * C88 - C97) / xc_math::pow(C100, 2);
    const double C102 = 3. * C54 * -0.705960152410687 * C54 * 4. * sigmaAa;
    const double C103 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C104 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C105 = 1.608 * C103 * xc_math::pow(0.2195149727645171 * C104 / 0.804 + 1., 2);
    const double C106 = C81 - (C63 * C101 + C102 / C105) / (4. * Pi);
    const double C107 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C108 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C109 = C107 * xc_math::pow(0.2195149727645171 * C108 / 0.804 + 1., 2) * 4. * Pi;
    const double C110 = 3. * rhoA * -0.705960152410687 * C54 * 4. * sigmaAa;
    const double C111 = rhoA * 3. * C54 * -2.8238406096427479 * sigmaAa + C110;
    const double C112 = rhoA * 3. * C54 * -0.705960152410687 * C54 * 4. * sigmaAa;
    const double C113 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C114 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C115 =
        (0.2195149727645171 * C114 / 0.804 + 1.) * -1.7561197821161368 * C46 * 4. * sigmaAa;
    const double C116 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C117 = (C54 * C46 + 1e-16) * 4. * C46 * 2. * (C54 * C46 + 1e-16);
    const double C118 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C119 = (C117 + C46 * xc_math::pow(2. * (C54 * C46 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C118 / 0.804 + 1., 2);
    const double C120 = (C113 * C115 / (1.608 * C116) + C119) * 4. * Pi;
    const double C121 = 1.608 * C109 * C60 * C111 - C60 * C112 * 1.608 * C120;
    const double C122 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C123 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C124 = C122 * xc_math::pow(0.2195149727645171 * C123 / 0.804 + 1., 2) * 4. * Pi;
    const double C125 = 3. * rhoA * -0.705960152410687 * C46 * 4. * sigmaAa;
    const double C126 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C127 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C128 = 1.608 * C126 * xc_math::pow(0.2195149727645171 * C127 / 0.804 + 1., 2);
    const double C129 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C130 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C131 = 3. * rhoA * -0.705960152410687 * C46 * 4. * sigmaAa;
    const double C132 = C129 * xc_math::pow(0.2195149727645171 * C130 / 0.804 + 1., 2) * C131;
    const double C133 = rhoA * 3. * C54 * -0.705960152410687 * C46 * 4. * sigmaAa;
    const double C134 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C135 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C136 =
        (0.2195149727645171 * C135 / 0.804 + 1.) * -1.7561197821161368 * C46 * 4. * sigmaAa;
    const double C137 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C138 = (C54 * C46 + 1e-16) * 4. * C46 * 2. * (C54 * C46 + 1e-16);
    const double C139 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C140 = (C138 + C46 * xc_math::pow(2. * (C54 * C46 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C139 / 0.804 + 1., 2);
    const double C141 = C133 * 1.608 * (C134 * C136 / (1.608 * C137) + C140);
    const double C142 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C143 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C144 = 1.608 * C142 * xc_math::pow(0.2195149727645171 * C143 / 0.804 + 1., 2);
    const double C145 = C125 / C128 + (1.608 * C132 - C141) / xc_math::pow(C144, 2);
    const double C146 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C147 = 1.804 - 0.804 / (0.2195149727645171 * C146 / 0.804 + 1.);
    const double C148 = 3. * C54 * -0.705960152410687 * C46 * 4. * sigmaAa;
    const double C149 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C150 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C151 = 1.608 * C149 * xc_math::pow(0.2195149727645171 * C150 / 0.804 + 1., 2);
    const double C152 = (C63 * C145 + (3. * C147 + C148 / C151)) / (4. * Pi);
    const double C153 = 3. * C54 * -0.705960152410687 * C54 * 4. * sigmaAa;
    const double C154 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C155 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C156 = C154 * xc_math::pow(0.2195149727645171 * C155 / 0.804 + 1., 2) * 4. * Pi;
    const double C157 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C158 = 1.804 - 0.804 / (0.2195149727645171 * C157 / 0.804 + 1.);
    const double C159 = 3. * C54 * -0.705960152410687 * C46 * 4. * sigmaAa;
    const double C160 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C161 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C162 = 1.608 * C160 * xc_math::pow(0.2195149727645171 * C161 / 0.804 + 1., 2);
    const double C163 = C60 * C153 / (1.608 * C156) + C63 * (3. * C158 + C159 / C162) / (4. * Pi);
    const double C164 = C106 * C60 - ((C121 / xc_math::pow(1.608 * C124, 2) + C152) * C63 + C163);
    const double C165 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C166 = 1.804 - 0.804 / (0.2195149727645171 * C165 / 0.804 + 1.);
    const double C167 = rhoA * 3. * C54 * -0.705960152410687 * C46 * 4. * sigmaAa;
    const double C168 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C169 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C170 = 1.608 * C168 * xc_math::pow(0.2195149727645171 * C169 / 0.804 + 1., 2);
    const double C171 = C68 * (C166 * 3. * rhoA + C167 / C170) / (4. * Pi);
    matrix.upper[0] = C164 - C171;

    matrix.upper[1] = 0;

    const double C172 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C173 = Pi * 4. * xc_math::pow(0.2195149727645171 * C172 / 0.804 + 1., 2);
    const double C174 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C175 = Pi * 4. * xc_math::pow(0.2195149727645171 * C174 / 0.804 + 1., 2);
    const double C176 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C177 =
        (0.2195149727645171 * C176 / 0.804 + 1.) * -1.7561197821161368 * C54 * 4. * sigmaAa;
    const double C178 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C179 = (C54 * C46 + 1e-16) * Pi * 4. * C177 / (1.608 * C178);
    const double C180 =
        C173 * (C54 * C46 + 1e-16) * 2. * 2 * C54 + 4. * (C175 * C54 + C179) * (C54 * C46 + 1e-16);
    const double C181 = 1.4119203048213739 * C54 * 3. * rhoA * 1.608 * C180;
    const double C182 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C183 = Pi * 4. * xc_math::pow(0.2195149727645171 * C182 / 0.804 + 1., 2);
    const double C184 = C183 * (C54 * C46 + 1e-16) * 2. * 2 * (C54 * C46 + 1e-16);
    const double C185 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C186 = Pi * 4. * xc_math::pow(0.2195149727645171 * C185 / 0.804 + 1., 2);
    const double C187 = C186 * (C54 * C46 + 1e-16) * 2. * 2 * (C54 * C46 + 1e-16);
    const double C188 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C189 = Pi * 4. * xc_math::pow(0.2195149727645171 * C188 / 0.804 + 1., 2);
    const double C190 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C191 = Pi * 4. * xc_math::pow(0.2195149727645171 * C190 / 0.804 + 1., 2);
    const double C192 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C193 =
        (0.2195149727645171 * C192 / 0.804 + 1.) * -1.7561197821161368 * C46 * 4. * sigmaAa;
    const double C194 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C195 = (C54 * C46 + 1e-16) * Pi * 4. * C193 / (1.608 * C194);
    const double C196 =
        C189 * (C54 * C46 + 1e-16) * 2. * 2 * C46 + 4. * (C191 * C46 + C195) * (C54 * C46 + 1e-16);
    const double C197 = 1.4119203048213739 * C54 * 3. * rhoA * 1.608 * C196;
    const double C198 = C63 * (C187 * 1.608 * 4.2357609144641219 * rhoA - C197);
    const double C199 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C200 = Pi * 4. * xc_math::pow(0.2195149727645171 * C199 / 0.804 + 1., 2);
    const double C201 = C200 * (C54 * C46 + 1e-16) * 2. * 2 * (C54 * C46 + 1e-16);
    const double C202 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C203 = Pi * 4. * xc_math::pow(0.2195149727645171 * C202 / 0.804 + 1., 2);
    const double C204 = C203 * (C54 * C46 + 1e-16) * 2. * 2 * (C54 * C46 + 1e-16);
    const double C205 =
        C198 / xc_math::pow(C201 * 1.608, 2) + 4.2357609144641219 * C54 / (C204 * 1.608);
    matrix.upper[2] = C60 * C181 / xc_math::pow(C184 * 1.608, 2) - C205;

    matrix.upper[3] = 0;

    matrix.upper[4] = 0;

    const double C47 = 2. * rhoB;
    const double C51 = C49 * C47;
    const double C53 = 3. * C51;
    const double C55 = xc_math::pow(C53, C48);
    const double C64 = 2.;
    const double C65 = C49 * C64;
    const double C66 = 3. * C65;
    const double C67 = C48 * xc_math::pow(C53, C48 - 1) * C66;
    const double C206 = C48 * (C48 - 1) * xc_math::pow(C53, C48 - 2) * xc_math::pow(C66, 2);
    const double C207 = rhoB * 3. * C55 * -0.705960152410687 * C55 * 4. * sigmaBb;
    const double C208 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C209 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C210 =
        (0.2195149727645171 * C209 / 0.804 + 1.) * -1.7561197821161368 * C55 * 4. * sigmaBb;
    const double C211 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C212 = (C55 * C47 + 1e-16) * 4. * C55 * 2. * (C55 * C47 + 1e-16);
    const double C213 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C214 = (C212 + C55 * xc_math::pow(2. * (C55 * C47 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C213 / 0.804 + 1., 2);
    const double C215 = (C208 * C210 / (1.608 * C211) + C214) * 4. * Pi;
    const double C216 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C217 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C218 = C216 * xc_math::pow(0.2195149727645171 * C217 / 0.804 + 1., 2) * 4. * Pi;
    const double C219 = C64 * C207 * 1.608 * C215 / xc_math::pow(1.608 * C218, 2);
    const double C220 = 3. * rhoB * -0.705960152410687 * C55 * 4. * sigmaBb;
    const double C221 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C222 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C223 = 1.608 * C221 * xc_math::pow(0.2195149727645171 * C222 / 0.804 + 1., 2);
    const double C224 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C225 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C226 = C224 * xc_math::pow(0.2195149727645171 * C225 / 0.804 + 1., 2) * rhoB * 3. *
                        C55 * -2.8238406096427479 * sigmaBb;
    const double C227 = rhoB * 3. * C55 * -0.705960152410687 * C47 * 4. * sigmaBb;
    const double C228 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C229 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C230 =
        (0.2195149727645171 * C229 / 0.804 + 1.) * -1.7561197821161368 * C55 * 4. * sigmaBb;
    const double C231 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C232 = (C55 * C47 + 1e-16) * 4. * C55 * 2. * (C55 * C47 + 1e-16);
    const double C233 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C234 = (C232 + C55 * xc_math::pow(2. * (C55 * C47 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C233 / 0.804 + 1., 2);
    const double C235 = C227 * 1.608 * (C228 * C230 / (1.608 * C231) + C234);
    const double C236 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C237 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C238 = 1.608 * C236 * xc_math::pow(0.2195149727645171 * C237 / 0.804 + 1., 2);
    const double C239 = C220 / C223 + (1.608 * C226 - C235) / xc_math::pow(C238, 2);
    const double C240 = 3. * C55 * -0.705960152410687 * C55 * 4. * sigmaBb;
    const double C241 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C242 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C243 = 1.608 * C241 * xc_math::pow(0.2195149727645171 * C242 / 0.804 + 1., 2);
    const double C244 = C219 - (C67 * C239 + C240 / C243) / (4. * Pi);
    const double C245 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C246 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C247 = C245 * xc_math::pow(0.2195149727645171 * C246 / 0.804 + 1., 2) * 4. * Pi;
    const double C248 = 3. * rhoB * -0.705960152410687 * C55 * 4. * sigmaBb;
    const double C249 = rhoB * 3. * C55 * -2.8238406096427479 * sigmaBb + C248;
    const double C250 = rhoB * 3. * C55 * -0.705960152410687 * C55 * 4. * sigmaBb;
    const double C251 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C252 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C253 =
        (0.2195149727645171 * C252 / 0.804 + 1.) * -1.7561197821161368 * C47 * 4. * sigmaBb;
    const double C254 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C255 = (C55 * C47 + 1e-16) * 4. * C47 * 2. * (C55 * C47 + 1e-16);
    const double C256 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C257 = (C255 + C47 * xc_math::pow(2. * (C55 * C47 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C256 / 0.804 + 1., 2);
    const double C258 = (C251 * C253 / (1.608 * C254) + C257) * 4. * Pi;
    const double C259 = 1.608 * C247 * C64 * C249 - C64 * C250 * 1.608 * C258;
    const double C260 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C261 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C262 = C260 * xc_math::pow(0.2195149727645171 * C261 / 0.804 + 1., 2) * 4. * Pi;
    const double C263 = 3. * rhoB * -0.705960152410687 * C47 * 4. * sigmaBb;
    const double C264 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C265 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C266 = 1.608 * C264 * xc_math::pow(0.2195149727645171 * C265 / 0.804 + 1., 2);
    const double C267 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C268 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C269 = 3. * rhoB * -0.705960152410687 * C47 * 4. * sigmaBb;
    const double C270 = C267 * xc_math::pow(0.2195149727645171 * C268 / 0.804 + 1., 2) * C269;
    const double C271 = rhoB * 3. * C55 * -0.705960152410687 * C47 * 4. * sigmaBb;
    const double C272 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C273 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C274 =
        (0.2195149727645171 * C273 / 0.804 + 1.) * -1.7561197821161368 * C47 * 4. * sigmaBb;
    const double C275 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C276 = (C55 * C47 + 1e-16) * 4. * C47 * 2. * (C55 * C47 + 1e-16);
    const double C277 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C278 = (C276 + C47 * xc_math::pow(2. * (C55 * C47 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C277 / 0.804 + 1., 2);
    const double C279 = C271 * 1.608 * (C272 * C274 / (1.608 * C275) + C278);
    const double C280 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C281 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C282 = 1.608 * C280 * xc_math::pow(0.2195149727645171 * C281 / 0.804 + 1., 2);
    const double C283 = C263 / C266 + (1.608 * C270 - C279) / xc_math::pow(C282, 2);
    const double C284 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C285 = 1.804 - 0.804 / (0.2195149727645171 * C284 / 0.804 + 1.);
    const double C286 = 3. * C55 * -0.705960152410687 * C47 * 4. * sigmaBb;
    const double C287 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C288 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C289 = 1.608 * C287 * xc_math::pow(0.2195149727645171 * C288 / 0.804 + 1., 2);
    const double C290 = (C67 * C283 + (3. * C285 + C286 / C289)) / (4. * Pi);
    const double C291 = 3. * C55 * -0.705960152410687 * C55 * 4. * sigmaBb;
    const double C292 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C293 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C294 = C292 * xc_math::pow(0.2195149727645171 * C293 / 0.804 + 1., 2) * 4. * Pi;
    const double C295 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C296 = 1.804 - 0.804 / (0.2195149727645171 * C295 / 0.804 + 1.);
    const double C297 = 3. * C55 * -0.705960152410687 * C47 * 4. * sigmaBb;
    const double C298 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C299 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C300 = 1.608 * C298 * xc_math::pow(0.2195149727645171 * C299 / 0.804 + 1., 2);
    const double C301 = C64 * C291 / (1.608 * C294) + C67 * (3. * C296 + C297 / C300) / (4. * Pi);
    const double C302 = C244 * C64 - ((C259 / xc_math::pow(1.608 * C262, 2) + C290) * C67 + C301);
    const double C303 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C304 = 1.804 - 0.804 / (0.2195149727645171 * C303 / 0.804 + 1.);
    const double C305 = rhoB * 3. * C55 * -0.705960152410687 * C47 * 4. * sigmaBb;
    const double C306 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C307 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C308 = 1.608 * C306 * xc_math::pow(0.2195149727645171 * C307 / 0.804 + 1., 2);
    const double C309 = C206 * (C304 * 3. * rhoB + C305 / C308) / (4. * Pi);
    matrix.upper[5] = C302 - C309;

    matrix.upper[6] = 0;

    matrix.upper[7] = 0;

    const double C310 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C311 = Pi * 4. * xc_math::pow(0.2195149727645171 * C310 / 0.804 + 1., 2);
    const double C312 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C313 = Pi * 4. * xc_math::pow(0.2195149727645171 * C312 / 0.804 + 1., 2);
    const double C314 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C315 =
        (0.2195149727645171 * C314 / 0.804 + 1.) * -1.7561197821161368 * C55 * 4. * sigmaBb;
    const double C316 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C317 = (C55 * C47 + 1e-16) * Pi * 4. * C315 / (1.608 * C316);
    const double C318 =
        C311 * (C55 * C47 + 1e-16) * 2. * 2 * C55 + 4. * (C313 * C55 + C317) * (C55 * C47 + 1e-16);
    const double C319 = 1.4119203048213739 * C55 * 3. * rhoB * 1.608 * C318;
    const double C320 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C321 = Pi * 4. * xc_math::pow(0.2195149727645171 * C320 / 0.804 + 1., 2);
    const double C322 = C321 * (C55 * C47 + 1e-16) * 2. * 2 * (C55 * C47 + 1e-16);
    const double C323 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C324 = Pi * 4. * xc_math::pow(0.2195149727645171 * C323 / 0.804 + 1., 2);
    const double C325 = C324 * (C55 * C47 + 1e-16) * 2. * 2 * (C55 * C47 + 1e-16);
    const double C326 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C327 = Pi * 4. * xc_math::pow(0.2195149727645171 * C326 / 0.804 + 1., 2);
    const double C328 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C329 = Pi * 4. * xc_math::pow(0.2195149727645171 * C328 / 0.804 + 1., 2);
    const double C330 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C331 =
        (0.2195149727645171 * C330 / 0.804 + 1.) * -1.7561197821161368 * C47 * 4. * sigmaBb;
    const double C332 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C333 = (C55 * C47 + 1e-16) * Pi * 4. * C331 / (1.608 * C332);
    const double C334 =
        C327 * (C55 * C47 + 1e-16) * 2. * 2 * C47 + 4. * (C329 * C47 + C333) * (C55 * C47 + 1e-16);
    const double C335 = 1.4119203048213739 * C55 * 3. * rhoB * 1.608 * C334;
    const double C336 = C67 * (C325 * 1.608 * 4.2357609144641219 * rhoB - C335);
    const double C337 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C338 = Pi * 4. * xc_math::pow(0.2195149727645171 * C337 / 0.804 + 1., 2);
    const double C339 = C338 * (C55 * C47 + 1e-16) * 2. * 2 * (C55 * C47 + 1e-16);
    const double C340 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C341 = Pi * 4. * xc_math::pow(0.2195149727645171 * C340 / 0.804 + 1., 2);
    const double C342 = C341 * (C55 * C47 + 1e-16) * 2. * 2 * (C55 * C47 + 1e-16);
    const double C343 =
        C336 / xc_math::pow(C339 * 1.608, 2) + 4.2357609144641219 * C55 / (C342 * 1.608);
    matrix.upper[8] = C64 * C319 / xc_math::pow(C322 * 1.608, 2) - C343;

    const double C344 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C345 = 3.5122395642322736 * (0.2195149727645171 * C344 / 0.804 + 1.) * 4.;
    const double C346 = C345 * Pi * 4. * rhoA * 3. * C54 * 1.4119203048213739;
    const double C347 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C348 = Pi * 4. * xc_math::pow(0.2195149727645171 * C347 / 0.804 + 1., 2);
    const double C349 = C348 * (C54 * C46 + 1e-16) * 2. * 2 * (C54 * C46 + 1e-16);
    matrix.upper[9] = C346 / (xc_math::pow(C349 * 1.608, 2) * 2. * 2);

    matrix.upper[10] = 0;

    matrix.upper[11] = 0;

    matrix.upper[12] = 0;

    matrix.upper[13] = 0;

    const double C350 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C351 = 3.5122395642322736 * (0.2195149727645171 * C350 / 0.804 + 1.) * 4.;
    const double C352 = C351 * Pi * 4. * rhoB * 3. * C55 * 1.4119203048213739;
    const double C353 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C354 = Pi * 4. * xc_math::pow(0.2195149727645171 * C353 / 0.804 + 1., 2);
    const double C355 = C354 * (C55 * C47 + 1e-16) * 2. * 2 * (C55 * C47 + 1e-16);
    matrix.upper[14] = C352 / (xc_math::pow(C355 * 1.608, 2) * 2. * 2);
}

EXCGRID_HD void PbeExchangeThirdDerivatives(double rhoA,
                                            double rhoB,
                                            double sigmaAa,
                                            double sigmaAb,
                                            double sigmaBb,
                                            PointThirdDerivativeTensor& tensor) {
    (void)sigmaAb;

    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;

    if (rhoA + rhoB < 2. * std::numeric_limits<double>::epsilon())
    {
        return;
    }

    const double C379 = 2. * rhoA;
    const double C381 = 1. / 3.;
    const double C382 = xc_math::pow(Pi, 2);
    const double C383 = C382 * C379;
    const double C385 = 3. * C383;
    const double C387 = xc_math::pow(C385, C381);
    const double C390 = 2.;
    const double C391 = C382 * C390;
    const double C392 = 3. * C391;
    const double C393 = C381 * xc_math::pow(C385, C381 - 1) * C392;
    const double C502 = C381 * (C381 - 1) * xc_math::pow(C385, C381 - 2) * xc_math::pow(C392, 2);
    const double C398 = C381 * (C381 - 1) * xc_math::pow(C385, C381 - 2) * xc_math::pow(C392, 2);
    const double C399 = rhoA * 3. * C387 * -0.705960152410687 * C387 * 4. * sigmaAa;
    const double C400 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C401 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C402 =
        (0.2195149727645171 * C401 / 0.804 + 1.) * -1.7561197821161368 * C387 * 4. * sigmaAa;
    const double C403 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C404 = (C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16);
    const double C405 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C406 = (C404 + C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C405 / 0.804 + 1., 2);
    const double C407 = (C400 * C402 / (1.608 * C403) + C406) * 4. * Pi;
    const double C408 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C409 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C410 = C408 * xc_math::pow(0.2195149727645171 * C409 / 0.804 + 1., 2) * 4. * Pi;
    const double C412 = 3. * rhoA * -0.705960152410687 * C387 * 4. * sigmaAa;
    const double C413 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C414 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C415 = 1.608 * C413 * xc_math::pow(0.2195149727645171 * C414 / 0.804 + 1., 2);
    const double C416 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C417 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C418 = C416 * xc_math::pow(0.2195149727645171 * C417 / 0.804 + 1., 2) * rhoA * 3. *
                        C387 * -2.8238406096427479 * sigmaAa;
    const double C419 = rhoA * 3. * C387 * -0.705960152410687 * C379 * 4. * sigmaAa;
    const double C420 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C421 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C422 =
        (0.2195149727645171 * C421 / 0.804 + 1.) * -1.7561197821161368 * C387 * 4. * sigmaAa;
    const double C423 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C424 = (C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16);
    const double C425 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C426 = (C424 + C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C425 / 0.804 + 1., 2);
    const double C427 = C419 * 1.608 * (C420 * C422 / (1.608 * C423) + C426);
    const double C428 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C429 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C430 = 1.608 * C428 * xc_math::pow(0.2195149727645171 * C429 / 0.804 + 1., 2);
    const double C431 = C412 / C415 + (1.608 * C418 - C427) / xc_math::pow(C430, 2);
    const double C432 = 3. * C387 * -0.705960152410687 * C387 * 4. * sigmaAa;
    const double C433 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C434 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C435 = 1.608 * C433 * xc_math::pow(0.2195149727645171 * C434 / 0.804 + 1., 2);
    const double C437 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C438 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C439 = C437 * xc_math::pow(0.2195149727645171 * C438 / 0.804 + 1., 2) * 4. * Pi;
    const double C440 = 3. * rhoA * -0.705960152410687 * C387 * 4. * sigmaAa;
    const double C441 = rhoA * 3. * C387 * -2.8238406096427479 * sigmaAa + C440;
    const double C442 = rhoA * 3. * C387 * -0.705960152410687 * C387 * 4. * sigmaAa;
    const double C443 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C444 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C445 =
        (0.2195149727645171 * C444 / 0.804 + 1.) * -1.7561197821161368 * C379 * 4. * sigmaAa;
    const double C446 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C447 = (C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16);
    const double C448 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C449 = (C447 + C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C448 / 0.804 + 1., 2);
    const double C450 = (C443 * C445 / (1.608 * C446) + C449) * 4. * Pi;
    const double C451 = 1.608 * C439 * C390 * C441 - C390 * C442 * 1.608 * C450;
    const double C452 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C453 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C454 = C452 * xc_math::pow(0.2195149727645171 * C453 / 0.804 + 1., 2) * 4. * Pi;
    const double C455 = 3. * rhoA * -0.705960152410687 * C379 * 4. * sigmaAa;
    const double C456 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C457 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C458 = 1.608 * C456 * xc_math::pow(0.2195149727645171 * C457 / 0.804 + 1., 2);
    const double C459 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C460 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C461 = 3. * rhoA * -0.705960152410687 * C379 * 4. * sigmaAa;
    const double C462 = C459 * xc_math::pow(0.2195149727645171 * C460 / 0.804 + 1., 2) * C461;
    const double C463 = rhoA * 3. * C387 * -0.705960152410687 * C379 * 4. * sigmaAa;
    const double C464 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C465 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C466 =
        (0.2195149727645171 * C465 / 0.804 + 1.) * -1.7561197821161368 * C379 * 4. * sigmaAa;
    const double C467 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C468 = (C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16);
    const double C469 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C470 = (C468 + C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C469 / 0.804 + 1., 2);
    const double C471 = C463 * 1.608 * (C464 * C466 / (1.608 * C467) + C470);
    const double C472 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C473 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C474 = 1.608 * C472 * xc_math::pow(0.2195149727645171 * C473 / 0.804 + 1., 2);
    const double C475 = C455 / C458 + (1.608 * C462 - C471) / xc_math::pow(C474, 2);
    const double C476 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C477 = 1.804 - 0.804 / (0.2195149727645171 * C476 / 0.804 + 1.);
    const double C478 = 3. * C387 * -0.705960152410687 * C379 * 4. * sigmaAa;
    const double C479 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C480 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C481 = 1.608 * C479 * xc_math::pow(0.2195149727645171 * C480 / 0.804 + 1., 2);
    const double C482 = (C393 * C475 + (3. * C477 + C478 / C481)) / (4. * Pi);
    const double C483 = 3. * C387 * -0.705960152410687 * C387 * 4. * sigmaAa;
    const double C484 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C485 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C486 = C484 * xc_math::pow(0.2195149727645171 * C485 / 0.804 + 1., 2) * 4. * Pi;
    const double C487 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C488 = 1.804 - 0.804 / (0.2195149727645171 * C487 / 0.804 + 1.);
    const double C489 = 3. * C387 * -0.705960152410687 * C379 * 4. * sigmaAa;
    const double C490 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C491 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C492 = 1.608 * C490 * xc_math::pow(0.2195149727645171 * C491 / 0.804 + 1., 2);
    const double C495 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C496 = 1.804 - 0.804 / (0.2195149727645171 * C495 / 0.804 + 1.);
    const double C497 = rhoA * 3. * C387 * -0.705960152410687 * C379 * 4. * sigmaAa;
    const double C498 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C499 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C500 = 1.608 * C498 * xc_math::pow(0.2195149727645171 * C499 / 0.804 + 1., 2);
    const double C504 = C381 * (C381 - 1) * (C381 - 2) * xc_math::pow(C385, C381 - 3) *
                        xc_math::pow(C392, 2) * C392;
    const double C505 = 3. * C387 * -0.705960152410687 * C387 * 4. * sigmaAa +
                        (rhoA * 3. * C387 * -2.8238406096427479 * sigmaAa +
                         3. * rhoA * -0.705960152410687 * C387 * 4. * sigmaAa) *
                            C393;
    const double C506 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C507 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C508 =
        C507 * -0.3854945861424534 * C387 * 4. * sigmaAa / 0.804 +
        (0.2195149727645171 * C401 / 0.804 + 1.) * -7.0244791284645472 * sigmaAa * C393;
    const double C509 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C510 =
        ((C387 * C379 + 1e-16) * 4. * (C387 * 2. * C379 + 2. * (C387 * C379 + 1e-16)) +
         C379 * 4. * C387 * 2. * (C387 * C379 + 1e-16)) *
            C393 +
        ((C387 * C379 + 1e-16) * 8. * xc_math::pow(C387, 2) +
         C387 * 4. * C387 * 2. * (C387 * C379 + 1e-16)) *
            C390;
    const double C511 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C512 = ((xc_math::pow(0.2195149727645171 * C405 / 0.804 + 1., 2) * C510 +
                          (C387 * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                           xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                              xc_math::pow(0.2195149727645171 * C405 / 0.804 + 1., 2) * C393) +
                         C387 * 4. * C387 * 2. * (C387 * C379 + 1e-16) *
                             xc_math::pow(0.2195149727645171 * C405 / 0.804 + 1., 2) * C390) +
                        C511 * (C404 + C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            0.4390299455290342 * (0.2195149727645171 * C405 / 0.804 + 1.) / 0.804;
    const double C513 = ((C506 * 4. * Pi * C402 + C508 * 4. * Pi * C400) / (1.608 * C403) +
                         C509 * -4. * Pi * 1.608 * C400 * C402 / xc_math::pow(1.608 * C403, 2)) +
                        4. * Pi * C512;
    const double C514 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C515 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C516 = xc_math::pow(0.2195149727645171 * C409 / 0.804 + 1., 2) * 4. * Pi * C514 +
                        C515 * 4. * Pi * C408 * 0.4390299455290342 *
                            (0.2195149727645171 * C409 / 0.804 + 1.) / 0.804;
    const double C517 =
        (C505 * C390 * 1.608 * C407 + C513 * 1.608 * C390 * C399) / xc_math::pow(1.608 * C410, 2) -
        C516 * C390 * C399 * 1.608 * C407 * 5.171328 * C410 / xc_math::pow(1.608 * C410, 4);
    const double C518 = -2.1178804572320609 * C387 * 4. * sigmaAa +
                        3. * rhoA * -2.8238406096427479 * sigmaAa * C393;
    const double C519 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C520 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C521 =
        1.608 * xc_math::pow(0.2195149727645171 * C414 / 0.804 + 1., 2) * C519 +
        C520 * 1.608 * C413 * 0.4390299455290342 * (0.2195149727645171 * C414 / 0.804 + 1.) / 0.804;
    const double C522 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C523 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C524 =
        ((C416 * xc_math::pow(0.2195149727645171 * C417 / 0.804 + 1., 2) * 3. * C387 *
              -2.8238406096427479 * sigmaAa +
          xc_math::pow(0.2195149727645171 * C417 / 0.804 + 1., 2) * rhoA * 3. * C387 *
              -2.8238406096427479 * sigmaAa * C522) +
         C523 * rhoA * 3. * C387 * -2.8238406096427479 * sigmaAa * C416 * 0.4390299455290342 *
             (0.2195149727645171 * C417 / 0.804 + 1.) / 0.804) +
        C416 * xc_math::pow(0.2195149727645171 * C417 / 0.804 + 1., 2) * 3. * rhoA *
            -2.8238406096427479 * sigmaAa * C393;
    const double C525 = (3. * C387 * -0.705960152410687 * C379 * 4. * sigmaAa +
                         3. * rhoA * -0.705960152410687 * C379 * 4. * sigmaAa * C393) +
                        rhoA * 3. * C387 * -2.8238406096427479 * sigmaAa * C390;
    const double C526 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C527 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C528 =
        C527 * -0.3854945861424534 * C387 * 4. * sigmaAa / 0.804 +
        (0.2195149727645171 * C421 / 0.804 + 1.) * -7.0244791284645472 * sigmaAa * C393;
    const double C529 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C530 =
        ((C387 * C379 + 1e-16) * 4. * (C387 * 2. * C379 + 2. * (C387 * C379 + 1e-16)) +
         C379 * 4. * C387 * 2. * (C387 * C379 + 1e-16)) *
            C393 +
        ((C387 * C379 + 1e-16) * 8. * xc_math::pow(C387, 2) +
         C387 * 4. * C387 * 2. * (C387 * C379 + 1e-16)) *
            C390;
    const double C531 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C532 = ((xc_math::pow(0.2195149727645171 * C425 / 0.804 + 1., 2) * C530 +
                          (C387 * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                           xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                              xc_math::pow(0.2195149727645171 * C425 / 0.804 + 1., 2) * C393) +
                         C387 * 4. * C387 * 2. * (C387 * C379 + 1e-16) *
                             xc_math::pow(0.2195149727645171 * C425 / 0.804 + 1., 2) * C390) +
                        C531 * (C424 + C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            0.4390299455290342 * (0.2195149727645171 * C425 / 0.804 + 1.) / 0.804;
    const double C533 = (((1.608 * (C420 * C422 / (1.608 * C423) + C426) * C525 +
                           C526 * C419 * 1.608 * C422 / (1.608 * C423)) +
                          C528 * C419 * 1.608 * C420 / (1.608 * C423)) +
                         C529 * C419 * -2.585664 * C420 * C422 / xc_math::pow(1.608 * C423, 2)) +
                        1.608 * C419 * C532;
    const double C534 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C535 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C536 =
        1.608 * xc_math::pow(0.2195149727645171 * C429 / 0.804 + 1., 2) * C534 +
        C535 * 1.608 * C428 * 0.4390299455290342 * (0.2195149727645171 * C429 / 0.804 + 1.) / 0.804;
    const double C537 = (((C518 / C415 - C521 * C412 / xc_math::pow(C415, 2)) +
                          1.608 * C524 / xc_math::pow(C430, 2)) -
                         C533 / xc_math::pow(C430, 2)) -
                        C536 * (1.608 * C418 - C427) * 2 * C430 / xc_math::pow(C430, 4);
    const double C538 =
        3. * (C387 * -2.8238406096427479 * sigmaAa - 0.705960152410687 * C387 * 4. * sigmaAa) *
        C393;
    const double C539 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C540 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C541 =
        1.608 * xc_math::pow(0.2195149727645171 * C434 / 0.804 + 1., 2) * C539 +
        C540 * 1.608 * C433 * 0.4390299455290342 * (0.2195149727645171 * C434 / 0.804 + 1.) / 0.804;
    const double C542 =
        (((C517 - C502 * C431 / (4. * Pi)) - C537 * C393 / (4. * Pi)) - C538 / (C435 * 4. * Pi)) +
        C541 * C432 / (xc_math::pow(C435, 2) * 4. * Pi);
    const double C543 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C544 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C545 = xc_math::pow(0.2195149727645171 * C438 / 0.804 + 1., 2) * 4. * Pi * C543 +
                        C544 * 4. * Pi * C437 * 0.4390299455290342 *
                            (0.2195149727645171 * C438 / 0.804 + 1.) / 0.804;
    const double C546 = -2.1178804572320609 * C387 * 4. * sigmaAa +
                        3. * rhoA * -2.8238406096427479 * sigmaAa * C393;
    const double C547 = (3. * C387 * -2.8238406096427479 * sigmaAa +
                         3. * rhoA * -2.8238406096427479 * sigmaAa * C393) +
                        C546;
    const double C548 = 3. * C387 * -0.705960152410687 * C387 * 4. * sigmaAa +
                        (rhoA * 3. * C387 * -2.8238406096427479 * sigmaAa +
                         3. * rhoA * -0.705960152410687 * C387 * 4. * sigmaAa) *
                            C393;
    const double C549 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C550 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C551 =
        C550 * -0.3854945861424534 * C379 * 4. * sigmaAa / 0.804 +
        (0.2195149727645171 * C444 / 0.804 + 1.) * -7.0244791284645472 * sigmaAa * C390;
    const double C552 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C553 =
        ((C387 * C379 + 1e-16) * 8. * xc_math::pow(C379, 2) +
         C379 * 4. * C379 * 2. * (C387 * C379 + 1e-16)) *
            C393 +
        ((C387 * C379 + 1e-16) * 4. * (C379 * 2. * C387 + 2. * (C387 * C379 + 1e-16)) +
         C387 * 4. * C379 * 2. * (C387 * C379 + 1e-16)) *
            C390;
    const double C554 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C555 = ((xc_math::pow(0.2195149727645171 * C448 / 0.804 + 1., 2) * C553 +
                          (C379 * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                           xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                              xc_math::pow(0.2195149727645171 * C448 / 0.804 + 1., 2) * C390) +
                         C379 * 4. * C379 * 2. * (C387 * C379 + 1e-16) *
                             xc_math::pow(0.2195149727645171 * C448 / 0.804 + 1., 2) * C393) +
                        C554 * (C447 + C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            0.4390299455290342 * (0.2195149727645171 * C448 / 0.804 + 1.) / 0.804;
    const double C556 = ((C549 * 4. * Pi * C445 + C551 * 4. * Pi * C443) / (1.608 * C446) +
                         C552 * -4. * Pi * 1.608 * C443 * C445 / xc_math::pow(1.608 * C446, 2)) +
                        4. * Pi * C555;
    const double C557 =
        ((1.608 * C390 * C441 * C545 + 1.608 * C439 * C390 * C547) - C390 * 1.608 * C450 * C548) -
        1.608 * C390 * C442 * C556;
    const double C558 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C559 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C560 = xc_math::pow(0.2195149727645171 * C453 / 0.804 + 1., 2) * 4. * Pi * C558 +
                        C559 * 4. * Pi * C452 * 0.4390299455290342 *
                            (0.2195149727645171 * C453 / 0.804 + 1.) / 0.804;
    const double C561 = -2.1178804572320609 * C379 * 4. * sigmaAa +
                        3. * rhoA * -2.8238406096427479 * sigmaAa * C390;
    const double C562 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C563 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C564 =
        1.608 * xc_math::pow(0.2195149727645171 * C457 / 0.804 + 1., 2) * C562 +
        C563 * 1.608 * C456 * 0.4390299455290342 * (0.2195149727645171 * C457 / 0.804 + 1.) / 0.804;
    const double C565 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C566 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C567 = -2.1178804572320609 * C379 * 4. * sigmaAa +
                        3. * rhoA * -2.8238406096427479 * sigmaAa * C390;
    const double C568 = (xc_math::pow(0.2195149727645171 * C460 / 0.804 + 1., 2) * C461 * C565 +
                         C566 * C461 * C459 * 0.4390299455290342 *
                             (0.2195149727645171 * C460 / 0.804 + 1.) / 0.804) +
                        C459 * xc_math::pow(0.2195149727645171 * C460 / 0.804 + 1., 2) * C567;
    const double C569 = (3. * C387 * -0.705960152410687 * C379 * 4. * sigmaAa +
                         3. * rhoA * -0.705960152410687 * C379 * 4. * sigmaAa * C393) +
                        rhoA * 3. * C387 * -2.8238406096427479 * sigmaAa * C390;
    const double C570 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C571 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C572 =
        C571 * -0.3854945861424534 * C379 * 4. * sigmaAa / 0.804 +
        (0.2195149727645171 * C465 / 0.804 + 1.) * -7.0244791284645472 * sigmaAa * C390;
    const double C573 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C574 =
        ((C387 * C379 + 1e-16) * 8. * xc_math::pow(C379, 2) +
         C379 * 4. * C379 * 2. * (C387 * C379 + 1e-16)) *
            C393 +
        ((C387 * C379 + 1e-16) * 4. * (C379 * 2. * C387 + 2. * (C387 * C379 + 1e-16)) +
         C387 * 4. * C379 * 2. * (C387 * C379 + 1e-16)) *
            C390;
    const double C575 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C576 = ((xc_math::pow(0.2195149727645171 * C469 / 0.804 + 1., 2) * C574 +
                          (C379 * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                           xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                              xc_math::pow(0.2195149727645171 * C469 / 0.804 + 1., 2) * C390) +
                         C379 * 4. * C379 * 2. * (C387 * C379 + 1e-16) *
                             xc_math::pow(0.2195149727645171 * C469 / 0.804 + 1., 2) * C393) +
                        C575 * (C468 + C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            0.4390299455290342 * (0.2195149727645171 * C469 / 0.804 + 1.) / 0.804;
    const double C577 = (((1.608 * (C464 * C466 / (1.608 * C467) + C470) * C569 +
                           C570 * C463 * 1.608 * C466 / (1.608 * C467)) +
                          C572 * C463 * 1.608 * C464 / (1.608 * C467)) +
                         C573 * C463 * -2.585664 * C464 * C466 / xc_math::pow(1.608 * C467, 2)) +
                        1.608 * C463 * C576;
    const double C578 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C579 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C580 =
        1.608 * xc_math::pow(0.2195149727645171 * C473 / 0.804 + 1., 2) * C578 +
        C579 * 1.608 * C472 * 0.4390299455290342 * (0.2195149727645171 * C473 / 0.804 + 1.) / 0.804;
    const double C581 = (((C561 / C458 - C564 * C455 / xc_math::pow(C458, 2)) +
                          1.608 * C568 / xc_math::pow(C474, 2)) -
                         C577 / xc_math::pow(C474, 2)) -
                        C580 * (1.608 * C462 - C471) * 2 * C474 / xc_math::pow(C474, 4);
    const double C582 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C583 = 0.1764900381026717 * C582 /
                        (0.804 * xc_math::pow(0.2195149727645171 * C476 / 0.804 + 1., 2));
    const double C584 = -2.1178804572320609 * C379 * 4. * sigmaAa * C393 +
                        3. * C387 * -2.8238406096427479 * sigmaAa * C390;
    const double C585 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C586 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C587 =
        1.608 * xc_math::pow(0.2195149727645171 * C480 / 0.804 + 1., 2) * C585 +
        C586 * 1.608 * C479 * 0.4390299455290342 * (0.2195149727645171 * C480 / 0.804 + 1.) / 0.804;
    const double C588 =
        (((C502 * C475 + C581 * C393) + 3. * C583) / (4. * Pi) + C584 / (C481 * 4. * Pi)) -
        C587 * C478 / (xc_math::pow(C481, 2) * 4. * Pi);
    const double C589 =
        3. * (C387 * -2.8238406096427479 * sigmaAa - 0.705960152410687 * C387 * 4. * sigmaAa) *
        C393;
    const double C590 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C591 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C592 = xc_math::pow(0.2195149727645171 * C485 / 0.804 + 1., 2) * 4. * Pi * C590 +
                        C591 * 4. * Pi * C484 * 0.4390299455290342 *
                            (0.2195149727645171 * C485 / 0.804 + 1.) / 0.804;
    const double C593 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C594 = 0.1764900381026717 * C593 /
                        (0.804 * xc_math::pow(0.2195149727645171 * C487 / 0.804 + 1., 2));
    const double C595 = -2.1178804572320609 * C379 * 4. * sigmaAa * C393 +
                        3. * C387 * -2.8238406096427479 * sigmaAa * C390;
    const double C596 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C597 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C598 =
        1.608 * xc_math::pow(0.2195149727645171 * C491 / 0.804 + 1., 2) * C596 +
        C597 * 1.608 * C490 * 0.4390299455290342 * (0.2195149727645171 * C491 / 0.804 + 1.) / 0.804;
    const double C599 = ((C502 * (3. * C488 + C489 / C492) + C594 * 3. * C393) / (4. * Pi) +
                         C595 * C393 / (C492 * 4. * Pi)) -
                        C598 * C393 * C489 / (xc_math::pow(C492, 2) * 4. * Pi);
    const double C600 = (((((C557 * C393 / xc_math::pow(1.608 * C454, 2) -
                             C560 * C393 * C451 * 5.171328 * C454 / xc_math::pow(1.608 * C454, 4)) +
                            C393 * C588) +
                           (C451 / xc_math::pow(1.608 * C454, 2) + C482) * C502) +
                          C589 * C390 / (1.608 * C486)) -
                         C592 * 1.608 * C390 * C483 / xc_math::pow(1.608 * C486, 2)) +
                        C599;
    const double C601 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C602 = 0.1764900381026717 * C601 /
                        (0.804 * xc_math::pow(0.2195149727645171 * C495 / 0.804 + 1., 2));
    const double C603 = (3. * C387 * -0.705960152410687 * C379 * 4. * sigmaAa +
                         3. * rhoA * -0.705960152410687 * C379 * 4. * sigmaAa * C393) +
                        rhoA * 3. * C387 * -2.8238406096427479 * sigmaAa * C390;
    const double C604 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C605 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C606 =
        1.608 * xc_math::pow(0.2195149727645171 * C499 / 0.804 + 1., 2) * C604 +
        C605 * 1.608 * C498 * 0.4390299455290342 * (0.2195149727645171 * C499 / 0.804 + 1.) / 0.804;
    const double C607 =
        (((C398 * 3. * C496 + C504 * (C496 * 3. * rhoA + C497 / C500)) + C602 * C398 * 3. * rhoA) /
             (4. * Pi) +
         C603 * C398 / (C500 * 4. * Pi)) -
        C606 * C398 * C497 / (xc_math::pow(C500, 2) * 4. * Pi);
    tensor.upper[0] = (C390 * C542 - C600) - C607;

    tensor.upper[1] = 0;

    const double C642 = C381 * (C381 - 1) * xc_math::pow(C385, C381 - 2) * xc_math::pow(C392, 2);
    const double C608 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C609 = Pi * 4. * xc_math::pow(0.2195149727645171 * C608 / 0.804 + 1., 2);
    const double C610 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C611 = Pi * 4. * xc_math::pow(0.2195149727645171 * C610 / 0.804 + 1., 2);
    const double C612 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C613 =
        (0.2195149727645171 * C612 / 0.804 + 1.) * -1.7561197821161368 * C387 * 4. * sigmaAa;
    const double C614 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C615 = (C387 * C379 + 1e-16) * Pi * 4. * C613 / (1.608 * C614);
    const double C616 = C609 * (C387 * C379 + 1e-16) * 2. * 2 * C387 +
                        4. * (C611 * C387 + C615) * (C387 * C379 + 1e-16);
    const double C617 = 1.4119203048213739 * C387 * 3. * rhoA * 1.608 * C616;
    const double C618 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C619 = Pi * 4. * xc_math::pow(0.2195149727645171 * C618 / 0.804 + 1., 2);
    const double C620 = C619 * (C387 * C379 + 1e-16) * 2. * 2 * (C387 * C379 + 1e-16);
    const double C621 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C622 = Pi * 4. * xc_math::pow(0.2195149727645171 * C621 / 0.804 + 1., 2);
    const double C623 = C622 * (C387 * C379 + 1e-16) * 2. * 2 * (C387 * C379 + 1e-16);
    const double C624 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C625 = Pi * 4. * xc_math::pow(0.2195149727645171 * C624 / 0.804 + 1., 2);
    const double C626 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C627 = Pi * 4. * xc_math::pow(0.2195149727645171 * C626 / 0.804 + 1., 2);
    const double C628 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C629 =
        (0.2195149727645171 * C628 / 0.804 + 1.) * -1.7561197821161368 * C379 * 4. * sigmaAa;
    const double C630 = (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2);
    const double C631 = (C387 * C379 + 1e-16) * Pi * 4. * C629 / (1.608 * C630);
    const double C632 = C625 * (C387 * C379 + 1e-16) * 2. * 2 * C379 +
                        4. * (C627 * C379 + C631) * (C387 * C379 + 1e-16);
    const double C633 = 1.4119203048213739 * C387 * 3. * rhoA * 1.608 * C632;
    const double C634 = C393 * (C623 * 1.608 * 4.2357609144641219 * rhoA - C633);
    const double C635 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C636 = Pi * 4. * xc_math::pow(0.2195149727645171 * C635 / 0.804 + 1., 2);
    const double C637 = C636 * (C387 * C379 + 1e-16) * 2. * 2 * (C387 * C379 + 1e-16);
    const double C638 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C639 = Pi * 4. * xc_math::pow(0.2195149727645171 * C638 / 0.804 + 1., 2);
    const double C640 = C639 * (C387 * C379 + 1e-16) * 2. * 2 * (C387 * C379 + 1e-16);
    const double C643 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C644 =
        C643 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C608 / 0.804 + 1.) / 0.804;
    const double C645 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C646 =
        C645 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C610 / 0.804 + 1.) / 0.804;
    const double C647 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C648 =
        C647 * -0.3854945861424534 * C387 * 4. * sigmaAa / 0.804 +
        (0.2195149727645171 * C612 / 0.804 + 1.) * -7.0244791284645472 * sigmaAa * C393;
    const double C649 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C650 =
        ((C393 * C379 * Pi * 4. * C613 + C390 * C387 * Pi * 4. * C613) +
         C648 * (C387 * C379 + 1e-16) * 4. * Pi) /
            (1.608 * C614) -
        C649 * 1.608 * (C387 * C379 + 1e-16) * Pi * 4. * C613 / xc_math::pow(1.608 * C614, 2);
    const double C651 =
        (((4. * (C387 * C379 + 1e-16) * C387 * C644 +
           ((4 * C609 * (C387 * C379 + 1e-16) + 4. * C609 * C379 * C387) +
            4. * ((C611 * C387 + C615) * C379 + C611 * (C387 * C379 + 1e-16))) *
               C393) +
          (4. * C609 * xc_math::pow(C387, 2) + 4. * (C611 * C387 + C615) * C387) * C390) +
         4. * C387 * (C387 * C379 + 1e-16) * C646) +
        4. * (C387 * C379 + 1e-16) * C650;
    const double C652 = (4.2357609144641219 * C387 * 1.608 * C616 +
                         4.2357609144641219 * rhoA * 1.608 * C616 * C393) +
                        1.608 * 1.4119203048213739 * C387 * 3. * rhoA * C651;
    const double C653 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C654 =
        C653 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C618 / 0.804 + 1.) / 0.804;
    const double C655 =
        (4. * xc_math::pow(C387 * C379 + 1e-16, 2) * C654 +
         (C619 * (C387 * C379 + 1e-16) * 2. * 2 * C379 + 4. * C619 * C379 * (C387 * C379 + 1e-16)) *
             C393) +
        (C619 * (C387 * C379 + 1e-16) * 2. * 2 * C387 + 4. * C619 * C387 * (C387 * C379 + 1e-16)) *
            C390;
    const double C656 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C657 =
        C656 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C621 / 0.804 + 1.) / 0.804;
    const double C658 =
        (4. * xc_math::pow(C387 * C379 + 1e-16, 2) * C657 +
         (C622 * (C387 * C379 + 1e-16) * 2. * 2 * C379 + 4. * C622 * C379 * (C387 * C379 + 1e-16)) *
             C393) +
        (C622 * (C387 * C379 + 1e-16) * 2. * 2 * C387 + 4. * C622 * C387 * (C387 * C379 + 1e-16)) *
            C390;
    const double C659 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C660 =
        C659 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C624 / 0.804 + 1.) / 0.804;
    const double C661 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C662 =
        C661 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C626 / 0.804 + 1.) / 0.804;
    const double C663 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C664 =
        C663 * -0.3854945861424534 * C379 * 4. * sigmaAa / 0.804 +
        (0.2195149727645171 * C628 / 0.804 + 1.) * -7.0244791284645472 * sigmaAa * C390;
    const double C665 = ((C387 * C379 + 1e-16) * 4. * C379 * 2. * (C387 * C379 + 1e-16) +
                         C379 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C393 +
                        ((C387 * C379 + 1e-16) * 4. * C387 * 2. * (C387 * C379 + 1e-16) +
                         C387 * xc_math::pow(2. * (C387 * C379 + 1e-16), 2)) *
                            C390;
    const double C666 =
        ((C393 * C379 * Pi * 4. * C629 + C390 * C387 * Pi * 4. * C629) +
         C664 * (C387 * C379 + 1e-16) * 4. * Pi) /
            (1.608 * C630) -
        C665 * 1.608 * (C387 * C379 + 1e-16) * Pi * 4. * C629 / xc_math::pow(1.608 * C630, 2);
    const double C667 =
        (((4. * (C387 * C379 + 1e-16) * C379 * C660 +
           (4. * C625 * xc_math::pow(C379, 2) + 4. * (C627 * C379 + C631) * C379) * C393) +
          ((4 * C625 * (C387 * C379 + 1e-16) + 4. * C625 * C387 * C379) +
           4. * ((C627 * C379 + C631) * C387 + C627 * (C387 * C379 + 1e-16))) *
              C390) +
         4. * C379 * (C387 * C379 + 1e-16) * C662) +
        4. * (C387 * C379 + 1e-16) * C666;
    const double C668 = (4.2357609144641219 * C387 * 1.608 * C632 +
                         4.2357609144641219 * rhoA * 1.608 * C632 * C393) +
                        1.608 * 1.4119203048213739 * C387 * 3. * rhoA * C667;
    const double C669 = ((C393 * 6.8111035504583081 * C623 +
                          (C623 * 1.608 * 4.2357609144641219 * rhoA - C633) * C642) +
                         C393 * 6.8111035504583081 * rhoA * C658) -
                        C393 * C668;
    const double C670 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C671 =
        C670 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C635 / 0.804 + 1.) / 0.804;
    const double C672 =
        (4. * xc_math::pow(C387 * C379 + 1e-16, 2) * C671 +
         (C636 * (C387 * C379 + 1e-16) * 2. * 2 * C379 + 4. * C636 * C379 * (C387 * C379 + 1e-16)) *
             C393) +
        (C636 * (C387 * C379 + 1e-16) * 2. * 2 * C387 + 4. * C636 * C387 * (C387 * C379 + 1e-16)) *
            C390;
    const double C673 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C674 =
        C673 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C638 / 0.804 + 1.) / 0.804;
    const double C675 =
        (4. * xc_math::pow(C387 * C379 + 1e-16, 2) * C674 +
         (C639 * (C387 * C379 + 1e-16) * 2. * 2 * C379 + 4. * C639 * C379 * (C387 * C379 + 1e-16)) *
             C393) +
        (C639 * (C387 * C379 + 1e-16) * 2. * 2 * C387 + 4. * C639 * C387 * (C387 * C379 + 1e-16)) *
            C390;
    const double C676 = ((C669 / xc_math::pow(C637 * 1.608, 2) -
                          C672 * C634 * 5.171328 * C637 / xc_math::pow(C637 * 1.608, 4)) +
                         4.2357609144641219 * C393 / (C640 * 1.608)) -
                        C675 * 6.8111035504583081 * C387 / xc_math::pow(C640 * 1.608, 2);
    tensor.upper[4] = (C652 * C390 / xc_math::pow(C620 * 1.608, 2) -
                       C655 * C390 * C617 * 5.171328 * C620 / xc_math::pow(C620 * 1.608, 4)) -
                      C676;

    tensor.upper[10] = 0;

    tensor.upper[20] = 0;

    tensor.upper[2] = 0;

    tensor.upper[5] = 0;

    tensor.upper[11] = 0;

    tensor.upper[21] = 0;

    const double C680 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C681 = 3.5122395642322736 * (0.2195149727645171 * C680 / 0.804 + 1.) * 4.;
    const double C682 = C681 * Pi * 4. * rhoA * 3. * C387 * 1.4119203048213739;
    const double C683 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C387 * C379 + 1e-16)), 2);
    const double C684 = Pi * 4. * xc_math::pow(0.2195149727645171 * C683 / 0.804 + 1., 2);
    const double C685 = C684 * (C387 * C379 + 1e-16) * 2. * 2 * (C387 * C379 + 1e-16);
    const double C686 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C687 = 3.0839566891396277 * C686 / 0.804;
    const double C688 =
        (0.1694304365785648e2 * C681 * Pi * C387 + 0.1694304365785648e2 * Pi * rhoA * C387 * C687) +
        4.2357609144641219 * C681 * Pi * 4. * rhoA * C393;
    const double C689 = (C393 * -4. * C379 * 4. * sigmaAa + C390 * -4. * C387 * 4. * sigmaAa) /
                        (2. * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2));
    const double C690 =
        C689 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C683 / 0.804 + 1.) / 0.804;
    const double C691 =
        (4. * xc_math::pow(C387 * C379 + 1e-16, 2) * C690 +
         (C684 * (C387 * C379 + 1e-16) * 2. * 2 * C379 + 4. * C684 * C379 * (C387 * C379 + 1e-16)) *
             C393) +
        (C684 * (C387 * C379 + 1e-16) * 2. * 2 * C387 + 4. * C684 * C387 * (C387 * C379 + 1e-16)) *
            C390;
    tensor.upper[7] =
        C688 / (xc_math::pow(C685 * 1.608, 2) * 2. * 2) -
        C691 * C682 * 0.20685312e2 * C685 / xc_math::pow(xc_math::pow(C685 * 1.608, 2) * 2. * 2, 2);

    tensor.upper[13] = 0;

    tensor.upper[23] = 0;

    tensor.upper[16] = 0;

    tensor.upper[26] = 0;

    tensor.upper[30] = 0;

    const double C380 = 2. * rhoB;
    const double C384 = C382 * C380;
    const double C386 = 3. * C384;
    const double C388 = xc_math::pow(C386, C381);
    const double C394 = 2.;
    const double C395 = C382 * C394;
    const double C396 = 3. * C395;
    const double C397 = C381 * xc_math::pow(C386, C381 - 1) * C396;
    const double C802 = C381 * (C381 - 1) * xc_math::pow(C386, C381 - 2) * xc_math::pow(C396, 2);
    const double C698 = C381 * (C381 - 1) * xc_math::pow(C386, C381 - 2) * xc_math::pow(C396, 2);
    const double C699 = rhoB * 3. * C388 * -0.705960152410687 * C388 * 4. * sigmaBb;
    const double C700 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C701 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C702 =
        (0.2195149727645171 * C701 / 0.804 + 1.) * -1.7561197821161368 * C388 * 4. * sigmaBb;
    const double C703 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C704 = (C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16);
    const double C705 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C706 = (C704 + C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C705 / 0.804 + 1., 2);
    const double C707 = (C700 * C702 / (1.608 * C703) + C706) * 4. * Pi;
    const double C708 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C709 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C710 = C708 * xc_math::pow(0.2195149727645171 * C709 / 0.804 + 1., 2) * 4. * Pi;
    const double C712 = 3. * rhoB * -0.705960152410687 * C388 * 4. * sigmaBb;
    const double C713 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C714 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C715 = 1.608 * C713 * xc_math::pow(0.2195149727645171 * C714 / 0.804 + 1., 2);
    const double C716 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C717 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C718 = C716 * xc_math::pow(0.2195149727645171 * C717 / 0.804 + 1., 2) * rhoB * 3. *
                        C388 * -2.8238406096427479 * sigmaBb;
    const double C719 = rhoB * 3. * C388 * -0.705960152410687 * C380 * 4. * sigmaBb;
    const double C720 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C721 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C722 =
        (0.2195149727645171 * C721 / 0.804 + 1.) * -1.7561197821161368 * C388 * 4. * sigmaBb;
    const double C723 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C724 = (C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16);
    const double C725 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C726 = (C724 + C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C725 / 0.804 + 1., 2);
    const double C727 = C719 * 1.608 * (C720 * C722 / (1.608 * C723) + C726);
    const double C728 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C729 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C730 = 1.608 * C728 * xc_math::pow(0.2195149727645171 * C729 / 0.804 + 1., 2);
    const double C731 = C712 / C715 + (1.608 * C718 - C727) / xc_math::pow(C730, 2);
    const double C732 = 3. * C388 * -0.705960152410687 * C388 * 4. * sigmaBb;
    const double C733 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C734 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C735 = 1.608 * C733 * xc_math::pow(0.2195149727645171 * C734 / 0.804 + 1., 2);
    const double C737 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C738 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C739 = C737 * xc_math::pow(0.2195149727645171 * C738 / 0.804 + 1., 2) * 4. * Pi;
    const double C740 = 3. * rhoB * -0.705960152410687 * C388 * 4. * sigmaBb;
    const double C741 = rhoB * 3. * C388 * -2.8238406096427479 * sigmaBb + C740;
    const double C742 = rhoB * 3. * C388 * -0.705960152410687 * C388 * 4. * sigmaBb;
    const double C743 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C744 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C745 =
        (0.2195149727645171 * C744 / 0.804 + 1.) * -1.7561197821161368 * C380 * 4. * sigmaBb;
    const double C746 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C747 = (C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16);
    const double C748 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C749 = (C747 + C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C748 / 0.804 + 1., 2);
    const double C750 = (C743 * C745 / (1.608 * C746) + C749) * 4. * Pi;
    const double C751 = 1.608 * C739 * C394 * C741 - C394 * C742 * 1.608 * C750;
    const double C752 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C753 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C754 = C752 * xc_math::pow(0.2195149727645171 * C753 / 0.804 + 1., 2) * 4. * Pi;
    const double C755 = 3. * rhoB * -0.705960152410687 * C380 * 4. * sigmaBb;
    const double C756 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C757 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C758 = 1.608 * C756 * xc_math::pow(0.2195149727645171 * C757 / 0.804 + 1., 2);
    const double C759 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C760 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C761 = 3. * rhoB * -0.705960152410687 * C380 * 4. * sigmaBb;
    const double C762 = C759 * xc_math::pow(0.2195149727645171 * C760 / 0.804 + 1., 2) * C761;
    const double C763 = rhoB * 3. * C388 * -0.705960152410687 * C380 * 4. * sigmaBb;
    const double C764 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C765 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C766 =
        (0.2195149727645171 * C765 / 0.804 + 1.) * -1.7561197821161368 * C380 * 4. * sigmaBb;
    const double C767 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C768 = (C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16);
    const double C769 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C770 = (C768 + C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C769 / 0.804 + 1., 2);
    const double C771 = C763 * 1.608 * (C764 * C766 / (1.608 * C767) + C770);
    const double C772 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C773 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C774 = 1.608 * C772 * xc_math::pow(0.2195149727645171 * C773 / 0.804 + 1., 2);
    const double C775 = C755 / C758 + (1.608 * C762 - C771) / xc_math::pow(C774, 2);
    const double C776 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C777 = 1.804 - 0.804 / (0.2195149727645171 * C776 / 0.804 + 1.);
    const double C778 = 3. * C388 * -0.705960152410687 * C380 * 4. * sigmaBb;
    const double C779 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C780 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C781 = 1.608 * C779 * xc_math::pow(0.2195149727645171 * C780 / 0.804 + 1., 2);
    const double C782 = (C397 * C775 + (3. * C777 + C778 / C781)) / (4. * Pi);
    const double C783 = 3. * C388 * -0.705960152410687 * C388 * 4. * sigmaBb;
    const double C784 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C785 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C786 = C784 * xc_math::pow(0.2195149727645171 * C785 / 0.804 + 1., 2) * 4. * Pi;
    const double C787 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C788 = 1.804 - 0.804 / (0.2195149727645171 * C787 / 0.804 + 1.);
    const double C789 = 3. * C388 * -0.705960152410687 * C380 * 4. * sigmaBb;
    const double C790 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C791 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C792 = 1.608 * C790 * xc_math::pow(0.2195149727645171 * C791 / 0.804 + 1., 2);
    const double C795 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C796 = 1.804 - 0.804 / (0.2195149727645171 * C795 / 0.804 + 1.);
    const double C797 = rhoB * 3. * C388 * -0.705960152410687 * C380 * 4. * sigmaBb;
    const double C798 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C799 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C800 = 1.608 * C798 * xc_math::pow(0.2195149727645171 * C799 / 0.804 + 1., 2);
    const double C804 = C381 * (C381 - 1) * (C381 - 2) * xc_math::pow(C386, C381 - 3) *
                        xc_math::pow(C396, 2) * C396;
    const double C805 = 3. * C388 * -0.705960152410687 * C388 * 4. * sigmaBb +
                        (rhoB * 3. * C388 * -2.8238406096427479 * sigmaBb +
                         3. * rhoB * -0.705960152410687 * C388 * 4. * sigmaBb) *
                            C397;
    const double C806 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C807 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C808 =
        C807 * -0.3854945861424534 * C388 * 4. * sigmaBb / 0.804 +
        (0.2195149727645171 * C701 / 0.804 + 1.) * -7.0244791284645472 * sigmaBb * C397;
    const double C809 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C810 =
        ((C388 * C380 + 1e-16) * 4. * (C388 * 2. * C380 + 2. * (C388 * C380 + 1e-16)) +
         C380 * 4. * C388 * 2. * (C388 * C380 + 1e-16)) *
            C397 +
        ((C388 * C380 + 1e-16) * 8. * xc_math::pow(C388, 2) +
         C388 * 4. * C388 * 2. * (C388 * C380 + 1e-16)) *
            C394;
    const double C811 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C812 = ((xc_math::pow(0.2195149727645171 * C705 / 0.804 + 1., 2) * C810 +
                          (C388 * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                           xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                              xc_math::pow(0.2195149727645171 * C705 / 0.804 + 1., 2) * C397) +
                         C388 * 4. * C388 * 2. * (C388 * C380 + 1e-16) *
                             xc_math::pow(0.2195149727645171 * C705 / 0.804 + 1., 2) * C394) +
                        C811 * (C704 + C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            0.4390299455290342 * (0.2195149727645171 * C705 / 0.804 + 1.) / 0.804;
    const double C813 = ((C806 * 4. * Pi * C702 + C808 * 4. * Pi * C700) / (1.608 * C703) +
                         C809 * -4. * Pi * 1.608 * C700 * C702 / xc_math::pow(1.608 * C703, 2)) +
                        4. * Pi * C812;
    const double C814 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C815 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C816 = xc_math::pow(0.2195149727645171 * C709 / 0.804 + 1., 2) * 4. * Pi * C814 +
                        C815 * 4. * Pi * C708 * 0.4390299455290342 *
                            (0.2195149727645171 * C709 / 0.804 + 1.) / 0.804;
    const double C817 =
        (C805 * C394 * 1.608 * C707 + C813 * 1.608 * C394 * C699) / xc_math::pow(1.608 * C710, 2) -
        C816 * C394 * C699 * 1.608 * C707 * 5.171328 * C710 / xc_math::pow(1.608 * C710, 4);
    const double C818 = -2.1178804572320609 * C388 * 4. * sigmaBb +
                        3. * rhoB * -2.8238406096427479 * sigmaBb * C397;
    const double C819 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C820 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C821 =
        1.608 * xc_math::pow(0.2195149727645171 * C714 / 0.804 + 1., 2) * C819 +
        C820 * 1.608 * C713 * 0.4390299455290342 * (0.2195149727645171 * C714 / 0.804 + 1.) / 0.804;
    const double C822 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C823 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C824 =
        ((C716 * xc_math::pow(0.2195149727645171 * C717 / 0.804 + 1., 2) * 3. * C388 *
              -2.8238406096427479 * sigmaBb +
          xc_math::pow(0.2195149727645171 * C717 / 0.804 + 1., 2) * rhoB * 3. * C388 *
              -2.8238406096427479 * sigmaBb * C822) +
         C823 * rhoB * 3. * C388 * -2.8238406096427479 * sigmaBb * C716 * 0.4390299455290342 *
             (0.2195149727645171 * C717 / 0.804 + 1.) / 0.804) +
        C716 * xc_math::pow(0.2195149727645171 * C717 / 0.804 + 1., 2) * 3. * rhoB *
            -2.8238406096427479 * sigmaBb * C397;
    const double C825 = (3. * C388 * -0.705960152410687 * C380 * 4. * sigmaBb +
                         3. * rhoB * -0.705960152410687 * C380 * 4. * sigmaBb * C397) +
                        rhoB * 3. * C388 * -2.8238406096427479 * sigmaBb * C394;
    const double C826 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C827 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C828 =
        C827 * -0.3854945861424534 * C388 * 4. * sigmaBb / 0.804 +
        (0.2195149727645171 * C721 / 0.804 + 1.) * -7.0244791284645472 * sigmaBb * C397;
    const double C829 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C830 =
        ((C388 * C380 + 1e-16) * 4. * (C388 * 2. * C380 + 2. * (C388 * C380 + 1e-16)) +
         C380 * 4. * C388 * 2. * (C388 * C380 + 1e-16)) *
            C397 +
        ((C388 * C380 + 1e-16) * 8. * xc_math::pow(C388, 2) +
         C388 * 4. * C388 * 2. * (C388 * C380 + 1e-16)) *
            C394;
    const double C831 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C832 = ((xc_math::pow(0.2195149727645171 * C725 / 0.804 + 1., 2) * C830 +
                          (C388 * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                           xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                              xc_math::pow(0.2195149727645171 * C725 / 0.804 + 1., 2) * C397) +
                         C388 * 4. * C388 * 2. * (C388 * C380 + 1e-16) *
                             xc_math::pow(0.2195149727645171 * C725 / 0.804 + 1., 2) * C394) +
                        C831 * (C724 + C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            0.4390299455290342 * (0.2195149727645171 * C725 / 0.804 + 1.) / 0.804;
    const double C833 = (((1.608 * (C720 * C722 / (1.608 * C723) + C726) * C825 +
                           C826 * C719 * 1.608 * C722 / (1.608 * C723)) +
                          C828 * C719 * 1.608 * C720 / (1.608 * C723)) +
                         C829 * C719 * -2.585664 * C720 * C722 / xc_math::pow(1.608 * C723, 2)) +
                        1.608 * C719 * C832;
    const double C834 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C835 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C836 =
        1.608 * xc_math::pow(0.2195149727645171 * C729 / 0.804 + 1., 2) * C834 +
        C835 * 1.608 * C728 * 0.4390299455290342 * (0.2195149727645171 * C729 / 0.804 + 1.) / 0.804;
    const double C837 = (((C818 / C715 - C821 * C712 / xc_math::pow(C715, 2)) +
                          1.608 * C824 / xc_math::pow(C730, 2)) -
                         C833 / xc_math::pow(C730, 2)) -
                        C836 * (1.608 * C718 - C727) * 2 * C730 / xc_math::pow(C730, 4);
    const double C838 =
        3. * (C388 * -2.8238406096427479 * sigmaBb - 0.705960152410687 * C388 * 4. * sigmaBb) *
        C397;
    const double C839 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C840 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C841 =
        1.608 * xc_math::pow(0.2195149727645171 * C734 / 0.804 + 1., 2) * C839 +
        C840 * 1.608 * C733 * 0.4390299455290342 * (0.2195149727645171 * C734 / 0.804 + 1.) / 0.804;
    const double C842 =
        (((C817 - C802 * C731 / (4. * Pi)) - C837 * C397 / (4. * Pi)) - C838 / (C735 * 4. * Pi)) +
        C841 * C732 / (xc_math::pow(C735, 2) * 4. * Pi);
    const double C843 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C844 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C845 = xc_math::pow(0.2195149727645171 * C738 / 0.804 + 1., 2) * 4. * Pi * C843 +
                        C844 * 4. * Pi * C737 * 0.4390299455290342 *
                            (0.2195149727645171 * C738 / 0.804 + 1.) / 0.804;
    const double C846 = -2.1178804572320609 * C388 * 4. * sigmaBb +
                        3. * rhoB * -2.8238406096427479 * sigmaBb * C397;
    const double C847 = (3. * C388 * -2.8238406096427479 * sigmaBb +
                         3. * rhoB * -2.8238406096427479 * sigmaBb * C397) +
                        C846;
    const double C848 = 3. * C388 * -0.705960152410687 * C388 * 4. * sigmaBb +
                        (rhoB * 3. * C388 * -2.8238406096427479 * sigmaBb +
                         3. * rhoB * -0.705960152410687 * C388 * 4. * sigmaBb) *
                            C397;
    const double C849 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C850 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C851 =
        C850 * -0.3854945861424534 * C380 * 4. * sigmaBb / 0.804 +
        (0.2195149727645171 * C744 / 0.804 + 1.) * -7.0244791284645472 * sigmaBb * C394;
    const double C852 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C853 =
        ((C388 * C380 + 1e-16) * 8. * xc_math::pow(C380, 2) +
         C380 * 4. * C380 * 2. * (C388 * C380 + 1e-16)) *
            C397 +
        ((C388 * C380 + 1e-16) * 4. * (C380 * 2. * C388 + 2. * (C388 * C380 + 1e-16)) +
         C388 * 4. * C380 * 2. * (C388 * C380 + 1e-16)) *
            C394;
    const double C854 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C855 = ((xc_math::pow(0.2195149727645171 * C748 / 0.804 + 1., 2) * C853 +
                          (C380 * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                           xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                              xc_math::pow(0.2195149727645171 * C748 / 0.804 + 1., 2) * C394) +
                         C380 * 4. * C380 * 2. * (C388 * C380 + 1e-16) *
                             xc_math::pow(0.2195149727645171 * C748 / 0.804 + 1., 2) * C397) +
                        C854 * (C747 + C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            0.4390299455290342 * (0.2195149727645171 * C748 / 0.804 + 1.) / 0.804;
    const double C856 = ((C849 * 4. * Pi * C745 + C851 * 4. * Pi * C743) / (1.608 * C746) +
                         C852 * -4. * Pi * 1.608 * C743 * C745 / xc_math::pow(1.608 * C746, 2)) +
                        4. * Pi * C855;
    const double C857 =
        ((1.608 * C394 * C741 * C845 + 1.608 * C739 * C394 * C847) - C394 * 1.608 * C750 * C848) -
        1.608 * C394 * C742 * C856;
    const double C858 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C859 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C860 = xc_math::pow(0.2195149727645171 * C753 / 0.804 + 1., 2) * 4. * Pi * C858 +
                        C859 * 4. * Pi * C752 * 0.4390299455290342 *
                            (0.2195149727645171 * C753 / 0.804 + 1.) / 0.804;
    const double C861 = -2.1178804572320609 * C380 * 4. * sigmaBb +
                        3. * rhoB * -2.8238406096427479 * sigmaBb * C394;
    const double C862 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C863 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C864 =
        1.608 * xc_math::pow(0.2195149727645171 * C757 / 0.804 + 1., 2) * C862 +
        C863 * 1.608 * C756 * 0.4390299455290342 * (0.2195149727645171 * C757 / 0.804 + 1.) / 0.804;
    const double C865 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C866 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C867 = -2.1178804572320609 * C380 * 4. * sigmaBb +
                        3. * rhoB * -2.8238406096427479 * sigmaBb * C394;
    const double C868 = (xc_math::pow(0.2195149727645171 * C760 / 0.804 + 1., 2) * C761 * C865 +
                         C866 * C761 * C759 * 0.4390299455290342 *
                             (0.2195149727645171 * C760 / 0.804 + 1.) / 0.804) +
                        C759 * xc_math::pow(0.2195149727645171 * C760 / 0.804 + 1., 2) * C867;
    const double C869 = (3. * C388 * -0.705960152410687 * C380 * 4. * sigmaBb +
                         3. * rhoB * -0.705960152410687 * C380 * 4. * sigmaBb * C397) +
                        rhoB * 3. * C388 * -2.8238406096427479 * sigmaBb * C394;
    const double C870 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C871 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C872 =
        C871 * -0.3854945861424534 * C380 * 4. * sigmaBb / 0.804 +
        (0.2195149727645171 * C765 / 0.804 + 1.) * -7.0244791284645472 * sigmaBb * C394;
    const double C873 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C874 =
        ((C388 * C380 + 1e-16) * 8. * xc_math::pow(C380, 2) +
         C380 * 4. * C380 * 2. * (C388 * C380 + 1e-16)) *
            C397 +
        ((C388 * C380 + 1e-16) * 4. * (C380 * 2. * C388 + 2. * (C388 * C380 + 1e-16)) +
         C388 * 4. * C380 * 2. * (C388 * C380 + 1e-16)) *
            C394;
    const double C875 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C876 = ((xc_math::pow(0.2195149727645171 * C769 / 0.804 + 1., 2) * C874 +
                          (C380 * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                           xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                              xc_math::pow(0.2195149727645171 * C769 / 0.804 + 1., 2) * C394) +
                         C380 * 4. * C380 * 2. * (C388 * C380 + 1e-16) *
                             xc_math::pow(0.2195149727645171 * C769 / 0.804 + 1., 2) * C397) +
                        C875 * (C768 + C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            0.4390299455290342 * (0.2195149727645171 * C769 / 0.804 + 1.) / 0.804;
    const double C877 = (((1.608 * (C764 * C766 / (1.608 * C767) + C770) * C869 +
                           C870 * C763 * 1.608 * C766 / (1.608 * C767)) +
                          C872 * C763 * 1.608 * C764 / (1.608 * C767)) +
                         C873 * C763 * -2.585664 * C764 * C766 / xc_math::pow(1.608 * C767, 2)) +
                        1.608 * C763 * C876;
    const double C878 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C879 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C880 =
        1.608 * xc_math::pow(0.2195149727645171 * C773 / 0.804 + 1., 2) * C878 +
        C879 * 1.608 * C772 * 0.4390299455290342 * (0.2195149727645171 * C773 / 0.804 + 1.) / 0.804;
    const double C881 = (((C861 / C758 - C864 * C755 / xc_math::pow(C758, 2)) +
                          1.608 * C868 / xc_math::pow(C774, 2)) -
                         C877 / xc_math::pow(C774, 2)) -
                        C880 * (1.608 * C762 - C771) * 2 * C774 / xc_math::pow(C774, 4);
    const double C882 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C883 = 0.1764900381026717 * C882 /
                        (0.804 * xc_math::pow(0.2195149727645171 * C776 / 0.804 + 1., 2));
    const double C884 = -2.1178804572320609 * C380 * 4. * sigmaBb * C397 +
                        3. * C388 * -2.8238406096427479 * sigmaBb * C394;
    const double C885 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C886 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C887 =
        1.608 * xc_math::pow(0.2195149727645171 * C780 / 0.804 + 1., 2) * C885 +
        C886 * 1.608 * C779 * 0.4390299455290342 * (0.2195149727645171 * C780 / 0.804 + 1.) / 0.804;
    const double C888 =
        (((C802 * C775 + C881 * C397) + 3. * C883) / (4. * Pi) + C884 / (C781 * 4. * Pi)) -
        C887 * C778 / (xc_math::pow(C781, 2) * 4. * Pi);
    const double C889 =
        3. * (C388 * -2.8238406096427479 * sigmaBb - 0.705960152410687 * C388 * 4. * sigmaBb) *
        C397;
    const double C890 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C891 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C892 = xc_math::pow(0.2195149727645171 * C785 / 0.804 + 1., 2) * 4. * Pi * C890 +
                        C891 * 4. * Pi * C784 * 0.4390299455290342 *
                            (0.2195149727645171 * C785 / 0.804 + 1.) / 0.804;
    const double C893 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C894 = 0.1764900381026717 * C893 /
                        (0.804 * xc_math::pow(0.2195149727645171 * C787 / 0.804 + 1., 2));
    const double C895 = -2.1178804572320609 * C380 * 4. * sigmaBb * C397 +
                        3. * C388 * -2.8238406096427479 * sigmaBb * C394;
    const double C896 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C897 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C898 =
        1.608 * xc_math::pow(0.2195149727645171 * C791 / 0.804 + 1., 2) * C896 +
        C897 * 1.608 * C790 * 0.4390299455290342 * (0.2195149727645171 * C791 / 0.804 + 1.) / 0.804;
    const double C899 = ((C802 * (3. * C788 + C789 / C792) + C894 * 3. * C397) / (4. * Pi) +
                         C895 * C397 / (C792 * 4. * Pi)) -
                        C898 * C397 * C789 / (xc_math::pow(C792, 2) * 4. * Pi);
    const double C900 = (((((C857 * C397 / xc_math::pow(1.608 * C754, 2) -
                             C860 * C397 * C751 * 5.171328 * C754 / xc_math::pow(1.608 * C754, 4)) +
                            C397 * C888) +
                           (C751 / xc_math::pow(1.608 * C754, 2) + C782) * C802) +
                          C889 * C394 / (1.608 * C786)) -
                         C892 * 1.608 * C394 * C783 / xc_math::pow(1.608 * C786, 2)) +
                        C899;
    const double C901 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C902 = 0.1764900381026717 * C901 /
                        (0.804 * xc_math::pow(0.2195149727645171 * C795 / 0.804 + 1., 2));
    const double C903 = (3. * C388 * -0.705960152410687 * C380 * 4. * sigmaBb +
                         3. * rhoB * -0.705960152410687 * C380 * 4. * sigmaBb * C397) +
                        rhoB * 3. * C388 * -2.8238406096427479 * sigmaBb * C394;
    const double C904 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C905 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C906 =
        1.608 * xc_math::pow(0.2195149727645171 * C799 / 0.804 + 1., 2) * C904 +
        C905 * 1.608 * C798 * 0.4390299455290342 * (0.2195149727645171 * C799 / 0.804 + 1.) / 0.804;
    const double C907 =
        (((C698 * 3. * C796 + C804 * (C796 * 3. * rhoB + C797 / C800)) + C902 * C698 * 3. * rhoB) /
             (4. * Pi) +
         C903 * C698 / (C800 * 4. * Pi)) -
        C906 * C698 * C797 / (xc_math::pow(C800, 2) * 4. * Pi);
    tensor.upper[3] = (C394 * C842 - C900) - C907;

    tensor.upper[6] = 0;

    tensor.upper[12] = 0;

    const double C944 = C381 * (C381 - 1) * xc_math::pow(C386, C381 - 2) * xc_math::pow(C396, 2);
    const double C910 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C911 = Pi * 4. * xc_math::pow(0.2195149727645171 * C910 / 0.804 + 1., 2);
    const double C912 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C913 = Pi * 4. * xc_math::pow(0.2195149727645171 * C912 / 0.804 + 1., 2);
    const double C914 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C915 =
        (0.2195149727645171 * C914 / 0.804 + 1.) * -1.7561197821161368 * C388 * 4. * sigmaBb;
    const double C916 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C917 = (C388 * C380 + 1e-16) * Pi * 4. * C915 / (1.608 * C916);
    const double C918 = C911 * (C388 * C380 + 1e-16) * 2. * 2 * C388 +
                        4. * (C913 * C388 + C917) * (C388 * C380 + 1e-16);
    const double C919 = 1.4119203048213739 * C388 * 3. * rhoB * 1.608 * C918;
    const double C920 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C921 = Pi * 4. * xc_math::pow(0.2195149727645171 * C920 / 0.804 + 1., 2);
    const double C922 = C921 * (C388 * C380 + 1e-16) * 2. * 2 * (C388 * C380 + 1e-16);
    const double C923 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C924 = Pi * 4. * xc_math::pow(0.2195149727645171 * C923 / 0.804 + 1., 2);
    const double C925 = C924 * (C388 * C380 + 1e-16) * 2. * 2 * (C388 * C380 + 1e-16);
    const double C926 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C927 = Pi * 4. * xc_math::pow(0.2195149727645171 * C926 / 0.804 + 1., 2);
    const double C928 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C929 = Pi * 4. * xc_math::pow(0.2195149727645171 * C928 / 0.804 + 1., 2);
    const double C930 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C931 =
        (0.2195149727645171 * C930 / 0.804 + 1.) * -1.7561197821161368 * C380 * 4. * sigmaBb;
    const double C932 = (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2);
    const double C933 = (C388 * C380 + 1e-16) * Pi * 4. * C931 / (1.608 * C932);
    const double C934 = C927 * (C388 * C380 + 1e-16) * 2. * 2 * C380 +
                        4. * (C929 * C380 + C933) * (C388 * C380 + 1e-16);
    const double C935 = 1.4119203048213739 * C388 * 3. * rhoB * 1.608 * C934;
    const double C936 = C397 * (C925 * 1.608 * 4.2357609144641219 * rhoB - C935);
    const double C937 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C938 = Pi * 4. * xc_math::pow(0.2195149727645171 * C937 / 0.804 + 1., 2);
    const double C939 = C938 * (C388 * C380 + 1e-16) * 2. * 2 * (C388 * C380 + 1e-16);
    const double C940 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C941 = Pi * 4. * xc_math::pow(0.2195149727645171 * C940 / 0.804 + 1., 2);
    const double C942 = C941 * (C388 * C380 + 1e-16) * 2. * 2 * (C388 * C380 + 1e-16);
    const double C945 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C946 =
        C945 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C910 / 0.804 + 1.) / 0.804;
    const double C947 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C948 =
        C947 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C912 / 0.804 + 1.) / 0.804;
    const double C949 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C950 =
        C949 * -0.3854945861424534 * C388 * 4. * sigmaBb / 0.804 +
        (0.2195149727645171 * C914 / 0.804 + 1.) * -7.0244791284645472 * sigmaBb * C397;
    const double C951 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C952 =
        ((C397 * C380 * Pi * 4. * C915 + C394 * C388 * Pi * 4. * C915) +
         C950 * (C388 * C380 + 1e-16) * 4. * Pi) /
            (1.608 * C916) -
        C951 * 1.608 * (C388 * C380 + 1e-16) * Pi * 4. * C915 / xc_math::pow(1.608 * C916, 2);
    const double C953 =
        (((4. * (C388 * C380 + 1e-16) * C388 * C946 +
           ((4 * C911 * (C388 * C380 + 1e-16) + 4. * C911 * C380 * C388) +
            4. * ((C913 * C388 + C917) * C380 + C913 * (C388 * C380 + 1e-16))) *
               C397) +
          (4. * C911 * xc_math::pow(C388, 2) + 4. * (C913 * C388 + C917) * C388) * C394) +
         4. * C388 * (C388 * C380 + 1e-16) * C948) +
        4. * (C388 * C380 + 1e-16) * C952;
    const double C954 = (4.2357609144641219 * C388 * 1.608 * C918 +
                         4.2357609144641219 * rhoB * 1.608 * C918 * C397) +
                        1.608 * 1.4119203048213739 * C388 * 3. * rhoB * C953;
    const double C955 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C956 =
        C955 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C920 / 0.804 + 1.) / 0.804;
    const double C957 =
        (4. * xc_math::pow(C388 * C380 + 1e-16, 2) * C956 +
         (C921 * (C388 * C380 + 1e-16) * 2. * 2 * C380 + 4. * C921 * C380 * (C388 * C380 + 1e-16)) *
             C397) +
        (C921 * (C388 * C380 + 1e-16) * 2. * 2 * C388 + 4. * C921 * C388 * (C388 * C380 + 1e-16)) *
            C394;
    const double C958 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C959 =
        C958 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C923 / 0.804 + 1.) / 0.804;
    const double C960 =
        (4. * xc_math::pow(C388 * C380 + 1e-16, 2) * C959 +
         (C924 * (C388 * C380 + 1e-16) * 2. * 2 * C380 + 4. * C924 * C380 * (C388 * C380 + 1e-16)) *
             C397) +
        (C924 * (C388 * C380 + 1e-16) * 2. * 2 * C388 + 4. * C924 * C388 * (C388 * C380 + 1e-16)) *
            C394;
    const double C961 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C962 =
        C961 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C926 / 0.804 + 1.) / 0.804;
    const double C963 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C964 =
        C963 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C928 / 0.804 + 1.) / 0.804;
    const double C965 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C966 =
        C965 * -0.3854945861424534 * C380 * 4. * sigmaBb / 0.804 +
        (0.2195149727645171 * C930 / 0.804 + 1.) * -7.0244791284645472 * sigmaBb * C394;
    const double C967 = ((C388 * C380 + 1e-16) * 4. * C380 * 2. * (C388 * C380 + 1e-16) +
                         C380 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C397 +
                        ((C388 * C380 + 1e-16) * 4. * C388 * 2. * (C388 * C380 + 1e-16) +
                         C388 * xc_math::pow(2. * (C388 * C380 + 1e-16), 2)) *
                            C394;
    const double C968 =
        ((C397 * C380 * Pi * 4. * C931 + C394 * C388 * Pi * 4. * C931) +
         C966 * (C388 * C380 + 1e-16) * 4. * Pi) /
            (1.608 * C932) -
        C967 * 1.608 * (C388 * C380 + 1e-16) * Pi * 4. * C931 / xc_math::pow(1.608 * C932, 2);
    const double C969 =
        (((4. * (C388 * C380 + 1e-16) * C380 * C962 +
           (4. * C927 * xc_math::pow(C380, 2) + 4. * (C929 * C380 + C933) * C380) * C397) +
          ((4 * C927 * (C388 * C380 + 1e-16) + 4. * C927 * C388 * C380) +
           4. * ((C929 * C380 + C933) * C388 + C929 * (C388 * C380 + 1e-16))) *
              C394) +
         4. * C380 * (C388 * C380 + 1e-16) * C964) +
        4. * (C388 * C380 + 1e-16) * C968;
    const double C970 = (4.2357609144641219 * C388 * 1.608 * C934 +
                         4.2357609144641219 * rhoB * 1.608 * C934 * C397) +
                        1.608 * 1.4119203048213739 * C388 * 3. * rhoB * C969;
    const double C971 = ((C397 * 6.8111035504583081 * C925 +
                          (C925 * 1.608 * 4.2357609144641219 * rhoB - C935) * C944) +
                         C397 * 6.8111035504583081 * rhoB * C960) -
                        C397 * C970;
    const double C972 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C973 =
        C972 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C937 / 0.804 + 1.) / 0.804;
    const double C974 =
        (4. * xc_math::pow(C388 * C380 + 1e-16, 2) * C973 +
         (C938 * (C388 * C380 + 1e-16) * 2. * 2 * C380 + 4. * C938 * C380 * (C388 * C380 + 1e-16)) *
             C397) +
        (C938 * (C388 * C380 + 1e-16) * 2. * 2 * C388 + 4. * C938 * C388 * (C388 * C380 + 1e-16)) *
            C394;
    const double C975 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C976 =
        C975 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C940 / 0.804 + 1.) / 0.804;
    const double C977 =
        (4. * xc_math::pow(C388 * C380 + 1e-16, 2) * C976 +
         (C941 * (C388 * C380 + 1e-16) * 2. * 2 * C380 + 4. * C941 * C380 * (C388 * C380 + 1e-16)) *
             C397) +
        (C941 * (C388 * C380 + 1e-16) * 2. * 2 * C388 + 4. * C941 * C388 * (C388 * C380 + 1e-16)) *
            C394;
    const double C978 = ((C971 / xc_math::pow(C939 * 1.608, 2) -
                          C974 * C936 * 5.171328 * C939 / xc_math::pow(C939 * 1.608, 4)) +
                         4.2357609144641219 * C397 / (C942 * 1.608)) -
                        C977 * 6.8111035504583081 * C388 / xc_math::pow(C942 * 1.608, 2);
    tensor.upper[22] = (C954 * C394 / xc_math::pow(C922 * 1.608, 2) -
                        C957 * C394 * C919 * 5.171328 * C922 / xc_math::pow(C922 * 1.608, 4)) -
                       C978;

    tensor.upper[8] = 0;

    tensor.upper[14] = 0;

    tensor.upper[24] = 0;

    tensor.upper[17] = 0;

    tensor.upper[27] = 0;

    const double C692 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C693 = 3.5122395642322736 * (0.2195149727645171 * C692 / 0.804 + 1.) * 4.;
    const double C694 = C693 * Pi * 4. * rhoB * 3. * C388 * 1.4119203048213739;
    const double C695 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C388 * C380 + 1e-16)), 2);
    const double C696 = Pi * 4. * xc_math::pow(0.2195149727645171 * C695 / 0.804 + 1., 2);
    const double C697 = C696 * (C388 * C380 + 1e-16) * 2. * 2 * (C388 * C380 + 1e-16);
    const double C979 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C980 = 3.0839566891396277 * C979 / 0.804;
    const double C981 =
        (0.1694304365785648e2 * C693 * Pi * C388 + 0.1694304365785648e2 * Pi * rhoB * C388 * C980) +
        4.2357609144641219 * C693 * Pi * 4. * rhoB * C397;
    const double C982 = (C397 * -4. * C380 * 4. * sigmaBb + C394 * -4. * C388 * 4. * sigmaBb) /
                        (2. * (C388 * C380 + 1e-16) * xc_math::pow(2. * (C388 * C380 + 1e-16), 2));
    const double C983 =
        C982 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C695 / 0.804 + 1.) / 0.804;
    const double C984 =
        (4. * xc_math::pow(C388 * C380 + 1e-16, 2) * C983 +
         (C696 * (C388 * C380 + 1e-16) * 2. * 2 * C380 + 4. * C696 * C380 * (C388 * C380 + 1e-16)) *
             C397) +
        (C696 * (C388 * C380 + 1e-16) * 2. * 2 * C388 + 4. * C696 * C388 * (C388 * C380 + 1e-16)) *
            C394;
    tensor.upper[31] =
        C981 / (xc_math::pow(C697 * 1.608, 2) * 2. * 2) -
        C984 * C694 * 0.20685312e2 * C697 / xc_math::pow(xc_math::pow(C697 * 1.608, 2) * 2. * 2, 2);

    const double C985 = 8. / ((C387 * C379 + 1e-16) * 2. * 2 * (C387 * C379 + 1e-16) * 2.);
    const double C986 = 3.0839566891396277 * C985 / 0.804;
    const double C987 = 0.1694304365785648e2 * Pi * rhoA * C387 * C986;
    const double C988 = 8. / ((C387 * C379 + 1e-16) * 2. * 2 * (C387 * C379 + 1e-16) * 2.);
    const double C989 =
        C988 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C683 / 0.804 + 1.) / 0.804;
    const double C990 = 4. * xc_math::pow(C387 * C379 + 1e-16, 2) * C989;
    tensor.upper[9] =
        C987 / (xc_math::pow(C685 * 1.608, 2) * 2. * 2) -
        C990 * C682 * 0.20685312e2 * C685 / xc_math::pow(xc_math::pow(C685 * 1.608, 2) * 2. * 2, 2);

    tensor.upper[15] = 0;

    tensor.upper[25] = 0;

    tensor.upper[18] = 0;

    tensor.upper[28] = 0;

    tensor.upper[32] = 0;

    tensor.upper[19] = 0;

    tensor.upper[29] = 0;

    tensor.upper[33] = 0;

    const double C991 = 8. / ((C388 * C380 + 1e-16) * 2. * 2 * (C388 * C380 + 1e-16) * 2.);
    const double C992 = 3.0839566891396277 * C991 / 0.804;
    const double C993 = 0.1694304365785648e2 * Pi * rhoB * C388 * C992;
    const double C994 = 8. / ((C388 * C380 + 1e-16) * 2. * 2 * (C388 * C380 + 1e-16) * 2.);
    const double C995 =
        C994 * Pi * 4. * 0.4390299455290342 * (0.2195149727645171 * C695 / 0.804 + 1.) / 0.804;
    const double C996 = 4. * xc_math::pow(C388 * C380 + 1e-16, 2) * C995;
    tensor.upper[34] =
        C993 / (xc_math::pow(C697 * 1.608, 2) * 2. * 2) -
        C996 * C694 * 0.20685312e2 * C697 / xc_math::pow(xc_math::pow(C697 * 1.608, 2) * 2. * 2, 2);
}

} // namespace excgrid::device::kernels
