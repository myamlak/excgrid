
// excgrid codegen source: the revPBE GGA exchange functional (the PBE exchange
// form with kappa = 1.245).  Formula from the revPBE paper.

// Auto-generated file, do not modify
#include "excgrid/kernel.hpp"

// The excgrid GGA kernel skeleton (fresh authorship; BSD-3-Clause).
// Emits one excgrid::XcKernelValue function per GGA functional: the energy
// density, the spin-density derivatives, and the three sigma derivatives.
// It also emits the functional's SECOND-DERIVATIVE tier: one function filling
// the contract's materialised matrix, from the same expression as the kernel.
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
RevPbeExchange(double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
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
        -((2.245 - 1.245 / (0.2195149727645171 *
                                xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                 (2. * (C365 * C357 + 1e-16)),
                                             2) /
                                1.245 +
                            1.)) *
              rhoB * 3. * C365 +
          (2.245 - 1.245 / (0.2195149727645171 *
                                xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                 (2. * (C364 * C356 + 1e-16)),
                                             2) /
                                1.245 +
                            1.)) *
              rhoA * 3. * C364) /
        (4. * Pi);

    const double C367 = 2.;
    const double C368 = C359 * C367;
    const double C369 = 3. * C368;
    const double C370 =
        C358 * xc_math::pow(C362 + 6. * xc_math::pow(Pi, 2) * SigmaGuard, C358 - 1) * C369;

    result.vrhoA = -(
        C367 * rhoA * 3. * C364 * -1.0931845643672951 * C364 * (4. * sigmaAa + 4. * SigmaGuard) /
            (2.49 * (C364 * C356 + 1e-16) * xc_math::pow(2. * (C364 * C356 + 1e-16), 2) *
             xc_math::pow(0.2195149727645171 *
                                  xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                   (2. * (C364 * C356 + 1e-16)),
                                               2) /
                                  1.245 +
                              1.,
                          2) *
             4. * Pi) +
        (C370 *
             ((2.245 - 1.245 / (0.2195149727645171 *
                                    xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                     (2. * (C364 * C356 + 1e-16)),
                                                 2) /
                                    1.245 +
                                1.)) *
                  3. * rhoA +
              rhoA * 3. * C364 * -1.0931845643672951 * C356 * (4. * sigmaAa + 4. * SigmaGuard) /
                  (2.49 * (C364 * C356 + 1e-16) * xc_math::pow(2. * (C364 * C356 + 1e-16), 2) *
                   xc_math::pow(0.2195149727645171 *
                                        xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                         (2. * (C364 * C356 + 1e-16)),
                                                     2) /
                                        1.245 +
                                    1.,
                                2))) +
         (2.245 - 1.245 / (0.2195149727645171 *
                               xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                (2. * (C364 * C356 + 1e-16)),
                                            2) /
                               1.245 +
                           1.)) *
             3. * C364) /
            (4. * Pi));

    const double C373 = 2.;
    const double C374 = C359 * C373;
    const double C375 = 3. * C374;
    const double C376 =
        C358 * xc_math::pow(C363 + 6. * xc_math::pow(Pi, 2) * SigmaGuard, C358 - 1) * C375;

    result.vrhoB = -(
        C373 * rhoB * 3. * C365 * -1.0931845643672951 * C365 * (4. * sigmaBb + 4. * SigmaGuard) /
            (2.49 * (C365 * C357 + 1e-16) * xc_math::pow(2. * (C365 * C357 + 1e-16), 2) *
             xc_math::pow(0.2195149727645171 *
                                  xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                   (2. * (C365 * C357 + 1e-16)),
                                               2) /
                                  1.245 +
                              1.,
                          2) *
             4. * Pi) +
        (C376 *
             ((2.245 - 1.245 / (0.2195149727645171 *
                                    xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                     (2. * (C365 * C357 + 1e-16)),
                                                 2) /
                                    1.245 +
                                1.)) *
                  3. * rhoB +
              rhoB * 3. * C365 * -1.0931845643672951 * C357 * (4. * sigmaBb + 4. * SigmaGuard) /
                  (2.49 * (C365 * C357 + 1e-16) * xc_math::pow(2. * (C365 * C357 + 1e-16), 2) *
                   xc_math::pow(0.2195149727645171 *
                                        xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                         (2. * (C365 * C357 + 1e-16)),
                                                     2) /
                                        1.245 +
                                    1.,
                                2))) +
         (2.245 - 1.245 / (0.2195149727645171 *
                               xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                (2. * (C365 * C357 + 1e-16)),
                                            2) /
                               1.245 +
                           1.)) *
             3. * C365) /
            (4. * Pi));

    result.vsigmaAa =
        -2.1863691287345903 * C364 * 3. * rhoA /
        (Pi * 4. *
         xc_math::pow(0.2195149727645171 *
                              xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                               (2. * (C364 * C356 + 1e-16)),
                                           2) /
                              1.245 +
                          1.,
                      2) *
         (C364 * C356 + 1e-16) * 2. * 2 * (C364 * C356 + 1e-16) * 2.49);

    result.vsigmaAb = 0;

    result.vsigmaBb =
        -2.1863691287345903 * C365 * 3. * rhoB /
        (Pi * 4. *
         xc_math::pow(0.2195149727645171 *
                              xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                               (2. * (C365 * C357 + 1e-16)),
                                           2) /
                              1.245 +
                          1.,
                      2) *
         (C365 * C357 + 1e-16) * 2. * 2 * (C365 * C357 + 1e-16) * 2.49);

    return result;
}

EXCGRID_HD void RevPbeExchangeSecondDerivatives(double rhoA,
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
    const double C69 = rhoA * 3. * C54 * -1.0931845643672951 * C54 * 4. * sigmaAa;
    const double C70 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C71 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C72 =
        (0.2195149727645171 * C71 / 1.245 + 1.) * -1.7561197821161368 * C54 * 4. * sigmaAa;
    const double C73 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C74 = (C54 * C46 + 1e-16) * 4. * C54 * 2. * (C54 * C46 + 1e-16);
    const double C75 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C76 = (C74 + C54 * xc_math::pow(2. * (C54 * C46 + 1e-16), 2)) *
                       xc_math::pow(0.2195149727645171 * C75 / 1.245 + 1., 2);
    const double C77 = (C70 * C72 / (2.49 * C73) + C76) * 4. * Pi;
    const double C78 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C79 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C80 = C78 * xc_math::pow(0.2195149727645171 * C79 / 1.245 + 1., 2) * 4. * Pi;
    const double C81 = C60 * C69 * 2.49 * C77 / xc_math::pow(2.49 * C80, 2);
    const double C82 = 3. * rhoA * -1.0931845643672951 * C54 * 4. * sigmaAa;
    const double C83 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C84 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C85 = 2.49 * C83 * xc_math::pow(0.2195149727645171 * C84 / 1.245 + 1., 2);
    const double C86 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C87 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C88 = C86 * xc_math::pow(0.2195149727645171 * C87 / 1.245 + 1., 2) * rhoA * 3. *
                       C54 * -4.3727382574691806 * sigmaAa;
    const double C89 = rhoA * 3. * C54 * -1.0931845643672951 * C46 * 4. * sigmaAa;
    const double C90 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C91 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C92 =
        (0.2195149727645171 * C91 / 1.245 + 1.) * -1.7561197821161368 * C54 * 4. * sigmaAa;
    const double C93 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C94 = (C54 * C46 + 1e-16) * 4. * C54 * 2. * (C54 * C46 + 1e-16);
    const double C95 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C96 = (C94 + C54 * xc_math::pow(2. * (C54 * C46 + 1e-16), 2)) *
                       xc_math::pow(0.2195149727645171 * C95 / 1.245 + 1., 2);
    const double C97 = C89 * 2.49 * (C90 * C92 / (2.49 * C93) + C96);
    const double C98 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C99 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C100 = 2.49 * C98 * xc_math::pow(0.2195149727645171 * C99 / 1.245 + 1., 2);
    const double C101 = C82 / C85 + (2.49 * C88 - C97) / xc_math::pow(C100, 2);
    const double C102 = 3. * C54 * -1.0931845643672951 * C54 * 4. * sigmaAa;
    const double C103 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C104 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C105 = 2.49 * C103 * xc_math::pow(0.2195149727645171 * C104 / 1.245 + 1., 2);
    const double C106 = C81 - (C63 * C101 + C102 / C105) / (4. * Pi);
    const double C107 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C108 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C109 = C107 * xc_math::pow(0.2195149727645171 * C108 / 1.245 + 1., 2) * 4. * Pi;
    const double C110 = 3. * rhoA * -1.0931845643672951 * C54 * 4. * sigmaAa;
    const double C111 = rhoA * 3. * C54 * -4.3727382574691806 * sigmaAa + C110;
    const double C112 = rhoA * 3. * C54 * -1.0931845643672951 * C54 * 4. * sigmaAa;
    const double C113 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C114 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C115 =
        (0.2195149727645171 * C114 / 1.245 + 1.) * -1.7561197821161368 * C46 * 4. * sigmaAa;
    const double C116 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C117 = (C54 * C46 + 1e-16) * 4. * C46 * 2. * (C54 * C46 + 1e-16);
    const double C118 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C119 = (C117 + C46 * xc_math::pow(2. * (C54 * C46 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C118 / 1.245 + 1., 2);
    const double C120 = (C113 * C115 / (2.49 * C116) + C119) * 4. * Pi;
    const double C121 = 2.49 * C109 * C60 * C111 - C60 * C112 * 2.49 * C120;
    const double C122 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C123 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C124 = C122 * xc_math::pow(0.2195149727645171 * C123 / 1.245 + 1., 2) * 4. * Pi;
    const double C125 = 3. * rhoA * -1.0931845643672951 * C46 * 4. * sigmaAa;
    const double C126 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C127 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C128 = 2.49 * C126 * xc_math::pow(0.2195149727645171 * C127 / 1.245 + 1., 2);
    const double C129 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C130 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C131 = 3. * rhoA * -1.0931845643672951 * C46 * 4. * sigmaAa;
    const double C132 = C129 * xc_math::pow(0.2195149727645171 * C130 / 1.245 + 1., 2) * C131;
    const double C133 = rhoA * 3. * C54 * -1.0931845643672951 * C46 * 4. * sigmaAa;
    const double C134 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C135 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C136 =
        (0.2195149727645171 * C135 / 1.245 + 1.) * -1.7561197821161368 * C46 * 4. * sigmaAa;
    const double C137 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C138 = (C54 * C46 + 1e-16) * 4. * C46 * 2. * (C54 * C46 + 1e-16);
    const double C139 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C140 = (C138 + C46 * xc_math::pow(2. * (C54 * C46 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C139 / 1.245 + 1., 2);
    const double C141 = C133 * 2.49 * (C134 * C136 / (2.49 * C137) + C140);
    const double C142 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C143 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C144 = 2.49 * C142 * xc_math::pow(0.2195149727645171 * C143 / 1.245 + 1., 2);
    const double C145 = C125 / C128 + (2.49 * C132 - C141) / xc_math::pow(C144, 2);
    const double C146 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C147 = 2.245 - 1.245 / (0.2195149727645171 * C146 / 1.245 + 1.);
    const double C148 = 3. * C54 * -1.0931845643672951 * C46 * 4. * sigmaAa;
    const double C149 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C150 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C151 = 2.49 * C149 * xc_math::pow(0.2195149727645171 * C150 / 1.245 + 1., 2);
    const double C152 = (C63 * C145 + (3. * C147 + C148 / C151)) / (4. * Pi);
    const double C153 = 3. * C54 * -1.0931845643672951 * C54 * 4. * sigmaAa;
    const double C154 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C155 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C156 = C154 * xc_math::pow(0.2195149727645171 * C155 / 1.245 + 1., 2) * 4. * Pi;
    const double C157 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C158 = 2.245 - 1.245 / (0.2195149727645171 * C157 / 1.245 + 1.);
    const double C159 = 3. * C54 * -1.0931845643672951 * C46 * 4. * sigmaAa;
    const double C160 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C161 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C162 = 2.49 * C160 * xc_math::pow(0.2195149727645171 * C161 / 1.245 + 1., 2);
    const double C163 = C60 * C153 / (2.49 * C156) + C63 * (3. * C158 + C159 / C162) / (4. * Pi);
    const double C164 = C106 * C60 - ((C121 / xc_math::pow(2.49 * C124, 2) + C152) * C63 + C163);
    const double C165 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C166 = 2.245 - 1.245 / (0.2195149727645171 * C165 / 1.245 + 1.);
    const double C167 = rhoA * 3. * C54 * -1.0931845643672951 * C46 * 4. * sigmaAa;
    const double C168 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C169 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C170 = 2.49 * C168 * xc_math::pow(0.2195149727645171 * C169 / 1.245 + 1., 2);
    const double C171 = C68 * (C166 * 3. * rhoA + C167 / C170) / (4. * Pi);
    matrix.upper[0] = C164 - C171;

    matrix.upper[1] = 0;

    const double C172 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C173 = Pi * 4. * xc_math::pow(0.2195149727645171 * C172 / 1.245 + 1., 2);
    const double C174 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C175 = Pi * 4. * xc_math::pow(0.2195149727645171 * C174 / 1.245 + 1., 2);
    const double C176 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C177 =
        (0.2195149727645171 * C176 / 1.245 + 1.) * -1.7561197821161368 * C54 * 4. * sigmaAa;
    const double C178 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C179 = (C54 * C46 + 1e-16) * Pi * 4. * C177 / (2.49 * C178);
    const double C180 =
        C173 * (C54 * C46 + 1e-16) * 2. * 2 * C54 + 4. * (C175 * C54 + C179) * (C54 * C46 + 1e-16);
    const double C181 = 2.1863691287345903 * C54 * 3. * rhoA * 2.49 * C180;
    const double C182 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C183 = Pi * 4. * xc_math::pow(0.2195149727645171 * C182 / 1.245 + 1., 2);
    const double C184 = C183 * (C54 * C46 + 1e-16) * 2. * 2 * (C54 * C46 + 1e-16);
    const double C185 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C186 = Pi * 4. * xc_math::pow(0.2195149727645171 * C185 / 1.245 + 1., 2);
    const double C187 = C186 * (C54 * C46 + 1e-16) * 2. * 2 * (C54 * C46 + 1e-16);
    const double C188 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C189 = Pi * 4. * xc_math::pow(0.2195149727645171 * C188 / 1.245 + 1., 2);
    const double C190 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C191 = Pi * 4. * xc_math::pow(0.2195149727645171 * C190 / 1.245 + 1., 2);
    const double C192 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C193 =
        (0.2195149727645171 * C192 / 1.245 + 1.) * -1.7561197821161368 * C46 * 4. * sigmaAa;
    const double C194 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C195 = (C54 * C46 + 1e-16) * Pi * 4. * C193 / (2.49 * C194);
    const double C196 =
        C189 * (C54 * C46 + 1e-16) * 2. * 2 * C46 + 4. * (C191 * C46 + C195) * (C54 * C46 + 1e-16);
    const double C197 = 2.1863691287345903 * C54 * 3. * rhoA * 2.49 * C196;
    const double C198 = C63 * (C187 * 2.49 * 6.5591073862037709 * rhoA - C197);
    const double C199 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C200 = Pi * 4. * xc_math::pow(0.2195149727645171 * C199 / 1.245 + 1., 2);
    const double C201 = C200 * (C54 * C46 + 1e-16) * 2. * 2 * (C54 * C46 + 1e-16);
    const double C202 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C203 = Pi * 4. * xc_math::pow(0.2195149727645171 * C202 / 1.245 + 1., 2);
    const double C204 = C203 * (C54 * C46 + 1e-16) * 2. * 2 * (C54 * C46 + 1e-16);
    const double C205 =
        C198 / xc_math::pow(C201 * 2.49, 2) + 6.5591073862037709 * C54 / (C204 * 2.49);
    matrix.upper[2] = C60 * C181 / xc_math::pow(C184 * 2.49, 2) - C205;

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
    const double C207 = rhoB * 3. * C55 * -1.0931845643672951 * C55 * 4. * sigmaBb;
    const double C208 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C209 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C210 =
        (0.2195149727645171 * C209 / 1.245 + 1.) * -1.7561197821161368 * C55 * 4. * sigmaBb;
    const double C211 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C212 = (C55 * C47 + 1e-16) * 4. * C55 * 2. * (C55 * C47 + 1e-16);
    const double C213 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C214 = (C212 + C55 * xc_math::pow(2. * (C55 * C47 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C213 / 1.245 + 1., 2);
    const double C215 = (C208 * C210 / (2.49 * C211) + C214) * 4. * Pi;
    const double C216 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C217 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C218 = C216 * xc_math::pow(0.2195149727645171 * C217 / 1.245 + 1., 2) * 4. * Pi;
    const double C219 = C64 * C207 * 2.49 * C215 / xc_math::pow(2.49 * C218, 2);
    const double C220 = 3. * rhoB * -1.0931845643672951 * C55 * 4. * sigmaBb;
    const double C221 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C222 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C223 = 2.49 * C221 * xc_math::pow(0.2195149727645171 * C222 / 1.245 + 1., 2);
    const double C224 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C225 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C226 = C224 * xc_math::pow(0.2195149727645171 * C225 / 1.245 + 1., 2) * rhoB * 3. *
                        C55 * -4.3727382574691806 * sigmaBb;
    const double C227 = rhoB * 3. * C55 * -1.0931845643672951 * C47 * 4. * sigmaBb;
    const double C228 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C229 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C230 =
        (0.2195149727645171 * C229 / 1.245 + 1.) * -1.7561197821161368 * C55 * 4. * sigmaBb;
    const double C231 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C232 = (C55 * C47 + 1e-16) * 4. * C55 * 2. * (C55 * C47 + 1e-16);
    const double C233 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C234 = (C232 + C55 * xc_math::pow(2. * (C55 * C47 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C233 / 1.245 + 1., 2);
    const double C235 = C227 * 2.49 * (C228 * C230 / (2.49 * C231) + C234);
    const double C236 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C237 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C238 = 2.49 * C236 * xc_math::pow(0.2195149727645171 * C237 / 1.245 + 1., 2);
    const double C239 = C220 / C223 + (2.49 * C226 - C235) / xc_math::pow(C238, 2);
    const double C240 = 3. * C55 * -1.0931845643672951 * C55 * 4. * sigmaBb;
    const double C241 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C242 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C243 = 2.49 * C241 * xc_math::pow(0.2195149727645171 * C242 / 1.245 + 1., 2);
    const double C244 = C219 - (C67 * C239 + C240 / C243) / (4. * Pi);
    const double C245 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C246 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C247 = C245 * xc_math::pow(0.2195149727645171 * C246 / 1.245 + 1., 2) * 4. * Pi;
    const double C248 = 3. * rhoB * -1.0931845643672951 * C55 * 4. * sigmaBb;
    const double C249 = rhoB * 3. * C55 * -4.3727382574691806 * sigmaBb + C248;
    const double C250 = rhoB * 3. * C55 * -1.0931845643672951 * C55 * 4. * sigmaBb;
    const double C251 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C252 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C253 =
        (0.2195149727645171 * C252 / 1.245 + 1.) * -1.7561197821161368 * C47 * 4. * sigmaBb;
    const double C254 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C255 = (C55 * C47 + 1e-16) * 4. * C47 * 2. * (C55 * C47 + 1e-16);
    const double C256 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C257 = (C255 + C47 * xc_math::pow(2. * (C55 * C47 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C256 / 1.245 + 1., 2);
    const double C258 = (C251 * C253 / (2.49 * C254) + C257) * 4. * Pi;
    const double C259 = 2.49 * C247 * C64 * C249 - C64 * C250 * 2.49 * C258;
    const double C260 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C261 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C262 = C260 * xc_math::pow(0.2195149727645171 * C261 / 1.245 + 1., 2) * 4. * Pi;
    const double C263 = 3. * rhoB * -1.0931845643672951 * C47 * 4. * sigmaBb;
    const double C264 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C265 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C266 = 2.49 * C264 * xc_math::pow(0.2195149727645171 * C265 / 1.245 + 1., 2);
    const double C267 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C268 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C269 = 3. * rhoB * -1.0931845643672951 * C47 * 4. * sigmaBb;
    const double C270 = C267 * xc_math::pow(0.2195149727645171 * C268 / 1.245 + 1., 2) * C269;
    const double C271 = rhoB * 3. * C55 * -1.0931845643672951 * C47 * 4. * sigmaBb;
    const double C272 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C273 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C274 =
        (0.2195149727645171 * C273 / 1.245 + 1.) * -1.7561197821161368 * C47 * 4. * sigmaBb;
    const double C275 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C276 = (C55 * C47 + 1e-16) * 4. * C47 * 2. * (C55 * C47 + 1e-16);
    const double C277 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C278 = (C276 + C47 * xc_math::pow(2. * (C55 * C47 + 1e-16), 2)) *
                        xc_math::pow(0.2195149727645171 * C277 / 1.245 + 1., 2);
    const double C279 = C271 * 2.49 * (C272 * C274 / (2.49 * C275) + C278);
    const double C280 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C281 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C282 = 2.49 * C280 * xc_math::pow(0.2195149727645171 * C281 / 1.245 + 1., 2);
    const double C283 = C263 / C266 + (2.49 * C270 - C279) / xc_math::pow(C282, 2);
    const double C284 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C285 = 2.245 - 1.245 / (0.2195149727645171 * C284 / 1.245 + 1.);
    const double C286 = 3. * C55 * -1.0931845643672951 * C47 * 4. * sigmaBb;
    const double C287 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C288 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C289 = 2.49 * C287 * xc_math::pow(0.2195149727645171 * C288 / 1.245 + 1., 2);
    const double C290 = (C67 * C283 + (3. * C285 + C286 / C289)) / (4. * Pi);
    const double C291 = 3. * C55 * -1.0931845643672951 * C55 * 4. * sigmaBb;
    const double C292 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C293 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C294 = C292 * xc_math::pow(0.2195149727645171 * C293 / 1.245 + 1., 2) * 4. * Pi;
    const double C295 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C296 = 2.245 - 1.245 / (0.2195149727645171 * C295 / 1.245 + 1.);
    const double C297 = 3. * C55 * -1.0931845643672951 * C47 * 4. * sigmaBb;
    const double C298 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C299 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C300 = 2.49 * C298 * xc_math::pow(0.2195149727645171 * C299 / 1.245 + 1., 2);
    const double C301 = C64 * C291 / (2.49 * C294) + C67 * (3. * C296 + C297 / C300) / (4. * Pi);
    const double C302 = C244 * C64 - ((C259 / xc_math::pow(2.49 * C262, 2) + C290) * C67 + C301);
    const double C303 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C304 = 2.245 - 1.245 / (0.2195149727645171 * C303 / 1.245 + 1.);
    const double C305 = rhoB * 3. * C55 * -1.0931845643672951 * C47 * 4. * sigmaBb;
    const double C306 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C307 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C308 = 2.49 * C306 * xc_math::pow(0.2195149727645171 * C307 / 1.245 + 1., 2);
    const double C309 = C206 * (C304 * 3. * rhoB + C305 / C308) / (4. * Pi);
    matrix.upper[5] = C302 - C309;

    matrix.upper[6] = 0;

    matrix.upper[7] = 0;

    const double C310 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C311 = Pi * 4. * xc_math::pow(0.2195149727645171 * C310 / 1.245 + 1., 2);
    const double C312 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C313 = Pi * 4. * xc_math::pow(0.2195149727645171 * C312 / 1.245 + 1., 2);
    const double C314 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C315 =
        (0.2195149727645171 * C314 / 1.245 + 1.) * -1.7561197821161368 * C55 * 4. * sigmaBb;
    const double C316 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C317 = (C55 * C47 + 1e-16) * Pi * 4. * C315 / (2.49 * C316);
    const double C318 =
        C311 * (C55 * C47 + 1e-16) * 2. * 2 * C55 + 4. * (C313 * C55 + C317) * (C55 * C47 + 1e-16);
    const double C319 = 2.1863691287345903 * C55 * 3. * rhoB * 2.49 * C318;
    const double C320 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C321 = Pi * 4. * xc_math::pow(0.2195149727645171 * C320 / 1.245 + 1., 2);
    const double C322 = C321 * (C55 * C47 + 1e-16) * 2. * 2 * (C55 * C47 + 1e-16);
    const double C323 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C324 = Pi * 4. * xc_math::pow(0.2195149727645171 * C323 / 1.245 + 1., 2);
    const double C325 = C324 * (C55 * C47 + 1e-16) * 2. * 2 * (C55 * C47 + 1e-16);
    const double C326 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C327 = Pi * 4. * xc_math::pow(0.2195149727645171 * C326 / 1.245 + 1., 2);
    const double C328 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C329 = Pi * 4. * xc_math::pow(0.2195149727645171 * C328 / 1.245 + 1., 2);
    const double C330 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C331 =
        (0.2195149727645171 * C330 / 1.245 + 1.) * -1.7561197821161368 * C47 * 4. * sigmaBb;
    const double C332 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C333 = (C55 * C47 + 1e-16) * Pi * 4. * C331 / (2.49 * C332);
    const double C334 =
        C327 * (C55 * C47 + 1e-16) * 2. * 2 * C47 + 4. * (C329 * C47 + C333) * (C55 * C47 + 1e-16);
    const double C335 = 2.1863691287345903 * C55 * 3. * rhoB * 2.49 * C334;
    const double C336 = C67 * (C325 * 2.49 * 6.5591073862037709 * rhoB - C335);
    const double C337 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C338 = Pi * 4. * xc_math::pow(0.2195149727645171 * C337 / 1.245 + 1., 2);
    const double C339 = C338 * (C55 * C47 + 1e-16) * 2. * 2 * (C55 * C47 + 1e-16);
    const double C340 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C341 = Pi * 4. * xc_math::pow(0.2195149727645171 * C340 / 1.245 + 1., 2);
    const double C342 = C341 * (C55 * C47 + 1e-16) * 2. * 2 * (C55 * C47 + 1e-16);
    const double C343 =
        C336 / xc_math::pow(C339 * 2.49, 2) + 6.5591073862037709 * C55 / (C342 * 2.49);
    matrix.upper[8] = C64 * C319 / xc_math::pow(C322 * 2.49, 2) - C343;

    const double C344 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C345 = 3.5122395642322736 * (0.2195149727645171 * C344 / 1.245 + 1.) * 4.;
    const double C346 = C345 * Pi * 4. * rhoA * 3. * C54 * 2.1863691287345903;
    const double C347 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C348 = Pi * 4. * xc_math::pow(0.2195149727645171 * C347 / 1.245 + 1., 2);
    const double C349 = C348 * (C54 * C46 + 1e-16) * 2. * 2 * (C54 * C46 + 1e-16);
    matrix.upper[9] = C346 / (xc_math::pow(C349 * 2.49, 2) * 2. * 2);

    matrix.upper[10] = 0;

    matrix.upper[11] = 0;

    matrix.upper[12] = 0;

    matrix.upper[13] = 0;

    const double C350 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C351 = 3.5122395642322736 * (0.2195149727645171 * C350 / 1.245 + 1.) * 4.;
    const double C352 = C351 * Pi * 4. * rhoB * 3. * C55 * 2.1863691287345903;
    const double C353 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C354 = Pi * 4. * xc_math::pow(0.2195149727645171 * C353 / 1.245 + 1., 2);
    const double C355 = C354 * (C55 * C47 + 1e-16) * 2. * 2 * (C55 * C47 + 1e-16);
    matrix.upper[14] = C352 / (xc_math::pow(C355 * 2.49, 2) * 2. * 2);
}

} // namespace excgrid::device::kernels
