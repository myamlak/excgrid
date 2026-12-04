
// excgrid codegen source: the PBEsol GGA exchange functional (the PBE exchange
// form with mu = 10/81).
// J. P. Perdew et al., Phys. Rev. Lett. 100 (2008) 136406.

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
PbeSolExchange(double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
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

    const double C378 = 2. * rhoA;
    const double C379 = 2. * rhoB;
    const double C380 = 1. / 3.;
    const double C381 = xc_math::pow(Pi, 2);
    const double C382 = C381 * C378;
    const double C383 = C381 * C379;
    const double C384 = 3. * C382;
    const double C385 = 3. * C383;
    const double C386 = xc_math::pow(C384, C380);
    const double C387 = xc_math::pow(C385, C380);

    result.exc =
        -((1.804 - 0.804 / (10. *
                                xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                 (2. * (C387 * C379 + 1e-16)),
                                             2) /
                                0.65124e2 +
                            1.)) *
              rhoB * 3. * C387 +
          (1.804 - 0.804 / (10. *
                                xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                 (2. * (C386 * C378 + 1e-16)),
                                             2) /
                                0.65124e2 +
                            1.)) *
              rhoA * 3. * C386) /
        (4. * Pi);

    const double C389 = 2.;
    const double C390 = C381 * C389;
    const double C391 = 3. * C390;
    const double C392 =
        C380 * xc_math::pow(C384 + 6. * xc_math::pow(Pi, 2) * SigmaGuard, C380 - 1) * C391;

    result.vrhoA = -(
        C389 * rhoA * 3. * C386 * -0.3216e2 * C386 * (4. * sigmaAa + 4. * SigmaGuard) /
            (0.130248e3 * (C386 * C378 + 1e-16) * xc_math::pow(2. * (C386 * C378 + 1e-16), 2) *
             xc_math::pow(10. *
                                  xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                   (2. * (C386 * C378 + 1e-16)),
                                               2) /
                                  0.65124e2 +
                              1.,
                          2) *
             4. * Pi) +
        (C392 *
             ((1.804 - 0.804 / (10. *
                                    xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                     (2. * (C386 * C378 + 1e-16)),
                                                 2) /
                                    0.65124e2 +
                                1.)) *
                  3. * rhoA +
              rhoA * 3. * C386 * -0.3216e2 * C378 * (4. * sigmaAa + 4. * SigmaGuard) /
                  (0.130248e3 * (C386 * C378 + 1e-16) *
                   xc_math::pow(2. * (C386 * C378 + 1e-16), 2) *
                   xc_math::pow(10. *
                                        xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                         (2. * (C386 * C378 + 1e-16)),
                                                     2) /
                                        0.65124e2 +
                                    1.,
                                2))) +
         (1.804 - 0.804 / (10. *
                               xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                (2. * (C386 * C378 + 1e-16)),
                                            2) /
                               0.65124e2 +
                           1.)) *
             3. * C386) /
            (4. * Pi));

    const double C395 = 2.;
    const double C396 = C381 * C395;
    const double C397 = 3. * C396;
    const double C398 =
        C380 * xc_math::pow(C385 + 6. * xc_math::pow(Pi, 2) * SigmaGuard, C380 - 1) * C397;

    result.vrhoB = -(
        C395 * rhoB * 3. * C387 * -0.3216e2 * C387 * (4. * sigmaBb + 4. * SigmaGuard) /
            (0.130248e3 * (C387 * C379 + 1e-16) * xc_math::pow(2. * (C387 * C379 + 1e-16), 2) *
             xc_math::pow(10. *
                                  xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                   (2. * (C387 * C379 + 1e-16)),
                                               2) /
                                  0.65124e2 +
                              1.,
                          2) *
             4. * Pi) +
        (C398 *
             ((1.804 - 0.804 / (10. *
                                    xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                     (2. * (C387 * C379 + 1e-16)),
                                                 2) /
                                    0.65124e2 +
                                1.)) *
                  3. * rhoB +
              rhoB * 3. * C387 * -0.3216e2 * C379 * (4. * sigmaBb + 4. * SigmaGuard) /
                  (0.130248e3 * (C387 * C379 + 1e-16) *
                   xc_math::pow(2. * (C387 * C379 + 1e-16), 2) *
                   xc_math::pow(10. *
                                        xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                         (2. * (C387 * C379 + 1e-16)),
                                                     2) /
                                        0.65124e2 +
                                    1.,
                                2))) +
         (1.804 - 0.804 / (10. *
                               xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                (2. * (C387 * C379 + 1e-16)),
                                            2) /
                               0.65124e2 +
                           1.)) *
             3. * C387) /
            (4. * Pi));

    result.vsigmaAa =
        -0.6432e2 * C386 * 3. * rhoA /
        (Pi * 4. *
         xc_math::pow(10. *
                              xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                               (2. * (C386 * C378 + 1e-16)),
                                           2) /
                              0.65124e2 +
                          1.,
                      2) *
         (C386 * C378 + 1e-16) * 2. * 2 * (C386 * C378 + 1e-16) * 0.130248e3);

    result.vsigmaAb = 0;

    result.vsigmaBb =
        -0.6432e2 * C387 * 3. * rhoB /
        (Pi * 4. *
         xc_math::pow(10. *
                              xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                               (2. * (C387 * C379 + 1e-16)),
                                           2) /
                              0.65124e2 +
                          1.,
                      2) *
         (C387 * C379 + 1e-16) * 2. * 2 * (C387 * C379 + 1e-16) * 0.130248e3);

    return result;
}

EXCGRID_HD void PbeSolExchangeSecondDerivatives(double rhoA,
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
    const double C69 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C70 = Pi * xc_math::pow(10. * C69 / 0.65124e2 + 1., 2) *
                       xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C71 = sigmaAa * C54 * 0. * C60 / (C70 * (C54 * C46 + 1e-16) * 0.130248e3);
    const double C72 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C73 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C74 = 0.130248e3 * C72 * xc_math::pow(10. * C73 / 0.65124e2 + 1., 2);
    const double C75 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C76 = (1.804 - 0.804 / (10. * C75 / 0.65124e2 + 1.)) * 3. * rhoA;
    const double C77 = rhoA * 3. * C54 * -0.3216e2 * C46 * 4. * sigmaAa;
    const double C78 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C79 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C80 = 0.130248e3 * C78 * xc_math::pow(10. * C79 / 0.65124e2 + 1., 2);
    const double C81 = C63 * 0. * C46 * 4. * sigmaAa / C74 + (C76 + C77 / C80);
    const double C82 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C83 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C84 = C82 * xc_math::pow(10. * C83 / 0.65124e2 + 1., 2) * 4. * Pi;
    const double C85 = 0.130248e3 * C84 * C60 * 0. * C54 * 4. * sigmaAa;
    const double C86 = rhoA * 3. * C54 * -0.3216e2 * C54 * 4. * sigmaAa;
    const double C87 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C88 = sigmaAa * 4. * C54 * -80. * (10. * C87 / 0.65124e2 + 1.);
    const double C89 = (C54 * C46 + 1e-16) * 4. * C54 * 2. * (C54 * C46 + 1e-16);
    const double C90 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C91 = (C89 + C54 * xc_math::pow(2. * (C54 * C46 + 1e-16), 2)) *
                       xc_math::pow(10. * C90 / 0.65124e2 + 1., 2);
    const double C92 = C60 * C86 * 0.130248e3 * (C88 / 0.130248e3 + C91) * 4. * Pi;
    const double C93 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C94 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C95 = C93 * xc_math::pow(10. * C94 / 0.65124e2 + 1., 2) * 4. * Pi;
    const double C96 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C97 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C98 = 0.130248e3 * C96 * xc_math::pow(10. * C97 / 0.65124e2 + 1., 2);
    const double C99 = 3. * rhoA * -0.3216e2 * C54 * 4. * sigmaAa / C98;
    const double C100 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C101 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C102 = rhoA * 3. * C54 * -0.12864e3 * sigmaAa + 0. * C46 * 4. * sigmaAa;
    const double C103 = C100 * xc_math::pow(10. * C101 / 0.65124e2 + 1., 2) * C102;
    const double C104 = rhoA * 3. * C54 * -0.3216e2 * C46 * 4. * sigmaAa;
    const double C105 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C106 = sigmaAa * 4. * C54 * -80. * (10. * C105 / 0.65124e2 + 1.);
    const double C107 = (C54 * C46 + 1e-16) * 4. * C54 * 2. * (C54 * C46 + 1e-16);
    const double C108 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C109 = (C107 + C54 * xc_math::pow(2. * (C54 * C46 + 1e-16), 2)) *
                        xc_math::pow(10. * C108 / 0.65124e2 + 1., 2);
    const double C110 = 0.130248e3 * C103 - C104 * 0.130248e3 * (C106 / 0.130248e3 + C109);
    const double C111 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C112 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C113 = 0.130248e3 * C111 * xc_math::pow(10. * C112 / 0.65124e2 + 1., 2);
    const double C114 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C115 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C116 = 0.130248e3 * C114 * xc_math::pow(10. * C115 / 0.65124e2 + 1., 2);
    const double C117 = 3. * C54 * -0.3216e2 * C54 * 4. * sigmaAa / C116;
    const double C118 = (C63 * (C99 + C110 / xc_math::pow(C113, 2)) + C117) / (4. * Pi);
    const double C119 = ((C85 - C92) / xc_math::pow(0.130248e3 * C95, 2) + C118) * C60;
    const double C120 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C121 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C122 = C120 * xc_math::pow(10. * C121 / 0.65124e2 + 1., 2) * 4. * Pi;
    const double C123 =
        rhoA * 3. * C54 * -0.12864e3 * sigmaAa + 3. * rhoA * -0.3216e2 * C54 * 4. * sigmaAa;
    const double C124 = rhoA * 3. * C54 * -0.3216e2 * C54 * 4. * sigmaAa;
    const double C125 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C126 = sigmaAa * 4. * C46 * -80. * (10. * C125 / 0.65124e2 + 1.);
    const double C127 = (C54 * C46 + 1e-16) * 4. * C46 * 2. * (C54 * C46 + 1e-16);
    const double C128 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C129 = (C127 + C46 * xc_math::pow(2. * (C54 * C46 + 1e-16), 2)) *
                        xc_math::pow(10. * C128 / 0.65124e2 + 1., 2);
    const double C130 = C60 * C124 * 0.130248e3 * (C126 / 0.130248e3 + C129) * 4. * Pi;
    const double C131 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C132 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C133 = C131 * xc_math::pow(10. * C132 / 0.65124e2 + 1., 2) * 4. * Pi;
    const double C134 =
        (0.130248e3 * C122 * C60 * C123 - C130) / xc_math::pow(0.130248e3 * C133, 2);
    const double C135 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C136 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C137 = 0.130248e3 * C135 * xc_math::pow(10. * C136 / 0.65124e2 + 1., 2);
    const double C138 = 3. * rhoA * -0.3216e2 * C46 * 4. * sigmaAa / C137;
    const double C139 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C140 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C141 = C139 * xc_math::pow(10. * C140 / 0.65124e2 + 1., 2) * 3. * rhoA *
                        -0.3216e2 * C46 * 4. * sigmaAa;
    const double C142 = rhoA * 3. * C54 * -0.3216e2 * C46 * 4. * sigmaAa;
    const double C143 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C144 = sigmaAa * 4. * C46 * -80. * (10. * C143 / 0.65124e2 + 1.);
    const double C145 = (C54 * C46 + 1e-16) * 4. * C46 * 2. * (C54 * C46 + 1e-16);
    const double C146 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C147 = (C145 + C46 * xc_math::pow(2. * (C54 * C46 + 1e-16), 2)) *
                        xc_math::pow(10. * C146 / 0.65124e2 + 1., 2);
    const double C148 = 0.130248e3 * C141 - C142 * 0.130248e3 * (C144 / 0.130248e3 + C147);
    const double C149 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C150 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C151 = 0.130248e3 * C149 * xc_math::pow(10. * C150 / 0.65124e2 + 1., 2);
    const double C152 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C153 = 3. * (1.804 - 0.804 / (10. * C152 / 0.65124e2 + 1.));
    const double C154 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C155 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C156 = 0.130248e3 * C154 * xc_math::pow(10. * C155 / 0.65124e2 + 1., 2);
    const double C157 = 3. * C54 * -0.3216e2 * C46 * 4. * sigmaAa / C156;
    const double C158 = (C63 * (C138 + C148 / xc_math::pow(C151, 2)) + (C153 + C157)) / (4. * Pi);
    const double C159 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C160 = Pi * xc_math::pow(10. * C159 / 0.65124e2 + 1., 2) *
                        xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C161 =
        sigmaAa * C54 * -0.3216e2 * C54 * 3. * C60 / (C160 * (C54 * C46 + 1e-16) * 0.130248e3);
    const double C162 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C163 = 3. * (1.804 - 0.804 / (10. * C162 / 0.65124e2 + 1.));
    const double C164 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C165 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C166 = 0.130248e3 * C164 * xc_math::pow(10. * C165 / 0.65124e2 + 1., 2);
    const double C167 = 3. * C54 * -0.3216e2 * C46 * 4. * sigmaAa / C166;
    const double C168 = (C134 + C158) * C63 + (C161 + C63 * (C163 + C167) / (4. * Pi));
    matrix.upper[0] = -((C71 + C81 / (4. * Pi)) * C68 + (C119 + C168));

    const double C169 = C60 * 0. * C54 * 4. * sigmaAa + C63 * 0. * C46 * 4. * sigmaAa;
    const double C170 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C171 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C172 = C170 * xc_math::pow(10. * C171 / 0.65124e2 + 1., 2) * 4. * Pi;
    matrix.upper[1] = -C169 / (0.130248e3 * C172);

    const double C173 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C174 =
        Pi * 4. * xc_math::pow(10. * C173 / 0.65124e2 + 1., 2) * (C54 * C46 + 1e-16);
    const double C175 = C174 * 2. * 2 * (C54 * C46 + 1e-16) * 0.130248e3;
    const double C176 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C177 =
        Pi * 4. * xc_math::pow(10. * C176 / 0.65124e2 + 1., 2) * (C54 * C46 + 1e-16);
    const double C178 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C179 = Pi * 4. * xc_math::pow(10. * C178 / 0.65124e2 + 1., 2) * C54;
    const double C180 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C181 = sigmaAa * 4. * C54 * -80. * (10. * C180 / 0.65124e2 + 1.);
    const double C182 = C181 * 4. * Pi / (xc_math::pow(2. * (C54 * C46 + 1e-16), 2) * 0.130248e3);
    const double C183 = C177 * 2. * 2 * C54 + 4. * (C179 + C182) * (C54 * C46 + 1e-16);
    const double C184 = 0.6432e2 * C54 * 3. * rhoA * 0.130248e3 * C183;
    const double C185 = C60 * (C175 * (0. * C54 + 0. * C54 * rhoA) - C184);
    const double C186 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C187 =
        Pi * 4. * xc_math::pow(10. * C186 / 0.65124e2 + 1., 2) * (C54 * C46 + 1e-16);
    const double C188 = C187 * 2. * 2 * (C54 * C46 + 1e-16) * 0.130248e3;
    const double C189 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C190 =
        Pi * 4. * xc_math::pow(10. * C189 / 0.65124e2 + 1., 2) * (C54 * C46 + 1e-16);
    const double C191 = C190 * 2. * 2 * (C54 * C46 + 1e-16) * 0.130248e3;
    const double C192 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C193 =
        Pi * 4. * xc_math::pow(10. * C192 / 0.65124e2 + 1., 2) * (C54 * C46 + 1e-16);
    const double C194 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C195 = Pi * 4. * xc_math::pow(10. * C194 / 0.65124e2 + 1., 2) * C46;
    const double C196 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C197 = sigmaAa * 4. * C46 * -80. * (10. * C196 / 0.65124e2 + 1.);
    const double C198 = C197 * 4. * Pi / (xc_math::pow(2. * (C54 * C46 + 1e-16), 2) * 0.130248e3);
    const double C199 = C193 * 2. * 2 * C46 + 4. * (C195 + C198) * (C54 * C46 + 1e-16);
    const double C200 = 0.6432e2 * C54 * 3. * rhoA * 0.130248e3 * C199;
    const double C201 = C191 * (0. * C54 + (0. * C54 + 0.19296e3) * rhoA) - C200;
    const double C202 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C203 =
        Pi * 4. * xc_math::pow(10. * C202 / 0.65124e2 + 1., 2) * (C54 * C46 + 1e-16);
    const double C204 = C203 * 2. * 2 * (C54 * C46 + 1e-16) * 0.130248e3;
    const double C205 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C206 =
        Pi * 4. * xc_math::pow(10. * C205 / 0.65124e2 + 1., 2) * (C54 * C46 + 1e-16);
    const double C207 = C206 * 2. * 2 * (C54 * C46 + 1e-16) * 0.130248e3;
    const double C208 =
        C63 * C201 / xc_math::pow(C204, 2) + (0.19296e3 * C54 + 0. * C54 * rhoA) / C207;
    matrix.upper[2] = -(C185 / xc_math::pow(C188, 2) + C208);

    matrix.upper[3] = 0;

    const double C47 = 2. * rhoB;
    const double C51 = C49 * C47;
    const double C53 = 3. * C51;
    const double C55 = xc_math::pow(C53, C48);
    const double C209 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C210 =
        Pi * 4. * xc_math::pow(10. * C209 / 0.65124e2 + 1., 2) * (C55 * C47 + 1e-16);
    const double C211 = C210 * 2. * 2 * (C55 * C47 + 1e-16) * 0.130248e3;
    matrix.upper[4] = -(0. * C55 + 0. * C55 * rhoB) / C211;

    const double C64 = 2.;
    const double C65 = C49 * C64;
    const double C66 = 3. * C65;
    const double C67 = C48 * xc_math::pow(C53, C48 - 1) * C66;
    const double C212 = C48 * (C48 - 1) * xc_math::pow(C53, C48 - 2) * xc_math::pow(C66, 2);
    const double C213 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C214 = Pi * xc_math::pow(10. * C213 / 0.65124e2 + 1., 2) *
                        xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C215 = sigmaBb * C55 * 0. * C64 / (C214 * (C55 * C47 + 1e-16) * 0.130248e3);
    const double C216 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C217 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C218 = 0.130248e3 * C216 * xc_math::pow(10. * C217 / 0.65124e2 + 1., 2);
    const double C219 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C220 = (1.804 - 0.804 / (10. * C219 / 0.65124e2 + 1.)) * 3. * rhoB;
    const double C221 = rhoB * 3. * C55 * -0.3216e2 * C47 * 4. * sigmaBb;
    const double C222 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C223 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C224 = 0.130248e3 * C222 * xc_math::pow(10. * C223 / 0.65124e2 + 1., 2);
    const double C225 = C67 * 0. * C47 * 4. * sigmaBb / C218 + (C220 + C221 / C224);
    const double C226 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C227 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C228 = C226 * xc_math::pow(10. * C227 / 0.65124e2 + 1., 2) * 4. * Pi;
    const double C229 = 0.130248e3 * C228 * C64 * 0. * C55 * 4. * sigmaBb;
    const double C230 = rhoB * 3. * C55 * -0.3216e2 * C55 * 4. * sigmaBb;
    const double C231 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C232 = sigmaBb * 4. * C55 * -80. * (10. * C231 / 0.65124e2 + 1.);
    const double C233 = (C55 * C47 + 1e-16) * 4. * C55 * 2. * (C55 * C47 + 1e-16);
    const double C234 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C235 = (C233 + C55 * xc_math::pow(2. * (C55 * C47 + 1e-16), 2)) *
                        xc_math::pow(10. * C234 / 0.65124e2 + 1., 2);
    const double C236 = C64 * C230 * 0.130248e3 * (C232 / 0.130248e3 + C235) * 4. * Pi;
    const double C237 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C238 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C239 = C237 * xc_math::pow(10. * C238 / 0.65124e2 + 1., 2) * 4. * Pi;
    const double C240 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C241 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C242 = 0.130248e3 * C240 * xc_math::pow(10. * C241 / 0.65124e2 + 1., 2);
    const double C243 = 3. * rhoB * -0.3216e2 * C55 * 4. * sigmaBb / C242;
    const double C244 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C245 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C246 = rhoB * 3. * C55 * -0.12864e3 * sigmaBb + 0. * C47 * 4. * sigmaBb;
    const double C247 = C244 * xc_math::pow(10. * C245 / 0.65124e2 + 1., 2) * C246;
    const double C248 = rhoB * 3. * C55 * -0.3216e2 * C47 * 4. * sigmaBb;
    const double C249 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C250 = sigmaBb * 4. * C55 * -80. * (10. * C249 / 0.65124e2 + 1.);
    const double C251 = (C55 * C47 + 1e-16) * 4. * C55 * 2. * (C55 * C47 + 1e-16);
    const double C252 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C253 = (C251 + C55 * xc_math::pow(2. * (C55 * C47 + 1e-16), 2)) *
                        xc_math::pow(10. * C252 / 0.65124e2 + 1., 2);
    const double C254 = 0.130248e3 * C247 - C248 * 0.130248e3 * (C250 / 0.130248e3 + C253);
    const double C255 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C256 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C257 = 0.130248e3 * C255 * xc_math::pow(10. * C256 / 0.65124e2 + 1., 2);
    const double C258 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C259 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C260 = 0.130248e3 * C258 * xc_math::pow(10. * C259 / 0.65124e2 + 1., 2);
    const double C261 = 3. * C55 * -0.3216e2 * C55 * 4. * sigmaBb / C260;
    const double C262 = (C67 * (C243 + C254 / xc_math::pow(C257, 2)) + C261) / (4. * Pi);
    const double C263 = ((C229 - C236) / xc_math::pow(0.130248e3 * C239, 2) + C262) * C64;
    const double C264 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C265 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C266 = C264 * xc_math::pow(10. * C265 / 0.65124e2 + 1., 2) * 4. * Pi;
    const double C267 =
        rhoB * 3. * C55 * -0.12864e3 * sigmaBb + 3. * rhoB * -0.3216e2 * C55 * 4. * sigmaBb;
    const double C268 = rhoB * 3. * C55 * -0.3216e2 * C55 * 4. * sigmaBb;
    const double C269 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C270 = sigmaBb * 4. * C47 * -80. * (10. * C269 / 0.65124e2 + 1.);
    const double C271 = (C55 * C47 + 1e-16) * 4. * C47 * 2. * (C55 * C47 + 1e-16);
    const double C272 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C273 = (C271 + C47 * xc_math::pow(2. * (C55 * C47 + 1e-16), 2)) *
                        xc_math::pow(10. * C272 / 0.65124e2 + 1., 2);
    const double C274 = C64 * C268 * 0.130248e3 * (C270 / 0.130248e3 + C273) * 4. * Pi;
    const double C275 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C276 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C277 = C275 * xc_math::pow(10. * C276 / 0.65124e2 + 1., 2) * 4. * Pi;
    const double C278 =
        (0.130248e3 * C266 * C64 * C267 - C274) / xc_math::pow(0.130248e3 * C277, 2);
    const double C279 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C280 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C281 = 0.130248e3 * C279 * xc_math::pow(10. * C280 / 0.65124e2 + 1., 2);
    const double C282 = 3. * rhoB * -0.3216e2 * C47 * 4. * sigmaBb / C281;
    const double C283 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C284 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C285 = C283 * xc_math::pow(10. * C284 / 0.65124e2 + 1., 2) * 3. * rhoB *
                        -0.3216e2 * C47 * 4. * sigmaBb;
    const double C286 = rhoB * 3. * C55 * -0.3216e2 * C47 * 4. * sigmaBb;
    const double C287 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C288 = sigmaBb * 4. * C47 * -80. * (10. * C287 / 0.65124e2 + 1.);
    const double C289 = (C55 * C47 + 1e-16) * 4. * C47 * 2. * (C55 * C47 + 1e-16);
    const double C290 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C291 = (C289 + C47 * xc_math::pow(2. * (C55 * C47 + 1e-16), 2)) *
                        xc_math::pow(10. * C290 / 0.65124e2 + 1., 2);
    const double C292 = 0.130248e3 * C285 - C286 * 0.130248e3 * (C288 / 0.130248e3 + C291);
    const double C293 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C294 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C295 = 0.130248e3 * C293 * xc_math::pow(10. * C294 / 0.65124e2 + 1., 2);
    const double C296 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C297 = 3. * (1.804 - 0.804 / (10. * C296 / 0.65124e2 + 1.));
    const double C298 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C299 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C300 = 0.130248e3 * C298 * xc_math::pow(10. * C299 / 0.65124e2 + 1., 2);
    const double C301 = 3. * C55 * -0.3216e2 * C47 * 4. * sigmaBb / C300;
    const double C302 = (C67 * (C282 + C292 / xc_math::pow(C295, 2)) + (C297 + C301)) / (4. * Pi);
    const double C303 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C304 = Pi * xc_math::pow(10. * C303 / 0.65124e2 + 1., 2) *
                        xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C305 =
        sigmaBb * C55 * -0.3216e2 * C55 * 3. * C64 / (C304 * (C55 * C47 + 1e-16) * 0.130248e3);
    const double C306 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C307 = 3. * (1.804 - 0.804 / (10. * C306 / 0.65124e2 + 1.));
    const double C308 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C309 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C310 = 0.130248e3 * C308 * xc_math::pow(10. * C309 / 0.65124e2 + 1., 2);
    const double C311 = 3. * C55 * -0.3216e2 * C47 * 4. * sigmaBb / C310;
    const double C312 = (C278 + C302) * C67 + (C305 + C67 * (C307 + C311) / (4. * Pi));
    matrix.upper[5] = -((C215 + C225 / (4. * Pi)) * C212 + (C263 + C312));

    const double C313 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C314 =
        Pi * 4. * xc_math::pow(10. * C313 / 0.65124e2 + 1., 2) * (C54 * C46 + 1e-16);
    const double C315 = C314 * 2. * 2 * (C54 * C46 + 1e-16) * 0.130248e3;
    matrix.upper[6] = -(0. * C54 + 0. * C54 * rhoA) / C315;

    matrix.upper[7] = 0;

    const double C316 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C317 =
        Pi * 4. * xc_math::pow(10. * C316 / 0.65124e2 + 1., 2) * (C55 * C47 + 1e-16);
    const double C318 = C317 * 2. * 2 * (C55 * C47 + 1e-16) * 0.130248e3;
    const double C319 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C320 =
        Pi * 4. * xc_math::pow(10. * C319 / 0.65124e2 + 1., 2) * (C55 * C47 + 1e-16);
    const double C321 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C322 = Pi * 4. * xc_math::pow(10. * C321 / 0.65124e2 + 1., 2) * C55;
    const double C323 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C324 = sigmaBb * 4. * C55 * -80. * (10. * C323 / 0.65124e2 + 1.);
    const double C325 = C324 * 4. * Pi / (xc_math::pow(2. * (C55 * C47 + 1e-16), 2) * 0.130248e3);
    const double C326 = C320 * 2. * 2 * C55 + 4. * (C322 + C325) * (C55 * C47 + 1e-16);
    const double C327 = 0.6432e2 * C55 * 3. * rhoB * 0.130248e3 * C326;
    const double C328 = C64 * (C318 * (0. * C55 + 0. * C55 * rhoB) - C327);
    const double C329 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C330 =
        Pi * 4. * xc_math::pow(10. * C329 / 0.65124e2 + 1., 2) * (C55 * C47 + 1e-16);
    const double C331 = C330 * 2. * 2 * (C55 * C47 + 1e-16) * 0.130248e3;
    const double C332 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C333 =
        Pi * 4. * xc_math::pow(10. * C332 / 0.65124e2 + 1., 2) * (C55 * C47 + 1e-16);
    const double C334 = C333 * 2. * 2 * (C55 * C47 + 1e-16) * 0.130248e3;
    const double C335 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C336 =
        Pi * 4. * xc_math::pow(10. * C335 / 0.65124e2 + 1., 2) * (C55 * C47 + 1e-16);
    const double C337 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C338 = Pi * 4. * xc_math::pow(10. * C337 / 0.65124e2 + 1., 2) * C47;
    const double C339 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C340 = sigmaBb * 4. * C47 * -80. * (10. * C339 / 0.65124e2 + 1.);
    const double C341 = C340 * 4. * Pi / (xc_math::pow(2. * (C55 * C47 + 1e-16), 2) * 0.130248e3);
    const double C342 = C336 * 2. * 2 * C47 + 4. * (C338 + C341) * (C55 * C47 + 1e-16);
    const double C343 = 0.6432e2 * C55 * 3. * rhoB * 0.130248e3 * C342;
    const double C344 = C334 * (0. * C55 + (0. * C55 + 0.19296e3) * rhoB) - C343;
    const double C345 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C346 =
        Pi * 4. * xc_math::pow(10. * C345 / 0.65124e2 + 1., 2) * (C55 * C47 + 1e-16);
    const double C347 = C346 * 2. * 2 * (C55 * C47 + 1e-16) * 0.130248e3;
    const double C348 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C349 =
        Pi * 4. * xc_math::pow(10. * C348 / 0.65124e2 + 1., 2) * (C55 * C47 + 1e-16);
    const double C350 = C349 * 2. * 2 * (C55 * C47 + 1e-16) * 0.130248e3;
    const double C351 =
        C67 * C344 / xc_math::pow(C347, 2) + (0.19296e3 * C55 + 0. * C55 * rhoB) / C350;
    matrix.upper[8] = -(C328 / xc_math::pow(C331, 2) + C351);

    const double C352 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C353 =
        Pi * 4. * xc_math::pow(10. * C352 / 0.65124e2 + 1., 2) * (C54 * C46 + 1e-16);
    const double C354 = C353 * 2. * 2 * (C54 * C46 + 1e-16) * 0.130248e3;
    const double C355 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C356 = 160. * (10. * C355 / 0.65124e2 + 1.) * 4. * Pi;
    const double C357 = C356 * 4. * rhoA * 3. * C54 * 0.6432e2 / (2. * 2);
    const double C358 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C359 =
        Pi * 4. * xc_math::pow(10. * C358 / 0.65124e2 + 1., 2) * (C54 * C46 + 1e-16);
    const double C360 = C359 * 2. * 2 * (C54 * C46 + 1e-16) * 0.130248e3;
    const double C361 = (C354 * (0. * C54 + 0. * C54 * rhoA) - C357) / xc_math::pow(C360, 2);
    matrix.upper[9] = -C361;

    const double C362 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C363 =
        Pi * 4. * xc_math::pow(10. * C362 / 0.65124e2 + 1., 2) * (C54 * C46 + 1e-16);
    const double C364 = C363 * 2. * 2 * (C54 * C46 + 1e-16) * 0.130248e3;
    matrix.upper[10] = -(0. * C54 + 0. * C54 * rhoA) / C364;

    const double C365 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C366 =
        Pi * 4. * xc_math::pow(10. * C365 / 0.65124e2 + 1., 2) * (C54 * C46 + 1e-16);
    const double C367 = C366 * 2. * 2 * (C54 * C46 + 1e-16) * 0.130248e3;
    matrix.upper[11] = -(0. * C54 + 0. * C54 * rhoA) / C367;

    matrix.upper[12] = 0;

    matrix.upper[13] = 0;

    const double C368 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C369 =
        Pi * 4. * xc_math::pow(10. * C368 / 0.65124e2 + 1., 2) * (C55 * C47 + 1e-16);
    const double C370 = C369 * 2. * 2 * (C55 * C47 + 1e-16) * 0.130248e3;
    const double C371 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C372 = 160. * (10. * C371 / 0.65124e2 + 1.) * 4. * Pi;
    const double C373 = C372 * 4. * rhoB * 3. * C55 * 0.6432e2 / (2. * 2);
    const double C374 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C375 =
        Pi * 4. * xc_math::pow(10. * C374 / 0.65124e2 + 1., 2) * (C55 * C47 + 1e-16);
    const double C376 = C375 * 2. * 2 * (C55 * C47 + 1e-16) * 0.130248e3;
    const double C377 = (C370 * (0. * C55 + 0. * C55 * rhoB) - C373) / xc_math::pow(C376, 2);
    matrix.upper[14] = -C377;
}

} // namespace excgrid::device::kernels
