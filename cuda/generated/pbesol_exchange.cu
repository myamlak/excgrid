
// excgrid codegen source: the PBEsol GGA exchange functional (the PBE exchange
// form with mu = 10/81).
// J. P. Perdew et al., Phys. Rev. Lett. 100 (2008) 136406.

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

EXCGRID_HD void PbeSolExchangeSecondDerivatives(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb, double (&upper)[15]) {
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
    upper[0] = -((C71 + C81 / (4. * Pi)) * C68 + (C119 + C168));

    const double C169 = C60 * 0. * C54 * 4. * sigmaAa + C63 * 0. * C46 * 4. * sigmaAa;
    const double C170 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C171 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C172 = C170 * xc_math::pow(10. * C171 / 0.65124e2 + 1., 2) * 4. * Pi;
    upper[1] = -C169 / (0.130248e3 * C172);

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
    upper[2] = -(C185 / xc_math::pow(C188, 2) + C208);

    upper[3] = 0;

    const double C47 = 2. * rhoB;
    const double C51 = C49 * C47;
    const double C53 = 3. * C51;
    const double C55 = xc_math::pow(C53, C48);
    const double C209 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C210 =
        Pi * 4. * xc_math::pow(10. * C209 / 0.65124e2 + 1., 2) * (C55 * C47 + 1e-16);
    const double C211 = C210 * 2. * 2 * (C55 * C47 + 1e-16) * 0.130248e3;
    upper[4] = -(0. * C55 + 0. * C55 * rhoB) / C211;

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
    upper[5] = -((C215 + C225 / (4. * Pi)) * C212 + (C263 + C312));

    const double C313 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C314 =
        Pi * 4. * xc_math::pow(10. * C313 / 0.65124e2 + 1., 2) * (C54 * C46 + 1e-16);
    const double C315 = C314 * 2. * 2 * (C54 * C46 + 1e-16) * 0.130248e3;
    upper[6] = -(0. * C54 + 0. * C54 * rhoA) / C315;

    upper[7] = 0;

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
    upper[8] = -(C328 / xc_math::pow(C331, 2) + C351);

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
    upper[9] = -C361;

    const double C362 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C363 =
        Pi * 4. * xc_math::pow(10. * C362 / 0.65124e2 + 1., 2) * (C54 * C46 + 1e-16);
    const double C364 = C363 * 2. * 2 * (C54 * C46 + 1e-16) * 0.130248e3;
    upper[10] = -(0. * C54 + 0. * C54 * rhoA) / C364;

    const double C365 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C366 =
        Pi * 4. * xc_math::pow(10. * C365 / 0.65124e2 + 1., 2) * (C54 * C46 + 1e-16);
    const double C367 = C366 * 2. * 2 * (C54 * C46 + 1e-16) * 0.130248e3;
    upper[11] = -(0. * C54 + 0. * C54 * rhoA) / C367;

    upper[12] = 0;

    upper[13] = 0;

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
    upper[14] = -C377;
}

EXCGRID_HD void PbeSolExchangeThirdDerivatives(double rhoA,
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

    const double C401 = 2. * rhoA;
    const double C403 = 1. / 3.;
    const double C404 = xc_math::pow(Pi, 2);
    const double C405 = C404 * C401;
    const double C407 = 3. * C405;
    const double C409 = xc_math::pow(C407, C403);
    const double C412 = 2.;
    const double C413 = C404 * C412;
    const double C414 = 3. * C413;
    const double C415 = C403 * xc_math::pow(C407, C403 - 1) * C414;
    const double C521 = C403 * (C403 - 1) * xc_math::pow(C407, C403 - 2) * xc_math::pow(C414, 2);
    const double C420 = C403 * (C403 - 1) * xc_math::pow(C407, C403 - 2) * xc_math::pow(C414, 2);
    const double C421 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C422 = Pi * xc_math::pow(10. * C421 / 0.65124e2 + 1., 2) *
                        xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C423 = sigmaAa * C409 * 0. * C412 / (C422 * (C409 * C401 + 1e-16) * 0.130248e3);
    const double C424 = (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C425 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C426 = 0.130248e3 * C424 * xc_math::pow(10. * C425 / 0.65124e2 + 1., 2);
    const double C427 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C428 = (1.804 - 0.804 / (10. * C427 / 0.65124e2 + 1.)) * 3. * rhoA;
    const double C429 = rhoA * 3. * C409 * -0.3216e2 * C401 * 4. * sigmaAa;
    const double C430 = (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C431 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C432 = 0.130248e3 * C430 * xc_math::pow(10. * C431 / 0.65124e2 + 1., 2);
    const double C433 = C415 * 0. * C401 * 4. * sigmaAa / C426 + (C428 + C429 / C432);
    const double C434 = (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C435 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C436 = C434 * xc_math::pow(10. * C435 / 0.65124e2 + 1., 2) * 4. * Pi;
    const double C437 = 0.130248e3 * C436 * C412 * 0. * C409 * 4. * sigmaAa;
    const double C438 = rhoA * 3. * C409 * -0.3216e2 * C409 * 4. * sigmaAa;
    const double C439 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C440 = sigmaAa * 4. * C409 * -80. * (10. * C439 / 0.65124e2 + 1.);
    const double C441 = (C409 * C401 + 1e-16) * 4. * C409 * 2. * (C409 * C401 + 1e-16);
    const double C442 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C443 = (C441 + C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                        xc_math::pow(10. * C442 / 0.65124e2 + 1., 2);
    const double C444 = C412 * C438 * 0.130248e3 * (C440 / 0.130248e3 + C443) * 4. * Pi;
    const double C445 = (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C446 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C447 = C445 * xc_math::pow(10. * C446 / 0.65124e2 + 1., 2) * 4. * Pi;
    const double C448 = (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C449 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C450 = 0.130248e3 * C448 * xc_math::pow(10. * C449 / 0.65124e2 + 1., 2);
    const double C451 = 3. * rhoA * -0.3216e2 * C409 * 4. * sigmaAa / C450;
    const double C452 = (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C453 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C454 = rhoA * 3. * C409 * -0.12864e3 * sigmaAa + 0. * C401 * 4. * sigmaAa;
    const double C455 = C452 * xc_math::pow(10. * C453 / 0.65124e2 + 1., 2) * C454;
    const double C456 = rhoA * 3. * C409 * -0.3216e2 * C401 * 4. * sigmaAa;
    const double C457 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C458 = sigmaAa * 4. * C409 * -80. * (10. * C457 / 0.65124e2 + 1.);
    const double C459 = (C409 * C401 + 1e-16) * 4. * C409 * 2. * (C409 * C401 + 1e-16);
    const double C460 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C461 = (C459 + C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                        xc_math::pow(10. * C460 / 0.65124e2 + 1., 2);
    const double C462 = 0.130248e3 * C455 - C456 * 0.130248e3 * (C458 / 0.130248e3 + C461);
    const double C463 = (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C464 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C465 = 0.130248e3 * C463 * xc_math::pow(10. * C464 / 0.65124e2 + 1., 2);
    const double C466 = (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C467 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C468 = 0.130248e3 * C466 * xc_math::pow(10. * C467 / 0.65124e2 + 1., 2);
    const double C472 = (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C473 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C474 = C472 * xc_math::pow(10. * C473 / 0.65124e2 + 1., 2) * 4. * Pi;
    const double C475 =
        rhoA * 3. * C409 * -0.12864e3 * sigmaAa + 3. * rhoA * -0.3216e2 * C409 * 4. * sigmaAa;
    const double C476 = rhoA * 3. * C409 * -0.3216e2 * C409 * 4. * sigmaAa;
    const double C477 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C478 = sigmaAa * 4. * C401 * -80. * (10. * C477 / 0.65124e2 + 1.);
    const double C479 = (C409 * C401 + 1e-16) * 4. * C401 * 2. * (C409 * C401 + 1e-16);
    const double C480 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C481 = (C479 + C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                        xc_math::pow(10. * C480 / 0.65124e2 + 1., 2);
    const double C482 = C412 * C476 * 0.130248e3 * (C478 / 0.130248e3 + C481) * 4. * Pi;
    const double C483 = (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C484 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C485 = C483 * xc_math::pow(10. * C484 / 0.65124e2 + 1., 2) * 4. * Pi;
    const double C486 =
        (0.130248e3 * C474 * C412 * C475 - C482) / xc_math::pow(0.130248e3 * C485, 2);
    const double C487 = (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C488 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C489 = 0.130248e3 * C487 * xc_math::pow(10. * C488 / 0.65124e2 + 1., 2);
    const double C490 = 3. * rhoA * -0.3216e2 * C401 * 4. * sigmaAa / C489;
    const double C491 = (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C492 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C493 = C491 * xc_math::pow(10. * C492 / 0.65124e2 + 1., 2) * 3. * rhoA *
                        -0.3216e2 * C401 * 4. * sigmaAa;
    const double C494 = rhoA * 3. * C409 * -0.3216e2 * C401 * 4. * sigmaAa;
    const double C495 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C496 = sigmaAa * 4. * C401 * -80. * (10. * C495 / 0.65124e2 + 1.);
    const double C497 = (C409 * C401 + 1e-16) * 4. * C401 * 2. * (C409 * C401 + 1e-16);
    const double C498 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C499 = (C497 + C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                        xc_math::pow(10. * C498 / 0.65124e2 + 1., 2);
    const double C500 = 0.130248e3 * C493 - C494 * 0.130248e3 * (C496 / 0.130248e3 + C499);
    const double C501 = (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C502 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C503 = 0.130248e3 * C501 * xc_math::pow(10. * C502 / 0.65124e2 + 1., 2);
    const double C504 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C505 = 3. * (1.804 - 0.804 / (10. * C504 / 0.65124e2 + 1.));
    const double C506 = (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C507 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C508 = 0.130248e3 * C506 * xc_math::pow(10. * C507 / 0.65124e2 + 1., 2);
    const double C509 = 3. * C409 * -0.3216e2 * C401 * 4. * sigmaAa / C508;
    const double C510 = (C415 * (C490 + C500 / xc_math::pow(C503, 2)) + (C505 + C509)) / (4. * Pi);
    const double C511 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C512 = Pi * xc_math::pow(10. * C511 / 0.65124e2 + 1., 2) *
                        xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C514 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C515 = 3. * (1.804 - 0.804 / (10. * C514 / 0.65124e2 + 1.));
    const double C516 = (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C517 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C518 = 0.130248e3 * C516 * xc_math::pow(10. * C517 / 0.65124e2 + 1., 2);
    const double C519 = 3. * C409 * -0.3216e2 * C401 * 4. * sigmaAa / C518;
    const double C523 = C403 * (C403 - 1) * (C403 - 2) * xc_math::pow(C407, C403 - 3) *
                        xc_math::pow(C414, 2) * C414;
    const double C524 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C525 = (C524 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2) * Pi * 20. *
                             (10. * C421 / 0.65124e2 + 1.) / 0.65124e2 +
                         Pi * xc_math::pow(10. * C421 / 0.65124e2 + 1., 2) * 4. * C401 * 2. *
                             (C409 * C401 + 1e-16) * C415) +
                        Pi * xc_math::pow(10. * C421 / 0.65124e2 + 1., 2) * 4. * C409 * 2. *
                            (C409 * C401 + 1e-16) * C412;
    const double C526 = ((0. * sigmaAa * C409 / (C422 * (C409 * C401 + 1e-16) * 0.130248e3) +
                          C415 *
                              (C422 * (C409 * C401 + 1e-16) * 0.130248e3 *
                                   (0. * sigmaAa * C409 + 0. * sigmaAa * C412) -
                               sigmaAa * C409 * 0. * C412 * 0.130248e3 * C422 * C401) /
                              xc_math::pow(C422 * (C409 * C401 + 1e-16) * 0.130248e3, 2)) +
                         C525 *
                             (C422 * (C409 * C401 + 1e-16) * 0.130248e3 * 0. * sigmaAa * C409 -
                              sigmaAa * C409 * 0. * C412 * 0.130248e3 * (C409 * C401 + 1e-16)) /
                             xc_math::pow(C422 * (C409 * C401 + 1e-16) * 0.130248e3, 2)) +
                        C412 *
                            (C422 * (C409 * C401 + 1e-16) * 0.130248e3 * 0. * sigmaAa * C409 -
                             sigmaAa * C409 * 0. * C412 * 0.130248e3 * C422 * C409) /
                            xc_math::pow(C422 * (C409 * C401 + 1e-16) * 0.130248e3, 2);
    const double C527 = ((C409 * C401 + 1e-16) * 4. * C401 * 2. * (C409 * C401 + 1e-16) +
                         C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C415 +
                        ((C409 * C401 + 1e-16) * 4. * C409 * 2. * (C409 * C401 + 1e-16) +
                         C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C412;
    const double C528 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C529 = 0.130248e3 * xc_math::pow(10. * C425 / 0.65124e2 + 1., 2) * C527 +
                        C528 * 0.130248e3 * C424 * 20. * (10. * C425 / 0.65124e2 + 1.) / 0.65124e2;
    const double C530 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C531 =
        3. * (1.804 - 0.804 / (10. * C427 / 0.65124e2 + 1.)) +
        C530 * 0.2412e2 * rhoA / (0.65124e2 * xc_math::pow(10. * C427 / 0.65124e2 + 1., 2));
    const double C532 = (3. * C409 * -0.3216e2 * C401 * 4. * sigmaAa +
                         3. * rhoA * -0.3216e2 * C401 * 4. * sigmaAa * C415) +
                        (rhoA * 3. * C409 * -0.12864e3 * sigmaAa + 0. * C401 * 4. * sigmaAa) * C412;
    const double C533 = ((C409 * C401 + 1e-16) * 4. * C401 * 2. * (C409 * C401 + 1e-16) +
                         C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C415 +
                        ((C409 * C401 + 1e-16) * 4. * C409 * 2. * (C409 * C401 + 1e-16) +
                         C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C412;
    const double C534 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C535 = 0.130248e3 * xc_math::pow(10. * C431 / 0.65124e2 + 1., 2) * C533 +
                        C534 * 0.130248e3 * C430 * 20. * (10. * C431 / 0.65124e2 + 1.) / 0.65124e2;
    const double C536 =
        (((((0. * C401 * 4. * sigmaAa + C521 * 0. * C401 * 4. * sigmaAa) +
            C412 * (C415 * 0. * sigmaAa + 0. * C401 * 4. * sigmaAa)) /
               C426 +
           C529 * (C426 * 0. * C401 * 4. * sigmaAa - C415 * 0. * C401 * 4. * sigmaAa) /
               xc_math::pow(C426, 2)) +
          (0. * C401 * 4. * sigmaAa / C426 + 1) * C531) +
         (0. * C401 * 4. * sigmaAa / C426 + 1 / C432) * C532) +
        (0. * C401 * 4. * sigmaAa / C426 - C429 / xc_math::pow(C432, 2)) * C535;
    const double C537 = ((C409 * C401 + 1e-16) * 4. * C401 * 2. * (C409 * C401 + 1e-16) +
                         C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C415 +
                        ((C409 * C401 + 1e-16) * 4. * C409 * 2. * (C409 * C401 + 1e-16) +
                         C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C412;
    const double C538 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C539 = xc_math::pow(10. * C435 / 0.65124e2 + 1., 2) * 4. * Pi * C537 +
                        C538 * 4. * Pi * C434 * 20. * (10. * C435 / 0.65124e2 + 1.) / 0.65124e2;
    const double C540 =
        (0.130248e3 * C436 * 0. * C409 * 4. * sigmaAa +
         0.130248e3 * (C436 * 0. * C409 * 4. * sigmaAa + C412 * 0. * C409 * 4. * sigmaAa) * C539) +
        0.130248e3 * C436 * (C412 * 0. * sigmaAa + 0. * C409 * 4. * sigmaAa) * C415;
    const double C541 =
        3. * C409 * -0.3216e2 * C409 * 4. * sigmaAa +
        (rhoA * 3. * C409 * -0.12864e3 * sigmaAa + 3. * rhoA * -0.3216e2 * C409 * 4. * sigmaAa) *
            C415;
    const double C542 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C543 = -320. * sigmaAa * (10. * C439 / 0.65124e2 + 1.) * C415 +
                        C542 * -800. * sigmaAa * 4. * C409 / 0.65124e2;
    const double C544 =
        ((C409 * C401 + 1e-16) * 4. * (C409 * 2. * C401 + 2. * (C409 * C401 + 1e-16)) +
         C401 * 4. * C409 * 2. * (C409 * C401 + 1e-16)) *
            C415 +
        ((C409 * C401 + 1e-16) * 8. * xc_math::pow(C409, 2) +
         C409 * 4. * C409 * 2. * (C409 * C401 + 1e-16)) *
            C412;
    const double C545 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C546 = ((xc_math::pow(10. * C442 / 0.65124e2 + 1., 2) * C544 +
                          (C409 * 4. * C401 * 2. * (C409 * C401 + 1e-16) +
                           xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                              xc_math::pow(10. * C442 / 0.65124e2 + 1., 2) * C415) +
                         C409 * 4. * C409 * 2. * (C409 * C401 + 1e-16) *
                             xc_math::pow(10. * C442 / 0.65124e2 + 1., 2) * C412) +
                        C545 * (C441 + C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) * 20. *
                            (10. * C442 / 0.65124e2 + 1.) / 0.65124e2;
    const double C547 =
        ((0. * (C440 / 0.130248e3 + C443) * 4. * Pi +
          C412 * 0.130248e3 * (C440 / 0.130248e3 + C443) * 4. * Pi * C541) +
         (C412 * C438 * 0.520992e3 * Pi / 0.130248e3 + 0. * (C440 / 0.130248e3 + C443) * 4. * Pi) *
             C543) +
        (C412 * C438 * 0.520992e3 * Pi + 0. * (C440 / 0.130248e3 + C443) * 4. * Pi) * C546;
    const double C548 = ((C409 * C401 + 1e-16) * 4. * C401 * 2. * (C409 * C401 + 1e-16) +
                         C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C415 +
                        ((C409 * C401 + 1e-16) * 4. * C409 * 2. * (C409 * C401 + 1e-16) +
                         C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C412;
    const double C549 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C550 = xc_math::pow(10. * C446 / 0.65124e2 + 1., 2) * 4. * Pi * C548 +
                        C549 * 4. * Pi * C445 * 20. * (10. * C446 / 0.65124e2 + 1.) / 0.65124e2;
    const double C551 = ((C409 * C401 + 1e-16) * 4. * C401 * 2. * (C409 * C401 + 1e-16) +
                         C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C415 +
                        ((C409 * C401 + 1e-16) * 4. * C409 * 2. * (C409 * C401 + 1e-16) +
                         C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C412;
    const double C552 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C553 = 0.130248e3 * xc_math::pow(10. * C449 / 0.65124e2 + 1., 2) * C551 +
                        C552 * 0.130248e3 * C448 * 20. * (10. * C449 / 0.65124e2 + 1.) / 0.65124e2;
    const double C554 =
        (-0.9648e2 * C409 * 4. * sigmaAa +
         C415 * 3. * (rhoA * -0.12864e3 * sigmaAa + 0. * C409 * 4. * sigmaAa)) /
            C450 +
        C553 * (C450 * 0. * C409 * 4. * sigmaAa - 3. * rhoA * -0.3216e2 * C409 * 4. * sigmaAa) /
            xc_math::pow(C450, 2);
    const double C555 = ((C409 * C401 + 1e-16) * 4. * C401 * 2. * (C409 * C401 + 1e-16) +
                         C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C415 +
                        ((C409 * C401 + 1e-16) * 4. * C409 * 2. * (C409 * C401 + 1e-16) +
                         C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C412;
    const double C556 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C557 =
        (3. * C409 * -0.12864e3 * sigmaAa + 3. * rhoA * -0.12864e3 * sigmaAa * C415) +
        0. * sigmaAa * C412;
    const double C558 = (xc_math::pow(10. * C453 / 0.65124e2 + 1., 2) * C454 * C555 +
                         C556 * C454 * C452 * 20. * (10. * C453 / 0.65124e2 + 1.) / 0.65124e2) +
                        C452 * xc_math::pow(10. * C453 / 0.65124e2 + 1., 2) * C557;
    const double C559 = (3. * C409 * -0.3216e2 * C401 * 4. * sigmaAa +
                         3. * rhoA * -0.3216e2 * C401 * 4. * sigmaAa * C415) +
                        (rhoA * 3. * C409 * -0.12864e3 * sigmaAa + 0. * C401 * 4. * sigmaAa) * C412;
    const double C560 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C561 = -320. * sigmaAa * (10. * C457 / 0.65124e2 + 1.) * C415 +
                        C560 * -800. * sigmaAa * 4. * C409 / 0.65124e2;
    const double C562 =
        ((C409 * C401 + 1e-16) * 4. * (C409 * 2. * C401 + 2. * (C409 * C401 + 1e-16)) +
         C401 * 4. * C409 * 2. * (C409 * C401 + 1e-16)) *
            C415 +
        ((C409 * C401 + 1e-16) * 8. * xc_math::pow(C409, 2) +
         C409 * 4. * C409 * 2. * (C409 * C401 + 1e-16)) *
            C412;
    const double C563 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C564 = ((xc_math::pow(10. * C460 / 0.65124e2 + 1., 2) * C562 +
                          (C409 * 4. * C401 * 2. * (C409 * C401 + 1e-16) +
                           xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                              xc_math::pow(10. * C460 / 0.65124e2 + 1., 2) * C415) +
                         C409 * 4. * C409 * 2. * (C409 * C401 + 1e-16) *
                             xc_math::pow(10. * C460 / 0.65124e2 + 1., 2) * C412) +
                        C563 * (C459 + C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) * 20. *
                            (10. * C460 / 0.65124e2 + 1.) / 0.65124e2;
    const double C565 = ((((0.130248e3 - 0. * (C458 / 0.130248e3 + C461)) * C558 -
                           0. * (C458 / 0.130248e3 + C461)) -
                          0.130248e3 * (C458 / 0.130248e3 + C461) * C559) -
                         (C456 + 0. * (C458 / 0.130248e3 + C461)) * C561) -
                        (0.130248e3 * C456 + 0. * (C458 / 0.130248e3 + C461)) * C564;
    const double C566 = ((C409 * C401 + 1e-16) * 4. * C401 * 2. * (C409 * C401 + 1e-16) +
                         C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C415 +
                        ((C409 * C401 + 1e-16) * 4. * C409 * 2. * (C409 * C401 + 1e-16) +
                         C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C412;
    const double C567 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C568 = 0.130248e3 * xc_math::pow(10. * C464 / 0.65124e2 + 1., 2) * C566 +
                        C567 * 0.130248e3 * C463 * 20. * (10. * C464 / 0.65124e2 + 1.) / 0.65124e2;
    const double C569 = ((C409 * C401 + 1e-16) * 4. * C401 * 2. * (C409 * C401 + 1e-16) +
                         C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C415 +
                        ((C409 * C401 + 1e-16) * 4. * C409 * 2. * (C409 * C401 + 1e-16) +
                         C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C412;
    const double C570 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C571 = 0.130248e3 * xc_math::pow(10. * C467 / 0.65124e2 + 1., 2) * C569 +
                        C570 * 0.130248e3 * C466 * 20. * (10. * C467 / 0.65124e2 + 1.) / 0.65124e2;
    const double C572 =
        (0. * C409 * 4. * sigmaAa +
         C415 * 3. * (C409 * -0.12864e3 * sigmaAa - 0.3216e2 * C409 * 4. * sigmaAa)) /
            C468 +
        C571 * (C468 * 0. * C409 * 4. * sigmaAa - 3. * C409 * -0.3216e2 * C409 * 4. * sigmaAa) /
            xc_math::pow(C468, 2);
    const double C573 = (((C521 * (C451 + C462 / xc_math::pow(C465, 2)) + C554 * C415) / (4. * Pi) +
                          C565 * C415 / (xc_math::pow(C465, 2) * 4. * Pi)) -
                         C568 * C415 * C462 * 2 * C465 / (xc_math::pow(C465, 4) * 4. * Pi)) +
                        C572 / (4. * Pi);
    const double C574 = ((C540 * C412 / xc_math::pow(0.130248e3 * C447, 2) -
                          C547 * C412 / xc_math::pow(0.130248e3 * C447, 2)) -
                         C550 * C412 * (C437 - C444) * 0.33929083008e5 * C447 /
                             xc_math::pow(0.130248e3 * C447, 4)) +
                        C412 * C573;
    const double C575 = ((C409 * C401 + 1e-16) * 4. * C401 * 2. * (C409 * C401 + 1e-16) +
                         C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C415 +
                        ((C409 * C401 + 1e-16) * 4. * C409 * 2. * (C409 * C401 + 1e-16) +
                         C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C412;
    const double C576 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C577 = xc_math::pow(10. * C473 / 0.65124e2 + 1., 2) * 4. * Pi * C575 +
                        C576 * 4. * Pi * C472 * 20. * (10. * C473 / 0.65124e2 + 1.) / 0.65124e2;
    const double C578 = (3. * C409 * -0.12864e3 * sigmaAa - 0.9648e2 * C409 * 4. * sigmaAa) +
                        (3. * rhoA * -0.12864e3 * sigmaAa +
                         3. * (rhoA * -0.12864e3 * sigmaAa + 0. * C409 * 4. * sigmaAa)) *
                            C415;
    const double C579 =
        3. * C409 * -0.3216e2 * C409 * 4. * sigmaAa +
        (rhoA * 3. * C409 * -0.12864e3 * sigmaAa + 3. * rhoA * -0.3216e2 * C409 * 4. * sigmaAa) *
            C415;
    const double C580 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C581 = -320. * sigmaAa * (10. * C477 / 0.65124e2 + 1.) * C412 +
                        C580 * -800. * sigmaAa * 4. * C401 / 0.65124e2;
    const double C582 =
        ((C409 * C401 + 1e-16) * 8. * xc_math::pow(C401, 2) +
         C401 * 4. * C401 * 2. * (C409 * C401 + 1e-16)) *
            C415 +
        ((C409 * C401 + 1e-16) * 4. * (C401 * 2. * C409 + 2. * (C409 * C401 + 1e-16)) +
         C409 * 4. * C401 * 2. * (C409 * C401 + 1e-16)) *
            C412;
    const double C583 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C584 = ((xc_math::pow(10. * C480 / 0.65124e2 + 1., 2) * C582 +
                          (C401 * 4. * C409 * 2. * (C409 * C401 + 1e-16) +
                           xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                              xc_math::pow(10. * C480 / 0.65124e2 + 1., 2) * C412) +
                         C401 * 4. * C401 * 2. * (C409 * C401 + 1e-16) *
                             xc_math::pow(10. * C480 / 0.65124e2 + 1., 2) * C415) +
                        C583 * (C479 + C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) * 20. *
                            (10. * C480 / 0.65124e2 + 1.) / 0.65124e2;
    const double C585 =
        ((0. * (C478 / 0.130248e3 + C481) * 4. * Pi +
          C412 * 0.130248e3 * (C478 / 0.130248e3 + C481) * 4. * Pi * C579) +
         (C412 * C476 * 0.520992e3 * Pi / 0.130248e3 + 0. * (C478 / 0.130248e3 + C481) * 4. * Pi) *
             C581) +
        (C412 * C476 * 0.520992e3 * Pi + 0. * (C478 / 0.130248e3 + C481) * 4. * Pi) * C584;
    const double C586 = ((C409 * C401 + 1e-16) * 4. * C401 * 2. * (C409 * C401 + 1e-16) +
                         C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C415 +
                        ((C409 * C401 + 1e-16) * 4. * C409 * 2. * (C409 * C401 + 1e-16) +
                         C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C412;
    const double C587 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C588 = xc_math::pow(10. * C484 / 0.65124e2 + 1., 2) * 4. * Pi * C586 +
                        C587 * 4. * Pi * C483 * 20. * (10. * C484 / 0.65124e2 + 1.) / 0.65124e2;
    const double C589 = ((C577 * 0.130248e3 * C412 * C475 + C578 * 0.130248e3 * C474 * C412) /
                             xc_math::pow(0.130248e3 * C485, 2) -
                         C585 / xc_math::pow(0.130248e3 * C485, 2)) -
                        C588 * (0.130248e3 * C474 * C412 * C475 - C482) * 0.33929083008e5 * C485 /
                            xc_math::pow(0.130248e3 * C485, 4);
    const double C590 = ((C409 * C401 + 1e-16) * 4. * C401 * 2. * (C409 * C401 + 1e-16) +
                         C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C415 +
                        ((C409 * C401 + 1e-16) * 4. * C409 * 2. * (C409 * C401 + 1e-16) +
                         C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C412;
    const double C591 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C592 = 0.130248e3 * xc_math::pow(10. * C488 / 0.65124e2 + 1., 2) * C590 +
                        C591 * 0.130248e3 * C487 * 20. * (10. * C488 / 0.65124e2 + 1.) / 0.65124e2;
    const double C593 =
        (-0.9648e2 * C401 * 4. * sigmaAa +
         C412 * 3. * (rhoA * -0.12864e3 * sigmaAa + 0. * C401 * 4. * sigmaAa)) /
            C489 +
        C592 * (C489 * 0. * C401 * 4. * sigmaAa - 3. * rhoA * -0.3216e2 * C401 * 4. * sigmaAa) /
            xc_math::pow(C489, 2);
    const double C594 = ((C409 * C401 + 1e-16) * 4. * C401 * 2. * (C409 * C401 + 1e-16) +
                         C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C415 +
                        ((C409 * C401 + 1e-16) * 4. * C409 * 2. * (C409 * C401 + 1e-16) +
                         C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C412;
    const double C595 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C596 =
        ((C491 * xc_math::pow(10. * C492 / 0.65124e2 + 1., 2) * -0.9648e2 * C401 * 4. * sigmaAa +
          (C491 * xc_math::pow(10. * C492 / 0.65124e2 + 1., 2) * 0. * C401 * 4. * sigmaAa +
           xc_math::pow(10. * C492 / 0.65124e2 + 1., 2) * 3. * rhoA * -0.3216e2 * C401 * 4. *
               sigmaAa) *
              C594) +
         (C491 * xc_math::pow(10. * C492 / 0.65124e2 + 1., 2) * 0. * C401 * 4. * sigmaAa +
          3. * rhoA * -0.3216e2 * C401 * 4. * sigmaAa * C491 * 20. * (10. * C492 / 0.65124e2 + 1.) /
              0.65124e2) *
             C595) +
        C491 * xc_math::pow(10. * C492 / 0.65124e2 + 1., 2) * 3. *
            (rhoA * -0.12864e3 * sigmaAa + 0. * C401 * 4. * sigmaAa) * C412;
    const double C597 = (3. * C409 * -0.3216e2 * C401 * 4. * sigmaAa +
                         3. * rhoA * -0.3216e2 * C401 * 4. * sigmaAa * C415) +
                        (rhoA * 3. * C409 * -0.12864e3 * sigmaAa + 0. * C401 * 4. * sigmaAa) * C412;
    const double C598 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C599 = -320. * sigmaAa * (10. * C495 / 0.65124e2 + 1.) * C412 +
                        C598 * -800. * sigmaAa * 4. * C401 / 0.65124e2;
    const double C600 =
        ((C409 * C401 + 1e-16) * 8. * xc_math::pow(C401, 2) +
         C401 * 4. * C401 * 2. * (C409 * C401 + 1e-16)) *
            C415 +
        ((C409 * C401 + 1e-16) * 4. * (C401 * 2. * C409 + 2. * (C409 * C401 + 1e-16)) +
         C409 * 4. * C401 * 2. * (C409 * C401 + 1e-16)) *
            C412;
    const double C601 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C602 = ((xc_math::pow(10. * C498 / 0.65124e2 + 1., 2) * C600 +
                          (C401 * 4. * C409 * 2. * (C409 * C401 + 1e-16) +
                           xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                              xc_math::pow(10. * C498 / 0.65124e2 + 1., 2) * C412) +
                         C401 * 4. * C401 * 2. * (C409 * C401 + 1e-16) *
                             xc_math::pow(10. * C498 / 0.65124e2 + 1., 2) * C415) +
                        C601 * (C497 + C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) * 20. *
                            (10. * C498 / 0.65124e2 + 1.) / 0.65124e2;
    const double C603 = ((((0.130248e3 - 0. * (C496 / 0.130248e3 + C499)) * C596 -
                           0. * (C496 / 0.130248e3 + C499)) -
                          0.130248e3 * (C496 / 0.130248e3 + C499) * C597) -
                         (C494 + 0. * (C496 / 0.130248e3 + C499)) * C599) -
                        (0.130248e3 * C494 + 0. * (C496 / 0.130248e3 + C499)) * C602;
    const double C604 = ((C409 * C401 + 1e-16) * 4. * C401 * 2. * (C409 * C401 + 1e-16) +
                         C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C415 +
                        ((C409 * C401 + 1e-16) * 4. * C409 * 2. * (C409 * C401 + 1e-16) +
                         C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C412;
    const double C605 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C606 = 0.130248e3 * xc_math::pow(10. * C502 / 0.65124e2 + 1., 2) * C604 +
                        C605 * 0.130248e3 * C501 * 20. * (10. * C502 / 0.65124e2 + 1.) / 0.65124e2;
    const double C607 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C608 =
        0.2412e2 * C607 / (0.65124e2 * xc_math::pow(10. * C504 / 0.65124e2 + 1., 2));
    const double C609 = ((C409 * C401 + 1e-16) * 4. * C401 * 2. * (C409 * C401 + 1e-16) +
                         C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C415 +
                        ((C409 * C401 + 1e-16) * 4. * C409 * 2. * (C409 * C401 + 1e-16) +
                         C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C412;
    const double C610 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C611 = 0.130248e3 * xc_math::pow(10. * C507 / 0.65124e2 + 1., 2) * C609 +
                        C610 * 0.130248e3 * C506 * 20. * (10. * C507 / 0.65124e2 + 1.) / 0.65124e2;
    const double C612 =
        ((0. * C401 * 4. * sigmaAa + C415 * -0.9648e2 * C401 * 4. * sigmaAa) +
         C412 * 3. * (C409 * -0.12864e3 * sigmaAa + 0. * C401 * 4. * sigmaAa)) /
            C508 +
        C611 * (C508 * 0. * C401 * 4. * sigmaAa - 3. * C409 * -0.3216e2 * C401 * 4. * sigmaAa) /
            xc_math::pow(C508, 2);
    const double C613 =
        ((((C521 * (C490 + C500 / xc_math::pow(C503, 2)) + C593 * C415) / (4. * Pi) +
           C603 * C415 / (xc_math::pow(C503, 2) * 4. * Pi)) -
          C606 * C415 * C500 * 2 * C503 / (xc_math::pow(C503, 4) * 4. * Pi)) +
         C608 / (4. * Pi)) +
        C612 / (4. * Pi);
    const double C614 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C615 = (C614 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2) * Pi * 20. *
                             (10. * C511 / 0.65124e2 + 1.) / 0.65124e2 +
                         Pi * xc_math::pow(10. * C511 / 0.65124e2 + 1., 2) * 4. * C401 * 2. *
                             (C409 * C401 + 1e-16) * C415) +
                        Pi * xc_math::pow(10. * C511 / 0.65124e2 + 1., 2) * 4. * C409 * 2. *
                            (C409 * C401 + 1e-16) * C412;
    const double C616 =
        ((0. * sigmaAa * C409 * C412 / (C512 * (C409 * C401 + 1e-16) * 0.130248e3) +
          C415 *
              (C512 * (C409 * C401 + 1e-16) * 0.130248e3 * -0.19296e3 * sigmaAa * C409 * C412 -
               sigmaAa * C409 * -0.3216e2 * C409 * 3. * C412 * 0.130248e3 * C512 * C401) /
              xc_math::pow(C512 * (C409 * C401 + 1e-16) * 0.130248e3, 2)) +
         C615 *
             (C512 * (C409 * C401 + 1e-16) * 0.130248e3 * 0. * sigmaAa * C409 * C412 -
              sigmaAa * C409 * -0.3216e2 * C409 * 3. * C412 * 0.130248e3 * (C409 * C401 + 1e-16)) /
             xc_math::pow(C512 * (C409 * C401 + 1e-16) * 0.130248e3, 2)) +
        C412 *
            (C512 * (C409 * C401 + 1e-16) * 0.130248e3 * 0. * sigmaAa * C409 * C412 -
             sigmaAa * C409 * -0.3216e2 * C409 * 3. * C412 * 0.130248e3 * C512 * C409) /
            xc_math::pow(C512 * (C409 * C401 + 1e-16) * 0.130248e3, 2);
    const double C617 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C618 =
        0.2412e2 * C617 / (0.65124e2 * xc_math::pow(10. * C514 / 0.65124e2 + 1., 2));
    const double C619 = ((C409 * C401 + 1e-16) * 4. * C401 * 2. * (C409 * C401 + 1e-16) +
                         C401 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C415 +
                        ((C409 * C401 + 1e-16) * 4. * C409 * 2. * (C409 * C401 + 1e-16) +
                         C409 * xc_math::pow(2. * (C409 * C401 + 1e-16), 2)) *
                            C412;
    const double C620 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C621 = 0.130248e3 * xc_math::pow(10. * C517 / 0.65124e2 + 1., 2) * C619 +
                        C620 * 0.130248e3 * C516 * 20. * (10. * C517 / 0.65124e2 + 1.) / 0.65124e2;
    const double C622 =
        ((0. * C401 * 4. * sigmaAa + C415 * -0.9648e2 * C401 * 4. * sigmaAa) +
         C412 * 3. * (C409 * -0.12864e3 * sigmaAa + 0. * C401 * 4. * sigmaAa)) /
            C518 +
        C621 * (C518 * 0. * C401 * 4. * sigmaAa - 3. * C409 * -0.3216e2 * C401 * 4. * sigmaAa) /
            xc_math::pow(C518, 2);
    const double C623 =
        ((((C415 * C589 + C415 * C613) + ((C486 + C510) + (C515 + C519) / (4. * Pi)) * C521) +
          C616) +
         C618 * C415 / (4. * Pi)) +
        C622 * C415 / (4. * Pi);
    tensor.upper[0] =
        -(C623 +
          (C574 + ((C423 + C433 / (4. * Pi)) * C523 + (C536 * C420 / (4. * Pi) + C420 * C526))));

    const double C624 = 0. * sigmaAa * C409 / (C422 * (C409 * C401 + 1e-16) * 0.130248e3);
    const double C625 = 0. * C401 * 4. * sigmaAa;
    const double C626 =
        0. * C401 * 4. * sigmaAa / C426 + (0. * C401 * 4. * sigmaAa / C426 + 1 / C432) * C625;
    const double C627 = 0.130248e3 * C436 * 0. * C409 * 4. * sigmaAa;
    const double C628 = 0. * C409 * 4. * sigmaAa;
    const double C629 = 0. * (C440 / 0.130248e3 + C443) * 4. * Pi +
                        C412 * 0.130248e3 * (C440 / 0.130248e3 + C443) * 4. * Pi * C628;
    const double C630 = 0. * C409 * 4. * sigmaAa / C450;
    const double C631 = 0. * sigmaAa;
    const double C632 = C452 * xc_math::pow(10. * C453 / 0.65124e2 + 1., 2) * C631;
    const double C633 = 0. * C401 * 4. * sigmaAa;
    const double C634 =
        ((0.130248e3 - 0. * (C458 / 0.130248e3 + C461)) * C632 - 0. * (C458 / 0.130248e3 + C461)) -
        0.130248e3 * (C458 / 0.130248e3 + C461) * C633;
    const double C635 = 0. * C409 * 4. * sigmaAa / C468;
    const double C636 =
        (C630 * C415 / (4. * Pi) + C634 * C415 / (xc_math::pow(C465, 2) * 4. * Pi)) +
        C635 / (4. * Pi);
    const double C637 = (C627 * C412 / xc_math::pow(0.130248e3 * C447, 2) -
                         C629 * C412 / xc_math::pow(0.130248e3 * C447, 2)) +
                        C412 * C636;
    const double C638 = 0. * sigmaAa + 0. * C409 * 4. * sigmaAa;
    const double C639 = 0. * C409 * 4. * sigmaAa;
    const double C640 = 0. * (C478 / 0.130248e3 + C481) * 4. * Pi +
                        C412 * 0.130248e3 * (C478 / 0.130248e3 + C481) * 4. * Pi * C639;
    const double C641 = C638 * 0.130248e3 * C474 * C412 / xc_math::pow(0.130248e3 * C485, 2) -
                        C640 / xc_math::pow(0.130248e3 * C485, 2);
    const double C642 = 0. * C401 * 4. * sigmaAa / C489;
    const double C643 =
        C491 * xc_math::pow(10. * C492 / 0.65124e2 + 1., 2) * 0. * C401 * 4. * sigmaAa;
    const double C644 = 0. * C401 * 4. * sigmaAa;
    const double C645 =
        ((0.130248e3 - 0. * (C496 / 0.130248e3 + C499)) * C643 - 0. * (C496 / 0.130248e3 + C499)) -
        0.130248e3 * (C496 / 0.130248e3 + C499) * C644;
    const double C646 = 0. * C401 * 4. * sigmaAa / C508;
    const double C647 =
        (C642 * C415 / (4. * Pi) + C645 * C415 / (xc_math::pow(C503, 2) * 4. * Pi)) +
        C646 / (4. * Pi);
    const double C648 = 0. * sigmaAa * C409 * C412 / (C512 * (C409 * C401 + 1e-16) * 0.130248e3);
    const double C649 = 0. * C401 * 4. * sigmaAa / C518;
    const double C650 = ((C415 * C641 + C415 * C647) + C648) + C649 * C415 / (4. * Pi);
    tensor.upper[1] = -(C650 + (C637 + (C626 * C420 / (4. * Pi) + C420 * C624)));

    const double C687 = C403 * (C403 - 1) * xc_math::pow(C407, C403 - 2) * xc_math::pow(C414, 2);
    const double C651 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C652 =
        Pi * 4. * xc_math::pow(10. * C651 / 0.65124e2 + 1., 2) * (C409 * C401 + 1e-16);
    const double C653 = C652 * 2. * 2 * (C409 * C401 + 1e-16) * 0.130248e3;
    const double C654 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C655 =
        Pi * 4. * xc_math::pow(10. * C654 / 0.65124e2 + 1., 2) * (C409 * C401 + 1e-16);
    const double C656 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C657 = Pi * 4. * xc_math::pow(10. * C656 / 0.65124e2 + 1., 2) * C409;
    const double C658 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C659 = sigmaAa * 4. * C409 * -80. * (10. * C658 / 0.65124e2 + 1.);
    const double C660 = C659 * 4. * Pi / (xc_math::pow(2. * (C409 * C401 + 1e-16), 2) * 0.130248e3);
    const double C661 = C655 * 2. * 2 * C409 + 4. * (C657 + C660) * (C409 * C401 + 1e-16);
    const double C662 = 0.6432e2 * C409 * 3. * rhoA * 0.130248e3 * C661;
    const double C663 = C412 * (C653 * (0. * C409 + 0. * C409 * rhoA) - C662);
    const double C664 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C665 =
        Pi * 4. * xc_math::pow(10. * C664 / 0.65124e2 + 1., 2) * (C409 * C401 + 1e-16);
    const double C666 = C665 * 2. * 2 * (C409 * C401 + 1e-16) * 0.130248e3;
    const double C667 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C668 =
        Pi * 4. * xc_math::pow(10. * C667 / 0.65124e2 + 1., 2) * (C409 * C401 + 1e-16);
    const double C669 = C668 * 2. * 2 * (C409 * C401 + 1e-16) * 0.130248e3;
    const double C670 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C671 =
        Pi * 4. * xc_math::pow(10. * C670 / 0.65124e2 + 1., 2) * (C409 * C401 + 1e-16);
    const double C672 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C673 = Pi * 4. * xc_math::pow(10. * C672 / 0.65124e2 + 1., 2) * C401;
    const double C674 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C675 = sigmaAa * 4. * C401 * -80. * (10. * C674 / 0.65124e2 + 1.);
    const double C676 = C675 * 4. * Pi / (xc_math::pow(2. * (C409 * C401 + 1e-16), 2) * 0.130248e3);
    const double C677 = C671 * 2. * 2 * C401 + 4. * (C673 + C676) * (C409 * C401 + 1e-16);
    const double C678 = 0.6432e2 * C409 * 3. * rhoA * 0.130248e3 * C677;
    const double C679 = C669 * (0. * C409 + (0. * C409 + 0.19296e3) * rhoA) - C678;
    const double C680 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C681 =
        Pi * 4. * xc_math::pow(10. * C680 / 0.65124e2 + 1., 2) * (C409 * C401 + 1e-16);
    const double C682 = C681 * 2. * 2 * (C409 * C401 + 1e-16) * 0.130248e3;
    const double C683 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C684 =
        Pi * 4. * xc_math::pow(10. * C683 / 0.65124e2 + 1., 2) * (C409 * C401 + 1e-16);
    const double C685 = C684 * 2. * 2 * (C409 * C401 + 1e-16) * 0.130248e3;
    const double C688 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C689 =
        (C688 * (C409 * C401 + 1e-16) * Pi * 4. * 20. * (10. * C651 / 0.65124e2 + 1.) / 0.65124e2 +
         Pi * 4. * xc_math::pow(10. * C651 / 0.65124e2 + 1., 2) * C401 * C415) +
        Pi * 4. * xc_math::pow(10. * C651 / 0.65124e2 + 1., 2) * C409 * C412;
    const double C690 =
        (0.520992e3 * (C409 * C401 + 1e-16) * C689 + 0.130248e3 * C652 * 2. * 2 * C401 * C415) +
        0.130248e3 * C652 * 2. * 2 * C409 * C412;
    const double C691 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C692 =
        (C691 * (C409 * C401 + 1e-16) * Pi * 4. * 20. * (10. * C654 / 0.65124e2 + 1.) / 0.65124e2 +
         Pi * 4. * xc_math::pow(10. * C654 / 0.65124e2 + 1., 2) * C401 * C415) +
        Pi * 4. * xc_math::pow(10. * C654 / 0.65124e2 + 1., 2) * C409 * C412;
    const double C693 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C694 = C693 * C409 * Pi * 4. * 20. * (10. * C656 / 0.65124e2 + 1.) / 0.65124e2 +
                        Pi * 4. * xc_math::pow(10. * C656 / 0.65124e2 + 1., 2) * C415;
    const double C695 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C696 = -320. * sigmaAa * (10. * C658 / 0.65124e2 + 1.) * C415 +
                        C695 * -800. * sigmaAa * 4. * C409 / 0.65124e2;
    const double C697 =
        (C696 * 4. * Pi / (xc_math::pow(2. * (C409 * C401 + 1e-16), 2) * 0.130248e3) +
         C415 *
             (0. * xc_math::pow(2. * (C409 * C401 + 1e-16), 2) -
              C659 * 4. * Pi * 0.520992e3 * C401 * 2. * (C409 * C401 + 1e-16)) /
             xc_math::pow(xc_math::pow(2. * (C409 * C401 + 1e-16), 2) * 0.130248e3, 2)) +
        C412 *
            (0. * xc_math::pow(2. * (C409 * C401 + 1e-16), 2) -
             C659 * 4. * Pi * 0.520992e3 * C409 * 2. * (C409 * C401 + 1e-16)) /
            xc_math::pow(xc_math::pow(2. * (C409 * C401 + 1e-16), 2) * 0.130248e3, 2);
    const double C698 = (((4. * C409 * C692 + (4 * C655 + 4. * (C657 + C660) * C401) * C415) +
                          4. * (C409 * C401 + 1e-16) * C694) +
                         4. * (C409 * C401 + 1e-16) * C697) +
                        4. * (C657 + C660) * C409 * C412;
    const double C699 = ((0.19296e3 * C409 + 0. * C409 * rhoA) * 0.130248e3 * C661 +
                         (0. * C409 + (0. * C409 + 0.19296e3) * rhoA) * 0.130248e3 * C661 * C415) +
                        (0.130248e3 * 0.6432e2 * C409 * 3. * rhoA +
                         (0. * C409 + 0. * C409 * rhoA) * 0.130248e3 * C661) *
                            C698;
    const double C700 = ((C412 * C653 * 0. * C409 + C412 * (0. * C409 + 0. * C409 * rhoA) * C690) +
                         C412 * C653 * 0. * rhoA * C415) -
                        C412 * C699;
    const double C701 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C702 =
        (C701 * (C409 * C401 + 1e-16) * Pi * 4. * 20. * (10. * C664 / 0.65124e2 + 1.) / 0.65124e2 +
         Pi * 4. * xc_math::pow(10. * C664 / 0.65124e2 + 1., 2) * C401 * C415) +
        Pi * 4. * xc_math::pow(10. * C664 / 0.65124e2 + 1., 2) * C409 * C412;
    const double C703 =
        (0.520992e3 * (C409 * C401 + 1e-16) * C702 + 0.130248e3 * C665 * 2. * 2 * C401 * C415) +
        0.130248e3 * C665 * 2. * 2 * C409 * C412;
    const double C704 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C705 =
        (C704 * (C409 * C401 + 1e-16) * Pi * 4. * 20. * (10. * C667 / 0.65124e2 + 1.) / 0.65124e2 +
         Pi * 4. * xc_math::pow(10. * C667 / 0.65124e2 + 1., 2) * C401 * C415) +
        Pi * 4. * xc_math::pow(10. * C667 / 0.65124e2 + 1., 2) * C409 * C412;
    const double C706 =
        (0.520992e3 * (C409 * C401 + 1e-16) * C705 + 0.130248e3 * C668 * 2. * 2 * C401 * C415) +
        0.130248e3 * C668 * 2. * 2 * C409 * C412;
    const double C707 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C708 =
        (C707 * (C409 * C401 + 1e-16) * Pi * 4. * 20. * (10. * C670 / 0.65124e2 + 1.) / 0.65124e2 +
         Pi * 4. * xc_math::pow(10. * C670 / 0.65124e2 + 1., 2) * C401 * C415) +
        Pi * 4. * xc_math::pow(10. * C670 / 0.65124e2 + 1., 2) * C409 * C412;
    const double C709 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C710 = C709 * C401 * Pi * 4. * 20. * (10. * C672 / 0.65124e2 + 1.) / 0.65124e2 +
                        Pi * 4. * xc_math::pow(10. * C672 / 0.65124e2 + 1., 2) * C412;
    const double C711 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C712 = -320. * sigmaAa * (10. * C674 / 0.65124e2 + 1.) * C412 +
                        C711 * -800. * sigmaAa * 4. * C401 / 0.65124e2;
    const double C713 =
        (C712 * 4. * Pi / (xc_math::pow(2. * (C409 * C401 + 1e-16), 2) * 0.130248e3) +
         C415 *
             (0. * xc_math::pow(2. * (C409 * C401 + 1e-16), 2) -
              C675 * 4. * Pi * 0.520992e3 * C401 * 2. * (C409 * C401 + 1e-16)) /
             xc_math::pow(xc_math::pow(2. * (C409 * C401 + 1e-16), 2) * 0.130248e3, 2)) +
        C412 *
            (0. * xc_math::pow(2. * (C409 * C401 + 1e-16), 2) -
             C675 * 4. * Pi * 0.520992e3 * C409 * 2. * (C409 * C401 + 1e-16)) /
            xc_math::pow(xc_math::pow(2. * (C409 * C401 + 1e-16), 2) * 0.130248e3, 2);
    const double C714 = (((4. * C401 * C708 + (4 * C671 + 4. * (C673 + C676) * C409) * C412) +
                          4. * (C409 * C401 + 1e-16) * C710) +
                         4. * (C409 * C401 + 1e-16) * C713) +
                        4. * (C673 + C676) * C401 * C415;
    const double C715 = ((0.19296e3 * C409 + 0. * C409 * rhoA) * 0.130248e3 * C677 +
                         (0. * C409 + (0. * C409 + 0.19296e3) * rhoA) * 0.130248e3 * C677 * C415) +
                        (0.130248e3 * 0.6432e2 * C409 * 3. * rhoA +
                         (0. * C409 + 0. * C409 * rhoA) * 0.130248e3 * C677) *
                            C714;
    const double C716 =
        (C669 * (0. * C409 + 0.19296e3) + (0. * C409 + (0. * C409 + 0.19296e3) * rhoA) * C706) -
        C715;
    const double C717 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C718 =
        (C717 * (C409 * C401 + 1e-16) * Pi * 4. * 20. * (10. * C680 / 0.65124e2 + 1.) / 0.65124e2 +
         Pi * 4. * xc_math::pow(10. * C680 / 0.65124e2 + 1., 2) * C401 * C415) +
        Pi * 4. * xc_math::pow(10. * C680 / 0.65124e2 + 1., 2) * C409 * C412;
    const double C719 =
        (0.520992e3 * (C409 * C401 + 1e-16) * C718 + 0.130248e3 * C681 * 2. * 2 * C401 * C415) +
        0.130248e3 * C681 * 2. * 2 * C409 * C412;
    const double C720 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C721 =
        (C720 * (C409 * C401 + 1e-16) * Pi * 4. * 20. * (10. * C683 / 0.65124e2 + 1.) / 0.65124e2 +
         Pi * 4. * xc_math::pow(10. * C683 / 0.65124e2 + 1., 2) * C401 * C415) +
        Pi * 4. * xc_math::pow(10. * C683 / 0.65124e2 + 1., 2) * C409 * C412;
    const double C722 =
        (0.520992e3 * (C409 * C401 + 1e-16) * C721 + 0.130248e3 * C684 * 2. * 2 * C401 * C415) +
        0.130248e3 * C684 * 2. * 2 * C409 * C412;
    const double C723 = ((((0. * C409 / C685 + C687 * C679 / xc_math::pow(C682, 2)) +
                           C716 * C415 / xc_math::pow(C682, 2)) -
                          C719 * C415 * C679 * 2 * C682 / xc_math::pow(C682, 4)) +
                         C415 * (0. * rhoA + 0.19296e3) / C685) -
                        C722 * (0.19296e3 * C409 + 0. * C409 * rhoA) / xc_math::pow(C685, 2);
    tensor.upper[4] =
        (C703 * C663 * 2 * C666 / xc_math::pow(C666, 4) - C700 / xc_math::pow(C666, 2)) - C723;

    tensor.upper[10] = 0;

    tensor.upper[20] = 0;

    const double C730 = (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2);
    const double C731 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C732 = C730 * xc_math::pow(10. * C731 / 0.65124e2 + 1., 2) * 4. * Pi;
    const double C734 = 0. * C409 * 4. * sigmaAa + 0. * C401 * 4. * sigmaAa;
    tensor.upper[2] = (-C734) / (0.130248e3 * C732);

    const double C735 = (0. * C409 + 0. * C409 * rhoA) * 0.130248e3 * C661;
    const double C736 = -C412 * C735;
    const double C737 = (0. * C409 + 0. * C409 * rhoA) * 0.130248e3 * C677;
    const double C738 = -C737;
    const double C739 = C738 * C415 / xc_math::pow(C682, 2);
    tensor.upper[5] = -(C739 + C736 / xc_math::pow(C666, 2));

    tensor.upper[11] = 0;

    const double C402 = 2. * rhoB;
    const double C406 = C404 * C402;
    const double C408 = 3. * C406;
    const double C410 = xc_math::pow(C408, C403);
    const double C416 = 2.;
    const double C417 = C404 * C416;
    const double C418 = 3. * C417;
    const double C419 = C403 * xc_math::pow(C408, C403 - 1) * C418;
    const double C725 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C726 =
        Pi * 4. * xc_math::pow(10. * C725 / 0.65124e2 + 1., 2) * (C410 * C402 + 1e-16);
    const double C727 = C726 * 2. * 2 * (C410 * C402 + 1e-16) * 0.130248e3;
    const double C740 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C741 =
        (C740 * (C410 * C402 + 1e-16) * Pi * 4. * 20. * (10. * C725 / 0.65124e2 + 1.) / 0.65124e2 +
         Pi * 4. * xc_math::pow(10. * C725 / 0.65124e2 + 1., 2) * C402 * C419) +
        Pi * 4. * xc_math::pow(10. * C725 / 0.65124e2 + 1., 2) * C410 * C416;
    const double C742 =
        (0.520992e3 * (C410 * C402 + 1e-16) * C741 + 0.130248e3 * C726 * 2. * 2 * C402 * C419) +
        0.130248e3 * C726 * 2. * 2 * C410 * C416;
    tensor.upper[21] = C742 * (0. * C410 + 0. * C410 * rhoB) / xc_math::pow(C727, 2) -
                       (C419 * 0. * rhoB + 0. * C410) / C727;

    const double C743 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C744 =
        Pi * 4. * xc_math::pow(10. * C743 / 0.65124e2 + 1., 2) * (C409 * C401 + 1e-16);
    const double C745 = C744 * 2. * 2 * (C409 * C401 + 1e-16) * 0.130248e3;
    const double C746 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C747 = 160. * (10. * C746 / 0.65124e2 + 1.) * 4. * Pi;
    const double C748 = C747 * 4. * rhoA * 3. * C409 * 0.6432e2 / (2. * 2);
    const double C749 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C750 =
        Pi * 4. * xc_math::pow(10. * C749 / 0.65124e2 + 1., 2) * (C409 * C401 + 1e-16);
    const double C751 = C750 * 2. * 2 * (C409 * C401 + 1e-16) * 0.130248e3;
    const double C753 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C754 =
        (C753 * (C409 * C401 + 1e-16) * Pi * 4. * 20. * (10. * C743 / 0.65124e2 + 1.) / 0.65124e2 +
         Pi * 4. * xc_math::pow(10. * C743 / 0.65124e2 + 1., 2) * C401 * C415) +
        Pi * 4. * xc_math::pow(10. * C743 / 0.65124e2 + 1., 2) * C409 * C412;
    const double C755 =
        (0.520992e3 * (C409 * C401 + 1e-16) * C754 + 0.130248e3 * C744 * 2. * 2 * C401 * C415) +
        0.130248e3 * C744 * 2. * 2 * C409 * C412;
    const double C756 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C757 = C756 * 6400. * Pi / 0.65124e2;
    const double C758 = ((0.77184e3 * C747 * C409 + C757 * 0.77184e3 * rhoA * C409) +
                         C415 * 0.19296e3 * C747 * 4. * rhoA) /
                        (2. * 2);
    const double C759 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C760 =
        (C759 * (C409 * C401 + 1e-16) * Pi * 4. * 20. * (10. * C749 / 0.65124e2 + 1.) / 0.65124e2 +
         Pi * 4. * xc_math::pow(10. * C749 / 0.65124e2 + 1., 2) * C401 * C415) +
        Pi * 4. * xc_math::pow(10. * C749 / 0.65124e2 + 1., 2) * C409 * C412;
    const double C761 =
        (0.520992e3 * (C409 * C401 + 1e-16) * C760 + 0.130248e3 * C750 * 2. * 2 * C401 * C415) +
        0.130248e3 * C750 * 2. * 2 * C409 * C412;
    const double C762 =
        (((C745 * 0. * C409 + C755 * (0. * C409 + 0. * C409 * rhoA)) + C415 * C745 * 0. * rhoA) /
             xc_math::pow(C751, 2) -
         C758 / xc_math::pow(C751, 2)) -
        C761 * (C745 * (0. * C409 + 0. * C409 * rhoA) - C748) * 2 * C751 / xc_math::pow(C751, 4);
    tensor.upper[7] = -C762;

    const double C763 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C764 =
        Pi * 4. * xc_math::pow(10. * C763 / 0.65124e2 + 1., 2) * (C409 * C401 + 1e-16);
    const double C765 = C764 * 2. * 2 * (C409 * C401 + 1e-16) * 0.130248e3;
    const double C766 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C767 =
        (C766 * (C409 * C401 + 1e-16) * Pi * 4. * 20. * (10. * C763 / 0.65124e2 + 1.) / 0.65124e2 +
         Pi * 4. * xc_math::pow(10. * C763 / 0.65124e2 + 1., 2) * C401 * C415) +
        Pi * 4. * xc_math::pow(10. * C763 / 0.65124e2 + 1., 2) * C409 * C412;
    const double C768 =
        (0.520992e3 * (C409 * C401 + 1e-16) * C767 + 0.130248e3 * C764 * 2. * 2 * C401 * C415) +
        0.130248e3 * C764 * 2. * 2 * C409 * C412;
    tensor.upper[13] = C768 * (0. * C409 + 0. * C409 * rhoA) / xc_math::pow(C765, 2) -
                       (C415 * 0. * rhoA + 0. * C409) / C765;

    const double C769 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C409 * C401 + 1e-16)), 2);
    const double C770 =
        Pi * 4. * xc_math::pow(10. * C769 / 0.65124e2 + 1., 2) * (C409 * C401 + 1e-16);
    const double C771 = C770 * 2. * 2 * (C409 * C401 + 1e-16) * 0.130248e3;
    const double C772 = (C415 * -4. * C401 * 4. * sigmaAa + C412 * -4. * C409 * 4. * sigmaAa) /
                        (2. * (C409 * C401 + 1e-16) * xc_math::pow(2. * (C409 * C401 + 1e-16), 2));
    const double C773 =
        (C772 * (C409 * C401 + 1e-16) * Pi * 4. * 20. * (10. * C769 / 0.65124e2 + 1.) / 0.65124e2 +
         Pi * 4. * xc_math::pow(10. * C769 / 0.65124e2 + 1., 2) * C401 * C415) +
        Pi * 4. * xc_math::pow(10. * C769 / 0.65124e2 + 1., 2) * C409 * C412;
    const double C774 =
        (0.520992e3 * (C409 * C401 + 1e-16) * C773 + 0.130248e3 * C770 * 2. * 2 * C401 * C415) +
        0.130248e3 * C770 * 2. * 2 * C409 * C412;
    tensor.upper[23] = C774 * (0. * C409 + 0. * C409 * rhoA) / xc_math::pow(C771, 2) -
                       (C415 * 0. * rhoA + 0. * C409) / C771;

    tensor.upper[16] = 0;

    tensor.upper[26] = 0;

    tensor.upper[30] = 0;

    const double C886 = C403 * (C403 - 1) * xc_math::pow(C408, C403 - 2) * xc_math::pow(C418, 2);
    const double C785 = C403 * (C403 - 1) * xc_math::pow(C408, C403 - 2) * xc_math::pow(C418, 2);
    const double C786 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C787 = Pi * xc_math::pow(10. * C786 / 0.65124e2 + 1., 2) *
                        xc_math::pow(2. * (C410 * C402 + 1e-16), 2);
    const double C788 = sigmaBb * C410 * 0. * C416 / (C787 * (C410 * C402 + 1e-16) * 0.130248e3);
    const double C789 = (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2);
    const double C790 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C791 = 0.130248e3 * C789 * xc_math::pow(10. * C790 / 0.65124e2 + 1., 2);
    const double C792 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C793 = (1.804 - 0.804 / (10. * C792 / 0.65124e2 + 1.)) * 3. * rhoB;
    const double C794 = rhoB * 3. * C410 * -0.3216e2 * C402 * 4. * sigmaBb;
    const double C795 = (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2);
    const double C796 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C797 = 0.130248e3 * C795 * xc_math::pow(10. * C796 / 0.65124e2 + 1., 2);
    const double C798 = C419 * 0. * C402 * 4. * sigmaBb / C791 + (C793 + C794 / C797);
    const double C799 = (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2);
    const double C800 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C801 = C799 * xc_math::pow(10. * C800 / 0.65124e2 + 1., 2) * 4. * Pi;
    const double C802 = 0.130248e3 * C801 * C416 * 0. * C410 * 4. * sigmaBb;
    const double C803 = rhoB * 3. * C410 * -0.3216e2 * C410 * 4. * sigmaBb;
    const double C804 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C805 = sigmaBb * 4. * C410 * -80. * (10. * C804 / 0.65124e2 + 1.);
    const double C806 = (C410 * C402 + 1e-16) * 4. * C410 * 2. * (C410 * C402 + 1e-16);
    const double C807 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C808 = (C806 + C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                        xc_math::pow(10. * C807 / 0.65124e2 + 1., 2);
    const double C809 = C416 * C803 * 0.130248e3 * (C805 / 0.130248e3 + C808) * 4. * Pi;
    const double C810 = (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2);
    const double C811 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C812 = C810 * xc_math::pow(10. * C811 / 0.65124e2 + 1., 2) * 4. * Pi;
    const double C813 = (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2);
    const double C814 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C815 = 0.130248e3 * C813 * xc_math::pow(10. * C814 / 0.65124e2 + 1., 2);
    const double C816 = 3. * rhoB * -0.3216e2 * C410 * 4. * sigmaBb / C815;
    const double C817 = (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2);
    const double C818 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C819 = rhoB * 3. * C410 * -0.12864e3 * sigmaBb + 0. * C402 * 4. * sigmaBb;
    const double C820 = C817 * xc_math::pow(10. * C818 / 0.65124e2 + 1., 2) * C819;
    const double C821 = rhoB * 3. * C410 * -0.3216e2 * C402 * 4. * sigmaBb;
    const double C822 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C823 = sigmaBb * 4. * C410 * -80. * (10. * C822 / 0.65124e2 + 1.);
    const double C824 = (C410 * C402 + 1e-16) * 4. * C410 * 2. * (C410 * C402 + 1e-16);
    const double C825 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C826 = (C824 + C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                        xc_math::pow(10. * C825 / 0.65124e2 + 1., 2);
    const double C827 = 0.130248e3 * C820 - C821 * 0.130248e3 * (C823 / 0.130248e3 + C826);
    const double C828 = (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2);
    const double C829 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C830 = 0.130248e3 * C828 * xc_math::pow(10. * C829 / 0.65124e2 + 1., 2);
    const double C831 = (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2);
    const double C832 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C833 = 0.130248e3 * C831 * xc_math::pow(10. * C832 / 0.65124e2 + 1., 2);
    const double C837 = (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2);
    const double C838 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C839 = C837 * xc_math::pow(10. * C838 / 0.65124e2 + 1., 2) * 4. * Pi;
    const double C840 =
        rhoB * 3. * C410 * -0.12864e3 * sigmaBb + 3. * rhoB * -0.3216e2 * C410 * 4. * sigmaBb;
    const double C841 = rhoB * 3. * C410 * -0.3216e2 * C410 * 4. * sigmaBb;
    const double C842 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C843 = sigmaBb * 4. * C402 * -80. * (10. * C842 / 0.65124e2 + 1.);
    const double C844 = (C410 * C402 + 1e-16) * 4. * C402 * 2. * (C410 * C402 + 1e-16);
    const double C845 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C846 = (C844 + C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                        xc_math::pow(10. * C845 / 0.65124e2 + 1., 2);
    const double C847 = C416 * C841 * 0.130248e3 * (C843 / 0.130248e3 + C846) * 4. * Pi;
    const double C848 = (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2);
    const double C849 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C850 = C848 * xc_math::pow(10. * C849 / 0.65124e2 + 1., 2) * 4. * Pi;
    const double C851 =
        (0.130248e3 * C839 * C416 * C840 - C847) / xc_math::pow(0.130248e3 * C850, 2);
    const double C852 = (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2);
    const double C853 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C854 = 0.130248e3 * C852 * xc_math::pow(10. * C853 / 0.65124e2 + 1., 2);
    const double C855 = 3. * rhoB * -0.3216e2 * C402 * 4. * sigmaBb / C854;
    const double C856 = (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2);
    const double C857 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C858 = C856 * xc_math::pow(10. * C857 / 0.65124e2 + 1., 2) * 3. * rhoB *
                        -0.3216e2 * C402 * 4. * sigmaBb;
    const double C859 = rhoB * 3. * C410 * -0.3216e2 * C402 * 4. * sigmaBb;
    const double C860 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C861 = sigmaBb * 4. * C402 * -80. * (10. * C860 / 0.65124e2 + 1.);
    const double C862 = (C410 * C402 + 1e-16) * 4. * C402 * 2. * (C410 * C402 + 1e-16);
    const double C863 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C864 = (C862 + C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                        xc_math::pow(10. * C863 / 0.65124e2 + 1., 2);
    const double C865 = 0.130248e3 * C858 - C859 * 0.130248e3 * (C861 / 0.130248e3 + C864);
    const double C866 = (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2);
    const double C867 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C868 = 0.130248e3 * C866 * xc_math::pow(10. * C867 / 0.65124e2 + 1., 2);
    const double C869 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C870 = 3. * (1.804 - 0.804 / (10. * C869 / 0.65124e2 + 1.));
    const double C871 = (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2);
    const double C872 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C873 = 0.130248e3 * C871 * xc_math::pow(10. * C872 / 0.65124e2 + 1., 2);
    const double C874 = 3. * C410 * -0.3216e2 * C402 * 4. * sigmaBb / C873;
    const double C875 = (C419 * (C855 + C865 / xc_math::pow(C868, 2)) + (C870 + C874)) / (4. * Pi);
    const double C876 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C877 = Pi * xc_math::pow(10. * C876 / 0.65124e2 + 1., 2) *
                        xc_math::pow(2. * (C410 * C402 + 1e-16), 2);
    const double C879 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C880 = 3. * (1.804 - 0.804 / (10. * C879 / 0.65124e2 + 1.));
    const double C881 = (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2);
    const double C882 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C883 = 0.130248e3 * C881 * xc_math::pow(10. * C882 / 0.65124e2 + 1., 2);
    const double C884 = 3. * C410 * -0.3216e2 * C402 * 4. * sigmaBb / C883;
    const double C888 = C403 * (C403 - 1) * (C403 - 2) * xc_math::pow(C408, C403 - 3) *
                        xc_math::pow(C418, 2) * C418;
    const double C889 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C890 = (C889 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2) * Pi * 20. *
                             (10. * C786 / 0.65124e2 + 1.) / 0.65124e2 +
                         Pi * xc_math::pow(10. * C786 / 0.65124e2 + 1., 2) * 4. * C402 * 2. *
                             (C410 * C402 + 1e-16) * C419) +
                        Pi * xc_math::pow(10. * C786 / 0.65124e2 + 1., 2) * 4. * C410 * 2. *
                            (C410 * C402 + 1e-16) * C416;
    const double C891 = ((0. * sigmaBb * C410 / (C787 * (C410 * C402 + 1e-16) * 0.130248e3) +
                          C419 *
                              (C787 * (C410 * C402 + 1e-16) * 0.130248e3 *
                                   (0. * sigmaBb * C410 + 0. * sigmaBb * C416) -
                               sigmaBb * C410 * 0. * C416 * 0.130248e3 * C787 * C402) /
                              xc_math::pow(C787 * (C410 * C402 + 1e-16) * 0.130248e3, 2)) +
                         C890 *
                             (C787 * (C410 * C402 + 1e-16) * 0.130248e3 * 0. * sigmaBb * C410 -
                              sigmaBb * C410 * 0. * C416 * 0.130248e3 * (C410 * C402 + 1e-16)) /
                             xc_math::pow(C787 * (C410 * C402 + 1e-16) * 0.130248e3, 2)) +
                        C416 *
                            (C787 * (C410 * C402 + 1e-16) * 0.130248e3 * 0. * sigmaBb * C410 -
                             sigmaBb * C410 * 0. * C416 * 0.130248e3 * C787 * C410) /
                            xc_math::pow(C787 * (C410 * C402 + 1e-16) * 0.130248e3, 2);
    const double C892 = ((C410 * C402 + 1e-16) * 4. * C402 * 2. * (C410 * C402 + 1e-16) +
                         C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C419 +
                        ((C410 * C402 + 1e-16) * 4. * C410 * 2. * (C410 * C402 + 1e-16) +
                         C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C416;
    const double C893 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C894 = 0.130248e3 * xc_math::pow(10. * C790 / 0.65124e2 + 1., 2) * C892 +
                        C893 * 0.130248e3 * C789 * 20. * (10. * C790 / 0.65124e2 + 1.) / 0.65124e2;
    const double C895 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C896 =
        3. * (1.804 - 0.804 / (10. * C792 / 0.65124e2 + 1.)) +
        C895 * 0.2412e2 * rhoB / (0.65124e2 * xc_math::pow(10. * C792 / 0.65124e2 + 1., 2));
    const double C897 = (3. * C410 * -0.3216e2 * C402 * 4. * sigmaBb +
                         3. * rhoB * -0.3216e2 * C402 * 4. * sigmaBb * C419) +
                        (rhoB * 3. * C410 * -0.12864e3 * sigmaBb + 0. * C402 * 4. * sigmaBb) * C416;
    const double C898 = ((C410 * C402 + 1e-16) * 4. * C402 * 2. * (C410 * C402 + 1e-16) +
                         C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C419 +
                        ((C410 * C402 + 1e-16) * 4. * C410 * 2. * (C410 * C402 + 1e-16) +
                         C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C416;
    const double C899 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C900 = 0.130248e3 * xc_math::pow(10. * C796 / 0.65124e2 + 1., 2) * C898 +
                        C899 * 0.130248e3 * C795 * 20. * (10. * C796 / 0.65124e2 + 1.) / 0.65124e2;
    const double C901 =
        (((((0. * C402 * 4. * sigmaBb + C886 * 0. * C402 * 4. * sigmaBb) +
            C416 * (C419 * 0. * sigmaBb + 0. * C402 * 4. * sigmaBb)) /
               C791 +
           C894 * (C791 * 0. * C402 * 4. * sigmaBb - C419 * 0. * C402 * 4. * sigmaBb) /
               xc_math::pow(C791, 2)) +
          (0. * C402 * 4. * sigmaBb / C791 + 1) * C896) +
         (0. * C402 * 4. * sigmaBb / C791 + 1 / C797) * C897) +
        (0. * C402 * 4. * sigmaBb / C791 - C794 / xc_math::pow(C797, 2)) * C900;
    const double C902 = ((C410 * C402 + 1e-16) * 4. * C402 * 2. * (C410 * C402 + 1e-16) +
                         C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C419 +
                        ((C410 * C402 + 1e-16) * 4. * C410 * 2. * (C410 * C402 + 1e-16) +
                         C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C416;
    const double C903 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C904 = xc_math::pow(10. * C800 / 0.65124e2 + 1., 2) * 4. * Pi * C902 +
                        C903 * 4. * Pi * C799 * 20. * (10. * C800 / 0.65124e2 + 1.) / 0.65124e2;
    const double C905 =
        (0.130248e3 * C801 * 0. * C410 * 4. * sigmaBb +
         0.130248e3 * (C801 * 0. * C410 * 4. * sigmaBb + C416 * 0. * C410 * 4. * sigmaBb) * C904) +
        0.130248e3 * C801 * (C416 * 0. * sigmaBb + 0. * C410 * 4. * sigmaBb) * C419;
    const double C906 =
        3. * C410 * -0.3216e2 * C410 * 4. * sigmaBb +
        (rhoB * 3. * C410 * -0.12864e3 * sigmaBb + 3. * rhoB * -0.3216e2 * C410 * 4. * sigmaBb) *
            C419;
    const double C907 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C908 = -320. * sigmaBb * (10. * C804 / 0.65124e2 + 1.) * C419 +
                        C907 * -800. * sigmaBb * 4. * C410 / 0.65124e2;
    const double C909 =
        ((C410 * C402 + 1e-16) * 4. * (C410 * 2. * C402 + 2. * (C410 * C402 + 1e-16)) +
         C402 * 4. * C410 * 2. * (C410 * C402 + 1e-16)) *
            C419 +
        ((C410 * C402 + 1e-16) * 8. * xc_math::pow(C410, 2) +
         C410 * 4. * C410 * 2. * (C410 * C402 + 1e-16)) *
            C416;
    const double C910 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C911 = ((xc_math::pow(10. * C807 / 0.65124e2 + 1., 2) * C909 +
                          (C410 * 4. * C402 * 2. * (C410 * C402 + 1e-16) +
                           xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                              xc_math::pow(10. * C807 / 0.65124e2 + 1., 2) * C419) +
                         C410 * 4. * C410 * 2. * (C410 * C402 + 1e-16) *
                             xc_math::pow(10. * C807 / 0.65124e2 + 1., 2) * C416) +
                        C910 * (C806 + C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) * 20. *
                            (10. * C807 / 0.65124e2 + 1.) / 0.65124e2;
    const double C912 =
        ((0. * (C805 / 0.130248e3 + C808) * 4. * Pi +
          C416 * 0.130248e3 * (C805 / 0.130248e3 + C808) * 4. * Pi * C906) +
         (C416 * C803 * 0.520992e3 * Pi / 0.130248e3 + 0. * (C805 / 0.130248e3 + C808) * 4. * Pi) *
             C908) +
        (C416 * C803 * 0.520992e3 * Pi + 0. * (C805 / 0.130248e3 + C808) * 4. * Pi) * C911;
    const double C913 = ((C410 * C402 + 1e-16) * 4. * C402 * 2. * (C410 * C402 + 1e-16) +
                         C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C419 +
                        ((C410 * C402 + 1e-16) * 4. * C410 * 2. * (C410 * C402 + 1e-16) +
                         C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C416;
    const double C914 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C915 = xc_math::pow(10. * C811 / 0.65124e2 + 1., 2) * 4. * Pi * C913 +
                        C914 * 4. * Pi * C810 * 20. * (10. * C811 / 0.65124e2 + 1.) / 0.65124e2;
    const double C916 = ((C410 * C402 + 1e-16) * 4. * C402 * 2. * (C410 * C402 + 1e-16) +
                         C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C419 +
                        ((C410 * C402 + 1e-16) * 4. * C410 * 2. * (C410 * C402 + 1e-16) +
                         C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C416;
    const double C917 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C918 = 0.130248e3 * xc_math::pow(10. * C814 / 0.65124e2 + 1., 2) * C916 +
                        C917 * 0.130248e3 * C813 * 20. * (10. * C814 / 0.65124e2 + 1.) / 0.65124e2;
    const double C919 =
        (-0.9648e2 * C410 * 4. * sigmaBb +
         C419 * 3. * (rhoB * -0.12864e3 * sigmaBb + 0. * C410 * 4. * sigmaBb)) /
            C815 +
        C918 * (C815 * 0. * C410 * 4. * sigmaBb - 3. * rhoB * -0.3216e2 * C410 * 4. * sigmaBb) /
            xc_math::pow(C815, 2);
    const double C920 = ((C410 * C402 + 1e-16) * 4. * C402 * 2. * (C410 * C402 + 1e-16) +
                         C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C419 +
                        ((C410 * C402 + 1e-16) * 4. * C410 * 2. * (C410 * C402 + 1e-16) +
                         C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C416;
    const double C921 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C922 =
        (3. * C410 * -0.12864e3 * sigmaBb + 3. * rhoB * -0.12864e3 * sigmaBb * C419) +
        0. * sigmaBb * C416;
    const double C923 = (xc_math::pow(10. * C818 / 0.65124e2 + 1., 2) * C819 * C920 +
                         C921 * C819 * C817 * 20. * (10. * C818 / 0.65124e2 + 1.) / 0.65124e2) +
                        C817 * xc_math::pow(10. * C818 / 0.65124e2 + 1., 2) * C922;
    const double C924 = (3. * C410 * -0.3216e2 * C402 * 4. * sigmaBb +
                         3. * rhoB * -0.3216e2 * C402 * 4. * sigmaBb * C419) +
                        (rhoB * 3. * C410 * -0.12864e3 * sigmaBb + 0. * C402 * 4. * sigmaBb) * C416;
    const double C925 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C926 = -320. * sigmaBb * (10. * C822 / 0.65124e2 + 1.) * C419 +
                        C925 * -800. * sigmaBb * 4. * C410 / 0.65124e2;
    const double C927 =
        ((C410 * C402 + 1e-16) * 4. * (C410 * 2. * C402 + 2. * (C410 * C402 + 1e-16)) +
         C402 * 4. * C410 * 2. * (C410 * C402 + 1e-16)) *
            C419 +
        ((C410 * C402 + 1e-16) * 8. * xc_math::pow(C410, 2) +
         C410 * 4. * C410 * 2. * (C410 * C402 + 1e-16)) *
            C416;
    const double C928 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C929 = ((xc_math::pow(10. * C825 / 0.65124e2 + 1., 2) * C927 +
                          (C410 * 4. * C402 * 2. * (C410 * C402 + 1e-16) +
                           xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                              xc_math::pow(10. * C825 / 0.65124e2 + 1., 2) * C419) +
                         C410 * 4. * C410 * 2. * (C410 * C402 + 1e-16) *
                             xc_math::pow(10. * C825 / 0.65124e2 + 1., 2) * C416) +
                        C928 * (C824 + C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) * 20. *
                            (10. * C825 / 0.65124e2 + 1.) / 0.65124e2;
    const double C930 = ((((0.130248e3 - 0. * (C823 / 0.130248e3 + C826)) * C923 -
                           0. * (C823 / 0.130248e3 + C826)) -
                          0.130248e3 * (C823 / 0.130248e3 + C826) * C924) -
                         (C821 + 0. * (C823 / 0.130248e3 + C826)) * C926) -
                        (0.130248e3 * C821 + 0. * (C823 / 0.130248e3 + C826)) * C929;
    const double C931 = ((C410 * C402 + 1e-16) * 4. * C402 * 2. * (C410 * C402 + 1e-16) +
                         C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C419 +
                        ((C410 * C402 + 1e-16) * 4. * C410 * 2. * (C410 * C402 + 1e-16) +
                         C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C416;
    const double C932 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C933 = 0.130248e3 * xc_math::pow(10. * C829 / 0.65124e2 + 1., 2) * C931 +
                        C932 * 0.130248e3 * C828 * 20. * (10. * C829 / 0.65124e2 + 1.) / 0.65124e2;
    const double C934 = ((C410 * C402 + 1e-16) * 4. * C402 * 2. * (C410 * C402 + 1e-16) +
                         C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C419 +
                        ((C410 * C402 + 1e-16) * 4. * C410 * 2. * (C410 * C402 + 1e-16) +
                         C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C416;
    const double C935 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C936 = 0.130248e3 * xc_math::pow(10. * C832 / 0.65124e2 + 1., 2) * C934 +
                        C935 * 0.130248e3 * C831 * 20. * (10. * C832 / 0.65124e2 + 1.) / 0.65124e2;
    const double C937 =
        (0. * C410 * 4. * sigmaBb +
         C419 * 3. * (C410 * -0.12864e3 * sigmaBb - 0.3216e2 * C410 * 4. * sigmaBb)) /
            C833 +
        C936 * (C833 * 0. * C410 * 4. * sigmaBb - 3. * C410 * -0.3216e2 * C410 * 4. * sigmaBb) /
            xc_math::pow(C833, 2);
    const double C938 = (((C886 * (C816 + C827 / xc_math::pow(C830, 2)) + C919 * C419) / (4. * Pi) +
                          C930 * C419 / (xc_math::pow(C830, 2) * 4. * Pi)) -
                         C933 * C419 * C827 * 2 * C830 / (xc_math::pow(C830, 4) * 4. * Pi)) +
                        C937 / (4. * Pi);
    const double C939 = ((C905 * C416 / xc_math::pow(0.130248e3 * C812, 2) -
                          C912 * C416 / xc_math::pow(0.130248e3 * C812, 2)) -
                         C915 * C416 * (C802 - C809) * 0.33929083008e5 * C812 /
                             xc_math::pow(0.130248e3 * C812, 4)) +
                        C416 * C938;
    const double C940 = ((C410 * C402 + 1e-16) * 4. * C402 * 2. * (C410 * C402 + 1e-16) +
                         C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C419 +
                        ((C410 * C402 + 1e-16) * 4. * C410 * 2. * (C410 * C402 + 1e-16) +
                         C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C416;
    const double C941 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C942 = xc_math::pow(10. * C838 / 0.65124e2 + 1., 2) * 4. * Pi * C940 +
                        C941 * 4. * Pi * C837 * 20. * (10. * C838 / 0.65124e2 + 1.) / 0.65124e2;
    const double C943 = (3. * C410 * -0.12864e3 * sigmaBb - 0.9648e2 * C410 * 4. * sigmaBb) +
                        (3. * rhoB * -0.12864e3 * sigmaBb +
                         3. * (rhoB * -0.12864e3 * sigmaBb + 0. * C410 * 4. * sigmaBb)) *
                            C419;
    const double C944 =
        3. * C410 * -0.3216e2 * C410 * 4. * sigmaBb +
        (rhoB * 3. * C410 * -0.12864e3 * sigmaBb + 3. * rhoB * -0.3216e2 * C410 * 4. * sigmaBb) *
            C419;
    const double C945 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C946 = -320. * sigmaBb * (10. * C842 / 0.65124e2 + 1.) * C416 +
                        C945 * -800. * sigmaBb * 4. * C402 / 0.65124e2;
    const double C947 =
        ((C410 * C402 + 1e-16) * 8. * xc_math::pow(C402, 2) +
         C402 * 4. * C402 * 2. * (C410 * C402 + 1e-16)) *
            C419 +
        ((C410 * C402 + 1e-16) * 4. * (C402 * 2. * C410 + 2. * (C410 * C402 + 1e-16)) +
         C410 * 4. * C402 * 2. * (C410 * C402 + 1e-16)) *
            C416;
    const double C948 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C949 = ((xc_math::pow(10. * C845 / 0.65124e2 + 1., 2) * C947 +
                          (C402 * 4. * C410 * 2. * (C410 * C402 + 1e-16) +
                           xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                              xc_math::pow(10. * C845 / 0.65124e2 + 1., 2) * C416) +
                         C402 * 4. * C402 * 2. * (C410 * C402 + 1e-16) *
                             xc_math::pow(10. * C845 / 0.65124e2 + 1., 2) * C419) +
                        C948 * (C844 + C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) * 20. *
                            (10. * C845 / 0.65124e2 + 1.) / 0.65124e2;
    const double C950 =
        ((0. * (C843 / 0.130248e3 + C846) * 4. * Pi +
          C416 * 0.130248e3 * (C843 / 0.130248e3 + C846) * 4. * Pi * C944) +
         (C416 * C841 * 0.520992e3 * Pi / 0.130248e3 + 0. * (C843 / 0.130248e3 + C846) * 4. * Pi) *
             C946) +
        (C416 * C841 * 0.520992e3 * Pi + 0. * (C843 / 0.130248e3 + C846) * 4. * Pi) * C949;
    const double C951 = ((C410 * C402 + 1e-16) * 4. * C402 * 2. * (C410 * C402 + 1e-16) +
                         C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C419 +
                        ((C410 * C402 + 1e-16) * 4. * C410 * 2. * (C410 * C402 + 1e-16) +
                         C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C416;
    const double C952 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C953 = xc_math::pow(10. * C849 / 0.65124e2 + 1., 2) * 4. * Pi * C951 +
                        C952 * 4. * Pi * C848 * 20. * (10. * C849 / 0.65124e2 + 1.) / 0.65124e2;
    const double C954 = ((C942 * 0.130248e3 * C416 * C840 + C943 * 0.130248e3 * C839 * C416) /
                             xc_math::pow(0.130248e3 * C850, 2) -
                         C950 / xc_math::pow(0.130248e3 * C850, 2)) -
                        C953 * (0.130248e3 * C839 * C416 * C840 - C847) * 0.33929083008e5 * C850 /
                            xc_math::pow(0.130248e3 * C850, 4);
    const double C955 = ((C410 * C402 + 1e-16) * 4. * C402 * 2. * (C410 * C402 + 1e-16) +
                         C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C419 +
                        ((C410 * C402 + 1e-16) * 4. * C410 * 2. * (C410 * C402 + 1e-16) +
                         C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C416;
    const double C956 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C957 = 0.130248e3 * xc_math::pow(10. * C853 / 0.65124e2 + 1., 2) * C955 +
                        C956 * 0.130248e3 * C852 * 20. * (10. * C853 / 0.65124e2 + 1.) / 0.65124e2;
    const double C958 =
        (-0.9648e2 * C402 * 4. * sigmaBb +
         C416 * 3. * (rhoB * -0.12864e3 * sigmaBb + 0. * C402 * 4. * sigmaBb)) /
            C854 +
        C957 * (C854 * 0. * C402 * 4. * sigmaBb - 3. * rhoB * -0.3216e2 * C402 * 4. * sigmaBb) /
            xc_math::pow(C854, 2);
    const double C959 = ((C410 * C402 + 1e-16) * 4. * C402 * 2. * (C410 * C402 + 1e-16) +
                         C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C419 +
                        ((C410 * C402 + 1e-16) * 4. * C410 * 2. * (C410 * C402 + 1e-16) +
                         C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C416;
    const double C960 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C961 =
        ((C856 * xc_math::pow(10. * C857 / 0.65124e2 + 1., 2) * -0.9648e2 * C402 * 4. * sigmaBb +
          (C856 * xc_math::pow(10. * C857 / 0.65124e2 + 1., 2) * 0. * C402 * 4. * sigmaBb +
           xc_math::pow(10. * C857 / 0.65124e2 + 1., 2) * 3. * rhoB * -0.3216e2 * C402 * 4. *
               sigmaBb) *
              C959) +
         (C856 * xc_math::pow(10. * C857 / 0.65124e2 + 1., 2) * 0. * C402 * 4. * sigmaBb +
          3. * rhoB * -0.3216e2 * C402 * 4. * sigmaBb * C856 * 20. * (10. * C857 / 0.65124e2 + 1.) /
              0.65124e2) *
             C960) +
        C856 * xc_math::pow(10. * C857 / 0.65124e2 + 1., 2) * 3. *
            (rhoB * -0.12864e3 * sigmaBb + 0. * C402 * 4. * sigmaBb) * C416;
    const double C962 = (3. * C410 * -0.3216e2 * C402 * 4. * sigmaBb +
                         3. * rhoB * -0.3216e2 * C402 * 4. * sigmaBb * C419) +
                        (rhoB * 3. * C410 * -0.12864e3 * sigmaBb + 0. * C402 * 4. * sigmaBb) * C416;
    const double C963 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C964 = -320. * sigmaBb * (10. * C860 / 0.65124e2 + 1.) * C416 +
                        C963 * -800. * sigmaBb * 4. * C402 / 0.65124e2;
    const double C965 =
        ((C410 * C402 + 1e-16) * 8. * xc_math::pow(C402, 2) +
         C402 * 4. * C402 * 2. * (C410 * C402 + 1e-16)) *
            C419 +
        ((C410 * C402 + 1e-16) * 4. * (C402 * 2. * C410 + 2. * (C410 * C402 + 1e-16)) +
         C410 * 4. * C402 * 2. * (C410 * C402 + 1e-16)) *
            C416;
    const double C966 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C967 = ((xc_math::pow(10. * C863 / 0.65124e2 + 1., 2) * C965 +
                          (C402 * 4. * C410 * 2. * (C410 * C402 + 1e-16) +
                           xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                              xc_math::pow(10. * C863 / 0.65124e2 + 1., 2) * C416) +
                         C402 * 4. * C402 * 2. * (C410 * C402 + 1e-16) *
                             xc_math::pow(10. * C863 / 0.65124e2 + 1., 2) * C419) +
                        C966 * (C862 + C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) * 20. *
                            (10. * C863 / 0.65124e2 + 1.) / 0.65124e2;
    const double C968 = ((((0.130248e3 - 0. * (C861 / 0.130248e3 + C864)) * C961 -
                           0. * (C861 / 0.130248e3 + C864)) -
                          0.130248e3 * (C861 / 0.130248e3 + C864) * C962) -
                         (C859 + 0. * (C861 / 0.130248e3 + C864)) * C964) -
                        (0.130248e3 * C859 + 0. * (C861 / 0.130248e3 + C864)) * C967;
    const double C969 = ((C410 * C402 + 1e-16) * 4. * C402 * 2. * (C410 * C402 + 1e-16) +
                         C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C419 +
                        ((C410 * C402 + 1e-16) * 4. * C410 * 2. * (C410 * C402 + 1e-16) +
                         C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C416;
    const double C970 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C971 = 0.130248e3 * xc_math::pow(10. * C867 / 0.65124e2 + 1., 2) * C969 +
                        C970 * 0.130248e3 * C866 * 20. * (10. * C867 / 0.65124e2 + 1.) / 0.65124e2;
    const double C972 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C973 =
        0.2412e2 * C972 / (0.65124e2 * xc_math::pow(10. * C869 / 0.65124e2 + 1., 2));
    const double C974 = ((C410 * C402 + 1e-16) * 4. * C402 * 2. * (C410 * C402 + 1e-16) +
                         C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C419 +
                        ((C410 * C402 + 1e-16) * 4. * C410 * 2. * (C410 * C402 + 1e-16) +
                         C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C416;
    const double C975 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C976 = 0.130248e3 * xc_math::pow(10. * C872 / 0.65124e2 + 1., 2) * C974 +
                        C975 * 0.130248e3 * C871 * 20. * (10. * C872 / 0.65124e2 + 1.) / 0.65124e2;
    const double C977 =
        ((0. * C402 * 4. * sigmaBb + C419 * -0.9648e2 * C402 * 4. * sigmaBb) +
         C416 * 3. * (C410 * -0.12864e3 * sigmaBb + 0. * C402 * 4. * sigmaBb)) /
            C873 +
        C976 * (C873 * 0. * C402 * 4. * sigmaBb - 3. * C410 * -0.3216e2 * C402 * 4. * sigmaBb) /
            xc_math::pow(C873, 2);
    const double C978 =
        ((((C886 * (C855 + C865 / xc_math::pow(C868, 2)) + C958 * C419) / (4. * Pi) +
           C968 * C419 / (xc_math::pow(C868, 2) * 4. * Pi)) -
          C971 * C419 * C865 * 2 * C868 / (xc_math::pow(C868, 4) * 4. * Pi)) +
         C973 / (4. * Pi)) +
        C977 / (4. * Pi);
    const double C979 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C980 = (C979 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2) * Pi * 20. *
                             (10. * C876 / 0.65124e2 + 1.) / 0.65124e2 +
                         Pi * xc_math::pow(10. * C876 / 0.65124e2 + 1., 2) * 4. * C402 * 2. *
                             (C410 * C402 + 1e-16) * C419) +
                        Pi * xc_math::pow(10. * C876 / 0.65124e2 + 1., 2) * 4. * C410 * 2. *
                            (C410 * C402 + 1e-16) * C416;
    const double C981 =
        ((0. * sigmaBb * C410 * C416 / (C877 * (C410 * C402 + 1e-16) * 0.130248e3) +
          C419 *
              (C877 * (C410 * C402 + 1e-16) * 0.130248e3 * -0.19296e3 * sigmaBb * C410 * C416 -
               sigmaBb * C410 * -0.3216e2 * C410 * 3. * C416 * 0.130248e3 * C877 * C402) /
              xc_math::pow(C877 * (C410 * C402 + 1e-16) * 0.130248e3, 2)) +
         C980 *
             (C877 * (C410 * C402 + 1e-16) * 0.130248e3 * 0. * sigmaBb * C410 * C416 -
              sigmaBb * C410 * -0.3216e2 * C410 * 3. * C416 * 0.130248e3 * (C410 * C402 + 1e-16)) /
             xc_math::pow(C877 * (C410 * C402 + 1e-16) * 0.130248e3, 2)) +
        C416 *
            (C877 * (C410 * C402 + 1e-16) * 0.130248e3 * 0. * sigmaBb * C410 * C416 -
             sigmaBb * C410 * -0.3216e2 * C410 * 3. * C416 * 0.130248e3 * C877 * C410) /
            xc_math::pow(C877 * (C410 * C402 + 1e-16) * 0.130248e3, 2);
    const double C982 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C983 =
        0.2412e2 * C982 / (0.65124e2 * xc_math::pow(10. * C879 / 0.65124e2 + 1., 2));
    const double C984 = ((C410 * C402 + 1e-16) * 4. * C402 * 2. * (C410 * C402 + 1e-16) +
                         C402 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C419 +
                        ((C410 * C402 + 1e-16) * 4. * C410 * 2. * (C410 * C402 + 1e-16) +
                         C410 * xc_math::pow(2. * (C410 * C402 + 1e-16), 2)) *
                            C416;
    const double C985 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                        (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C986 = 0.130248e3 * xc_math::pow(10. * C882 / 0.65124e2 + 1., 2) * C984 +
                        C985 * 0.130248e3 * C881 * 20. * (10. * C882 / 0.65124e2 + 1.) / 0.65124e2;
    const double C987 =
        ((0. * C402 * 4. * sigmaBb + C419 * -0.9648e2 * C402 * 4. * sigmaBb) +
         C416 * 3. * (C410 * -0.12864e3 * sigmaBb + 0. * C402 * 4. * sigmaBb)) /
            C883 +
        C986 * (C883 * 0. * C402 * 4. * sigmaBb - 3. * C410 * -0.3216e2 * C402 * 4. * sigmaBb) /
            xc_math::pow(C883, 2);
    const double C988 =
        ((((C419 * C954 + C419 * C978) + ((C851 + C875) + (C880 + C884) / (4. * Pi)) * C886) +
          C981) +
         C983 * C419 / (4. * Pi)) +
        C987 * C419 / (4. * Pi);
    tensor.upper[3] =
        -(C988 +
          (C939 + ((C788 + C798 / (4. * Pi)) * C888 + (C901 * C785 / (4. * Pi) + C785 * C891))));

    tensor.upper[6] = 0;

    tensor.upper[12] = 0;

    const double C1030 = C403 * (C403 - 1) * xc_math::pow(C408, C403 - 2) * xc_math::pow(C418, 2);
    const double C994 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C995 =
        Pi * 4. * xc_math::pow(10. * C994 / 0.65124e2 + 1., 2) * (C410 * C402 + 1e-16);
    const double C996 = C995 * 2. * 2 * (C410 * C402 + 1e-16) * 0.130248e3;
    const double C997 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C998 =
        Pi * 4. * xc_math::pow(10. * C997 / 0.65124e2 + 1., 2) * (C410 * C402 + 1e-16);
    const double C999 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C1000 = Pi * 4. * xc_math::pow(10. * C999 / 0.65124e2 + 1., 2) * C410;
    const double C1001 =
        xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C1002 = sigmaBb * 4. * C410 * -80. * (10. * C1001 / 0.65124e2 + 1.);
    const double C1003 =
        C1002 * 4. * Pi / (xc_math::pow(2. * (C410 * C402 + 1e-16), 2) * 0.130248e3);
    const double C1004 = C998 * 2. * 2 * C410 + 4. * (C1000 + C1003) * (C410 * C402 + 1e-16);
    const double C1005 = 0.6432e2 * C410 * 3. * rhoB * 0.130248e3 * C1004;
    const double C1006 = C416 * (C996 * (0. * C410 + 0. * C410 * rhoB) - C1005);
    const double C1007 =
        xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C1008 =
        Pi * 4. * xc_math::pow(10. * C1007 / 0.65124e2 + 1., 2) * (C410 * C402 + 1e-16);
    const double C1009 = C1008 * 2. * 2 * (C410 * C402 + 1e-16) * 0.130248e3;
    const double C1010 =
        xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C1011 =
        Pi * 4. * xc_math::pow(10. * C1010 / 0.65124e2 + 1., 2) * (C410 * C402 + 1e-16);
    const double C1012 = C1011 * 2. * 2 * (C410 * C402 + 1e-16) * 0.130248e3;
    const double C1013 =
        xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C1014 =
        Pi * 4. * xc_math::pow(10. * C1013 / 0.65124e2 + 1., 2) * (C410 * C402 + 1e-16);
    const double C1015 =
        xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C1016 = Pi * 4. * xc_math::pow(10. * C1015 / 0.65124e2 + 1., 2) * C402;
    const double C1017 =
        xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C1018 = sigmaBb * 4. * C402 * -80. * (10. * C1017 / 0.65124e2 + 1.);
    const double C1019 =
        C1018 * 4. * Pi / (xc_math::pow(2. * (C410 * C402 + 1e-16), 2) * 0.130248e3);
    const double C1020 = C1014 * 2. * 2 * C402 + 4. * (C1016 + C1019) * (C410 * C402 + 1e-16);
    const double C1021 = 0.6432e2 * C410 * 3. * rhoB * 0.130248e3 * C1020;
    const double C1022 = C1012 * (0. * C410 + (0. * C410 + 0.19296e3) * rhoB) - C1021;
    const double C1023 =
        xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C1024 =
        Pi * 4. * xc_math::pow(10. * C1023 / 0.65124e2 + 1., 2) * (C410 * C402 + 1e-16);
    const double C1025 = C1024 * 2. * 2 * (C410 * C402 + 1e-16) * 0.130248e3;
    const double C1026 =
        xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C1027 =
        Pi * 4. * xc_math::pow(10. * C1026 / 0.65124e2 + 1., 2) * (C410 * C402 + 1e-16);
    const double C1028 = C1027 * 2. * 2 * (C410 * C402 + 1e-16) * 0.130248e3;
    const double C1031 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                         (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C1032 =
        (C1031 * (C410 * C402 + 1e-16) * Pi * 4. * 20. * (10. * C994 / 0.65124e2 + 1.) / 0.65124e2 +
         Pi * 4. * xc_math::pow(10. * C994 / 0.65124e2 + 1., 2) * C402 * C419) +
        Pi * 4. * xc_math::pow(10. * C994 / 0.65124e2 + 1., 2) * C410 * C416;
    const double C1033 =
        (0.520992e3 * (C410 * C402 + 1e-16) * C1032 + 0.130248e3 * C995 * 2. * 2 * C402 * C419) +
        0.130248e3 * C995 * 2. * 2 * C410 * C416;
    const double C1034 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                         (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C1035 =
        (C1034 * (C410 * C402 + 1e-16) * Pi * 4. * 20. * (10. * C997 / 0.65124e2 + 1.) / 0.65124e2 +
         Pi * 4. * xc_math::pow(10. * C997 / 0.65124e2 + 1., 2) * C402 * C419) +
        Pi * 4. * xc_math::pow(10. * C997 / 0.65124e2 + 1., 2) * C410 * C416;
    const double C1036 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                         (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C1037 = C1036 * C410 * Pi * 4. * 20. * (10. * C999 / 0.65124e2 + 1.) / 0.65124e2 +
                         Pi * 4. * xc_math::pow(10. * C999 / 0.65124e2 + 1., 2) * C419;
    const double C1038 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                         (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C1039 = -320. * sigmaBb * (10. * C1001 / 0.65124e2 + 1.) * C419 +
                         C1038 * -800. * sigmaBb * 4. * C410 / 0.65124e2;
    const double C1040 =
        (C1039 * 4. * Pi / (xc_math::pow(2. * (C410 * C402 + 1e-16), 2) * 0.130248e3) +
         C419 *
             (0. * xc_math::pow(2. * (C410 * C402 + 1e-16), 2) -
              C1002 * 4. * Pi * 0.520992e3 * C402 * 2. * (C410 * C402 + 1e-16)) /
             xc_math::pow(xc_math::pow(2. * (C410 * C402 + 1e-16), 2) * 0.130248e3, 2)) +
        C416 *
            (0. * xc_math::pow(2. * (C410 * C402 + 1e-16), 2) -
             C1002 * 4. * Pi * 0.520992e3 * C410 * 2. * (C410 * C402 + 1e-16)) /
            xc_math::pow(xc_math::pow(2. * (C410 * C402 + 1e-16), 2) * 0.130248e3, 2);
    const double C1041 = (((4. * C410 * C1035 + (4 * C998 + 4. * (C1000 + C1003) * C402) * C419) +
                           4. * (C410 * C402 + 1e-16) * C1037) +
                          4. * (C410 * C402 + 1e-16) * C1040) +
                         4. * (C1000 + C1003) * C410 * C416;
    const double C1042 =
        ((0.19296e3 * C410 + 0. * C410 * rhoB) * 0.130248e3 * C1004 +
         (0. * C410 + (0. * C410 + 0.19296e3) * rhoB) * 0.130248e3 * C1004 * C419) +
        (0.130248e3 * 0.6432e2 * C410 * 3. * rhoB +
         (0. * C410 + 0. * C410 * rhoB) * 0.130248e3 * C1004) *
            C1041;
    const double C1043 =
        ((C416 * C996 * 0. * C410 + C416 * (0. * C410 + 0. * C410 * rhoB) * C1033) +
         C416 * C996 * 0. * rhoB * C419) -
        C416 * C1042;
    const double C1044 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                         (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C1045 = (C1044 * (C410 * C402 + 1e-16) * Pi * 4. * 20. *
                              (10. * C1007 / 0.65124e2 + 1.) / 0.65124e2 +
                          Pi * 4. * xc_math::pow(10. * C1007 / 0.65124e2 + 1., 2) * C402 * C419) +
                         Pi * 4. * xc_math::pow(10. * C1007 / 0.65124e2 + 1., 2) * C410 * C416;
    const double C1046 =
        (0.520992e3 * (C410 * C402 + 1e-16) * C1045 + 0.130248e3 * C1008 * 2. * 2 * C402 * C419) +
        0.130248e3 * C1008 * 2. * 2 * C410 * C416;
    const double C1047 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                         (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C1048 = (C1047 * (C410 * C402 + 1e-16) * Pi * 4. * 20. *
                              (10. * C1010 / 0.65124e2 + 1.) / 0.65124e2 +
                          Pi * 4. * xc_math::pow(10. * C1010 / 0.65124e2 + 1., 2) * C402 * C419) +
                         Pi * 4. * xc_math::pow(10. * C1010 / 0.65124e2 + 1., 2) * C410 * C416;
    const double C1049 =
        (0.520992e3 * (C410 * C402 + 1e-16) * C1048 + 0.130248e3 * C1011 * 2. * 2 * C402 * C419) +
        0.130248e3 * C1011 * 2. * 2 * C410 * C416;
    const double C1050 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                         (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C1051 = (C1050 * (C410 * C402 + 1e-16) * Pi * 4. * 20. *
                              (10. * C1013 / 0.65124e2 + 1.) / 0.65124e2 +
                          Pi * 4. * xc_math::pow(10. * C1013 / 0.65124e2 + 1., 2) * C402 * C419) +
                         Pi * 4. * xc_math::pow(10. * C1013 / 0.65124e2 + 1., 2) * C410 * C416;
    const double C1052 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                         (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C1053 = C1052 * C402 * Pi * 4. * 20. * (10. * C1015 / 0.65124e2 + 1.) / 0.65124e2 +
                         Pi * 4. * xc_math::pow(10. * C1015 / 0.65124e2 + 1., 2) * C416;
    const double C1054 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                         (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C1055 = -320. * sigmaBb * (10. * C1017 / 0.65124e2 + 1.) * C416 +
                         C1054 * -800. * sigmaBb * 4. * C402 / 0.65124e2;
    const double C1056 =
        (C1055 * 4. * Pi / (xc_math::pow(2. * (C410 * C402 + 1e-16), 2) * 0.130248e3) +
         C419 *
             (0. * xc_math::pow(2. * (C410 * C402 + 1e-16), 2) -
              C1018 * 4. * Pi * 0.520992e3 * C402 * 2. * (C410 * C402 + 1e-16)) /
             xc_math::pow(xc_math::pow(2. * (C410 * C402 + 1e-16), 2) * 0.130248e3, 2)) +
        C416 *
            (0. * xc_math::pow(2. * (C410 * C402 + 1e-16), 2) -
             C1018 * 4. * Pi * 0.520992e3 * C410 * 2. * (C410 * C402 + 1e-16)) /
            xc_math::pow(xc_math::pow(2. * (C410 * C402 + 1e-16), 2) * 0.130248e3, 2);
    const double C1057 = (((4. * C402 * C1051 + (4 * C1014 + 4. * (C1016 + C1019) * C410) * C416) +
                           4. * (C410 * C402 + 1e-16) * C1053) +
                          4. * (C410 * C402 + 1e-16) * C1056) +
                         4. * (C1016 + C1019) * C402 * C419;
    const double C1058 =
        ((0.19296e3 * C410 + 0. * C410 * rhoB) * 0.130248e3 * C1020 +
         (0. * C410 + (0. * C410 + 0.19296e3) * rhoB) * 0.130248e3 * C1020 * C419) +
        (0.130248e3 * 0.6432e2 * C410 * 3. * rhoB +
         (0. * C410 + 0. * C410 * rhoB) * 0.130248e3 * C1020) *
            C1057;
    const double C1059 =
        (C1012 * (0. * C410 + 0.19296e3) + (0. * C410 + (0. * C410 + 0.19296e3) * rhoB) * C1049) -
        C1058;
    const double C1060 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                         (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C1061 = (C1060 * (C410 * C402 + 1e-16) * Pi * 4. * 20. *
                              (10. * C1023 / 0.65124e2 + 1.) / 0.65124e2 +
                          Pi * 4. * xc_math::pow(10. * C1023 / 0.65124e2 + 1., 2) * C402 * C419) +
                         Pi * 4. * xc_math::pow(10. * C1023 / 0.65124e2 + 1., 2) * C410 * C416;
    const double C1062 =
        (0.520992e3 * (C410 * C402 + 1e-16) * C1061 + 0.130248e3 * C1024 * 2. * 2 * C402 * C419) +
        0.130248e3 * C1024 * 2. * 2 * C410 * C416;
    const double C1063 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                         (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C1064 = (C1063 * (C410 * C402 + 1e-16) * Pi * 4. * 20. *
                              (10. * C1026 / 0.65124e2 + 1.) / 0.65124e2 +
                          Pi * 4. * xc_math::pow(10. * C1026 / 0.65124e2 + 1., 2) * C402 * C419) +
                         Pi * 4. * xc_math::pow(10. * C1026 / 0.65124e2 + 1., 2) * C410 * C416;
    const double C1065 =
        (0.520992e3 * (C410 * C402 + 1e-16) * C1064 + 0.130248e3 * C1027 * 2. * 2 * C402 * C419) +
        0.130248e3 * C1027 * 2. * 2 * C410 * C416;
    const double C1066 = ((((0. * C410 / C1028 + C1030 * C1022 / xc_math::pow(C1025, 2)) +
                            C1059 * C419 / xc_math::pow(C1025, 2)) -
                           C1062 * C419 * C1022 * 2 * C1025 / xc_math::pow(C1025, 4)) +
                          C419 * (0. * rhoB + 0.19296e3) / C1028) -
                         C1065 * (0.19296e3 * C410 + 0. * C410 * rhoB) / xc_math::pow(C1028, 2);
    tensor.upper[22] =
        (C1046 * C1006 * 2 * C1009 / xc_math::pow(C1009, 4) - C1043 / xc_math::pow(C1009, 2)) -
        C1066;

    tensor.upper[8] = 0;

    tensor.upper[14] = 0;

    tensor.upper[24] = 0;

    tensor.upper[17] = 0;

    tensor.upper[27] = 0;

    const double C775 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C776 =
        Pi * 4. * xc_math::pow(10. * C775 / 0.65124e2 + 1., 2) * (C410 * C402 + 1e-16);
    const double C777 = C776 * 2. * 2 * (C410 * C402 + 1e-16) * 0.130248e3;
    const double C778 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C779 = 160. * (10. * C778 / 0.65124e2 + 1.) * 4. * Pi;
    const double C780 = C779 * 4. * rhoB * 3. * C410 * 0.6432e2 / (2. * 2);
    const double C781 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C410 * C402 + 1e-16)), 2);
    const double C782 =
        Pi * 4. * xc_math::pow(10. * C781 / 0.65124e2 + 1., 2) * (C410 * C402 + 1e-16);
    const double C783 = C782 * 2. * 2 * (C410 * C402 + 1e-16) * 0.130248e3;
    const double C1067 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                         (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C1068 =
        (C1067 * (C410 * C402 + 1e-16) * Pi * 4. * 20. * (10. * C775 / 0.65124e2 + 1.) / 0.65124e2 +
         Pi * 4. * xc_math::pow(10. * C775 / 0.65124e2 + 1., 2) * C402 * C419) +
        Pi * 4. * xc_math::pow(10. * C775 / 0.65124e2 + 1., 2) * C410 * C416;
    const double C1069 =
        (0.520992e3 * (C410 * C402 + 1e-16) * C1068 + 0.130248e3 * C776 * 2. * 2 * C402 * C419) +
        0.130248e3 * C776 * 2. * 2 * C410 * C416;
    const double C1070 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                         (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C1071 = C1070 * 6400. * Pi / 0.65124e2;
    const double C1072 = ((0.77184e3 * C779 * C410 + C1071 * 0.77184e3 * rhoB * C410) +
                          C419 * 0.19296e3 * C779 * 4. * rhoB) /
                         (2. * 2);
    const double C1073 = (C419 * -4. * C402 * 4. * sigmaBb + C416 * -4. * C410 * 4. * sigmaBb) /
                         (2. * (C410 * C402 + 1e-16) * xc_math::pow(2. * (C410 * C402 + 1e-16), 2));
    const double C1074 =
        (C1073 * (C410 * C402 + 1e-16) * Pi * 4. * 20. * (10. * C781 / 0.65124e2 + 1.) / 0.65124e2 +
         Pi * 4. * xc_math::pow(10. * C781 / 0.65124e2 + 1., 2) * C402 * C419) +
        Pi * 4. * xc_math::pow(10. * C781 / 0.65124e2 + 1., 2) * C410 * C416;
    const double C1075 =
        (0.520992e3 * (C410 * C402 + 1e-16) * C1074 + 0.130248e3 * C782 * 2. * 2 * C402 * C419) +
        0.130248e3 * C782 * 2. * 2 * C410 * C416;
    const double C1076 =
        (((C777 * 0. * C410 + C1069 * (0. * C410 + 0. * C410 * rhoB)) + C419 * C777 * 0. * rhoB) /
             xc_math::pow(C783, 2) -
         C1072 / xc_math::pow(C783, 2)) -
        C1075 * (C777 * (0. * C410 + 0. * C410 * rhoB) - C780) * 2 * C783 / xc_math::pow(C783, 4);
    tensor.upper[31] = -C1076;

    const double C1077 = 8. / ((C409 * C401 + 1e-16) * 2. * 2 * (C409 * C401 + 1e-16) * 2.);
    const double C1078 =
        C1077 * (C409 * C401 + 1e-16) * Pi * 4. * 20. * (10. * C743 / 0.65124e2 + 1.) / 0.65124e2;
    const double C1079 = 0.520992e3 * (C409 * C401 + 1e-16) * C1078;
    const double C1080 = 8. / ((C409 * C401 + 1e-16) * 2. * 2 * (C409 * C401 + 1e-16) * 2.);
    const double C1081 = C1080 * 6400. * Pi / 0.65124e2;
    const double C1082 = C1081 * 0.77184e3 * rhoA * C409 / (2. * 2);
    const double C1083 = 8. / ((C409 * C401 + 1e-16) * 2. * 2 * (C409 * C401 + 1e-16) * 2.);
    const double C1084 =
        C1083 * (C409 * C401 + 1e-16) * Pi * 4. * 20. * (10. * C749 / 0.65124e2 + 1.) / 0.65124e2;
    const double C1085 = 0.520992e3 * (C409 * C401 + 1e-16) * C1084;
    const double C1086 =
        (C1079 * (0. * C409 + 0. * C409 * rhoA) / xc_math::pow(C751, 2) -
         C1082 / xc_math::pow(C751, 2)) -
        C1085 * (C745 * (0. * C409 + 0. * C409 * rhoA) - C748) * 2 * C751 / xc_math::pow(C751, 4);
    tensor.upper[9] = -C1086;

    tensor.upper[15] = 0;

    tensor.upper[25] = 0;

    tensor.upper[18] = 0;

    tensor.upper[28] = 0;

    tensor.upper[32] = 0;

    tensor.upper[19] = 0;

    tensor.upper[29] = 0;

    tensor.upper[33] = 0;

    const double C1087 = 8. / ((C410 * C402 + 1e-16) * 2. * 2 * (C410 * C402 + 1e-16) * 2.);
    const double C1088 =
        C1087 * (C410 * C402 + 1e-16) * Pi * 4. * 20. * (10. * C775 / 0.65124e2 + 1.) / 0.65124e2;
    const double C1089 = 0.520992e3 * (C410 * C402 + 1e-16) * C1088;
    const double C1090 = 8. / ((C410 * C402 + 1e-16) * 2. * 2 * (C410 * C402 + 1e-16) * 2.);
    const double C1091 = C1090 * 6400. * Pi / 0.65124e2;
    const double C1092 = C1091 * 0.77184e3 * rhoB * C410 / (2. * 2);
    const double C1093 = 8. / ((C410 * C402 + 1e-16) * 2. * 2 * (C410 * C402 + 1e-16) * 2.);
    const double C1094 =
        C1093 * (C410 * C402 + 1e-16) * Pi * 4. * 20. * (10. * C781 / 0.65124e2 + 1.) / 0.65124e2;
    const double C1095 = 0.520992e3 * (C410 * C402 + 1e-16) * C1094;
    const double C1096 =
        (C1089 * (0. * C410 + 0. * C410 * rhoB) / xc_math::pow(C783, 2) -
         C1092 / xc_math::pow(C783, 2)) -
        C1095 * (C777 * (0. * C410 + 0. * C410 * rhoB) - C780) * 2 * C783 / xc_math::pow(C783, 4);
    tensor.upper[34] = -C1096;
}

} // namespace excgrid::device::kernels
