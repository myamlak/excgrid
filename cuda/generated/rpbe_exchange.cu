
// excgrid codegen source: the Hammer-Hansen-Norskov 1999 RPBE GGA exchange functional.
// RPBE keeps PBE's kappa and mu and changes only the enhancement's form, to
//   Fx(s) = 1 + kappa (1 - exp(-mu s^2 / kappa)).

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
RpbeExchange(double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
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

    const double C330 = 2. * rhoA;
    const double C331 = 2. * rhoB;
    const double C332 = 1. / 3.;
    const double C333 = xc_math::pow(Pi, 2);
    const double C334 = C333 * C330;
    const double C335 = C333 * C331;
    const double C336 = 3. * C334;
    const double C337 = 3. * C335;
    const double C338 = xc_math::pow(C336, C332);
    const double C339 = xc_math::pow(C337, C332);

    result.exc =
        -((0.804 * (1. - xc_math::exp(-0.2195149727645171 *
                                      xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                       (2. * (C339 * C331 + 1e-16)),
                                                   2) /
                                      0.804)) +
           1.) *
              rhoB * 3. * C339 +
          (0.804 * (1. - xc_math::exp(-0.2195149727645171 *
                                      xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                       (2. * (C338 * C330 + 1e-16)),
                                                   2) /
                                      0.804)) +
           1.) *
              rhoA * 3. * C338) /
        (4. * Pi);

    const double C341 = 2.;
    const double C342 = C333 * C341;
    const double C343 = 3. * C342;
    const double C344 =
        C332 * xc_math::pow(C336 + 6. * xc_math::pow(Pi, 2) * SigmaGuard, C332 - 1) * C343;

    result.vrhoA =
        -(C341 * rhoA * 3. * C338 * 0.804 *
              xc_math::exp(-0.2195149727645171 *
                           xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                            (2. * (C338 * C330 + 1e-16)),
                                        2) /
                           0.804) *
              -0.8780598910580684 * C338 * (4. * sigmaAa + 4. * SigmaGuard) /
              (1.608 * (C338 * C330 + 1e-16) * xc_math::pow(2. * (C338 * C330 + 1e-16), 2) * 4. *
               Pi) +
          (C344 *
               ((0.804 *
                     (1. - xc_math::exp(-0.2195149727645171 *
                                        xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                         (2. * (C338 * C330 + 1e-16)),
                                                     2) /
                                        0.804)) +
                 1.) *
                    3. * rhoA +
                rhoA * 3. * C338 * 0.804 *
                    xc_math::exp(-0.2195149727645171 *
                                 xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                  (2. * (C338 * C330 + 1e-16)),
                                              2) /
                                 0.804) *
                    -0.8780598910580684 * C330 * (4. * sigmaAa + 4. * SigmaGuard) /
                    (1.608 * (C338 * C330 + 1e-16) * xc_math::pow(2. * (C338 * C330 + 1e-16), 2))) +
           (0.804 * (1. - xc_math::exp(-0.2195149727645171 *
                                       xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                        (2. * (C338 * C330 + 1e-16)),
                                                    2) /
                                       0.804)) +
            1.) *
               3. * C338) /
              (4. * Pi));

    const double C347 = 2.;
    const double C348 = C333 * C347;
    const double C349 = 3. * C348;
    const double C350 =
        C332 * xc_math::pow(C337 + 6. * xc_math::pow(Pi, 2) * SigmaGuard, C332 - 1) * C349;

    result.vrhoB =
        -(C347 * rhoB * 3. * C339 * 0.804 *
              xc_math::exp(-0.2195149727645171 *
                           xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                            (2. * (C339 * C331 + 1e-16)),
                                        2) /
                           0.804) *
              -0.8780598910580684 * C339 * (4. * sigmaBb + 4. * SigmaGuard) /
              (1.608 * (C339 * C331 + 1e-16) * xc_math::pow(2. * (C339 * C331 + 1e-16), 2) * 4. *
               Pi) +
          (C350 *
               ((0.804 *
                     (1. - xc_math::exp(-0.2195149727645171 *
                                        xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                         (2. * (C339 * C331 + 1e-16)),
                                                     2) /
                                        0.804)) +
                 1.) *
                    3. * rhoB +
                rhoB * 3. * C339 * 0.804 *
                    xc_math::exp(-0.2195149727645171 *
                                 xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                  (2. * (C339 * C331 + 1e-16)),
                                              2) /
                                 0.804) *
                    -0.8780598910580684 * C331 * (4. * sigmaBb + 4. * SigmaGuard) /
                    (1.608 * (C339 * C331 + 1e-16) * xc_math::pow(2. * (C339 * C331 + 1e-16), 2))) +
           (0.804 * (1. - xc_math::exp(-0.2195149727645171 *
                                       xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                        (2. * (C339 * C331 + 1e-16)),
                                                    2) /
                                       0.804)) +
            1.) *
               3. * C339) /
              (4. * Pi));

    result.vsigmaAa = -1.7561197821161368 *
                      xc_math::exp(-0.2195149727645171 *
                                   xc_math::pow(xc_math::sqrt(4. * sigmaAa + 4. * SigmaGuard) /
                                                    (2. * (C338 * C330 + 1e-16)),
                                                2) /
                                   0.804) *
                      0.804 * C338 * 3. * rhoA /
                      (Pi * 4. * (C338 * C330 + 1e-16) * 2. * 2 * (C338 * C330 + 1e-16) * 1.608);

    result.vsigmaAb = 0;

    result.vsigmaBb = -1.7561197821161368 *
                      xc_math::exp(-0.2195149727645171 *
                                   xc_math::pow(xc_math::sqrt(4. * sigmaBb + 4. * SigmaGuard) /
                                                    (2. * (C339 * C331 + 1e-16)),
                                                2) /
                                   0.804) *
                      0.804 * C339 * 3. * rhoB /
                      (Pi * 4. * (C339 * C331 + 1e-16) * 2. * 2 * (C339 * C331 + 1e-16) * 1.608);

    return result;
}

EXCGRID_HD void RpbeExchangeSecondDerivatives(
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
    const double C70 = 0.804 * (1. - xc_math::exp(-0.2195149727645171 * C69 / 0.804));
    const double C71 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C72 =
        xc_math::exp(-0.2195149727645171 * C71 / 0.804) * -0.8780598910580684 * C46 * 4. * sigmaAa;
    const double C73 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C74 = rhoA * 3. * C54 * 0.804 * C72 / (1.608 * C73);
    const double C75 = C68 * ((C70 + 1.) * 3. * rhoA + C74) / (4. * Pi);
    const double C76 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C77 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C78 =
        xc_math::exp(-0.2195149727645171 * C77 / 0.804) * -0.8780598910580684 * C54 * 4. * sigmaAa;
    const double C79 = rhoA * 3. * C54 * 0.705960152410687 * C54 * 4. * sigmaAa * C78;
    const double C80 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C81 = 1.608 * C76 * 4. * Pi * C60 * C79 / (1.608 * C80);
    const double C82 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C83 =
        xc_math::exp(-0.2195149727645171 * C82 / 0.804) * -0.8780598910580684 * C54 * 4. * sigmaAa;
    const double C84 = (C54 * C46 + 1e-16) * 4. * C54 * 2. * (C54 * C46 + 1e-16);
    const double C85 = (C84 + C54 * xc_math::pow(2. * (C54 * C46 + 1e-16), 2)) * 4. * Pi;
    const double C86 = C60 * rhoA * 3. * C54 * 0.804 * C83 * 1.608 * C85;
    const double C87 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C88 = (C81 - C86) / xc_math::pow(1.608 * C87 * 4. * Pi, 2);
    const double C89 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C90 =
        xc_math::exp(-0.2195149727645171 * C89 / 0.804) * -0.8780598910580684 * C54 * 4. * sigmaAa;
    const double C91 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C92 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C93 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C94 =
        xc_math::exp(-0.2195149727645171 * C93 / 0.804) * -3.5122395642322736 * sigmaAa;
    const double C95 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C96 =
        xc_math::exp(-0.2195149727645171 * C95 / 0.804) * -0.8780598910580684 * C54 * 4. * sigmaAa;
    const double C97 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C98 = -0.8780598910580684 * C46 * 4. * sigmaAa * C96 / (1.608 * C97);
    const double C99 = C92 * rhoA * 3. * C54 * 0.804 * (C94 - C98);
    const double C100 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C101 =
        xc_math::exp(-0.2195149727645171 * C100 / 0.804) * -0.8780598910580684 * C46 * 4. * sigmaAa;
    const double C102 = (C54 * C46 + 1e-16) * 4. * C54 * 2. * (C54 * C46 + 1e-16);
    const double C103 = 1.608 * (C102 + C54 * xc_math::pow(2. * (C54 * C46 + 1e-16), 2));
    const double C104 = 1.608 * C99 - rhoA * 3. * C54 * 0.804 * C101 * C103;
    const double C105 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C106 =
        3. * rhoA * 0.804 * C90 / (1.608 * C91) + C104 / xc_math::pow(1.608 * C105, 2);
    const double C107 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C108 =
        xc_math::exp(-0.2195149727645171 * C107 / 0.804) * -0.8780598910580684 * C54 * 4. * sigmaAa;
    const double C109 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C110 = C63 * C106 + 3. * C54 * 0.804 * C108 / (1.608 * C109);
    const double C111 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C112 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C113 =
        xc_math::exp(-0.2195149727645171 * C112 / 0.804) * -3.5122395642322736 * sigmaAa;
    const double C114 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C115 =
        xc_math::exp(-0.2195149727645171 * C114 / 0.804) * -0.8780598910580684 * C46 * 4. * sigmaAa;
    const double C116 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C117 = -0.8780598910580684 * C54 * 4. * sigmaAa * C115 / (1.608 * C116);
    const double C118 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C119 =
        xc_math::exp(-0.2195149727645171 * C118 / 0.804) * -0.8780598910580684 * C54 * 4. * sigmaAa;
    const double C120 = rhoA * 3. * C54 * 0.804 * (C113 - C117) + 3. * rhoA * 0.804 * C119;
    const double C121 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C122 =
        xc_math::exp(-0.2195149727645171 * C121 / 0.804) * -0.8780598910580684 * C54 * 4. * sigmaAa;
    const double C123 = (C54 * C46 + 1e-16) * 4. * C46 * 2. * (C54 * C46 + 1e-16);
    const double C124 = (C123 + C46 * xc_math::pow(2. * (C54 * C46 + 1e-16), 2)) * 4. * Pi;
    const double C125 = C60 * rhoA * 3. * C54 * 0.804 * C122 * 1.608 * C124;
    const double C126 = 1.608 * C111 * 4. * Pi * C60 * C120 - C125;
    const double C127 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C128 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C129 =
        xc_math::exp(-0.2195149727645171 * C128 / 0.804) * -0.8780598910580684 * C46 * 4. * sigmaAa;
    const double C130 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C131 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C132 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C133 =
        xc_math::exp(-0.2195149727645171 * C132 / 0.804) * -0.8780598910580684 * C46 * 4. * sigmaAa;
    const double C134 = rhoA * 3. * C54 * 0.705960152410687 * C46 * 4. * sigmaAa * C133;
    const double C135 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C136 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C137 =
        xc_math::exp(-0.2195149727645171 * C136 / 0.804) * -0.8780598910580684 * C46 * 4. * sigmaAa;
    const double C138 = C134 / (1.608 * C135) + 3. * rhoA * 0.804 * C137;
    const double C139 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C140 =
        xc_math::exp(-0.2195149727645171 * C139 / 0.804) * -0.8780598910580684 * C46 * 4. * sigmaAa;
    const double C141 = (C54 * C46 + 1e-16) * 4. * C46 * 2. * (C54 * C46 + 1e-16);
    const double C142 = 1.608 * (C141 + C46 * xc_math::pow(2. * (C54 * C46 + 1e-16), 2));
    const double C143 = 1.608 * C131 * C138 - rhoA * 3. * C54 * 0.804 * C140 * C142;
    const double C144 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C145 =
        3. * rhoA * 0.804 * C129 / (1.608 * C130) + C143 / xc_math::pow(1.608 * C144, 2);
    const double C146 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C147 = 0.804 * (1. - xc_math::exp(-0.2195149727645171 * C146 / 0.804));
    const double C148 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C149 =
        xc_math::exp(-0.2195149727645171 * C148 / 0.804) * -0.8780598910580684 * C46 * 4. * sigmaAa;
    const double C150 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C151 = 3. * (C147 + 1.) + 3. * C54 * 0.804 * C149 / (1.608 * C150);
    const double C152 =
        C126 / xc_math::pow(1.608 * C127 * 4. * Pi, 2) + (C63 * C145 + C151) / (4. * Pi);
    const double C153 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C154 =
        xc_math::exp(-0.2195149727645171 * C153 / 0.804) * -0.8780598910580684 * C54 * 4. * sigmaAa;
    const double C155 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C156 = C60 * 3. * C54 * 0.804 * C154 / (1.608 * C155 * 4. * Pi);
    const double C157 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C158 = 0.804 * (1. - xc_math::exp(-0.2195149727645171 * C157 / 0.804));
    const double C159 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C160 =
        xc_math::exp(-0.2195149727645171 * C159 / 0.804) * -0.8780598910580684 * C46 * 4. * sigmaAa;
    const double C161 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C162 = 3. * (C158 + 1.) + 3. * C54 * 0.804 * C160 / (1.608 * C161);
    const double C163 =
        (C88 + C110 / (4. * Pi)) * C60 + (C152 * C63 + (C156 + C63 * C162 / (4. * Pi)));
    upper[0] = -(C75 + C163);

    upper[1] = 0;

    const double C164 = Pi * 4. * (C54 * C46 + 1e-16) * 2. * 2 * (C54 * C46 + 1e-16);
    const double C165 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C166 =
        xc_math::exp(-0.2195149727645171 * C165 / 0.804) * -0.8780598910580684 * C54 * 4. * sigmaAa;
    const double C167 = C164 * 1.608 * rhoA * 3. * C54 * -1.4119203048213739 * C166;
    const double C168 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C169 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C170 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C169 / 0.804);
    const double C171 = Pi * 4. * (C54 * C46 + 1e-16) * 2. * 2 * C54;
    const double C172 = C171 + 4. * Pi * 4. * C54 * (C54 * C46 + 1e-16);
    const double C173 = C170 * 0.804 * C54 * 3. * rhoA * 1.608 * C172;
    const double C174 = Pi * 4. * (C54 * C46 + 1e-16) * 2. * 2 * (C54 * C46 + 1e-16);
    const double C175 = C60 * (C167 / (1.608 * C168) - C173) / xc_math::pow(C174 * 1.608, 2);
    const double C176 = Pi * 4. * (C54 * C46 + 1e-16) * 2. * 2 * (C54 * C46 + 1e-16);
    const double C177 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C178 = 1.4119203048213739 * xc_math::exp(-0.2195149727645171 * C177 / 0.804);
    const double C179 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C180 =
        xc_math::exp(-0.2195149727645171 * C179 / 0.804) * -0.8780598910580684 * C46 * 4. * sigmaAa;
    const double C181 = (C54 * C46 + 1e-16) * xc_math::pow(2. * (C54 * C46 + 1e-16), 2);
    const double C182 = C178 + C54 * -1.4119203048213739 * C180 / (1.608 * C181);
    const double C183 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C184 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C183 / 0.804);
    const double C185 = Pi * 4. * (C54 * C46 + 1e-16) * 2. * 2 * C46;
    const double C186 = C185 + 4. * Pi * 4. * C46 * (C54 * C46 + 1e-16);
    const double C187 = C184 * 0.804 * C54 * 3. * rhoA * 1.608 * C186;
    const double C188 = C63 * (C176 * 1.608 * 3. * C182 * rhoA - C187);
    const double C189 = Pi * 4. * (C54 * C46 + 1e-16) * 2. * 2 * (C54 * C46 + 1e-16);
    const double C190 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C191 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C190 / 0.804);
    const double C192 = Pi * 4. * (C54 * C46 + 1e-16) * 2. * 2 * (C54 * C46 + 1e-16);
    const double C193 =
        C188 / xc_math::pow(C189 * 1.608, 2) + 3. * C191 * 0.804 * C54 / (C192 * 1.608);
    upper[2] = -(C175 + C193);

    upper[3] = 0;

    upper[4] = 0;

    const double C47 = 2. * rhoB;
    const double C51 = C49 * C47;
    const double C53 = 3. * C51;
    const double C55 = xc_math::pow(C53, C48);
    const double C64 = 2.;
    const double C65 = C49 * C64;
    const double C66 = 3. * C65;
    const double C67 = C48 * xc_math::pow(C53, C48 - 1) * C66;
    const double C194 = C48 * (C48 - 1) * xc_math::pow(C53, C48 - 2) * xc_math::pow(C66, 2);
    const double C195 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C196 = 0.804 * (1. - xc_math::exp(-0.2195149727645171 * C195 / 0.804));
    const double C197 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C198 =
        xc_math::exp(-0.2195149727645171 * C197 / 0.804) * -0.8780598910580684 * C47 * 4. * sigmaBb;
    const double C199 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C200 = rhoB * 3. * C55 * 0.804 * C198 / (1.608 * C199);
    const double C201 = C194 * ((C196 + 1.) * 3. * rhoB + C200) / (4. * Pi);
    const double C202 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C203 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C204 =
        xc_math::exp(-0.2195149727645171 * C203 / 0.804) * -0.8780598910580684 * C55 * 4. * sigmaBb;
    const double C205 = rhoB * 3. * C55 * 0.705960152410687 * C55 * 4. * sigmaBb * C204;
    const double C206 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C207 = 1.608 * C202 * 4. * Pi * C64 * C205 / (1.608 * C206);
    const double C208 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C209 =
        xc_math::exp(-0.2195149727645171 * C208 / 0.804) * -0.8780598910580684 * C55 * 4. * sigmaBb;
    const double C210 = (C55 * C47 + 1e-16) * 4. * C55 * 2. * (C55 * C47 + 1e-16);
    const double C211 = (C210 + C55 * xc_math::pow(2. * (C55 * C47 + 1e-16), 2)) * 4. * Pi;
    const double C212 = C64 * rhoB * 3. * C55 * 0.804 * C209 * 1.608 * C211;
    const double C213 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C214 = (C207 - C212) / xc_math::pow(1.608 * C213 * 4. * Pi, 2);
    const double C215 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C216 =
        xc_math::exp(-0.2195149727645171 * C215 / 0.804) * -0.8780598910580684 * C55 * 4. * sigmaBb;
    const double C217 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C218 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C219 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C220 =
        xc_math::exp(-0.2195149727645171 * C219 / 0.804) * -3.5122395642322736 * sigmaBb;
    const double C221 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C222 =
        xc_math::exp(-0.2195149727645171 * C221 / 0.804) * -0.8780598910580684 * C55 * 4. * sigmaBb;
    const double C223 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C224 = -0.8780598910580684 * C47 * 4. * sigmaBb * C222 / (1.608 * C223);
    const double C225 = C218 * rhoB * 3. * C55 * 0.804 * (C220 - C224);
    const double C226 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C227 =
        xc_math::exp(-0.2195149727645171 * C226 / 0.804) * -0.8780598910580684 * C47 * 4. * sigmaBb;
    const double C228 = (C55 * C47 + 1e-16) * 4. * C55 * 2. * (C55 * C47 + 1e-16);
    const double C229 = 1.608 * (C228 + C55 * xc_math::pow(2. * (C55 * C47 + 1e-16), 2));
    const double C230 = 1.608 * C225 - rhoB * 3. * C55 * 0.804 * C227 * C229;
    const double C231 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C232 =
        3. * rhoB * 0.804 * C216 / (1.608 * C217) + C230 / xc_math::pow(1.608 * C231, 2);
    const double C233 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C234 =
        xc_math::exp(-0.2195149727645171 * C233 / 0.804) * -0.8780598910580684 * C55 * 4. * sigmaBb;
    const double C235 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C236 = C67 * C232 + 3. * C55 * 0.804 * C234 / (1.608 * C235);
    const double C237 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C238 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C239 =
        xc_math::exp(-0.2195149727645171 * C238 / 0.804) * -3.5122395642322736 * sigmaBb;
    const double C240 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C241 =
        xc_math::exp(-0.2195149727645171 * C240 / 0.804) * -0.8780598910580684 * C47 * 4. * sigmaBb;
    const double C242 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C243 = -0.8780598910580684 * C55 * 4. * sigmaBb * C241 / (1.608 * C242);
    const double C244 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C245 =
        xc_math::exp(-0.2195149727645171 * C244 / 0.804) * -0.8780598910580684 * C55 * 4. * sigmaBb;
    const double C246 = rhoB * 3. * C55 * 0.804 * (C239 - C243) + 3. * rhoB * 0.804 * C245;
    const double C247 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C248 =
        xc_math::exp(-0.2195149727645171 * C247 / 0.804) * -0.8780598910580684 * C55 * 4. * sigmaBb;
    const double C249 = (C55 * C47 + 1e-16) * 4. * C47 * 2. * (C55 * C47 + 1e-16);
    const double C250 = (C249 + C47 * xc_math::pow(2. * (C55 * C47 + 1e-16), 2)) * 4. * Pi;
    const double C251 = C64 * rhoB * 3. * C55 * 0.804 * C248 * 1.608 * C250;
    const double C252 = 1.608 * C237 * 4. * Pi * C64 * C246 - C251;
    const double C253 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C254 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C255 =
        xc_math::exp(-0.2195149727645171 * C254 / 0.804) * -0.8780598910580684 * C47 * 4. * sigmaBb;
    const double C256 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C257 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C258 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C259 =
        xc_math::exp(-0.2195149727645171 * C258 / 0.804) * -0.8780598910580684 * C47 * 4. * sigmaBb;
    const double C260 = rhoB * 3. * C55 * 0.705960152410687 * C47 * 4. * sigmaBb * C259;
    const double C261 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C262 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C263 =
        xc_math::exp(-0.2195149727645171 * C262 / 0.804) * -0.8780598910580684 * C47 * 4. * sigmaBb;
    const double C264 = C260 / (1.608 * C261) + 3. * rhoB * 0.804 * C263;
    const double C265 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C266 =
        xc_math::exp(-0.2195149727645171 * C265 / 0.804) * -0.8780598910580684 * C47 * 4. * sigmaBb;
    const double C267 = (C55 * C47 + 1e-16) * 4. * C47 * 2. * (C55 * C47 + 1e-16);
    const double C268 = 1.608 * (C267 + C47 * xc_math::pow(2. * (C55 * C47 + 1e-16), 2));
    const double C269 = 1.608 * C257 * C264 - rhoB * 3. * C55 * 0.804 * C266 * C268;
    const double C270 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C271 =
        3. * rhoB * 0.804 * C255 / (1.608 * C256) + C269 / xc_math::pow(1.608 * C270, 2);
    const double C272 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C273 = 0.804 * (1. - xc_math::exp(-0.2195149727645171 * C272 / 0.804));
    const double C274 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C275 =
        xc_math::exp(-0.2195149727645171 * C274 / 0.804) * -0.8780598910580684 * C47 * 4. * sigmaBb;
    const double C276 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C277 = 3. * (C273 + 1.) + 3. * C55 * 0.804 * C275 / (1.608 * C276);
    const double C278 =
        C252 / xc_math::pow(1.608 * C253 * 4. * Pi, 2) + (C67 * C271 + C277) / (4. * Pi);
    const double C279 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C280 =
        xc_math::exp(-0.2195149727645171 * C279 / 0.804) * -0.8780598910580684 * C55 * 4. * sigmaBb;
    const double C281 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C282 = C64 * 3. * C55 * 0.804 * C280 / (1.608 * C281 * 4. * Pi);
    const double C283 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C284 = 0.804 * (1. - xc_math::exp(-0.2195149727645171 * C283 / 0.804));
    const double C285 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C286 =
        xc_math::exp(-0.2195149727645171 * C285 / 0.804) * -0.8780598910580684 * C47 * 4. * sigmaBb;
    const double C287 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C288 = 3. * (C284 + 1.) + 3. * C55 * 0.804 * C286 / (1.608 * C287);
    const double C289 =
        (C214 + C236 / (4. * Pi)) * C64 + (C278 * C67 + (C282 + C67 * C288 / (4. * Pi)));
    upper[5] = -(C201 + C289);

    upper[6] = 0;

    upper[7] = 0;

    const double C290 = Pi * 4. * (C55 * C47 + 1e-16) * 2. * 2 * (C55 * C47 + 1e-16);
    const double C291 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C292 =
        xc_math::exp(-0.2195149727645171 * C291 / 0.804) * -0.8780598910580684 * C55 * 4. * sigmaBb;
    const double C293 = C290 * 1.608 * rhoB * 3. * C55 * -1.4119203048213739 * C292;
    const double C294 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C295 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C296 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C295 / 0.804);
    const double C297 = Pi * 4. * (C55 * C47 + 1e-16) * 2. * 2 * C55;
    const double C298 = C297 + 4. * Pi * 4. * C55 * (C55 * C47 + 1e-16);
    const double C299 = C296 * 0.804 * C55 * 3. * rhoB * 1.608 * C298;
    const double C300 = Pi * 4. * (C55 * C47 + 1e-16) * 2. * 2 * (C55 * C47 + 1e-16);
    const double C301 = C64 * (C293 / (1.608 * C294) - C299) / xc_math::pow(C300 * 1.608, 2);
    const double C302 = Pi * 4. * (C55 * C47 + 1e-16) * 2. * 2 * (C55 * C47 + 1e-16);
    const double C303 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C304 = 1.4119203048213739 * xc_math::exp(-0.2195149727645171 * C303 / 0.804);
    const double C305 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C306 =
        xc_math::exp(-0.2195149727645171 * C305 / 0.804) * -0.8780598910580684 * C47 * 4. * sigmaBb;
    const double C307 = (C55 * C47 + 1e-16) * xc_math::pow(2. * (C55 * C47 + 1e-16), 2);
    const double C308 = C304 + C55 * -1.4119203048213739 * C306 / (1.608 * C307);
    const double C309 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C310 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C309 / 0.804);
    const double C311 = Pi * 4. * (C55 * C47 + 1e-16) * 2. * 2 * C47;
    const double C312 = C311 + 4. * Pi * 4. * C47 * (C55 * C47 + 1e-16);
    const double C313 = C310 * 0.804 * C55 * 3. * rhoB * 1.608 * C312;
    const double C314 = C67 * (C302 * 1.608 * 3. * C308 * rhoB - C313);
    const double C315 = Pi * 4. * (C55 * C47 + 1e-16) * 2. * 2 * (C55 * C47 + 1e-16);
    const double C316 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C317 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C316 / 0.804);
    const double C318 = Pi * 4. * (C55 * C47 + 1e-16) * 2. * 2 * (C55 * C47 + 1e-16);
    const double C319 =
        C314 / xc_math::pow(C315 * 1.608, 2) + 3. * C317 * 0.804 * C55 / (C318 * 1.608);
    upper[8] = -(C301 + C319);

    const double C320 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C321 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C320 / 0.804);
    const double C322 = 1.608 * (C54 * C46 + 1e-16) * 2 * 2. * (C54 * C46 + 1e-16);
    const double C323 = C322 * 4. * Pi * (C54 * C46 + 1e-16) * 2. * 2;
    const double C324 =
        C321 * -1.4119203048213739 * C54 * 3. * rhoA / (C323 * (C54 * C46 + 1e-16) * 1.608);
    upper[9] = -C324;

    upper[10] = 0;

    upper[11] = 0;

    upper[12] = 0;

    upper[13] = 0;

    const double C325 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C326 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C325 / 0.804);
    const double C327 = 1.608 * (C55 * C47 + 1e-16) * 2 * 2. * (C55 * C47 + 1e-16);
    const double C328 = C327 * 4. * Pi * (C55 * C47 + 1e-16) * 2. * 2;
    const double C329 =
        C326 * -1.4119203048213739 * C55 * 3. * rhoB / (C328 * (C55 * C47 + 1e-16) * 1.608);
    upper[14] = -C329;
}

EXCGRID_HD void RpbeExchangeThirdDerivatives(double rhoA,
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

    const double C353 = 2. * rhoA;
    const double C355 = 1. / 3.;
    const double C356 = xc_math::pow(Pi, 2);
    const double C357 = C356 * C353;
    const double C359 = 3. * C357;
    const double C361 = xc_math::pow(C359, C355);
    const double C364 = 2.;
    const double C365 = C356 * C364;
    const double C366 = 3. * C365;
    const double C367 = C355 * xc_math::pow(C359, C355 - 1) * C366;
    const double C468 = C355 * (C355 - 1) * xc_math::pow(C359, C355 - 2) * xc_math::pow(C366, 2);
    const double C372 = C355 * (C355 - 1) * xc_math::pow(C359, C355 - 2) * xc_math::pow(C366, 2);
    const double C373 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C374 = 0.804 * (1. - xc_math::exp(-0.2195149727645171 * C373 / 0.804));
    const double C375 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C376 = xc_math::exp(-0.2195149727645171 * C375 / 0.804) * -0.8780598910580684 *
                        C353 * 4. * sigmaAa;
    const double C377 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C378 = rhoA * 3. * C361 * 0.804 * C376 / (1.608 * C377);
    const double C380 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C381 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C382 = xc_math::exp(-0.2195149727645171 * C381 / 0.804) * -0.8780598910580684 *
                        C361 * 4. * sigmaAa;
    const double C383 = rhoA * 3. * C361 * 0.705960152410687 * C361 * 4. * sigmaAa * C382;
    const double C384 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C385 = 1.608 * C380 * 4. * Pi * C364 * C383 / (1.608 * C384);
    const double C386 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C387 = xc_math::exp(-0.2195149727645171 * C386 / 0.804) * -0.8780598910580684 *
                        C361 * 4. * sigmaAa;
    const double C388 = (C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16);
    const double C389 = (C388 + C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) * 4. * Pi;
    const double C390 = C364 * rhoA * 3. * C361 * 0.804 * C387 * 1.608 * C389;
    const double C391 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C393 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C394 = xc_math::exp(-0.2195149727645171 * C393 / 0.804) * -0.8780598910580684 *
                        C361 * 4. * sigmaAa;
    const double C395 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C396 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C397 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C398 =
        xc_math::exp(-0.2195149727645171 * C397 / 0.804) * -3.5122395642322736 * sigmaAa;
    const double C399 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C400 = xc_math::exp(-0.2195149727645171 * C399 / 0.804) * -0.8780598910580684 *
                        C361 * 4. * sigmaAa;
    const double C401 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C402 = -0.8780598910580684 * C353 * 4. * sigmaAa * C400 / (1.608 * C401);
    const double C403 = C396 * rhoA * 3. * C361 * 0.804 * (C398 - C402);
    const double C404 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C405 = xc_math::exp(-0.2195149727645171 * C404 / 0.804) * -0.8780598910580684 *
                        C353 * 4. * sigmaAa;
    const double C406 = (C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16);
    const double C407 = 1.608 * (C406 + C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C408 = 1.608 * C403 - rhoA * 3. * C361 * 0.804 * C405 * C407;
    const double C409 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C410 =
        3. * rhoA * 0.804 * C394 / (1.608 * C395) + C408 / xc_math::pow(1.608 * C409, 2);
    const double C411 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C412 = xc_math::exp(-0.2195149727645171 * C411 / 0.804) * -0.8780598910580684 *
                        C361 * 4. * sigmaAa;
    const double C413 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C415 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C416 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C417 =
        xc_math::exp(-0.2195149727645171 * C416 / 0.804) * -3.5122395642322736 * sigmaAa;
    const double C418 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C419 = xc_math::exp(-0.2195149727645171 * C418 / 0.804) * -0.8780598910580684 *
                        C353 * 4. * sigmaAa;
    const double C420 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C421 = -0.8780598910580684 * C361 * 4. * sigmaAa * C419 / (1.608 * C420);
    const double C422 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C423 = xc_math::exp(-0.2195149727645171 * C422 / 0.804) * -0.8780598910580684 *
                        C361 * 4. * sigmaAa;
    const double C424 = rhoA * 3. * C361 * 0.804 * (C417 - C421) + 3. * rhoA * 0.804 * C423;
    const double C425 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C426 = xc_math::exp(-0.2195149727645171 * C425 / 0.804) * -0.8780598910580684 *
                        C361 * 4. * sigmaAa;
    const double C427 = (C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16);
    const double C428 = (C427 + C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) * 4. * Pi;
    const double C429 = C364 * rhoA * 3. * C361 * 0.804 * C426 * 1.608 * C428;
    const double C430 = 1.608 * C415 * 4. * Pi * C364 * C424 - C429;
    const double C431 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C432 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C433 = xc_math::exp(-0.2195149727645171 * C432 / 0.804) * -0.8780598910580684 *
                        C353 * 4. * sigmaAa;
    const double C434 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C435 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C436 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C437 = xc_math::exp(-0.2195149727645171 * C436 / 0.804) * -0.8780598910580684 *
                        C353 * 4. * sigmaAa;
    const double C438 = rhoA * 3. * C361 * 0.705960152410687 * C353 * 4. * sigmaAa * C437;
    const double C439 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C440 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C441 = xc_math::exp(-0.2195149727645171 * C440 / 0.804) * -0.8780598910580684 *
                        C353 * 4. * sigmaAa;
    const double C442 = C438 / (1.608 * C439) + 3. * rhoA * 0.804 * C441;
    const double C443 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C444 = xc_math::exp(-0.2195149727645171 * C443 / 0.804) * -0.8780598910580684 *
                        C353 * 4. * sigmaAa;
    const double C445 = (C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16);
    const double C446 = 1.608 * (C445 + C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C447 = 1.608 * C435 * C442 - rhoA * 3. * C361 * 0.804 * C444 * C446;
    const double C448 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C449 =
        3. * rhoA * 0.804 * C433 / (1.608 * C434) + C447 / xc_math::pow(1.608 * C448, 2);
    const double C450 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C451 = 0.804 * (1. - xc_math::exp(-0.2195149727645171 * C450 / 0.804));
    const double C452 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C453 = xc_math::exp(-0.2195149727645171 * C452 / 0.804) * -0.8780598910580684 *
                        C353 * 4. * sigmaAa;
    const double C454 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C455 = 3. * (C451 + 1.) + 3. * C361 * 0.804 * C453 / (1.608 * C454);
    const double C456 =
        C430 / xc_math::pow(1.608 * C431 * 4. * Pi, 2) + (C367 * C449 + C455) / (4. * Pi);
    const double C457 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C458 = xc_math::exp(-0.2195149727645171 * C457 / 0.804) * -0.8780598910580684 *
                        C361 * 4. * sigmaAa;
    const double C459 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C461 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C462 = 0.804 * (1. - xc_math::exp(-0.2195149727645171 * C461 / 0.804));
    const double C463 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C464 = xc_math::exp(-0.2195149727645171 * C463 / 0.804) * -0.8780598910580684 *
                        C353 * 4. * sigmaAa;
    const double C465 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C466 = 3. * (C462 + 1.) + 3. * C361 * 0.804 * C464 / (1.608 * C465);
    const double C470 = C355 * (C355 - 1) * (C355 - 2) * xc_math::pow(C359, C355 - 3) *
                        xc_math::pow(C366, 2) * C366;
    const double C471 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C472 =
        C471 * 0.1764900381026717 * xc_math::exp(-0.2195149727645171 * C373 / 0.804) / 0.804;
    const double C473 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C474 =
        C473 * -0.8780598910580684 * C353 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C375 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C375 / 0.804) * -3.5122395642322736 * sigmaAa * C364;
    const double C475 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C476 =
        ((3. * C361 * 0.804 * C376 + C367 * 3. * rhoA * 0.804 * C376) +
         C474 * 0.804 * rhoA * 3. * C361) /
            (1.608 * C377) -
        C475 * 1.608 * rhoA * 3. * C361 * 0.804 * C376 / xc_math::pow(1.608 * C377, 2);
    const double C477 = (((C372 * 3. * (C374 + 1.) + C470 * ((C374 + 1.) * 3. * rhoA + C378)) +
                          C472 * C372 * 3. * rhoA) +
                         C476 * C372) /
                        (4. * Pi);
    const double C478 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C479 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C480 =
        C479 * -0.8780598910580684 * C361 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C381 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C381 / 0.804) * -3.5122395642322736 * sigmaAa * C367;
    const double C481 = (3. * C361 * 0.705960152410687 * C361 * 4. * sigmaAa * C382 +
                         (rhoA * 3. * C361 * 2.8238406096427479 * sigmaAa * C382 +
                          3. * rhoA * 0.705960152410687 * C361 * 4. * sigmaAa * C382) *
                             C367) +
                        rhoA * 3. * C361 * 0.705960152410687 * C361 * 4. * sigmaAa * C480;
    const double C482 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C483 =
        (C478 * 6.432 * Pi * C364 * C383 + C481 * 1.608 * C380 * 4. * Pi * C364) / (1.608 * C384) -
        C482 * 2.585664 * C380 * 4. * Pi * C364 * C383 / xc_math::pow(1.608 * C384, 2);
    const double C484 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C485 =
        C484 * -0.8780598910580684 * C361 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C386 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C386 / 0.804) * -3.5122395642322736 * sigmaAa * C367;
    const double C486 =
        ((C361 * C353 + 1e-16) * 4. * (C361 * 2. * C353 + 2. * (C361 * C353 + 1e-16)) +
         C353 * 4. * C361 * 2. * (C361 * C353 + 1e-16)) *
            C367 +
        ((C361 * C353 + 1e-16) * 8. * xc_math::pow(C361, 2) +
         C361 * 4. * C361 * 2. * (C361 * C353 + 1e-16)) *
            C364;
    const double C487 = (4. * Pi * C486 + (C361 * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                                           xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                                              4. * Pi * C367) +
                        C361 * 4. * C361 * 2. * (C361 * C353 + 1e-16) * 4. * Pi * C364;
    const double C488 = ((C364 * 3. * C361 * 0.804 * C387 * 1.608 * C389 +
                          C364 * 3. * rhoA * 0.804 * C387 * 1.608 * C389 * C367) +
                         C364 * 0.804 * rhoA * 3. * C361 * 1.608 * C389 * C485) +
                        1.608 * C364 * rhoA * 3. * C361 * 0.804 * C387 * C487;
    const double C489 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C490 = (C483 / xc_math::pow(1.608 * C391 * 4. * Pi, 2) -
                         C488 / xc_math::pow(1.608 * C391 * 4. * Pi, 2)) -
                        C489 * (C385 - C390) * 0.12864e2 * Pi * 1.608 * C391 * 4. * Pi /
                            xc_math::pow(1.608 * C391 * 4. * Pi, 4);
    const double C491 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C492 =
        C491 * -0.8780598910580684 * C361 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C393 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C393 / 0.804) * -3.5122395642322736 * sigmaAa * C367;
    const double C493 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C494 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C495 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C496 = C495 * -3.5122395642322736 * sigmaAa * -0.2195149727645171 *
                        xc_math::exp(-0.2195149727645171 * C397 / 0.804) / 0.804;
    const double C497 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C498 =
        C497 * -0.8780598910580684 * C361 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C399 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C399 / 0.804) * -3.5122395642322736 * sigmaAa * C367;
    const double C499 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C500 =
        (C364 * -3.5122395642322736 * sigmaAa * C400 +
         C498 * -0.8780598910580684 * C353 * 4. * sigmaAa) /
            (1.608 * C401) -
        C499 * -1.4119203048213739 * C353 * 4. * sigmaAa * C400 / xc_math::pow(1.608 * C401, 2);
    const double C501 = (((C396 * 3. * C361 * 0.804 * (C398 - C402) +
                           rhoA * 3. * C361 * 0.804 * (C398 - C402) * C494) +
                          C396 * 3. * rhoA * 0.804 * (C398 - C402) * C367) +
                         C396 * 0.804 * rhoA * 3. * C361 * C496) +
                        C396 * -0.804 * rhoA * 3. * C361 * C500;
    const double C502 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C503 =
        C502 * -0.8780598910580684 * C353 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C404 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C404 / 0.804) * -3.5122395642322736 * sigmaAa * C364;
    const double C504 =
        ((C361 * C353 + 1e-16) * 4. * (C361 * 2. * C353 + 2. * (C361 * C353 + 1e-16)) +
         C353 * 4. * C361 * 2. * (C361 * C353 + 1e-16)) *
            C367 +
        ((C361 * C353 + 1e-16) * 8. * xc_math::pow(C361, 2) +
         C361 * 4. * C361 * 2. * (C361 * C353 + 1e-16)) *
            C364;
    const double C505 = (1.608 * C504 + 1.608 *
                                            (C361 * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                                             xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                                            C367) +
                        1.608 * C361 * 4. * C361 * 2. * (C361 * C353 + 1e-16) * C364;
    const double C506 = (((1.608 * C501 - 3. * C361 * 0.804 * C405 * C407) -
                          3. * rhoA * 0.804 * C405 * C407 * C367) -
                         0.804 * rhoA * 3. * C361 * C407 * C503) -
                        rhoA * 3. * C361 * 0.804 * C405 * C505;
    const double C507 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C508 = (((2.412 * C394 + C492 * 2.412 * rhoA) / (1.608 * C395) -
                          C493 * 4.824 * rhoA * 0.804 * C394 / xc_math::pow(1.608 * C395, 2)) +
                         C506 / xc_math::pow(1.608 * C409, 2)) -
                        C507 * C408 * 5.171328 * C409 / xc_math::pow(1.608 * C409, 4);
    const double C509 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C510 =
        C509 * -0.8780598910580684 * C361 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C411 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C411 / 0.804) * -3.5122395642322736 * sigmaAa * C367;
    const double C511 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C512 = (((C410 * C468 + C367 * C508) + C367 * 2.412 * C412 / (1.608 * C413)) +
                         C510 * 2.412 * C361 / (1.608 * C413)) -
                        C511 * 4.824 * C361 * 0.804 * C412 / xc_math::pow(1.608 * C413, 2);
    const double C513 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C514 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C515 = C514 * -3.5122395642322736 * sigmaAa * -0.2195149727645171 *
                        xc_math::exp(-0.2195149727645171 * C416 / 0.804) / 0.804;
    const double C516 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C517 =
        C516 * -0.8780598910580684 * C353 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C418 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C418 / 0.804) * -3.5122395642322736 * sigmaAa * C364;
    const double C518 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C519 =
        (C367 * -3.5122395642322736 * sigmaAa * C419 +
         C517 * -0.8780598910580684 * C361 * 4. * sigmaAa) /
            (1.608 * C420) -
        C518 * -1.4119203048213739 * C361 * 4. * sigmaAa * C419 / xc_math::pow(1.608 * C420, 2);
    const double C520 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C521 =
        C520 * -0.8780598910580684 * C361 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C422 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C422 / 0.804) * -3.5122395642322736 * sigmaAa * C367;
    const double C522 = ((((3. * C361 * 0.804 * (C417 - C421) + 2.412 * C423) +
                           3. * rhoA * 0.804 * (C417 - C421) * C367) +
                          0.804 * rhoA * 3. * C361 * C515) -
                         0.804 * rhoA * 3. * C361 * C519) +
                        2.412 * rhoA * C521;
    const double C523 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C524 =
        C523 * -0.8780598910580684 * C361 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C425 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C425 / 0.804) * -3.5122395642322736 * sigmaAa * C367;
    const double C525 =
        ((C361 * C353 + 1e-16) * 8. * xc_math::pow(C353, 2) +
         C353 * 4. * C353 * 2. * (C361 * C353 + 1e-16)) *
            C367 +
        ((C361 * C353 + 1e-16) * 4. * (C353 * 2. * C361 + 2. * (C361 * C353 + 1e-16)) +
         C361 * 4. * C353 * 2. * (C361 * C353 + 1e-16)) *
            C364;
    const double C526 = (4. * Pi * C525 + (C353 * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                                           xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                                              4. * Pi * C364) +
                        C353 * 4. * C353 * 2. * (C361 * C353 + 1e-16) * 4. * Pi * C367;
    const double C527 = ((C364 * 3. * C361 * 0.804 * C426 * 1.608 * C428 +
                          C364 * 3. * rhoA * 0.804 * C426 * 1.608 * C428 * C367) +
                         C364 * 0.804 * rhoA * 3. * C361 * 1.608 * C428 * C524) +
                        1.608 * C364 * rhoA * 3. * C361 * 0.804 * C426 * C526;
    const double C528 =
        (6.432 * Pi * C364 * C424 * C513 + 1.608 * C415 * 4. * Pi * C364 * C522) - C527;
    const double C529 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C530 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C531 =
        C530 * -0.8780598910580684 * C353 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C432 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C432 / 0.804) * -3.5122395642322736 * sigmaAa * C364;
    const double C532 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C533 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C534 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C535 =
        C534 * -0.8780598910580684 * C353 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C436 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C436 / 0.804) * -3.5122395642322736 * sigmaAa * C364;
    const double C536 = ((3. * C361 * 0.705960152410687 * C353 * 4. * sigmaAa * C437 +
                          3. * rhoA * 0.705960152410687 * C353 * 4. * sigmaAa * C437 * C367) +
                         rhoA * 3. * C361 * 2.8238406096427479 * sigmaAa * C437 * C364) +
                        rhoA * 3. * C361 * 0.705960152410687 * C353 * 4. * sigmaAa * C535;
    const double C537 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C538 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C539 =
        C538 * -0.8780598910580684 * C353 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C440 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C440 / 0.804) * -3.5122395642322736 * sigmaAa * C364;
    const double C540 = ((2.412 * C441 + C536 / (1.608 * C439)) -
                         C537 * 1.608 * C438 / xc_math::pow(1.608 * C439, 2)) +
                        2.412 * rhoA * C539;
    const double C541 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C542 =
        C541 * -0.8780598910580684 * C353 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C443 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C443 / 0.804) * -3.5122395642322736 * sigmaAa * C364;
    const double C543 =
        ((C361 * C353 + 1e-16) * 8. * xc_math::pow(C353, 2) +
         C353 * 4. * C353 * 2. * (C361 * C353 + 1e-16)) *
            C367 +
        ((C361 * C353 + 1e-16) * 4. * (C353 * 2. * C361 + 2. * (C361 * C353 + 1e-16)) +
         C361 * 4. * C353 * 2. * (C361 * C353 + 1e-16)) *
            C364;
    const double C544 = (1.608 * C543 + 1.608 *
                                            (C353 * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                                             xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                                            C364) +
                        1.608 * C353 * 4. * C353 * 2. * (C361 * C353 + 1e-16) * C367;
    const double C545 =
        ((((1.608 * C442 * C533 - 3. * C361 * 0.804 * C444 * C446) + 1.608 * C435 * C540) -
          3. * rhoA * 0.804 * C444 * C446 * C367) -
         0.804 * rhoA * 3. * C361 * C446 * C542) -
        rhoA * 3. * C361 * 0.804 * C444 * C544;
    const double C546 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C547 = (((2.412 * C433 + C531 * 2.412 * rhoA) / (1.608 * C434) -
                          C532 * 4.824 * rhoA * 0.804 * C433 / xc_math::pow(1.608 * C434, 2)) +
                         C545 / xc_math::pow(1.608 * C448, 2)) -
                        C546 * C447 * 5.171328 * C448 / xc_math::pow(1.608 * C448, 4);
    const double C548 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C549 =
        C548 * 0.1764900381026717 * xc_math::exp(-0.2195149727645171 * C450 / 0.804) / 0.804;
    const double C550 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C551 =
        C550 * -0.8780598910580684 * C353 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C452 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C452 / 0.804) * -3.5122395642322736 * sigmaAa * C364;
    const double C552 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C553 = ((3. * C549 + C367 * 2.412 * C453 / (1.608 * C454)) +
                         C551 * 2.412 * C361 / (1.608 * C454)) -
                        C552 * 4.824 * C361 * 0.804 * C453 / xc_math::pow(1.608 * C454, 2);
    const double C554 = (((C528 / xc_math::pow(1.608 * C431 * 4. * Pi, 2) -
                           C529 * C430 * 0.12864e2 * Pi * 1.608 * C431 * 4. * Pi /
                               xc_math::pow(1.608 * C431 * 4. * Pi, 4)) +
                          C468 * C449 / (4. * Pi)) +
                         C547 * C367 / (4. * Pi)) +
                        C553 / (4. * Pi);
    const double C555 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C556 =
        C555 * -0.8780598910580684 * C361 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C457 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C457 / 0.804) * -3.5122395642322736 * sigmaAa * C367;
    const double C557 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C558 =
        (C367 * C364 * 2.412 * C458 + C556 * C364 * 2.412 * C361) / (1.608 * C459 * 4. * Pi) -
        C557 * C364 * 3. * C361 * 0.804 * C458 * 6.432 * Pi /
            xc_math::pow(1.608 * C459 * 4. * Pi, 2);
    const double C559 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C560 =
        C559 * 0.1764900381026717 * xc_math::exp(-0.2195149727645171 * C461 / 0.804) / 0.804;
    const double C561 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C562 =
        C561 * -0.8780598910580684 * C353 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C463 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C463 / 0.804) * -3.5122395642322736 * sigmaAa * C364;
    const double C563 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C564 = ((3. * C560 + C367 * 2.412 * C464 / (1.608 * C465)) +
                         C562 * 2.412 * C361 / (1.608 * C465)) -
                        C563 * 4.824 * C361 * 0.804 * C464 / xc_math::pow(1.608 * C465, 2);
    const double C565 = ((((C364 * C490 + C512 * C364 / (4. * Pi)) + C367 * C554) +
                          (C456 + C466 / (4. * Pi)) * C468) +
                         C558) +
                        C564 * C367 / (4. * Pi);
    tensor.upper[0] = -(C565 + C477);

    tensor.upper[1] = 0;

    const double C596 = C355 * (C355 - 1) * xc_math::pow(C359, C355 - 2) * xc_math::pow(C366, 2);
    const double C566 = Pi * 4. * (C361 * C353 + 1e-16) * 2. * 2 * (C361 * C353 + 1e-16);
    const double C567 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C568 = xc_math::exp(-0.2195149727645171 * C567 / 0.804) * -0.8780598910580684 *
                        C361 * 4. * sigmaAa;
    const double C569 = C566 * 1.608 * rhoA * 3. * C361 * -1.4119203048213739 * C568;
    const double C570 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C571 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C572 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C571 / 0.804);
    const double C573 = Pi * 4. * (C361 * C353 + 1e-16) * 2. * 2 * C361;
    const double C574 = C573 + 4. * Pi * 4. * C361 * (C361 * C353 + 1e-16);
    const double C575 = C572 * 0.804 * C361 * 3. * rhoA * 1.608 * C574;
    const double C576 = Pi * 4. * (C361 * C353 + 1e-16) * 2. * 2 * (C361 * C353 + 1e-16);
    const double C578 = Pi * 4. * (C361 * C353 + 1e-16) * 2. * 2 * (C361 * C353 + 1e-16);
    const double C579 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C580 = 1.4119203048213739 * xc_math::exp(-0.2195149727645171 * C579 / 0.804);
    const double C581 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C582 = xc_math::exp(-0.2195149727645171 * C581 / 0.804) * -0.8780598910580684 *
                        C353 * 4. * sigmaAa;
    const double C583 = (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2);
    const double C584 = C580 + C361 * -1.4119203048213739 * C582 / (1.608 * C583);
    const double C585 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C586 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C585 / 0.804);
    const double C587 = Pi * 4. * (C361 * C353 + 1e-16) * 2. * 2 * C353;
    const double C588 = C587 + 4. * Pi * 4. * C353 * (C361 * C353 + 1e-16);
    const double C589 = C586 * 0.804 * C361 * 3. * rhoA * 1.608 * C588;
    const double C590 = C367 * (C578 * 1.608 * 3. * C584 * rhoA - C589);
    const double C591 = Pi * 4. * (C361 * C353 + 1e-16) * 2. * 2 * (C361 * C353 + 1e-16);
    const double C592 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C593 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C592 / 0.804);
    const double C594 = Pi * 4. * (C361 * C353 + 1e-16) * 2. * 2 * (C361 * C353 + 1e-16);
    const double C597 = (Pi * 4. * (C361 * C353 + 1e-16) * 2. * 2 * C353 +
                         4. * Pi * 4. * C353 * (C361 * C353 + 1e-16)) *
                            C367 +
                        (Pi * 4. * (C361 * C353 + 1e-16) * 2. * 2 * C361 +
                         4. * Pi * 4. * C361 * (C361 * C353 + 1e-16)) *
                            C364;
    const double C598 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C599 =
        C598 * -0.8780598910580684 * C361 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C567 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C567 / 0.804) * -3.5122395642322736 * sigmaAa * C367;
    const double C600 = ((C566 * 1.608 * 3. * C361 * -1.4119203048213739 * C568 +
                          1.608 * rhoA * 3. * C361 * -1.4119203048213739 * C568 * C597) +
                         C566 * 1.608 * rhoA * -4.2357609144641219 * C568 * C367) +
                        C566 * 1.608 * rhoA * -4.2357609144641219 * C361 * C599;
    const double C601 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C602 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C603 =
        C602 * -0.3854945861424534 * xc_math::exp(-0.2195149727645171 * C571 / 0.804) / 0.804;
    const double C604 = (4 * Pi * 4. * (C361 * C353 + 1e-16) + 4. * Pi * 4. * C353 * C361) * C367 +
                        4. * Pi * 4. * xc_math::pow(C361, 2) * C364;
    const double C605 =
        (C604 + 4. * (Pi * 4. * C361 * C353 + 4. * Pi * (C361 * C353 + 1e-16)) * C367) +
        4. * Pi * 4. * xc_math::pow(C361, 2) * C364;
    const double C606 =
        ((3. * C572 * 0.804 * C361 * 1.608 * C574 + 2.412 * C361 * rhoA * 1.608 * C574 * C603) +
         2.412 * C572 * rhoA * 1.608 * C574 * C367) +
        1.608 * C572 * 0.804 * C361 * 3. * rhoA * C605;
    const double C607 = (Pi * 4. * (C361 * C353 + 1e-16) * 2. * 2 * C353 +
                         4. * Pi * 4. * C353 * (C361 * C353 + 1e-16)) *
                            C367 +
                        (Pi * 4. * (C361 * C353 + 1e-16) * 2. * 2 * C361 +
                         4. * Pi * 4. * C361 * (C361 * C353 + 1e-16)) *
                            C364;
    const double C608 = ((C600 * C364 / (1.608 * C570 * xc_math::pow(C576 * 1.608, 2)) -
                          C601 * C364 * 1.608 * C569 /
                              (xc_math::pow(1.608 * C570, 2) * xc_math::pow(C576 * 1.608, 2))) -
                         C606 * C364 / xc_math::pow(C576 * 1.608, 2)) -
                        C607 * C364 * (C569 / (1.608 * C570) - C575) * 5.171328 * C576 /
                            xc_math::pow(C576 * 1.608, 4);
    const double C609 = (Pi * 4. * (C361 * C353 + 1e-16) * 2. * 2 * C353 +
                         4. * Pi * 4. * C353 * (C361 * C353 + 1e-16)) *
                            C367 +
                        (Pi * 4. * (C361 * C353 + 1e-16) * 2. * 2 * C361 +
                         4. * Pi * 4. * C361 * (C361 * C353 + 1e-16)) *
                            C364;
    const double C610 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C611 =
        C610 * -0.3099376472585326 * xc_math::exp(-0.2195149727645171 * C579 / 0.804) / 0.804;
    const double C612 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C613 =
        C612 * -0.8780598910580684 * C353 * 4. * sigmaAa * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C581 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C581 / 0.804) * -3.5122395642322736 * sigmaAa * C364;
    const double C614 = ((C361 * C353 + 1e-16) * 4. * C353 * 2. * (C361 * C353 + 1e-16) +
                         C353 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C367 +
                        ((C361 * C353 + 1e-16) * 4. * C361 * 2. * (C361 * C353 + 1e-16) +
                         C361 * xc_math::pow(2. * (C361 * C353 + 1e-16), 2)) *
                            C364;
    const double C615 =
        ((C611 + C367 * -1.4119203048213739 * C582 / (1.608 * C583)) +
         C613 * -1.4119203048213739 * C361 / (1.608 * C583)) -
        C614 * 1.608 * C361 * -1.4119203048213739 * C582 / xc_math::pow(1.608 * C583, 2);
    const double C616 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C617 =
        C616 * -0.3854945861424534 * xc_math::exp(-0.2195149727645171 * C585 / 0.804) / 0.804;
    const double C618 = 4. * Pi * 4. * xc_math::pow(C353, 2) * C367 +
                        (4 * Pi * 4. * (C361 * C353 + 1e-16) + 4. * Pi * 4. * C361 * C353) * C364;
    const double C619 =
        (C618 + 4. * (Pi * 4. * C353 * C361 + 4. * Pi * (C361 * C353 + 1e-16)) * C364) +
        4. * Pi * 4. * xc_math::pow(C353, 2) * C367;
    const double C620 =
        ((3. * C586 * 0.804 * C361 * 1.608 * C588 + 2.412 * C361 * rhoA * 1.608 * C588 * C617) +
         2.412 * C586 * rhoA * 1.608 * C588 * C367) +
        1.608 * C586 * 0.804 * C361 * 3. * rhoA * C619;
    const double C621 =
        (((C367 * C578 * 1.608 * 3. * C584 + (C578 * 1.608 * 3. * C584 * rhoA - C589) * C596) +
          C367 * 4.824 * C584 * rhoA * C609) +
         C367 * C578 * 1.608 * 3. * rhoA * C615) -
        C367 * C620;
    const double C622 = (Pi * 4. * (C361 * C353 + 1e-16) * 2. * 2 * C353 +
                         4. * Pi * 4. * C353 * (C361 * C353 + 1e-16)) *
                            C367 +
                        (Pi * 4. * (C361 * C353 + 1e-16) * 2. * 2 * C361 +
                         4. * Pi * 4. * C361 * (C361 * C353 + 1e-16)) *
                            C364;
    const double C623 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C624 =
        C623 * -0.3854945861424534 * xc_math::exp(-0.2195149727645171 * C592 / 0.804) / 0.804;
    const double C625 = (Pi * 4. * (C361 * C353 + 1e-16) * 2. * 2 * C353 +
                         4. * Pi * 4. * C353 * (C361 * C353 + 1e-16)) *
                            C367 +
                        (Pi * 4. * (C361 * C353 + 1e-16) * 2. * 2 * C361 +
                         4. * Pi * 4. * C361 * (C361 * C353 + 1e-16)) *
                            C364;
    const double C626 = (((C621 / xc_math::pow(C591 * 1.608, 2) -
                           C622 * C590 * 5.171328 * C591 / xc_math::pow(C591 * 1.608, 4)) +
                          C624 * 2.412 * C361 / (C594 * 1.608)) +
                         C367 * 2.412 * C593 / (C594 * 1.608)) -
                        C625 * 4.824 * C593 * 0.804 * C361 / xc_math::pow(C594 * 1.608, 2);
    tensor.upper[4] = -(C626 + C608);

    tensor.upper[10] = 0;

    tensor.upper[20] = 0;

    tensor.upper[2] = 0;

    tensor.upper[5] = 0;

    tensor.upper[11] = 0;

    tensor.upper[21] = 0;

    const double C630 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C361 * C353 + 1e-16)), 2);
    const double C631 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C630 / 0.804);
    const double C632 = 1.608 * (C361 * C353 + 1e-16) * 2 * 2. * (C361 * C353 + 1e-16);
    const double C633 = C632 * 4. * Pi * (C361 * C353 + 1e-16) * 2. * 2;
    const double C635 = (C367 * -4. * C353 * 4. * sigmaAa + C364 * -4. * C361 * 4. * sigmaAa) /
                        (2. * (C361 * C353 + 1e-16) * xc_math::pow(2. * (C361 * C353 + 1e-16), 2));
    const double C636 =
        C635 * -0.3854945861424534 * xc_math::exp(-0.2195149727645171 * C630 / 0.804) / 0.804;
    const double C637 =
        (1.608 * (C361 * C353 + 1e-16) * 2 * 2. * C353 + 6.432 * C353 * (C361 * C353 + 1e-16)) *
            C367 +
        (1.608 * (C361 * C353 + 1e-16) * 2 * 2. * C361 + 6.432 * C361 * (C361 * C353 + 1e-16)) *
            C364;
    const double C638 =
        (16. * Pi * (C361 * C353 + 1e-16) * C637 + 4. * C632 * 4. * Pi * C353 * C367) +
        4. * C632 * 4. * Pi * C361 * C364;
    const double C639 =
        (((3. * C631 * -1.4119203048213739 * C361 + C636 * -4.2357609144641219 * C361 * rhoA) /
              (C633 * (C361 * C353 + 1e-16) * 1.608) +
          C367 *
              (C633 * (C361 * C353 + 1e-16) * 1.608 * -4.2357609144641219 * C631 * rhoA -
               C631 * -1.4119203048213739 * C361 * 3. * rhoA * 1.608 * C633 * C353) /
              xc_math::pow(C633 * (C361 * C353 + 1e-16) * 1.608, 2)) -
         C638 * C631 * -1.4119203048213739 * C361 * 3. * rhoA * 1.608 * (C361 * C353 + 1e-16) /
             xc_math::pow(C633 * (C361 * C353 + 1e-16) * 1.608, 2)) -
        C364 * C631 * -1.4119203048213739 * C361 * 3. * rhoA * 1.608 * C633 * C361 /
            xc_math::pow(C633 * (C361 * C353 + 1e-16) * 1.608, 2);
    tensor.upper[7] = -C639;

    tensor.upper[13] = 0;

    tensor.upper[23] = 0;

    tensor.upper[16] = 0;

    tensor.upper[26] = 0;

    tensor.upper[30] = 0;

    const double C354 = 2. * rhoB;
    const double C358 = C356 * C354;
    const double C360 = 3. * C358;
    const double C362 = xc_math::pow(C360, C355);
    const double C368 = 2.;
    const double C369 = C356 * C368;
    const double C370 = 3. * C369;
    const double C371 = C355 * xc_math::pow(C360, C355 - 1) * C370;
    const double C741 = C355 * (C355 - 1) * xc_math::pow(C360, C355 - 2) * xc_math::pow(C370, 2);
    const double C645 = C355 * (C355 - 1) * xc_math::pow(C360, C355 - 2) * xc_math::pow(C370, 2);
    const double C646 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C647 = 0.804 * (1. - xc_math::exp(-0.2195149727645171 * C646 / 0.804));
    const double C648 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C649 = xc_math::exp(-0.2195149727645171 * C648 / 0.804) * -0.8780598910580684 *
                        C354 * 4. * sigmaBb;
    const double C650 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C651 = rhoB * 3. * C362 * 0.804 * C649 / (1.608 * C650);
    const double C653 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C654 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C655 = xc_math::exp(-0.2195149727645171 * C654 / 0.804) * -0.8780598910580684 *
                        C362 * 4. * sigmaBb;
    const double C656 = rhoB * 3. * C362 * 0.705960152410687 * C362 * 4. * sigmaBb * C655;
    const double C657 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C658 = 1.608 * C653 * 4. * Pi * C368 * C656 / (1.608 * C657);
    const double C659 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C660 = xc_math::exp(-0.2195149727645171 * C659 / 0.804) * -0.8780598910580684 *
                        C362 * 4. * sigmaBb;
    const double C661 = (C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16);
    const double C662 = (C661 + C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) * 4. * Pi;
    const double C663 = C368 * rhoB * 3. * C362 * 0.804 * C660 * 1.608 * C662;
    const double C664 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C666 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C667 = xc_math::exp(-0.2195149727645171 * C666 / 0.804) * -0.8780598910580684 *
                        C362 * 4. * sigmaBb;
    const double C668 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C669 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C670 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C671 =
        xc_math::exp(-0.2195149727645171 * C670 / 0.804) * -3.5122395642322736 * sigmaBb;
    const double C672 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C673 = xc_math::exp(-0.2195149727645171 * C672 / 0.804) * -0.8780598910580684 *
                        C362 * 4. * sigmaBb;
    const double C674 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C675 = -0.8780598910580684 * C354 * 4. * sigmaBb * C673 / (1.608 * C674);
    const double C676 = C669 * rhoB * 3. * C362 * 0.804 * (C671 - C675);
    const double C677 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C678 = xc_math::exp(-0.2195149727645171 * C677 / 0.804) * -0.8780598910580684 *
                        C354 * 4. * sigmaBb;
    const double C679 = (C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16);
    const double C680 = 1.608 * (C679 + C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C681 = 1.608 * C676 - rhoB * 3. * C362 * 0.804 * C678 * C680;
    const double C682 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C683 =
        3. * rhoB * 0.804 * C667 / (1.608 * C668) + C681 / xc_math::pow(1.608 * C682, 2);
    const double C684 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C685 = xc_math::exp(-0.2195149727645171 * C684 / 0.804) * -0.8780598910580684 *
                        C362 * 4. * sigmaBb;
    const double C686 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C688 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C689 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C690 =
        xc_math::exp(-0.2195149727645171 * C689 / 0.804) * -3.5122395642322736 * sigmaBb;
    const double C691 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C692 = xc_math::exp(-0.2195149727645171 * C691 / 0.804) * -0.8780598910580684 *
                        C354 * 4. * sigmaBb;
    const double C693 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C694 = -0.8780598910580684 * C362 * 4. * sigmaBb * C692 / (1.608 * C693);
    const double C695 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C696 = xc_math::exp(-0.2195149727645171 * C695 / 0.804) * -0.8780598910580684 *
                        C362 * 4. * sigmaBb;
    const double C697 = rhoB * 3. * C362 * 0.804 * (C690 - C694) + 3. * rhoB * 0.804 * C696;
    const double C698 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C699 = xc_math::exp(-0.2195149727645171 * C698 / 0.804) * -0.8780598910580684 *
                        C362 * 4. * sigmaBb;
    const double C700 = (C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16);
    const double C701 = (C700 + C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) * 4. * Pi;
    const double C702 = C368 * rhoB * 3. * C362 * 0.804 * C699 * 1.608 * C701;
    const double C703 = 1.608 * C688 * 4. * Pi * C368 * C697 - C702;
    const double C704 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C705 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C706 = xc_math::exp(-0.2195149727645171 * C705 / 0.804) * -0.8780598910580684 *
                        C354 * 4. * sigmaBb;
    const double C707 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C708 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C709 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C710 = xc_math::exp(-0.2195149727645171 * C709 / 0.804) * -0.8780598910580684 *
                        C354 * 4. * sigmaBb;
    const double C711 = rhoB * 3. * C362 * 0.705960152410687 * C354 * 4. * sigmaBb * C710;
    const double C712 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C713 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C714 = xc_math::exp(-0.2195149727645171 * C713 / 0.804) * -0.8780598910580684 *
                        C354 * 4. * sigmaBb;
    const double C715 = C711 / (1.608 * C712) + 3. * rhoB * 0.804 * C714;
    const double C716 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C717 = xc_math::exp(-0.2195149727645171 * C716 / 0.804) * -0.8780598910580684 *
                        C354 * 4. * sigmaBb;
    const double C718 = (C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16);
    const double C719 = 1.608 * (C718 + C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C720 = 1.608 * C708 * C715 - rhoB * 3. * C362 * 0.804 * C717 * C719;
    const double C721 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C722 =
        3. * rhoB * 0.804 * C706 / (1.608 * C707) + C720 / xc_math::pow(1.608 * C721, 2);
    const double C723 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C724 = 0.804 * (1. - xc_math::exp(-0.2195149727645171 * C723 / 0.804));
    const double C725 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C726 = xc_math::exp(-0.2195149727645171 * C725 / 0.804) * -0.8780598910580684 *
                        C354 * 4. * sigmaBb;
    const double C727 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C728 = 3. * (C724 + 1.) + 3. * C362 * 0.804 * C726 / (1.608 * C727);
    const double C729 =
        C703 / xc_math::pow(1.608 * C704 * 4. * Pi, 2) + (C371 * C722 + C728) / (4. * Pi);
    const double C730 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C731 = xc_math::exp(-0.2195149727645171 * C730 / 0.804) * -0.8780598910580684 *
                        C362 * 4. * sigmaBb;
    const double C732 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C734 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C735 = 0.804 * (1. - xc_math::exp(-0.2195149727645171 * C734 / 0.804));
    const double C736 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C737 = xc_math::exp(-0.2195149727645171 * C736 / 0.804) * -0.8780598910580684 *
                        C354 * 4. * sigmaBb;
    const double C738 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C739 = 3. * (C735 + 1.) + 3. * C362 * 0.804 * C737 / (1.608 * C738);
    const double C743 = C355 * (C355 - 1) * (C355 - 2) * xc_math::pow(C360, C355 - 3) *
                        xc_math::pow(C370, 2) * C370;
    const double C744 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C745 =
        C744 * 0.1764900381026717 * xc_math::exp(-0.2195149727645171 * C646 / 0.804) / 0.804;
    const double C746 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C747 =
        C746 * -0.8780598910580684 * C354 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C648 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C648 / 0.804) * -3.5122395642322736 * sigmaBb * C368;
    const double C748 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C749 =
        ((3. * C362 * 0.804 * C649 + C371 * 3. * rhoB * 0.804 * C649) +
         C747 * 0.804 * rhoB * 3. * C362) /
            (1.608 * C650) -
        C748 * 1.608 * rhoB * 3. * C362 * 0.804 * C649 / xc_math::pow(1.608 * C650, 2);
    const double C750 = (((C645 * 3. * (C647 + 1.) + C743 * ((C647 + 1.) * 3. * rhoB + C651)) +
                          C745 * C645 * 3. * rhoB) +
                         C749 * C645) /
                        (4. * Pi);
    const double C751 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C752 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C753 =
        C752 * -0.8780598910580684 * C362 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C654 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C654 / 0.804) * -3.5122395642322736 * sigmaBb * C371;
    const double C754 = (3. * C362 * 0.705960152410687 * C362 * 4. * sigmaBb * C655 +
                         (rhoB * 3. * C362 * 2.8238406096427479 * sigmaBb * C655 +
                          3. * rhoB * 0.705960152410687 * C362 * 4. * sigmaBb * C655) *
                             C371) +
                        rhoB * 3. * C362 * 0.705960152410687 * C362 * 4. * sigmaBb * C753;
    const double C755 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C756 =
        (C751 * 6.432 * Pi * C368 * C656 + C754 * 1.608 * C653 * 4. * Pi * C368) / (1.608 * C657) -
        C755 * 2.585664 * C653 * 4. * Pi * C368 * C656 / xc_math::pow(1.608 * C657, 2);
    const double C757 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C758 =
        C757 * -0.8780598910580684 * C362 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C659 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C659 / 0.804) * -3.5122395642322736 * sigmaBb * C371;
    const double C759 =
        ((C362 * C354 + 1e-16) * 4. * (C362 * 2. * C354 + 2. * (C362 * C354 + 1e-16)) +
         C354 * 4. * C362 * 2. * (C362 * C354 + 1e-16)) *
            C371 +
        ((C362 * C354 + 1e-16) * 8. * xc_math::pow(C362, 2) +
         C362 * 4. * C362 * 2. * (C362 * C354 + 1e-16)) *
            C368;
    const double C760 = (4. * Pi * C759 + (C362 * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                                           xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                                              4. * Pi * C371) +
                        C362 * 4. * C362 * 2. * (C362 * C354 + 1e-16) * 4. * Pi * C368;
    const double C761 = ((C368 * 3. * C362 * 0.804 * C660 * 1.608 * C662 +
                          C368 * 3. * rhoB * 0.804 * C660 * 1.608 * C662 * C371) +
                         C368 * 0.804 * rhoB * 3. * C362 * 1.608 * C662 * C758) +
                        1.608 * C368 * rhoB * 3. * C362 * 0.804 * C660 * C760;
    const double C762 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C763 = (C756 / xc_math::pow(1.608 * C664 * 4. * Pi, 2) -
                         C761 / xc_math::pow(1.608 * C664 * 4. * Pi, 2)) -
                        C762 * (C658 - C663) * 0.12864e2 * Pi * 1.608 * C664 * 4. * Pi /
                            xc_math::pow(1.608 * C664 * 4. * Pi, 4);
    const double C764 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C765 =
        C764 * -0.8780598910580684 * C362 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C666 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C666 / 0.804) * -3.5122395642322736 * sigmaBb * C371;
    const double C766 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C767 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C768 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C769 = C768 * -3.5122395642322736 * sigmaBb * -0.2195149727645171 *
                        xc_math::exp(-0.2195149727645171 * C670 / 0.804) / 0.804;
    const double C770 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C771 =
        C770 * -0.8780598910580684 * C362 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C672 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C672 / 0.804) * -3.5122395642322736 * sigmaBb * C371;
    const double C772 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C773 =
        (C368 * -3.5122395642322736 * sigmaBb * C673 +
         C771 * -0.8780598910580684 * C354 * 4. * sigmaBb) /
            (1.608 * C674) -
        C772 * -1.4119203048213739 * C354 * 4. * sigmaBb * C673 / xc_math::pow(1.608 * C674, 2);
    const double C774 = (((C669 * 3. * C362 * 0.804 * (C671 - C675) +
                           rhoB * 3. * C362 * 0.804 * (C671 - C675) * C767) +
                          C669 * 3. * rhoB * 0.804 * (C671 - C675) * C371) +
                         C669 * 0.804 * rhoB * 3. * C362 * C769) +
                        C669 * -0.804 * rhoB * 3. * C362 * C773;
    const double C775 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C776 =
        C775 * -0.8780598910580684 * C354 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C677 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C677 / 0.804) * -3.5122395642322736 * sigmaBb * C368;
    const double C777 =
        ((C362 * C354 + 1e-16) * 4. * (C362 * 2. * C354 + 2. * (C362 * C354 + 1e-16)) +
         C354 * 4. * C362 * 2. * (C362 * C354 + 1e-16)) *
            C371 +
        ((C362 * C354 + 1e-16) * 8. * xc_math::pow(C362, 2) +
         C362 * 4. * C362 * 2. * (C362 * C354 + 1e-16)) *
            C368;
    const double C778 = (1.608 * C777 + 1.608 *
                                            (C362 * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                                             xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                                            C371) +
                        1.608 * C362 * 4. * C362 * 2. * (C362 * C354 + 1e-16) * C368;
    const double C779 = (((1.608 * C774 - 3. * C362 * 0.804 * C678 * C680) -
                          3. * rhoB * 0.804 * C678 * C680 * C371) -
                         0.804 * rhoB * 3. * C362 * C680 * C776) -
                        rhoB * 3. * C362 * 0.804 * C678 * C778;
    const double C780 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C781 = (((2.412 * C667 + C765 * 2.412 * rhoB) / (1.608 * C668) -
                          C766 * 4.824 * rhoB * 0.804 * C667 / xc_math::pow(1.608 * C668, 2)) +
                         C779 / xc_math::pow(1.608 * C682, 2)) -
                        C780 * C681 * 5.171328 * C682 / xc_math::pow(1.608 * C682, 4);
    const double C782 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C783 =
        C782 * -0.8780598910580684 * C362 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C684 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C684 / 0.804) * -3.5122395642322736 * sigmaBb * C371;
    const double C784 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C785 = (((C683 * C741 + C371 * C781) + C371 * 2.412 * C685 / (1.608 * C686)) +
                         C783 * 2.412 * C362 / (1.608 * C686)) -
                        C784 * 4.824 * C362 * 0.804 * C685 / xc_math::pow(1.608 * C686, 2);
    const double C786 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C787 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C788 = C787 * -3.5122395642322736 * sigmaBb * -0.2195149727645171 *
                        xc_math::exp(-0.2195149727645171 * C689 / 0.804) / 0.804;
    const double C789 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C790 =
        C789 * -0.8780598910580684 * C354 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C691 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C691 / 0.804) * -3.5122395642322736 * sigmaBb * C368;
    const double C791 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C792 =
        (C371 * -3.5122395642322736 * sigmaBb * C692 +
         C790 * -0.8780598910580684 * C362 * 4. * sigmaBb) /
            (1.608 * C693) -
        C791 * -1.4119203048213739 * C362 * 4. * sigmaBb * C692 / xc_math::pow(1.608 * C693, 2);
    const double C793 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C794 =
        C793 * -0.8780598910580684 * C362 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C695 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C695 / 0.804) * -3.5122395642322736 * sigmaBb * C371;
    const double C795 = ((((3. * C362 * 0.804 * (C690 - C694) + 2.412 * C696) +
                           3. * rhoB * 0.804 * (C690 - C694) * C371) +
                          0.804 * rhoB * 3. * C362 * C788) -
                         0.804 * rhoB * 3. * C362 * C792) +
                        2.412 * rhoB * C794;
    const double C796 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C797 =
        C796 * -0.8780598910580684 * C362 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C698 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C698 / 0.804) * -3.5122395642322736 * sigmaBb * C371;
    const double C798 =
        ((C362 * C354 + 1e-16) * 8. * xc_math::pow(C354, 2) +
         C354 * 4. * C354 * 2. * (C362 * C354 + 1e-16)) *
            C371 +
        ((C362 * C354 + 1e-16) * 4. * (C354 * 2. * C362 + 2. * (C362 * C354 + 1e-16)) +
         C362 * 4. * C354 * 2. * (C362 * C354 + 1e-16)) *
            C368;
    const double C799 = (4. * Pi * C798 + (C354 * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                                           xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                                              4. * Pi * C368) +
                        C354 * 4. * C354 * 2. * (C362 * C354 + 1e-16) * 4. * Pi * C371;
    const double C800 = ((C368 * 3. * C362 * 0.804 * C699 * 1.608 * C701 +
                          C368 * 3. * rhoB * 0.804 * C699 * 1.608 * C701 * C371) +
                         C368 * 0.804 * rhoB * 3. * C362 * 1.608 * C701 * C797) +
                        1.608 * C368 * rhoB * 3. * C362 * 0.804 * C699 * C799;
    const double C801 =
        (6.432 * Pi * C368 * C697 * C786 + 1.608 * C688 * 4. * Pi * C368 * C795) - C800;
    const double C802 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C803 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C804 =
        C803 * -0.8780598910580684 * C354 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C705 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C705 / 0.804) * -3.5122395642322736 * sigmaBb * C368;
    const double C805 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C806 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C807 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C808 =
        C807 * -0.8780598910580684 * C354 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C709 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C709 / 0.804) * -3.5122395642322736 * sigmaBb * C368;
    const double C809 = ((3. * C362 * 0.705960152410687 * C354 * 4. * sigmaBb * C710 +
                          3. * rhoB * 0.705960152410687 * C354 * 4. * sigmaBb * C710 * C371) +
                         rhoB * 3. * C362 * 2.8238406096427479 * sigmaBb * C710 * C368) +
                        rhoB * 3. * C362 * 0.705960152410687 * C354 * 4. * sigmaBb * C808;
    const double C810 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C811 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C812 =
        C811 * -0.8780598910580684 * C354 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C713 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C713 / 0.804) * -3.5122395642322736 * sigmaBb * C368;
    const double C813 = ((2.412 * C714 + C809 / (1.608 * C712)) -
                         C810 * 1.608 * C711 / xc_math::pow(1.608 * C712, 2)) +
                        2.412 * rhoB * C812;
    const double C814 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C815 =
        C814 * -0.8780598910580684 * C354 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C716 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C716 / 0.804) * -3.5122395642322736 * sigmaBb * C368;
    const double C816 =
        ((C362 * C354 + 1e-16) * 8. * xc_math::pow(C354, 2) +
         C354 * 4. * C354 * 2. * (C362 * C354 + 1e-16)) *
            C371 +
        ((C362 * C354 + 1e-16) * 4. * (C354 * 2. * C362 + 2. * (C362 * C354 + 1e-16)) +
         C362 * 4. * C354 * 2. * (C362 * C354 + 1e-16)) *
            C368;
    const double C817 = (1.608 * C816 + 1.608 *
                                            (C354 * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                                             xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                                            C368) +
                        1.608 * C354 * 4. * C354 * 2. * (C362 * C354 + 1e-16) * C371;
    const double C818 =
        ((((1.608 * C715 * C806 - 3. * C362 * 0.804 * C717 * C719) + 1.608 * C708 * C813) -
          3. * rhoB * 0.804 * C717 * C719 * C371) -
         0.804 * rhoB * 3. * C362 * C719 * C815) -
        rhoB * 3. * C362 * 0.804 * C717 * C817;
    const double C819 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C820 = (((2.412 * C706 + C804 * 2.412 * rhoB) / (1.608 * C707) -
                          C805 * 4.824 * rhoB * 0.804 * C706 / xc_math::pow(1.608 * C707, 2)) +
                         C818 / xc_math::pow(1.608 * C721, 2)) -
                        C819 * C720 * 5.171328 * C721 / xc_math::pow(1.608 * C721, 4);
    const double C821 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C822 =
        C821 * 0.1764900381026717 * xc_math::exp(-0.2195149727645171 * C723 / 0.804) / 0.804;
    const double C823 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C824 =
        C823 * -0.8780598910580684 * C354 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C725 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C725 / 0.804) * -3.5122395642322736 * sigmaBb * C368;
    const double C825 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C826 = ((3. * C822 + C371 * 2.412 * C726 / (1.608 * C727)) +
                         C824 * 2.412 * C362 / (1.608 * C727)) -
                        C825 * 4.824 * C362 * 0.804 * C726 / xc_math::pow(1.608 * C727, 2);
    const double C827 = (((C801 / xc_math::pow(1.608 * C704 * 4. * Pi, 2) -
                           C802 * C703 * 0.12864e2 * Pi * 1.608 * C704 * 4. * Pi /
                               xc_math::pow(1.608 * C704 * 4. * Pi, 4)) +
                          C741 * C722 / (4. * Pi)) +
                         C820 * C371 / (4. * Pi)) +
                        C826 / (4. * Pi);
    const double C828 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C829 =
        C828 * -0.8780598910580684 * C362 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C730 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C730 / 0.804) * -3.5122395642322736 * sigmaBb * C371;
    const double C830 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C831 =
        (C371 * C368 * 2.412 * C731 + C829 * C368 * 2.412 * C362) / (1.608 * C732 * 4. * Pi) -
        C830 * C368 * 3. * C362 * 0.804 * C731 * 6.432 * Pi /
            xc_math::pow(1.608 * C732 * 4. * Pi, 2);
    const double C832 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C833 =
        C832 * 0.1764900381026717 * xc_math::exp(-0.2195149727645171 * C734 / 0.804) / 0.804;
    const double C834 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C835 =
        C834 * -0.8780598910580684 * C354 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C736 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C736 / 0.804) * -3.5122395642322736 * sigmaBb * C368;
    const double C836 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C837 = ((3. * C833 + C371 * 2.412 * C737 / (1.608 * C738)) +
                         C835 * 2.412 * C362 / (1.608 * C738)) -
                        C836 * 4.824 * C362 * 0.804 * C737 / xc_math::pow(1.608 * C738, 2);
    const double C838 = ((((C368 * C763 + C785 * C368 / (4. * Pi)) + C371 * C827) +
                          (C729 + C739 / (4. * Pi)) * C741) +
                         C831) +
                        C837 * C371 / (4. * Pi);
    tensor.upper[3] = -(C838 + C750);

    tensor.upper[6] = 0;

    tensor.upper[12] = 0;

    const double C871 = C355 * (C355 - 1) * xc_math::pow(C360, C355 - 2) * xc_math::pow(C370, 2);
    const double C841 = Pi * 4. * (C362 * C354 + 1e-16) * 2. * 2 * (C362 * C354 + 1e-16);
    const double C842 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C843 = xc_math::exp(-0.2195149727645171 * C842 / 0.804) * -0.8780598910580684 *
                        C362 * 4. * sigmaBb;
    const double C844 = C841 * 1.608 * rhoB * 3. * C362 * -1.4119203048213739 * C843;
    const double C845 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C846 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C847 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C846 / 0.804);
    const double C848 = Pi * 4. * (C362 * C354 + 1e-16) * 2. * 2 * C362;
    const double C849 = C848 + 4. * Pi * 4. * C362 * (C362 * C354 + 1e-16);
    const double C850 = C847 * 0.804 * C362 * 3. * rhoB * 1.608 * C849;
    const double C851 = Pi * 4. * (C362 * C354 + 1e-16) * 2. * 2 * (C362 * C354 + 1e-16);
    const double C853 = Pi * 4. * (C362 * C354 + 1e-16) * 2. * 2 * (C362 * C354 + 1e-16);
    const double C854 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C855 = 1.4119203048213739 * xc_math::exp(-0.2195149727645171 * C854 / 0.804);
    const double C856 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C857 = xc_math::exp(-0.2195149727645171 * C856 / 0.804) * -0.8780598910580684 *
                        C354 * 4. * sigmaBb;
    const double C858 = (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2);
    const double C859 = C855 + C362 * -1.4119203048213739 * C857 / (1.608 * C858);
    const double C860 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C861 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C860 / 0.804);
    const double C862 = Pi * 4. * (C362 * C354 + 1e-16) * 2. * 2 * C354;
    const double C863 = C862 + 4. * Pi * 4. * C354 * (C362 * C354 + 1e-16);
    const double C864 = C861 * 0.804 * C362 * 3. * rhoB * 1.608 * C863;
    const double C865 = C371 * (C853 * 1.608 * 3. * C859 * rhoB - C864);
    const double C866 = Pi * 4. * (C362 * C354 + 1e-16) * 2. * 2 * (C362 * C354 + 1e-16);
    const double C867 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C868 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C867 / 0.804);
    const double C869 = Pi * 4. * (C362 * C354 + 1e-16) * 2. * 2 * (C362 * C354 + 1e-16);
    const double C872 = (Pi * 4. * (C362 * C354 + 1e-16) * 2. * 2 * C354 +
                         4. * Pi * 4. * C354 * (C362 * C354 + 1e-16)) *
                            C371 +
                        (Pi * 4. * (C362 * C354 + 1e-16) * 2. * 2 * C362 +
                         4. * Pi * 4. * C362 * (C362 * C354 + 1e-16)) *
                            C368;
    const double C873 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C874 =
        C873 * -0.8780598910580684 * C362 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C842 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C842 / 0.804) * -3.5122395642322736 * sigmaBb * C371;
    const double C875 = ((C841 * 1.608 * 3. * C362 * -1.4119203048213739 * C843 +
                          1.608 * rhoB * 3. * C362 * -1.4119203048213739 * C843 * C872) +
                         C841 * 1.608 * rhoB * -4.2357609144641219 * C843 * C371) +
                        C841 * 1.608 * rhoB * -4.2357609144641219 * C362 * C874;
    const double C876 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C877 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C878 =
        C877 * -0.3854945861424534 * xc_math::exp(-0.2195149727645171 * C846 / 0.804) / 0.804;
    const double C879 = (4 * Pi * 4. * (C362 * C354 + 1e-16) + 4. * Pi * 4. * C354 * C362) * C371 +
                        4. * Pi * 4. * xc_math::pow(C362, 2) * C368;
    const double C880 =
        (C879 + 4. * (Pi * 4. * C362 * C354 + 4. * Pi * (C362 * C354 + 1e-16)) * C371) +
        4. * Pi * 4. * xc_math::pow(C362, 2) * C368;
    const double C881 =
        ((3. * C847 * 0.804 * C362 * 1.608 * C849 + 2.412 * C362 * rhoB * 1.608 * C849 * C878) +
         2.412 * C847 * rhoB * 1.608 * C849 * C371) +
        1.608 * C847 * 0.804 * C362 * 3. * rhoB * C880;
    const double C882 = (Pi * 4. * (C362 * C354 + 1e-16) * 2. * 2 * C354 +
                         4. * Pi * 4. * C354 * (C362 * C354 + 1e-16)) *
                            C371 +
                        (Pi * 4. * (C362 * C354 + 1e-16) * 2. * 2 * C362 +
                         4. * Pi * 4. * C362 * (C362 * C354 + 1e-16)) *
                            C368;
    const double C883 = ((C875 * C368 / (1.608 * C845 * xc_math::pow(C851 * 1.608, 2)) -
                          C876 * C368 * 1.608 * C844 /
                              (xc_math::pow(1.608 * C845, 2) * xc_math::pow(C851 * 1.608, 2))) -
                         C881 * C368 / xc_math::pow(C851 * 1.608, 2)) -
                        C882 * C368 * (C844 / (1.608 * C845) - C850) * 5.171328 * C851 /
                            xc_math::pow(C851 * 1.608, 4);
    const double C884 = (Pi * 4. * (C362 * C354 + 1e-16) * 2. * 2 * C354 +
                         4. * Pi * 4. * C354 * (C362 * C354 + 1e-16)) *
                            C371 +
                        (Pi * 4. * (C362 * C354 + 1e-16) * 2. * 2 * C362 +
                         4. * Pi * 4. * C362 * (C362 * C354 + 1e-16)) *
                            C368;
    const double C885 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C886 =
        C885 * -0.3099376472585326 * xc_math::exp(-0.2195149727645171 * C854 / 0.804) / 0.804;
    const double C887 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C888 =
        C887 * -0.8780598910580684 * C354 * 4. * sigmaBb * -0.2195149727645171 *
            xc_math::exp(-0.2195149727645171 * C856 / 0.804) / 0.804 +
        xc_math::exp(-0.2195149727645171 * C856 / 0.804) * -3.5122395642322736 * sigmaBb * C368;
    const double C889 = ((C362 * C354 + 1e-16) * 4. * C354 * 2. * (C362 * C354 + 1e-16) +
                         C354 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C371 +
                        ((C362 * C354 + 1e-16) * 4. * C362 * 2. * (C362 * C354 + 1e-16) +
                         C362 * xc_math::pow(2. * (C362 * C354 + 1e-16), 2)) *
                            C368;
    const double C890 =
        ((C886 + C371 * -1.4119203048213739 * C857 / (1.608 * C858)) +
         C888 * -1.4119203048213739 * C362 / (1.608 * C858)) -
        C889 * 1.608 * C362 * -1.4119203048213739 * C857 / xc_math::pow(1.608 * C858, 2);
    const double C891 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C892 =
        C891 * -0.3854945861424534 * xc_math::exp(-0.2195149727645171 * C860 / 0.804) / 0.804;
    const double C893 = 4. * Pi * 4. * xc_math::pow(C354, 2) * C371 +
                        (4 * Pi * 4. * (C362 * C354 + 1e-16) + 4. * Pi * 4. * C362 * C354) * C368;
    const double C894 =
        (C893 + 4. * (Pi * 4. * C354 * C362 + 4. * Pi * (C362 * C354 + 1e-16)) * C368) +
        4. * Pi * 4. * xc_math::pow(C354, 2) * C371;
    const double C895 =
        ((3. * C861 * 0.804 * C362 * 1.608 * C863 + 2.412 * C362 * rhoB * 1.608 * C863 * C892) +
         2.412 * C861 * rhoB * 1.608 * C863 * C371) +
        1.608 * C861 * 0.804 * C362 * 3. * rhoB * C894;
    const double C896 =
        (((C371 * C853 * 1.608 * 3. * C859 + (C853 * 1.608 * 3. * C859 * rhoB - C864) * C871) +
          C371 * 4.824 * C859 * rhoB * C884) +
         C371 * C853 * 1.608 * 3. * rhoB * C890) -
        C371 * C895;
    const double C897 = (Pi * 4. * (C362 * C354 + 1e-16) * 2. * 2 * C354 +
                         4. * Pi * 4. * C354 * (C362 * C354 + 1e-16)) *
                            C371 +
                        (Pi * 4. * (C362 * C354 + 1e-16) * 2. * 2 * C362 +
                         4. * Pi * 4. * C362 * (C362 * C354 + 1e-16)) *
                            C368;
    const double C898 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C899 =
        C898 * -0.3854945861424534 * xc_math::exp(-0.2195149727645171 * C867 / 0.804) / 0.804;
    const double C900 = (Pi * 4. * (C362 * C354 + 1e-16) * 2. * 2 * C354 +
                         4. * Pi * 4. * C354 * (C362 * C354 + 1e-16)) *
                            C371 +
                        (Pi * 4. * (C362 * C354 + 1e-16) * 2. * 2 * C362 +
                         4. * Pi * 4. * C362 * (C362 * C354 + 1e-16)) *
                            C368;
    const double C901 = (((C896 / xc_math::pow(C866 * 1.608, 2) -
                           C897 * C865 * 5.171328 * C866 / xc_math::pow(C866 * 1.608, 4)) +
                          C899 * 2.412 * C362 / (C869 * 1.608)) +
                         C371 * 2.412 * C868 / (C869 * 1.608)) -
                        C900 * 4.824 * C868 * 0.804 * C362 / xc_math::pow(C869 * 1.608, 2);
    tensor.upper[22] = -(C901 + C883);

    tensor.upper[8] = 0;

    tensor.upper[14] = 0;

    tensor.upper[24] = 0;

    tensor.upper[17] = 0;

    tensor.upper[27] = 0;

    const double C640 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C362 * C354 + 1e-16)), 2);
    const double C641 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C640 / 0.804);
    const double C642 = 1.608 * (C362 * C354 + 1e-16) * 2 * 2. * (C362 * C354 + 1e-16);
    const double C643 = C642 * 4. * Pi * (C362 * C354 + 1e-16) * 2. * 2;
    const double C902 = (C371 * -4. * C354 * 4. * sigmaBb + C368 * -4. * C362 * 4. * sigmaBb) /
                        (2. * (C362 * C354 + 1e-16) * xc_math::pow(2. * (C362 * C354 + 1e-16), 2));
    const double C903 =
        C902 * -0.3854945861424534 * xc_math::exp(-0.2195149727645171 * C640 / 0.804) / 0.804;
    const double C904 =
        (1.608 * (C362 * C354 + 1e-16) * 2 * 2. * C354 + 6.432 * C354 * (C362 * C354 + 1e-16)) *
            C371 +
        (1.608 * (C362 * C354 + 1e-16) * 2 * 2. * C362 + 6.432 * C362 * (C362 * C354 + 1e-16)) *
            C368;
    const double C905 =
        (16. * Pi * (C362 * C354 + 1e-16) * C904 + 4. * C642 * 4. * Pi * C354 * C371) +
        4. * C642 * 4. * Pi * C362 * C368;
    const double C906 =
        (((3. * C641 * -1.4119203048213739 * C362 + C903 * -4.2357609144641219 * C362 * rhoB) /
              (C643 * (C362 * C354 + 1e-16) * 1.608) +
          C371 *
              (C643 * (C362 * C354 + 1e-16) * 1.608 * -4.2357609144641219 * C641 * rhoB -
               C641 * -1.4119203048213739 * C362 * 3. * rhoB * 1.608 * C643 * C354) /
              xc_math::pow(C643 * (C362 * C354 + 1e-16) * 1.608, 2)) -
         C905 * C641 * -1.4119203048213739 * C362 * 3. * rhoB * 1.608 * (C362 * C354 + 1e-16) /
             xc_math::pow(C643 * (C362 * C354 + 1e-16) * 1.608, 2)) -
        C368 * C641 * -1.4119203048213739 * C362 * 3. * rhoB * 1.608 * C643 * C362 /
            xc_math::pow(C643 * (C362 * C354 + 1e-16) * 1.608, 2);
    tensor.upper[31] = -C906;

    const double C907 = 8. / ((C361 * C353 + 1e-16) * 2. * 2 * (C361 * C353 + 1e-16) * 2.);
    const double C908 =
        C907 * -0.3854945861424534 * xc_math::exp(-0.2195149727645171 * C630 / 0.804) / 0.804;
    const double C909 =
        C908 * -4.2357609144641219 * C361 * rhoA / (C633 * (C361 * C353 + 1e-16) * 1.608);
    tensor.upper[9] = -C909;

    tensor.upper[15] = 0;

    tensor.upper[25] = 0;

    tensor.upper[18] = 0;

    tensor.upper[28] = 0;

    tensor.upper[32] = 0;

    tensor.upper[19] = 0;

    tensor.upper[29] = 0;

    tensor.upper[33] = 0;

    const double C910 = 8. / ((C362 * C354 + 1e-16) * 2. * 2 * (C362 * C354 + 1e-16) * 2.);
    const double C911 =
        C910 * -0.3854945861424534 * xc_math::exp(-0.2195149727645171 * C640 / 0.804) / 0.804;
    const double C912 =
        C911 * -4.2357609144641219 * C362 * rhoB / (C643 * (C362 * C354 + 1e-16) * 1.608);
    tensor.upper[34] = -C912;
}

} // namespace excgrid::device::kernels
