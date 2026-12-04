
// excgrid codegen source: the Hammer-Hansen-Norskov 1999 RPBE GGA exchange functional.
// RPBE keeps PBE's kappa and mu and changes only the enhancement's form, to
//   Fx(s) = 1 + kappa (1 - exp(-mu s^2 / kappa)).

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

EXCGRID_HD void RpbeExchangeSecondDerivatives(double rhoA,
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
    matrix.upper[0] = -(C75 + C163);

    matrix.upper[1] = 0;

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
    matrix.upper[2] = -(C175 + C193);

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
    matrix.upper[5] = -(C201 + C289);

    matrix.upper[6] = 0;

    matrix.upper[7] = 0;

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
    matrix.upper[8] = -(C301 + C319);

    const double C320 = xc_math::pow(xc_math::sqrt(4. * sigmaAa) / (2. * (C54 * C46 + 1e-16)), 2);
    const double C321 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C320 / 0.804);
    const double C322 = 1.608 * (C54 * C46 + 1e-16) * 2 * 2. * (C54 * C46 + 1e-16);
    const double C323 = C322 * 4. * Pi * (C54 * C46 + 1e-16) * 2. * 2;
    const double C324 =
        C321 * -1.4119203048213739 * C54 * 3. * rhoA / (C323 * (C54 * C46 + 1e-16) * 1.608);
    matrix.upper[9] = -C324;

    matrix.upper[10] = 0;

    matrix.upper[11] = 0;

    matrix.upper[12] = 0;

    matrix.upper[13] = 0;

    const double C325 = xc_math::pow(xc_math::sqrt(4. * sigmaBb) / (2. * (C55 * C47 + 1e-16)), 2);
    const double C326 = 1.7561197821161368 * xc_math::exp(-0.2195149727645171 * C325 / 0.804);
    const double C327 = 1.608 * (C55 * C47 + 1e-16) * 2 * 2. * (C55 * C47 + 1e-16);
    const double C328 = C327 * 4. * Pi * (C55 * C47 + 1e-16) * 2. * 2;
    const double C329 =
        C326 * -1.4119203048213739 * C55 * 3. * rhoB / (C328 * (C55 * C47 + 1e-16) * 1.608);
    matrix.upper[14] = -C329;
}

} // namespace excgrid::device::kernels
