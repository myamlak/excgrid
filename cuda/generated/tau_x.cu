
// excgrid codegen source: the tau tier's exchange functional - the second-order
// gradient expansion of exchange in the iso-orbital (Pauli) variables.
// Formula from the published expansion in its iso-orbital form.

// Auto-generated file, do not modify
#include "excgrid/kernel.hpp"

// The excgrid meta-GGA kernel skeleton (fresh authorship; BSD-3-Clause).  Emits the
// order-1 kernel and the second-derivative tier, plus the third-derivative tier
// when the source is in the tranche: the contract's upper triangle and symmetric
// upper simplex over the caller's mask; the Tiny guards keep every expression
// finite, so no edge branches.

#include "excgrid/internal/xc_math.hpp"
#include "excgrid/xc_device_qualifiers.hpp"

#include <cmath>
#include <limits>

namespace excgrid::device::kernels {

EXCGRID_HD XcKernelValue TauXExchange(double rhoA,
                                      double rhoB,
                                      double sigmaAa,
                                      double sigmaAb,
                                      double sigmaBb,
                                      double tauA,
                                      double tauB) {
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

    const double C117 = rhoA + 1e-16;
    const double C118 = rhoB + 1e-16;
    const double C119 = 2. / 3.;
    const double C120 = 4. / 3.;
    const double C121 = 5. / 3.;
    const double C122 = xc_math::pow(Pi, 2);
    const double C123 = 6. * C122;
    const double C124 = xc_math::pow(C123, C119);
    const double C125 = 3. * C124;

    result.exc = -(
        0.9305257363491 * xc_math::pow(rhoB, C120) *
            ((1. - 10. * (tauB - sigmaBb / (8. * C118)) / (xc_math::pow(C118, C121) * C125)) / 12. +
             1.) +
        0.9305257363491 * xc_math::pow(rhoA, C120) *
            ((1. - 10. * (tauA - sigmaAa / (8. * C117)) / (xc_math::pow(C117, C121) * C125)) / 12. +
             1.));

    const double C127 = 1;

    result.vrhoA =
        -((-0.9305257363491 * xc_math::pow(rhoA, C120) *
               (xc_math::pow(C117, C121) * C125 * 80. * sigmaAa / xc_math::pow(8. * C117, 2) -
                10. * (tauA - sigmaAa / (8. * C117)) * C121 * xc_math::pow(C117, C121 - 1) * C125) /
               (12. * xc_math::pow(xc_math::pow(C117, C121) * C125, 2)) +
           0.) *
              C127 +
          (0.9305257363491 * C120 * xc_math::pow(rhoA, C120 - 1) *
               ((1. - 10. * (tauA - sigmaAa / (8. * C117)) / (xc_math::pow(C117, C121) * C125)) /
                    12. +
                1.) +
           0.));

    const double C134 = 1;

    result.vrhoB =
        -((-0.9305257363491 * xc_math::pow(rhoB, C120) *
               (xc_math::pow(C118, C121) * C125 * 80. * sigmaBb / xc_math::pow(8. * C118, 2) -
                10. * (tauB - sigmaBb / (8. * C118)) * C121 * xc_math::pow(C118, C121 - 1) * C125) /
               (12. * xc_math::pow(xc_math::pow(C118, C121) * C125, 2)) +
           0.) *
              C134 +
          (0.9305257363491 * C120 * xc_math::pow(rhoB, C120 - 1) *
               ((1. - 10. * (tauB - sigmaBb / (8. * C118)) / (xc_math::pow(C118, C121) * C125)) /
                    12. +
                1.) +
           0.));

    result.vsigmaAa = -(9.3052573634910001 * xc_math::pow(rhoA, C120) /
                            (96. * C117 * xc_math::pow(C117, C121) * C125) +
                        0.);

    result.vsigmaAb = 0.;

    result.vsigmaBb = -(9.3052573634910001 * xc_math::pow(rhoB, C120) /
                            (96. * C118 * xc_math::pow(C118, C121) * C125) +
                        0.);

    result.vtauA =
        -(-9.3052573634910001 * xc_math::pow(rhoA, C120) / (12. * xc_math::pow(C117, C121) * C125) +
          0.);

    result.vtauB =
        -(-9.3052573634910001 * xc_math::pow(rhoB, C120) / (12. * xc_math::pow(C118, C121) * C125) +
          0.);

    return result;
}

EXCGRID_HD void TauXExchangeSecondDerivatives(double rhoA,
                                              double rhoB,
                                              double sigmaAa,
                                              double sigmaAb,
                                              double sigmaBb,
                                              double tauA,
                                              double tauB,
                                              PointSecondDerivativeMatrix& matrix) {
    (void)sigmaAb;

    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;

    if (rhoA + rhoB < 2. * std::numeric_limits<double>::epsilon())
    {
        return;
    }

    const double C44 = rhoA + 1e-16;
    const double C46 = 2. / 3.;
    const double C47 = 4. / 3.;
    const double C48 = 5. / 3.;
    const double C49 = xc_math::pow(Pi, 2);
    const double C50 = 6. * C49;
    const double C51 = xc_math::pow(C50, C46);
    const double C52 = 3. * C51;
    const double C57 = 1;
    const double C59 = C48 * xc_math::pow(C44, C48 - 1) * C52 * 80. * sigmaAa;
    const double C60 = xc_math::pow(C44, C48) * C52 * 80. * sigmaAa * 128. * C44;
    const double C61 = (xc_math::pow(8. * C44, 2) * C59 - C60) / xc_math::pow(8. * C44, 4);
    const double C62 =
        (tauA - sigmaAa / (8. * C44)) * C48 * (C48 - 1) * xc_math::pow(C44, C48 - 2) * C52;
    const double C63 = C48 * xc_math::pow(C44, C48 - 1) * C52 * 8. * sigmaAa;
    const double C64 =
        xc_math::pow(rhoA, C47) * (C61 - 10. * (C62 + C63 / xc_math::pow(8. * C44, 2)));
    const double C65 = xc_math::pow(xc_math::pow(C44, C48) * C52, 2) * -0.9305257363491 * C64;
    const double C66 = xc_math::pow(C44, C48) * C52 * 80. * sigmaAa / xc_math::pow(8. * C44, 2);
    const double C67 = (tauA - sigmaAa / (8. * C44)) * C48 * xc_math::pow(C44, C48 - 1) * C52;
    const double C68 = C48 * xc_math::pow(C44, C48 - 1) * C52 * xc_math::pow(C44, C48) * C52;
    const double C69 = xc_math::pow(rhoA, C47) * (C66 - 10. * C67) * 24. * C68;
    const double C70 = C57 * (12. * C65 - -0.9305257363491 * C69) /
                       xc_math::pow(12. * xc_math::pow(xc_math::pow(C44, C48) * C52, 2), 2);
    const double C71 = xc_math::pow(C44, C48) * C52 * 80. * sigmaAa / xc_math::pow(8. * C44, 2);
    const double C72 = (tauA - sigmaAa / (8. * C44)) * C48 * xc_math::pow(C44, C48 - 1) * C52;
    const double C73 = C47 * xc_math::pow(rhoA, C47 - 1) * (C71 - 10. * C72);
    const double C74 =
        -0.9305257363491 * C73 / (12. * xc_math::pow(xc_math::pow(C44, C48) * C52, 2));
    const double C75 = xc_math::pow(C44, C48) * C52 * 80. * sigmaAa / xc_math::pow(8. * C44, 2);
    const double C76 = (tauA - sigmaAa / (8. * C44)) * C48 * xc_math::pow(C44, C48 - 1) * C52;
    const double C77 = C47 * xc_math::pow(rhoA, C47 - 1) * (C75 - 10. * C76);
    const double C78 =
        C57 * -0.9305257363491 * C77 / (12. * xc_math::pow(xc_math::pow(C44, C48) * C52, 2));
    const double C79 = 10. * (tauA - sigmaAa / (8. * C44)) / (xc_math::pow(C44, C48) * C52);
    const double C80 = C47 * (C47 - 1) * xc_math::pow(rhoA, C47 - 2) * ((1. - C79) / 12. + 1.);
    matrix.upper[0] = -((C70 + C74) * C57 + (C78 + 0.9305257363491 * C80));

    matrix.upper[1] = 0.;

    const double C81 = C44 * C48 * xc_math::pow(C44, C48 - 1) * C52 + xc_math::pow(C44, C48) * C52;
    const double C82 = 0. * C44 * xc_math::pow(C44, C48) * C52 -
                       9.3052573634910001 * xc_math::pow(rhoA, C47) * 96. * C81;
    const double C83 = C57 * C82 / xc_math::pow(96. * C44 * xc_math::pow(C44, C48) * C52, 2);
    const double C84 = 9.3052573634910001 * C47 * xc_math::pow(rhoA, C47 - 1) /
                       (96. * C44 * xc_math::pow(C44, C48) * C52);
    matrix.upper[2] = -(C83 + C84);

    matrix.upper[3] = 0;

    matrix.upper[4] = 0;

    const double C85 = xc_math::pow(rhoA, C47) * 10. * C48 * xc_math::pow(C44, C48 - 1) * C52;
    const double C86 =
        C57 * 0.9305257363491 * C85 / (12. * xc_math::pow(xc_math::pow(C44, C48) * C52, 2));
    const double C87 = -9.3052573634910001 * C47 * xc_math::pow(rhoA, C47 - 1) /
                       (12. * xc_math::pow(C44, C48) * C52);
    matrix.upper[5] = -(C86 + C87);

    matrix.upper[6] = 0.;

    const double C45 = rhoB + 1e-16;
    const double C58 = 1;
    const double C88 = C48 * xc_math::pow(C45, C48 - 1) * C52 * 80. * sigmaBb;
    const double C89 = xc_math::pow(C45, C48) * C52 * 80. * sigmaBb * 128. * C45;
    const double C90 = (xc_math::pow(8. * C45, 2) * C88 - C89) / xc_math::pow(8. * C45, 4);
    const double C91 =
        (tauB - sigmaBb / (8. * C45)) * C48 * (C48 - 1) * xc_math::pow(C45, C48 - 2) * C52;
    const double C92 = C48 * xc_math::pow(C45, C48 - 1) * C52 * 8. * sigmaBb;
    const double C93 =
        xc_math::pow(rhoB, C47) * (C90 - 10. * (C91 + C92 / xc_math::pow(8. * C45, 2)));
    const double C94 = xc_math::pow(xc_math::pow(C45, C48) * C52, 2) * -0.9305257363491 * C93;
    const double C95 = xc_math::pow(C45, C48) * C52 * 80. * sigmaBb / xc_math::pow(8. * C45, 2);
    const double C96 = (tauB - sigmaBb / (8. * C45)) * C48 * xc_math::pow(C45, C48 - 1) * C52;
    const double C97 = C48 * xc_math::pow(C45, C48 - 1) * C52 * xc_math::pow(C45, C48) * C52;
    const double C98 = xc_math::pow(rhoB, C47) * (C95 - 10. * C96) * 24. * C97;
    const double C99 = C58 * (12. * C94 - -0.9305257363491 * C98) /
                       xc_math::pow(12. * xc_math::pow(xc_math::pow(C45, C48) * C52, 2), 2);
    const double C100 = xc_math::pow(C45, C48) * C52 * 80. * sigmaBb / xc_math::pow(8. * C45, 2);
    const double C101 = (tauB - sigmaBb / (8. * C45)) * C48 * xc_math::pow(C45, C48 - 1) * C52;
    const double C102 = C47 * xc_math::pow(rhoB, C47 - 1) * (C100 - 10. * C101);
    const double C103 =
        -0.9305257363491 * C102 / (12. * xc_math::pow(xc_math::pow(C45, C48) * C52, 2));
    const double C104 = xc_math::pow(C45, C48) * C52 * 80. * sigmaBb / xc_math::pow(8. * C45, 2);
    const double C105 = (tauB - sigmaBb / (8. * C45)) * C48 * xc_math::pow(C45, C48 - 1) * C52;
    const double C106 = C47 * xc_math::pow(rhoB, C47 - 1) * (C104 - 10. * C105);
    const double C107 =
        C58 * -0.9305257363491 * C106 / (12. * xc_math::pow(xc_math::pow(C45, C48) * C52, 2));
    const double C108 = 10. * (tauB - sigmaBb / (8. * C45)) / (xc_math::pow(C45, C48) * C52);
    const double C109 = C47 * (C47 - 1) * xc_math::pow(rhoB, C47 - 2) * ((1. - C108) / 12. + 1.);
    matrix.upper[7] = -((C99 + C103) * C58 + (C107 + 0.9305257363491 * C109));

    matrix.upper[8] = 0;

    matrix.upper[9] = 0;

    const double C110 = C45 * C48 * xc_math::pow(C45, C48 - 1) * C52 + xc_math::pow(C45, C48) * C52;
    const double C111 = 0. * C45 * xc_math::pow(C45, C48) * C52 -
                        9.3052573634910001 * xc_math::pow(rhoB, C47) * 96. * C110;
    const double C112 = C58 * C111 / xc_math::pow(96. * C45 * xc_math::pow(C45, C48) * C52, 2);
    const double C113 = 9.3052573634910001 * C47 * xc_math::pow(rhoB, C47 - 1) /
                        (96. * C45 * xc_math::pow(C45, C48) * C52);
    matrix.upper[10] = -(C112 + C113);

    matrix.upper[11] = 0.;

    const double C114 = xc_math::pow(rhoB, C47) * 10. * C48 * xc_math::pow(C45, C48 - 1) * C52;
    const double C115 =
        C58 * 0.9305257363491 * C114 / (12. * xc_math::pow(xc_math::pow(C45, C48) * C52, 2));
    const double C116 = -9.3052573634910001 * C47 * xc_math::pow(rhoB, C47 - 1) /
                        (12. * xc_math::pow(C45, C48) * C52);
    matrix.upper[12] = -(C115 + C116);

    matrix.upper[13] = 0;

    matrix.upper[14] = 0;

    matrix.upper[15] = 0;

    matrix.upper[16] = 0;

    matrix.upper[17] = 0;

    matrix.upper[18] = 0;

    matrix.upper[19] = 0;

    matrix.upper[20] = 0;

    matrix.upper[21] = 0;

    matrix.upper[22] = 0;

    matrix.upper[23] = 0;

    matrix.upper[24] = 0;

    matrix.upper[25] = 0;

    matrix.upper[26] = 0;

    matrix.upper[27] = 0;
}

} // namespace excgrid::device::kernels
