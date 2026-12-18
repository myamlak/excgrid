// excgrid codegen source: the short-range Becke 1988 GGA exchange at omega = 0.33
// bohr^-1, the short-range partner of CAM-B3LYP.  Iikura, Tsuneda, Yanai, Hirao,
// J. Chem. Phys. 115, 3540 (2001); attenuation function of Tawada et al.,
// J. Chem. Phys. 120, 8425 (2004).
//   e_sigma = rho^(4/3) g(x) F(a),  g the B88 exchange factor, K = -2 g,
//   k = sqrt(9 pi / K) rho^(1/3),  a = omega / (2 k),
//   F(a) = 1 - (8/3) a [sqrt(pi) erf(1/(2a)) + (2a - 4a^3) exp(-1/(4a^2)) - 3a + 4a^3].
// Spin-separable: each channel branches on its own a.  The closed form cancels
// for a >= 1 (low density), so that branch uses the exact t = 1/(2a) series.

// Auto-generated file, do not modify
#include "excgrid/kernel.hpp"

// The excgrid GGA SPIN-PIECEWISE kernel skeleton (fresh authorship; BSD-3-Clause).
// A spin-piecewise kernel is a short-range exchange whose two spin channels branch
// independently: the energy is e_alpha(rhoA, sigmaAa) + e_beta(rhoB, sigmaBb), each
// channel carrying its own if/else over two branch bodies.  The cross-spin
// derivatives are identically zero, so a channel writes only its own entries of
// the GGA 15-entry second-derivative matrix and 35-entry third-derivative tensor.
// The banner and the kernel.hpp include are emitted by the calling .ey, which
// always precedes this skeleton, so they are not repeated here.

#include "excgrid/internal/asinh_over_x.hpp"
#include "excgrid/internal/sr_b88_sigma.hpp"

#include <cmath>
#include <limits>

namespace excgrid {

XcKernelValue SrBecke88ExchangeW0Test(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
    (void)sigmaAb;

    constexpr double eps = std::numeric_limits<double>::epsilon();
    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;
    [[maybe_unused]] constexpr double SigmaGuard = 1e-300;

    XcKernelValue result;

    if (rhoA + rhoB < 2. * eps)
    {
        return result;
    }

    if (true)
    {
        const double C50 = rhoA + 1e-16;
        const double C51 = 4. / 3.;
        const double C52 = std::sqrt(sigmaAa);
        const double C53 = std::pow(C50, C51);
        const double C54 = C52 / C53;
        const double C55 = std::pow(C54, 2);

        result.exc +=
            -std::pow(rhoA, C51) *
            (3. * std::pow(3. / (4. * Pi), 1. / 3.) / 2. +
             0.0042 * C55 / (std::log(C54 + std::sqrt(C55 + 1.)) * 0.0252 * C52 / C53 + 1.));

        const double C60 = 0.0252 * C52;
        const double C61 = C55 + 1.;
        const double C62 = 1. / 3.;
        const double C63 = 8. / 3.;
        const double C64 = std::sqrt(C61);
        const double C65 = std::pow(C50, C62);
        const double C66 = std::pow(C50, C63);
        const double C67 = 3. * C66;
        const double C68 = 4. * C65;
        const double C69 = C65 * sigmaAa;
        const double C70 = C54 + C64;
        const double C71 = C53 * C67;
        const double C72 = std::log(C70);
        const double C73 = C72 * C60;
        const double C74 = C73 / C53;
        const double C75 = C74 + 1.;

        result.vrhoA +=
            -(std::pow(rhoA, C51) *
                  (C75 * -0.0336 * C69 / C71 -
                   0.0042 * C55 *
                       (C53 * 0.0252 * C52 * (-8. * C69 / (C71 * 2 * C64) - C52 * C68 / C67) / C70 -
                        C73 * C68 / 3.) /
                       C66) /
                  std::pow(C75, 2) +
              (3. * std::pow(3. / (4. * Pi), C62) / 2. + 0.0042 * C55 / C75) * 4. *
                  std::pow(rhoA, C62) / 3.);

        const double C77 = rhoA + 1e-16;
        const double C78 = 4. / 3.;
        const double C79 = std::sqrt(sigmaAa);
        const double C80 = std::pow(C77, C78);
        const double C81 = C79 / C80;
        const double C82 = excgrid::internal::AsinhOverX(C81);
        const double C83 = std::pow(C81, 2);
        const double C84 = C83 * C82;
        const double C85 = 0.0252 * C84;
        const double C86 = C85 + 1.;

        result.vsigmaAa += -excgrid::internal::SrB88B0(0) * 0.0042 * std::pow(rhoA, C78) *
                           (2. * C86 - 0.0252 * C83 * (C82 + 1. / std::sqrt(C83 + 1.))) /
                           (std::pow(C86, 2) * 2. * std::pow(C77, 8. / 3.));
    } else
    {
        result.exc += 0;

        result.vrhoA += 0;

        const double C90 = rhoA + 1e-16;
        const double C91 = 4. / 3.;
        const double C92 = std::sqrt(sigmaAa);
        const double C93 = std::pow(C90, C91);
        const double C94 = C92 / C93;
        const double C95 = excgrid::internal::AsinhOverX(C94);
        const double C96 = std::pow(C94, 2);
        const double C97 = C96 * C95;
        const double C98 = 0.0252 * C97;
        const double C99 = C98 + 1.;

        result.vsigmaAa += -excgrid::internal::SrB88B0(0) * 0.0042 * std::pow(rhoA, C91) *
                           (2. * C99 - 0.0252 * C96 * (C95 + 1. / std::sqrt(C96 + 1.))) /
                           (std::pow(C99, 2) * 2. * std::pow(C90, 8. / 3.));
    }

    if (true)
    {
        const double C101 = rhoB + 1e-16;
        const double C102 = 4. / 3.;
        const double C103 = std::sqrt(sigmaBb);
        const double C104 = std::pow(C101, C102);
        const double C105 = C103 / C104;
        const double C106 = std::pow(C105, 2);

        result.exc +=
            -std::pow(rhoB, C102) *
            (3. * std::pow(3. / (4. * Pi), 1. / 3.) / 2. +
             0.0042 * C106 / (std::log(C105 + std::sqrt(C106 + 1.)) * 0.0252 * C103 / C104 + 1.));

        const double C108 = 0.0252 * C103;
        const double C109 = C106 + 1.;
        const double C110 = 1. / 3.;
        const double C111 = 8. / 3.;
        const double C112 = std::sqrt(C109);
        const double C113 = std::pow(C101, C110);
        const double C114 = std::pow(C101, C111);
        const double C115 = 3. * C114;
        const double C116 = 4. * C113;
        const double C117 = C113 * sigmaBb;
        const double C118 = C105 + C112;
        const double C119 = C104 * C115;
        const double C120 = std::log(C118);
        const double C121 = C120 * C108;
        const double C122 = C121 / C104;
        const double C123 = C122 + 1.;

        result.vrhoB +=
            -(std::pow(rhoB, C102) *
                  (C123 * -0.0336 * C117 / C119 -
                   0.0042 * C106 *
                       (C104 * 0.0252 * C103 *
                            (-8. * C117 / (C119 * 2 * C112) - C103 * C116 / C115) / C118 -
                        C121 * C116 / 3.) /
                       C114) /
                  std::pow(C123, 2) +
              (3. * std::pow(3. / (4. * Pi), C110) / 2. + 0.0042 * C106 / C123) * 4. *
                  std::pow(rhoB, C110) / 3.);

        const double C125 = rhoB + 1e-16;
        const double C126 = 4. / 3.;
        const double C127 = std::sqrt(sigmaBb);
        const double C128 = std::pow(C125, C126);
        const double C129 = C127 / C128;
        const double C130 = excgrid::internal::AsinhOverX(C129);
        const double C131 = std::pow(C129, 2);
        const double C132 = C131 * C130;
        const double C133 = 0.0252 * C132;
        const double C134 = C133 + 1.;

        result.vsigmaBb += -excgrid::internal::SrB88B0(0) * 0.0042 * std::pow(rhoB, C126) *
                           (2. * C134 - 0.0252 * C131 * (C130 + 1. / std::sqrt(C131 + 1.))) /
                           (std::pow(C134, 2) * 2. * std::pow(C125, 8. / 3.));
    } else
    {
        result.exc += 0;

        result.vrhoB += 0;

        const double C138 = rhoB + 1e-16;
        const double C139 = 4. / 3.;
        const double C140 = std::sqrt(sigmaBb);
        const double C141 = std::pow(C138, C139);
        const double C142 = C140 / C141;
        const double C143 = excgrid::internal::AsinhOverX(C142);
        const double C144 = std::pow(C142, 2);
        const double C145 = C144 * C143;
        const double C146 = 0.0252 * C145;
        const double C147 = C146 + 1.;

        result.vsigmaBb += -excgrid::internal::SrB88B0(0) * 0.0042 * std::pow(rhoB, C139) *
                           (2. * C147 - 0.0252 * C144 * (C143 + 1. / std::sqrt(C144 + 1.))) /
                           (std::pow(C147, 2) * 2. * std::pow(C138, 8. / 3.));
    }

    return result;
}

} // namespace excgrid
