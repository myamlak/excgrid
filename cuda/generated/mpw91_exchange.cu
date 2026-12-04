
// excgrid codegen source: the mPW91 (modified PW91) GGA exchange functional (Adamo-Barone).
// The published PW91 exchange with this functional's modified constants.
// Damping exponent 1.6455307846... = 100 / (4 (6 pi^2)^(2/3)), i.e. PW91's
// Exp(-100 s^2) rewritten in x = |grad rho| / rho^(4/3).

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
MPw91Exchange(double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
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

    const double C1746 = 4. * Pi;
    const double C1747 = 36. * Pi;
    const double C1748 = rhoA + 1e-16;
    const double C1749 = rhoB + 1e-16;
    const double C1750 = -5. / 3.;
    const double C1751 = 1. / 3.;
    const double C1752 = 4. / 3.;
    const double C1753 = xc_math::sqrt(sigmaAa + SigmaGuard);
    const double C1754 = xc_math::sqrt(sigmaBb + SigmaGuard);
    const double C1755 = xc_math::pow(3., C1752);
    const double C1756 = xc_math::pow(C1746, C1751);
    const double C1757 = xc_math::pow(C1747, C1750);
    const double C1758 = xc_math::pow(C1748, C1752);
    const double C1759 = xc_math::pow(C1749, C1752);
    const double C1760 = xc_math::pow(rhoA, C1752);
    const double C1761 = xc_math::pow(rhoB, C1752);
    const double C1762 = 5. * C1757;
    const double C1763 = C1753 / C1758;
    const double C1764 = C1754 / C1759;
    const double C1765 = 0.00426 - C1762;
    const double C1766 = xc_math::pow(C1763, 2);
    const double C1767 = xc_math::pow(C1763, 3.72);
    const double C1768 = xc_math::pow(C1764, 2);
    const double C1769 = xc_math::pow(C1764, 3.72);

    result.exc =
        -((0.9305257363491 * (C1760 + C1761) +
           C1760 *
               ((0.00426 * C1766 - C1765 * C1766 * xc_math::exp(-1.6455307846 * C1766)) -
                0.000001 * C1767) /
               ((xc_math::log(C1763 + xc_math::sqrt(C1766 + 1.)) * 0.02556 * C1753 / C1758 +
                 0.000002 * C1767 * C1756 / C1755) +
                1.)) +
          C1761 *
              ((0.00426 * C1768 - C1765 * C1768 * xc_math::exp(-1.6455307846 * C1768)) -
               0.000001 * C1769) /
              ((xc_math::log(C1764 + xc_math::sqrt(C1768 + 1.)) * 0.02556 * C1754 / C1759 +
                0.000002 * C1769 * C1756 / C1755) +
               1.));

    const double C1773 = 1;
    const double C1774 = C1752 * xc_math::pow(C1748, C1752 - 1) * C1773;
    const double C1775 = C1752 * xc_math::pow(rhoA, C1752 - 1);
    const double C1776 = (-C1774 * xc_math::sqrt(sigmaAa + SigmaGuard)) / xc_math::pow(C1758, 2);
    const double C1777 = 2 * C1763 * C1776;
    const double C1778 = 3.72 * xc_math::pow(C1763, 2.72) * C1776;

    result.vrhoA =
        ((((0. - (((0.00426 * C1766 - C1765 * C1766 * xc_math::exp(-1.6455307846 * C1766)) -
                   0.000001 * C1767) /
                      ((xc_math::log(C1763 + xc_math::sqrt(C1766 + 1.)) * 0.02556 *
                            xc_math::sqrt(sigmaAa + SigmaGuard) / C1758 +
                        0.000002 * C1767 * C1756 / C1755) +
                       1.) +
                  0.9305257363491) *
                     C1775) -
           ((((xc_math::log(C1763 + xc_math::sqrt(C1766 + 1.)) * 0.02556 *
                   xc_math::sqrt(sigmaAa + SigmaGuard) / C1758 +
               0.000002 * C1767 * C1756 / C1755) +
              1.) *
                 C1760 *
                 (0.00426 - (C1765 * C1766 * -1.6455307846 * xc_math::exp(-1.6455307846 * C1766) +
                             C1765 * xc_math::exp(-1.6455307846 * C1766))) -
             C1760 *
                 ((0.00426 * C1766 - C1765 * C1766 * xc_math::exp(-1.6455307846 * C1766)) -
                  0.000001 * C1767) *
                 0.02556 * xc_math::sqrt(sigmaAa + SigmaGuard) /
                 (2 * xc_math::sqrt(C1766 + 1.) * (C1763 + xc_math::sqrt(C1766 + 1.)) * C1758)) /
                xc_math::pow((xc_math::log(C1763 + xc_math::sqrt(C1766 + 1.)) * 0.02556 *
                                  xc_math::sqrt(sigmaAa + SigmaGuard) / C1758 +
                              0.000002 * C1767 * C1756 / C1755) +
                                 1.,
                             2) +
            0.) *
               C1777) -
          ((((xc_math::log(C1763 + xc_math::sqrt(C1766 + 1.)) * 0.02556 *
                  xc_math::sqrt(sigmaAa + SigmaGuard) / C1758 +
              0.000002 * C1767 * C1756 / C1755) +
             1.) *
                -0.000001 * C1760 -
            C1760 *
                ((0.00426 * C1766 - C1765 * C1766 * xc_math::exp(-1.6455307846 * C1766)) -
                 0.000001 * C1767) *
                0.000002 * C1756 / C1755) /
               xc_math::pow((xc_math::log(C1763 + xc_math::sqrt(C1766 + 1.)) * 0.02556 *
                                 xc_math::sqrt(sigmaAa + SigmaGuard) / C1758 +
                             0.000002 * C1767 * C1756 / C1755) +
                                1.,
                            2) +
           0.) *
              C1778) +
         (C1760 *
              ((0.00426 * C1766 - C1765 * C1766 * xc_math::exp(-1.6455307846 * C1766)) -
               0.000001 * C1767) *
              0.02556 * xc_math::sqrt(sigmaAa + SigmaGuard) /
              ((C1763 + xc_math::sqrt(C1766 + 1.)) * C1758 *
               xc_math::pow((xc_math::log(C1763 + xc_math::sqrt(C1766 + 1.)) * 0.02556 *
                                 xc_math::sqrt(sigmaAa + SigmaGuard) / C1758 +
                             0.000002 * C1767 * C1756 / C1755) +
                                1.,
                            2)) -
          0.) *
             C1776) -
        (C1760 *
             ((0.00426 * C1766 - C1765 * C1766 * xc_math::exp(-1.6455307846 * C1766)) -
              0.000001 * C1767) *
             xc_math::log(C1763 + xc_math::sqrt(C1766 + 1.)) * 0.02556 *
             xc_math::sqrt(sigmaAa + SigmaGuard) /
             (xc_math::pow(C1758, 2) *
              xc_math::pow((xc_math::log(C1763 + xc_math::sqrt(C1766 + 1.)) * 0.02556 *
                                xc_math::sqrt(sigmaAa + SigmaGuard) / C1758 +
                            0.000002 * C1767 * C1756 / C1755) +
                               1.,
                           2)) +
         0.) *
            C1774;

    const double C1781 = 1;
    const double C1782 = C1752 * xc_math::pow(C1749, C1752 - 1) * C1781;
    const double C1783 = C1752 * xc_math::pow(rhoB, C1752 - 1);
    const double C1784 = (-C1782 * xc_math::sqrt(sigmaBb + SigmaGuard)) / xc_math::pow(C1759, 2);
    const double C1785 = 2 * C1764 * C1784;
    const double C1786 = 3.72 * xc_math::pow(C1764, 2.72) * C1784;

    result.vrhoB =
        ((((0. - (((0.00426 * C1768 - C1765 * C1768 * xc_math::exp(-1.6455307846 * C1768)) -
                   0.000001 * C1769) /
                      ((xc_math::log(C1764 + xc_math::sqrt(C1768 + 1.)) * 0.02556 *
                            xc_math::sqrt(sigmaBb + SigmaGuard) / C1759 +
                        0.000002 * C1769 * C1756 / C1755) +
                       1.) +
                  0.9305257363491) *
                     C1783) -
           ((((xc_math::log(C1764 + xc_math::sqrt(C1768 + 1.)) * 0.02556 *
                   xc_math::sqrt(sigmaBb + SigmaGuard) / C1759 +
               0.000002 * C1769 * C1756 / C1755) +
              1.) *
                 C1761 *
                 (0.00426 - (C1765 * C1768 * -1.6455307846 * xc_math::exp(-1.6455307846 * C1768) +
                             C1765 * xc_math::exp(-1.6455307846 * C1768))) -
             C1761 *
                 ((0.00426 * C1768 - C1765 * C1768 * xc_math::exp(-1.6455307846 * C1768)) -
                  0.000001 * C1769) *
                 0.02556 * xc_math::sqrt(sigmaBb + SigmaGuard) /
                 (2 * xc_math::sqrt(C1768 + 1.) * (C1764 + xc_math::sqrt(C1768 + 1.)) * C1759)) /
                xc_math::pow((xc_math::log(C1764 + xc_math::sqrt(C1768 + 1.)) * 0.02556 *
                                  xc_math::sqrt(sigmaBb + SigmaGuard) / C1759 +
                              0.000002 * C1769 * C1756 / C1755) +
                                 1.,
                             2) +
            0.) *
               C1785) -
          ((((xc_math::log(C1764 + xc_math::sqrt(C1768 + 1.)) * 0.02556 *
                  xc_math::sqrt(sigmaBb + SigmaGuard) / C1759 +
              0.000002 * C1769 * C1756 / C1755) +
             1.) *
                -0.000001 * C1761 -
            C1761 *
                ((0.00426 * C1768 - C1765 * C1768 * xc_math::exp(-1.6455307846 * C1768)) -
                 0.000001 * C1769) *
                0.000002 * C1756 / C1755) /
               xc_math::pow((xc_math::log(C1764 + xc_math::sqrt(C1768 + 1.)) * 0.02556 *
                                 xc_math::sqrt(sigmaBb + SigmaGuard) / C1759 +
                             0.000002 * C1769 * C1756 / C1755) +
                                1.,
                            2) +
           0.) *
              C1786) +
         (C1761 *
              ((0.00426 * C1768 - C1765 * C1768 * xc_math::exp(-1.6455307846 * C1768)) -
               0.000001 * C1769) *
              0.02556 * xc_math::sqrt(sigmaBb + SigmaGuard) /
              ((C1764 + xc_math::sqrt(C1768 + 1.)) * C1759 *
               xc_math::pow((xc_math::log(C1764 + xc_math::sqrt(C1768 + 1.)) * 0.02556 *
                                 xc_math::sqrt(sigmaBb + SigmaGuard) / C1759 +
                             0.000002 * C1769 * C1756 / C1755) +
                                1.,
                            2)) -
          0.) *
             C1784) -
        (C1761 *
             ((0.00426 * C1768 - C1765 * C1768 * xc_math::exp(-1.6455307846 * C1768)) -
              0.000001 * C1769) *
             xc_math::log(C1764 + xc_math::sqrt(C1768 + 1.)) * 0.02556 *
             xc_math::sqrt(sigmaBb + SigmaGuard) /
             (xc_math::pow(C1759, 2) *
              xc_math::pow((xc_math::log(C1764 + xc_math::sqrt(C1768 + 1.)) * 0.02556 *
                                xc_math::sqrt(sigmaBb + SigmaGuard) / C1759 +
                            0.000002 * C1769 * C1756 / C1755) +
                               1.,
                           2)) +
         0.) *
            C1782;

    const double C1789 = 1 / (2 * xc_math::sqrt(sigmaAa + SigmaGuard) * C1758);
    const double C1790 = 2 * C1763 * C1789;
    const double C1791 = 3.72 * xc_math::pow(C1763, 2.72) * C1789;

    result.vsigmaAa =
        (((C1760 *
               ((0.00426 * C1766 - C1765 * C1766 * xc_math::exp(-1.6455307846 * C1766)) -
                0.000001 * C1767) *
               0.02556 * xc_math::log(C1763 + xc_math::sqrt(C1766 + 1.)) /
               (2 * xc_math::sqrt(sigmaAa + SigmaGuard) * C1758 *
                xc_math::pow((xc_math::log(C1763 + xc_math::sqrt(C1766 + 1.)) * 0.02556 *
                                  xc_math::sqrt(sigmaAa + SigmaGuard) / C1758 +
                              0.000002 * C1767 * C1756 / C1755) +
                                 1.,
                             2)) -
           0.) -
          ((((xc_math::log(C1763 + xc_math::sqrt(C1766 + 1.)) * 0.02556 *
                  xc_math::sqrt(sigmaAa + SigmaGuard) / C1758 +
              0.000002 * C1767 * C1756 / C1755) +
             1.) *
                C1760 *
                (0.00426 - (C1765 * C1766 * -1.6455307846 * xc_math::exp(-1.6455307846 * C1766) +
                            C1765 * xc_math::exp(-1.6455307846 * C1766))) -
            C1760 *
                ((0.00426 * C1766 - C1765 * C1766 * xc_math::exp(-1.6455307846 * C1766)) -
                 0.000001 * C1767) *
                0.02556 * xc_math::sqrt(sigmaAa + SigmaGuard) /
                (2 * xc_math::sqrt(C1766 + 1.) * (C1763 + xc_math::sqrt(C1766 + 1.)) * C1758)) /
               xc_math::pow((xc_math::log(C1763 + xc_math::sqrt(C1766 + 1.)) * 0.02556 *
                                 xc_math::sqrt(sigmaAa + SigmaGuard) / C1758 +
                             0.000002 * C1767 * C1756 / C1755) +
                                1.,
                            2) +
           0.) *
              C1790) -
         ((((xc_math::log(C1763 + xc_math::sqrt(C1766 + 1.)) * 0.02556 *
                 xc_math::sqrt(sigmaAa + SigmaGuard) / C1758 +
             0.000002 * C1767 * C1756 / C1755) +
            1.) *
               -0.000001 * C1760 -
           C1760 *
               ((0.00426 * C1766 - C1765 * C1766 * xc_math::exp(-1.6455307846 * C1766)) -
                0.000001 * C1767) *
               0.000002 * C1756 / C1755) /
              xc_math::pow((xc_math::log(C1763 + xc_math::sqrt(C1766 + 1.)) * 0.02556 *
                                xc_math::sqrt(sigmaAa + SigmaGuard) / C1758 +
                            0.000002 * C1767 * C1756 / C1755) +
                               1.,
                           2) +
          0.) *
             C1791) +
        (C1760 *
             ((0.00426 * C1766 - C1765 * C1766 * xc_math::exp(-1.6455307846 * C1766)) -
              0.000001 * C1767) *
             0.02556 * xc_math::sqrt(sigmaAa + SigmaGuard) /
             ((C1763 + xc_math::sqrt(C1766 + 1.)) * C1758 *
              xc_math::pow((xc_math::log(C1763 + xc_math::sqrt(C1766 + 1.)) * 0.02556 *
                                xc_math::sqrt(sigmaAa + SigmaGuard) / C1758 +
                            0.000002 * C1767 * C1756 / C1755) +
                               1.,
                           2)) -
         0.) *
            C1789;

    result.vsigmaAb = 0.;

    const double C1792 = 1 / (2 * xc_math::sqrt(sigmaBb + SigmaGuard) * C1759);
    const double C1793 = 2 * C1764 * C1792;
    const double C1794 = 3.72 * xc_math::pow(C1764, 2.72) * C1792;

    result.vsigmaBb =
        (((C1761 *
               ((0.00426 * C1768 - C1765 * C1768 * xc_math::exp(-1.6455307846 * C1768)) -
                0.000001 * C1769) *
               0.02556 * xc_math::log(C1764 + xc_math::sqrt(C1768 + 1.)) /
               (2 * xc_math::sqrt(sigmaBb + SigmaGuard) * C1759 *
                xc_math::pow((xc_math::log(C1764 + xc_math::sqrt(C1768 + 1.)) * 0.02556 *
                                  xc_math::sqrt(sigmaBb + SigmaGuard) / C1759 +
                              0.000002 * C1769 * C1756 / C1755) +
                                 1.,
                             2)) -
           0.) -
          ((((xc_math::log(C1764 + xc_math::sqrt(C1768 + 1.)) * 0.02556 *
                  xc_math::sqrt(sigmaBb + SigmaGuard) / C1759 +
              0.000002 * C1769 * C1756 / C1755) +
             1.) *
                C1761 *
                (0.00426 - (C1765 * C1768 * -1.6455307846 * xc_math::exp(-1.6455307846 * C1768) +
                            C1765 * xc_math::exp(-1.6455307846 * C1768))) -
            C1761 *
                ((0.00426 * C1768 - C1765 * C1768 * xc_math::exp(-1.6455307846 * C1768)) -
                 0.000001 * C1769) *
                0.02556 * xc_math::sqrt(sigmaBb + SigmaGuard) /
                (2 * xc_math::sqrt(C1768 + 1.) * (C1764 + xc_math::sqrt(C1768 + 1.)) * C1759)) /
               xc_math::pow((xc_math::log(C1764 + xc_math::sqrt(C1768 + 1.)) * 0.02556 *
                                 xc_math::sqrt(sigmaBb + SigmaGuard) / C1759 +
                             0.000002 * C1769 * C1756 / C1755) +
                                1.,
                            2) +
           0.) *
              C1793) -
         ((((xc_math::log(C1764 + xc_math::sqrt(C1768 + 1.)) * 0.02556 *
                 xc_math::sqrt(sigmaBb + SigmaGuard) / C1759 +
             0.000002 * C1769 * C1756 / C1755) +
            1.) *
               -0.000001 * C1761 -
           C1761 *
               ((0.00426 * C1768 - C1765 * C1768 * xc_math::exp(-1.6455307846 * C1768)) -
                0.000001 * C1769) *
               0.000002 * C1756 / C1755) /
              xc_math::pow((xc_math::log(C1764 + xc_math::sqrt(C1768 + 1.)) * 0.02556 *
                                xc_math::sqrt(sigmaBb + SigmaGuard) / C1759 +
                            0.000002 * C1769 * C1756 / C1755) +
                               1.,
                           2) +
          0.) *
             C1794) +
        (C1761 *
             ((0.00426 * C1768 - C1765 * C1768 * xc_math::exp(-1.6455307846 * C1768)) -
              0.000001 * C1769) *
             0.02556 * xc_math::sqrt(sigmaBb + SigmaGuard) /
             ((C1764 + xc_math::sqrt(C1768 + 1.)) * C1759 *
              xc_math::pow((xc_math::log(C1764 + xc_math::sqrt(C1768 + 1.)) * 0.02556 *
                                xc_math::sqrt(sigmaBb + SigmaGuard) / C1759 +
                            0.000002 * C1769 * C1756 / C1755) +
                               1.,
                           2)) -
         0.) *
            C1792;

    return result;
}

EXCGRID_HD void MPw91ExchangeSecondDerivatives(double rhoA,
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

    const double C46 = 4. * Pi;
    const double C47 = 36. * Pi;
    const double C48 = rhoA + 1e-16;
    const double C50 = -5. / 3.;
    const double C51 = 1. / 3.;
    const double C52 = 4. / 3.;
    const double C53 = xc_math::sqrt(sigmaAa);
    const double C55 = xc_math::pow(3., C52);
    const double C56 = xc_math::pow(C46, C51);
    const double C57 = xc_math::pow(C47, C50);
    const double C58 = xc_math::pow(C48, C52);
    const double C60 = xc_math::pow(rhoA, C52);
    const double C62 = 5. * C57;
    const double C63 = C53 / C58;
    const double C65 = 0.00426 - C62;
    const double C66 = xc_math::pow(C63, 2);
    const double C67 = xc_math::pow(C63, 3.72);
    const double C74 = 1;
    const double C75 = C52 * xc_math::pow(C48, C52 - 1) * C74;
    const double C76 = C52 * xc_math::pow(rhoA, C52 - 1);
    const double C77 = (-C75 * xc_math::sqrt(sigmaAa)) / xc_math::pow(C58, 2);
    const double C78 = 2 * C63 * C77;
    const double C79 = 3.72 * xc_math::pow(C63, 2.72) * C77;
    const double C92 = C52 * (C52 - 1) * xc_math::pow(C48, C52 - 2) * xc_math::pow(C74, 2);
    const double C93 = C52 * (C52 - 1) * xc_math::pow(rhoA, C52 - 2);
    const double C94 = C75 * C75 * xc_math::sqrt(sigmaAa) * 2 * C58 / xc_math::pow(C58, 4) -
                       C92 * xc_math::sqrt(sigmaAa) / xc_math::pow(C58, 2);
    const double C95 = 2 * xc_math::pow(C77, 2) + 2 * C63 * C94;
    const double C96 = 10.1184 * xc_math::pow(C63, 1.72) * xc_math::pow(C77, 2) +
                       3.72 * xc_math::pow(C63, 2.72) * C94;
    const double C97 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C98 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                       xc_math::pow((C97 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C99 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C100 = C60 * (0.00426 - (C99 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C101 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C102 = C60 * (C101 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C103 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C104 =
        ((C103 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C105 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 * C104 /
                        (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C106 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C107 = xc_math::pow((C106 + 0.000002 * C67 * C56 / C55) + 1., 2) * C58;
    const double C108 = C98 * C100 * 0.02556 * xc_math::sqrt(sigmaAa) -
                        C102 * (C105 + C107 / (2 * xc_math::sqrt(C66 + 1.)));
    const double C109 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C110 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                        xc_math::pow((C109 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C111 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C112 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C113 = ((C111 + 0.000002 * C67 * C56 / C55) + 1.) *
                        (0.00426 - (C112 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C114 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C115 = (C114 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa) /
                        (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C116 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C117 =
        C76 * (C113 - C115) / xc_math::pow((C116 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C118 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C119 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C120 = C60 * (0.00426 - (C119 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C121 = C120 * 0.02556 * xc_math::sqrt(sigmaAa) /
                        (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C122 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C123 = C65 * C66 * 2.7077715630662916 * xc_math::exp(-1.6455307846 * C66);
    const double C124 = C123 + C65 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C125 = C124 + C65 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C126 = ((C122 + 0.000002 * C67 * C56 / C55) + 1.) * C60 * C125;
    const double C127 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C128 = C60 * (0.00426 - (C127 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C129 = xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58 * C128 *
                        0.02556 * xc_math::sqrt(sigmaAa);
    const double C130 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C131 = C60 * (C130 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C132 = C131 * C58 * (xc_math::sqrt(C66 + 1.) + (C63 + xc_math::sqrt(C66 + 1.))) /
                        xc_math::sqrt(C66 + 1.);
    const double C133 =
        xc_math::pow(2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58, 2);
    const double C134 = xc_math::pow((C118 + 0.000002 * C67 * C56 / C55) + 1., 2) *
                        ((C121 - C126) - (2 * C129 - C132) / C133);
    const double C135 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C136 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C137 = C60 * (0.00426 - (C136 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C138 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C139 = C60 * (C138 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C140 =
        C139 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C141 = ((C135 + 0.000002 * C67 * C56 / C55) + 1.) * C137 - C140;
    const double C142 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C143 =
        ((C142 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C144 =
        C141 * C143 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C145 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C146 =
        C78 * (C134 - C144) / xc_math::pow((C145 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C147 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C148 = -0.000001 * C60 * 0.02556 * xc_math::sqrt(sigmaAa) /
                        (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C149 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C150 = C60 * (0.00426 - (C149 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C151 = xc_math::pow((C147 + 0.000002 * C67 * C56 / C55) + 1., 2) *
                        (C148 - C150 * 0.000002 * C56 / C55);
    const double C152 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C153 = ((C152 + 0.000002 * C67 * C56 / C55) + 1.) * -0.000001 * C60;
    const double C154 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C155 = C60 * (C154 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C156 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C157 =
        ((C156 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C158 = (C153 - C155) * C157 /
                        (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C159 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C160 =
        C79 * (C151 - C158) / xc_math::pow((C159 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C161 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C162 =
        xc_math::pow(C58, 2) * xc_math::pow((C161 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C163 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C164 = C60 * (C163 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C165 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C166 = C60 * (0.00426 - (C165 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C167 =
        C166 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C168 =
        C164 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.))) + C167;
    const double C169 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C170 = C60 * (C169 - 0.000001 * C67) *
                        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 *
                        xc_math::sqrt(sigmaAa);
    const double C171 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C172 =
        ((C171 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C173 = C170 * xc_math::pow(C58, 2) * C172 /
                        (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C174 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C175 =
        xc_math::pow(C58, 2) * xc_math::pow((C174 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C176 = (C77 * C108 / xc_math::pow(C110, 2) - ((C117 + C146) + C160)) -
                        C75 * (C162 * C168 - C173) / xc_math::pow(C175, 2);
    const double C177 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C178 = ((C177 + 0.000002 * C67 * C56 / C55) + 1.) * -0.000001 * C60;
    const double C179 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C180 = C60 * (C179 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C181 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C182 = ((C181 + 0.000002 * C67 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C183 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C184 = C55 * xc_math::pow((C183 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C185 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C186 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C187 = -0.000001 * ((C185 + 0.000002 * C67 * C56 / C55) + 1.) -
                        (C186 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C188 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C189 = C76 * C187 / xc_math::pow((C188 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C190 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C191 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C192 = C60 * (0.00426 - (C191 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C193 = -0.000001 * C60 * 0.02556 * xc_math::sqrt(sigmaAa) /
                        (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C194 = xc_math::pow((C190 + 0.000002 * C67 * C56 / C55) + 1., 2) *
                        (C192 * 0.000002 * C56 / C55 - C193);
    const double C195 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C196 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C197 = C60 * (0.00426 - (C196 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C198 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C199 = C60 * (C198 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C200 =
        C199 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C201 = ((C195 + 0.000002 * C67 * C56 / C55) + 1.) * C197 - C200;
    const double C202 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C203 = ((C202 + 0.000002 * C67 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C204 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C205 = C78 * (C194 - C201 * C203 / C55) /
                        xc_math::pow((C204 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C206 = C79 * (C178 - C180) * C182 / C184 - (C189 + C205);
    const double C207 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C208 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                        xc_math::pow((C207 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C209 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C210 = C60 * (C209 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C211 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C212 = ((C211 + 0.000002 * C67 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C213 = C210 * (C63 + xc_math::sqrt(C66 + 1.)) * C58 * C212 / C55;
    const double C214 = C208 * -0.000001 * C60 * 0.02556 * xc_math::sqrt(sigmaAa) - C213;
    const double C215 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C216 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                        xc_math::pow((C215 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C217 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C218 =
        xc_math::pow(C58, 2) * xc_math::pow((C217 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C219 =
        C60 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C220 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C221 = C60 * (C220 - 0.000001 * C67) *
                        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 *
                        xc_math::sqrt(sigmaAa);
    const double C222 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C223 = ((C222 + 0.000002 * C67 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C224 = C218 * -0.000001 * C219 - C221 * xc_math::pow(C58, 2) * C223 / C55;
    const double C225 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C226 =
        xc_math::pow(C58, 2) * xc_math::pow((C225 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C227 =
        (C206 + C77 * C214 / xc_math::pow(C216, 2)) - C75 * C224 / xc_math::pow(C226, 2);
    const double C228 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C229 = C76 * (C228 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C230 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C231 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                        xc_math::pow((C230 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C232 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C233 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C234 = C60 * (0.00426 - (C233 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C235 =
        C234 * 0.02556 * xc_math::sqrt(sigmaAa) / ((C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C236 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C237 = C60 * (C236 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C238 =
        xc_math::pow(2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58, 2);
    const double C239 = (-C237 * 2 * xc_math::sqrt(C66 + 1.) * C58) / C238;
    const double C240 = xc_math::pow((C232 + 0.000002 * C67 * C56 / C55) + 1., 2) * (C235 - C239);
    const double C241 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C242 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C243 = C60 * (0.00426 - (C242 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C244 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C245 = C60 * (C244 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C246 =
        C245 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C247 = ((C241 + 0.000002 * C67 * C56 / C55) + 1.) * C243 - C246;
    const double C248 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C249 =
        ((C248 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C250 = C240 - C247 * C249 / ((C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C251 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C252 = C78 * C250 / xc_math::pow((C251 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C253 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C254 = xc_math::pow((C253 + 0.000002 * C67 * C56 / C55) + 1., 2) * -0.000001 *
                        C60 * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C255 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C256 = ((C255 + 0.000002 * C67 * C56 / C55) + 1.) * -0.000001 * C60;
    const double C257 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C258 = C60 * (C257 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C259 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C260 =
        ((C259 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C261 = (C256 - C258) * C260 / ((C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C262 = C79 * (C254 / ((C63 + xc_math::sqrt(C66 + 1.)) * C58) - C261);
    const double C263 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C264 = C262 / xc_math::pow((C263 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C265 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C266 = C60 * (C265 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C267 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C268 =
        ((C267 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C269 =
        (C63 + xc_math::sqrt(C66 + 1.)) * C58 * C268 / ((C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C270 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C271 = C58 * xc_math::pow((C270 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C272 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C273 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                        xc_math::pow((C272 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C274 =
        ((C229 / C231 - C252) - C264) - C77 * C266 * (C269 + C271) / xc_math::pow(C273, 2);
    const double C275 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C276 =
        xc_math::pow(C58, 2) * xc_math::pow((C275 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C277 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C278 = C60 * (C277 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C279 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C280 = C60 * (C279 - 0.000001 * C67) *
                        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 *
                        xc_math::sqrt(sigmaAa);
    const double C281 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C282 =
        ((C281 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C283 =
        C280 * xc_math::pow(C58, 2) * C282 / ((C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C284 = C75 * (C276 * C278 / (C63 + xc_math::sqrt(C66 + 1.)) - C283);
    const double C285 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C286 =
        xc_math::pow(C58, 2) * xc_math::pow((C285 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C287 = (C176 * C78 + C227 * C79) + (C274 - C284 / xc_math::pow(C286, 2)) * C77;
    const double C288 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C289 = C60 * (C288 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C290 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C291 =
        -2 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C292 =
        (C63 + xc_math::sqrt(C66 + 1.)) * C58 * ((C290 + 0.000002 * C67 * C56 / C55) + 1.) * C291;
    const double C293 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C294 =
        (C63 + xc_math::sqrt(C66 + 1.)) * xc_math::pow((C293 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C295 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C296 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                        xc_math::pow((C295 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C297 =
        (-C77 * C289 * (C292 / xc_math::pow(C58, 2) + C294)) / xc_math::pow(C296, 2);
    const double C298 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C299 = (C298 - 0.000001 * C67) * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) *
                        0.02556 * xc_math::sqrt(sigmaAa);
    const double C300 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C301 =
        xc_math::pow(C58, 2) * xc_math::pow((C300 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C302 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C303 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C304 = C60 * (0.00426 - (C303 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C305 =
        C304 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C306 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C307 = C60 * (C306 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C308 = -C307 * 2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.));
    const double C309 =
        xc_math::pow(2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58, 2);
    const double C310 = xc_math::pow((C302 + 0.000002 * C67 * C56 / C55) + 1., 2) *
                        ((-C305) / xc_math::pow(C58, 2) - C308 / C309);
    const double C311 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C312 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C313 = C60 * (0.00426 - (C312 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C314 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C315 = C60 * (C314 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C316 =
        C315 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C317 = ((C311 + 0.000002 * C67 * C56 / C55) + 1.) * C313 - C316;
    const double C318 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C319 =
        -2 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C320 = C317 * ((C318 + 0.000002 * C67 * C56 / C55) + 1.) * C319;
    const double C321 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C322 = C78 * (C310 - C320 / xc_math::pow(C58, 2)) /
                        xc_math::pow((C321 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C323 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C324 =
        C60 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C325 = xc_math::pow((C323 + 0.000002 * C67 * C56 / C55) + 1., 2) * 0.000001 * C324;
    const double C326 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C327 = ((C326 + 0.000002 * C67 * C56 / C55) + 1.) * -0.000001 * C60;
    const double C328 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C329 = C60 * (C328 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C330 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C331 =
        -2 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C332 = (C327 - C329) * ((C330 + 0.000002 * C67 * C56 / C55) + 1.) * C331;
    const double C333 = C79 * (C325 / xc_math::pow(C58, 2) - C332 / xc_math::pow(C58, 2));
    const double C334 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C335 = C333 / xc_math::pow((C334 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C336 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C337 = C60 * (C336 - 0.000001 * C67) *
                        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 *
                        xc_math::sqrt(sigmaAa);
    const double C338 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C339 =
        -2 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C340 = xc_math::pow(C58, 2) * ((C338 + 0.000002 * C67 * C56 / C55) + 1.) * C339;
    const double C341 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C342 = C58 * xc_math::pow((C341 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C343 = -C75 * C337 * (C340 / xc_math::pow(C58, 2) + 2 * C342);
    const double C344 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C345 =
        xc_math::pow(C58, 2) * xc_math::pow((C344 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C346 = (C297 - ((C76 * C299 / C301 + C322) + C335)) - C343 / xc_math::pow(C345, 2);
    const double C347 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C348 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C349 = (C347 - 0.000001 * C67) / ((C348 + 0.000002 * C67 * C56 / C55) + 1.);
    const double C350 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C351 = C77 * (C350 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C352 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C353 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                        xc_math::pow((C352 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C354 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C355 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C356 = ((C354 + 0.000002 * C67 * C56 / C55) + 1.) *
                        (0.00426 - (C355 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C357 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C358 = (C357 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa) /
                        (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C359 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C360 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C361 = -0.000001 * ((C359 + 0.000002 * C67 * C56 / C55) + 1.) -
                        (C360 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C362 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C363 = (C78 * (C356 - C358) + C79 * C361) /
                        xc_math::pow((C362 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C364 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C365 = (C364 - 0.000001 * C67) * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) *
                        0.02556 * xc_math::sqrt(sigmaAa);
    const double C366 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C367 =
        xc_math::pow(C58, 2) * xc_math::pow((C366 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C368 = (C351 / C353 - C363) - C75 * C365 / C367;
    const double C369 = ((C287 + C346 * C75) - (C349 + 0.9305257363491) * C93) + C368 * C76;
    const double C370 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C371 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C372 = C60 * (0.00426 - (C371 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C373 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C374 = C60 * (C373 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C375 =
        C374 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C376 = ((C370 + 0.000002 * C67 * C56 / C55) + 1.) * C372 - C375;
    const double C377 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C378 = C376 / xc_math::pow((C377 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C379 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C380 = ((C379 + 0.000002 * C67 * C56 / C55) + 1.) * -0.000001 * C60;
    const double C381 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C382 = C60 * (C381 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C383 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C384 = (C380 - C382) / xc_math::pow((C383 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C385 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C386 = C60 * (C385 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C387 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C388 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                        xc_math::pow((C387 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C389 = ((C369 - (C378 + 0.) * C95) - (C384 + 0.) * C96) + (C386 / C388 - 0.) * C94;
    const double C390 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C391 = C60 * (C390 - 0.000001 * C67) *
                        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 *
                        xc_math::sqrt(sigmaAa);
    const double C392 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C393 =
        xc_math::pow(C58, 2) * xc_math::pow((C392 + 0.000002 * C67 * C56 / C55) + 1., 2);
    matrix.upper[0] = C389 - (C391 / C393 + 0.) * C92;

    matrix.upper[1] = 0;

    const double C86 = 1 / (2 * xc_math::sqrt(sigmaAa) * C58);
    const double C87 = 2 * C63 * C86;
    const double C88 = 3.72 * xc_math::pow(C63, 2.72) * C86;
    const double C394 =
        (-C75 * 2 * xc_math::sqrt(sigmaAa)) / xc_math::pow(2 * xc_math::sqrt(sigmaAa) * C58, 2);
    const double C395 = 2 * C86 * C77 + 2 * C63 * C394;
    const double C396 =
        10.1184 * xc_math::pow(C63, 1.72) * C86 * C77 + 3.72 * xc_math::pow(C63, 2.72) * C394;
    const double C397 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C398 =
        (C397 - 0.000001 * C67) * 0.02556 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.));
    const double C399 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C400 =
        xc_math::sqrt(sigmaAa) * C58 * xc_math::pow((C399 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C401 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C402 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C403 = ((C401 + 0.000002 * C67 * C56 / C55) + 1.) *
                        (0.00426 - (C402 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C404 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C405 = (C404 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa) /
                        (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C406 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C407 =
        C87 * (C403 - C405) / xc_math::pow((C406 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C408 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C409 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C410 = -0.000001 * ((C408 + 0.000002 * C67 * C56 / C55) + 1.) -
                        (C409 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C411 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C412 = C88 * C410 / xc_math::pow((C411 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C413 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C414 = C86 * (C413 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C415 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C416 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                        xc_math::pow((C415 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C417 = ((C398 / (2 * C400) - C407) - C412) + C414 / C416;
    const double C418 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C419 =
        xc_math::sqrt(sigmaAa) * C58 * xc_math::pow((C418 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C420 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C421 = 0.02556 * C60 * (C420 - 0.000001 * C67) /
                        (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)));
    const double C422 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C423 = C60 * (0.00426 - (C422 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C424 =
        C419 * (C421 + C423 * 0.02556 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)));
    const double C425 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C426 =
        C60 * (C425 - 0.000001 * C67) * 0.02556 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.));
    const double C427 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C428 =
        ((C427 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C429 = C426 * xc_math::sqrt(sigmaAa) * C58 * C428 /
                        (xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C430 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C431 =
        xc_math::sqrt(sigmaAa) * C58 * xc_math::pow((C430 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C432 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C433 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C434 = C60 * (0.00426 - (C433 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C435 = C434 * 0.02556 * xc_math::sqrt(sigmaAa) /
                        (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C436 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C437 = C65 * C66 * 2.7077715630662916 * xc_math::exp(-1.6455307846 * C66);
    const double C438 = C437 + C65 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C439 = C438 + C65 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C440 = ((C436 + 0.000002 * C67 * C56 / C55) + 1.) * C60 * C439;
    const double C441 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C442 = C60 * (0.00426 - (C441 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C443 = xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58 * C442 *
                        0.02556 * xc_math::sqrt(sigmaAa);
    const double C444 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C445 = C60 * (C444 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C446 = C445 * C58 * (xc_math::sqrt(C66 + 1.) + (C63 + xc_math::sqrt(C66 + 1.))) /
                        xc_math::sqrt(C66 + 1.);
    const double C447 =
        xc_math::pow(2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58, 2);
    const double C448 = xc_math::pow((C432 + 0.000002 * C67 * C56 / C55) + 1., 2) *
                        ((C435 - C440) - (2 * C443 - C446) / C447);
    const double C449 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C450 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C451 = C60 * (0.00426 - (C450 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C452 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C453 = C60 * (C452 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C454 =
        C453 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C455 = ((C449 + 0.000002 * C67 * C56 / C55) + 1.) * C451 - C454;
    const double C456 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C457 =
        ((C456 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C458 =
        C455 * C457 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C459 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C460 =
        C87 * (C448 - C458) / xc_math::pow((C459 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C461 = (2 * C424 - C429) / xc_math::pow(2 * C431, 2) - C460;
    const double C462 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C463 = -0.000001 * C60 * 0.02556 * xc_math::sqrt(sigmaAa) /
                        (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C464 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C465 = C60 * (0.00426 - (C464 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C466 = xc_math::pow((C462 + 0.000002 * C67 * C56 / C55) + 1., 2) *
                        (C463 - C465 * 0.000002 * C56 / C55);
    const double C467 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C468 = ((C467 + 0.000002 * C67 * C56 / C55) + 1.) * -0.000001 * C60;
    const double C469 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C470 = C60 * (C469 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C471 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C472 =
        ((C471 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C473 = (C468 - C470) * C472 /
                        (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C474 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C475 =
        C88 * (C466 - C473) / xc_math::pow((C474 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C476 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C477 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                        xc_math::pow((C476 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C478 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C479 = C60 * (0.00426 - (C478 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C480 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C481 = C60 * (C480 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C482 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C483 =
        ((C482 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C484 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 * C483 /
                        (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C485 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C486 = xc_math::pow((C485 + 0.000002 * C67 * C56 / C55) + 1., 2) * C58;
    const double C487 = C477 * C479 * 0.02556 * xc_math::sqrt(sigmaAa) -
                        C481 * (C484 + C486 / (2 * xc_math::sqrt(C66 + 1.)));
    const double C488 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C489 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                        xc_math::pow((C488 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C490 = ((C461 - C475) + C86 * C487 / xc_math::pow(C489, 2)) * C78;
    const double C491 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C492 =
        xc_math::sqrt(sigmaAa) * C58 * xc_math::pow((C491 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C493 =
        C492 * -0.000001 * C60 * 0.02556 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.));
    const double C494 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C495 =
        C60 * (C494 - 0.000001 * C67) * 0.02556 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.));
    const double C496 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C497 = ((C496 + 0.000002 * C67 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C498 = C495 * 2 * xc_math::sqrt(sigmaAa) * C58 * C497 / C55;
    const double C499 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C500 =
        xc_math::sqrt(sigmaAa) * C58 * xc_math::pow((C499 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C501 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C502 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C503 = C60 * (0.00426 - (C502 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C504 = -0.000001 * C60 * 0.02556 * xc_math::sqrt(sigmaAa) /
                        (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C505 = xc_math::pow((C501 + 0.000002 * C67 * C56 / C55) + 1., 2) *
                        (C503 * 0.000002 * C56 / C55 - C504);
    const double C506 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C507 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C508 = C60 * (0.00426 - (C507 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C509 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C510 = C60 * (C509 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C511 =
        C510 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C512 = ((C506 + 0.000002 * C67 * C56 / C55) + 1.) * C508 - C511;
    const double C513 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C514 = ((C513 + 0.000002 * C67 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C515 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C516 = C87 * (C505 - C512 * C514 / C55) /
                        xc_math::pow((C515 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C517 = (2 * C493 - C498) / xc_math::pow(2 * C500, 2) - C516;
    const double C518 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C519 = ((C518 + 0.000002 * C67 * C56 / C55) + 1.) * -0.000001 * C60;
    const double C520 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C521 = C60 * (C520 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C522 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C523 = ((C522 + 0.000002 * C67 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C524 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C525 = (-C88 * (C519 - C521) * C523 / C55) /
                        xc_math::pow((C524 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C526 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C527 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                        xc_math::pow((C526 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C528 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C529 = C60 * (C528 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C530 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C531 = ((C530 + 0.000002 * C67 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C532 = C529 * (C63 + xc_math::sqrt(C66 + 1.)) * C58 * C531 / C55;
    const double C533 = C527 * -0.000001 * C60 * 0.02556 * xc_math::sqrt(sigmaAa) - C532;
    const double C534 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C535 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                        xc_math::pow((C534 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C536 = ((C517 - C525) + C86 * C533 / xc_math::pow(C535, 2)) * C79;
    const double C537 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C538 =
        xc_math::sqrt(sigmaAa) * C58 * xc_math::pow((C537 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C539 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C540 = C538 * 0.02556 * C60 * (C539 - 0.000001 * C67);
    const double C541 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C542 =
        C60 * (C541 - 0.000001 * C67) * 0.02556 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.));
    const double C543 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C544 =
        ((C543 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C545 =
        C542 * 2 * xc_math::sqrt(sigmaAa) * C58 * C544 / ((C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C546 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C547 =
        xc_math::sqrt(sigmaAa) * C58 * xc_math::pow((C546 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C548 =
        (2 * C540 / (C63 + xc_math::sqrt(C66 + 1.)) - C545) / xc_math::pow(2 * C547, 2);
    const double C549 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C550 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C551 = C60 * (0.00426 - (C550 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C552 =
        C551 * 0.02556 * xc_math::sqrt(sigmaAa) / ((C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C553 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C554 = C60 * (C553 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C555 =
        xc_math::pow(2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58, 2);
    const double C556 = (-C554 * 2 * xc_math::sqrt(C66 + 1.) * C58) / C555;
    const double C557 = xc_math::pow((C549 + 0.000002 * C67 * C56 / C55) + 1., 2) * (C552 - C556);
    const double C558 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C559 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C560 = C60 * (0.00426 - (C559 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C561 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C562 = C60 * (C561 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C563 =
        C562 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C564 = ((C558 + 0.000002 * C67 * C56 / C55) + 1.) * C560 - C563;
    const double C565 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C566 =
        ((C565 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C567 = C557 - C564 * C566 / ((C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C568 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C569 = C87 * C567 / xc_math::pow((C568 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C570 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C571 = xc_math::pow((C570 + 0.000002 * C67 * C56 / C55) + 1., 2) * -0.000001 *
                        C60 * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C572 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C573 = ((C572 + 0.000002 * C67 * C56 / C55) + 1.) * -0.000001 * C60;
    const double C574 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C575 = C60 * (C574 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C576 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C577 =
        ((C576 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C578 = (C573 - C575) * C577 / ((C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C579 = C88 * (C571 / ((C63 + xc_math::sqrt(C66 + 1.)) * C58) - C578);
    const double C580 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C581 = C579 / xc_math::pow((C580 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C582 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C583 = C60 * (C582 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C584 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C585 =
        ((C584 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C586 =
        (C63 + xc_math::sqrt(C66 + 1.)) * C58 * C585 / ((C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C587 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C588 = C58 * xc_math::pow((C587 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C589 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C590 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                        xc_math::pow((C589 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C591 = ((C548 - C569) - C581) - C86 * C583 * (C586 + C588) / xc_math::pow(C590, 2);
    const double C592 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C593 =
        C60 * (C592 - 0.000001 * C67) * 0.02556 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.));
    const double C594 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C595 =
        -2 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C596 =
        xc_math::sqrt(sigmaAa) * C58 * ((C594 + 0.000002 * C67 * C56 / C55) + 1.) * C595;
    const double C597 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C598 =
        xc_math::sqrt(sigmaAa) * xc_math::pow((C597 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C599 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C600 =
        xc_math::sqrt(sigmaAa) * C58 * xc_math::pow((C599 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C601 =
        (-C593 * 2 * (C596 / xc_math::pow(C58, 2) + C598)) / xc_math::pow(2 * C600, 2);
    const double C602 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C603 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C604 = C60 * (0.00426 - (C603 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C605 =
        C604 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C606 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C607 = C60 * (C606 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C608 = -C607 * 2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.));
    const double C609 =
        xc_math::pow(2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58, 2);
    const double C610 = xc_math::pow((C602 + 0.000002 * C67 * C56 / C55) + 1., 2) *
                        ((-C605) / xc_math::pow(C58, 2) - C608 / C609);
    const double C611 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C612 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C613 = C60 * (0.00426 - (C612 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C614 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C615 = C60 * (C614 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C616 =
        C615 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C617 = ((C611 + 0.000002 * C67 * C56 / C55) + 1.) * C613 - C616;
    const double C618 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C619 =
        -2 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C620 = C617 * ((C618 + 0.000002 * C67 * C56 / C55) + 1.) * C619;
    const double C621 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C622 = C87 * (C610 - C620 / xc_math::pow(C58, 2)) /
                        xc_math::pow((C621 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C623 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C624 =
        C60 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C625 = xc_math::pow((C623 + 0.000002 * C67 * C56 / C55) + 1., 2) * 0.000001 * C624;
    const double C626 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C627 = ((C626 + 0.000002 * C67 * C56 / C55) + 1.) * -0.000001 * C60;
    const double C628 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C629 = C60 * (C628 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C630 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C631 =
        -2 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C632 = (C627 - C629) * ((C630 + 0.000002 * C67 * C56 / C55) + 1.) * C631;
    const double C633 = C88 * (C625 / xc_math::pow(C58, 2) - C632 / xc_math::pow(C58, 2));
    const double C634 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C635 = C633 / xc_math::pow((C634 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C636 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C637 = C60 * (C636 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C638 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C639 =
        -2 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C640 =
        (C63 + xc_math::sqrt(C66 + 1.)) * C58 * ((C638 + 0.000002 * C67 * C56 / C55) + 1.) * C639;
    const double C641 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C642 =
        (C63 + xc_math::sqrt(C66 + 1.)) * xc_math::pow((C641 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C643 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C644 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                        xc_math::pow((C643 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C645 = C86 * C637 * (C640 / xc_math::pow(C58, 2) + C642) / xc_math::pow(C644, 2);
    const double C646 =
        (((C417 * C76 + C490) + C536) + C591 * C77) + (((C601 - C622) - C635) - C645) * C75;
    const double C647 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C648 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C649 = C60 * (0.00426 - (C648 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C650 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C651 = C60 * (C650 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C652 =
        C651 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C653 = ((C647 + 0.000002 * C67 * C56 / C55) + 1.) * C649 - C652;
    const double C654 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C655 = C653 / xc_math::pow((C654 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C656 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C657 = ((C656 + 0.000002 * C67 * C56 / C55) + 1.) * -0.000001 * C60;
    const double C658 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C659 = C60 * (C658 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C660 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C661 = (C657 - C659) / xc_math::pow((C660 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C662 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C663 = C60 * (C662 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C664 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C665 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                        xc_math::pow((C664 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C666 =
        ((C646 - (C655 + 0.) * C395) - (C661 + 0.) * C396) + (C663 / C665 - 0.) * C394;
    matrix.upper[2] = C666;

    matrix.upper[3] = 0;

    matrix.upper[4] = 0;

    const double C49 = rhoB + 1e-16;
    const double C54 = xc_math::sqrt(sigmaBb);
    const double C59 = xc_math::pow(C49, C52);
    const double C61 = xc_math::pow(rhoB, C52);
    const double C64 = C54 / C59;
    const double C68 = xc_math::pow(C64, 2);
    const double C69 = xc_math::pow(C64, 3.72);
    const double C80 = 1;
    const double C81 = C52 * xc_math::pow(C49, C52 - 1) * C80;
    const double C82 = C52 * xc_math::pow(rhoB, C52 - 1);
    const double C83 = (-C81 * xc_math::sqrt(sigmaBb)) / xc_math::pow(C59, 2);
    const double C84 = 2 * C64 * C83;
    const double C85 = 3.72 * xc_math::pow(C64, 2.72) * C83;
    const double C667 = C52 * (C52 - 1) * xc_math::pow(C49, C52 - 2) * xc_math::pow(C80, 2);
    const double C668 = C52 * (C52 - 1) * xc_math::pow(rhoB, C52 - 2);
    const double C669 = C81 * C81 * xc_math::sqrt(sigmaBb) * 2 * C59 / xc_math::pow(C59, 4) -
                        C667 * xc_math::sqrt(sigmaBb) / xc_math::pow(C59, 2);
    const double C670 = 2 * xc_math::pow(C83, 2) + 2 * C64 * C669;
    const double C671 = 10.1184 * xc_math::pow(C64, 1.72) * xc_math::pow(C83, 2) +
                        3.72 * xc_math::pow(C64, 2.72) * C669;
    const double C672 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C673 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                        xc_math::pow((C672 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C674 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C675 = C61 * (0.00426 - (C674 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C676 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C677 = C61 * (C676 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C678 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C679 =
        ((C678 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C680 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 * C679 /
                        (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C681 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C682 = xc_math::pow((C681 + 0.000002 * C69 * C56 / C55) + 1., 2) * C59;
    const double C683 = C673 * C675 * 0.02556 * xc_math::sqrt(sigmaBb) -
                        C677 * (C680 + C682 / (2 * xc_math::sqrt(C68 + 1.)));
    const double C684 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C685 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                        xc_math::pow((C684 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C686 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C687 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C688 = ((C686 + 0.000002 * C69 * C56 / C55) + 1.) *
                        (0.00426 - (C687 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C689 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C690 = (C689 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb) /
                        (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C691 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C692 =
        C82 * (C688 - C690) / xc_math::pow((C691 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C693 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C694 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C695 = C61 * (0.00426 - (C694 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C696 = C695 * 0.02556 * xc_math::sqrt(sigmaBb) /
                        (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C697 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C698 = C65 * C68 * 2.7077715630662916 * xc_math::exp(-1.6455307846 * C68);
    const double C699 = C698 + C65 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C700 = C699 + C65 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C701 = ((C697 + 0.000002 * C69 * C56 / C55) + 1.) * C61 * C700;
    const double C702 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C703 = C61 * (0.00426 - (C702 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C704 = xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59 * C703 *
                        0.02556 * xc_math::sqrt(sigmaBb);
    const double C705 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C706 = C61 * (C705 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C707 = C706 * C59 * (xc_math::sqrt(C68 + 1.) + (C64 + xc_math::sqrt(C68 + 1.))) /
                        xc_math::sqrt(C68 + 1.);
    const double C708 =
        xc_math::pow(2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59, 2);
    const double C709 = xc_math::pow((C693 + 0.000002 * C69 * C56 / C55) + 1., 2) *
                        ((C696 - C701) - (2 * C704 - C707) / C708);
    const double C710 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C711 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C712 = C61 * (0.00426 - (C711 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C713 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C714 = C61 * (C713 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C715 =
        C714 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C716 = ((C710 + 0.000002 * C69 * C56 / C55) + 1.) * C712 - C715;
    const double C717 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C718 =
        ((C717 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C719 =
        C716 * C718 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C720 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C721 =
        C84 * (C709 - C719) / xc_math::pow((C720 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C722 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C723 = -0.000001 * C61 * 0.02556 * xc_math::sqrt(sigmaBb) /
                        (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C724 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C725 = C61 * (0.00426 - (C724 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C726 = xc_math::pow((C722 + 0.000002 * C69 * C56 / C55) + 1., 2) *
                        (C723 - C725 * 0.000002 * C56 / C55);
    const double C727 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C728 = ((C727 + 0.000002 * C69 * C56 / C55) + 1.) * -0.000001 * C61;
    const double C729 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C730 = C61 * (C729 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C731 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C732 =
        ((C731 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C733 = (C728 - C730) * C732 /
                        (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C734 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C735 =
        C85 * (C726 - C733) / xc_math::pow((C734 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C736 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C737 =
        xc_math::pow(C59, 2) * xc_math::pow((C736 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C738 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C739 = C61 * (C738 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C740 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C741 = C61 * (0.00426 - (C740 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C742 =
        C741 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C743 =
        C739 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.))) + C742;
    const double C744 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C745 = C61 * (C744 - 0.000001 * C69) *
                        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 *
                        xc_math::sqrt(sigmaBb);
    const double C746 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C747 =
        ((C746 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C748 = C745 * xc_math::pow(C59, 2) * C747 /
                        (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C749 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C750 =
        xc_math::pow(C59, 2) * xc_math::pow((C749 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C751 = (C83 * C683 / xc_math::pow(C685, 2) - ((C692 + C721) + C735)) -
                        C81 * (C737 * C743 - C748) / xc_math::pow(C750, 2);
    const double C752 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C753 = ((C752 + 0.000002 * C69 * C56 / C55) + 1.) * -0.000001 * C61;
    const double C754 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C755 = C61 * (C754 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C756 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C757 = ((C756 + 0.000002 * C69 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C758 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C759 = C55 * xc_math::pow((C758 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C760 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C761 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C762 = -0.000001 * ((C760 + 0.000002 * C69 * C56 / C55) + 1.) -
                        (C761 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C763 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C764 = C82 * C762 / xc_math::pow((C763 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C765 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C766 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C767 = C61 * (0.00426 - (C766 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C768 = -0.000001 * C61 * 0.02556 * xc_math::sqrt(sigmaBb) /
                        (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C769 = xc_math::pow((C765 + 0.000002 * C69 * C56 / C55) + 1., 2) *
                        (C767 * 0.000002 * C56 / C55 - C768);
    const double C770 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C771 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C772 = C61 * (0.00426 - (C771 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C773 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C774 = C61 * (C773 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C775 =
        C774 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C776 = ((C770 + 0.000002 * C69 * C56 / C55) + 1.) * C772 - C775;
    const double C777 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C778 = ((C777 + 0.000002 * C69 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C779 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C780 = C84 * (C769 - C776 * C778 / C55) /
                        xc_math::pow((C779 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C781 = C85 * (C753 - C755) * C757 / C759 - (C764 + C780);
    const double C782 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C783 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                        xc_math::pow((C782 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C784 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C785 = C61 * (C784 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C786 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C787 = ((C786 + 0.000002 * C69 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C788 = C785 * (C64 + xc_math::sqrt(C68 + 1.)) * C59 * C787 / C55;
    const double C789 = C783 * -0.000001 * C61 * 0.02556 * xc_math::sqrt(sigmaBb) - C788;
    const double C790 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C791 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                        xc_math::pow((C790 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C792 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C793 =
        xc_math::pow(C59, 2) * xc_math::pow((C792 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C794 =
        C61 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C795 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C796 = C61 * (C795 - 0.000001 * C69) *
                        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 *
                        xc_math::sqrt(sigmaBb);
    const double C797 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C798 = ((C797 + 0.000002 * C69 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C799 = C793 * -0.000001 * C794 - C796 * xc_math::pow(C59, 2) * C798 / C55;
    const double C800 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C801 =
        xc_math::pow(C59, 2) * xc_math::pow((C800 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C802 =
        (C781 + C83 * C789 / xc_math::pow(C791, 2)) - C81 * C799 / xc_math::pow(C801, 2);
    const double C803 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C804 = C82 * (C803 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C805 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C806 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                        xc_math::pow((C805 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C807 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C808 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C809 = C61 * (0.00426 - (C808 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C810 =
        C809 * 0.02556 * xc_math::sqrt(sigmaBb) / ((C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C811 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C812 = C61 * (C811 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C813 =
        xc_math::pow(2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59, 2);
    const double C814 = (-C812 * 2 * xc_math::sqrt(C68 + 1.) * C59) / C813;
    const double C815 = xc_math::pow((C807 + 0.000002 * C69 * C56 / C55) + 1., 2) * (C810 - C814);
    const double C816 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C817 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C818 = C61 * (0.00426 - (C817 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C819 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C820 = C61 * (C819 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C821 =
        C820 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C822 = ((C816 + 0.000002 * C69 * C56 / C55) + 1.) * C818 - C821;
    const double C823 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C824 =
        ((C823 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C825 = C815 - C822 * C824 / ((C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C826 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C827 = C84 * C825 / xc_math::pow((C826 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C828 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C829 = xc_math::pow((C828 + 0.000002 * C69 * C56 / C55) + 1., 2) * -0.000001 *
                        C61 * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C830 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C831 = ((C830 + 0.000002 * C69 * C56 / C55) + 1.) * -0.000001 * C61;
    const double C832 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C833 = C61 * (C832 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C834 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C835 =
        ((C834 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C836 = (C831 - C833) * C835 / ((C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C837 = C85 * (C829 / ((C64 + xc_math::sqrt(C68 + 1.)) * C59) - C836);
    const double C838 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C839 = C837 / xc_math::pow((C838 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C840 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C841 = C61 * (C840 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C842 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C843 =
        ((C842 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C844 =
        (C64 + xc_math::sqrt(C68 + 1.)) * C59 * C843 / ((C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C845 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C846 = C59 * xc_math::pow((C845 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C847 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C848 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                        xc_math::pow((C847 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C849 =
        ((C804 / C806 - C827) - C839) - C83 * C841 * (C844 + C846) / xc_math::pow(C848, 2);
    const double C850 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C851 =
        xc_math::pow(C59, 2) * xc_math::pow((C850 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C852 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C853 = C61 * (C852 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C854 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C855 = C61 * (C854 - 0.000001 * C69) *
                        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 *
                        xc_math::sqrt(sigmaBb);
    const double C856 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C857 =
        ((C856 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C858 =
        C855 * xc_math::pow(C59, 2) * C857 / ((C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C859 = C81 * (C851 * C853 / (C64 + xc_math::sqrt(C68 + 1.)) - C858);
    const double C860 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C861 =
        xc_math::pow(C59, 2) * xc_math::pow((C860 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C862 = (C751 * C84 + C802 * C85) + (C849 - C859 / xc_math::pow(C861, 2)) * C83;
    const double C863 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C864 = C61 * (C863 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C865 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C866 =
        -2 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C867 =
        (C64 + xc_math::sqrt(C68 + 1.)) * C59 * ((C865 + 0.000002 * C69 * C56 / C55) + 1.) * C866;
    const double C868 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C869 =
        (C64 + xc_math::sqrt(C68 + 1.)) * xc_math::pow((C868 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C870 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C871 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                        xc_math::pow((C870 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C872 =
        (-C83 * C864 * (C867 / xc_math::pow(C59, 2) + C869)) / xc_math::pow(C871, 2);
    const double C873 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C874 = (C873 - 0.000001 * C69) * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) *
                        0.02556 * xc_math::sqrt(sigmaBb);
    const double C875 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C876 =
        xc_math::pow(C59, 2) * xc_math::pow((C875 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C877 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C878 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C879 = C61 * (0.00426 - (C878 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C880 =
        C879 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C881 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C882 = C61 * (C881 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C883 = -C882 * 2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.));
    const double C884 =
        xc_math::pow(2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59, 2);
    const double C885 = xc_math::pow((C877 + 0.000002 * C69 * C56 / C55) + 1., 2) *
                        ((-C880) / xc_math::pow(C59, 2) - C883 / C884);
    const double C886 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C887 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C888 = C61 * (0.00426 - (C887 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C889 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C890 = C61 * (C889 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C891 =
        C890 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C892 = ((C886 + 0.000002 * C69 * C56 / C55) + 1.) * C888 - C891;
    const double C893 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C894 =
        -2 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C895 = C892 * ((C893 + 0.000002 * C69 * C56 / C55) + 1.) * C894;
    const double C896 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C897 = C84 * (C885 - C895 / xc_math::pow(C59, 2)) /
                        xc_math::pow((C896 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C898 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C899 =
        C61 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C900 = xc_math::pow((C898 + 0.000002 * C69 * C56 / C55) + 1., 2) * 0.000001 * C899;
    const double C901 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C902 = ((C901 + 0.000002 * C69 * C56 / C55) + 1.) * -0.000001 * C61;
    const double C903 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C904 = C61 * (C903 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C905 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C906 =
        -2 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C907 = (C902 - C904) * ((C905 + 0.000002 * C69 * C56 / C55) + 1.) * C906;
    const double C908 = C85 * (C900 / xc_math::pow(C59, 2) - C907 / xc_math::pow(C59, 2));
    const double C909 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C910 = C908 / xc_math::pow((C909 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C911 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C912 = C61 * (C911 - 0.000001 * C69) *
                        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 *
                        xc_math::sqrt(sigmaBb);
    const double C913 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C914 =
        -2 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C915 = xc_math::pow(C59, 2) * ((C913 + 0.000002 * C69 * C56 / C55) + 1.) * C914;
    const double C916 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C917 = C59 * xc_math::pow((C916 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C918 = -C81 * C912 * (C915 / xc_math::pow(C59, 2) + 2 * C917);
    const double C919 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C920 =
        xc_math::pow(C59, 2) * xc_math::pow((C919 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C921 = (C872 - ((C82 * C874 / C876 + C897) + C910)) - C918 / xc_math::pow(C920, 2);
    const double C922 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C923 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C924 = (C922 - 0.000001 * C69) / ((C923 + 0.000002 * C69 * C56 / C55) + 1.);
    const double C925 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C926 = C83 * (C925 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C927 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C928 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                        xc_math::pow((C927 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C929 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C930 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C931 = ((C929 + 0.000002 * C69 * C56 / C55) + 1.) *
                        (0.00426 - (C930 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C932 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C933 = (C932 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb) /
                        (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C934 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C935 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C936 = -0.000001 * ((C934 + 0.000002 * C69 * C56 / C55) + 1.) -
                        (C935 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C937 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C938 = (C84 * (C931 - C933) + C85 * C936) /
                        xc_math::pow((C937 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C939 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C940 = (C939 - 0.000001 * C69) * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) *
                        0.02556 * xc_math::sqrt(sigmaBb);
    const double C941 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C942 =
        xc_math::pow(C59, 2) * xc_math::pow((C941 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C943 = (C926 / C928 - C938) - C81 * C940 / C942;
    const double C944 = ((C862 + C921 * C81) - (C924 + 0.9305257363491) * C668) + C943 * C82;
    const double C945 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C946 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C947 = C61 * (0.00426 - (C946 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C948 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C949 = C61 * (C948 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C950 =
        C949 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C951 = ((C945 + 0.000002 * C69 * C56 / C55) + 1.) * C947 - C950;
    const double C952 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C953 = C951 / xc_math::pow((C952 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C954 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C955 = ((C954 + 0.000002 * C69 * C56 / C55) + 1.) * -0.000001 * C61;
    const double C956 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C957 = C61 * (C956 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C958 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C959 = (C955 - C957) / xc_math::pow((C958 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C960 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C961 = C61 * (C960 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C962 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C963 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                        xc_math::pow((C962 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C964 =
        ((C944 - (C953 + 0.) * C670) - (C959 + 0.) * C671) + (C961 / C963 - 0.) * C669;
    const double C965 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C966 = C61 * (C965 - 0.000001 * C69) *
                        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 *
                        xc_math::sqrt(sigmaBb);
    const double C967 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C968 =
        xc_math::pow(C59, 2) * xc_math::pow((C967 + 0.000002 * C69 * C56 / C55) + 1., 2);
    matrix.upper[5] = C964 - (C966 / C968 + 0.) * C667;

    matrix.upper[6] = 0;

    matrix.upper[7] = 0;

    const double C89 = 1 / (2 * xc_math::sqrt(sigmaBb) * C59);
    const double C90 = 2 * C64 * C89;
    const double C91 = 3.72 * xc_math::pow(C64, 2.72) * C89;
    const double C969 =
        (-C81 * 2 * xc_math::sqrt(sigmaBb)) / xc_math::pow(2 * xc_math::sqrt(sigmaBb) * C59, 2);
    const double C970 = 2 * C89 * C83 + 2 * C64 * C969;
    const double C971 =
        10.1184 * xc_math::pow(C64, 1.72) * C89 * C83 + 3.72 * xc_math::pow(C64, 2.72) * C969;
    const double C972 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C973 =
        (C972 - 0.000001 * C69) * 0.02556 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.));
    const double C974 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C975 =
        xc_math::sqrt(sigmaBb) * C59 * xc_math::pow((C974 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C976 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C977 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C978 = ((C976 + 0.000002 * C69 * C56 / C55) + 1.) *
                        (0.00426 - (C977 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C979 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C980 = (C979 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb) /
                        (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C981 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C982 =
        C90 * (C978 - C980) / xc_math::pow((C981 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C983 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C984 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C985 = -0.000001 * ((C983 + 0.000002 * C69 * C56 / C55) + 1.) -
                        (C984 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C986 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C987 = C91 * C985 / xc_math::pow((C986 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C988 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C989 = C89 * (C988 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C990 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C991 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                        xc_math::pow((C990 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C992 = ((C973 / (2 * C975) - C982) - C987) + C989 / C991;
    const double C993 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C994 =
        xc_math::sqrt(sigmaBb) * C59 * xc_math::pow((C993 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C995 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C996 = 0.02556 * C61 * (C995 - 0.000001 * C69) /
                        (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)));
    const double C997 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C998 = C61 * (0.00426 - (C997 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C999 =
        C994 * (C996 + C998 * 0.02556 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)));
    const double C1000 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1001 =
        C61 * (C1000 - 0.000001 * C69) * 0.02556 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.));
    const double C1002 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1003 =
        ((C1002 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C1004 = C1001 * xc_math::sqrt(sigmaBb) * C59 * C1003 /
                         (xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1005 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1006 =
        xc_math::sqrt(sigmaBb) * C59 * xc_math::pow((C1005 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1007 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1008 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1009 = C61 * (0.00426 - (C1008 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1010 = C1009 * 0.02556 * xc_math::sqrt(sigmaBb) /
                         (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1011 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1012 = C65 * C68 * 2.7077715630662916 * xc_math::exp(-1.6455307846 * C68);
    const double C1013 = C1012 + C65 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1014 = C1013 + C65 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1015 = ((C1011 + 0.000002 * C69 * C56 / C55) + 1.) * C61 * C1014;
    const double C1016 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1017 = C61 * (0.00426 - (C1016 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1018 = xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59 * C1017 *
                         0.02556 * xc_math::sqrt(sigmaBb);
    const double C1019 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1020 = C61 * (C1019 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1021 = C1020 * C59 * (xc_math::sqrt(C68 + 1.) + (C64 + xc_math::sqrt(C68 + 1.))) /
                         xc_math::sqrt(C68 + 1.);
    const double C1022 =
        xc_math::pow(2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59, 2);
    const double C1023 = xc_math::pow((C1007 + 0.000002 * C69 * C56 / C55) + 1., 2) *
                         ((C1010 - C1015) - (2 * C1018 - C1021) / C1022);
    const double C1024 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1025 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1026 = C61 * (0.00426 - (C1025 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1027 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1028 = C61 * (C1027 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1029 =
        C1028 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1030 = ((C1024 + 0.000002 * C69 * C56 / C55) + 1.) * C1026 - C1029;
    const double C1031 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1032 =
        ((C1031 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C1033 =
        C1030 * C1032 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1034 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1035 =
        C90 * (C1023 - C1033) / xc_math::pow((C1034 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C1036 = (2 * C999 - C1004) / xc_math::pow(2 * C1006, 2) - C1035;
    const double C1037 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1038 = -0.000001 * C61 * 0.02556 * xc_math::sqrt(sigmaBb) /
                         (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1039 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1040 = C61 * (0.00426 - (C1039 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1041 = xc_math::pow((C1037 + 0.000002 * C69 * C56 / C55) + 1., 2) *
                         (C1038 - C1040 * 0.000002 * C56 / C55);
    const double C1042 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1043 = ((C1042 + 0.000002 * C69 * C56 / C55) + 1.) * -0.000001 * C61;
    const double C1044 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1045 = C61 * (C1044 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C1046 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1047 =
        ((C1046 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C1048 = (C1043 - C1045) * C1047 /
                         (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1049 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1050 =
        C91 * (C1041 - C1048) / xc_math::pow((C1049 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C1051 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1052 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                         xc_math::pow((C1051 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1053 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1054 = C61 * (0.00426 - (C1053 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1055 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1056 = C61 * (C1055 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1057 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1058 =
        ((C1057 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C1059 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 * C1058 /
                         (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1060 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1061 = xc_math::pow((C1060 + 0.000002 * C69 * C56 / C55) + 1., 2) * C59;
    const double C1062 = C1052 * C1054 * 0.02556 * xc_math::sqrt(sigmaBb) -
                         C1056 * (C1059 + C1061 / (2 * xc_math::sqrt(C68 + 1.)));
    const double C1063 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1064 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                         xc_math::pow((C1063 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1065 = ((C1036 - C1050) + C89 * C1062 / xc_math::pow(C1064, 2)) * C84;
    const double C1066 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1067 =
        xc_math::sqrt(sigmaBb) * C59 * xc_math::pow((C1066 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1068 =
        C1067 * -0.000001 * C61 * 0.02556 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.));
    const double C1069 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1070 =
        C61 * (C1069 - 0.000001 * C69) * 0.02556 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.));
    const double C1071 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1072 = ((C1071 + 0.000002 * C69 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C1073 = C1070 * 2 * xc_math::sqrt(sigmaBb) * C59 * C1072 / C55;
    const double C1074 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1075 =
        xc_math::sqrt(sigmaBb) * C59 * xc_math::pow((C1074 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1076 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1077 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1078 = C61 * (0.00426 - (C1077 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1079 = -0.000001 * C61 * 0.02556 * xc_math::sqrt(sigmaBb) /
                         (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1080 = xc_math::pow((C1076 + 0.000002 * C69 * C56 / C55) + 1., 2) *
                         (C1078 * 0.000002 * C56 / C55 - C1079);
    const double C1081 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1082 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1083 = C61 * (0.00426 - (C1082 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1084 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1085 = C61 * (C1084 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1086 =
        C1085 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1087 = ((C1081 + 0.000002 * C69 * C56 / C55) + 1.) * C1083 - C1086;
    const double C1088 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1089 = ((C1088 + 0.000002 * C69 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C1090 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1091 = C90 * (C1080 - C1087 * C1089 / C55) /
                         xc_math::pow((C1090 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C1092 = (2 * C1068 - C1073) / xc_math::pow(2 * C1075, 2) - C1091;
    const double C1093 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1094 = ((C1093 + 0.000002 * C69 * C56 / C55) + 1.) * -0.000001 * C61;
    const double C1095 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1096 = C61 * (C1095 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C1097 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1098 = ((C1097 + 0.000002 * C69 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C1099 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1100 = (-C91 * (C1094 - C1096) * C1098 / C55) /
                         xc_math::pow((C1099 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C1101 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1102 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                         xc_math::pow((C1101 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1103 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1104 = C61 * (C1103 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1105 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1106 = ((C1105 + 0.000002 * C69 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C1107 = C1104 * (C64 + xc_math::sqrt(C68 + 1.)) * C59 * C1106 / C55;
    const double C1108 = C1102 * -0.000001 * C61 * 0.02556 * xc_math::sqrt(sigmaBb) - C1107;
    const double C1109 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1110 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                         xc_math::pow((C1109 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1111 = ((C1092 - C1100) + C89 * C1108 / xc_math::pow(C1110, 2)) * C85;
    const double C1112 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1113 =
        xc_math::sqrt(sigmaBb) * C59 * xc_math::pow((C1112 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1114 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1115 = C1113 * 0.02556 * C61 * (C1114 - 0.000001 * C69);
    const double C1116 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1117 =
        C61 * (C1116 - 0.000001 * C69) * 0.02556 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.));
    const double C1118 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1119 =
        ((C1118 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C1120 =
        C1117 * 2 * xc_math::sqrt(sigmaBb) * C59 * C1119 / ((C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1121 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1122 =
        xc_math::sqrt(sigmaBb) * C59 * xc_math::pow((C1121 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1123 =
        (2 * C1115 / (C64 + xc_math::sqrt(C68 + 1.)) - C1120) / xc_math::pow(2 * C1122, 2);
    const double C1124 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1125 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1126 = C61 * (0.00426 - (C1125 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1127 =
        C1126 * 0.02556 * xc_math::sqrt(sigmaBb) / ((C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1128 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1129 = C61 * (C1128 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1130 =
        xc_math::pow(2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59, 2);
    const double C1131 = (-C1129 * 2 * xc_math::sqrt(C68 + 1.) * C59) / C1130;
    const double C1132 =
        xc_math::pow((C1124 + 0.000002 * C69 * C56 / C55) + 1., 2) * (C1127 - C1131);
    const double C1133 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1134 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1135 = C61 * (0.00426 - (C1134 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1136 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1137 = C61 * (C1136 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1138 =
        C1137 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1139 = ((C1133 + 0.000002 * C69 * C56 / C55) + 1.) * C1135 - C1138;
    const double C1140 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1141 =
        ((C1140 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C1142 = C1132 - C1139 * C1141 / ((C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1143 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1144 = C90 * C1142 / xc_math::pow((C1143 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C1145 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1146 = xc_math::pow((C1145 + 0.000002 * C69 * C56 / C55) + 1., 2) * -0.000001 *
                         C61 * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1147 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1148 = ((C1147 + 0.000002 * C69 * C56 / C55) + 1.) * -0.000001 * C61;
    const double C1149 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1150 = C61 * (C1149 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C1151 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1152 =
        ((C1151 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C1153 = (C1148 - C1150) * C1152 / ((C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1154 = C91 * (C1146 / ((C64 + xc_math::sqrt(C68 + 1.)) * C59) - C1153);
    const double C1155 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1156 = C1154 / xc_math::pow((C1155 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C1157 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1158 = C61 * (C1157 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1159 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1160 =
        ((C1159 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C1161 =
        (C64 + xc_math::sqrt(C68 + 1.)) * C59 * C1160 / ((C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1162 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1163 = C59 * xc_math::pow((C1162 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1164 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1165 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                         xc_math::pow((C1164 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1166 =
        ((C1123 - C1144) - C1156) - C89 * C1158 * (C1161 + C1163) / xc_math::pow(C1165, 2);
    const double C1167 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1168 =
        C61 * (C1167 - 0.000001 * C69) * 0.02556 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.));
    const double C1169 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1170 =
        -2 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1171 =
        xc_math::sqrt(sigmaBb) * C59 * ((C1169 + 0.000002 * C69 * C56 / C55) + 1.) * C1170;
    const double C1172 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1173 =
        xc_math::sqrt(sigmaBb) * xc_math::pow((C1172 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1174 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1175 =
        xc_math::sqrt(sigmaBb) * C59 * xc_math::pow((C1174 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1176 =
        (-C1168 * 2 * (C1171 / xc_math::pow(C59, 2) + C1173)) / xc_math::pow(2 * C1175, 2);
    const double C1177 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1178 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1179 = C61 * (0.00426 - (C1178 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1180 =
        C1179 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1181 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1182 = C61 * (C1181 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1183 = -C1182 * 2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.));
    const double C1184 =
        xc_math::pow(2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59, 2);
    const double C1185 = xc_math::pow((C1177 + 0.000002 * C69 * C56 / C55) + 1., 2) *
                         ((-C1180) / xc_math::pow(C59, 2) - C1183 / C1184);
    const double C1186 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1187 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1188 = C61 * (0.00426 - (C1187 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1189 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1190 = C61 * (C1189 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1191 =
        C1190 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1192 = ((C1186 + 0.000002 * C69 * C56 / C55) + 1.) * C1188 - C1191;
    const double C1193 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1194 =
        -2 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1195 = C1192 * ((C1193 + 0.000002 * C69 * C56 / C55) + 1.) * C1194;
    const double C1196 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1197 = C90 * (C1185 - C1195 / xc_math::pow(C59, 2)) /
                         xc_math::pow((C1196 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C1198 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1199 =
        C61 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1200 =
        xc_math::pow((C1198 + 0.000002 * C69 * C56 / C55) + 1., 2) * 0.000001 * C1199;
    const double C1201 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1202 = ((C1201 + 0.000002 * C69 * C56 / C55) + 1.) * -0.000001 * C61;
    const double C1203 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1204 = C61 * (C1203 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C1205 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1206 =
        -2 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1207 = (C1202 - C1204) * ((C1205 + 0.000002 * C69 * C56 / C55) + 1.) * C1206;
    const double C1208 = C91 * (C1200 / xc_math::pow(C59, 2) - C1207 / xc_math::pow(C59, 2));
    const double C1209 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1210 = C1208 / xc_math::pow((C1209 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C1211 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1212 = C61 * (C1211 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1213 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1214 =
        -2 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1215 =
        (C64 + xc_math::sqrt(C68 + 1.)) * C59 * ((C1213 + 0.000002 * C69 * C56 / C55) + 1.) * C1214;
    const double C1216 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1217 = (C64 + xc_math::sqrt(C68 + 1.)) *
                         xc_math::pow((C1216 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1218 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1219 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                         xc_math::pow((C1218 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1220 =
        C89 * C1212 * (C1215 / xc_math::pow(C59, 2) + C1217) / xc_math::pow(C1219, 2);
    const double C1221 =
        (((C992 * C82 + C1065) + C1111) + C1166 * C83) + (((C1176 - C1197) - C1210) - C1220) * C81;
    const double C1222 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1223 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1224 = C61 * (0.00426 - (C1223 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1225 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1226 = C61 * (C1225 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1227 =
        C1226 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1228 = ((C1222 + 0.000002 * C69 * C56 / C55) + 1.) * C1224 - C1227;
    const double C1229 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1230 = C1228 / xc_math::pow((C1229 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1231 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1232 = ((C1231 + 0.000002 * C69 * C56 / C55) + 1.) * -0.000001 * C61;
    const double C1233 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1234 = C61 * (C1233 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C1235 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1236 =
        (C1232 - C1234) / xc_math::pow((C1235 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1237 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1238 = C61 * (C1237 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1239 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1240 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                         xc_math::pow((C1239 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1241 =
        ((C1221 - (C1230 + 0.) * C970) - (C1236 + 0.) * C971) + (C1238 / C1240 - 0.) * C969;
    matrix.upper[8] = C1241;

    const double C1242 =
        (-C58 / xc_math::sqrt(sigmaAa)) / xc_math::pow(2 * xc_math::sqrt(sigmaAa) * C58, 2);
    const double C1243 = 2 * xc_math::pow(C86, 2) + 2 * C63 * C1242;
    const double C1244 = 10.1184 * xc_math::pow(C63, 1.72) * xc_math::pow(C86, 2) +
                         3.72 * xc_math::pow(C63, 2.72) * C1242;
    const double C1245 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1246 =
        C60 * (C1245 - 0.000001 * C67) * 0.02556 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.));
    const double C1247 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1248 = ((C1247 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 *
                         xc_math::log(C63 + xc_math::sqrt(C66 + 1.));
    const double C1249 = xc_math::sqrt(sigmaAa) * C58 * C1248 / (2 * xc_math::sqrt(sigmaAa) * C58);
    const double C1250 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1251 = xc_math::pow((C1250 + 0.000002 * C67 * C56 / C55) + 1., 2) * C58;
    const double C1252 = -C1246 * 2 * (C1249 + C1251 / (2 * xc_math::sqrt(sigmaAa)));
    const double C1253 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1254 =
        xc_math::sqrt(sigmaAa) * C58 * xc_math::pow((C1253 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C1255 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1256 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C1257 = C60 * (0.00426 - (C1256 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C1258 = C1257 * 0.02556 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) /
                         (2 * xc_math::sqrt(sigmaAa) * C58);
    const double C1259 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1260 = xc_math::sqrt(sigmaAa) * 2 * xc_math::sqrt(C66 + 1.) *
                         (C63 + xc_math::sqrt(C66 + 1.)) * C58;
    const double C1261 = 0.02556 * C60 * (C1259 - 0.000001 * C67) / (2 * C1260);
    const double C1262 =
        xc_math::pow((C1255 + 0.000002 * C67 * C56 / C55) + 1., 2) * (C1258 - C1261);
    const double C1263 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1264 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C1265 = C60 * (0.00426 - (C1264 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C1266 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1267 = C60 * (C1266 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C1268 =
        C1267 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C1269 = ((C1263 + 0.000002 * C67 * C56 / C55) + 1.) * C1265 - C1268;
    const double C1270 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1271 = ((C1270 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 *
                         xc_math::log(C63 + xc_math::sqrt(C66 + 1.));
    const double C1272 = C1262 - C1269 * C1271 / (2 * xc_math::sqrt(sigmaAa) * C58);
    const double C1273 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1274 = C87 * C1272 / xc_math::pow((C1273 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C1275 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1276 = xc_math::pow((C1275 + 0.000002 * C67 * C56 / C55) + 1., 2) * -0.000001 *
                         C60 * 0.02556 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.));
    const double C1277 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1278 = ((C1277 + 0.000002 * C67 * C56 / C55) + 1.) * -0.000001 * C60;
    const double C1279 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1280 = C60 * (C1279 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C1281 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1282 = ((C1281 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 *
                         xc_math::log(C63 + xc_math::sqrt(C66 + 1.));
    const double C1283 = (C1278 - C1280) * C1282 / (2 * xc_math::sqrt(sigmaAa) * C58);
    const double C1284 = C88 * (C1276 / (2 * xc_math::sqrt(sigmaAa) * C58) - C1283);
    const double C1285 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1286 = C1284 / xc_math::pow((C1285 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C1287 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1288 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                         xc_math::pow((C1287 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C1289 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1290 = C1288 * 0.02556 * C60 * (C1289 - 0.000001 * C67);
    const double C1291 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1292 = C60 * (C1291 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C1293 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1294 = ((C1293 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 *
                         xc_math::log(C63 + xc_math::sqrt(C66 + 1.));
    const double C1295 =
        C1292 * (C63 + xc_math::sqrt(C66 + 1.)) * C58 * C1294 / (2 * xc_math::sqrt(sigmaAa) * C58);
    const double C1296 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1297 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                         xc_math::pow((C1296 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C1298 =
        C86 * (C1290 / (2 * xc_math::sqrt(sigmaAa)) - C1295) / xc_math::pow(C1297, 2);
    const double C1299 = ((C1252 / xc_math::pow(2 * C1254, 2) - C1274) - C1286) + C1298;
    const double C1300 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1301 =
        xc_math::sqrt(sigmaAa) * C58 * xc_math::pow((C1300 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C1302 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1303 = 0.02556 * C60 * (C1302 - 0.000001 * C67) /
                         (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)));
    const double C1304 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C1305 = C60 * (0.00426 - (C1304 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C1306 =
        C1301 * (C1303 + C1305 * 0.02556 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.)));
    const double C1307 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1308 =
        C60 * (C1307 - 0.000001 * C67) * 0.02556 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.));
    const double C1309 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1310 =
        ((C1309 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C1311 = C1308 * xc_math::sqrt(sigmaAa) * C58 * C1310 /
                         (xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C1312 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1313 =
        xc_math::sqrt(sigmaAa) * C58 * xc_math::pow((C1312 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C1314 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1315 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C1316 = C60 * (0.00426 - (C1315 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C1317 = C1316 * 0.02556 * xc_math::sqrt(sigmaAa) /
                         (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C1318 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1319 = C65 * C66 * 2.7077715630662916 * xc_math::exp(-1.6455307846 * C66);
    const double C1320 = C1319 + C65 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C1321 = C1320 + C65 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C1322 = ((C1318 + 0.000002 * C67 * C56 / C55) + 1.) * C60 * C1321;
    const double C1323 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C1324 = C60 * (0.00426 - (C1323 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C1325 = xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58 * C1324 *
                         0.02556 * xc_math::sqrt(sigmaAa);
    const double C1326 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1327 = C60 * (C1326 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C1328 = C1327 * C58 * (xc_math::sqrt(C66 + 1.) + (C63 + xc_math::sqrt(C66 + 1.))) /
                         xc_math::sqrt(C66 + 1.);
    const double C1329 =
        xc_math::pow(2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58, 2);
    const double C1330 = xc_math::pow((C1314 + 0.000002 * C67 * C56 / C55) + 1., 2) *
                         ((C1317 - C1322) - (2 * C1325 - C1328) / C1329);
    const double C1331 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1332 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C1333 = C60 * (0.00426 - (C1332 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C1334 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1335 = C60 * (C1334 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C1336 =
        C1335 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C1337 = ((C1331 + 0.000002 * C67 * C56 / C55) + 1.) * C1333 - C1336;
    const double C1338 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1339 =
        ((C1338 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C1340 =
        C1337 * C1339 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C1341 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1342 =
        C87 * (C1330 - C1340) / xc_math::pow((C1341 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C1343 = (2 * C1306 - C1311) / xc_math::pow(2 * C1313, 2) - C1342;
    const double C1344 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1345 = -0.000001 * C60 * 0.02556 * xc_math::sqrt(sigmaAa) /
                         (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C1346 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C1347 = C60 * (0.00426 - (C1346 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C1348 = xc_math::pow((C1344 + 0.000002 * C67 * C56 / C55) + 1., 2) *
                         (C1345 - C1347 * 0.000002 * C56 / C55);
    const double C1349 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1350 = ((C1349 + 0.000002 * C67 * C56 / C55) + 1.) * -0.000001 * C60;
    const double C1351 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1352 = C60 * (C1351 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C1353 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1354 =
        ((C1353 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C1355 = (C1350 - C1352) * C1354 /
                         (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C1356 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1357 =
        C88 * (C1348 - C1355) / xc_math::pow((C1356 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C1358 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1359 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                         xc_math::pow((C1358 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C1360 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C1361 = C60 * (0.00426 - (C1360 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C1362 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1363 = C60 * (C1362 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C1364 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1365 =
        ((C1364 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C1366 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 * C1365 /
                         (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C1367 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1368 = xc_math::pow((C1367 + 0.000002 * C67 * C56 / C55) + 1., 2) * C58;
    const double C1369 = C1359 * C1361 * 0.02556 * xc_math::sqrt(sigmaAa) -
                         C1363 * (C1366 + C1368 / (2 * xc_math::sqrt(C66 + 1.)));
    const double C1370 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1371 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                         xc_math::pow((C1370 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C1372 = ((C1343 - C1357) + C86 * C1369 / xc_math::pow(C1371, 2)) * C87;
    const double C1373 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1374 =
        xc_math::sqrt(sigmaAa) * C58 * xc_math::pow((C1373 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C1375 =
        C1374 * -0.000001 * C60 * 0.02556 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.));
    const double C1376 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1377 =
        C60 * (C1376 - 0.000001 * C67) * 0.02556 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.));
    const double C1378 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1379 = ((C1378 + 0.000002 * C67 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C1380 = C1377 * 2 * xc_math::sqrt(sigmaAa) * C58 * C1379 / C55;
    const double C1381 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1382 =
        xc_math::sqrt(sigmaAa) * C58 * xc_math::pow((C1381 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C1383 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1384 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C1385 = C60 * (0.00426 - (C1384 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C1386 = -0.000001 * C60 * 0.02556 * xc_math::sqrt(sigmaAa) /
                         (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C1387 = xc_math::pow((C1383 + 0.000002 * C67 * C56 / C55) + 1., 2) *
                         (C1385 * 0.000002 * C56 / C55 - C1386);
    const double C1388 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1389 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C1390 = C60 * (0.00426 - (C1389 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C1391 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1392 = C60 * (C1391 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C1393 =
        C1392 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C1394 = ((C1388 + 0.000002 * C67 * C56 / C55) + 1.) * C1390 - C1393;
    const double C1395 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1396 = ((C1395 + 0.000002 * C67 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C1397 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1398 = C87 * (C1387 - C1394 * C1396 / C55) /
                         xc_math::pow((C1397 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C1399 = (2 * C1375 - C1380) / xc_math::pow(2 * C1382, 2) - C1398;
    const double C1400 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1401 = ((C1400 + 0.000002 * C67 * C56 / C55) + 1.) * -0.000001 * C60;
    const double C1402 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1403 = C60 * (C1402 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C1404 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1405 = ((C1404 + 0.000002 * C67 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C1406 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1407 = (-C88 * (C1401 - C1403) * C1405 / C55) /
                         xc_math::pow((C1406 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C1408 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1409 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                         xc_math::pow((C1408 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C1410 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1411 = C60 * (C1410 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C1412 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1413 = ((C1412 + 0.000002 * C67 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C1414 = C1411 * (C63 + xc_math::sqrt(C66 + 1.)) * C58 * C1413 / C55;
    const double C1415 = C1409 * -0.000001 * C60 * 0.02556 * xc_math::sqrt(sigmaAa) - C1414;
    const double C1416 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1417 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                         xc_math::pow((C1416 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C1418 = ((C1399 - C1407) + C86 * C1415 / xc_math::pow(C1417, 2)) * C88;
    const double C1419 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1420 =
        xc_math::sqrt(sigmaAa) * C58 * xc_math::pow((C1419 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C1421 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1422 = C1420 * 0.02556 * C60 * (C1421 - 0.000001 * C67);
    const double C1423 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1424 =
        C60 * (C1423 - 0.000001 * C67) * 0.02556 * xc_math::log(C63 + xc_math::sqrt(C66 + 1.));
    const double C1425 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1426 =
        ((C1425 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C1427 =
        C1424 * 2 * xc_math::sqrt(sigmaAa) * C58 * C1426 / ((C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C1428 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1429 =
        xc_math::sqrt(sigmaAa) * C58 * xc_math::pow((C1428 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C1430 =
        (2 * C1422 / (C63 + xc_math::sqrt(C66 + 1.)) - C1427) / xc_math::pow(2 * C1429, 2);
    const double C1431 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1432 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C1433 = C60 * (0.00426 - (C1432 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C1434 =
        C1433 * 0.02556 * xc_math::sqrt(sigmaAa) / ((C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C1435 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1436 = C60 * (C1435 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C1437 =
        xc_math::pow(2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58, 2);
    const double C1438 = (-C1436 * 2 * xc_math::sqrt(C66 + 1.) * C58) / C1437;
    const double C1439 =
        xc_math::pow((C1431 + 0.000002 * C67 * C56 / C55) + 1., 2) * (C1434 - C1438);
    const double C1440 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1441 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C1442 = C60 * (0.00426 - (C1441 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C1443 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1444 = C60 * (C1443 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C1445 =
        C1444 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C1446 = ((C1440 + 0.000002 * C67 * C56 / C55) + 1.) * C1442 - C1445;
    const double C1447 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1448 =
        ((C1447 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C1449 = C1439 - C1446 * C1448 / ((C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C1450 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1451 = C87 * C1449 / xc_math::pow((C1450 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C1452 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1453 = xc_math::pow((C1452 + 0.000002 * C67 * C56 / C55) + 1., 2) * -0.000001 *
                         C60 * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C1454 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1455 = ((C1454 + 0.000002 * C67 * C56 / C55) + 1.) * -0.000001 * C60;
    const double C1456 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1457 = C60 * (C1456 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C1458 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1459 =
        ((C1458 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C1460 = (C1455 - C1457) * C1459 / ((C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C1461 = C88 * (C1453 / ((C63 + xc_math::sqrt(C66 + 1.)) * C58) - C1460);
    const double C1462 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1463 = C1461 / xc_math::pow((C1462 + 0.000002 * C67 * C56 / C55) + 1., 4);
    const double C1464 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1465 = C60 * (C1464 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C1466 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1467 =
        ((C1466 + 0.000002 * C67 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaAa);
    const double C1468 =
        (C63 + xc_math::sqrt(C66 + 1.)) * C58 * C1467 / ((C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C1469 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1470 = C58 * xc_math::pow((C1469 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C1471 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1472 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                         xc_math::pow((C1471 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C1473 =
        ((C1430 - C1451) - C1463) - C86 * C1465 * (C1468 + C1470) / xc_math::pow(C1472, 2);
    const double C1474 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1475 = C65 * C66 * -1.6455307846 * xc_math::exp(-1.6455307846 * C66);
    const double C1476 = C60 * (0.00426 - (C1475 + C65 * xc_math::exp(-1.6455307846 * C66)));
    const double C1477 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1478 = C60 * (C1477 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C1479 =
        C1478 / (2 * xc_math::sqrt(C66 + 1.) * (C63 + xc_math::sqrt(C66 + 1.)) * C58);
    const double C1480 = ((C1474 + 0.000002 * C67 * C56 / C55) + 1.) * C1476 - C1479;
    const double C1481 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1482 = C1480 / xc_math::pow((C1481 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C1483 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1484 = ((C1483 + 0.000002 * C67 * C56 / C55) + 1.) * -0.000001 * C60;
    const double C1485 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1486 = C60 * (C1485 - 0.000001 * C67) * 0.000002 * C56 / C55;
    const double C1487 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1488 =
        (C1484 - C1486) / xc_math::pow((C1487 + 0.000002 * C67 * C56 / C55) + 1., 2);
    const double C1489 =
        ((((C1299 + C1372) + C1418) + C1473 * C86) - (C1482 + 0.) * C1243) - (C1488 + 0.) * C1244;
    const double C1490 = 0.00426 * C66 - C65 * C66 * xc_math::exp(-1.6455307846 * C66);
    const double C1491 = C60 * (C1490 - 0.000001 * C67) * 0.02556 * xc_math::sqrt(sigmaAa);
    const double C1492 =
        xc_math::log(C63 + xc_math::sqrt(C66 + 1.)) * 0.02556 * xc_math::sqrt(sigmaAa) / C58;
    const double C1493 = (C63 + xc_math::sqrt(C66 + 1.)) * C58 *
                         xc_math::pow((C1492 + 0.000002 * C67 * C56 / C55) + 1., 2);
    matrix.upper[9] = C1489 + (C1491 / C1493 - 0.) * C1242;

    matrix.upper[10] = 0;

    matrix.upper[11] = 0;

    matrix.upper[12] = 0;

    matrix.upper[13] = 0;

    const double C1494 =
        (-C59 / xc_math::sqrt(sigmaBb)) / xc_math::pow(2 * xc_math::sqrt(sigmaBb) * C59, 2);
    const double C1495 = 2 * xc_math::pow(C89, 2) + 2 * C64 * C1494;
    const double C1496 = 10.1184 * xc_math::pow(C64, 1.72) * xc_math::pow(C89, 2) +
                         3.72 * xc_math::pow(C64, 2.72) * C1494;
    const double C1497 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1498 =
        C61 * (C1497 - 0.000001 * C69) * 0.02556 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.));
    const double C1499 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1500 = ((C1499 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 *
                         xc_math::log(C64 + xc_math::sqrt(C68 + 1.));
    const double C1501 = xc_math::sqrt(sigmaBb) * C59 * C1500 / (2 * xc_math::sqrt(sigmaBb) * C59);
    const double C1502 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1503 = xc_math::pow((C1502 + 0.000002 * C69 * C56 / C55) + 1., 2) * C59;
    const double C1504 = -C1498 * 2 * (C1501 + C1503 / (2 * xc_math::sqrt(sigmaBb)));
    const double C1505 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1506 =
        xc_math::sqrt(sigmaBb) * C59 * xc_math::pow((C1505 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1507 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1508 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1509 = C61 * (0.00426 - (C1508 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1510 = C1509 * 0.02556 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) /
                         (2 * xc_math::sqrt(sigmaBb) * C59);
    const double C1511 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1512 = xc_math::sqrt(sigmaBb) * 2 * xc_math::sqrt(C68 + 1.) *
                         (C64 + xc_math::sqrt(C68 + 1.)) * C59;
    const double C1513 = 0.02556 * C61 * (C1511 - 0.000001 * C69) / (2 * C1512);
    const double C1514 =
        xc_math::pow((C1507 + 0.000002 * C69 * C56 / C55) + 1., 2) * (C1510 - C1513);
    const double C1515 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1516 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1517 = C61 * (0.00426 - (C1516 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1518 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1519 = C61 * (C1518 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1520 =
        C1519 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1521 = ((C1515 + 0.000002 * C69 * C56 / C55) + 1.) * C1517 - C1520;
    const double C1522 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1523 = ((C1522 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 *
                         xc_math::log(C64 + xc_math::sqrt(C68 + 1.));
    const double C1524 = C1514 - C1521 * C1523 / (2 * xc_math::sqrt(sigmaBb) * C59);
    const double C1525 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1526 = C90 * C1524 / xc_math::pow((C1525 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C1527 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1528 = xc_math::pow((C1527 + 0.000002 * C69 * C56 / C55) + 1., 2) * -0.000001 *
                         C61 * 0.02556 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.));
    const double C1529 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1530 = ((C1529 + 0.000002 * C69 * C56 / C55) + 1.) * -0.000001 * C61;
    const double C1531 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1532 = C61 * (C1531 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C1533 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1534 = ((C1533 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 *
                         xc_math::log(C64 + xc_math::sqrt(C68 + 1.));
    const double C1535 = (C1530 - C1532) * C1534 / (2 * xc_math::sqrt(sigmaBb) * C59);
    const double C1536 = C91 * (C1528 / (2 * xc_math::sqrt(sigmaBb) * C59) - C1535);
    const double C1537 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1538 = C1536 / xc_math::pow((C1537 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C1539 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1540 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                         xc_math::pow((C1539 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1541 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1542 = C1540 * 0.02556 * C61 * (C1541 - 0.000001 * C69);
    const double C1543 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1544 = C61 * (C1543 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1545 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1546 = ((C1545 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 *
                         xc_math::log(C64 + xc_math::sqrt(C68 + 1.));
    const double C1547 =
        C1544 * (C64 + xc_math::sqrt(C68 + 1.)) * C59 * C1546 / (2 * xc_math::sqrt(sigmaBb) * C59);
    const double C1548 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1549 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                         xc_math::pow((C1548 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1550 =
        C89 * (C1542 / (2 * xc_math::sqrt(sigmaBb)) - C1547) / xc_math::pow(C1549, 2);
    const double C1551 = ((C1504 / xc_math::pow(2 * C1506, 2) - C1526) - C1538) + C1550;
    const double C1552 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1553 =
        xc_math::sqrt(sigmaBb) * C59 * xc_math::pow((C1552 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1554 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1555 = 0.02556 * C61 * (C1554 - 0.000001 * C69) /
                         (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)));
    const double C1556 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1557 = C61 * (0.00426 - (C1556 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1558 =
        C1553 * (C1555 + C1557 * 0.02556 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.)));
    const double C1559 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1560 =
        C61 * (C1559 - 0.000001 * C69) * 0.02556 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.));
    const double C1561 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1562 =
        ((C1561 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C1563 = C1560 * xc_math::sqrt(sigmaBb) * C59 * C1562 /
                         (xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1564 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1565 =
        xc_math::sqrt(sigmaBb) * C59 * xc_math::pow((C1564 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1566 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1567 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1568 = C61 * (0.00426 - (C1567 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1569 = C1568 * 0.02556 * xc_math::sqrt(sigmaBb) /
                         (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1570 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1571 = C65 * C68 * 2.7077715630662916 * xc_math::exp(-1.6455307846 * C68);
    const double C1572 = C1571 + C65 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1573 = C1572 + C65 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1574 = ((C1570 + 0.000002 * C69 * C56 / C55) + 1.) * C61 * C1573;
    const double C1575 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1576 = C61 * (0.00426 - (C1575 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1577 = xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59 * C1576 *
                         0.02556 * xc_math::sqrt(sigmaBb);
    const double C1578 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1579 = C61 * (C1578 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1580 = C1579 * C59 * (xc_math::sqrt(C68 + 1.) + (C64 + xc_math::sqrt(C68 + 1.))) /
                         xc_math::sqrt(C68 + 1.);
    const double C1581 =
        xc_math::pow(2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59, 2);
    const double C1582 = xc_math::pow((C1566 + 0.000002 * C69 * C56 / C55) + 1., 2) *
                         ((C1569 - C1574) - (2 * C1577 - C1580) / C1581);
    const double C1583 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1584 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1585 = C61 * (0.00426 - (C1584 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1586 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1587 = C61 * (C1586 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1588 =
        C1587 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1589 = ((C1583 + 0.000002 * C69 * C56 / C55) + 1.) * C1585 - C1588;
    const double C1590 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1591 =
        ((C1590 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C1592 =
        C1589 * C1591 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1593 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1594 =
        C90 * (C1582 - C1592) / xc_math::pow((C1593 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C1595 = (2 * C1558 - C1563) / xc_math::pow(2 * C1565, 2) - C1594;
    const double C1596 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1597 = -0.000001 * C61 * 0.02556 * xc_math::sqrt(sigmaBb) /
                         (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1598 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1599 = C61 * (0.00426 - (C1598 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1600 = xc_math::pow((C1596 + 0.000002 * C69 * C56 / C55) + 1., 2) *
                         (C1597 - C1599 * 0.000002 * C56 / C55);
    const double C1601 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1602 = ((C1601 + 0.000002 * C69 * C56 / C55) + 1.) * -0.000001 * C61;
    const double C1603 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1604 = C61 * (C1603 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C1605 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1606 =
        ((C1605 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C1607 = (C1602 - C1604) * C1606 /
                         (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1608 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1609 =
        C91 * (C1600 - C1607) / xc_math::pow((C1608 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C1610 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1611 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                         xc_math::pow((C1610 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1612 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1613 = C61 * (0.00426 - (C1612 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1614 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1615 = C61 * (C1614 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1616 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1617 =
        ((C1616 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C1618 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 * C1617 /
                         (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1619 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1620 = xc_math::pow((C1619 + 0.000002 * C69 * C56 / C55) + 1., 2) * C59;
    const double C1621 = C1611 * C1613 * 0.02556 * xc_math::sqrt(sigmaBb) -
                         C1615 * (C1618 + C1620 / (2 * xc_math::sqrt(C68 + 1.)));
    const double C1622 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1623 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                         xc_math::pow((C1622 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1624 = ((C1595 - C1609) + C89 * C1621 / xc_math::pow(C1623, 2)) * C90;
    const double C1625 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1626 =
        xc_math::sqrt(sigmaBb) * C59 * xc_math::pow((C1625 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1627 =
        C1626 * -0.000001 * C61 * 0.02556 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.));
    const double C1628 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1629 =
        C61 * (C1628 - 0.000001 * C69) * 0.02556 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.));
    const double C1630 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1631 = ((C1630 + 0.000002 * C69 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C1632 = C1629 * 2 * xc_math::sqrt(sigmaBb) * C59 * C1631 / C55;
    const double C1633 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1634 =
        xc_math::sqrt(sigmaBb) * C59 * xc_math::pow((C1633 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1635 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1636 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1637 = C61 * (0.00426 - (C1636 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1638 = -0.000001 * C61 * 0.02556 * xc_math::sqrt(sigmaBb) /
                         (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1639 = xc_math::pow((C1635 + 0.000002 * C69 * C56 / C55) + 1., 2) *
                         (C1637 * 0.000002 * C56 / C55 - C1638);
    const double C1640 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1641 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1642 = C61 * (0.00426 - (C1641 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1643 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1644 = C61 * (C1643 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1645 =
        C1644 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1646 = ((C1640 + 0.000002 * C69 * C56 / C55) + 1.) * C1642 - C1645;
    const double C1647 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1648 = ((C1647 + 0.000002 * C69 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C1649 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1650 = C90 * (C1639 - C1646 * C1648 / C55) /
                         xc_math::pow((C1649 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C1651 = (2 * C1627 - C1632) / xc_math::pow(2 * C1634, 2) - C1650;
    const double C1652 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1653 = ((C1652 + 0.000002 * C69 * C56 / C55) + 1.) * -0.000001 * C61;
    const double C1654 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1655 = C61 * (C1654 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C1656 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1657 = ((C1656 + 0.000002 * C69 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C1658 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1659 = (-C91 * (C1653 - C1655) * C1657 / C55) /
                         xc_math::pow((C1658 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C1660 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1661 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                         xc_math::pow((C1660 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1662 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1663 = C61 * (C1662 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1664 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1665 = ((C1664 + 0.000002 * C69 * C56 / C55) + 1.) * 0.000004 * C56;
    const double C1666 = C1663 * (C64 + xc_math::sqrt(C68 + 1.)) * C59 * C1665 / C55;
    const double C1667 = C1661 * -0.000001 * C61 * 0.02556 * xc_math::sqrt(sigmaBb) - C1666;
    const double C1668 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1669 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                         xc_math::pow((C1668 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1670 = ((C1651 - C1659) + C89 * C1667 / xc_math::pow(C1669, 2)) * C91;
    const double C1671 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1672 =
        xc_math::sqrt(sigmaBb) * C59 * xc_math::pow((C1671 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1673 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1674 = C1672 * 0.02556 * C61 * (C1673 - 0.000001 * C69);
    const double C1675 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1676 =
        C61 * (C1675 - 0.000001 * C69) * 0.02556 * xc_math::log(C64 + xc_math::sqrt(C68 + 1.));
    const double C1677 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1678 =
        ((C1677 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C1679 =
        C1676 * 2 * xc_math::sqrt(sigmaBb) * C59 * C1678 / ((C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1680 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1681 =
        xc_math::sqrt(sigmaBb) * C59 * xc_math::pow((C1680 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1682 =
        (2 * C1674 / (C64 + xc_math::sqrt(C68 + 1.)) - C1679) / xc_math::pow(2 * C1681, 2);
    const double C1683 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1684 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1685 = C61 * (0.00426 - (C1684 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1686 =
        C1685 * 0.02556 * xc_math::sqrt(sigmaBb) / ((C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1687 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1688 = C61 * (C1687 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1689 =
        xc_math::pow(2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59, 2);
    const double C1690 = (-C1688 * 2 * xc_math::sqrt(C68 + 1.) * C59) / C1689;
    const double C1691 =
        xc_math::pow((C1683 + 0.000002 * C69 * C56 / C55) + 1., 2) * (C1686 - C1690);
    const double C1692 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1693 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1694 = C61 * (0.00426 - (C1693 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1695 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1696 = C61 * (C1695 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1697 =
        C1696 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1698 = ((C1692 + 0.000002 * C69 * C56 / C55) + 1.) * C1694 - C1697;
    const double C1699 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1700 =
        ((C1699 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C1701 = C1691 - C1698 * C1700 / ((C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1702 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1703 = C90 * C1701 / xc_math::pow((C1702 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C1704 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1705 = xc_math::pow((C1704 + 0.000002 * C69 * C56 / C55) + 1., 2) * -0.000001 *
                         C61 * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1706 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1707 = ((C1706 + 0.000002 * C69 * C56 / C55) + 1.) * -0.000001 * C61;
    const double C1708 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1709 = C61 * (C1708 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C1710 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1711 =
        ((C1710 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C1712 = (C1707 - C1709) * C1711 / ((C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1713 = C91 * (C1705 / ((C64 + xc_math::sqrt(C68 + 1.)) * C59) - C1712);
    const double C1714 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1715 = C1713 / xc_math::pow((C1714 + 0.000002 * C69 * C56 / C55) + 1., 4);
    const double C1716 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1717 = C61 * (C1716 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1718 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1719 =
        ((C1718 + 0.000002 * C69 * C56 / C55) + 1.) * 0.05112 * xc_math::sqrt(sigmaBb);
    const double C1720 =
        (C64 + xc_math::sqrt(C68 + 1.)) * C59 * C1719 / ((C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1721 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1722 = C59 * xc_math::pow((C1721 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1723 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1724 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                         xc_math::pow((C1723 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1725 =
        ((C1682 - C1703) - C1715) - C89 * C1717 * (C1720 + C1722) / xc_math::pow(C1724, 2);
    const double C1726 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1727 = C65 * C68 * -1.6455307846 * xc_math::exp(-1.6455307846 * C68);
    const double C1728 = C61 * (0.00426 - (C1727 + C65 * xc_math::exp(-1.6455307846 * C68)));
    const double C1729 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1730 = C61 * (C1729 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1731 =
        C1730 / (2 * xc_math::sqrt(C68 + 1.) * (C64 + xc_math::sqrt(C68 + 1.)) * C59);
    const double C1732 = ((C1726 + 0.000002 * C69 * C56 / C55) + 1.) * C1728 - C1731;
    const double C1733 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1734 = C1732 / xc_math::pow((C1733 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1735 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1736 = ((C1735 + 0.000002 * C69 * C56 / C55) + 1.) * -0.000001 * C61;
    const double C1737 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1738 = C61 * (C1737 - 0.000001 * C69) * 0.000002 * C56 / C55;
    const double C1739 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1740 =
        (C1736 - C1738) / xc_math::pow((C1739 + 0.000002 * C69 * C56 / C55) + 1., 2);
    const double C1741 =
        ((((C1551 + C1624) + C1670) + C1725 * C89) - (C1734 + 0.) * C1495) - (C1740 + 0.) * C1496;
    const double C1742 = 0.00426 * C68 - C65 * C68 * xc_math::exp(-1.6455307846 * C68);
    const double C1743 = C61 * (C1742 - 0.000001 * C69) * 0.02556 * xc_math::sqrt(sigmaBb);
    const double C1744 =
        xc_math::log(C64 + xc_math::sqrt(C68 + 1.)) * 0.02556 * xc_math::sqrt(sigmaBb) / C59;
    const double C1745 = (C64 + xc_math::sqrt(C68 + 1.)) * C59 *
                         xc_math::pow((C1744 + 0.000002 * C69 * C56 / C55) + 1., 2);
    matrix.upper[14] = C1741 + (C1743 / C1745 - 0.) * C1494;
}

} // namespace excgrid::device::kernels
