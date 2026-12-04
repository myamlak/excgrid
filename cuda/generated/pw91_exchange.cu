
// excgrid codegen source: the Perdew-Wang 1991 GGA exchange functional.
// Formula from the PW91 paper.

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

#include "excgrid/internal/asinh_over_x.hpp"
#include "excgrid/internal/xc_math.hpp"
#include "excgrid/xc_device_qualifiers.hpp"

#include <cmath>
#include <limits>

namespace excgrid::device::kernels {

EXCGRID_HD XcKernelValue
Pw91Exchange(double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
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

    const double C618 = 2. * rhoA;
    const double C619 = 2. * rhoB;
    const double C620 = 4. * sigmaAa;
    const double C621 = 4. * sigmaBb;
    const double C622 = 1. / 3.;
    const double C623 = xc_math::pow(Pi, 2);
    const double C624 = C623 * C618;
    const double C625 = C623 * C619;
    const double C626 = xc_math::sqrt(C620 + 4. * SigmaGuard);
    const double C627 = xc_math::sqrt(C621 + 4. * SigmaGuard);
    const double C628 = 0.19645 * C626;
    const double C629 = 0.19645 * C627;
    const double C630 = 3. * C624;
    const double C631 = 3. * C625;
    const double C632 = 7.7956 * C626;
    const double C633 = 7.7956 * C627;
    const double C634 = xc_math::pow(C630, C622);
    const double C635 = xc_math::pow(C631, C622);
    const double C636 = C634 * C618;
    const double C637 = C635 * C619;
    const double C638 = C636 + 1e-16;
    const double C639 = C637 + 1e-16;
    const double C640 = 2. * C638;
    const double C641 = 2. * C639;
    const double C642 = C626 / C640;
    const double C643 = C627 / C641;
    const double C644 = C632 / C640;
    const double C645 = C633 / C641;
    const double C646 = xc_math::pow(C642, 2);
    const double C647 = xc_math::pow(C643, 2);
    const double C648 = xc_math::pow(C644, 2);
    const double C649 = xc_math::pow(C645, 2);
    const double C650 = C648 + 1.;
    const double C651 = C649 + 1.;
    const double C652 = xc_math::sqrt(C650);
    const double C653 = xc_math::sqrt(C651);
    const double C654 = C644 + C652;
    const double C655 = C645 + C653;
    const double C656 = xc_math::log(C654);
    const double C657 = xc_math::log(C655);
    const double C658 = C656 * C628;
    const double C659 = C657 * C629;
    const double C660 = C658 / C640;
    const double C661 = C659 / C641;

    result.exc = (-((C661 + (0.2743 - 0.1508 * xc_math::exp(-100. * C647)) * C647) + 1.) * rhoB *
                  3. * C635 / (4. * Pi)) /
                     ((C661 + 0.004 * xc_math::pow(C643, 4)) + 1.) -
                 ((C660 + (0.2743 - 0.1508 * xc_math::exp(-100. * C646)) * C646) + 1.) * rhoA * 3. *
                     C634 / (4. * Pi * ((C660 + 0.004 * xc_math::pow(C642, 4)) + 1.));

    const double C667 = 2.;
    const double C668 = C623 * C667;
    const double C669 = 3. * C668;
    const double C670 =
        C622 * xc_math::pow(C630 + 6. * xc_math::pow(Pi, 2) * SigmaGuard, C622 - 1) * C669;
    const double C671 = C618 * C670 + C634 * C667;
    const double C672 = C671;
    const double C673 = 2. * C672;
    const double C674 = (-C673 * xc_math::sqrt(C620 + 4. * SigmaGuard)) / xc_math::pow(C640, 2);
    const double C675 = (-C673 * C632) / xc_math::pow(C640, 2);
    const double C676 = 2 * C642 * C674;
    const double C677 = 2 * C644 * C675;
    const double C678 = C677;
    const double C679 = C675 + C678 / (2 * xc_math::sqrt(C650));
    const double C680 = C679 / C654;
    const double C681 = C628 * C680;
    const double C682 = C681 / C640 - C673 * C658 / xc_math::pow(C640, 2);

    result.vrhoA =
        C674 * ((C660 + (0.2743 - 0.1508 * xc_math::exp(-100. * C646)) * C646) + 1.) * rhoA * 3. *
            C634 * 4. * Pi * 0.016 * xc_math::pow(C642, 3) /
            xc_math::pow(4. * Pi * ((C660 + 0.004 * xc_math::pow(C642, 4)) + 1.), 2) -
        (C670 * ((C660 + (0.2743 - 0.1508 * xc_math::exp(-100. * C646)) * C646) + 1.) * 3. * rhoA /
             (4. * Pi * ((C660 + 0.004 * xc_math::pow(C642, 4)) + 1.)) +
         (C676 *
              ((0.2743 - 0.1508 * xc_math::exp(-100. * C646)) -
               -0.1508e2 * xc_math::exp(-100. * C646) * C646) *
              rhoA * 3. * C634 / (4. * Pi * ((C660 + 0.004 * xc_math::pow(C642, 4)) + 1.)) +
          (C682 *
               (4. * Pi * ((C660 + 0.004 * xc_math::pow(C642, 4)) + 1.) * rhoA * 3. * C634 -
                ((C660 + (0.2743 - 0.1508 * xc_math::exp(-100. * C646)) * C646) + 1.) * rhoA * 3. *
                    C634 * 4. * Pi) /
               xc_math::pow(4. * Pi * ((C660 + 0.004 * xc_math::pow(C642, 4)) + 1.), 2) +
           ((C660 + (0.2743 - 0.1508 * xc_math::exp(-100. * C646)) * C646) + 1.) * 3. * C634 /
               (4. * Pi * ((C660 + 0.004 * xc_math::pow(C642, 4)) + 1.)))));

    const double C685 = 2.;
    const double C686 = C623 * C685;
    const double C687 = 3. * C686;
    const double C688 =
        C622 * xc_math::pow(C631 + 6. * xc_math::pow(Pi, 2) * SigmaGuard, C622 - 1) * C687;
    const double C689 = C619 * C688 + C635 * C685;
    const double C690 = C689;
    const double C691 = 2. * C690;
    const double C692 = (-C691 * xc_math::sqrt(C621 + 4. * SigmaGuard)) / xc_math::pow(C641, 2);
    const double C693 = (-C691 * C633) / xc_math::pow(C641, 2);
    const double C694 = 2 * C643 * C692;
    const double C695 = 2 * C645 * C693;
    const double C696 = C695;
    const double C697 = C693 + C696 / (2 * xc_math::sqrt(C651));
    const double C698 = C697 / C655;
    const double C699 = C629 * C698;
    const double C700 = C699 / C641 - C691 * C659 / xc_math::pow(C641, 2);

    result.vrhoB =
        (((C700 *
               (((C661 + (0.2743 - 0.1508 * xc_math::exp(-100. * C647)) * C647) + 1.) * rhoB * 3. *
                    C635 / (4. * Pi) -
                ((C661 + 0.004 * xc_math::pow(C643, 4)) + 1.) * rhoB * 3. * C635 / (4. * Pi)) /
               xc_math::pow((C661 + 0.004 * xc_math::pow(C643, 4)) + 1., 2) -
           ((C661 + (0.2743 - 0.1508 * xc_math::exp(-100. * C647)) * C647) + 1.) * 3. * C635 /
               (4. * Pi * ((C661 + 0.004 * xc_math::pow(C643, 4)) + 1.))) -
          C694 *
              ((0.2743 - 0.1508 * xc_math::exp(-100. * C647)) -
               -0.1508e2 * xc_math::exp(-100. * C647) * C647) *
              rhoB * 3. * C635 / (4. * Pi * ((C661 + 0.004 * xc_math::pow(C643, 4)) + 1.))) -
         C688 * ((C661 + (0.2743 - 0.1508 * xc_math::exp(-100. * C647)) * C647) + 1.) * 3. * rhoB /
             (4. * Pi * ((C661 + 0.004 * xc_math::pow(C643, 4)) + 1.))) +
        C692 * 0.016 * xc_math::pow(C643, 3) *
            ((C661 + (0.2743 - 0.1508 * xc_math::exp(-100. * C647)) * C647) + 1.) * rhoB * 3. *
            C635 / (4. * Pi * xc_math::pow((C661 + 0.004 * xc_math::pow(C643, 4)) + 1., 2));

    const double C703 = 4.;
    const double C704 = 0.19645 * C703 / (2 * xc_math::sqrt(C620 + 4. * SigmaGuard));
    const double C705 = 7.7956 * C703 / (2 * xc_math::sqrt(C620 + 4. * SigmaGuard));
    const double C706 = C703 / (2 * xc_math::sqrt(C620 + 4. * SigmaGuard) * C640);
    const double C707 = C705 / C640;
    const double C708 = 2 * C642 * C706;
    const double C709 = 2 * C644 * C707;
    const double C710 = C709;
    const double C711 = C707 + C710 / (2 * xc_math::sqrt(C650));
    const double C712 = C711 / C654;
    const double C713 = C628 * C712 + C656 * C704;
    const double C714 = C713 / C640;

    result.vsigmaAa =
        C706 * ((C660 + (0.2743 - 0.1508 * xc_math::exp(-100. * C646)) * C646) + 1.) * rhoA * 3. *
            C634 * 4. * Pi * 0.016 * xc_math::pow(C642, 3) /
            xc_math::pow(4. * Pi * ((C660 + 0.004 * xc_math::pow(C642, 4)) + 1.), 2) -
        (C708 *
             ((0.2743 - 0.1508 * xc_math::exp(-100. * C646)) -
              -0.1508e2 * xc_math::exp(-100. * C646) * C646) *
             rhoA * 3. * C634 / (4. * Pi * ((C660 + 0.004 * xc_math::pow(C642, 4)) + 1.)) +
         C714 *
             (4. * Pi * ((C660 + 0.004 * xc_math::pow(C642, 4)) + 1.) * rhoA * 3. * C634 -
              ((C660 + (0.2743 - 0.1508 * xc_math::exp(-100. * C646)) * C646) + 1.) * rhoA * 3. *
                  C634 * 4. * Pi) /
             xc_math::pow(4. * Pi * ((C660 + 0.004 * xc_math::pow(C642, 4)) + 1.), 2));

    result.vsigmaAb = 0;

    const double C715 = 4.;
    const double C716 = 0.19645 * C715 / (2 * xc_math::sqrt(C621 + 4. * SigmaGuard));
    const double C717 = 7.7956 * C715 / (2 * xc_math::sqrt(C621 + 4. * SigmaGuard));
    const double C718 = C715 / (2 * xc_math::sqrt(C621 + 4. * SigmaGuard) * C641);
    const double C719 = C717 / C641;
    const double C720 = 2 * C643 * C718;
    const double C721 = 2 * C645 * C719;
    const double C722 = C721;
    const double C723 = C719 + C722 / (2 * xc_math::sqrt(C651));
    const double C724 = C723 / C655;
    const double C725 = C629 * C724 + C657 * C716;
    const double C726 = C725 / C641;

    result.vsigmaBb =
        (C726 *
             (((C661 + (0.2743 - 0.1508 * xc_math::exp(-100. * C647)) * C647) + 1.) * rhoB * 3. *
                  C635 / (4. * Pi) -
              ((C661 + 0.004 * xc_math::pow(C643, 4)) + 1.) * rhoB * 3. * C635 / (4. * Pi)) /
             xc_math::pow((C661 + 0.004 * xc_math::pow(C643, 4)) + 1., 2) -
         C720 *
             ((0.2743 - 0.1508 * xc_math::exp(-100. * C647)) -
              -0.1508e2 * xc_math::exp(-100. * C647) * C647) *
             rhoB * 3. * C635 / (4. * Pi * ((C661 + 0.004 * xc_math::pow(C643, 4)) + 1.))) +
        C718 * 0.016 * xc_math::pow(C643, 3) *
            ((C661 + (0.2743 - 0.1508 * xc_math::exp(-100. * C647)) * C647) + 1.) * rhoB * 3. *
            C635 / (4. * Pi * xc_math::pow((C661 + 0.004 * xc_math::pow(C643, 4)) + 1., 2));

    return result;
}

EXCGRID_HD void Pw91ExchangeSecondDerivatives(double rhoA,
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

    const double C46 = 2. * rhoA;
    const double C48 = 4. * SigmaGuard;
    const double C49 = 4. * sigmaAa;
    const double C51 = 1. / 3.;
    const double C52 = xc_math::pow(Pi, 2);
    const double C53 = C52 * C46;
    const double C55 = C49 + C48;
    const double C57 = 3. * C53;
    const double C59 = xc_math::sqrt(C55);
    const double C61 = 0.19645 * C59;
    const double C63 = 7.7956 * C59;
    const double C65 = xc_math::pow(C57, C51);
    const double C67 = C65 * C46;
    const double C69 = C67 + 1e-16;
    const double C71 = 2. * C69;
    const double C73 = C59 / C71;
    const double C75 = C63 / C71;
    const double C77 = xc_math::pow(C73, 2);
    const double C79 = xc_math::pow(C75, 2);
    const double C81 = C79 + 1.;
    const double C83 = xc_math::sqrt(C81);
    const double C85 = C75 + C83;
    const double C87 = xc_math::log(C85);
    const double C89 = C87 * C61;
    const double C91 = C89 / C71;
    const double C97 = 2.;
    const double C98 = C52 * C97;
    const double C99 = 3. * C98;
    const double C100 = C51 * xc_math::pow(C57, C51 - 1) * C99;
    const double C101 = C46 * C100 + C65 * C97;
    const double C102 = C101;
    const double C103 = 2. * C102;
    const double C104 = (-C103 * xc_math::sqrt(C55)) / xc_math::pow(C71, 2);
    const double C105 = (-C103 * C63) / xc_math::pow(C71, 2);
    const double C106 = 2 * C73 * C104;
    const double C107 = 2 * C75 * C105;
    const double C108 = C107;
    const double C109 = C105 + C108 / (2 * xc_math::sqrt(C81));
    const double C110 = C109 / C85;
    const double C111 = C61 * C110;
    const double C112 = C111 / C71 - C103 * C89 / xc_math::pow(C71, 2);
    const double C155 = C51 * (C51 - 1) * xc_math::pow(C57, C51 - 2) * xc_math::pow(C99, 2);
    const double C156 = (C100 * C97 + C46 * C155) + C97 * C100;
    const double C157 = C156;
    const double C158 = 2. * C157;
    const double C159 = C103 * C103 * xc_math::sqrt(C55) * 2 * C71 / xc_math::pow(C71, 4) -
                        C158 * xc_math::sqrt(C55) / xc_math::pow(C71, 2);
    const double C160 =
        C103 * C103 * C63 * 2 * C71 / xc_math::pow(C71, 4) - C158 * C63 / xc_math::pow(C71, 2);
    const double C161 = 2 * xc_math::pow(C104, 2) + 2 * C73 * C159;
    const double C162 = 2 * xc_math::pow(C105, 2) + 2 * C75 * C160;
    const double C163 = C162;
    const double C164 =
        (C160 + C163 / (2 * xc_math::sqrt(C81))) -
        xc_math::pow(C108, 2) / (xc_math::sqrt(C81) * xc_math::pow(2 * xc_math::sqrt(C81), 2));
    const double C165 = C164 / C85 - xc_math::pow(C109, 2) / xc_math::pow(C85, 2);
    const double C166 = C61 * C165;
    const double C167 = ((C166 / C71 + ((-C111) / xc_math::pow(C71, 2) -
                                        (-C103 * C89 * 2 * C71) / xc_math::pow(C71, 4)) *
                                           C103) -
                         C158 * C89 / xc_math::pow(C71, 2)) -
                        C111 * C103 / xc_math::pow(C71, 2);
    const double C168 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C169 = (C168 + 1.) * 3. * C65 * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C170 =
        C104 * C169 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C171 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C172 =
        C100 * 3. * (C171 + 1.) / (4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.));
    const double C173 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) - -0.1508e2 * xc_math::exp(-100. * C77) * C77;
    const double C174 =
        C106 * C173 * 3. * C65 / (4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.));
    const double C175 = 4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.) * 3. * C65;
    const double C176 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C177 = C112 * (C175 - (C176 + 1.) * 3. * C65 * 4. * Pi);
    const double C178 =
        C177 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C179 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C180 = (C179 + 1.) * rhoA * 3. * C65 * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C181 =
        C159 * C180 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C182 = rhoA * 3. * C65 * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C183 =
        xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2) * C104 * C182;
    const double C184 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C185 = (C184 + 1.) * rhoA * 3. * C65 * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C186 = 8. * Pi * 4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.);
    const double C187 = (C183 - C104 * C185 * C186) /
                        xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 4);
    const double C188 = Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.) * C100 * 3. * rhoA;
    const double C189 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C190 = 4. * C188 - C100 * (C189 + 1.) * 3. * rhoA * 4. * Pi;
    const double C191 =
        C190 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C192 = 4. * Pi * rhoA * 3. * C65 - rhoA * 3. * C65 * 4. * Pi;
    const double C193 =
        xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2) * C112 * C192;
    const double C194 = Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.) * rhoA * 3. * C65;
    const double C195 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C196 = 4. * C194 - (C195 + 1.) * rhoA * 3. * C65 * 4. * Pi;
    const double C197 = 8. * Pi * 4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.);
    const double C198 = (C193 - C112 * C196 * C197) /
                        xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 4);
    const double C199 = 4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.) * 3. * C65;
    const double C200 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C201 = (C199 - (C200 + 1.) * 3. * C65 * 4. * Pi) /
                        xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C202 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) - -0.1508e2 * xc_math::exp(-100. * C77) * C77;
    const double C203 = C106 * C202 * rhoA * 3. * C65 * 4. * Pi;
    const double C204 =
        C203 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C205 =
        ((C170 - (C172 + (C174 + C178))) + C181) + (C187 - (C191 + ((C198 + C201) - C204))) * C112;
    const double C206 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) - -0.1508e2 * xc_math::exp(-100. * C77) * C77;
    const double C207 = C206 * rhoA * 3. * C65 * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C208 =
        C104 * C207 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C209 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) - -0.1508e2 * xc_math::exp(-100. * C77) * C77;
    const double C210 =
        C100 * C209 * 3. * rhoA / (4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.));
    const double C211 = xc_math::exp(-100. * C77) - 100. * xc_math::exp(-100. * C77) * C77;
    const double C212 = 0.1508e2 * C211 - -0.1508e2 * xc_math::exp(-100. * C77);
    const double C213 =
        C106 * C212 * rhoA * 3. * C65 / (4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.));
    const double C214 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) - -0.1508e2 * xc_math::exp(-100. * C77) * C77;
    const double C215 = C214 * 3. * C65 / (4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.));
    const double C216 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) - -0.1508e2 * xc_math::exp(-100. * C77) * C77;
    const double C217 = C112 * C216 * rhoA * 3. * C65 * 4. * Pi;
    const double C218 =
        C217 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C219 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C220 = (C219 + 1.) * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C221 =
        C104 * C220 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C222 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) - -0.1508e2 * xc_math::exp(-100. * C77) * C77;
    const double C223 =
        C106 * C222 * 3. * rhoA / (4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.));
    const double C224 = 4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.) * 3. * rhoA;
    const double C225 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C226 = C112 * (C224 - (C225 + 1.) * 3. * rhoA * 4. * Pi);
    const double C227 =
        C226 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C228 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C229 = 3. * (C228 + 1.) / (4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.));
    const double C230 = (C205 + (C208 - (C210 + (C213 + (C215 - C218)))) * C106) +
                        (C221 - (C223 + (C227 + C229))) * C100;
    const double C231 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C232 = (C231 + 1.) * rhoA * 3. * C65 * 4. * Pi * 0.048 * xc_math::pow(C73, 2);
    const double C233 =
        xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2) * C104 * C232;
    const double C234 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C235 = (C234 + 1.) * rhoA * 3. * C65 * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C236 =
        Pi * 0.016 * xc_math::pow(C73, 3) * 4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.);
    const double C237 = (C233 - C104 * C235 * 8. * C236) /
                        xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 4);
    const double C238 = Pi * 0.016 * xc_math::pow(C73, 3) * rhoA * 3. * C65;
    const double C239 =
        xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2) * C112 * 4. * C238;
    const double C240 = Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.) * rhoA * 3. * C65;
    const double C241 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C242 = 4. * C240 - (C241 + 1.) * rhoA * 3. * C65 * 4. * Pi;
    const double C243 =
        Pi * 0.016 * xc_math::pow(C73, 3) * 4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.);
    const double C244 = (C239 - C112 * C242 * 8. * C243) /
                        xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 4);
    const double C245 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C246 = (C245 + 1.) * 3. * C65 * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C247 =
        C246 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C248 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) - -0.1508e2 * xc_math::exp(-100. * C77) * C77;
    const double C249 = C106 * C248 * rhoA * 3. * C65 * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C250 =
        C249 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C251 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C252 = C100 * (C251 + 1.) * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C253 =
        C252 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C254 = (C237 - (((C244 - C247) - C250) - C253)) * C104;
    const double C255 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C256 =
        C155 * (C255 + 1.) * 3. * rhoA / (4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.));
    const double C257 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) - -0.1508e2 * xc_math::exp(-100. * C77) * C77;
    const double C258 =
        C161 * C257 * rhoA * 3. * C65 / (4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.));
    const double C259 = Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.) * rhoA * 3. * C65;
    const double C260 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C261 = 4. * C259 - (C260 + 1.) * rhoA * 3. * C65 * 4. * Pi;
    const double C262 =
        C167 * C261 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    matrix.upper[0] = (((C230 + C254) - C256) - C258) - C262;

    matrix.upper[1] = 0;

    const double C129 = 4.;
    const double C130 = C129;
    const double C131 = 0.19645 * C130 / (2 * xc_math::sqrt(C55));
    const double C132 = 7.7956 * C130 / (2 * xc_math::sqrt(C55));
    const double C133 = C130 / (2 * xc_math::sqrt(C55) * C71);
    const double C134 = C132 / C71;
    const double C135 = 2 * C73 * C133;
    const double C136 = 2 * C75 * C134;
    const double C137 = C136;
    const double C138 = C134 + C137 / (2 * xc_math::sqrt(C81));
    const double C139 = C138 / C85;
    const double C140 = C61 * C139 + C87 * C131;
    const double C141 = C140 / C71;
    const double C263 =
        (-C103 * C130 * 2 * xc_math::sqrt(C55)) / xc_math::pow(2 * xc_math::sqrt(C55) * C71, 2);
    const double C264 = (-C103 * C132) / xc_math::pow(C71, 2);
    const double C265 = 2 * C133 * C104 + 2 * C73 * C263;
    const double C266 = 2 * C134 * C105 + 2 * C75 * C264;
    const double C267 = C266;
    const double C268 =
        (C264 + C267 / (2 * xc_math::sqrt(C81))) -
        C108 * C137 / (xc_math::sqrt(C81) * xc_math::pow(2 * xc_math::sqrt(C81), 2));
    const double C269 = C268 / C85 - C109 * C138 / xc_math::pow(C85, 2);
    const double C270 = C61 * C269 + C131 * C110;
    const double C271 = C270 / C71 - C103 * C140 / xc_math::pow(C71, 2);
    const double C272 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C273 = (C272 + 1.) * 3. * C65 * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C274 =
        C133 * C273 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C275 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) - -0.1508e2 * xc_math::exp(-100. * C77) * C77;
    const double C276 =
        C135 * C275 * 3. * C65 / (4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.));
    const double C277 = 4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.) * 3. * C65;
    const double C278 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C279 = C141 * (C277 - (C278 + 1.) * 3. * C65 * 4. * Pi);
    const double C280 =
        C279 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C281 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C282 = (C281 + 1.) * rhoA * 3. * C65 * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C283 =
        C263 * C282 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C284 = rhoA * 3. * C65 * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C285 =
        xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2) * C133 * C284;
    const double C286 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C287 = (C286 + 1.) * rhoA * 3. * C65 * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C288 = 8. * Pi * 4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.);
    const double C289 = (C285 - C133 * C287 * C288) /
                        xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 4);
    const double C290 = 4. * Pi * rhoA * 3. * C65 - rhoA * 3. * C65 * 4. * Pi;
    const double C291 =
        xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2) * C141 * C290;
    const double C292 = Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.) * rhoA * 3. * C65;
    const double C293 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C294 = 4. * C292 - (C293 + 1.) * rhoA * 3. * C65 * 4. * Pi;
    const double C295 = 8. * Pi * 4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.);
    const double C296 = (C291 - C141 * C294 * C295) /
                        xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 4);
    const double C297 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) - -0.1508e2 * xc_math::exp(-100. * C77) * C77;
    const double C298 = C135 * C297 * rhoA * 3. * C65 * 4. * Pi;
    const double C299 =
        C298 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C300 = ((C274 - (C276 + C280)) + C283) + (C289 - (C296 - C299)) * C112;
    const double C301 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) - -0.1508e2 * xc_math::exp(-100. * C77) * C77;
    const double C302 = C301 * rhoA * 3. * C65 * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C303 =
        C133 * C302 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C304 = xc_math::exp(-100. * C77) - 100. * xc_math::exp(-100. * C77) * C77;
    const double C305 = 0.1508e2 * C304 - -0.1508e2 * xc_math::exp(-100. * C77);
    const double C306 =
        C135 * C305 * rhoA * 3. * C65 / (4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.));
    const double C307 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) - -0.1508e2 * xc_math::exp(-100. * C77) * C77;
    const double C308 = C141 * C307 * rhoA * 3. * C65 * 4. * Pi;
    const double C309 =
        C308 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C310 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C311 = (C310 + 1.) * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C312 =
        C133 * C311 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C313 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) - -0.1508e2 * xc_math::exp(-100. * C77) * C77;
    const double C314 =
        C135 * C313 * 3. * rhoA / (4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.));
    const double C315 = 4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.) * 3. * rhoA;
    const double C316 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C317 = C141 * (C315 - (C316 + 1.) * 3. * rhoA * 4. * Pi);
    const double C318 =
        C317 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C319 = (C300 + (C303 - (C306 - C309)) * C106) + (C312 - (C314 + C318)) * C100;
    const double C320 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C321 = (C320 + 1.) * rhoA * 3. * C65 * 4. * Pi * 0.048 * xc_math::pow(C73, 2);
    const double C322 =
        xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2) * C133 * C321;
    const double C323 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C324 = (C323 + 1.) * rhoA * 3. * C65 * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C325 =
        Pi * 0.016 * xc_math::pow(C73, 3) * 4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.);
    const double C326 = (C322 - C133 * C324 * 8. * C325) /
                        xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 4);
    const double C327 = Pi * 0.016 * xc_math::pow(C73, 3) * rhoA * 3. * C65;
    const double C328 =
        xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2) * C141 * 4. * C327;
    const double C329 = Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.) * rhoA * 3. * C65;
    const double C330 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C331 = 4. * C329 - (C330 + 1.) * rhoA * 3. * C65 * 4. * Pi;
    const double C332 =
        Pi * 0.016 * xc_math::pow(C73, 3) * 4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.);
    const double C333 = (C328 - C141 * C331 * 8. * C332) /
                        xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 4);
    const double C334 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) - -0.1508e2 * xc_math::exp(-100. * C77) * C77;
    const double C335 = C135 * C334 * rhoA * 3. * C65 * 4. * Pi * 0.016 * xc_math::pow(C73, 3);
    const double C336 =
        C335 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C337 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) - -0.1508e2 * xc_math::exp(-100. * C77) * C77;
    const double C338 =
        C265 * C337 * rhoA * 3. * C65 / (4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.));
    const double C339 = Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.) * rhoA * 3. * C65;
    const double C340 = C91 + (0.2743 - 0.1508 * xc_math::exp(-100. * C77)) * C77;
    const double C341 = 4. * C339 - (C340 + 1.) * rhoA * 3. * C65 * 4. * Pi;
    const double C342 =
        C271 * C341 / xc_math::pow(4. * Pi * ((C91 + 0.004 * xc_math::pow(C73, 4)) + 1.), 2);
    const double C343 = ((C319 + (C326 - (C333 - C336)) * C104) - C338) - C342;
    matrix.upper[2] = C343;

    matrix.upper[3] = 0;

    matrix.upper[4] = 0;

    const double C47 = 2. * rhoB;
    const double C50 = 4. * sigmaBb;
    const double C54 = C52 * C47;
    const double C56 = C50 + C48;
    const double C58 = 3. * C54;
    const double C60 = xc_math::sqrt(C56);
    const double C62 = 0.19645 * C60;
    const double C64 = 7.7956 * C60;
    const double C66 = xc_math::pow(C58, C51);
    const double C68 = C66 * C47;
    const double C70 = C68 + 1e-16;
    const double C72 = 2. * C70;
    const double C74 = C60 / C72;
    const double C76 = C64 / C72;
    const double C78 = xc_math::pow(C74, 2);
    const double C80 = xc_math::pow(C76, 2);
    const double C82 = C80 + 1.;
    const double C84 = xc_math::sqrt(C82);
    const double C86 = C76 + C84;
    const double C88 = xc_math::log(C86);
    const double C90 = C88 * C62;
    const double C92 = C90 / C72;
    const double C113 = 2.;
    const double C114 = C52 * C113;
    const double C115 = 3. * C114;
    const double C116 = C51 * xc_math::pow(C58, C51 - 1) * C115;
    const double C117 = C47 * C116 + C66 * C113;
    const double C118 = C117;
    const double C119 = 2. * C118;
    const double C120 = (-C119 * xc_math::sqrt(C56)) / xc_math::pow(C72, 2);
    const double C121 = (-C119 * C64) / xc_math::pow(C72, 2);
    const double C122 = 2 * C74 * C120;
    const double C123 = 2 * C76 * C121;
    const double C124 = C123;
    const double C125 = C121 + C124 / (2 * xc_math::sqrt(C82));
    const double C126 = C125 / C86;
    const double C127 = C62 * C126;
    const double C128 = C127 / C72 - C119 * C90 / xc_math::pow(C72, 2);
    const double C344 = C51 * (C51 - 1) * xc_math::pow(C58, C51 - 2) * xc_math::pow(C115, 2);
    const double C345 = (C116 * C113 + C47 * C344) + C113 * C116;
    const double C346 = C345;
    const double C347 = 2. * C346;
    const double C348 = C119 * C119 * xc_math::sqrt(C56) * 2 * C72 / xc_math::pow(C72, 4) -
                        C347 * xc_math::sqrt(C56) / xc_math::pow(C72, 2);
    const double C349 =
        C119 * C119 * C64 * 2 * C72 / xc_math::pow(C72, 4) - C347 * C64 / xc_math::pow(C72, 2);
    const double C350 = 2 * xc_math::pow(C120, 2) + 2 * C74 * C348;
    const double C351 = 2 * xc_math::pow(C121, 2) + 2 * C76 * C349;
    const double C352 = C351;
    const double C353 =
        (C349 + C352 / (2 * xc_math::sqrt(C82))) -
        xc_math::pow(C124, 2) / (xc_math::sqrt(C82) * xc_math::pow(2 * xc_math::sqrt(C82), 2));
    const double C354 = C353 / C86 - xc_math::pow(C125, 2) / xc_math::pow(C86, 2);
    const double C355 = C62 * C354;
    const double C356 = ((C355 / C72 + ((-C127) / xc_math::pow(C72, 2) -
                                        (-C119 * C90 * 2 * C72) / xc_math::pow(C72, 4)) *
                                           C119) -
                         C347 * C90 / xc_math::pow(C72, 2)) -
                        C127 * C119 / xc_math::pow(C72, 2);
    const double C357 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C358 = ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.) * 3. * C66 / (4. * Pi);
    const double C359 = C128 * ((C357 + 1.) * 3. * C66 / (4. * Pi) - C358);
    const double C360 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) - -0.1508e2 * xc_math::exp(-100. * C78) * C78;
    const double C361 =
        C122 * C360 * 3. * C66 / (4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.));
    const double C362 = C359 / xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2) - C361;
    const double C363 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C364 =
        C116 * 3. * (C363 + 1.) / (4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.));
    const double C365 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C366 = C120 * 0.016 * xc_math::pow(C74, 3) * (C365 + 1.) * 3. * C66;
    const double C367 =
        C366 / (4. * Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2));
    const double C368 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C369 = ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.) * rhoB * 3. * C66 / (4. * Pi);
    const double C370 = (C368 + 1.) * rhoB * 3. * C66 / (4. * Pi) - C369;
    const double C371 = C356 * C370 / xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2);
    const double C372 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C373 = ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.) * rhoB * 3. * C66 / (4. * Pi);
    const double C374 = (C372 + 1.) * rhoB * 3. * C66 / (4. * Pi) - C373;
    const double C375 = C128 * C374 * 2. * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.);
    const double C376 = 4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.) * 3. * C66;
    const double C377 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C378 = (C376 - (C377 + 1.) * 3. * C66 * 4. * Pi) /
                        xc_math::pow(4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.), 2);
    const double C379 = (-C375) / xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 4) - C378;
    const double C380 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) - -0.1508e2 * xc_math::exp(-100. * C78) * C78;
    const double C381 = C122 * C380 * rhoB * 3. * C66 * 4. * Pi;
    const double C382 =
        (-C381) / xc_math::pow(4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.), 2);
    const double C383 = Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.) * C116 * 3. * rhoB;
    const double C384 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C385 = 4. * C383 - C116 * (C384 + 1.) * 3. * rhoB * 4. * Pi;
    const double C386 =
        C385 / xc_math::pow(4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.), 2);
    const double C387 = C120 * 0.016 * xc_math::pow(C74, 3) * rhoB * 3. * C66;
    const double C388 = 4. * Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2) * C387;
    const double C389 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C390 = 0.016 * xc_math::pow(C74, 3) * (C389 + 1.) * rhoB * 3. * C66;
    const double C391 = C120 * C390 * 4. * Pi * 2. * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.);
    const double C392 =
        xc_math::pow(4. * Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2), 2);
    const double C393 = (((C379 - C382) - C386) + (C388 - C391) / C392) * C128;
    const double C394 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) - -0.1508e2 * xc_math::exp(-100. * C78) * C78;
    const double C395 = C128 * C394 * rhoB * 3. * C66 /
                        (4. * Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2));
    const double C396 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) - -0.1508e2 * xc_math::exp(-100. * C78) * C78;
    const double C397 = C396 * 3. * C66 / (4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.));
    const double C398 = xc_math::exp(-100. * C78) - 100. * xc_math::exp(-100. * C78) * C78;
    const double C399 = 0.1508e2 * C398 - -0.1508e2 * xc_math::exp(-100. * C78);
    const double C400 =
        C122 * C399 * rhoB * 3. * C66 / (4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.));
    const double C401 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) - -0.1508e2 * xc_math::exp(-100. * C78) * C78;
    const double C402 =
        C116 * C401 * 3. * rhoB / (4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.));
    const double C403 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) - -0.1508e2 * xc_math::exp(-100. * C78) * C78;
    const double C404 = 0.016 * xc_math::pow(C74, 3) * C403 * rhoB * 3. * C66;
    const double C405 =
        C120 * C404 / (4. * Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2));
    const double C406 =
        ((((C362 - C364) + C367) + C371) + C393) + ((((C395 - C397) - C400) - C402) + C405) * C122;
    const double C407 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C408 = ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.) * 3. * rhoB / (4. * Pi);
    const double C409 = C128 * ((C407 + 1.) * 3. * rhoB / (4. * Pi) - C408);
    const double C410 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C411 = 3. * (C410 + 1.) / (4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.));
    const double C412 = C409 / xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2) - C411;
    const double C413 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) - -0.1508e2 * xc_math::exp(-100. * C78) * C78;
    const double C414 =
        C122 * C413 * 3. * rhoB / (4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.));
    const double C415 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C416 = C120 * 0.016 * xc_math::pow(C74, 3) * (C415 + 1.) * 3. * rhoB;
    const double C417 =
        C416 / (4. * Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2));
    const double C418 = C128 * 0.016 * xc_math::pow(C74, 3) * rhoB * 3. * C66;
    const double C419 =
        xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2) * C418 / (4. * Pi);
    const double C420 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C421 = ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.) * rhoB * 3. * C66 / (4. * Pi);
    const double C422 = (C420 + 1.) * rhoB * 3. * C66 / (4. * Pi) - C421;
    const double C423 =
        C128 * C422 * 0.032 * xc_math::pow(C74, 3) * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.);
    const double C424 =
        (-(C419 + C423)) / xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 4);
    const double C425 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C426 = (C425 + 1.) * 3. * C66 * 4. * Pi * 0.016 * xc_math::pow(C74, 3);
    const double C427 =
        (-C426) / xc_math::pow(4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.), 2);
    const double C428 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) - -0.1508e2 * xc_math::exp(-100. * C78) * C78;
    const double C429 = C122 * C428 * rhoB * 3. * C66 * 4. * Pi * 0.016 * xc_math::pow(C74, 3);
    const double C430 =
        (-C429) / xc_math::pow(4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.), 2);
    const double C431 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C432 = C116 * (C431 + 1.) * 3. * rhoB * 4. * Pi * 0.016 * xc_math::pow(C74, 3);
    const double C433 =
        (-C432) / xc_math::pow(4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.), 2);
    const double C434 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C435 = 0.048 * xc_math::pow(C74, 2) * (C434 + 1.) * rhoB * 3. * C66;
    const double C436 =
        Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2) * C120 * C435;
    const double C437 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C438 = 0.016 * xc_math::pow(C74, 3) * (C437 + 1.) * rhoB * 3. * C66;
    const double C439 =
        Pi * 0.032 * xc_math::pow(C74, 3) * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.);
    const double C440 =
        xc_math::pow(4. * Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2), 2);
    const double C441 = (4. * C436 - C120 * C438 * 4. * C439) / C440;
    const double C442 =
        (C406 + ((C412 - C414) + C417) * C116) + ((((C424 - C427) - C430) - C433) + C441) * C120;
    const double C443 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) - -0.1508e2 * xc_math::exp(-100. * C78) * C78;
    const double C444 =
        C350 * C443 * rhoB * 3. * C66 / (4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.));
    const double C445 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C446 =
        C344 * (C445 + 1.) * 3. * rhoB / (4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.));
    const double C447 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C448 = 0.016 * xc_math::pow(C74, 3) * (C447 + 1.) * rhoB * 3. * C66;
    const double C449 =
        C348 * C448 / (4. * Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2));
    matrix.upper[5] = ((C442 - C444) - C446) + C449;

    matrix.upper[6] = 0;

    matrix.upper[7] = 0;

    const double C142 = 4.;
    const double C143 = C142;
    const double C144 = 0.19645 * C143 / (2 * xc_math::sqrt(C56));
    const double C145 = 7.7956 * C143 / (2 * xc_math::sqrt(C56));
    const double C146 = C143 / (2 * xc_math::sqrt(C56) * C72);
    const double C147 = C145 / C72;
    const double C148 = 2 * C74 * C146;
    const double C149 = 2 * C76 * C147;
    const double C150 = C149;
    const double C151 = C147 + C150 / (2 * xc_math::sqrt(C82));
    const double C152 = C151 / C86;
    const double C153 = C62 * C152 + C88 * C144;
    const double C154 = C153 / C72;
    const double C450 =
        (-C119 * C143 * 2 * xc_math::sqrt(C56)) / xc_math::pow(2 * xc_math::sqrt(C56) * C72, 2);
    const double C451 = (-C119 * C145) / xc_math::pow(C72, 2);
    const double C452 = 2 * C146 * C120 + 2 * C74 * C450;
    const double C453 = 2 * C147 * C121 + 2 * C76 * C451;
    const double C454 = C453;
    const double C455 =
        (C451 + C454 / (2 * xc_math::sqrt(C82))) -
        C124 * C150 / (xc_math::sqrt(C82) * xc_math::pow(2 * xc_math::sqrt(C82), 2));
    const double C456 = C455 / C86 - C125 * C151 / xc_math::pow(C86, 2);
    const double C457 = C62 * C456 + C144 * C126;
    const double C458 = C457 / C72 - C119 * C153 / xc_math::pow(C72, 2);
    const double C459 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C460 = ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.) * 3. * C66 / (4. * Pi);
    const double C461 = C154 * ((C459 + 1.) * 3. * C66 / (4. * Pi) - C460);
    const double C462 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) - -0.1508e2 * xc_math::exp(-100. * C78) * C78;
    const double C463 =
        C148 * C462 * 3. * C66 / (4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.));
    const double C464 = C461 / xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2) - C463;
    const double C465 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C466 = C146 * 0.016 * xc_math::pow(C74, 3) * (C465 + 1.) * 3. * C66;
    const double C467 =
        C466 / (4. * Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2));
    const double C468 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C469 = ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.) * rhoB * 3. * C66 / (4. * Pi);
    const double C470 = (C468 + 1.) * rhoB * 3. * C66 / (4. * Pi) - C469;
    const double C471 = C458 * C470 / xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2);
    const double C472 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C473 = ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.) * rhoB * 3. * C66 / (4. * Pi);
    const double C474 = (C472 + 1.) * rhoB * 3. * C66 / (4. * Pi) - C473;
    const double C475 = C154 * C474 * 2. * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.);
    const double C476 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) - -0.1508e2 * xc_math::exp(-100. * C78) * C78;
    const double C477 = C148 * C476 * rhoB * 3. * C66 * 4. * Pi;
    const double C478 =
        (-C477) / xc_math::pow(4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.), 2);
    const double C479 = (-C475) / xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 4) - C478;
    const double C480 = C146 * 0.016 * xc_math::pow(C74, 3) * rhoB * 3. * C66;
    const double C481 = 4. * Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2) * C480;
    const double C482 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C483 = 0.016 * xc_math::pow(C74, 3) * (C482 + 1.) * rhoB * 3. * C66;
    const double C484 = C146 * C483 * 4. * Pi * 2. * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.);
    const double C485 =
        xc_math::pow(4. * Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2), 2);
    const double C486 = ((C464 + C467) + C471) + (C479 + (C481 - C484) / C485) * C128;
    const double C487 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) - -0.1508e2 * xc_math::exp(-100. * C78) * C78;
    const double C488 = C154 * C487 * rhoB * 3. * C66 /
                        (4. * Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2));
    const double C489 = xc_math::exp(-100. * C78) - 100. * xc_math::exp(-100. * C78) * C78;
    const double C490 = 0.1508e2 * C489 - -0.1508e2 * xc_math::exp(-100. * C78);
    const double C491 =
        C148 * C490 * rhoB * 3. * C66 / (4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.));
    const double C492 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) - -0.1508e2 * xc_math::exp(-100. * C78) * C78;
    const double C493 = 0.016 * xc_math::pow(C74, 3) * C492 * rhoB * 3. * C66;
    const double C494 =
        C146 * C493 / (4. * Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2));
    const double C495 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C496 = ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.) * 3. * rhoB / (4. * Pi);
    const double C497 = C154 * ((C495 + 1.) * 3. * rhoB / (4. * Pi) - C496);
    const double C498 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) - -0.1508e2 * xc_math::exp(-100. * C78) * C78;
    const double C499 =
        C148 * C498 * 3. * rhoB / (4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.));
    const double C500 = C497 / xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2) - C499;
    const double C501 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C502 = C146 * 0.016 * xc_math::pow(C74, 3) * (C501 + 1.) * 3. * rhoB;
    const double C503 =
        C502 / (4. * Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2));
    const double C504 = (C486 + ((C488 - C491) + C494) * C122) + (C500 + C503) * C116;
    const double C505 = C154 * 0.016 * xc_math::pow(C74, 3) * rhoB * 3. * C66;
    const double C506 =
        xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2) * C505 / (4. * Pi);
    const double C507 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C508 = ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.) * rhoB * 3. * C66 / (4. * Pi);
    const double C509 = (C507 + 1.) * rhoB * 3. * C66 / (4. * Pi) - C508;
    const double C510 =
        C154 * C509 * 0.032 * xc_math::pow(C74, 3) * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.);
    const double C511 =
        (-(C506 + C510)) / xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 4);
    const double C512 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) - -0.1508e2 * xc_math::exp(-100. * C78) * C78;
    const double C513 = C148 * C512 * rhoB * 3. * C66 * 4. * Pi * 0.016 * xc_math::pow(C74, 3);
    const double C514 =
        (-C513) / xc_math::pow(4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.), 2);
    const double C515 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C516 = 0.048 * xc_math::pow(C74, 2) * (C515 + 1.) * rhoB * 3. * C66;
    const double C517 =
        Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2) * C146 * C516;
    const double C518 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C519 = 0.016 * xc_math::pow(C74, 3) * (C518 + 1.) * rhoB * 3. * C66;
    const double C520 =
        Pi * 0.032 * xc_math::pow(C74, 3) * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.);
    const double C521 =
        xc_math::pow(4. * Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2), 2);
    const double C522 = (4. * C517 - C146 * C519 * 4. * C520) / C521;
    const double C523 =
        (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) - -0.1508e2 * xc_math::exp(-100. * C78) * C78;
    const double C524 =
        C452 * C523 * rhoB * 3. * C66 / (4. * Pi * ((C92 + 0.004 * xc_math::pow(C74, 4)) + 1.));
    const double C525 = C92 + (0.2743 - 0.1508 * xc_math::exp(-100. * C78)) * C78;
    const double C526 = 0.016 * xc_math::pow(C74, 3) * (C525 + 1.) * rhoB * 3. * C66;
    const double C527 =
        C450 * C526 / (4. * Pi * xc_math::pow((C92 + 0.004 * xc_math::pow(C74, 4)) + 1., 2));
    matrix.upper[8] = ((C504 + ((C511 - C514) + C522) * C120) - C524) + C527;

    const double C528 = 2 * rhoA;
    const double C529 = 4 * sigmaAa;
    const double C530 = 1. / 3.;
    const double C531 = xc_math::pow(Pi, 2);
    const double C532 = C531 * C528;
    const double C533 = xc_math::sqrt(C529);
    const double C534 = 3. * C532;
    const double C535 = 7.7956 * C533;
    const double C536 = xc_math::pow(C534, C530);
    const double C537 = C536 * C528;
    const double C538 = C537 + 1e-16;
    const double C539 = 2. * C538;
    const double C540 = C533 / C539;
    const double C541 = C535 / C539;
    const double C542 = excgrid::internal::AsinhOverX(C541);
    const double C543 = excgrid::internal::AsinhOverXDerivX2(C541);
    const double C544 = xc_math::pow(C540, 2);
    const double C545 = xc_math::pow(C540, 4);
    const double C546 = xc_math::pow(C541, 2);
    const double C547 = 0.004 * C545;
    const double C548 = 0.008 * C544;
    const double C549 = 100 * C544;
    const double C550 = C544 * C542;
    const double C551 = C546 + 1;
    const double C552 = 1.53144562 * C550;
    const double C553 = -C549;
    const double C554 = xc_math::sqrt(C551);
    const double C555 = C552 + C547;
    const double C556 = 1 / C554;
    const double C557 = xc_math::exp(C553);
    const double C558 = 0.1508 * C557;
    const double C559 = C542 + C556;
    const double C560 = C555 + 1;
    const double C561 = xc_math::pow(C556, 3);
    const double C562 = 1.53144562 * C559;
    const double C563 = 0.2743 - C558;
    const double C564 = C561 / 2;
    const double C565 = C563 * C544;
    const double C566 = C543 - C564;
    const double C567 = C562 / 2;
    const double C568 = 0.930680627422304e2 * C566;
    const double C569 = C552 + C565;
    const double C570 = C567 + C548;
    const double C571 = C569 + 1;
    const double C572 = C568 / 2;
    matrix.upper[9] = (-(((C572 + 0.1508e2 * C557 * (2 - C549)) * C560 - C571 * (C572 + 0.008)) /
                             xc_math::pow(C560, 2) -
                         2 * (((C567 + C563) + 0.1508e2 * C557 * C544) * C560 - C571 * C570) *
                             C570 / xc_math::pow(C560, 3)) *
                       rhoA * 3. * C536 / (4. * Pi)) /
                      xc_math::pow(2 * C536 * rhoA + 1e-16, 4);

    matrix.upper[10] = 0;

    matrix.upper[11] = 0;

    matrix.upper[12] = 0;

    matrix.upper[13] = 0;

    const double C573 = 2 * rhoB;
    const double C574 = 4 * sigmaBb;
    const double C575 = 1. / 3.;
    const double C576 = xc_math::pow(Pi, 2);
    const double C577 = C576 * C573;
    const double C578 = xc_math::sqrt(C574);
    const double C579 = 3. * C577;
    const double C580 = 7.7956 * C578;
    const double C581 = xc_math::pow(C579, C575);
    const double C582 = C581 * C573;
    const double C583 = C582 + 1e-16;
    const double C584 = 2. * C583;
    const double C585 = C578 / C584;
    const double C586 = C580 / C584;
    const double C587 = excgrid::internal::AsinhOverX(C586);
    const double C588 = excgrid::internal::AsinhOverXDerivX2(C586);
    const double C589 = xc_math::pow(C585, 2);
    const double C590 = xc_math::pow(C585, 4);
    const double C591 = xc_math::pow(C586, 2);
    const double C592 = 0.004 * C590;
    const double C593 = 0.008 * C589;
    const double C594 = 100 * C589;
    const double C595 = C589 * C587;
    const double C596 = C591 + 1;
    const double C597 = 1.53144562 * C595;
    const double C598 = -C594;
    const double C599 = xc_math::sqrt(C596);
    const double C600 = C597 + C592;
    const double C601 = 1 / C599;
    const double C602 = xc_math::exp(C598);
    const double C603 = 0.1508 * C602;
    const double C604 = C587 + C601;
    const double C605 = C600 + 1;
    const double C606 = xc_math::pow(C601, 3);
    const double C607 = 1.53144562 * C604;
    const double C608 = 0.2743 - C603;
    const double C609 = C606 / 2;
    const double C610 = C608 * C589;
    const double C611 = C588 - C609;
    const double C612 = C607 / 2;
    const double C613 = 0.930680627422304e2 * C611;
    const double C614 = C597 + C610;
    const double C615 = C612 + C593;
    const double C616 = C614 + 1;
    const double C617 = C613 / 2;
    matrix.upper[14] = (-(((C617 + 0.1508e2 * C602 * (2 - C594)) * C605 - C616 * (C617 + 0.008)) /
                              xc_math::pow(C605, 2) -
                          2 * (((C612 + C608) + 0.1508e2 * C602 * C589) * C605 - C616 * C615) *
                              C615 / xc_math::pow(C605, 3)) *
                        rhoB * 3. * C581 / (4. * Pi)) /
                       xc_math::pow(2 * C581 * rhoB + 1e-16, 4);
}

} // namespace excgrid::device::kernels
