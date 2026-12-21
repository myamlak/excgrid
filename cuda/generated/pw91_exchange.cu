
// excgrid codegen source: the Perdew-Wang 1991 GGA exchange functional.
// Formula from the PW91 paper.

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

EXCGRID_HD void Pw91ExchangeSecondDerivatives(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb, double (&upper)[15]) {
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
    upper[0] = (((C230 + C254) - C256) - C258) - C262;

    upper[1] = 0;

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
    upper[2] = C343;

    upper[3] = 0;

    upper[4] = 0;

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
    upper[5] = ((C442 - C444) - C446) + C449;

    upper[6] = 0;

    upper[7] = 0;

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
    upper[8] = ((C504 + ((C511 - C514) + C522) * C120) - C524) + C527;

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
    upper[9] = (-(((C572 + 0.1508e2 * C557 * (2 - C549)) * C560 - C571 * (C572 + 0.008)) /
                      xc_math::pow(C560, 2) -
                  2 * (((C567 + C563) + 0.1508e2 * C557 * C544) * C560 - C571 * C570) * C570 /
                      xc_math::pow(C560, 3)) *
                rhoA * 3. * C536 / (4. * Pi)) /
               xc_math::pow(2 * C536 * rhoA + 1e-16, 4);

    upper[10] = 0;

    upper[11] = 0;

    upper[12] = 0;

    upper[13] = 0;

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
    upper[14] = (-(((C617 + 0.1508e2 * C602 * (2 - C594)) * C605 - C616 * (C617 + 0.008)) /
                       xc_math::pow(C605, 2) -
                   2 * (((C612 + C608) + 0.1508e2 * C602 * C589) * C605 - C616 * C615) * C615 /
                       xc_math::pow(C605, 3)) *
                 rhoB * 3. * C581 / (4. * Pi)) /
                xc_math::pow(2 * C581 * rhoB + 1e-16, 4);
}

EXCGRID_HD void Pw91ExchangeThirdDerivatives(double rhoA,
                                             double rhoB,
                                             double sigmaAa,
                                             double sigmaAb,
                                             double sigmaBb,
                                             PointThirdDerivativeTensor& tensor) {
    (void)sigmaAb;

    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;
    // The third tier differentiates the guarded radical three times; its s^4
    // chains underflow a 1e-300 guard, so this function uses a larger one,
    // still invisible above sigma ~ 1e-29.
    [[maybe_unused]] constexpr double SigmaGuard = 1e-45;

    if (rhoA + rhoB < 2. * std::numeric_limits<double>::epsilon())
    {
        return;
    }

    const double C727 = 2. * rhoA;
    const double C729 = 4. * SigmaGuard;
    const double C730 = 4. * sigmaAa;
    const double C732 = 1. / 3.;
    const double C733 = xc_math::pow(Pi, 2);
    const double C734 = C733 * C727;
    const double C736 = C730 + C729;
    const double C738 = 3. * C734;
    const double C740 = xc_math::sqrt(C736);
    const double C742 = 0.19645 * C740;
    const double C744 = 7.7956 * C740;
    const double C746 = xc_math::pow(C738, C732);
    const double C748 = C746 * C727;
    const double C750 = C748 + 1e-16;
    const double C752 = 2. * C750;
    const double C754 = C740 / C752;
    const double C756 = C744 / C752;
    const double C758 = xc_math::pow(C754, 2);
    const double C760 = xc_math::pow(C756, 2);
    const double C762 = C760 + 1.;
    const double C764 = xc_math::sqrt(C762);
    const double C766 = C756 + C764;
    const double C768 = xc_math::log(C766);
    const double C770 = C768 * C742;
    const double C772 = C770 / C752;
    const double C775 = 2.;
    const double C776 = C733 * C775;
    const double C777 = 3. * C776;
    const double C778 = C732 * xc_math::pow(C738, C732 - 1) * C777;
    const double C779 = C727 * C778 + C746 * C775;
    const double C780 = C779;
    const double C781 = 2. * C780;
    const double C782 = (-C781 * xc_math::sqrt(C736)) / xc_math::pow(C752, 2);
    const double C783 = (-C781 * C744) / xc_math::pow(C752, 2);
    const double C784 = 2 * C754 * C782;
    const double C785 = 2 * C756 * C783;
    const double C786 = C785;
    const double C787 = C783 + C786 / (2 * xc_math::sqrt(C762));
    const double C788 = C787 / C766;
    const double C789 = C742 * C788;
    const double C790 = C789 / C752 - C781 * C770 / xc_math::pow(C752, 2);
    const double C942 = C732 * (C732 - 1) * xc_math::pow(C738, C732 - 2) * xc_math::pow(C777, 2);
    const double C943 = (C778 * C775 + C727 * C942) + C775 * C778;
    const double C944 = C943;
    const double C945 = 2. * C944;
    const double C946 = C781 * C781 * xc_math::sqrt(C736) * 2 * C752 / xc_math::pow(C752, 4) -
                        C945 * xc_math::sqrt(C736) / xc_math::pow(C752, 2);
    const double C947 =
        C781 * C781 * C744 * 2 * C752 / xc_math::pow(C752, 4) - C945 * C744 / xc_math::pow(C752, 2);
    const double C948 = 2 * xc_math::pow(C782, 2) + 2 * C754 * C946;
    const double C949 = 2 * xc_math::pow(C783, 2) + 2 * C756 * C947;
    const double C950 = C949;
    const double C951 =
        (C947 + C950 / (2 * xc_math::sqrt(C762))) -
        xc_math::pow(C786, 2) / (xc_math::sqrt(C762) * xc_math::pow(2 * xc_math::sqrt(C762), 2));
    const double C952 = C951 / C766 - xc_math::pow(C787, 2) / xc_math::pow(C766, 2);
    const double C953 = C742 * C952;
    const double C954 = ((C953 / C752 + ((-C789) / xc_math::pow(C752, 2) -
                                         (-C781 * C770 * 2 * C752) / xc_math::pow(C752, 4)) *
                                            C781) -
                         C945 * C770 / xc_math::pow(C752, 2)) -
                        C789 * C781 / xc_math::pow(C752, 2);
    const double C833 = C732 * (C732 - 1) * xc_math::pow(C738, C732 - 2) * xc_math::pow(C777, 2);
    const double C834 = (C778 * C775 + C727 * C833) + C775 * C778;
    const double C835 = C834;
    const double C836 = 2. * C835;
    const double C837 = C781 * C781 * xc_math::sqrt(C736) * 2 * C752 / xc_math::pow(C752, 4) -
                        C836 * xc_math::sqrt(C736) / xc_math::pow(C752, 2);
    const double C838 =
        C781 * C781 * C744 * 2 * C752 / xc_math::pow(C752, 4) - C836 * C744 / xc_math::pow(C752, 2);
    const double C839 = 2 * xc_math::pow(C782, 2) + 2 * C754 * C837;
    const double C840 = 2 * xc_math::pow(C783, 2) + 2 * C756 * C838;
    const double C841 = C840;
    const double C842 =
        (C838 + C841 / (2 * xc_math::sqrt(C762))) -
        xc_math::pow(C786, 2) / (xc_math::sqrt(C762) * xc_math::pow(2 * xc_math::sqrt(C762), 2));
    const double C843 = C842 / C766 - xc_math::pow(C787, 2) / xc_math::pow(C766, 2);
    const double C844 = C742 * C843;
    const double C845 = ((C844 / C752 + ((-C789) / xc_math::pow(C752, 2) -
                                         (-C781 * C770 * 2 * C752) / xc_math::pow(C752, 4)) *
                                            C781) -
                         C836 * C770 / xc_math::pow(C752, 2)) -
                        C789 * C781 / xc_math::pow(C752, 2);
    const double C846 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C847 = (C846 + 1.) * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C849 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C851 = (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                        -0.1508e2 * xc_math::exp(-100. * C758) * C758;
    const double C853 = Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * C746;
    const double C854 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C855 = 4. * C853 - (C854 + 1.) * 3. * C746 * 4. * Pi;
    const double C857 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C858 = (C857 + 1.) * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C860 = rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C861 =
        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C782 * C860;
    const double C862 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C863 = (C862 + 1.) * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C864 = 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.);
    const double C865 = (C861 - C782 * C863 * C864) /
                        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C866 = Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C778 * 3. * rhoA;
    const double C867 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C868 = 4. * C866 - C778 * (C867 + 1.) * 3. * rhoA * 4. * Pi;
    const double C869 =
        C868 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C870 = 4. * Pi * rhoA * 3. * C746 - rhoA * 3. * C746 * 4. * Pi;
    const double C871 =
        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C790 * C870;
    const double C872 = Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * rhoA * 3. * C746;
    const double C873 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C874 = 4. * C872 - (C873 + 1.) * rhoA * 3. * C746 * 4. * Pi;
    const double C875 = 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.);
    const double C876 = (C871 - C790 * C874 * C875) /
                        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C877 = Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * C746;
    const double C878 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C879 = 4. * C877 - (C878 + 1.) * 3. * C746 * 4. * Pi;
    const double C880 =
        C879 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C881 = (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                        -0.1508e2 * xc_math::exp(-100. * C758) * C758;
    const double C882 = C784 * C881 * rhoA * 3. * C746 * 4. * Pi;
    const double C883 =
        C882 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C885 = (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                        -0.1508e2 * xc_math::exp(-100. * C758) * C758;
    const double C886 = C885 * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C887 =
        C782 * C886 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C888 = (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                        -0.1508e2 * xc_math::exp(-100. * C758) * C758;
    const double C889 =
        C778 * C888 * 3. * rhoA / (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.));
    const double C890 = xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758;
    const double C891 = 0.1508e2 * C890 - -0.1508e2 * xc_math::exp(-100. * C758);
    const double C892 =
        C784 * C891 * rhoA * 3. * C746 / (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.));
    const double C893 = (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                        -0.1508e2 * xc_math::exp(-100. * C758) * C758;
    const double C894 =
        C893 * 3. * C746 / (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.));
    const double C895 = (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                        -0.1508e2 * xc_math::exp(-100. * C758) * C758;
    const double C896 = C790 * C895 * rhoA * 3. * C746 * 4. * Pi;
    const double C897 =
        C896 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C898 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C899 = (C898 + 1.) * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C900 =
        C782 * C899 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C901 = (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                        -0.1508e2 * xc_math::exp(-100. * C758) * C758;
    const double C902 =
        C784 * C901 * 3. * rhoA / (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.));
    const double C903 = Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * rhoA;
    const double C904 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C905 = 4. * C903 - (C904 + 1.) * 3. * rhoA * 4. * Pi;
    const double C906 =
        C790 * C905 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C907 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C908 =
        3. * (C907 + 1.) / (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.));
    const double C910 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C911 = (C910 + 1.) * rhoA * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2);
    const double C912 =
        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C782 * C911;
    const double C913 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C914 = (C913 + 1.) * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C915 = Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
                        ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.);
    const double C916 = (C912 - C782 * C914 * 8. * C915) /
                        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C917 = Pi * 0.016 * xc_math::pow(C754, 3) * rhoA * 3. * C746;
    const double C918 =
        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C790 * 4. * C917;
    const double C919 = Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * rhoA * 3. * C746;
    const double C920 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C921 = 4. * C919 - (C920 + 1.) * rhoA * 3. * C746 * 4. * Pi;
    const double C922 = Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
                        ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.);
    const double C923 = (C918 - C790 * C921 * 8. * C922) /
                        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C924 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C925 = (C924 + 1.) * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C926 =
        C925 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C927 = (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                        -0.1508e2 * xc_math::exp(-100. * C758) * C758;
    const double C928 = C784 * C927 * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C929 =
        C928 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C930 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C931 = C778 * (C930 + 1.) * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C932 =
        C931 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C934 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C936 = (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                        -0.1508e2 * xc_math::exp(-100. * C758) * C758;
    const double C938 = Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * rhoA * 3. * C746;
    const double C939 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C940 = 4. * C938 - (C939 + 1.) * rhoA * 3. * C746 * 4. * Pi;
    const double C968 = C732 * (C732 - 1) * (C732 - 2) * xc_math::pow(C738, C732 - 3) *
                        xc_math::pow(C777, 2) * C777;
    const double C969 = (2 * C775 * C942 + C833 * C775) + C727 * C968;
    const double C970 = C969;
    const double C971 = 2. * C970;
    const double C972 =
        (C945 * (C781 * xc_math::sqrt(C736) * 2 * C752 + C781 * xc_math::sqrt(C736) * 2 * C752) /
             xc_math::pow(C752, 4) +
         ((xc_math::pow(C752, 4) * C781 * 2 * C781 * xc_math::sqrt(C736) -
           C781 * C781 * xc_math::sqrt(C736) * 2 * C752 * 4 * xc_math::pow(C752, 3)) /
              xc_math::pow(C752, 8) -
          (-C836 * xc_math::sqrt(C736) * 2 * C752) / xc_math::pow(C752, 4)) *
             C781) -
        C971 * xc_math::sqrt(C736) / xc_math::pow(C752, 2);
    const double C973 =
        (C945 * (C781 * C744 * 2 * C752 + C781 * C744 * 2 * C752) / xc_math::pow(C752, 4) +
         ((xc_math::pow(C752, 4) * C781 * 2 * C781 * C744 -
           C781 * C781 * C744 * 2 * C752 * 4 * xc_math::pow(C752, 3)) /
              xc_math::pow(C752, 8) -
          (-C836 * C744 * 2 * C752) / xc_math::pow(C752, 4)) *
             C781) -
        C971 * C744 / xc_math::pow(C752, 2);
    const double C974 = (4 * C782 * C946 + 2 * C837 * C782) + 2 * C754 * C972;
    const double C975 = (4 * C783 * C947 + 2 * C838 * C783) + 2 * C756 * C973;
    const double C976 = C975;
    const double C977 =
        ((C973 + C976 / (2 * xc_math::sqrt(C762))) +
         ((-C841 / xc_math::sqrt(C762)) / xc_math::pow(2 * xc_math::sqrt(C762), 2) -
          (-xc_math::pow(C786, 2) *
           (4 * C762 / xc_math::sqrt(C762) +
            xc_math::pow(2 * xc_math::sqrt(C762), 2) / (2 * xc_math::sqrt(C762)))) /
              xc_math::pow(xc_math::sqrt(C762) * xc_math::pow(2 * xc_math::sqrt(C762), 2), 2)) *
             C786) -
        C950 * 2 * C786 / (xc_math::sqrt(C762) * xc_math::pow(2 * xc_math::sqrt(C762), 2));
    const double C978 =
        (C977 / C766 + ((-C842) / xc_math::pow(C766, 2) -
                        (-xc_math::pow(C787, 2) * 2 * C766) / xc_math::pow(C766, 4)) *
                           C787) -
        C951 * 2 * C787 / xc_math::pow(C766, 2);
    const double C979 = C742 * C978;
    const double C980 =
        ((((C979 / C752 + ((((C789 * 2 * C752 / xc_math::pow(C752, 4) -
                              (C781 * C770 * 2 * C752 * 4 * xc_math::pow(C752, 3) -
                               xc_math::pow(C752, 4) * 2 * C781 * C770) /
                                  xc_math::pow(C752, 8)) *
                                 C781 -
                             C844 / xc_math::pow(C752, 2)) -
                            (-C836 * C770 * 2 * C752) / xc_math::pow(C752, 4)) -
                           (-C789 * C781 * 2 * C752) / xc_math::pow(C752, 4)) *
                              C781) +
           ((-C781) / xc_math::pow(C752, 2) - C781 / xc_math::pow(C752, 2)) * C953) +
          ((((-C789) / xc_math::pow(C752, 2) - (-C781 * C770 * 2 * C752) / xc_math::pow(C752, 4)) +
            C781 * C770 * 2 * C752 / xc_math::pow(C752, 4)) -
           C789 / xc_math::pow(C752, 2)) *
              C945) +
         (2 * C752 * xc_math::pow(C781, 2) / xc_math::pow(C752, 4) - C836 / xc_math::pow(C752, 2)) *
             C789) -
        C971 * C770 / xc_math::pow(C752, 2);
    const double C981 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                   C784;
    const double C982 = (3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C981 +
                         3. * (C846 + 1.) * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C778) +
                        (C846 + 1.) * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C983 =
        ((C946 * C847 + C982 * C782) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C782 * C847 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C782 * C847 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C984 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                   C784;
    const double C985 =
        ((C942 * 3. * (C849 + 1.) + C984 * 3. * C778) /
             (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.)) -
         C790 * C778 * 3. * (C849 + 1.) * 4. * Pi /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2)) -
        C782 * C778 * 3. * (C849 + 1.) * 4. * Pi * 0.016 * xc_math::pow(C754, 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C986 =
        (0.1508e2 * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758) -
         -0.1508e2 * xc_math::exp(-100. * C758)) *
        C784;
    const double C987 =
        (((C948 * C851 * 3. * C746 + C986 * C784 * 3. * C746) + C778 * C784 * 3. * C851) /
             (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.)) -
         C790 * C784 * C851 * 3. * C746 * 4. * Pi /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2)) -
        C782 * C784 * C851 * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C988 =
        (Pi * 3. * C746 * C790 + Pi * 0.016 * xc_math::pow(C754, 3) * 3. * C746 * C782) +
        3. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C778;
    const double C989 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                   C784;
    const double C990 =
        (4. * C988 - 3. * C746 * 4. * Pi * C989) - 3. * (C854 + 1.) * 4. * Pi * C778;
    const double C991 =
        ((C954 * C855 + C990 * C790) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C790 * C855 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C790 * C855 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C992 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                   C784;
    const double C993 =
        (((C857 + 1.) * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) +
          rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C992) +
         (C857 + 1.) * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C778) +
        (C857 + 1.) * rhoA * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C994 =
        ((C972 * C858 + C993 * C837) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C837 * C858 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C837 * C858 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C995 = (3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) +
                         3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C778) +
                        rhoA * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C996 =
        ((8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C782 * C860 * C790 +
          8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
              ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C782 * C860 * C782) +
         xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C860 * C946) +
        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C782 * C995;
    const double C997 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                   C784;
    const double C998 =
        (((C862 + 1.) * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) +
          rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C997) +
         (C862 + 1.) * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C778) +
        (C862 + 1.) * rhoA * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C999 =
        32. * xc_math::pow(Pi, 2) * C790 + 8. * Pi * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C782;
    const double C1000 =
        ((((C996 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4) -
            C946 * C863 * C864 /
                xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
           C998 * C782 * C864 /
               xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
          C999 * C782 * C863 /
              xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
         C790 * (C861 - C782 * C863 * C864) * 16. * Pi *
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 3) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 8)) -
        C782 * (C861 - C782 * C863 * C864) * 16. * Pi * 0.016 * xc_math::pow(C754, 3) *
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 8);
    const double C1001 = ((Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * C778 +
                           Pi * C778 * 3. * rhoA * C790) +
                          Pi * 0.016 * xc_math::pow(C754, 3) * C778 * 3. * rhoA * C782) +
                         Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * rhoA * C942;
    const double C1002 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1003 = ((4. * C1001 - C778 * 3. * (C867 + 1.) * 4. * Pi) -
                          (C867 + 1.) * 3. * rhoA * 4. * Pi * C942) -
                         C778 * 3. * rhoA * 4. * Pi * C1002;
    const double C1004 =
        (C1003 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C868 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C868 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1005 = (4. * Pi * 3. * C746 - 3. * C746 * 4. * Pi) +
                         (4. * Pi * 3. * rhoA - 3. * rhoA * 4. * Pi) * C778;
    const double C1006 =
        ((8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C790 * C870 * C790 +
          8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
              ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C790 * C870 * C782) +
         xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C870 * C954) +
        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C790 * C1005;
    const double C1007 = ((Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * C746 +
                           Pi * rhoA * 3. * C746 * C790) +
                          Pi * 0.016 * xc_math::pow(C754, 3) * rhoA * 3. * C746 * C782) +
                         Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * rhoA * C778;
    const double C1008 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1009 =
        ((4. * C1007 - (C873 + 1.) * 3. * C746 * 4. * Pi) - rhoA * 3. * C746 * 4. * Pi * C1008) -
        (C873 + 1.) * 3. * rhoA * 4. * Pi * C778;
    const double C1010 =
        32. * xc_math::pow(Pi, 2) * C790 + 8. * Pi * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C782;
    const double C1011 =
        ((((C1006 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4) -
            C954 * C874 * C875 /
                xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
           C1009 * C790 * C875 /
               xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
          C1010 * C790 * C874 /
              xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
         C790 * (C871 - C790 * C874 * C875) * 16. * Pi *
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 3) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 8)) -
        C782 * (C871 - C790 * C874 * C875) * 16. * Pi * 0.016 * xc_math::pow(C754, 3) *
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 8);
    const double C1012 =
        (Pi * 3. * C746 * C790 + Pi * 0.016 * xc_math::pow(C754, 3) * 3. * C746 * C782) +
        3. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C778;
    const double C1013 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1014 =
        (4. * C1012 - 3. * C746 * 4. * Pi * C1013) - 3. * (C878 + 1.) * 4. * Pi * C778;
    const double C1015 =
        (C1014 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C879 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C879 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1016 =
        (0.1508e2 * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758) -
         -0.1508e2 * xc_math::exp(-100. * C758)) *
        C784;
    const double C1017 =
        ((C784 * C881 * 3. * C746 * 4. * Pi + C881 * rhoA * 3. * C746 * 4. * Pi * C948) +
         C784 * rhoA * 3. * C746 * 4. * Pi * C1016) +
        C784 * C881 * 3. * rhoA * 4. * Pi * C778;
    const double C1018 =
        (C1017 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C882 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C882 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1019 =
        (((((((((C983 - C985) - C987) - C991) + C994) + C790 * C1000) - C790 * C1004) -
           C790 * C1011) -
          C790 * C1015) +
         C790 * C1018) +
        (C865 - (C869 + ((C876 + C880) - C883))) * C954;
    const double C1020 =
        (0.1508e2 * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758) -
         -0.1508e2 * xc_math::exp(-100. * C758)) *
        C784;
    const double C1021 = ((C885 * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) +
                           rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C1020) +
                          C885 * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C778) +
                         C885 * rhoA * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C1022 =
        ((C946 * C886 + C1021 * C782) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C782 * C886 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C782 * C886 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1023 =
        (0.1508e2 * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758) -
         -0.1508e2 * xc_math::exp(-100. * C758)) *
        C784;
    const double C1024 =
        (((C778 * 3. * C888 + C942 * C888 * 3. * rhoA) + C1023 * C778 * 3. * rhoA) /
             (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.)) -
         C790 * C778 * C888 * 3. * rhoA * 4. * Pi /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2)) -
        C782 * C778 * C888 * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C1025 =
        (-100. * xc_math::exp(-100. * C758) -
         100. * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758)) *
        C784;
    const double C1026 = 15.08 * C1025 - 0.1508e4 * xc_math::exp(-100. * C758) * C784;
    const double C1027 =
        ((((C784 * C891 * 3. * C746 + C948 * C891 * rhoA * 3. * C746) +
           C1026 * C784 * rhoA * 3. * C746) +
          C778 * C784 * C891 * 3. * rhoA) /
             (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.)) -
         C790 * C784 * C891 * rhoA * 3. * C746 * 4. * Pi /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2)) -
        C782 * C784 * C891 * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C1028 =
        (0.1508e2 * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758) -
         -0.1508e2 * xc_math::exp(-100. * C758)) *
        C784;
    const double C1029 =
        ((C1028 * 3. * C746 + C778 * 3. * C893) /
             (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.)) -
         C790 * C893 * 3. * C746 * 4. * Pi /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2)) -
        C782 * C893 * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C1030 =
        (0.1508e2 * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758) -
         -0.1508e2 * xc_math::exp(-100. * C758)) *
        C784;
    const double C1031 =
        ((C790 * C895 * 3. * C746 * 4. * Pi + C895 * rhoA * 3. * C746 * 4. * Pi * C954) +
         C790 * rhoA * 3. * C746 * 4. * Pi * C1030) +
        C790 * C895 * 3. * rhoA * 4. * Pi * C778;
    const double C1032 =
        (C1031 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C896 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C896 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1033 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1034 = (3. * (C898 + 1.) * 4. * Pi * 0.016 * xc_math::pow(C754, 3) +
                          3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C1033) +
                         (C898 + 1.) * 3. * rhoA * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C1035 =
        ((C946 * C899 + C1034 * C782) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C782 * C899 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C782 * C899 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1036 =
        (0.1508e2 * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758) -
         -0.1508e2 * xc_math::exp(-100. * C758)) *
        C784;
    const double C1037 =
        (((C784 * 3. * C901 + C948 * C901 * 3. * rhoA) + C1036 * C784 * 3. * rhoA) /
             (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.)) -
         C790 * C784 * C901 * 3. * rhoA * 4. * Pi /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2)) -
        C782 * C784 * C901 * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C1038 =
        (3. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) + Pi * 3. * rhoA * C790) +
        Pi * 0.016 * xc_math::pow(C754, 3) * 3. * rhoA * C782;
    const double C1039 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1040 = (4. * C1038 - 3. * (C904 + 1.) * 4. * Pi) - 3. * rhoA * 4. * Pi * C1039;
    const double C1041 =
        ((C954 * C905 + C1040 * C790) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C790 * C905 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C790 * C905 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1042 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1043 =
        (3. * C1042 / (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.)) -
         C790 * 3. * (C907 + 1.) * 4. * Pi /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2)) -
        C782 * 3. * (C907 + 1.) * 4. * Pi * 0.016 * xc_math::pow(C754, 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C1044 =
        ((((((((((C1019 + C784 * C1022) - C784 * C1024) - C784 * C1027) - C784 * C1029) +
              C784 * C1032) +
             (C887 - (C889 + (C892 + (C894 - C897)))) * C948) +
            C778 * C1035) -
           C778 * C1037) -
          C778 * C1041) -
         C778 * C1043) +
        (C900 - (C902 + (C906 + C908))) * C942;
    const double C1045 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1046 =
        (((C910 + 1.) * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) +
          rhoA * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C1045) +
         (C910 + 1.) * 3. * rhoA * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C778) +
        (C910 + 1.) * rhoA * 3. * C746 * 4. * Pi * 0.096 * C754 * C782;
    const double C1047 =
        ((8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C782 * C911 * C790 +
          8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
              ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C782 * C911 * C782) +
         xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C911 * C946) +
        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C782 * C1046;
    const double C1048 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1049 =
        (((C913 + 1.) * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) +
          rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C1048) +
         (C913 + 1.) * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C778) +
        (C913 + 1.) * rhoA * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C1050 = (4. * xc_math::pow(Pi * 0.016 * xc_math::pow(C754, 3), 2) +
                          Pi * 0.048 * xc_math::pow(C754, 2) * 4. * Pi *
                              ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.)) *
                             C782 +
                         Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi * C790;
    const double C1051 =
        ((((C1047 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4) -
            C946 * C914 * 8. * C915 /
                xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
           C1049 * C782 * 8. * C915 /
               xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
          C1050 * 8. * C782 * C914 /
              xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
         C790 * (C912 - C782 * C914 * 8. * C915) * 16. * Pi *
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 3) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 8)) -
        C782 * (C912 - C782 * C914 * 8. * C915) * 16. * Pi * 0.016 * xc_math::pow(C754, 3) *
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 8);
    const double C1052 = (Pi * 0.016 * xc_math::pow(C754, 3) * 3. * C746 +
                          Pi * 0.048 * xc_math::pow(C754, 2) * rhoA * 3. * C746 * C782) +
                         Pi * 0.016 * xc_math::pow(C754, 3) * 3. * rhoA * C778;
    const double C1053 =
        ((8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C790 * 4. * C917 *
              C790 +
          8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
              ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C790 * 4. * C917 * C782) +
         xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * 4. * C917 *
             C954) +
        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * 4. * C790 *
            C1052;
    const double C1054 = ((Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * C746 +
                           Pi * rhoA * 3. * C746 * C790) +
                          Pi * 0.016 * xc_math::pow(C754, 3) * rhoA * 3. * C746 * C782) +
                         Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * rhoA * C778;
    const double C1055 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1056 =
        ((4. * C1054 - (C920 + 1.) * 3. * C746 * 4. * Pi) - rhoA * 3. * C746 * 4. * Pi * C1055) -
        (C920 + 1.) * 3. * rhoA * 4. * Pi * C778;
    const double C1057 = (4. * xc_math::pow(Pi * 0.016 * xc_math::pow(C754, 3), 2) +
                          Pi * 0.048 * xc_math::pow(C754, 2) * 4. * Pi *
                              ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.)) *
                             C782 +
                         Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi * C790;
    const double C1058 =
        ((((C1053 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4) -
            C954 * C921 * 8. * C922 /
                xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
           C1056 * C790 * 8. * C922 /
               xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
          C1057 * 8. * C790 * C921 /
              xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
         C790 * (C918 - C790 * C921 * 8. * C922) * 16. * Pi *
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 3) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 8)) -
        C782 * (C918 - C790 * C921 * 8. * C922) * 16. * Pi * 0.016 * xc_math::pow(C754, 3) *
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 8);
    const double C1059 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1060 = (3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C1059 +
                          3. * (C924 + 1.) * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C778) +
                         (C924 + 1.) * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C1061 =
        (C1060 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C925 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C925 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1062 =
        (0.1508e2 * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758) -
         -0.1508e2 * xc_math::exp(-100. * C758)) *
        C784;
    const double C1063 =
        (((C784 * C927 * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) +
           C927 * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C948) +
          C784 * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C1062) +
         C784 * C927 * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C778) +
        C784 * C927 * rhoA * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C1064 =
        (C1063 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C928 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C928 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1065 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1066 =
        ((C778 * 3. * (C930 + 1.) * 4. * Pi * 0.016 * xc_math::pow(C754, 3) +
          (C930 + 1.) * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C942) +
         C778 * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C1065) +
        C778 * (C930 + 1.) * 3. * rhoA * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C1067 =
        (C1066 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C931 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C931 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1068 =
        ((((C782 * C1051 - C782 * C1058) + C782 * C1061) + C782 * C1064) + C782 * C1067) +
        (C916 - (((C923 - C926) - C929) - C932)) * C946;
    const double C1069 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1070 =
        (((C833 * 3. * (C934 + 1.) + C968 * (C934 + 1.) * 3. * rhoA) + C1069 * C833 * 3. * rhoA) /
             (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.)) -
         C790 * C833 * (C934 + 1.) * 3. * rhoA * 4. * Pi /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2)) -
        C782 * C833 * (C934 + 1.) * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C1071 =
        (0.1508e2 * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758) -
         -0.1508e2 * xc_math::exp(-100. * C758)) *
        C784;
    const double C1072 =
        ((((C839 * C936 * 3. * C746 + C974 * C936 * rhoA * 3. * C746) +
           C1071 * C839 * rhoA * 3. * C746) +
          C778 * C839 * C936 * 3. * rhoA) /
             (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.)) -
         C790 * C839 * C936 * rhoA * 3. * C746 * 4. * Pi /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2)) -
        C782 * C839 * C936 * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C1073 = ((Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * C746 +
                           Pi * rhoA * 3. * C746 * C790) +
                          Pi * 0.016 * xc_math::pow(C754, 3) * rhoA * 3. * C746 * C782) +
                         Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * rhoA * C778;
    const double C1074 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1075 =
        ((4. * C1073 - (C939 + 1.) * 3. * C746 * 4. * Pi) - rhoA * 3. * C746 * 4. * Pi * C1074) -
        (C939 + 1.) * 3. * rhoA * 4. * Pi * C778;
    const double C1076 =
        ((C980 * C940 + C1075 * C845) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C845 * C940 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C845 * C940 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    tensor.upper[0] = (((C1044 + C1068) - C1070) - C1072) - C1076;

    tensor.upper[1] = 0;

    const double C807 = 4.;
    const double C808 = C807;
    const double C809 = 0.19645 * C808 / (2 * xc_math::sqrt(C736));
    const double C810 = 7.7956 * C808 / (2 * xc_math::sqrt(C736));
    const double C811 = C808 / (2 * xc_math::sqrt(C736) * C752);
    const double C812 = C810 / C752;
    const double C813 = 2 * C754 * C811;
    const double C814 = 2 * C756 * C812;
    const double C815 = C814;
    const double C816 = C812 + C815 / (2 * xc_math::sqrt(C762));
    const double C817 = C816 / C766;
    const double C818 = C742 * C817 + C768 * C809;
    const double C819 = C818 / C752;
    const double C1158 =
        (-C781 * C808 * 2 * xc_math::sqrt(C736)) / xc_math::pow(2 * xc_math::sqrt(C736) * C752, 2);
    const double C1159 = (-C781 * C810) / xc_math::pow(C752, 2);
    const double C1160 = 2 * C811 * C782 + 2 * C754 * C1158;
    const double C1161 = 2 * C812 * C783 + 2 * C756 * C1159;
    const double C1162 = C1161;
    const double C1163 =
        (C1159 + C1162 / (2 * xc_math::sqrt(C762))) -
        C786 * C815 / (xc_math::sqrt(C762) * xc_math::pow(2 * xc_math::sqrt(C762), 2));
    const double C1164 = C1163 / C766 - C787 * C816 / xc_math::pow(C766, 2);
    const double C1165 = C742 * C1164 + C809 * C788;
    const double C1166 = C1165 / C752 - C781 * C818 / xc_math::pow(C752, 2);
    const double C1167 = C732 * (C732 - 1) * xc_math::pow(C738, C732 - 2) * xc_math::pow(C777, 2);
    const double C1168 = (C778 * C775 + C727 * C1167) + C775 * C778;
    const double C1169 = C1168;
    const double C1170 = 2. * C1169;
    const double C1171 = C781 * C781 * xc_math::sqrt(C736) * 2 * C752 / xc_math::pow(C752, 4) -
                         C1170 * xc_math::sqrt(C736) / xc_math::pow(C752, 2);
    const double C1172 = C781 * C781 * C744 * 2 * C752 / xc_math::pow(C752, 4) -
                         C1170 * C744 / xc_math::pow(C752, 2);
    const double C1173 = 2 * xc_math::pow(C782, 2) + 2 * C754 * C1171;
    const double C1174 = 2 * xc_math::pow(C783, 2) + 2 * C756 * C1172;
    const double C1175 = C1174;
    const double C1176 =
        (C1172 + C1175 / (2 * xc_math::sqrt(C762))) -
        xc_math::pow(C786, 2) / (xc_math::sqrt(C762) * xc_math::pow(2 * xc_math::sqrt(C762), 2));
    const double C1177 = C1176 / C766 - xc_math::pow(C787, 2) / xc_math::pow(C766, 2);
    const double C1178 = C742 * C1177;
    const double C1179 = ((C1178 / C752 + ((-C789) / xc_math::pow(C752, 2) -
                                           (-C781 * C770 * 2 * C752) / xc_math::pow(C752, 4)) *
                                              C781) -
                          C1170 * C770 / xc_math::pow(C752, 2)) -
                         C789 * C781 / xc_math::pow(C752, 2);
    const double C1077 =
        (-C781 * C808 * 2 * xc_math::sqrt(C736)) / xc_math::pow(2 * xc_math::sqrt(C736) * C752, 2);
    const double C1078 = (-C781 * C810) / xc_math::pow(C752, 2);
    const double C1079 = 2 * C811 * C782 + 2 * C754 * C1077;
    const double C1080 = 2 * C812 * C783 + 2 * C756 * C1078;
    const double C1081 = C1080;
    const double C1082 =
        (C1078 + C1081 / (2 * xc_math::sqrt(C762))) -
        C786 * C815 / (xc_math::sqrt(C762) * xc_math::pow(2 * xc_math::sqrt(C762), 2));
    const double C1083 = C1082 / C766 - C787 * C816 / xc_math::pow(C766, 2);
    const double C1084 = C742 * C1083 + C809 * C788;
    const double C1085 = C1084 / C752 - C781 * C818 / xc_math::pow(C752, 2);
    const double C1086 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C1087 = (C1086 + 1.) * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C1089 = (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                         -0.1508e2 * xc_math::exp(-100. * C758) * C758;
    const double C1091 = Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * C746;
    const double C1092 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C1093 = 4. * C1091 - (C1092 + 1.) * 3. * C746 * 4. * Pi;
    const double C1095 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C1096 = (C1095 + 1.) * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C1098 = rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C1099 =
        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C811 * C1098;
    const double C1100 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C1101 = (C1100 + 1.) * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C1102 = 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.);
    const double C1103 = (C1099 - C811 * C1101 * C1102) /
                         xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1104 = 4. * Pi * rhoA * 3. * C746 - rhoA * 3. * C746 * 4. * Pi;
    const double C1105 =
        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C819 * C1104;
    const double C1106 = Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * rhoA * 3. * C746;
    const double C1107 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C1108 = 4. * C1106 - (C1107 + 1.) * rhoA * 3. * C746 * 4. * Pi;
    const double C1109 = 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.);
    const double C1110 = (C1105 - C819 * C1108 * C1109) /
                         xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1111 = (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                         -0.1508e2 * xc_math::exp(-100. * C758) * C758;
    const double C1112 = C813 * C1111 * rhoA * 3. * C746 * 4. * Pi;
    const double C1113 =
        C1112 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C1115 = (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                         -0.1508e2 * xc_math::exp(-100. * C758) * C758;
    const double C1116 = C1115 * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C1117 =
        C811 * C1116 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C1118 = xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758;
    const double C1119 = 0.1508e2 * C1118 - -0.1508e2 * xc_math::exp(-100. * C758);
    const double C1120 =
        C813 * C1119 * rhoA * 3. * C746 / (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.));
    const double C1121 = (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                         -0.1508e2 * xc_math::exp(-100. * C758) * C758;
    const double C1122 = C819 * C1121 * rhoA * 3. * C746 * 4. * Pi;
    const double C1123 =
        C1122 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C1124 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C1125 = (C1124 + 1.) * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C1126 =
        C811 * C1125 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C1127 = (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                         -0.1508e2 * xc_math::exp(-100. * C758) * C758;
    const double C1128 =
        C813 * C1127 * 3. * rhoA / (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.));
    const double C1129 = Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * rhoA;
    const double C1130 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C1131 = 4. * C1129 - (C1130 + 1.) * 3. * rhoA * 4. * Pi;
    const double C1132 =
        C819 * C1131 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C1134 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C1135 = (C1134 + 1.) * rhoA * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2);
    const double C1136 =
        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C811 * C1135;
    const double C1137 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C1138 = (C1137 + 1.) * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C1139 = Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
                         ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.);
    const double C1140 = (C1136 - C811 * C1138 * 8. * C1139) /
                         xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1141 = Pi * 0.016 * xc_math::pow(C754, 3) * rhoA * 3. * C746;
    const double C1142 = xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) *
                         C819 * 4. * C1141;
    const double C1143 = Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * rhoA * 3. * C746;
    const double C1144 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C1145 = 4. * C1143 - (C1144 + 1.) * rhoA * 3. * C746 * 4. * Pi;
    const double C1146 = Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
                         ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.);
    const double C1147 = (C1142 - C819 * C1145 * 8. * C1146) /
                         xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1148 = (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                         -0.1508e2 * xc_math::exp(-100. * C758) * C758;
    const double C1149 = C813 * C1148 * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3);
    const double C1150 =
        C1149 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C1151 = (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                         -0.1508e2 * xc_math::exp(-100. * C758) * C758;
    const double C1153 = Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * rhoA * 3. * C746;
    const double C1154 = C772 + (0.2743 - 0.1508 * xc_math::exp(-100. * C758)) * C758;
    const double C1155 = 4. * C1153 - (C1154 + 1.) * rhoA * 3. * C746 * 4. * Pi;
    const double C1180 =
        C781 * C781 * C808 * 2 * xc_math::sqrt(C736) * 4 * xc_math::sqrt(C736) * 2 *
            xc_math::sqrt(C736) * C752 / xc_math::pow(2 * xc_math::sqrt(C736) * C752, 4) -
        C1170 * C808 * 2 * xc_math::sqrt(C736) / xc_math::pow(2 * xc_math::sqrt(C736) * C752, 2);
    const double C1181 = C781 * C781 * C810 * 2 * C752 / xc_math::pow(C752, 4) -
                         C1170 * C810 / xc_math::pow(C752, 2);
    const double C1182 =
        ((2 * C782 * C1158 + 2 * C811 * C1171) + 2 * C1077 * C782) + 2 * C754 * C1180;
    const double C1183 =
        ((2 * C783 * C1159 + 2 * C812 * C1172) + 2 * C1078 * C783) + 2 * C756 * C1181;
    const double C1184 = C1183;
    const double C1185 =
        (((C1181 + C1184 / (2 * xc_math::sqrt(C762))) +
          ((-C1081 / xc_math::sqrt(C762)) / xc_math::pow(2 * xc_math::sqrt(C762), 2) -
           (-C786 * C815 *
            (4 * C762 / xc_math::sqrt(C762) +
             xc_math::pow(2 * xc_math::sqrt(C762), 2) / (2 * xc_math::sqrt(C762)))) /
               xc_math::pow(xc_math::sqrt(C762) * xc_math::pow(2 * xc_math::sqrt(C762), 2), 2)) *
              C786) -
         C1175 * C815 / (xc_math::sqrt(C762) * xc_math::pow(2 * xc_math::sqrt(C762), 2))) -
        C1162 * C786 / (xc_math::sqrt(C762) * xc_math::pow(2 * xc_math::sqrt(C762), 2));
    const double C1186 = ((C1185 / C766 + ((-C1082) / xc_math::pow(C766, 2) -
                                           (-C787 * C816 * 2 * C766) / xc_math::pow(C766, 4)) *
                                              C787) -
                          C1176 * C816 / xc_math::pow(C766, 2)) -
                         C1163 * C787 / xc_math::pow(C766, 2);
    const double C1187 = C742 * C1186 + C809 * C1177;
    const double C1188 = ((C1187 / C752 + ((-C1084) / xc_math::pow(C752, 2) -
                                           (-C781 * C818 * 2 * C752) / xc_math::pow(C752, 4)) *
                                              C781) -
                          C1170 * C818 / xc_math::pow(C752, 2)) -
                         C1165 * C781 / xc_math::pow(C752, 2);
    const double C1189 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1190 = (3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C1189 +
                          3. * (C1086 + 1.) * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C778) +
                         (C1086 + 1.) * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C1191 =
        ((C1158 * C1087 + C1190 * C811) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C811 * C1087 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C811 * C1087 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1192 =
        (0.1508e2 * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758) -
         -0.1508e2 * xc_math::exp(-100. * C758)) *
        C784;
    const double C1193 =
        (((C1160 * C1089 * 3. * C746 + C1192 * C813 * 3. * C746) + C778 * C813 * 3. * C1089) /
             (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.)) -
         C790 * C813 * C1089 * 3. * C746 * 4. * Pi /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2)) -
        C782 * C813 * C1089 * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C1194 =
        (Pi * 3. * C746 * C790 + Pi * 0.016 * xc_math::pow(C754, 3) * 3. * C746 * C782) +
        3. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C778;
    const double C1195 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1196 =
        (4. * C1194 - 3. * C746 * 4. * Pi * C1195) - 3. * (C1092 + 1.) * 4. * Pi * C778;
    const double C1197 =
        ((C1166 * C1093 + C1196 * C819) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C819 * C1093 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C819 * C1093 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1198 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1199 =
        (((C1095 + 1.) * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) +
          rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C1198) +
         (C1095 + 1.) * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C778) +
        (C1095 + 1.) * rhoA * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C1200 =
        ((C1180 * C1096 + C1199 * C1077) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C1077 * C1096 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C1077 * C1096 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1201 = (3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) +
                          3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C778) +
                         rhoA * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C1202 =
        ((8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C811 * C1098 * C790 +
          8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
              ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C811 * C1098 * C782) +
         xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C1098 * C1158) +
        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C811 * C1201;
    const double C1203 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1204 =
        (((C1100 + 1.) * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) +
          rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C1203) +
         (C1100 + 1.) * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C778) +
        (C1100 + 1.) * rhoA * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C1205 =
        32. * xc_math::pow(Pi, 2) * C790 + 8. * Pi * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C782;
    const double C1206 =
        ((((C1202 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4) -
            C1158 * C1101 * C1102 /
                xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
           C1204 * C811 * C1102 /
               xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
          C1205 * C811 * C1101 /
              xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
         C790 * (C1099 - C811 * C1101 * C1102) * 16. * Pi *
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 3) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 8)) -
        C782 * (C1099 - C811 * C1101 * C1102) * 16. * Pi * 0.016 * xc_math::pow(C754, 3) *
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 8);
    const double C1207 = (4. * Pi * 3. * C746 - 3. * C746 * 4. * Pi) +
                         (4. * Pi * 3. * rhoA - 3. * rhoA * 4. * Pi) * C778;
    const double C1208 =
        ((8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C819 * C1104 * C790 +
          8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
              ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C819 * C1104 * C782) +
         xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C1104 * C1166) +
        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C819 * C1207;
    const double C1209 = ((Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * C746 +
                           Pi * rhoA * 3. * C746 * C790) +
                          Pi * 0.016 * xc_math::pow(C754, 3) * rhoA * 3. * C746 * C782) +
                         Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * rhoA * C778;
    const double C1210 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1211 =
        ((4. * C1209 - (C1107 + 1.) * 3. * C746 * 4. * Pi) - rhoA * 3. * C746 * 4. * Pi * C1210) -
        (C1107 + 1.) * 3. * rhoA * 4. * Pi * C778;
    const double C1212 =
        32. * xc_math::pow(Pi, 2) * C790 + 8. * Pi * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C782;
    const double C1213 =
        ((((C1208 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4) -
            C1166 * C1108 * C1109 /
                xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
           C1211 * C819 * C1109 /
               xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
          C1212 * C819 * C1108 /
              xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
         C790 * (C1105 - C819 * C1108 * C1109) * 16. * Pi *
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 3) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 8)) -
        C782 * (C1105 - C819 * C1108 * C1109) * 16. * Pi * 0.016 * xc_math::pow(C754, 3) *
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 8);
    const double C1214 =
        (0.1508e2 * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758) -
         -0.1508e2 * xc_math::exp(-100. * C758)) *
        C784;
    const double C1215 =
        ((C813 * C1111 * 3. * C746 * 4. * Pi + C1111 * rhoA * 3. * C746 * 4. * Pi * C1160) +
         C813 * rhoA * 3. * C746 * 4. * Pi * C1214) +
        C813 * C1111 * 3. * rhoA * 4. * Pi * C778;
    const double C1216 =
        (C1215 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C1112 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C1112 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1217 =
        ((((((C1191 - C1193) - C1197) + C1200) + C790 * C1206) - C790 * C1213) + C790 * C1216) +
        (C1103 - (C1110 - C1113)) * C1179;
    const double C1218 =
        (0.1508e2 * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758) -
         -0.1508e2 * xc_math::exp(-100. * C758)) *
        C784;
    const double C1219 = ((C1115 * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) +
                           rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C1218) +
                          C1115 * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C778) +
                         C1115 * rhoA * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C1220 =
        ((C1158 * C1116 + C1219 * C811) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C811 * C1116 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C811 * C1116 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1221 =
        (-100. * xc_math::exp(-100. * C758) -
         100. * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758)) *
        C784;
    const double C1222 = 15.08 * C1221 - 0.1508e4 * xc_math::exp(-100. * C758) * C784;
    const double C1223 =
        ((((C813 * C1119 * 3. * C746 + C1160 * C1119 * rhoA * 3. * C746) +
           C1222 * C813 * rhoA * 3. * C746) +
          C778 * C813 * C1119 * 3. * rhoA) /
             (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.)) -
         C790 * C813 * C1119 * rhoA * 3. * C746 * 4. * Pi /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2)) -
        C782 * C813 * C1119 * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C1224 =
        (0.1508e2 * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758) -
         -0.1508e2 * xc_math::exp(-100. * C758)) *
        C784;
    const double C1225 =
        ((C819 * C1121 * 3. * C746 * 4. * Pi + C1121 * rhoA * 3. * C746 * 4. * Pi * C1166) +
         C819 * rhoA * 3. * C746 * 4. * Pi * C1224) +
        C819 * C1121 * 3. * rhoA * 4. * Pi * C778;
    const double C1226 =
        (C1225 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C1122 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C1122 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1227 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1228 = (3. * (C1124 + 1.) * 4. * Pi * 0.016 * xc_math::pow(C754, 3) +
                          3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C1227) +
                         (C1124 + 1.) * 3. * rhoA * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C1229 =
        ((C1158 * C1125 + C1228 * C811) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C811 * C1125 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C811 * C1125 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1230 =
        (0.1508e2 * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758) -
         -0.1508e2 * xc_math::exp(-100. * C758)) *
        C784;
    const double C1231 =
        (((C813 * 3. * C1127 + C1160 * C1127 * 3. * rhoA) + C1230 * C813 * 3. * rhoA) /
             (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.)) -
         C790 * C813 * C1127 * 3. * rhoA * 4. * Pi /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2)) -
        C782 * C813 * C1127 * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C1232 =
        (3. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) + Pi * 3. * rhoA * C790) +
        Pi * 0.016 * xc_math::pow(C754, 3) * 3. * rhoA * C782;
    const double C1233 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1234 = (4. * C1232 - 3. * (C1130 + 1.) * 4. * Pi) - 3. * rhoA * 4. * Pi * C1233;
    const double C1235 =
        ((C1166 * C1131 + C1234 * C819) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C819 * C1131 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C819 * C1131 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1236 = (((((((C1217 + C784 * C1220) - C784 * C1223) + C784 * C1226) +
                             (C1117 - (C1120 - C1123)) * C1173) +
                            C778 * C1229) -
                           C778 * C1231) -
                          C778 * C1235) +
                         (C1126 - (C1128 + C1132)) * C1167;
    const double C1237 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1238 =
        (((C1134 + 1.) * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) +
          rhoA * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C1237) +
         (C1134 + 1.) * 3. * rhoA * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C778) +
        (C1134 + 1.) * rhoA * 3. * C746 * 4. * Pi * 0.096 * C754 * C782;
    const double C1239 =
        ((8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C811 * C1135 * C790 +
          8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
              ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C811 * C1135 * C782) +
         xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C1135 * C1158) +
        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * C811 * C1238;
    const double C1240 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1241 =
        (((C1137 + 1.) * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) +
          rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C1240) +
         (C1137 + 1.) * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C778) +
        (C1137 + 1.) * rhoA * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C1242 = (4. * xc_math::pow(Pi * 0.016 * xc_math::pow(C754, 3), 2) +
                          Pi * 0.048 * xc_math::pow(C754, 2) * 4. * Pi *
                              ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.)) *
                             C782 +
                         Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi * C790;
    const double C1243 =
        ((((C1239 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4) -
            C1158 * C1138 * 8. * C1139 /
                xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
           C1241 * C811 * 8. * C1139 /
               xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
          C1242 * 8. * C811 * C1138 /
              xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
         C790 * (C1136 - C811 * C1138 * 8. * C1139) * 16. * Pi *
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 3) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 8)) -
        C782 * (C1136 - C811 * C1138 * 8. * C1139) * 16. * Pi * 0.016 * xc_math::pow(C754, 3) *
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 8);
    const double C1244 = (Pi * 0.016 * xc_math::pow(C754, 3) * 3. * C746 +
                          Pi * 0.048 * xc_math::pow(C754, 2) * rhoA * 3. * C746 * C782) +
                         Pi * 0.016 * xc_math::pow(C754, 3) * 3. * rhoA * C778;
    const double C1245 =
        ((8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C819 * 4. * C1141 *
              C790 +
          8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
              ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * C819 * 4. * C1141 * C782) +
         xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * 4. * C1141 *
             C1166) +
        xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) * 4. * C819 *
            C1244;
    const double C1246 = ((Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * C746 +
                           Pi * rhoA * 3. * C746 * C790) +
                          Pi * 0.016 * xc_math::pow(C754, 3) * rhoA * 3. * C746 * C782) +
                         Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * rhoA * C778;
    const double C1247 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1248 =
        ((4. * C1246 - (C1144 + 1.) * 3. * C746 * 4. * Pi) - rhoA * 3. * C746 * 4. * Pi * C1247) -
        (C1144 + 1.) * 3. * rhoA * 4. * Pi * C778;
    const double C1249 = (4. * xc_math::pow(Pi * 0.016 * xc_math::pow(C754, 3), 2) +
                          Pi * 0.048 * xc_math::pow(C754, 2) * 4. * Pi *
                              ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.)) *
                             C782 +
                         Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi * C790;
    const double C1250 =
        ((((C1245 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4) -
            C1166 * C1145 * 8. * C1146 /
                xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
           C1248 * C819 * 8. * C1146 /
               xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
          C1249 * 8. * C819 * C1145 /
              xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
         C790 * (C1142 - C819 * C1145 * 8. * C1146) * 16. * Pi *
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 3) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 8)) -
        C782 * (C1142 - C819 * C1145 * 8. * C1146) * 16. * Pi * 0.016 * xc_math::pow(C754, 3) *
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 8);
    const double C1251 =
        (0.1508e2 * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758) -
         -0.1508e2 * xc_math::exp(-100. * C758)) *
        C784;
    const double C1252 =
        (((C813 * C1148 * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) +
           C1148 * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C1160) +
          C813 * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C1251) +
         C813 * C1148 * 3. * rhoA * 4. * Pi * 0.016 * xc_math::pow(C754, 3) * C778) +
        C813 * C1148 * rhoA * 3. * C746 * 4. * Pi * 0.048 * xc_math::pow(C754, 2) * C782;
    const double C1253 =
        (C1252 / xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C1149 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C1149 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1254 =
        (0.1508e2 * (xc_math::exp(-100. * C758) - 100. * xc_math::exp(-100. * C758) * C758) -
         -0.1508e2 * xc_math::exp(-100. * C758)) *
        C784;
    const double C1255 =
        ((((C1079 * C1151 * 3. * C746 + C1182 * C1151 * rhoA * 3. * C746) +
           C1254 * C1079 * rhoA * 3. * C746) +
          C778 * C1079 * C1151 * 3. * rhoA) /
             (4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.)) -
         C790 * C1079 * C1151 * rhoA * 3. * C746 * 4. * Pi /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2)) -
        C782 * C1079 * C1151 * rhoA * 3. * C746 * 4. * Pi * 0.016 * xc_math::pow(C754, 3) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2);
    const double C1256 = ((Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * C746 +
                           Pi * rhoA * 3. * C746 * C790) +
                          Pi * 0.016 * xc_math::pow(C754, 3) * rhoA * 3. * C746 * C782) +
                         Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) * 3. * rhoA * C778;
    const double C1257 = C790 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C758)) -
                                 -0.1508e2 * xc_math::exp(-100. * C758) * C758) *
                                    C784;
    const double C1258 =
        ((4. * C1256 - (C1154 + 1.) * 3. * C746 * 4. * Pi) - rhoA * 3. * C746 * 4. * Pi * C1257) -
        (C1154 + 1.) * 3. * rhoA * 4. * Pi * C778;
    const double C1259 =
        ((C1188 * C1155 + C1258 * C1085) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 2) -
         C790 * C1085 * C1155 * 8. * Pi * 4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4)) -
        C782 * C1085 * C1155 * 8. * Pi * 0.016 * xc_math::pow(C754, 3) * 4. * Pi *
            ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C772 + 0.004 * xc_math::pow(C754, 4)) + 1.), 4);
    const double C1260 = (((((C1236 + C782 * C1243) - C782 * C1250) + C782 * C1253) +
                           (C1140 - (C1147 - C1150)) * C1171) -
                          C1255) -
                         C1259;
    tensor.upper[4] = C1260;

    tensor.upper[10] = 0;

    tensor.upper[20] = 0;

    tensor.upper[2] = 0;

    tensor.upper[5] = 0;

    tensor.upper[11] = 0;

    tensor.upper[21] = 0;

    const double C1309 = 2 * rhoA;
    const double C1310 = 4. * Pi;
    const double C1311 = 4 * sigmaAa;
    const double C1312 = -2. / 3.;
    const double C1313 = 1. / 3.;
    const double C1314 = xc_math::pow(Pi, 2);
    const double C1315 = 6. * C1314;
    const double C1316 = C1314 * C1309;
    const double C1317 = xc_math::sqrt(C1311);
    const double C1318 = 3. * C1316;
    const double C1319 = 7.7956 * C1317;
    const double C1320 = 0.155912e2 * C1317;
    const double C1321 = xc_math::pow(C1318, C1312);
    const double C1322 = xc_math::pow(C1318, C1313);
    const double C1323 = 2 * C1322;
    const double C1324 = 3. * C1322;
    const double C1325 = C1321 * C1315;
    const double C1326 = C1322 * C1309;
    const double C1327 = C1322 * rhoA;
    const double C1328 = 2 * C1327;
    const double C1329 = rhoA * C1324;
    const double C1330 = rhoA * C1325;
    const double C1331 = C1326 + 1e-16;
    const double C1332 = 2 * C1330;
    const double C1333 = 2. * C1331;
    const double C1334 = C1328 + 1e-16;
    const double C1335 = C1317 / C1333;
    const double C1336 = C1319 / C1333;
    const double C1337 = C1332 / 3.;
    const double C1338 = xc_math::pow(C1333, 2);
    const double C1339 = xc_math::pow(C1333, 3);
    const double C1340 = C1331 * C1338;
    const double C1341 = C1323 + C1337;
    const double C1342 = excgrid::internal::AsinhOverX(C1336);
    const double C1343 = excgrid::internal::AsinhOverXDerivX2(C1336);
    const double C1344 = excgrid::internal::AsinhOverXDeriv2X2(C1336);
    const double C1345 = xc_math::pow(C1335, 2);
    const double C1346 = xc_math::pow(C1335, 3);
    const double C1347 = xc_math::pow(C1335, 4);
    const double C1348 = xc_math::pow(C1336, 2);
    const double C1349 = 0.004 * C1347;
    const double C1350 = 0.008 * C1345;
    const double C1351 = 2. * C1340;
    const double C1352 = 2. * C1341;
    const double C1353 = 100 * C1345;
    const double C1354 = C1341 * C1311;
    const double C1355 = C1343 * C1320;
    const double C1356 = C1344 * C1320;
    const double C1357 = C1345 * C1342;
    const double C1358 = C1348 + 1;
    const double C1359 = -400. * C1354;
    const double C1360 = -4. * C1354;
    const double C1361 = -0.032 * C1354;
    const double C1362 = 1.53144562 * C1357;
    const double C1363 = C1317 * C1352;
    const double C1364 = 2 - C1353;
    const double C1365 = -C1353;
    const double C1366 = xc_math::sqrt(C1358);
    const double C1367 = -4 * C1363;
    const double C1368 = 2 * C1366;
    const double C1369 = 7.7956 * C1363;
    const double C1370 = C1342 * C1360;
    const double C1371 = C1363 * C1319;
    const double C1372 = C1362 + C1349;
    const double C1373 = 1 / C1366;
    const double C1374 = C1361 / C1351;
    const double C1375 = xc_math::exp(C1365);
    const double C1376 = -0.155912e2 * C1371;
    const double C1377 = 0.1508 * C1375;
    const double C1378 = 0.467736e2 * C1371;
    const double C1379 = C1340 * C1368;
    const double C1380 = C1346 * C1367;
    const double C1381 = C1355 * C1369;
    const double C1382 = C1356 * C1369;
    const double C1383 = C1375 * C1345;
    const double C1384 = C1375 * C1359;
    const double C1385 = C1375 * C1364;
    const double C1386 = C1342 + C1373;
    const double C1387 = C1372 + 1;
    const double C1388 = C1370 / C1351;
    const double C1389 = xc_math::pow(C1373, 2);
    const double C1390 = xc_math::pow(C1373, 3);
    const double C1391 = -0.1508 * C1384;
    const double C1392 = 0.004 * C1380;
    const double C1393 = 1.53144562 * C1386;
    const double C1394 = 0.1508e2 * C1383;
    const double C1395 = 0.1508e2 * C1385;
    const double C1396 = C1379 * C1358;
    const double C1397 = C1389 * C1378;
    const double C1398 = 0.2743 - C1377;
    const double C1399 = -C1381;
    const double C1400 = -C1382;
    const double C1401 = C1390 / 2;
    const double C1402 = xc_math::pow(C1387, 2);
    const double C1403 = xc_math::pow(C1387, 3);
    const double C1404 = 2. * C1396;
    const double C1405 = 4. * C1396;
    const double C1406 = C1345 * C1391;
    const double C1407 = C1398 * C1345;
    const double C1408 = C1398 * C1360;
    const double C1409 = C1343 - C1401;
    const double C1410 = C1392 / C1338;
    const double C1411 = C1393 / 2;
    const double C1412 = C1399 / C1339;
    const double C1413 = C1400 / C1339;
    const double C1414 = 0.930680627422304e2 * C1409;
    const double C1415 = C1345 * C1412;
    const double C1416 = C1362 + C1407;
    const double C1417 = C1411 + C1350;
    const double C1418 = C1411 + C1398;
    const double C1419 = C1376 / C1404;
    const double C1420 = C1397 / C1405;
    const double C1421 = C1406 / C1351;
    const double C1422 = C1408 / C1351;
    const double C1423 = C1415 + C1388;
    const double C1424 = C1416 + 1;
    const double C1425 = C1418 + C1394;
    const double C1426 = C1412 - C1419;
    const double C1427 = C1413 - C1420;
    const double C1428 = C1422 - C1421;
    const double C1429 = C1414 / 2;
    const double C1430 = 1.53144562 * C1423;
    const double C1431 = 1.53144562 * C1426;
    const double C1432 = 0.930680627422304e2 * C1427;
    const double C1433 = C1424 * C1417;
    const double C1434 = C1425 * C1387;
    const double C1435 = C1429 + 0.008;
    const double C1436 = C1429 + C1395;
    const double C1437 = C1424 * C1435;
    const double C1438 = C1436 * C1387;
    const double C1439 = C1430 + C1410;
    const double C1440 = C1430 + C1428;
    const double C1441 = C1434 - C1433;
    const double C1442 = C1431 / 2;
    const double C1443 = C1441 * C1417;
    const double C1444 = C1442 + C1374;
    const double C1445 = C1438 - C1437;
    const double C1446 = 2 * C1443;
    const double C1447 = C1445 / C1402;
    const double C1448 = C1446 / C1403;
    const double C1449 = C1447 - C1448;
    tensor.upper[7] =
        (8 * (C1322 + C1330 / 3.) * xc_math::pow(C1334, 3) * C1449 * C1329 / C1310 -
         xc_math::pow(C1334, 4) *
             (C1449 * (rhoA * 3. * C1325 / 3. + C1324) +
              ((C1402 * ((C1436 * C1439 +
                          (C1432 / 2 + -0.1508e2 * (C1364 * C1384 + C1384) / C1351) * C1387) -
                         (C1424 * C1432 / 2 + C1440 * C1435)) -
                C1445 * 2 * C1439 * C1387) /
                   xc_math::pow(C1387, 4) -
               (C1403 * 2 *
                    (C1441 * C1444 + ((C1425 * C1439 + ((C1442 - C1391 / C1351) +
                                                        0.1508e2 * (C1375 * C1360 / C1351 -
                                                                    C1345 * C1384 / C1351)) *
                                                           C1387) -
                                      (C1424 * C1444 + C1440 * C1417)) *
                                         C1417) -
                2 * C1443 * 3 * C1439 * C1402) /
                   xc_math::pow(C1387, 6)) *
                  C1329) /
             C1310) /
        xc_math::pow(C1334, 8);

    tensor.upper[13] = 0;

    tensor.upper[23] = 0;

    tensor.upper[16] = 0;

    tensor.upper[26] = 0;

    const double C1468 = 2 * rhoB;
    const double C1469 = 4 * sigmaBb;
    const double C1470 = 0.930680627422304e2 * 0;
    const double C1471 = 1. / 3.;
    const double C1472 = xc_math::pow(Pi, 2);
    const double C1473 = C1472 * C1468;
    const double C1474 = xc_math::sqrt(C1469);
    const double C1475 = 3. * C1473;
    const double C1476 = 7.7956 * C1474;
    const double C1477 = xc_math::pow(C1475, C1471);
    const double C1478 = C1477 * C1468;
    const double C1479 = C1478 + 1e-16;
    const double C1480 = 2. * C1479;
    const double C1481 = C1474 / C1480;
    const double C1482 = C1476 / C1480;
    const double C1483 = excgrid::internal::AsinhOverX(C1482);
    const double C1484 = xc_math::pow(C1481, 2);
    const double C1485 = xc_math::pow(C1481, 4);
    const double C1486 = 0.004 * C1485;
    const double C1487 = 100 * C1484;
    const double C1488 = C1484 * C1483;
    const double C1489 = 1.53144562 * C1488;
    const double C1490 = -C1487;
    const double C1491 = C1489 + C1486;
    const double C1492 = xc_math::exp(C1490);
    const double C1493 = C1491 + 1;
    tensor
        .upper[30] = (-((((0.930680627422304e2 * (excgrid::internal::AsinhOverXDerivX2(C1482) - xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C1482, 2) + 1), 3) / 2) / 2 + 0.1508e2 * C1492 * (2 - C1487)) * 1.53144562 * C1484 * 0 + C1493 * C1470 / 2) - (((C1489 + (0.2743 - 0.1508 * C1492) * C1484) + 1) * C1470 / 2 + 1.53144562 * C1484 * 0 * (0.930680627422304e2 * (excgrid::internal::AsinhOverXDerivX2(C1482) - xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C1482, 2) + 1), 3) / 2) / 2 + 0.008))) / xc_math::pow(C1493, 2) - 2 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            ((((1.53144562 * (C1483 + 1 / xc_math::sqrt(xc_math::pow(C1482, 2) + 1)) / 2 + (0.2743 - 0.1508 * C1492)) + 0.1508e2 * C1492 * C1484) * C1493 - ((C1489 + (0.2743 - 0.1508 * C1492) * C1484) + 1) * (1.53144562 * (C1483 + 1 / xc_math::sqrt(xc_math::pow(C1482, 2) + 1)) / 2 + 0.008 * C1484)) * 1.53144562 * 0 / 2 + ((((1.53144562 * (C1483 + 1 / xc_math::sqrt(xc_math::pow(C1482, 2) + 1)) / 2 + (0.2743 - 0.1508 * C1492)) + 0.1508e2 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   C1492 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   C1484) *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         C1484 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         0 +
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     C1493 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         0 /
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         2) -
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    (((C1489 + (0.2743 - 0.1508 * C1492) * C1484) + 1) * 1.53144562 * 0 / 2 + 1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  C1484 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  0 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  (1.53144562 * (C1483 + 1 / xc_math::sqrt(xc_math::pow(C1482, 2) + 1)) / 2 + 0.008 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  C1484))) *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       (1.53144562 * (C1483 + 1 / xc_math::sqrt(xc_math::pow(C1482, 2) + 1)) / 2 + 0.008 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       C1484)) /
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            xc_math::pow(
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                C1493,
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                3)) *
                      rhoB * 3. * C1477 / (4. * Pi)) /
                     xc_math::pow(2 * C1477 * rhoB + 1e-16, 4);

    const double C728 = 2. * rhoB;
    const double C731 = 4. * sigmaBb;
    const double C735 = C733 * C728;
    const double C737 = C731 + C729;
    const double C739 = 3. * C735;
    const double C741 = xc_math::sqrt(C737);
    const double C743 = 0.19645 * C741;
    const double C745 = 7.7956 * C741;
    const double C747 = xc_math::pow(C739, C732);
    const double C749 = C747 * C728;
    const double C751 = C749 + 1e-16;
    const double C753 = 2. * C751;
    const double C755 = C741 / C753;
    const double C757 = C745 / C753;
    const double C759 = xc_math::pow(C755, 2);
    const double C761 = xc_math::pow(C757, 2);
    const double C763 = C761 + 1.;
    const double C765 = xc_math::sqrt(C763);
    const double C767 = C757 + C765;
    const double C769 = xc_math::log(C767);
    const double C771 = C769 * C743;
    const double C773 = C771 / C753;
    const double C791 = 2.;
    const double C792 = C733 * C791;
    const double C793 = 3. * C792;
    const double C794 = C732 * xc_math::pow(C739, C732 - 1) * C793;
    const double C795 = C728 * C794 + C747 * C791;
    const double C796 = C795;
    const double C797 = 2. * C796;
    const double C798 = (-C797 * xc_math::sqrt(C737)) / xc_math::pow(C753, 2);
    const double C799 = (-C797 * C745) / xc_math::pow(C753, 2);
    const double C800 = 2 * C755 * C798;
    const double C801 = 2 * C757 * C799;
    const double C802 = C801;
    const double C803 = C799 + C802 / (2 * xc_math::sqrt(C763));
    const double C804 = C803 / C767;
    const double C805 = C743 * C804;
    const double C806 = C805 / C753 - C797 * C771 / xc_math::pow(C753, 2);
    const double C1602 = C732 * (C732 - 1) * xc_math::pow(C739, C732 - 2) * xc_math::pow(C793, 2);
    const double C1603 = (C794 * C791 + C728 * C1602) + C791 * C794;
    const double C1604 = C1603;
    const double C1605 = 2. * C1604;
    const double C1606 = C797 * C797 * xc_math::sqrt(C737) * 2 * C753 / xc_math::pow(C753, 4) -
                         C1605 * xc_math::sqrt(C737) / xc_math::pow(C753, 2);
    const double C1607 = C797 * C797 * C745 * 2 * C753 / xc_math::pow(C753, 4) -
                         C1605 * C745 / xc_math::pow(C753, 2);
    const double C1608 = 2 * xc_math::pow(C798, 2) + 2 * C755 * C1606;
    const double C1609 = 2 * xc_math::pow(C799, 2) + 2 * C757 * C1607;
    const double C1610 = C1609;
    const double C1611 =
        (C1607 + C1610 / (2 * xc_math::sqrt(C763))) -
        xc_math::pow(C802, 2) / (xc_math::sqrt(C763) * xc_math::pow(2 * xc_math::sqrt(C763), 2));
    const double C1612 = C1611 / C767 - xc_math::pow(C803, 2) / xc_math::pow(C767, 2);
    const double C1613 = C743 * C1612;
    const double C1614 = ((C1613 / C753 + ((-C805) / xc_math::pow(C753, 2) -
                                           (-C797 * C771 * 2 * C753) / xc_math::pow(C753, 4)) *
                                              C797) -
                          C1605 * C771 / xc_math::pow(C753, 2)) -
                         C805 * C797 / xc_math::pow(C753, 2);
    const double C1494 = C732 * (C732 - 1) * xc_math::pow(C739, C732 - 2) * xc_math::pow(C793, 2);
    const double C1495 = (C794 * C791 + C728 * C1494) + C791 * C794;
    const double C1496 = C1495;
    const double C1497 = 2. * C1496;
    const double C1498 = C797 * C797 * xc_math::sqrt(C737) * 2 * C753 / xc_math::pow(C753, 4) -
                         C1497 * xc_math::sqrt(C737) / xc_math::pow(C753, 2);
    const double C1499 = C797 * C797 * C745 * 2 * C753 / xc_math::pow(C753, 4) -
                         C1497 * C745 / xc_math::pow(C753, 2);
    const double C1500 = 2 * xc_math::pow(C798, 2) + 2 * C755 * C1498;
    const double C1501 = 2 * xc_math::pow(C799, 2) + 2 * C757 * C1499;
    const double C1502 = C1501;
    const double C1503 =
        (C1499 + C1502 / (2 * xc_math::sqrt(C763))) -
        xc_math::pow(C802, 2) / (xc_math::sqrt(C763) * xc_math::pow(2 * xc_math::sqrt(C763), 2));
    const double C1504 = C1503 / C767 - xc_math::pow(C803, 2) / xc_math::pow(C767, 2);
    const double C1505 = C743 * C1504;
    const double C1506 = ((C1505 / C753 + ((-C805) / xc_math::pow(C753, 2) -
                                           (-C797 * C771 * 2 * C753) / xc_math::pow(C753, 4)) *
                                              C797) -
                          C1497 * C771 / xc_math::pow(C753, 2)) -
                         C805 * C797 / xc_math::pow(C753, 2);
    const double C1507 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1508 = ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * C747 / (4. * Pi);
    const double C1509 = C806 * ((C1507 + 1.) * 3. * C747 / (4. * Pi) - C1508);
    const double C1510 = (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                         -0.1508e2 * xc_math::exp(-100. * C759) * C759;
    const double C1513 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1515 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1516 = C798 * 0.016 * xc_math::pow(C755, 3) * (C1515 + 1.) * 3. * C747;
    const double C1518 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1519 = ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * rhoB * 3. * C747;
    const double C1520 = (C1518 + 1.) * rhoB * 3. * C747 / (4. * Pi) - C1519 / (4. * Pi);
    const double C1522 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1523 = ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * rhoB * 3. * C747;
    const double C1524 = (C1522 + 1.) * rhoB * 3. * C747 / (4. * Pi) - C1523 / (4. * Pi);
    const double C1525 = C806 * C1524 * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.);
    const double C1526 = Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * C747;
    const double C1527 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1528 = 4. * C1526 - (C1527 + 1.) * 3. * C747 * 4. * Pi;
    const double C1529 =
        C1528 / xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1530 =
        (-C1525) / xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4) - C1529;
    const double C1531 = (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                         -0.1508e2 * xc_math::exp(-100. * C759) * C759;
    const double C1532 = C800 * C1531 * rhoB * 3. * C747 * 4. * Pi;
    const double C1533 =
        (-C1532) / xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1534 = Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C794 * 3. * rhoB;
    const double C1535 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1536 = 4. * C1534 - C794 * (C1535 + 1.) * 3. * rhoB * 4. * Pi;
    const double C1537 =
        C1536 / xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1538 = C798 * 0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747;
    const double C1539 = Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C1538;
    const double C1540 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1541 = 0.016 * xc_math::pow(C755, 3) * (C1540 + 1.) * rhoB * 3. * C747;
    const double C1542 =
        C798 * C1541 * 4. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.);
    const double C1543 =
        xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2), 2);
    const double C1544 = ((C1530 - C1533) - C1537) + (4. * C1539 - C1542) / C1543;
    const double C1545 = (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                         -0.1508e2 * xc_math::exp(-100. * C759) * C759;
    const double C1546 = C806 * C1545 * rhoB * 3. * C747 /
                         (4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2));
    const double C1547 = (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                         -0.1508e2 * xc_math::exp(-100. * C759) * C759;
    const double C1548 =
        C1547 * 3. * C747 / (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.));
    const double C1549 = xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759;
    const double C1550 = 0.1508e2 * C1549 - -0.1508e2 * xc_math::exp(-100. * C759);
    const double C1551 =
        C800 * C1550 * rhoB * 3. * C747 / (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.));
    const double C1552 = (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                         -0.1508e2 * xc_math::exp(-100. * C759) * C759;
    const double C1553 =
        C794 * C1552 * 3. * rhoB / (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.));
    const double C1554 = (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                         -0.1508e2 * xc_math::exp(-100. * C759) * C759;
    const double C1555 = 0.016 * xc_math::pow(C755, 3) * C1554 * rhoB * 3. * C747;
    const double C1556 =
        C798 * C1555 / (4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2));
    const double C1558 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1559 = ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * rhoB / (4. * Pi);
    const double C1560 = C806 * ((C1558 + 1.) * 3. * rhoB / (4. * Pi) - C1559);
    const double C1561 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1562 =
        3. * (C1561 + 1.) / (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.));
    const double C1563 =
        C1560 / xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) - C1562;
    const double C1564 = (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                         -0.1508e2 * xc_math::exp(-100. * C759) * C759;
    const double C1565 =
        C800 * C1564 * 3. * rhoB / (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.));
    const double C1566 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1567 = C798 * 0.016 * xc_math::pow(C755, 3) * (C1566 + 1.) * 3. * rhoB;
    const double C1568 =
        C1567 / (4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2));
    const double C1569 = C806 * 0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747;
    const double C1570 =
        xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C1569 / (4. * Pi);
    const double C1571 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1572 = ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * rhoB * 3. * C747;
    const double C1573 = (C1571 + 1.) * rhoB * 3. * C747 / (4. * Pi) - C1572 / (4. * Pi);
    const double C1574 =
        0.032 * xc_math::pow(C755, 3) * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.);
    const double C1575 = (-(C1570 + C806 * C1573 * C1574)) /
                         xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4);
    const double C1576 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1577 = (C1576 + 1.) * 3. * C747 * 4. * Pi * 0.016 * xc_math::pow(C755, 3);
    const double C1578 =
        (-C1577) / xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1579 = (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                         -0.1508e2 * xc_math::exp(-100. * C759) * C759;
    const double C1580 = C800 * C1579 * rhoB * 3. * C747 * 4. * Pi * 0.016 * xc_math::pow(C755, 3);
    const double C1581 =
        (-C1580) / xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1582 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1583 = C794 * (C1582 + 1.) * 3. * rhoB * 4. * Pi * 0.016 * xc_math::pow(C755, 3);
    const double C1584 =
        (-C1583) / xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1585 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1586 = 0.048 * xc_math::pow(C755, 2) * (C1585 + 1.) * rhoB * 3. * C747;
    const double C1587 =
        Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C798 * C1586;
    const double C1588 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1589 = 0.016 * xc_math::pow(C755, 3) * (C1588 + 1.) * rhoB * 3. * C747;
    const double C1590 =
        0.032 * xc_math::pow(C755, 3) * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.);
    const double C1591 = 4. * C1587 - C798 * C1589 * 4. * Pi * C1590;
    const double C1592 =
        xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2), 2);
    const double C1594 = (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                         -0.1508e2 * xc_math::exp(-100. * C759) * C759;
    const double C1596 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1599 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1600 = 0.016 * xc_math::pow(C755, 3) * (C1599 + 1.) * rhoB * 3. * C747;
    const double C1628 = C732 * (C732 - 1) * (C732 - 2) * xc_math::pow(C739, C732 - 3) *
                         xc_math::pow(C793, 2) * C793;
    const double C1629 = (2 * C791 * C1602 + C1494 * C791) + C728 * C1628;
    const double C1630 = C1629;
    const double C1631 = 2. * C1630;
    const double C1632 =
        (C1605 * (C797 * xc_math::sqrt(C737) * 2 * C753 + C797 * xc_math::sqrt(C737) * 2 * C753) /
             xc_math::pow(C753, 4) +
         ((xc_math::pow(C753, 4) * C797 * 2 * C797 * xc_math::sqrt(C737) -
           C797 * C797 * xc_math::sqrt(C737) * 2 * C753 * 4 * xc_math::pow(C753, 3)) /
              xc_math::pow(C753, 8) -
          (-C1497 * xc_math::sqrt(C737) * 2 * C753) / xc_math::pow(C753, 4)) *
             C797) -
        C1631 * xc_math::sqrt(C737) / xc_math::pow(C753, 2);
    const double C1633 =
        (C1605 * (C797 * C745 * 2 * C753 + C797 * C745 * 2 * C753) / xc_math::pow(C753, 4) +
         ((xc_math::pow(C753, 4) * C797 * 2 * C797 * C745 -
           C797 * C797 * C745 * 2 * C753 * 4 * xc_math::pow(C753, 3)) /
              xc_math::pow(C753, 8) -
          (-C1497 * C745 * 2 * C753) / xc_math::pow(C753, 4)) *
             C797) -
        C1631 * C745 / xc_math::pow(C753, 2);
    const double C1634 = (4 * C798 * C1606 + 2 * C1498 * C798) + 2 * C755 * C1632;
    const double C1635 = (4 * C799 * C1607 + 2 * C1499 * C799) + 2 * C757 * C1633;
    const double C1636 = C1635;
    const double C1637 =
        ((C1633 + C1636 / (2 * xc_math::sqrt(C763))) +
         ((-C1502 / xc_math::sqrt(C763)) / xc_math::pow(2 * xc_math::sqrt(C763), 2) -
          (-xc_math::pow(C802, 2) *
           (4 * C763 / xc_math::sqrt(C763) +
            xc_math::pow(2 * xc_math::sqrt(C763), 2) / (2 * xc_math::sqrt(C763)))) /
              xc_math::pow(xc_math::sqrt(C763) * xc_math::pow(2 * xc_math::sqrt(C763), 2), 2)) *
             C802) -
        C1610 * 2 * C802 / (xc_math::sqrt(C763) * xc_math::pow(2 * xc_math::sqrt(C763), 2));
    const double C1638 =
        (C1637 / C767 + ((-C1503) / xc_math::pow(C767, 2) -
                         (-xc_math::pow(C803, 2) * 2 * C767) / xc_math::pow(C767, 4)) *
                            C803) -
        C1611 * 2 * C803 / xc_math::pow(C767, 2);
    const double C1639 = C743 * C1638;
    const double C1640 =
        ((((C1639 / C753 + ((((C805 * 2 * C753 / xc_math::pow(C753, 4) -
                               (C797 * C771 * 2 * C753 * 4 * xc_math::pow(C753, 3) -
                                xc_math::pow(C753, 4) * 2 * C797 * C771) /
                                   xc_math::pow(C753, 8)) *
                                  C797 -
                              C1505 / xc_math::pow(C753, 2)) -
                             (-C1497 * C771 * 2 * C753) / xc_math::pow(C753, 4)) -
                            (-C805 * C797 * 2 * C753) / xc_math::pow(C753, 4)) *
                               C797) +
           ((-C797) / xc_math::pow(C753, 2) - C797 / xc_math::pow(C753, 2)) * C1613) +
          ((((-C805) / xc_math::pow(C753, 2) - (-C797 * C771 * 2 * C753) / xc_math::pow(C753, 4)) +
            C797 * C771 * 2 * C753 / xc_math::pow(C753, 4)) -
           C805 / xc_math::pow(C753, 2)) *
              C1605) +
         (2 * C753 * xc_math::pow(C797, 2) / xc_math::pow(C753, 4) -
          C1497 / xc_math::pow(C753, 2)) *
             C805) -
        C1631 * C771 / xc_math::pow(C753, 2);
    const double C1641 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1642 = ((C806 * 3. * C747 + C798 * 0.016 * xc_math::pow(C755, 3) * 3. * C747) +
                          C794 * 3. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) /
                         (4. * Pi);
    const double C1643 = ((((C1507 + 1.) * 3. * C747 / (4. * Pi) - C1508) * C1614 +
                           C1641 * C806 * 3. * C747 / (4. * Pi)) +
                          C794 * C806 * 3. * (C1507 + 1.) / (4. * Pi)) -
                         C806 * C1642;
    const double C1644 =
        (0.1508e2 * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759) -
         -0.1508e2 * xc_math::exp(-100. * C759)) *
        C800;
    const double C1645 =
        (((C1608 * C1510 * 3. * C747 + C1644 * C800 * 3. * C747) + C794 * C800 * 3. * C1510) /
             (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) -
         C806 * C800 * C1510 * 3. * C747 * 4. * Pi /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) -
        C798 * C800 * C1510 * 3. * C747 * 4. * Pi * 0.016 * xc_math::pow(C755, 3) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1646 = ((C1643 / xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) -
                           C806 * C1509 * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
                               xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) -
                          C798 * C1509 * 0.032 * xc_math::pow(C755, 3) *
                              ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
                              xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) -
                         C1645;
    const double C1647 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1648 =
        ((C1602 * 3. * (C1513 + 1.) + C1647 * 3. * C794) /
             (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) -
         C806 * C794 * 3. * (C1513 + 1.) * 4. * Pi /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) -
        C798 * C794 * 3. * (C1513 + 1.) * 4. * Pi * 0.016 * xc_math::pow(C755, 3) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1649 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1650 =
        ((0.016 * xc_math::pow(C755, 3) * (C1515 + 1.) * 3. * C747 * C1606 +
          0.048 * xc_math::pow(C755, 2) * (C1515 + 1.) * 3. * C747 * xc_math::pow(C798, 2)) +
         C798 * 0.016 * xc_math::pow(C755, 3) * 3. * C747 * C1649) +
        C798 * 0.016 * xc_math::pow(C755, 3) * 3. * (C1515 + 1.) * C794;
    const double C1651 =
        (C1650 / (4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2)) -
         C806 * C1516 * 4. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2),
                          2)) -
        C798 * C1516 * 4. * Pi * 0.032 * xc_math::pow(C755, 3) *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2), 2);
    const double C1652 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1653 =
        ((((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * C747 + rhoB * 3. * C747 * C806) +
         0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C798) +
        ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * rhoB * C794;
    const double C1654 =
        (((C1518 + 1.) * 3. * C747 + C1652 * rhoB * 3. * C747) + C794 * (C1518 + 1.) * 3. * rhoB) /
            (4. * Pi) -
        C1653 / (4. * Pi);
    const double C1655 =
        ((C1640 * C1520 + C1654 * C1506) /
             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) -
         C806 * C1506 * C1520 * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) -
        C798 * C1506 * C1520 * 0.032 * xc_math::pow(C755, 3) *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4);
    const double C1656 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1657 =
        ((((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * C747 + rhoB * 3. * C747 * C806) +
         0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C798) +
        ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * rhoB * C794;
    const double C1658 =
        (((C1522 + 1.) * 3. * C747 + C1656 * rhoB * 3. * C747) + C794 * (C1522 + 1.) * 3. * rhoB) /
            (4. * Pi) -
        C1657 / (4. * Pi);
    const double C1659 = ((C1524 * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C1614 +
                           C806 * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C1658) +
                          2. * C1524 * xc_math::pow(C806, 2)) +
                         C806 * C1524 * 0.032 * xc_math::pow(C755, 3) * C798;
    const double C1660 =
        (Pi * 3. * C747 * C806 + Pi * 0.016 * xc_math::pow(C755, 3) * 3. * C747 * C798) +
        3. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C794;
    const double C1661 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1662 =
        (4. * C1660 - 3. * C747 * 4. * Pi * C1661) - 3. * (C1527 + 1.) * 4. * Pi * C794;
    const double C1663 =
        (C1662 / xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2) -
         C806 * C1528 * 8. * Pi * 4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 4)) -
        C798 * C1528 * 8. * Pi * 0.016 * xc_math::pow(C755, 3) * 4. * Pi *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 4);
    const double C1664 =
        ((C806 * C1525 * 4. * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 3) /
              xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 8) -
          C1659 / xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) +
         C798 * C1525 * 0.064 * xc_math::pow(C755, 3) *
             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 3) /
             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 8)) -
        C1663;
    const double C1665 =
        (0.1508e2 * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759) -
         -0.1508e2 * xc_math::exp(-100. * C759)) *
        C800;
    const double C1666 =
        ((C800 * C1531 * 3. * C747 * 4. * Pi + C1531 * rhoB * 3. * C747 * 4. * Pi * C1608) +
         C800 * rhoB * 3. * C747 * 4. * Pi * C1665) +
        C800 * C1531 * 3. * rhoB * 4. * Pi * C794;
    const double C1667 =
        (C806 * C1532 * 8. * Pi * 4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 4) -
         C1666 / xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) +
        C798 * C1532 * 8. * Pi * 0.016 * xc_math::pow(C755, 3) * 4. * Pi *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 4);
    const double C1668 = ((Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * C794 +
                           Pi * C794 * 3. * rhoB * C806) +
                          Pi * 0.016 * xc_math::pow(C755, 3) * C794 * 3. * rhoB * C798) +
                         Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * rhoB * C1602;
    const double C1669 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1670 = ((4. * C1668 - C794 * 3. * (C1535 + 1.) * 4. * Pi) -
                          (C1535 + 1.) * 3. * rhoB * 4. * Pi * C1602) -
                         C794 * 3. * rhoB * 4. * Pi * C1669;
    const double C1671 =
        (C1670 / xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2) -
         C806 * C1536 * 8. * Pi * 4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 4)) -
        C798 * C1536 * 8. * Pi * 0.016 * xc_math::pow(C755, 3) * 4. * Pi *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 4);
    const double C1672 =
        ((C798 * 0.016 * xc_math::pow(C755, 3) * 3. * C747 +
          0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C1606) +
         0.048 * xc_math::pow(C755, 2) * rhoB * 3. * C747 * xc_math::pow(C798, 2)) +
        C798 * 0.016 * xc_math::pow(C755, 3) * 3. * rhoB * C794;
    const double C1673 = (Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C1538 * C806 +
                          Pi * 0.032 * xc_math::pow(C755, 3) *
                              ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C1538 * C798) +
                         Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C1672;
    const double C1674 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1675 = ((0.016 * xc_math::pow(C755, 3) * (C1540 + 1.) * 3. * C747 +
                           0.048 * xc_math::pow(C755, 2) * (C1540 + 1.) * rhoB * 3. * C747 * C798) +
                          0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C1674) +
                         0.016 * xc_math::pow(C755, 3) * (C1540 + 1.) * 3. * rhoB * C794;
    const double C1676 =
        ((C1541 * 4. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C1606 +
          C798 * 4. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C1675) +
         C798 * C1541 * 8. * Pi * C806) +
        C798 * C1541 * 4. * Pi * 0.032 * xc_math::pow(C755, 3) * C798;
    const double C1677 = 8. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 4. * Pi *
                             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C806 +
                         8. * Pi * 0.032 * xc_math::pow(C755, 3) *
                             ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 4. * Pi *
                             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C798;
    const double C1678 = ((((C1664 - C1667) - C1671) + 4. * C1673 / C1543) - C1676 / C1543) +
                         C1677 * (C1542 - 4. * C1539) / xc_math::pow(C1543, 2);
    const double C1679 =
        (0.1508e2 * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759) -
         -0.1508e2 * xc_math::exp(-100. * C759)) *
        C800;
    const double C1680 =
        ((((C806 * C1545 * 3. * C747 + C1614 * C1545 * rhoB * 3. * C747) +
           C1679 * C806 * rhoB * 3. * C747) +
          C794 * C806 * C1545 * 3. * rhoB) /
             (4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2)) -
         C806 * C806 * C1545 * rhoB * 3. * C747 * 4. * Pi * 2. *
             ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2),
                          2)) -
        C798 * C806 * C1545 * rhoB * 3. * C747 * 4. * Pi * 0.032 * xc_math::pow(C755, 3) *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2), 2);
    const double C1681 =
        (0.1508e2 * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759) -
         -0.1508e2 * xc_math::exp(-100. * C759)) *
        C800;
    const double C1682 =
        ((C1681 * 3. * C747 + C794 * 3. * C1547) /
             (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) -
         C806 * C1547 * 3. * C747 * 4. * Pi /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) -
        C798 * C1547 * 3. * C747 * 4. * Pi * 0.016 * xc_math::pow(C755, 3) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1683 =
        (-100. * xc_math::exp(-100. * C759) -
         100. * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759)) *
        C800;
    const double C1684 = 15.08 * C1683 - 0.1508e4 * xc_math::exp(-100. * C759) * C800;
    const double C1685 =
        ((((C800 * C1550 * 3. * C747 + C1608 * C1550 * rhoB * 3. * C747) +
           C1684 * C800 * rhoB * 3. * C747) +
          C794 * C800 * C1550 * 3. * rhoB) /
             (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) -
         C806 * C800 * C1550 * rhoB * 3. * C747 * 4. * Pi /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) -
        C798 * C800 * C1550 * rhoB * 3. * C747 * 4. * Pi * 0.016 * xc_math::pow(C755, 3) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1686 =
        (0.1508e2 * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759) -
         -0.1508e2 * xc_math::exp(-100. * C759)) *
        C800;
    const double C1687 =
        (((C794 * 3. * C1552 + C1602 * C1552 * 3. * rhoB) + C1686 * C794 * 3. * rhoB) /
             (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) -
         C806 * C794 * C1552 * 3. * rhoB * 4. * Pi /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) -
        C798 * C794 * C1552 * 3. * rhoB * 4. * Pi * 0.016 * xc_math::pow(C755, 3) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1688 =
        (0.1508e2 * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759) -
         -0.1508e2 * xc_math::exp(-100. * C759)) *
        C800;
    const double C1689 = ((0.016 * xc_math::pow(C755, 3) * C1554 * 3. * C747 +
                           0.048 * xc_math::pow(C755, 2) * C1554 * rhoB * 3. * C747 * C798) +
                          0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C1688) +
                         0.016 * xc_math::pow(C755, 3) * C1554 * 3. * rhoB * C794;
    const double C1690 =
        ((C1606 * C1555 + C1689 * C798) /
             (4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2)) -
         C806 * C798 * C1555 * 4. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2),
                          2)) -
        C798 * C798 * C1555 * 4. * Pi * 0.032 * xc_math::pow(C755, 3) *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2), 2);
    const double C1691 =
        ((((((((((C1646 - C1648) + C1651) + C1655) + C806 * C1678) + C1544 * C1614) +
             C800 * C1680) -
            C800 * C1682) -
           C800 * C1685) -
          C800 * C1687) +
         C800 * C1690) +
        ((((C1546 - C1548) - C1551) - C1553) + C1556) * C1608;
    const double C1692 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1693 = ((3. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) + C806 * 3. * rhoB) +
                          C798 * 0.016 * xc_math::pow(C755, 3) * 3. * rhoB) /
                         (4. * Pi);
    const double C1694 = ((C806 * 3. * (C1558 + 1.) / (4. * Pi) +
                           ((C1558 + 1.) * 3. * rhoB / (4. * Pi) - C1559) * C1614) +
                          C1692 * C806 * 3. * rhoB / (4. * Pi)) -
                         C806 * C1693;
    const double C1695 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1696 =
        (3. * C1695 / (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) -
         C806 * 3. * (C1561 + 1.) * 4. * Pi /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) -
        C798 * 3. * (C1561 + 1.) * 4. * Pi * 0.016 * xc_math::pow(C755, 3) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1697 = ((C1694 / xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) -
                           C806 * C1560 * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
                               xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) -
                          C798 * C1560 * 0.032 * xc_math::pow(C755, 3) *
                              ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
                              xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) -
                         C1696;
    const double C1698 =
        (0.1508e2 * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759) -
         -0.1508e2 * xc_math::exp(-100. * C759)) *
        C800;
    const double C1699 =
        (((C800 * 3. * C1564 + C1608 * C1564 * 3. * rhoB) + C1698 * C800 * 3. * rhoB) /
             (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) -
         C806 * C800 * C1564 * 3. * rhoB * 4. * Pi /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) -
        C798 * C800 * C1564 * 3. * rhoB * 4. * Pi * 0.016 * xc_math::pow(C755, 3) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1700 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1701 =
        ((C798 * 0.016 * xc_math::pow(C755, 3) * 3. * (C1566 + 1.) +
          0.016 * xc_math::pow(C755, 3) * (C1566 + 1.) * 3. * rhoB * C1606) +
         0.048 * xc_math::pow(C755, 2) * (C1566 + 1.) * 3. * rhoB * xc_math::pow(C798, 2)) +
        C798 * 0.016 * xc_math::pow(C755, 3) * 3. * rhoB * C1700;
    const double C1702 =
        (C1701 / (4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2)) -
         C806 * C1567 * 4. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2),
                          2)) -
        C798 * C1567 * 4. * Pi * 0.032 * xc_math::pow(C755, 3) *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2), 2);
    const double C1703 = ((C806 * 0.016 * xc_math::pow(C755, 3) * 3. * C747 +
                           0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C1614) +
                          C806 * 0.048 * xc_math::pow(C755, 2) * rhoB * 3. * C747 * C798) +
                         C806 * 0.016 * xc_math::pow(C755, 3) * 3. * rhoB * C794;
    const double C1704 = ((C806 * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C1569 +
                           C798 * 0.032 * xc_math::pow(C755, 3) *
                               ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C1569) +
                          C1703 * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2)) /
                         (4. * Pi);
    const double C1705 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1706 =
        ((((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * C747 + rhoB * 3. * C747 * C806) +
         0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C798) +
        ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * rhoB * C794;
    const double C1707 =
        (((C1571 + 1.) * 3. * C747 + C1705 * rhoB * 3. * C747) + C794 * (C1571 + 1.) * 3. * rhoB) /
            (4. * Pi) -
        C1706 / (4. * Pi);
    const double C1708 =
        0.032 *
            (0.016 * xc_math::pow(C755, 6) +
             3 * xc_math::pow(C755, 2) * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) *
            C798 +
        0.032 * xc_math::pow(C755, 3) * C806;
    const double C1709 =
        (((((-C1614 * C1573 * C1574) /
                xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4) -
            C1704 / xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) -
           C1707 * C806 * C1574 / xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) -
          C1708 * C806 * C1573 / xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) +
         C806 * (C1570 + C806 * C1573 * C1574) * 4. *
             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 3) /
             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 8)) +
        C798 * (C1570 + C806 * C1573 * C1574) * 0.064 * xc_math::pow(C755, 3) *
            xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 3) /
            xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 8);
    const double C1710 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1711 = (3. * C747 * 4. * Pi * 0.016 * xc_math::pow(C755, 3) * C1710 +
                          3. * (C1576 + 1.) * 4. * Pi * 0.016 * xc_math::pow(C755, 3) * C794) +
                         (C1576 + 1.) * 3. * C747 * 4. * Pi * 0.048 * xc_math::pow(C755, 2) * C798;
    const double C1712 =
        (C806 * C1577 * 8. * Pi * 4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 4) -
         C1711 / xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) +
        C798 * C1577 * 8. * Pi * 0.016 * xc_math::pow(C755, 3) * 4. * Pi *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 4);
    const double C1713 =
        (0.1508e2 * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759) -
         -0.1508e2 * xc_math::exp(-100. * C759)) *
        C800;
    const double C1714 =
        (((C800 * C1579 * 3. * C747 * 4. * Pi * 0.016 * xc_math::pow(C755, 3) +
           C1579 * rhoB * 3. * C747 * 4. * Pi * 0.016 * xc_math::pow(C755, 3) * C1608) +
          C800 * rhoB * 3. * C747 * 4. * Pi * 0.016 * xc_math::pow(C755, 3) * C1713) +
         C800 * C1579 * 3. * rhoB * 4. * Pi * 0.016 * xc_math::pow(C755, 3) * C794) +
        C800 * C1579 * rhoB * 3. * C747 * 4. * Pi * 0.048 * xc_math::pow(C755, 2) * C798;
    const double C1715 =
        (C806 * C1580 * 8. * Pi * 4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 4) -
         C1714 / xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) +
        C798 * C1580 * 8. * Pi * 0.016 * xc_math::pow(C755, 3) * 4. * Pi *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 4);
    const double C1716 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1717 =
        ((C794 * 3. * (C1582 + 1.) * 4. * Pi * 0.016 * xc_math::pow(C755, 3) +
          (C1582 + 1.) * 3. * rhoB * 4. * Pi * 0.016 * xc_math::pow(C755, 3) * C1602) +
         C794 * 3. * rhoB * 4. * Pi * 0.016 * xc_math::pow(C755, 3) * C1716) +
        C794 * (C1582 + 1.) * 3. * rhoB * 4. * Pi * 0.048 * xc_math::pow(C755, 2) * C798;
    const double C1718 =
        (C806 * C1583 * 8. * Pi * 4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 4) -
         C1717 / xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) +
        C798 * C1583 * 8. * Pi * 0.016 * xc_math::pow(C755, 3) * 4. * Pi *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 4);
    const double C1719 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1720 = ((0.048 * xc_math::pow(C755, 2) * (C1585 + 1.) * 3. * C747 +
                           0.096 * C755 * (C1585 + 1.) * rhoB * 3. * C747 * C798) +
                          0.048 * xc_math::pow(C755, 2) * rhoB * 3. * C747 * C1719) +
                         0.048 * xc_math::pow(C755, 2) * (C1585 + 1.) * 3. * rhoB * C794;
    const double C1721 =
        ((Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C798 * C1586 * C806 +
          Pi * 0.032 * xc_math::pow(C755, 3) * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) *
              C798 * C1586 * C798) +
         Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C1586 * C1606) +
        Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C798 * C1720;
    const double C1722 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1723 = ((0.016 * xc_math::pow(C755, 3) * (C1588 + 1.) * 3. * C747 +
                           0.048 * xc_math::pow(C755, 2) * (C1588 + 1.) * rhoB * 3. * C747 * C798) +
                          0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C1722) +
                         0.016 * xc_math::pow(C755, 3) * (C1588 + 1.) * 3. * rhoB * C794;
    const double C1724 =
        0.032 *
            (0.016 * xc_math::pow(C755, 6) +
             3 * xc_math::pow(C755, 2) * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) *
            C798 +
        0.032 * xc_math::pow(C755, 3) * C806;
    const double C1725 =
        ((4. * C1721 - C1589 * 4. * Pi * C1590 * C1606) - C798 * 4. * Pi * C1590 * C1723) -
        C798 * C1589 * 4. * Pi * C1724;
    const double C1726 = 8. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 4. * Pi *
                             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C806 +
                         8. * Pi * 0.032 * xc_math::pow(C755, 3) *
                             ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 4. * Pi *
                             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C798;
    const double C1727 =
        (((((C798 * C1709 - C798 * C1712) - C798 * C1715) - C798 * C1718) + C1725 * C798 / C1592) -
         C1726 * C798 * C1591 / xc_math::pow(C1592, 2)) +
        ((((C1575 - C1578) - C1581) - C1584) + C1591 / C1592) * C1606;
    const double C1728 =
        (0.1508e2 * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759) -
         -0.1508e2 * xc_math::exp(-100. * C759)) *
        C800;
    const double C1729 =
        ((((C1500 * C1594 * 3. * C747 + C1634 * C1594 * rhoB * 3. * C747) +
           C1728 * C1500 * rhoB * 3. * C747) +
          C794 * C1500 * C1594 * 3. * rhoB) /
             (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) -
         C806 * C1500 * C1594 * rhoB * 3. * C747 * 4. * Pi /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) -
        C798 * C1500 * C1594 * rhoB * 3. * C747 * 4. * Pi * 0.016 * xc_math::pow(C755, 3) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1730 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1731 =
        (((C1494 * 3. * (C1596 + 1.) + C1628 * (C1596 + 1.) * 3. * rhoB) +
          C1730 * C1494 * 3. * rhoB) /
             (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) -
         C806 * C1494 * (C1596 + 1.) * 3. * rhoB * 4. * Pi /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) -
        C798 * C1494 * (C1596 + 1.) * 3. * rhoB * 4. * Pi * 0.016 * xc_math::pow(C755, 3) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1732 = ((((((C1691 + C794 * C1697) - C794 * C1699) + C794 * C1702) +
                            ((C1563 - C1565) + C1568) * C1602) +
                           C1727) -
                          C1729) -
                         C1731;
    const double C1733 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1734 = ((0.016 * xc_math::pow(C755, 3) * (C1599 + 1.) * 3. * C747 +
                           0.048 * xc_math::pow(C755, 2) * (C1599 + 1.) * rhoB * 3. * C747 * C798) +
                          0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C1733) +
                         0.016 * xc_math::pow(C755, 3) * (C1599 + 1.) * 3. * rhoB * C794;
    const double C1735 =
        ((C1632 * C1600 + C1734 * C1498) /
             (4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2)) -
         C806 * C1498 * C1600 * 4. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2),
                          2)) -
        C798 * C1498 * C1600 * 4. * Pi * 0.032 * xc_math::pow(C755, 3) *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2), 2);
    tensor.upper[3] = C1732 + C1735;

    tensor.upper[6] = 0;

    tensor.upper[12] = 0;

    const double C820 = 4.;
    const double C821 = C820;
    const double C822 = 0.19645 * C821 / (2 * xc_math::sqrt(C737));
    const double C823 = 7.7956 * C821 / (2 * xc_math::sqrt(C737));
    const double C824 = C821 / (2 * xc_math::sqrt(C737) * C753);
    const double C825 = C823 / C753;
    const double C826 = 2 * C755 * C824;
    const double C827 = 2 * C757 * C825;
    const double C828 = C827;
    const double C829 = C825 + C828 / (2 * xc_math::sqrt(C763));
    const double C830 = C829 / C767;
    const double C831 = C743 * C830 + C769 * C822;
    const double C832 = C831 / C753;
    const double C1841 =
        (-C797 * C821 * 2 * xc_math::sqrt(C737)) / xc_math::pow(2 * xc_math::sqrt(C737) * C753, 2);
    const double C1842 = (-C797 * C823) / xc_math::pow(C753, 2);
    const double C1843 = 2 * C824 * C798 + 2 * C755 * C1841;
    const double C1844 = 2 * C825 * C799 + 2 * C757 * C1842;
    const double C1845 = C1844;
    const double C1846 =
        (C1842 + C1845 / (2 * xc_math::sqrt(C763))) -
        C802 * C828 / (xc_math::sqrt(C763) * xc_math::pow(2 * xc_math::sqrt(C763), 2));
    const double C1847 = C1846 / C767 - C803 * C829 / xc_math::pow(C767, 2);
    const double C1848 = C743 * C1847 + C822 * C804;
    const double C1849 = C1848 / C753 - C797 * C831 / xc_math::pow(C753, 2);
    const double C1850 = C732 * (C732 - 1) * xc_math::pow(C739, C732 - 2) * xc_math::pow(C793, 2);
    const double C1851 = (C794 * C791 + C728 * C1850) + C791 * C794;
    const double C1852 = C1851;
    const double C1853 = 2. * C1852;
    const double C1854 = C797 * C797 * xc_math::sqrt(C737) * 2 * C753 / xc_math::pow(C753, 4) -
                         C1853 * xc_math::sqrt(C737) / xc_math::pow(C753, 2);
    const double C1855 = C797 * C797 * C745 * 2 * C753 / xc_math::pow(C753, 4) -
                         C1853 * C745 / xc_math::pow(C753, 2);
    const double C1856 = 2 * xc_math::pow(C798, 2) + 2 * C755 * C1854;
    const double C1857 = 2 * xc_math::pow(C799, 2) + 2 * C757 * C1855;
    const double C1858 = C1857;
    const double C1859 =
        (C1855 + C1858 / (2 * xc_math::sqrt(C763))) -
        xc_math::pow(C802, 2) / (xc_math::sqrt(C763) * xc_math::pow(2 * xc_math::sqrt(C763), 2));
    const double C1860 = C1859 / C767 - xc_math::pow(C803, 2) / xc_math::pow(C767, 2);
    const double C1861 = C743 * C1860;
    const double C1862 = ((C1861 / C753 + ((-C805) / xc_math::pow(C753, 2) -
                                           (-C797 * C771 * 2 * C753) / xc_math::pow(C753, 4)) *
                                              C797) -
                          C1853 * C771 / xc_math::pow(C753, 2)) -
                         C805 * C797 / xc_math::pow(C753, 2);
    const double C1762 =
        (-C797 * C821 * 2 * xc_math::sqrt(C737)) / xc_math::pow(2 * xc_math::sqrt(C737) * C753, 2);
    const double C1763 = (-C797 * C823) / xc_math::pow(C753, 2);
    const double C1764 = 2 * C824 * C798 + 2 * C755 * C1762;
    const double C1765 = 2 * C825 * C799 + 2 * C757 * C1763;
    const double C1766 = C1765;
    const double C1767 =
        (C1763 + C1766 / (2 * xc_math::sqrt(C763))) -
        C802 * C828 / (xc_math::sqrt(C763) * xc_math::pow(2 * xc_math::sqrt(C763), 2));
    const double C1768 = C1767 / C767 - C803 * C829 / xc_math::pow(C767, 2);
    const double C1769 = C743 * C1768 + C822 * C804;
    const double C1770 = C1769 / C753 - C797 * C831 / xc_math::pow(C753, 2);
    const double C1771 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1772 = ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * C747 / (4. * Pi);
    const double C1773 = C832 * ((C1771 + 1.) * 3. * C747 / (4. * Pi) - C1772);
    const double C1774 = (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                         -0.1508e2 * xc_math::exp(-100. * C759) * C759;
    const double C1777 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1778 = C824 * 0.016 * xc_math::pow(C755, 3) * (C1777 + 1.) * 3. * C747;
    const double C1780 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1781 = ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * rhoB * 3. * C747;
    const double C1782 = (C1780 + 1.) * rhoB * 3. * C747 / (4. * Pi) - C1781 / (4. * Pi);
    const double C1784 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1785 = ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * rhoB * 3. * C747;
    const double C1786 = (C1784 + 1.) * rhoB * 3. * C747 / (4. * Pi) - C1785 / (4. * Pi);
    const double C1787 = C832 * C1786 * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.);
    const double C1788 = (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                         -0.1508e2 * xc_math::exp(-100. * C759) * C759;
    const double C1789 = C826 * C1788 * rhoB * 3. * C747 * 4. * Pi;
    const double C1790 =
        (-C1789) / xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1791 =
        (-C1787) / xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4) - C1790;
    const double C1792 = C824 * 0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747;
    const double C1793 = Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C1792;
    const double C1794 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1795 = 0.016 * xc_math::pow(C755, 3) * (C1794 + 1.) * rhoB * 3. * C747;
    const double C1796 =
        C824 * C1795 * 4. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.);
    const double C1797 =
        xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2), 2);
    const double C1799 = (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                         -0.1508e2 * xc_math::exp(-100. * C759) * C759;
    const double C1800 = C832 * C1799 * rhoB * 3. * C747 /
                         (4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2));
    const double C1801 = xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759;
    const double C1802 = 0.1508e2 * C1801 - -0.1508e2 * xc_math::exp(-100. * C759);
    const double C1803 =
        C826 * C1802 * rhoB * 3. * C747 / (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.));
    const double C1804 = (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                         -0.1508e2 * xc_math::exp(-100. * C759) * C759;
    const double C1805 = 0.016 * xc_math::pow(C755, 3) * C1804 * rhoB * 3. * C747;
    const double C1806 =
        C824 * C1805 / (4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2));
    const double C1807 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1808 = ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * rhoB / (4. * Pi);
    const double C1809 = C832 * ((C1807 + 1.) * 3. * rhoB / (4. * Pi) - C1808);
    const double C1810 = (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                         -0.1508e2 * xc_math::exp(-100. * C759) * C759;
    const double C1811 =
        C826 * C1810 * 3. * rhoB / (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.));
    const double C1812 =
        C1809 / xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) - C1811;
    const double C1813 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1814 = C824 * 0.016 * xc_math::pow(C755, 3) * (C1813 + 1.) * 3. * rhoB;
    const double C1815 =
        C1814 / (4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2));
    const double C1817 = C832 * 0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747;
    const double C1818 =
        xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C1817 / (4. * Pi);
    const double C1819 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1820 = ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * rhoB * 3. * C747;
    const double C1821 = (C1819 + 1.) * rhoB * 3. * C747 / (4. * Pi) - C1820 / (4. * Pi);
    const double C1822 =
        0.032 * xc_math::pow(C755, 3) * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.);
    const double C1823 = (-(C1818 + C832 * C1821 * C1822)) /
                         xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4);
    const double C1824 = (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                         -0.1508e2 * xc_math::exp(-100. * C759) * C759;
    const double C1825 = C826 * C1824 * rhoB * 3. * C747 * 4. * Pi * 0.016 * xc_math::pow(C755, 3);
    const double C1826 =
        (-C1825) / xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1827 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1828 = 0.048 * xc_math::pow(C755, 2) * (C1827 + 1.) * rhoB * 3. * C747;
    const double C1829 =
        Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C824 * C1828;
    const double C1830 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1831 = 0.016 * xc_math::pow(C755, 3) * (C1830 + 1.) * rhoB * 3. * C747;
    const double C1832 =
        0.032 * xc_math::pow(C755, 3) * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.);
    const double C1833 = 4. * C1829 - C824 * C1831 * 4. * Pi * C1832;
    const double C1834 =
        xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2), 2);
    const double C1835 = (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                         -0.1508e2 * xc_math::exp(-100. * C759) * C759;
    const double C1838 = C773 + (0.2743 - 0.1508 * xc_math::exp(-100. * C759)) * C759;
    const double C1839 = 0.016 * xc_math::pow(C755, 3) * (C1838 + 1.) * rhoB * 3. * C747;
    const double C1863 =
        C797 * C797 * C821 * 2 * xc_math::sqrt(C737) * 4 * xc_math::sqrt(C737) * 2 *
            xc_math::sqrt(C737) * C753 / xc_math::pow(2 * xc_math::sqrt(C737) * C753, 4) -
        C1853 * C821 * 2 * xc_math::sqrt(C737) / xc_math::pow(2 * xc_math::sqrt(C737) * C753, 2);
    const double C1864 = C797 * C797 * C823 * 2 * C753 / xc_math::pow(C753, 4) -
                         C1853 * C823 / xc_math::pow(C753, 2);
    const double C1865 =
        ((2 * C798 * C1841 + 2 * C824 * C1854) + 2 * C1762 * C798) + 2 * C755 * C1863;
    const double C1866 =
        ((2 * C799 * C1842 + 2 * C825 * C1855) + 2 * C1763 * C799) + 2 * C757 * C1864;
    const double C1867 = C1866;
    const double C1868 =
        (((C1864 + C1867 / (2 * xc_math::sqrt(C763))) +
          ((-C1766 / xc_math::sqrt(C763)) / xc_math::pow(2 * xc_math::sqrt(C763), 2) -
           (-C802 * C828 *
            (4 * C763 / xc_math::sqrt(C763) +
             xc_math::pow(2 * xc_math::sqrt(C763), 2) / (2 * xc_math::sqrt(C763)))) /
               xc_math::pow(xc_math::sqrt(C763) * xc_math::pow(2 * xc_math::sqrt(C763), 2), 2)) *
              C802) -
         C1858 * C828 / (xc_math::sqrt(C763) * xc_math::pow(2 * xc_math::sqrt(C763), 2))) -
        C1845 * C802 / (xc_math::sqrt(C763) * xc_math::pow(2 * xc_math::sqrt(C763), 2));
    const double C1869 = ((C1868 / C767 + ((-C1767) / xc_math::pow(C767, 2) -
                                           (-C803 * C829 * 2 * C767) / xc_math::pow(C767, 4)) *
                                              C803) -
                          C1859 * C829 / xc_math::pow(C767, 2)) -
                         C1846 * C803 / xc_math::pow(C767, 2);
    const double C1870 = C743 * C1869 + C822 * C1860;
    const double C1871 = ((C1870 / C753 + ((-C1769) / xc_math::pow(C753, 2) -
                                           (-C797 * C831 * 2 * C753) / xc_math::pow(C753, 4)) *
                                              C797) -
                          C1853 * C831 / xc_math::pow(C753, 2)) -
                         C1848 * C797 / xc_math::pow(C753, 2);
    const double C1872 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1873 = ((C806 * 3. * C747 + C798 * 0.016 * xc_math::pow(C755, 3) * 3. * C747) +
                          C794 * 3. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) /
                         (4. * Pi);
    const double C1874 = ((((C1771 + 1.) * 3. * C747 / (4. * Pi) - C1772) * C1849 +
                           C1872 * C832 * 3. * C747 / (4. * Pi)) +
                          C794 * C832 * 3. * (C1771 + 1.) / (4. * Pi)) -
                         C832 * C1873;
    const double C1875 =
        (0.1508e2 * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759) -
         -0.1508e2 * xc_math::exp(-100. * C759)) *
        C800;
    const double C1876 =
        (((C1843 * C1774 * 3. * C747 + C1875 * C826 * 3. * C747) + C794 * C826 * 3. * C1774) /
             (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) -
         C806 * C826 * C1774 * 3. * C747 * 4. * Pi /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) -
        C798 * C826 * C1774 * 3. * C747 * 4. * Pi * 0.016 * xc_math::pow(C755, 3) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1877 = ((C1874 / xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) -
                           C806 * C1773 * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
                               xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) -
                          C798 * C1773 * 0.032 * xc_math::pow(C755, 3) *
                              ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
                              xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) -
                         C1876;
    const double C1878 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1879 = ((0.016 * xc_math::pow(C755, 3) * (C1777 + 1.) * 3. * C747 * C1841 +
                           C824 * 0.048 * xc_math::pow(C755, 2) * (C1777 + 1.) * 3. * C747 * C798) +
                          C824 * 0.016 * xc_math::pow(C755, 3) * 3. * C747 * C1878) +
                         C824 * 0.016 * xc_math::pow(C755, 3) * 3. * (C1777 + 1.) * C794;
    const double C1880 =
        (C1879 / (4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2)) -
         C806 * C1778 * 4. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2),
                          2)) -
        C798 * C1778 * 4. * Pi * 0.032 * xc_math::pow(C755, 3) *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2), 2);
    const double C1881 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1882 =
        ((((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * C747 + rhoB * 3. * C747 * C806) +
         0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C798) +
        ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * rhoB * C794;
    const double C1883 =
        (((C1780 + 1.) * 3. * C747 + C1881 * rhoB * 3. * C747) + C794 * (C1780 + 1.) * 3. * rhoB) /
            (4. * Pi) -
        C1882 / (4. * Pi);
    const double C1884 =
        ((C1871 * C1782 + C1883 * C1770) /
             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) -
         C806 * C1770 * C1782 * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) -
        C798 * C1770 * C1782 * 0.032 * xc_math::pow(C755, 3) *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4);
    const double C1885 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1886 =
        ((((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * C747 + rhoB * 3. * C747 * C806) +
         0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C798) +
        ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * rhoB * C794;
    const double C1887 =
        (((C1784 + 1.) * 3. * C747 + C1885 * rhoB * 3. * C747) + C794 * (C1784 + 1.) * 3. * rhoB) /
            (4. * Pi) -
        C1886 / (4. * Pi);
    const double C1888 = ((C1786 * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C1849 +
                           C832 * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C1887) +
                          2. * C832 * C1786 * C806) +
                         C832 * C1786 * 0.032 * xc_math::pow(C755, 3) * C798;
    const double C1889 =
        (0.1508e2 * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759) -
         -0.1508e2 * xc_math::exp(-100. * C759)) *
        C800;
    const double C1890 =
        ((C826 * C1788 * 3. * C747 * 4. * Pi + C1788 * rhoB * 3. * C747 * 4. * Pi * C1843) +
         C826 * rhoB * 3. * C747 * 4. * Pi * C1889) +
        C826 * C1788 * 3. * rhoB * 4. * Pi * C794;
    const double C1891 =
        (C806 * C1789 * 8. * Pi * 4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 4) -
         C1890 / xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) +
        C798 * C1789 * 8. * Pi * 0.016 * xc_math::pow(C755, 3) * 4. * Pi *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 4);
    const double C1892 =
        ((C806 * C1787 * 4. * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 3) /
              xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 8) -
          C1888 / xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) +
         C798 * C1787 * 0.064 * xc_math::pow(C755, 3) *
             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 3) /
             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 8)) -
        C1891;
    const double C1893 = ((C824 * 0.016 * xc_math::pow(C755, 3) * 3. * C747 +
                           0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C1841) +
                          C824 * 0.048 * xc_math::pow(C755, 2) * rhoB * 3. * C747 * C798) +
                         C824 * 0.016 * xc_math::pow(C755, 3) * 3. * rhoB * C794;
    const double C1894 = (Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C1792 * C806 +
                          Pi * 0.032 * xc_math::pow(C755, 3) *
                              ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C1792 * C798) +
                         Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C1893;
    const double C1895 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1896 = ((0.016 * xc_math::pow(C755, 3) * (C1794 + 1.) * 3. * C747 +
                           0.048 * xc_math::pow(C755, 2) * (C1794 + 1.) * rhoB * 3. * C747 * C798) +
                          0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C1895) +
                         0.016 * xc_math::pow(C755, 3) * (C1794 + 1.) * 3. * rhoB * C794;
    const double C1897 =
        ((C1795 * 4. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C1841 +
          C824 * 4. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C1896) +
         C824 * C1795 * 8. * Pi * C806) +
        C824 * C1795 * 4. * Pi * 0.032 * xc_math::pow(C755, 3) * C798;
    const double C1898 = 8. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 4. * Pi *
                             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C806 +
                         8. * Pi * 0.032 * xc_math::pow(C755, 3) *
                             ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 4. * Pi *
                             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C798;
    const double C1899 =
        ((((((C1877 + C1880) + C1884) + C806 * C1892) + C1894 * 4. * C806 / C1797) -
          C1897 * C806 / C1797) +
         C1898 * C806 * (C1796 - 4. * C1793) / xc_math::pow(C1797, 2)) +
        (C1791 + (4. * C1793 - C1796) / C1797) * C1862;
    const double C1900 =
        (0.1508e2 * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759) -
         -0.1508e2 * xc_math::exp(-100. * C759)) *
        C800;
    const double C1901 =
        ((((C832 * C1799 * 3. * C747 + C1849 * C1799 * rhoB * 3. * C747) +
           C1900 * C832 * rhoB * 3. * C747) +
          C794 * C832 * C1799 * 3. * rhoB) /
             (4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2)) -
         C806 * C832 * C1799 * rhoB * 3. * C747 * 4. * Pi * 2. *
             ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2),
                          2)) -
        C798 * C832 * C1799 * rhoB * 3. * C747 * 4. * Pi * 0.032 * xc_math::pow(C755, 3) *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2), 2);
    const double C1902 =
        (-100. * xc_math::exp(-100. * C759) -
         100. * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759)) *
        C800;
    const double C1903 = 15.08 * C1902 - 0.1508e4 * xc_math::exp(-100. * C759) * C800;
    const double C1904 =
        ((((C826 * C1802 * 3. * C747 + C1843 * C1802 * rhoB * 3. * C747) +
           C1903 * C826 * rhoB * 3. * C747) +
          C794 * C826 * C1802 * 3. * rhoB) /
             (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) -
         C806 * C826 * C1802 * rhoB * 3. * C747 * 4. * Pi /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) -
        C798 * C826 * C1802 * rhoB * 3. * C747 * 4. * Pi * 0.016 * xc_math::pow(C755, 3) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1905 =
        (0.1508e2 * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759) -
         -0.1508e2 * xc_math::exp(-100. * C759)) *
        C800;
    const double C1906 = ((0.016 * xc_math::pow(C755, 3) * C1804 * 3. * C747 +
                           0.048 * xc_math::pow(C755, 2) * C1804 * rhoB * 3. * C747 * C798) +
                          0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C1905) +
                         0.016 * xc_math::pow(C755, 3) * C1804 * 3. * rhoB * C794;
    const double C1907 =
        ((C1841 * C1805 + C1906 * C824) /
             (4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2)) -
         C806 * C824 * C1805 * 4. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2),
                          2)) -
        C798 * C824 * C1805 * 4. * Pi * 0.032 * xc_math::pow(C755, 3) *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2), 2);
    const double C1908 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1909 = ((3. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) + C806 * 3. * rhoB) +
                          C798 * 0.016 * xc_math::pow(C755, 3) * 3. * rhoB) /
                         (4. * Pi);
    const double C1910 = ((C832 * 3. * (C1807 + 1.) / (4. * Pi) +
                           ((C1807 + 1.) * 3. * rhoB / (4. * Pi) - C1808) * C1849) +
                          C1908 * C832 * 3. * rhoB / (4. * Pi)) -
                         C832 * C1909;
    const double C1911 =
        (0.1508e2 * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759) -
         -0.1508e2 * xc_math::exp(-100. * C759)) *
        C800;
    const double C1912 =
        (((C826 * 3. * C1810 + C1843 * C1810 * 3. * rhoB) + C1911 * C826 * 3. * rhoB) /
             (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) -
         C806 * C826 * C1810 * 3. * rhoB * 4. * Pi /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) -
        C798 * C826 * C1810 * 3. * rhoB * 4. * Pi * 0.016 * xc_math::pow(C755, 3) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1913 = ((C1910 / xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) -
                           C806 * C1809 * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
                               xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) -
                          C798 * C1809 * 0.032 * xc_math::pow(C755, 3) *
                              ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
                              xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) -
                         C1912;
    const double C1914 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1915 = ((C824 * 0.016 * xc_math::pow(C755, 3) * 3. * (C1813 + 1.) +
                           0.016 * xc_math::pow(C755, 3) * (C1813 + 1.) * 3. * rhoB * C1841) +
                          C824 * 0.048 * xc_math::pow(C755, 2) * (C1813 + 1.) * 3. * rhoB * C798) +
                         C824 * 0.016 * xc_math::pow(C755, 3) * 3. * rhoB * C1914;
    const double C1916 =
        (C1915 / (4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2)) -
         C806 * C1814 * 4. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2),
                          2)) -
        C798 * C1814 * 4. * Pi * 0.032 * xc_math::pow(C755, 3) *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2), 2);
    const double C1917 = ((((((C1899 + C800 * C1901) - C800 * C1904) + C800 * C1907) +
                            ((C1800 - C1803) + C1806) * C1856) +
                           C794 * C1913) +
                          C794 * C1916) +
                         (C1812 + C1815) * C1850;
    const double C1918 = ((C832 * 0.016 * xc_math::pow(C755, 3) * 3. * C747 +
                           0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C1849) +
                          C832 * 0.048 * xc_math::pow(C755, 2) * rhoB * 3. * C747 * C798) +
                         C832 * 0.016 * xc_math::pow(C755, 3) * 3. * rhoB * C794;
    const double C1919 = ((C806 * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C1817 +
                           C798 * 0.032 * xc_math::pow(C755, 3) *
                               ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C1817) +
                          C1918 * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2)) /
                         (4. * Pi);
    const double C1920 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1921 =
        ((((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * C747 + rhoB * 3. * C747 * C806) +
         0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C798) +
        ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 3. * rhoB * C794;
    const double C1922 =
        (((C1819 + 1.) * 3. * C747 + C1920 * rhoB * 3. * C747) + C794 * (C1819 + 1.) * 3. * rhoB) /
            (4. * Pi) -
        C1921 / (4. * Pi);
    const double C1923 =
        0.032 *
            (0.016 * xc_math::pow(C755, 6) +
             3 * xc_math::pow(C755, 2) * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) *
            C798 +
        0.032 * xc_math::pow(C755, 3) * C806;
    const double C1924 =
        (((((-C1849 * C1821 * C1822) /
                xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4) -
            C1919 / xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) -
           C1922 * C832 * C1822 / xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) -
          C1923 * C832 * C1821 / xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 4)) +
         C806 * (C1818 + C832 * C1821 * C1822) * 4. *
             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 3) /
             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 8)) +
        C798 * (C1818 + C832 * C1821 * C1822) * 0.064 * xc_math::pow(C755, 3) *
            xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 3) /
            xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 8);
    const double C1925 =
        (0.1508e2 * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759) -
         -0.1508e2 * xc_math::exp(-100. * C759)) *
        C800;
    const double C1926 =
        (((C826 * C1824 * 3. * C747 * 4. * Pi * 0.016 * xc_math::pow(C755, 3) +
           C1824 * rhoB * 3. * C747 * 4. * Pi * 0.016 * xc_math::pow(C755, 3) * C1843) +
          C826 * rhoB * 3. * C747 * 4. * Pi * 0.016 * xc_math::pow(C755, 3) * C1925) +
         C826 * C1824 * 3. * rhoB * 4. * Pi * 0.016 * xc_math::pow(C755, 3) * C794) +
        C826 * C1824 * rhoB * 3. * C747 * 4. * Pi * 0.048 * xc_math::pow(C755, 2) * C798;
    const double C1927 =
        (C806 * C1825 * 8. * Pi * 4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 4) -
         C1926 / xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) +
        C798 * C1825 * 8. * Pi * 0.016 * xc_math::pow(C755, 3) * 4. * Pi *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 4);
    const double C1928 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1929 = ((0.048 * xc_math::pow(C755, 2) * (C1827 + 1.) * 3. * C747 +
                           0.096 * C755 * (C1827 + 1.) * rhoB * 3. * C747 * C798) +
                          0.048 * xc_math::pow(C755, 2) * rhoB * 3. * C747 * C1928) +
                         0.048 * xc_math::pow(C755, 2) * (C1827 + 1.) * 3. * rhoB * C794;
    const double C1930 =
        ((Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * C824 * C1828 * C806 +
          Pi * 0.032 * xc_math::pow(C755, 3) * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) *
              C824 * C1828 * C798) +
         Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C1828 * C1841) +
        Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C824 * C1929;
    const double C1931 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1932 = ((0.016 * xc_math::pow(C755, 3) * (C1830 + 1.) * 3. * C747 +
                           0.048 * xc_math::pow(C755, 2) * (C1830 + 1.) * rhoB * 3. * C747 * C798) +
                          0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C1931) +
                         0.016 * xc_math::pow(C755, 3) * (C1830 + 1.) * 3. * rhoB * C794;
    const double C1933 =
        0.032 *
            (0.016 * xc_math::pow(C755, 6) +
             3 * xc_math::pow(C755, 2) * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) *
            C798 +
        0.032 * xc_math::pow(C755, 3) * C806;
    const double C1934 =
        ((4. * C1930 - C1831 * 4. * Pi * C1832 * C1841) - C824 * 4. * Pi * C1832 * C1932) -
        C824 * C1831 * 4. * Pi * C1933;
    const double C1935 = 8. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 4. * Pi *
                             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C806 +
                         8. * Pi * 0.032 * xc_math::pow(C755, 3) *
                             ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) * 4. * Pi *
                             xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2) * C798;
    const double C1936 =
        (0.1508e2 * (xc_math::exp(-100. * C759) - 100. * xc_math::exp(-100. * C759) * C759) -
         -0.1508e2 * xc_math::exp(-100. * C759)) *
        C800;
    const double C1937 =
        ((((C1764 * C1835 * 3. * C747 + C1865 * C1835 * rhoB * 3. * C747) +
           C1936 * C1764 * rhoB * 3. * C747) +
          C794 * C1764 * C1835 * 3. * rhoB) /
             (4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.)) -
         C806 * C1764 * C1835 * rhoB * 3. * C747 * 4. * Pi /
             xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2)) -
        C798 * C1764 * C1835 * rhoB * 3. * C747 * 4. * Pi * 0.016 * xc_math::pow(C755, 3) /
            xc_math::pow(4. * Pi * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.), 2);
    const double C1938 = (((((C1917 + C798 * C1924) - C798 * C1927) + C1934 * C798 / C1834) -
                           C1935 * C798 * C1833 / xc_math::pow(C1834, 2)) +
                          ((C1823 - C1826) + C1833 / C1834) * C1854) -
                         C1937;
    const double C1939 = C806 + ((0.2743 - 0.1508 * xc_math::exp(-100. * C759)) -
                                 -0.1508e2 * xc_math::exp(-100. * C759) * C759) *
                                    C800;
    const double C1940 = ((0.016 * xc_math::pow(C755, 3) * (C1838 + 1.) * 3. * C747 +
                           0.048 * xc_math::pow(C755, 2) * (C1838 + 1.) * rhoB * 3. * C747 * C798) +
                          0.016 * xc_math::pow(C755, 3) * rhoB * 3. * C747 * C1939) +
                         0.016 * xc_math::pow(C755, 3) * (C1838 + 1.) * 3. * rhoB * C794;
    const double C1941 =
        ((C1863 * C1839 + C1940 * C1762) /
             (4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2)) -
         C806 * C1762 * C1839 * 4. * Pi * 2. * ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
             xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2),
                          2)) -
        C798 * C1762 * C1839 * 4. * Pi * 0.032 * xc_math::pow(C755, 3) *
            ((C773 + 0.004 * xc_math::pow(C755, 4)) + 1.) /
            xc_math::pow(4. * Pi * xc_math::pow((C773 + 0.004 * xc_math::pow(C755, 4)) + 1., 2), 2);
    tensor.upper[22] = C1938 + C1941;

    const double C1942 = 2 * rhoA;
    const double C1943 = 4 * sigmaAa;
    const double C1944 = 0.930680627422304e2 * 0;
    const double C1945 = 1. / 3.;
    const double C1946 = xc_math::pow(Pi, 2);
    const double C1947 = C1946 * C1942;
    const double C1948 = xc_math::sqrt(C1943);
    const double C1949 = 3. * C1947;
    const double C1950 = 7.7956 * C1948;
    const double C1951 = xc_math::pow(C1949, C1945);
    const double C1952 = C1951 * C1942;
    const double C1953 = C1952 + 1e-16;
    const double C1954 = 2. * C1953;
    const double C1955 = C1948 / C1954;
    const double C1956 = C1950 / C1954;
    const double C1957 = excgrid::internal::AsinhOverX(C1956);
    const double C1958 = xc_math::pow(C1955, 2);
    const double C1959 = xc_math::pow(C1955, 4);
    const double C1960 = 0.004 * C1959;
    const double C1961 = 100 * C1958;
    const double C1962 = C1958 * C1957;
    const double C1963 = 1.53144562 * C1962;
    const double C1964 = -C1961;
    const double C1965 = C1963 + C1960;
    const double C1966 = xc_math::exp(C1964);
    const double C1967 = C1965 + 1;
    tensor
        .upper
            [8] = (-((((0.930680627422304e2 * (excgrid::internal::AsinhOverXDerivX2(C1956) - xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C1956, 2) + 1), 3) / 2) / 2 + 0.1508e2 * C1966 * (2 - C1961)) * 1.53144562 * C1958 * 0 + C1967 * C1944 / 2) - (((C1963 + (0.2743 - 0.1508 * C1966) * C1958) + 1) * C1944 / 2 + 1.53144562 * C1958 * 0 * (0.930680627422304e2 * (excgrid::internal::AsinhOverXDerivX2(C1956) - xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C1956, 2) + 1), 3) / 2) / 2 + 0.008))) / xc_math::pow(C1967, 2) - 2 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         ((((1.53144562 * (C1957 + 1 / xc_math::sqrt(xc_math::pow(C1956, 2) + 1)) / 2 + (0.2743 - 0.1508 * C1966)) + 0.1508e2 * C1966 * C1958) * C1967 - ((C1963 + (0.2743 - 0.1508 * C1966) * C1958) + 1) * (1.53144562 * (C1957 + 1 / xc_math::sqrt(xc_math::pow(C1956, 2) + 1)) / 2 + 0.008 * C1958)) * 1.53144562 * 0 / 2 + ((((1.53144562 * (C1957 + 1 / xc_math::sqrt(xc_math::pow(C1956, 2) + 1)) / 2 + (0.2743 - 0.1508 * C1966)) + 0.1508e2 * C1966 * C1958) * 1.53144562 * C1958 * 0 + C1967 * 1.53144562 * 0 / 2) - (((C1963 +
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  (0.2743 -
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   0.1508 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       C1966) *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      C1958) +
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 1) *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    0 /
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    2 +
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    C1958 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    0 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    (1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         (C1957 +
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          1 / xc_math::
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  sqrt(
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      xc_math::pow(
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          C1956,
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          2) +
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      1)) /
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         2 +
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     0.008 * C1958))) *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    (1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         (C1957 + 1 / xc_math::sqrt(xc_math::pow(C1956, 2) + 1)) / 2 +
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     0.008 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         C1958)) /
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         xc_math::pow(
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             C1967,
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             3)) *
                   rhoA * 3. * C1951 / (4. * Pi)) /
                  xc_math::pow(2 * C1951 * rhoA + 1e-16, 4);

    tensor.upper[14] = 0;

    tensor.upper[24] = 0;

    tensor.upper[17] = 0;

    tensor.upper[27] = 0;

    const double C1986 = 2 * rhoB;
    const double C1987 = 4. * Pi;
    const double C1988 = 4 * sigmaBb;
    const double C1989 = -2. / 3.;
    const double C1990 = 1. / 3.;
    const double C1991 = xc_math::pow(Pi, 2);
    const double C1992 = 6. * C1991;
    const double C1993 = C1991 * C1986;
    const double C1994 = xc_math::sqrt(C1988);
    const double C1995 = 3. * C1993;
    const double C1996 = 7.7956 * C1994;
    const double C1997 = 0.155912e2 * C1994;
    const double C1998 = xc_math::pow(C1995, C1989);
    const double C1999 = xc_math::pow(C1995, C1990);
    const double C2000 = 2 * C1999;
    const double C2001 = 3. * C1999;
    const double C2002 = C1998 * C1992;
    const double C2003 = C1999 * C1986;
    const double C2004 = C1999 * rhoB;
    const double C2005 = 2 * C2004;
    const double C2006 = rhoB * C2001;
    const double C2007 = rhoB * C2002;
    const double C2008 = C2003 + 1e-16;
    const double C2009 = 2 * C2007;
    const double C2010 = 2. * C2008;
    const double C2011 = C2005 + 1e-16;
    const double C2012 = C1994 / C2010;
    const double C2013 = C1996 / C2010;
    const double C2014 = C2009 / 3.;
    const double C2015 = xc_math::pow(C2010, 2);
    const double C2016 = xc_math::pow(C2010, 3);
    const double C2017 = C2008 * C2015;
    const double C2018 = C2000 + C2014;
    const double C2019 = excgrid::internal::AsinhOverX(C2013);
    const double C2020 = excgrid::internal::AsinhOverXDerivX2(C2013);
    const double C2021 = excgrid::internal::AsinhOverXDeriv2X2(C2013);
    const double C2022 = xc_math::pow(C2012, 2);
    const double C2023 = xc_math::pow(C2012, 3);
    const double C2024 = xc_math::pow(C2012, 4);
    const double C2025 = xc_math::pow(C2013, 2);
    const double C2026 = 0.004 * C2024;
    const double C2027 = 0.008 * C2022;
    const double C2028 = 2. * C2017;
    const double C2029 = 2. * C2018;
    const double C2030 = 100 * C2022;
    const double C2031 = C2018 * C1988;
    const double C2032 = C2020 * C1997;
    const double C2033 = C2021 * C1997;
    const double C2034 = C2022 * C2019;
    const double C2035 = C2025 + 1;
    const double C2036 = -400. * C2031;
    const double C2037 = -4. * C2031;
    const double C2038 = -0.032 * C2031;
    const double C2039 = 1.53144562 * C2034;
    const double C2040 = C1994 * C2029;
    const double C2041 = 2 - C2030;
    const double C2042 = -C2030;
    const double C2043 = xc_math::sqrt(C2035);
    const double C2044 = -4 * C2040;
    const double C2045 = 2 * C2043;
    const double C2046 = 7.7956 * C2040;
    const double C2047 = C2019 * C2037;
    const double C2048 = C2040 * C1996;
    const double C2049 = C2039 + C2026;
    const double C2050 = 1 / C2043;
    const double C2051 = C2038 / C2028;
    const double C2052 = xc_math::exp(C2042);
    const double C2053 = -0.155912e2 * C2048;
    const double C2054 = 0.1508 * C2052;
    const double C2055 = 0.467736e2 * C2048;
    const double C2056 = C2017 * C2045;
    const double C2057 = C2023 * C2044;
    const double C2058 = C2032 * C2046;
    const double C2059 = C2033 * C2046;
    const double C2060 = C2052 * C2022;
    const double C2061 = C2052 * C2036;
    const double C2062 = C2052 * C2041;
    const double C2063 = C2019 + C2050;
    const double C2064 = C2049 + 1;
    const double C2065 = C2047 / C2028;
    const double C2066 = xc_math::pow(C2050, 2);
    const double C2067 = xc_math::pow(C2050, 3);
    const double C2068 = -0.1508 * C2061;
    const double C2069 = 0.004 * C2057;
    const double C2070 = 1.53144562 * C2063;
    const double C2071 = 0.1508e2 * C2060;
    const double C2072 = 0.1508e2 * C2062;
    const double C2073 = C2056 * C2035;
    const double C2074 = C2066 * C2055;
    const double C2075 = 0.2743 - C2054;
    const double C2076 = -C2058;
    const double C2077 = -C2059;
    const double C2078 = C2067 / 2;
    const double C2079 = xc_math::pow(C2064, 2);
    const double C2080 = xc_math::pow(C2064, 3);
    const double C2081 = 2. * C2073;
    const double C2082 = 4. * C2073;
    const double C2083 = C2022 * C2068;
    const double C2084 = C2075 * C2022;
    const double C2085 = C2075 * C2037;
    const double C2086 = C2020 - C2078;
    const double C2087 = C2069 / C2015;
    const double C2088 = C2070 / 2;
    const double C2089 = C2076 / C2016;
    const double C2090 = C2077 / C2016;
    const double C2091 = 0.930680627422304e2 * C2086;
    const double C2092 = C2022 * C2089;
    const double C2093 = C2039 + C2084;
    const double C2094 = C2088 + C2027;
    const double C2095 = C2088 + C2075;
    const double C2096 = C2053 / C2081;
    const double C2097 = C2074 / C2082;
    const double C2098 = C2083 / C2028;
    const double C2099 = C2085 / C2028;
    const double C2100 = C2092 + C2065;
    const double C2101 = C2093 + 1;
    const double C2102 = C2095 + C2071;
    const double C2103 = C2089 - C2096;
    const double C2104 = C2090 - C2097;
    const double C2105 = C2099 - C2098;
    const double C2106 = C2091 / 2;
    const double C2107 = 1.53144562 * C2100;
    const double C2108 = 1.53144562 * C2103;
    const double C2109 = 0.930680627422304e2 * C2104;
    const double C2110 = C2101 * C2094;
    const double C2111 = C2102 * C2064;
    const double C2112 = C2106 + 0.008;
    const double C2113 = C2106 + C2072;
    const double C2114 = C2101 * C2112;
    const double C2115 = C2113 * C2064;
    const double C2116 = C2107 + C2087;
    const double C2117 = C2107 + C2105;
    const double C2118 = C2111 - C2110;
    const double C2119 = C2108 / 2;
    const double C2120 = C2118 * C2094;
    const double C2121 = C2119 + C2051;
    const double C2122 = C2115 - C2114;
    const double C2123 = 2 * C2120;
    const double C2124 = C2122 / C2079;
    const double C2125 = C2123 / C2080;
    const double C2126 = C2124 - C2125;
    tensor.upper[31] =
        (8 * (C1999 + C2007 / 3.) * xc_math::pow(C2011, 3) * C2126 * C2006 / C1987 -
         xc_math::pow(C2011, 4) *
             (C2126 * (rhoB * 3. * C2002 / 3. + C2001) +
              ((C2079 * ((C2113 * C2116 +
                          (C2109 / 2 + -0.1508e2 * (C2041 * C2061 + C2061) / C2028) * C2064) -
                         (C2101 * C2109 / 2 + C2117 * C2112)) -
                C2122 * 2 * C2116 * C2064) /
                   xc_math::pow(C2064, 4) -
               (C2080 * 2 *
                    (C2118 * C2121 + ((C2102 * C2116 + ((C2119 - C2068 / C2028) +
                                                        0.1508e2 * (C2052 * C2037 / C2028 -
                                                                    C2022 * C2061 / C2028)) *
                                                           C2064) -
                                      (C2101 * C2121 + C2117 * C2094)) *
                                         C2094) -
                2 * C2120 * 3 * C2116 * C2079) /
                   xc_math::pow(C2064, 6)) *
                  C2006) /
             C1987) /
        xc_math::pow(C2011, 8);

    const double C2127 = 2 * rhoA;
    const double C2128 = 4 * SigmaGuard;
    const double C2129 = 4 * sigmaAa;
    const double C2130 = 1. / 3.;
    const double C2131 = xc_math::pow(Pi, 2);
    const double C2132 = C2131 * C2127;
    const double C2133 = C2129 + C2128;
    const double C2134 = 3. * C2132;
    const double C2135 = xc_math::sqrt(C2133);
    const double C2136 = -0.72925655232e3 * C2135;
    const double C2137 = 0.032 * C2135;
    const double C2138 = 4 * C2135;
    const double C2139 = 7.7956 * C2135;
    const double C2140 = 0.155912e2 * C2135;
    const double C2141 = 0.24308551744e3 * C2135;
    const double C2142 = 400 * C2135;
    const double C2143 = xc_math::pow(C2134, C2130);
    const double C2144 = C2143 * C2127;
    const double C2145 = C2144 + 1e-16;
    const double C2146 = 2. * C2145;
    const double C2147 = C2135 * C2146;
    const double C2148 = C2135 / C2146;
    const double C2149 = C2139 / C2146;
    const double C2150 = xc_math::pow(C2146, 2);
    const double C2151 = C2135 * C2150;
    const double C2152 = C2145 * C2147;
    const double C2153 = excgrid::internal::AsinhOverX(C2149);
    const double C2154 = excgrid::internal::AsinhOverXDerivX2(C2149);
    const double C2155 = excgrid::internal::AsinhOverXDeriv2X2(C2149);
    const double C2156 = xc_math::pow(C2148, 2);
    const double C2157 = xc_math::pow(C2148, 3);
    const double C2158 = xc_math::pow(C2148, 4);
    const double C2159 = xc_math::pow(C2149, 2);
    const double C2160 = 0.004 * C2158;
    const double C2161 = 0.008 * C2156;
    const double C2162 = 0.032 * C2157;
    const double C2163 = 2. * C2152;
    const double C2164 = 100 * C2156;
    const double C2165 = C2153 * C2138;
    const double C2166 = C2154 * C2140;
    const double C2167 = C2155 * C2140;
    const double C2168 = C2156 * C2153;
    const double C2169 = C2159 + 1;
    const double C2170 = 1.53144562 * C2168;
    const double C2171 = 0.155912e2 * C2166;
    const double C2172 = 0.155912e2 * C2167;
    const double C2173 = 2 - C2164;
    const double C2174 = -C2164;
    const double C2175 = C2137 / C2163;
    const double C2176 = C2162 / C2147;
    const double C2177 = C2165 / C2163;
    const double C2178 = xc_math::sqrt(C2169);
    const double C2179 = 2 * C2178;
    const double C2180 = C2170 + C2160;
    const double C2181 = 1 / C2178;
    const double C2182 = C2171 / C2151;
    const double C2183 = C2172 / C2151;
    const double C2184 = xc_math::exp(C2174);
    const double C2185 = 0.1508 * C2184;
    const double C2186 = C2152 * C2179;
    const double C2187 = C2156 * C2182;
    const double C2188 = C2184 * C2142;
    const double C2189 = C2184 * C2156;
    const double C2190 = C2184 * C2173;
    const double C2191 = C2153 + C2181;
    const double C2192 = C2180 + 1;
    const double C2193 = xc_math::pow(C2181, 2);
    const double C2194 = xc_math::pow(C2181, 3);
    const double C2195 = -0.1508 * C2188;
    const double C2196 = 1.53144562 * C2191;
    const double C2197 = 0.1508e2 * C2189;
    const double C2198 = 0.1508e2 * C2190;
    const double C2199 = C2186 * C2169;
    const double C2200 = C2193 * C2136;
    const double C2201 = C2187 + C2177;
    const double C2202 = 0.2743 - C2185;
    const double C2203 = C2194 / 2;
    const double C2204 = xc_math::pow(C2192, 2);
    const double C2205 = 1.53144562 * C2201;
    const double C2206 = 2. * C2199;
    const double C2207 = 4. * C2199;
    const double C2208 = C2156 * C2195;
    const double C2209 = C2202 * C2138;
    const double C2210 = C2202 * C2156;
    const double C2211 = C2154 - C2203;
    const double C2212 = C2196 / 2;
    const double C2213 = 0.930680627422304e2 * C2211;
    const double C2214 = C2170 + C2210;
    const double C2215 = C2205 + C2176;
    const double C2216 = C2212 + C2161;
    const double C2217 = C2212 + C2202;
    const double C2218 = C2141 / C2206;
    const double C2219 = C2200 / C2207;
    const double C2220 = C2208 / C2163;
    const double C2221 = C2209 / C2163;
    const double C2222 = C2214 + 1;
    const double C2223 = C2217 + C2197;
    const double C2224 = C2182 - C2218;
    const double C2225 = C2183 - C2219;
    const double C2226 = C2221 - C2220;
    const double C2227 = C2213 / 2;
    const double C2228 = 1.53144562 * C2224;
    const double C2229 = 0.930680627422304e2 * C2225;
    const double C2230 = C2222 * C2216;
    const double C2231 = C2223 * C2192;
    const double C2232 = C2205 + C2226;
    const double C2233 = C2227 + 0.008;
    const double C2234 = C2227 + C2198;
    const double C2235 = C2231 - C2230;
    const double C2236 = C2228 / 2;
    const double C2237 = C2236 + C2175;
    tensor.upper[9] =
        (-((C2204 * ((C2234 * C2215 +
                      (C2229 / 2 + -0.1508e2 * (C2173 * C2188 + C2188) / C2163) * C2192) -
                     (C2222 * C2229 / 2 + C2232 * C2233)) -
            (C2234 * C2192 - C2222 * C2233) * 2 * C2215 * C2192) /
               xc_math::pow(C2192, 4) -
           (xc_math::pow(C2192, 3) * 2 *
                (C2235 * C2237 +
                 ((C2223 * C2215 + ((C2236 - C2195 / C2163) +
                                    0.1508e2 * (C2184 * C2138 / C2163 - C2156 * C2188 / C2163)) *
                                       C2192) -
                  (C2222 * C2237 + C2232 * C2216)) *
                     C2216) -
            2 * C2235 * C2216 * 3 * C2215 * C2204) /
               xc_math::pow(C2192, 6)) *
         rhoA * 3. * C2143 / (4. * Pi)) /
        xc_math::pow(2 * C2143 * rhoA + 1e-16, 4);

    const double C2238 = 2 * rhoA;
    const double C2239 = 4 * sigmaAa;
    const double C2240 = 0.930680627422304e2 * 0;
    const double C2241 = 1. / 3.;
    const double C2242 = xc_math::pow(Pi, 2);
    const double C2243 = C2242 * C2238;
    const double C2244 = xc_math::sqrt(C2239);
    const double C2245 = 3. * C2243;
    const double C2246 = 7.7956 * C2244;
    const double C2247 = xc_math::pow(C2245, C2241);
    const double C2248 = C2247 * C2238;
    const double C2249 = C2248 + 1e-16;
    const double C2250 = 2. * C2249;
    const double C2251 = C2244 / C2250;
    const double C2252 = C2246 / C2250;
    const double C2253 = excgrid::internal::AsinhOverX(C2252);
    const double C2254 = xc_math::pow(C2251, 2);
    const double C2255 = xc_math::pow(C2251, 4);
    const double C2256 = 0.004 * C2255;
    const double C2257 = 100 * C2254;
    const double C2258 = C2254 * C2253;
    const double C2259 = 1.53144562 * C2258;
    const double C2260 = -C2257;
    const double C2261 = C2259 + C2256;
    const double C2262 = xc_math::exp(C2260);
    const double C2263 = C2261 + 1;
    tensor
        .upper[15] = (-((((0.930680627422304e2 * (excgrid::internal::AsinhOverXDerivX2(C2252) - xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C2252, 2) + 1), 3) / 2) / 2 + 0.1508e2 * C2262 * (2 - C2257)) * 1.53144562 * C2254 * 0 + C2263 * C2240 / 2) - (((C2259 + (0.2743 - 0.1508 * C2262) * C2254) + 1) * C2240 / 2 + 1.53144562 * C2254 * 0 * (0.930680627422304e2 * (excgrid::internal::AsinhOverXDerivX2(C2252) - xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C2252, 2) + 1), 3) / 2) / 2 + 0.008))) / xc_math::pow(C2263, 2) - 2 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            ((((1.53144562 * (C2253 + 1 / xc_math::sqrt(xc_math::pow(C2252, 2) + 1)) / 2 + (0.2743 - 0.1508 * C2262)) + 0.1508e2 * C2262 * C2254) * C2263 - ((C2259 + (0.2743 - 0.1508 * C2262) * C2254) + 1) * (1.53144562 * (C2253 + 1 / xc_math::sqrt(xc_math::pow(C2252, 2) + 1)) / 2 + 0.008 * C2254)) * 1.53144562 * 0 / 2 + ((((1.53144562 * (C2253 + 1 / xc_math::sqrt(xc_math::pow(C2252, 2) + 1)) / 2 + (0.2743 - 0.1508 * C2262)) + 0.1508e2 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   C2262 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   C2254) *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         C2254 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         0 +
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     C2263 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         0 /
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         2) -
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    (((C2259 + (0.2743 - 0.1508 * C2262) * C2254) + 1) * 1.53144562 * 0 / 2 + 1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  C2254 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  0 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  (1.53144562 * (C2253 + 1 / xc_math::sqrt(xc_math::pow(C2252, 2) + 1)) / 2 + 0.008 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  C2254))) *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       (1.53144562 * (C2253 + 1 / xc_math::sqrt(xc_math::pow(C2252, 2) + 1)) / 2 + 0.008 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       C2254)) /
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            xc_math::pow(
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                C2263,
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                3)) *
                      rhoA * 3. * C2247 / (4. * Pi)) /
                     xc_math::pow(2 * C2247 * rhoA + 1e-16, 4);

    const double C2264 = 2 * rhoA;
    const double C2265 = 4 * sigmaAa;
    const double C2266 = 0.930680627422304e2 * 0;
    const double C2267 = 1. / 3.;
    const double C2268 = xc_math::pow(Pi, 2);
    const double C2269 = C2268 * C2264;
    const double C2270 = xc_math::sqrt(C2265);
    const double C2271 = 3. * C2269;
    const double C2272 = 7.7956 * C2270;
    const double C2273 = xc_math::pow(C2271, C2267);
    const double C2274 = C2273 * C2264;
    const double C2275 = C2274 + 1e-16;
    const double C2276 = 2. * C2275;
    const double C2277 = C2270 / C2276;
    const double C2278 = C2272 / C2276;
    const double C2279 = excgrid::internal::AsinhOverX(C2278);
    const double C2280 = xc_math::pow(C2277, 2);
    const double C2281 = xc_math::pow(C2277, 4);
    const double C2282 = 0.004 * C2281;
    const double C2283 = 100 * C2280;
    const double C2284 = C2280 * C2279;
    const double C2285 = 1.53144562 * C2284;
    const double C2286 = -C2283;
    const double C2287 = C2285 + C2282;
    const double C2288 = xc_math::exp(C2286);
    const double C2289 = C2287 + 1;
    tensor
        .upper[25] = (-((((0.930680627422304e2 * (excgrid::internal::AsinhOverXDerivX2(C2278) - xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C2278, 2) + 1), 3) / 2) / 2 + 0.1508e2 * C2288 * (2 - C2283)) * 1.53144562 * C2280 * 0 + C2289 * C2266 / 2) - (((C2285 + (0.2743 - 0.1508 * C2288) * C2280) + 1) * C2266 / 2 + 1.53144562 * C2280 * 0 * (0.930680627422304e2 * (excgrid::internal::AsinhOverXDerivX2(C2278) - xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C2278, 2) + 1), 3) / 2) / 2 + 0.008))) / xc_math::pow(C2289, 2) - 2 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            ((((1.53144562 * (C2279 + 1 / xc_math::sqrt(xc_math::pow(C2278, 2) + 1)) / 2 + (0.2743 - 0.1508 * C2288)) + 0.1508e2 * C2288 * C2280) * C2289 - ((C2285 + (0.2743 - 0.1508 * C2288) * C2280) + 1) * (1.53144562 * (C2279 + 1 / xc_math::sqrt(xc_math::pow(C2278, 2) + 1)) / 2 + 0.008 * C2280)) * 1.53144562 * 0 / 2 + ((((1.53144562 * (C2279 + 1 / xc_math::sqrt(xc_math::pow(C2278, 2) + 1)) / 2 + (0.2743 - 0.1508 * C2288)) + 0.1508e2 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   C2288 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   C2280) *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         C2280 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         0 +
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     C2289 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         0 /
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         2) -
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    (((C2285 + (0.2743 - 0.1508 * C2288) * C2280) + 1) * 1.53144562 * 0 / 2 + 1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  C2280 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  0 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  (1.53144562 * (C2279 + 1 / xc_math::sqrt(xc_math::pow(C2278, 2) + 1)) / 2 + 0.008 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  C2280))) *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       (1.53144562 * (C2279 + 1 / xc_math::sqrt(xc_math::pow(C2278, 2) + 1)) / 2 + 0.008 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       C2280)) /
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            xc_math::pow(
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                C2289,
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                3)) *
                      rhoA * 3. * C2273 / (4. * Pi)) /
                     xc_math::pow(2 * C2273 * rhoA + 1e-16, 4);

    tensor.upper[18] = 0;

    tensor.upper[28] = 0;

    const double C2290 = 2 * rhoB;
    const double C2291 = 4 * sigmaBb;
    const double C2292 = 0.930680627422304e2 * 0;
    const double C2293 = 1. / 3.;
    const double C2294 = xc_math::pow(Pi, 2);
    const double C2295 = C2294 * C2290;
    const double C2296 = xc_math::sqrt(C2291);
    const double C2297 = 3. * C2295;
    const double C2298 = 7.7956 * C2296;
    const double C2299 = xc_math::pow(C2297, C2293);
    const double C2300 = C2299 * C2290;
    const double C2301 = C2300 + 1e-16;
    const double C2302 = 2. * C2301;
    const double C2303 = C2296 / C2302;
    const double C2304 = C2298 / C2302;
    const double C2305 = excgrid::internal::AsinhOverX(C2304);
    const double C2306 = xc_math::pow(C2303, 2);
    const double C2307 = xc_math::pow(C2303, 4);
    const double C2308 = 0.004 * C2307;
    const double C2309 = 100 * C2306;
    const double C2310 = C2306 * C2305;
    const double C2311 = 1.53144562 * C2310;
    const double C2312 = -C2309;
    const double C2313 = C2311 + C2308;
    const double C2314 = xc_math::exp(C2312);
    const double C2315 = C2313 + 1;
    tensor
        .upper[32] = (-((((0.930680627422304e2 * (excgrid::internal::AsinhOverXDerivX2(C2304) - xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C2304, 2) + 1), 3) / 2) / 2 + 0.1508e2 * C2314 * (2 - C2309)) * 1.53144562 * C2306 * 0 + C2315 * C2292 / 2) - (((C2311 + (0.2743 - 0.1508 * C2314) * C2306) + 1) * C2292 / 2 + 1.53144562 * C2306 * 0 * (0.930680627422304e2 * (excgrid::internal::AsinhOverXDerivX2(C2304) - xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C2304, 2) + 1), 3) / 2) / 2 + 0.008))) / xc_math::pow(C2315, 2) - 2 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            ((((1.53144562 * (C2305 + 1 / xc_math::sqrt(xc_math::pow(C2304, 2) + 1)) / 2 + (0.2743 - 0.1508 * C2314)) + 0.1508e2 * C2314 * C2306) * C2315 - ((C2311 + (0.2743 - 0.1508 * C2314) * C2306) + 1) * (1.53144562 * (C2305 + 1 / xc_math::sqrt(xc_math::pow(C2304, 2) + 1)) / 2 + 0.008 * C2306)) * 1.53144562 * 0 / 2 + ((((1.53144562 * (C2305 + 1 / xc_math::sqrt(xc_math::pow(C2304, 2) + 1)) / 2 + (0.2743 - 0.1508 * C2314)) + 0.1508e2 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   C2314 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   C2306) *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         C2306 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         0 +
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     C2315 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         0 /
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         2) -
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    (((C2311 + (0.2743 - 0.1508 * C2314) * C2306) + 1) * 1.53144562 * 0 / 2 + 1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  C2306 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  0 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  (1.53144562 * (C2305 + 1 / xc_math::sqrt(xc_math::pow(C2304, 2) + 1)) / 2 + 0.008 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  C2306))) *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       (1.53144562 * (C2305 + 1 / xc_math::sqrt(xc_math::pow(C2304, 2) + 1)) / 2 + 0.008 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       C2306)) /
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            xc_math::pow(
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                C2315,
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                3)) *
                      rhoB * 3. * C2299 / (4. * Pi)) /
                     xc_math::pow(2 * C2299 * rhoB + 1e-16, 4);

    tensor.upper[19] = 0;

    tensor.upper[29] = 0;

    const double C2316 = 2 * rhoB;
    const double C2317 = 4 * sigmaBb;
    const double C2318 = 0.930680627422304e2 * 0;
    const double C2319 = 1. / 3.;
    const double C2320 = xc_math::pow(Pi, 2);
    const double C2321 = C2320 * C2316;
    const double C2322 = xc_math::sqrt(C2317);
    const double C2323 = 3. * C2321;
    const double C2324 = 7.7956 * C2322;
    const double C2325 = xc_math::pow(C2323, C2319);
    const double C2326 = C2325 * C2316;
    const double C2327 = C2326 + 1e-16;
    const double C2328 = 2. * C2327;
    const double C2329 = C2322 / C2328;
    const double C2330 = C2324 / C2328;
    const double C2331 = excgrid::internal::AsinhOverX(C2330);
    const double C2332 = xc_math::pow(C2329, 2);
    const double C2333 = xc_math::pow(C2329, 4);
    const double C2334 = 0.004 * C2333;
    const double C2335 = 100 * C2332;
    const double C2336 = C2332 * C2331;
    const double C2337 = 1.53144562 * C2336;
    const double C2338 = -C2335;
    const double C2339 = C2337 + C2334;
    const double C2340 = xc_math::exp(C2338);
    const double C2341 = C2339 + 1;
    tensor
        .upper[33] = (-((((0.930680627422304e2 * (excgrid::internal::AsinhOverXDerivX2(C2330) - xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C2330, 2) + 1), 3) / 2) / 2 + 0.1508e2 * C2340 * (2 - C2335)) * 1.53144562 * C2332 * 0 + C2341 * C2318 / 2) - (((C2337 + (0.2743 - 0.1508 * C2340) * C2332) + 1) * C2318 / 2 + 1.53144562 * C2332 * 0 * (0.930680627422304e2 * (excgrid::internal::AsinhOverXDerivX2(C2330) - xc_math::pow(1 / xc_math::sqrt(xc_math::pow(C2330, 2) + 1), 3) / 2) / 2 + 0.008))) / xc_math::pow(C2341, 2) - 2 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            ((((1.53144562 * (C2331 + 1 / xc_math::sqrt(xc_math::pow(C2330, 2) + 1)) / 2 + (0.2743 - 0.1508 * C2340)) + 0.1508e2 * C2340 * C2332) * C2341 - ((C2337 + (0.2743 - 0.1508 * C2340) * C2332) + 1) * (1.53144562 * (C2331 + 1 / xc_math::sqrt(xc_math::pow(C2330, 2) + 1)) / 2 + 0.008 * C2332)) * 1.53144562 * 0 / 2 + ((((1.53144562 * (C2331 + 1 / xc_math::sqrt(xc_math::pow(C2330, 2) + 1)) / 2 + (0.2743 - 0.1508 * C2340)) + 0.1508e2 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   C2340 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   C2332) *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         C2332 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         0 +
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     C2341 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         0 /
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         2) -
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    (((C2337 + (0.2743 - 0.1508 * C2340) * C2332) + 1) * 1.53144562 * 0 / 2 + 1.53144562 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  C2332 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  0 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  (1.53144562 * (C2331 + 1 / xc_math::sqrt(xc_math::pow(C2330, 2) + 1)) / 2 + 0.008 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  C2332))) *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       (1.53144562 * (C2331 + 1 / xc_math::sqrt(xc_math::pow(C2330, 2) + 1)) / 2 + 0.008 *
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       C2332)) /
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            xc_math::pow(
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                C2341,
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                3)) *
                      rhoB * 3. * C2325 / (4. * Pi)) /
                     xc_math::pow(2 * C2325 * rhoB + 1e-16, 4);

    const double C2342 = 2 * rhoB;
    const double C2343 = 4 * SigmaGuard;
    const double C2344 = 4 * sigmaBb;
    const double C2345 = 1. / 3.;
    const double C2346 = xc_math::pow(Pi, 2);
    const double C2347 = C2346 * C2342;
    const double C2348 = C2344 + C2343;
    const double C2349 = 3. * C2347;
    const double C2350 = xc_math::sqrt(C2348);
    const double C2351 = -0.72925655232e3 * C2350;
    const double C2352 = 0.032 * C2350;
    const double C2353 = 4 * C2350;
    const double C2354 = 7.7956 * C2350;
    const double C2355 = 0.155912e2 * C2350;
    const double C2356 = 0.24308551744e3 * C2350;
    const double C2357 = 400 * C2350;
    const double C2358 = xc_math::pow(C2349, C2345);
    const double C2359 = C2358 * C2342;
    const double C2360 = C2359 + 1e-16;
    const double C2361 = 2. * C2360;
    const double C2362 = C2350 * C2361;
    const double C2363 = C2350 / C2361;
    const double C2364 = C2354 / C2361;
    const double C2365 = xc_math::pow(C2361, 2);
    const double C2366 = C2350 * C2365;
    const double C2367 = C2360 * C2362;
    const double C2368 = excgrid::internal::AsinhOverX(C2364);
    const double C2369 = excgrid::internal::AsinhOverXDerivX2(C2364);
    const double C2370 = excgrid::internal::AsinhOverXDeriv2X2(C2364);
    const double C2371 = xc_math::pow(C2363, 2);
    const double C2372 = xc_math::pow(C2363, 3);
    const double C2373 = xc_math::pow(C2363, 4);
    const double C2374 = xc_math::pow(C2364, 2);
    const double C2375 = 0.004 * C2373;
    const double C2376 = 0.008 * C2371;
    const double C2377 = 0.032 * C2372;
    const double C2378 = 2. * C2367;
    const double C2379 = 100 * C2371;
    const double C2380 = C2368 * C2353;
    const double C2381 = C2369 * C2355;
    const double C2382 = C2370 * C2355;
    const double C2383 = C2371 * C2368;
    const double C2384 = C2374 + 1;
    const double C2385 = 1.53144562 * C2383;
    const double C2386 = 0.155912e2 * C2381;
    const double C2387 = 0.155912e2 * C2382;
    const double C2388 = 2 - C2379;
    const double C2389 = -C2379;
    const double C2390 = C2352 / C2378;
    const double C2391 = C2377 / C2362;
    const double C2392 = C2380 / C2378;
    const double C2393 = xc_math::sqrt(C2384);
    const double C2394 = 2 * C2393;
    const double C2395 = C2385 + C2375;
    const double C2396 = 1 / C2393;
    const double C2397 = C2386 / C2366;
    const double C2398 = C2387 / C2366;
    const double C2399 = xc_math::exp(C2389);
    const double C2400 = 0.1508 * C2399;
    const double C2401 = C2367 * C2394;
    const double C2402 = C2371 * C2397;
    const double C2403 = C2399 * C2357;
    const double C2404 = C2399 * C2371;
    const double C2405 = C2399 * C2388;
    const double C2406 = C2368 + C2396;
    const double C2407 = C2395 + 1;
    const double C2408 = xc_math::pow(C2396, 2);
    const double C2409 = xc_math::pow(C2396, 3);
    const double C2410 = -0.1508 * C2403;
    const double C2411 = 1.53144562 * C2406;
    const double C2412 = 0.1508e2 * C2404;
    const double C2413 = 0.1508e2 * C2405;
    const double C2414 = C2401 * C2384;
    const double C2415 = C2408 * C2351;
    const double C2416 = C2402 + C2392;
    const double C2417 = 0.2743 - C2400;
    const double C2418 = C2409 / 2;
    const double C2419 = xc_math::pow(C2407, 2);
    const double C2420 = 1.53144562 * C2416;
    const double C2421 = 2. * C2414;
    const double C2422 = 4. * C2414;
    const double C2423 = C2371 * C2410;
    const double C2424 = C2417 * C2353;
    const double C2425 = C2417 * C2371;
    const double C2426 = C2369 - C2418;
    const double C2427 = C2411 / 2;
    const double C2428 = 0.930680627422304e2 * C2426;
    const double C2429 = C2385 + C2425;
    const double C2430 = C2420 + C2391;
    const double C2431 = C2427 + C2376;
    const double C2432 = C2427 + C2417;
    const double C2433 = C2356 / C2421;
    const double C2434 = C2415 / C2422;
    const double C2435 = C2423 / C2378;
    const double C2436 = C2424 / C2378;
    const double C2437 = C2429 + 1;
    const double C2438 = C2432 + C2412;
    const double C2439 = C2397 - C2433;
    const double C2440 = C2398 - C2434;
    const double C2441 = C2436 - C2435;
    const double C2442 = C2428 / 2;
    const double C2443 = 1.53144562 * C2439;
    const double C2444 = 0.930680627422304e2 * C2440;
    const double C2445 = C2437 * C2431;
    const double C2446 = C2438 * C2407;
    const double C2447 = C2420 + C2441;
    const double C2448 = C2442 + 0.008;
    const double C2449 = C2442 + C2413;
    const double C2450 = C2446 - C2445;
    const double C2451 = C2443 / 2;
    const double C2452 = C2451 + C2390;
    tensor.upper[34] =
        (-((C2419 * ((C2449 * C2430 +
                      (C2444 / 2 + -0.1508e2 * (C2388 * C2403 + C2403) / C2378) * C2407) -
                     (C2437 * C2444 / 2 + C2447 * C2448)) -
            (C2449 * C2407 - C2437 * C2448) * 2 * C2430 * C2407) /
               xc_math::pow(C2407, 4) -
           (xc_math::pow(C2407, 3) * 2 *
                (C2450 * C2452 +
                 ((C2438 * C2430 + ((C2451 - C2410 / C2378) +
                                    0.1508e2 * (C2399 * C2353 / C2378 - C2371 * C2403 / C2378)) *
                                       C2407) -
                  (C2437 * C2452 + C2447 * C2431)) *
                     C2431) -
            2 * C2450 * C2431 * 3 * C2430 * C2419) /
               xc_math::pow(C2407, 6)) *
         rhoB * 3. * C2358 / (4. * Pi)) /
        xc_math::pow(2 * C2358 * rhoB + 1e-16, 4);
}

} // namespace excgrid::device::kernels
