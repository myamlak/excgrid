
// excgrid codegen source: the VWN3 LDA correlation functional (the VWN
// RPA-parameter interpolation).  VWN3 and VWN5 are distinct functionals, never
// conflated.  Formula from VWN 1980 Table I.

// Auto-generated file, do not modify
#include "excgrid/kernel.hpp"

// The excgrid LDA kernel skeleton (fresh authorship; BSD-3-Clause).  Emits one
// XcKernelValue function per LDA functional, with its spin-zero limit branches.
// It also emits the functional's SECOND- and THIRD-DERIVATIVE tiers: one
// function each, filling the contract's materialised matrix and symmetric
// third tensor from the same expression as the kernel.
// The matrix is the contract's upper triangle, row-major over the two
// densities in identifier order, which is the LDA tier's whole span - an LDA
// energy density reads no other component, so the gradient and
// kinetic-energy-density rows and columns are not emitted at all rather than
// emitted as zeros.  A tier is taken from the guarded expression, not from
// the limit branches above: the Tiny guards already keep it finite at the
// spin edges, which is what makes it a straight-line form where the order-1
// kernel is not.
// The banner and the kernel.hpp include are emitted by the calling .ey, which
// always precedes this skeleton, so they are not repeated here.

#include "excgrid/internal/xc_math.hpp"
#include "excgrid/xc_device_qualifiers.hpp"

#include <cmath>
#include <limits>

namespace excgrid::device::kernels {

EXCGRID_HD XcKernelValue Vwn3Correlation(double rhoA, double rhoB) {
    constexpr double eps = std::numeric_limits<double>::epsilon();
    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;

    XcKernelValue result;

    if (rhoA + rhoB < 2. * eps)
    {
        return result;
    }

    if (rhoA >= eps && rhoB >= eps)
    {
        const double C601 = rhoA + rhoB;
        const double C602 = rhoA - rhoB;
        const double C603 = 1. / 3.;
        const double C604 = 4. / 3.;
        const double C605 = xc_math::sqrt(0.00002016e2);
        const double C606 = xc_math::sqrt(0.0137284639e2);
        const double C607 = 0.9999999999999999 * C602;
        const double C608 = Pi * C601;
        const double C609 = 4. * C608;
        const double C610 = C607 / C601;
        const double C611 = 3. / C609;
        const double C612 = xc_math::pow(C611, C603);
        const double C613 = xc_math::sqrt(C612);
        const double C614 = 2. * C613;
        const double C615 = 13.072 * C613;
        const double C616 = 20.1231 * C613;
        const double C617 = C613 + 0.409286;
        const double C618 = C612 + C615;
        const double C619 = C612 + C616;
        const double C620 = C614 + 13.072;
        const double C621 = C614 + 20.1231;
        const double C622 = xc_math::pow(C617, 2);
        const double C623 = C618 + 42.7198;
        const double C624 = C619 + 101.578;
        const double C625 = C605 / C620;
        const double C626 = C606 / C621;
        const double C627 = C612 / C623;
        const double C628 = C622 / C623;
        const double C629 = xc_math::atan(C625);
        const double C630 = xc_math::atan(C626);
        const double C631 = 0.24506856e2 * C629;
        const double C632 = 0.26144e2 * C629;
        const double C633 = xc_math::log(C627);
        const double C634 = xc_math::log(C628);
        const double C635 = C631 / C605;
        const double C636 = C632 / C605;
        const double C637 = C633 + C636;
        const double C638 = C634 + C635;
        const double C639 = -0.5350186592e1 * C638;
        const double C640 = C639 / 37.537128437796;
        const double C641 = C637 - C640;
        const double C642 = 0.0310907 * C641;

        result.exc =
            C601 *
            (C642 + (0.01554535 * ((xc_math::log(C612 / C624) + 0.402462e2 * C630 / C606) -
                                   -0.149573794914e2 *
                                       (xc_math::log(xc_math::pow(C613 + 0.743294, 2) / C624) +
                                        0.37273024e2 * C630 / C606) /
                                       0.87173106479036e2) -
                     C642) *
                        ((xc_math::pow(C610 + 1., C604) + xc_math::pow(1. - C610, C604)) - 2.) /
                        (2. * (xc_math::pow(2., C603) - 1.)));
    } else if (rhoA < eps)
    {
        const double C644 = -0.9999999999999999 * rhoB;
        const double C645 = Pi * rhoB;
        const double C646 = 1. / 3.;
        const double C647 = 4. / 3.;
        const double C648 = xc_math::sqrt(0.00002016e2);
        const double C649 = xc_math::sqrt(0.0137284639e2);
        const double C650 = 4. * C645;
        const double C651 = C644 / rhoB;
        const double C652 = 3. / C650;
        const double C653 = xc_math::pow(C652, C646);
        const double C654 = xc_math::sqrt(C653);
        const double C655 = 2. * C654;
        const double C656 = 13.072 * C654;
        const double C657 = 20.1231 * C654;
        const double C658 = C654 + 0.409286;
        const double C659 = C653 + C656;
        const double C660 = C653 + C657;
        const double C661 = C655 + 13.072;
        const double C662 = C655 + 20.1231;
        const double C663 = xc_math::pow(C658, 2);
        const double C664 = C659 + 42.7198;
        const double C665 = C660 + 101.578;
        const double C666 = C648 / C661;
        const double C667 = C649 / C662;
        const double C668 = C653 / C664;
        const double C669 = C663 / C664;
        const double C670 = xc_math::atan(C666);
        const double C671 = xc_math::atan(C667);
        const double C672 = 0.24506856e2 * C670;
        const double C673 = 0.26144e2 * C670;
        const double C674 = xc_math::log(C668);
        const double C675 = xc_math::log(C669);
        const double C676 = C672 / C648;
        const double C677 = C673 / C648;
        const double C678 = C674 + C677;
        const double C679 = C675 + C676;
        const double C680 = -0.5350186592e1 * C679;
        const double C681 = C680 / 37.537128437796;
        const double C682 = C678 - C681;
        const double C683 = 0.0310907 * C682;

        result.exc =
            rhoB *
            (C683 + (0.01554535 * ((xc_math::log(C653 / C665) + 0.402462e2 * C671 / C649) -
                                   -0.149573794914e2 *
                                       (xc_math::log(xc_math::pow(C654 + 0.743294, 2) / C665) +
                                        0.37273024e2 * C671 / C649) /
                                       0.87173106479036e2) -
                     C683) *
                        ((xc_math::pow(C651 + 1., C647) + xc_math::pow(1. - C651, C647)) - 2.) /
                        (2. * (xc_math::pow(2., C646) - 1.)));
    } else
    {
        const double C685 = 0.9999999999999999 * rhoA;
        const double C686 = Pi * rhoA;
        const double C687 = 1. / 3.;
        const double C688 = 4. / 3.;
        const double C689 = xc_math::sqrt(0.00002016e2);
        const double C690 = xc_math::sqrt(0.0137284639e2);
        const double C691 = 4. * C686;
        const double C692 = C685 / rhoA;
        const double C693 = 3. / C691;
        const double C694 = xc_math::pow(C693, C687);
        const double C695 = xc_math::sqrt(C694);
        const double C696 = 2. * C695;
        const double C697 = 13.072 * C695;
        const double C698 = 20.1231 * C695;
        const double C699 = C695 + 0.409286;
        const double C700 = C694 + C697;
        const double C701 = C694 + C698;
        const double C702 = C696 + 13.072;
        const double C703 = C696 + 20.1231;
        const double C704 = xc_math::pow(C699, 2);
        const double C705 = C700 + 42.7198;
        const double C706 = C701 + 101.578;
        const double C707 = C689 / C702;
        const double C708 = C690 / C703;
        const double C709 = C694 / C705;
        const double C710 = C704 / C705;
        const double C711 = xc_math::atan(C707);
        const double C712 = xc_math::atan(C708);
        const double C713 = 0.24506856e2 * C711;
        const double C714 = 0.26144e2 * C711;
        const double C715 = xc_math::log(C709);
        const double C716 = xc_math::log(C710);
        const double C717 = C713 / C689;
        const double C718 = C714 / C689;
        const double C719 = C715 + C718;
        const double C720 = C716 + C717;
        const double C721 = -0.5350186592e1 * C720;
        const double C722 = C721 / 37.537128437796;
        const double C723 = C719 - C722;
        const double C724 = 0.0310907 * C723;

        result.exc =
            rhoA *
            (C724 + (0.01554535 * ((xc_math::log(C694 / C706) + 0.402462e2 * C712 / C690) -
                                   -0.149573794914e2 *
                                       (xc_math::log(xc_math::pow(C695 + 0.743294, 2) / C706) +
                                        0.37273024e2 * C712 / C690) /
                                       0.87173106479036e2) -
                     C724) *
                        ((xc_math::pow(C692 + 1., C688) + xc_math::pow(1. - C692, C688)) - 2.) /
                        (2. * (xc_math::pow(2., C687) - 1.)));
    }

    if (rhoA >= eps)
    {
        const double C689 = xc_math::sqrt(0.00002016e2);
        const double C690 = xc_math::sqrt(0.0137284639e2);
        const double C601 = rhoA + rhoB;
        const double C602 = rhoA - rhoB;
        const double C603 = 1. / 3.;
        const double C604 = 4. / 3.;
        const double C607 = 0.9999999999999999 * C602;
        const double C608 = Pi * C601;
        const double C609 = 4. * C608;
        const double C610 = C607 / C601;
        const double C611 = 3. / C609;
        const double C612 = xc_math::pow(C611, C603);
        const double C614 = 2. * xc_math::sqrt(C612);
        const double C615 = 13.072 * xc_math::sqrt(C612);
        const double C616 = 20.1231 * xc_math::sqrt(C612);
        const double C617 = xc_math::sqrt(C612) + 0.409286;
        const double C618 = C612 + C615;
        const double C619 = C612 + C616;
        const double C620 = C614 + 13.072;
        const double C621 = C614 + 20.1231;
        const double C622 = xc_math::pow(C617, 2);
        const double C623 = C618 + 42.7198;
        const double C624 = C619 + 101.578;
        const double C625 = xc_math::sqrt(0.00002016e2) / C620;
        const double C626 = xc_math::sqrt(0.0137284639e2) / C621;
        const double C627 = C612 / C623;
        const double C628 = C622 / C623;
        const double C629 = xc_math::atan(C625);
        const double C630 = xc_math::atan(C626);
        const double C631 = 0.24506856e2 * C629;
        const double C632 = 0.26144e2 * C629;
        const double C633 = xc_math::log(C627);
        const double C634 = xc_math::log(C628);
        const double C635 = C631 / xc_math::sqrt(0.00002016e2);
        const double C636 = C632 / xc_math::sqrt(0.00002016e2);
        const double C637 = C633 + C636;
        const double C638 = C634 + C635;
        const double C639 = -0.5350186592e1 * C638;
        const double C640 = C639 / 37.537128437796;
        const double C641 = C637 - C640;
        const double C642 = 0.0310907 * C641;
        const double C726 = 1;
        const double C727 = 1;
        const double C728 = 0.9999999999999999 * C727 + 0.;
        const double C729 = Pi * C726;
        const double C730 = 4. * C729;
        const double C731 = C728 / C601 - C726 * C607 / xc_math::pow(C601, 2);
        const double C732 = -3. * C730 / xc_math::pow(C609, 2);
        const double C733 = C603 * xc_math::pow(C611, C603 - 1) * C732;
        const double C734 = 2. * C733 / (2 * xc_math::sqrt(C612));
        const double C735 = 0.13072e2 * C733 / (2 * xc_math::sqrt(C612));
        const double C736 = 0.201231e2 * C733 / (2 * xc_math::sqrt(C612));
        const double C737 = C733 / (2 * xc_math::sqrt(C612));
        const double C738 = C733 + C735;
        const double C739 = C733 + C736;
        const double C740 = C734;
        const double C741 = C734;
        const double C742 = 2 * C617 * C737;
        const double C743 = C738;
        const double C744 = C739;
        const double C745 = (-C740 * C689) / xc_math::pow(C620, 2);
        const double C746 = (-C741 * C690) / xc_math::pow(C621, 2);
        const double C747 = C733 / C623 - C743 * C612 / xc_math::pow(C623, 2);
        const double C748 = C742 / C623 - C743 * C622 / xc_math::pow(C623, 2);
        const double C749 = C745 / (xc_math::pow(C625, 2) + 1);
        const double C750 = C746 / (xc_math::pow(C626, 2) + 1);
        const double C751 = 0.24506856e2 * C749;
        const double C752 = 0.26144e2 * C749;
        const double C753 = C747 / C627;
        const double C754 = C748 / C628;
        const double C755 = xc_math::sqrt(1 / 0.00002016e2) * C751;
        const double C756 = xc_math::sqrt(1 / 0.00002016e2) * C752;
        const double C757 = C753 + C756;
        const double C758 = C754 + C755;
        const double C759 = -5.350186592 * C758;
        const double C760 = C759 / 37.537128437796;
        const double C761 = C757 - C760;
        const double C762 = 0.0310907 * C761;

        result.vrhoA =
            (((((C642 +
                 (0.01554535 *
                      ((xc_math::log(C612 / C624) + 0.402462e2 * C630 / C690) -
                       -0.149573794914e2 *
                           (xc_math::log(xc_math::pow(xc_math::sqrt(C612) + 0.743294, 2) / C624) +
                            0.37273024e2 * C630 / C690) /
                           0.87173106479036e2) -
                  C642) *
                     ((xc_math::pow(C610 + 1., C604) + xc_math::pow(1. - C610, C604)) - 2.) /
                     (2. * (xc_math::pow(2., C603) - 1.))) *
                    C726 +
                C601 *
                    ((2. - (xc_math::pow(C610 + 1., C604) + xc_math::pow(1. - C610, C604))) /
                         (2. * (xc_math::pow(2., C603) - 1.)) +
                     1) *
                    C762) +
               C733 * C601 * 0.01554535 *
                   (C624 / (C624 * C612) - -0.149573794914e2 * (xc_math::sqrt(C612) + 0.743294) *
                                               C624 /
                                               (0.87173106479036e2 * xc_math::sqrt(C612) * C624 *
                                                xc_math::pow(xc_math::sqrt(C612) + 0.743294, 2))) *
                   ((xc_math::pow(C610 + 1., C604) + xc_math::pow(1. - C610, C604)) - 2.) /
                   (2. * (xc_math::pow(2., C603) - 1.))) +
              C744 * C601 * 0.01554535 *
                  ((-C612 * C624) / (xc_math::pow(C624, 2) * C612) -
                   0.149573794914e2 * xc_math::pow(xc_math::sqrt(C612) + 0.743294, 2) * C624 /
                       (0.87173106479036e2 * xc_math::pow(C624, 2) *
                        xc_math::pow(xc_math::sqrt(C612) + 0.743294, 2))) *
                  ((xc_math::pow(C610 + 1., C604) + xc_math::pow(1. - C610, C604)) - 2.) /
                  (2. * (xc_math::pow(2., C603) - 1.))) +
             C750 * C601 * 0.01554535 *
                 (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) -
                  (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2) *
                 ((xc_math::pow(C610 + 1., C604) + xc_math::pow(1. - C610, C604)) - 2.) /
                 (2. * (xc_math::pow(2., C603) - 1.))) +
            C731 * C601 *
                (0.01554535 *
                     ((xc_math::log(C612 / C624) + 0.402462e2 * C630 / C690) -
                      -0.149573794914e2 *
                          (xc_math::log(xc_math::pow(xc_math::sqrt(C612) + 0.743294, 2) / C624) +
                           0.37273024e2 * C630 / C690) /
                          0.87173106479036e2) -
                 C642) *
                (C604 * xc_math::pow(C610 + 1., C604 - 1) -
                 C604 * xc_math::pow(1. - C610, C604 - 1)) /
                (2. * (xc_math::pow(2., C603) - 1.));
    }

    if (rhoB >= eps)
    {
        const double C648 = xc_math::sqrt(0.00002016e2);
        const double C649 = xc_math::sqrt(0.0137284639e2);
        const double C601 = rhoA + rhoB;
        const double C602 = rhoA - rhoB;
        const double C603 = 1. / 3.;
        const double C604 = 4. / 3.;
        const double C607 = 0.9999999999999999 * C602;
        const double C608 = Pi * C601;
        const double C609 = 4. * C608;
        const double C610 = C607 / C601;
        const double C611 = 3. / C609;
        const double C612 = xc_math::pow(C611, C603);
        const double C614 = 2. * xc_math::sqrt(C612);
        const double C615 = 13.072 * xc_math::sqrt(C612);
        const double C616 = 20.1231 * xc_math::sqrt(C612);
        const double C617 = xc_math::sqrt(C612) + 0.409286;
        const double C618 = C612 + C615;
        const double C619 = C612 + C616;
        const double C620 = C614 + 13.072;
        const double C621 = C614 + 20.1231;
        const double C622 = xc_math::pow(C617, 2);
        const double C623 = C618 + 42.7198;
        const double C624 = C619 + 101.578;
        const double C625 = xc_math::sqrt(0.00002016e2) / C620;
        const double C626 = xc_math::sqrt(0.0137284639e2) / C621;
        const double C627 = C612 / C623;
        const double C628 = C622 / C623;
        const double C629 = xc_math::atan(C625);
        const double C630 = xc_math::atan(C626);
        const double C631 = 0.24506856e2 * C629;
        const double C632 = 0.26144e2 * C629;
        const double C633 = xc_math::log(C627);
        const double C634 = xc_math::log(C628);
        const double C635 = C631 / xc_math::sqrt(0.00002016e2);
        const double C636 = C632 / xc_math::sqrt(0.00002016e2);
        const double C637 = C633 + C636;
        const double C638 = C634 + C635;
        const double C639 = -0.5350186592e1 * C638;
        const double C640 = C639 / 37.537128437796;
        const double C641 = C637 - C640;
        const double C642 = 0.0310907 * C641;
        const double C763 = 1;
        const double C764 = -1;
        const double C765 = 0.9999999999999999 * C764 + 0.;
        const double C766 = Pi * C763;
        const double C767 = 4. * C766;
        const double C768 = C765 / C601 - C763 * C607 / xc_math::pow(C601, 2);
        const double C769 = -3. * C767 / xc_math::pow(C609, 2);
        const double C770 = C603 * xc_math::pow(C611, C603 - 1) * C769;
        const double C771 = 2. * C770 / (2 * xc_math::sqrt(C612));
        const double C772 = 0.13072e2 * C770 / (2 * xc_math::sqrt(C612));
        const double C773 = 0.201231e2 * C770 / (2 * xc_math::sqrt(C612));
        const double C774 = C770 / (2 * xc_math::sqrt(C612));
        const double C775 = C770 + C772;
        const double C776 = C770 + C773;
        const double C777 = C771;
        const double C778 = C771;
        const double C779 = 2 * C617 * C774;
        const double C780 = C775;
        const double C781 = C776;
        const double C782 = (-C777 * C648) / xc_math::pow(C620, 2);
        const double C783 = (-C778 * C649) / xc_math::pow(C621, 2);
        const double C784 = C770 / C623 - C780 * C612 / xc_math::pow(C623, 2);
        const double C785 = C779 / C623 - C780 * C622 / xc_math::pow(C623, 2);
        const double C786 = C782 / (xc_math::pow(C625, 2) + 1);
        const double C787 = C783 / (xc_math::pow(C626, 2) + 1);
        const double C788 = 0.24506856e2 * C786;
        const double C789 = 0.26144e2 * C786;
        const double C790 = C784 / C627;
        const double C791 = C785 / C628;
        const double C792 = xc_math::sqrt(1 / 0.00002016e2) * C788;
        const double C793 = xc_math::sqrt(1 / 0.00002016e2) * C789;
        const double C794 = C790 + C793;
        const double C795 = C791 + C792;
        const double C796 = -5.350186592 * C795;
        const double C797 = C796 / 37.537128437796;
        const double C798 = C794 - C797;
        const double C799 = 0.0310907 * C798;

        result.vrhoB =
            (((((C642 +
                 (0.01554535 *
                      ((xc_math::log(C612 / C624) + 0.402462e2 * C630 / C649) -
                       -0.149573794914e2 *
                           (xc_math::log(xc_math::pow(xc_math::sqrt(C612) + 0.743294, 2) / C624) +
                            0.37273024e2 * C630 / C649) /
                           0.87173106479036e2) -
                  C642) *
                     ((xc_math::pow(C610 + 1., C604) + xc_math::pow(1. - C610, C604)) - 2.) /
                     (2. * (xc_math::pow(2., C603) - 1.))) *
                    C763 +
                C601 *
                    ((2. - (xc_math::pow(C610 + 1., C604) + xc_math::pow(1. - C610, C604))) /
                         (2. * (xc_math::pow(2., C603) - 1.)) +
                     1) *
                    C799) +
               C770 * C601 * 0.01554535 *
                   (C624 / (C624 * C612) - -0.149573794914e2 * (xc_math::sqrt(C612) + 0.743294) *
                                               C624 /
                                               (0.87173106479036e2 * xc_math::sqrt(C612) * C624 *
                                                xc_math::pow(xc_math::sqrt(C612) + 0.743294, 2))) *
                   ((xc_math::pow(C610 + 1., C604) + xc_math::pow(1. - C610, C604)) - 2.) /
                   (2. * (xc_math::pow(2., C603) - 1.))) +
              C781 * C601 * 0.01554535 *
                  ((-C612 * C624) / (xc_math::pow(C624, 2) * C612) -
                   0.149573794914e2 * xc_math::pow(xc_math::sqrt(C612) + 0.743294, 2) * C624 /
                       (0.87173106479036e2 * xc_math::pow(C624, 2) *
                        xc_math::pow(xc_math::sqrt(C612) + 0.743294, 2))) *
                  ((xc_math::pow(C610 + 1., C604) + xc_math::pow(1. - C610, C604)) - 2.) /
                  (2. * (xc_math::pow(2., C603) - 1.))) +
             C787 * C601 * 0.01554535 *
                 (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) -
                  (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2) *
                 ((xc_math::pow(C610 + 1., C604) + xc_math::pow(1. - C610, C604)) - 2.) /
                 (2. * (xc_math::pow(2., C603) - 1.))) +
            C768 * C601 *
                (0.01554535 *
                     ((xc_math::log(C612 / C624) + 0.402462e2 * C630 / C649) -
                      -0.149573794914e2 *
                          (xc_math::log(xc_math::pow(xc_math::sqrt(C612) + 0.743294, 2) / C624) +
                           0.37273024e2 * C630 / C649) /
                          0.87173106479036e2) -
                 C642) *
                (C604 * xc_math::pow(C610 + 1., C604 - 1) -
                 C604 * xc_math::pow(1. - C610, C604 - 1)) /
                (2. * (xc_math::pow(2., C603) - 1.));
    }

    return result;
}

EXCGRID_HD void Vwn3CorrelationSecondDerivatives(double rhoA, double rhoB, double (&upper)[3]) {
    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;

    if (rhoA + rhoB < 2. * std::numeric_limits<double>::epsilon())
    {
        return;
    }

    const double C46 = rhoA + rhoB;
    const double C47 = rhoA - rhoB;
    const double C48 = 1. / 3.;
    const double C49 = 4. / 3.;
    const double C50 = xc_math::sqrt(0.00002016e2);
    const double C51 = xc_math::sqrt(0.0137284639e2);
    const double C52 = 0.9999999999999999 * C47;
    const double C53 = Pi * C46;
    const double C54 = 4. * C53;
    const double C55 = C52 / C46;
    const double C56 = 3. / C54;
    const double C57 = xc_math::pow(C56, C48);
    const double C58 = xc_math::sqrt(C57);
    const double C59 = 2. * C58;
    const double C60 = 13.072 * C58;
    const double C61 = 20.1231 * C58;
    const double C62 = C58 + 0.409286;
    const double C63 = C57 + C60;
    const double C64 = C57 + C61;
    const double C65 = C59 + 13.072;
    const double C66 = C59 + 20.1231;
    const double C67 = xc_math::pow(C62, 2);
    const double C68 = C63 + 42.7198;
    const double C69 = C64 + 101.578;
    const double C70 = C50 / C65;
    const double C71 = C51 / C66;
    const double C72 = C57 / C68;
    const double C73 = C67 / C68;
    const double C74 = xc_math::atan(C70);
    const double C75 = xc_math::atan(C71);
    const double C76 = 0.24506856e2 * C74;
    const double C77 = 0.26144e2 * C74;
    const double C78 = xc_math::log(C72);
    const double C79 = xc_math::log(C73);
    const double C80 = C76 / C50;
    const double C81 = C77 / C50;
    const double C82 = C78 + C81;
    const double C83 = C79 + C80;
    const double C84 = -0.5350186592e1 * C83;
    const double C85 = C84 / 37.537128437796;
    const double C86 = C82 - C85;
    const double C87 = 0.0310907 * C86;
    const double C92 = 1;
    const double C93 = 1;
    const double C94 = 0.9999999999999999 * C93 + 0.;
    const double C95 = Pi * C92;
    const double C96 = 4. * C95;
    const double C97 = C94 / C46 - C92 * C52 / xc_math::pow(C46, 2);
    const double C98 = -3. * C96 / xc_math::pow(C54, 2);
    const double C99 = C48 * xc_math::pow(C56, C48 - 1) * C98;
    const double C100 = 2. * C99 / (2 * xc_math::sqrt(C57));
    const double C101 = 0.13072e2 * C99 / (2 * xc_math::sqrt(C57));
    const double C102 = 0.201231e2 * C99 / (2 * xc_math::sqrt(C57));
    const double C103 = C99 / (2 * xc_math::sqrt(C57));
    const double C104 = C99 + C101;
    const double C105 = C99 + C102;
    const double C106 = C100;
    const double C107 = C100;
    const double C108 = 2 * C62 * C103;
    const double C109 = C104;
    const double C110 = C105;
    const double C111 = (-C106 * xc_math::sqrt(0.00002016e2)) / xc_math::pow(C65, 2);
    const double C112 = (-C107 * xc_math::sqrt(0.0137284639e2)) / xc_math::pow(C66, 2);
    const double C113 = C99 / C68 - C109 * C57 / xc_math::pow(C68, 2);
    const double C114 = C108 / C68 - C109 * C67 / xc_math::pow(C68, 2);
    const double C115 = C111 / (xc_math::pow(C70, 2) + 1);
    const double C116 = C112 / (xc_math::pow(C71, 2) + 1);
    const double C117 = 0.24506856e2 * C115;
    const double C118 = 0.26144e2 * C115;
    const double C119 = C113 / C72;
    const double C120 = C114 / C73;
    const double C121 = xc_math::sqrt(1 / 0.00002016e2) * C117;
    const double C122 = xc_math::sqrt(1 / 0.00002016e2) * C118;
    const double C123 = C119 + C122;
    const double C124 = C120 + C121;
    const double C125 = -5.350186592 * C124;
    const double C126 = C125 / 37.537128437796;
    const double C127 = C123 - C126;
    const double C128 = 0.0310907 * C127;
    const double C166 = 0.;
    const double C167 =
        (C166 / C46 +
         ((-C94) / xc_math::pow(C46, 2) - (-C92 * C52 * 2 * C46) / xc_math::pow(C46, 4)) * C92) -
        C94 * C92 / xc_math::pow(C46, 2);
    const double C168 = (-C96 * -3. * C96 * 2 * C54) / xc_math::pow(C54, 4);
    const double C169 = C48 * (C48 - 1) * xc_math::pow(C56, C48 - 2) * xc_math::pow(C98, 2) +
                        C48 * xc_math::pow(C56, C48 - 1) * C168;
    const double C170 =
        2. * C169 / (2 * xc_math::sqrt(C57)) -
        2. * xc_math::pow(C99, 2) / (xc_math::sqrt(C57) * xc_math::pow(2 * xc_math::sqrt(C57), 2));
    const double C171 = 0.13072e2 * C169 / (2 * xc_math::sqrt(C57)) -
                        0.13072e2 * xc_math::pow(C99, 2) /
                            (xc_math::sqrt(C57) * xc_math::pow(2 * xc_math::sqrt(C57), 2));
    const double C172 = 0.201231e2 * C169 / (2 * xc_math::sqrt(C57)) -
                        0.201231e2 * xc_math::pow(C99, 2) /
                            (xc_math::sqrt(C57) * xc_math::pow(2 * xc_math::sqrt(C57), 2));
    const double C173 =
        C169 / (2 * xc_math::sqrt(C57)) -
        xc_math::pow(C99, 2) / (xc_math::sqrt(C57) * xc_math::pow(2 * xc_math::sqrt(C57), 2));
    const double C174 = C169 + C171;
    const double C175 = C169 + C172;
    const double C176 = C170;
    const double C177 = C170;
    const double C178 = 2 * xc_math::pow(C103, 2) + 2 * C62 * C173;
    const double C179 = C174;
    const double C180 = C175;
    const double C181 = C106 * C106 * xc_math::sqrt(0.00002016e2) * 2 * C65 / xc_math::pow(C65, 4) -
                        C176 * xc_math::sqrt(0.00002016e2) / xc_math::pow(C65, 2);
    const double C182 =
        C107 * C107 * xc_math::sqrt(0.0137284639e2) * 2 * C66 / xc_math::pow(C66, 4) -
        C177 * xc_math::sqrt(0.0137284639e2) / xc_math::pow(C66, 2);
    const double C183 =
        ((C169 / C68 +
          ((-C99) / xc_math::pow(C68, 2) - (-C109 * C57 * 2 * C68) / xc_math::pow(C68, 4)) * C109) -
         C179 * C57 / xc_math::pow(C68, 2)) -
        C99 * C109 / xc_math::pow(C68, 2);
    const double C184 = ((C178 / C68 + ((-C108) / xc_math::pow(C68, 2) -
                                        (-C109 * C67 * 2 * C68) / xc_math::pow(C68, 4)) *
                                           C109) -
                         C179 * C67 / xc_math::pow(C68, 2)) -
                        C108 * C109 / xc_math::pow(C68, 2);
    const double C185 = C181 / (xc_math::pow(C70, 2) + 1) -
                        2 * C70 * xc_math::pow(C111, 2) / xc_math::pow(xc_math::pow(C70, 2) + 1, 2);
    const double C186 = C182 / (xc_math::pow(C71, 2) + 1) -
                        2 * C71 * xc_math::pow(C112, 2) / xc_math::pow(xc_math::pow(C71, 2) + 1, 2);
    const double C187 = 0.24506856e2 * C185;
    const double C188 = 0.26144e2 * C185;
    const double C189 = C183 / C72 - xc_math::pow(C113, 2) / xc_math::pow(C72, 2);
    const double C190 = C184 / C73 - xc_math::pow(C114, 2) / xc_math::pow(C73, 2);
    const double C191 = xc_math::sqrt(1 / 0.00002016e2) * C187;
    const double C192 = xc_math::sqrt(1 / 0.00002016e2) * C188;
    const double C193 = C189 + C192;
    const double C194 = C190 + C191;
    const double C195 = -5.350186592 * C194;
    const double C196 = C195 / 37.537128437796;
    const double C197 = C193 - C196;
    const double C198 = 0.0310907 * C197;
    const double C199 = (2. - (xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49))) /
                        (2. * (xc_math::pow(2., C48) - 1.));
    const double C200 =
        C49 * xc_math::pow(1. - C55, C49 - 1) - C49 * xc_math::pow(C55 + 1., C49 - 1);
    const double C201 = C97 * C46 * C200 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C202 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C203 =
        C69 / (C69 * C57) - -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 / C202;
    const double C204 = C203 * ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C205 = xc_math::sqrt(C57) * C69 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) *
                        -0.149573794914e2 * C69;
    const double C206 =
        xc_math::sqrt(C57) * C69 * (xc_math::sqrt(C57) + 0.743294) / xc_math::sqrt(C57);
    const double C207 =
        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / (2 * xc_math::sqrt(C57));
    const double C208 = (xc_math::sqrt(C57) + 0.743294) * C69 * 0.87173106479036e2 * (C206 + C207);
    const double C209 =
        0.87173106479036e2 * C205 / (2 * xc_math::sqrt(C57)) - -0.149573794914e2 * C208;
    const double C210 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C211 =
        (-xc_math::pow(C69, 2)) / xc_math::pow(C69 * C57, 2) - C209 / xc_math::pow(C210, 2);
    const double C212 = C211 * ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C213 = C92 * 0.01554535 * C204 + C99 * C46 * 0.01554535 * C212;
    const double C214 = (C57 * xc_math::pow(C69, 3) - xc_math::pow(C69, 2) * C57 * C69) /
                        xc_math::pow(xc_math::pow(C69, 2) * C57, 2);
    const double C215 = xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) *
                        0.149573794914e2 * C69 * (xc_math::sqrt(C57) + 0.743294);
    const double C216 = xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 * 0.87173106479036e2 *
                        xc_math::pow(C69, 2) * (xc_math::sqrt(C57) + 0.743294);
    const double C217 = 0.87173106479036e2 * C215 / xc_math::sqrt(C57) -
                        0.149573794914e2 * C216 / xc_math::sqrt(C57);
    const double C218 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C219 = (C214 - C217 / xc_math::pow(C218, 2)) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C220 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C221 =
        C69 / (C69 * C57) - -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 / C220;
    const double C222 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C223 =
        (C213 + C110 * C46 * 0.01554535 * C219) + C97 * C46 * 0.01554535 * C221 * C222;
    const double C224 =
        ((C199 + 1) * C92 + C201) * C128 + C99 * C223 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C225 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C226 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / C225;
    const double C227 = ((-C57 * C69) / (xc_math::pow(C69, 2) * C57) - C226) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C228 = C92 * 0.01554535 * C227 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C229 = xc_math::sqrt(C57) * C69 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) *
                        -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294);
    const double C230 =
        0.87173106479036e2 * xc_math::sqrt(C57) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C231 = 0.87173106479036e2 * C229 -
                        -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 * C230;
    const double C232 = ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.) * C231;
    const double C233 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C234 = C99 * C46 * -0.01554535 * C232 /
                        (xc_math::pow(C233, 2) * 2. * (xc_math::pow(2., C48) - 1.));
    const double C235 = C57 * C69 * 2 * C69 * C57 - xc_math::pow(C69, 2) * xc_math::pow(C57, 2);
    const double C236 = xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) *
                        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C237 = xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 * 0.174346212958072e3 *
                        C69 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C238 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C239 =
        (0.87173106479036e2 * C236 - 0.149573794914e2 * C237) / xc_math::pow(C238, 2);
    const double C240 = (C235 / xc_math::pow(xc_math::pow(C69, 2) * C57, 2) - C239) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C241 = C110 * C46 * 0.01554535 * C240 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C242 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C243 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / C242;
    const double C244 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C245 = ((-C57 * C69) / (xc_math::pow(C69, 2) * C57) - C243) * C244;
    const double C246 = C97 * C46 * 0.01554535 * C245 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C247 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C248 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C247) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C249 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C250 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C251 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C249) * C250;
    const double C252 = C116 * (C92 * 0.01554535 * C248 + C97 * C46 * C251);
    const double C253 = (C224 + (((C228 + C234) + C241) + C246) * C110) +
                        C252 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C254 = xc_math::log(C57 / C69) + 0.402462e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C255 = xc_math::log(xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) / C69) +
                        0.37273024e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C256 = 0.01554535 * (C254 - -0.149573794914e2 * C255 / 0.87173106479036e2);
    const double C257 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C258 =
        C49 * xc_math::pow(1. - C55, C49 - 1) - C49 * xc_math::pow(C55 + 1., C49 - 1);
    const double C259 = C92 * (C256 - C87) * C257 + C128 * C46 * C258;
    const double C260 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C261 =
        C69 / (C69 * C57) - -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 / C260;
    const double C262 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C263 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C264 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / C263;
    const double C265 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C266 = ((-C57 * C69) / (xc_math::pow(C69, 2) * C57) - C264) * C265;
    const double C267 =
        (C259 + C99 * C46 * 0.01554535 * C261 * C262) + C110 * C46 * 0.01554535 * C266;
    const double C268 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C269 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C270 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C268) * C269;
    const double C271 = xc_math::log(C57 / C69) + 0.402462e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C272 = xc_math::log(xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) / C69) +
                        0.37273024e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C273 = 0.01554535 * (C271 - -0.149573794914e2 * C272 / 0.87173106479036e2);
    const double C274 = C49 * (C49 - 1) * xc_math::pow(C55 + 1., C49 - 2) -
                        C49 * (1 - C49) * xc_math::pow(1. - C55, C49 - 2);
    const double C275 = (C267 + C116 * C46 * C270) + C97 * C46 * (C273 - C87) * C274;
    const double C276 = (2. - (xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49))) /
                        (2. * (xc_math::pow(2., C48) - 1.));
    const double C277 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C278 =
        C69 / (C69 * C57) - -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 / C277;
    const double C279 = C278 * ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C280 = C99 * 0.01554535 * C279 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C281 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C282 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / C281;
    const double C283 = ((-C57 * C69) / (xc_math::pow(C69, 2) * C57) - C282) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C284 = C110 * 0.01554535 * C283 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C285 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C286 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C285) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C287 = C116 * 0.01554535 * C286 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C288 = xc_math::log(C57 / C69) + 0.402462e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C289 = xc_math::log(xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) / C69) +
                        0.37273024e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C290 = 0.01554535 * (C288 - -0.149573794914e2 * C289 / 0.87173106479036e2);
    const double C291 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C292 = C97 * (C290 - C87) * C291 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C293 = (C253 + C97 * C275 / (2. * (xc_math::pow(2., C48) - 1.))) +
                        (((((C276 + 1) * C128 + C280) + C284) + C287) + C292) * C92;
    const double C294 = (2. - (xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49))) /
                        (2. * (xc_math::pow(2., C48) - 1.));
    const double C295 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C296 =
        C69 / (C69 * C57) - -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 / C295;
    const double C297 = C296 * ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C298 = C169 * C46 * 0.01554535 * C297 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C299 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C300 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / C299;
    const double C301 = ((-C57 * C69) / (xc_math::pow(C69, 2) * C57) - C300) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C302 = C180 * C46 * 0.01554535 * C301 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C303 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C304 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C303) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C305 = C186 * C46 * 0.01554535 * C304 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C306 = xc_math::log(C57 / C69) + 0.402462e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C307 = xc_math::log(xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) / C69) +
                        0.37273024e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C308 = 0.01554535 * (C306 - -0.149573794914e2 * C307 / 0.87173106479036e2);
    const double C309 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C310 = C167 * C46 * (C308 - C87) * C309 / (2. * (xc_math::pow(2., C48) - 1.));
    upper[0] = ((((C293 + C46 * (C294 + 1) * C198) + C298) + C302) + C305) + C310;

    const double C129 = 1;
    const double C130 = -1;
    const double C131 = 0.9999999999999999 * C130 + 0.;
    const double C132 = Pi * C129;
    const double C133 = 4. * C132;
    const double C134 = C131 / C46 - C129 * C52 / xc_math::pow(C46, 2);
    const double C135 = -3. * C133 / xc_math::pow(C54, 2);
    const double C136 = C48 * xc_math::pow(C56, C48 - 1) * C135;
    const double C137 = 2. * C136 / (2 * xc_math::sqrt(C57));
    const double C138 = 0.13072e2 * C136 / (2 * xc_math::sqrt(C57));
    const double C139 = 0.201231e2 * C136 / (2 * xc_math::sqrt(C57));
    const double C140 = C136 / (2 * xc_math::sqrt(C57));
    const double C141 = C136 + C138;
    const double C142 = C136 + C139;
    const double C143 = C137;
    const double C144 = C137;
    const double C145 = 2 * C62 * C140;
    const double C146 = C141;
    const double C147 = C142;
    const double C148 = (-C143 * xc_math::sqrt(0.00002016e2)) / xc_math::pow(C65, 2);
    const double C149 = (-C144 * xc_math::sqrt(0.0137284639e2)) / xc_math::pow(C66, 2);
    const double C150 = C136 / C68 - C146 * C57 / xc_math::pow(C68, 2);
    const double C151 = C145 / C68 - C146 * C67 / xc_math::pow(C68, 2);
    const double C152 = C148 / (xc_math::pow(C70, 2) + 1);
    const double C153 = C149 / (xc_math::pow(C71, 2) + 1);
    const double C154 = 0.24506856e2 * C152;
    const double C155 = 0.26144e2 * C152;
    const double C156 = C150 / C72;
    const double C157 = C151 / C73;
    const double C158 = xc_math::sqrt(1 / 0.00002016e2) * C154;
    const double C159 = xc_math::sqrt(1 / 0.00002016e2) * C155;
    const double C160 = C156 + C159;
    const double C161 = C157 + C158;
    const double C162 = -5.350186592 * C161;
    const double C163 = C162 / 37.537128437796;
    const double C164 = C160 - C163;
    const double C165 = 0.0310907 * C164;
    const double C311 = 0.;
    const double C312 =
        (C311 / C46 +
         ((-C94) / xc_math::pow(C46, 2) - (-C92 * C52 * 2 * C46) / xc_math::pow(C46, 4)) * C129) -
        C131 * C92 / xc_math::pow(C46, 2);
    const double C313 = (-C133 * -3. * C96 * 2 * C54) / xc_math::pow(C54, 4);
    const double C314 = C48 * (C48 - 1) * xc_math::pow(C56, C48 - 2) * C98 * C135 +
                        C48 * xc_math::pow(C56, C48 - 1) * C313;
    const double C315 =
        2. * C314 / (2 * xc_math::sqrt(C57)) -
        C136 * 2. * C99 / (xc_math::sqrt(C57) * xc_math::pow(2 * xc_math::sqrt(C57), 2));
    const double C316 =
        0.13072e2 * C314 / (2 * xc_math::sqrt(C57)) -
        C136 * 0.13072e2 * C99 / (xc_math::sqrt(C57) * xc_math::pow(2 * xc_math::sqrt(C57), 2));
    const double C317 =
        0.201231e2 * C314 / (2 * xc_math::sqrt(C57)) -
        C136 * 0.201231e2 * C99 / (xc_math::sqrt(C57) * xc_math::pow(2 * xc_math::sqrt(C57), 2));
    const double C318 = C314 / (2 * xc_math::sqrt(C57)) -
                        C136 * C99 / (xc_math::sqrt(C57) * xc_math::pow(2 * xc_math::sqrt(C57), 2));
    const double C319 = C314 + C316;
    const double C320 = C314 + C317;
    const double C321 = C315;
    const double C322 = C315;
    const double C323 = 2 * C103 * C140 + 2 * C62 * C318;
    const double C324 = C319;
    const double C325 = C320;
    const double C326 = C143 * C106 * xc_math::sqrt(0.00002016e2) * 2 * C65 / xc_math::pow(C65, 4) -
                        C321 * xc_math::sqrt(0.00002016e2) / xc_math::pow(C65, 2);
    const double C327 =
        C144 * C107 * xc_math::sqrt(0.0137284639e2) * 2 * C66 / xc_math::pow(C66, 4) -
        C322 * xc_math::sqrt(0.0137284639e2) / xc_math::pow(C66, 2);
    const double C328 =
        ((C314 / C68 +
          ((-C99) / xc_math::pow(C68, 2) - (-C109 * C57 * 2 * C68) / xc_math::pow(C68, 4)) * C146) -
         C324 * C57 / xc_math::pow(C68, 2)) -
        C136 * C109 / xc_math::pow(C68, 2);
    const double C329 = ((C323 / C68 + ((-C108) / xc_math::pow(C68, 2) -
                                        (-C109 * C67 * 2 * C68) / xc_math::pow(C68, 4)) *
                                           C146) -
                         C324 * C67 / xc_math::pow(C68, 2)) -
                        C145 * C109 / xc_math::pow(C68, 2);
    const double C330 = C326 / (xc_math::pow(C70, 2) + 1) -
                        C148 * C111 * 2 * C70 / xc_math::pow(xc_math::pow(C70, 2) + 1, 2);
    const double C331 = C327 / (xc_math::pow(C71, 2) + 1) -
                        C149 * C112 * 2 * C71 / xc_math::pow(xc_math::pow(C71, 2) + 1, 2);
    const double C332 = 0.24506856e2 * C330;
    const double C333 = 0.26144e2 * C330;
    const double C334 = C328 / C72 - C150 * C113 / xc_math::pow(C72, 2);
    const double C335 = C329 / C73 - C151 * C114 / xc_math::pow(C73, 2);
    const double C336 = xc_math::sqrt(1 / 0.00002016e2) * C332;
    const double C337 = xc_math::sqrt(1 / 0.00002016e2) * C333;
    const double C338 = C334 + C337;
    const double C339 = C335 + C336;
    const double C340 = -5.350186592 * C339;
    const double C341 = C340 / 37.537128437796;
    const double C342 = C338 - C341;
    const double C343 = 0.0310907 * C342;
    const double C344 = (2. - (xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49))) /
                        (2. * (xc_math::pow(2., C48) - 1.));
    const double C345 =
        C49 * xc_math::pow(1. - C55, C49 - 1) - C49 * xc_math::pow(C55 + 1., C49 - 1);
    const double C346 = C97 * C46 * C345 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C347 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C348 =
        C69 / (C69 * C57) - -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 / C347;
    const double C349 = C348 * ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C350 = xc_math::sqrt(C57) * C69 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) *
                        -0.149573794914e2 * C69;
    const double C351 =
        xc_math::sqrt(C57) * C69 * (xc_math::sqrt(C57) + 0.743294) / xc_math::sqrt(C57);
    const double C352 =
        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / (2 * xc_math::sqrt(C57));
    const double C353 = (xc_math::sqrt(C57) + 0.743294) * C69 * 0.87173106479036e2 * (C351 + C352);
    const double C354 =
        0.87173106479036e2 * C350 / (2 * xc_math::sqrt(C57)) - -0.149573794914e2 * C353;
    const double C355 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C356 =
        (-xc_math::pow(C69, 2)) / xc_math::pow(C69 * C57, 2) - C354 / xc_math::pow(C355, 2);
    const double C357 = C356 * ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C358 = C92 * 0.01554535 * C349 + C99 * C46 * 0.01554535 * C357;
    const double C359 = (C57 * xc_math::pow(C69, 3) - xc_math::pow(C69, 2) * C57 * C69) /
                        xc_math::pow(xc_math::pow(C69, 2) * C57, 2);
    const double C360 = xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) *
                        0.149573794914e2 * C69 * (xc_math::sqrt(C57) + 0.743294);
    const double C361 = xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 * 0.87173106479036e2 *
                        xc_math::pow(C69, 2) * (xc_math::sqrt(C57) + 0.743294);
    const double C362 = 0.87173106479036e2 * C360 / xc_math::sqrt(C57) -
                        0.149573794914e2 * C361 / xc_math::sqrt(C57);
    const double C363 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C364 = (C359 - C362 / xc_math::pow(C363, 2)) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C365 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C366 =
        C69 / (C69 * C57) - -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 / C365;
    const double C367 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C368 =
        (C358 + C110 * C46 * 0.01554535 * C364) + C97 * C46 * 0.01554535 * C366 * C367;
    const double C369 =
        ((C344 + 1) * C92 + C346) * C165 + C136 * C368 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C370 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C371 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / C370;
    const double C372 = ((-C57 * C69) / (xc_math::pow(C69, 2) * C57) - C371) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C373 = C92 * 0.01554535 * C372 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C374 = xc_math::sqrt(C57) * C69 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) *
                        -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294);
    const double C375 =
        0.87173106479036e2 * xc_math::sqrt(C57) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C376 = 0.87173106479036e2 * C374 -
                        -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 * C375;
    const double C377 = ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.) * C376;
    const double C378 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C379 = C99 * C46 * -0.01554535 * C377 /
                        (xc_math::pow(C378, 2) * 2. * (xc_math::pow(2., C48) - 1.));
    const double C380 = C57 * C69 * 2 * C69 * C57 - xc_math::pow(C69, 2) * xc_math::pow(C57, 2);
    const double C381 = xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) *
                        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C382 = xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 * 0.174346212958072e3 *
                        C69 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C383 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C384 =
        (0.87173106479036e2 * C381 - 0.149573794914e2 * C382) / xc_math::pow(C383, 2);
    const double C385 = (C380 / xc_math::pow(xc_math::pow(C69, 2) * C57, 2) - C384) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C386 = C110 * C46 * 0.01554535 * C385 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C387 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C388 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / C387;
    const double C389 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C390 = ((-C57 * C69) / (xc_math::pow(C69, 2) * C57) - C388) * C389;
    const double C391 = C97 * C46 * 0.01554535 * C390 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C392 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C393 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C392) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C394 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C395 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C396 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C394) * C395;
    const double C397 = C153 * (C92 * 0.01554535 * C393 + C97 * C46 * C396);
    const double C398 = (C369 + (((C373 + C379) + C386) + C391) * C147) +
                        C397 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C399 = xc_math::log(C57 / C69) + 0.402462e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C400 = xc_math::log(xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) / C69) +
                        0.37273024e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C401 = 0.01554535 * (C399 - -0.149573794914e2 * C400 / 0.87173106479036e2);
    const double C402 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C403 =
        C49 * xc_math::pow(1. - C55, C49 - 1) - C49 * xc_math::pow(C55 + 1., C49 - 1);
    const double C404 = C92 * (C401 - C87) * C402 + C128 * C46 * C403;
    const double C405 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C406 =
        C69 / (C69 * C57) - -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 / C405;
    const double C407 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C408 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C409 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / C408;
    const double C410 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C411 = ((-C57 * C69) / (xc_math::pow(C69, 2) * C57) - C409) * C410;
    const double C412 =
        (C404 + C99 * C46 * 0.01554535 * C406 * C407) + C110 * C46 * 0.01554535 * C411;
    const double C413 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C414 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C415 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C413) * C414;
    const double C416 = xc_math::log(C57 / C69) + 0.402462e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C417 = xc_math::log(xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) / C69) +
                        0.37273024e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C418 = 0.01554535 * (C416 - -0.149573794914e2 * C417 / 0.87173106479036e2);
    const double C419 = C49 * (C49 - 1) * xc_math::pow(C55 + 1., C49 - 2) -
                        C49 * (1 - C49) * xc_math::pow(1. - C55, C49 - 2);
    const double C420 = (C412 + C116 * C46 * C415) + C97 * C46 * (C418 - C87) * C419;
    const double C421 = (2. - (xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49))) /
                        (2. * (xc_math::pow(2., C48) - 1.));
    const double C422 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C423 =
        C69 / (C69 * C57) - -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 / C422;
    const double C424 = C423 * ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C425 = C99 * 0.01554535 * C424 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C426 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C427 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / C426;
    const double C428 = ((-C57 * C69) / (xc_math::pow(C69, 2) * C57) - C427) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C429 = C110 * 0.01554535 * C428 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C430 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C431 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C430) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C432 = C116 * 0.01554535 * C431 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C433 = xc_math::log(C57 / C69) + 0.402462e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C434 = xc_math::log(xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) / C69) +
                        0.37273024e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C435 = 0.01554535 * (C433 - -0.149573794914e2 * C434 / 0.87173106479036e2);
    const double C436 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C437 = C97 * (C435 - C87) * C436 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C438 = (C398 + C134 * C420 / (2. * (xc_math::pow(2., C48) - 1.))) +
                        (((((C421 + 1) * C128 + C425) + C429) + C432) + C437) * C129;
    const double C439 = (2. - (xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49))) /
                        (2. * (xc_math::pow(2., C48) - 1.));
    const double C440 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C441 =
        C69 / (C69 * C57) - -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 / C440;
    const double C442 = C441 * ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C443 = C314 * C46 * 0.01554535 * C442 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C444 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C445 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / C444;
    const double C446 = ((-C57 * C69) / (xc_math::pow(C69, 2) * C57) - C445) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C447 = C325 * C46 * 0.01554535 * C446 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C448 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C449 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C448) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C450 = C331 * C46 * 0.01554535 * C449 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C451 = xc_math::log(C57 / C69) + 0.402462e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C452 = xc_math::log(xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) / C69) +
                        0.37273024e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C453 = 0.01554535 * (C451 - -0.149573794914e2 * C452 / 0.87173106479036e2);
    const double C454 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C455 = C312 * C46 * (C453 - C87) * C454 / (2. * (xc_math::pow(2., C48) - 1.));
    upper[1] = ((((C438 + C46 * (C439 + 1) * C343) + C443) + C447) + C450) + C455;

    const double C456 = 0.;
    const double C457 =
        (C456 / C46 +
         ((-C131) / xc_math::pow(C46, 2) - (-C129 * C52 * 2 * C46) / xc_math::pow(C46, 4)) * C129) -
        C131 * C129 / xc_math::pow(C46, 2);
    const double C458 = (-C133 * -3. * C133 * 2 * C54) / xc_math::pow(C54, 4);
    const double C459 = C48 * (C48 - 1) * xc_math::pow(C56, C48 - 2) * xc_math::pow(C135, 2) +
                        C48 * xc_math::pow(C56, C48 - 1) * C458;
    const double C460 =
        2. * C459 / (2 * xc_math::sqrt(C57)) -
        2. * xc_math::pow(C136, 2) / (xc_math::sqrt(C57) * xc_math::pow(2 * xc_math::sqrt(C57), 2));
    const double C461 = 0.13072e2 * C459 / (2 * xc_math::sqrt(C57)) -
                        0.13072e2 * xc_math::pow(C136, 2) /
                            (xc_math::sqrt(C57) * xc_math::pow(2 * xc_math::sqrt(C57), 2));
    const double C462 = 0.201231e2 * C459 / (2 * xc_math::sqrt(C57)) -
                        0.201231e2 * xc_math::pow(C136, 2) /
                            (xc_math::sqrt(C57) * xc_math::pow(2 * xc_math::sqrt(C57), 2));
    const double C463 =
        C459 / (2 * xc_math::sqrt(C57)) -
        xc_math::pow(C136, 2) / (xc_math::sqrt(C57) * xc_math::pow(2 * xc_math::sqrt(C57), 2));
    const double C464 = C459 + C461;
    const double C465 = C459 + C462;
    const double C466 = C460;
    const double C467 = C460;
    const double C468 = 2 * xc_math::pow(C140, 2) + 2 * C62 * C463;
    const double C469 = C464;
    const double C470 = C465;
    const double C471 = C143 * C143 * xc_math::sqrt(0.00002016e2) * 2 * C65 / xc_math::pow(C65, 4) -
                        C466 * xc_math::sqrt(0.00002016e2) / xc_math::pow(C65, 2);
    const double C472 =
        C144 * C144 * xc_math::sqrt(0.0137284639e2) * 2 * C66 / xc_math::pow(C66, 4) -
        C467 * xc_math::sqrt(0.0137284639e2) / xc_math::pow(C66, 2);
    const double C473 = ((C459 / C68 + ((-C136) / xc_math::pow(C68, 2) -
                                        (-C146 * C57 * 2 * C68) / xc_math::pow(C68, 4)) *
                                           C146) -
                         C469 * C57 / xc_math::pow(C68, 2)) -
                        C136 * C146 / xc_math::pow(C68, 2);
    const double C474 = ((C468 / C68 + ((-C145) / xc_math::pow(C68, 2) -
                                        (-C146 * C67 * 2 * C68) / xc_math::pow(C68, 4)) *
                                           C146) -
                         C469 * C67 / xc_math::pow(C68, 2)) -
                        C145 * C146 / xc_math::pow(C68, 2);
    const double C475 = C471 / (xc_math::pow(C70, 2) + 1) -
                        2 * C70 * xc_math::pow(C148, 2) / xc_math::pow(xc_math::pow(C70, 2) + 1, 2);
    const double C476 = C472 / (xc_math::pow(C71, 2) + 1) -
                        2 * C71 * xc_math::pow(C149, 2) / xc_math::pow(xc_math::pow(C71, 2) + 1, 2);
    const double C477 = 0.24506856e2 * C475;
    const double C478 = 0.26144e2 * C475;
    const double C479 = C473 / C72 - xc_math::pow(C150, 2) / xc_math::pow(C72, 2);
    const double C480 = C474 / C73 - xc_math::pow(C151, 2) / xc_math::pow(C73, 2);
    const double C481 = xc_math::sqrt(1 / 0.00002016e2) * C477;
    const double C482 = xc_math::sqrt(1 / 0.00002016e2) * C478;
    const double C483 = C479 + C482;
    const double C484 = C480 + C481;
    const double C485 = -5.350186592 * C484;
    const double C486 = C485 / 37.537128437796;
    const double C487 = C483 - C486;
    const double C488 = 0.0310907 * C487;
    const double C489 = (2. - (xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49))) /
                        (2. * (xc_math::pow(2., C48) - 1.));
    const double C490 =
        C49 * xc_math::pow(1. - C55, C49 - 1) - C49 * xc_math::pow(C55 + 1., C49 - 1);
    const double C491 = C134 * C46 * C490 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C492 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C493 =
        C69 / (C69 * C57) - -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 / C492;
    const double C494 = C493 * ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C495 = xc_math::sqrt(C57) * C69 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) *
                        -0.149573794914e2 * C69;
    const double C496 =
        xc_math::sqrt(C57) * C69 * (xc_math::sqrt(C57) + 0.743294) / xc_math::sqrt(C57);
    const double C497 =
        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / (2 * xc_math::sqrt(C57));
    const double C498 = (xc_math::sqrt(C57) + 0.743294) * C69 * 0.87173106479036e2 * (C496 + C497);
    const double C499 =
        0.87173106479036e2 * C495 / (2 * xc_math::sqrt(C57)) - -0.149573794914e2 * C498;
    const double C500 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C501 =
        (-xc_math::pow(C69, 2)) / xc_math::pow(C69 * C57, 2) - C499 / xc_math::pow(C500, 2);
    const double C502 = C501 * ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C503 = C129 * 0.01554535 * C494 + C136 * C46 * 0.01554535 * C502;
    const double C504 = (C57 * xc_math::pow(C69, 3) - xc_math::pow(C69, 2) * C57 * C69) /
                        xc_math::pow(xc_math::pow(C69, 2) * C57, 2);
    const double C505 = xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) *
                        0.149573794914e2 * C69 * (xc_math::sqrt(C57) + 0.743294);
    const double C506 = xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 * 0.87173106479036e2 *
                        xc_math::pow(C69, 2) * (xc_math::sqrt(C57) + 0.743294);
    const double C507 = 0.87173106479036e2 * C505 / xc_math::sqrt(C57) -
                        0.149573794914e2 * C506 / xc_math::sqrt(C57);
    const double C508 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C509 = (C504 - C507 / xc_math::pow(C508, 2)) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C510 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C511 =
        C69 / (C69 * C57) - -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 / C510;
    const double C512 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C513 =
        (C503 + C147 * C46 * 0.01554535 * C509) + C134 * C46 * 0.01554535 * C511 * C512;
    const double C514 =
        ((C489 + 1) * C129 + C491) * C165 + C136 * C513 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C515 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C516 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / C515;
    const double C517 = ((-C57 * C69) / (xc_math::pow(C69, 2) * C57) - C516) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C518 = C129 * 0.01554535 * C517 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C519 = xc_math::sqrt(C57) * C69 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) *
                        -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294);
    const double C520 =
        0.87173106479036e2 * xc_math::sqrt(C57) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C521 = 0.87173106479036e2 * C519 -
                        -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 * C520;
    const double C522 = ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.) * C521;
    const double C523 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C524 = C136 * C46 * -0.01554535 * C522 /
                        (xc_math::pow(C523, 2) * 2. * (xc_math::pow(2., C48) - 1.));
    const double C525 = C57 * C69 * 2 * C69 * C57 - xc_math::pow(C69, 2) * xc_math::pow(C57, 2);
    const double C526 = xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) *
                        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C527 = xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 * 0.174346212958072e3 *
                        C69 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C528 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C529 =
        (0.87173106479036e2 * C526 - 0.149573794914e2 * C527) / xc_math::pow(C528, 2);
    const double C530 = (C525 / xc_math::pow(xc_math::pow(C69, 2) * C57, 2) - C529) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C531 = C147 * C46 * 0.01554535 * C530 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C532 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C533 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / C532;
    const double C534 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C535 = ((-C57 * C69) / (xc_math::pow(C69, 2) * C57) - C533) * C534;
    const double C536 = C134 * C46 * 0.01554535 * C535 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C537 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C538 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C537) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C539 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C540 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C541 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C539) * C540;
    const double C542 = C153 * (C129 * 0.01554535 * C538 + C134 * C46 * C541);
    const double C543 = (C514 + (((C518 + C524) + C531) + C536) * C147) +
                        C542 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C544 = xc_math::log(C57 / C69) + 0.402462e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C545 = xc_math::log(xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) / C69) +
                        0.37273024e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C546 = 0.01554535 * (C544 - -0.149573794914e2 * C545 / 0.87173106479036e2);
    const double C547 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C548 =
        C49 * xc_math::pow(1. - C55, C49 - 1) - C49 * xc_math::pow(C55 + 1., C49 - 1);
    const double C549 = C129 * (C546 - C87) * C547 + C165 * C46 * C548;
    const double C550 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C551 =
        C69 / (C69 * C57) - -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 / C550;
    const double C552 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C553 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C554 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / C553;
    const double C555 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C556 = ((-C57 * C69) / (xc_math::pow(C69, 2) * C57) - C554) * C555;
    const double C557 =
        (C549 + C136 * C46 * 0.01554535 * C551 * C552) + C147 * C46 * 0.01554535 * C556;
    const double C558 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C559 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C560 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C558) * C559;
    const double C561 = xc_math::log(C57 / C69) + 0.402462e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C562 = xc_math::log(xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) / C69) +
                        0.37273024e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C563 = 0.01554535 * (C561 - -0.149573794914e2 * C562 / 0.87173106479036e2);
    const double C564 = C49 * (C49 - 1) * xc_math::pow(C55 + 1., C49 - 2) -
                        C49 * (1 - C49) * xc_math::pow(1. - C55, C49 - 2);
    const double C565 = (C557 + C153 * C46 * C560) + C134 * C46 * (C563 - C87) * C564;
    const double C566 = (2. - (xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49))) /
                        (2. * (xc_math::pow(2., C48) - 1.));
    const double C567 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C568 =
        C69 / (C69 * C57) - -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 / C567;
    const double C569 = C568 * ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C570 = C136 * 0.01554535 * C569 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C571 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C572 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / C571;
    const double C573 = ((-C57 * C69) / (xc_math::pow(C69, 2) * C57) - C572) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C574 = C147 * 0.01554535 * C573 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C575 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C576 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C575) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C577 = C153 * 0.01554535 * C576 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C578 = xc_math::log(C57 / C69) + 0.402462e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C579 = xc_math::log(xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) / C69) +
                        0.37273024e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C580 = 0.01554535 * (C578 - -0.149573794914e2 * C579 / 0.87173106479036e2);
    const double C581 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C582 = C134 * (C580 - C87) * C581 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C583 = (C543 + C134 * C565 / (2. * (xc_math::pow(2., C48) - 1.))) +
                        (((((C566 + 1) * C165 + C570) + C574) + C577) + C582) * C129;
    const double C584 = (2. - (xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49))) /
                        (2. * (xc_math::pow(2., C48) - 1.));
    const double C585 = 0.87173106479036e2 * xc_math::sqrt(C57) * C69 *
                        xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C586 =
        C69 / (C69 * C57) - -0.149573794914e2 * (xc_math::sqrt(C57) + 0.743294) * C69 / C585;
    const double C587 = C586 * ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C588 = C459 * C46 * 0.01554535 * C587 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C589 =
        0.87173106479036e2 * xc_math::pow(C69, 2) * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2);
    const double C590 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) * C69 / C589;
    const double C591 = ((-C57 * C69) / (xc_math::pow(C69, 2) * C57) - C590) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C592 = C470 * C46 * 0.01554535 * C591 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C593 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C594 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C593) *
                        ((xc_math::pow(C55 + 1., C49) + xc_math::pow(1. - C55, C49)) - 2.);
    const double C595 = C476 * C46 * 0.01554535 * C594 / (2. * (xc_math::pow(2., C48) - 1.));
    const double C596 = xc_math::log(C57 / C69) + 0.402462e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C597 = xc_math::log(xc_math::pow(xc_math::sqrt(C57) + 0.743294, 2) / C69) +
                        0.37273024e2 * C75 / xc_math::sqrt(0.0137284639e2);
    const double C598 = 0.01554535 * (C596 - -0.149573794914e2 * C597 / 0.87173106479036e2);
    const double C599 =
        C49 * xc_math::pow(C55 + 1., C49 - 1) - C49 * xc_math::pow(1. - C55, C49 - 1);
    const double C600 = C457 * C46 * (C598 - C87) * C599 / (2. * (xc_math::pow(2., C48) - 1.));
    upper[2] = ((((C583 + C46 * (C584 + 1) * C488) + C588) + C592) + C595) + C600;
}

EXCGRID_HD void Vwn3CorrelationThirdDerivatives(double rhoA,
                                                double rhoB,
                                                PointThirdDerivativeTensor& tensor) {
    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;

    if (rhoA + rhoB < 2. * std::numeric_limits<double>::epsilon())
    {
        return;
    }

    const double C800 = rhoA + rhoB;
    const double C801 = rhoA - rhoB;
    const double C802 = 1. / 3.;
    const double C803 = 4. / 3.;
    const double C804 = xc_math::sqrt(0.00002016e2);
    const double C805 = xc_math::sqrt(0.0137284639e2);
    const double C806 = 0.9999999999999999 * C801;
    const double C807 = Pi * C800;
    const double C808 = 4. * C807;
    const double C809 = C806 / C800;
    const double C810 = 3. / C808;
    const double C811 = xc_math::pow(C810, C802);
    const double C812 = xc_math::sqrt(C811);
    const double C813 = 2. * C812;
    const double C814 = 13.072 * C812;
    const double C815 = 20.1231 * C812;
    const double C816 = C812 + 0.409286;
    const double C817 = C811 + C814;
    const double C818 = C811 + C815;
    const double C819 = C813 + 13.072;
    const double C820 = C813 + 20.1231;
    const double C821 = xc_math::pow(C816, 2);
    const double C822 = C817 + 42.7198;
    const double C823 = C818 + 101.578;
    const double C824 = C804 / C819;
    const double C825 = C805 / C820;
    const double C826 = C811 / C822;
    const double C827 = C821 / C822;
    const double C828 = xc_math::atan(C824);
    const double C829 = xc_math::atan(C825);
    const double C830 = 0.24506856e2 * C828;
    const double C831 = 0.26144e2 * C828;
    const double C832 = xc_math::log(C826);
    const double C833 = xc_math::log(C827);
    const double C834 = C830 / C804;
    const double C835 = C831 / C804;
    const double C836 = C832 + C835;
    const double C837 = C833 + C834;
    const double C838 = -0.5350186592e1 * C837;
    const double C839 = C838 / 37.537128437796;
    const double C840 = C836 - C839;
    const double C841 = 0.0310907 * C840;
    const double C843 = 1;
    const double C844 = 1;
    const double C845 = 0.9999999999999999 * C844 + 0.;
    const double C846 = Pi * C843;
    const double C847 = 4. * C846;
    const double C848 = C845 / C800 - C843 * C806 / xc_math::pow(C800, 2);
    const double C849 = -3. * C847 / xc_math::pow(C808, 2);
    const double C850 = C802 * xc_math::pow(C810, C802 - 1) * C849;
    const double C851 = 2. * C850 / (2 * xc_math::sqrt(C811));
    const double C852 = 0.13072e2 * C850 / (2 * xc_math::sqrt(C811));
    const double C853 = 0.201231e2 * C850 / (2 * xc_math::sqrt(C811));
    const double C854 = C850 / (2 * xc_math::sqrt(C811));
    const double C855 = C850 + C852;
    const double C856 = C850 + C853;
    const double C857 = C851;
    const double C858 = C851;
    const double C859 = 2 * C816 * C854;
    const double C860 = C855;
    const double C861 = C856;
    const double C862 = (-C857 * xc_math::sqrt(0.00002016e2)) / xc_math::pow(C819, 2);
    const double C863 = (-C858 * xc_math::sqrt(0.0137284639e2)) / xc_math::pow(C820, 2);
    const double C864 = C850 / C822 - C860 * C811 / xc_math::pow(C822, 2);
    const double C865 = C859 / C822 - C860 * C821 / xc_math::pow(C822, 2);
    const double C866 = C862 / (xc_math::pow(C824, 2) + 1);
    const double C867 = C863 / (xc_math::pow(C825, 2) + 1);
    const double C868 = 0.24506856e2 * C866;
    const double C869 = 0.26144e2 * C866;
    const double C870 = C864 / C826;
    const double C871 = C865 / C827;
    const double C872 = xc_math::sqrt(1 / 0.00002016e2) * C868;
    const double C873 = xc_math::sqrt(1 / 0.00002016e2) * C869;
    const double C874 = C870 + C873;
    const double C875 = C871 + C872;
    const double C876 = -5.350186592 * C875;
    const double C877 = C876 / 37.537128437796;
    const double C878 = C874 - C877;
    const double C879 = 0.0310907 * C878;
    const double C1067 = 0.;
    const double C1068 = (C1067 / C800 + ((-C845) / xc_math::pow(C800, 2) -
                                          (-C843 * C806 * 2 * C800) / xc_math::pow(C800, 4)) *
                                             C843) -
                         C845 * C843 / xc_math::pow(C800, 2);
    const double C1069 = (-C847 * -3. * C847 * 2 * C808) / xc_math::pow(C808, 4);
    const double C1070 = C802 * (C802 - 1) * xc_math::pow(C810, C802 - 2) * xc_math::pow(C849, 2) +
                         C802 * xc_math::pow(C810, C802 - 1) * C1069;
    const double C1071 = 2. * C1070 / (2 * xc_math::sqrt(C811)) -
                         2. * xc_math::pow(C850, 2) /
                             (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1072 = 0.13072e2 * C1070 / (2 * xc_math::sqrt(C811)) -
                         0.13072e2 * xc_math::pow(C850, 2) /
                             (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1073 = 0.201231e2 * C1070 / (2 * xc_math::sqrt(C811)) -
                         0.201231e2 * xc_math::pow(C850, 2) /
                             (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1074 =
        C1070 / (2 * xc_math::sqrt(C811)) -
        xc_math::pow(C850, 2) / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1075 = C1070 + C1072;
    const double C1076 = C1070 + C1073;
    const double C1077 = C1071;
    const double C1078 = C1071;
    const double C1079 = 2 * xc_math::pow(C854, 2) + 2 * C816 * C1074;
    const double C1080 = C1075;
    const double C1081 = C1076;
    const double C1082 =
        C857 * C857 * xc_math::sqrt(0.00002016e2) * 2 * C819 / xc_math::pow(C819, 4) -
        C1077 * xc_math::sqrt(0.00002016e2) / xc_math::pow(C819, 2);
    const double C1083 =
        C858 * C858 * xc_math::sqrt(0.0137284639e2) * 2 * C820 / xc_math::pow(C820, 4) -
        C1078 * xc_math::sqrt(0.0137284639e2) / xc_math::pow(C820, 2);
    const double C1084 = ((C1070 / C822 + ((-C850) / xc_math::pow(C822, 2) -
                                           (-C860 * C811 * 2 * C822) / xc_math::pow(C822, 4)) *
                                              C860) -
                          C1080 * C811 / xc_math::pow(C822, 2)) -
                         C850 * C860 / xc_math::pow(C822, 2);
    const double C1085 = ((C1079 / C822 + ((-C859) / xc_math::pow(C822, 2) -
                                           (-C860 * C821 * 2 * C822) / xc_math::pow(C822, 4)) *
                                              C860) -
                          C1080 * C821 / xc_math::pow(C822, 2)) -
                         C859 * C860 / xc_math::pow(C822, 2);
    const double C1086 =
        C1082 / (xc_math::pow(C824, 2) + 1) -
        2 * C824 * xc_math::pow(C862, 2) / xc_math::pow(xc_math::pow(C824, 2) + 1, 2);
    const double C1087 =
        C1083 / (xc_math::pow(C825, 2) + 1) -
        2 * C825 * xc_math::pow(C863, 2) / xc_math::pow(xc_math::pow(C825, 2) + 1, 2);
    const double C1088 = 0.24506856e2 * C1086;
    const double C1089 = 0.26144e2 * C1086;
    const double C1090 = C1084 / C826 - xc_math::pow(C864, 2) / xc_math::pow(C826, 2);
    const double C1091 = C1085 / C827 - xc_math::pow(C865, 2) / xc_math::pow(C827, 2);
    const double C1092 = xc_math::sqrt(1 / 0.00002016e2) * C1088;
    const double C1093 = xc_math::sqrt(1 / 0.00002016e2) * C1089;
    const double C1094 = C1090 + C1093;
    const double C1095 = C1091 + C1092;
    const double C1096 = -5.350186592 * C1095;
    const double C1097 = C1096 / 37.537128437796;
    const double C1098 = C1094 - C1097;
    const double C1099 = 0.0310907 * C1098;
    const double C917 = 0.;
    const double C918 = (C917 / C800 + ((-C845) / xc_math::pow(C800, 2) -
                                        (-C843 * C806 * 2 * C800) / xc_math::pow(C800, 4)) *
                                           C843) -
                        C845 * C843 / xc_math::pow(C800, 2);
    const double C919 = (-C847 * -3. * C847 * 2 * C808) / xc_math::pow(C808, 4);
    const double C920 = C802 * (C802 - 1) * xc_math::pow(C810, C802 - 2) * xc_math::pow(C849, 2) +
                        C802 * xc_math::pow(C810, C802 - 1) * C919;
    const double C921 = 2. * C920 / (2 * xc_math::sqrt(C811)) -
                        2. * xc_math::pow(C850, 2) /
                            (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C922 = 0.13072e2 * C920 / (2 * xc_math::sqrt(C811)) -
                        0.13072e2 * xc_math::pow(C850, 2) /
                            (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C923 = 0.201231e2 * C920 / (2 * xc_math::sqrt(C811)) -
                        0.201231e2 * xc_math::pow(C850, 2) /
                            (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C924 =
        C920 / (2 * xc_math::sqrt(C811)) -
        xc_math::pow(C850, 2) / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C925 = C920 + C922;
    const double C926 = C920 + C923;
    const double C927 = C921;
    const double C928 = C921;
    const double C929 = 2 * xc_math::pow(C854, 2) + 2 * C816 * C924;
    const double C930 = C925;
    const double C931 = C926;
    const double C932 =
        C857 * C857 * xc_math::sqrt(0.00002016e2) * 2 * C819 / xc_math::pow(C819, 4) -
        C927 * xc_math::sqrt(0.00002016e2) / xc_math::pow(C819, 2);
    const double C933 =
        C858 * C858 * xc_math::sqrt(0.0137284639e2) * 2 * C820 / xc_math::pow(C820, 4) -
        C928 * xc_math::sqrt(0.0137284639e2) / xc_math::pow(C820, 2);
    const double C934 = ((C920 / C822 + ((-C850) / xc_math::pow(C822, 2) -
                                         (-C860 * C811 * 2 * C822) / xc_math::pow(C822, 4)) *
                                            C860) -
                         C930 * C811 / xc_math::pow(C822, 2)) -
                        C850 * C860 / xc_math::pow(C822, 2);
    const double C935 = ((C929 / C822 + ((-C859) / xc_math::pow(C822, 2) -
                                         (-C860 * C821 * 2 * C822) / xc_math::pow(C822, 4)) *
                                            C860) -
                         C930 * C821 / xc_math::pow(C822, 2)) -
                        C859 * C860 / xc_math::pow(C822, 2);
    const double C936 =
        C932 / (xc_math::pow(C824, 2) + 1) -
        2 * C824 * xc_math::pow(C862, 2) / xc_math::pow(xc_math::pow(C824, 2) + 1, 2);
    const double C937 =
        C933 / (xc_math::pow(C825, 2) + 1) -
        2 * C825 * xc_math::pow(C863, 2) / xc_math::pow(xc_math::pow(C825, 2) + 1, 2);
    const double C938 = 0.24506856e2 * C936;
    const double C939 = 0.26144e2 * C936;
    const double C940 = C934 / C826 - xc_math::pow(C864, 2) / xc_math::pow(C826, 2);
    const double C941 = C935 / C827 - xc_math::pow(C865, 2) / xc_math::pow(C827, 2);
    const double C942 = xc_math::sqrt(1 / 0.00002016e2) * C938;
    const double C943 = xc_math::sqrt(1 / 0.00002016e2) * C939;
    const double C944 = C940 + C943;
    const double C945 = C941 + C942;
    const double C946 = -5.350186592 * C945;
    const double C947 = C946 / 37.537128437796;
    const double C948 = C944 - C947;
    const double C949 = 0.0310907 * C948;
    const double C950 = (2. - (xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803))) /
                        (2. * (xc_math::pow(2., C802) - 1.));
    const double C951 =
        C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1);
    const double C952 = C848 * C800 * C951 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C953 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                        xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C954 =
        C823 / (C823 * C811) - -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / C953;
    const double C955 =
        C954 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C956 = xc_math::sqrt(C811) * C823 *
                        xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * -0.149573794914e2 * C823;
    const double C957 =
        xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811);
    const double C958 =
        xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811));
    const double C959 =
        (xc_math::sqrt(C811) + 0.743294) * C823 * 0.87173106479036e2 * (C957 + C958);
    const double C960 =
        0.87173106479036e2 * C956 / (2 * xc_math::sqrt(C811)) - -0.149573794914e2 * C959;
    const double C961 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                        xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C962 =
        (-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) - C960 / xc_math::pow(C961, 2);
    const double C963 =
        C962 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C964 = C843 * 0.01554535 * C955 + C850 * C800 * 0.01554535 * C963;
    const double C965 = C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823;
    const double C966 = xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
                        0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294);
    const double C967 = xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 *
                        0.87173106479036e2 * xc_math::pow(C823, 2) *
                        (xc_math::sqrt(C811) + 0.743294);
    const double C968 = 0.87173106479036e2 * C966 / xc_math::sqrt(C811) -
                        0.149573794914e2 * C967 / xc_math::sqrt(C811);
    const double C969 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                        xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C970 =
        C965 / xc_math::pow(xc_math::pow(C823, 2) * C811, 2) - C968 / xc_math::pow(C969, 2);
    const double C971 =
        C970 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C972 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                        xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C973 =
        C823 / (C823 * C811) - -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / C972;
    const double C974 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C975 =
        (C964 + C861 * C800 * 0.01554535 * C971) + C848 * C800 * 0.01554535 * C973 * C974;
    const double C977 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                        xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C978 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / C977;
    const double C979 = (-C811 * C823) / (xc_math::pow(C823, 2) * C811) - C978;
    const double C980 =
        C979 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C981 = C843 * 0.01554535 * C980 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C982 = xc_math::sqrt(C811) * C823 *
                        xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * -0.149573794914e2 *
                        (xc_math::sqrt(C811) + 0.743294);
    const double C983 =
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C984 = 0.87173106479036e2 * C982 -
                        -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 * C983;
    const double C985 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C984;
    const double C986 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                        xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C987 = C850 * C800 * -0.01554535 * C985 /
                        (xc_math::pow(C986, 2) * 2. * (xc_math::pow(2., C802) - 1.));
    const double C988 =
        C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2);
    const double C989 = xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
                        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C990 = xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 *
                        0.174346212958072e3 * C823 *
                        xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C991 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                        xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C992 =
        (0.87173106479036e2 * C989 - 0.149573794914e2 * C990) / xc_math::pow(C991, 2);
    const double C993 = (C988 / xc_math::pow(xc_math::pow(C823, 2) * C811, 2) - C992) *
                        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C994 = C861 * C800 * 0.01554535 * C993 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C995 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                        xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C996 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / C995;
    const double C997 = (-C811 * C823) / (xc_math::pow(C823, 2) * C811) - C996;
    const double C998 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C999 =
        C848 * C800 * 0.01554535 * C997 * C998 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1000 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C1001 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1000) *
                         ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1002 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C1003 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1004 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1002) * C1003;
    const double C1007 =
        xc_math::log(C811 / C823) + 0.402462e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1008 = xc_math::log(xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C823) +
                         0.37273024e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1009 = 0.01554535 * (C1007 - -0.149573794914e2 * C1008 / 0.87173106479036e2);
    const double C1010 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1011 =
        C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1);
    const double C1012 = C843 * (C1009 - C841) * C1010 + C879 * C800 * C1011;
    const double C1013 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1014 =
        C823 / (C823 * C811) - -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / C1013;
    const double C1015 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1016 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1017 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / C1016;
    const double C1018 = (-C811 * C823) / (xc_math::pow(C823, 2) * C811) - C1017;
    const double C1019 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1020 = (C1012 + C850 * C800 * 0.01554535 * C1014 * C1015) +
                         C861 * C800 * 0.01554535 * C1018 * C1019;
    const double C1021 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C1022 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1023 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1021) * C1022;
    const double C1024 =
        xc_math::log(C811 / C823) + 0.402462e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1025 = xc_math::log(xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C823) +
                         0.37273024e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1026 = 0.01554535 * (C1024 - -0.149573794914e2 * C1025 / 0.87173106479036e2);
    const double C1027 = C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2);
    const double C1028 = C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) - C1027;
    const double C1029 = (C1020 + C867 * C800 * C1023) + C848 * C800 * (C1026 - C841) * C1028;
    const double C1030 = (2. - (xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803))) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1031 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1032 =
        C823 / (C823 * C811) - -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / C1031;
    const double C1033 =
        C1032 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1035 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1036 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / C1035;
    const double C1037 = (-C811 * C823) / (xc_math::pow(C823, 2) * C811) - C1036;
    const double C1038 =
        C1037 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1040 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C1041 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1040) *
                         ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1043 =
        xc_math::log(C811 / C823) + 0.402462e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1044 = xc_math::log(xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C823) +
                         0.37273024e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1045 = 0.01554535 * (C1043 - -0.149573794914e2 * C1044 / 0.87173106479036e2);
    const double C1046 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1049 = (2. - (xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803))) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1050 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1051 =
        C823 / (C823 * C811) - -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / C1050;
    const double C1052 =
        C1051 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1054 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1055 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / C1054;
    const double C1056 = (-C811 * C823) / (xc_math::pow(C823, 2) * C811) - C1055;
    const double C1057 =
        C1056 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1059 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C1060 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1059) *
                         ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1062 =
        xc_math::log(C811 / C823) + 0.402462e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1063 = xc_math::log(xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C823) +
                         0.37273024e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1064 = 0.01554535 * (C1062 - -0.149573794914e2 * C1063 / 0.87173106479036e2);
    const double C1065 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1133 =
        ((((C845 * 2 * C800 / xc_math::pow(C800, 4) -
            (C843 * C806 * 2 * C800 * 4 * xc_math::pow(C800, 3) -
             xc_math::pow(C800, 4) * 2 * C843 * C806) /
                xc_math::pow(C800, 8)) *
               C843 -
           C917 / xc_math::pow(C800, 2)) -
          (-C845 * C843 * 2 * C800) / xc_math::pow(C800, 4)) *
             C843 +
         ((-C843) / xc_math::pow(C800, 2) - C843 / xc_math::pow(C800, 2)) * C1067) +
        C845 * 2 * C800 * xc_math::pow(C843, 2) / xc_math::pow(C800, 4);
    const double C1134 = C847 *
                         (C847 * -3. * C847 * 2 * C808 * 4 * xc_math::pow(C808, 3) -
                          xc_math::pow(C808, 4) * -6. * xc_math::pow(C847, 2)) /
                         xc_math::pow(C808, 8);
    const double C1135 =
        ((C802 * (C802 - 1) * (C802 - 2) * xc_math::pow(C810, C802 - 3) * xc_math::pow(C849, 2) +
          C802 * (C802 - 1) * xc_math::pow(C810, C802 - 2) * C919) *
             C849 +
         C802 * (C802 - 1) * xc_math::pow(C810, C802 - 2) * 2 * C849 * C1069) +
        C802 * xc_math::pow(C810, C802 - 1) * C1134;
    const double C1136 =
        (2. * C1135 / (2 * xc_math::sqrt(C811)) +
         ((-2. * C920 / xc_math::sqrt(C811)) / xc_math::pow(2 * xc_math::sqrt(C811), 2) -
          (-2. * xc_math::pow(C850, 2) *
           (4 * C811 / xc_math::sqrt(C811) +
            xc_math::pow(2 * xc_math::sqrt(C811), 2) / (2 * xc_math::sqrt(C811)))) /
              xc_math::pow(xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2), 2)) *
             C850) -
        C1070 * 4. * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1137 =
        (0.13072e2 * C1135 / (2 * xc_math::sqrt(C811)) +
         ((-0.13072e2 * C920 / xc_math::sqrt(C811)) / xc_math::pow(2 * xc_math::sqrt(C811), 2) -
          (-0.13072e2 * xc_math::pow(C850, 2) *
           (4 * C811 / xc_math::sqrt(C811) +
            xc_math::pow(2 * xc_math::sqrt(C811), 2) / (2 * xc_math::sqrt(C811)))) /
              xc_math::pow(xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2), 2)) *
             C850) -
        C1070 * 0.26144e2 * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1138 =
        (0.201231e2 * C1135 / (2 * xc_math::sqrt(C811)) +
         ((-0.201231e2 * C920 / xc_math::sqrt(C811)) / xc_math::pow(2 * xc_math::sqrt(C811), 2) -
          (-0.201231e2 * xc_math::pow(C850, 2) *
           (4 * C811 / xc_math::sqrt(C811) +
            xc_math::pow(2 * xc_math::sqrt(C811), 2) / (2 * xc_math::sqrt(C811)))) /
              xc_math::pow(xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2), 2)) *
             C850) -
        C1070 * 0.402462e2 * C850 /
            (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1139 =
        (C1135 / (2 * xc_math::sqrt(C811)) +
         ((-C920 / xc_math::sqrt(C811)) / xc_math::pow(2 * xc_math::sqrt(C811), 2) -
          (-xc_math::pow(C850, 2) *
           (4 * C811 / xc_math::sqrt(C811) +
            xc_math::pow(2 * xc_math::sqrt(C811), 2) / (2 * xc_math::sqrt(C811)))) /
              xc_math::pow(xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2), 2)) *
             C850) -
        C1070 * 2 * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1140 = C1135 + C1137;
    const double C1141 = C1135 + C1138;
    const double C1142 = C1136;
    const double C1143 = C1136;
    const double C1144 = (4 * C854 * C1074 + 2 * C924 * C854) + 2 * C816 * C1139;
    const double C1145 = C1140;
    const double C1146 = C1141;
    const double C1147 =
        (C1077 *
             (C857 * xc_math::sqrt(0.00002016e2) * 2 * C819 +
              C857 * xc_math::sqrt(0.00002016e2) * 2 * C819) /
             xc_math::pow(C819, 4) +
         ((xc_math::pow(C819, 4) * C857 * 2 * C857 * xc_math::sqrt(0.00002016e2) -
           C857 * C857 * xc_math::sqrt(0.00002016e2) * 2 * C819 * 4 * xc_math::pow(C819, 3)) /
              xc_math::pow(C819, 8) -
          (-C927 * xc_math::sqrt(0.00002016e2) * 2 * C819) / xc_math::pow(C819, 4)) *
             C857) -
        C1142 * xc_math::sqrt(0.00002016e2) / xc_math::pow(C819, 2);
    const double C1148 =
        (C1078 *
             (C858 * xc_math::sqrt(0.0137284639e2) * 2 * C820 +
              C858 * xc_math::sqrt(0.0137284639e2) * 2 * C820) /
             xc_math::pow(C820, 4) +
         ((xc_math::pow(C820, 4) * C858 * 2 * C858 * xc_math::sqrt(0.0137284639e2) -
           C858 * C858 * xc_math::sqrt(0.0137284639e2) * 2 * C820 * 4 * xc_math::pow(C820, 3)) /
              xc_math::pow(C820, 8) -
          (-C928 * xc_math::sqrt(0.0137284639e2) * 2 * C820) / xc_math::pow(C820, 4)) *
             C858) -
        C1143 * xc_math::sqrt(0.0137284639e2) / xc_math::pow(C820, 2);
    const double C1149 =
        ((((C1135 / C822 + ((((C850 * 2 * C822 / xc_math::pow(C822, 4) -
                               (C860 * C811 * 2 * C822 * 4 * xc_math::pow(C822, 3) -
                                xc_math::pow(C822, 4) * 2 * C860 * C811) /
                                   xc_math::pow(C822, 8)) *
                                  C860 -
                              C920 / xc_math::pow(C822, 2)) -
                             (-C930 * C811 * 2 * C822) / xc_math::pow(C822, 4)) -
                            (-C850 * C860 * 2 * C822) / xc_math::pow(C822, 4)) *
                               C860) +
           ((-C860) / xc_math::pow(C822, 2) - C860 / xc_math::pow(C822, 2)) * C1070) +
          ((((-C850) / xc_math::pow(C822, 2) - (-C860 * C811 * 2 * C822) / xc_math::pow(C822, 4)) +
            C860 * C811 * 2 * C822 / xc_math::pow(C822, 4)) -
           C850 / xc_math::pow(C822, 2)) *
              C1080) +
         (2 * C822 * xc_math::pow(C860, 2) / xc_math::pow(C822, 4) - C930 / xc_math::pow(C822, 2)) *
             C850) -
        C1145 * C811 / xc_math::pow(C822, 2);
    const double C1150 =
        ((((C1144 / C822 + ((((C859 * 2 * C822 / xc_math::pow(C822, 4) -
                               (C860 * C821 * 2 * C822 * 4 * xc_math::pow(C822, 3) -
                                xc_math::pow(C822, 4) * 2 * C860 * C821) /
                                   xc_math::pow(C822, 8)) *
                                  C860 -
                              C929 / xc_math::pow(C822, 2)) -
                             (-C930 * C821 * 2 * C822) / xc_math::pow(C822, 4)) -
                            (-C859 * C860 * 2 * C822) / xc_math::pow(C822, 4)) *
                               C860) +
           ((-C860) / xc_math::pow(C822, 2) - C860 / xc_math::pow(C822, 2)) * C1079) +
          ((((-C859) / xc_math::pow(C822, 2) - (-C860 * C821 * 2 * C822) / xc_math::pow(C822, 4)) +
            C860 * C821 * 2 * C822 / xc_math::pow(C822, 4)) -
           C859 / xc_math::pow(C822, 2)) *
              C1080) +
         (2 * C822 * xc_math::pow(C860, 2) / xc_math::pow(C822, 4) - C930 / xc_math::pow(C822, 2)) *
             C859) -
        C1145 * C821 / xc_math::pow(C822, 2);
    const double C1151 =
        (C1147 / (xc_math::pow(C824, 2) + 1) +
         ((-C932 * 2 * C824) / xc_math::pow(xc_math::pow(C824, 2) + 1, 2) -
          (xc_math::pow(xc_math::pow(C824, 2) + 1, 2) * 2 * xc_math::pow(C862, 2) -
           2 * C824 * xc_math::pow(C862, 2) * 4 * C824 * (xc_math::pow(C824, 2) + 1)) /
              xc_math::pow(xc_math::pow(C824, 2) + 1, 4)) *
             C862) -
        C1082 * 2 * C824 * 2 * C862 / xc_math::pow(xc_math::pow(C824, 2) + 1, 2);
    const double C1152 =
        (C1148 / (xc_math::pow(C825, 2) + 1) +
         ((-C933 * 2 * C825) / xc_math::pow(xc_math::pow(C825, 2) + 1, 2) -
          (xc_math::pow(xc_math::pow(C825, 2) + 1, 2) * 2 * xc_math::pow(C863, 2) -
           2 * C825 * xc_math::pow(C863, 2) * 4 * C825 * (xc_math::pow(C825, 2) + 1)) /
              xc_math::pow(xc_math::pow(C825, 2) + 1, 4)) *
             C863) -
        C1083 * 2 * C825 * 2 * C863 / xc_math::pow(xc_math::pow(C825, 2) + 1, 2);
    const double C1153 = 0.24506856e2 * C1151;
    const double C1154 = 0.26144e2 * C1151;
    const double C1155 =
        (C1149 / C826 + ((-C934) / xc_math::pow(C826, 2) -
                         (-xc_math::pow(C864, 2) * 2 * C826) / xc_math::pow(C826, 4)) *
                            C864) -
        C1084 * 2 * C864 / xc_math::pow(C826, 2);
    const double C1156 =
        (C1150 / C827 + ((-C935) / xc_math::pow(C827, 2) -
                         (-xc_math::pow(C865, 2) * 2 * C827) / xc_math::pow(C827, 4)) *
                            C865) -
        C1085 * 2 * C865 / xc_math::pow(C827, 2);
    const double C1157 = xc_math::sqrt(1 / 0.00002016e2) * C1153;
    const double C1158 = xc_math::sqrt(1 / 0.00002016e2) * C1154;
    const double C1159 = C1155 + C1158;
    const double C1160 = C1156 + C1157;
    const double C1161 = -5.350186592 * C1160;
    const double C1162 = C1161 / 37.537128437796;
    const double C1163 = C1159 - C1162;
    const double C1164 = 0.0310907 * C1163;
    const double C1165 =
        C848 *
        (C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1)) /
        (2. * (xc_math::pow(2., C802) - 1.));
    const double C1166 = (C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2) -
                          C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2)) *
                         C848;
    const double C1167 = ((C1068 * C800 * C951 + C843 * C848 * C951) + C1166 * C848 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1168 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C850 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C861;
    const double C1169 =
        (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
          -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C953)) *
             C850 -
         C861 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C953) +
        C1168 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / xc_math::pow(C953, 2);
    const double C1170 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1169 +
        C954 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C848;
    const double C1171 =
        (0. * C823 +
         (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
          xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
             -0.149573794914e2 * C823 * C850) +
        (-0.149573794914e2 * xc_math::sqrt(C811) * C823 *
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) +
         xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * -0.149573794914e2 *
             C823) *
            C861;
    const double C1172 =
        C850 *
            (xc_math::sqrt(C811) *
                 (xc_math::sqrt(C811) * C823 + (xc_math::sqrt(C811) + 0.743294) * C823) /
                 (2 * xc_math::sqrt(C811)) -
             xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) /
                 (2 * xc_math::sqrt(C811))) /
            C811 +
        C861 * xc_math::sqrt(C811) * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811);
    const double C1173 =
        C850 *
            (2 * xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) /
                 xc_math::sqrt(C811) -
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / xc_math::sqrt(C811)) /
            xc_math::pow(2 * xc_math::sqrt(C811), 2) +
        C861 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / (2 * xc_math::sqrt(C811));
    const double C1174 =
        (((0. * (C957 + C958) +
           C850 * 0.87173106479036e2 * (C957 + C958) * C823 / (2 * xc_math::sqrt(C811))) +
          (xc_math::sqrt(C811) + 0.743294) * 0.87173106479036e2 * (C957 + C958) * C861) +
         (0.87173106479036e2 * (xc_math::sqrt(C811) + 0.743294) * C823 + 0. * (C957 + C958)) *
             C1172) +
        (0.87173106479036e2 * (xc_math::sqrt(C811) + 0.743294) * C823 + 0. * (C957 + C958)) * C1173;
    const double C1175 = (0.87173106479036e2 * C1171 / (2 * xc_math::sqrt(C811)) -
                          C850 * 0.87173106479036e2 * C956 /
                              (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2))) +
                         14.9573794914 * C1174;
    const double C1176 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C850 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C861;
    const double C1177 = ((C861 * (xc_math::pow(C823, 2) * 2 * C823 * xc_math::pow(C811, 2) -
                                   xc_math::pow(C823 * C811, 2) * 2 * C823) +
                           C850 * xc_math::pow(C823, 2) * 2 * C811 * xc_math::pow(C823, 2)) /
                              xc_math::pow(C823 * C811, 4) -
                          C1175 / xc_math::pow(C961, 2)) +
                         C1176 * C960 * 2 * C961 / xc_math::pow(C961, 4);
    const double C1178 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1177 +
        C962 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C848;
    const double C1179 = ((0.01554535 * C843 * C1170 + C800 * 0.01554535 * C963 * C1070) +
                          C850 * 0.01554535 * C963 * C843) +
                         C850 * 0.01554535 * C800 * C1178;
    const double C1180 = (C811 * 3 * xc_math::pow(C823, 2) -
                          (xc_math::pow(C823, 2) * C811 + 2 * C811 * xc_math::pow(C823, 2))) *
                         C861;
    const double C1181 =
        (0. * C823 * (xc_math::sqrt(C811) + 0.743294) +
         (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
              0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) +
          2 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * 0.149573794914e2 * C823 *
              (xc_math::sqrt(C811) + 0.743294)) *
             C861) +
        (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
             0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811)) +
         0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) * xc_math::pow(C823, 2) *
             (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811)) *
            C850;
    const double C1182 =
        (0. * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) +
         (xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 * 0.87173106479036e2 *
              xc_math::pow(C823, 2) / (2 * xc_math::sqrt(C811)) +
          0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) * C823 *
              (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811)) *
             C850) +
        (xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 * 0.174346212958072e3 * C823 *
             (xc_math::sqrt(C811) + 0.743294) +
         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * 0.87173106479036e2 *
             xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294)) *
            C861;
    const double C1183 = (0.87173106479036e2 * C1181 / xc_math::sqrt(C811) +
                          ((-0.87173106479036e2 * C966 / (2 * xc_math::sqrt(C811))) / C811 -
                           (-0.149573794914e2 * C967 / (2 * xc_math::sqrt(C811))) / C811) *
                              C850) +
                         -14.9573794914 * C1182 / xc_math::sqrt(C811);
    const double C1184 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C861 +
        C850 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1185 = (((C1180 / xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
                            C861 * C965 * 4 * C823 * C811 * xc_math::pow(C823, 2) * C811 /
                                xc_math::pow(xc_math::pow(C823, 2) * C811, 4)) -
                           C850 * C965 * 2 * C811 * xc_math::pow(C823, 4) /
                               xc_math::pow(xc_math::pow(C823, 2) * C811, 4)) -
                          C1183 / xc_math::pow(C969, 2)) +
                         C1184 * C968 * 2 * C969 / xc_math::pow(C969, 4);
    const double C1186 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1185 +
        C970 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C848;
    const double C1187 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C850 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C861;
    const double C1188 =
        (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
          -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C972)) *
             C850 -
         C861 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C972) +
        C1187 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / xc_math::pow(C972, 2);
    const double C1189 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C848;
    const double C1190 = (((((C1179 + C800 * 0.01554535 * C971 * C1081) +
                             (C861 * 0.01554535 * C971 + C848 * 0.01554535 * C973 * C974) * C843) +
                            C861 * 0.01554535 * C800 * C1186) +
                           C800 * 0.01554535 * C973 * C974 * C1068) +
                          C848 * C800 * 0.01554535 * C974 * C1188) +
                         C848 * C800 * 0.01554535 * C973 * C1189;
    const double C1191 =
        (((C843 * C879 * C1165 + C879 * C1167) + ((C950 + 1) * C843 + C952) * C1099) +
         C1070 * C975 / (2. * (xc_math::pow(2., C802) - 1.))) +
        C1190 * C850 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1192 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C861 +
        C850 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1193 =
        (C850 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C977) +
         C861 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C977) -
        C1192 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C977, 2);
    const double C1194 =
        (C850 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C861 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C1193;
    const double C1195 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1194 +
        C979 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C848;
    const double C1196 = C1195 * 0.01554535 * C843 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1197 =
        (0. * (xc_math::sqrt(C811) + 0.743294) +
         (-0.149573794914e2 * xc_math::sqrt(C811) * C823 *
              xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / (2 * xc_math::sqrt(C811)) +
          (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
           xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
              -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294)) *
             C850) +
        xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * -0.149573794914e2 *
            (xc_math::sqrt(C811) + 0.743294) * C861;
    const double C1198 =
        0.87173106479036e2 *
        (xc_math::sqrt(C811) * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / (2 * xc_math::sqrt(C811))) *
        C850;
    const double C1199 = ((87.173106479036 * C1197 -
                           C850 * -0.149573794914e2 * C983 * C823 / (2 * xc_math::sqrt(C811))) -
                          -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C983 * C861) -
                         -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 * C1198;
    const double C1200 =
        (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C984 * C848 +
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1199;
    const double C1201 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C850 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C861;
    const double C1202 =
        ((C1070 * C800 * -0.01554535 * C985 + C843 * C850 * -0.01554535 * C985) +
         C1200 * C850 * -0.01554535 * C800) /
            (xc_math::pow(C986, 2) * 2. * (xc_math::pow(2., C802) - 1.)) -
        C1201 * C850 * C800 * -0.01554535 * C985 * 2 * C986 * 2. * (xc_math::pow(2., C802) - 1.) /
            xc_math::pow(xc_math::pow(C986, 2) * 2. * (xc_math::pow(2., C802) - 1.), 2);
    const double C1203 =
        ((C811 * C823 * 2 * C823 + C823 * 2 * C823 * C811) - xc_math::pow(C823, 2) * 2 * C811) *
            C850 +
        ((C811 * C823 * 2 * C811 + C811 * 2 * C823 * C811) - 2 * C823 * xc_math::pow(C811, 2)) *
            C861;
    const double C1204 =
        (0. * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) +
         2 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * 0.149573794914e2 *
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C861) +
        C850 *
            (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
                 0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) +
             0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
                 xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294)) /
            xc_math::sqrt(C811);
    const double C1205 =
        (0. * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) +
         C850 *
             (xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 * 0.174346212958072e3 * C823 *
                  (xc_math::sqrt(C811) + 0.743294) +
              0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 *
                  (xc_math::sqrt(C811) + 0.743294)) /
             xc_math::sqrt(C811)) +
        (xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 * 0.174346212958072e3 *
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) +
         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * 0.174346212958072e3 * C823 *
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) *
            C861;
    const double C1206 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C861 +
        C850 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1207 = (87.173106479036 * C1204 - 14.9573794914 * C1205) / xc_math::pow(C991, 2) -
                         C1206 * (0.87173106479036e2 * C989 - 0.149573794914e2 * C990) * 2 * C991 /
                             xc_math::pow(C991, 4);
    const double C1208 =
        (((C1203 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) /
               xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
           C861 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C988 *
               4 * C823 * C811 * xc_math::pow(C823, 2) * C811 /
               xc_math::pow(xc_math::pow(C823, 2) * C811, 4)) -
          C850 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C988 * 2 *
              C811 * xc_math::pow(C823, 4) / xc_math::pow(xc_math::pow(C823, 2) * C811, 4)) +
         (2. - (xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803))) * C1207) +
        (C988 / xc_math::pow(xc_math::pow(C823, 2) * C811, 2) - C992) *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C848;
    const double C1209 = ((C1081 * C800 * 0.01554535 * C993 + C843 * C861 * 0.01554535 * C993) +
                          C1208 * C861 * 0.01554535 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1210 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C861 +
        C850 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1211 =
        (C850 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C995) +
         C861 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C995) -
        C1210 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C995, 2);
    const double C1212 =
        (C850 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C861 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C1211;
    const double C1213 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C848;
    const double C1214 =
        (((C1068 * C800 * 0.01554535 * C997 * C998 + C843 * C848 * 0.01554535 * C997 * C998) +
          C1212 * C848 * C800 * 0.01554535 * C998) +
         C1213 * C848 * C800 * 0.01554535 * C997) /
        (2. * (xc_math::pow(2., C802) - 1.));
    const double C1215 =
        (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1000) *
        (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
        C848;
    const double C1216 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C848;
    const double C1217 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1002) * C1216;
    const double C1218 = ((((C843 * 0.01554535 * C1001 + C848 * C800 * C1004) * C1087 +
                            C867 * 0.01554535 * C843 * C1215) +
                           C867 * C800 * C1004 * C1068) +
                          C867 * C848 * C1004 * C843) +
                         C867 * C848 * C800 * C1217;
    const double C1219 =
        (((((C1191 + C861 * C1196) + C861 * C1202) + C861 * C1209) + C861 * C1214) +
         (((C981 + C987) + C994) + C999) * C1081) +
        C1218 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1220 =
        (C850 * C823 / (C823 * C811) - C861 * C811 * C823 / (xc_math::pow(C823, 2) * C811)) +
        xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) * C867;
    const double C1221 =
        (C850 * (xc_math::sqrt(C811) + 0.743294) * C823 /
             (xc_math::sqrt(C811) * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) -
         C861 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
             (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2))) +
        xc_math::sqrt(0.1389278318104576e4 / 0.0137284639e2) * C867;
    const double C1222 = 0.01554535 * C1220 + 0.2325176992766349 * C1221 / 0.87173106479036e2;
    const double C1223 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C848;
    const double C1224 = (C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2) -
                          C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2)) *
                         C848;
    const double C1225 =
        ((((C843 * C1010 * C1222 - C843 * C1010 * C879) + C843 * (C1009 - C841) * C1223) +
          C800 * C1011 * C1099) +
         C879 * C1011 * C843) +
        C879 * C800 * C1224;
    const double C1226 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C850 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C861;
    const double C1227 = (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
                           -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C1013)) *
                              C850 -
                          C861 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C1013) +
                         C1226 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 /
                             xc_math::pow(C1013, 2);
    const double C1228 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C848;
    const double C1229 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C861 +
        C850 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1230 =
        (C850 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C1016) +
         C861 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C1016) -
        C1229 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C1016, 2);
    const double C1231 =
        (C850 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C861 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C1230;
    const double C1232 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C848;
    const double C1233 =
        ((((((C1225 + C800 * 0.01554535 * C1014 * C1015 * C1070) +
             (C850 * 0.01554535 * C1014 * C1015 + C861 * 0.01554535 * C1018 * C1019) * C843) +
            C850 * C800 * 0.01554535 * C1015 * C1227) +
           C850 * C800 * 0.01554535 * C1014 * C1228) +
          C800 * 0.01554535 * C1018 * C1019 * C1081) +
         C861 * C800 * 0.01554535 * C1019 * C1231) +
        C861 * C800 * 0.01554535 * C1018 * C1232;
    const double C1234 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C848;
    const double C1235 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1021) * C1234;
    const double C1236 =
        (C850 * C823 / (C823 * C811) - C861 * C811 * C823 / (xc_math::pow(C823, 2) * C811)) +
        xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) * C867;
    const double C1237 =
        (C850 * (xc_math::sqrt(C811) + 0.743294) * C823 /
             (xc_math::sqrt(C811) * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) -
         C861 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
             (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2))) +
        xc_math::sqrt(0.1389278318104576e4 / 0.0137284639e2) * C867;
    const double C1238 = 0.01554535 * C1236 + 0.2325176992766349 * C1237 / 0.87173106479036e2;
    const double C1239 = C803 * (1 - C803) * (2 - C803) * xc_math::pow(1. - C809, C803 - 3) * C848;
    const double C1240 =
        C803 * (C803 - 1) * (C803 - 2) * xc_math::pow(C809 + 1., C803 - 3) * C848 - C1239;
    const double C1241 = ((((((C1233 + C800 * C1023 * C1087) +
                              (C867 * C1023 + C848 * (C1026 - C841) * C1028) * C843) +
                             C867 * C800 * C1235) +
                            C800 * (C1026 - C841) * C1028 * C1068) +
                           C848 * C800 * C1028 * C1238) -
                          C848 * C800 * C1028 * C879) +
                         C848 * C800 * (C1026 - C841) * C1240;
    const double C1242 =
        C848 *
        (C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1)) /
        (2. * (xc_math::pow(2., C802) - 1.));
    const double C1243 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C850 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C861;
    const double C1244 = (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
                           -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C1031)) *
                              C850 -
                          C861 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C1031) +
                         C1243 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 /
                             xc_math::pow(C1031, 2);
    const double C1245 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1244 +
        C1032 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C848;
    const double C1246 = (C1070 * 0.01554535 * C1033 + C1245 * 0.01554535 * C850) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1247 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C861 +
        C850 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1248 =
        (C850 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C1035) +
         C861 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C1035) -
        C1247 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C1035, 2);
    const double C1249 =
        (C850 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C861 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C1248;
    const double C1250 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1249 +
        C1037 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C848;
    const double C1251 = (C1081 * 0.01554535 * C1038 + C1250 * 0.01554535 * C861) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1252 =
        (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1040) *
        (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
        C848;
    const double C1253 = (C1087 * 0.01554535 * C1041 + C1252 * 0.01554535 * C867) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1254 =
        (C850 * C823 / (C823 * C811) - C861 * C811 * C823 / (xc_math::pow(C823, 2) * C811)) +
        xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) * C867;
    const double C1255 =
        (C850 * (xc_math::sqrt(C811) + 0.743294) * C823 /
             (xc_math::sqrt(C811) * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) -
         C861 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
             (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2))) +
        xc_math::sqrt(0.1389278318104576e4 / 0.0137284639e2) * C867;
    const double C1256 = 0.01554535 * C1254 + 0.2325176992766349 * C1255 / 0.87173106479036e2;
    const double C1257 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C848;
    const double C1258 = ((C1068 * (C1045 - C841) * C1046 + C1256 * C848 * C1046) /
                              (2. * (xc_math::pow(2., C802) - 1.)) -
                          C879 * C848 * C1046 / (2. * (xc_math::pow(2., C802) - 1.))) +
                         C1257 * C848 * (C1045 - C841) / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1259 = (((((((C1219 + C1068 * C1029 / (2. * (xc_math::pow(2., C802) - 1.))) +
                               C1241 * C848 / (2. * (xc_math::pow(2., C802) - 1.))) +
                              C879 * C843 * C1242) +
                             (C1030 + 1) * C843 * C1099) +
                            C843 * C1246) +
                           C843 * C1251) +
                          C843 * C1253) +
                         C843 * C1258;
    const double C1260 =
        C848 *
        (C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1)) /
        (2. * (xc_math::pow(2., C802) - 1.));
    const double C1261 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C850 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C861;
    const double C1262 = (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
                           -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C1050)) *
                              C850 -
                          C861 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C1050) +
                         C1261 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 /
                             xc_math::pow(C1050, 2);
    const double C1263 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1262 +
        C1051 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C848;
    const double C1264 = ((C1135 * C800 * 0.01554535 * C1052 + C843 * C920 * 0.01554535 * C1052) +
                          C1263 * C920 * 0.01554535 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1265 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C861 +
        C850 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1266 =
        (C850 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C1054) +
         C861 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C1054) -
        C1265 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C1054, 2);
    const double C1267 =
        (C850 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C861 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C1266;
    const double C1268 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1267 +
        C1056 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C848;
    const double C1269 = ((C1146 * C800 * 0.01554535 * C1057 + C843 * C931 * 0.01554535 * C1057) +
                          C1268 * C931 * 0.01554535 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1270 =
        (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1059) *
        (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
        C848;
    const double C1271 = ((C1152 * C800 * 0.01554535 * C1060 + C843 * C937 * 0.01554535 * C1060) +
                          C1270 * C937 * 0.01554535 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1272 =
        (C850 * C823 / (C823 * C811) - C861 * C811 * C823 / (xc_math::pow(C823, 2) * C811)) +
        xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) * C867;
    const double C1273 =
        (C850 * (xc_math::sqrt(C811) + 0.743294) * C823 /
             (xc_math::sqrt(C811) * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) -
         C861 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
             (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2))) +
        xc_math::sqrt(0.1389278318104576e4 / 0.0137284639e2) * C867;
    const double C1274 = 0.01554535 * C1272 + 0.2325176992766349 * C1273 / 0.87173106479036e2;
    const double C1275 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C848;
    const double C1276 =
        (((C1133 * C800 * (C1064 - C841) * C1065 + C843 * C918 * (C1064 - C841) * C1065) +
          C1274 * C918 * C800 * C1065) /
             (2. * (xc_math::pow(2., C802) - 1.)) -
         C879 * C918 * C800 * C1065 / (2. * (xc_math::pow(2., C802) - 1.))) +
        C1275 * C918 * C800 * (C1064 - C841) / (2. * (xc_math::pow(2., C802) - 1.));
    tensor.upper[0] = ((((((C1259 + (C1049 + 1) * C949 * C843) + C800 * C949 * C1260) +
                          C800 * (C1049 + 1) * C1164) +
                         C1264) +
                        C1269) +
                       C1271) +
                      C1276;

    const double C880 = 1;
    const double C881 = -1;
    const double C882 = 0.9999999999999999 * C881 + 0.;
    const double C883 = Pi * C880;
    const double C884 = 4. * C883;
    const double C885 = C882 / C800 - C880 * C806 / xc_math::pow(C800, 2);
    const double C886 = -3. * C884 / xc_math::pow(C808, 2);
    const double C887 = C802 * xc_math::pow(C810, C802 - 1) * C886;
    const double C888 = 2. * C887 / (2 * xc_math::sqrt(C811));
    const double C889 = 0.13072e2 * C887 / (2 * xc_math::sqrt(C811));
    const double C890 = 0.201231e2 * C887 / (2 * xc_math::sqrt(C811));
    const double C891 = C887 / (2 * xc_math::sqrt(C811));
    const double C892 = C887 + C889;
    const double C893 = C887 + C890;
    const double C894 = C888;
    const double C895 = C888;
    const double C896 = 2 * C816 * C891;
    const double C897 = C892;
    const double C898 = C893;
    const double C899 = (-C894 * xc_math::sqrt(0.00002016e2)) / xc_math::pow(C819, 2);
    const double C900 = (-C895 * xc_math::sqrt(0.0137284639e2)) / xc_math::pow(C820, 2);
    const double C901 = C887 / C822 - C897 * C811 / xc_math::pow(C822, 2);
    const double C902 = C896 / C822 - C897 * C821 / xc_math::pow(C822, 2);
    const double C903 = C899 / (xc_math::pow(C824, 2) + 1);
    const double C904 = C900 / (xc_math::pow(C825, 2) + 1);
    const double C905 = 0.24506856e2 * C903;
    const double C906 = 0.26144e2 * C903;
    const double C907 = C901 / C826;
    const double C908 = C902 / C827;
    const double C909 = xc_math::sqrt(1 / 0.00002016e2) * C905;
    const double C910 = xc_math::sqrt(1 / 0.00002016e2) * C906;
    const double C911 = C907 + C910;
    const double C912 = C908 + C909;
    const double C913 = -5.350186592 * C912;
    const double C914 = C913 / 37.537128437796;
    const double C915 = C911 - C914;
    const double C916 = 0.0310907 * C915;
    const double C1277 = 0.;
    const double C1278 = (C1277 / C800 + ((-C845) / xc_math::pow(C800, 2) -
                                          (-C843 * C806 * 2 * C800) / xc_math::pow(C800, 4)) *
                                             C880) -
                         C882 * C843 / xc_math::pow(C800, 2);
    const double C1279 = (-C884 * -3. * C847 * 2 * C808) / xc_math::pow(C808, 4);
    const double C1280 = C802 * (C802 - 1) * xc_math::pow(C810, C802 - 2) * C849 * C886 +
                         C802 * xc_math::pow(C810, C802 - 1) * C1279;
    const double C1281 =
        2. * C1280 / (2 * xc_math::sqrt(C811)) -
        C887 * 2. * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1282 =
        0.13072e2 * C1280 / (2 * xc_math::sqrt(C811)) -
        C887 * 0.13072e2 * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1283 =
        0.201231e2 * C1280 / (2 * xc_math::sqrt(C811)) -
        C887 * 0.201231e2 * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1284 =
        C1280 / (2 * xc_math::sqrt(C811)) -
        C887 * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1285 = C1280 + C1282;
    const double C1286 = C1280 + C1283;
    const double C1287 = C1281;
    const double C1288 = C1281;
    const double C1289 = 2 * C854 * C891 + 2 * C816 * C1284;
    const double C1290 = C1285;
    const double C1291 = C1286;
    const double C1292 =
        C894 * C857 * xc_math::sqrt(0.00002016e2) * 2 * C819 / xc_math::pow(C819, 4) -
        C1287 * xc_math::sqrt(0.00002016e2) / xc_math::pow(C819, 2);
    const double C1293 =
        C895 * C858 * xc_math::sqrt(0.0137284639e2) * 2 * C820 / xc_math::pow(C820, 4) -
        C1288 * xc_math::sqrt(0.0137284639e2) / xc_math::pow(C820, 2);
    const double C1294 = ((C1280 / C822 + ((-C850) / xc_math::pow(C822, 2) -
                                           (-C860 * C811 * 2 * C822) / xc_math::pow(C822, 4)) *
                                              C897) -
                          C1290 * C811 / xc_math::pow(C822, 2)) -
                         C887 * C860 / xc_math::pow(C822, 2);
    const double C1295 = ((C1289 / C822 + ((-C859) / xc_math::pow(C822, 2) -
                                           (-C860 * C821 * 2 * C822) / xc_math::pow(C822, 4)) *
                                              C897) -
                          C1290 * C821 / xc_math::pow(C822, 2)) -
                         C896 * C860 / xc_math::pow(C822, 2);
    const double C1296 = C1292 / (xc_math::pow(C824, 2) + 1) -
                         C899 * C862 * 2 * C824 / xc_math::pow(xc_math::pow(C824, 2) + 1, 2);
    const double C1297 = C1293 / (xc_math::pow(C825, 2) + 1) -
                         C900 * C863 * 2 * C825 / xc_math::pow(xc_math::pow(C825, 2) + 1, 2);
    const double C1298 = 0.24506856e2 * C1296;
    const double C1299 = 0.26144e2 * C1296;
    const double C1300 = C1294 / C826 - C901 * C864 / xc_math::pow(C826, 2);
    const double C1301 = C1295 / C827 - C902 * C865 / xc_math::pow(C827, 2);
    const double C1302 = xc_math::sqrt(1 / 0.00002016e2) * C1298;
    const double C1303 = xc_math::sqrt(1 / 0.00002016e2) * C1299;
    const double C1304 = C1300 + C1303;
    const double C1305 = C1301 + C1302;
    const double C1306 = -5.350186592 * C1305;
    const double C1307 = C1306 / 37.537128437796;
    const double C1308 = C1304 - C1307;
    const double C1309 = 0.0310907 * C1308;
    const double C1343 =
        ((((C845 * 2 * C800 / xc_math::pow(C800, 4) -
            (C843 * C806 * 2 * C800 * 4 * xc_math::pow(C800, 3) -
             xc_math::pow(C800, 4) * 2 * C843 * C806) /
                xc_math::pow(C800, 8)) *
               C843 -
           C917 / xc_math::pow(C800, 2)) -
          (-C845 * C843 * 2 * C800) / xc_math::pow(C800, 4)) *
             C880 +
         ((-C843) / xc_math::pow(C800, 2) - C843 / xc_math::pow(C800, 2)) * C1277) +
        C882 * 2 * C800 * xc_math::pow(C843, 2) / xc_math::pow(C800, 4);
    const double C1344 = C884 *
                         (C847 * -3. * C847 * 2 * C808 * 4 * xc_math::pow(C808, 3) -
                          xc_math::pow(C808, 4) * -6. * xc_math::pow(C847, 2)) /
                         xc_math::pow(C808, 8);
    const double C1345 =
        ((C802 * (C802 - 1) * (C802 - 2) * xc_math::pow(C810, C802 - 3) * xc_math::pow(C849, 2) +
          C802 * (C802 - 1) * xc_math::pow(C810, C802 - 2) * C919) *
             C886 +
         C802 * (C802 - 1) * xc_math::pow(C810, C802 - 2) * 2 * C849 * C1279) +
        C802 * xc_math::pow(C810, C802 - 1) * C1344;
    const double C1346 =
        (2. * C1345 / (2 * xc_math::sqrt(C811)) +
         ((-2. * C920 / xc_math::sqrt(C811)) / xc_math::pow(2 * xc_math::sqrt(C811), 2) -
          (-2. * xc_math::pow(C850, 2) *
           (4 * C811 / xc_math::sqrt(C811) +
            xc_math::pow(2 * xc_math::sqrt(C811), 2) / (2 * xc_math::sqrt(C811)))) /
              xc_math::pow(xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2), 2)) *
             C887) -
        C1280 * 4. * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1347 =
        (0.13072e2 * C1345 / (2 * xc_math::sqrt(C811)) +
         ((-0.13072e2 * C920 / xc_math::sqrt(C811)) / xc_math::pow(2 * xc_math::sqrt(C811), 2) -
          (-0.13072e2 * xc_math::pow(C850, 2) *
           (4 * C811 / xc_math::sqrt(C811) +
            xc_math::pow(2 * xc_math::sqrt(C811), 2) / (2 * xc_math::sqrt(C811)))) /
              xc_math::pow(xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2), 2)) *
             C887) -
        C1280 * 0.26144e2 * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1348 =
        (0.201231e2 * C1345 / (2 * xc_math::sqrt(C811)) +
         ((-0.201231e2 * C920 / xc_math::sqrt(C811)) / xc_math::pow(2 * xc_math::sqrt(C811), 2) -
          (-0.201231e2 * xc_math::pow(C850, 2) *
           (4 * C811 / xc_math::sqrt(C811) +
            xc_math::pow(2 * xc_math::sqrt(C811), 2) / (2 * xc_math::sqrt(C811)))) /
              xc_math::pow(xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2), 2)) *
             C887) -
        C1280 * 0.402462e2 * C850 /
            (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1349 =
        (C1345 / (2 * xc_math::sqrt(C811)) +
         ((-C920 / xc_math::sqrt(C811)) / xc_math::pow(2 * xc_math::sqrt(C811), 2) -
          (-xc_math::pow(C850, 2) *
           (4 * C811 / xc_math::sqrt(C811) +
            xc_math::pow(2 * xc_math::sqrt(C811), 2) / (2 * xc_math::sqrt(C811)))) /
              xc_math::pow(xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2), 2)) *
             C887) -
        C1280 * 2 * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1350 = C1345 + C1347;
    const double C1351 = C1345 + C1348;
    const double C1352 = C1346;
    const double C1353 = C1346;
    const double C1354 = (4 * C854 * C1284 + 2 * C924 * C891) + 2 * C816 * C1349;
    const double C1355 = C1350;
    const double C1356 = C1351;
    const double C1357 =
        (C1287 *
             (C857 * xc_math::sqrt(0.00002016e2) * 2 * C819 +
              C857 * xc_math::sqrt(0.00002016e2) * 2 * C819) /
             xc_math::pow(C819, 4) +
         ((xc_math::pow(C819, 4) * C857 * 2 * C857 * xc_math::sqrt(0.00002016e2) -
           C857 * C857 * xc_math::sqrt(0.00002016e2) * 2 * C819 * 4 * xc_math::pow(C819, 3)) /
              xc_math::pow(C819, 8) -
          (-C927 * xc_math::sqrt(0.00002016e2) * 2 * C819) / xc_math::pow(C819, 4)) *
             C894) -
        C1352 * xc_math::sqrt(0.00002016e2) / xc_math::pow(C819, 2);
    const double C1358 =
        (C1288 *
             (C858 * xc_math::sqrt(0.0137284639e2) * 2 * C820 +
              C858 * xc_math::sqrt(0.0137284639e2) * 2 * C820) /
             xc_math::pow(C820, 4) +
         ((xc_math::pow(C820, 4) * C858 * 2 * C858 * xc_math::sqrt(0.0137284639e2) -
           C858 * C858 * xc_math::sqrt(0.0137284639e2) * 2 * C820 * 4 * xc_math::pow(C820, 3)) /
              xc_math::pow(C820, 8) -
          (-C928 * xc_math::sqrt(0.0137284639e2) * 2 * C820) / xc_math::pow(C820, 4)) *
             C895) -
        C1353 * xc_math::sqrt(0.0137284639e2) / xc_math::pow(C820, 2);
    const double C1359 =
        ((((C1345 / C822 + ((((C850 * 2 * C822 / xc_math::pow(C822, 4) -
                               (C860 * C811 * 2 * C822 * 4 * xc_math::pow(C822, 3) -
                                xc_math::pow(C822, 4) * 2 * C860 * C811) /
                                   xc_math::pow(C822, 8)) *
                                  C860 -
                              C920 / xc_math::pow(C822, 2)) -
                             (-C930 * C811 * 2 * C822) / xc_math::pow(C822, 4)) -
                            (-C850 * C860 * 2 * C822) / xc_math::pow(C822, 4)) *
                               C897) +
           ((-C860) / xc_math::pow(C822, 2) - C860 / xc_math::pow(C822, 2)) * C1280) +
          ((((-C850) / xc_math::pow(C822, 2) - (-C860 * C811 * 2 * C822) / xc_math::pow(C822, 4)) +
            C860 * C811 * 2 * C822 / xc_math::pow(C822, 4)) -
           C850 / xc_math::pow(C822, 2)) *
              C1290) +
         (2 * C822 * xc_math::pow(C860, 2) / xc_math::pow(C822, 4) - C930 / xc_math::pow(C822, 2)) *
             C887) -
        C1355 * C811 / xc_math::pow(C822, 2);
    const double C1360 =
        ((((C1354 / C822 + ((((C859 * 2 * C822 / xc_math::pow(C822, 4) -
                               (C860 * C821 * 2 * C822 * 4 * xc_math::pow(C822, 3) -
                                xc_math::pow(C822, 4) * 2 * C860 * C821) /
                                   xc_math::pow(C822, 8)) *
                                  C860 -
                              C929 / xc_math::pow(C822, 2)) -
                             (-C930 * C821 * 2 * C822) / xc_math::pow(C822, 4)) -
                            (-C859 * C860 * 2 * C822) / xc_math::pow(C822, 4)) *
                               C897) +
           ((-C860) / xc_math::pow(C822, 2) - C860 / xc_math::pow(C822, 2)) * C1289) +
          ((((-C859) / xc_math::pow(C822, 2) - (-C860 * C821 * 2 * C822) / xc_math::pow(C822, 4)) +
            C860 * C821 * 2 * C822 / xc_math::pow(C822, 4)) -
           C859 / xc_math::pow(C822, 2)) *
              C1290) +
         (2 * C822 * xc_math::pow(C860, 2) / xc_math::pow(C822, 4) - C930 / xc_math::pow(C822, 2)) *
             C896) -
        C1355 * C821 / xc_math::pow(C822, 2);
    const double C1361 =
        (C1357 / (xc_math::pow(C824, 2) + 1) +
         ((-C932 * 2 * C824) / xc_math::pow(xc_math::pow(C824, 2) + 1, 2) -
          (xc_math::pow(xc_math::pow(C824, 2) + 1, 2) * 2 * xc_math::pow(C862, 2) -
           2 * C824 * xc_math::pow(C862, 2) * 4 * C824 * (xc_math::pow(C824, 2) + 1)) /
              xc_math::pow(xc_math::pow(C824, 2) + 1, 4)) *
             C899) -
        C1292 * 2 * C824 * 2 * C862 / xc_math::pow(xc_math::pow(C824, 2) + 1, 2);
    const double C1362 =
        (C1358 / (xc_math::pow(C825, 2) + 1) +
         ((-C933 * 2 * C825) / xc_math::pow(xc_math::pow(C825, 2) + 1, 2) -
          (xc_math::pow(xc_math::pow(C825, 2) + 1, 2) * 2 * xc_math::pow(C863, 2) -
           2 * C825 * xc_math::pow(C863, 2) * 4 * C825 * (xc_math::pow(C825, 2) + 1)) /
              xc_math::pow(xc_math::pow(C825, 2) + 1, 4)) *
             C900) -
        C1293 * 2 * C825 * 2 * C863 / xc_math::pow(xc_math::pow(C825, 2) + 1, 2);
    const double C1363 = 0.24506856e2 * C1361;
    const double C1364 = 0.26144e2 * C1361;
    const double C1365 =
        (C1359 / C826 + ((-C934) / xc_math::pow(C826, 2) -
                         (-xc_math::pow(C864, 2) * 2 * C826) / xc_math::pow(C826, 4)) *
                            C901) -
        C1294 * 2 * C864 / xc_math::pow(C826, 2);
    const double C1366 =
        (C1360 / C827 + ((-C935) / xc_math::pow(C827, 2) -
                         (-xc_math::pow(C865, 2) * 2 * C827) / xc_math::pow(C827, 4)) *
                            C902) -
        C1295 * 2 * C865 / xc_math::pow(C827, 2);
    const double C1367 = xc_math::sqrt(1 / 0.00002016e2) * C1363;
    const double C1368 = xc_math::sqrt(1 / 0.00002016e2) * C1364;
    const double C1369 = C1365 + C1368;
    const double C1370 = C1366 + C1367;
    const double C1371 = -5.350186592 * C1370;
    const double C1372 = C1371 / 37.537128437796;
    const double C1373 = C1369 - C1372;
    const double C1374 = 0.0310907 * C1373;
    const double C1375 =
        C885 *
        (C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1)) /
        (2. * (xc_math::pow(2., C802) - 1.));
    const double C1376 = (C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2) -
                          C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2)) *
                         C885;
    const double C1377 = ((C1278 * C800 * C951 + C880 * C848 * C951) + C1376 * C848 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1378 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C1379 =
        (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
          -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C953)) *
             C887 -
         C898 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C953) +
        C1378 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / xc_math::pow(C953, 2);
    const double C1380 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1379 +
        C954 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1381 =
        (0. * C823 +
         (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
          xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
             -0.149573794914e2 * C823 * C887) +
        (-0.149573794914e2 * xc_math::sqrt(C811) * C823 *
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) +
         xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * -0.149573794914e2 *
             C823) *
            C898;
    const double C1382 =
        C887 *
            (xc_math::sqrt(C811) *
                 (xc_math::sqrt(C811) * C823 + (xc_math::sqrt(C811) + 0.743294) * C823) /
                 (2 * xc_math::sqrt(C811)) -
             xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) /
                 (2 * xc_math::sqrt(C811))) /
            C811 +
        C898 * xc_math::sqrt(C811) * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811);
    const double C1383 =
        C887 *
            (2 * xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) /
                 xc_math::sqrt(C811) -
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / xc_math::sqrt(C811)) /
            xc_math::pow(2 * xc_math::sqrt(C811), 2) +
        C898 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / (2 * xc_math::sqrt(C811));
    const double C1384 =
        (((0. * (C957 + C958) +
           C887 * 0.87173106479036e2 * (C957 + C958) * C823 / (2 * xc_math::sqrt(C811))) +
          (xc_math::sqrt(C811) + 0.743294) * 0.87173106479036e2 * (C957 + C958) * C898) +
         (0.87173106479036e2 * (xc_math::sqrt(C811) + 0.743294) * C823 + 0. * (C957 + C958)) *
             C1382) +
        (0.87173106479036e2 * (xc_math::sqrt(C811) + 0.743294) * C823 + 0. * (C957 + C958)) * C1383;
    const double C1385 = (0.87173106479036e2 * C1381 / (2 * xc_math::sqrt(C811)) -
                          C887 * 0.87173106479036e2 * C956 /
                              (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2))) +
                         14.9573794914 * C1384;
    const double C1386 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C1387 = ((C898 * (xc_math::pow(C823, 2) * 2 * C823 * xc_math::pow(C811, 2) -
                                   xc_math::pow(C823 * C811, 2) * 2 * C823) +
                           C887 * xc_math::pow(C823, 2) * 2 * C811 * xc_math::pow(C823, 2)) /
                              xc_math::pow(C823 * C811, 4) -
                          C1385 / xc_math::pow(C961, 2)) +
                         C1386 * C960 * 2 * C961 / xc_math::pow(C961, 4);
    const double C1388 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1387 +
        C962 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1389 = ((0.01554535 * C843 * C1380 + C800 * 0.01554535 * C963 * C1280) +
                          C850 * 0.01554535 * C963 * C880) +
                         C850 * 0.01554535 * C800 * C1388;
    const double C1390 = (C811 * 3 * xc_math::pow(C823, 2) -
                          (xc_math::pow(C823, 2) * C811 + 2 * C811 * xc_math::pow(C823, 2))) *
                         C898;
    const double C1391 =
        (0. * C823 * (xc_math::sqrt(C811) + 0.743294) +
         (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
              0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) +
          2 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * 0.149573794914e2 * C823 *
              (xc_math::sqrt(C811) + 0.743294)) *
             C898) +
        (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
             0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811)) +
         0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) * xc_math::pow(C823, 2) *
             (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811)) *
            C887;
    const double C1392 =
        (0. * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) +
         (xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 * 0.87173106479036e2 *
              xc_math::pow(C823, 2) / (2 * xc_math::sqrt(C811)) +
          0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) * C823 *
              (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811)) *
             C887) +
        (xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 * 0.174346212958072e3 * C823 *
             (xc_math::sqrt(C811) + 0.743294) +
         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * 0.87173106479036e2 *
             xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294)) *
            C898;
    const double C1393 = (0.87173106479036e2 * C1391 / xc_math::sqrt(C811) +
                          ((-0.87173106479036e2 * C966 / (2 * xc_math::sqrt(C811))) / C811 -
                           (-0.149573794914e2 * C967 / (2 * xc_math::sqrt(C811))) / C811) *
                              C887) +
                         -14.9573794914 * C1392 / xc_math::sqrt(C811);
    const double C1394 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1395 = (((C1390 / xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
                            C898 * C965 * 4 * C823 * C811 * xc_math::pow(C823, 2) * C811 /
                                xc_math::pow(xc_math::pow(C823, 2) * C811, 4)) -
                           C887 * C965 * 2 * C811 * xc_math::pow(C823, 4) /
                               xc_math::pow(xc_math::pow(C823, 2) * C811, 4)) -
                          C1393 / xc_math::pow(C969, 2)) +
                         C1394 * C968 * 2 * C969 / xc_math::pow(C969, 4);
    const double C1396 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1395 +
        C970 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1397 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C1398 =
        (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
          -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C972)) *
             C887 -
         C898 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C972) +
        C1397 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / xc_math::pow(C972, 2);
    const double C1399 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1400 = (((((C1389 + C800 * 0.01554535 * C971 * C1291) +
                             (C861 * 0.01554535 * C971 + C848 * 0.01554535 * C973 * C974) * C880) +
                            C861 * 0.01554535 * C800 * C1396) +
                           C800 * 0.01554535 * C973 * C974 * C1278) +
                          C848 * C800 * 0.01554535 * C974 * C1398) +
                         C848 * C800 * 0.01554535 * C973 * C1399;
    const double C1401 =
        (((C843 * C879 * C1375 + C879 * C1377) + ((C950 + 1) * C843 + C952) * C1309) +
         C1280 * C975 / (2. * (xc_math::pow(2., C802) - 1.))) +
        C1400 * C850 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1402 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1403 =
        (C887 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C977) +
         C898 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C977) -
        C1402 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C977, 2);
    const double C1404 =
        (C887 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C898 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C1403;
    const double C1405 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1404 +
        C979 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1406 = C1405 * 0.01554535 * C843 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1407 =
        (0. * (xc_math::sqrt(C811) + 0.743294) +
         (-0.149573794914e2 * xc_math::sqrt(C811) * C823 *
              xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / (2 * xc_math::sqrt(C811)) +
          (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
           xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
              -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294)) *
             C887) +
        xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * -0.149573794914e2 *
            (xc_math::sqrt(C811) + 0.743294) * C898;
    const double C1408 =
        0.87173106479036e2 *
        (xc_math::sqrt(C811) * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / (2 * xc_math::sqrt(C811))) *
        C887;
    const double C1409 = ((87.173106479036 * C1407 -
                           C887 * -0.149573794914e2 * C983 * C823 / (2 * xc_math::sqrt(C811))) -
                          -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C983 * C898) -
                         -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 * C1408;
    const double C1410 =
        (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C984 * C885 +
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1409;
    const double C1411 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C1412 =
        ((C1280 * C800 * -0.01554535 * C985 + C880 * C850 * -0.01554535 * C985) +
         C1410 * C850 * -0.01554535 * C800) /
            (xc_math::pow(C986, 2) * 2. * (xc_math::pow(2., C802) - 1.)) -
        C1411 * C850 * C800 * -0.01554535 * C985 * 2 * C986 * 2. * (xc_math::pow(2., C802) - 1.) /
            xc_math::pow(xc_math::pow(C986, 2) * 2. * (xc_math::pow(2., C802) - 1.), 2);
    const double C1413 =
        ((C811 * C823 * 2 * C823 + C823 * 2 * C823 * C811) - xc_math::pow(C823, 2) * 2 * C811) *
            C887 +
        ((C811 * C823 * 2 * C811 + C811 * 2 * C823 * C811) - 2 * C823 * xc_math::pow(C811, 2)) *
            C898;
    const double C1414 =
        (0. * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) +
         2 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * 0.149573794914e2 *
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898) +
        C887 *
            (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
                 0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) +
             0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
                 xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294)) /
            xc_math::sqrt(C811);
    const double C1415 =
        (0. * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) +
         C887 *
             (xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 * 0.174346212958072e3 * C823 *
                  (xc_math::sqrt(C811) + 0.743294) +
              0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 *
                  (xc_math::sqrt(C811) + 0.743294)) /
             xc_math::sqrt(C811)) +
        (xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 * 0.174346212958072e3 *
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) +
         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * 0.174346212958072e3 * C823 *
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) *
            C898;
    const double C1416 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1417 = (87.173106479036 * C1414 - 14.9573794914 * C1415) / xc_math::pow(C991, 2) -
                         C1416 * (0.87173106479036e2 * C989 - 0.149573794914e2 * C990) * 2 * C991 /
                             xc_math::pow(C991, 4);
    const double C1418 =
        (((C1413 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) /
               xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
           C898 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C988 *
               4 * C823 * C811 * xc_math::pow(C823, 2) * C811 /
               xc_math::pow(xc_math::pow(C823, 2) * C811, 4)) -
          C887 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C988 * 2 *
              C811 * xc_math::pow(C823, 4) / xc_math::pow(xc_math::pow(C823, 2) * C811, 4)) +
         (2. - (xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803))) * C1417) +
        (C988 / xc_math::pow(xc_math::pow(C823, 2) * C811, 2) - C992) *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1419 = ((C1291 * C800 * 0.01554535 * C993 + C880 * C861 * 0.01554535 * C993) +
                          C1418 * C861 * 0.01554535 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1420 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1421 =
        (C887 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C995) +
         C898 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C995) -
        C1420 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C995, 2);
    const double C1422 =
        (C887 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C898 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C1421;
    const double C1423 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1424 =
        (((C1278 * C800 * 0.01554535 * C997 * C998 + C880 * C848 * 0.01554535 * C997 * C998) +
          C1422 * C848 * C800 * 0.01554535 * C998) +
         C1423 * C848 * C800 * 0.01554535 * C997) /
        (2. * (xc_math::pow(2., C802) - 1.));
    const double C1425 =
        (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1000) *
        (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
        C885;
    const double C1426 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1427 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1002) * C1426;
    const double C1428 = ((((C843 * 0.01554535 * C1001 + C848 * C800 * C1004) * C1297 +
                            C867 * 0.01554535 * C843 * C1425) +
                           C867 * C800 * C1004 * C1278) +
                          C867 * C848 * C1004 * C880) +
                         C867 * C848 * C800 * C1427;
    const double C1429 =
        (((((C1401 + C861 * C1406) + C861 * C1412) + C861 * C1419) + C861 * C1424) +
         (((C981 + C987) + C994) + C999) * C1291) +
        C1428 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1430 =
        (C887 * C823 / (C823 * C811) - C898 * C811 * C823 / (xc_math::pow(C823, 2) * C811)) +
        xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) * C904;
    const double C1431 =
        (C887 * (xc_math::sqrt(C811) + 0.743294) * C823 /
             (xc_math::sqrt(C811) * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) -
         C898 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
             (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2))) +
        xc_math::sqrt(0.1389278318104576e4 / 0.0137284639e2) * C904;
    const double C1432 = 0.01554535 * C1430 + 0.2325176992766349 * C1431 / 0.87173106479036e2;
    const double C1433 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1434 = (C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2) -
                          C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2)) *
                         C885;
    const double C1435 =
        ((((C843 * C1010 * C1432 - C843 * C1010 * C916) + C843 * (C1009 - C841) * C1433) +
          C800 * C1011 * C1309) +
         C879 * C1011 * C880) +
        C879 * C800 * C1434;
    const double C1436 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C1437 = (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
                           -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C1013)) *
                              C887 -
                          C898 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C1013) +
                         C1436 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 /
                             xc_math::pow(C1013, 2);
    const double C1438 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1439 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1440 =
        (C887 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C1016) +
         C898 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C1016) -
        C1439 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C1016, 2);
    const double C1441 =
        (C887 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C898 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C1440;
    const double C1442 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1443 =
        ((((((C1435 + C800 * 0.01554535 * C1014 * C1015 * C1280) +
             (C850 * 0.01554535 * C1014 * C1015 + C861 * 0.01554535 * C1018 * C1019) * C880) +
            C850 * C800 * 0.01554535 * C1015 * C1437) +
           C850 * C800 * 0.01554535 * C1014 * C1438) +
          C800 * 0.01554535 * C1018 * C1019 * C1291) +
         C861 * C800 * 0.01554535 * C1019 * C1441) +
        C861 * C800 * 0.01554535 * C1018 * C1442;
    const double C1444 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1445 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1021) * C1444;
    const double C1446 =
        (C887 * C823 / (C823 * C811) - C898 * C811 * C823 / (xc_math::pow(C823, 2) * C811)) +
        xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) * C904;
    const double C1447 =
        (C887 * (xc_math::sqrt(C811) + 0.743294) * C823 /
             (xc_math::sqrt(C811) * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) -
         C898 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
             (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2))) +
        xc_math::sqrt(0.1389278318104576e4 / 0.0137284639e2) * C904;
    const double C1448 = 0.01554535 * C1446 + 0.2325176992766349 * C1447 / 0.87173106479036e2;
    const double C1449 = C803 * (1 - C803) * (2 - C803) * xc_math::pow(1. - C809, C803 - 3) * C885;
    const double C1450 =
        C803 * (C803 - 1) * (C803 - 2) * xc_math::pow(C809 + 1., C803 - 3) * C885 - C1449;
    const double C1451 = ((((((C1443 + C800 * C1023 * C1297) +
                              (C867 * C1023 + C848 * (C1026 - C841) * C1028) * C880) +
                             C867 * C800 * C1445) +
                            C800 * (C1026 - C841) * C1028 * C1278) +
                           C848 * C800 * C1028 * C1448) -
                          C848 * C800 * C1028 * C916) +
                         C848 * C800 * (C1026 - C841) * C1450;
    const double C1452 =
        C885 *
        (C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1)) /
        (2. * (xc_math::pow(2., C802) - 1.));
    const double C1453 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C1454 = (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
                           -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C1031)) *
                              C887 -
                          C898 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C1031) +
                         C1453 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 /
                             xc_math::pow(C1031, 2);
    const double C1455 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1454 +
        C1032 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1456 = (C1280 * 0.01554535 * C1033 + C1455 * 0.01554535 * C850) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1457 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1458 =
        (C887 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C1035) +
         C898 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C1035) -
        C1457 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C1035, 2);
    const double C1459 =
        (C887 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C898 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C1458;
    const double C1460 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1459 +
        C1037 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1461 = (C1291 * 0.01554535 * C1038 + C1460 * 0.01554535 * C861) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1462 =
        (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1040) *
        (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
        C885;
    const double C1463 = (C1297 * 0.01554535 * C1041 + C1462 * 0.01554535 * C867) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1464 =
        (C887 * C823 / (C823 * C811) - C898 * C811 * C823 / (xc_math::pow(C823, 2) * C811)) +
        xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) * C904;
    const double C1465 =
        (C887 * (xc_math::sqrt(C811) + 0.743294) * C823 /
             (xc_math::sqrt(C811) * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) -
         C898 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
             (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2))) +
        xc_math::sqrt(0.1389278318104576e4 / 0.0137284639e2) * C904;
    const double C1466 = 0.01554535 * C1464 + 0.2325176992766349 * C1465 / 0.87173106479036e2;
    const double C1467 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1468 = ((C1278 * (C1045 - C841) * C1046 + C1466 * C848 * C1046) /
                              (2. * (xc_math::pow(2., C802) - 1.)) -
                          C916 * C848 * C1046 / (2. * (xc_math::pow(2., C802) - 1.))) +
                         C1467 * C848 * (C1045 - C841) / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1469 = (((((((C1429 + C1278 * C1029 / (2. * (xc_math::pow(2., C802) - 1.))) +
                               C1451 * C848 / (2. * (xc_math::pow(2., C802) - 1.))) +
                              C879 * C843 * C1452) +
                             (C1030 + 1) * C843 * C1309) +
                            C843 * C1456) +
                           C843 * C1461) +
                          C843 * C1463) +
                         C843 * C1468;
    const double C1470 =
        C885 *
        (C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1)) /
        (2. * (xc_math::pow(2., C802) - 1.));
    const double C1471 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C1472 = (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
                           -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C1050)) *
                              C887 -
                          C898 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C1050) +
                         C1471 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 /
                             xc_math::pow(C1050, 2);
    const double C1473 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1472 +
        C1051 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1474 = ((C1345 * C800 * 0.01554535 * C1052 + C880 * C920 * 0.01554535 * C1052) +
                          C1473 * C920 * 0.01554535 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1475 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1476 =
        (C887 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C1054) +
         C898 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C1054) -
        C1475 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C1054, 2);
    const double C1477 =
        (C887 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C898 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C1476;
    const double C1478 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1477 +
        C1056 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1479 = ((C1356 * C800 * 0.01554535 * C1057 + C880 * C931 * 0.01554535 * C1057) +
                          C1478 * C931 * 0.01554535 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1480 =
        (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1059) *
        (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
        C885;
    const double C1481 = ((C1362 * C800 * 0.01554535 * C1060 + C880 * C937 * 0.01554535 * C1060) +
                          C1480 * C937 * 0.01554535 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1482 =
        (C887 * C823 / (C823 * C811) - C898 * C811 * C823 / (xc_math::pow(C823, 2) * C811)) +
        xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) * C904;
    const double C1483 =
        (C887 * (xc_math::sqrt(C811) + 0.743294) * C823 /
             (xc_math::sqrt(C811) * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) -
         C898 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
             (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2))) +
        xc_math::sqrt(0.1389278318104576e4 / 0.0137284639e2) * C904;
    const double C1484 = 0.01554535 * C1482 + 0.2325176992766349 * C1483 / 0.87173106479036e2;
    const double C1485 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1486 =
        (((C1343 * C800 * (C1064 - C841) * C1065 + C880 * C918 * (C1064 - C841) * C1065) +
          C1484 * C918 * C800 * C1065) /
             (2. * (xc_math::pow(2., C802) - 1.)) -
         C916 * C918 * C800 * C1065 / (2. * (xc_math::pow(2., C802) - 1.))) +
        C1485 * C918 * C800 * (C1064 - C841) / (2. * (xc_math::pow(2., C802) - 1.));
    tensor.upper[1] = ((((((C1469 + (C1049 + 1) * C949 * C880) + C800 * C949 * C1470) +
                          C800 * (C1049 + 1) * C1374) +
                         C1474) +
                        C1479) +
                       C1481) +
                      C1486;

    const double C1637 = 0.;
    const double C1638 = (C1637 / C800 + ((-C845) / xc_math::pow(C800, 2) -
                                          (-C843 * C806 * 2 * C800) / xc_math::pow(C800, 4)) *
                                             C880) -
                         C882 * C843 / xc_math::pow(C800, 2);
    const double C1639 = (-C884 * -3. * C847 * 2 * C808) / xc_math::pow(C808, 4);
    const double C1640 = C802 * (C802 - 1) * xc_math::pow(C810, C802 - 2) * C849 * C886 +
                         C802 * xc_math::pow(C810, C802 - 1) * C1639;
    const double C1641 =
        2. * C1640 / (2 * xc_math::sqrt(C811)) -
        C887 * 2. * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1642 =
        0.13072e2 * C1640 / (2 * xc_math::sqrt(C811)) -
        C887 * 0.13072e2 * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1643 =
        0.201231e2 * C1640 / (2 * xc_math::sqrt(C811)) -
        C887 * 0.201231e2 * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1644 =
        C1640 / (2 * xc_math::sqrt(C811)) -
        C887 * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1645 = C1640 + C1642;
    const double C1646 = C1640 + C1643;
    const double C1647 = C1641;
    const double C1648 = C1641;
    const double C1649 = 2 * C854 * C891 + 2 * C816 * C1644;
    const double C1650 = C1645;
    const double C1651 = C1646;
    const double C1652 =
        C894 * C857 * xc_math::sqrt(0.00002016e2) * 2 * C819 / xc_math::pow(C819, 4) -
        C1647 * xc_math::sqrt(0.00002016e2) / xc_math::pow(C819, 2);
    const double C1653 =
        C895 * C858 * xc_math::sqrt(0.0137284639e2) * 2 * C820 / xc_math::pow(C820, 4) -
        C1648 * xc_math::sqrt(0.0137284639e2) / xc_math::pow(C820, 2);
    const double C1654 = ((C1640 / C822 + ((-C850) / xc_math::pow(C822, 2) -
                                           (-C860 * C811 * 2 * C822) / xc_math::pow(C822, 4)) *
                                              C897) -
                          C1650 * C811 / xc_math::pow(C822, 2)) -
                         C887 * C860 / xc_math::pow(C822, 2);
    const double C1655 = ((C1649 / C822 + ((-C859) / xc_math::pow(C822, 2) -
                                           (-C860 * C821 * 2 * C822) / xc_math::pow(C822, 4)) *
                                              C897) -
                          C1650 * C821 / xc_math::pow(C822, 2)) -
                         C896 * C860 / xc_math::pow(C822, 2);
    const double C1656 = C1652 / (xc_math::pow(C824, 2) + 1) -
                         C899 * C862 * 2 * C824 / xc_math::pow(xc_math::pow(C824, 2) + 1, 2);
    const double C1657 = C1653 / (xc_math::pow(C825, 2) + 1) -
                         C900 * C863 * 2 * C825 / xc_math::pow(xc_math::pow(C825, 2) + 1, 2);
    const double C1658 = 0.24506856e2 * C1656;
    const double C1659 = 0.26144e2 * C1656;
    const double C1660 = C1654 / C826 - C901 * C864 / xc_math::pow(C826, 2);
    const double C1661 = C1655 / C827 - C902 * C865 / xc_math::pow(C827, 2);
    const double C1662 = xc_math::sqrt(1 / 0.00002016e2) * C1658;
    const double C1663 = xc_math::sqrt(1 / 0.00002016e2) * C1659;
    const double C1664 = C1660 + C1663;
    const double C1665 = C1661 + C1662;
    const double C1666 = -5.350186592 * C1665;
    const double C1667 = C1666 / 37.537128437796;
    const double C1668 = C1664 - C1667;
    const double C1669 = 0.0310907 * C1668;
    const double C1670 = 0.;
    const double C1671 = (C1670 / C800 + ((-C882) / xc_math::pow(C800, 2) -
                                          (-C880 * C806 * 2 * C800) / xc_math::pow(C800, 4)) *
                                             C880) -
                         C882 * C880 / xc_math::pow(C800, 2);
    const double C1672 = (-C884 * -3. * C884 * 2 * C808) / xc_math::pow(C808, 4);
    const double C1673 = C802 * (C802 - 1) * xc_math::pow(C810, C802 - 2) * xc_math::pow(C886, 2) +
                         C802 * xc_math::pow(C810, C802 - 1) * C1672;
    const double C1674 = 2. * C1673 / (2 * xc_math::sqrt(C811)) -
                         2. * xc_math::pow(C887, 2) /
                             (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1675 = 0.13072e2 * C1673 / (2 * xc_math::sqrt(C811)) -
                         0.13072e2 * xc_math::pow(C887, 2) /
                             (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1676 = 0.201231e2 * C1673 / (2 * xc_math::sqrt(C811)) -
                         0.201231e2 * xc_math::pow(C887, 2) /
                             (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1677 =
        C1673 / (2 * xc_math::sqrt(C811)) -
        xc_math::pow(C887, 2) / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1678 = C1673 + C1675;
    const double C1679 = C1673 + C1676;
    const double C1680 = C1674;
    const double C1681 = C1674;
    const double C1682 = 2 * xc_math::pow(C891, 2) + 2 * C816 * C1677;
    const double C1683 = C1678;
    const double C1684 = C1679;
    const double C1685 =
        C894 * C894 * xc_math::sqrt(0.00002016e2) * 2 * C819 / xc_math::pow(C819, 4) -
        C1680 * xc_math::sqrt(0.00002016e2) / xc_math::pow(C819, 2);
    const double C1686 =
        C895 * C895 * xc_math::sqrt(0.0137284639e2) * 2 * C820 / xc_math::pow(C820, 4) -
        C1681 * xc_math::sqrt(0.0137284639e2) / xc_math::pow(C820, 2);
    const double C1687 = ((C1673 / C822 + ((-C887) / xc_math::pow(C822, 2) -
                                           (-C897 * C811 * 2 * C822) / xc_math::pow(C822, 4)) *
                                              C897) -
                          C1683 * C811 / xc_math::pow(C822, 2)) -
                         C887 * C897 / xc_math::pow(C822, 2);
    const double C1688 = ((C1682 / C822 + ((-C896) / xc_math::pow(C822, 2) -
                                           (-C897 * C821 * 2 * C822) / xc_math::pow(C822, 4)) *
                                              C897) -
                          C1683 * C821 / xc_math::pow(C822, 2)) -
                         C896 * C897 / xc_math::pow(C822, 2);
    const double C1689 =
        C1685 / (xc_math::pow(C824, 2) + 1) -
        2 * C824 * xc_math::pow(C899, 2) / xc_math::pow(xc_math::pow(C824, 2) + 1, 2);
    const double C1690 =
        C1686 / (xc_math::pow(C825, 2) + 1) -
        2 * C825 * xc_math::pow(C900, 2) / xc_math::pow(xc_math::pow(C825, 2) + 1, 2);
    const double C1691 = 0.24506856e2 * C1689;
    const double C1692 = 0.26144e2 * C1689;
    const double C1693 = C1687 / C826 - xc_math::pow(C901, 2) / xc_math::pow(C826, 2);
    const double C1694 = C1688 / C827 - xc_math::pow(C902, 2) / xc_math::pow(C827, 2);
    const double C1695 = xc_math::sqrt(1 / 0.00002016e2) * C1691;
    const double C1696 = xc_math::sqrt(1 / 0.00002016e2) * C1692;
    const double C1697 = C1693 + C1696;
    const double C1698 = C1694 + C1695;
    const double C1699 = -5.350186592 * C1698;
    const double C1700 = C1699 / 37.537128437796;
    const double C1701 = C1697 - C1700;
    const double C1702 = 0.0310907 * C1701;
    const double C1487 = 0.;
    const double C1488 = (C1487 / C800 + ((-C845) / xc_math::pow(C800, 2) -
                                          (-C843 * C806 * 2 * C800) / xc_math::pow(C800, 4)) *
                                             C880) -
                         C882 * C843 / xc_math::pow(C800, 2);
    const double C1489 = (-C884 * -3. * C847 * 2 * C808) / xc_math::pow(C808, 4);
    const double C1490 = C802 * (C802 - 1) * xc_math::pow(C810, C802 - 2) * C849 * C886 +
                         C802 * xc_math::pow(C810, C802 - 1) * C1489;
    const double C1491 =
        2. * C1490 / (2 * xc_math::sqrt(C811)) -
        C887 * 2. * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1492 =
        0.13072e2 * C1490 / (2 * xc_math::sqrt(C811)) -
        C887 * 0.13072e2 * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1493 =
        0.201231e2 * C1490 / (2 * xc_math::sqrt(C811)) -
        C887 * 0.201231e2 * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1494 =
        C1490 / (2 * xc_math::sqrt(C811)) -
        C887 * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1495 = C1490 + C1492;
    const double C1496 = C1490 + C1493;
    const double C1497 = C1491;
    const double C1498 = C1491;
    const double C1499 = 2 * C854 * C891 + 2 * C816 * C1494;
    const double C1500 = C1495;
    const double C1501 = C1496;
    const double C1502 =
        C894 * C857 * xc_math::sqrt(0.00002016e2) * 2 * C819 / xc_math::pow(C819, 4) -
        C1497 * xc_math::sqrt(0.00002016e2) / xc_math::pow(C819, 2);
    const double C1503 =
        C895 * C858 * xc_math::sqrt(0.0137284639e2) * 2 * C820 / xc_math::pow(C820, 4) -
        C1498 * xc_math::sqrt(0.0137284639e2) / xc_math::pow(C820, 2);
    const double C1504 = ((C1490 / C822 + ((-C850) / xc_math::pow(C822, 2) -
                                           (-C860 * C811 * 2 * C822) / xc_math::pow(C822, 4)) *
                                              C897) -
                          C1500 * C811 / xc_math::pow(C822, 2)) -
                         C887 * C860 / xc_math::pow(C822, 2);
    const double C1505 = ((C1499 / C822 + ((-C859) / xc_math::pow(C822, 2) -
                                           (-C860 * C821 * 2 * C822) / xc_math::pow(C822, 4)) *
                                              C897) -
                          C1500 * C821 / xc_math::pow(C822, 2)) -
                         C896 * C860 / xc_math::pow(C822, 2);
    const double C1506 = C1502 / (xc_math::pow(C824, 2) + 1) -
                         C899 * C862 * 2 * C824 / xc_math::pow(xc_math::pow(C824, 2) + 1, 2);
    const double C1507 = C1503 / (xc_math::pow(C825, 2) + 1) -
                         C900 * C863 * 2 * C825 / xc_math::pow(xc_math::pow(C825, 2) + 1, 2);
    const double C1508 = 0.24506856e2 * C1506;
    const double C1509 = 0.26144e2 * C1506;
    const double C1510 = C1504 / C826 - C901 * C864 / xc_math::pow(C826, 2);
    const double C1511 = C1505 / C827 - C902 * C865 / xc_math::pow(C827, 2);
    const double C1512 = xc_math::sqrt(1 / 0.00002016e2) * C1508;
    const double C1513 = xc_math::sqrt(1 / 0.00002016e2) * C1509;
    const double C1514 = C1510 + C1513;
    const double C1515 = C1511 + C1512;
    const double C1516 = -5.350186592 * C1515;
    const double C1517 = C1516 / 37.537128437796;
    const double C1518 = C1514 - C1517;
    const double C1519 = 0.0310907 * C1518;
    const double C1520 = (2. - (xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803))) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1521 =
        C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1);
    const double C1522 = C848 * C800 * C1521 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1523 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1524 =
        C823 / (C823 * C811) - -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / C1523;
    const double C1525 =
        C1524 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1526 = xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * -0.149573794914e2 * C823;
    const double C1527 =
        xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811);
    const double C1528 =
        xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811));
    const double C1529 =
        (xc_math::sqrt(C811) + 0.743294) * C823 * 0.87173106479036e2 * (C1527 + C1528);
    const double C1530 =
        0.87173106479036e2 * C1526 / (2 * xc_math::sqrt(C811)) - -0.149573794914e2 * C1529;
    const double C1531 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1532 =
        (-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) - C1530 / xc_math::pow(C1531, 2);
    const double C1533 =
        C1532 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1534 = C843 * 0.01554535 * C1525 + C850 * C800 * 0.01554535 * C1533;
    const double C1535 = C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823;
    const double C1536 = xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
                         0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294);
    const double C1537 = xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 *
                         0.87173106479036e2 * xc_math::pow(C823, 2) *
                         (xc_math::sqrt(C811) + 0.743294);
    const double C1538 = 0.87173106479036e2 * C1536 / xc_math::sqrt(C811) -
                         0.149573794914e2 * C1537 / xc_math::sqrt(C811);
    const double C1539 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1540 =
        C1535 / xc_math::pow(xc_math::pow(C823, 2) * C811, 2) - C1538 / xc_math::pow(C1539, 2);
    const double C1541 =
        C1540 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1542 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1543 =
        C823 / (C823 * C811) - -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / C1542;
    const double C1544 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1545 =
        (C1534 + C861 * C800 * 0.01554535 * C1541) + C848 * C800 * 0.01554535 * C1543 * C1544;
    const double C1547 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1548 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / C1547;
    const double C1549 = (-C811 * C823) / (xc_math::pow(C823, 2) * C811) - C1548;
    const double C1550 =
        C1549 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1551 = C843 * 0.01554535 * C1550 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1552 = xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * -0.149573794914e2 *
                         (xc_math::sqrt(C811) + 0.743294);
    const double C1553 =
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1554 = 0.87173106479036e2 * C1552 -
                         -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 * C1553;
    const double C1555 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1554;
    const double C1556 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1557 = C850 * C800 * -0.01554535 * C1555 /
                         (xc_math::pow(C1556, 2) * 2. * (xc_math::pow(2., C802) - 1.));
    const double C1558 =
        C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2);
    const double C1559 = xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
                         0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1560 = xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 *
                         0.174346212958072e3 * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1561 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1562 =
        (0.87173106479036e2 * C1559 - 0.149573794914e2 * C1560) / xc_math::pow(C1561, 2);
    const double C1563 = (C1558 / xc_math::pow(xc_math::pow(C823, 2) * C811, 2) - C1562) *
                         ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1564 = C861 * C800 * 0.01554535 * C1563 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1565 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1566 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / C1565;
    const double C1567 = (-C811 * C823) / (xc_math::pow(C823, 2) * C811) - C1566;
    const double C1568 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1569 =
        C848 * C800 * 0.01554535 * C1567 * C1568 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1570 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C1571 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1570) *
                         ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1572 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C1573 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1574 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1572) * C1573;
    const double C1577 =
        xc_math::log(C811 / C823) + 0.402462e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1578 = xc_math::log(xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C823) +
                         0.37273024e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1579 = 0.01554535 * (C1577 - -0.149573794914e2 * C1578 / 0.87173106479036e2);
    const double C1580 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1581 =
        C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1);
    const double C1582 = C843 * (C1579 - C841) * C1580 + C879 * C800 * C1581;
    const double C1583 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1584 =
        C823 / (C823 * C811) - -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / C1583;
    const double C1585 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1586 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1587 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / C1586;
    const double C1588 = (-C811 * C823) / (xc_math::pow(C823, 2) * C811) - C1587;
    const double C1589 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1590 = (C1582 + C850 * C800 * 0.01554535 * C1584 * C1585) +
                         C861 * C800 * 0.01554535 * C1588 * C1589;
    const double C1591 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C1592 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1593 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1591) * C1592;
    const double C1594 =
        xc_math::log(C811 / C823) + 0.402462e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1595 = xc_math::log(xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C823) +
                         0.37273024e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1596 = 0.01554535 * (C1594 - -0.149573794914e2 * C1595 / 0.87173106479036e2);
    const double C1597 = C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2);
    const double C1598 = C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) - C1597;
    const double C1599 = (C1590 + C867 * C800 * C1593) + C848 * C800 * (C1596 - C841) * C1598;
    const double C1600 = (2. - (xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803))) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1601 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1602 =
        C823 / (C823 * C811) - -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / C1601;
    const double C1603 =
        C1602 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1605 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1606 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / C1605;
    const double C1607 = (-C811 * C823) / (xc_math::pow(C823, 2) * C811) - C1606;
    const double C1608 =
        C1607 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1610 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C1611 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1610) *
                         ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1613 =
        xc_math::log(C811 / C823) + 0.402462e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1614 = xc_math::log(xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C823) +
                         0.37273024e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1615 = 0.01554535 * (C1613 - -0.149573794914e2 * C1614 / 0.87173106479036e2);
    const double C1616 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1619 = (2. - (xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803))) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1620 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1621 =
        C823 / (C823 * C811) - -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / C1620;
    const double C1622 =
        C1621 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1624 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1625 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / C1624;
    const double C1626 = (-C811 * C823) / (xc_math::pow(C823, 2) * C811) - C1625;
    const double C1627 =
        C1626 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1629 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C1630 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1629) *
                         ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1632 =
        xc_math::log(C811 / C823) + 0.402462e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1633 = xc_math::log(xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C823) +
                         0.37273024e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1634 = 0.01554535 * (C1632 - -0.149573794914e2 * C1633 / 0.87173106479036e2);
    const double C1635 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1703 = (((((C845 * 2 * C800 / xc_math::pow(C800, 4) -
                              (C843 * C806 * 2 * C800 * 4 * xc_math::pow(C800, 3) -
                               xc_math::pow(C800, 4) * 2 * C843 * C806) /
                                  xc_math::pow(C800, 8)) *
                                 C880 -
                             C1487 / xc_math::pow(C800, 2)) -
                            (-C882 * C843 * 2 * C800) / xc_math::pow(C800, 4)) *
                               C880 -
                           C1637 * C880 / xc_math::pow(C800, 2)) +
                          C882 * C880 * C843 * 2 * C800 / xc_math::pow(C800, 4)) -
                         C1670 * C843 / xc_math::pow(C800, 2);
    const double C1704 = C884 *
                         (C884 * -3. * C847 * 2 * C808 * 4 * xc_math::pow(C808, 3) -
                          xc_math::pow(C808, 4) * C884 * -6. * C847) /
                         xc_math::pow(C808, 8);
    const double C1705 =
        (((C802 * (C802 - 1) * (C802 - 2) * xc_math::pow(C810, C802 - 3) * C849 * C886 +
           C802 * (C802 - 1) * xc_math::pow(C810, C802 - 2) * C1489) *
              C886 +
          C802 * (C802 - 1) * xc_math::pow(C810, C802 - 2) * C886 * C1639) +
         C802 * (C802 - 1) * xc_math::pow(C810, C802 - 2) * C849 * C1672) +
        C802 * xc_math::pow(C810, C802 - 1) * C1704;
    const double C1706 =
        ((2. * C1705 / (2 * xc_math::sqrt(C811)) +
          ((-2. * C1490 / xc_math::sqrt(C811)) / xc_math::pow(2 * xc_math::sqrt(C811), 2) -
           (-C887 * 2. * C850 *
            (4 * C811 / xc_math::sqrt(C811) +
             xc_math::pow(2 * xc_math::sqrt(C811), 2) / (2 * xc_math::sqrt(C811)))) /
               xc_math::pow(xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2), 2)) *
              C887) -
         C1673 * 2. * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2))) -
        C1640 * 2. * C887 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1707 =
        ((((0.13072e2 / (2 * xc_math::sqrt(C811)) -
            0. * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2))) *
               C1705 -
           0. * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2))) +
          ((-0.13072e2 * C1490 / xc_math::sqrt(C811)) / xc_math::pow(2 * xc_math::sqrt(C811), 2) -
           (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2) * 0. * C850 -
            C887 * 0.13072e2 * C850 *
                (4 * C811 / xc_math::sqrt(C811) +
                 xc_math::pow(2 * xc_math::sqrt(C811), 2) / (2 * xc_math::sqrt(C811)))) /
               xc_math::pow(xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2), 2)) *
              C887) -
         C1673 * 0.13072e2 * C850 /
             (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2))) -
        C1640 * (0.13072e2 * C887 + 0. * C850) /
            (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1708 =
        ((((0.201231e2 / (2 * xc_math::sqrt(C811)) -
            0. * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2))) *
               C1705 -
           0. * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2))) +
          ((-0.201231e2 * C1490 / xc_math::sqrt(C811)) / xc_math::pow(2 * xc_math::sqrt(C811), 2) -
           (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2) * 0. * C850 -
            C887 * 0.201231e2 * C850 *
                (4 * C811 / xc_math::sqrt(C811) +
                 xc_math::pow(2 * xc_math::sqrt(C811), 2) / (2 * xc_math::sqrt(C811)))) /
               xc_math::pow(xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2), 2)) *
              C887) -
         C1673 * 0.201231e2 * C850 /
             (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2))) -
        C1640 * (0.201231e2 * C887 + 0. * C850) /
            (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1709 =
        ((C1705 / (2 * xc_math::sqrt(C811)) +
          ((-C1490 / xc_math::sqrt(C811)) / xc_math::pow(2 * xc_math::sqrt(C811), 2) -
           (-C887 * C850 *
            (4 * C811 / xc_math::sqrt(C811) +
             xc_math::pow(2 * xc_math::sqrt(C811), 2) / (2 * xc_math::sqrt(C811)))) /
               xc_math::pow(xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2), 2)) *
              C887) -
         C1673 * C850 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2))) -
        C1640 * C887 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1710 = C1705 + C1707;
    const double C1711 = C1705 + C1708;
    const double C1712 = C1706;
    const double C1713 = C1706;
    const double C1714 =
        ((2 * C891 * C1644 + 2 * C854 * C1677) + 2 * C1494 * C891) + 2 * C816 * C1709;
    const double C1715 = C1710;
    const double C1716 = C1711;
    const double C1717 =
        ((C1680 * C857 * xc_math::sqrt(0.00002016e2) * 2 * C819 +
          C1647 * C894 * xc_math::sqrt(0.00002016e2) * 2 * C819) /
             xc_math::pow(C819, 4) +
         ((xc_math::pow(C819, 4) * C894 * 2 * C857 * xc_math::sqrt(0.00002016e2) -
           C894 * C857 * xc_math::sqrt(0.00002016e2) * 2 * C819 * 4 * xc_math::pow(C819, 3)) /
              xc_math::pow(C819, 8) -
          (-C1497 * xc_math::sqrt(0.00002016e2) * 2 * C819) / xc_math::pow(C819, 4)) *
             C894) -
        C1712 * xc_math::sqrt(0.00002016e2) / xc_math::pow(C819, 2);
    const double C1718 =
        ((C1681 * C858 * xc_math::sqrt(0.0137284639e2) * 2 * C820 +
          C1648 * C895 * xc_math::sqrt(0.0137284639e2) * 2 * C820) /
             xc_math::pow(C820, 4) +
         ((xc_math::pow(C820, 4) * C895 * 2 * C858 * xc_math::sqrt(0.0137284639e2) -
           C895 * C858 * xc_math::sqrt(0.0137284639e2) * 2 * C820 * 4 * xc_math::pow(C820, 3)) /
              xc_math::pow(C820, 8) -
          (-C1498 * xc_math::sqrt(0.0137284639e2) * 2 * C820) / xc_math::pow(C820, 4)) *
             C895) -
        C1713 * xc_math::sqrt(0.0137284639e2) / xc_math::pow(C820, 2);
    const double C1719 =
        ((((((C1705 / C822 + ((((C850 * 2 * C822 / xc_math::pow(C822, 4) -
                                 (C860 * C811 * 2 * C822 * 4 * xc_math::pow(C822, 3) -
                                  xc_math::pow(C822, 4) * 2 * C860 * C811) /
                                     xc_math::pow(C822, 8)) *
                                    C897 -
                                C1490 / xc_math::pow(C822, 2)) -
                               (-C1500 * C811 * 2 * C822) / xc_math::pow(C822, 4)) -
                              (-C887 * C860 * 2 * C822) / xc_math::pow(C822, 4)) *
                                 C897) -
             C1640 * C897 / xc_math::pow(C822, 2)) +
            (C897 * C811 * 2 * C822 / xc_math::pow(C822, 4) - C887 / xc_math::pow(C822, 2)) *
                C1650) +
           (C897 * C860 * 2 * C822 / xc_math::pow(C822, 4) - C1500 / xc_math::pow(C822, 2)) *
               C887) +
          ((-C850) / xc_math::pow(C822, 2) - (-C860 * C811 * 2 * C822) / xc_math::pow(C822, 4)) *
              C1683) -
         C1715 * C811 / xc_math::pow(C822, 2)) -
        C1673 * C860 / xc_math::pow(C822, 2);
    const double C1720 =
        ((((((C1714 / C822 + ((((C859 * 2 * C822 / xc_math::pow(C822, 4) -
                                 (C860 * C821 * 2 * C822 * 4 * xc_math::pow(C822, 3) -
                                  xc_math::pow(C822, 4) * 2 * C860 * C821) /
                                     xc_math::pow(C822, 8)) *
                                    C897 -
                                C1499 / xc_math::pow(C822, 2)) -
                               (-C1500 * C821 * 2 * C822) / xc_math::pow(C822, 4)) -
                              (-C896 * C860 * 2 * C822) / xc_math::pow(C822, 4)) *
                                 C897) -
             C1649 * C897 / xc_math::pow(C822, 2)) +
            (C897 * C821 * 2 * C822 / xc_math::pow(C822, 4) - C896 / xc_math::pow(C822, 2)) *
                C1650) +
           (C897 * C860 * 2 * C822 / xc_math::pow(C822, 4) - C1500 / xc_math::pow(C822, 2)) *
               C896) +
          ((-C859) / xc_math::pow(C822, 2) - (-C860 * C821 * 2 * C822) / xc_math::pow(C822, 4)) *
              C1683) -
         C1715 * C821 / xc_math::pow(C822, 2)) -
        C1682 * C860 / xc_math::pow(C822, 2);
    const double C1721 = ((C1717 / (xc_math::pow(C824, 2) + 1) +
                           ((-C1502 * 2 * C824) / xc_math::pow(xc_math::pow(C824, 2) + 1, 2) -
                            (xc_math::pow(xc_math::pow(C824, 2) + 1, 2) * C899 * 2 * C862 -
                             C899 * C862 * 2 * C824 * 4 * C824 * (xc_math::pow(C824, 2) + 1)) /
                                xc_math::pow(xc_math::pow(C824, 2) + 1, 4)) *
                               C899) -
                          C1685 * C862 * 2 * C824 / xc_math::pow(xc_math::pow(C824, 2) + 1, 2)) -
                         C1652 * C899 * 2 * C824 / xc_math::pow(xc_math::pow(C824, 2) + 1, 2);
    const double C1722 = ((C1718 / (xc_math::pow(C825, 2) + 1) +
                           ((-C1503 * 2 * C825) / xc_math::pow(xc_math::pow(C825, 2) + 1, 2) -
                            (xc_math::pow(xc_math::pow(C825, 2) + 1, 2) * C900 * 2 * C863 -
                             C900 * C863 * 2 * C825 * 4 * C825 * (xc_math::pow(C825, 2) + 1)) /
                                xc_math::pow(xc_math::pow(C825, 2) + 1, 4)) *
                               C900) -
                          C1686 * C863 * 2 * C825 / xc_math::pow(xc_math::pow(C825, 2) + 1, 2)) -
                         C1653 * C900 * 2 * C825 / xc_math::pow(xc_math::pow(C825, 2) + 1, 2);
    const double C1723 = 0.24506856e2 * C1721;
    const double C1724 = 0.26144e2 * C1721;
    const double C1725 = ((C1719 / C826 + ((-C1504) / xc_math::pow(C826, 2) -
                                           (-C901 * C864 * 2 * C826) / xc_math::pow(C826, 4)) *
                                              C901) -
                          C1687 * C864 / xc_math::pow(C826, 2)) -
                         C1654 * C901 / xc_math::pow(C826, 2);
    const double C1726 = ((C1720 / C827 + ((-C1505) / xc_math::pow(C827, 2) -
                                           (-C902 * C865 * 2 * C827) / xc_math::pow(C827, 4)) *
                                              C902) -
                          C1688 * C865 / xc_math::pow(C827, 2)) -
                         C1655 * C902 / xc_math::pow(C827, 2);
    const double C1727 = xc_math::sqrt(1 / 0.00002016e2) * C1723;
    const double C1728 = xc_math::sqrt(1 / 0.00002016e2) * C1724;
    const double C1729 = C1725 + C1728;
    const double C1730 = C1726 + C1727;
    const double C1731 = -5.350186592 * C1730;
    const double C1732 = C1731 / 37.537128437796;
    const double C1733 = C1729 - C1732;
    const double C1734 = 0.0310907 * C1733;
    const double C1735 =
        C885 *
        (C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1)) /
        (2. * (xc_math::pow(2., C802) - 1.));
    const double C1736 = (C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2) -
                          C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2)) *
                         C885;
    const double C1737 = ((C1638 * C800 * C1521 + C880 * C848 * C1521) + C1736 * C848 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1738 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C1739 = (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
                           -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C1523)) *
                              C887 -
                          C898 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C1523) +
                         C1738 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 /
                             xc_math::pow(C1523, 2);
    const double C1740 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1739 +
        C1524 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1741 =
        (0. * C823 +
         (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
          xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
             -0.149573794914e2 * C823 * C887) +
        (-0.149573794914e2 * xc_math::sqrt(C811) * C823 *
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) +
         xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * -0.149573794914e2 *
             C823) *
            C898;
    const double C1742 =
        C887 *
            (xc_math::sqrt(C811) *
                 (xc_math::sqrt(C811) * C823 + (xc_math::sqrt(C811) + 0.743294) * C823) /
                 (2 * xc_math::sqrt(C811)) -
             xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) /
                 (2 * xc_math::sqrt(C811))) /
            C811 +
        C898 * xc_math::sqrt(C811) * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811);
    const double C1743 =
        C887 *
            (2 * xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) /
                 xc_math::sqrt(C811) -
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / xc_math::sqrt(C811)) /
            xc_math::pow(2 * xc_math::sqrt(C811), 2) +
        C898 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / (2 * xc_math::sqrt(C811));
    const double C1744 =
        (((0. * (C1527 + C1528) +
           C887 * 0.87173106479036e2 * (C1527 + C1528) * C823 / (2 * xc_math::sqrt(C811))) +
          (xc_math::sqrt(C811) + 0.743294) * 0.87173106479036e2 * (C1527 + C1528) * C898) +
         (0.87173106479036e2 * (xc_math::sqrt(C811) + 0.743294) * C823 + 0. * (C1527 + C1528)) *
             C1742) +
        (0.87173106479036e2 * (xc_math::sqrt(C811) + 0.743294) * C823 + 0. * (C1527 + C1528)) *
            C1743;
    const double C1745 = (0.87173106479036e2 * C1741 / (2 * xc_math::sqrt(C811)) -
                          C887 * 0.87173106479036e2 * C1526 /
                              (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2))) +
                         14.9573794914 * C1744;
    const double C1746 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C1747 = ((C898 * (xc_math::pow(C823, 2) * 2 * C823 * xc_math::pow(C811, 2) -
                                   xc_math::pow(C823 * C811, 2) * 2 * C823) +
                           C887 * xc_math::pow(C823, 2) * 2 * C811 * xc_math::pow(C823, 2)) /
                              xc_math::pow(C823 * C811, 4) -
                          C1745 / xc_math::pow(C1531, 2)) +
                         C1746 * C1530 * 2 * C1531 / xc_math::pow(C1531, 4);
    const double C1748 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1747 +
        C1532 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1749 = ((0.01554535 * C843 * C1740 + C800 * 0.01554535 * C1533 * C1640) +
                          C850 * 0.01554535 * C1533 * C880) +
                         C850 * 0.01554535 * C800 * C1748;
    const double C1750 = (C811 * 3 * xc_math::pow(C823, 2) -
                          (xc_math::pow(C823, 2) * C811 + 2 * C811 * xc_math::pow(C823, 2))) *
                         C898;
    const double C1751 =
        (0. * C823 * (xc_math::sqrt(C811) + 0.743294) +
         (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
              0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) +
          2 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * 0.149573794914e2 * C823 *
              (xc_math::sqrt(C811) + 0.743294)) *
             C898) +
        (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
             0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811)) +
         0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) * xc_math::pow(C823, 2) *
             (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811)) *
            C887;
    const double C1752 =
        (0. * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) +
         (xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 * 0.87173106479036e2 *
              xc_math::pow(C823, 2) / (2 * xc_math::sqrt(C811)) +
          0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) * C823 *
              (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811)) *
             C887) +
        (xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 * 0.174346212958072e3 * C823 *
             (xc_math::sqrt(C811) + 0.743294) +
         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * 0.87173106479036e2 *
             xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294)) *
            C898;
    const double C1753 = (0.87173106479036e2 * C1751 / xc_math::sqrt(C811) +
                          ((-0.87173106479036e2 * C1536 / (2 * xc_math::sqrt(C811))) / C811 -
                           (-0.149573794914e2 * C1537 / (2 * xc_math::sqrt(C811))) / C811) *
                              C887) +
                         -14.9573794914 * C1752 / xc_math::sqrt(C811);
    const double C1754 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1755 = (((C1750 / xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
                            C898 * C1535 * 4 * C823 * C811 * xc_math::pow(C823, 2) * C811 /
                                xc_math::pow(xc_math::pow(C823, 2) * C811, 4)) -
                           C887 * C1535 * 2 * C811 * xc_math::pow(C823, 4) /
                               xc_math::pow(xc_math::pow(C823, 2) * C811, 4)) -
                          C1753 / xc_math::pow(C1539, 2)) +
                         C1754 * C1538 * 2 * C1539 / xc_math::pow(C1539, 4);
    const double C1756 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1755 +
        C1540 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1757 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C1758 = (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
                           -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C1542)) *
                              C887 -
                          C898 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C1542) +
                         C1757 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 /
                             xc_math::pow(C1542, 2);
    const double C1759 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1760 =
        (((((C1749 + C800 * 0.01554535 * C1541 * C1651) +
            (C861 * 0.01554535 * C1541 + C848 * 0.01554535 * C1543 * C1544) * C880) +
           C861 * 0.01554535 * C800 * C1756) +
          C800 * 0.01554535 * C1543 * C1544 * C1638) +
         C848 * C800 * 0.01554535 * C1544 * C1758) +
        C848 * C800 * 0.01554535 * C1543 * C1759;
    const double C1761 =
        (((C843 * C916 * C1735 + C916 * C1737) + ((C1520 + 1) * C843 + C1522) * C1702) +
         C1673 * C1545 / (2. * (xc_math::pow(2., C802) - 1.))) +
        C1760 * C887 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1762 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1763 =
        (C887 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C1547) +
         C898 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C1547) -
        C1762 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C1547, 2);
    const double C1764 =
        (C887 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C898 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C1763;
    const double C1765 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1764 +
        C1549 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1766 = C1765 * 0.01554535 * C843 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1767 =
        (0. * (xc_math::sqrt(C811) + 0.743294) +
         (-0.149573794914e2 * xc_math::sqrt(C811) * C823 *
              xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / (2 * xc_math::sqrt(C811)) +
          (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
           xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
              -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294)) *
             C887) +
        xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * -0.149573794914e2 *
            (xc_math::sqrt(C811) + 0.743294) * C898;
    const double C1768 =
        0.87173106479036e2 *
        (xc_math::sqrt(C811) * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / (2 * xc_math::sqrt(C811))) *
        C887;
    const double C1769 = ((87.173106479036 * C1767 -
                           C887 * -0.149573794914e2 * C1553 * C823 / (2 * xc_math::sqrt(C811))) -
                          -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C1553 * C898) -
                         -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 * C1768;
    const double C1770 =
        (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C1554 * C885 +
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1769;
    const double C1771 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C1772 =
        ((C1640 * C800 * -0.01554535 * C1555 + C880 * C850 * -0.01554535 * C1555) +
         C1770 * C850 * -0.01554535 * C800) /
            (xc_math::pow(C1556, 2) * 2. * (xc_math::pow(2., C802) - 1.)) -
        C1771 * C850 * C800 * -0.01554535 * C1555 * 2 * C1556 * 2. * (xc_math::pow(2., C802) - 1.) /
            xc_math::pow(xc_math::pow(C1556, 2) * 2. * (xc_math::pow(2., C802) - 1.), 2);
    const double C1773 =
        ((C811 * C823 * 2 * C823 + C823 * 2 * C823 * C811) - xc_math::pow(C823, 2) * 2 * C811) *
            C887 +
        ((C811 * C823 * 2 * C811 + C811 * 2 * C823 * C811) - 2 * C823 * xc_math::pow(C811, 2)) *
            C898;
    const double C1774 =
        (0. * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) +
         2 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * 0.149573794914e2 *
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898) +
        C887 *
            (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
                 0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) +
             0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
                 xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294)) /
            xc_math::sqrt(C811);
    const double C1775 =
        (0. * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) +
         C887 *
             (xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 * 0.174346212958072e3 * C823 *
                  (xc_math::sqrt(C811) + 0.743294) +
              0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 *
                  (xc_math::sqrt(C811) + 0.743294)) /
             xc_math::sqrt(C811)) +
        (xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 * 0.174346212958072e3 *
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) +
         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * 0.174346212958072e3 * C823 *
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) *
            C898;
    const double C1776 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1777 =
        (87.173106479036 * C1774 - 14.9573794914 * C1775) / xc_math::pow(C1561, 2) -
        C1776 * (0.87173106479036e2 * C1559 - 0.149573794914e2 * C1560) * 2 * C1561 /
            xc_math::pow(C1561, 4);
    const double C1778 =
        (((C1773 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) /
               xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
           C898 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1558 *
               4 * C823 * C811 * xc_math::pow(C823, 2) * C811 /
               xc_math::pow(xc_math::pow(C823, 2) * C811, 4)) -
          C887 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1558 *
              2 * C811 * xc_math::pow(C823, 4) / xc_math::pow(xc_math::pow(C823, 2) * C811, 4)) +
         (2. - (xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803))) * C1777) +
        (C1558 / xc_math::pow(xc_math::pow(C823, 2) * C811, 2) - C1562) *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1779 = ((C1651 * C800 * 0.01554535 * C1563 + C880 * C861 * 0.01554535 * C1563) +
                          C1778 * C861 * 0.01554535 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1780 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1781 =
        (C887 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C1565) +
         C898 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C1565) -
        C1780 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C1565, 2);
    const double C1782 =
        (C887 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C898 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C1781;
    const double C1783 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1784 =
        (((C1638 * C800 * 0.01554535 * C1567 * C1568 + C880 * C848 * 0.01554535 * C1567 * C1568) +
          C1782 * C848 * C800 * 0.01554535 * C1568) +
         C1783 * C848 * C800 * 0.01554535 * C1567) /
        (2. * (xc_math::pow(2., C802) - 1.));
    const double C1785 =
        (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1570) *
        (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
        C885;
    const double C1786 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1787 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1572) * C1786;
    const double C1788 = ((((C843 * 0.01554535 * C1571 + C848 * C800 * C1574) * C1690 +
                            C904 * 0.01554535 * C843 * C1785) +
                           C904 * C800 * C1574 * C1638) +
                          C904 * C848 * C1574 * C880) +
                         C904 * C848 * C800 * C1787;
    const double C1789 =
        (((((C1761 + C898 * C1766) + C898 * C1772) + C898 * C1779) + C898 * C1784) +
         (((C1551 + C1557) + C1564) + C1569) * C1684) +
        C1788 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1790 =
        (C887 * C823 / (C823 * C811) - C898 * C811 * C823 / (xc_math::pow(C823, 2) * C811)) +
        xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) * C904;
    const double C1791 =
        (C887 * (xc_math::sqrt(C811) + 0.743294) * C823 /
             (xc_math::sqrt(C811) * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) -
         C898 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
             (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2))) +
        xc_math::sqrt(0.1389278318104576e4 / 0.0137284639e2) * C904;
    const double C1792 = 0.01554535 * C1790 + 0.2325176992766349 * C1791 / 0.87173106479036e2;
    const double C1793 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1794 = (C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2) -
                          C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2)) *
                         C885;
    const double C1795 =
        ((((C843 * C1580 * C1792 - C843 * C1580 * C916) + C843 * (C1579 - C841) * C1793) +
          C800 * C1581 * C1669) +
         C879 * C1581 * C880) +
        C879 * C800 * C1794;
    const double C1796 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C1797 = (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
                           -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C1583)) *
                              C887 -
                          C898 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C1583) +
                         C1796 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 /
                             xc_math::pow(C1583, 2);
    const double C1798 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1799 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1800 =
        (C887 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C1586) +
         C898 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C1586) -
        C1799 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C1586, 2);
    const double C1801 =
        (C887 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C898 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C1800;
    const double C1802 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1803 =
        ((((((C1795 + C800 * 0.01554535 * C1584 * C1585 * C1640) +
             (C850 * 0.01554535 * C1584 * C1585 + C861 * 0.01554535 * C1588 * C1589) * C880) +
            C850 * C800 * 0.01554535 * C1585 * C1797) +
           C850 * C800 * 0.01554535 * C1584 * C1798) +
          C800 * 0.01554535 * C1588 * C1589 * C1651) +
         C861 * C800 * 0.01554535 * C1589 * C1801) +
        C861 * C800 * 0.01554535 * C1588 * C1802;
    const double C1804 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1805 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1591) * C1804;
    const double C1806 =
        (C887 * C823 / (C823 * C811) - C898 * C811 * C823 / (xc_math::pow(C823, 2) * C811)) +
        xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) * C904;
    const double C1807 =
        (C887 * (xc_math::sqrt(C811) + 0.743294) * C823 /
             (xc_math::sqrt(C811) * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) -
         C898 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
             (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2))) +
        xc_math::sqrt(0.1389278318104576e4 / 0.0137284639e2) * C904;
    const double C1808 = 0.01554535 * C1806 + 0.2325176992766349 * C1807 / 0.87173106479036e2;
    const double C1809 = C803 * (1 - C803) * (2 - C803) * xc_math::pow(1. - C809, C803 - 3) * C885;
    const double C1810 =
        C803 * (C803 - 1) * (C803 - 2) * xc_math::pow(C809 + 1., C803 - 3) * C885 - C1809;
    const double C1811 = ((((((C1803 + C800 * C1593 * C1657) +
                              (C867 * C1593 + C848 * (C1596 - C841) * C1598) * C880) +
                             C867 * C800 * C1805) +
                            C800 * (C1596 - C841) * C1598 * C1638) +
                           C848 * C800 * C1598 * C1808) -
                          C848 * C800 * C1598 * C916) +
                         C848 * C800 * (C1596 - C841) * C1810;
    const double C1812 =
        C885 *
        (C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1)) /
        (2. * (xc_math::pow(2., C802) - 1.));
    const double C1813 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C1814 = (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
                           -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C1601)) *
                              C887 -
                          C898 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C1601) +
                         C1813 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 /
                             xc_math::pow(C1601, 2);
    const double C1815 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1814 +
        C1602 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1816 = (C1640 * 0.01554535 * C1603 + C1815 * 0.01554535 * C850) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1817 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1818 =
        (C887 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C1605) +
         C898 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C1605) -
        C1817 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C1605, 2);
    const double C1819 =
        (C887 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C898 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C1818;
    const double C1820 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1819 +
        C1607 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1821 = (C1651 * 0.01554535 * C1608 + C1820 * 0.01554535 * C861) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1822 =
        (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1610) *
        (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
        C885;
    const double C1823 = (C1657 * 0.01554535 * C1611 + C1822 * 0.01554535 * C867) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1824 =
        (C887 * C823 / (C823 * C811) - C898 * C811 * C823 / (xc_math::pow(C823, 2) * C811)) +
        xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) * C904;
    const double C1825 =
        (C887 * (xc_math::sqrt(C811) + 0.743294) * C823 /
             (xc_math::sqrt(C811) * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) -
         C898 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
             (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2))) +
        xc_math::sqrt(0.1389278318104576e4 / 0.0137284639e2) * C904;
    const double C1826 = 0.01554535 * C1824 + 0.2325176992766349 * C1825 / 0.87173106479036e2;
    const double C1827 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1828 = ((C1638 * (C1615 - C841) * C1616 + C1826 * C848 * C1616) /
                              (2. * (xc_math::pow(2., C802) - 1.)) -
                          C916 * C848 * C1616 / (2. * (xc_math::pow(2., C802) - 1.))) +
                         C1827 * C848 * (C1615 - C841) / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1829 = (((((((C1789 + C1671 * C1599 / (2. * (xc_math::pow(2., C802) - 1.))) +
                               C1811 * C885 / (2. * (xc_math::pow(2., C802) - 1.))) +
                              C879 * C880 * C1812) +
                             (C1600 + 1) * C880 * C1669) +
                            C880 * C1816) +
                           C880 * C1821) +
                          C880 * C1823) +
                         C880 * C1828;
    const double C1830 =
        C885 *
        (C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1)) /
        (2. * (xc_math::pow(2., C802) - 1.));
    const double C1831 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C1832 = (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
                           -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C1620)) *
                              C887 -
                          C898 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C1620) +
                         C1831 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 /
                             xc_math::pow(C1620, 2);
    const double C1833 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1832 +
        C1621 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1834 = ((C1705 * C800 * 0.01554535 * C1622 + C880 * C1490 * 0.01554535 * C1622) +
                          C1833 * C1490 * 0.01554535 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1835 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C1836 =
        (C887 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C1624) +
         C898 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C1624) -
        C1835 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C1624, 2);
    const double C1837 =
        (C887 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C898 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C1836;
    const double C1838 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1837 +
        C1626 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C1839 = ((C1716 * C800 * 0.01554535 * C1627 + C880 * C1501 * 0.01554535 * C1627) +
                          C1838 * C1501 * 0.01554535 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1840 =
        (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1629) *
        (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
        C885;
    const double C1841 = ((C1722 * C800 * 0.01554535 * C1630 + C880 * C1507 * 0.01554535 * C1630) +
                          C1840 * C1507 * 0.01554535 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1842 =
        (C887 * C823 / (C823 * C811) - C898 * C811 * C823 / (xc_math::pow(C823, 2) * C811)) +
        xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) * C904;
    const double C1843 =
        (C887 * (xc_math::sqrt(C811) + 0.743294) * C823 /
             (xc_math::sqrt(C811) * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) -
         C898 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
             (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2))) +
        xc_math::sqrt(0.1389278318104576e4 / 0.0137284639e2) * C904;
    const double C1844 = 0.01554535 * C1842 + 0.2325176992766349 * C1843 / 0.87173106479036e2;
    const double C1845 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C1846 =
        (((C1703 * C800 * (C1634 - C841) * C1635 + C880 * C1488 * (C1634 - C841) * C1635) +
          C1844 * C1488 * C800 * C1635) /
             (2. * (xc_math::pow(2., C802) - 1.)) -
         C916 * C1488 * C800 * C1635 / (2. * (xc_math::pow(2., C802) - 1.))) +
        C1845 * C1488 * C800 * (C1634 - C841) / (2. * (xc_math::pow(2., C802) - 1.));
    tensor.upper[2] = ((((((C1829 + (C1619 + 1) * C1519 * C880) + C800 * C1519 * C1830) +
                          C800 * (C1619 + 1) * C1734) +
                         C1834) +
                        C1839) +
                       C1841) +
                      C1846;

    const double C1997 = 0.;
    const double C1998 = (C1997 / C800 + ((-C882) / xc_math::pow(C800, 2) -
                                          (-C880 * C806 * 2 * C800) / xc_math::pow(C800, 4)) *
                                             C880) -
                         C882 * C880 / xc_math::pow(C800, 2);
    const double C1999 = (-C884 * -3. * C884 * 2 * C808) / xc_math::pow(C808, 4);
    const double C2000 = C802 * (C802 - 1) * xc_math::pow(C810, C802 - 2) * xc_math::pow(C886, 2) +
                         C802 * xc_math::pow(C810, C802 - 1) * C1999;
    const double C2001 = 2. * C2000 / (2 * xc_math::sqrt(C811)) -
                         2. * xc_math::pow(C887, 2) /
                             (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C2002 = 0.13072e2 * C2000 / (2 * xc_math::sqrt(C811)) -
                         0.13072e2 * xc_math::pow(C887, 2) /
                             (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C2003 = 0.201231e2 * C2000 / (2 * xc_math::sqrt(C811)) -
                         0.201231e2 * xc_math::pow(C887, 2) /
                             (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C2004 =
        C2000 / (2 * xc_math::sqrt(C811)) -
        xc_math::pow(C887, 2) / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C2005 = C2000 + C2002;
    const double C2006 = C2000 + C2003;
    const double C2007 = C2001;
    const double C2008 = C2001;
    const double C2009 = 2 * xc_math::pow(C891, 2) + 2 * C816 * C2004;
    const double C2010 = C2005;
    const double C2011 = C2006;
    const double C2012 =
        C894 * C894 * xc_math::sqrt(0.00002016e2) * 2 * C819 / xc_math::pow(C819, 4) -
        C2007 * xc_math::sqrt(0.00002016e2) / xc_math::pow(C819, 2);
    const double C2013 =
        C895 * C895 * xc_math::sqrt(0.0137284639e2) * 2 * C820 / xc_math::pow(C820, 4) -
        C2008 * xc_math::sqrt(0.0137284639e2) / xc_math::pow(C820, 2);
    const double C2014 = ((C2000 / C822 + ((-C887) / xc_math::pow(C822, 2) -
                                           (-C897 * C811 * 2 * C822) / xc_math::pow(C822, 4)) *
                                              C897) -
                          C2010 * C811 / xc_math::pow(C822, 2)) -
                         C887 * C897 / xc_math::pow(C822, 2);
    const double C2015 = ((C2009 / C822 + ((-C896) / xc_math::pow(C822, 2) -
                                           (-C897 * C821 * 2 * C822) / xc_math::pow(C822, 4)) *
                                              C897) -
                          C2010 * C821 / xc_math::pow(C822, 2)) -
                         C896 * C897 / xc_math::pow(C822, 2);
    const double C2016 =
        C2012 / (xc_math::pow(C824, 2) + 1) -
        2 * C824 * xc_math::pow(C899, 2) / xc_math::pow(xc_math::pow(C824, 2) + 1, 2);
    const double C2017 =
        C2013 / (xc_math::pow(C825, 2) + 1) -
        2 * C825 * xc_math::pow(C900, 2) / xc_math::pow(xc_math::pow(C825, 2) + 1, 2);
    const double C2018 = 0.24506856e2 * C2016;
    const double C2019 = 0.26144e2 * C2016;
    const double C2020 = C2014 / C826 - xc_math::pow(C901, 2) / xc_math::pow(C826, 2);
    const double C2021 = C2015 / C827 - xc_math::pow(C902, 2) / xc_math::pow(C827, 2);
    const double C2022 = xc_math::sqrt(1 / 0.00002016e2) * C2018;
    const double C2023 = xc_math::sqrt(1 / 0.00002016e2) * C2019;
    const double C2024 = C2020 + C2023;
    const double C2025 = C2021 + C2022;
    const double C2026 = -5.350186592 * C2025;
    const double C2027 = C2026 / 37.537128437796;
    const double C2028 = C2024 - C2027;
    const double C2029 = 0.0310907 * C2028;
    const double C1847 = 0.;
    const double C1848 = (C1847 / C800 + ((-C882) / xc_math::pow(C800, 2) -
                                          (-C880 * C806 * 2 * C800) / xc_math::pow(C800, 4)) *
                                             C880) -
                         C882 * C880 / xc_math::pow(C800, 2);
    const double C1849 = (-C884 * -3. * C884 * 2 * C808) / xc_math::pow(C808, 4);
    const double C1850 = C802 * (C802 - 1) * xc_math::pow(C810, C802 - 2) * xc_math::pow(C886, 2) +
                         C802 * xc_math::pow(C810, C802 - 1) * C1849;
    const double C1851 = 2. * C1850 / (2 * xc_math::sqrt(C811)) -
                         2. * xc_math::pow(C887, 2) /
                             (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1852 = 0.13072e2 * C1850 / (2 * xc_math::sqrt(C811)) -
                         0.13072e2 * xc_math::pow(C887, 2) /
                             (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1853 = 0.201231e2 * C1850 / (2 * xc_math::sqrt(C811)) -
                         0.201231e2 * xc_math::pow(C887, 2) /
                             (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1854 =
        C1850 / (2 * xc_math::sqrt(C811)) -
        xc_math::pow(C887, 2) / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C1855 = C1850 + C1852;
    const double C1856 = C1850 + C1853;
    const double C1857 = C1851;
    const double C1858 = C1851;
    const double C1859 = 2 * xc_math::pow(C891, 2) + 2 * C816 * C1854;
    const double C1860 = C1855;
    const double C1861 = C1856;
    const double C1862 =
        C894 * C894 * xc_math::sqrt(0.00002016e2) * 2 * C819 / xc_math::pow(C819, 4) -
        C1857 * xc_math::sqrt(0.00002016e2) / xc_math::pow(C819, 2);
    const double C1863 =
        C895 * C895 * xc_math::sqrt(0.0137284639e2) * 2 * C820 / xc_math::pow(C820, 4) -
        C1858 * xc_math::sqrt(0.0137284639e2) / xc_math::pow(C820, 2);
    const double C1864 = ((C1850 / C822 + ((-C887) / xc_math::pow(C822, 2) -
                                           (-C897 * C811 * 2 * C822) / xc_math::pow(C822, 4)) *
                                              C897) -
                          C1860 * C811 / xc_math::pow(C822, 2)) -
                         C887 * C897 / xc_math::pow(C822, 2);
    const double C1865 = ((C1859 / C822 + ((-C896) / xc_math::pow(C822, 2) -
                                           (-C897 * C821 * 2 * C822) / xc_math::pow(C822, 4)) *
                                              C897) -
                          C1860 * C821 / xc_math::pow(C822, 2)) -
                         C896 * C897 / xc_math::pow(C822, 2);
    const double C1866 =
        C1862 / (xc_math::pow(C824, 2) + 1) -
        2 * C824 * xc_math::pow(C899, 2) / xc_math::pow(xc_math::pow(C824, 2) + 1, 2);
    const double C1867 =
        C1863 / (xc_math::pow(C825, 2) + 1) -
        2 * C825 * xc_math::pow(C900, 2) / xc_math::pow(xc_math::pow(C825, 2) + 1, 2);
    const double C1868 = 0.24506856e2 * C1866;
    const double C1869 = 0.26144e2 * C1866;
    const double C1870 = C1864 / C826 - xc_math::pow(C901, 2) / xc_math::pow(C826, 2);
    const double C1871 = C1865 / C827 - xc_math::pow(C902, 2) / xc_math::pow(C827, 2);
    const double C1872 = xc_math::sqrt(1 / 0.00002016e2) * C1868;
    const double C1873 = xc_math::sqrt(1 / 0.00002016e2) * C1869;
    const double C1874 = C1870 + C1873;
    const double C1875 = C1871 + C1872;
    const double C1876 = -5.350186592 * C1875;
    const double C1877 = C1876 / 37.537128437796;
    const double C1878 = C1874 - C1877;
    const double C1879 = 0.0310907 * C1878;
    const double C1880 = (2. - (xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803))) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1881 =
        C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1);
    const double C1882 = C885 * C800 * C1881 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1883 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1884 =
        C823 / (C823 * C811) - -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / C1883;
    const double C1885 =
        C1884 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1886 = xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * -0.149573794914e2 * C823;
    const double C1887 =
        xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811);
    const double C1888 =
        xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811));
    const double C1889 =
        (xc_math::sqrt(C811) + 0.743294) * C823 * 0.87173106479036e2 * (C1887 + C1888);
    const double C1890 =
        0.87173106479036e2 * C1886 / (2 * xc_math::sqrt(C811)) - -0.149573794914e2 * C1889;
    const double C1891 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1892 =
        (-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) - C1890 / xc_math::pow(C1891, 2);
    const double C1893 =
        C1892 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1894 = C880 * 0.01554535 * C1885 + C887 * C800 * 0.01554535 * C1893;
    const double C1895 = C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823;
    const double C1896 = xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
                         0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294);
    const double C1897 = xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 *
                         0.87173106479036e2 * xc_math::pow(C823, 2) *
                         (xc_math::sqrt(C811) + 0.743294);
    const double C1898 = 0.87173106479036e2 * C1896 / xc_math::sqrt(C811) -
                         0.149573794914e2 * C1897 / xc_math::sqrt(C811);
    const double C1899 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1900 =
        C1895 / xc_math::pow(xc_math::pow(C823, 2) * C811, 2) - C1898 / xc_math::pow(C1899, 2);
    const double C1901 =
        C1900 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1902 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1903 =
        C823 / (C823 * C811) - -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / C1902;
    const double C1904 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1905 =
        (C1894 + C898 * C800 * 0.01554535 * C1901) + C885 * C800 * 0.01554535 * C1903 * C1904;
    const double C1907 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1908 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / C1907;
    const double C1909 = (-C811 * C823) / (xc_math::pow(C823, 2) * C811) - C1908;
    const double C1910 =
        C1909 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1911 = C880 * 0.01554535 * C1910 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1912 = xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * -0.149573794914e2 *
                         (xc_math::sqrt(C811) + 0.743294);
    const double C1913 =
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1914 = 0.87173106479036e2 * C1912 -
                         -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 * C1913;
    const double C1915 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1914;
    const double C1916 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1917 = C887 * C800 * -0.01554535 * C1915 /
                         (xc_math::pow(C1916, 2) * 2. * (xc_math::pow(2., C802) - 1.));
    const double C1918 =
        C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2);
    const double C1919 = xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
                         0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1920 = xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 *
                         0.174346212958072e3 * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1921 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1922 =
        (0.87173106479036e2 * C1919 - 0.149573794914e2 * C1920) / xc_math::pow(C1921, 2);
    const double C1923 = (C1918 / xc_math::pow(xc_math::pow(C823, 2) * C811, 2) - C1922) *
                         ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1924 = C898 * C800 * 0.01554535 * C1923 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1925 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1926 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / C1925;
    const double C1927 = (-C811 * C823) / (xc_math::pow(C823, 2) * C811) - C1926;
    const double C1928 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1929 =
        C885 * C800 * 0.01554535 * C1927 * C1928 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C1930 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C1931 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1930) *
                         ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1932 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C1933 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1934 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1932) * C1933;
    const double C1937 =
        xc_math::log(C811 / C823) + 0.402462e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1938 = xc_math::log(xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C823) +
                         0.37273024e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1939 = 0.01554535 * (C1937 - -0.149573794914e2 * C1938 / 0.87173106479036e2);
    const double C1940 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1941 =
        C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1);
    const double C1942 = C880 * (C1939 - C841) * C1940 + C916 * C800 * C1941;
    const double C1943 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1944 =
        C823 / (C823 * C811) - -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / C1943;
    const double C1945 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1946 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1947 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / C1946;
    const double C1948 = (-C811 * C823) / (xc_math::pow(C823, 2) * C811) - C1947;
    const double C1949 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1950 = (C1942 + C887 * C800 * 0.01554535 * C1944 * C1945) +
                         C898 * C800 * 0.01554535 * C1948 * C1949;
    const double C1951 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C1952 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1953 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1951) * C1952;
    const double C1954 =
        xc_math::log(C811 / C823) + 0.402462e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1955 = xc_math::log(xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C823) +
                         0.37273024e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1956 = 0.01554535 * (C1954 - -0.149573794914e2 * C1955 / 0.87173106479036e2);
    const double C1957 = C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2);
    const double C1958 = C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) - C1957;
    const double C1959 = (C1950 + C904 * C800 * C1953) + C885 * C800 * (C1956 - C841) * C1958;
    const double C1960 = (2. - (xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803))) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1961 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1962 =
        C823 / (C823 * C811) - -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / C1961;
    const double C1963 =
        C1962 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1965 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1966 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / C1965;
    const double C1967 = (-C811 * C823) / (xc_math::pow(C823, 2) * C811) - C1966;
    const double C1968 =
        C1967 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1970 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C1971 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1970) *
                         ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1973 =
        xc_math::log(C811 / C823) + 0.402462e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1974 = xc_math::log(xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C823) +
                         0.37273024e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1975 = 0.01554535 * (C1973 - -0.149573794914e2 * C1974 / 0.87173106479036e2);
    const double C1976 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C1979 = (2. - (xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803))) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C1980 = 0.87173106479036e2 * xc_math::sqrt(C811) * C823 *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1981 =
        C823 / (C823 * C811) - -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 / C1980;
    const double C1982 =
        C1981 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1984 = 0.87173106479036e2 * xc_math::pow(C823, 2) *
                         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2);
    const double C1985 =
        0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / C1984;
    const double C1986 = (-C811 * C823) / (xc_math::pow(C823, 2) * C811) - C1985;
    const double C1987 =
        C1986 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1989 =
        (-xc_math::sqrt(0.3108137927532288e6 / 0.0137284639e2)) / 0.87173106479036e2;
    const double C1990 = (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1989) *
                         ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.);
    const double C1992 =
        xc_math::log(C811 / C823) + 0.402462e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1993 = xc_math::log(xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C823) +
                         0.37273024e2 * C829 / xc_math::sqrt(0.0137284639e2);
    const double C1994 = 0.01554535 * (C1992 - -0.149573794914e2 * C1993 / 0.87173106479036e2);
    const double C1995 =
        C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1);
    const double C2063 =
        ((((C882 * 2 * C800 / xc_math::pow(C800, 4) -
            (C880 * C806 * 2 * C800 * 4 * xc_math::pow(C800, 3) -
             xc_math::pow(C800, 4) * 2 * C880 * C806) /
                xc_math::pow(C800, 8)) *
               C880 -
           C1847 / xc_math::pow(C800, 2)) -
          (-C882 * C880 * 2 * C800) / xc_math::pow(C800, 4)) *
             C880 +
         ((-C880) / xc_math::pow(C800, 2) - C880 / xc_math::pow(C800, 2)) * C1997) +
        C882 * 2 * C800 * xc_math::pow(C880, 2) / xc_math::pow(C800, 4);
    const double C2064 = C884 *
                         (C884 * -3. * C884 * 2 * C808 * 4 * xc_math::pow(C808, 3) -
                          xc_math::pow(C808, 4) * -6. * xc_math::pow(C884, 2)) /
                         xc_math::pow(C808, 8);
    const double C2065 =
        ((C802 * (C802 - 1) * (C802 - 2) * xc_math::pow(C810, C802 - 3) * xc_math::pow(C886, 2) +
          C802 * (C802 - 1) * xc_math::pow(C810, C802 - 2) * C1849) *
             C886 +
         C802 * (C802 - 1) * xc_math::pow(C810, C802 - 2) * 2 * C886 * C1999) +
        C802 * xc_math::pow(C810, C802 - 1) * C2064;
    const double C2066 =
        (2. * C2065 / (2 * xc_math::sqrt(C811)) +
         ((-2. * C1850 / xc_math::sqrt(C811)) / xc_math::pow(2 * xc_math::sqrt(C811), 2) -
          (-2. * xc_math::pow(C887, 2) *
           (4 * C811 / xc_math::sqrt(C811) +
            xc_math::pow(2 * xc_math::sqrt(C811), 2) / (2 * xc_math::sqrt(C811)))) /
              xc_math::pow(xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2), 2)) *
             C887) -
        C2000 * 4. * C887 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C2067 =
        (0.13072e2 * C2065 / (2 * xc_math::sqrt(C811)) +
         ((-0.13072e2 * C1850 / xc_math::sqrt(C811)) / xc_math::pow(2 * xc_math::sqrt(C811), 2) -
          (-0.13072e2 * xc_math::pow(C887, 2) *
           (4 * C811 / xc_math::sqrt(C811) +
            xc_math::pow(2 * xc_math::sqrt(C811), 2) / (2 * xc_math::sqrt(C811)))) /
              xc_math::pow(xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2), 2)) *
             C887) -
        C2000 * 0.26144e2 * C887 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C2068 =
        (0.201231e2 * C2065 / (2 * xc_math::sqrt(C811)) +
         ((-0.201231e2 * C1850 / xc_math::sqrt(C811)) / xc_math::pow(2 * xc_math::sqrt(C811), 2) -
          (-0.201231e2 * xc_math::pow(C887, 2) *
           (4 * C811 / xc_math::sqrt(C811) +
            xc_math::pow(2 * xc_math::sqrt(C811), 2) / (2 * xc_math::sqrt(C811)))) /
              xc_math::pow(xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2), 2)) *
             C887) -
        C2000 * 0.402462e2 * C887 /
            (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C2069 =
        (C2065 / (2 * xc_math::sqrt(C811)) +
         ((-C1850 / xc_math::sqrt(C811)) / xc_math::pow(2 * xc_math::sqrt(C811), 2) -
          (-xc_math::pow(C887, 2) *
           (4 * C811 / xc_math::sqrt(C811) +
            xc_math::pow(2 * xc_math::sqrt(C811), 2) / (2 * xc_math::sqrt(C811)))) /
              xc_math::pow(xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2), 2)) *
             C887) -
        C2000 * 2 * C887 / (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2));
    const double C2070 = C2065 + C2067;
    const double C2071 = C2065 + C2068;
    const double C2072 = C2066;
    const double C2073 = C2066;
    const double C2074 = (4 * C891 * C2004 + 2 * C1854 * C891) + 2 * C816 * C2069;
    const double C2075 = C2070;
    const double C2076 = C2071;
    const double C2077 =
        (C2007 *
             (C894 * xc_math::sqrt(0.00002016e2) * 2 * C819 +
              C894 * xc_math::sqrt(0.00002016e2) * 2 * C819) /
             xc_math::pow(C819, 4) +
         ((xc_math::pow(C819, 4) * C894 * 2 * C894 * xc_math::sqrt(0.00002016e2) -
           C894 * C894 * xc_math::sqrt(0.00002016e2) * 2 * C819 * 4 * xc_math::pow(C819, 3)) /
              xc_math::pow(C819, 8) -
          (-C1857 * xc_math::sqrt(0.00002016e2) * 2 * C819) / xc_math::pow(C819, 4)) *
             C894) -
        C2072 * xc_math::sqrt(0.00002016e2) / xc_math::pow(C819, 2);
    const double C2078 =
        (C2008 *
             (C895 * xc_math::sqrt(0.0137284639e2) * 2 * C820 +
              C895 * xc_math::sqrt(0.0137284639e2) * 2 * C820) /
             xc_math::pow(C820, 4) +
         ((xc_math::pow(C820, 4) * C895 * 2 * C895 * xc_math::sqrt(0.0137284639e2) -
           C895 * C895 * xc_math::sqrt(0.0137284639e2) * 2 * C820 * 4 * xc_math::pow(C820, 3)) /
              xc_math::pow(C820, 8) -
          (-C1858 * xc_math::sqrt(0.0137284639e2) * 2 * C820) / xc_math::pow(C820, 4)) *
             C895) -
        C2073 * xc_math::sqrt(0.0137284639e2) / xc_math::pow(C820, 2);
    const double C2079 =
        ((((C2065 / C822 + ((((C887 * 2 * C822 / xc_math::pow(C822, 4) -
                               (C897 * C811 * 2 * C822 * 4 * xc_math::pow(C822, 3) -
                                xc_math::pow(C822, 4) * 2 * C897 * C811) /
                                   xc_math::pow(C822, 8)) *
                                  C897 -
                              C1850 / xc_math::pow(C822, 2)) -
                             (-C1860 * C811 * 2 * C822) / xc_math::pow(C822, 4)) -
                            (-C887 * C897 * 2 * C822) / xc_math::pow(C822, 4)) *
                               C897) +
           ((-C897) / xc_math::pow(C822, 2) - C897 / xc_math::pow(C822, 2)) * C2000) +
          ((((-C887) / xc_math::pow(C822, 2) - (-C897 * C811 * 2 * C822) / xc_math::pow(C822, 4)) +
            C897 * C811 * 2 * C822 / xc_math::pow(C822, 4)) -
           C887 / xc_math::pow(C822, 2)) *
              C2010) +
         (2 * C822 * xc_math::pow(C897, 2) / xc_math::pow(C822, 4) -
          C1860 / xc_math::pow(C822, 2)) *
             C887) -
        C2075 * C811 / xc_math::pow(C822, 2);
    const double C2080 =
        ((((C2074 / C822 + ((((C896 * 2 * C822 / xc_math::pow(C822, 4) -
                               (C897 * C821 * 2 * C822 * 4 * xc_math::pow(C822, 3) -
                                xc_math::pow(C822, 4) * 2 * C897 * C821) /
                                   xc_math::pow(C822, 8)) *
                                  C897 -
                              C1859 / xc_math::pow(C822, 2)) -
                             (-C1860 * C821 * 2 * C822) / xc_math::pow(C822, 4)) -
                            (-C896 * C897 * 2 * C822) / xc_math::pow(C822, 4)) *
                               C897) +
           ((-C897) / xc_math::pow(C822, 2) - C897 / xc_math::pow(C822, 2)) * C2009) +
          ((((-C896) / xc_math::pow(C822, 2) - (-C897 * C821 * 2 * C822) / xc_math::pow(C822, 4)) +
            C897 * C821 * 2 * C822 / xc_math::pow(C822, 4)) -
           C896 / xc_math::pow(C822, 2)) *
              C2010) +
         (2 * C822 * xc_math::pow(C897, 2) / xc_math::pow(C822, 4) -
          C1860 / xc_math::pow(C822, 2)) *
             C896) -
        C2075 * C821 / xc_math::pow(C822, 2);
    const double C2081 =
        (C2077 / (xc_math::pow(C824, 2) + 1) +
         ((-C1862 * 2 * C824) / xc_math::pow(xc_math::pow(C824, 2) + 1, 2) -
          (xc_math::pow(xc_math::pow(C824, 2) + 1, 2) * 2 * xc_math::pow(C899, 2) -
           2 * C824 * xc_math::pow(C899, 2) * 4 * C824 * (xc_math::pow(C824, 2) + 1)) /
              xc_math::pow(xc_math::pow(C824, 2) + 1, 4)) *
             C899) -
        C2012 * 2 * C824 * 2 * C899 / xc_math::pow(xc_math::pow(C824, 2) + 1, 2);
    const double C2082 =
        (C2078 / (xc_math::pow(C825, 2) + 1) +
         ((-C1863 * 2 * C825) / xc_math::pow(xc_math::pow(C825, 2) + 1, 2) -
          (xc_math::pow(xc_math::pow(C825, 2) + 1, 2) * 2 * xc_math::pow(C900, 2) -
           2 * C825 * xc_math::pow(C900, 2) * 4 * C825 * (xc_math::pow(C825, 2) + 1)) /
              xc_math::pow(xc_math::pow(C825, 2) + 1, 4)) *
             C900) -
        C2013 * 2 * C825 * 2 * C900 / xc_math::pow(xc_math::pow(C825, 2) + 1, 2);
    const double C2083 = 0.24506856e2 * C2081;
    const double C2084 = 0.26144e2 * C2081;
    const double C2085 =
        (C2079 / C826 + ((-C1864) / xc_math::pow(C826, 2) -
                         (-xc_math::pow(C901, 2) * 2 * C826) / xc_math::pow(C826, 4)) *
                            C901) -
        C2014 * 2 * C901 / xc_math::pow(C826, 2);
    const double C2086 =
        (C2080 / C827 + ((-C1865) / xc_math::pow(C827, 2) -
                         (-xc_math::pow(C902, 2) * 2 * C827) / xc_math::pow(C827, 4)) *
                            C902) -
        C2015 * 2 * C902 / xc_math::pow(C827, 2);
    const double C2087 = xc_math::sqrt(1 / 0.00002016e2) * C2083;
    const double C2088 = xc_math::sqrt(1 / 0.00002016e2) * C2084;
    const double C2089 = C2085 + C2088;
    const double C2090 = C2086 + C2087;
    const double C2091 = -5.350186592 * C2090;
    const double C2092 = C2091 / 37.537128437796;
    const double C2093 = C2089 - C2092;
    const double C2094 = 0.0310907 * C2093;
    const double C2095 =
        C885 *
        (C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1)) /
        (2. * (xc_math::pow(2., C802) - 1.));
    const double C2096 = (C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2) -
                          C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2)) *
                         C885;
    const double C2097 = ((C1998 * C800 * C1881 + C880 * C885 * C1881) + C2096 * C885 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C2098 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C2099 = (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
                           -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C1883)) *
                              C887 -
                          C898 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C1883) +
                         C2098 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 /
                             xc_math::pow(C1883, 2);
    const double C2100 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C2099 +
        C1884 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C2101 =
        (0. * C823 +
         (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
          xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
             -0.149573794914e2 * C823 * C887) +
        (-0.149573794914e2 * xc_math::sqrt(C811) * C823 *
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) +
         xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * -0.149573794914e2 *
             C823) *
            C898;
    const double C2102 =
        C887 *
            (xc_math::sqrt(C811) *
                 (xc_math::sqrt(C811) * C823 + (xc_math::sqrt(C811) + 0.743294) * C823) /
                 (2 * xc_math::sqrt(C811)) -
             xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) /
                 (2 * xc_math::sqrt(C811))) /
            C811 +
        C898 * xc_math::sqrt(C811) * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811);
    const double C2103 =
        C887 *
            (2 * xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) /
                 xc_math::sqrt(C811) -
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / xc_math::sqrt(C811)) /
            xc_math::pow(2 * xc_math::sqrt(C811), 2) +
        C898 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / (2 * xc_math::sqrt(C811));
    const double C2104 =
        (((0. * (C1887 + C1888) +
           C887 * 0.87173106479036e2 * (C1887 + C1888) * C823 / (2 * xc_math::sqrt(C811))) +
          (xc_math::sqrt(C811) + 0.743294) * 0.87173106479036e2 * (C1887 + C1888) * C898) +
         (0.87173106479036e2 * (xc_math::sqrt(C811) + 0.743294) * C823 + 0. * (C1887 + C1888)) *
             C2102) +
        (0.87173106479036e2 * (xc_math::sqrt(C811) + 0.743294) * C823 + 0. * (C1887 + C1888)) *
            C2103;
    const double C2105 = (0.87173106479036e2 * C2101 / (2 * xc_math::sqrt(C811)) -
                          C887 * 0.87173106479036e2 * C1886 /
                              (xc_math::sqrt(C811) * xc_math::pow(2 * xc_math::sqrt(C811), 2))) +
                         14.9573794914 * C2104;
    const double C2106 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C2107 = ((C898 * (xc_math::pow(C823, 2) * 2 * C823 * xc_math::pow(C811, 2) -
                                   xc_math::pow(C823 * C811, 2) * 2 * C823) +
                           C887 * xc_math::pow(C823, 2) * 2 * C811 * xc_math::pow(C823, 2)) /
                              xc_math::pow(C823 * C811, 4) -
                          C2105 / xc_math::pow(C1891, 2)) +
                         C2106 * C1890 * 2 * C1891 / xc_math::pow(C1891, 4);
    const double C2108 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C2107 +
        C1892 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C2109 = ((0.01554535 * C880 * C2100 + C800 * 0.01554535 * C1893 * C2000) +
                          C887 * 0.01554535 * C1893 * C880) +
                         C887 * 0.01554535 * C800 * C2108;
    const double C2110 = (C811 * 3 * xc_math::pow(C823, 2) -
                          (xc_math::pow(C823, 2) * C811 + 2 * C811 * xc_math::pow(C823, 2))) *
                         C898;
    const double C2111 =
        (0. * C823 * (xc_math::sqrt(C811) + 0.743294) +
         (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
              0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) +
          2 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * 0.149573794914e2 * C823 *
              (xc_math::sqrt(C811) + 0.743294)) *
             C898) +
        (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
             0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811)) +
         0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) * xc_math::pow(C823, 2) *
             (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811)) *
            C887;
    const double C2112 =
        (0. * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) +
         (xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 * 0.87173106479036e2 *
              xc_math::pow(C823, 2) / (2 * xc_math::sqrt(C811)) +
          0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) * C823 *
              (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811)) *
             C887) +
        (xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 * 0.174346212958072e3 * C823 *
             (xc_math::sqrt(C811) + 0.743294) +
         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * 0.87173106479036e2 *
             xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294)) *
            C898;
    const double C2113 = (0.87173106479036e2 * C2111 / xc_math::sqrt(C811) +
                          ((-0.87173106479036e2 * C1896 / (2 * xc_math::sqrt(C811))) / C811 -
                           (-0.149573794914e2 * C1897 / (2 * xc_math::sqrt(C811))) / C811) *
                              C887) +
                         -14.9573794914 * C2112 / xc_math::sqrt(C811);
    const double C2114 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C2115 = (((C2110 / xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
                            C898 * C1895 * 4 * C823 * C811 * xc_math::pow(C823, 2) * C811 /
                                xc_math::pow(xc_math::pow(C823, 2) * C811, 4)) -
                           C887 * C1895 * 2 * C811 * xc_math::pow(C823, 4) /
                               xc_math::pow(xc_math::pow(C823, 2) * C811, 4)) -
                          C2113 / xc_math::pow(C1899, 2)) +
                         C2114 * C1898 * 2 * C1899 / xc_math::pow(C1899, 4);
    const double C2116 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C2115 +
        C1900 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C2117 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C2118 = (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
                           -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C1902)) *
                              C887 -
                          C898 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C1902) +
                         C2117 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 /
                             xc_math::pow(C1902, 2);
    const double C2119 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C2120 =
        (((((C2109 + C800 * 0.01554535 * C1901 * C2011) +
            (C898 * 0.01554535 * C1901 + C885 * 0.01554535 * C1903 * C1904) * C880) +
           C898 * 0.01554535 * C800 * C2116) +
          C800 * 0.01554535 * C1903 * C1904 * C1998) +
         C885 * C800 * 0.01554535 * C1904 * C2118) +
        C885 * C800 * 0.01554535 * C1903 * C2119;
    const double C2121 =
        (((C880 * C916 * C2095 + C916 * C2097) + ((C1880 + 1) * C880 + C1882) * C2029) +
         C2000 * C1905 / (2. * (xc_math::pow(2., C802) - 1.))) +
        C2120 * C887 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C2122 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C2123 =
        (C887 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C1907) +
         C898 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C1907) -
        C2122 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C1907, 2);
    const double C2124 =
        (C887 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C898 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C2123;
    const double C2125 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C2124 +
        C1909 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C2126 = C2125 * 0.01554535 * C880 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C2127 =
        (0. * (xc_math::sqrt(C811) + 0.743294) +
         (-0.149573794914e2 * xc_math::sqrt(C811) * C823 *
              xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / (2 * xc_math::sqrt(C811)) +
          (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
           xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
              -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294)) *
             C887) +
        xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * -0.149573794914e2 *
            (xc_math::sqrt(C811) + 0.743294) * C898;
    const double C2128 =
        0.87173106479036e2 *
        (xc_math::sqrt(C811) * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / (2 * xc_math::sqrt(C811))) *
        C887;
    const double C2129 = ((87.173106479036 * C2127 -
                           C887 * -0.149573794914e2 * C1913 * C823 / (2 * xc_math::sqrt(C811))) -
                          -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C1913 * C898) -
                         -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 * C2128;
    const double C2130 =
        (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C1914 * C885 +
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C2129;
    const double C2131 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C2132 =
        ((C2000 * C800 * -0.01554535 * C1915 + C880 * C887 * -0.01554535 * C1915) +
         C2130 * C887 * -0.01554535 * C800) /
            (xc_math::pow(C1916, 2) * 2. * (xc_math::pow(2., C802) - 1.)) -
        C2131 * C887 * C800 * -0.01554535 * C1915 * 2 * C1916 * 2. * (xc_math::pow(2., C802) - 1.) /
            xc_math::pow(xc_math::pow(C1916, 2) * 2. * (xc_math::pow(2., C802) - 1.), 2);
    const double C2133 =
        ((C811 * C823 * 2 * C823 + C823 * 2 * C823 * C811) - xc_math::pow(C823, 2) * 2 * C811) *
            C887 +
        ((C811 * C823 * 2 * C811 + C811 * 2 * C823 * C811) - 2 * C823 * xc_math::pow(C811, 2)) *
            C898;
    const double C2134 =
        (0. * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) +
         2 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * 0.149573794914e2 *
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898) +
        C887 *
            (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
                 0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) +
             0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
                 xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294)) /
            xc_math::sqrt(C811);
    const double C2135 =
        (0. * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) +
         C887 *
             (xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 * 0.174346212958072e3 * C823 *
                  (xc_math::sqrt(C811) + 0.743294) +
              0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 *
                  (xc_math::sqrt(C811) + 0.743294)) /
             xc_math::sqrt(C811)) +
        (xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 * 0.174346212958072e3 *
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) +
         xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * 0.174346212958072e3 * C823 *
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) *
            C898;
    const double C2136 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C2137 =
        (87.173106479036 * C2134 - 14.9573794914 * C2135) / xc_math::pow(C1921, 2) -
        C2136 * (0.87173106479036e2 * C1919 - 0.149573794914e2 * C1920) * 2 * C1921 /
            xc_math::pow(C1921, 4);
    const double C2138 =
        (((C2133 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) /
               xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
           C898 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1918 *
               4 * C823 * C811 * xc_math::pow(C823, 2) * C811 /
               xc_math::pow(xc_math::pow(C823, 2) * C811, 4)) -
          C887 * ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C1918 *
              2 * C811 * xc_math::pow(C823, 4) / xc_math::pow(xc_math::pow(C823, 2) * C811, 4)) +
         (2. - (xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803))) * C2137) +
        (C1918 / xc_math::pow(xc_math::pow(C823, 2) * C811, 2) - C1922) *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C2139 = ((C2011 * C800 * 0.01554535 * C1923 + C880 * C898 * 0.01554535 * C1923) +
                          C2138 * C898 * 0.01554535 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C2140 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C2141 =
        (C887 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C1925) +
         C898 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C1925) -
        C2140 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C1925, 2);
    const double C2142 =
        (C887 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C898 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C2141;
    const double C2143 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C2144 =
        (((C1998 * C800 * 0.01554535 * C1927 * C1928 + C880 * C885 * 0.01554535 * C1927 * C1928) +
          C2142 * C885 * C800 * 0.01554535 * C1928) +
         C2143 * C885 * C800 * 0.01554535 * C1927) /
        (2. * (xc_math::pow(2., C802) - 1.));
    const double C2145 =
        (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1930) *
        (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
        C885;
    const double C2146 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C2147 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1932) * C2146;
    const double C2148 = ((((C880 * 0.01554535 * C1931 + C885 * C800 * C1934) * C2017 +
                            C904 * 0.01554535 * C880 * C2145) +
                           C904 * C800 * C1934 * C1998) +
                          C904 * C885 * C1934 * C880) +
                         C904 * C885 * C800 * C2147;
    const double C2149 =
        (((((C2121 + C898 * C2126) + C898 * C2132) + C898 * C2139) + C898 * C2144) +
         (((C1911 + C1917) + C1924) + C1929) * C2011) +
        C2148 / (2. * (xc_math::pow(2., C802) - 1.));
    const double C2150 =
        (C887 * C823 / (C823 * C811) - C898 * C811 * C823 / (xc_math::pow(C823, 2) * C811)) +
        xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) * C904;
    const double C2151 =
        (C887 * (xc_math::sqrt(C811) + 0.743294) * C823 /
             (xc_math::sqrt(C811) * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) -
         C898 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
             (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2))) +
        xc_math::sqrt(0.1389278318104576e4 / 0.0137284639e2) * C904;
    const double C2152 = 0.01554535 * C2150 + 0.2325176992766349 * C2151 / 0.87173106479036e2;
    const double C2153 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C2154 = (C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2) -
                          C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2)) *
                         C885;
    const double C2155 =
        ((((C880 * C1940 * C2152 - C880 * C1940 * C916) + C880 * (C1939 - C841) * C2153) +
          C800 * C1941 * C2029) +
         C916 * C1941 * C880) +
        C916 * C800 * C2154;
    const double C2156 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C2157 = (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
                           -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C1943)) *
                              C887 -
                          C898 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C1943) +
                         C2156 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 /
                             xc_math::pow(C1943, 2);
    const double C2158 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C2159 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C2160 =
        (C887 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C1946) +
         C898 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C1946) -
        C2159 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C1946, 2);
    const double C2161 =
        (C887 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C898 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C2160;
    const double C2162 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C2163 =
        ((((((C2155 + C800 * 0.01554535 * C1944 * C1945 * C2000) +
             (C887 * 0.01554535 * C1944 * C1945 + C898 * 0.01554535 * C1948 * C1949) * C880) +
            C887 * C800 * 0.01554535 * C1945 * C2157) +
           C887 * C800 * 0.01554535 * C1944 * C2158) +
          C800 * 0.01554535 * C1948 * C1949 * C2011) +
         C898 * C800 * 0.01554535 * C1949 * C2161) +
        C898 * C800 * 0.01554535 * C1948 * C2162;
    const double C2164 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C2165 =
        0.01554535 * (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1951) * C2164;
    const double C2166 =
        (C887 * C823 / (C823 * C811) - C898 * C811 * C823 / (xc_math::pow(C823, 2) * C811)) +
        xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) * C904;
    const double C2167 =
        (C887 * (xc_math::sqrt(C811) + 0.743294) * C823 /
             (xc_math::sqrt(C811) * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) -
         C898 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
             (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2))) +
        xc_math::sqrt(0.1389278318104576e4 / 0.0137284639e2) * C904;
    const double C2168 = 0.01554535 * C2166 + 0.2325176992766349 * C2167 / 0.87173106479036e2;
    const double C2169 = C803 * (1 - C803) * (2 - C803) * xc_math::pow(1. - C809, C803 - 3) * C885;
    const double C2170 =
        C803 * (C803 - 1) * (C803 - 2) * xc_math::pow(C809 + 1., C803 - 3) * C885 - C2169;
    const double C2171 = ((((((C2163 + C800 * C1953 * C2017) +
                              (C904 * C1953 + C885 * (C1956 - C841) * C1958) * C880) +
                             C904 * C800 * C2165) +
                            C800 * (C1956 - C841) * C1958 * C1998) +
                           C885 * C800 * C1958 * C2168) -
                          C885 * C800 * C1958 * C916) +
                         C885 * C800 * (C1956 - C841) * C2170;
    const double C2172 =
        C885 *
        (C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1)) /
        (2. * (xc_math::pow(2., C802) - 1.));
    const double C2173 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C2174 = (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
                           -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C1961)) *
                              C887 -
                          C898 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C1961) +
                         C2173 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 /
                             xc_math::pow(C1961, 2);
    const double C2175 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C2174 +
        C1962 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C2176 = (C2000 * 0.01554535 * C1963 + C2175 * 0.01554535 * C887) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C2177 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C2178 =
        (C887 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C1965) +
         C898 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C1965) -
        C2177 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C1965, 2);
    const double C2179 =
        (C887 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C898 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C2178;
    const double C2180 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C2179 +
        C1967 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C2181 = (C2011 * 0.01554535 * C1968 + C2180 * 0.01554535 * C898) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C2182 =
        (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1970) *
        (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
        C885;
    const double C2183 = (C2017 * 0.01554535 * C1971 + C2182 * 0.01554535 * C904) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C2184 =
        (C887 * C823 / (C823 * C811) - C898 * C811 * C823 / (xc_math::pow(C823, 2) * C811)) +
        xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) * C904;
    const double C2185 =
        (C887 * (xc_math::sqrt(C811) + 0.743294) * C823 /
             (xc_math::sqrt(C811) * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) -
         C898 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
             (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2))) +
        xc_math::sqrt(0.1389278318104576e4 / 0.0137284639e2) * C904;
    const double C2186 = 0.01554535 * C2184 + 0.2325176992766349 * C2185 / 0.87173106479036e2;
    const double C2187 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C2188 = ((C1998 * (C1975 - C841) * C1976 + C2186 * C885 * C1976) /
                              (2. * (xc_math::pow(2., C802) - 1.)) -
                          C916 * C885 * C1976 / (2. * (xc_math::pow(2., C802) - 1.))) +
                         C2187 * C885 * (C1975 - C841) / (2. * (xc_math::pow(2., C802) - 1.));
    const double C2189 = (((((((C2149 + C1998 * C1959 / (2. * (xc_math::pow(2., C802) - 1.))) +
                               C2171 * C885 / (2. * (xc_math::pow(2., C802) - 1.))) +
                              C916 * C880 * C2172) +
                             (C1960 + 1) * C880 * C2029) +
                            C880 * C2176) +
                           C880 * C2181) +
                          C880 * C2183) +
                         C880 * C2188;
    const double C2190 =
        C885 *
        (C803 * xc_math::pow(1. - C809, C803 - 1) - C803 * xc_math::pow(C809 + 1., C803 - 1)) /
        (2. * (xc_math::pow(2., C802) - 1.));
    const double C2191 =
        0.87173106479036e2 *
            (xc_math::sqrt(C811) * C823 * (xc_math::sqrt(C811) + 0.743294) / xc_math::sqrt(C811) +
             xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 / (2 * xc_math::sqrt(C811))) *
            C887 +
        0.87173106479036e2 * xc_math::sqrt(C811) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) *
            C898;
    const double C2192 = (((-xc_math::pow(C823, 2)) / xc_math::pow(C823 * C811, 2) -
                           -0.149573794914e2 * C823 / (2 * xc_math::sqrt(C811) * C1980)) *
                              C887 -
                          C898 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) / C1980) +
                         C2191 * -0.149573794914e2 * (xc_math::sqrt(C811) + 0.743294) * C823 /
                             xc_math::pow(C1980, 2);
    const double C2193 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C2192 +
        C1981 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C2194 = ((C2065 * C800 * 0.01554535 * C1982 + C880 * C1850 * 0.01554535 * C1982) +
                          C2193 * C1850 * 0.01554535 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C2195 =
        0.174346212958072e3 * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C898 +
        C887 * 0.87173106479036e2 * xc_math::pow(C823, 2) * (xc_math::sqrt(C811) + 0.743294) /
            xc_math::sqrt(C811);
    const double C2196 =
        (C887 * 0.149573794914e2 * C823 * (xc_math::sqrt(C811) + 0.743294) /
             (xc_math::sqrt(C811) * C1984) +
         C898 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) / C1984) -
        C2195 * 0.149573794914e2 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
            xc_math::pow(C1984, 2);
    const double C2197 =
        (C887 * (C811 * xc_math::pow(C823, 3) - xc_math::pow(C823, 2) * C811 * C823) +
         C898 * (C811 * C823 * 2 * C823 * C811 - xc_math::pow(C823, 2) * xc_math::pow(C811, 2))) /
            xc_math::pow(xc_math::pow(C823, 2) * C811, 2) -
        C2196;
    const double C2198 =
        ((xc_math::pow(C809 + 1., C803) + xc_math::pow(1. - C809, C803)) - 2.) * C2197 +
        C1986 *
            (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
            C885;
    const double C2199 = ((C2076 * C800 * 0.01554535 * C1987 + C880 * C1861 * 0.01554535 * C1987) +
                          C2198 * C1861 * 0.01554535 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C2200 =
        (xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) - C1989) *
        (C803 * xc_math::pow(C809 + 1., C803 - 1) - C803 * xc_math::pow(1. - C809, C803 - 1)) *
        C885;
    const double C2201 = ((C2082 * C800 * 0.01554535 * C1990 + C880 * C1867 * 0.01554535 * C1990) +
                          C2200 * C1867 * 0.01554535 * C800) /
                         (2. * (xc_math::pow(2., C802) - 1.));
    const double C2202 =
        (C887 * C823 / (C823 * C811) - C898 * C811 * C823 / (xc_math::pow(C823, 2) * C811)) +
        xc_math::sqrt(0.161975661444e4 / 0.0137284639e2) * C904;
    const double C2203 =
        (C887 * (xc_math::sqrt(C811) + 0.743294) * C823 /
             (xc_math::sqrt(C811) * C823 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2)) -
         C898 * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2) * C823 /
             (xc_math::pow(C823, 2) * xc_math::pow(xc_math::sqrt(C811) + 0.743294, 2))) +
        xc_math::sqrt(0.1389278318104576e4 / 0.0137284639e2) * C904;
    const double C2204 = 0.01554535 * C2202 + 0.2325176992766349 * C2203 / 0.87173106479036e2;
    const double C2205 = (C803 * (C803 - 1) * xc_math::pow(C809 + 1., C803 - 2) -
                          C803 * (1 - C803) * xc_math::pow(1. - C809, C803 - 2)) *
                         C885;
    const double C2206 =
        (((C2063 * C800 * (C1994 - C841) * C1995 + C880 * C1848 * (C1994 - C841) * C1995) +
          C2204 * C1848 * C800 * C1995) /
             (2. * (xc_math::pow(2., C802) - 1.)) -
         C916 * C1848 * C800 * C1995 / (2. * (xc_math::pow(2., C802) - 1.))) +
        C2205 * C1848 * C800 * (C1994 - C841) / (2. * (xc_math::pow(2., C802) - 1.));
    tensor.upper[3] = ((((((C2189 + (C1979 + 1) * C1879 * C880) + C800 * C1879 * C2190) +
                          C800 * (C1979 + 1) * C2094) +
                         C2194) +
                        C2199) +
                       C2201) +
                      C2206;
}

} // namespace excgrid::device::kernels
