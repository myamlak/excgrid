
// excgrid codegen source: the VWN3 LDA correlation functional (the VWN
// RPA-parameter interpolation).  VWN3 and VWN5 are distinct functionals, never
// conflated.  Formula from VWN 1980 Table I.

// Auto-generated file, do not modify
#include "excgrid/kernel.hpp"

// The excgrid LDA kernel skeleton (fresh authorship; BSD-3-Clause).  Emits one
// XcKernelValue function per LDA functional, with its spin-zero limit branches.
// It also emits the functional's SECOND-DERIVATIVE tier: one function filling
// the contract's materialised matrix, from the same expression as the kernel.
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

EXCGRID_HD void Vwn3CorrelationSecondDerivatives(double rhoA,
                                                 double rhoB,
                                                 PointSecondDerivativeMatrix& matrix) {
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
    matrix.upper[0] = ((((C293 + C46 * (C294 + 1) * C198) + C298) + C302) + C305) + C310;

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
    matrix.upper[1] = ((((C438 + C46 * (C439 + 1) * C343) + C443) + C447) + C450) + C455;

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
    matrix.upper[2] = ((((C583 + C46 * (C584 + 1) * C488) + C588) + C592) + C595) + C600;
}

} // namespace excgrid::device::kernels
