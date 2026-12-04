
// excgrid codegen source: the Perdew 1986 GGA correlation functional, the gradient
// correction on the Perdew-Zunger LDA piece: J. P. Perdew, Phys. Rev. B 33, 8822 (1986).

// Auto-generated file, do not modify
#include "excgrid/kernel.hpp"

// The excgrid GGA PIECEWISE-kernel skeleton (fresh authorship; BSD-3-Clause).  A piecewise
// kernel is two branch bodies inside if/else, each with its own braces and CSE namespace;
// `cond` must select the branch the definition's first expression binds.
// The functional's SECOND-DERIVATIVE tier is emitted beside the kernel from
// the same two expressions, and carries the same branch: the matrix is one
// functional's, so a request must be answered by the branch the point is in
// and not by either branch alone.  It is the contract's upper triangle over
// the five components the kernel takes, in identifier order.
// The banner and the kernel.hpp include are emitted by the calling .ey, which
// always precedes this skeleton, so they are not repeated here.

#include "excgrid/internal/xc_math.hpp"
#include "excgrid/xc_device_qualifiers.hpp"

#include <cmath>
#include <limits>

namespace excgrid::device::kernels {

EXCGRID_HD XcKernelValue
P86Correlation(double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
    constexpr double eps = std::numeric_limits<double>::epsilon();
    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;
    // The same sigma-edge guard constant the straight-line skeleton declares.
    [[maybe_unused]] constexpr double SigmaGuard = 1e-300;

    XcKernelValue result;

    if (rhoA + rhoB < 2. * eps)
    {
        return result;
    }

    if (!(xc_math::pow(3. / (4. * Pi * (rhoA + rhoB)), 1. / 3.) < 1.))
    {
        const double C5760 = 2. * sigmaAb;
        const double C5761 = rhoA + rhoB;
        const double C5762 = rhoA - rhoB;
        const double C5763 = 1. / 3.;
        const double C5764 = 2. / 3.;
        const double C5765 = 4. / 3.;
        const double C5766 = 5. / 3.;
        const double C5767 = 0.9999999999999999 * C5762;
        const double C5768 = Pi * C5761;
        const double C5769 = sigmaAa + C5760;
        const double C5770 = 4. * C5768;
        const double C5771 = C5769 + sigmaBb;
        const double C5772 = C5767 / C5761;
        const double C5773 = C5772 + 1.;
        const double C5774 = 1. - C5772;
        const double C5775 = 0.22167 / C5770;
        const double C5776 = 3. / C5770;
        const double C5777 = xc_math::pow(C5776, C5763);
        const double C5778 = xc_math::pow(C5776, C5764);
        const double C5779 = 7.389e-6 * C5778;
        const double C5780 = 0.023266 * C5777;
        const double C5781 = 0.3334 * C5777;
        const double C5782 = 0.472 * C5778;
        const double C5783 = 8.723 * C5777;
        const double C5784 = xc_math::sqrt(C5777);
        const double C5785 = 1.0529 * C5784;
        const double C5786 = C5780 + C5779;
        const double C5787 = C5783 + C5782;
        const double C5788 = C5785 + C5781;
        const double C5789 = C5786 + 0.002568;
        const double C5790 = C5787 + C5775;
        const double C5791 = C5788 + 1.;
        const double C5792 = C5790 + 1.;
        const double C5793 = 0.1423 / C5791;
        const double C5794 = C5789 / C5792;
        const double C5795 = C5794 + 0.001667;

        result.exc =
            C5761 *
            (((C5793 - 0.0843 / ((1.3981 * C5784 + 0.2611 * C5777) + 1.)) *
                  ((xc_math::pow(C5773, C5765) + xc_math::pow(C5774, C5765)) - 2.) /
                  (2. * (xc_math::pow(2., C5763) - 1.)) -
              C5793) +
             xc_math::exp(-0.00081290825 * xc_math::sqrt(C5771) /
                          (xc_math::pow(C5761, 7. / 6.) * C5795)) *
                 C5795 * C5771 /
                 (xc_math::pow(C5761, 7. / 3.) *
                  xc_math::sqrt((xc_math::pow(C5773, C5766) + xc_math::pow(C5774, C5766)) / 2.)));

        const double C5797 = -24. * Pi;
        const double C5798 = 0.2611 * C5777;
        const double C5799 = 0.88668 * Pi;
        const double C5800 = 0.9999999999999999 * C5761;
        const double C5801 = 1.3981 * C5784;
        const double C5802 = 2 * C5784;
        const double C5803 = 12. * Pi;
        const double C5804 = -2. / 3.;
        const double C5805 = -1. / 3.;
        const double C5806 = 7. / 3.;
        const double C5807 = 7. / 6.;
        const double C5808 = xc_math::sqrt(C5771);
        const double C5809 = xc_math::pow(2., C5763);
        const double C5810 = xc_math::pow(C5761, 2);
        const double C5811 = xc_math::pow(C5770, 2);
        const double C5812 = xc_math::pow(C5773, C5765);
        const double C5813 = xc_math::pow(C5773, C5766);
        const double C5814 = xc_math::pow(C5774, C5765);
        const double C5815 = xc_math::pow(C5774, C5766);
        const double C5816 = xc_math::pow(C5791, 2);
        const double C5817 = xc_math::pow(C5792, 2);
        const double C5818 = 0.00081290825 * C5808;
        const double C5819 = 3. * C5811;
        const double C5820 = C5811 * C5802;
        const double C5821 = C5801 + C5798;
        const double C5822 = C5812 + C5814;
        const double C5823 = C5813 + C5815;
        const double C5824 = C5800 - C5767;
        const double C5825 = C5809 - 1.;
        const double C5826 = C5799 / C5811;
        const double C5827 = xc_math::pow(C5761, C5806);
        const double C5828 = xc_math::pow(C5761, C5807);
        const double C5829 = xc_math::pow(C5776, C5804);
        const double C5830 = xc_math::pow(C5776, C5805);
        const double C5831 = 2. * C5825;
        const double C5832 = 3. * C5820;
        const double C5833 = C5828 * C5795;
        const double C5834 = C5829 * C5803;
        const double C5835 = C5830 * C5797;
        const double C5836 = C5821 + 1.;
        const double C5837 = C5822 - 2.;
        const double C5838 = C5823 / 2.;
        const double C5839 = -8.723 * C5834;
        const double C5840 = -1.0529 * C5834;
        const double C5841 = -0.3334 * C5834;
        const double C5842 = -0.023266 * C5834;
        const double C5843 = 7.389e-6 * C5835;
        const double C5844 = 0.472 * C5835;
        const double C5845 = 0.0843 / C5836;
        const double C5846 = C5818 / C5833;
        const double C5847 = xc_math::sqrt(C5838);
        const double C5848 = C5827 * C5847;
        const double C5849 = C5839 + C5844;
        const double C5850 = C5842 + C5843;
        const double C5851 = C5793 - C5845;
        const double C5852 = -C5846;
        const double C5853 = C5840 / C5832;
        const double C5854 = C5841 / C5819;
        const double C5855 = C5792 * C5850;
        const double C5856 = C5853 + C5854;
        const double C5857 = C5849 / C5819;
        const double C5858 = xc_math::exp(C5852);
        const double C5859 = 0.1423 * C5856;
        const double C5860 = C5858 * C5795;
        const double C5861 = C5857 - C5826;
        const double C5862 = C5855 / C5819;
        const double C5863 = C5789 * C5861;
        const double C5864 = C5860 * C5771;
        const double C5865 = -C5859;
        const double C5866 = C5862 - C5863;
        const double C5867 = C5865 / C5816;

        result.vrhoA =
            C5761 * (((C5851 *
                           (xc_math::pow(C5773, C5763) * 4. * C5824 +
                            xc_math::pow(C5774, C5763) * -4. * C5824) /
                           (3. * C5810) +
                       (C5867 - (-0.0843 * (-1.3981 * C5834 / C5832 + -0.2611 * C5834 / C5819)) /
                                    xc_math::pow(C5836, 2)) *
                           C5837) /
                          C5831 -
                      C5867) +
                     (C5848 *
                          (C5858 * C5866 / C5817 +
                           C5795 * C5858 * 0.00081290825 * C5808 *
                               (C5828 * C5866 / C5817 +
                                C5795 * 7. * xc_math::pow(C5761, 1. / 6.) / 6.) /
                               xc_math::pow(C5833, 2)) *
                          C5771 -
                      C5864 * (C5827 *
                                   (xc_math::pow(C5773, C5764) * 5. * C5824 +
                                    xc_math::pow(C5774, C5764) * -5. * C5824) /
                                   (6. * C5810 * 2 * C5847) +
                               C5847 * 7. * xc_math::pow(C5761, C5765) / 3.)) /
                         xc_math::pow(C5848, 2)) +
            ((C5851 * C5837 / C5831 - C5793) + C5864 / C5848);

        const double C5869 = -24. * Pi;
        const double C5870 = -0.9999999999999999 * C5761;
        const double C5871 = 0.2611 * C5777;
        const double C5872 = 0.88668 * Pi;
        const double C5873 = 1.3981 * C5784;
        const double C5874 = 2 * C5784;
        const double C5875 = 12. * Pi;
        const double C5876 = -2. / 3.;
        const double C5877 = -1. / 3.;
        const double C5878 = 7. / 3.;
        const double C5879 = 7. / 6.;
        const double C5880 = xc_math::sqrt(C5771);
        const double C5881 = xc_math::pow(2., C5763);
        const double C5882 = xc_math::pow(C5761, 2);
        const double C5883 = xc_math::pow(C5770, 2);
        const double C5884 = xc_math::pow(C5773, C5765);
        const double C5885 = xc_math::pow(C5773, C5766);
        const double C5886 = xc_math::pow(C5774, C5765);
        const double C5887 = xc_math::pow(C5774, C5766);
        const double C5888 = xc_math::pow(C5791, 2);
        const double C5889 = xc_math::pow(C5792, 2);
        const double C5890 = 0.00081290825 * C5880;
        const double C5891 = 3. * C5883;
        const double C5892 = C5883 * C5874;
        const double C5893 = C5873 + C5871;
        const double C5894 = C5884 + C5886;
        const double C5895 = C5885 + C5887;
        const double C5896 = C5870 - C5767;
        const double C5897 = C5881 - 1.;
        const double C5898 = C5872 / C5883;
        const double C5899 = xc_math::pow(C5761, C5878);
        const double C5900 = xc_math::pow(C5761, C5879);
        const double C5901 = xc_math::pow(C5776, C5876);
        const double C5902 = xc_math::pow(C5776, C5877);
        const double C5903 = 2. * C5897;
        const double C5904 = 3. * C5892;
        const double C5905 = C5900 * C5795;
        const double C5906 = C5901 * C5875;
        const double C5907 = C5902 * C5869;
        const double C5908 = C5893 + 1.;
        const double C5909 = C5894 - 2.;
        const double C5910 = C5895 / 2.;
        const double C5911 = -8.723 * C5906;
        const double C5912 = -1.0529 * C5906;
        const double C5913 = -0.3334 * C5906;
        const double C5914 = -0.023266 * C5906;
        const double C5915 = 7.389e-6 * C5907;
        const double C5916 = 0.472 * C5907;
        const double C5917 = 0.0843 / C5908;
        const double C5918 = C5890 / C5905;
        const double C5919 = xc_math::sqrt(C5910);
        const double C5920 = C5899 * C5919;
        const double C5921 = C5911 + C5916;
        const double C5922 = C5914 + C5915;
        const double C5923 = C5793 - C5917;
        const double C5924 = -C5918;
        const double C5925 = C5912 / C5904;
        const double C5926 = C5913 / C5891;
        const double C5927 = C5792 * C5922;
        const double C5928 = C5925 + C5926;
        const double C5929 = C5921 / C5891;
        const double C5930 = xc_math::exp(C5924);
        const double C5931 = 0.1423 * C5928;
        const double C5932 = C5930 * C5795;
        const double C5933 = C5929 - C5898;
        const double C5934 = C5927 / C5891;
        const double C5935 = C5789 * C5933;
        const double C5936 = C5932 * C5771;
        const double C5937 = -C5931;
        const double C5938 = C5934 - C5935;
        const double C5939 = C5937 / C5888;

        result.vrhoB =
            C5761 * (((C5923 *
                           (xc_math::pow(C5773, C5763) * 4. * C5896 +
                            xc_math::pow(C5774, C5763) * -4. * C5896) /
                           (3. * C5882) +
                       (C5939 - (-0.0843 * (-1.3981 * C5906 / C5904 + -0.2611 * C5906 / C5891)) /
                                    xc_math::pow(C5908, 2)) *
                           C5909) /
                          C5903 -
                      C5939) +
                     (C5920 *
                          (C5930 * C5938 / C5889 +
                           C5795 * C5930 * 0.00081290825 * C5880 *
                               (C5900 * C5938 / C5889 +
                                C5795 * 7. * xc_math::pow(C5761, 1. / 6.) / 6.) /
                               xc_math::pow(C5905, 2)) *
                          C5771 -
                      C5936 * (C5899 *
                                   (xc_math::pow(C5773, C5764) * 5. * C5896 +
                                    xc_math::pow(C5774, C5764) * -5. * C5896) /
                                   (6. * C5882 * 2 * C5919) +
                               C5919 * 7. * xc_math::pow(C5761, C5765) / 3.)) /
                         xc_math::pow(C5920, 2)) +
            ((C5923 * C5909 / C5903 - C5793) + C5936 / C5920);

        const double C5941 = 2. * sigmaAb;
        const double C5942 = rhoA + rhoB;
        const double C5943 = rhoA - rhoB;
        const double C5944 = 1. / 3.;
        const double C5945 = 2. / 3.;
        const double C5946 = 5. / 3.;
        const double C5947 = 7. / 6.;
        const double C5948 = 0.9999999999999999 * C5943;
        const double C5949 = Pi * C5942;
        const double C5950 = sigmaAa + C5941;
        const double C5951 = xc_math::pow(C5942, C5947);
        const double C5952 = 4. * C5949;
        const double C5953 = C5950 + sigmaBb;
        const double C5954 = C5948 / C5942;
        const double C5955 = C5953 + SigmaGuard;
        const double C5956 = C5954 + 1.;
        const double C5957 = 1. - C5954;
        const double C5958 = 0.22167 / C5952;
        const double C5959 = 3. / C5952;
        const double C5960 = xc_math::sqrt(C5955);
        const double C5961 = xc_math::pow(C5959, C5944);
        const double C5962 = xc_math::pow(C5959, C5945);
        const double C5963 = 7.389e-6 * C5962;
        const double C5964 = 0.00081290825 * C5960;
        const double C5965 = 0.023266 * C5961;
        const double C5966 = 0.472 * C5962;
        const double C5967 = 8.723 * C5961;
        const double C5968 = xc_math::sqrt(C5961);
        const double C5969 = C5965 + C5963;
        const double C5970 = C5967 + C5966;
        const double C5971 = C5969 + 0.002568;
        const double C5972 = C5970 + C5958;
        const double C5973 = C5972 + 1.;
        const double C5974 = C5971 / C5973;
        const double C5975 = C5974 + 0.001667;
        const double C5976 = C5951 * C5975;
        const double C5977 = C5964 / C5976;
        const double C5978 = -C5977;
        const double C5979 = xc_math::exp(C5978);

        result.vsigmaAa =
            C5942 *
            ((0.1423 / ((1.0529 * C5968 + 0.3334 * C5961) + 1.) -
              0.0843 / ((1.3981 * C5968 + 0.2611 * C5961) + 1.)) *
                 (0. * xc_math::pow(C5956, C5944) + 0. * xc_math::pow(C5957, C5944)) /
                 (3. * C5942 * 2. * (xc_math::pow(2., C5944) - 1.)) +
             (C5979 * C5975 +
              (0. * C5979 / C5973 + C5975 * -0.00081290825 * C5979 / (2 * C5960 * C5976)) * C5953) /
                 (xc_math::pow(C5942, 7. / 3.) *
                  xc_math::sqrt((xc_math::pow(C5956, C5946) + xc_math::pow(C5957, C5946)) / 2.)));

        const double C5981 = 2. * SigmaGuard;
        const double C5982 = 2. * sigmaAb;
        const double C5983 = rhoA + rhoB;
        const double C5984 = rhoA - rhoB;
        const double C5985 = 1. / 3.;
        const double C5986 = 2. / 3.;
        const double C5987 = 5. / 3.;
        const double C5988 = 7. / 6.;
        const double C5989 = 0.9999999999999999 * C5984;
        const double C5990 = Pi * C5983;
        const double C5991 = sigmaAa + C5982;
        const double C5992 = xc_math::pow(C5983, C5988);
        const double C5993 = 4. * C5990;
        const double C5994 = C5991 + sigmaBb;
        const double C5995 = C5989 / C5983;
        const double C5996 = C5994 + C5981;
        const double C5997 = C5995 + 1.;
        const double C5998 = 1. - C5995;
        const double C5999 = 0.22167 / C5993;
        const double C6000 = 3. / C5993;
        const double C6001 = xc_math::sqrt(C5996);
        const double C6002 = xc_math::pow(C6000, C5985);
        const double C6003 = xc_math::pow(C6000, C5986);
        const double C6004 = 7.389e-6 * C6003;
        const double C6005 = 0.00081290825 * C6001;
        const double C6006 = 0.023266 * C6002;
        const double C6007 = 0.472 * C6003;
        const double C6008 = 8.723 * C6002;
        const double C6009 = xc_math::sqrt(C6002);
        const double C6010 = C6006 + C6004;
        const double C6011 = C6008 + C6007;
        const double C6012 = C6010 + 0.002568;
        const double C6013 = C6011 + C5999;
        const double C6014 = C6013 + 1.;
        const double C6015 = C6012 / C6014;
        const double C6016 = C6015 + 0.001667;
        const double C6017 = C5992 * C6016;
        const double C6018 = C6005 / C6017;
        const double C6019 = -C6018;
        const double C6020 = xc_math::exp(C6019);

        result.vsigmaAb =
            C5983 *
            ((0.1423 / ((1.0529 * C6009 + 0.3334 * C6002) + 1.) -
              0.0843 / ((1.3981 * C6009 + 0.2611 * C6002) + 1.)) *
                 (0. * xc_math::pow(C5997, C5985) + 0. * xc_math::pow(C5998, C5985)) /
                 (3. * C5983 * 2. * (xc_math::pow(2., C5985) - 1.)) +
             (2. * C6020 * C6016 +
              (0. * C6020 / C6014 + C6016 * -0.0016258165 * C6020 / (2 * C6001 * C6017)) * C5994) /
                 (xc_math::pow(C5983, 7. / 3.) *
                  xc_math::sqrt((xc_math::pow(C5997, C5987) + xc_math::pow(C5998, C5987)) / 2.)));

        const double C6022 = 2. * sigmaAb;
        const double C6023 = rhoA + rhoB;
        const double C6024 = rhoA - rhoB;
        const double C6025 = 1. / 3.;
        const double C6026 = 2. / 3.;
        const double C6027 = 5. / 3.;
        const double C6028 = 7. / 6.;
        const double C6029 = 0.9999999999999999 * C6024;
        const double C6030 = Pi * C6023;
        const double C6031 = sigmaAa + C6022;
        const double C6032 = xc_math::pow(C6023, C6028);
        const double C6033 = 4. * C6030;
        const double C6034 = C6031 + sigmaBb;
        const double C6035 = C6029 / C6023;
        const double C6036 = C6034 + SigmaGuard;
        const double C6037 = C6035 + 1.;
        const double C6038 = 1. - C6035;
        const double C6039 = 0.22167 / C6033;
        const double C6040 = 3. / C6033;
        const double C6041 = xc_math::sqrt(C6036);
        const double C6042 = xc_math::pow(C6040, C6025);
        const double C6043 = xc_math::pow(C6040, C6026);
        const double C6044 = 7.389e-6 * C6043;
        const double C6045 = 0.00081290825 * C6041;
        const double C6046 = 0.023266 * C6042;
        const double C6047 = 0.472 * C6043;
        const double C6048 = 8.723 * C6042;
        const double C6049 = xc_math::sqrt(C6042);
        const double C6050 = C6046 + C6044;
        const double C6051 = C6048 + C6047;
        const double C6052 = C6050 + 0.002568;
        const double C6053 = C6051 + C6039;
        const double C6054 = C6053 + 1.;
        const double C6055 = C6052 / C6054;
        const double C6056 = C6055 + 0.001667;
        const double C6057 = C6032 * C6056;
        const double C6058 = C6045 / C6057;
        const double C6059 = -C6058;
        const double C6060 = xc_math::exp(C6059);

        result.vsigmaBb =
            C6023 *
            ((0.1423 / ((1.0529 * C6049 + 0.3334 * C6042) + 1.) -
              0.0843 / ((1.3981 * C6049 + 0.2611 * C6042) + 1.)) *
                 (0. * xc_math::pow(C6037, C6025) + 0. * xc_math::pow(C6038, C6025)) /
                 (3. * C6023 * 2. * (xc_math::pow(2., C6025) - 1.)) +
             (C6060 * C6056 +
              (0. * C6060 / C6054 + C6056 * -0.00081290825 * C6060 / (2 * C6041 * C6057)) * C6034) /
                 (xc_math::pow(C6023, 7. / 3.) *
                  xc_math::sqrt((xc_math::pow(C6037, C6027) + xc_math::pow(C6038, C6027)) / 2.)));
    } else
    {
        const double C6062 = 2. * sigmaAb;
        const double C6063 = rhoA + rhoB;
        const double C6064 = rhoA - rhoB;
        const double C6065 = 1. / 3.;
        const double C6066 = 2. / 3.;
        const double C6067 = 4. / 3.;
        const double C6068 = 5. / 3.;
        const double C6069 = 0.9999999999999999 * C6064;
        const double C6070 = Pi * C6063;
        const double C6071 = sigmaAa + C6062;
        const double C6072 = 4. * C6070;
        const double C6073 = C6071 + sigmaBb;
        const double C6074 = C6069 / C6063;
        const double C6075 = C6074 + 1.;
        const double C6076 = 1. - C6074;
        const double C6077 = 0.22167 / C6072;
        const double C6078 = 3. / C6072;
        const double C6079 = xc_math::pow(C6078, C6065);
        const double C6080 = xc_math::pow(C6078, C6066);
        const double C6081 = 7.389e-6 * C6080;
        const double C6082 = 0.0116 * C6079;
        const double C6083 = 0.023266 * C6079;
        const double C6084 = 0.472 * C6080;
        const double C6085 = 8.723 * C6079;
        const double C6086 = xc_math::log(C6079);
        const double C6087 = 0.0311 * C6086;
        const double C6088 = C6079 * C6086;
        const double C6089 = C6083 + C6081;
        const double C6090 = C6085 + C6084;
        const double C6091 = 0.0020 * C6088;
        const double C6092 = C6089 + 0.002568;
        const double C6093 = C6090 + C6077;
        const double C6094 = C6087 + C6091;
        const double C6095 = C6093 + 1.;
        const double C6096 = C6094 - 0.048;
        const double C6097 = C6092 / C6095;
        const double C6098 = C6097 + 0.001667;
        const double C6099 = C6096 - C6082;

        result.exc =
            C6063 *
            ((C6099 + ((((0.01555 * C6086 + 0.0007 * C6088) - 0.0269) - 0.0048 * C6079) - C6099) *
                          ((xc_math::pow(C6075, C6067) + xc_math::pow(C6076, C6067)) - 2.) /
                          (2. * (xc_math::pow(2., C6065) - 1.))) +
             xc_math::exp(-0.00081290825 * xc_math::sqrt(C6073) /
                          (xc_math::pow(C6063, 7. / 6.) * C6098)) *
                 C6098 * C6073 /
                 (xc_math::pow(C6063, 7. / 3.) *
                  xc_math::sqrt((xc_math::pow(C6075, C6068) + xc_math::pow(C6076, C6068)) / 2.)));

        const double C6101 = -24. * Pi;
        const double C6102 = 0.0007 * C6088;
        const double C6103 = 0.0048 * C6079;
        const double C6104 = 0.01555 * C6086;
        const double C6105 = 0.88668 * Pi;
        const double C6106 = 0.9999999999999999 * C6063;
        const double C6107 = 12. * Pi;
        const double C6108 = -2. / 3.;
        const double C6109 = -1. / 3.;
        const double C6110 = 7. / 3.;
        const double C6111 = 7. / 6.;
        const double C6112 = xc_math::sqrt(C6073);
        const double C6113 = xc_math::pow(2., C6065);
        const double C6114 = xc_math::pow(C6063, 2);
        const double C6115 = xc_math::pow(C6072, 2);
        const double C6116 = xc_math::pow(C6075, C6067);
        const double C6117 = xc_math::pow(C6075, C6068);
        const double C6118 = xc_math::pow(C6076, C6067);
        const double C6119 = xc_math::pow(C6076, C6068);
        const double C6120 = xc_math::pow(C6095, 2);
        const double C6121 = 0.00081290825 * C6112;
        const double C6122 = 3. * C6115;
        const double C6123 = C6115 * C6079;
        const double C6124 = C6104 + C6102;
        const double C6125 = C6116 + C6118;
        const double C6126 = C6117 + C6119;
        const double C6127 = C6106 - C6069;
        const double C6128 = C6113 - 1.;
        const double C6129 = C6105 / C6115;
        const double C6130 = xc_math::pow(C6063, C6110);
        const double C6131 = xc_math::pow(C6063, C6111);
        const double C6132 = xc_math::pow(C6078, C6108);
        const double C6133 = xc_math::pow(C6078, C6109);
        const double C6134 = 2. * C6128;
        const double C6135 = 3. * C6123;
        const double C6136 = C6131 * C6098;
        const double C6137 = C6132 * C6107;
        const double C6138 = C6133 * C6101;
        const double C6139 = C6124 - 0.0269;
        const double C6140 = C6125 - 2.;
        const double C6141 = C6126 / 2.;
        const double C6142 = -8.723 * C6137;
        const double C6143 = -0.0311 * C6137;
        const double C6144 = -0.023266 * C6137;
        const double C6145 = -0.0116 * C6137;
        const double C6146 = 7.389e-6 * C6138;
        const double C6147 = 0.472 * C6138;
        const double C6148 = C6079 * C6137;
        const double C6149 = C6086 * C6137;
        const double C6150 = C6139 - C6103;
        const double C6151 = C6121 / C6136;
        const double C6152 = xc_math::sqrt(C6141);
        const double C6153 = C6130 * C6152;
        const double C6154 = C6142 + C6147;
        const double C6155 = C6144 + C6146;
        const double C6156 = -C6149;
        const double C6157 = C6150 - C6099;
        const double C6158 = -C6151;
        const double C6159 = C6143 / C6135;
        const double C6160 = C6145 / C6122;
        const double C6161 = C6148 / C6135;
        const double C6162 = C6095 * C6155;
        const double C6163 = C6154 / C6122;
        const double C6164 = C6156 / C6122;
        const double C6165 = xc_math::exp(C6158);
        const double C6166 = C6165 * C6098;
        const double C6167 = C6163 - C6129;
        const double C6168 = C6164 - C6161;
        const double C6169 = C6162 / C6122;
        const double C6170 = 0.0020 * C6168;
        const double C6171 = C6092 * C6167;
        const double C6172 = C6166 * C6073;
        const double C6173 = C6159 + C6170;
        const double C6174 = C6169 - C6171;
        const double C6175 = C6173 - C6160;

        result.vrhoA =
            C6063 * ((C6175 +
                      (C6157 *
                           (xc_math::pow(C6075, C6065) * 4. * C6127 +
                            xc_math::pow(C6076, C6065) * -4. * C6127) /
                           (3. * C6114) +
                       (((-0.01555 * C6137 / C6135 + 0.0007 * C6168) - -0.0048 * C6137 / C6122) -
                        C6175) *
                           C6140) /
                          C6134) +
                     (C6153 *
                          (C6165 * C6174 / C6120 +
                           C6098 * C6165 * 0.00081290825 * C6112 *
                               (C6131 * C6174 / C6120 +
                                C6098 * 7. * xc_math::pow(C6063, 1. / 6.) / 6.) /
                               xc_math::pow(C6136, 2)) *
                          C6073 -
                      C6172 * (C6130 *
                                   (xc_math::pow(C6075, C6066) * 5. * C6127 +
                                    xc_math::pow(C6076, C6066) * -5. * C6127) /
                                   (6. * C6114 * 2 * C6152) +
                               C6152 * 7. * xc_math::pow(C6063, C6067) / 3.)) /
                         xc_math::pow(C6153, 2)) +
            ((C6099 + C6157 * C6140 / C6134) + C6172 / C6153);

        const double C6177 = -24. * Pi;
        const double C6178 = -0.9999999999999999 * C6063;
        const double C6179 = 0.0007 * C6088;
        const double C6180 = 0.0048 * C6079;
        const double C6181 = 0.01555 * C6086;
        const double C6182 = 0.88668 * Pi;
        const double C6183 = 12. * Pi;
        const double C6184 = -2. / 3.;
        const double C6185 = -1. / 3.;
        const double C6186 = 7. / 3.;
        const double C6187 = 7. / 6.;
        const double C6188 = xc_math::sqrt(C6073);
        const double C6189 = xc_math::pow(2., C6065);
        const double C6190 = xc_math::pow(C6063, 2);
        const double C6191 = xc_math::pow(C6072, 2);
        const double C6192 = xc_math::pow(C6075, C6067);
        const double C6193 = xc_math::pow(C6075, C6068);
        const double C6194 = xc_math::pow(C6076, C6067);
        const double C6195 = xc_math::pow(C6076, C6068);
        const double C6196 = xc_math::pow(C6095, 2);
        const double C6197 = 0.00081290825 * C6188;
        const double C6198 = 3. * C6191;
        const double C6199 = C6191 * C6079;
        const double C6200 = C6181 + C6179;
        const double C6201 = C6192 + C6194;
        const double C6202 = C6193 + C6195;
        const double C6203 = C6178 - C6069;
        const double C6204 = C6189 - 1.;
        const double C6205 = C6182 / C6191;
        const double C6206 = xc_math::pow(C6063, C6186);
        const double C6207 = xc_math::pow(C6063, C6187);
        const double C6208 = xc_math::pow(C6078, C6184);
        const double C6209 = xc_math::pow(C6078, C6185);
        const double C6210 = 2. * C6204;
        const double C6211 = 3. * C6199;
        const double C6212 = C6207 * C6098;
        const double C6213 = C6208 * C6183;
        const double C6214 = C6209 * C6177;
        const double C6215 = C6200 - 0.0269;
        const double C6216 = C6201 - 2.;
        const double C6217 = C6202 / 2.;
        const double C6218 = -8.723 * C6213;
        const double C6219 = -0.0311 * C6213;
        const double C6220 = -0.023266 * C6213;
        const double C6221 = -0.0116 * C6213;
        const double C6222 = 7.389e-6 * C6214;
        const double C6223 = 0.472 * C6214;
        const double C6224 = C6079 * C6213;
        const double C6225 = C6086 * C6213;
        const double C6226 = C6215 - C6180;
        const double C6227 = C6197 / C6212;
        const double C6228 = xc_math::sqrt(C6217);
        const double C6229 = C6206 * C6228;
        const double C6230 = C6218 + C6223;
        const double C6231 = C6220 + C6222;
        const double C6232 = -C6225;
        const double C6233 = C6226 - C6099;
        const double C6234 = -C6227;
        const double C6235 = C6219 / C6211;
        const double C6236 = C6221 / C6198;
        const double C6237 = C6224 / C6211;
        const double C6238 = C6095 * C6231;
        const double C6239 = C6230 / C6198;
        const double C6240 = C6232 / C6198;
        const double C6241 = xc_math::exp(C6234);
        const double C6242 = C6241 * C6098;
        const double C6243 = C6239 - C6205;
        const double C6244 = C6240 - C6237;
        const double C6245 = C6238 / C6198;
        const double C6246 = 0.0020 * C6244;
        const double C6247 = C6092 * C6243;
        const double C6248 = C6242 * C6073;
        const double C6249 = C6235 + C6246;
        const double C6250 = C6245 - C6247;
        const double C6251 = C6249 - C6236;

        result.vrhoB =
            C6063 * ((C6251 +
                      (C6233 *
                           (xc_math::pow(C6075, C6065) * 4. * C6203 +
                            xc_math::pow(C6076, C6065) * -4. * C6203) /
                           (3. * C6190) +
                       (((-0.01555 * C6213 / C6211 + 0.0007 * C6244) - -0.0048 * C6213 / C6198) -
                        C6251) *
                           C6216) /
                          C6210) +
                     (C6229 *
                          (C6241 * C6250 / C6196 +
                           C6098 * C6241 * 0.00081290825 * C6188 *
                               (C6207 * C6250 / C6196 +
                                C6098 * 7. * xc_math::pow(C6063, 1. / 6.) / 6.) /
                               xc_math::pow(C6212, 2)) *
                          C6073 -
                      C6248 * (C6206 *
                                   (xc_math::pow(C6075, C6066) * 5. * C6203 +
                                    xc_math::pow(C6076, C6066) * -5. * C6203) /
                                   (6. * C6190 * 2 * C6228) +
                               C6228 * 7. * xc_math::pow(C6063, C6067) / 3.)) /
                         xc_math::pow(C6229, 2)) +
            ((C6099 + C6233 * C6216 / C6210) + C6248 / C6229);

        const double C6253 = 2. * sigmaAb;
        const double C6254 = rhoA + rhoB;
        const double C6255 = rhoA - rhoB;
        const double C6256 = 1. / 3.;
        const double C6257 = 2. / 3.;
        const double C6258 = 5. / 3.;
        const double C6259 = 7. / 6.;
        const double C6260 = 0.9999999999999999 * C6255;
        const double C6261 = Pi * C6254;
        const double C6262 = sigmaAa + C6253;
        const double C6263 = xc_math::pow(C6254, C6259);
        const double C6264 = 4. * C6261;
        const double C6265 = C6262 + sigmaBb;
        const double C6266 = C6260 / C6254;
        const double C6267 = C6265 + SigmaGuard;
        const double C6268 = C6266 + 1.;
        const double C6269 = 1. - C6266;
        const double C6270 = 0.22167 / C6264;
        const double C6271 = 3. / C6264;
        const double C6272 = xc_math::sqrt(C6267);
        const double C6273 = xc_math::pow(C6271, C6256);
        const double C6274 = xc_math::pow(C6271, C6257);
        const double C6275 = 7.389e-6 * C6274;
        const double C6276 = 0.00081290825 * C6272;
        const double C6277 = 0.023266 * C6273;
        const double C6278 = 0.472 * C6274;
        const double C6279 = 8.723 * C6273;
        const double C6280 = xc_math::log(C6273);
        const double C6281 = C6273 * C6280;
        const double C6282 = C6277 + C6275;
        const double C6283 = C6279 + C6278;
        const double C6284 = C6282 + 0.002568;
        const double C6285 = C6283 + C6270;
        const double C6286 = C6285 + 1.;
        const double C6287 = C6284 / C6286;
        const double C6288 = C6287 + 0.001667;
        const double C6289 = C6263 * C6288;
        const double C6290 = C6276 / C6289;
        const double C6291 = -C6290;
        const double C6292 = xc_math::exp(C6291);

        result.vsigmaAa =
            C6254 *
            (((((0.01555 * C6280 + 0.0007 * C6281) - 0.0269) - 0.0048 * C6273) -
              (((0.0311 * C6280 + 0.0020 * C6281) - 0.048) - 0.0116 * C6273)) *
                 (0. * xc_math::pow(C6268, C6256) + 0. * xc_math::pow(C6269, C6256)) /
                 (3. * C6254 * 2. * (xc_math::pow(2., C6256) - 1.)) +
             (C6292 * C6288 +
              (0. * C6292 / C6286 + C6288 * -0.00081290825 * C6292 / (2 * C6272 * C6289)) * C6265) /
                 (xc_math::pow(C6254, 7. / 3.) *
                  xc_math::sqrt((xc_math::pow(C6268, C6258) + xc_math::pow(C6269, C6258)) / 2.)));

        const double C6294 = 2. * SigmaGuard;
        const double C6295 = 2. * sigmaAb;
        const double C6296 = rhoA + rhoB;
        const double C6297 = rhoA - rhoB;
        const double C6298 = 1. / 3.;
        const double C6299 = 2. / 3.;
        const double C6300 = 5. / 3.;
        const double C6301 = 7. / 6.;
        const double C6302 = 0.9999999999999999 * C6297;
        const double C6303 = Pi * C6296;
        const double C6304 = sigmaAa + C6295;
        const double C6305 = xc_math::pow(C6296, C6301);
        const double C6306 = 4. * C6303;
        const double C6307 = C6304 + sigmaBb;
        const double C6308 = C6302 / C6296;
        const double C6309 = C6307 + C6294;
        const double C6310 = C6308 + 1.;
        const double C6311 = 1. - C6308;
        const double C6312 = 0.22167 / C6306;
        const double C6313 = 3. / C6306;
        const double C6314 = xc_math::sqrt(C6309);
        const double C6315 = xc_math::pow(C6313, C6298);
        const double C6316 = xc_math::pow(C6313, C6299);
        const double C6317 = 7.389e-6 * C6316;
        const double C6318 = 0.00081290825 * C6314;
        const double C6319 = 0.023266 * C6315;
        const double C6320 = 0.472 * C6316;
        const double C6321 = 8.723 * C6315;
        const double C6322 = xc_math::log(C6315);
        const double C6323 = C6315 * C6322;
        const double C6324 = C6319 + C6317;
        const double C6325 = C6321 + C6320;
        const double C6326 = C6324 + 0.002568;
        const double C6327 = C6325 + C6312;
        const double C6328 = C6327 + 1.;
        const double C6329 = C6326 / C6328;
        const double C6330 = C6329 + 0.001667;
        const double C6331 = C6305 * C6330;
        const double C6332 = C6318 / C6331;
        const double C6333 = -C6332;
        const double C6334 = xc_math::exp(C6333);

        result.vsigmaAb =
            C6296 *
            (((((0.01555 * C6322 + 0.0007 * C6323) - 0.0269) - 0.0048 * C6315) -
              (((0.0311 * C6322 + 0.0020 * C6323) - 0.048) - 0.0116 * C6315)) *
                 (0. * xc_math::pow(C6310, C6298) + 0. * xc_math::pow(C6311, C6298)) /
                 (3. * C6296 * 2. * (xc_math::pow(2., C6298) - 1.)) +
             (2. * C6334 * C6330 +
              (0. * C6334 / C6328 + C6330 * -0.0016258165 * C6334 / (2 * C6314 * C6331)) * C6307) /
                 (xc_math::pow(C6296, 7. / 3.) *
                  xc_math::sqrt((xc_math::pow(C6310, C6300) + xc_math::pow(C6311, C6300)) / 2.)));

        const double C6336 = 2. * sigmaAb;
        const double C6337 = rhoA + rhoB;
        const double C6338 = rhoA - rhoB;
        const double C6339 = 1. / 3.;
        const double C6340 = 2. / 3.;
        const double C6341 = 5. / 3.;
        const double C6342 = 7. / 6.;
        const double C6343 = 0.9999999999999999 * C6338;
        const double C6344 = Pi * C6337;
        const double C6345 = sigmaAa + C6336;
        const double C6346 = xc_math::pow(C6337, C6342);
        const double C6347 = 4. * C6344;
        const double C6348 = C6345 + sigmaBb;
        const double C6349 = C6343 / C6337;
        const double C6350 = C6348 + SigmaGuard;
        const double C6351 = C6349 + 1.;
        const double C6352 = 1. - C6349;
        const double C6353 = 0.22167 / C6347;
        const double C6354 = 3. / C6347;
        const double C6355 = xc_math::sqrt(C6350);
        const double C6356 = xc_math::pow(C6354, C6339);
        const double C6357 = xc_math::pow(C6354, C6340);
        const double C6358 = 7.389e-6 * C6357;
        const double C6359 = 0.00081290825 * C6355;
        const double C6360 = 0.023266 * C6356;
        const double C6361 = 0.472 * C6357;
        const double C6362 = 8.723 * C6356;
        const double C6363 = xc_math::log(C6356);
        const double C6364 = C6356 * C6363;
        const double C6365 = C6360 + C6358;
        const double C6366 = C6362 + C6361;
        const double C6367 = C6365 + 0.002568;
        const double C6368 = C6366 + C6353;
        const double C6369 = C6368 + 1.;
        const double C6370 = C6367 / C6369;
        const double C6371 = C6370 + 0.001667;
        const double C6372 = C6346 * C6371;
        const double C6373 = C6359 / C6372;
        const double C6374 = -C6373;
        const double C6375 = xc_math::exp(C6374);

        result.vsigmaBb =
            C6337 *
            (((((0.01555 * C6363 + 0.0007 * C6364) - 0.0269) - 0.0048 * C6356) -
              (((0.0311 * C6363 + 0.0020 * C6364) - 0.048) - 0.0116 * C6356)) *
                 (0. * xc_math::pow(C6351, C6339) + 0. * xc_math::pow(C6352, C6339)) /
                 (3. * C6337 * 2. * (xc_math::pow(2., C6339) - 1.)) +
             (C6375 * C6371 +
              (0. * C6375 / C6369 + C6371 * -0.00081290825 * C6375 / (2 * C6355 * C6372)) * C6348) /
                 (xc_math::pow(C6337, 7. / 3.) *
                  xc_math::sqrt((xc_math::pow(C6351, C6341) + xc_math::pow(C6352, C6341)) / 2.)));
    }

    return result;
}

EXCGRID_HD void P86CorrelationSecondDerivatives(double rhoA,
                                                double rhoB,
                                                double sigmaAa,
                                                double sigmaAb,
                                                double sigmaBb,
                                                PointSecondDerivativeMatrix& matrix) {
    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;
    [[maybe_unused]] constexpr double SigmaGuard = 1e-300;

    if (rhoA + rhoB < 2. * std::numeric_limits<double>::epsilon())
    {
        return;
    }

    if (!(xc_math::pow(3. / (4. * Pi * (rhoA + rhoB)), 1. / 3.) < 1.))
    {
        const double C46 = 2. * sigmaAb;
        const double C47 = rhoA + rhoB;
        const double C48 = rhoA - rhoB;
        const double C49 = 1. / 3.;
        const double C50 = 2. / 3.;
        const double C51 = 4. / 3.;
        const double C52 = 5. / 3.;
        const double C53 = 0.9999999999999999 * C48;
        const double C54 = Pi * C47;
        const double C55 = sigmaAa + C46;
        const double C56 = 4. * C54;
        const double C57 = C55 + sigmaBb;
        const double C58 = C53 / C47;
        const double C59 = C58 + 1.;
        const double C60 = 1. - C58;
        const double C61 = 0.22167 / C56;
        const double C62 = 3. / C56;
        const double C63 = xc_math::pow(C62, C49);
        const double C64 = xc_math::pow(C62, C50);
        const double C65 = 7.389e-6 * C64;
        const double C66 = 0.023266 * C63;
        const double C67 = 0.3334 * C63;
        const double C68 = 0.472 * C64;
        const double C69 = 8.723 * C63;
        const double C70 = xc_math::sqrt(C63);
        const double C71 = 1.0529 * C70;
        const double C72 = C66 + C65;
        const double C73 = C69 + C68;
        const double C74 = C71 + C67;
        const double C75 = C72 + 0.002568;
        const double C76 = C73 + C61;
        const double C77 = C74 + 1.;
        const double C78 = C76 + 1.;
        const double C79 = 0.1423 / C77;
        const double C80 = C75 / C78;
        const double C81 = C80 + 0.001667;
        const double C86 = 1;
        const double C87 = 1;
        const double C88 = 0.9999999999999999 * C87 + 0.;
        const double C89 = Pi * C86;
        const double C90 = 4. * C89;
        const double C91 = C88 / C47 - C86 * C53 / xc_math::pow(C47, 2);
        const double C92 = C91;
        const double C93 = -C91;
        const double C94 = -0.22167 * C90 / xc_math::pow(C56, 2);
        const double C95 = -3. * C90 / xc_math::pow(C56, 2);
        const double C96 = C49 * xc_math::pow(C62, C49 - 1) * C95;
        const double C97 = C50 * xc_math::pow(C62, C50 - 1) * C95;
        const double C98 = 0.7389e-5 * C97 + 0.;
        const double C99 = 0.023266 * C96;
        const double C100 = 0.3334 * C96;
        const double C101 = 0.472 * C97;
        const double C102 = 8.723 * C96;
        const double C103 = 1.0529 * C96 / (2 * xc_math::sqrt(C63));
        const double C104 = C99 + C98;
        const double C105 = C102 + C101;
        const double C106 = C103 + C100;
        const double C107 = C104;
        const double C108 = C105 + C94;
        const double C109 = C106;
        const double C110 = C108;
        const double C111 = -0.1423 * C109 / xc_math::pow(C77, 2);
        const double C112 = C107 / C78 - C110 * C75 / xc_math::pow(C78, 2);
        const double C113 = C112;
        const double C175 = 0.;
        const double C176 = (C175 / C47 + ((-C88) / xc_math::pow(C47, 2) -
                                           (-C86 * C53 * 2 * C47) / xc_math::pow(C47, 4)) *
                                              C86) -
                            C88 * C86 / xc_math::pow(C47, 2);
        const double C177 = C176;
        const double C178 = -C176;
        const double C179 = (-C90 * -0.22167 * C90 * 2 * C56) / xc_math::pow(C56, 4);
        const double C180 = (-C90 * -3. * C90 * 2 * C56) / xc_math::pow(C56, 4);
        const double C181 = C49 * (C49 - 1) * xc_math::pow(C62, C49 - 2) * xc_math::pow(C95, 2) +
                            C49 * xc_math::pow(C62, C49 - 1) * C180;
        const double C182 = C50 * (C50 - 1) * xc_math::pow(C62, C50 - 2) * xc_math::pow(C95, 2) +
                            C50 * xc_math::pow(C62, C50 - 1) * C180;
        const double C183 = 0.7389e-5 * C182 + 0.;
        const double C184 = 0.023266 * C181;
        const double C185 = 0.3334 * C181;
        const double C186 = 0.472 * C182;
        const double C187 = 8.723 * C181;
        const double C188 = 1.0529 * C181 / (2 * xc_math::sqrt(C63)) -
                            1.0529 * xc_math::pow(C96, 2) /
                                (xc_math::sqrt(C63) * xc_math::pow(2 * xc_math::sqrt(C63), 2));
        const double C189 = C184 + C183;
        const double C190 = C187 + C186;
        const double C191 = C188 + C185;
        const double C192 = C189;
        const double C193 = C190 + C179;
        const double C194 = C191;
        const double C195 = C193;
        const double C196 = -0.1423 * C194 / xc_math::pow(C77, 2) -
                            C109 * -0.1423 * C109 * 2 * C77 / xc_math::pow(C77, 4);
        const double C197 = ((C192 / C78 + ((-C107) / xc_math::pow(C78, 2) -
                                            (-C110 * C75 * 2 * C78) / xc_math::pow(C78, 4)) *
                                               C110) -
                             C195 * C75 / xc_math::pow(C78, 2)) -
                            C107 * C110 / xc_math::pow(C78, 2);
        const double C198 = C197;
        const double C199 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C200 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C201 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C202 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, -5. / 6.);
        const double C203 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C204 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C205 =
            xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.) * xc_math::exp(-C203) * C204;
        const double C206 =
            0.00081290825 * C205 / (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C207 = C57 * C81 * (xc_math::exp(-C201) * C202 / 6. + C206);
        const double C208 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C209 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C210 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C211 = C57 * C81 * xc_math::exp(-C208) * C209 * C210 / 3.;
        const double C212 =
            xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * (C200 * C207 + C211);
        const double C213 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C214 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C215 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C216 =
            xc_math::pow(C47, 7. / 6.) * C81 * 2 * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C217 = C213 * C57 * C81 * xc_math::exp(-C214) * C215 * 6. * C216;
        const double C218 = (6. * C212 - C217 / 6.) /
                            xc_math::pow(6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2), 2);
        const double C219 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C220 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            28. * xc_math::pow(C47, 1. / 3.);
        const double C221 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C222 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C223 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C224 = C221 * C57 * C81 * xc_math::exp(-C222) * C223 /
                            (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C225 = xc_math::exp(-C219) * C81 * C57 * C220 / 3. + C224;
        const double C226 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C227 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C228 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C229 = C226 * C57 * C81 * xc_math::exp(-C227) * C228 /
                            (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C230 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C231 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C232 = C229 - xc_math::exp(-C230) * C81 * C57 * C231 / 3.;
        const double C233 = xc_math::pow(C199, 2) * (C47 * (C218 - C225 / 3.) + C232);
        const double C234 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C235 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C236 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C237 = C234 * C57 * C81 * xc_math::exp(-C235) * C236 /
                            (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C238 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C239 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C240 = C237 - xc_math::exp(-C238) * C81 * C57 * C239 / 3.;
        const double C241 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C242 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C243 = C233 - C47 * C240 * C241 * 2 * C242 / 3.;
        const double C244 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C245 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C246 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C247 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C248 = C245 * C57 * C81 * xc_math::exp(-C246) * C247 /
                            (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C249 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C250 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C251 = C248 - xc_math::exp(-C249) * C81 * C57 * C250 / 3.;
        const double C252 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C253 = (C243 / xc_math::pow(C244, 4) + C251 / xc_math::pow(C252, 2)) * C86;
        const double C254 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) /
                            (2. * (xc_math::pow(2., C49) - 1.));
        const double C255 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) * 0.0843 *
                            (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C256 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C257 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C258 =
            C257 * C51 * xc_math::pow(C59, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C259 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C260 = xc_math::exp(-C259) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C59, C52 - 1);
        const double C261 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C262 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C261, 2);
        const double C263 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C264 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C263, 2);
        const double C265 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C266 = C52 * xc_math::pow(C59, C52 - 1) * 7. * xc_math::pow(C47, 4. / 3.);
        const double C267 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C268 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C269 = xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1) * C57 *
                            C81 * xc_math::exp(-C267) * C268;
        const double C270 = C269 / (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C271 = xc_math::exp(-C265) * C81 * C57 * C266 / 3. + C270;
        const double C272 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C273 = xc_math::exp(-C272) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C59, C52 - 1);
        const double C274 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C275 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C276 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C274 * 2 * C275;
        const double C277 = 4. * C264 * C271 - C273 * 4. * C276 / 3.;
        const double C278 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C279 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C278, 2);
        const double C280 = (C258 - C260 / (4. * C262)) - C47 * C277 / xc_math::pow(4. * C279, 2);
        const double C281 = ((C253 + (C254 - 1) * C111) + C96 * C255 / C256) + C280 * C92;
        const double C282 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C283 =
            C282 * C51 * xc_math::pow(C60, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C284 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C285 = xc_math::exp(-C284) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C60, C52 - 1);
        const double C286 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C287 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C286, 2);
        const double C288 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C289 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C288, 2);
        const double C290 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C291 = C52 * xc_math::pow(C60, C52 - 1) * 7. * xc_math::pow(C47, 4. / 3.);
        const double C292 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C293 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C294 = xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1) * C57 *
                            C81 * xc_math::exp(-C292) * C293;
        const double C295 = C294 / (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C296 = xc_math::exp(-C290) * C81 * C57 * C291 / 3. + C295;
        const double C297 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C298 = xc_math::exp(-C297) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C60, C52 - 1);
        const double C299 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C300 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C301 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C299 * 2 * C300;
        const double C302 = 4. * C289 * C296 - C298 * 4. * C301 / 3.;
        const double C303 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C304 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C303, 2);
        const double C305 = (C283 - C285 / (4. * C287)) - C47 * C302 / xc_math::pow(4. * C304, 2);
        const double C306 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C307 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C308 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C309 =
            xc_math::exp(-C307) * C308 / (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C310 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C311 = 0.00081290825 * xc_math::sqrt(C57) * 7. * xc_math::pow(C47, 1. / 6.);
        const double C312 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C313 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C314 =
            xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * xc_math::exp(-C312) * C313;
        const double C315 =
            0.00081290825 * C314 / (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C316 = xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * C81 *
                            (xc_math::exp(-C310) * C311 / 6. + C315);
        const double C317 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C318 =
            xc_math::exp(-C317) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C319 =
            xc_math::pow(C47, 7. / 6.) * C81 * 2 * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C320 =
            (C316 - C81 * C318 * C319 / 6.) / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 4);
        const double C321 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C322 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C323 =
            xc_math::exp(-C322) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C324 = C81 * C323 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C325 = C47 * (C309 + C320) * C57 + (xc_math::exp(-C321) + C324) * C57;
        const double C326 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C327 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C328 =
            xc_math::exp(-C327) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C329 = C81 * C328 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C330 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C331 = C113 * C47 * (xc_math::exp(-C326) + C329) * C57 * C330;
        const double C332 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C333 = (C306 * C113 * C325 - C331 / 3.) / xc_math::pow(C332, 2);
        const double C334 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C335 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C336 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C337 = C57 * C81 * xc_math::exp(-C335) * C336 * xc_math::pow(C47, 7. / 3.) *
                            C52 * xc_math::pow(C59, C52 - 1);
        const double C338 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C339 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C340 = 7. * xc_math::pow(C47, 4. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C341 =
            xc_math::exp(-C339) * C81 * C57 * C340 /
            (12. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C342 = xc_math::pow(C334, 2) * C47 * (C337 / (4. * C338) - C341);
        const double C343 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C344 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C345 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C346 = C343 * C57 * C81 * xc_math::exp(-C344) * C345 /
                            (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C347 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C348 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C349 = C346 - xc_math::exp(-C347) * C81 * C57 * C348 / 3.;
        const double C350 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C351 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C352 =
            C47 * C349 * C350 * C351 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C353 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C354 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C355 =
            C354 * C51 * xc_math::pow(C59, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C356 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C357 = xc_math::exp(-C356) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C59, C52 - 1);
        const double C358 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C359 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C358, 2);
        const double C360 = (C342 - C352) / xc_math::pow(C353, 4) + (C355 - C357 / (4. * C359));
        const double C361 =
            C111 * C47 * C51 * xc_math::pow(C59, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C362 = C51 * xc_math::pow(C59, C51 - 1) * 0.0843 *
                            (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C363 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C364 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C365 = C364 * C51 * (C51 - 1) * xc_math::pow(C59, C51 - 2);
        const double C366 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C367 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C366, 2);
        const double C368 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C369 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C59, C52 - 2);
        const double C370 = 4. * C367 * xc_math::exp(-C368) * C81 * C57 * C369;
        const double C371 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C372 = xc_math::exp(-C371) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C59, C52 - 1);
        const double C373 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C374 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C375 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C373 * C374;
        const double C376 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C377 = 4. * (C375 + xc_math::pow(C376, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C378 =
            C372 * C377 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C379 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C380 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C379, 2);
        const double C381 =
            C365 / (2. * (xc_math::pow(2., C49) - 1.)) - (C370 - C378) / xc_math::pow(4. * C380, 2);
        const double C382 = ((C360 * C86 + C361) + C96 * C47 * C362 / C363) + C47 * C381 * C92;
        const double C383 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C384 = xc_math::exp(-C383) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C60, C52 - 1);
        const double C385 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C386 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C387 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C385 * C386;
        const double C388 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C389 = 4. * (C387 + xc_math::pow(C388, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C390 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C391 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C390, 2);
        const double C392 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(4. * C391, 2);
        const double C393 = C382 + C93 * C47 * C384 * C389 / (4. * C392);
        const double C394 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C395 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C396 =
            xc_math::exp(-C395) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C397 = C81 * C396 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C398 = C113 * C47 * (xc_math::exp(-C394) + C397) * C57 *
                            xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C399 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C400 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C399, 2);
        const double C401 = ((C281 + C305 * C93) + C333) * C86 + (C393 - C398 / (4. * C400)) * C92;
        const double C402 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C403 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C404 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C405 = C57 * C81 * xc_math::exp(-C403) * C404 * xc_math::pow(C47, 7. / 3.) *
                            C52 * xc_math::pow(C60, C52 - 1);
        const double C406 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C407 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C408 = 7. * xc_math::pow(C47, 4. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C409 =
            xc_math::exp(-C407) * C81 * C57 * C408 /
            (12. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C410 = xc_math::pow(C402, 2) * C47 * (C405 / (4. * C406) - C409);
        const double C411 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C412 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C413 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C414 = C411 * C57 * C81 * xc_math::exp(-C412) * C413 /
                            (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C415 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C416 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C417 = C414 - xc_math::exp(-C415) * C81 * C57 * C416 / 3.;
        const double C418 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C419 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C420 =
            C47 * C417 * C418 * C419 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C421 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C422 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C423 =
            C422 * C51 * xc_math::pow(C60, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C424 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C425 = xc_math::exp(-C424) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C60, C52 - 1);
        const double C426 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C427 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C426, 2);
        const double C428 = (C410 - C420) / xc_math::pow(C421, 4) + (C423 - C425 / (4. * C427));
        const double C429 =
            C111 * C47 * C51 * xc_math::pow(C60, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C430 = C51 * xc_math::pow(C60, C51 - 1) * 0.0843 *
                            (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C431 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C432 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C433 = xc_math::exp(-C432) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C59, C52 - 1);
        const double C434 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C435 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C436 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C434 * C435;
        const double C437 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C438 = 4. * (C436 + xc_math::pow(C437, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C439 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C440 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C439, 2);
        const double C441 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(4. * C440, 2);
        const double C442 =
            ((C428 * C86 + C429) + C96 * C47 * C430 / C431) + C92 * C47 * C433 * C438 / (4. * C441);
        const double C443 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C444 = C443 * C51 * (C51 - 1) * xc_math::pow(C60, C51 - 2);
        const double C445 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C446 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C445, 2);
        const double C447 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C448 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C60, C52 - 2);
        const double C449 = 4. * C446 * xc_math::exp(-C447) * C81 * C57 * C448;
        const double C450 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C451 = xc_math::exp(-C450) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C60, C52 - 1);
        const double C452 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C453 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C454 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C452 * C453;
        const double C455 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C456 = 4. * (C454 + xc_math::pow(C455, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C457 =
            C451 * C456 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C458 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C459 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C458, 2);
        const double C460 =
            C444 / (2. * (xc_math::pow(2., C49) - 1.)) - (C449 - C457) / xc_math::pow(4. * C459, 2);
        const double C461 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C462 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C463 =
            xc_math::exp(-C462) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C464 = C81 * C463 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C465 = C113 * C47 * (xc_math::exp(-C461) + C464) * C57 *
                            xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C466 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C467 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C466, 2);
        const double C468 = (C442 + C47 * C460 * C93) - C465 / (4. * C467);
        const double C469 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C470 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C471 = 0.00081290825 * xc_math::sqrt(C57) * 7. * xc_math::pow(C47, 1. / 6.);
        const double C472 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C473 =
            xc_math::exp(-C472) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C474 = xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.) * C473;
        const double C475 =
            0.00081290825 * C474 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C476 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C477 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C478 = C81 * (xc_math::exp(-C470) * C471 + C475) + xc_math::exp(-C476) * C477;
        const double C479 = xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * C469 * C57 * C478;
        const double C480 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C481 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C482 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C483 =
            C480 * C57 * C81 * xc_math::exp(-C481) * C482 * 12. * C81 * xc_math::pow(C47, 14. / 6.);
        const double C484 = (6. * C479 - C483) /
                            xc_math::pow(6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2), 2);
        const double C485 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C486 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C487 =
            xc_math::exp(-C486) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C488 = C81 * C487 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C489 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C490 = C484 - (xc_math::exp(-C485) + C488) * C57 * C489 / 3.;
        const double C491 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C492 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C493 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C494 =
            xc_math::exp(-C493) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C495 = C81 * C494 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C496 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C497 =
            C47 * C490 / xc_math::pow(C491, 2) + (xc_math::exp(-C492) + C495) * C57 / C496;
        const double C498 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C499 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C500 =
            xc_math::exp(-C499) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C501 = C81 * C500 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C502 = (xc_math::exp(-C498) + C501) * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C59, C52 - 1);
        const double C503 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C504 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C503, 2);
        const double C505 = C497 * C86 - C92 * C47 * C502 / (4. * C504);
        const double C506 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C507 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C508 =
            xc_math::exp(-C507) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C509 = C81 * C508 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C510 = (xc_math::exp(-C506) + C509) * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C60, C52 - 1);
        const double C511 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C512 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C511, 2);
        const double C513 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C514 =
            xc_math::exp(-C513) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C515 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C516 =
            xc_math::exp(-C515) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C517 = 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C516;
        const double C518 = C81 * C517 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C519 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C520 =
            xc_math::exp(-C519) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C521 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C522 =
            xc_math::exp(-C521) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C523 = C81 * C522 * 2 * C81 * xc_math::pow(C47, 14. / 6.);
        const double C524 =
            xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * (C518 + C520) - C523;
        const double C525 = C514 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) +
                            C524 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 4);
        const double C526 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C527 =
            (C505 - C93 * C47 * C510 / (4. * C512)) + C113 * C47 * C525 * C57 / C526;
        const double C528 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) /
                            (2. * (xc_math::pow(2., C49) - 1.));
        const double C529 =
            C92 * C47 * C51 * xc_math::pow(C59, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C530 =
            C93 * C47 * C51 * xc_math::pow(C60, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C531 =
            ((C401 + C468 * C93) + C527 * C113) + (((C528 - 1) * C86 + C529) + C530) * C111;
        const double C532 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) * 0.0843 *
                            (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C533 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C534 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C535 =
            C47 * -0.11785983 * ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.);
        const double C536 =
            C534 * C96 * C535 / (xc_math::sqrt(C63) * xc_math::pow(2 * xc_math::sqrt(C63), 2));
        const double C537 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) * 0.0843 *
                            (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C538 = (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611) *
                            ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C539 = C96 * C47 * C537 * 2 * C538 * 2. * (xc_math::pow(2., C49) - 1.);
        const double C540 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C541 = C86 * C532 / C533 + (C536 - C539) / xc_math::pow(C540, 2);
        const double C542 = C51 * xc_math::pow(C59, C51 - 1) * 0.0843 *
                            (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C543 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C544 = C51 * xc_math::pow(C60, C51 - 1) * 0.0843 *
                            (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C545 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C546 = (C541 + C92 * C47 * C542 / C543) + C93 * C47 * C544 / C545;
        const double C547 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) /
                            (2. * (xc_math::pow(2., C49) - 1.));
        const double C548 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) * 0.0843 *
                            (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C549 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C550 =
            ((C531 + C546 * C96) + C47 * (C547 - 1) * C196) + C181 * C47 * C548 / C549;
        const double C551 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C552 =
            C551 * C51 * xc_math::pow(C59, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C553 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C554 = xc_math::exp(-C553) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C59, C52 - 1);
        const double C555 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C556 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C555, 2);
        const double C557 = C550 + C47 * (C552 - C554 / (4. * C556)) * C177;
        const double C558 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C559 =
            C558 * C51 * xc_math::pow(C60, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C560 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C561 = xc_math::exp(-C560) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C60, C52 - 1);
        const double C562 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C563 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C562, 2);
        const double C564 = C557 + C47 * (C559 - C561 / (4. * C563)) * C178;
        const double C565 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C566 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C567 =
            xc_math::exp(-C566) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C568 = C81 * C567 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C569 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C570 = C198 * C47 * (xc_math::exp(-C565) + C568) * C57 / C569;
        matrix.upper[0] = C564 + C570;

        const double C114 = 1;
        const double C115 = -1;
        const double C116 = 0.9999999999999999 * C115 + 0.;
        const double C117 = Pi * C114;
        const double C118 = 4. * C117;
        const double C119 = C116 / C47 - C114 * C53 / xc_math::pow(C47, 2);
        const double C120 = C119;
        const double C121 = -C119;
        const double C122 = -0.22167 * C118 / xc_math::pow(C56, 2);
        const double C123 = -3. * C118 / xc_math::pow(C56, 2);
        const double C124 = C49 * xc_math::pow(C62, C49 - 1) * C123;
        const double C125 = C50 * xc_math::pow(C62, C50 - 1) * C123;
        const double C126 = 0.7389e-5 * C125 + 0.;
        const double C127 = 0.023266 * C124;
        const double C128 = 0.3334 * C124;
        const double C129 = 0.472 * C125;
        const double C130 = 8.723 * C124;
        const double C131 = 1.0529 * C124 / (2 * xc_math::sqrt(C63));
        const double C132 = C127 + C126;
        const double C133 = C130 + C129;
        const double C134 = C131 + C128;
        const double C135 = C132;
        const double C136 = C133 + C122;
        const double C137 = C134;
        const double C138 = C136;
        const double C139 = -0.1423 * C137 / xc_math::pow(C77, 2);
        const double C140 = C135 / C78 - C138 * C75 / xc_math::pow(C78, 2);
        const double C141 = C140;
        const double C571 = 0.;
        const double C572 = (C571 / C47 + ((-C88) / xc_math::pow(C47, 2) -
                                           (-C86 * C53 * 2 * C47) / xc_math::pow(C47, 4)) *
                                              C114) -
                            C116 * C86 / xc_math::pow(C47, 2);
        const double C573 = C572;
        const double C574 = -C572;
        const double C575 = (-C118 * -0.22167 * C90 * 2 * C56) / xc_math::pow(C56, 4);
        const double C576 = (-C118 * -3. * C90 * 2 * C56) / xc_math::pow(C56, 4);
        const double C577 = C49 * (C49 - 1) * xc_math::pow(C62, C49 - 2) * C95 * C123 +
                            C49 * xc_math::pow(C62, C49 - 1) * C576;
        const double C578 = C50 * (C50 - 1) * xc_math::pow(C62, C50 - 2) * C95 * C123 +
                            C50 * xc_math::pow(C62, C50 - 1) * C576;
        const double C579 = 0.7389e-5 * C578 + 0.;
        const double C580 = 0.023266 * C577;
        const double C581 = 0.3334 * C577;
        const double C582 = 0.472 * C578;
        const double C583 = 8.723 * C577;
        const double C584 =
            1.0529 * C577 / (2 * xc_math::sqrt(C63)) -
            C124 * 1.0529 * C96 / (xc_math::sqrt(C63) * xc_math::pow(2 * xc_math::sqrt(C63), 2));
        const double C585 = C580 + C579;
        const double C586 = C583 + C582;
        const double C587 = C584 + C581;
        const double C588 = C585;
        const double C589 = C586 + C575;
        const double C590 = C587;
        const double C591 = C589;
        const double C592 = -0.1423 * C590 / xc_math::pow(C77, 2) -
                            C137 * -0.1423 * C109 * 2 * C77 / xc_math::pow(C77, 4);
        const double C593 = ((C588 / C78 + ((-C107) / xc_math::pow(C78, 2) -
                                            (-C110 * C75 * 2 * C78) / xc_math::pow(C78, 4)) *
                                               C138) -
                             C591 * C75 / xc_math::pow(C78, 2)) -
                            C135 * C110 / xc_math::pow(C78, 2);
        const double C594 = C593;
        const double C595 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C596 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C597 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C598 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, -5. / 6.);
        const double C599 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C600 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C601 =
            xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.) * xc_math::exp(-C599) * C600;
        const double C602 =
            0.00081290825 * C601 / (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C603 = C57 * C81 * (xc_math::exp(-C597) * C598 / 6. + C602);
        const double C604 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C605 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C606 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C607 = C57 * C81 * xc_math::exp(-C604) * C605 * C606 / 3.;
        const double C608 =
            xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * (C596 * C603 + C607);
        const double C609 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C610 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C611 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C612 =
            xc_math::pow(C47, 7. / 6.) * C81 * 2 * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C613 = C609 * C57 * C81 * xc_math::exp(-C610) * C611 * 6. * C612;
        const double C614 = (6. * C608 - C613 / 6.) /
                            xc_math::pow(6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2), 2);
        const double C615 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C616 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            28. * xc_math::pow(C47, 1. / 3.);
        const double C617 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C618 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C619 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C620 = C617 * C57 * C81 * xc_math::exp(-C618) * C619 /
                            (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C621 = xc_math::exp(-C615) * C81 * C57 * C616 / 3. + C620;
        const double C622 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C623 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C624 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C625 = C622 * C57 * C81 * xc_math::exp(-C623) * C624 /
                            (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C626 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C627 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C628 = C625 - xc_math::exp(-C626) * C81 * C57 * C627 / 3.;
        const double C629 = xc_math::pow(C595, 2) * (C47 * (C614 - C621 / 3.) + C628);
        const double C630 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C631 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C632 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C633 = C630 * C57 * C81 * xc_math::exp(-C631) * C632 /
                            (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C634 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C635 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C636 = C633 - xc_math::exp(-C634) * C81 * C57 * C635 / 3.;
        const double C637 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C638 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C639 = C629 - C47 * C636 * C637 * 2 * C638 / 3.;
        const double C640 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C641 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C642 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C643 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C644 = C641 * C57 * C81 * xc_math::exp(-C642) * C643 /
                            (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C645 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C646 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C647 = C644 - xc_math::exp(-C645) * C81 * C57 * C646 / 3.;
        const double C648 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C649 = (C639 / xc_math::pow(C640, 4) + C647 / xc_math::pow(C648, 2)) * C86;
        const double C650 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) /
                            (2. * (xc_math::pow(2., C49) - 1.));
        const double C651 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) * 0.0843 *
                            (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C652 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C653 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C654 =
            C653 * C51 * xc_math::pow(C59, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C655 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C656 = xc_math::exp(-C655) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C59, C52 - 1);
        const double C657 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C658 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C657, 2);
        const double C659 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C660 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C659, 2);
        const double C661 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C662 = C52 * xc_math::pow(C59, C52 - 1) * 7. * xc_math::pow(C47, 4. / 3.);
        const double C663 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C664 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C665 = xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1) * C57 *
                            C81 * xc_math::exp(-C663) * C664;
        const double C666 = C665 / (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C667 = xc_math::exp(-C661) * C81 * C57 * C662 / 3. + C666;
        const double C668 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C669 = xc_math::exp(-C668) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C59, C52 - 1);
        const double C670 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C671 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C672 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C670 * 2 * C671;
        const double C673 = 4. * C660 * C667 - C669 * 4. * C672 / 3.;
        const double C674 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C675 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C674, 2);
        const double C676 = (C654 - C656 / (4. * C658)) - C47 * C673 / xc_math::pow(4. * C675, 2);
        const double C677 = ((C649 + (C650 - 1) * C111) + C96 * C651 / C652) + C676 * C92;
        const double C678 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C679 =
            C678 * C51 * xc_math::pow(C60, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C680 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C681 = xc_math::exp(-C680) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C60, C52 - 1);
        const double C682 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C683 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C682, 2);
        const double C684 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C685 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C684, 2);
        const double C686 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C687 = C52 * xc_math::pow(C60, C52 - 1) * 7. * xc_math::pow(C47, 4. / 3.);
        const double C688 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C689 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C690 = xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1) * C57 *
                            C81 * xc_math::exp(-C688) * C689;
        const double C691 = C690 / (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C692 = xc_math::exp(-C686) * C81 * C57 * C687 / 3. + C691;
        const double C693 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C694 = xc_math::exp(-C693) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C60, C52 - 1);
        const double C695 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C696 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C697 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C695 * 2 * C696;
        const double C698 = 4. * C685 * C692 - C694 * 4. * C697 / 3.;
        const double C699 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C700 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C699, 2);
        const double C701 = (C679 - C681 / (4. * C683)) - C47 * C698 / xc_math::pow(4. * C700, 2);
        const double C702 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C703 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C704 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C705 =
            xc_math::exp(-C703) * C704 / (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C706 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C707 = 0.00081290825 * xc_math::sqrt(C57) * 7. * xc_math::pow(C47, 1. / 6.);
        const double C708 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C709 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C710 =
            xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * xc_math::exp(-C708) * C709;
        const double C711 =
            0.00081290825 * C710 / (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C712 = xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * C81 *
                            (xc_math::exp(-C706) * C707 / 6. + C711);
        const double C713 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C714 =
            xc_math::exp(-C713) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C715 =
            xc_math::pow(C47, 7. / 6.) * C81 * 2 * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C716 =
            (C712 - C81 * C714 * C715 / 6.) / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 4);
        const double C717 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C718 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C719 =
            xc_math::exp(-C718) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C720 = C81 * C719 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C721 = C47 * (C705 + C716) * C57 + (xc_math::exp(-C717) + C720) * C57;
        const double C722 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C723 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C724 =
            xc_math::exp(-C723) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C725 = C81 * C724 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C726 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C727 = C113 * C47 * (xc_math::exp(-C722) + C725) * C57 * C726;
        const double C728 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C729 = (C702 * C113 * C721 - C727 / 3.) / xc_math::pow(C728, 2);
        const double C730 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C731 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C732 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C733 = C57 * C81 * xc_math::exp(-C731) * C732 * xc_math::pow(C47, 7. / 3.) *
                            C52 * xc_math::pow(C59, C52 - 1);
        const double C734 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C735 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C736 = 7. * xc_math::pow(C47, 4. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C737 =
            xc_math::exp(-C735) * C81 * C57 * C736 /
            (12. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C738 = xc_math::pow(C730, 2) * C47 * (C733 / (4. * C734) - C737);
        const double C739 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C740 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C741 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C742 = C739 * C57 * C81 * xc_math::exp(-C740) * C741 /
                            (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C743 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C744 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C745 = C742 - xc_math::exp(-C743) * C81 * C57 * C744 / 3.;
        const double C746 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C747 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C748 =
            C47 * C745 * C746 * C747 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C749 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C750 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C751 =
            C750 * C51 * xc_math::pow(C59, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C752 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C753 = xc_math::exp(-C752) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C59, C52 - 1);
        const double C754 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C755 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C754, 2);
        const double C756 = (C738 - C748) / xc_math::pow(C749, 4) + (C751 - C753 / (4. * C755));
        const double C757 =
            C111 * C47 * C51 * xc_math::pow(C59, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C758 = C51 * xc_math::pow(C59, C51 - 1) * 0.0843 *
                            (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C759 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C760 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C761 = C760 * C51 * (C51 - 1) * xc_math::pow(C59, C51 - 2);
        const double C762 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C763 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C762, 2);
        const double C764 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C765 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C59, C52 - 2);
        const double C766 = 4. * C763 * xc_math::exp(-C764) * C81 * C57 * C765;
        const double C767 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C768 = xc_math::exp(-C767) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C59, C52 - 1);
        const double C769 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C770 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C771 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C769 * C770;
        const double C772 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C773 = 4. * (C771 + xc_math::pow(C772, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C774 =
            C768 * C773 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C775 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C776 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C775, 2);
        const double C777 =
            C761 / (2. * (xc_math::pow(2., C49) - 1.)) - (C766 - C774) / xc_math::pow(4. * C776, 2);
        const double C778 = ((C756 * C86 + C757) + C96 * C47 * C758 / C759) + C47 * C777 * C92;
        const double C779 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C780 = xc_math::exp(-C779) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C60, C52 - 1);
        const double C781 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C782 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C783 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C781 * C782;
        const double C784 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C785 = 4. * (C783 + xc_math::pow(C784, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C786 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C787 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C786, 2);
        const double C788 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(4. * C787, 2);
        const double C789 = C778 + C93 * C47 * C780 * C785 / (4. * C788);
        const double C790 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C791 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C792 =
            xc_math::exp(-C791) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C793 = C81 * C792 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C794 = C113 * C47 * (xc_math::exp(-C790) + C793) * C57 *
                            xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C795 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C796 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C795, 2);
        const double C797 =
            ((C677 + C701 * C93) + C729) * C114 + (C789 - C794 / (4. * C796)) * C120;
        const double C798 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C799 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C800 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C801 = C57 * C81 * xc_math::exp(-C799) * C800 * xc_math::pow(C47, 7. / 3.) *
                            C52 * xc_math::pow(C60, C52 - 1);
        const double C802 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C803 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C804 = 7. * xc_math::pow(C47, 4. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C805 =
            xc_math::exp(-C803) * C81 * C57 * C804 /
            (12. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C806 = xc_math::pow(C798, 2) * C47 * (C801 / (4. * C802) - C805);
        const double C807 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C808 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C809 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C810 = C807 * C57 * C81 * xc_math::exp(-C808) * C809 /
                            (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C811 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C812 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C813 = C810 - xc_math::exp(-C811) * C81 * C57 * C812 / 3.;
        const double C814 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C815 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C816 =
            C47 * C813 * C814 * C815 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C817 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C818 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C819 =
            C818 * C51 * xc_math::pow(C60, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C820 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C821 = xc_math::exp(-C820) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C60, C52 - 1);
        const double C822 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C823 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C822, 2);
        const double C824 = (C806 - C816) / xc_math::pow(C817, 4) + (C819 - C821 / (4. * C823));
        const double C825 =
            C111 * C47 * C51 * xc_math::pow(C60, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C826 = C51 * xc_math::pow(C60, C51 - 1) * 0.0843 *
                            (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C827 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C828 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C829 = xc_math::exp(-C828) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C59, C52 - 1);
        const double C830 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C831 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C832 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C830 * C831;
        const double C833 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C834 = 4. * (C832 + xc_math::pow(C833, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C835 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C836 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C835, 2);
        const double C837 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(4. * C836, 2);
        const double C838 =
            ((C824 * C86 + C825) + C96 * C47 * C826 / C827) + C92 * C47 * C829 * C834 / (4. * C837);
        const double C839 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C840 = C839 * C51 * (C51 - 1) * xc_math::pow(C60, C51 - 2);
        const double C841 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C842 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C841, 2);
        const double C843 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C844 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C60, C52 - 2);
        const double C845 = 4. * C842 * xc_math::exp(-C843) * C81 * C57 * C844;
        const double C846 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C847 = xc_math::exp(-C846) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C60, C52 - 1);
        const double C848 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C849 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C850 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C848 * C849;
        const double C851 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C852 = 4. * (C850 + xc_math::pow(C851, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C853 =
            C847 * C852 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C854 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C855 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C854, 2);
        const double C856 =
            C840 / (2. * (xc_math::pow(2., C49) - 1.)) - (C845 - C853) / xc_math::pow(4. * C855, 2);
        const double C857 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C858 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C859 =
            xc_math::exp(-C858) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C860 = C81 * C859 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C861 = C113 * C47 * (xc_math::exp(-C857) + C860) * C57 *
                            xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C862 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C863 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C862, 2);
        const double C864 = (C838 + C47 * C856 * C93) - C861 / (4. * C863);
        const double C865 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C866 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C867 = 0.00081290825 * xc_math::sqrt(C57) * 7. * xc_math::pow(C47, 1. / 6.);
        const double C868 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C869 =
            xc_math::exp(-C868) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C870 = xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.) * C869;
        const double C871 =
            0.00081290825 * C870 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C872 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C873 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C874 = C81 * (xc_math::exp(-C866) * C867 + C871) + xc_math::exp(-C872) * C873;
        const double C875 = xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * C865 * C57 * C874;
        const double C876 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C877 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C878 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C879 =
            C876 * C57 * C81 * xc_math::exp(-C877) * C878 * 12. * C81 * xc_math::pow(C47, 14. / 6.);
        const double C880 = (6. * C875 - C879) /
                            xc_math::pow(6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2), 2);
        const double C881 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C882 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C883 =
            xc_math::exp(-C882) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C884 = C81 * C883 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C885 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            7. * xc_math::pow(C47, 4. / 3.);
        const double C886 = C880 - (xc_math::exp(-C881) + C884) * C57 * C885 / 3.;
        const double C887 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C888 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C889 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C890 =
            xc_math::exp(-C889) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C891 = C81 * C890 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C892 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C893 =
            C47 * C886 / xc_math::pow(C887, 2) + (xc_math::exp(-C888) + C891) * C57 / C892;
        const double C894 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C895 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C896 =
            xc_math::exp(-C895) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C897 = C81 * C896 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C898 = (xc_math::exp(-C894) + C897) * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C59, C52 - 1);
        const double C899 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C900 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C899, 2);
        const double C901 = C893 * C86 - C92 * C47 * C898 / (4. * C900);
        const double C902 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C903 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C904 =
            xc_math::exp(-C903) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C905 = C81 * C904 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C906 = (xc_math::exp(-C902) + C905) * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C60, C52 - 1);
        const double C907 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C908 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C907, 2);
        const double C909 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C910 =
            xc_math::exp(-C909) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C911 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C912 =
            xc_math::exp(-C911) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C913 = 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C912;
        const double C914 = C81 * C913 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C915 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C916 =
            xc_math::exp(-C915) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C917 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C918 =
            xc_math::exp(-C917) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C919 = C81 * C918 * 2 * C81 * xc_math::pow(C47, 14. / 6.);
        const double C920 =
            xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * (C914 + C916) - C919;
        const double C921 = C910 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) +
                            C920 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 4);
        const double C922 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C923 =
            (C901 - C93 * C47 * C906 / (4. * C908)) + C113 * C47 * C921 * C57 / C922;
        const double C924 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) /
                            (2. * (xc_math::pow(2., C49) - 1.));
        const double C925 =
            C92 * C47 * C51 * xc_math::pow(C59, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C926 =
            C93 * C47 * C51 * xc_math::pow(C60, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C927 =
            ((C797 + C864 * C121) + C923 * C141) + (((C924 - 1) * C86 + C925) + C926) * C139;
        const double C928 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) * 0.0843 *
                            (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C929 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C930 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C931 =
            C47 * -0.11785983 * ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.);
        const double C932 =
            C930 * C96 * C931 / (xc_math::sqrt(C63) * xc_math::pow(2 * xc_math::sqrt(C63), 2));
        const double C933 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) * 0.0843 *
                            (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C934 = (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611) *
                            ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C935 = C96 * C47 * C933 * 2 * C934 * 2. * (xc_math::pow(2., C49) - 1.);
        const double C936 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C937 = C86 * C928 / C929 + (C932 - C935) / xc_math::pow(C936, 2);
        const double C938 = C51 * xc_math::pow(C59, C51 - 1) * 0.0843 *
                            (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C939 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C940 = C51 * xc_math::pow(C60, C51 - 1) * 0.0843 *
                            (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C941 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C942 = (C937 + C92 * C47 * C938 / C939) + C93 * C47 * C940 / C941;
        const double C943 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) /
                            (2. * (xc_math::pow(2., C49) - 1.));
        const double C944 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) * 0.0843 *
                            (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C945 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                            2. * (xc_math::pow(2., C49) - 1.);
        const double C946 =
            ((C927 + C942 * C124) + C47 * (C943 - 1) * C592) + C577 * C47 * C944 / C945;
        const double C947 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C948 =
            C947 * C51 * xc_math::pow(C59, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C949 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C950 = xc_math::exp(-C949) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C59, C52 - 1);
        const double C951 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C952 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C951, 2);
        const double C953 = C946 + C47 * (C948 - C950 / (4. * C952)) * C573;
        const double C954 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C955 =
            C954 * C51 * xc_math::pow(C60, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C956 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C957 = xc_math::exp(-C956) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                            xc_math::pow(C60, C52 - 1);
        const double C958 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C959 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                            xc_math::pow(C958, 2);
        const double C960 = C953 + C47 * (C955 - C957 / (4. * C959)) * C574;
        const double C961 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C962 = 0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C963 =
            xc_math::exp(-C962) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C964 = C81 * C963 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C965 = xc_math::pow(C47, 7. / 3.) *
                            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C966 = C594 * C47 * (xc_math::exp(-C961) + C964) * C57 / C965;
        matrix.upper[1] = C960 + C966;

        const double C967 = -24. * Pi;
        const double C968 = 0.88668 * Pi;
        const double C969 = 2. * sigmaAb;
        const double C970 = 12. * Pi;
        const double C971 = rhoA + rhoB;
        const double C972 = rhoA - rhoB;
        const double C973 = -2. / 3.;
        const double C974 = -1. / 3.;
        const double C975 = 1. / 3.;
        const double C976 = 2. / 3.;
        const double C977 = 4. / 3.;
        const double C978 = 5. / 3.;
        const double C979 = 7. / 6.;
        const double C980 = 0.9999999999999999 * C971;
        const double C981 = 0.9999999999999999 * C972;
        const double C982 = Pi * C971;
        const double C983 = sigmaAa + C969;
        const double C984 = xc_math::pow(C971, C977);
        const double C985 = xc_math::pow(C971, C979);
        const double C986 = 4. * C982;
        const double C987 = C983 + sigmaBb;
        const double C988 = C980 - C981;
        const double C989 = C981 / C971;
        const double C990 = C989 + 1.;
        const double C991 = 1. - C989;
        const double C992 = 0.22167 / C986;
        const double C993 = 3. / C986;
        const double C994 = xc_math::sqrt(C987);
        const double C995 = xc_math::pow(C986, 2);
        const double C996 = 0.00081290825 * C994;
        const double C997 = 3. * C995;
        const double C998 = C968 / C995;
        const double C999 = xc_math::pow(C990, C978);
        const double C1000 = xc_math::pow(C991, C978);
        const double C1001 = xc_math::pow(C993, C973);
        const double C1002 = xc_math::pow(C993, C974);
        const double C1003 = xc_math::pow(C993, C975);
        const double C1004 = xc_math::pow(C993, C976);
        const double C1005 = 7.389e-6 * C1004;
        const double C1006 = 0.023266 * C1003;
        const double C1007 = 0.472 * C1004;
        const double C1008 = 8.723 * C1003;
        const double C1009 = C1001 * C970;
        const double C1010 = C1002 * C967;
        const double C1011 = C999 + C1000;
        const double C1012 = -8.723 * C1009;
        const double C1013 = -0.023266 * C1009;
        const double C1014 = 7.389e-6 * C1010;
        const double C1015 = 0.472 * C1010;
        const double C1016 = C1006 + C1005;
        const double C1017 = C1008 + C1007;
        const double C1018 = C1011 / 2.;
        const double C1019 = C1012 + C1015;
        const double C1020 = C1013 + C1014;
        const double C1021 = C1016 + 0.002568;
        const double C1022 = C1017 + C992;
        const double C1023 = xc_math::sqrt(C1018);
        const double C1024 = C984 * C1023;
        const double C1025 = C1022 + 1.;
        const double C1026 = C1019 / C997;
        const double C1027 = C1025 * C1020;
        const double C1028 = C1026 - C998;
        const double C1029 = C1021 / C1025;
        const double C1030 = xc_math::pow(C1025, 2);
        const double C1031 = C1021 * C1028;
        const double C1032 = C1029 + 0.001667;
        const double C1033 = C1027 / C997;
        const double C1034 = C1032 * C985;
        const double C1035 = C1033 - C1031;
        const double C1036 = C996 / C1034;
        const double C1037 = -C1036;
        const double C1038 = xc_math::exp(C1037);
        matrix.upper[2] =
            C1038 * (1. - C996 / (2. * C1034)) *
                (C1024 * C1035 / C1030 - C1032 * (C984 *
                                                      (xc_math::pow(C990, C976) * 5. * C988 +
                                                       xc_math::pow(C991, C976) * -5. * C988) /
                                                      (6. * xc_math::pow(C971, 2) * 2 * C1023) +
                                                  C1023 * 4. * xc_math::pow(C971, C975) / 3.)) /
                xc_math::pow(C1024, 2) +
            C1032 * 0.00081290825 *
                (C1032 * 7. * xc_math::pow(C971, 1. / 6.) / 6. + C985 * C1035 / C1030) *
                (3. - C1036) * C1038 * C994 / (2. * xc_math::pow(C1034, 2) * C1024);

        const double C1039 = -24. * Pi;
        const double C1040 = 0.88668 * Pi;
        const double C1041 = 2. * sigmaAb;
        const double C1042 = 12. * Pi;
        const double C1043 = rhoA + rhoB;
        const double C1044 = rhoA - rhoB;
        const double C1045 = -2. / 3.;
        const double C1046 = -1. / 3.;
        const double C1047 = 1. / 3.;
        const double C1048 = 2. / 3.;
        const double C1049 = 4. / 3.;
        const double C1050 = 5. / 3.;
        const double C1051 = 7. / 6.;
        const double C1052 = 0.9999999999999999 * C1043;
        const double C1053 = 0.9999999999999999 * C1044;
        const double C1054 = Pi * C1043;
        const double C1055 = sigmaAa + C1041;
        const double C1056 = xc_math::pow(C1043, C1049);
        const double C1057 = xc_math::pow(C1043, C1051);
        const double C1058 = 4. * C1054;
        const double C1059 = C1055 + sigmaBb;
        const double C1060 = C1052 - C1053;
        const double C1061 = C1053 / C1043;
        const double C1062 = C1061 + 1.;
        const double C1063 = 1. - C1061;
        const double C1064 = 0.22167 / C1058;
        const double C1065 = 3. / C1058;
        const double C1066 = xc_math::sqrt(C1059);
        const double C1067 = xc_math::pow(C1058, 2);
        const double C1068 = 0.00081290825 * C1066;
        const double C1069 = 3. * C1067;
        const double C1070 = C1040 / C1067;
        const double C1071 = xc_math::pow(C1062, C1050);
        const double C1072 = xc_math::pow(C1063, C1050);
        const double C1073 = xc_math::pow(C1065, C1045);
        const double C1074 = xc_math::pow(C1065, C1046);
        const double C1075 = xc_math::pow(C1065, C1047);
        const double C1076 = xc_math::pow(C1065, C1048);
        const double C1077 = 7.389e-6 * C1076;
        const double C1078 = 0.023266 * C1075;
        const double C1079 = 0.472 * C1076;
        const double C1080 = 8.723 * C1075;
        const double C1081 = C1073 * C1042;
        const double C1082 = C1074 * C1039;
        const double C1083 = C1071 + C1072;
        const double C1084 = -8.723 * C1081;
        const double C1085 = -0.023266 * C1081;
        const double C1086 = 7.389e-6 * C1082;
        const double C1087 = 0.472 * C1082;
        const double C1088 = C1078 + C1077;
        const double C1089 = C1080 + C1079;
        const double C1090 = C1083 / 2.;
        const double C1091 = C1084 + C1087;
        const double C1092 = C1085 + C1086;
        const double C1093 = C1088 + 0.002568;
        const double C1094 = C1089 + C1064;
        const double C1095 = xc_math::sqrt(C1090);
        const double C1096 = C1056 * C1095;
        const double C1097 = C1094 + 1.;
        const double C1098 = C1091 / C1069;
        const double C1099 = C1097 * C1092;
        const double C1100 = C1098 - C1070;
        const double C1101 = C1093 / C1097;
        const double C1102 = xc_math::pow(C1097, 2);
        const double C1103 = C1093 * C1100;
        const double C1104 = C1101 + 0.001667;
        const double C1105 = C1099 / C1069;
        const double C1106 = C1104 * C1057;
        const double C1107 = C1105 - C1103;
        const double C1108 = C1068 / C1106;
        const double C1109 = -C1108;
        const double C1110 = xc_math::exp(C1109);
        matrix.upper[3] =
            2. *
            (C1110 * (1. - C1068 / (2. * C1106)) *
                 (C1096 * C1107 / C1102 - C1104 * (C1056 *
                                                       (xc_math::pow(C1062, C1048) * 5. * C1060 +
                                                        xc_math::pow(C1063, C1048) * -5. * C1060) /
                                                       (6. * xc_math::pow(C1043, 2) * 2 * C1095) +
                                                   C1095 * 4. * xc_math::pow(C1043, C1047) / 3.)) /
                 xc_math::pow(C1096, 2) +
             C1104 * 0.00081290825 *
                 (C1104 * 7. * xc_math::pow(C1043, 1. / 6.) / 6. + C1057 * C1107 / C1102) *
                 (3. - C1108) * C1110 * C1066 / (2. * xc_math::pow(C1106, 2) * C1096));

        const double C1111 = -24. * Pi;
        const double C1112 = 0.88668 * Pi;
        const double C1113 = 2. * sigmaAb;
        const double C1114 = 12. * Pi;
        const double C1115 = rhoA + rhoB;
        const double C1116 = rhoA - rhoB;
        const double C1117 = -2. / 3.;
        const double C1118 = -1. / 3.;
        const double C1119 = 1. / 3.;
        const double C1120 = 2. / 3.;
        const double C1121 = 4. / 3.;
        const double C1122 = 5. / 3.;
        const double C1123 = 7. / 6.;
        const double C1124 = 0.9999999999999999 * C1115;
        const double C1125 = 0.9999999999999999 * C1116;
        const double C1126 = Pi * C1115;
        const double C1127 = sigmaAa + C1113;
        const double C1128 = xc_math::pow(C1115, C1121);
        const double C1129 = xc_math::pow(C1115, C1123);
        const double C1130 = 4. * C1126;
        const double C1131 = C1127 + sigmaBb;
        const double C1132 = C1124 - C1125;
        const double C1133 = C1125 / C1115;
        const double C1134 = C1133 + 1.;
        const double C1135 = 1. - C1133;
        const double C1136 = 0.22167 / C1130;
        const double C1137 = 3. / C1130;
        const double C1138 = xc_math::sqrt(C1131);
        const double C1139 = xc_math::pow(C1130, 2);
        const double C1140 = 0.00081290825 * C1138;
        const double C1141 = 3. * C1139;
        const double C1142 = C1112 / C1139;
        const double C1143 = xc_math::pow(C1134, C1122);
        const double C1144 = xc_math::pow(C1135, C1122);
        const double C1145 = xc_math::pow(C1137, C1117);
        const double C1146 = xc_math::pow(C1137, C1118);
        const double C1147 = xc_math::pow(C1137, C1119);
        const double C1148 = xc_math::pow(C1137, C1120);
        const double C1149 = 7.389e-6 * C1148;
        const double C1150 = 0.023266 * C1147;
        const double C1151 = 0.472 * C1148;
        const double C1152 = 8.723 * C1147;
        const double C1153 = C1145 * C1114;
        const double C1154 = C1146 * C1111;
        const double C1155 = C1143 + C1144;
        const double C1156 = -8.723 * C1153;
        const double C1157 = -0.023266 * C1153;
        const double C1158 = 7.389e-6 * C1154;
        const double C1159 = 0.472 * C1154;
        const double C1160 = C1150 + C1149;
        const double C1161 = C1152 + C1151;
        const double C1162 = C1155 / 2.;
        const double C1163 = C1156 + C1159;
        const double C1164 = C1157 + C1158;
        const double C1165 = C1160 + 0.002568;
        const double C1166 = C1161 + C1136;
        const double C1167 = xc_math::sqrt(C1162);
        const double C1168 = C1128 * C1167;
        const double C1169 = C1166 + 1.;
        const double C1170 = C1163 / C1141;
        const double C1171 = C1169 * C1164;
        const double C1172 = C1170 - C1142;
        const double C1173 = C1165 / C1169;
        const double C1174 = xc_math::pow(C1169, 2);
        const double C1175 = C1165 * C1172;
        const double C1176 = C1173 + 0.001667;
        const double C1177 = C1171 / C1141;
        const double C1178 = C1176 * C1129;
        const double C1179 = C1177 - C1175;
        const double C1180 = C1140 / C1178;
        const double C1181 = -C1180;
        const double C1182 = xc_math::exp(C1181);
        matrix.upper[4] =
            C1182 * (1. - C1140 / (2. * C1178)) *
                (C1168 * C1179 / C1174 - C1176 * (C1128 *
                                                      (xc_math::pow(C1134, C1120) * 5. * C1132 +
                                                       xc_math::pow(C1135, C1120) * -5. * C1132) /
                                                      (6. * xc_math::pow(C1115, 2) * 2 * C1167) +
                                                  C1167 * 4. * xc_math::pow(C1115, C1119) / 3.)) /
                xc_math::pow(C1168, 2) +
            C1176 * 0.00081290825 *
                (C1176 * 7. * xc_math::pow(C1115, 1. / 6.) / 6. + C1129 * C1179 / C1174) *
                (3. - C1180) * C1182 * C1138 / (2. * xc_math::pow(C1178, 2) * C1168);

        const double C1183 = 0.;
        const double C1184 = (C1183 / C47 + ((-C116) / xc_math::pow(C47, 2) -
                                             (-C114 * C53 * 2 * C47) / xc_math::pow(C47, 4)) *
                                                C114) -
                             C116 * C114 / xc_math::pow(C47, 2);
        const double C1185 = C1184;
        const double C1186 = -C1184;
        const double C1187 = (-C118 * -0.22167 * C118 * 2 * C56) / xc_math::pow(C56, 4);
        const double C1188 = (-C118 * -3. * C118 * 2 * C56) / xc_math::pow(C56, 4);
        const double C1189 = C49 * (C49 - 1) * xc_math::pow(C62, C49 - 2) * xc_math::pow(C123, 2) +
                             C49 * xc_math::pow(C62, C49 - 1) * C1188;
        const double C1190 = C50 * (C50 - 1) * xc_math::pow(C62, C50 - 2) * xc_math::pow(C123, 2) +
                             C50 * xc_math::pow(C62, C50 - 1) * C1188;
        const double C1191 = 0.7389e-5 * C1190 + 0.;
        const double C1192 = 0.023266 * C1189;
        const double C1193 = 0.3334 * C1189;
        const double C1194 = 0.472 * C1190;
        const double C1195 = 8.723 * C1189;
        const double C1196 = 1.0529 * C1189 / (2 * xc_math::sqrt(C63)) -
                             1.0529 * xc_math::pow(C124, 2) /
                                 (xc_math::sqrt(C63) * xc_math::pow(2 * xc_math::sqrt(C63), 2));
        const double C1197 = C1192 + C1191;
        const double C1198 = C1195 + C1194;
        const double C1199 = C1196 + C1193;
        const double C1200 = C1197;
        const double C1201 = C1198 + C1187;
        const double C1202 = C1199;
        const double C1203 = C1201;
        const double C1204 = -0.1423 * C1202 / xc_math::pow(C77, 2) -
                             C137 * -0.1423 * C137 * 2 * C77 / xc_math::pow(C77, 4);
        const double C1205 = ((C1200 / C78 + ((-C135) / xc_math::pow(C78, 2) -
                                              (-C138 * C75 * 2 * C78) / xc_math::pow(C78, 4)) *
                                                 C138) -
                              C1203 * C75 / xc_math::pow(C78, 2)) -
                             C135 * C138 / xc_math::pow(C78, 2);
        const double C1206 = C1205;
        const double C1207 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1208 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1209 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1210 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, -5. / 6.);
        const double C1211 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1212 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1213 = xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.) *
                             xc_math::exp(-C1211) * C1212;
        const double C1214 =
            0.00081290825 * C1213 / (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C1215 = C57 * C81 * (xc_math::exp(-C1209) * C1210 / 6. + C1214);
        const double C1216 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1217 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1218 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             7. * xc_math::pow(C47, 4. / 3.);
        const double C1219 = C57 * C81 * xc_math::exp(-C1216) * C1217 * C1218 / 3.;
        const double C1220 =
            xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * (C1208 * C1215 + C1219);
        const double C1221 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1222 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1223 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1224 =
            xc_math::pow(C47, 7. / 6.) * C81 * 2 * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1225 = C1221 * C57 * C81 * xc_math::exp(-C1222) * C1223 * 6. * C1224;
        const double C1226 =
            (6. * C1220 - C1225 / 6.) /
            xc_math::pow(6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2), 2);
        const double C1227 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1228 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             28. * xc_math::pow(C47, 1. / 3.);
        const double C1229 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             7. * xc_math::pow(C47, 4. / 3.);
        const double C1230 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1231 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1232 = C1229 * C57 * C81 * xc_math::exp(-C1230) * C1231 /
                             (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C1233 = xc_math::exp(-C1227) * C81 * C57 * C1228 / 3. + C1232;
        const double C1234 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1235 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1236 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1237 = C1234 * C57 * C81 * xc_math::exp(-C1235) * C1236 /
                             (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C1238 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1239 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             7. * xc_math::pow(C47, 4. / 3.);
        const double C1240 = C1237 - xc_math::exp(-C1238) * C81 * C57 * C1239 / 3.;
        const double C1241 = xc_math::pow(C1207, 2) * (C47 * (C1226 - C1233 / 3.) + C1240);
        const double C1242 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1243 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1244 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1245 = C1242 * C57 * C81 * xc_math::exp(-C1243) * C1244 /
                             (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C1246 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1247 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             7. * xc_math::pow(C47, 4. / 3.);
        const double C1248 = C1245 - xc_math::exp(-C1246) * C81 * C57 * C1247 / 3.;
        const double C1249 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1250 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             7. * xc_math::pow(C47, 4. / 3.);
        const double C1251 = C1241 - C47 * C1248 * C1249 * 2 * C1250 / 3.;
        const double C1252 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1253 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1254 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1255 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1256 = C1253 * C57 * C81 * xc_math::exp(-C1254) * C1255 /
                             (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C1257 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1258 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             7. * xc_math::pow(C47, 4. / 3.);
        const double C1259 = C1256 - xc_math::exp(-C1257) * C81 * C57 * C1258 / 3.;
        const double C1260 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1261 =
            (C1251 / xc_math::pow(C1252, 4) + C1259 / xc_math::pow(C1260, 2)) * C114;
        const double C1262 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) /
                             (2. * (xc_math::pow(2., C49) - 1.));
        const double C1263 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) * 0.0843 *
                             (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C1264 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                             2. * (xc_math::pow(2., C49) - 1.);
        const double C1265 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C1266 =
            C1265 * C51 * xc_math::pow(C59, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C1267 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1268 = xc_math::exp(-C1267) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C1269 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1270 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1269, 2);
        const double C1271 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1272 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1271, 2);
        const double C1273 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1274 = C52 * xc_math::pow(C59, C52 - 1) * 7. * xc_math::pow(C47, 4. / 3.);
        const double C1275 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1276 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1277 = xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1) * C57 *
                             C81 * xc_math::exp(-C1275) * C1276;
        const double C1278 = C1277 / (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C1279 = xc_math::exp(-C1273) * C81 * C57 * C1274 / 3. + C1278;
        const double C1280 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1281 = xc_math::exp(-C1280) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C1282 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1283 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             7. * xc_math::pow(C47, 4. / 3.);
        const double C1284 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             C1282 * 2 * C1283;
        const double C1285 = 4. * C1272 * C1279 - C1281 * 4. * C1284 / 3.;
        const double C1286 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1287 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1286, 2);
        const double C1288 =
            (C1266 - C1268 / (4. * C1270)) - C47 * C1285 / xc_math::pow(4. * C1287, 2);
        const double C1289 = ((C1261 + (C1262 - 1) * C139) + C124 * C1263 / C1264) + C1288 * C120;
        const double C1290 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C1291 =
            C1290 * C51 * xc_math::pow(C60, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C1292 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1293 = xc_math::exp(-C1292) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C1294 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1295 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1294, 2);
        const double C1296 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1297 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1296, 2);
        const double C1298 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1299 = C52 * xc_math::pow(C60, C52 - 1) * 7. * xc_math::pow(C47, 4. / 3.);
        const double C1300 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1301 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1302 = xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1) * C57 *
                             C81 * xc_math::exp(-C1300) * C1301;
        const double C1303 = C1302 / (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C1304 = xc_math::exp(-C1298) * C81 * C57 * C1299 / 3. + C1303;
        const double C1305 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1306 = xc_math::exp(-C1305) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C1307 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1308 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             7. * xc_math::pow(C47, 4. / 3.);
        const double C1309 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             C1307 * 2 * C1308;
        const double C1310 = 4. * C1297 * C1304 - C1306 * 4. * C1309 / 3.;
        const double C1311 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1312 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1311, 2);
        const double C1313 =
            (C1291 - C1293 / (4. * C1295)) - C47 * C1310 / xc_math::pow(4. * C1312, 2);
        const double C1314 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1315 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1316 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1317 =
            xc_math::exp(-C1315) * C1316 / (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C1318 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1319 = 0.00081290825 * xc_math::sqrt(C57) * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1320 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1321 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1322 =
            xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * xc_math::exp(-C1320) * C1321;
        const double C1323 =
            0.00081290825 * C1322 / (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C1324 = xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * C81 *
                             (xc_math::exp(-C1318) * C1319 / 6. + C1323);
        const double C1325 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1326 =
            xc_math::exp(-C1325) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1327 =
            xc_math::pow(C47, 7. / 6.) * C81 * 2 * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1328 =
            (C1324 - C81 * C1326 * C1327 / 6.) / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 4);
        const double C1329 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1330 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1331 =
            xc_math::exp(-C1330) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1332 = C81 * C1331 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1333 = C47 * (C1317 + C1328) * C57 + (xc_math::exp(-C1329) + C1332) * C57;
        const double C1334 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1335 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1336 =
            xc_math::exp(-C1335) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1337 = C81 * C1336 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1338 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             7. * xc_math::pow(C47, 4. / 3.);
        const double C1339 = C141 * C47 * (xc_math::exp(-C1334) + C1337) * C57 * C1338;
        const double C1340 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1341 = (C1314 * C141 * C1333 - C1339 / 3.) / xc_math::pow(C1340, 2);
        const double C1342 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1343 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1344 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1345 = C57 * C81 * xc_math::exp(-C1343) * C1344 * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C59, C52 - 1);
        const double C1346 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1347 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1348 = 7. * xc_math::pow(C47, 4. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C1349 =
            xc_math::exp(-C1347) * C81 * C57 * C1348 /
            (12. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C1350 = xc_math::pow(C1342, 2) * C47 * (C1345 / (4. * C1346) - C1349);
        const double C1351 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1352 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1353 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1354 = C1351 * C57 * C81 * xc_math::exp(-C1352) * C1353 /
                             (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C1355 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1356 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             7. * xc_math::pow(C47, 4. / 3.);
        const double C1357 = C1354 - xc_math::exp(-C1355) * C81 * C57 * C1356 / 3.;
        const double C1358 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1359 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C1360 =
            C47 * C1357 * C1358 * C1359 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C1361 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1362 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C1363 =
            C1362 * C51 * xc_math::pow(C59, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C1364 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1365 = xc_math::exp(-C1364) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C1366 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1367 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1366, 2);
        const double C1368 =
            (C1350 - C1360) / xc_math::pow(C1361, 4) + (C1363 - C1365 / (4. * C1367));
        const double C1369 =
            C139 * C47 * C51 * xc_math::pow(C59, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C1370 = C51 * xc_math::pow(C59, C51 - 1) * 0.0843 *
                             (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C1371 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                             2. * (xc_math::pow(2., C49) - 1.);
        const double C1372 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C1373 = C1372 * C51 * (C51 - 1) * xc_math::pow(C59, C51 - 2);
        const double C1374 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1375 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1374, 2);
        const double C1376 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1377 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C59, C52 - 2);
        const double C1378 = 4. * C1375 * xc_math::exp(-C1376) * C81 * C57 * C1377;
        const double C1379 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1380 = xc_math::exp(-C1379) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C1381 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1382 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C1383 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C1381 * C1382;
        const double C1384 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1385 =
            4. * (C1383 + xc_math::pow(C1384, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C1386 =
            C1380 * C1385 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C1387 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1388 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1387, 2);
        const double C1389 = C1373 / (2. * (xc_math::pow(2., C49) - 1.)) -
                             (C1378 - C1386) / xc_math::pow(4. * C1388, 2);
        const double C1390 =
            ((C1368 * C114 + C1369) + C124 * C47 * C1370 / C1371) + C47 * C1389 * C120;
        const double C1391 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1392 = xc_math::exp(-C1391) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C1393 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1394 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C1395 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C1393 * C1394;
        const double C1396 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1397 =
            4. * (C1395 + xc_math::pow(C1396, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C1398 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1399 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1398, 2);
        const double C1400 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(4. * C1399, 2);
        const double C1401 = C1390 + C121 * C47 * C1392 * C1397 / (4. * C1400);
        const double C1402 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1403 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1404 =
            xc_math::exp(-C1403) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1405 = C81 * C1404 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1406 = C141 * C47 * (xc_math::exp(-C1402) + C1405) * C57 *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C1407 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1408 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1407, 2);
        const double C1409 =
            ((C1289 + C1313 * C121) + C1341) * C114 + (C1401 - C1406 / (4. * C1408)) * C120;
        const double C1410 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1411 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1412 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1413 = C57 * C81 * xc_math::exp(-C1411) * C1412 * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C60, C52 - 1);
        const double C1414 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1415 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1416 = 7. * xc_math::pow(C47, 4. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C1417 =
            xc_math::exp(-C1415) * C81 * C57 * C1416 /
            (12. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C1418 = xc_math::pow(C1410, 2) * C47 * (C1413 / (4. * C1414) - C1417);
        const double C1419 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1420 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1421 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1422 = C1419 * C57 * C81 * xc_math::exp(-C1420) * C1421 /
                             (6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2));
        const double C1423 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1424 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             7. * xc_math::pow(C47, 4. / 3.);
        const double C1425 = C1422 - xc_math::exp(-C1423) * C81 * C57 * C1424 / 3.;
        const double C1426 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1427 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C1428 =
            C47 * C1425 * C1426 * C1427 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C1429 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1430 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C1431 =
            C1430 * C51 * xc_math::pow(C60, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C1432 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1433 = xc_math::exp(-C1432) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C1434 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1435 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1434, 2);
        const double C1436 =
            (C1418 - C1428) / xc_math::pow(C1429, 4) + (C1431 - C1433 / (4. * C1435));
        const double C1437 =
            C139 * C47 * C51 * xc_math::pow(C60, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C1438 = C51 * xc_math::pow(C60, C51 - 1) * 0.0843 *
                             (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C1439 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                             2. * (xc_math::pow(2., C49) - 1.);
        const double C1440 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1441 = xc_math::exp(-C1440) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C1442 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1443 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C1444 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C1442 * C1443;
        const double C1445 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1446 =
            4. * (C1444 + xc_math::pow(C1445, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C1447 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1448 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1447, 2);
        const double C1449 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(4. * C1448, 2);
        const double C1450 = ((C1436 * C114 + C1437) + C124 * C47 * C1438 / C1439) +
                             C120 * C47 * C1441 * C1446 / (4. * C1449);
        const double C1451 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C1452 = C1451 * C51 * (C51 - 1) * xc_math::pow(C60, C51 - 2);
        const double C1453 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1454 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1453, 2);
        const double C1455 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1456 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C60, C52 - 2);
        const double C1457 = 4. * C1454 * xc_math::exp(-C1455) * C81 * C57 * C1456;
        const double C1458 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1459 = xc_math::exp(-C1458) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C1460 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1461 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C1462 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C1460 * C1461;
        const double C1463 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1464 =
            4. * (C1462 + xc_math::pow(C1463, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C1465 =
            C1459 * C1464 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C1466 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1467 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1466, 2);
        const double C1468 = C1452 / (2. * (xc_math::pow(2., C49) - 1.)) -
                             (C1457 - C1465) / xc_math::pow(4. * C1467, 2);
        const double C1469 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1470 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1471 =
            xc_math::exp(-C1470) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1472 = C81 * C1471 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1473 = C141 * C47 * (xc_math::exp(-C1469) + C1472) * C57 *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C1474 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1475 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1474, 2);
        const double C1476 = (C1450 + C47 * C1468 * C121) - C1473 / (4. * C1475);
        const double C1477 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1478 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1479 = 0.00081290825 * xc_math::sqrt(C57) * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1480 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1481 =
            xc_math::exp(-C1480) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1482 = xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.) * C1481;
        const double C1483 =
            0.00081290825 * C1482 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1484 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1485 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1486 =
            C81 * (xc_math::exp(-C1478) * C1479 + C1483) + xc_math::exp(-C1484) * C1485;
        const double C1487 =
            xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * C1477 * C57 * C1486;
        const double C1488 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1489 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1490 =
            0.00081290825 * xc_math::sqrt(C57) * C81 * 7. * xc_math::pow(C47, 1. / 6.);
        const double C1491 = C1488 * C57 * C81 * xc_math::exp(-C1489) * C1490 * 12. * C81 *
                             xc_math::pow(C47, 14. / 6.);
        const double C1492 =
            (6. * C1487 - C1491) /
            xc_math::pow(6. * xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2), 2);
        const double C1493 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1494 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1495 =
            xc_math::exp(-C1494) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1496 = C81 * C1495 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1497 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             7. * xc_math::pow(C47, 4. / 3.);
        const double C1498 = C1492 - (xc_math::exp(-C1493) + C1496) * C57 * C1497 / 3.;
        const double C1499 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1500 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1501 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1502 =
            xc_math::exp(-C1501) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1503 = C81 * C1502 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1504 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1505 =
            C47 * C1498 / xc_math::pow(C1499, 2) + (xc_math::exp(-C1500) + C1503) * C57 / C1504;
        const double C1506 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1507 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1508 =
            xc_math::exp(-C1507) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1509 = C81 * C1508 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1510 = (xc_math::exp(-C1506) + C1509) * C57 * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C59, C52 - 1);
        const double C1511 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1512 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1511, 2);
        const double C1513 = C1505 * C114 - C120 * C47 * C1510 / (4. * C1512);
        const double C1514 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1515 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1516 =
            xc_math::exp(-C1515) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1517 = C81 * C1516 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1518 = (xc_math::exp(-C1514) + C1517) * C57 * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C60, C52 - 1);
        const double C1519 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1520 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1519, 2);
        const double C1521 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1522 =
            xc_math::exp(-C1521) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1523 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1524 =
            xc_math::exp(-C1523) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1525 =
            0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C1524;
        const double C1526 = C81 * C1525 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1527 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1528 =
            xc_math::exp(-C1527) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1529 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1530 =
            xc_math::exp(-C1529) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1531 = C81 * C1530 * 2 * C81 * xc_math::pow(C47, 14. / 6.);
        const double C1532 =
            xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * (C1526 + C1528) - C1531;
        const double C1533 = C1522 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) +
                             C1532 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 4);
        const double C1534 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1535 =
            (C1513 - C121 * C47 * C1518 / (4. * C1520)) + C141 * C47 * C1533 * C57 / C1534;
        const double C1536 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) /
                             (2. * (xc_math::pow(2., C49) - 1.));
        const double C1537 =
            C120 * C47 * C51 * xc_math::pow(C59, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C1538 =
            C121 * C47 * C51 * xc_math::pow(C60, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C1539 =
            ((C1409 + C1476 * C121) + C1535 * C141) + (((C1536 - 1) * C114 + C1537) + C1538) * C139;
        const double C1540 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) * 0.0843 *
                             (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C1541 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                             2. * (xc_math::pow(2., C49) - 1.);
        const double C1542 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                             2. * (xc_math::pow(2., C49) - 1.);
        const double C1543 =
            C47 * -0.11785983 * ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.);
        const double C1544 =
            C1542 * C124 * C1543 / (xc_math::sqrt(C63) * xc_math::pow(2 * xc_math::sqrt(C63), 2));
        const double C1545 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) * 0.0843 *
                             (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C1546 = (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611) *
                             ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C1547 = C124 * C47 * C1545 * 2 * C1546 * 2. * (xc_math::pow(2., C49) - 1.);
        const double C1548 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                             2. * (xc_math::pow(2., C49) - 1.);
        const double C1549 = C114 * C1540 / C1541 + (C1544 - C1547) / xc_math::pow(C1548, 2);
        const double C1550 = C51 * xc_math::pow(C59, C51 - 1) * 0.0843 *
                             (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C1551 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                             2. * (xc_math::pow(2., C49) - 1.);
        const double C1552 = C51 * xc_math::pow(C60, C51 - 1) * 0.0843 *
                             (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C1553 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                             2. * (xc_math::pow(2., C49) - 1.);
        const double C1554 = (C1549 + C120 * C47 * C1550 / C1551) + C121 * C47 * C1552 / C1553;
        const double C1555 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) /
                             (2. * (xc_math::pow(2., C49) - 1.));
        const double C1556 = ((xc_math::pow(C59, C51) + xc_math::pow(C60, C51)) - 2.) * 0.0843 *
                             (1.3981 / (2 * xc_math::sqrt(C63)) + 0.2611);
        const double C1557 = xc_math::pow((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1., 2) *
                             2. * (xc_math::pow(2., C49) - 1.);
        const double C1558 =
            ((C1539 + C1554 * C124) + C47 * (C1555 - 1) * C1204) + C1189 * C47 * C1556 / C1557;
        const double C1559 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C1560 =
            C1559 * C51 * xc_math::pow(C59, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C1561 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1562 = xc_math::exp(-C1561) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C1563 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1564 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1563, 2);
        const double C1565 = C1558 + C47 * (C1560 - C1562 / (4. * C1564)) * C1185;
        const double C1566 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C1567 =
            C1566 * C51 * xc_math::pow(C60, C51 - 1) / (2. * (xc_math::pow(2., C49) - 1.));
        const double C1568 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1569 = xc_math::exp(-C1568) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C1570 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1571 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1570, 2);
        const double C1572 = C1565 + C47 * (C1567 - C1569 / (4. * C1571)) * C1186;
        const double C1573 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1574 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1575 =
            xc_math::exp(-C1574) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1576 = C81 * C1575 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1577 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1578 = C1206 * C47 * (xc_math::exp(-C1573) + C1576) * C57 / C1577;
        matrix.upper[5] = C1572 + C1578;

        const double C1579 = -24. * Pi;
        const double C1580 = 0.88668 * Pi;
        const double C1581 = 2. * sigmaAb;
        const double C1582 = 12. * Pi;
        const double C1583 = rhoA + rhoB;
        const double C1584 = rhoA - rhoB;
        const double C1585 = -2. / 3.;
        const double C1586 = -1. / 3.;
        const double C1587 = 1. / 3.;
        const double C1588 = 2. / 3.;
        const double C1589 = 4. / 3.;
        const double C1590 = 5. / 3.;
        const double C1591 = 7. / 6.;
        const double C1592 = -0.9999999999999999 * C1583;
        const double C1593 = 0.9999999999999999 * C1584;
        const double C1594 = Pi * C1583;
        const double C1595 = sigmaAa + C1581;
        const double C1596 = xc_math::pow(C1583, C1589);
        const double C1597 = xc_math::pow(C1583, C1591);
        const double C1598 = 4. * C1594;
        const double C1599 = C1595 + sigmaBb;
        const double C1600 = C1592 - C1593;
        const double C1601 = C1593 / C1583;
        const double C1602 = C1601 + 1.;
        const double C1603 = 1. - C1601;
        const double C1604 = 0.22167 / C1598;
        const double C1605 = 3. / C1598;
        const double C1606 = xc_math::sqrt(C1599);
        const double C1607 = xc_math::pow(C1598, 2);
        const double C1608 = 0.00081290825 * C1606;
        const double C1609 = 3. * C1607;
        const double C1610 = C1580 / C1607;
        const double C1611 = xc_math::pow(C1602, C1590);
        const double C1612 = xc_math::pow(C1603, C1590);
        const double C1613 = xc_math::pow(C1605, C1585);
        const double C1614 = xc_math::pow(C1605, C1586);
        const double C1615 = xc_math::pow(C1605, C1587);
        const double C1616 = xc_math::pow(C1605, C1588);
        const double C1617 = 7.389e-6 * C1616;
        const double C1618 = 0.023266 * C1615;
        const double C1619 = 0.472 * C1616;
        const double C1620 = 8.723 * C1615;
        const double C1621 = C1613 * C1582;
        const double C1622 = C1614 * C1579;
        const double C1623 = C1611 + C1612;
        const double C1624 = -8.723 * C1621;
        const double C1625 = -0.023266 * C1621;
        const double C1626 = 7.389e-6 * C1622;
        const double C1627 = 0.472 * C1622;
        const double C1628 = C1618 + C1617;
        const double C1629 = C1620 + C1619;
        const double C1630 = C1623 / 2.;
        const double C1631 = C1624 + C1627;
        const double C1632 = C1625 + C1626;
        const double C1633 = C1628 + 0.002568;
        const double C1634 = C1629 + C1604;
        const double C1635 = xc_math::sqrt(C1630);
        const double C1636 = C1596 * C1635;
        const double C1637 = C1634 + 1.;
        const double C1638 = C1631 / C1609;
        const double C1639 = C1637 * C1632;
        const double C1640 = C1638 - C1610;
        const double C1641 = C1633 / C1637;
        const double C1642 = xc_math::pow(C1637, 2);
        const double C1643 = C1633 * C1640;
        const double C1644 = C1641 + 0.001667;
        const double C1645 = C1639 / C1609;
        const double C1646 = C1644 * C1597;
        const double C1647 = C1645 - C1643;
        const double C1648 = C1608 / C1646;
        const double C1649 = -C1648;
        const double C1650 = xc_math::exp(C1649);
        matrix.upper[6] =
            C1650 * (1. - C1608 / (2. * C1646)) *
                (C1636 * C1647 / C1642 - C1644 * (C1596 *
                                                      (xc_math::pow(C1602, C1588) * 5. * C1600 +
                                                       xc_math::pow(C1603, C1588) * -5. * C1600) /
                                                      (6. * xc_math::pow(C1583, 2) * 2 * C1635) +
                                                  C1635 * 4. * xc_math::pow(C1583, C1587) / 3.)) /
                xc_math::pow(C1636, 2) +
            C1644 * 0.00081290825 *
                (C1644 * 7. * xc_math::pow(C1583, 1. / 6.) / 6. + C1597 * C1647 / C1642) *
                (3. - C1648) * C1650 * C1606 / (2. * xc_math::pow(C1646, 2) * C1636);

        const double C1651 = -24. * Pi;
        const double C1652 = 0.88668 * Pi;
        const double C1653 = 2. * sigmaAb;
        const double C1654 = 12. * Pi;
        const double C1655 = rhoA + rhoB;
        const double C1656 = rhoA - rhoB;
        const double C1657 = -2. / 3.;
        const double C1658 = -1. / 3.;
        const double C1659 = 1. / 3.;
        const double C1660 = 2. / 3.;
        const double C1661 = 4. / 3.;
        const double C1662 = 5. / 3.;
        const double C1663 = 7. / 6.;
        const double C1664 = -0.9999999999999999 * C1655;
        const double C1665 = 0.9999999999999999 * C1656;
        const double C1666 = Pi * C1655;
        const double C1667 = sigmaAa + C1653;
        const double C1668 = xc_math::pow(C1655, C1661);
        const double C1669 = xc_math::pow(C1655, C1663);
        const double C1670 = 4. * C1666;
        const double C1671 = C1667 + sigmaBb;
        const double C1672 = C1664 - C1665;
        const double C1673 = C1665 / C1655;
        const double C1674 = C1673 + 1.;
        const double C1675 = 1. - C1673;
        const double C1676 = 0.22167 / C1670;
        const double C1677 = 3. / C1670;
        const double C1678 = xc_math::sqrt(C1671);
        const double C1679 = xc_math::pow(C1670, 2);
        const double C1680 = 0.00081290825 * C1678;
        const double C1681 = 3. * C1679;
        const double C1682 = C1652 / C1679;
        const double C1683 = xc_math::pow(C1674, C1662);
        const double C1684 = xc_math::pow(C1675, C1662);
        const double C1685 = xc_math::pow(C1677, C1657);
        const double C1686 = xc_math::pow(C1677, C1658);
        const double C1687 = xc_math::pow(C1677, C1659);
        const double C1688 = xc_math::pow(C1677, C1660);
        const double C1689 = 7.389e-6 * C1688;
        const double C1690 = 0.023266 * C1687;
        const double C1691 = 0.472 * C1688;
        const double C1692 = 8.723 * C1687;
        const double C1693 = C1685 * C1654;
        const double C1694 = C1686 * C1651;
        const double C1695 = C1683 + C1684;
        const double C1696 = -8.723 * C1693;
        const double C1697 = -0.023266 * C1693;
        const double C1698 = 7.389e-6 * C1694;
        const double C1699 = 0.472 * C1694;
        const double C1700 = C1690 + C1689;
        const double C1701 = C1692 + C1691;
        const double C1702 = C1695 / 2.;
        const double C1703 = C1696 + C1699;
        const double C1704 = C1697 + C1698;
        const double C1705 = C1700 + 0.002568;
        const double C1706 = C1701 + C1676;
        const double C1707 = xc_math::sqrt(C1702);
        const double C1708 = C1668 * C1707;
        const double C1709 = C1706 + 1.;
        const double C1710 = C1703 / C1681;
        const double C1711 = C1709 * C1704;
        const double C1712 = C1710 - C1682;
        const double C1713 = C1705 / C1709;
        const double C1714 = xc_math::pow(C1709, 2);
        const double C1715 = C1705 * C1712;
        const double C1716 = C1713 + 0.001667;
        const double C1717 = C1711 / C1681;
        const double C1718 = C1716 * C1669;
        const double C1719 = C1717 - C1715;
        const double C1720 = C1680 / C1718;
        const double C1721 = -C1720;
        const double C1722 = xc_math::exp(C1721);
        matrix.upper[7] =
            2. *
            (C1722 * (1. - C1680 / (2. * C1718)) *
                 (C1708 * C1719 / C1714 - C1716 * (C1668 *
                                                       (xc_math::pow(C1674, C1660) * 5. * C1672 +
                                                        xc_math::pow(C1675, C1660) * -5. * C1672) /
                                                       (6. * xc_math::pow(C1655, 2) * 2 * C1707) +
                                                   C1707 * 4. * xc_math::pow(C1655, C1659) / 3.)) /
                 xc_math::pow(C1708, 2) +
             C1716 * 0.00081290825 *
                 (C1716 * 7. * xc_math::pow(C1655, 1. / 6.) / 6. + C1669 * C1719 / C1714) *
                 (3. - C1720) * C1722 * C1678 / (2. * xc_math::pow(C1718, 2) * C1708));

        const double C1723 = -24. * Pi;
        const double C1724 = 0.88668 * Pi;
        const double C1725 = 2. * sigmaAb;
        const double C1726 = 12. * Pi;
        const double C1727 = rhoA + rhoB;
        const double C1728 = rhoA - rhoB;
        const double C1729 = -2. / 3.;
        const double C1730 = -1. / 3.;
        const double C1731 = 1. / 3.;
        const double C1732 = 2. / 3.;
        const double C1733 = 4. / 3.;
        const double C1734 = 5. / 3.;
        const double C1735 = 7. / 6.;
        const double C1736 = -0.9999999999999999 * C1727;
        const double C1737 = 0.9999999999999999 * C1728;
        const double C1738 = Pi * C1727;
        const double C1739 = sigmaAa + C1725;
        const double C1740 = xc_math::pow(C1727, C1733);
        const double C1741 = xc_math::pow(C1727, C1735);
        const double C1742 = 4. * C1738;
        const double C1743 = C1739 + sigmaBb;
        const double C1744 = C1736 - C1737;
        const double C1745 = C1737 / C1727;
        const double C1746 = C1745 + 1.;
        const double C1747 = 1. - C1745;
        const double C1748 = 0.22167 / C1742;
        const double C1749 = 3. / C1742;
        const double C1750 = xc_math::sqrt(C1743);
        const double C1751 = xc_math::pow(C1742, 2);
        const double C1752 = 0.00081290825 * C1750;
        const double C1753 = 3. * C1751;
        const double C1754 = C1724 / C1751;
        const double C1755 = xc_math::pow(C1746, C1734);
        const double C1756 = xc_math::pow(C1747, C1734);
        const double C1757 = xc_math::pow(C1749, C1729);
        const double C1758 = xc_math::pow(C1749, C1730);
        const double C1759 = xc_math::pow(C1749, C1731);
        const double C1760 = xc_math::pow(C1749, C1732);
        const double C1761 = 7.389e-6 * C1760;
        const double C1762 = 0.023266 * C1759;
        const double C1763 = 0.472 * C1760;
        const double C1764 = 8.723 * C1759;
        const double C1765 = C1757 * C1726;
        const double C1766 = C1758 * C1723;
        const double C1767 = C1755 + C1756;
        const double C1768 = -8.723 * C1765;
        const double C1769 = -0.023266 * C1765;
        const double C1770 = 7.389e-6 * C1766;
        const double C1771 = 0.472 * C1766;
        const double C1772 = C1762 + C1761;
        const double C1773 = C1764 + C1763;
        const double C1774 = C1767 / 2.;
        const double C1775 = C1768 + C1771;
        const double C1776 = C1769 + C1770;
        const double C1777 = C1772 + 0.002568;
        const double C1778 = C1773 + C1748;
        const double C1779 = xc_math::sqrt(C1774);
        const double C1780 = C1740 * C1779;
        const double C1781 = C1778 + 1.;
        const double C1782 = C1775 / C1753;
        const double C1783 = C1781 * C1776;
        const double C1784 = C1782 - C1754;
        const double C1785 = C1777 / C1781;
        const double C1786 = xc_math::pow(C1781, 2);
        const double C1787 = C1777 * C1784;
        const double C1788 = C1785 + 0.001667;
        const double C1789 = C1783 / C1753;
        const double C1790 = C1788 * C1741;
        const double C1791 = C1789 - C1787;
        const double C1792 = C1752 / C1790;
        const double C1793 = -C1792;
        const double C1794 = xc_math::exp(C1793);
        matrix.upper[8] =
            C1794 * (1. - C1752 / (2. * C1790)) *
                (C1780 * C1791 / C1786 - C1788 * (C1740 *
                                                      (xc_math::pow(C1746, C1732) * 5. * C1744 +
                                                       xc_math::pow(C1747, C1732) * -5. * C1744) /
                                                      (6. * xc_math::pow(C1727, 2) * 2 * C1779) +
                                                  C1779 * 4. * xc_math::pow(C1727, C1731) / 3.)) /
                xc_math::pow(C1780, 2) +
            C1788 * 0.00081290825 *
                (C1788 * 7. * xc_math::pow(C1727, 1. / 6.) / 6. + C1741 * C1791 / C1786) *
                (3. - C1792) * C1794 * C1750 / (2. * xc_math::pow(C1790, 2) * C1780);

        const double C142 = 0.;
        const double C143 = 1;
        const double C144 = C143;
        const double C145 = C142 / C47;
        const double C146 = C145;
        const double C147 = -C145;
        const double C148 = 0.;
        const double C149 = C148;
        const double C150 = C149;
        const double C151 = C150 / C78;
        const double C152 = C151;
        const double C1795 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C1796 = C1795 * C51 * (C51 - 1) * xc_math::pow(C59, C51 - 2);
        const double C1797 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1798 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1797, 2);
        const double C1799 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1800 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C59, C52 - 2);
        const double C1801 = 4. * C1798 * xc_math::exp(-C1799) * C81 * C57 * C1800;
        const double C1802 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1803 = xc_math::exp(-C1802) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C1804 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1805 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C1806 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C1804 * C1805;
        const double C1807 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1808 =
            4. * (C1806 + xc_math::pow(C1807, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C1809 =
            C1803 * C1808 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C1810 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1811 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1810, 2);
        const double C1812 = C1796 / (2. * (xc_math::pow(2., C49) - 1.)) -
                             (C1801 - C1809) / xc_math::pow(4. * C1811, 2);
        const double C1813 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1814 = xc_math::exp(-C1813) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C1815 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1816 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C1817 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C1815 * C1816;
        const double C1818 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1819 =
            4. * (C1817 + xc_math::pow(C1818, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C1820 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1821 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1820, 2);
        const double C1822 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(4. * C1821, 2);
        const double C1823 = C47 * C1812 * C146 + C147 * C47 * C1814 * C1819 / (4. * C1822);
        const double C1824 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1825 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1826 = C57 * C81 * -0.00081290825 * xc_math::exp(-C1825) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C1827 = C144 * C47 * (xc_math::exp(-C1824) * C81 + C1826) *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C1828 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1829 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1828, 2);
        const double C1830 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1831 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1832 =
            xc_math::exp(-C1831) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1833 = C81 * C1832 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1834 = C152 * C47 * (xc_math::exp(-C1830) + C1833) * C57 *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C1835 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1836 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1835, 2);
        const double C1837 = (C1823 - C1827 / (4. * C1829)) - C1834 / (4. * C1836);
        const double C1838 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1839 = C81 * -0.00081290825 * xc_math::exp(-C1838) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C1840 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1841 = C57 * C81 * 0.0000006608198229 * xc_math::exp(-C1840) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C1842 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1843 = xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81 *
                             (C1841 + C81 * -0.00081290825 * xc_math::exp(-C1842));
        const double C1844 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1845 =
            C57 * C81 * -0.00081290825 * xc_math::exp(-C1844) * xc_math::pow(C47, 7. / 6.) * C81;
        const double C1846 =
            xc_math::pow(2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1847 = C47 * (C1839 + (2 * C1843 - C1845 / xc_math::sqrt(C57)) / C1846);
        const double C1848 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1849 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1850 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1851 = C57 * C81 * -0.00081290825 * xc_math::exp(-C1850) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C1852 = (xc_math::exp(-C1849) * C81 + C1851) * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C60, C52 - 1);
        const double C1853 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1854 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1855 = C57 * C81 * -0.00081290825 * xc_math::exp(-C1854) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C1856 = (xc_math::exp(-C1853) * C81 + C1855) * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C59, C52 - 1);
        const double C1857 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1858 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1857, 2);
        const double C1859 = (C147 * C47 * C1852 + C146 * C47 * C1856) / (4. * C1858);
        const double C1860 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1861 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1862 =
            xc_math::exp(-C1861) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1863 = C81 * C1862 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1864 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1865 = -0.00081290825 * xc_math::exp(-C1864) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C1866 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1867 = xc_math::exp(-C1866) * 0.00081290825 * xc_math::pow(C47, 7. / 6.);
        const double C1868 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1869 =
            xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * -0.00081290825 * xc_math::exp(-C1868);
        const double C1870 =
            0.00081290825 * C1869 / (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C1871 = C81 * (C1867 / (2 * xc_math::sqrt(C57)) + C1870) /
                             xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1872 = C152 * C47 * ((xc_math::exp(-C1860) + C1863) + (C1865 + C1871) * C57);
        const double C1873 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1874 = ((C144 * C1847 / C1848 - C1859) + C1872 / C1873) * C144;
        const double C1875 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1876 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1877 =
            xc_math::exp(-C1876) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1878 = C81 * C1877 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1879 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1880 =
            xc_math::exp(-C1879) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1881 =
            C81 * -0.00081290825 * C1880 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1882 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1883 = xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81 * C57 *
                             (C1881 - 0.00081290825 * xc_math::exp(-C1882));
        const double C1884 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1885 = C57 * C81 * -0.00081290825 * xc_math::exp(-C1884) * 2 *
                             xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1886 =
            xc_math::pow(2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1887 = (xc_math::exp(-C1875) + C1878) + (2 * C1883 - C1885) / C1886;
        const double C1888 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1889 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1890 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1891 =
            xc_math::exp(-C1890) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1892 = C81 * C1891 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1893 = (xc_math::exp(-C1889) + C1892) * C57 * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C60, C52 - 1);
        const double C1894 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1895 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1896 =
            xc_math::exp(-C1895) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1897 = C81 * C1896 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1898 = (xc_math::exp(-C1894) + C1897) * C57 * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C59, C52 - 1);
        const double C1899 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1900 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1899, 2);
        const double C1901 = (C147 * C47 * C1893 + C146 * C47 * C1898) / (4. * C1900);
        const double C1902 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1903 =
            xc_math::exp(-C1902) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1904 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1905 =
            xc_math::exp(-C1904) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1906 =
            0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C1905;
        const double C1907 = C81 * C1906 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1908 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1909 =
            xc_math::exp(-C1908) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1910 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1911 =
            xc_math::exp(-C1910) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1912 = C81 * C1911 * 2 * C81 * xc_math::pow(C47, 14. / 6.);
        const double C1913 =
            xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * (C1907 + C1909) - C1912;
        const double C1914 = C1903 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) +
                             C1913 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 4);
        const double C1915 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1916 =
            (C144 * C47 * C1887 / C1888 - C1901) + C152 * C47 * C1914 * C57 / C1915;
        const double C1917 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1918 = xc_math::exp(-C1917) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C1919 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1920 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C1921 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C1919 * C1920;
        const double C1922 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1923 =
            4. * (C1921 + xc_math::pow(C1922, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C1924 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1925 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1924, 2);
        const double C1926 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(4. * C1925, 2);
        const double C1927 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C1928 = C1927 * C51 * (C51 - 1) * xc_math::pow(C60, C51 - 2);
        const double C1929 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1930 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1929, 2);
        const double C1931 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1932 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C60, C52 - 2);
        const double C1933 = 4. * C1930 * xc_math::exp(-C1931) * C81 * C57 * C1932;
        const double C1934 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1935 = xc_math::exp(-C1934) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C1936 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1937 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C1938 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C1936 * C1937;
        const double C1939 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1940 =
            4. * (C1938 + xc_math::pow(C1939, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C1941 =
            C1935 * C1940 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C1942 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1943 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1942, 2);
        const double C1944 = C1928 / (2. * (xc_math::pow(2., C49) - 1.)) -
                             (C1933 - C1941) / xc_math::pow(4. * C1943, 2);
        const double C1945 = C146 * C47 * C1918 * C1923 / (4. * C1926) + C47 * C1944 * C147;
        const double C1946 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1947 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1948 = C57 * C81 * -0.00081290825 * xc_math::exp(-C1947) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C1949 = C144 * C47 * (xc_math::exp(-C1946) * C81 + C1948) *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C1950 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1951 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1950, 2);
        const double C1952 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1953 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1954 =
            xc_math::exp(-C1953) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1955 = C81 * C1954 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1956 = C152 * C47 * (xc_math::exp(-C1952) + C1955) * C57 *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C1957 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1958 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1957, 2);
        const double C1959 = (C1945 - C1949 / (4. * C1951)) - C1956 / (4. * C1958);
        matrix.upper[9] = ((C1837 * C146 + C1874) + C1916 * C152) + C1959 * C147;

        const double C153 = 2.;
        const double C154 = 0.;
        const double C155 = C153;
        const double C156 = C155;
        const double C157 = C154 / C47;
        const double C158 = C157;
        const double C159 = -C157;
        const double C160 = 0.;
        const double C161 = C160;
        const double C162 = C161;
        const double C163 = C162 / C78;
        const double C164 = C163;
        const double C1960 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C1961 = C1960 * C51 * (C51 - 1) * xc_math::pow(C59, C51 - 2);
        const double C1962 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1963 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1962, 2);
        const double C1964 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1965 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C59, C52 - 2);
        const double C1966 = 4. * C1963 * xc_math::exp(-C1964) * C81 * C57 * C1965;
        const double C1967 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1968 = xc_math::exp(-C1967) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C1969 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1970 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C1971 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C1969 * C1970;
        const double C1972 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1973 =
            4. * (C1971 + xc_math::pow(C1972, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C1974 =
            C1968 * C1973 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C1975 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1976 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1975, 2);
        const double C1977 = C1961 / (2. * (xc_math::pow(2., C49) - 1.)) -
                             (C1966 - C1974) / xc_math::pow(4. * C1976, 2);
        const double C1978 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1979 = xc_math::exp(-C1978) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C1980 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1981 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C1982 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C1980 * C1981;
        const double C1983 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1984 =
            4. * (C1982 + xc_math::pow(C1983, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C1985 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1986 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1985, 2);
        const double C1987 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(4. * C1986, 2);
        const double C1988 = C47 * C1977 * C146 + C147 * C47 * C1979 * C1984 / (4. * C1987);
        const double C1989 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1990 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1991 = C57 * C81 * -0.00081290825 * xc_math::exp(-C1990) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C1992 = C144 * C47 * (xc_math::exp(-C1989) * C81 + C1991) *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C1993 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C1994 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C1993, 2);
        const double C1995 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1996 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C1997 =
            xc_math::exp(-C1996) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C1998 = C81 * C1997 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C1999 = C152 * C47 * (xc_math::exp(-C1995) + C1998) * C57 *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C2000 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2001 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2000, 2);
        const double C2002 = (C1988 - C1992 / (4. * C1994)) - C1999 / (4. * C2001);
        const double C2003 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2004 = C81 * -0.00081290825 * xc_math::exp(-C2003) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2005 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2006 = C57 * C81 * 0.0000006608198229 * xc_math::exp(-C2005) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2007 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2008 = xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81 *
                             (C2006 + C81 * -0.00081290825 * xc_math::exp(-C2007));
        const double C2009 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2010 =
            C57 * C81 * -0.00081290825 * xc_math::exp(-C2009) * xc_math::pow(C47, 7. / 6.) * C81;
        const double C2011 =
            xc_math::pow(2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2012 = C47 * (C2004 + (2 * C2008 - C2010 / xc_math::sqrt(C57)) / C2011);
        const double C2013 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2014 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2015 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2016 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2015) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2017 = (xc_math::exp(-C2014) * C81 + C2016) * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C60, C52 - 1);
        const double C2018 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2019 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2020 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2019) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2021 = (xc_math::exp(-C2018) * C81 + C2020) * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C59, C52 - 1);
        const double C2022 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2023 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2022, 2);
        const double C2024 = (C147 * C47 * C2017 + C146 * C47 * C2021) / (4. * C2023);
        const double C2025 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2026 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2027 =
            xc_math::exp(-C2026) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2028 = C81 * C2027 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2029 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2030 = -0.00081290825 * xc_math::exp(-C2029) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2031 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2032 = xc_math::exp(-C2031) * 0.00081290825 * xc_math::pow(C47, 7. / 6.);
        const double C2033 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2034 =
            xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * -0.00081290825 * xc_math::exp(-C2033);
        const double C2035 =
            0.00081290825 * C2034 / (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2036 = C81 * (C2032 / (2 * xc_math::sqrt(C57)) + C2035) /
                             xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2037 = C152 * C47 * ((xc_math::exp(-C2025) + C2028) + (C2030 + C2036) * C57);
        const double C2038 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2039 = ((C144 * C2012 / C2013 - C2024) + C2037 / C2038) * C156;
        const double C2040 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2041 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2042 =
            xc_math::exp(-C2041) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2043 = C81 * C2042 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2044 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2045 =
            xc_math::exp(-C2044) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2046 =
            C81 * -0.00081290825 * C2045 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2047 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2048 = xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81 * C57 *
                             (C2046 - 0.00081290825 * xc_math::exp(-C2047));
        const double C2049 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2050 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2049) * 2 *
                             xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2051 =
            xc_math::pow(2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2052 = (xc_math::exp(-C2040) + C2043) + (2 * C2048 - C2050) / C2051;
        const double C2053 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2054 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2055 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2056 =
            xc_math::exp(-C2055) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2057 = C81 * C2056 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2058 = (xc_math::exp(-C2054) + C2057) * C57 * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C60, C52 - 1);
        const double C2059 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2060 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2061 =
            xc_math::exp(-C2060) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2062 = C81 * C2061 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2063 = (xc_math::exp(-C2059) + C2062) * C57 * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C59, C52 - 1);
        const double C2064 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2065 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2064, 2);
        const double C2066 = (C147 * C47 * C2058 + C146 * C47 * C2063) / (4. * C2065);
        const double C2067 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2068 =
            xc_math::exp(-C2067) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2069 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2070 =
            xc_math::exp(-C2069) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2071 =
            0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C2070;
        const double C2072 = C81 * C2071 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2073 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2074 =
            xc_math::exp(-C2073) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2075 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2076 =
            xc_math::exp(-C2075) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2077 = C81 * C2076 * 2 * C81 * xc_math::pow(C47, 14. / 6.);
        const double C2078 =
            xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * (C2072 + C2074) - C2077;
        const double C2079 = C2068 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) +
                             C2078 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 4);
        const double C2080 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2081 =
            (C144 * C47 * C2052 / C2053 - C2066) + C152 * C47 * C2079 * C57 / C2080;
        const double C2082 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2083 = xc_math::exp(-C2082) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C2084 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2085 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2086 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2084 * C2085;
        const double C2087 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2088 =
            4. * (C2086 + xc_math::pow(C2087, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C2089 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2090 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2089, 2);
        const double C2091 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(4. * C2090, 2);
        const double C2092 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C2093 = C2092 * C51 * (C51 - 1) * xc_math::pow(C60, C51 - 2);
        const double C2094 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2095 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2094, 2);
        const double C2096 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2097 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C60, C52 - 2);
        const double C2098 = 4. * C2095 * xc_math::exp(-C2096) * C81 * C57 * C2097;
        const double C2099 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2100 = xc_math::exp(-C2099) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C2101 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2102 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2103 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2101 * C2102;
        const double C2104 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2105 =
            4. * (C2103 + xc_math::pow(C2104, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C2106 =
            C2100 * C2105 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C2107 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2108 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2107, 2);
        const double C2109 = C2093 / (2. * (xc_math::pow(2., C49) - 1.)) -
                             (C2098 - C2106) / xc_math::pow(4. * C2108, 2);
        const double C2110 = C146 * C47 * C2083 * C2088 / (4. * C2091) + C47 * C2109 * C147;
        const double C2111 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2112 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2113 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2112) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2114 = C144 * C47 * (xc_math::exp(-C2111) * C81 + C2113) *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2115 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2116 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2115, 2);
        const double C2117 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2118 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2119 =
            xc_math::exp(-C2118) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2120 = C81 * C2119 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2121 = C152 * C47 * (xc_math::exp(-C2117) + C2120) * C57 *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2122 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2123 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2122, 2);
        const double C2124 = (C2110 - C2114 / (4. * C2116)) - C2121 / (4. * C2123);
        matrix.upper[10] = ((C2002 * C158 + C2039) + C2081 * C164) + C2124 * C159;

        const double C165 = 0.;
        const double C166 = 1;
        const double C167 = C165 / C47;
        const double C168 = C167;
        const double C169 = -C167;
        const double C170 = 0.;
        const double C171 = C170;
        const double C172 = C171;
        const double C173 = C172 / C78;
        const double C174 = C173;
        const double C2125 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C2126 = C2125 * C51 * (C51 - 1) * xc_math::pow(C59, C51 - 2);
        const double C2127 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2128 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2127, 2);
        const double C2129 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2130 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C59, C52 - 2);
        const double C2131 = 4. * C2128 * xc_math::exp(-C2129) * C81 * C57 * C2130;
        const double C2132 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2133 = xc_math::exp(-C2132) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C2134 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2135 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C2136 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2134 * C2135;
        const double C2137 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2138 =
            4. * (C2136 + xc_math::pow(C2137, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C2139 =
            C2133 * C2138 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C2140 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2141 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2140, 2);
        const double C2142 = C2126 / (2. * (xc_math::pow(2., C49) - 1.)) -
                             (C2131 - C2139) / xc_math::pow(4. * C2141, 2);
        const double C2143 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2144 = xc_math::exp(-C2143) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C2145 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2146 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C2147 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2145 * C2146;
        const double C2148 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2149 =
            4. * (C2147 + xc_math::pow(C2148, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C2150 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2151 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2150, 2);
        const double C2152 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(4. * C2151, 2);
        const double C2153 = C47 * C2142 * C146 + C147 * C47 * C2144 * C2149 / (4. * C2152);
        const double C2154 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2155 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2156 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2155) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2157 = C144 * C47 * (xc_math::exp(-C2154) * C81 + C2156) *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C2158 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2159 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2158, 2);
        const double C2160 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2161 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2162 =
            xc_math::exp(-C2161) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2163 = C81 * C2162 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2164 = C152 * C47 * (xc_math::exp(-C2160) + C2163) * C57 *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C2165 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2166 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2165, 2);
        const double C2167 = (C2153 - C2157 / (4. * C2159)) - C2164 / (4. * C2166);
        const double C2168 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2169 = C81 * -0.00081290825 * xc_math::exp(-C2168) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2170 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2171 = C57 * C81 * 0.0000006608198229 * xc_math::exp(-C2170) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2172 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2173 = xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81 *
                             (C2171 + C81 * -0.00081290825 * xc_math::exp(-C2172));
        const double C2174 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2175 =
            C57 * C81 * -0.00081290825 * xc_math::exp(-C2174) * xc_math::pow(C47, 7. / 6.) * C81;
        const double C2176 =
            xc_math::pow(2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2177 = C47 * (C2169 + (2 * C2173 - C2175 / xc_math::sqrt(C57)) / C2176);
        const double C2178 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2179 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2180 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2181 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2180) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2182 = (xc_math::exp(-C2179) * C81 + C2181) * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C60, C52 - 1);
        const double C2183 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2184 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2185 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2184) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2186 = (xc_math::exp(-C2183) * C81 + C2185) * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C59, C52 - 1);
        const double C2187 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2188 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2187, 2);
        const double C2189 = (C147 * C47 * C2182 + C146 * C47 * C2186) / (4. * C2188);
        const double C2190 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2191 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2192 =
            xc_math::exp(-C2191) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2193 = C81 * C2192 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2194 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2195 = -0.00081290825 * xc_math::exp(-C2194) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2196 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2197 = xc_math::exp(-C2196) * 0.00081290825 * xc_math::pow(C47, 7. / 6.);
        const double C2198 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2199 =
            xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * -0.00081290825 * xc_math::exp(-C2198);
        const double C2200 =
            0.00081290825 * C2199 / (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2201 = C81 * (C2197 / (2 * xc_math::sqrt(C57)) + C2200) /
                             xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2202 = C152 * C47 * ((xc_math::exp(-C2190) + C2193) + (C2195 + C2201) * C57);
        const double C2203 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2204 = ((C144 * C2177 / C2178 - C2189) + C2202 / C2203) * C166;
        const double C2205 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2206 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2207 =
            xc_math::exp(-C2206) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2208 = C81 * C2207 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2209 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2210 =
            xc_math::exp(-C2209) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2211 =
            C81 * -0.00081290825 * C2210 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2212 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2213 = xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81 * C57 *
                             (C2211 - 0.00081290825 * xc_math::exp(-C2212));
        const double C2214 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2215 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2214) * 2 *
                             xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2216 =
            xc_math::pow(2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2217 = (xc_math::exp(-C2205) + C2208) + (2 * C2213 - C2215) / C2216;
        const double C2218 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2219 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2220 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2221 =
            xc_math::exp(-C2220) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2222 = C81 * C2221 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2223 = (xc_math::exp(-C2219) + C2222) * C57 * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C60, C52 - 1);
        const double C2224 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2225 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2226 =
            xc_math::exp(-C2225) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2227 = C81 * C2226 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2228 = (xc_math::exp(-C2224) + C2227) * C57 * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C59, C52 - 1);
        const double C2229 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2230 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2229, 2);
        const double C2231 = (C147 * C47 * C2223 + C146 * C47 * C2228) / (4. * C2230);
        const double C2232 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2233 =
            xc_math::exp(-C2232) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2234 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2235 =
            xc_math::exp(-C2234) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2236 =
            0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C2235;
        const double C2237 = C81 * C2236 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2238 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2239 =
            xc_math::exp(-C2238) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2240 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2241 =
            xc_math::exp(-C2240) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2242 = C81 * C2241 * 2 * C81 * xc_math::pow(C47, 14. / 6.);
        const double C2243 =
            xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * (C2237 + C2239) - C2242;
        const double C2244 = C2233 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) +
                             C2243 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 4);
        const double C2245 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2246 =
            (C144 * C47 * C2217 / C2218 - C2231) + C152 * C47 * C2244 * C57 / C2245;
        const double C2247 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2248 = xc_math::exp(-C2247) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C2249 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2250 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2251 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2249 * C2250;
        const double C2252 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2253 =
            4. * (C2251 + xc_math::pow(C2252, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C2254 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2255 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2254, 2);
        const double C2256 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(4. * C2255, 2);
        const double C2257 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C2258 = C2257 * C51 * (C51 - 1) * xc_math::pow(C60, C51 - 2);
        const double C2259 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2260 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2259, 2);
        const double C2261 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2262 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C60, C52 - 2);
        const double C2263 = 4. * C2260 * xc_math::exp(-C2261) * C81 * C57 * C2262;
        const double C2264 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2265 = xc_math::exp(-C2264) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C2266 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2267 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2268 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2266 * C2267;
        const double C2269 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2270 =
            4. * (C2268 + xc_math::pow(C2269, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C2271 =
            C2265 * C2270 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C2272 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2273 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2272, 2);
        const double C2274 = C2258 / (2. * (xc_math::pow(2., C49) - 1.)) -
                             (C2263 - C2271) / xc_math::pow(4. * C2273, 2);
        const double C2275 = C146 * C47 * C2248 * C2253 / (4. * C2256) + C47 * C2274 * C147;
        const double C2276 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2277 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2278 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2277) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2279 = C144 * C47 * (xc_math::exp(-C2276) * C81 + C2278) *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2280 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2281 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2280, 2);
        const double C2282 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2283 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2284 =
            xc_math::exp(-C2283) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2285 = C81 * C2284 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2286 = C152 * C47 * (xc_math::exp(-C2282) + C2285) * C57 *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2287 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2288 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2287, 2);
        const double C2289 = (C2275 - C2279 / (4. * C2281)) - C2286 / (4. * C2288);
        matrix.upper[11] = ((C2167 * C168 + C2204) + C2246 * C174) + C2289 * C169;

        const double C2290 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C2291 = C2290 * C51 * (C51 - 1) * xc_math::pow(C59, C51 - 2);
        const double C2292 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2293 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2292, 2);
        const double C2294 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2295 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C59, C52 - 2);
        const double C2296 = 4. * C2293 * xc_math::exp(-C2294) * C81 * C57 * C2295;
        const double C2297 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2298 = xc_math::exp(-C2297) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C2299 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2300 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C2301 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2299 * C2300;
        const double C2302 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2303 =
            4. * (C2301 + xc_math::pow(C2302, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C2304 =
            C2298 * C2303 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C2305 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2306 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2305, 2);
        const double C2307 = C2291 / (2. * (xc_math::pow(2., C49) - 1.)) -
                             (C2296 - C2304) / xc_math::pow(4. * C2306, 2);
        const double C2308 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2309 = xc_math::exp(-C2308) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C2310 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2311 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C2312 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2310 * C2311;
        const double C2313 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2314 =
            4. * (C2312 + xc_math::pow(C2313, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C2315 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2316 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2315, 2);
        const double C2317 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(4. * C2316, 2);
        const double C2318 = C47 * C2307 * C158 + C159 * C47 * C2309 * C2314 / (4. * C2317);
        const double C2319 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2320 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2321 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2320) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2322 = C156 * C47 * (xc_math::exp(-C2319) * C81 + C2321) *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C2323 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2324 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2323, 2);
        const double C2325 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2326 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2327 =
            xc_math::exp(-C2326) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2328 = C81 * C2327 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2329 = C164 * C47 * (xc_math::exp(-C2325) + C2328) * C57 *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C2330 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2331 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2330, 2);
        const double C2332 = (C2318 - C2322 / (4. * C2324)) - C2329 / (4. * C2331);
        const double C2333 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2334 = C81 * -0.00081290825 * xc_math::exp(-C2333) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2335 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2336 = C57 * C81 * 0.0000006608198229 * xc_math::exp(-C2335) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2337 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2338 = xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81 *
                             (C2336 + C81 * -0.00081290825 * xc_math::exp(-C2337));
        const double C2339 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2340 =
            C57 * C81 * -0.00081290825 * xc_math::exp(-C2339) * xc_math::pow(C47, 7. / 6.) * C81;
        const double C2341 =
            xc_math::pow(2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2342 = C47 * (C2334 + (2 * C2338 - C2340 / xc_math::sqrt(C57)) / C2341);
        const double C2343 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2344 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2345 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2346 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2345) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2347 = (xc_math::exp(-C2344) * C81 + C2346) * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C60, C52 - 1);
        const double C2348 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2349 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2350 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2349) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2351 = (xc_math::exp(-C2348) * C81 + C2350) * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C59, C52 - 1);
        const double C2352 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2353 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2352, 2);
        const double C2354 = (C159 * C47 * C2347 + C158 * C47 * C2351) / (4. * C2353);
        const double C2355 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2356 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2357 =
            xc_math::exp(-C2356) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2358 = C81 * C2357 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2359 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2360 = -0.00081290825 * xc_math::exp(-C2359) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2361 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2362 = xc_math::exp(-C2361) * 0.00081290825 * xc_math::pow(C47, 7. / 6.);
        const double C2363 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2364 =
            xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * -0.00081290825 * xc_math::exp(-C2363);
        const double C2365 =
            0.00081290825 * C2364 / (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2366 = C81 * (C2362 / (2 * xc_math::sqrt(C57)) + C2365) /
                             xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2367 = C164 * C47 * ((xc_math::exp(-C2355) + C2358) + (C2360 + C2366) * C57);
        const double C2368 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2369 = ((C156 * C2342 / C2343 - C2354) + C2367 / C2368) * C156;
        const double C2370 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2371 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2372 =
            xc_math::exp(-C2371) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2373 = C81 * C2372 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2374 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2375 =
            xc_math::exp(-C2374) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2376 =
            C81 * -0.00081290825 * C2375 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2377 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2378 = xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81 * C57 *
                             (C2376 - 0.00081290825 * xc_math::exp(-C2377));
        const double C2379 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2380 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2379) * 2 *
                             xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2381 =
            xc_math::pow(2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2382 = (xc_math::exp(-C2370) + C2373) + (2 * C2378 - C2380) / C2381;
        const double C2383 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2384 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2385 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2386 =
            xc_math::exp(-C2385) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2387 = C81 * C2386 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2388 = (xc_math::exp(-C2384) + C2387) * C57 * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C60, C52 - 1);
        const double C2389 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2390 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2391 =
            xc_math::exp(-C2390) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2392 = C81 * C2391 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2393 = (xc_math::exp(-C2389) + C2392) * C57 * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C59, C52 - 1);
        const double C2394 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2395 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2394, 2);
        const double C2396 = (C159 * C47 * C2388 + C158 * C47 * C2393) / (4. * C2395);
        const double C2397 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2398 =
            xc_math::exp(-C2397) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2399 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2400 =
            xc_math::exp(-C2399) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2401 =
            0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C2400;
        const double C2402 = C81 * C2401 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2403 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2404 =
            xc_math::exp(-C2403) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2405 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2406 =
            xc_math::exp(-C2405) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2407 = C81 * C2406 * 2 * C81 * xc_math::pow(C47, 14. / 6.);
        const double C2408 =
            xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * (C2402 + C2404) - C2407;
        const double C2409 = C2398 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) +
                             C2408 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 4);
        const double C2410 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2411 =
            (C156 * C47 * C2382 / C2383 - C2396) + C164 * C47 * C2409 * C57 / C2410;
        const double C2412 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2413 = xc_math::exp(-C2412) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C2414 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2415 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2416 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2414 * C2415;
        const double C2417 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2418 =
            4. * (C2416 + xc_math::pow(C2417, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C2419 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2420 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2419, 2);
        const double C2421 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(4. * C2420, 2);
        const double C2422 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C2423 = C2422 * C51 * (C51 - 1) * xc_math::pow(C60, C51 - 2);
        const double C2424 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2425 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2424, 2);
        const double C2426 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2427 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C60, C52 - 2);
        const double C2428 = 4. * C2425 * xc_math::exp(-C2426) * C81 * C57 * C2427;
        const double C2429 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2430 = xc_math::exp(-C2429) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C2431 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2432 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2433 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2431 * C2432;
        const double C2434 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2435 =
            4. * (C2433 + xc_math::pow(C2434, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C2436 =
            C2430 * C2435 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C2437 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2438 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2437, 2);
        const double C2439 = C2423 / (2. * (xc_math::pow(2., C49) - 1.)) -
                             (C2428 - C2436) / xc_math::pow(4. * C2438, 2);
        const double C2440 = C158 * C47 * C2413 * C2418 / (4. * C2421) + C47 * C2439 * C159;
        const double C2441 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2442 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2443 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2442) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2444 = C156 * C47 * (xc_math::exp(-C2441) * C81 + C2443) *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2445 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2446 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2445, 2);
        const double C2447 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2448 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2449 =
            xc_math::exp(-C2448) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2450 = C81 * C2449 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2451 = C164 * C47 * (xc_math::exp(-C2447) + C2450) * C57 *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2452 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2453 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2452, 2);
        const double C2454 = (C2440 - C2444 / (4. * C2446)) - C2451 / (4. * C2453);
        matrix.upper[12] = ((C2332 * C158 + C2369) + C2411 * C164) + C2454 * C159;

        const double C2455 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C2456 = C2455 * C51 * (C51 - 1) * xc_math::pow(C59, C51 - 2);
        const double C2457 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2458 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2457, 2);
        const double C2459 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2460 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C59, C52 - 2);
        const double C2461 = 4. * C2458 * xc_math::exp(-C2459) * C81 * C57 * C2460;
        const double C2462 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2463 = xc_math::exp(-C2462) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C2464 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2465 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C2466 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2464 * C2465;
        const double C2467 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2468 =
            4. * (C2466 + xc_math::pow(C2467, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C2469 =
            C2463 * C2468 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C2470 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2471 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2470, 2);
        const double C2472 = C2456 / (2. * (xc_math::pow(2., C49) - 1.)) -
                             (C2461 - C2469) / xc_math::pow(4. * C2471, 2);
        const double C2473 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2474 = xc_math::exp(-C2473) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C2475 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2476 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C2477 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2475 * C2476;
        const double C2478 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2479 =
            4. * (C2477 + xc_math::pow(C2478, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C2480 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2481 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2480, 2);
        const double C2482 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(4. * C2481, 2);
        const double C2483 = C47 * C2472 * C158 + C159 * C47 * C2474 * C2479 / (4. * C2482);
        const double C2484 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2485 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2486 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2485) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2487 = C156 * C47 * (xc_math::exp(-C2484) * C81 + C2486) *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C2488 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2489 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2488, 2);
        const double C2490 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2491 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2492 =
            xc_math::exp(-C2491) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2493 = C81 * C2492 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2494 = C164 * C47 * (xc_math::exp(-C2490) + C2493) * C57 *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C2495 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2496 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2495, 2);
        const double C2497 = (C2483 - C2487 / (4. * C2489)) - C2494 / (4. * C2496);
        const double C2498 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2499 = C81 * -0.00081290825 * xc_math::exp(-C2498) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2500 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2501 = C57 * C81 * 0.0000006608198229 * xc_math::exp(-C2500) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2502 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2503 = xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81 *
                             (C2501 + C81 * -0.00081290825 * xc_math::exp(-C2502));
        const double C2504 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2505 =
            C57 * C81 * -0.00081290825 * xc_math::exp(-C2504) * xc_math::pow(C47, 7. / 6.) * C81;
        const double C2506 =
            xc_math::pow(2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2507 = C47 * (C2499 + (2 * C2503 - C2505 / xc_math::sqrt(C57)) / C2506);
        const double C2508 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2509 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2510 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2511 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2510) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2512 = (xc_math::exp(-C2509) * C81 + C2511) * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C60, C52 - 1);
        const double C2513 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2514 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2515 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2514) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2516 = (xc_math::exp(-C2513) * C81 + C2515) * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C59, C52 - 1);
        const double C2517 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2518 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2517, 2);
        const double C2519 = (C159 * C47 * C2512 + C158 * C47 * C2516) / (4. * C2518);
        const double C2520 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2521 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2522 =
            xc_math::exp(-C2521) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2523 = C81 * C2522 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2524 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2525 = -0.00081290825 * xc_math::exp(-C2524) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2526 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2527 = xc_math::exp(-C2526) * 0.00081290825 * xc_math::pow(C47, 7. / 6.);
        const double C2528 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2529 =
            xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * -0.00081290825 * xc_math::exp(-C2528);
        const double C2530 =
            0.00081290825 * C2529 / (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2531 = C81 * (C2527 / (2 * xc_math::sqrt(C57)) + C2530) /
                             xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2532 = C164 * C47 * ((xc_math::exp(-C2520) + C2523) + (C2525 + C2531) * C57);
        const double C2533 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2534 = ((C156 * C2507 / C2508 - C2519) + C2532 / C2533) * C166;
        const double C2535 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2536 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2537 =
            xc_math::exp(-C2536) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2538 = C81 * C2537 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2539 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2540 =
            xc_math::exp(-C2539) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2541 =
            C81 * -0.00081290825 * C2540 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2542 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2543 = xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81 * C57 *
                             (C2541 - 0.00081290825 * xc_math::exp(-C2542));
        const double C2544 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2545 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2544) * 2 *
                             xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2546 =
            xc_math::pow(2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2547 = (xc_math::exp(-C2535) + C2538) + (2 * C2543 - C2545) / C2546;
        const double C2548 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2549 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2550 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2551 =
            xc_math::exp(-C2550) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2552 = C81 * C2551 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2553 = (xc_math::exp(-C2549) + C2552) * C57 * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C60, C52 - 1);
        const double C2554 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2555 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2556 =
            xc_math::exp(-C2555) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2557 = C81 * C2556 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2558 = (xc_math::exp(-C2554) + C2557) * C57 * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C59, C52 - 1);
        const double C2559 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2560 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2559, 2);
        const double C2561 = (C159 * C47 * C2553 + C158 * C47 * C2558) / (4. * C2560);
        const double C2562 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2563 =
            xc_math::exp(-C2562) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2564 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2565 =
            xc_math::exp(-C2564) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2566 =
            0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C2565;
        const double C2567 = C81 * C2566 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2568 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2569 =
            xc_math::exp(-C2568) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2570 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2571 =
            xc_math::exp(-C2570) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2572 = C81 * C2571 * 2 * C81 * xc_math::pow(C47, 14. / 6.);
        const double C2573 =
            xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * (C2567 + C2569) - C2572;
        const double C2574 = C2563 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) +
                             C2573 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 4);
        const double C2575 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2576 =
            (C156 * C47 * C2547 / C2548 - C2561) + C164 * C47 * C2574 * C57 / C2575;
        const double C2577 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2578 = xc_math::exp(-C2577) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C2579 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2580 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2581 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2579 * C2580;
        const double C2582 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2583 =
            4. * (C2581 + xc_math::pow(C2582, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C2584 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2585 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2584, 2);
        const double C2586 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(4. * C2585, 2);
        const double C2587 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C2588 = C2587 * C51 * (C51 - 1) * xc_math::pow(C60, C51 - 2);
        const double C2589 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2590 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2589, 2);
        const double C2591 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2592 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C60, C52 - 2);
        const double C2593 = 4. * C2590 * xc_math::exp(-C2591) * C81 * C57 * C2592;
        const double C2594 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2595 = xc_math::exp(-C2594) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C2596 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2597 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2598 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2596 * C2597;
        const double C2599 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2600 =
            4. * (C2598 + xc_math::pow(C2599, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C2601 =
            C2595 * C2600 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C2602 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2603 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2602, 2);
        const double C2604 = C2588 / (2. * (xc_math::pow(2., C49) - 1.)) -
                             (C2593 - C2601) / xc_math::pow(4. * C2603, 2);
        const double C2605 = C158 * C47 * C2578 * C2583 / (4. * C2586) + C47 * C2604 * C159;
        const double C2606 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2607 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2608 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2607) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2609 = C156 * C47 * (xc_math::exp(-C2606) * C81 + C2608) *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2610 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2611 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2610, 2);
        const double C2612 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2613 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2614 =
            xc_math::exp(-C2613) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2615 = C81 * C2614 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2616 = C164 * C47 * (xc_math::exp(-C2612) + C2615) * C57 *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2617 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2618 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2617, 2);
        const double C2619 = (C2605 - C2609 / (4. * C2611)) - C2616 / (4. * C2618);
        matrix.upper[13] = ((C2497 * C168 + C2534) + C2576 * C174) + C2619 * C169;

        const double C2620 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C2621 = C2620 * C51 * (C51 - 1) * xc_math::pow(C59, C51 - 2);
        const double C2622 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2623 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2622, 2);
        const double C2624 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2625 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C59, C52 - 2);
        const double C2626 = 4. * C2623 * xc_math::exp(-C2624) * C81 * C57 * C2625;
        const double C2627 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2628 = xc_math::exp(-C2627) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C2629 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2630 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C2631 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2629 * C2630;
        const double C2632 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2633 =
            4. * (C2631 + xc_math::pow(C2632, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C2634 =
            C2628 * C2633 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C2635 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2636 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2635, 2);
        const double C2637 = C2621 / (2. * (xc_math::pow(2., C49) - 1.)) -
                             (C2626 - C2634) / xc_math::pow(4. * C2636, 2);
        const double C2638 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2639 = xc_math::exp(-C2638) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C2640 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2641 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C2642 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2640 * C2641;
        const double C2643 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2644 =
            4. * (C2642 + xc_math::pow(C2643, 2) * C52 * xc_math::pow(C59, C52 - 1));
        const double C2645 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2646 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2645, 2);
        const double C2647 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(4. * C2646, 2);
        const double C2648 = C47 * C2637 * C168 + C169 * C47 * C2639 * C2644 / (4. * C2647);
        const double C2649 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2650 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2651 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2650) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2652 = C166 * C47 * (xc_math::exp(-C2649) * C81 + C2651) *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C2653 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2654 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2653, 2);
        const double C2655 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2656 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2657 =
            xc_math::exp(-C2656) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2658 = C81 * C2657 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2659 = C174 * C47 * (xc_math::exp(-C2655) + C2658) * C57 *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C59, C52 - 1);
        const double C2660 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2661 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2660, 2);
        const double C2662 = (C2648 - C2652 / (4. * C2654)) - C2659 / (4. * C2661);
        const double C2663 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2664 = C81 * -0.00081290825 * xc_math::exp(-C2663) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2665 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2666 = C57 * C81 * 0.0000006608198229 * xc_math::exp(-C2665) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2667 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2668 = xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81 *
                             (C2666 + C81 * -0.00081290825 * xc_math::exp(-C2667));
        const double C2669 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2670 =
            C57 * C81 * -0.00081290825 * xc_math::exp(-C2669) * xc_math::pow(C47, 7. / 6.) * C81;
        const double C2671 =
            xc_math::pow(2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2672 = C47 * (C2664 + (2 * C2668 - C2670 / xc_math::sqrt(C57)) / C2671);
        const double C2673 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2674 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2675 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2676 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2675) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2677 = (xc_math::exp(-C2674) * C81 + C2676) * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C60, C52 - 1);
        const double C2678 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2679 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2680 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2679) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2681 = (xc_math::exp(-C2678) * C81 + C2680) * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C59, C52 - 1);
        const double C2682 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2683 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2682, 2);
        const double C2684 = (C169 * C47 * C2677 + C168 * C47 * C2681) / (4. * C2683);
        const double C2685 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2686 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2687 =
            xc_math::exp(-C2686) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2688 = C81 * C2687 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2689 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2690 = -0.00081290825 * xc_math::exp(-C2689) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2691 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2692 = xc_math::exp(-C2691) * 0.00081290825 * xc_math::pow(C47, 7. / 6.);
        const double C2693 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2694 =
            xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * -0.00081290825 * xc_math::exp(-C2693);
        const double C2695 =
            0.00081290825 * C2694 / (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2696 = C81 * (C2692 / (2 * xc_math::sqrt(C57)) + C2695) /
                             xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2697 = C174 * C47 * ((xc_math::exp(-C2685) + C2688) + (C2690 + C2696) * C57);
        const double C2698 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2699 = ((C166 * C2672 / C2673 - C2684) + C2697 / C2698) * C166;
        const double C2700 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2701 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2702 =
            xc_math::exp(-C2701) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2703 = C81 * C2702 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2704 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2705 =
            xc_math::exp(-C2704) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2706 =
            C81 * -0.00081290825 * C2705 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2707 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2708 = xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81 * C57 *
                             (C2706 - 0.00081290825 * xc_math::exp(-C2707));
        const double C2709 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2710 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2709) * 2 *
                             xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2711 =
            xc_math::pow(2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2712 = (xc_math::exp(-C2700) + C2703) + (2 * C2708 - C2710) / C2711;
        const double C2713 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2714 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2715 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2716 =
            xc_math::exp(-C2715) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2717 = C81 * C2716 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2718 = (xc_math::exp(-C2714) + C2717) * C57 * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C60, C52 - 1);
        const double C2719 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2720 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2721 =
            xc_math::exp(-C2720) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2722 = C81 * C2721 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2723 = (xc_math::exp(-C2719) + C2722) * C57 * xc_math::pow(C47, 7. / 3.) *
                             C52 * xc_math::pow(C59, C52 - 1);
        const double C2724 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2725 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2724, 2);
        const double C2726 = (C169 * C47 * C2718 + C168 * C47 * C2723) / (4. * C2725);
        const double C2727 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2728 =
            xc_math::exp(-C2727) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2729 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2730 =
            xc_math::exp(-C2729) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2731 =
            0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C2730;
        const double C2732 = C81 * C2731 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2733 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2734 =
            xc_math::exp(-C2733) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2735 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2736 =
            xc_math::exp(-C2735) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2737 = C81 * C2736 * 2 * C81 * xc_math::pow(C47, 14. / 6.);
        const double C2738 =
            xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) * (C2732 + C2734) - C2737;
        const double C2739 = C2728 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2) +
                             C2738 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 4);
        const double C2740 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2741 =
            (C166 * C47 * C2712 / C2713 - C2726) + C174 * C47 * C2739 * C57 / C2740;
        const double C2742 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2743 = xc_math::exp(-C2742) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C59, C52 - 1);
        const double C2744 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2745 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2746 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2744 * C2745;
        const double C2747 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2748 =
            4. * (C2746 + xc_math::pow(C2747, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C2749 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2750 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2749, 2);
        const double C2751 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(4. * C2750, 2);
        const double C2752 = C79 - 0.0843 / ((1.3981 * xc_math::sqrt(C63) + 0.2611 * C63) + 1.);
        const double C2753 = C2752 * C51 * (C51 - 1) * xc_math::pow(C60, C51 - 2);
        const double C2754 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2755 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2754, 2);
        const double C2756 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2757 =
            xc_math::pow(C47, 7. / 3.) * C52 * (C52 - 1) * xc_math::pow(C60, C52 - 2);
        const double C2758 = 4. * C2755 * xc_math::exp(-C2756) * C81 * C57 * C2757;
        const double C2759 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2760 = xc_math::exp(-C2759) * C81 * C57 * xc_math::pow(C47, 7. / 3.) * C52 *
                             xc_math::pow(C60, C52 - 1);
        const double C2761 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2762 = 2 * xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2763 =
            xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) * C2761 * C2762;
        const double C2764 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2765 =
            4. * (C2763 + xc_math::pow(C2764, 2) * C52 * xc_math::pow(C60, C52 - 1));
        const double C2766 =
            C2760 * C2765 /
            (4. * xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.));
        const double C2767 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2768 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2767, 2);
        const double C2769 = C2753 / (2. * (xc_math::pow(2., C49) - 1.)) -
                             (C2758 - C2766) / xc_math::pow(4. * C2768, 2);
        const double C2770 = C168 * C47 * C2743 * C2748 / (4. * C2751) + C47 * C2769 * C169;
        const double C2771 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2772 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2773 = C57 * C81 * -0.00081290825 * xc_math::exp(-C2772) /
                             (2 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.) * C81);
        const double C2774 = C166 * C47 * (xc_math::exp(-C2771) * C81 + C2773) *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2775 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2776 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2775, 2);
        const double C2777 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2778 =
            0.00081290825 * xc_math::sqrt(C57) / (xc_math::pow(C47, 7. / 6.) * C81);
        const double C2779 =
            xc_math::exp(-C2778) * 0.00081290825 * xc_math::sqrt(C57) * xc_math::pow(C47, 7. / 6.);
        const double C2780 = C81 * C2779 / xc_math::pow(xc_math::pow(C47, 7. / 6.) * C81, 2);
        const double C2781 = C174 * C47 * (xc_math::exp(-C2777) + C2780) * C57 *
                             xc_math::pow(C47, 7. / 3.) * C52 * xc_math::pow(C60, C52 - 1);
        const double C2782 = xc_math::pow(C47, 7. / 3.) *
                             xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.);
        const double C2783 = xc_math::sqrt((xc_math::pow(C59, C52) + xc_math::pow(C60, C52)) / 2.) *
                             xc_math::pow(C2782, 2);
        const double C2784 = (C2770 - C2774 / (4. * C2776)) - C2781 / (4. * C2783);
        matrix.upper[14] = ((C2662 * C168 + C2699) + C2741 * C174) + C2784 * C169;

    } else
    {
        const double C2785 = 2. * sigmaAb;
        const double C2786 = rhoA + rhoB;
        const double C2787 = rhoA - rhoB;
        const double C2788 = 1. / 3.;
        const double C2789 = 2. / 3.;
        const double C2790 = 4. / 3.;
        const double C2791 = 5. / 3.;
        const double C2792 = 0.9999999999999999 * C2787;
        const double C2793 = Pi * C2786;
        const double C2794 = sigmaAa + C2785;
        const double C2795 = 4. * C2793;
        const double C2796 = C2794 + sigmaBb;
        const double C2797 = C2792 / C2786;
        const double C2798 = C2797 + 1.;
        const double C2799 = 1. - C2797;
        const double C2800 = 0.22167 / C2795;
        const double C2801 = 3. / C2795;
        const double C2802 = xc_math::pow(C2801, C2788);
        const double C2803 = xc_math::pow(C2801, C2789);
        const double C2804 = 7.389e-6 * C2803;
        const double C2805 = 0.0116 * C2802;
        const double C2806 = 0.023266 * C2802;
        const double C2807 = 0.472 * C2803;
        const double C2808 = 8.723 * C2802;
        const double C2809 = xc_math::log(C2802);
        const double C2810 = 0.0311 * C2809;
        const double C2811 = C2802 * C2809;
        const double C2812 = C2806 + C2804;
        const double C2813 = C2808 + C2807;
        const double C2814 = 0.0020 * C2811;
        const double C2815 = C2812 + 0.002568;
        const double C2816 = C2813 + C2800;
        const double C2817 = C2810 + C2814;
        const double C2818 = C2816 + 1.;
        const double C2819 = C2817 - 0.048;
        const double C2820 = C2815 / C2818;
        const double C2821 = C2820 + 0.001667;
        const double C2822 = C2819 - C2805;
        const double C2824 = 1;
        const double C2825 = 1;
        const double C2826 = 0.9999999999999999 * C2825 + 0.;
        const double C2827 = Pi * C2824;
        const double C2828 = 4. * C2827;
        const double C2829 = C2826 / C2786 - C2824 * C2792 / xc_math::pow(C2786, 2);
        const double C2830 = C2829;
        const double C2831 = -C2829;
        const double C2832 = -0.22167 * C2828 / xc_math::pow(C2795, 2);
        const double C2833 = -3. * C2828 / xc_math::pow(C2795, 2);
        const double C2834 = C2788 * xc_math::pow(C2801, C2788 - 1) * C2833;
        const double C2835 = C2789 * xc_math::pow(C2801, C2789 - 1) * C2833;
        const double C2836 = 0.7389e-5 * C2835 + 0.;
        const double C2837 = 0.0116 * C2834;
        const double C2838 = 0.023266 * C2834;
        const double C2839 = 0.472 * C2835;
        const double C2840 = 8.723 * C2834;
        const double C2841 = C2834 / C2802;
        const double C2842 = 0.0311 * C2841;
        const double C2843 = C2809 * C2834 + C2802 * C2841;
        const double C2844 = C2838 + C2836;
        const double C2845 = C2840 + C2839;
        const double C2846 = 0.002 * C2843;
        const double C2847 = C2844;
        const double C2848 = C2845 + C2832;
        const double C2849 = C2842 + C2846;
        const double C2850 = C2848;
        const double C2851 = C2849;
        const double C2852 = C2847 / C2818 - C2850 * C2815 / xc_math::pow(C2818, 2);
        const double C2853 = C2852;
        const double C2854 = C2851 - C2837;
        const double C2919 = 0.;
        const double C2920 =
            (C2919 / C2786 + ((-C2826) / xc_math::pow(C2786, 2) -
                              (-C2824 * C2792 * 2 * C2786) / xc_math::pow(C2786, 4)) *
                                 C2824) -
            C2826 * C2824 / xc_math::pow(C2786, 2);
        const double C2921 = C2920;
        const double C2922 = -C2920;
        const double C2923 = (-C2828 * -0.22167 * C2828 * 2 * C2795) / xc_math::pow(C2795, 4);
        const double C2924 = (-C2828 * -3. * C2828 * 2 * C2795) / xc_math::pow(C2795, 4);
        const double C2925 =
            C2788 * (C2788 - 1) * xc_math::pow(C2801, C2788 - 2) * xc_math::pow(C2833, 2) +
            C2788 * xc_math::pow(C2801, C2788 - 1) * C2924;
        const double C2926 =
            C2789 * (C2789 - 1) * xc_math::pow(C2801, C2789 - 2) * xc_math::pow(C2833, 2) +
            C2789 * xc_math::pow(C2801, C2789 - 1) * C2924;
        const double C2927 = 0.7389e-5 * C2926 + 0.;
        const double C2928 = 0.0116 * C2925;
        const double C2929 = 0.023266 * C2925;
        const double C2930 = 0.472 * C2926;
        const double C2931 = 8.723 * C2925;
        const double C2932 = C2925 / C2802 - xc_math::pow(C2834, 2) / xc_math::pow(C2802, 2);
        const double C2933 = 0.0311 * C2932;
        const double C2934 = ((C2834 * C2841 + C2809 * C2925) + C2841 * C2834) + C2802 * C2932;
        const double C2935 = C2929 + C2927;
        const double C2936 = C2931 + C2930;
        const double C2937 = 0.002 * C2934;
        const double C2938 = C2935;
        const double C2939 = C2936 + C2923;
        const double C2940 = C2933 + C2937;
        const double C2941 = C2939;
        const double C2942 = C2940;
        const double C2943 =
            ((C2938 / C2818 + ((-C2847) / xc_math::pow(C2818, 2) -
                               (-C2850 * C2815 * 2 * C2818) / xc_math::pow(C2818, 4)) *
                                  C2850) -
             C2941 * C2815 / xc_math::pow(C2818, 2)) -
            C2847 * C2850 / xc_math::pow(C2818, 2);
        const double C2944 = C2943;
        const double C2945 = C2942 - C2928;
        const double C2946 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C2947 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C2948 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C2949 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, -5. / 6.);
        const double C2950 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C2951 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C2952 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C2953 = 0.00081290825 * C2950 * xc_math::exp(-C2951) * 0.00081290825 * C2952;
        const double C2954 = C2953 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C2955 = C2821 * (xc_math::exp(-C2948) * 0.00081290825 * C2949 / 6. + C2954);
        const double C2956 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C2957 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C2958 = C2796 * C2821 * xc_math::exp(-C2956) * 0.00081290825 * C2957;
        const double C2959 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C2960 = xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) *
                             (C2947 * C2796 * C2955 + C2958 * C2959 / 3.);
        const double C2961 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C2962 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C2963 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C2964 = C2796 * C2821 * xc_math::exp(-C2962) * 0.00081290825 * C2963;
        const double C2965 =
            xc_math::pow(C2786, 7. / 6.) * C2821 * 2 * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C2966 = 6. * C2960 - C2961 * C2964 * 6. * C2965 / 6.;
        const double C2967 =
            C2966 / xc_math::pow(6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2), 2);
        const double C2968 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C2969 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 28. *
            xc_math::pow(C2786, 1. / 3.);
        const double C2970 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C2971 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C2972 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C2973 = C2796 * C2821 * xc_math::exp(-C2971) * 0.00081290825 * C2972;
        const double C2974 =
            C2970 * C2973 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C2975 = xc_math::exp(-C2968) * C2821 * C2796 * C2969 / 3. + C2974;
        const double C2976 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C2977 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C2978 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C2979 = C2796 * C2821 * xc_math::exp(-C2977) * 0.00081290825 * C2978;
        const double C2980 =
            C2976 * C2979 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C2981 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C2982 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C2983 = C2980 - xc_math::exp(-C2981) * C2821 * C2796 * C2982 / 3.;
        const double C2984 = xc_math::pow(C2946, 2) * (C2786 * (C2967 - C2975 / 3.) + C2983);
        const double C2985 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C2986 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C2987 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C2988 = C2796 * C2821 * xc_math::exp(-C2986) * 0.00081290825 * C2987;
        const double C2989 =
            C2985 * C2988 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C2990 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C2991 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C2992 = C2989 - xc_math::exp(-C2990) * C2821 * C2796 * C2991 / 3.;
        const double C2993 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C2994 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C2995 = C2984 - C2786 * C2992 * C2993 * 2 * C2994 / 3.;
        const double C2996 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C2997 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C2998 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C2999 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3000 = C2796 * C2821 * xc_math::exp(-C2998) * 0.00081290825 * C2999;
        const double C3001 =
            C2997 * C3000 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3002 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3003 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3004 = C3001 - xc_math::exp(-C3002) * C2821 * C2796 * C3003 / 3.;
        const double C3005 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3006 =
            (C2995 / xc_math::pow(C2996, 4) + C3004 / xc_math::pow(C3005, 2)) * C2824;
        const double C3007 = (2. - (xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790))) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3008 =
            C2841 * 0.01555 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3009 =
            (C3006 + (C3007 + 1) * C2854) + C3008 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3010 =
            C2843 * 0.0007 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3011 =
            C2834 * -0.0048 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3012 = (C3009 + C3010 / (2. * (xc_math::pow(2., C2788) - 1.))) +
                             C3011 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3013 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C3014 = (C3013 - C2822) * C2790 * xc_math::pow(C2798, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3015 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3016 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3017 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3018 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3017, 2);
        const double C3019 = xc_math::exp(-C3015) * C2821 * C2796 * C3016 / (4. * C3018);
        const double C3020 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3021 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3020, 2);
        const double C3022 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3023 =
            C2791 * xc_math::pow(C2798, C2791 - 1) * 7. * xc_math::pow(C2786, 4. / 3.);
        const double C3024 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3025 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3026 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3027 = C2796 * C2821 * xc_math::exp(-C3025) * 0.00081290825 * C3026;
        const double C3028 =
            C3024 * C3027 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3029 = xc_math::exp(-C3022) * C2821 * C2796 * C3023 / 3. + C3028;
        const double C3030 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3031 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3032 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3033 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3034 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C3032 *
            2 * C3033;
        const double C3035 = xc_math::exp(-C3030) * C2821 * C2796 * C3031 * 4. * C3034;
        const double C3036 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3037 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3036, 2);
        const double C3038 =
            C2786 * (4. * C3021 * C3029 - C3035 / 3.) / xc_math::pow(4. * C3037, 2);
        const double C3039 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C3040 = (C3039 - C2822) * C2790 * xc_math::pow(C2799, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3041 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3042 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3043 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3044 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3043, 2);
        const double C3045 = xc_math::exp(-C3041) * C2821 * C2796 * C3042 / (4. * C3044);
        const double C3046 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3047 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3046, 2);
        const double C3048 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3049 =
            C2791 * xc_math::pow(C2799, C2791 - 1) * 7. * xc_math::pow(C2786, 4. / 3.);
        const double C3050 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3051 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3052 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3053 = C2796 * C2821 * xc_math::exp(-C3051) * 0.00081290825 * C3052;
        const double C3054 =
            C3050 * C3053 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3055 = xc_math::exp(-C3048) * C2821 * C2796 * C3049 / 3. + C3054;
        const double C3056 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3057 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3058 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3059 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3060 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C3058 *
            2 * C3059;
        const double C3061 = xc_math::exp(-C3056) * C2821 * C2796 * C3057 * 4. * C3060;
        const double C3062 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3063 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3062, 2);
        const double C3064 =
            C2786 * (4. * C3047 * C3055 - C3061 / 3.) / xc_math::pow(4. * C3063, 2);
        const double C3065 =
            (C3012 + ((C3014 - C3019) - C3038) * C2830) + ((C3040 - C3045) - C3064) * C2831;
        const double C3066 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3067 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3068 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3069 = xc_math::exp(-C3067) * 0.00081290825 * C3068 /
                             (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3070 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3071 =
            0.00081290825 * xc_math::sqrt(C2796) * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3072 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3073 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3074 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) *
                             xc_math::exp(-C3072) * 0.00081290825 * C3073;
        const double C3075 =
            0.00081290825 * C3074 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3076 = xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) * C2821 *
                             (xc_math::exp(-C3070) * C3071 / 6. + C3075);
        const double C3077 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3078 = xc_math::exp(-C3077) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3079 =
            xc_math::pow(C2786, 7. / 6.) * C2821 * 2 * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3080 = (C3076 - C2821 * C3078 * C3079 / 6.) /
                             xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 4);
        const double C3081 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3082 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3083 = xc_math::exp(-C3082) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3084 = C2821 * C3083 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3085 =
            C2786 * (C3069 + C3080) * C2796 + (xc_math::exp(-C3081) + C3084) * C2796;
        const double C3086 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3087 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3088 = xc_math::exp(-C3087) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3089 = C2821 * C3088 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3090 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3091 = C2853 * C2786 * (xc_math::exp(-C3086) + C3089) * C2796 * C3090;
        const double C3092 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3093 = (C3066 * C2853 * C3085 - C3091 / 3.) / xc_math::pow(C3092, 2);
        const double C3094 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3095 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3096 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3097 = C2796 * C2821 * xc_math::exp(-C3095) * 0.00081290825 * C3096;
        const double C3098 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3099 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 6. *
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3100 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3101 = xc_math::pow(C2786, 4. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3102 =
            xc_math::exp(-C3100) * C2821 * C2796 * 7. * C3101 /
            (12. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C3103 =
            xc_math::pow(C3094, 2) * C2786 * (C3097 * C3098 / (4. * C3099) - C3102);
        const double C3104 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3105 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3106 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3107 = C2796 * C2821 * xc_math::exp(-C3105) * 0.00081290825 * C3106;
        const double C3108 =
            C3104 * C3107 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3109 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3110 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3111 = C3108 - xc_math::exp(-C3109) * C2821 * C2796 * C3110 / 3.;
        const double C3112 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3113 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3114 =
            C2786 * C3111 * C3112 * 2 * C3113 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C3115 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3116 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C3117 = (C3116 - C2822) * C2790 * xc_math::pow(C2798, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3118 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3119 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3120 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3121 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3120, 2);
        const double C3122 = xc_math::exp(-C3118) * C2821 * C2796 * C3119 / (4. * C3121);
        const double C3123 = ((C3103 - C3114) / xc_math::pow(C3115, 4) + (C3117 - C3122)) * C2824;
        const double C3124 = C2854 * C2786 * C2790 * xc_math::pow(C2798, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3125 = C2841 * C2786 * 0.01555 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C3126 = (C3123 - C3124) + C3125 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3127 = C2843 * C2786 * 0.0007 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C3128 = C2834 * C2786 * -0.0048 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C3129 = (C3126 + C3127 / (2. * (xc_math::pow(2., C2788) - 1.))) +
                             C3128 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3130 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C3131 = (C3130 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2798, C2790 - 2);
        const double C3132 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3133 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3132, 2);
        const double C3134 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3135 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2798, C2791 - 2);
        const double C3136 = C3133 * xc_math::exp(-C3134) * C2821 * C2796 * C3135;
        const double C3137 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3138 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3139 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3140 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3141 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C3139 *
            2 * C3140;
        const double C3142 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3143 =
            C3141 + xc_math::pow(C3142, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3144 = xc_math::exp(-C3137) * C2821 * C2796 * C3138 * 4. * C3143;
        const double C3145 =
            C3144 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C3146 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3147 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3146, 2);
        const double C3148 = C3131 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C3136 - C3145) / xc_math::pow(4. * C3147, 2);
        const double C3149 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3150 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3151 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3152 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3153 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C3151 *
            2 * C3152;
        const double C3154 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3155 =
            C3153 + xc_math::pow(C3154, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3156 = xc_math::exp(-C3149) * C2821 * C2796 * C3150 * 4. * C3155;
        const double C3157 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3158 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3157, 2);
        const double C3159 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C3158, 2);
        const double C3160 = (C3129 + C2786 * C3148 * C2830) + C2831 * C2786 * C3156 / (4. * C3159);
        const double C3161 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3162 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3163 = xc_math::exp(-C3162) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3164 = C2821 * C3163 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3165 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3166 = C2853 * C2786 * (xc_math::exp(-C3161) + C3164) * C2796 * C3165;
        const double C3167 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3168 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3167, 2);
        const double C3169 = (C3065 + C3093) * C2824 + (C3160 - C3166 / (4. * C3168)) * C2830;
        const double C3170 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3171 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3172 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3173 = C2796 * C2821 * xc_math::exp(-C3171) * 0.00081290825 * C3172;
        const double C3174 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3175 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 6. *
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3176 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3177 = xc_math::pow(C2786, 4. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3178 =
            xc_math::exp(-C3176) * C2821 * C2796 * 7. * C3177 /
            (12. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C3179 =
            xc_math::pow(C3170, 2) * C2786 * (C3173 * C3174 / (4. * C3175) - C3178);
        const double C3180 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3181 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3182 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3183 = C2796 * C2821 * xc_math::exp(-C3181) * 0.00081290825 * C3182;
        const double C3184 =
            C3180 * C3183 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3185 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3186 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3187 = C3184 - xc_math::exp(-C3185) * C2821 * C2796 * C3186 / 3.;
        const double C3188 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3189 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3190 =
            C2786 * C3187 * C3188 * 2 * C3189 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C3191 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3192 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C3193 = (C3192 - C2822) * C2790 * xc_math::pow(C2799, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3194 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3195 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3196 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3197 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3196, 2);
        const double C3198 = xc_math::exp(-C3194) * C2821 * C2796 * C3195 / (4. * C3197);
        const double C3199 = ((C3179 - C3190) / xc_math::pow(C3191, 4) + (C3193 - C3198)) * C2824;
        const double C3200 = C2854 * C2786 * C2790 * xc_math::pow(C2799, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3201 = C2841 * C2786 * 0.01555 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C3202 = (C3199 - C3200) + C3201 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3203 = C2843 * C2786 * 0.0007 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C3204 = C2834 * C2786 * -0.0048 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C3205 = (C3202 + C3203 / (2. * (xc_math::pow(2., C2788) - 1.))) +
                             C3204 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3206 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3207 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3208 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3209 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3210 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C3208 *
            2 * C3209;
        const double C3211 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3212 =
            C3210 + xc_math::pow(C3211, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3213 = xc_math::exp(-C3206) * C2821 * C2796 * C3207 * 4. * C3212;
        const double C3214 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3215 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3214, 2);
        const double C3216 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C3215, 2);
        const double C3217 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C3218 = (C3217 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2799, C2790 - 2);
        const double C3219 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3220 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3219, 2);
        const double C3221 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3222 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2799, C2791 - 2);
        const double C3223 = C3220 * xc_math::exp(-C3221) * C2821 * C2796 * C3222;
        const double C3224 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3225 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3226 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3227 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3228 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C3226 *
            2 * C3227;
        const double C3229 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3230 =
            C3228 + xc_math::pow(C3229, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3231 = xc_math::exp(-C3224) * C2821 * C2796 * C3225 * 4. * C3230;
        const double C3232 =
            C3231 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C3233 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3234 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3233, 2);
        const double C3235 = C3218 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C3223 - C3232) / xc_math::pow(4. * C3234, 2);
        const double C3236 = (C3205 + C2830 * C2786 * C3213 / (4. * C3216)) + C2786 * C3235 * C2831;
        const double C3237 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3238 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3239 = xc_math::exp(-C3238) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3240 = C2821 * C3239 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3241 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3242 = C2853 * C2786 * (xc_math::exp(-C3237) + C3240) * C2796 * C3241;
        const double C3243 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3244 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3243, 2);
        const double C3245 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3246 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3247 =
            0.00081290825 * xc_math::sqrt(C2796) * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3248 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3249 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3250 = xc_math::exp(-C3249) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3251 =
            0.00081290825 * C3248 * C3250 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3252 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3253 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3254 = C2821 * (xc_math::exp(-C3246) * C3247 + C3251) +
                             xc_math::exp(-C3252) * 0.00081290825 * C3253;
        const double C3255 =
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) * C3245 * C2796 * C3254;
        const double C3256 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3257 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3258 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3259 = C2796 * C2821 * xc_math::exp(-C3257) * 0.00081290825 * C3258;
        const double C3260 = C3256 * C3259 * 12. * C2821 * xc_math::pow(C2786, 14. / 6.);
        const double C3261 =
            (6. * C3255 - C3260) /
            xc_math::pow(6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2), 2);
        const double C3262 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3263 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3264 = xc_math::exp(-C3263) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3265 = C2821 * C3264 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3266 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3267 = C3261 - (xc_math::exp(-C3262) + C3265) * C2796 * C3266 / 3.;
        const double C3268 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3269 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3270 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3271 = xc_math::exp(-C3270) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3272 = C2821 * C3271 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3273 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3274 =
            C2786 * C3267 / xc_math::pow(C3268, 2) + (xc_math::exp(-C3269) + C3272) * C2796 / C3273;
        const double C3275 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3276 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3277 = xc_math::exp(-C3276) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3278 = C2821 * C3277 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3279 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3280 = C2830 * C2786 * (xc_math::exp(-C3275) + C3278) * C2796 * C3279;
        const double C3281 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3282 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3281, 2);
        const double C3283 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3284 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3285 = xc_math::exp(-C3284) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3286 = C2821 * C3285 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3287 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3288 = C2831 * C2786 * (xc_math::exp(-C3283) + C3286) * C2796 * C3287;
        const double C3289 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3290 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3289, 2);
        const double C3291 = (C3274 * C2824 - C3280 / (4. * C3282)) - C3288 / (4. * C3290);
        const double C3292 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3293 = xc_math::exp(-C3292) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3294 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3295 = xc_math::exp(-C3294) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3296 =
            0.00081290825 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C3295;
        const double C3297 = C2821 * C3296 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3298 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3299 = xc_math::exp(-C3298) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3300 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3301 = xc_math::exp(-C3300) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3302 = C2821 * C3301 * 2 * C2821 * xc_math::pow(C2786, 14. / 6.);
        const double C3303 =
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) * (C3297 + C3299) - C3302;
        const double C3304 = C3293 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) +
                             C3303 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 4);
        const double C3305 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3306 = (C3291 + C2853 * C2786 * C3304 * C2796 / C3305) * C2853;
        const double C3307 = (C3169 + (C3236 - C3242 / (4. * C3244)) * C2831) + C3306;
        const double C3308 = (2. - (xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790))) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3309 = C2830 * C2786 * C2790 * xc_math::pow(C2798, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3310 = C2831 * C2786 * C2790 * xc_math::pow(C2799, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3311 =
            C2824 * 0.01555 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3312 = C2830 * C2786 * 0.01555 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C3313 = C2831 * C2786 * 0.01555 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C3314 =
            C2841 * ((C3311 + C3312) + C3313) / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3315 = (C3307 + (((C3308 + 1) * C2824 - C3309) - C3310) * C2854) + C3314;
        const double C3316 =
            C2824 * 0.0007 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3317 = C2830 * C2786 * 0.0007 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C3318 = C2831 * C2786 * 0.0007 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C3319 =
            C2843 * ((C3316 + C3317) + C3318) / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3320 =
            C2824 * -0.0048 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3321 = C2830 * C2786 * -0.0048 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C3322 = C2831 * C2786 * -0.0048 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C3323 =
            C2834 * ((C3320 + C3321) + C3322) / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3324 = (2. - (xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790))) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3325 =
            C2786 * 0.01555 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3326 = (((C3315 + C3319) + C3323) + C2786 * (C3324 + 1) * C2945) +
                             C2932 * C3325 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3327 =
            C2786 * 0.0007 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3328 = C3326 + C2934 * C3327 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3329 =
            C2786 * -0.0048 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3330 = C3328 + C2925 * C3329 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3331 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C3332 = (C3331 - C2822) * C2790 * xc_math::pow(C2798, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3333 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3334 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3335 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3336 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3335, 2);
        const double C3337 = xc_math::exp(-C3333) * C2821 * C2796 * C3334 / (4. * C3336);
        const double C3338 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C3339 = (C3338 - C2822) * C2790 * xc_math::pow(C2799, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3340 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3341 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3342 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3343 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3342, 2);
        const double C3344 = xc_math::exp(-C3340) * C2821 * C2796 * C3341 / (4. * C3343);
        const double C3345 =
            (C3330 + C2786 * (C3332 - C3337) * C2921) + C2786 * (C3339 - C3344) * C2922;
        const double C3346 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3347 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3348 = xc_math::exp(-C3347) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3349 = C2821 * C3348 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3350 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3351 = C2944 * C2786 * (xc_math::exp(-C3346) + C3349) * C2796 / C3350;
        matrix.upper[0] = C3345 + C3351;

        const double C2855 = 1;
        const double C2856 = -1;
        const double C2857 = 0.9999999999999999 * C2856 + 0.;
        const double C2858 = Pi * C2855;
        const double C2859 = 4. * C2858;
        const double C2860 = C2857 / C2786 - C2855 * C2792 / xc_math::pow(C2786, 2);
        const double C2861 = C2860;
        const double C2862 = -C2860;
        const double C2863 = -0.22167 * C2859 / xc_math::pow(C2795, 2);
        const double C2864 = -3. * C2859 / xc_math::pow(C2795, 2);
        const double C2865 = C2788 * xc_math::pow(C2801, C2788 - 1) * C2864;
        const double C2866 = C2789 * xc_math::pow(C2801, C2789 - 1) * C2864;
        const double C2867 = 0.7389e-5 * C2866 + 0.;
        const double C2868 = 0.0116 * C2865;
        const double C2869 = 0.023266 * C2865;
        const double C2870 = 0.472 * C2866;
        const double C2871 = 8.723 * C2865;
        const double C2872 = C2865 / C2802;
        const double C2873 = 0.0311 * C2872;
        const double C2874 = C2809 * C2865 + C2802 * C2872;
        const double C2875 = C2869 + C2867;
        const double C2876 = C2871 + C2870;
        const double C2877 = 0.002 * C2874;
        const double C2878 = C2875;
        const double C2879 = C2876 + C2863;
        const double C2880 = C2873 + C2877;
        const double C2881 = C2879;
        const double C2882 = C2880;
        const double C2883 = C2878 / C2818 - C2881 * C2815 / xc_math::pow(C2818, 2);
        const double C2884 = C2883;
        const double C2885 = C2882 - C2868;
        const double C3352 = 0.;
        const double C3353 =
            (C3352 / C2786 + ((-C2826) / xc_math::pow(C2786, 2) -
                              (-C2824 * C2792 * 2 * C2786) / xc_math::pow(C2786, 4)) *
                                 C2855) -
            C2857 * C2824 / xc_math::pow(C2786, 2);
        const double C3354 = C3353;
        const double C3355 = -C3353;
        const double C3356 = (-C2859 * -0.22167 * C2828 * 2 * C2795) / xc_math::pow(C2795, 4);
        const double C3357 = (-C2859 * -3. * C2828 * 2 * C2795) / xc_math::pow(C2795, 4);
        const double C3358 = C2788 * (C2788 - 1) * xc_math::pow(C2801, C2788 - 2) * C2833 * C2864 +
                             C2788 * xc_math::pow(C2801, C2788 - 1) * C3357;
        const double C3359 = C2789 * (C2789 - 1) * xc_math::pow(C2801, C2789 - 2) * C2833 * C2864 +
                             C2789 * xc_math::pow(C2801, C2789 - 1) * C3357;
        const double C3360 = 0.7389e-5 * C3359 + 0.;
        const double C3361 = 0.0116 * C3358;
        const double C3362 = 0.023266 * C3358;
        const double C3363 = 0.472 * C3359;
        const double C3364 = 8.723 * C3358;
        const double C3365 = C3358 / C2802 - C2865 * C2834 / xc_math::pow(C2802, 2);
        const double C3366 = 0.0311 * C3365;
        const double C3367 = ((C2834 * C2872 + C2809 * C3358) + C2841 * C2865) + C2802 * C3365;
        const double C3368 = C3362 + C3360;
        const double C3369 = C3364 + C3363;
        const double C3370 = 0.002 * C3367;
        const double C3371 = C3368;
        const double C3372 = C3369 + C3356;
        const double C3373 = C3366 + C3370;
        const double C3374 = C3372;
        const double C3375 = C3373;
        const double C3376 =
            ((C3371 / C2818 + ((-C2847) / xc_math::pow(C2818, 2) -
                               (-C2850 * C2815 * 2 * C2818) / xc_math::pow(C2818, 4)) *
                                  C2881) -
             C3374 * C2815 / xc_math::pow(C2818, 2)) -
            C2878 * C2850 / xc_math::pow(C2818, 2);
        const double C3377 = C3376;
        const double C3378 = C3375 - C3361;
        const double C3379 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3380 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3381 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3382 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, -5. / 6.);
        const double C3383 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3384 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3385 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3386 = 0.00081290825 * C3383 * xc_math::exp(-C3384) * 0.00081290825 * C3385;
        const double C3387 = C3386 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3388 = C2821 * (xc_math::exp(-C3381) * 0.00081290825 * C3382 / 6. + C3387);
        const double C3389 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3390 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3391 = C2796 * C2821 * xc_math::exp(-C3389) * 0.00081290825 * C3390;
        const double C3392 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3393 = xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) *
                             (C3380 * C2796 * C3388 + C3391 * C3392 / 3.);
        const double C3394 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3395 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3396 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3397 = C2796 * C2821 * xc_math::exp(-C3395) * 0.00081290825 * C3396;
        const double C3398 =
            xc_math::pow(C2786, 7. / 6.) * C2821 * 2 * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3399 = 6. * C3393 - C3394 * C3397 * 6. * C3398 / 6.;
        const double C3400 =
            C3399 / xc_math::pow(6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2), 2);
        const double C3401 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3402 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 28. *
            xc_math::pow(C2786, 1. / 3.);
        const double C3403 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3404 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3405 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3406 = C2796 * C2821 * xc_math::exp(-C3404) * 0.00081290825 * C3405;
        const double C3407 =
            C3403 * C3406 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3408 = xc_math::exp(-C3401) * C2821 * C2796 * C3402 / 3. + C3407;
        const double C3409 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3410 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3411 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3412 = C2796 * C2821 * xc_math::exp(-C3410) * 0.00081290825 * C3411;
        const double C3413 =
            C3409 * C3412 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3414 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3415 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3416 = C3413 - xc_math::exp(-C3414) * C2821 * C2796 * C3415 / 3.;
        const double C3417 = xc_math::pow(C3379, 2) * (C2786 * (C3400 - C3408 / 3.) + C3416);
        const double C3418 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3419 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3420 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3421 = C2796 * C2821 * xc_math::exp(-C3419) * 0.00081290825 * C3420;
        const double C3422 =
            C3418 * C3421 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3423 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3424 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3425 = C3422 - xc_math::exp(-C3423) * C2821 * C2796 * C3424 / 3.;
        const double C3426 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3427 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3428 = C3417 - C2786 * C3425 * C3426 * 2 * C3427 / 3.;
        const double C3429 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3430 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3431 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3432 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3433 = C2796 * C2821 * xc_math::exp(-C3431) * 0.00081290825 * C3432;
        const double C3434 =
            C3430 * C3433 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3435 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3436 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3437 = C3434 - xc_math::exp(-C3435) * C2821 * C2796 * C3436 / 3.;
        const double C3438 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3439 =
            (C3428 / xc_math::pow(C3429, 4) + C3437 / xc_math::pow(C3438, 2)) * C2824;
        const double C3440 = (2. - (xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790))) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3441 =
            C2841 * 0.01555 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3442 =
            (C3439 + (C3440 + 1) * C2854) + C3441 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3443 =
            C2843 * 0.0007 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3444 =
            C2834 * -0.0048 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3445 = (C3442 + C3443 / (2. * (xc_math::pow(2., C2788) - 1.))) +
                             C3444 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3446 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C3447 = (C3446 - C2822) * C2790 * xc_math::pow(C2798, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3448 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3449 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3450 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3451 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3450, 2);
        const double C3452 = xc_math::exp(-C3448) * C2821 * C2796 * C3449 / (4. * C3451);
        const double C3453 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3454 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3453, 2);
        const double C3455 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3456 =
            C2791 * xc_math::pow(C2798, C2791 - 1) * 7. * xc_math::pow(C2786, 4. / 3.);
        const double C3457 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3458 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3459 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3460 = C2796 * C2821 * xc_math::exp(-C3458) * 0.00081290825 * C3459;
        const double C3461 =
            C3457 * C3460 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3462 = xc_math::exp(-C3455) * C2821 * C2796 * C3456 / 3. + C3461;
        const double C3463 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3464 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3465 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3466 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3467 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C3465 *
            2 * C3466;
        const double C3468 = xc_math::exp(-C3463) * C2821 * C2796 * C3464 * 4. * C3467;
        const double C3469 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3470 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3469, 2);
        const double C3471 =
            C2786 * (4. * C3454 * C3462 - C3468 / 3.) / xc_math::pow(4. * C3470, 2);
        const double C3472 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C3473 = (C3472 - C2822) * C2790 * xc_math::pow(C2799, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3474 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3475 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3476 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3477 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3476, 2);
        const double C3478 = xc_math::exp(-C3474) * C2821 * C2796 * C3475 / (4. * C3477);
        const double C3479 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3480 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3479, 2);
        const double C3481 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3482 =
            C2791 * xc_math::pow(C2799, C2791 - 1) * 7. * xc_math::pow(C2786, 4. / 3.);
        const double C3483 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3484 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3485 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3486 = C2796 * C2821 * xc_math::exp(-C3484) * 0.00081290825 * C3485;
        const double C3487 =
            C3483 * C3486 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3488 = xc_math::exp(-C3481) * C2821 * C2796 * C3482 / 3. + C3487;
        const double C3489 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3490 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3491 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3492 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3493 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C3491 *
            2 * C3492;
        const double C3494 = xc_math::exp(-C3489) * C2821 * C2796 * C3490 * 4. * C3493;
        const double C3495 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3496 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3495, 2);
        const double C3497 =
            C2786 * (4. * C3480 * C3488 - C3494 / 3.) / xc_math::pow(4. * C3496, 2);
        const double C3498 =
            (C3445 + ((C3447 - C3452) - C3471) * C2830) + ((C3473 - C3478) - C3497) * C2831;
        const double C3499 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3500 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3501 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3502 = xc_math::exp(-C3500) * 0.00081290825 * C3501 /
                             (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3503 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3504 =
            0.00081290825 * xc_math::sqrt(C2796) * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3505 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3506 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3507 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) *
                             xc_math::exp(-C3505) * 0.00081290825 * C3506;
        const double C3508 =
            0.00081290825 * C3507 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3509 = xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) * C2821 *
                             (xc_math::exp(-C3503) * C3504 / 6. + C3508);
        const double C3510 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3511 = xc_math::exp(-C3510) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3512 =
            xc_math::pow(C2786, 7. / 6.) * C2821 * 2 * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3513 = (C3509 - C2821 * C3511 * C3512 / 6.) /
                             xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 4);
        const double C3514 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3515 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3516 = xc_math::exp(-C3515) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3517 = C2821 * C3516 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3518 =
            C2786 * (C3502 + C3513) * C2796 + (xc_math::exp(-C3514) + C3517) * C2796;
        const double C3519 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3520 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3521 = xc_math::exp(-C3520) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3522 = C2821 * C3521 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3523 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3524 = C2853 * C2786 * (xc_math::exp(-C3519) + C3522) * C2796 * C3523;
        const double C3525 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3526 = (C3499 * C2853 * C3518 - C3524 / 3.) / xc_math::pow(C3525, 2);
        const double C3527 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3528 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3529 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3530 = C2796 * C2821 * xc_math::exp(-C3528) * 0.00081290825 * C3529;
        const double C3531 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3532 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 6. *
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3533 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3534 = xc_math::pow(C2786, 4. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3535 =
            xc_math::exp(-C3533) * C2821 * C2796 * 7. * C3534 /
            (12. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C3536 =
            xc_math::pow(C3527, 2) * C2786 * (C3530 * C3531 / (4. * C3532) - C3535);
        const double C3537 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3538 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3539 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3540 = C2796 * C2821 * xc_math::exp(-C3538) * 0.00081290825 * C3539;
        const double C3541 =
            C3537 * C3540 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3542 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3543 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3544 = C3541 - xc_math::exp(-C3542) * C2821 * C2796 * C3543 / 3.;
        const double C3545 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3546 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3547 =
            C2786 * C3544 * C3545 * 2 * C3546 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C3548 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3549 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C3550 = (C3549 - C2822) * C2790 * xc_math::pow(C2798, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3551 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3552 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3553 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3554 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3553, 2);
        const double C3555 = xc_math::exp(-C3551) * C2821 * C2796 * C3552 / (4. * C3554);
        const double C3556 = ((C3536 - C3547) / xc_math::pow(C3548, 4) + (C3550 - C3555)) * C2824;
        const double C3557 = C2854 * C2786 * C2790 * xc_math::pow(C2798, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3558 = C2841 * C2786 * 0.01555 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C3559 = (C3556 - C3557) + C3558 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3560 = C2843 * C2786 * 0.0007 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C3561 = C2834 * C2786 * -0.0048 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C3562 = (C3559 + C3560 / (2. * (xc_math::pow(2., C2788) - 1.))) +
                             C3561 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3563 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C3564 = (C3563 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2798, C2790 - 2);
        const double C3565 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3566 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3565, 2);
        const double C3567 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3568 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2798, C2791 - 2);
        const double C3569 = C3566 * xc_math::exp(-C3567) * C2821 * C2796 * C3568;
        const double C3570 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3571 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3572 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3573 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3574 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C3572 *
            2 * C3573;
        const double C3575 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3576 =
            C3574 + xc_math::pow(C3575, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3577 = xc_math::exp(-C3570) * C2821 * C2796 * C3571 * 4. * C3576;
        const double C3578 =
            C3577 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C3579 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3580 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3579, 2);
        const double C3581 = C3564 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C3569 - C3578) / xc_math::pow(4. * C3580, 2);
        const double C3582 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3583 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3584 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3585 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3586 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C3584 *
            2 * C3585;
        const double C3587 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3588 =
            C3586 + xc_math::pow(C3587, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3589 = xc_math::exp(-C3582) * C2821 * C2796 * C3583 * 4. * C3588;
        const double C3590 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3591 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3590, 2);
        const double C3592 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C3591, 2);
        const double C3593 = (C3562 + C2786 * C3581 * C2830) + C2831 * C2786 * C3589 / (4. * C3592);
        const double C3594 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3595 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3596 = xc_math::exp(-C3595) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3597 = C2821 * C3596 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3598 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3599 = C2853 * C2786 * (xc_math::exp(-C3594) + C3597) * C2796 * C3598;
        const double C3600 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3601 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3600, 2);
        const double C3602 = (C3498 + C3526) * C2855 + (C3593 - C3599 / (4. * C3601)) * C2861;
        const double C3603 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3604 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3605 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3606 = C2796 * C2821 * xc_math::exp(-C3604) * 0.00081290825 * C3605;
        const double C3607 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3608 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 6. *
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3609 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3610 = xc_math::pow(C2786, 4. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3611 =
            xc_math::exp(-C3609) * C2821 * C2796 * 7. * C3610 /
            (12. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C3612 =
            xc_math::pow(C3603, 2) * C2786 * (C3606 * C3607 / (4. * C3608) - C3611);
        const double C3613 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3614 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3615 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3616 = C2796 * C2821 * xc_math::exp(-C3614) * 0.00081290825 * C3615;
        const double C3617 =
            C3613 * C3616 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C3618 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3619 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3620 = C3617 - xc_math::exp(-C3618) * C2821 * C2796 * C3619 / 3.;
        const double C3621 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3622 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3623 =
            C2786 * C3620 * C3621 * 2 * C3622 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C3624 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3625 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C3626 = (C3625 - C2822) * C2790 * xc_math::pow(C2799, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3627 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3628 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3629 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3630 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3629, 2);
        const double C3631 = xc_math::exp(-C3627) * C2821 * C2796 * C3628 / (4. * C3630);
        const double C3632 = ((C3612 - C3623) / xc_math::pow(C3624, 4) + (C3626 - C3631)) * C2824;
        const double C3633 = C2854 * C2786 * C2790 * xc_math::pow(C2799, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3634 = C2841 * C2786 * 0.01555 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C3635 = (C3632 - C3633) + C3634 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3636 = C2843 * C2786 * 0.0007 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C3637 = C2834 * C2786 * -0.0048 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C3638 = (C3635 + C3636 / (2. * (xc_math::pow(2., C2788) - 1.))) +
                             C3637 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3639 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3640 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3641 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3642 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3643 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C3641 *
            2 * C3642;
        const double C3644 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3645 =
            C3643 + xc_math::pow(C3644, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3646 = xc_math::exp(-C3639) * C2821 * C2796 * C3640 * 4. * C3645;
        const double C3647 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3648 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3647, 2);
        const double C3649 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C3648, 2);
        const double C3650 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C3651 = (C3650 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2799, C2790 - 2);
        const double C3652 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3653 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3652, 2);
        const double C3654 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3655 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2799, C2791 - 2);
        const double C3656 = C3653 * xc_math::exp(-C3654) * C2821 * C2796 * C3655;
        const double C3657 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3658 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3659 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3660 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3661 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C3659 *
            2 * C3660;
        const double C3662 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3663 =
            C3661 + xc_math::pow(C3662, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3664 = xc_math::exp(-C3657) * C2821 * C2796 * C3658 * 4. * C3663;
        const double C3665 =
            C3664 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C3666 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3667 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3666, 2);
        const double C3668 = C3651 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C3656 - C3665) / xc_math::pow(4. * C3667, 2);
        const double C3669 = (C3638 + C2830 * C2786 * C3646 / (4. * C3649)) + C2786 * C3668 * C2831;
        const double C3670 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3671 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3672 = xc_math::exp(-C3671) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3673 = C2821 * C3672 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3674 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3675 = C2853 * C2786 * (xc_math::exp(-C3670) + C3673) * C2796 * C3674;
        const double C3676 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3677 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3676, 2);
        const double C3678 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3679 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3680 =
            0.00081290825 * xc_math::sqrt(C2796) * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3681 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3682 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3683 = xc_math::exp(-C3682) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3684 =
            0.00081290825 * C3681 * C3683 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3685 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3686 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3687 = C2821 * (xc_math::exp(-C3679) * C3680 + C3684) +
                             xc_math::exp(-C3685) * 0.00081290825 * C3686;
        const double C3688 =
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) * C3678 * C2796 * C3687;
        const double C3689 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3690 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3691 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C3692 = C2796 * C2821 * xc_math::exp(-C3690) * 0.00081290825 * C3691;
        const double C3693 = C3689 * C3692 * 12. * C2821 * xc_math::pow(C2786, 14. / 6.);
        const double C3694 =
            (6. * C3688 - C3693) /
            xc_math::pow(6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2), 2);
        const double C3695 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3696 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3697 = xc_math::exp(-C3696) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3698 = C2821 * C3697 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3699 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C3700 = C3694 - (xc_math::exp(-C3695) + C3698) * C2796 * C3699 / 3.;
        const double C3701 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3702 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3703 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3704 = xc_math::exp(-C3703) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3705 = C2821 * C3704 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3706 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3707 =
            C2786 * C3700 / xc_math::pow(C3701, 2) + (xc_math::exp(-C3702) + C3705) * C2796 / C3706;
        const double C3708 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3709 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3710 = xc_math::exp(-C3709) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3711 = C2821 * C3710 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3712 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3713 = C2830 * C2786 * (xc_math::exp(-C3708) + C3711) * C2796 * C3712;
        const double C3714 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3715 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3714, 2);
        const double C3716 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3717 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3718 = xc_math::exp(-C3717) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3719 = C2821 * C3718 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3720 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3721 = C2831 * C2786 * (xc_math::exp(-C3716) + C3719) * C2796 * C3720;
        const double C3722 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3723 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3722, 2);
        const double C3724 = (C3707 * C2824 - C3713 / (4. * C3715)) - C3721 / (4. * C3723);
        const double C3725 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3726 = xc_math::exp(-C3725) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3727 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3728 = xc_math::exp(-C3727) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3729 =
            0.00081290825 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C3728;
        const double C3730 = C2821 * C3729 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3731 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3732 = xc_math::exp(-C3731) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3733 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3734 = xc_math::exp(-C3733) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3735 = C2821 * C3734 * 2 * C2821 * xc_math::pow(C2786, 14. / 6.);
        const double C3736 =
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) * (C3730 + C3732) - C3735;
        const double C3737 = C3726 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) +
                             C3736 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 4);
        const double C3738 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3739 = (C3724 + C2853 * C2786 * C3737 * C2796 / C3738) * C2884;
        const double C3740 = (C3602 + (C3669 - C3675 / (4. * C3677)) * C2862) + C3739;
        const double C3741 = (2. - (xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790))) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3742 = C2830 * C2786 * C2790 * xc_math::pow(C2798, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3743 = C2831 * C2786 * C2790 * xc_math::pow(C2799, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3744 =
            C2824 * 0.01555 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3745 = C2830 * C2786 * 0.01555 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C3746 = C2831 * C2786 * 0.01555 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C3747 =
            C2872 * ((C3744 + C3745) + C3746) / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3748 = (C3740 + (((C3741 + 1) * C2824 - C3742) - C3743) * C2885) + C3747;
        const double C3749 =
            C2824 * 0.0007 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3750 = C2830 * C2786 * 0.0007 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C3751 = C2831 * C2786 * 0.0007 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C3752 =
            C2874 * ((C3749 + C3750) + C3751) / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3753 =
            C2824 * -0.0048 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3754 = C2830 * C2786 * -0.0048 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C3755 = C2831 * C2786 * -0.0048 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C3756 =
            C2865 * ((C3753 + C3754) + C3755) / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3757 = (2. - (xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790))) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3758 =
            C2786 * 0.01555 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3759 = (((C3748 + C3752) + C3756) + C2786 * (C3757 + 1) * C3378) +
                             C3365 * C3758 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3760 =
            C2786 * 0.0007 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3761 = C3759 + C3367 * C3760 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3762 =
            C2786 * -0.0048 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C3763 = C3761 + C3358 * C3762 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3764 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C3765 = (C3764 - C2822) * C2790 * xc_math::pow(C2798, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3766 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3767 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C3768 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3769 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3768, 2);
        const double C3770 = xc_math::exp(-C3766) * C2821 * C2796 * C3767 / (4. * C3769);
        const double C3771 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C3772 = (C3771 - C2822) * C2790 * xc_math::pow(C2799, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C3773 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3774 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C3775 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3776 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C3775, 2);
        const double C3777 = xc_math::exp(-C3773) * C2821 * C2796 * C3774 / (4. * C3776);
        const double C3778 =
            (C3763 + C2786 * (C3765 - C3770) * C3354) + C2786 * (C3772 - C3777) * C3355;
        const double C3779 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3780 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C3781 = xc_math::exp(-C3780) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C3782 = C2821 * C3781 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C3783 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C3784 = C3377 * C2786 * (xc_math::exp(-C3779) + C3782) * C2796 / C3783;
        matrix.upper[1] = C3778 + C3784;

        const double C3785 = -24. * Pi;
        const double C3786 = 0.88668 * Pi;
        const double C3787 = 2. * sigmaAb;
        const double C3788 = 12. * Pi;
        const double C3789 = rhoA + rhoB;
        const double C3790 = rhoA - rhoB;
        const double C3791 = -2. / 3.;
        const double C3792 = -1. / 3.;
        const double C3793 = 1. / 3.;
        const double C3794 = 2. / 3.;
        const double C3795 = 4. / 3.;
        const double C3796 = 5. / 3.;
        const double C3797 = 7. / 6.;
        const double C3798 = 0.9999999999999999 * C3789;
        const double C3799 = 0.9999999999999999 * C3790;
        const double C3800 = Pi * C3789;
        const double C3801 = sigmaAa + C3787;
        const double C3802 = xc_math::pow(C3789, C3795);
        const double C3803 = xc_math::pow(C3789, C3797);
        const double C3804 = 4. * C3800;
        const double C3805 = C3801 + sigmaBb;
        const double C3806 = C3798 - C3799;
        const double C3807 = C3799 / C3789;
        const double C3808 = C3807 + 1.;
        const double C3809 = 1. - C3807;
        const double C3810 = 0.22167 / C3804;
        const double C3811 = 3. / C3804;
        const double C3812 = xc_math::sqrt(C3805);
        const double C3813 = xc_math::pow(C3804, 2);
        const double C3814 = 0.00081290825 * C3812;
        const double C3815 = 3. * C3813;
        const double C3816 = C3786 / C3813;
        const double C3817 = xc_math::pow(C3808, C3796);
        const double C3818 = xc_math::pow(C3809, C3796);
        const double C3819 = xc_math::pow(C3811, C3791);
        const double C3820 = xc_math::pow(C3811, C3792);
        const double C3821 = xc_math::pow(C3811, C3793);
        const double C3822 = xc_math::pow(C3811, C3794);
        const double C3823 = 7.389e-6 * C3822;
        const double C3824 = 0.023266 * C3821;
        const double C3825 = 0.472 * C3822;
        const double C3826 = 8.723 * C3821;
        const double C3827 = C3819 * C3788;
        const double C3828 = C3820 * C3785;
        const double C3829 = C3817 + C3818;
        const double C3830 = -8.723 * C3827;
        const double C3831 = -0.023266 * C3827;
        const double C3832 = 7.389e-6 * C3828;
        const double C3833 = 0.472 * C3828;
        const double C3834 = C3824 + C3823;
        const double C3835 = C3826 + C3825;
        const double C3836 = C3829 / 2.;
        const double C3837 = C3830 + C3833;
        const double C3838 = C3831 + C3832;
        const double C3839 = C3834 + 0.002568;
        const double C3840 = C3835 + C3810;
        const double C3841 = xc_math::sqrt(C3836);
        const double C3842 = C3802 * C3841;
        const double C3843 = C3840 + 1.;
        const double C3844 = C3837 / C3815;
        const double C3845 = C3843 * C3838;
        const double C3846 = C3844 - C3816;
        const double C3847 = C3839 / C3843;
        const double C3848 = xc_math::pow(C3843, 2);
        const double C3849 = C3839 * C3846;
        const double C3850 = C3847 + 0.001667;
        const double C3851 = C3845 / C3815;
        const double C3852 = C3850 * C3803;
        const double C3853 = C3851 - C3849;
        const double C3854 = C3814 / C3852;
        const double C3855 = -C3854;
        const double C3856 = xc_math::exp(C3855);
        matrix.upper[2] =
            C3856 * (1. - C3814 / (2. * C3852)) *
                (C3842 * C3853 / C3848 - C3850 * (C3802 *
                                                      (xc_math::pow(C3808, C3794) * 5. * C3806 +
                                                       xc_math::pow(C3809, C3794) * -5. * C3806) /
                                                      (6. * xc_math::pow(C3789, 2) * 2 * C3841) +
                                                  C3841 * 4. * xc_math::pow(C3789, C3793) / 3.)) /
                xc_math::pow(C3842, 2) +
            C3850 * 0.00081290825 *
                (C3850 * 7. * xc_math::pow(C3789, 1. / 6.) / 6. + C3803 * C3853 / C3848) *
                (3. - C3854) * C3856 * C3812 / (2. * xc_math::pow(C3852, 2) * C3842);

        const double C3857 = -24. * Pi;
        const double C3858 = 0.88668 * Pi;
        const double C3859 = 2. * sigmaAb;
        const double C3860 = 12. * Pi;
        const double C3861 = rhoA + rhoB;
        const double C3862 = rhoA - rhoB;
        const double C3863 = -2. / 3.;
        const double C3864 = -1. / 3.;
        const double C3865 = 1. / 3.;
        const double C3866 = 2. / 3.;
        const double C3867 = 4. / 3.;
        const double C3868 = 5. / 3.;
        const double C3869 = 7. / 6.;
        const double C3870 = 0.9999999999999999 * C3861;
        const double C3871 = 0.9999999999999999 * C3862;
        const double C3872 = Pi * C3861;
        const double C3873 = sigmaAa + C3859;
        const double C3874 = xc_math::pow(C3861, C3867);
        const double C3875 = xc_math::pow(C3861, C3869);
        const double C3876 = 4. * C3872;
        const double C3877 = C3873 + sigmaBb;
        const double C3878 = C3870 - C3871;
        const double C3879 = C3871 / C3861;
        const double C3880 = C3879 + 1.;
        const double C3881 = 1. - C3879;
        const double C3882 = 0.22167 / C3876;
        const double C3883 = 3. / C3876;
        const double C3884 = xc_math::sqrt(C3877);
        const double C3885 = xc_math::pow(C3876, 2);
        const double C3886 = 0.00081290825 * C3884;
        const double C3887 = 3. * C3885;
        const double C3888 = C3858 / C3885;
        const double C3889 = xc_math::pow(C3880, C3868);
        const double C3890 = xc_math::pow(C3881, C3868);
        const double C3891 = xc_math::pow(C3883, C3863);
        const double C3892 = xc_math::pow(C3883, C3864);
        const double C3893 = xc_math::pow(C3883, C3865);
        const double C3894 = xc_math::pow(C3883, C3866);
        const double C3895 = 7.389e-6 * C3894;
        const double C3896 = 0.023266 * C3893;
        const double C3897 = 0.472 * C3894;
        const double C3898 = 8.723 * C3893;
        const double C3899 = C3891 * C3860;
        const double C3900 = C3892 * C3857;
        const double C3901 = C3889 + C3890;
        const double C3902 = -8.723 * C3899;
        const double C3903 = -0.023266 * C3899;
        const double C3904 = 7.389e-6 * C3900;
        const double C3905 = 0.472 * C3900;
        const double C3906 = C3896 + C3895;
        const double C3907 = C3898 + C3897;
        const double C3908 = C3901 / 2.;
        const double C3909 = C3902 + C3905;
        const double C3910 = C3903 + C3904;
        const double C3911 = C3906 + 0.002568;
        const double C3912 = C3907 + C3882;
        const double C3913 = xc_math::sqrt(C3908);
        const double C3914 = C3874 * C3913;
        const double C3915 = C3912 + 1.;
        const double C3916 = C3909 / C3887;
        const double C3917 = C3915 * C3910;
        const double C3918 = C3916 - C3888;
        const double C3919 = C3911 / C3915;
        const double C3920 = xc_math::pow(C3915, 2);
        const double C3921 = C3911 * C3918;
        const double C3922 = C3919 + 0.001667;
        const double C3923 = C3917 / C3887;
        const double C3924 = C3922 * C3875;
        const double C3925 = C3923 - C3921;
        const double C3926 = C3886 / C3924;
        const double C3927 = -C3926;
        const double C3928 = xc_math::exp(C3927);
        matrix.upper[3] =
            2. *
            (C3928 * (1. - C3886 / (2. * C3924)) *
                 (C3914 * C3925 / C3920 - C3922 * (C3874 *
                                                       (xc_math::pow(C3880, C3866) * 5. * C3878 +
                                                        xc_math::pow(C3881, C3866) * -5. * C3878) /
                                                       (6. * xc_math::pow(C3861, 2) * 2 * C3913) +
                                                   C3913 * 4. * xc_math::pow(C3861, C3865) / 3.)) /
                 xc_math::pow(C3914, 2) +
             C3922 * 0.00081290825 *
                 (C3922 * 7. * xc_math::pow(C3861, 1. / 6.) / 6. + C3875 * C3925 / C3920) *
                 (3. - C3926) * C3928 * C3884 / (2. * xc_math::pow(C3924, 2) * C3914));

        const double C3929 = -24. * Pi;
        const double C3930 = 0.88668 * Pi;
        const double C3931 = 2. * sigmaAb;
        const double C3932 = 12. * Pi;
        const double C3933 = rhoA + rhoB;
        const double C3934 = rhoA - rhoB;
        const double C3935 = -2. / 3.;
        const double C3936 = -1. / 3.;
        const double C3937 = 1. / 3.;
        const double C3938 = 2. / 3.;
        const double C3939 = 4. / 3.;
        const double C3940 = 5. / 3.;
        const double C3941 = 7. / 6.;
        const double C3942 = 0.9999999999999999 * C3933;
        const double C3943 = 0.9999999999999999 * C3934;
        const double C3944 = Pi * C3933;
        const double C3945 = sigmaAa + C3931;
        const double C3946 = xc_math::pow(C3933, C3939);
        const double C3947 = xc_math::pow(C3933, C3941);
        const double C3948 = 4. * C3944;
        const double C3949 = C3945 + sigmaBb;
        const double C3950 = C3942 - C3943;
        const double C3951 = C3943 / C3933;
        const double C3952 = C3951 + 1.;
        const double C3953 = 1. - C3951;
        const double C3954 = 0.22167 / C3948;
        const double C3955 = 3. / C3948;
        const double C3956 = xc_math::sqrt(C3949);
        const double C3957 = xc_math::pow(C3948, 2);
        const double C3958 = 0.00081290825 * C3956;
        const double C3959 = 3. * C3957;
        const double C3960 = C3930 / C3957;
        const double C3961 = xc_math::pow(C3952, C3940);
        const double C3962 = xc_math::pow(C3953, C3940);
        const double C3963 = xc_math::pow(C3955, C3935);
        const double C3964 = xc_math::pow(C3955, C3936);
        const double C3965 = xc_math::pow(C3955, C3937);
        const double C3966 = xc_math::pow(C3955, C3938);
        const double C3967 = 7.389e-6 * C3966;
        const double C3968 = 0.023266 * C3965;
        const double C3969 = 0.472 * C3966;
        const double C3970 = 8.723 * C3965;
        const double C3971 = C3963 * C3932;
        const double C3972 = C3964 * C3929;
        const double C3973 = C3961 + C3962;
        const double C3974 = -8.723 * C3971;
        const double C3975 = -0.023266 * C3971;
        const double C3976 = 7.389e-6 * C3972;
        const double C3977 = 0.472 * C3972;
        const double C3978 = C3968 + C3967;
        const double C3979 = C3970 + C3969;
        const double C3980 = C3973 / 2.;
        const double C3981 = C3974 + C3977;
        const double C3982 = C3975 + C3976;
        const double C3983 = C3978 + 0.002568;
        const double C3984 = C3979 + C3954;
        const double C3985 = xc_math::sqrt(C3980);
        const double C3986 = C3946 * C3985;
        const double C3987 = C3984 + 1.;
        const double C3988 = C3981 / C3959;
        const double C3989 = C3987 * C3982;
        const double C3990 = C3988 - C3960;
        const double C3991 = C3983 / C3987;
        const double C3992 = xc_math::pow(C3987, 2);
        const double C3993 = C3983 * C3990;
        const double C3994 = C3991 + 0.001667;
        const double C3995 = C3989 / C3959;
        const double C3996 = C3994 * C3947;
        const double C3997 = C3995 - C3993;
        const double C3998 = C3958 / C3996;
        const double C3999 = -C3998;
        const double C4000 = xc_math::exp(C3999);
        matrix.upper[4] =
            C4000 * (1. - C3958 / (2. * C3996)) *
                (C3986 * C3997 / C3992 - C3994 * (C3946 *
                                                      (xc_math::pow(C3952, C3938) * 5. * C3950 +
                                                       xc_math::pow(C3953, C3938) * -5. * C3950) /
                                                      (6. * xc_math::pow(C3933, 2) * 2 * C3985) +
                                                  C3985 * 4. * xc_math::pow(C3933, C3937) / 3.)) /
                xc_math::pow(C3986, 2) +
            C3994 * 0.00081290825 *
                (C3994 * 7. * xc_math::pow(C3933, 1. / 6.) / 6. + C3947 * C3997 / C3992) *
                (3. - C3998) * C4000 * C3956 / (2. * xc_math::pow(C3996, 2) * C3986);

        const double C4001 = 0.;
        const double C4002 =
            (C4001 / C2786 + ((-C2857) / xc_math::pow(C2786, 2) -
                              (-C2855 * C2792 * 2 * C2786) / xc_math::pow(C2786, 4)) *
                                 C2855) -
            C2857 * C2855 / xc_math::pow(C2786, 2);
        const double C4003 = C4002;
        const double C4004 = -C4002;
        const double C4005 = (-C2859 * -0.22167 * C2859 * 2 * C2795) / xc_math::pow(C2795, 4);
        const double C4006 = (-C2859 * -3. * C2859 * 2 * C2795) / xc_math::pow(C2795, 4);
        const double C4007 =
            C2788 * (C2788 - 1) * xc_math::pow(C2801, C2788 - 2) * xc_math::pow(C2864, 2) +
            C2788 * xc_math::pow(C2801, C2788 - 1) * C4006;
        const double C4008 =
            C2789 * (C2789 - 1) * xc_math::pow(C2801, C2789 - 2) * xc_math::pow(C2864, 2) +
            C2789 * xc_math::pow(C2801, C2789 - 1) * C4006;
        const double C4009 = 0.7389e-5 * C4008 + 0.;
        const double C4010 = 0.0116 * C4007;
        const double C4011 = 0.023266 * C4007;
        const double C4012 = 0.472 * C4008;
        const double C4013 = 8.723 * C4007;
        const double C4014 = C4007 / C2802 - xc_math::pow(C2865, 2) / xc_math::pow(C2802, 2);
        const double C4015 = 0.0311 * C4014;
        const double C4016 = ((C2865 * C2872 + C2809 * C4007) + C2872 * C2865) + C2802 * C4014;
        const double C4017 = C4011 + C4009;
        const double C4018 = C4013 + C4012;
        const double C4019 = 0.002 * C4016;
        const double C4020 = C4017;
        const double C4021 = C4018 + C4005;
        const double C4022 = C4015 + C4019;
        const double C4023 = C4021;
        const double C4024 = C4022;
        const double C4025 =
            ((C4020 / C2818 + ((-C2878) / xc_math::pow(C2818, 2) -
                               (-C2881 * C2815 * 2 * C2818) / xc_math::pow(C2818, 4)) *
                                  C2881) -
             C4023 * C2815 / xc_math::pow(C2818, 2)) -
            C2878 * C2881 / xc_math::pow(C2818, 2);
        const double C4026 = C4025;
        const double C4027 = C4024 - C4010;
        const double C4028 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4029 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4030 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4031 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, -5. / 6.);
        const double C4032 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4033 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4034 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4035 = 0.00081290825 * C4032 * xc_math::exp(-C4033) * 0.00081290825 * C4034;
        const double C4036 = C4035 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C4037 = C2821 * (xc_math::exp(-C4030) * 0.00081290825 * C4031 / 6. + C4036);
        const double C4038 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4039 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4040 = C2796 * C2821 * xc_math::exp(-C4038) * 0.00081290825 * C4039;
        const double C4041 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C4042 = xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) *
                             (C4029 * C2796 * C4037 + C4040 * C4041 / 3.);
        const double C4043 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4044 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4045 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4046 = C2796 * C2821 * xc_math::exp(-C4044) * 0.00081290825 * C4045;
        const double C4047 =
            xc_math::pow(C2786, 7. / 6.) * C2821 * 2 * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4048 = 6. * C4042 - C4043 * C4046 * 6. * C4047 / 6.;
        const double C4049 =
            C4048 / xc_math::pow(6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2), 2);
        const double C4050 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4051 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 28. *
            xc_math::pow(C2786, 1. / 3.);
        const double C4052 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C4053 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4054 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4055 = C2796 * C2821 * xc_math::exp(-C4053) * 0.00081290825 * C4054;
        const double C4056 =
            C4052 * C4055 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C4057 = xc_math::exp(-C4050) * C2821 * C2796 * C4051 / 3. + C4056;
        const double C4058 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4059 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4060 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4061 = C2796 * C2821 * xc_math::exp(-C4059) * 0.00081290825 * C4060;
        const double C4062 =
            C4058 * C4061 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C4063 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4064 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C4065 = C4062 - xc_math::exp(-C4063) * C2821 * C2796 * C4064 / 3.;
        const double C4066 = xc_math::pow(C4028, 2) * (C2786 * (C4049 - C4057 / 3.) + C4065);
        const double C4067 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4068 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4069 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4070 = C2796 * C2821 * xc_math::exp(-C4068) * 0.00081290825 * C4069;
        const double C4071 =
            C4067 * C4070 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C4072 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4073 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C4074 = C4071 - xc_math::exp(-C4072) * C2821 * C2796 * C4073 / 3.;
        const double C4075 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4076 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C4077 = C4066 - C2786 * C4074 * C4075 * 2 * C4076 / 3.;
        const double C4078 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4079 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4080 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4081 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4082 = C2796 * C2821 * xc_math::exp(-C4080) * 0.00081290825 * C4081;
        const double C4083 =
            C4079 * C4082 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C4084 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4085 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C4086 = C4083 - xc_math::exp(-C4084) * C2821 * C2796 * C4085 / 3.;
        const double C4087 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4088 =
            (C4077 / xc_math::pow(C4078, 4) + C4086 / xc_math::pow(C4087, 2)) * C2855;
        const double C4089 = (2. - (xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790))) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4090 =
            C2872 * 0.01555 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C4091 =
            (C4088 + (C4089 + 1) * C2885) + C4090 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4092 =
            C2874 * 0.0007 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C4093 =
            C2865 * -0.0048 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C4094 = (C4091 + C4092 / (2. * (xc_math::pow(2., C2788) - 1.))) +
                             C4093 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4095 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C4096 = (C4095 - C2822) * C2790 * xc_math::pow(C2798, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4097 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4098 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4099 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4100 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4099, 2);
        const double C4101 = xc_math::exp(-C4097) * C2821 * C2796 * C4098 / (4. * C4100);
        const double C4102 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4103 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4102, 2);
        const double C4104 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4105 =
            C2791 * xc_math::pow(C2798, C2791 - 1) * 7. * xc_math::pow(C2786, 4. / 3.);
        const double C4106 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4107 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4108 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4109 = C2796 * C2821 * xc_math::exp(-C4107) * 0.00081290825 * C4108;
        const double C4110 =
            C4106 * C4109 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C4111 = xc_math::exp(-C4104) * C2821 * C2796 * C4105 / 3. + C4110;
        const double C4112 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4113 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4114 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4115 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C4116 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C4114 *
            2 * C4115;
        const double C4117 = xc_math::exp(-C4112) * C2821 * C2796 * C4113 * 4. * C4116;
        const double C4118 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4119 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4118, 2);
        const double C4120 =
            C2786 * (4. * C4103 * C4111 - C4117 / 3.) / xc_math::pow(4. * C4119, 2);
        const double C4121 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C4122 = (C4121 - C2822) * C2790 * xc_math::pow(C2799, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4123 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4124 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4125 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4126 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4125, 2);
        const double C4127 = xc_math::exp(-C4123) * C2821 * C2796 * C4124 / (4. * C4126);
        const double C4128 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4129 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4128, 2);
        const double C4130 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4131 =
            C2791 * xc_math::pow(C2799, C2791 - 1) * 7. * xc_math::pow(C2786, 4. / 3.);
        const double C4132 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4133 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4134 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4135 = C2796 * C2821 * xc_math::exp(-C4133) * 0.00081290825 * C4134;
        const double C4136 =
            C4132 * C4135 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C4137 = xc_math::exp(-C4130) * C2821 * C2796 * C4131 / 3. + C4136;
        const double C4138 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4139 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4140 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4141 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C4142 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C4140 *
            2 * C4141;
        const double C4143 = xc_math::exp(-C4138) * C2821 * C2796 * C4139 * 4. * C4142;
        const double C4144 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4145 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4144, 2);
        const double C4146 =
            C2786 * (4. * C4129 * C4137 - C4143 / 3.) / xc_math::pow(4. * C4145, 2);
        const double C4147 =
            (C4094 + ((C4096 - C4101) - C4120) * C2861) + ((C4122 - C4127) - C4146) * C2862;
        const double C4148 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4149 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4150 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4151 = xc_math::exp(-C4149) * 0.00081290825 * C4150 /
                             (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C4152 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4153 =
            0.00081290825 * xc_math::sqrt(C2796) * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4154 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4155 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4156 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) *
                             xc_math::exp(-C4154) * 0.00081290825 * C4155;
        const double C4157 =
            0.00081290825 * C4156 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C4158 = xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) * C2821 *
                             (xc_math::exp(-C4152) * C4153 / 6. + C4157);
        const double C4159 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4160 = xc_math::exp(-C4159) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4161 =
            xc_math::pow(C2786, 7. / 6.) * C2821 * 2 * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4162 = (C4158 - C2821 * C4160 * C4161 / 6.) /
                             xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 4);
        const double C4163 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4164 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4165 = xc_math::exp(-C4164) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4166 = C2821 * C4165 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4167 =
            C2786 * (C4151 + C4162) * C2796 + (xc_math::exp(-C4163) + C4166) * C2796;
        const double C4168 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4169 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4170 = xc_math::exp(-C4169) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4171 = C2821 * C4170 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4172 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C4173 = C2884 * C2786 * (xc_math::exp(-C4168) + C4171) * C2796 * C4172;
        const double C4174 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4175 = (C4148 * C2884 * C4167 - C4173 / 3.) / xc_math::pow(C4174, 2);
        const double C4176 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4177 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4178 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4179 = C2796 * C2821 * xc_math::exp(-C4177) * 0.00081290825 * C4178;
        const double C4180 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4181 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 6. *
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4182 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4183 = xc_math::pow(C2786, 4. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4184 =
            xc_math::exp(-C4182) * C2821 * C2796 * 7. * C4183 /
            (12. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C4185 =
            xc_math::pow(C4176, 2) * C2786 * (C4179 * C4180 / (4. * C4181) - C4184);
        const double C4186 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4187 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4188 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4189 = C2796 * C2821 * xc_math::exp(-C4187) * 0.00081290825 * C4188;
        const double C4190 =
            C4186 * C4189 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C4191 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4192 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C4193 = C4190 - xc_math::exp(-C4191) * C2821 * C2796 * C4192 / 3.;
        const double C4194 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4195 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4196 =
            C2786 * C4193 * C4194 * 2 * C4195 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C4197 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4198 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C4199 = (C4198 - C2822) * C2790 * xc_math::pow(C2798, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4200 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4201 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4202 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4203 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4202, 2);
        const double C4204 = xc_math::exp(-C4200) * C2821 * C2796 * C4201 / (4. * C4203);
        const double C4205 = ((C4185 - C4196) / xc_math::pow(C4197, 4) + (C4199 - C4204)) * C2855;
        const double C4206 = C2885 * C2786 * C2790 * xc_math::pow(C2798, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4207 = C2872 * C2786 * 0.01555 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C4208 = (C4205 - C4206) + C4207 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4209 = C2874 * C2786 * 0.0007 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C4210 = C2865 * C2786 * -0.0048 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C4211 = (C4208 + C4209 / (2. * (xc_math::pow(2., C2788) - 1.))) +
                             C4210 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4212 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C4213 = (C4212 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2798, C2790 - 2);
        const double C4214 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4215 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4214, 2);
        const double C4216 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4217 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2798, C2791 - 2);
        const double C4218 = C4215 * xc_math::exp(-C4216) * C2821 * C2796 * C4217;
        const double C4219 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4220 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4221 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4222 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4223 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C4221 *
            2 * C4222;
        const double C4224 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4225 =
            C4223 + xc_math::pow(C4224, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4226 = xc_math::exp(-C4219) * C2821 * C2796 * C4220 * 4. * C4225;
        const double C4227 =
            C4226 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C4228 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4229 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4228, 2);
        const double C4230 = C4213 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C4218 - C4227) / xc_math::pow(4. * C4229, 2);
        const double C4231 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4232 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4233 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4234 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4235 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C4233 *
            2 * C4234;
        const double C4236 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4237 =
            C4235 + xc_math::pow(C4236, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4238 = xc_math::exp(-C4231) * C2821 * C2796 * C4232 * 4. * C4237;
        const double C4239 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4240 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4239, 2);
        const double C4241 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C4240, 2);
        const double C4242 = (C4211 + C2786 * C4230 * C2861) + C2862 * C2786 * C4238 / (4. * C4241);
        const double C4243 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4244 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4245 = xc_math::exp(-C4244) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4246 = C2821 * C4245 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4247 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4248 = C2884 * C2786 * (xc_math::exp(-C4243) + C4246) * C2796 * C4247;
        const double C4249 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4250 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4249, 2);
        const double C4251 = (C4147 + C4175) * C2855 + (C4242 - C4248 / (4. * C4250)) * C2861;
        const double C4252 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4253 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4254 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4255 = C2796 * C2821 * xc_math::exp(-C4253) * 0.00081290825 * C4254;
        const double C4256 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4257 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 6. *
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4258 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4259 = xc_math::pow(C2786, 4. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4260 =
            xc_math::exp(-C4258) * C2821 * C2796 * 7. * C4259 /
            (12. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C4261 =
            xc_math::pow(C4252, 2) * C2786 * (C4255 * C4256 / (4. * C4257) - C4260);
        const double C4262 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4263 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4264 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4265 = C2796 * C2821 * xc_math::exp(-C4263) * 0.00081290825 * C4264;
        const double C4266 =
            C4262 * C4265 / (6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2));
        const double C4267 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4268 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C4269 = C4266 - xc_math::exp(-C4267) * C2821 * C2796 * C4268 / 3.;
        const double C4270 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4271 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4272 =
            C2786 * C4269 * C4270 * 2 * C4271 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C4273 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4274 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C4275 = (C4274 - C2822) * C2790 * xc_math::pow(C2799, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4276 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4277 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4278 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4279 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4278, 2);
        const double C4280 = xc_math::exp(-C4276) * C2821 * C2796 * C4277 / (4. * C4279);
        const double C4281 = ((C4261 - C4272) / xc_math::pow(C4273, 4) + (C4275 - C4280)) * C2855;
        const double C4282 = C2885 * C2786 * C2790 * xc_math::pow(C2799, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4283 = C2872 * C2786 * 0.01555 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C4284 = (C4281 - C4282) + C4283 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4285 = C2874 * C2786 * 0.0007 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C4286 = C2865 * C2786 * -0.0048 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C4287 = (C4284 + C4285 / (2. * (xc_math::pow(2., C2788) - 1.))) +
                             C4286 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4288 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4289 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4290 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4291 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4292 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C4290 *
            2 * C4291;
        const double C4293 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4294 =
            C4292 + xc_math::pow(C4293, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4295 = xc_math::exp(-C4288) * C2821 * C2796 * C4289 * 4. * C4294;
        const double C4296 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4297 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4296, 2);
        const double C4298 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C4297, 2);
        const double C4299 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C4300 = (C4299 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2799, C2790 - 2);
        const double C4301 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4302 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4301, 2);
        const double C4303 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4304 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2799, C2791 - 2);
        const double C4305 = C4302 * xc_math::exp(-C4303) * C2821 * C2796 * C4304;
        const double C4306 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4307 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4308 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4309 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4310 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C4308 *
            2 * C4309;
        const double C4311 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4312 =
            C4310 + xc_math::pow(C4311, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4313 = xc_math::exp(-C4306) * C2821 * C2796 * C4307 * 4. * C4312;
        const double C4314 =
            C4313 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C4315 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4316 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4315, 2);
        const double C4317 = C4300 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C4305 - C4314) / xc_math::pow(4. * C4316, 2);
        const double C4318 = (C4287 + C2861 * C2786 * C4295 / (4. * C4298)) + C2786 * C4317 * C2862;
        const double C4319 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4320 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4321 = xc_math::exp(-C4320) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4322 = C2821 * C4321 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4323 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4324 = C2884 * C2786 * (xc_math::exp(-C4319) + C4322) * C2796 * C4323;
        const double C4325 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4326 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4325, 2);
        const double C4327 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4328 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4329 =
            0.00081290825 * xc_math::sqrt(C2796) * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4330 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4331 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4332 = xc_math::exp(-C4331) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4333 =
            0.00081290825 * C4330 * C4332 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4334 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4335 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4336 = C2821 * (xc_math::exp(-C4328) * C4329 + C4333) +
                             xc_math::exp(-C4334) * 0.00081290825 * C4335;
        const double C4337 =
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) * C4327 * C2796 * C4336;
        const double C4338 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4339 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4340 = xc_math::sqrt(C2796) * C2821 * 7. * xc_math::pow(C2786, 1. / 6.);
        const double C4341 = C2796 * C2821 * xc_math::exp(-C4339) * 0.00081290825 * C4340;
        const double C4342 = C4338 * C4341 * 12. * C2821 * xc_math::pow(C2786, 14. / 6.);
        const double C4343 =
            (6. * C4337 - C4342) /
            xc_math::pow(6. * xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2), 2);
        const double C4344 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4345 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4346 = xc_math::exp(-C4345) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4347 = C2821 * C4346 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4348 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * 7. *
            xc_math::pow(C2786, 4. / 3.);
        const double C4349 = C4343 - (xc_math::exp(-C4344) + C4347) * C2796 * C4348 / 3.;
        const double C4350 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4351 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4352 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4353 = xc_math::exp(-C4352) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4354 = C2821 * C4353 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4355 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4356 =
            C2786 * C4349 / xc_math::pow(C4350, 2) + (xc_math::exp(-C4351) + C4354) * C2796 / C4355;
        const double C4357 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4358 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4359 = xc_math::exp(-C4358) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4360 = C2821 * C4359 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4361 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4362 = C2861 * C2786 * (xc_math::exp(-C4357) + C4360) * C2796 * C4361;
        const double C4363 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4364 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4363, 2);
        const double C4365 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4366 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4367 = xc_math::exp(-C4366) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4368 = C2821 * C4367 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4369 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4370 = C2862 * C2786 * (xc_math::exp(-C4365) + C4368) * C2796 * C4369;
        const double C4371 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4372 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4371, 2);
        const double C4373 = (C4356 * C2855 - C4362 / (4. * C4364)) - C4370 / (4. * C4372);
        const double C4374 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4375 = xc_math::exp(-C4374) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4376 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4377 = xc_math::exp(-C4376) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4378 =
            0.00081290825 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C4377;
        const double C4379 = C2821 * C4378 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4380 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4381 = xc_math::exp(-C4380) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4382 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4383 = xc_math::exp(-C4382) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4384 = C2821 * C4383 * 2 * C2821 * xc_math::pow(C2786, 14. / 6.);
        const double C4385 =
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) * (C4379 + C4381) - C4384;
        const double C4386 = C4375 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) +
                             C4385 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 4);
        const double C4387 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4388 = (C4373 + C2884 * C2786 * C4386 * C2796 / C4387) * C2884;
        const double C4389 = (C4251 + (C4318 - C4324 / (4. * C4326)) * C2862) + C4388;
        const double C4390 = (2. - (xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790))) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4391 = C2861 * C2786 * C2790 * xc_math::pow(C2798, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4392 = C2862 * C2786 * C2790 * xc_math::pow(C2799, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4393 =
            C2855 * 0.01555 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C4394 = C2861 * C2786 * 0.01555 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C4395 = C2862 * C2786 * 0.01555 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C4396 =
            C2872 * ((C4393 + C4394) + C4395) / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4397 = (C4389 + (((C4390 + 1) * C2855 - C4391) - C4392) * C2885) + C4396;
        const double C4398 =
            C2855 * 0.0007 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C4399 = C2861 * C2786 * 0.0007 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C4400 = C2862 * C2786 * 0.0007 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C4401 =
            C2874 * ((C4398 + C4399) + C4400) / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4402 =
            C2855 * -0.0048 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C4403 = C2861 * C2786 * -0.0048 * C2790 * xc_math::pow(C2798, C2790 - 1);
        const double C4404 = C2862 * C2786 * -0.0048 * C2790 * xc_math::pow(C2799, C2790 - 1);
        const double C4405 =
            C2865 * ((C4402 + C4403) + C4404) / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4406 = (2. - (xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790))) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4407 =
            C2786 * 0.01555 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C4408 = (((C4397 + C4401) + C4405) + C2786 * (C4406 + 1) * C4027) +
                             C4014 * C4407 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4409 =
            C2786 * 0.0007 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C4410 = C4408 + C4016 * C4409 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4411 =
            C2786 * -0.0048 * ((xc_math::pow(C2798, C2790) + xc_math::pow(C2799, C2790)) - 2.);
        const double C4412 = C4410 + C4007 * C4411 / (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4413 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C4414 = (C4413 - C2822) * C2790 * xc_math::pow(C2798, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4415 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4416 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4417 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4418 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4417, 2);
        const double C4419 = xc_math::exp(-C4415) * C2821 * C2796 * C4416 / (4. * C4418);
        const double C4420 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C4421 = (C4420 - C2822) * C2790 * xc_math::pow(C2799, C2790 - 1) /
                             (2. * (xc_math::pow(2., C2788) - 1.));
        const double C4422 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4423 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4424 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4425 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4424, 2);
        const double C4426 = xc_math::exp(-C4422) * C2821 * C2796 * C4423 / (4. * C4425);
        const double C4427 =
            (C4412 + C2786 * (C4414 - C4419) * C4003) + C2786 * (C4421 - C4426) * C4004;
        const double C4428 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4429 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4430 = xc_math::exp(-C4429) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4431 = C2821 * C4430 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4432 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4433 = C4026 * C2786 * (xc_math::exp(-C4428) + C4431) * C2796 / C4432;
        matrix.upper[5] = C4427 + C4433;

        const double C4434 = -24. * Pi;
        const double C4435 = 0.88668 * Pi;
        const double C4436 = 2. * sigmaAb;
        const double C4437 = 12. * Pi;
        const double C4438 = rhoA + rhoB;
        const double C4439 = rhoA - rhoB;
        const double C4440 = -2. / 3.;
        const double C4441 = -1. / 3.;
        const double C4442 = 1. / 3.;
        const double C4443 = 2. / 3.;
        const double C4444 = 4. / 3.;
        const double C4445 = 5. / 3.;
        const double C4446 = 7. / 6.;
        const double C4447 = -0.9999999999999999 * C4438;
        const double C4448 = 0.9999999999999999 * C4439;
        const double C4449 = Pi * C4438;
        const double C4450 = sigmaAa + C4436;
        const double C4451 = xc_math::pow(C4438, C4444);
        const double C4452 = xc_math::pow(C4438, C4446);
        const double C4453 = 4. * C4449;
        const double C4454 = C4450 + sigmaBb;
        const double C4455 = C4447 - C4448;
        const double C4456 = C4448 / C4438;
        const double C4457 = C4456 + 1.;
        const double C4458 = 1. - C4456;
        const double C4459 = 0.22167 / C4453;
        const double C4460 = 3. / C4453;
        const double C4461 = xc_math::sqrt(C4454);
        const double C4462 = xc_math::pow(C4453, 2);
        const double C4463 = 0.00081290825 * C4461;
        const double C4464 = 3. * C4462;
        const double C4465 = C4435 / C4462;
        const double C4466 = xc_math::pow(C4457, C4445);
        const double C4467 = xc_math::pow(C4458, C4445);
        const double C4468 = xc_math::pow(C4460, C4440);
        const double C4469 = xc_math::pow(C4460, C4441);
        const double C4470 = xc_math::pow(C4460, C4442);
        const double C4471 = xc_math::pow(C4460, C4443);
        const double C4472 = 7.389e-6 * C4471;
        const double C4473 = 0.023266 * C4470;
        const double C4474 = 0.472 * C4471;
        const double C4475 = 8.723 * C4470;
        const double C4476 = C4468 * C4437;
        const double C4477 = C4469 * C4434;
        const double C4478 = C4466 + C4467;
        const double C4479 = -8.723 * C4476;
        const double C4480 = -0.023266 * C4476;
        const double C4481 = 7.389e-6 * C4477;
        const double C4482 = 0.472 * C4477;
        const double C4483 = C4473 + C4472;
        const double C4484 = C4475 + C4474;
        const double C4485 = C4478 / 2.;
        const double C4486 = C4479 + C4482;
        const double C4487 = C4480 + C4481;
        const double C4488 = C4483 + 0.002568;
        const double C4489 = C4484 + C4459;
        const double C4490 = xc_math::sqrt(C4485);
        const double C4491 = C4451 * C4490;
        const double C4492 = C4489 + 1.;
        const double C4493 = C4486 / C4464;
        const double C4494 = C4492 * C4487;
        const double C4495 = C4493 - C4465;
        const double C4496 = C4488 / C4492;
        const double C4497 = xc_math::pow(C4492, 2);
        const double C4498 = C4488 * C4495;
        const double C4499 = C4496 + 0.001667;
        const double C4500 = C4494 / C4464;
        const double C4501 = C4499 * C4452;
        const double C4502 = C4500 - C4498;
        const double C4503 = C4463 / C4501;
        const double C4504 = -C4503;
        const double C4505 = xc_math::exp(C4504);
        matrix.upper[6] =
            C4505 * (1. - C4463 / (2. * C4501)) *
                (C4491 * C4502 / C4497 - C4499 * (C4451 *
                                                      (xc_math::pow(C4457, C4443) * 5. * C4455 +
                                                       xc_math::pow(C4458, C4443) * -5. * C4455) /
                                                      (6. * xc_math::pow(C4438, 2) * 2 * C4490) +
                                                  C4490 * 4. * xc_math::pow(C4438, C4442) / 3.)) /
                xc_math::pow(C4491, 2) +
            C4499 * 0.00081290825 *
                (C4499 * 7. * xc_math::pow(C4438, 1. / 6.) / 6. + C4452 * C4502 / C4497) *
                (3. - C4503) * C4505 * C4461 / (2. * xc_math::pow(C4501, 2) * C4491);

        const double C4506 = -24. * Pi;
        const double C4507 = 0.88668 * Pi;
        const double C4508 = 2. * sigmaAb;
        const double C4509 = 12. * Pi;
        const double C4510 = rhoA + rhoB;
        const double C4511 = rhoA - rhoB;
        const double C4512 = -2. / 3.;
        const double C4513 = -1. / 3.;
        const double C4514 = 1. / 3.;
        const double C4515 = 2. / 3.;
        const double C4516 = 4. / 3.;
        const double C4517 = 5. / 3.;
        const double C4518 = 7. / 6.;
        const double C4519 = -0.9999999999999999 * C4510;
        const double C4520 = 0.9999999999999999 * C4511;
        const double C4521 = Pi * C4510;
        const double C4522 = sigmaAa + C4508;
        const double C4523 = xc_math::pow(C4510, C4516);
        const double C4524 = xc_math::pow(C4510, C4518);
        const double C4525 = 4. * C4521;
        const double C4526 = C4522 + sigmaBb;
        const double C4527 = C4519 - C4520;
        const double C4528 = C4520 / C4510;
        const double C4529 = C4528 + 1.;
        const double C4530 = 1. - C4528;
        const double C4531 = 0.22167 / C4525;
        const double C4532 = 3. / C4525;
        const double C4533 = xc_math::sqrt(C4526);
        const double C4534 = xc_math::pow(C4525, 2);
        const double C4535 = 0.00081290825 * C4533;
        const double C4536 = 3. * C4534;
        const double C4537 = C4507 / C4534;
        const double C4538 = xc_math::pow(C4529, C4517);
        const double C4539 = xc_math::pow(C4530, C4517);
        const double C4540 = xc_math::pow(C4532, C4512);
        const double C4541 = xc_math::pow(C4532, C4513);
        const double C4542 = xc_math::pow(C4532, C4514);
        const double C4543 = xc_math::pow(C4532, C4515);
        const double C4544 = 7.389e-6 * C4543;
        const double C4545 = 0.023266 * C4542;
        const double C4546 = 0.472 * C4543;
        const double C4547 = 8.723 * C4542;
        const double C4548 = C4540 * C4509;
        const double C4549 = C4541 * C4506;
        const double C4550 = C4538 + C4539;
        const double C4551 = -8.723 * C4548;
        const double C4552 = -0.023266 * C4548;
        const double C4553 = 7.389e-6 * C4549;
        const double C4554 = 0.472 * C4549;
        const double C4555 = C4545 + C4544;
        const double C4556 = C4547 + C4546;
        const double C4557 = C4550 / 2.;
        const double C4558 = C4551 + C4554;
        const double C4559 = C4552 + C4553;
        const double C4560 = C4555 + 0.002568;
        const double C4561 = C4556 + C4531;
        const double C4562 = xc_math::sqrt(C4557);
        const double C4563 = C4523 * C4562;
        const double C4564 = C4561 + 1.;
        const double C4565 = C4558 / C4536;
        const double C4566 = C4564 * C4559;
        const double C4567 = C4565 - C4537;
        const double C4568 = C4560 / C4564;
        const double C4569 = xc_math::pow(C4564, 2);
        const double C4570 = C4560 * C4567;
        const double C4571 = C4568 + 0.001667;
        const double C4572 = C4566 / C4536;
        const double C4573 = C4571 * C4524;
        const double C4574 = C4572 - C4570;
        const double C4575 = C4535 / C4573;
        const double C4576 = -C4575;
        const double C4577 = xc_math::exp(C4576);
        matrix.upper[7] =
            2. *
            (C4577 * (1. - C4535 / (2. * C4573)) *
                 (C4563 * C4574 / C4569 - C4571 * (C4523 *
                                                       (xc_math::pow(C4529, C4515) * 5. * C4527 +
                                                        xc_math::pow(C4530, C4515) * -5. * C4527) /
                                                       (6. * xc_math::pow(C4510, 2) * 2 * C4562) +
                                                   C4562 * 4. * xc_math::pow(C4510, C4514) / 3.)) /
                 xc_math::pow(C4563, 2) +
             C4571 * 0.00081290825 *
                 (C4571 * 7. * xc_math::pow(C4510, 1. / 6.) / 6. + C4524 * C4574 / C4569) *
                 (3. - C4575) * C4577 * C4533 / (2. * xc_math::pow(C4573, 2) * C4563));

        const double C4578 = -24. * Pi;
        const double C4579 = 0.88668 * Pi;
        const double C4580 = 2. * sigmaAb;
        const double C4581 = 12. * Pi;
        const double C4582 = rhoA + rhoB;
        const double C4583 = rhoA - rhoB;
        const double C4584 = -2. / 3.;
        const double C4585 = -1. / 3.;
        const double C4586 = 1. / 3.;
        const double C4587 = 2. / 3.;
        const double C4588 = 4. / 3.;
        const double C4589 = 5. / 3.;
        const double C4590 = 7. / 6.;
        const double C4591 = -0.9999999999999999 * C4582;
        const double C4592 = 0.9999999999999999 * C4583;
        const double C4593 = Pi * C4582;
        const double C4594 = sigmaAa + C4580;
        const double C4595 = xc_math::pow(C4582, C4588);
        const double C4596 = xc_math::pow(C4582, C4590);
        const double C4597 = 4. * C4593;
        const double C4598 = C4594 + sigmaBb;
        const double C4599 = C4591 - C4592;
        const double C4600 = C4592 / C4582;
        const double C4601 = C4600 + 1.;
        const double C4602 = 1. - C4600;
        const double C4603 = 0.22167 / C4597;
        const double C4604 = 3. / C4597;
        const double C4605 = xc_math::sqrt(C4598);
        const double C4606 = xc_math::pow(C4597, 2);
        const double C4607 = 0.00081290825 * C4605;
        const double C4608 = 3. * C4606;
        const double C4609 = C4579 / C4606;
        const double C4610 = xc_math::pow(C4601, C4589);
        const double C4611 = xc_math::pow(C4602, C4589);
        const double C4612 = xc_math::pow(C4604, C4584);
        const double C4613 = xc_math::pow(C4604, C4585);
        const double C4614 = xc_math::pow(C4604, C4586);
        const double C4615 = xc_math::pow(C4604, C4587);
        const double C4616 = 7.389e-6 * C4615;
        const double C4617 = 0.023266 * C4614;
        const double C4618 = 0.472 * C4615;
        const double C4619 = 8.723 * C4614;
        const double C4620 = C4612 * C4581;
        const double C4621 = C4613 * C4578;
        const double C4622 = C4610 + C4611;
        const double C4623 = -8.723 * C4620;
        const double C4624 = -0.023266 * C4620;
        const double C4625 = 7.389e-6 * C4621;
        const double C4626 = 0.472 * C4621;
        const double C4627 = C4617 + C4616;
        const double C4628 = C4619 + C4618;
        const double C4629 = C4622 / 2.;
        const double C4630 = C4623 + C4626;
        const double C4631 = C4624 + C4625;
        const double C4632 = C4627 + 0.002568;
        const double C4633 = C4628 + C4603;
        const double C4634 = xc_math::sqrt(C4629);
        const double C4635 = C4595 * C4634;
        const double C4636 = C4633 + 1.;
        const double C4637 = C4630 / C4608;
        const double C4638 = C4636 * C4631;
        const double C4639 = C4637 - C4609;
        const double C4640 = C4632 / C4636;
        const double C4641 = xc_math::pow(C4636, 2);
        const double C4642 = C4632 * C4639;
        const double C4643 = C4640 + 0.001667;
        const double C4644 = C4638 / C4608;
        const double C4645 = C4643 * C4596;
        const double C4646 = C4644 - C4642;
        const double C4647 = C4607 / C4645;
        const double C4648 = -C4647;
        const double C4649 = xc_math::exp(C4648);
        matrix.upper[8] =
            C4649 * (1. - C4607 / (2. * C4645)) *
                (C4635 * C4646 / C4641 - C4643 * (C4595 *
                                                      (xc_math::pow(C4601, C4587) * 5. * C4599 +
                                                       xc_math::pow(C4602, C4587) * -5. * C4599) /
                                                      (6. * xc_math::pow(C4582, 2) * 2 * C4634) +
                                                  C4634 * 4. * xc_math::pow(C4582, C4586) / 3.)) /
                xc_math::pow(C4635, 2) +
            C4643 * 0.00081290825 *
                (C4643 * 7. * xc_math::pow(C4582, 1. / 6.) / 6. + C4596 * C4646 / C4641) *
                (3. - C4647) * C4649 * C4605 / (2. * xc_math::pow(C4645, 2) * C4635);

        const double C2886 = 0.;
        const double C2887 = 1;
        const double C2888 = C2887;
        const double C2889 = C2886 / C2786;
        const double C2890 = C2889;
        const double C2891 = -C2889;
        const double C2892 = 0.;
        const double C2893 = C2892;
        const double C2894 = C2893;
        const double C2895 = C2894 / C2818;
        const double C2896 = C2895;
        const double C4650 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C4651 = (C4650 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2798, C2790 - 2);
        const double C4652 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4653 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4652, 2);
        const double C4654 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4655 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2798, C2791 - 2);
        const double C4656 = C4653 * xc_math::exp(-C4654) * C2821 * C2796 * C4655;
        const double C4657 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4658 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4659 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4660 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4661 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C4659 *
            2 * C4660;
        const double C4662 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4663 =
            C4661 + xc_math::pow(C4662, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4664 = xc_math::exp(-C4657) * C2821 * C2796 * C4658 * 4. * C4663;
        const double C4665 =
            C4664 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C4666 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4667 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4666, 2);
        const double C4668 = C4651 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C4656 - C4665) / xc_math::pow(4. * C4667, 2);
        const double C4669 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4670 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4671 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4672 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4673 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C4671 *
            2 * C4672;
        const double C4674 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4675 =
            C4673 + xc_math::pow(C4674, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4676 = xc_math::exp(-C4669) * C2821 * C2796 * C4670 * 4. * C4675;
        const double C4677 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4678 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4677, 2);
        const double C4679 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C4678, 2);
        const double C4680 = C2786 * C4668 * C2890 + C2891 * C2786 * C4676 / (4. * C4679);
        const double C4681 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4682 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4683 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4684 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C4682) / C4683;
        const double C4685 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4686 = C2888 * C2786 * (xc_math::exp(-C4681) * C2821 + C4684) * C4685;
        const double C4687 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4688 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4687, 2);
        const double C4689 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4690 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4691 = xc_math::exp(-C4690) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4692 = C2821 * C4691 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4693 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4694 = C2896 * C2786 * (xc_math::exp(-C4689) + C4692) * C2796 * C4693;
        const double C4695 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4696 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4695, 2);
        const double C4697 = (C4680 - C4686 / (4. * C4688)) - C4694 / (4. * C4696);
        const double C4698 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4699 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4700 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4701 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4702 = C2796 * C2821 * 0.0000006608198229 * xc_math::exp(-C4700) / C4701;
        const double C4703 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4704 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821 *
                             (C4702 + C2821 * -0.00081290825 * xc_math::exp(-C4703));
        const double C4705 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4706 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C4705) *
                             xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4707 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4708 = (2 * C4704 - C4706 / xc_math::sqrt(C2796)) / xc_math::pow(C4707, 2);
        const double C4709 = C2821 * -0.00081290825 * xc_math::exp(-C4698) / C4699 + C4708;
        const double C4710 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4711 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4712 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4713 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4714 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C4712) / C4713;
        const double C4715 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4716 = C2891 * C2786 * (xc_math::exp(-C4711) * C2821 + C4714) * C4715;
        const double C4717 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4718 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4719 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4720 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C4718) / C4719;
        const double C4721 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4722 = C2890 * C2786 * (xc_math::exp(-C4717) * C2821 + C4720) * C4721;
        const double C4723 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4724 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4723, 2);
        const double C4725 = C2888 * C2786 * C4709 / C4710 - (C4716 + C4722) / (4. * C4724);
        const double C4726 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4727 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4728 = xc_math::exp(-C4727) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4729 = C2821 * C4728 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4730 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4731 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4732 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4733 = xc_math::exp(-C4732) * 0.00081290825 * xc_math::pow(C2786, 7. / 6.);
        const double C4734 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4735 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * -0.00081290825 *
                             xc_math::exp(-C4734);
        const double C4736 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4737 = C4733 / (2 * xc_math::sqrt(C2796)) + 0.00081290825 * C4735 / C4736;
        const double C4738 = C2821 * C4737 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4739 = (-0.00081290825 * xc_math::exp(-C4730) / C4731 + C4738) * C2796;
        const double C4740 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4741 = C2896 * C2786 * ((xc_math::exp(-C4726) + C4729) + C4739) / C4740;
        const double C4742 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4743 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4744 = xc_math::exp(-C4743) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4745 = C2821 * C4744 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4746 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4747 = xc_math::exp(-C4746) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4748 =
            C2821 * -0.00081290825 * C4747 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4749 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4750 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821 * C2796 *
                             (C4748 - 0.00081290825 * xc_math::exp(-C4749));
        const double C4751 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4752 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C4751) * 2 *
                             xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.);
        const double C4753 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4754 =
            (xc_math::exp(-C4742) + C4745) + (2 * C4750 - C4752) / xc_math::pow(C4753, 2);
        const double C4755 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4756 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4757 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4758 = xc_math::exp(-C4757) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4759 = C2821 * C4758 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4760 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4761 = C2891 * C2786 * (xc_math::exp(-C4756) + C4759) * C2796 * C4760;
        const double C4762 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4763 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4764 = xc_math::exp(-C4763) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4765 = C2821 * C4764 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4766 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4767 = C2890 * C2786 * (xc_math::exp(-C4762) + C4765) * C2796 * C4766;
        const double C4768 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4769 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4768, 2);
        const double C4770 = C2888 * C2786 * C4754 / C4755 - (C4761 + C4767) / (4. * C4769);
        const double C4771 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4772 = xc_math::exp(-C4771) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4773 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4774 = xc_math::exp(-C4773) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4775 =
            0.00081290825 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C4774;
        const double C4776 = C2821 * C4775 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4777 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4778 = xc_math::exp(-C4777) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4779 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4780 = xc_math::exp(-C4779) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4781 = C2821 * C4780 * 2 * C2821 * xc_math::pow(C2786, 14. / 6.);
        const double C4782 =
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) * (C4776 + C4778) - C4781;
        const double C4783 = C4772 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) +
                             C4782 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 4);
        const double C4784 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4785 = (C4770 + C2896 * C2786 * C4783 * C2796 / C4784) * C2896;
        const double C4786 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4787 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4788 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4789 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4790 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C4788 *
            2 * C4789;
        const double C4791 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4792 =
            C4790 + xc_math::pow(C4791, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4793 = xc_math::exp(-C4786) * C2821 * C2796 * C4787 * 4. * C4792;
        const double C4794 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4795 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4794, 2);
        const double C4796 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C4795, 2);
        const double C4797 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C4798 = (C4797 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2799, C2790 - 2);
        const double C4799 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4800 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4799, 2);
        const double C4801 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4802 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2799, C2791 - 2);
        const double C4803 = C4800 * xc_math::exp(-C4801) * C2821 * C2796 * C4802;
        const double C4804 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4805 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4806 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4807 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4808 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C4806 *
            2 * C4807;
        const double C4809 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4810 =
            C4808 + xc_math::pow(C4809, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4811 = xc_math::exp(-C4804) * C2821 * C2796 * C4805 * 4. * C4810;
        const double C4812 =
            C4811 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C4813 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4814 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4813, 2);
        const double C4815 = C4798 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C4803 - C4812) / xc_math::pow(4. * C4814, 2);
        const double C4816 = C2890 * C2786 * C4793 / (4. * C4796) + C2786 * C4815 * C2891;
        const double C4817 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4818 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4819 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4820 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C4818) / C4819;
        const double C4821 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4822 = C2888 * C2786 * (xc_math::exp(-C4817) * C2821 + C4820) * C4821;
        const double C4823 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4824 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4823, 2);
        const double C4825 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4826 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4827 = xc_math::exp(-C4826) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4828 = C2821 * C4827 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4829 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4830 = C2896 * C2786 * (xc_math::exp(-C4825) + C4828) * C2796 * C4829;
        const double C4831 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4832 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4831, 2);
        const double C4833 = (C4816 - C4822 / (4. * C4824)) - C4830 / (4. * C4832);
        const double C4834 = ((C4697 * C2890 + (C4725 + C4741) * C2888) + C4785) + C4833 * C2891;
        matrix.upper[9] = C4834;

        const double C2897 = 2.;
        const double C2898 = 0.;
        const double C2899 = C2897;
        const double C2900 = C2899;
        const double C2901 = C2898 / C2786;
        const double C2902 = C2901;
        const double C2903 = -C2901;
        const double C2904 = 0.;
        const double C2905 = C2904;
        const double C2906 = C2905;
        const double C2907 = C2906 / C2818;
        const double C2908 = C2907;
        const double C4835 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C4836 = (C4835 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2798, C2790 - 2);
        const double C4837 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4838 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4837, 2);
        const double C4839 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4840 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2798, C2791 - 2);
        const double C4841 = C4838 * xc_math::exp(-C4839) * C2821 * C2796 * C4840;
        const double C4842 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4843 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4844 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4845 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4846 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C4844 *
            2 * C4845;
        const double C4847 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4848 =
            C4846 + xc_math::pow(C4847, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4849 = xc_math::exp(-C4842) * C2821 * C2796 * C4843 * 4. * C4848;
        const double C4850 =
            C4849 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C4851 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4852 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4851, 2);
        const double C4853 = C4836 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C4841 - C4850) / xc_math::pow(4. * C4852, 2);
        const double C4854 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4855 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4856 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4857 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4858 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C4856 *
            2 * C4857;
        const double C4859 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4860 =
            C4858 + xc_math::pow(C4859, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4861 = xc_math::exp(-C4854) * C2821 * C2796 * C4855 * 4. * C4860;
        const double C4862 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4863 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4862, 2);
        const double C4864 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C4863, 2);
        const double C4865 = C2786 * C4853 * C2890 + C2891 * C2786 * C4861 / (4. * C4864);
        const double C4866 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4867 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4868 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4869 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C4867) / C4868;
        const double C4870 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4871 = C2888 * C2786 * (xc_math::exp(-C4866) * C2821 + C4869) * C4870;
        const double C4872 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4873 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4872, 2);
        const double C4874 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4875 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4876 = xc_math::exp(-C4875) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4877 = C2821 * C4876 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4878 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4879 = C2896 * C2786 * (xc_math::exp(-C4874) + C4877) * C2796 * C4878;
        const double C4880 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4881 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4880, 2);
        const double C4882 = (C4865 - C4871 / (4. * C4873)) - C4879 / (4. * C4881);
        const double C4883 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4884 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4885 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4886 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4887 = C2796 * C2821 * 0.0000006608198229 * xc_math::exp(-C4885) / C4886;
        const double C4888 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4889 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821 *
                             (C4887 + C2821 * -0.00081290825 * xc_math::exp(-C4888));
        const double C4890 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4891 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C4890) *
                             xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4892 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4893 = (2 * C4889 - C4891 / xc_math::sqrt(C2796)) / xc_math::pow(C4892, 2);
        const double C4894 = C2821 * -0.00081290825 * xc_math::exp(-C4883) / C4884 + C4893;
        const double C4895 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4896 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4897 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4898 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4899 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C4897) / C4898;
        const double C4900 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4901 = C2891 * C2786 * (xc_math::exp(-C4896) * C2821 + C4899) * C4900;
        const double C4902 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4903 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4904 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4905 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C4903) / C4904;
        const double C4906 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4907 = C2890 * C2786 * (xc_math::exp(-C4902) * C2821 + C4905) * C4906;
        const double C4908 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4909 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4908, 2);
        const double C4910 = C2888 * C2786 * C4894 / C4895 - (C4901 + C4907) / (4. * C4909);
        const double C4911 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4912 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4913 = xc_math::exp(-C4912) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4914 = C2821 * C4913 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4915 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4916 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4917 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4918 = xc_math::exp(-C4917) * 0.00081290825 * xc_math::pow(C2786, 7. / 6.);
        const double C4919 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4920 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * -0.00081290825 *
                             xc_math::exp(-C4919);
        const double C4921 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4922 = C4918 / (2 * xc_math::sqrt(C2796)) + 0.00081290825 * C4920 / C4921;
        const double C4923 = C2821 * C4922 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4924 = (-0.00081290825 * xc_math::exp(-C4915) / C4916 + C4923) * C2796;
        const double C4925 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4926 = C2896 * C2786 * ((xc_math::exp(-C4911) + C4914) + C4924) / C4925;
        const double C4927 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4928 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4929 = xc_math::exp(-C4928) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4930 = C2821 * C4929 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4931 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4932 = xc_math::exp(-C4931) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4933 =
            C2821 * -0.00081290825 * C4932 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4934 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4935 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821 * C2796 *
                             (C4933 - 0.00081290825 * xc_math::exp(-C4934));
        const double C4936 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4937 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C4936) * 2 *
                             xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.);
        const double C4938 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C4939 =
            (xc_math::exp(-C4927) + C4930) + (2 * C4935 - C4937) / xc_math::pow(C4938, 2);
        const double C4940 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4941 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4942 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4943 = xc_math::exp(-C4942) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4944 = C2821 * C4943 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4945 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4946 = C2891 * C2786 * (xc_math::exp(-C4941) + C4944) * C2796 * C4945;
        const double C4947 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4948 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4949 = xc_math::exp(-C4948) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4950 = C2821 * C4949 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4951 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4952 = C2890 * C2786 * (xc_math::exp(-C4947) + C4950) * C2796 * C4951;
        const double C4953 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4954 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4953, 2);
        const double C4955 = C2888 * C2786 * C4939 / C4940 - (C4946 + C4952) / (4. * C4954);
        const double C4956 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4957 = xc_math::exp(-C4956) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4958 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4959 = xc_math::exp(-C4958) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4960 =
            0.00081290825 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C4959;
        const double C4961 = C2821 * C4960 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C4962 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4963 = xc_math::exp(-C4962) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4964 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4965 = xc_math::exp(-C4964) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C4966 = C2821 * C4965 * 2 * C2821 * xc_math::pow(C2786, 14. / 6.);
        const double C4967 =
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) * (C4961 + C4963) - C4966;
        const double C4968 = C4957 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) +
                             C4967 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 4);
        const double C4969 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4970 = (C4955 + C2896 * C2786 * C4968 * C2796 / C4969) * C2908;
        const double C4971 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4972 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C4973 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4974 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4975 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C4973 *
            2 * C4974;
        const double C4976 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4977 =
            C4975 + xc_math::pow(C4976, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4978 = xc_math::exp(-C4971) * C2821 * C2796 * C4972 * 4. * C4977;
        const double C4979 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4980 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4979, 2);
        const double C4981 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C4980, 2);
        const double C4982 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C4983 = (C4982 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2799, C2790 - 2);
        const double C4984 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4985 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4984, 2);
        const double C4986 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4987 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2799, C2791 - 2);
        const double C4988 = C4985 * xc_math::exp(-C4986) * C2821 * C2796 * C4987;
        const double C4989 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C4990 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4991 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4992 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4993 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C4991 *
            2 * C4992;
        const double C4994 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4995 =
            C4993 + xc_math::pow(C4994, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C4996 = xc_math::exp(-C4989) * C2821 * C2796 * C4990 * 4. * C4995;
        const double C4997 =
            C4996 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C4998 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C4999 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C4998, 2);
        const double C5000 = C4983 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C4988 - C4997) / xc_math::pow(4. * C4999, 2);
        const double C5001 = C2890 * C2786 * C4978 / (4. * C4981) + C2786 * C5000 * C2891;
        const double C5002 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5003 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5004 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5005 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5003) / C5004;
        const double C5006 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5007 = C2888 * C2786 * (xc_math::exp(-C5002) * C2821 + C5005) * C5006;
        const double C5008 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5009 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5008, 2);
        const double C5010 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5011 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5012 = xc_math::exp(-C5011) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5013 = C2821 * C5012 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5014 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5015 = C2896 * C2786 * (xc_math::exp(-C5010) + C5013) * C2796 * C5014;
        const double C5016 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5017 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5016, 2);
        const double C5018 = (C5001 - C5007 / (4. * C5009)) - C5015 / (4. * C5017);
        const double C5019 = ((C4882 * C2902 + (C4910 + C4926) * C2900) + C4970) + C5018 * C2903;
        matrix.upper[10] = C5019;

        const double C2909 = 0.;
        const double C2910 = 1;
        const double C2911 = C2909 / C2786;
        const double C2912 = C2911;
        const double C2913 = -C2911;
        const double C2914 = 0.;
        const double C2915 = C2914;
        const double C2916 = C2915;
        const double C2917 = C2916 / C2818;
        const double C2918 = C2917;
        const double C5020 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C5021 = (C5020 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2798, C2790 - 2);
        const double C5022 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5023 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5022, 2);
        const double C5024 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5025 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2798, C2791 - 2);
        const double C5026 = C5023 * xc_math::exp(-C5024) * C2821 * C2796 * C5025;
        const double C5027 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5028 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5029 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5030 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5031 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C5029 *
            2 * C5030;
        const double C5032 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5033 =
            C5031 + xc_math::pow(C5032, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5034 = xc_math::exp(-C5027) * C2821 * C2796 * C5028 * 4. * C5033;
        const double C5035 =
            C5034 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C5036 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5037 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5036, 2);
        const double C5038 = C5021 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C5026 - C5035) / xc_math::pow(4. * C5037, 2);
        const double C5039 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5040 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5041 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5042 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5043 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C5041 *
            2 * C5042;
        const double C5044 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5045 =
            C5043 + xc_math::pow(C5044, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5046 = xc_math::exp(-C5039) * C2821 * C2796 * C5040 * 4. * C5045;
        const double C5047 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5048 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5047, 2);
        const double C5049 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C5048, 2);
        const double C5050 = C2786 * C5038 * C2890 + C2891 * C2786 * C5046 / (4. * C5049);
        const double C5051 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5052 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5053 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5054 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5052) / C5053;
        const double C5055 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5056 = C2888 * C2786 * (xc_math::exp(-C5051) * C2821 + C5054) * C5055;
        const double C5057 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5058 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5057, 2);
        const double C5059 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5060 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5061 = xc_math::exp(-C5060) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5062 = C2821 * C5061 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5063 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5064 = C2896 * C2786 * (xc_math::exp(-C5059) + C5062) * C2796 * C5063;
        const double C5065 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5066 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5065, 2);
        const double C5067 = (C5050 - C5056 / (4. * C5058)) - C5064 / (4. * C5066);
        const double C5068 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5069 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5070 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5071 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5072 = C2796 * C2821 * 0.0000006608198229 * xc_math::exp(-C5070) / C5071;
        const double C5073 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5074 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821 *
                             (C5072 + C2821 * -0.00081290825 * xc_math::exp(-C5073));
        const double C5075 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5076 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5075) *
                             xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5077 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5078 = (2 * C5074 - C5076 / xc_math::sqrt(C2796)) / xc_math::pow(C5077, 2);
        const double C5079 = C2821 * -0.00081290825 * xc_math::exp(-C5068) / C5069 + C5078;
        const double C5080 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5081 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5082 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5083 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5084 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5082) / C5083;
        const double C5085 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5086 = C2891 * C2786 * (xc_math::exp(-C5081) * C2821 + C5084) * C5085;
        const double C5087 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5088 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5089 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5090 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5088) / C5089;
        const double C5091 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5092 = C2890 * C2786 * (xc_math::exp(-C5087) * C2821 + C5090) * C5091;
        const double C5093 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5094 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5093, 2);
        const double C5095 = C2888 * C2786 * C5079 / C5080 - (C5086 + C5092) / (4. * C5094);
        const double C5096 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5097 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5098 = xc_math::exp(-C5097) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5099 = C2821 * C5098 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5100 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5101 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5102 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5103 = xc_math::exp(-C5102) * 0.00081290825 * xc_math::pow(C2786, 7. / 6.);
        const double C5104 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5105 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * -0.00081290825 *
                             xc_math::exp(-C5104);
        const double C5106 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5107 = C5103 / (2 * xc_math::sqrt(C2796)) + 0.00081290825 * C5105 / C5106;
        const double C5108 = C2821 * C5107 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5109 = (-0.00081290825 * xc_math::exp(-C5100) / C5101 + C5108) * C2796;
        const double C5110 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5111 = C2896 * C2786 * ((xc_math::exp(-C5096) + C5099) + C5109) / C5110;
        const double C5112 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5113 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5114 = xc_math::exp(-C5113) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5115 = C2821 * C5114 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5116 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5117 = xc_math::exp(-C5116) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5118 =
            C2821 * -0.00081290825 * C5117 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5119 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5120 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821 * C2796 *
                             (C5118 - 0.00081290825 * xc_math::exp(-C5119));
        const double C5121 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5122 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5121) * 2 *
                             xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.);
        const double C5123 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5124 =
            (xc_math::exp(-C5112) + C5115) + (2 * C5120 - C5122) / xc_math::pow(C5123, 2);
        const double C5125 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5126 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5127 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5128 = xc_math::exp(-C5127) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5129 = C2821 * C5128 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5130 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5131 = C2891 * C2786 * (xc_math::exp(-C5126) + C5129) * C2796 * C5130;
        const double C5132 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5133 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5134 = xc_math::exp(-C5133) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5135 = C2821 * C5134 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5136 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5137 = C2890 * C2786 * (xc_math::exp(-C5132) + C5135) * C2796 * C5136;
        const double C5138 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5139 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5138, 2);
        const double C5140 = C2888 * C2786 * C5124 / C5125 - (C5131 + C5137) / (4. * C5139);
        const double C5141 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5142 = xc_math::exp(-C5141) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5143 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5144 = xc_math::exp(-C5143) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5145 =
            0.00081290825 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C5144;
        const double C5146 = C2821 * C5145 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5147 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5148 = xc_math::exp(-C5147) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5149 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5150 = xc_math::exp(-C5149) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5151 = C2821 * C5150 * 2 * C2821 * xc_math::pow(C2786, 14. / 6.);
        const double C5152 =
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) * (C5146 + C5148) - C5151;
        const double C5153 = C5142 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) +
                             C5152 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 4);
        const double C5154 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5155 = (C5140 + C2896 * C2786 * C5153 * C2796 / C5154) * C2918;
        const double C5156 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5157 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5158 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5159 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5160 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C5158 *
            2 * C5159;
        const double C5161 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5162 =
            C5160 + xc_math::pow(C5161, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5163 = xc_math::exp(-C5156) * C2821 * C2796 * C5157 * 4. * C5162;
        const double C5164 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5165 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5164, 2);
        const double C5166 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C5165, 2);
        const double C5167 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C5168 = (C5167 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2799, C2790 - 2);
        const double C5169 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5170 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5169, 2);
        const double C5171 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5172 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2799, C2791 - 2);
        const double C5173 = C5170 * xc_math::exp(-C5171) * C2821 * C2796 * C5172;
        const double C5174 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5175 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5176 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5177 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5178 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C5176 *
            2 * C5177;
        const double C5179 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5180 =
            C5178 + xc_math::pow(C5179, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5181 = xc_math::exp(-C5174) * C2821 * C2796 * C5175 * 4. * C5180;
        const double C5182 =
            C5181 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C5183 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5184 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5183, 2);
        const double C5185 = C5168 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C5173 - C5182) / xc_math::pow(4. * C5184, 2);
        const double C5186 = C2890 * C2786 * C5163 / (4. * C5166) + C2786 * C5185 * C2891;
        const double C5187 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5188 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5189 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5190 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5188) / C5189;
        const double C5191 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5192 = C2888 * C2786 * (xc_math::exp(-C5187) * C2821 + C5190) * C5191;
        const double C5193 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5194 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5193, 2);
        const double C5195 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5196 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5197 = xc_math::exp(-C5196) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5198 = C2821 * C5197 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5199 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5200 = C2896 * C2786 * (xc_math::exp(-C5195) + C5198) * C2796 * C5199;
        const double C5201 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5202 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5201, 2);
        const double C5203 = (C5186 - C5192 / (4. * C5194)) - C5200 / (4. * C5202);
        const double C5204 = ((C5067 * C2912 + (C5095 + C5111) * C2910) + C5155) + C5203 * C2913;
        matrix.upper[11] = C5204;

        const double C5205 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C5206 = (C5205 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2798, C2790 - 2);
        const double C5207 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5208 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5207, 2);
        const double C5209 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5210 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2798, C2791 - 2);
        const double C5211 = C5208 * xc_math::exp(-C5209) * C2821 * C2796 * C5210;
        const double C5212 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5213 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5214 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5215 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5216 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C5214 *
            2 * C5215;
        const double C5217 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5218 =
            C5216 + xc_math::pow(C5217, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5219 = xc_math::exp(-C5212) * C2821 * C2796 * C5213 * 4. * C5218;
        const double C5220 =
            C5219 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C5221 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5222 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5221, 2);
        const double C5223 = C5206 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C5211 - C5220) / xc_math::pow(4. * C5222, 2);
        const double C5224 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5225 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5226 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5227 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5228 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C5226 *
            2 * C5227;
        const double C5229 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5230 =
            C5228 + xc_math::pow(C5229, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5231 = xc_math::exp(-C5224) * C2821 * C2796 * C5225 * 4. * C5230;
        const double C5232 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5233 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5232, 2);
        const double C5234 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C5233, 2);
        const double C5235 = C2786 * C5223 * C2902 + C2903 * C2786 * C5231 / (4. * C5234);
        const double C5236 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5237 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5238 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5239 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5237) / C5238;
        const double C5240 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5241 = C2900 * C2786 * (xc_math::exp(-C5236) * C2821 + C5239) * C5240;
        const double C5242 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5243 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5242, 2);
        const double C5244 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5245 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5246 = xc_math::exp(-C5245) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5247 = C2821 * C5246 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5248 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5249 = C2908 * C2786 * (xc_math::exp(-C5244) + C5247) * C2796 * C5248;
        const double C5250 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5251 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5250, 2);
        const double C5252 = (C5235 - C5241 / (4. * C5243)) - C5249 / (4. * C5251);
        const double C5253 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5254 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5255 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5256 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5257 = C2796 * C2821 * 0.0000006608198229 * xc_math::exp(-C5255) / C5256;
        const double C5258 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5259 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821 *
                             (C5257 + C2821 * -0.00081290825 * xc_math::exp(-C5258));
        const double C5260 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5261 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5260) *
                             xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5262 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5263 = (2 * C5259 - C5261 / xc_math::sqrt(C2796)) / xc_math::pow(C5262, 2);
        const double C5264 = C2821 * -0.00081290825 * xc_math::exp(-C5253) / C5254 + C5263;
        const double C5265 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5266 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5267 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5268 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5269 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5267) / C5268;
        const double C5270 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5271 = C2903 * C2786 * (xc_math::exp(-C5266) * C2821 + C5269) * C5270;
        const double C5272 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5273 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5274 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5275 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5273) / C5274;
        const double C5276 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5277 = C2902 * C2786 * (xc_math::exp(-C5272) * C2821 + C5275) * C5276;
        const double C5278 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5279 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5278, 2);
        const double C5280 = C2900 * C2786 * C5264 / C5265 - (C5271 + C5277) / (4. * C5279);
        const double C5281 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5282 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5283 = xc_math::exp(-C5282) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5284 = C2821 * C5283 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5285 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5286 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5287 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5288 = xc_math::exp(-C5287) * 0.00081290825 * xc_math::pow(C2786, 7. / 6.);
        const double C5289 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5290 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * -0.00081290825 *
                             xc_math::exp(-C5289);
        const double C5291 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5292 = C5288 / (2 * xc_math::sqrt(C2796)) + 0.00081290825 * C5290 / C5291;
        const double C5293 = C2821 * C5292 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5294 = (-0.00081290825 * xc_math::exp(-C5285) / C5286 + C5293) * C2796;
        const double C5295 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5296 = C2908 * C2786 * ((xc_math::exp(-C5281) + C5284) + C5294) / C5295;
        const double C5297 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5298 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5299 = xc_math::exp(-C5298) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5300 = C2821 * C5299 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5301 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5302 = xc_math::exp(-C5301) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5303 =
            C2821 * -0.00081290825 * C5302 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5304 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5305 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821 * C2796 *
                             (C5303 - 0.00081290825 * xc_math::exp(-C5304));
        const double C5306 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5307 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5306) * 2 *
                             xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.);
        const double C5308 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5309 =
            (xc_math::exp(-C5297) + C5300) + (2 * C5305 - C5307) / xc_math::pow(C5308, 2);
        const double C5310 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5311 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5312 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5313 = xc_math::exp(-C5312) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5314 = C2821 * C5313 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5315 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5316 = C2903 * C2786 * (xc_math::exp(-C5311) + C5314) * C2796 * C5315;
        const double C5317 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5318 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5319 = xc_math::exp(-C5318) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5320 = C2821 * C5319 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5321 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5322 = C2902 * C2786 * (xc_math::exp(-C5317) + C5320) * C2796 * C5321;
        const double C5323 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5324 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5323, 2);
        const double C5325 = C2900 * C2786 * C5309 / C5310 - (C5316 + C5322) / (4. * C5324);
        const double C5326 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5327 = xc_math::exp(-C5326) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5328 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5329 = xc_math::exp(-C5328) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5330 =
            0.00081290825 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C5329;
        const double C5331 = C2821 * C5330 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5332 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5333 = xc_math::exp(-C5332) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5334 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5335 = xc_math::exp(-C5334) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5336 = C2821 * C5335 * 2 * C2821 * xc_math::pow(C2786, 14. / 6.);
        const double C5337 =
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) * (C5331 + C5333) - C5336;
        const double C5338 = C5327 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) +
                             C5337 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 4);
        const double C5339 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5340 = (C5325 + C2908 * C2786 * C5338 * C2796 / C5339) * C2908;
        const double C5341 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5342 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5343 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5344 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5345 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C5343 *
            2 * C5344;
        const double C5346 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5347 =
            C5345 + xc_math::pow(C5346, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5348 = xc_math::exp(-C5341) * C2821 * C2796 * C5342 * 4. * C5347;
        const double C5349 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5350 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5349, 2);
        const double C5351 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C5350, 2);
        const double C5352 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C5353 = (C5352 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2799, C2790 - 2);
        const double C5354 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5355 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5354, 2);
        const double C5356 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5357 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2799, C2791 - 2);
        const double C5358 = C5355 * xc_math::exp(-C5356) * C2821 * C2796 * C5357;
        const double C5359 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5360 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5361 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5362 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5363 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C5361 *
            2 * C5362;
        const double C5364 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5365 =
            C5363 + xc_math::pow(C5364, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5366 = xc_math::exp(-C5359) * C2821 * C2796 * C5360 * 4. * C5365;
        const double C5367 =
            C5366 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C5368 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5369 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5368, 2);
        const double C5370 = C5353 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C5358 - C5367) / xc_math::pow(4. * C5369, 2);
        const double C5371 = C2902 * C2786 * C5348 / (4. * C5351) + C2786 * C5370 * C2903;
        const double C5372 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5373 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5374 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5375 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5373) / C5374;
        const double C5376 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5377 = C2900 * C2786 * (xc_math::exp(-C5372) * C2821 + C5375) * C5376;
        const double C5378 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5379 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5378, 2);
        const double C5380 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5381 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5382 = xc_math::exp(-C5381) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5383 = C2821 * C5382 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5384 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5385 = C2908 * C2786 * (xc_math::exp(-C5380) + C5383) * C2796 * C5384;
        const double C5386 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5387 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5386, 2);
        const double C5388 = (C5371 - C5377 / (4. * C5379)) - C5385 / (4. * C5387);
        const double C5389 = ((C5252 * C2902 + (C5280 + C5296) * C2900) + C5340) + C5388 * C2903;
        matrix.upper[12] = C5389;

        const double C5390 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C5391 = (C5390 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2798, C2790 - 2);
        const double C5392 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5393 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5392, 2);
        const double C5394 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5395 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2798, C2791 - 2);
        const double C5396 = C5393 * xc_math::exp(-C5394) * C2821 * C2796 * C5395;
        const double C5397 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5398 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5399 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5400 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5401 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C5399 *
            2 * C5400;
        const double C5402 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5403 =
            C5401 + xc_math::pow(C5402, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5404 = xc_math::exp(-C5397) * C2821 * C2796 * C5398 * 4. * C5403;
        const double C5405 =
            C5404 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C5406 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5407 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5406, 2);
        const double C5408 = C5391 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C5396 - C5405) / xc_math::pow(4. * C5407, 2);
        const double C5409 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5410 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5411 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5412 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5413 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C5411 *
            2 * C5412;
        const double C5414 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5415 =
            C5413 + xc_math::pow(C5414, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5416 = xc_math::exp(-C5409) * C2821 * C2796 * C5410 * 4. * C5415;
        const double C5417 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5418 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5417, 2);
        const double C5419 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C5418, 2);
        const double C5420 = C2786 * C5408 * C2902 + C2903 * C2786 * C5416 / (4. * C5419);
        const double C5421 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5422 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5423 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5424 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5422) / C5423;
        const double C5425 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5426 = C2900 * C2786 * (xc_math::exp(-C5421) * C2821 + C5424) * C5425;
        const double C5427 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5428 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5427, 2);
        const double C5429 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5430 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5431 = xc_math::exp(-C5430) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5432 = C2821 * C5431 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5433 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5434 = C2908 * C2786 * (xc_math::exp(-C5429) + C5432) * C2796 * C5433;
        const double C5435 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5436 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5435, 2);
        const double C5437 = (C5420 - C5426 / (4. * C5428)) - C5434 / (4. * C5436);
        const double C5438 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5439 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5440 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5441 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5442 = C2796 * C2821 * 0.0000006608198229 * xc_math::exp(-C5440) / C5441;
        const double C5443 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5444 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821 *
                             (C5442 + C2821 * -0.00081290825 * xc_math::exp(-C5443));
        const double C5445 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5446 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5445) *
                             xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5447 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5448 = (2 * C5444 - C5446 / xc_math::sqrt(C2796)) / xc_math::pow(C5447, 2);
        const double C5449 = C2821 * -0.00081290825 * xc_math::exp(-C5438) / C5439 + C5448;
        const double C5450 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5451 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5452 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5453 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5454 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5452) / C5453;
        const double C5455 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5456 = C2903 * C2786 * (xc_math::exp(-C5451) * C2821 + C5454) * C5455;
        const double C5457 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5458 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5459 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5460 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5458) / C5459;
        const double C5461 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5462 = C2902 * C2786 * (xc_math::exp(-C5457) * C2821 + C5460) * C5461;
        const double C5463 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5464 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5463, 2);
        const double C5465 = C2900 * C2786 * C5449 / C5450 - (C5456 + C5462) / (4. * C5464);
        const double C5466 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5467 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5468 = xc_math::exp(-C5467) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5469 = C2821 * C5468 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5470 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5471 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5472 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5473 = xc_math::exp(-C5472) * 0.00081290825 * xc_math::pow(C2786, 7. / 6.);
        const double C5474 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5475 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * -0.00081290825 *
                             xc_math::exp(-C5474);
        const double C5476 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5477 = C5473 / (2 * xc_math::sqrt(C2796)) + 0.00081290825 * C5475 / C5476;
        const double C5478 = C2821 * C5477 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5479 = (-0.00081290825 * xc_math::exp(-C5470) / C5471 + C5478) * C2796;
        const double C5480 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5481 = C2908 * C2786 * ((xc_math::exp(-C5466) + C5469) + C5479) / C5480;
        const double C5482 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5483 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5484 = xc_math::exp(-C5483) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5485 = C2821 * C5484 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5486 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5487 = xc_math::exp(-C5486) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5488 =
            C2821 * -0.00081290825 * C5487 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5489 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5490 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821 * C2796 *
                             (C5488 - 0.00081290825 * xc_math::exp(-C5489));
        const double C5491 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5492 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5491) * 2 *
                             xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.);
        const double C5493 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5494 =
            (xc_math::exp(-C5482) + C5485) + (2 * C5490 - C5492) / xc_math::pow(C5493, 2);
        const double C5495 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5496 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5497 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5498 = xc_math::exp(-C5497) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5499 = C2821 * C5498 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5500 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5501 = C2903 * C2786 * (xc_math::exp(-C5496) + C5499) * C2796 * C5500;
        const double C5502 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5503 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5504 = xc_math::exp(-C5503) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5505 = C2821 * C5504 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5506 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5507 = C2902 * C2786 * (xc_math::exp(-C5502) + C5505) * C2796 * C5506;
        const double C5508 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5509 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5508, 2);
        const double C5510 = C2900 * C2786 * C5494 / C5495 - (C5501 + C5507) / (4. * C5509);
        const double C5511 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5512 = xc_math::exp(-C5511) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5513 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5514 = xc_math::exp(-C5513) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5515 =
            0.00081290825 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C5514;
        const double C5516 = C2821 * C5515 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5517 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5518 = xc_math::exp(-C5517) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5519 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5520 = xc_math::exp(-C5519) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5521 = C2821 * C5520 * 2 * C2821 * xc_math::pow(C2786, 14. / 6.);
        const double C5522 =
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) * (C5516 + C5518) - C5521;
        const double C5523 = C5512 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) +
                             C5522 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 4);
        const double C5524 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5525 = (C5510 + C2908 * C2786 * C5523 * C2796 / C5524) * C2918;
        const double C5526 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5527 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5528 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5529 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5530 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C5528 *
            2 * C5529;
        const double C5531 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5532 =
            C5530 + xc_math::pow(C5531, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5533 = xc_math::exp(-C5526) * C2821 * C2796 * C5527 * 4. * C5532;
        const double C5534 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5535 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5534, 2);
        const double C5536 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C5535, 2);
        const double C5537 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C5538 = (C5537 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2799, C2790 - 2);
        const double C5539 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5540 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5539, 2);
        const double C5541 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5542 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2799, C2791 - 2);
        const double C5543 = C5540 * xc_math::exp(-C5541) * C2821 * C2796 * C5542;
        const double C5544 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5545 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5546 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5547 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5548 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C5546 *
            2 * C5547;
        const double C5549 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5550 =
            C5548 + xc_math::pow(C5549, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5551 = xc_math::exp(-C5544) * C2821 * C2796 * C5545 * 4. * C5550;
        const double C5552 =
            C5551 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C5553 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5554 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5553, 2);
        const double C5555 = C5538 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C5543 - C5552) / xc_math::pow(4. * C5554, 2);
        const double C5556 = C2902 * C2786 * C5533 / (4. * C5536) + C2786 * C5555 * C2903;
        const double C5557 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5558 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5559 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5560 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5558) / C5559;
        const double C5561 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5562 = C2900 * C2786 * (xc_math::exp(-C5557) * C2821 + C5560) * C5561;
        const double C5563 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5564 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5563, 2);
        const double C5565 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5566 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5567 = xc_math::exp(-C5566) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5568 = C2821 * C5567 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5569 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5570 = C2908 * C2786 * (xc_math::exp(-C5565) + C5568) * C2796 * C5569;
        const double C5571 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5572 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5571, 2);
        const double C5573 = (C5556 - C5562 / (4. * C5564)) - C5570 / (4. * C5572);
        const double C5574 = ((C5437 * C2912 + (C5465 + C5481) * C2910) + C5525) + C5573 * C2913;
        matrix.upper[13] = C5574;

        const double C5575 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C5576 = (C5575 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2798, C2790 - 2);
        const double C5577 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5578 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5577, 2);
        const double C5579 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5580 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2798, C2791 - 2);
        const double C5581 = C5578 * xc_math::exp(-C5579) * C2821 * C2796 * C5580;
        const double C5582 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5583 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5584 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5585 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5586 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C5584 *
            2 * C5585;
        const double C5587 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5588 =
            C5586 + xc_math::pow(C5587, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5589 = xc_math::exp(-C5582) * C2821 * C2796 * C5583 * 4. * C5588;
        const double C5590 =
            C5589 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C5591 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5592 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5591, 2);
        const double C5593 = C5576 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C5581 - C5590) / xc_math::pow(4. * C5592, 2);
        const double C5594 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5595 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5596 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5597 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5598 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C5596 *
            2 * C5597;
        const double C5599 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5600 =
            C5598 + xc_math::pow(C5599, 2) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5601 = xc_math::exp(-C5594) * C2821 * C2796 * C5595 * 4. * C5600;
        const double C5602 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5603 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5602, 2);
        const double C5604 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C5603, 2);
        const double C5605 = C2786 * C5593 * C2912 + C2913 * C2786 * C5601 / (4. * C5604);
        const double C5606 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5607 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5608 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5609 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5607) / C5608;
        const double C5610 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5611 = C2910 * C2786 * (xc_math::exp(-C5606) * C2821 + C5609) * C5610;
        const double C5612 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5613 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5612, 2);
        const double C5614 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5615 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5616 = xc_math::exp(-C5615) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5617 = C2821 * C5616 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5618 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5619 = C2918 * C2786 * (xc_math::exp(-C5614) + C5617) * C2796 * C5618;
        const double C5620 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5621 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5620, 2);
        const double C5622 = (C5605 - C5611 / (4. * C5613)) - C5619 / (4. * C5621);
        const double C5623 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5624 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5625 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5626 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5627 = C2796 * C2821 * 0.0000006608198229 * xc_math::exp(-C5625) / C5626;
        const double C5628 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5629 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821 *
                             (C5627 + C2821 * -0.00081290825 * xc_math::exp(-C5628));
        const double C5630 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5631 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5630) *
                             xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5632 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5633 = (2 * C5629 - C5631 / xc_math::sqrt(C2796)) / xc_math::pow(C5632, 2);
        const double C5634 = C2821 * -0.00081290825 * xc_math::exp(-C5623) / C5624 + C5633;
        const double C5635 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5636 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5637 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5638 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5639 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5637) / C5638;
        const double C5640 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5641 = C2913 * C2786 * (xc_math::exp(-C5636) * C2821 + C5639) * C5640;
        const double C5642 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5643 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5644 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5645 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5643) / C5644;
        const double C5646 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5647 = C2912 * C2786 * (xc_math::exp(-C5642) * C2821 + C5645) * C5646;
        const double C5648 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5649 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5648, 2);
        const double C5650 = C2910 * C2786 * C5634 / C5635 - (C5641 + C5647) / (4. * C5649);
        const double C5651 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5652 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5653 = xc_math::exp(-C5652) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5654 = C2821 * C5653 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5655 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5656 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5657 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5658 = xc_math::exp(-C5657) * 0.00081290825 * xc_math::pow(C2786, 7. / 6.);
        const double C5659 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5660 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * -0.00081290825 *
                             xc_math::exp(-C5659);
        const double C5661 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5662 = C5658 / (2 * xc_math::sqrt(C2796)) + 0.00081290825 * C5660 / C5661;
        const double C5663 = C2821 * C5662 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5664 = (-0.00081290825 * xc_math::exp(-C5655) / C5656 + C5663) * C2796;
        const double C5665 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5666 = C2918 * C2786 * ((xc_math::exp(-C5651) + C5654) + C5664) / C5665;
        const double C5667 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5668 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5669 = xc_math::exp(-C5668) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5670 = C2821 * C5669 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5671 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5672 = xc_math::exp(-C5671) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5673 =
            C2821 * -0.00081290825 * C5672 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5674 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5675 = xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821 * C2796 *
                             (C5673 - 0.00081290825 * xc_math::exp(-C5674));
        const double C5676 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5677 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5676) * 2 *
                             xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.);
        const double C5678 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5679 =
            (xc_math::exp(-C5667) + C5670) + (2 * C5675 - C5677) / xc_math::pow(C5678, 2);
        const double C5680 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5681 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5682 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5683 = xc_math::exp(-C5682) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5684 = C2821 * C5683 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5685 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5686 = C2913 * C2786 * (xc_math::exp(-C5681) + C5684) * C2796 * C5685;
        const double C5687 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5688 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5689 = xc_math::exp(-C5688) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5690 = C2821 * C5689 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5691 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5692 = C2912 * C2786 * (xc_math::exp(-C5687) + C5690) * C2796 * C5691;
        const double C5693 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5694 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5693, 2);
        const double C5695 = C2910 * C2786 * C5679 / C5680 - (C5686 + C5692) / (4. * C5694);
        const double C5696 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5697 = xc_math::exp(-C5696) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5698 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5699 = xc_math::exp(-C5698) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5700 =
            0.00081290825 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C5699;
        const double C5701 = C2821 * C5700 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5702 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5703 = xc_math::exp(-C5702) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5704 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5705 = xc_math::exp(-C5704) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5706 = C2821 * C5705 * 2 * C2821 * xc_math::pow(C2786, 14. / 6.);
        const double C5707 =
            xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) * (C5701 + C5703) - C5706;
        const double C5708 = C5697 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2) +
                             C5707 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 4);
        const double C5709 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5710 = (C5695 + C2918 * C2786 * C5708 * C2796 / C5709) * C2918;
        const double C5711 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5712 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2798, C2791 - 1);
        const double C5713 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5714 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5715 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C5713 *
            2 * C5714;
        const double C5716 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5717 =
            C5715 + xc_math::pow(C5716, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5718 = xc_math::exp(-C5711) * C2821 * C2796 * C5712 * 4. * C5717;
        const double C5719 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5720 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5719, 2);
        const double C5721 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(4. * C5720, 2);
        const double C5722 = ((0.01555 * C2809 + 0.0007 * C2811) - 0.0269) - 0.0048 * C2802;
        const double C5723 = (C5722 - C2822) * C2790 * (C2790 - 1) * xc_math::pow(C2799, C2790 - 2);
        const double C5724 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5725 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5724, 2);
        const double C5726 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5727 =
            xc_math::pow(C2786, 7. / 3.) * C2791 * (C2791 - 1) * xc_math::pow(C2799, C2791 - 2);
        const double C5728 = C5725 * xc_math::exp(-C5726) * C2821 * C2796 * C5727;
        const double C5729 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5730 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5731 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5732 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5733 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) * C5731 *
            2 * C5732;
        const double C5734 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5735 =
            C5733 + xc_math::pow(C5734, 2) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5736 = xc_math::exp(-C5729) * C2821 * C2796 * C5730 * 4. * C5735;
        const double C5737 =
            C5736 /
            (4. * xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.));
        const double C5738 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5739 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5738, 2);
        const double C5740 = C5723 / (2. * (xc_math::pow(2., C2788) - 1.)) -
                             (4. * C5728 - C5737) / xc_math::pow(4. * C5739, 2);
        const double C5741 = C2912 * C2786 * C5718 / (4. * C5721) + C2786 * C5740 * C2913;
        const double C5742 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5743 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5744 = 2 * xc_math::sqrt(C2796) * xc_math::pow(C2786, 7. / 6.) * C2821;
        const double C5745 = C2796 * C2821 * -0.00081290825 * xc_math::exp(-C5743) / C5744;
        const double C5746 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5747 = C2910 * C2786 * (xc_math::exp(-C5742) * C2821 + C5745) * C5746;
        const double C5748 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5749 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5748, 2);
        const double C5750 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5751 =
            0.00081290825 * xc_math::sqrt(C2796) / (xc_math::pow(C2786, 7. / 6.) * C2821);
        const double C5752 = xc_math::exp(-C5751) * 0.00081290825 * xc_math::sqrt(C2796) *
                             xc_math::pow(C2786, 7. / 6.);
        const double C5753 = C2821 * C5752 / xc_math::pow(xc_math::pow(C2786, 7. / 6.) * C2821, 2);
        const double C5754 = xc_math::pow(C2786, 7. / 3.) * C2791 * xc_math::pow(C2799, C2791 - 1);
        const double C5755 = C2918 * C2786 * (xc_math::exp(-C5750) + C5753) * C2796 * C5754;
        const double C5756 =
            xc_math::pow(C2786, 7. / 3.) *
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.);
        const double C5757 =
            xc_math::sqrt((xc_math::pow(C2798, C2791) + xc_math::pow(C2799, C2791)) / 2.) *
            xc_math::pow(C5756, 2);
        const double C5758 = (C5741 - C5747 / (4. * C5749)) - C5755 / (4. * C5757);
        const double C5759 = ((C5622 * C2912 + (C5650 + C5666) * C2910) + C5710) + C5758 * C2913;
        matrix.upper[14] = C5759;
    }
}

} // namespace excgrid::device::kernels
