
// excgrid codegen source: the PW92 LDA correlation functional (Perdew-Wang 1992).
// Formula from the PW92 paper.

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

EXCGRID_HD XcKernelValue Pw92Correlation(double rhoA, double rhoB) {
    constexpr double eps = std::numeric_limits<double>::epsilon();
    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;

    XcKernelValue result;

    if (rhoA + rhoB < 2. * eps)
    {
        return result;
    }

    if (rhoA >= eps && rhoB >= eps)
    {
        const double C1989 = rhoA + rhoB;
        const double C1990 = rhoA - rhoB;
        const double C1991 = 1. / 3.;
        const double C1992 = 2. / 3.;
        const double C1993 = 4. / 3.;
        const double C1994 = 0.9999999999999999 * C1990;
        const double C1995 = Pi * C1989;
        const double C1996 = C1990 / C1989;
        const double C1997 = xc_math::pow(2., C1991);
        const double C1998 = 4. * C1995;
        const double C1999 = C1997 - 1.;
        const double C2000 = C1994 / C1989;
        const double C2001 = xc_math::pow(C1996, 4);
        const double C2002 = C2000 + 1.;
        const double C2003 = 1. - C2000;
        const double C2004 = 3. / C1998;
        const double C2005 = xc_math::sqrt(C2004);
        const double C2006 = xc_math::pow(C2002, C1993);
        const double C2007 = xc_math::pow(C2003, C1993);
        const double C2008 = xc_math::pow(C2004, C1991);
        const double C2009 = xc_math::pow(C2004, C1992);
        const double C2010 = 0.2137 * C2008;
        const double C2011 = 0.49294 * C2009;
        const double C2012 = 1.6382 * C2005;
        const double C2013 = 3.5876 * C2008;
        const double C2014 = C2006 + C2007;
        const double C2015 = xc_math::sqrt(C2008);
        const double C2016 = 7.5957 * C2015;
        const double C2017 = C2010 + 1.;
        const double C2018 = C2014 - 2.;
        const double C2019 = C2016 + C2013;
        const double C2020 = C2019 + C2012;
        const double C2021 = C2020 + C2011;
        const double C2022 = 0.062182 * C2021;
        const double C2023 = 1. / C2022;
        const double C2024 = C2023 + 1.;
        const double C2025 = xc_math::log(C2024);
        const double C2026 = C2017 * C2025;
        const double C2027 = 0.062182 * C2026;

        result.exc =
            C1989 *
            ((0.033774 * (0.11125 * C2008 + 1.) *
                  xc_math::log(
                      1. / (0.033774 * (((10.357 * C2015 + 3.6231 * C2008) + 0.88026 * C2005) +
                                        0.49671 * C2009)) +
                      1.) *
                  C2018 * (1. - C2001) / (3.4198418683227306 * C1999) -
              C2027) +
             C2001 *
                 (C2027 - 0.03109 * (0.20548 * C2008 + 1.) *
                              xc_math::log(1. / (0.03109 * (((14.1189 * C2015 + 6.1977 * C2008) +
                                                             3.3662 * C2005) +
                                                            0.62517 * C2009)) +
                                           1.)) *
                 C2018 / (2. * C1999));
    } else if (rhoA < eps)
    {
        const double C2029 = -0.9999999999999999 * rhoB;
        const double C2030 = Pi * rhoB;
        const double C2031 = -rhoB;
        const double C2032 = 1. / 3.;
        const double C2033 = 2. / 3.;
        const double C2034 = 4. / 3.;
        const double C2035 = 4. * C2030;
        const double C2036 = C2029 / rhoB;
        const double C2037 = C2031 / rhoB;
        const double C2038 = xc_math::pow(2., C2032);
        const double C2039 = C2036 + 1.;
        const double C2040 = 1. - C2036;
        const double C2041 = C2038 - 1.;
        const double C2042 = 3. / C2035;
        const double C2043 = xc_math::pow(C2037, 4);
        const double C2044 = xc_math::sqrt(C2042);
        const double C2045 = xc_math::pow(C2039, C2034);
        const double C2046 = xc_math::pow(C2040, C2034);
        const double C2047 = xc_math::pow(C2042, C2032);
        const double C2048 = xc_math::pow(C2042, C2033);
        const double C2049 = 0.2137 * C2047;
        const double C2050 = 0.49294 * C2048;
        const double C2051 = 1.6382 * C2044;
        const double C2052 = 3.5876 * C2047;
        const double C2053 = C2045 + C2046;
        const double C2054 = xc_math::sqrt(C2047);
        const double C2055 = 7.5957 * C2054;
        const double C2056 = C2049 + 1.;
        const double C2057 = C2053 - 2.;
        const double C2058 = C2055 + C2052;
        const double C2059 = C2058 + C2051;
        const double C2060 = C2059 + C2050;
        const double C2061 = 0.062182 * C2060;
        const double C2062 = 1. / C2061;
        const double C2063 = C2062 + 1.;
        const double C2064 = xc_math::log(C2063);
        const double C2065 = C2056 * C2064;
        const double C2066 = 0.062182 * C2065;

        result.exc =
            rhoB *
            ((0.033774 * (0.11125 * C2047 + 1.) *
                  xc_math::log(
                      1. / (0.033774 * (((10.357 * C2054 + 3.6231 * C2047) + 0.88026 * C2044) +
                                        0.49671 * C2048)) +
                      1.) *
                  C2057 * (1. - C2043) / (3.4198418683227306 * C2041) -
              C2066) +
             C2043 *
                 (C2066 - 0.03109 * (0.20548 * C2047 + 1.) *
                              xc_math::log(1. / (0.03109 * (((14.1189 * C2054 + 6.1977 * C2047) +
                                                             3.3662 * C2044) +
                                                            0.62517 * C2048)) +
                                           1.)) *
                 C2057 / (2. * C2041));
    } else
    {
        const double C2068 = 0.9999999999999999 * rhoA;
        const double C2069 = Pi * rhoA;
        const double C2070 = 1. / 3.;
        const double C2071 = 2. / 3.;
        const double C2072 = 4. / 3.;
        const double C2073 = 4. * C2069;
        const double C2074 = C2068 / rhoA;
        const double C2075 = 3. / C2073;
        const double C2076 = xc_math::sqrt(C2075);
        const double C2077 = xc_math::pow(C2075, C2070);
        const double C2078 = xc_math::pow(C2075, C2071);
        const double C2079 = 0.2137 * C2077;
        const double C2080 = 0.49294 * C2078;
        const double C2081 = 1.6382 * C2076;
        const double C2082 = 3.5876 * C2077;
        const double C2083 = xc_math::sqrt(C2077);
        const double C2084 = 7.5957 * C2083;
        const double C2085 = C2079 + 1.;
        const double C2086 = C2084 + C2082;
        const double C2087 = C2086 + C2081;
        const double C2088 = C2087 + C2080;
        const double C2089 = 0.062182 * C2088;
        const double C2090 = 1. / C2089;
        const double C2091 = C2090 + 1.;
        const double C2092 = xc_math::log(C2091);
        const double C2093 = C2085 * C2092;
        const double C2094 = 0.062182 * C2093;

        result.exc =
            rhoA * ((C2094 - 0.03109 * (0.20548 * C2077 + 1.) *
                                 xc_math::log(1. / (0.03109 * (((14.1189 * C2083 + 6.1977 * C2077) +
                                                                3.3662 * C2076) +
                                                               0.62517 * C2078)) +
                                              1.)) *
                        ((xc_math::pow(C2074 + 1., C2072) + xc_math::pow(1. - C2074, C2072)) - 2.) /
                        (2. * (xc_math::pow(2., C2070) - 1.)) -
                    C2094);
    }

    if (rhoA >= eps)
    {
        const double C1989 = rhoA + rhoB;
        const double C1990 = rhoA - rhoB;
        const double C1991 = 1. / 3.;
        const double C1992 = 2. / 3.;
        const double C1993 = 4. / 3.;
        const double C1994 = 0.9999999999999999 * C1990;
        const double C1995 = Pi * C1989;
        const double C1996 = C1990 / C1989;
        const double C1997 = xc_math::pow(2., C1991);
        const double C1998 = 4. * C1995;
        const double C1999 = C1997 - 1.;
        const double C2000 = C1994 / C1989;
        const double C2001 = xc_math::pow(C1996, 4);
        const double C2002 = C2000 + 1.;
        const double C2003 = 1. - C2000;
        const double C2004 = 3. / C1998;
        const double C2006 = xc_math::pow(C2002, C1993);
        const double C2007 = xc_math::pow(C2003, C1993);
        const double C2008 = xc_math::pow(C2004, C1991);
        const double C2009 = xc_math::pow(C2004, C1992);
        const double C2010 = 0.2137 * C2008;
        const double C2011 = 0.49294 * C2009;
        const double C2012 = 1.6382 * xc_math::sqrt(C2004);
        const double C2013 = 3.5876 * C2008;
        const double C2014 = C2006 + C2007;
        const double C2016 = 7.5957 * xc_math::sqrt(C2008);
        const double C2017 = C2010 + 1.;
        const double C2018 = C2014 - 2.;
        const double C2019 = C2016 + C2013;
        const double C2020 = C2019 + C2012;
        const double C2021 = C2020 + C2011;
        const double C2022 = 0.062182 * C2021;
        const double C2023 = 1. / C2022;
        const double C2024 = C2023 + 1.;
        const double C2025 = xc_math::log(C2024);
        const double C2026 = C2017 * C2025;
        const double C2027 = 0.062182 * C2026;
        const double C2096 = 1;
        const double C2097 = 1;
        const double C2098 = 0.9999999999999999 * C2097 + 0.;
        const double C2099 = Pi * C2096;
        const double C2100 = C2097 / C1989 - C2096 * C1990 / xc_math::pow(C1989, 2);
        const double C2101 = 4. * C2099;
        const double C2102 = C2098 / C1989 - C2096 * C1994 / xc_math::pow(C1989, 2);
        const double C2103 = 4 * xc_math::pow(C1996, 3) * C2100;
        const double C2104 = C2102;
        const double C2105 = -C2102;
        const double C2106 = -3. * C2101 / xc_math::pow(C1998, 2);
        const double C2107 = C1993 * xc_math::pow(C2002, C1993 - 1) * C2104;
        const double C2108 = C1993 * xc_math::pow(C2003, C1993 - 1) * C2105;
        const double C2109 = C1991 * xc_math::pow(C2004, C1991 - 1) * C2106;
        const double C2110 = C1992 * xc_math::pow(C2004, C1992 - 1) * C2106;
        const double C2111 = 0.2137 * C2109;
        const double C2112 = 0.49294 * C2110;
        const double C2113 = 1.6382 * C2106 / (2 * xc_math::sqrt(C2004));
        const double C2114 = 3.5876 * C2109;
        const double C2115 = C2107 + C2108;
        const double C2116 = 7.5957 * C2109 / (2 * xc_math::sqrt(C2008));
        const double C2117 = C2111;
        const double C2118 = C2115;
        const double C2119 = C2116 + C2114;
        const double C2120 = C2119 + C2113;
        const double C2121 = C2120 + C2112;
        const double C2122 = 0.062182 * C2121;
        const double C2123 = (-C2122) / xc_math::pow(C2022, 2);
        const double C2124 = C2123;
        const double C2125 = C2124 / C2024;
        const double C2126 = C2025 * C2117 + C2017 * C2125;
        const double C2127 = 0.062182 * C2126;

        result.vrhoA =
            (((((((0.033774 * (0.11125 * C2008 + 1.) *
                       xc_math::log(
                           1. / (0.033774 * (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                              0.88026 * xc_math::sqrt(C2004)) +
                                             0.49671 * C2009)) +
                           1.) *
                       C2018 * (1. - C2001) / (3.4198418683227306 * C1999) -
                   C2027) +
                  C2001 *
                      (C2027 - 0.03109 * (0.20548 * C2008 + 1.) *
                                   xc_math::log(1. / (0.03109 * (((14.1189 * xc_math::sqrt(C2008) +
                                                                   6.1977 * C2008) +
                                                                  3.3662 * xc_math::sqrt(C2004)) +
                                                                 0.62517 * C2009)) +
                                                1.)) *
                      C2018 / (2. * C1999)) *
                     C2096 +
                 C1989 *
                     (0.033774 *
                          (0.11125 * xc_math::log(
                                         1. / (0.033774 *
                                               (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                                 0.88026 * xc_math::sqrt(C2004)) +
                                                0.49671 * C2009)) +
                                         1.) -
                           (0.11125 * C2008 + 1.) * 0.033774 *
                               (10.357 / (2 * xc_math::sqrt(C2008)) + 3.6231) /
                               (xc_math::pow(
                                    0.033774 * (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                                 0.88026 * xc_math::sqrt(C2004)) +
                                                0.49671 * C2009),
                                    2) *
                                (1. / (0.033774 *
                                       (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                         0.88026 * xc_math::sqrt(C2004)) +
                                        0.49671 * C2009)) +
                                 1.))) *
                          C2018 * (1. - C2001) / (3.4198418683227306 * C1999) -
                      C2001 * 0.03109 *
                          (0.20548 * xc_math::log(
                                         1. / (0.03109 *
                                               (((14.1189 * xc_math::sqrt(C2008) + 6.1977 * C2008) +
                                                 3.3662 * xc_math::sqrt(C2004)) +
                                                0.62517 * C2009)) +
                                         1.) -
                           (0.20548 * C2008 + 1.) * 0.03109 *
                               (0.141189e2 / (2 * xc_math::sqrt(C2008)) + 6.1977) /
                               (xc_math::pow(
                                    0.03109 * (((14.1189 * xc_math::sqrt(C2008) + 6.1977 * C2008) +
                                                3.3662 * xc_math::sqrt(C2004)) +
                                               0.62517 * C2009),
                                    2) *
                                (1. / (0.03109 *
                                       (((14.1189 * xc_math::sqrt(C2008) + 6.1977 * C2008) +
                                         3.3662 * xc_math::sqrt(C2004)) +
                                        0.62517 * C2009)) +
                                 1.))) *
                          C2018 / (2. * C1999)) *
                     C2109) +
                C1989 *
                    (0.033774 * (1. - C2001) * C2018 * -0.02972990124 * (0.11125 * C2008 + 1.) /
                         (2 * xc_math::sqrt(C2004) *
                          xc_math::pow(0.033774 *
                                           (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                             0.88026 * xc_math::sqrt(C2004)) +
                                            0.49671 * C2009),
                                       2) *
                          (1. / (0.033774 * (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                              0.88026 * xc_math::sqrt(C2004)) +
                                             0.49671 * C2009)) +
                           1.) *
                          3.4198418683227306 * C1999) -
                     C2001 * C2018 * -0.00325372886222 * (0.20548 * C2008 + 1.) /
                         (2 * xc_math::sqrt(C2004) *
                          xc_math::pow(0.03109 *
                                           (((14.1189 * xc_math::sqrt(C2008) + 6.1977 * C2008) +
                                             3.3662 * xc_math::sqrt(C2004)) +
                                            0.62517 * C2009),
                                       2) *
                          (1. / (0.03109 * (((14.1189 * xc_math::sqrt(C2008) + 6.1977 * C2008) +
                                             3.3662 * xc_math::sqrt(C2004)) +
                                            0.62517 * C2009)) +
                           1.) *
                          2. * C1999)) *
                    C2106) +
               C1989 *
                   (0.033774 * (1. - C2001) * C2018 * -0.01677588354 * (0.11125 * C2008 + 1.) /
                        (xc_math::pow(0.033774 *
                                          (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                            0.88026 * xc_math::sqrt(C2004)) +
                                           0.49671 * C2009),
                                      2) *
                         (1. / (0.033774 * (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                             0.88026 * xc_math::sqrt(C2004)) +
                                            0.49671 * C2009)) +
                          1.) *
                         3.4198418683227306 * C1999) -
                    C2001 * C2018 * -0.000604281882477 * (0.20548 * C2008 + 1.) /
                        (xc_math::pow(0.03109 *
                                          (((14.1189 * xc_math::sqrt(C2008) + 6.1977 * C2008) +
                                            3.3662 * xc_math::sqrt(C2004)) +
                                           0.62517 * C2009),
                                      2) *
                         (1. / (0.03109 * (((14.1189 * xc_math::sqrt(C2008) + 6.1977 * C2008) +
                                            3.3662 * xc_math::sqrt(C2004)) +
                                           0.62517 * C2009)) +
                          1.) *
                         2. * C1999)) *
                   C2110) +
              C1989 *
                  (0.033774 * (0.11125 * C2008 + 1.) *
                       xc_math::log(
                           1. / (0.033774 * (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                              0.88026 * xc_math::sqrt(C2004)) +
                                             0.49671 * C2009)) +
                           1.) *
                       (1. - C2001) / (3.4198418683227306 * C1999) +
                   C2001 *
                       (C2027 - 0.03109 * (0.20548 * C2008 + 1.) *
                                    xc_math::log(1. / (0.03109 * (((14.1189 * xc_math::sqrt(C2008) +
                                                                    6.1977 * C2008) +
                                                                   3.3662 * xc_math::sqrt(C2004)) +
                                                                  0.62517 * C2009)) +
                                                 1.)) /
                       (2. * C1999)) *
                  C2118) +
             C1989 *
                 (-0.033774 * (0.11125 * C2008 + 1.) *
                      xc_math::log(
                          1. / (0.033774 * (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                             0.88026 * xc_math::sqrt(C2004)) +
                                            0.49671 * C2009)) +
                          1.) *
                      C2018 / (3.4198418683227306 * C1999) +
                  (C2027 - 0.03109 * (0.20548 * C2008 + 1.) *
                               xc_math::log(1. / (0.03109 * (((14.1189 * xc_math::sqrt(C2008) +
                                                               6.1977 * C2008) +
                                                              3.3662 * xc_math::sqrt(C2004)) +
                                                             0.62517 * C2009)) +
                                            1.)) *
                      C2018 / (2. * C1999)) *
                 C2103) +
            C1989 * (C2001 * C2018 / (2. * C1999) - 1) * C2127;
    }

    if (rhoB >= eps)
    {
        const double C1989 = rhoA + rhoB;
        const double C1990 = rhoA - rhoB;
        const double C1991 = 1. / 3.;
        const double C1992 = 2. / 3.;
        const double C1993 = 4. / 3.;
        const double C1994 = 0.9999999999999999 * C1990;
        const double C1995 = Pi * C1989;
        const double C1996 = C1990 / C1989;
        const double C1997 = xc_math::pow(2., C1991);
        const double C1998 = 4. * C1995;
        const double C1999 = C1997 - 1.;
        const double C2000 = C1994 / C1989;
        const double C2001 = xc_math::pow(C1996, 4);
        const double C2002 = C2000 + 1.;
        const double C2003 = 1. - C2000;
        const double C2004 = 3. / C1998;
        const double C2006 = xc_math::pow(C2002, C1993);
        const double C2007 = xc_math::pow(C2003, C1993);
        const double C2008 = xc_math::pow(C2004, C1991);
        const double C2009 = xc_math::pow(C2004, C1992);
        const double C2010 = 0.2137 * C2008;
        const double C2011 = 0.49294 * C2009;
        const double C2012 = 1.6382 * xc_math::sqrt(C2004);
        const double C2013 = 3.5876 * C2008;
        const double C2014 = C2006 + C2007;
        const double C2016 = 7.5957 * xc_math::sqrt(C2008);
        const double C2017 = C2010 + 1.;
        const double C2018 = C2014 - 2.;
        const double C2019 = C2016 + C2013;
        const double C2020 = C2019 + C2012;
        const double C2021 = C2020 + C2011;
        const double C2022 = 0.062182 * C2021;
        const double C2023 = 1. / C2022;
        const double C2024 = C2023 + 1.;
        const double C2025 = xc_math::log(C2024);
        const double C2026 = C2017 * C2025;
        const double C2027 = 0.062182 * C2026;
        const double C2128 = 1;
        const double C2129 = -1;
        const double C2130 = 0.9999999999999999 * C2129 + 0.;
        const double C2131 = Pi * C2128;
        const double C2132 = C2129 / C1989 - C2128 * C1990 / xc_math::pow(C1989, 2);
        const double C2133 = 4. * C2131;
        const double C2134 = C2130 / C1989 - C2128 * C1994 / xc_math::pow(C1989, 2);
        const double C2135 = 4 * xc_math::pow(C1996, 3) * C2132;
        const double C2136 = C2134;
        const double C2137 = -C2134;
        const double C2138 = -3. * C2133 / xc_math::pow(C1998, 2);
        const double C2139 = C1993 * xc_math::pow(C2002, C1993 - 1) * C2136;
        const double C2140 = C1993 * xc_math::pow(C2003, C1993 - 1) * C2137;
        const double C2141 = C1991 * xc_math::pow(C2004, C1991 - 1) * C2138;
        const double C2142 = C1992 * xc_math::pow(C2004, C1992 - 1) * C2138;
        const double C2143 = 0.2137 * C2141;
        const double C2144 = 0.49294 * C2142;
        const double C2145 = 1.6382 * C2138 / (2 * xc_math::sqrt(C2004));
        const double C2146 = 3.5876 * C2141;
        const double C2147 = C2139 + C2140;
        const double C2148 = 7.5957 * C2141 / (2 * xc_math::sqrt(C2008));
        const double C2149 = C2143;
        const double C2150 = C2147;
        const double C2151 = C2148 + C2146;
        const double C2152 = C2151 + C2145;
        const double C2153 = C2152 + C2144;
        const double C2154 = 0.062182 * C2153;
        const double C2155 = (-C2154) / xc_math::pow(C2022, 2);
        const double C2156 = C2155;
        const double C2157 = C2156 / C2024;
        const double C2158 = C2025 * C2149 + C2017 * C2157;
        const double C2159 = 0.062182 * C2158;

        result.vrhoB =
            (((((((0.033774 * (0.11125 * C2008 + 1.) *
                       xc_math::log(
                           1. / (0.033774 * (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                              0.88026 * xc_math::sqrt(C2004)) +
                                             0.49671 * C2009)) +
                           1.) *
                       C2018 * (1. - C2001) / (3.4198418683227306 * C1999) -
                   C2027) +
                  C2001 *
                      (C2027 - 0.03109 * (0.20548 * C2008 + 1.) *
                                   xc_math::log(1. / (0.03109 * (((14.1189 * xc_math::sqrt(C2008) +
                                                                   6.1977 * C2008) +
                                                                  3.3662 * xc_math::sqrt(C2004)) +
                                                                 0.62517 * C2009)) +
                                                1.)) *
                      C2018 / (2. * C1999)) *
                     C2128 +
                 C1989 *
                     (0.033774 *
                          (0.11125 * xc_math::log(
                                         1. / (0.033774 *
                                               (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                                 0.88026 * xc_math::sqrt(C2004)) +
                                                0.49671 * C2009)) +
                                         1.) -
                           (0.11125 * C2008 + 1.) * 0.033774 *
                               (10.357 / (2 * xc_math::sqrt(C2008)) + 3.6231) /
                               (xc_math::pow(
                                    0.033774 * (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                                 0.88026 * xc_math::sqrt(C2004)) +
                                                0.49671 * C2009),
                                    2) *
                                (1. / (0.033774 *
                                       (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                         0.88026 * xc_math::sqrt(C2004)) +
                                        0.49671 * C2009)) +
                                 1.))) *
                          C2018 * (1. - C2001) / (3.4198418683227306 * C1999) -
                      C2001 * 0.03109 *
                          (0.20548 * xc_math::log(
                                         1. / (0.03109 *
                                               (((14.1189 * xc_math::sqrt(C2008) + 6.1977 * C2008) +
                                                 3.3662 * xc_math::sqrt(C2004)) +
                                                0.62517 * C2009)) +
                                         1.) -
                           (0.20548 * C2008 + 1.) * 0.03109 *
                               (0.141189e2 / (2 * xc_math::sqrt(C2008)) + 6.1977) /
                               (xc_math::pow(
                                    0.03109 * (((14.1189 * xc_math::sqrt(C2008) + 6.1977 * C2008) +
                                                3.3662 * xc_math::sqrt(C2004)) +
                                               0.62517 * C2009),
                                    2) *
                                (1. / (0.03109 *
                                       (((14.1189 * xc_math::sqrt(C2008) + 6.1977 * C2008) +
                                         3.3662 * xc_math::sqrt(C2004)) +
                                        0.62517 * C2009)) +
                                 1.))) *
                          C2018 / (2. * C1999)) *
                     C2141) +
                C1989 *
                    (0.033774 * (1. - C2001) * C2018 * -0.02972990124 * (0.11125 * C2008 + 1.) /
                         (2 * xc_math::sqrt(C2004) *
                          xc_math::pow(0.033774 *
                                           (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                             0.88026 * xc_math::sqrt(C2004)) +
                                            0.49671 * C2009),
                                       2) *
                          (1. / (0.033774 * (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                              0.88026 * xc_math::sqrt(C2004)) +
                                             0.49671 * C2009)) +
                           1.) *
                          3.4198418683227306 * C1999) -
                     C2001 * C2018 * -0.00325372886222 * (0.20548 * C2008 + 1.) /
                         (2 * xc_math::sqrt(C2004) *
                          xc_math::pow(0.03109 *
                                           (((14.1189 * xc_math::sqrt(C2008) + 6.1977 * C2008) +
                                             3.3662 * xc_math::sqrt(C2004)) +
                                            0.62517 * C2009),
                                       2) *
                          (1. / (0.03109 * (((14.1189 * xc_math::sqrt(C2008) + 6.1977 * C2008) +
                                             3.3662 * xc_math::sqrt(C2004)) +
                                            0.62517 * C2009)) +
                           1.) *
                          2. * C1999)) *
                    C2138) +
               C1989 *
                   (0.033774 * (1. - C2001) * C2018 * -0.01677588354 * (0.11125 * C2008 + 1.) /
                        (xc_math::pow(0.033774 *
                                          (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                            0.88026 * xc_math::sqrt(C2004)) +
                                           0.49671 * C2009),
                                      2) *
                         (1. / (0.033774 * (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                             0.88026 * xc_math::sqrt(C2004)) +
                                            0.49671 * C2009)) +
                          1.) *
                         3.4198418683227306 * C1999) -
                    C2001 * C2018 * -0.000604281882477 * (0.20548 * C2008 + 1.) /
                        (xc_math::pow(0.03109 *
                                          (((14.1189 * xc_math::sqrt(C2008) + 6.1977 * C2008) +
                                            3.3662 * xc_math::sqrt(C2004)) +
                                           0.62517 * C2009),
                                      2) *
                         (1. / (0.03109 * (((14.1189 * xc_math::sqrt(C2008) + 6.1977 * C2008) +
                                            3.3662 * xc_math::sqrt(C2004)) +
                                           0.62517 * C2009)) +
                          1.) *
                         2. * C1999)) *
                   C2142) +
              C1989 *
                  (0.033774 * (0.11125 * C2008 + 1.) *
                       xc_math::log(
                           1. / (0.033774 * (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                              0.88026 * xc_math::sqrt(C2004)) +
                                             0.49671 * C2009)) +
                           1.) *
                       (1. - C2001) / (3.4198418683227306 * C1999) +
                   C2001 *
                       (C2027 - 0.03109 * (0.20548 * C2008 + 1.) *
                                    xc_math::log(1. / (0.03109 * (((14.1189 * xc_math::sqrt(C2008) +
                                                                    6.1977 * C2008) +
                                                                   3.3662 * xc_math::sqrt(C2004)) +
                                                                  0.62517 * C2009)) +
                                                 1.)) /
                       (2. * C1999)) *
                  C2150) +
             C1989 *
                 (-0.033774 * (0.11125 * C2008 + 1.) *
                      xc_math::log(
                          1. / (0.033774 * (((10.357 * xc_math::sqrt(C2008) + 3.6231 * C2008) +
                                             0.88026 * xc_math::sqrt(C2004)) +
                                            0.49671 * C2009)) +
                          1.) *
                      C2018 / (3.4198418683227306 * C1999) +
                  (C2027 - 0.03109 * (0.20548 * C2008 + 1.) *
                               xc_math::log(1. / (0.03109 * (((14.1189 * xc_math::sqrt(C2008) +
                                                               6.1977 * C2008) +
                                                              3.3662 * xc_math::sqrt(C2004)) +
                                                             0.62517 * C2009)) +
                                            1.)) *
                      C2018 / (2. * C1999)) *
                 C2135) +
            C1989 * (C2001 * C2018 / (2. * C1999) - 1) * C2159;
    }

    return result;
}

EXCGRID_HD void Pw92CorrelationSecondDerivatives(double rhoA,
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
    const double C49 = 2. / 3.;
    const double C50 = 4. / 3.;
    const double C51 = 0.9999999999999999 * C47;
    const double C52 = Pi * C46;
    const double C53 = C47 / C46;
    const double C54 = xc_math::pow(2., C48);
    const double C55 = 4. * C52;
    const double C56 = C54 - 1.;
    const double C57 = C51 / C46;
    const double C58 = xc_math::pow(C53, 4);
    const double C59 = C57 + 1.;
    const double C60 = 1. - C57;
    const double C61 = 3. / C55;
    const double C62 = xc_math::sqrt(C61);
    const double C63 = xc_math::pow(C59, C50);
    const double C64 = xc_math::pow(C60, C50);
    const double C65 = xc_math::pow(C61, C48);
    const double C66 = xc_math::pow(C61, C49);
    const double C67 = 0.2137 * C65;
    const double C68 = 0.49294 * C66;
    const double C69 = 1.6382 * C62;
    const double C70 = 3.5876 * C65;
    const double C71 = C63 + C64;
    const double C72 = xc_math::sqrt(C65);
    const double C73 = 7.5957 * C72;
    const double C74 = C67 + 1.;
    const double C75 = C71 - 2.;
    const double C76 = C73 + C70;
    const double C77 = C76 + C69;
    const double C78 = C77 + C68;
    const double C79 = 0.062182 * C78;
    const double C80 = 1. / C79;
    const double C81 = C80 + 1.;
    const double C82 = xc_math::log(C81);
    const double C83 = C74 * C82;
    const double C84 = 0.062182 * C83;
    const double C89 = 1;
    const double C90 = 1;
    const double C91 = 0.9999999999999999 * C90 + 0.;
    const double C92 = Pi * C89;
    const double C93 = C90 / C46 - C89 * C47 / xc_math::pow(C46, 2);
    const double C94 = 4. * C92;
    const double C95 = C91 / C46 - C89 * C51 / xc_math::pow(C46, 2);
    const double C96 = 4 * xc_math::pow(C53, 3) * C93;
    const double C97 = C95;
    const double C98 = -C95;
    const double C99 = -3. * C94 / xc_math::pow(C55, 2);
    const double C100 = C50 * xc_math::pow(C59, C50 - 1) * C97;
    const double C101 = C50 * xc_math::pow(C60, C50 - 1) * C98;
    const double C102 = C48 * xc_math::pow(C61, C48 - 1) * C99;
    const double C103 = C49 * xc_math::pow(C61, C49 - 1) * C99;
    const double C104 = 0.2137 * C102;
    const double C105 = 0.49294 * C103;
    const double C106 = 1.6382 * C99 / (2 * xc_math::sqrt(C61));
    const double C107 = 3.5876 * C102;
    const double C108 = C100 + C101;
    const double C109 = 7.5957 * C102 / (2 * xc_math::sqrt(C65));
    const double C110 = C104;
    const double C111 = C108;
    const double C112 = C109 + C107;
    const double C113 = C112 + C106;
    const double C114 = C113 + C105;
    const double C115 = 0.062182 * C114;
    const double C116 = (-C115) / xc_math::pow(C79, 2);
    const double C117 = C116;
    const double C118 = C117 / C81;
    const double C119 = C82 * C110 + C74 * C118;
    const double C120 = 0.062182 * C119;
    const double C153 = 0.;
    const double C154 =
        ((-C90) / xc_math::pow(C46, 2) - (-C89 * C47 * 2 * C46) / xc_math::pow(C46, 4)) * C89 -
        C90 * C89 / xc_math::pow(C46, 2);
    const double C155 =
        (C153 / C46 +
         ((-C91) / xc_math::pow(C46, 2) - (-C89 * C51 * 2 * C46) / xc_math::pow(C46, 4)) * C89) -
        C91 * C89 / xc_math::pow(C46, 2);
    const double C156 =
        12 * xc_math::pow(C53, 2) * xc_math::pow(C93, 2) + 4 * xc_math::pow(C53, 3) * C154;
    const double C157 = C155;
    const double C158 = -C155;
    const double C159 = (-C94 * -3. * C94 * 2 * C55) / xc_math::pow(C55, 4);
    const double C160 = C50 * (C50 - 1) * xc_math::pow(C59, C50 - 2) * xc_math::pow(C97, 2) +
                        C50 * xc_math::pow(C59, C50 - 1) * C157;
    const double C161 = C50 * (C50 - 1) * xc_math::pow(C60, C50 - 2) * xc_math::pow(C98, 2) +
                        C50 * xc_math::pow(C60, C50 - 1) * C158;
    const double C162 = C48 * (C48 - 1) * xc_math::pow(C61, C48 - 2) * xc_math::pow(C99, 2) +
                        C48 * xc_math::pow(C61, C48 - 1) * C159;
    const double C163 = C49 * (C49 - 1) * xc_math::pow(C61, C49 - 2) * xc_math::pow(C99, 2) +
                        C49 * xc_math::pow(C61, C49 - 1) * C159;
    const double C164 = 0.2137 * C162;
    const double C165 = 0.49294 * C163;
    const double C166 = 1.6382 * C159 / (2 * xc_math::sqrt(C61)) -
                        1.6382 * xc_math::pow(C99, 2) /
                            (xc_math::sqrt(C61) * xc_math::pow(2 * xc_math::sqrt(C61), 2));
    const double C167 = 3.5876 * C162;
    const double C168 = C160 + C161;
    const double C169 = 7.5957 * C162 / (2 * xc_math::sqrt(C65)) -
                        7.5957 * xc_math::pow(C102, 2) /
                            (xc_math::sqrt(C65) * xc_math::pow(2 * xc_math::sqrt(C65), 2));
    const double C170 = C164;
    const double C171 = C168;
    const double C172 = C169 + C167;
    const double C173 = C172 + C166;
    const double C174 = C173 + C165;
    const double C175 = 0.062182 * C174;
    const double C176 =
        2 * C79 * xc_math::pow(C115, 2) / xc_math::pow(C79, 4) - C175 / xc_math::pow(C79, 2);
    const double C177 = C176;
    const double C178 = C177 / C81 - xc_math::pow(C117, 2) / xc_math::pow(C81, 2);
    const double C179 = ((C110 * C118 + C82 * C170) + C118 * C110) + C74 * C178;
    const double C180 = 0.062182 * C179;
    const double C181 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C182 = 0.11125 * xc_math::log(1. / (0.033774 * (C181 + 0.49671 * C66)) + 1.);
    const double C183 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C184 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C185 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C186 = xc_math::pow(0.033774 * (C184 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C185 + 0.49671 * C66)) + 1.);
    const double C187 = 0.033774 * (C182 - C183 / C186) * C75 * (1. - C58);
    const double C188 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C189 = 0.20548 * xc_math::log(1. / (0.03109 * (C188 + 0.62517 * C66)) + 1.);
    const double C190 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C191 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C192 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C193 = xc_math::pow(0.03109 * (C191 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C192 + 0.62517 * C66)) + 1.);
    const double C194 = C58 * 0.03109 * (C189 - C190 / C193) * C75 / (2. * C56);
    const double C195 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C196 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C197 = xc_math::pow(0.033774 * (C195 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C196 + 0.49671 * C66)) + 1.);
    const double C198 = -0.0037573575 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231) / C197;
    const double C199 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C200 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C201 = xc_math::pow(0.033774 * (C199 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C200 + 0.49671 * C66)) + 1.);
    const double C202 = -0.349797318 * (0.11125 * C65 + 1.) /
                        (xc_math::sqrt(C65) * xc_math::pow(2 * xc_math::sqrt(C65), 2));
    const double C203 = C201 * (C202 + 0.0037573575 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231));
    const double C204 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C205 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C206 =
        (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231) * 0.033774 * (C205 + 0.49671 * C66);
    const double C207 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C208 = 0.067548 * C206 * (1. / (0.033774 * (C207 + 0.49671 * C66)) + 1.);
    const double C209 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C210 = xc_math::pow(0.033774 * (C209 + 0.49671 * C66), 2) * 0.033774 *
                        (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C211 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C212 = C208 - C210 / xc_math::pow(0.033774 * (C211 + 0.49671 * C66), 2);
    const double C213 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C214 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C215 = xc_math::pow(0.033774 * (C213 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C214 + 0.49671 * C66)) + 1.);
    const double C216 = (C198 - (C203 - C204 * C212) / xc_math::pow(C215, 2)) * C75;
    const double C217 = 0.033774 * C216 * (1. - C58) / (3.4198418683227306 * C56);
    const double C218 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C219 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C220 = xc_math::pow(0.03109 * (C218 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C219 + 0.62517 * C66)) + 1.);
    const double C221 = -0.0063883732 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977) / C220;
    const double C222 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C223 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C224 = xc_math::pow(0.03109 * (C222 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C223 + 0.62517 * C66)) + 1.);
    const double C225 = -0.0438956601e1 * (0.20548 * C65 + 1.) /
                        (xc_math::sqrt(C65) * xc_math::pow(2 * xc_math::sqrt(C65), 2));
    const double C226 = C225 + 0.0063883732 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C227 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C228 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C229 =
        (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977) * 0.03109 * (C228 + 0.62517 * C66);
    const double C230 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C231 = 0.06218 * C229 * (1. / (0.03109 * (C230 + 0.62517 * C66)) + 1.);
    const double C232 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C233 = xc_math::pow(0.03109 * (C232 + 0.62517 * C66), 2) * 0.03109 *
                        (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C234 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C235 = C231 - C233 / xc_math::pow(0.03109 * (C234 + 0.62517 * C66), 2);
    const double C236 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C237 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C238 = xc_math::pow(0.03109 * (C236 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C237 + 0.62517 * C66)) + 1.);
    const double C239 = C221 - (C224 * C226 - C227 * C235) / xc_math::pow(C238, 2);
    const double C240 = C217 - C58 * 0.03109 * C239 * C75 / (2. * C56);
    const double C241 = (C187 / (3.4198418683227306 * C56) - C194) * C89 + C46 * C240 * C102;
    const double C242 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C243 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C244 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C242 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C243 + 0.49671 * C66)) + 1.);
    const double C245 =
        C244 * 3.4198418683227306 * C56 * 0.033774 * (1. - C58) * -0.00330745151295 * C75;
    const double C246 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C247 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C248 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C249 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C247 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C248 + 0.49671 * C66)) + 1.);
    const double C250 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C251 =
        (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231) * 0.033774 * (C250 + 0.49671 * C66);
    const double C252 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C253 =
        xc_math::sqrt(C61) * 0.067548 * C251 * (1. / (0.033774 * (C252 + 0.49671 * C66)) + 1.);
    const double C254 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C255 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C254 + 0.49671 * C66), 2) *
                        0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C256 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C257 = C253 - C255 / xc_math::pow(0.033774 * (C256 + 0.49671 * C66), 2);
    const double C258 = C246 * 2 * (0. * C249 + C257 * 3.4198418683227306 * C56);
    const double C259 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C260 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C261 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C259 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C260 + 0.49671 * C66)) + 1.);
    const double C262 =
        (2 * C245 - 0.033774 * C258) / xc_math::pow(2 * C261 * 3.4198418683227306 * C56, 2);
    const double C263 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C264 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C265 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C263 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C264 + 0.62517 * C66)) + 1.);
    const double C266 = C265 * 2. * C56 * C58 * -0.0006685762066089 * C75;
    const double C267 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C268 =
        (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977) * 0.03109 * (C267 + 0.62517 * C66);
    const double C269 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C270 =
        xc_math::sqrt(C61) * 0.06218 * C268 * (1. / (0.03109 * (C269 + 0.62517 * C66)) + 1.);
    const double C271 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C272 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C271 + 0.62517 * C66), 2) *
                        0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C273 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C274 = C270 - C272 / xc_math::pow(0.03109 * (C273 + 0.62517 * C66), 2);
    const double C275 = C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) * 2 * C274 * 2. * C56;
    const double C276 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C277 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C278 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C276 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C277 + 0.62517 * C66)) + 1.);
    const double C279 = (2 * C266 - C275) / xc_math::pow(2 * C278 * 2. * C56, 2);
    const double C280 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C281 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C282 = xc_math::pow(0.033774 * (C280 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C281 + 0.49671 * C66)) + 1.);
    const double C283 =
        C282 * 3.4198418683227306 * C56 * 0.033774 * (1. - C58) * -0.001866317043825 * C75;
    const double C284 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C285 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C286 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C287 = xc_math::pow(0.033774 * (C285 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C286 + 0.49671 * C66)) + 1.);
    const double C288 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C289 =
        (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231) * 0.033774 * (C288 + 0.49671 * C66);
    const double C290 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C291 = 0.067548 * C289 * (1. / (0.033774 * (C290 + 0.49671 * C66)) + 1.);
    const double C292 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C293 = xc_math::pow(0.033774 * (C292 + 0.49671 * C66), 2) * 0.033774 *
                        (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C294 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C295 = C291 - C293 / xc_math::pow(0.033774 * (C294 + 0.49671 * C66), 2);
    const double C296 = 0.033774 * C284 * (0. * C287 + C295 * 3.4198418683227306 * C56);
    const double C297 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C298 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C299 = xc_math::pow(0.033774 * (C297 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C298 + 0.49671 * C66)) + 1.);
    const double C300 = (C283 - C296) / xc_math::pow(C299 * 3.4198418683227306 * C56, 2);
    const double C301 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C302 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C303 = xc_math::pow(0.03109 * (C301 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C302 + 0.62517 * C66)) + 1.);
    const double C304 = C303 * 2. * C56 * C58 * -0.0001241678412113 * C75;
    const double C305 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C306 =
        (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977) * 0.03109 * (C305 + 0.62517 * C66);
    const double C307 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C308 = 0.06218 * C306 * (1. / (0.03109 * (C307 + 0.62517 * C66)) + 1.);
    const double C309 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C310 = xc_math::pow(0.03109 * (C309 + 0.62517 * C66), 2) * 0.03109 *
                        (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C311 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C312 = C308 - C310 / xc_math::pow(0.03109 * (C311 + 0.62517 * C66), 2);
    const double C313 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) * C312 * 2. * C56;
    const double C314 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C315 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C316 = xc_math::pow(0.03109 * (C314 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C315 + 0.62517 * C66)) + 1.);
    const double C317 = C300 - (C304 - C313) / xc_math::pow(C316 * 2. * C56, 2);
    const double C318 = (C241 + C46 * (C262 - C279) * C99) + C46 * C317 * C103;
    const double C319 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C320 = 0.11125 * xc_math::log(1. / (0.033774 * (C319 + 0.49671 * C66)) + 1.);
    const double C321 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C322 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C323 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C324 = xc_math::pow(0.033774 * (C322 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C323 + 0.49671 * C66)) + 1.);
    const double C325 = 0.033774 * (C320 - C321 / C324) * (1. - C58) / (3.4198418683227306 * C56);
    const double C326 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C327 = 0.20548 * xc_math::log(1. / (0.03109 * (C326 + 0.62517 * C66)) + 1.);
    const double C328 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C329 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C330 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C331 = xc_math::pow(0.03109 * (C329 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C330 + 0.62517 * C66)) + 1.);
    const double C332 = C58 * 0.03109 * (C327 - C328 / C331) / (2. * C56);
    const double C333 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C334 = 0.11125 * xc_math::log(1. / (0.033774 * (C333 + 0.49671 * C66)) + 1.);
    const double C335 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C336 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C337 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C338 = xc_math::pow(0.033774 * (C336 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C337 + 0.49671 * C66)) + 1.);
    const double C339 = -0.033774 * (C334 - C335 / C338) * C75 / (3.4198418683227306 * C56);
    const double C340 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C341 = 0.20548 * xc_math::log(1. / (0.03109 * (C340 + 0.62517 * C66)) + 1.);
    const double C342 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C343 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C344 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C345 = xc_math::pow(0.03109 * (C343 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C344 + 0.62517 * C66)) + 1.);
    const double C346 = 0.03109 * (C341 - C342 / C345) * C75 / (2. * C56);
    const double C347 = (C318 + C46 * (C325 - C332) * C111) + C46 * (C339 - C346) * C96;
    const double C348 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C349 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C350 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C351 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C349 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C350 + 0.49671 * C66)) + 1.);
    const double C352 = 0.033774 * C348 / (2 * C351 * 3.4198418683227306 * C56);
    const double C353 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C354 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C355 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C353 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C354 + 0.62517 * C66)) + 1.);
    const double C356 =
        C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C355 * 2. * C56);
    const double C357 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C358 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C359 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C360 = 2 * xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C359 + 0.49671 * C66), 2);
    const double C361 = -0.02972990124 * xc_math::pow(0.033774 * (C358 + 0.49671 * C66), 2) / C360;
    const double C362 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C363 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C364 = (1. / (0.033774 * (C362 + 0.49671 * C66)) + 1.) * 0.0020081953689595 *
                        (C363 + 0.49671 * C66);
    const double C365 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C366 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C367 = xc_math::pow(0.033774 * (C365 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C366 + 0.49671 * C66)) + 1.);
    const double C368 = C357 * (C361 + C364 / (2 * xc_math::sqrt(C61))) / xc_math::pow(C367, 2);
    const double C369 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C370 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C371 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C369 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C370 + 0.49671 * C66)) + 1.);
    const double C372 = (C368 - 0.00330745151295 / (2 * C371)) * C75 * (1. - C58);
    const double C373 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C374 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C375 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C376 = 2 * xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C375 + 0.62517 * C66), 2);
    const double C377 = -0.104655158 * xc_math::pow(0.03109 * (C374 + 0.62517 * C66), 2) / C376;
    const double C378 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C379 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C380 =
        (1. / (0.03109 * (C378 + 0.62517 * C66)) + 1.) * 0.00650745772444 * (C379 + 0.62517 * C66);
    const double C381 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C382 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C383 = xc_math::pow(0.03109 * (C381 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C382 + 0.62517 * C66)) + 1.);
    const double C384 = C373 * (C377 + C380 / (2 * xc_math::sqrt(C61))) / xc_math::pow(C383, 2);
    const double C385 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C386 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C387 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C385 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C386 + 0.62517 * C66)) + 1.);
    const double C388 = 0.03109 * (C384 - 0.02150454186584 / (2 * C387)) * C75;
    const double C389 = 0.033774 * C372 / (3.4198418683227306 * C56) - C58 * C388 / (2. * C56);
    const double C390 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C391 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C392 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C393 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C391 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C392 + 0.49671 * C66)) + 1.);
    const double C394 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C395 =
        -0.02972990124 * xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C394 + 0.49671 * C66), 2);
    const double C396 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C397 = 2 * xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C396 + 0.49671 * C66), 2);
    const double C398 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C399 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C400 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C401 = xc_math::sqrt(C61) * 0.0020081953689595 * (C399 + 0.49671 * C66) +
                        xc_math::pow(0.033774 * (C400 + 0.49671 * C66), 2);
    const double C402 =
        (1. / (0.033774 * (C398 + 0.49671 * C66)) + 1.) * C401 / (2 * xc_math::sqrt(C61));
    const double C403 = 0. * C393 + (C395 / C397 + C402) * 3.4198418683227306 * C56;
    const double C404 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C405 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C406 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C404 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C405 + 0.49671 * C66)) + 1.);
    const double C407 =
        (-0.033774 * C390 * 2 * C403) / xc_math::pow(2 * C406 * 3.4198418683227306 * C56, 2);
    const double C408 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C409 =
        -0.104655158 * xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C408 + 0.62517 * C66), 2);
    const double C410 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C411 = 2 * xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C410 + 0.62517 * C66), 2);
    const double C412 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C413 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C414 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C415 = xc_math::sqrt(C61) * 0.00650745772444 * (C413 + 0.62517 * C66) +
                        xc_math::pow(0.03109 * (C414 + 0.62517 * C66), 2);
    const double C416 =
        (1. / (0.03109 * (C412 + 0.62517 * C66)) + 1.) * C415 / (2 * xc_math::sqrt(C61));
    const double C417 =
        C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) * 2 * (C409 / C411 + C416) * 2. * C56;
    const double C418 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C419 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C420 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C418 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C419 + 0.62517 * C66)) + 1.);
    const double C421 = C407 - (-C417) / xc_math::pow(2 * C420 * 2. * C56, 2);
    const double C422 = ((C352 - C356) * C89 + C46 * C389 * C102) + C46 * C421 * C99;
    const double C423 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C424 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C425 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C426 = xc_math::pow(0.033774 * (C424 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C425 + 0.49671 * C66)) + 1.);
    const double C427 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C428 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C429 = 2 * xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C428 + 0.49671 * C66), 2);
    const double C430 = -0.02972990124 * xc_math::pow(0.033774 * (C427 + 0.49671 * C66), 2) / C429;
    const double C431 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C432 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C433 = (1. / (0.033774 * (C431 + 0.49671 * C66)) + 1.) * 0.0020081953689595 *
                        (C432 + 0.49671 * C66);
    const double C434 = (C430 + C433 / (2 * xc_math::sqrt(C61))) * 3.4198418683227306 * C56;
    const double C435 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C436 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C437 = xc_math::pow(0.033774 * (C435 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C436 + 0.49671 * C66)) + 1.);
    const double C438 =
        (-0.033774 * C423 * (0. * C426 + C434)) / xc_math::pow(C437 * 3.4198418683227306 * C56, 2);
    const double C439 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C440 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C441 = 2 * xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C440 + 0.62517 * C66), 2);
    const double C442 = -0.104655158 * xc_math::pow(0.03109 * (C439 + 0.62517 * C66), 2) / C441;
    const double C443 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C444 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C445 =
        (1. / (0.03109 * (C443 + 0.62517 * C66)) + 1.) * 0.00650745772444 * (C444 + 0.62517 * C66);
    const double C446 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) *
                        (C442 + C445 / (2 * xc_math::sqrt(C61))) * 2. * C56;
    const double C447 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C448 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C449 = xc_math::pow(0.03109 * (C447 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C448 + 0.62517 * C66)) + 1.);
    const double C450 = C438 - (-C446) / xc_math::pow(C449 * 2. * C56, 2);
    const double C451 = 0.033774 * (1. - C58) * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C452 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C453 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C454 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C452 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C453 + 0.49671 * C66)) + 1.);
    const double C455 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C456 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C457 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C455 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C456 + 0.62517 * C66)) + 1.);
    const double C458 = C58 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C457 * 2. * C56);
    const double C459 = C451 / (2 * C454 * 3.4198418683227306 * C56) - C458;
    const double C460 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C461 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C462 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C460 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C461 + 0.49671 * C66)) + 1.);
    const double C463 = -0.033774 * C75 * -0.02972990124 * (0.11125 * C65 + 1.) /
                        (2 * C462 * 3.4198418683227306 * C56);
    const double C464 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C465 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C466 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C464 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C465 + 0.62517 * C66)) + 1.);
    const double C467 = C75 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C466 * 2. * C56);
    const double C468 =
        ((C422 + C46 * C450 * C103) + C46 * C459 * C111) + C46 * (C463 - C467) * C96;
    const double C469 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C470 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C471 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C472 = xc_math::pow(0.033774 * (C470 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C471 + 0.49671 * C66)) + 1.);
    const double C473 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C474 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C475 = xc_math::pow(0.03109 * (C473 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C474 + 0.62517 * C66)) + 1.);
    const double C476 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C475 * 2. * C56);
    const double C477 = 0.033774 * C469 / (C472 * 3.4198418683227306 * C56) - C476;
    const double C478 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C479 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C480 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C481 = -0.01677588354 * xc_math::pow(0.033774 * (C479 + 0.49671 * C66), 2) /
                        xc_math::pow(0.033774 * (C480 + 0.49671 * C66), 2);
    const double C482 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C483 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C484 = (C482 + 0.49671 * C66) * (1. / (0.033774 * (C483 + 0.49671 * C66)) + 1.);
    const double C485 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C486 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C487 = xc_math::pow(0.033774 * (C485 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C486 + 0.49671 * C66)) + 1.);
    const double C488 = C478 * (C481 + 0.0011331773813599 * C484) / xc_math::pow(C487, 2);
    const double C489 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C490 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C491 = xc_math::pow(0.033774 * (C489 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C490 + 0.49671 * C66)) + 1.);
    const double C492 = (C488 - 0.001866317043825 / C491) * C75 * (1. - C58);
    const double C493 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C494 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C495 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C496 = -0.0194365353 * xc_math::pow(0.03109 * (C494 + 0.62517 * C66), 2) /
                        xc_math::pow(0.03109 * (C495 + 0.62517 * C66), 2);
    const double C497 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C498 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C499 = (C497 + 0.62517 * C66) * (1. / (0.03109 * (C498 + 0.62517 * C66)) + 1.);
    const double C500 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C501 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C502 = xc_math::pow(0.03109 * (C500 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C501 + 0.62517 * C66)) + 1.);
    const double C503 = C493 * (C496 + 0.001208563764954 * C499) / xc_math::pow(C502, 2);
    const double C504 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C505 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C506 = xc_math::pow(0.03109 * (C504 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C505 + 0.62517 * C66)) + 1.);
    const double C507 = C58 * 0.03109 * (C503 - 0.003993819273444 / C506) * C75;
    const double C508 = 0.033774 * C492 / (3.4198418683227306 * C56) - C507 / (2. * C56);
    const double C509 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C510 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C511 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C512 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C510 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C511 + 0.49671 * C66)) + 1.);
    const double C513 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C514 =
        -0.01677588354 * xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C513 + 0.49671 * C66), 2);
    const double C515 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C516 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C517 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C518 = xc_math::sqrt(C61) * 0.0011331773813599 * (C516 + 0.49671 * C66) *
                        (1. / (0.033774 * (C517 + 0.49671 * C66)) + 1.);
    const double C519 = C514 / xc_math::pow(0.033774 * (C515 + 0.49671 * C66), 2) + C518;
    const double C520 = C509 * 2 * (0. * C512 + C519 * 3.4198418683227306 * C56);
    const double C521 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C522 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C523 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C521 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C522 + 0.49671 * C66)) + 1.);
    const double C524 = (-0.033774 * C520) / xc_math::pow(2 * C523 * 3.4198418683227306 * C56, 2);
    const double C525 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C526 =
        -0.0194365353 * xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C525 + 0.62517 * C66), 2);
    const double C527 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C528 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C529 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C530 = xc_math::sqrt(C61) * 0.001208563764954 * (C528 + 0.62517 * C66) *
                        (1. / (0.03109 * (C529 + 0.62517 * C66)) + 1.);
    const double C531 =
        (C526 / xc_math::pow(0.03109 * (C527 + 0.62517 * C66), 2) + C530) * 2. * C56;
    const double C532 = C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) * 2 * C531;
    const double C533 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C534 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C535 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C533 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C534 + 0.62517 * C66)) + 1.);
    const double C536 = C524 - (-C532) / xc_math::pow(2 * C535 * 2. * C56, 2);
    const double C537 = (C477 * C89 + C46 * C508 * C102) + C46 * C536 * C99;
    const double C538 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C539 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C540 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C541 = xc_math::pow(0.033774 * (C539 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C540 + 0.49671 * C66)) + 1.);
    const double C542 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C543 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C544 = -0.01677588354 * xc_math::pow(0.033774 * (C542 + 0.49671 * C66), 2) /
                        xc_math::pow(0.033774 * (C543 + 0.49671 * C66), 2);
    const double C545 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C546 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C547 = (C545 + 0.49671 * C66) * (1. / (0.033774 * (C546 + 0.49671 * C66)) + 1.);
    const double C548 = 0. * C541 + (C544 + 0.0011331773813599 * C547) * 3.4198418683227306 * C56;
    const double C549 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C550 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C551 = xc_math::pow(0.033774 * (C549 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C550 + 0.49671 * C66)) + 1.);
    const double C552 =
        (-0.033774 * C538 * C548) / xc_math::pow(C551 * 3.4198418683227306 * C56, 2);
    const double C553 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C554 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C555 = -0.0194365353 * xc_math::pow(0.03109 * (C553 + 0.62517 * C66), 2) /
                        xc_math::pow(0.03109 * (C554 + 0.62517 * C66), 2);
    const double C556 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C557 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C558 = (C556 + 0.62517 * C66) * (1. / (0.03109 * (C557 + 0.62517 * C66)) + 1.);
    const double C559 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) *
                        (C555 + 0.001208563764954 * C558) * 2. * C56;
    const double C560 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C561 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C562 = xc_math::pow(0.03109 * (C560 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C561 + 0.62517 * C66)) + 1.);
    const double C563 = C552 - (-C559) / xc_math::pow(C562 * 2. * C56, 2);
    const double C564 = 0.033774 * (1. - C58) * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C565 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C566 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C567 = xc_math::pow(0.033774 * (C565 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C566 + 0.49671 * C66)) + 1.);
    const double C568 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C569 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C570 = xc_math::pow(0.03109 * (C568 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C569 + 0.62517 * C66)) + 1.);
    const double C571 = C58 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C570 * 2. * C56);
    const double C572 = C46 * (C564 / (C567 * 3.4198418683227306 * C56) - C571);
    const double C573 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C574 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C575 = xc_math::pow(0.033774 * (C573 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C574 + 0.49671 * C66)) + 1.);
    const double C576 =
        -0.033774 * C75 * -0.01677588354 * (0.11125 * C65 + 1.) / (C575 * 3.4198418683227306 * C56);
    const double C577 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C578 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C579 = xc_math::pow(0.03109 * (C577 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C578 + 0.62517 * C66)) + 1.);
    const double C580 = C75 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C579 * 2. * C56);
    const double C581 = ((C537 + C46 * C563 * C103) + C572 * C111) + C46 * (C576 - C580) * C96;
    const double C582 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C583 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C582 + 0.49671 * C66)) + 1.);
    const double C584 = 0.033774 * C583 * (1. - C58) / (3.4198418683227306 * C56);
    const double C585 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C586 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C585 + 0.62517 * C66)) + 1.);
    const double C587 = C584 + C58 * (C84 - 0.03109 * C586) / (2. * C56);
    const double C588 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C589 = 0.11125 * xc_math::log(1. / (0.033774 * (C588 + 0.49671 * C66)) + 1.);
    const double C590 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C591 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C592 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C593 = xc_math::pow(0.033774 * (C591 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C592 + 0.49671 * C66)) + 1.);
    const double C594 = 0.033774 * (C589 - C590 / C593) * (1. - C58) / (3.4198418683227306 * C56);
    const double C595 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C596 = 0.20548 * xc_math::log(1. / (0.03109 * (C595 + 0.62517 * C66)) + 1.);
    const double C597 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C598 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C599 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C600 = xc_math::pow(0.03109 * (C598 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C599 + 0.62517 * C66)) + 1.);
    const double C601 = C58 * 0.03109 * (C596 - C597 / C600) / (2. * C56);
    const double C602 = 0.033774 * (1. - C58) * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C603 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C604 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C605 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C603 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C604 + 0.49671 * C66)) + 1.);
    const double C606 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C607 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C608 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C606 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C607 + 0.62517 * C66)) + 1.);
    const double C609 = C58 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C608 * 2. * C56);
    const double C610 = C602 / (2 * C605 * 3.4198418683227306 * C56) - C609;
    const double C611 = (C587 * C89 + C46 * (C594 - C601) * C102) + C46 * C610 * C99;
    const double C612 = 0.033774 * (1. - C58) * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C613 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C614 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C615 = xc_math::pow(0.033774 * (C613 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C614 + 0.49671 * C66)) + 1.);
    const double C616 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C617 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C618 = xc_math::pow(0.03109 * (C616 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C617 + 0.62517 * C66)) + 1.);
    const double C619 = C58 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C618 * 2. * C56);
    const double C620 = C46 * (C612 / (C615 * 3.4198418683227306 * C56) - C619);
    const double C621 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C622 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C621 + 0.49671 * C66)) + 1.);
    const double C623 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C624 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C623 + 0.62517 * C66)) + 1.);
    const double C625 =
        -0.033774 * C622 / (3.4198418683227306 * C56) + (C84 - 0.03109 * C624) / (2. * C56);
    const double C626 = ((C611 + C620 * C103) + C46 * C625 * C96) + C120 * C46 * C58 / (2. * C56);
    const double C627 = ((C347 * C102 + C468 * C99) + C581 * C103) + C626 * C111;
    const double C628 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C629 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C628 + 0.49671 * C66)) + 1.);
    const double C630 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C631 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C630 + 0.62517 * C66)) + 1.);
    const double C632 = -0.033774 * C629 * C75 / (3.4198418683227306 * C56) +
                        (C84 - 0.03109 * C631) * C75 / (2. * C56);
    const double C633 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C634 = 0.11125 * xc_math::log(1. / (0.033774 * (C633 + 0.49671 * C66)) + 1.);
    const double C635 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C636 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C637 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C638 = xc_math::pow(0.033774 * (C636 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C637 + 0.49671 * C66)) + 1.);
    const double C639 = -0.033774 * (C634 - C635 / C638) * C75 / (3.4198418683227306 * C56);
    const double C640 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C641 = 0.20548 * xc_math::log(1. / (0.03109 * (C640 + 0.62517 * C66)) + 1.);
    const double C642 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C643 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C644 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C645 = xc_math::pow(0.03109 * (C643 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C644 + 0.62517 * C66)) + 1.);
    const double C646 = 0.03109 * (C641 - C642 / C645) * C75 / (2. * C56);
    const double C647 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C648 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C649 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C647 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C648 + 0.49671 * C66)) + 1.);
    const double C650 = -0.033774 * C75 * -0.02972990124 * (0.11125 * C65 + 1.) /
                        (2 * C649 * 3.4198418683227306 * C56);
    const double C651 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C652 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C653 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C651 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C652 + 0.62517 * C66)) + 1.);
    const double C654 = C75 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C653 * 2. * C56);
    const double C655 = (C632 * C89 + C46 * (C639 - C646) * C102) + C46 * (C650 - C654) * C99;
    const double C656 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C657 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C658 = xc_math::pow(0.033774 * (C656 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C657 + 0.49671 * C66)) + 1.);
    const double C659 =
        -0.033774 * C75 * -0.01677588354 * (0.11125 * C65 + 1.) / (C658 * 3.4198418683227306 * C56);
    const double C660 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C661 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C662 = xc_math::pow(0.03109 * (C660 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C661 + 0.62517 * C66)) + 1.);
    const double C663 = C75 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C662 * 2. * C56);
    const double C664 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C665 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C664 + 0.49671 * C66)) + 1.);
    const double C666 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C667 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C666 + 0.62517 * C66)) + 1.);
    const double C668 =
        -0.033774 * C665 / (3.4198418683227306 * C56) + (C84 - 0.03109 * C667) / (2. * C56);
    const double C669 = (C655 + C46 * (C659 - C663) * C103) + C46 * C668 * C111;
    const double C670 = C627 + (C669 + C120 * C46 * C75 / (2. * C56)) * C96;
    const double C671 = (C58 * C75 / (2. * C56) - 1) * C89 + C111 * C46 * C58 / (2. * C56);
    const double C672 = C670 + (C671 + C96 * C46 * C75 / (2. * C56)) * C120;
    const double C673 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C674 = 0.11125 * xc_math::log(1. / (0.033774 * (C673 + 0.49671 * C66)) + 1.);
    const double C675 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C676 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C677 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C678 = xc_math::pow(0.033774 * (C676 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C677 + 0.49671 * C66)) + 1.);
    const double C679 = 0.033774 * (C674 - C675 / C678) * C75 * (1. - C58);
    const double C680 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C681 = 0.20548 * xc_math::log(1. / (0.03109 * (C680 + 0.62517 * C66)) + 1.);
    const double C682 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C683 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C684 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C685 = xc_math::pow(0.03109 * (C683 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C684 + 0.62517 * C66)) + 1.);
    const double C686 = C58 * 0.03109 * (C681 - C682 / C685) * C75 / (2. * C56);
    const double C687 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C688 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C689 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C690 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C688 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C689 + 0.49671 * C66)) + 1.);
    const double C691 = 0.033774 * C687 / (2 * C690 * 3.4198418683227306 * C56);
    const double C692 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C693 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C694 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C692 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C693 + 0.62517 * C66)) + 1.);
    const double C695 =
        C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C694 * 2. * C56);
    const double C696 = (C679 / (3.4198418683227306 * C56) - C686) * C102 + (C691 - C695) * C99;
    const double C697 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C698 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C699 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C700 = xc_math::pow(0.033774 * (C698 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C699 + 0.49671 * C66)) + 1.);
    const double C701 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C702 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C703 = xc_math::pow(0.03109 * (C701 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C702 + 0.62517 * C66)) + 1.);
    const double C704 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C703 * 2. * C56);
    const double C705 = 0.033774 * C697 / (C700 * 3.4198418683227306 * C56) - C704;
    const double C706 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C707 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C706 + 0.49671 * C66)) + 1.);
    const double C708 = 0.033774 * C707 * (1. - C58) / (3.4198418683227306 * C56);
    const double C709 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C710 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C709 + 0.62517 * C66)) + 1.);
    const double C711 = C708 + C58 * (C84 - 0.03109 * C710) / (2. * C56);
    const double C712 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C713 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C712 + 0.49671 * C66)) + 1.);
    const double C714 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C715 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C714 + 0.62517 * C66)) + 1.);
    const double C716 = -0.033774 * C713 * C75 / (3.4198418683227306 * C56) +
                        (C84 - 0.03109 * C715) * C75 / (2. * C56);
    const double C717 =
        (((C696 + C705 * C103) + C711 * C111) + C716 * C96) + (C58 * C75 / (2. * C56) - 1) * C120;
    const double C718 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C719 = 0.11125 * xc_math::log(1. / (0.033774 * (C718 + 0.49671 * C66)) + 1.);
    const double C720 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C721 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C722 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C723 = xc_math::pow(0.033774 * (C721 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C722 + 0.49671 * C66)) + 1.);
    const double C724 = 0.033774 * (C719 - C720 / C723) * C75 * (1. - C58);
    const double C725 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C726 = 0.20548 * xc_math::log(1. / (0.03109 * (C725 + 0.62517 * C66)) + 1.);
    const double C727 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C728 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C729 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C730 = xc_math::pow(0.03109 * (C728 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C729 + 0.62517 * C66)) + 1.);
    const double C731 = C58 * 0.03109 * (C726 - C727 / C730) * C75 / (2. * C56);
    const double C732 = C46 * (C724 / (3.4198418683227306 * C56) - C731) * C162;
    const double C733 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C734 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C735 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C736 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C734 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C735 + 0.49671 * C66)) + 1.);
    const double C737 = 0.033774 * C733 / (2 * C736 * 3.4198418683227306 * C56);
    const double C738 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C739 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C740 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C738 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C739 + 0.62517 * C66)) + 1.);
    const double C741 =
        C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C740 * 2. * C56);
    const double C742 = ((C672 + C717 * C89) + C732) + C46 * (C737 - C741) * C159;
    const double C743 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C744 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C745 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C746 = xc_math::pow(0.033774 * (C744 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C745 + 0.49671 * C66)) + 1.);
    const double C747 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C748 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C749 = xc_math::pow(0.03109 * (C747 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C748 + 0.62517 * C66)) + 1.);
    const double C750 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C749 * 2. * C56);
    const double C751 = 0.033774 * C743 / (C746 * 3.4198418683227306 * C56) - C750;
    const double C752 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C753 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C752 + 0.49671 * C66)) + 1.);
    const double C754 = 0.033774 * C753 * (1. - C58) / (3.4198418683227306 * C56);
    const double C755 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C756 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C755 + 0.62517 * C66)) + 1.);
    const double C757 = C754 + C58 * (C84 - 0.03109 * C756) / (2. * C56);
    const double C758 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C759 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C758 + 0.49671 * C66)) + 1.);
    const double C760 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C761 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C760 + 0.62517 * C66)) + 1.);
    const double C762 = -0.033774 * C759 * C75 / (3.4198418683227306 * C56) +
                        (C84 - 0.03109 * C761) * C75 / (2. * C56);
    const double C763 = ((C742 + C46 * C751 * C163) + C46 * C757 * C171) + C46 * C762 * C156;
    const double C764 = C46 * (C58 * C75 / (2. * C56) - 1) * C180;
    matrix.upper[0] = C763 + C764;

    const double C121 = 1;
    const double C122 = -1;
    const double C123 = 0.9999999999999999 * C122 + 0.;
    const double C124 = Pi * C121;
    const double C125 = C122 / C46 - C121 * C47 / xc_math::pow(C46, 2);
    const double C126 = 4. * C124;
    const double C127 = C123 / C46 - C121 * C51 / xc_math::pow(C46, 2);
    const double C128 = 4 * xc_math::pow(C53, 3) * C125;
    const double C129 = C127;
    const double C130 = -C127;
    const double C131 = -3. * C126 / xc_math::pow(C55, 2);
    const double C132 = C50 * xc_math::pow(C59, C50 - 1) * C129;
    const double C133 = C50 * xc_math::pow(C60, C50 - 1) * C130;
    const double C134 = C48 * xc_math::pow(C61, C48 - 1) * C131;
    const double C135 = C49 * xc_math::pow(C61, C49 - 1) * C131;
    const double C136 = 0.2137 * C134;
    const double C137 = 0.49294 * C135;
    const double C138 = 1.6382 * C131 / (2 * xc_math::sqrt(C61));
    const double C139 = 3.5876 * C134;
    const double C140 = C132 + C133;
    const double C141 = 7.5957 * C134 / (2 * xc_math::sqrt(C65));
    const double C142 = C136;
    const double C143 = C140;
    const double C144 = C141 + C139;
    const double C145 = C144 + C138;
    const double C146 = C145 + C137;
    const double C147 = 0.062182 * C146;
    const double C148 = (-C147) / xc_math::pow(C79, 2);
    const double C149 = C148;
    const double C150 = C149 / C81;
    const double C151 = C82 * C142 + C74 * C150;
    const double C152 = 0.062182 * C151;
    const double C765 = 0.;
    const double C766 =
        ((-C90) / xc_math::pow(C46, 2) - (-C89 * C47 * 2 * C46) / xc_math::pow(C46, 4)) * C121 -
        C122 * C89 / xc_math::pow(C46, 2);
    const double C767 =
        (C765 / C46 +
         ((-C91) / xc_math::pow(C46, 2) - (-C89 * C51 * 2 * C46) / xc_math::pow(C46, 4)) * C121) -
        C123 * C89 / xc_math::pow(C46, 2);
    const double C768 = 12 * xc_math::pow(C53, 2) * C93 * C125 + 4 * xc_math::pow(C53, 3) * C766;
    const double C769 = C767;
    const double C770 = -C767;
    const double C771 = (-C126 * -3. * C94 * 2 * C55) / xc_math::pow(C55, 4);
    const double C772 = C50 * (C50 - 1) * xc_math::pow(C59, C50 - 2) * C97 * C129 +
                        C50 * xc_math::pow(C59, C50 - 1) * C769;
    const double C773 = C50 * (C50 - 1) * xc_math::pow(C60, C50 - 2) * C98 * C130 +
                        C50 * xc_math::pow(C60, C50 - 1) * C770;
    const double C774 = C48 * (C48 - 1) * xc_math::pow(C61, C48 - 2) * C99 * C131 +
                        C48 * xc_math::pow(C61, C48 - 1) * C771;
    const double C775 = C49 * (C49 - 1) * xc_math::pow(C61, C49 - 2) * C99 * C131 +
                        C49 * xc_math::pow(C61, C49 - 1) * C771;
    const double C776 = 0.2137 * C774;
    const double C777 = 0.49294 * C775;
    const double C778 =
        1.6382 * C771 / (2 * xc_math::sqrt(C61)) -
        C131 * 1.6382 * C99 / (xc_math::sqrt(C61) * xc_math::pow(2 * xc_math::sqrt(C61), 2));
    const double C779 = 3.5876 * C774;
    const double C780 = C772 + C773;
    const double C781 =
        7.5957 * C774 / (2 * xc_math::sqrt(C65)) -
        C134 * 7.5957 * C102 / (xc_math::sqrt(C65) * xc_math::pow(2 * xc_math::sqrt(C65), 2));
    const double C782 = C776;
    const double C783 = C780;
    const double C784 = C781 + C779;
    const double C785 = C784 + C778;
    const double C786 = C785 + C777;
    const double C787 = 0.062182 * C786;
    const double C788 = C147 * C115 * 2 * C79 / xc_math::pow(C79, 4) - C787 / xc_math::pow(C79, 2);
    const double C789 = C788;
    const double C790 = C789 / C81 - C149 * C117 / xc_math::pow(C81, 2);
    const double C791 = ((C110 * C150 + C82 * C782) + C118 * C142) + C74 * C790;
    const double C792 = 0.062182 * C791;
    const double C793 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C794 = 0.11125 * xc_math::log(1. / (0.033774 * (C793 + 0.49671 * C66)) + 1.);
    const double C795 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C796 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C797 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C798 = xc_math::pow(0.033774 * (C796 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C797 + 0.49671 * C66)) + 1.);
    const double C799 = 0.033774 * (C794 - C795 / C798) * C75 * (1. - C58);
    const double C800 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C801 = 0.20548 * xc_math::log(1. / (0.03109 * (C800 + 0.62517 * C66)) + 1.);
    const double C802 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C803 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C804 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C805 = xc_math::pow(0.03109 * (C803 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C804 + 0.62517 * C66)) + 1.);
    const double C806 = C58 * 0.03109 * (C801 - C802 / C805) * C75 / (2. * C56);
    const double C807 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C808 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C809 = xc_math::pow(0.033774 * (C807 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C808 + 0.49671 * C66)) + 1.);
    const double C810 = -0.0037573575 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231) / C809;
    const double C811 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C812 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C813 = xc_math::pow(0.033774 * (C811 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C812 + 0.49671 * C66)) + 1.);
    const double C814 = -0.349797318 * (0.11125 * C65 + 1.) /
                        (xc_math::sqrt(C65) * xc_math::pow(2 * xc_math::sqrt(C65), 2));
    const double C815 = C813 * (C814 + 0.0037573575 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231));
    const double C816 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C817 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C818 =
        (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231) * 0.033774 * (C817 + 0.49671 * C66);
    const double C819 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C820 = 0.067548 * C818 * (1. / (0.033774 * (C819 + 0.49671 * C66)) + 1.);
    const double C821 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C822 = xc_math::pow(0.033774 * (C821 + 0.49671 * C66), 2) * 0.033774 *
                        (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C823 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C824 = C820 - C822 / xc_math::pow(0.033774 * (C823 + 0.49671 * C66), 2);
    const double C825 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C826 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C827 = xc_math::pow(0.033774 * (C825 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C826 + 0.49671 * C66)) + 1.);
    const double C828 = (C810 - (C815 - C816 * C824) / xc_math::pow(C827, 2)) * C75;
    const double C829 = 0.033774 * C828 * (1. - C58) / (3.4198418683227306 * C56);
    const double C830 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C831 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C832 = xc_math::pow(0.03109 * (C830 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C831 + 0.62517 * C66)) + 1.);
    const double C833 = -0.0063883732 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977) / C832;
    const double C834 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C835 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C836 = xc_math::pow(0.03109 * (C834 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C835 + 0.62517 * C66)) + 1.);
    const double C837 = -0.0438956601e1 * (0.20548 * C65 + 1.) /
                        (xc_math::sqrt(C65) * xc_math::pow(2 * xc_math::sqrt(C65), 2));
    const double C838 = C837 + 0.0063883732 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C839 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C840 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C841 =
        (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977) * 0.03109 * (C840 + 0.62517 * C66);
    const double C842 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C843 = 0.06218 * C841 * (1. / (0.03109 * (C842 + 0.62517 * C66)) + 1.);
    const double C844 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C845 = xc_math::pow(0.03109 * (C844 + 0.62517 * C66), 2) * 0.03109 *
                        (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C846 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C847 = C843 - C845 / xc_math::pow(0.03109 * (C846 + 0.62517 * C66), 2);
    const double C848 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C849 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C850 = xc_math::pow(0.03109 * (C848 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C849 + 0.62517 * C66)) + 1.);
    const double C851 = C833 - (C836 * C838 - C839 * C847) / xc_math::pow(C850, 2);
    const double C852 = C829 - C58 * 0.03109 * C851 * C75 / (2. * C56);
    const double C853 = (C799 / (3.4198418683227306 * C56) - C806) * C89 + C46 * C852 * C102;
    const double C854 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C855 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C856 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C854 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C855 + 0.49671 * C66)) + 1.);
    const double C857 =
        C856 * 3.4198418683227306 * C56 * 0.033774 * (1. - C58) * -0.00330745151295 * C75;
    const double C858 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C859 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C860 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C861 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C859 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C860 + 0.49671 * C66)) + 1.);
    const double C862 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C863 =
        (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231) * 0.033774 * (C862 + 0.49671 * C66);
    const double C864 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C865 =
        xc_math::sqrt(C61) * 0.067548 * C863 * (1. / (0.033774 * (C864 + 0.49671 * C66)) + 1.);
    const double C866 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C867 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C866 + 0.49671 * C66), 2) *
                        0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C868 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C869 = C865 - C867 / xc_math::pow(0.033774 * (C868 + 0.49671 * C66), 2);
    const double C870 = C858 * 2 * (0. * C861 + C869 * 3.4198418683227306 * C56);
    const double C871 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C872 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C873 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C871 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C872 + 0.49671 * C66)) + 1.);
    const double C874 =
        (2 * C857 - 0.033774 * C870) / xc_math::pow(2 * C873 * 3.4198418683227306 * C56, 2);
    const double C875 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C876 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C877 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C875 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C876 + 0.62517 * C66)) + 1.);
    const double C878 = C877 * 2. * C56 * C58 * -0.0006685762066089 * C75;
    const double C879 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C880 =
        (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977) * 0.03109 * (C879 + 0.62517 * C66);
    const double C881 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C882 =
        xc_math::sqrt(C61) * 0.06218 * C880 * (1. / (0.03109 * (C881 + 0.62517 * C66)) + 1.);
    const double C883 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C884 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C883 + 0.62517 * C66), 2) *
                        0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C885 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C886 = C882 - C884 / xc_math::pow(0.03109 * (C885 + 0.62517 * C66), 2);
    const double C887 = C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) * 2 * C886 * 2. * C56;
    const double C888 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C889 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C890 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C888 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C889 + 0.62517 * C66)) + 1.);
    const double C891 = (2 * C878 - C887) / xc_math::pow(2 * C890 * 2. * C56, 2);
    const double C892 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C893 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C894 = xc_math::pow(0.033774 * (C892 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C893 + 0.49671 * C66)) + 1.);
    const double C895 =
        C894 * 3.4198418683227306 * C56 * 0.033774 * (1. - C58) * -0.001866317043825 * C75;
    const double C896 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C897 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C898 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C899 = xc_math::pow(0.033774 * (C897 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C898 + 0.49671 * C66)) + 1.);
    const double C900 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C901 =
        (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231) * 0.033774 * (C900 + 0.49671 * C66);
    const double C902 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C903 = 0.067548 * C901 * (1. / (0.033774 * (C902 + 0.49671 * C66)) + 1.);
    const double C904 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C905 = xc_math::pow(0.033774 * (C904 + 0.49671 * C66), 2) * 0.033774 *
                        (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C906 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C907 = C903 - C905 / xc_math::pow(0.033774 * (C906 + 0.49671 * C66), 2);
    const double C908 = 0.033774 * C896 * (0. * C899 + C907 * 3.4198418683227306 * C56);
    const double C909 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C910 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C911 = xc_math::pow(0.033774 * (C909 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C910 + 0.49671 * C66)) + 1.);
    const double C912 = (C895 - C908) / xc_math::pow(C911 * 3.4198418683227306 * C56, 2);
    const double C913 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C914 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C915 = xc_math::pow(0.03109 * (C913 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C914 + 0.62517 * C66)) + 1.);
    const double C916 = C915 * 2. * C56 * C58 * -0.0001241678412113 * C75;
    const double C917 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C918 =
        (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977) * 0.03109 * (C917 + 0.62517 * C66);
    const double C919 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C920 = 0.06218 * C918 * (1. / (0.03109 * (C919 + 0.62517 * C66)) + 1.);
    const double C921 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C922 = xc_math::pow(0.03109 * (C921 + 0.62517 * C66), 2) * 0.03109 *
                        (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C923 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C924 = C920 - C922 / xc_math::pow(0.03109 * (C923 + 0.62517 * C66), 2);
    const double C925 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) * C924 * 2. * C56;
    const double C926 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C927 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C928 = xc_math::pow(0.03109 * (C926 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C927 + 0.62517 * C66)) + 1.);
    const double C929 = C912 - (C916 - C925) / xc_math::pow(C928 * 2. * C56, 2);
    const double C930 = (C853 + C46 * (C874 - C891) * C99) + C46 * C929 * C103;
    const double C931 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C932 = 0.11125 * xc_math::log(1. / (0.033774 * (C931 + 0.49671 * C66)) + 1.);
    const double C933 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C934 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C935 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C936 = xc_math::pow(0.033774 * (C934 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C935 + 0.49671 * C66)) + 1.);
    const double C937 = 0.033774 * (C932 - C933 / C936) * (1. - C58) / (3.4198418683227306 * C56);
    const double C938 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C939 = 0.20548 * xc_math::log(1. / (0.03109 * (C938 + 0.62517 * C66)) + 1.);
    const double C940 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C941 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C942 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C943 = xc_math::pow(0.03109 * (C941 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C942 + 0.62517 * C66)) + 1.);
    const double C944 = C58 * 0.03109 * (C939 - C940 / C943) / (2. * C56);
    const double C945 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C946 = 0.11125 * xc_math::log(1. / (0.033774 * (C945 + 0.49671 * C66)) + 1.);
    const double C947 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C948 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C949 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C950 = xc_math::pow(0.033774 * (C948 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C949 + 0.49671 * C66)) + 1.);
    const double C951 = -0.033774 * (C946 - C947 / C950) * C75 / (3.4198418683227306 * C56);
    const double C952 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C953 = 0.20548 * xc_math::log(1. / (0.03109 * (C952 + 0.62517 * C66)) + 1.);
    const double C954 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C955 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C956 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C957 = xc_math::pow(0.03109 * (C955 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C956 + 0.62517 * C66)) + 1.);
    const double C958 = 0.03109 * (C953 - C954 / C957) * C75 / (2. * C56);
    const double C959 = (C930 + C46 * (C937 - C944) * C111) + C46 * (C951 - C958) * C96;
    const double C960 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C961 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C962 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C963 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C961 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C962 + 0.49671 * C66)) + 1.);
    const double C964 = 0.033774 * C960 / (2 * C963 * 3.4198418683227306 * C56);
    const double C965 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C966 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C967 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C965 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C966 + 0.62517 * C66)) + 1.);
    const double C968 =
        C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C967 * 2. * C56);
    const double C969 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C970 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C971 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C972 = 2 * xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C971 + 0.49671 * C66), 2);
    const double C973 = -0.02972990124 * xc_math::pow(0.033774 * (C970 + 0.49671 * C66), 2) / C972;
    const double C974 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C975 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C976 = (1. / (0.033774 * (C974 + 0.49671 * C66)) + 1.) * 0.0020081953689595 *
                        (C975 + 0.49671 * C66);
    const double C977 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C978 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C979 = xc_math::pow(0.033774 * (C977 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C978 + 0.49671 * C66)) + 1.);
    const double C980 = C969 * (C973 + C976 / (2 * xc_math::sqrt(C61))) / xc_math::pow(C979, 2);
    const double C981 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C982 = (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C983 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C981 + 0.49671 * C66), 2) *
                        (1. / (0.033774 * (C982 + 0.49671 * C66)) + 1.);
    const double C984 = (C980 - 0.00330745151295 / (2 * C983)) * C75 * (1. - C58);
    const double C985 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C986 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C987 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C988 = 2 * xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C987 + 0.62517 * C66), 2);
    const double C989 = -0.104655158 * xc_math::pow(0.03109 * (C986 + 0.62517 * C66), 2) / C988;
    const double C990 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C991 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C992 =
        (1. / (0.03109 * (C990 + 0.62517 * C66)) + 1.) * 0.00650745772444 * (C991 + 0.62517 * C66);
    const double C993 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C994 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C995 = xc_math::pow(0.03109 * (C993 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C994 + 0.62517 * C66)) + 1.);
    const double C996 = C985 * (C989 + C992 / (2 * xc_math::sqrt(C61))) / xc_math::pow(C995, 2);
    const double C997 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C998 = (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C999 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C997 + 0.62517 * C66), 2) *
                        (1. / (0.03109 * (C998 + 0.62517 * C66)) + 1.);
    const double C1000 = 0.03109 * (C996 - 0.02150454186584 / (2 * C999)) * C75;
    const double C1001 = 0.033774 * C984 / (3.4198418683227306 * C56) - C58 * C1000 / (2. * C56);
    const double C1002 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C1003 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1004 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1005 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1003 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1004 + 0.49671 * C66)) + 1.);
    const double C1006 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1007 =
        -0.02972990124 * xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1006 + 0.49671 * C66), 2);
    const double C1008 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1009 =
        2 * xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1008 + 0.49671 * C66), 2);
    const double C1010 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1011 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1012 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1013 = xc_math::sqrt(C61) * 0.0020081953689595 * (C1011 + 0.49671 * C66) +
                         xc_math::pow(0.033774 * (C1012 + 0.49671 * C66), 2);
    const double C1014 =
        (1. / (0.033774 * (C1010 + 0.49671 * C66)) + 1.) * C1013 / (2 * xc_math::sqrt(C61));
    const double C1015 = 0. * C1005 + (C1007 / C1009 + C1014) * 3.4198418683227306 * C56;
    const double C1016 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1017 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1018 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1016 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1017 + 0.49671 * C66)) + 1.);
    const double C1019 =
        (-0.033774 * C1002 * 2 * C1015) / xc_math::pow(2 * C1018 * 3.4198418683227306 * C56, 2);
    const double C1020 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1021 =
        -0.104655158 * xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1020 + 0.62517 * C66), 2);
    const double C1022 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1023 =
        2 * xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1022 + 0.62517 * C66), 2);
    const double C1024 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1025 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1026 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1027 = xc_math::sqrt(C61) * 0.00650745772444 * (C1025 + 0.62517 * C66) +
                         xc_math::pow(0.03109 * (C1026 + 0.62517 * C66), 2);
    const double C1028 =
        (1. / (0.03109 * (C1024 + 0.62517 * C66)) + 1.) * C1027 / (2 * xc_math::sqrt(C61));
    const double C1029 = C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) * 2 *
                         (C1021 / C1023 + C1028) * 2. * C56;
    const double C1030 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1031 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1032 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1030 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1031 + 0.62517 * C66)) + 1.);
    const double C1033 = C1019 - (-C1029) / xc_math::pow(2 * C1032 * 2. * C56, 2);
    const double C1034 = ((C964 - C968) * C89 + C46 * C1001 * C102) + C46 * C1033 * C99;
    const double C1035 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C1036 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1037 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1038 = xc_math::pow(0.033774 * (C1036 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1037 + 0.49671 * C66)) + 1.);
    const double C1039 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1040 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1041 =
        2 * xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1040 + 0.49671 * C66), 2);
    const double C1042 =
        -0.02972990124 * xc_math::pow(0.033774 * (C1039 + 0.49671 * C66), 2) / C1041;
    const double C1043 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1044 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1045 = (1. / (0.033774 * (C1043 + 0.49671 * C66)) + 1.) * 0.0020081953689595 *
                         (C1044 + 0.49671 * C66);
    const double C1046 = (C1042 + C1045 / (2 * xc_math::sqrt(C61))) * 3.4198418683227306 * C56;
    const double C1047 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1048 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1049 = xc_math::pow(0.033774 * (C1047 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1048 + 0.49671 * C66)) + 1.);
    const double C1050 = (-0.033774 * C1035 * (0. * C1038 + C1046)) /
                         xc_math::pow(C1049 * 3.4198418683227306 * C56, 2);
    const double C1051 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1052 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1053 =
        2 * xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1052 + 0.62517 * C66), 2);
    const double C1054 = -0.104655158 * xc_math::pow(0.03109 * (C1051 + 0.62517 * C66), 2) / C1053;
    const double C1055 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1056 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1057 = (1. / (0.03109 * (C1055 + 0.62517 * C66)) + 1.) * 0.00650745772444 *
                         (C1056 + 0.62517 * C66);
    const double C1058 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) *
                         (C1054 + C1057 / (2 * xc_math::sqrt(C61))) * 2. * C56;
    const double C1059 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1060 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1061 = xc_math::pow(0.03109 * (C1059 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1060 + 0.62517 * C66)) + 1.);
    const double C1062 = C1050 - (-C1058) / xc_math::pow(C1061 * 2. * C56, 2);
    const double C1063 = 0.033774 * (1. - C58) * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C1064 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1065 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1066 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1064 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1065 + 0.49671 * C66)) + 1.);
    const double C1067 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1068 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1069 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1067 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1068 + 0.62517 * C66)) + 1.);
    const double C1070 = C58 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C1069 * 2. * C56);
    const double C1071 = C1063 / (2 * C1066 * 3.4198418683227306 * C56) - C1070;
    const double C1072 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1073 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1074 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1072 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1073 + 0.49671 * C66)) + 1.);
    const double C1075 = -0.033774 * C75 * -0.02972990124 * (0.11125 * C65 + 1.) /
                         (2 * C1074 * 3.4198418683227306 * C56);
    const double C1076 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1077 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1078 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1076 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1077 + 0.62517 * C66)) + 1.);
    const double C1079 = C75 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C1078 * 2. * C56);
    const double C1080 =
        ((C1034 + C46 * C1062 * C103) + C46 * C1071 * C111) + C46 * (C1075 - C1079) * C96;
    const double C1081 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C1082 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1083 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1084 = xc_math::pow(0.033774 * (C1082 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1083 + 0.49671 * C66)) + 1.);
    const double C1085 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1086 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1087 = xc_math::pow(0.03109 * (C1085 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1086 + 0.62517 * C66)) + 1.);
    const double C1088 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C1087 * 2. * C56);
    const double C1089 = 0.033774 * C1081 / (C1084 * 3.4198418683227306 * C56) - C1088;
    const double C1090 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1091 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1092 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1093 = -0.01677588354 * xc_math::pow(0.033774 * (C1091 + 0.49671 * C66), 2) /
                         xc_math::pow(0.033774 * (C1092 + 0.49671 * C66), 2);
    const double C1094 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1095 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1096 = (C1094 + 0.49671 * C66) * (1. / (0.033774 * (C1095 + 0.49671 * C66)) + 1.);
    const double C1097 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1098 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1099 = xc_math::pow(0.033774 * (C1097 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1098 + 0.49671 * C66)) + 1.);
    const double C1100 = C1090 * (C1093 + 0.0011331773813599 * C1096) / xc_math::pow(C1099, 2);
    const double C1101 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1102 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1103 = xc_math::pow(0.033774 * (C1101 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1102 + 0.49671 * C66)) + 1.);
    const double C1104 = (C1100 - 0.001866317043825 / C1103) * C75 * (1. - C58);
    const double C1105 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1106 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1107 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1108 = -0.0194365353 * xc_math::pow(0.03109 * (C1106 + 0.62517 * C66), 2) /
                         xc_math::pow(0.03109 * (C1107 + 0.62517 * C66), 2);
    const double C1109 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1110 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1111 = (C1109 + 0.62517 * C66) * (1. / (0.03109 * (C1110 + 0.62517 * C66)) + 1.);
    const double C1112 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1113 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1114 = xc_math::pow(0.03109 * (C1112 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1113 + 0.62517 * C66)) + 1.);
    const double C1115 = C1105 * (C1108 + 0.001208563764954 * C1111) / xc_math::pow(C1114, 2);
    const double C1116 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1117 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1118 = xc_math::pow(0.03109 * (C1116 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1117 + 0.62517 * C66)) + 1.);
    const double C1119 = C58 * 0.03109 * (C1115 - 0.003993819273444 / C1118) * C75;
    const double C1120 = 0.033774 * C1104 / (3.4198418683227306 * C56) - C1119 / (2. * C56);
    const double C1121 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C1122 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1123 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1124 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1122 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1123 + 0.49671 * C66)) + 1.);
    const double C1125 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1126 =
        -0.01677588354 * xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1125 + 0.49671 * C66), 2);
    const double C1127 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1128 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1129 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1130 = xc_math::sqrt(C61) * 0.0011331773813599 * (C1128 + 0.49671 * C66) *
                         (1. / (0.033774 * (C1129 + 0.49671 * C66)) + 1.);
    const double C1131 = C1126 / xc_math::pow(0.033774 * (C1127 + 0.49671 * C66), 2) + C1130;
    const double C1132 = C1121 * 2 * (0. * C1124 + C1131 * 3.4198418683227306 * C56);
    const double C1133 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1134 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1135 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1133 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1134 + 0.49671 * C66)) + 1.);
    const double C1136 =
        (-0.033774 * C1132) / xc_math::pow(2 * C1135 * 3.4198418683227306 * C56, 2);
    const double C1137 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1138 =
        -0.0194365353 * xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1137 + 0.62517 * C66), 2);
    const double C1139 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1140 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1141 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1142 = xc_math::sqrt(C61) * 0.001208563764954 * (C1140 + 0.62517 * C66) *
                         (1. / (0.03109 * (C1141 + 0.62517 * C66)) + 1.);
    const double C1143 =
        (C1138 / xc_math::pow(0.03109 * (C1139 + 0.62517 * C66), 2) + C1142) * 2. * C56;
    const double C1144 = C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) * 2 * C1143;
    const double C1145 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1146 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1147 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1145 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1146 + 0.62517 * C66)) + 1.);
    const double C1148 = C1136 - (-C1144) / xc_math::pow(2 * C1147 * 2. * C56, 2);
    const double C1149 = (C1089 * C89 + C46 * C1120 * C102) + C46 * C1148 * C99;
    const double C1150 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C1151 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1152 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1153 = xc_math::pow(0.033774 * (C1151 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1152 + 0.49671 * C66)) + 1.);
    const double C1154 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1155 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1156 = -0.01677588354 * xc_math::pow(0.033774 * (C1154 + 0.49671 * C66), 2) /
                         xc_math::pow(0.033774 * (C1155 + 0.49671 * C66), 2);
    const double C1157 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1158 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1159 = (C1157 + 0.49671 * C66) * (1. / (0.033774 * (C1158 + 0.49671 * C66)) + 1.);
    const double C1160 =
        0. * C1153 + (C1156 + 0.0011331773813599 * C1159) * 3.4198418683227306 * C56;
    const double C1161 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1162 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1163 = xc_math::pow(0.033774 * (C1161 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1162 + 0.49671 * C66)) + 1.);
    const double C1164 =
        (-0.033774 * C1150 * C1160) / xc_math::pow(C1163 * 3.4198418683227306 * C56, 2);
    const double C1165 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1166 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1167 = -0.0194365353 * xc_math::pow(0.03109 * (C1165 + 0.62517 * C66), 2) /
                         xc_math::pow(0.03109 * (C1166 + 0.62517 * C66), 2);
    const double C1168 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1169 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1170 = (C1168 + 0.62517 * C66) * (1. / (0.03109 * (C1169 + 0.62517 * C66)) + 1.);
    const double C1171 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) *
                         (C1167 + 0.001208563764954 * C1170) * 2. * C56;
    const double C1172 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1173 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1174 = xc_math::pow(0.03109 * (C1172 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1173 + 0.62517 * C66)) + 1.);
    const double C1175 = C1164 - (-C1171) / xc_math::pow(C1174 * 2. * C56, 2);
    const double C1176 = 0.033774 * (1. - C58) * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C1177 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1178 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1179 = xc_math::pow(0.033774 * (C1177 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1178 + 0.49671 * C66)) + 1.);
    const double C1180 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1181 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1182 = xc_math::pow(0.03109 * (C1180 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1181 + 0.62517 * C66)) + 1.);
    const double C1183 = C58 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C1182 * 2. * C56);
    const double C1184 = C46 * (C1176 / (C1179 * 3.4198418683227306 * C56) - C1183);
    const double C1185 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1186 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1187 = xc_math::pow(0.033774 * (C1185 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1186 + 0.49671 * C66)) + 1.);
    const double C1188 = -0.033774 * C75 * -0.01677588354 * (0.11125 * C65 + 1.) /
                         (C1187 * 3.4198418683227306 * C56);
    const double C1189 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1190 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1191 = xc_math::pow(0.03109 * (C1189 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1190 + 0.62517 * C66)) + 1.);
    const double C1192 = C75 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C1191 * 2. * C56);
    const double C1193 =
        ((C1149 + C46 * C1175 * C103) + C1184 * C111) + C46 * (C1188 - C1192) * C96;
    const double C1194 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1195 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C1194 + 0.49671 * C66)) + 1.);
    const double C1196 = 0.033774 * C1195 * (1. - C58) / (3.4198418683227306 * C56);
    const double C1197 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1198 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C1197 + 0.62517 * C66)) + 1.);
    const double C1199 = C1196 + C58 * (C84 - 0.03109 * C1198) / (2. * C56);
    const double C1200 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1201 = 0.11125 * xc_math::log(1. / (0.033774 * (C1200 + 0.49671 * C66)) + 1.);
    const double C1202 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1203 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1204 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1205 = xc_math::pow(0.033774 * (C1203 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1204 + 0.49671 * C66)) + 1.);
    const double C1206 =
        0.033774 * (C1201 - C1202 / C1205) * (1. - C58) / (3.4198418683227306 * C56);
    const double C1207 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1208 = 0.20548 * xc_math::log(1. / (0.03109 * (C1207 + 0.62517 * C66)) + 1.);
    const double C1209 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1210 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1211 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1212 = xc_math::pow(0.03109 * (C1210 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1211 + 0.62517 * C66)) + 1.);
    const double C1213 = C58 * 0.03109 * (C1208 - C1209 / C1212) / (2. * C56);
    const double C1214 = 0.033774 * (1. - C58) * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C1215 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1216 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1217 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1215 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1216 + 0.49671 * C66)) + 1.);
    const double C1218 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1219 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1220 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1218 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1219 + 0.62517 * C66)) + 1.);
    const double C1221 = C58 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C1220 * 2. * C56);
    const double C1222 = C1214 / (2 * C1217 * 3.4198418683227306 * C56) - C1221;
    const double C1223 = (C1199 * C89 + C46 * (C1206 - C1213) * C102) + C46 * C1222 * C99;
    const double C1224 = 0.033774 * (1. - C58) * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C1225 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1226 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1227 = xc_math::pow(0.033774 * (C1225 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1226 + 0.49671 * C66)) + 1.);
    const double C1228 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1229 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1230 = xc_math::pow(0.03109 * (C1228 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1229 + 0.62517 * C66)) + 1.);
    const double C1231 = C58 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C1230 * 2. * C56);
    const double C1232 = C46 * (C1224 / (C1227 * 3.4198418683227306 * C56) - C1231);
    const double C1233 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1234 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C1233 + 0.49671 * C66)) + 1.);
    const double C1235 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1236 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C1235 + 0.62517 * C66)) + 1.);
    const double C1237 =
        -0.033774 * C1234 / (3.4198418683227306 * C56) + (C84 - 0.03109 * C1236) / (2. * C56);
    const double C1238 =
        ((C1223 + C1232 * C103) + C46 * C1237 * C96) + C120 * C46 * C58 / (2. * C56);
    const double C1239 = ((C959 * C134 + C1080 * C131) + C1193 * C135) + C1238 * C143;
    const double C1240 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1241 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C1240 + 0.49671 * C66)) + 1.);
    const double C1242 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1243 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C1242 + 0.62517 * C66)) + 1.);
    const double C1244 = -0.033774 * C1241 * C75 / (3.4198418683227306 * C56) +
                         (C84 - 0.03109 * C1243) * C75 / (2. * C56);
    const double C1245 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1246 = 0.11125 * xc_math::log(1. / (0.033774 * (C1245 + 0.49671 * C66)) + 1.);
    const double C1247 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1248 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1249 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1250 = xc_math::pow(0.033774 * (C1248 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1249 + 0.49671 * C66)) + 1.);
    const double C1251 = -0.033774 * (C1246 - C1247 / C1250) * C75 / (3.4198418683227306 * C56);
    const double C1252 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1253 = 0.20548 * xc_math::log(1. / (0.03109 * (C1252 + 0.62517 * C66)) + 1.);
    const double C1254 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1255 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1256 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1257 = xc_math::pow(0.03109 * (C1255 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1256 + 0.62517 * C66)) + 1.);
    const double C1258 = 0.03109 * (C1253 - C1254 / C1257) * C75 / (2. * C56);
    const double C1259 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1260 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1261 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1259 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1260 + 0.49671 * C66)) + 1.);
    const double C1262 = -0.033774 * C75 * -0.02972990124 * (0.11125 * C65 + 1.) /
                         (2 * C1261 * 3.4198418683227306 * C56);
    const double C1263 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1264 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1265 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1263 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1264 + 0.62517 * C66)) + 1.);
    const double C1266 = C75 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C1265 * 2. * C56);
    const double C1267 = (C1244 * C89 + C46 * (C1251 - C1258) * C102) + C46 * (C1262 - C1266) * C99;
    const double C1268 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1269 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1270 = xc_math::pow(0.033774 * (C1268 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1269 + 0.49671 * C66)) + 1.);
    const double C1271 = -0.033774 * C75 * -0.01677588354 * (0.11125 * C65 + 1.) /
                         (C1270 * 3.4198418683227306 * C56);
    const double C1272 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1273 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1274 = xc_math::pow(0.03109 * (C1272 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1273 + 0.62517 * C66)) + 1.);
    const double C1275 = C75 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C1274 * 2. * C56);
    const double C1276 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1277 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C1276 + 0.49671 * C66)) + 1.);
    const double C1278 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1279 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C1278 + 0.62517 * C66)) + 1.);
    const double C1280 =
        -0.033774 * C1277 / (3.4198418683227306 * C56) + (C84 - 0.03109 * C1279) / (2. * C56);
    const double C1281 = (C1267 + C46 * (C1271 - C1275) * C103) + C46 * C1280 * C111;
    const double C1282 = C1239 + (C1281 + C120 * C46 * C75 / (2. * C56)) * C128;
    const double C1283 = (C58 * C75 / (2. * C56) - 1) * C89 + C111 * C46 * C58 / (2. * C56);
    const double C1284 = C1282 + (C1283 + C96 * C46 * C75 / (2. * C56)) * C152;
    const double C1285 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1286 = 0.11125 * xc_math::log(1. / (0.033774 * (C1285 + 0.49671 * C66)) + 1.);
    const double C1287 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1288 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1289 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1290 = xc_math::pow(0.033774 * (C1288 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1289 + 0.49671 * C66)) + 1.);
    const double C1291 = 0.033774 * (C1286 - C1287 / C1290) * C75 * (1. - C58);
    const double C1292 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1293 = 0.20548 * xc_math::log(1. / (0.03109 * (C1292 + 0.62517 * C66)) + 1.);
    const double C1294 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1295 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1296 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1297 = xc_math::pow(0.03109 * (C1295 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1296 + 0.62517 * C66)) + 1.);
    const double C1298 = C58 * 0.03109 * (C1293 - C1294 / C1297) * C75 / (2. * C56);
    const double C1299 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C1300 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1301 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1302 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1300 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1301 + 0.49671 * C66)) + 1.);
    const double C1303 = 0.033774 * C1299 / (2 * C1302 * 3.4198418683227306 * C56);
    const double C1304 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1305 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1306 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1304 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1305 + 0.62517 * C66)) + 1.);
    const double C1307 =
        C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C1306 * 2. * C56);
    const double C1308 =
        (C1291 / (3.4198418683227306 * C56) - C1298) * C102 + (C1303 - C1307) * C99;
    const double C1309 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C1310 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1311 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1312 = xc_math::pow(0.033774 * (C1310 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1311 + 0.49671 * C66)) + 1.);
    const double C1313 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1314 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1315 = xc_math::pow(0.03109 * (C1313 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1314 + 0.62517 * C66)) + 1.);
    const double C1316 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C1315 * 2. * C56);
    const double C1317 = 0.033774 * C1309 / (C1312 * 3.4198418683227306 * C56) - C1316;
    const double C1318 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1319 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C1318 + 0.49671 * C66)) + 1.);
    const double C1320 = 0.033774 * C1319 * (1. - C58) / (3.4198418683227306 * C56);
    const double C1321 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1322 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C1321 + 0.62517 * C66)) + 1.);
    const double C1323 = C1320 + C58 * (C84 - 0.03109 * C1322) / (2. * C56);
    const double C1324 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1325 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C1324 + 0.49671 * C66)) + 1.);
    const double C1326 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1327 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C1326 + 0.62517 * C66)) + 1.);
    const double C1328 = -0.033774 * C1325 * C75 / (3.4198418683227306 * C56) +
                         (C84 - 0.03109 * C1327) * C75 / (2. * C56);
    const double C1329 = (((C1308 + C1317 * C103) + C1323 * C111) + C1328 * C96) +
                         (C58 * C75 / (2. * C56) - 1) * C120;
    const double C1330 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1331 = 0.11125 * xc_math::log(1. / (0.033774 * (C1330 + 0.49671 * C66)) + 1.);
    const double C1332 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1333 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1334 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1335 = xc_math::pow(0.033774 * (C1333 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1334 + 0.49671 * C66)) + 1.);
    const double C1336 = 0.033774 * (C1331 - C1332 / C1335) * C75 * (1. - C58);
    const double C1337 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1338 = 0.20548 * xc_math::log(1. / (0.03109 * (C1337 + 0.62517 * C66)) + 1.);
    const double C1339 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1340 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1341 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1342 = xc_math::pow(0.03109 * (C1340 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1341 + 0.62517 * C66)) + 1.);
    const double C1343 = C58 * 0.03109 * (C1338 - C1339 / C1342) * C75 / (2. * C56);
    const double C1344 = C46 * (C1336 / (3.4198418683227306 * C56) - C1343) * C774;
    const double C1345 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C1346 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1347 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1348 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1346 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1347 + 0.49671 * C66)) + 1.);
    const double C1349 = 0.033774 * C1345 / (2 * C1348 * 3.4198418683227306 * C56);
    const double C1350 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1351 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1352 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1350 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1351 + 0.62517 * C66)) + 1.);
    const double C1353 =
        C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C1352 * 2. * C56);
    const double C1354 = ((C1284 + C1329 * C121) + C1344) + C46 * (C1349 - C1353) * C771;
    const double C1355 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C1356 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1357 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1358 = xc_math::pow(0.033774 * (C1356 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1357 + 0.49671 * C66)) + 1.);
    const double C1359 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1360 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1361 = xc_math::pow(0.03109 * (C1359 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1360 + 0.62517 * C66)) + 1.);
    const double C1362 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C1361 * 2. * C56);
    const double C1363 = 0.033774 * C1355 / (C1358 * 3.4198418683227306 * C56) - C1362;
    const double C1364 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1365 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C1364 + 0.49671 * C66)) + 1.);
    const double C1366 = 0.033774 * C1365 * (1. - C58) / (3.4198418683227306 * C56);
    const double C1367 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1368 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C1367 + 0.62517 * C66)) + 1.);
    const double C1369 = C1366 + C58 * (C84 - 0.03109 * C1368) / (2. * C56);
    const double C1370 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1371 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C1370 + 0.49671 * C66)) + 1.);
    const double C1372 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1373 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C1372 + 0.62517 * C66)) + 1.);
    const double C1374 = -0.033774 * C1371 * C75 / (3.4198418683227306 * C56) +
                         (C84 - 0.03109 * C1373) * C75 / (2. * C56);
    const double C1375 = ((C1354 + C46 * C1363 * C775) + C46 * C1369 * C783) + C46 * C1374 * C768;
    const double C1376 = C46 * (C58 * C75 / (2. * C56) - 1) * C792;
    matrix.upper[1] = C1375 + C1376;

    const double C1377 = 0.;
    const double C1378 =
        ((-C122) / xc_math::pow(C46, 2) - (-C121 * C47 * 2 * C46) / xc_math::pow(C46, 4)) * C121 -
        C122 * C121 / xc_math::pow(C46, 2);
    const double C1379 =
        (C1377 / C46 +
         ((-C123) / xc_math::pow(C46, 2) - (-C121 * C51 * 2 * C46) / xc_math::pow(C46, 4)) * C121) -
        C123 * C121 / xc_math::pow(C46, 2);
    const double C1380 =
        12 * xc_math::pow(C53, 2) * xc_math::pow(C125, 2) + 4 * xc_math::pow(C53, 3) * C1378;
    const double C1381 = C1379;
    const double C1382 = -C1379;
    const double C1383 = (-C126 * -3. * C126 * 2 * C55) / xc_math::pow(C55, 4);
    const double C1384 = C50 * (C50 - 1) * xc_math::pow(C59, C50 - 2) * xc_math::pow(C129, 2) +
                         C50 * xc_math::pow(C59, C50 - 1) * C1381;
    const double C1385 = C50 * (C50 - 1) * xc_math::pow(C60, C50 - 2) * xc_math::pow(C130, 2) +
                         C50 * xc_math::pow(C60, C50 - 1) * C1382;
    const double C1386 = C48 * (C48 - 1) * xc_math::pow(C61, C48 - 2) * xc_math::pow(C131, 2) +
                         C48 * xc_math::pow(C61, C48 - 1) * C1383;
    const double C1387 = C49 * (C49 - 1) * xc_math::pow(C61, C49 - 2) * xc_math::pow(C131, 2) +
                         C49 * xc_math::pow(C61, C49 - 1) * C1383;
    const double C1388 = 0.2137 * C1386;
    const double C1389 = 0.49294 * C1387;
    const double C1390 = 1.6382 * C1383 / (2 * xc_math::sqrt(C61)) -
                         1.6382 * xc_math::pow(C131, 2) /
                             (xc_math::sqrt(C61) * xc_math::pow(2 * xc_math::sqrt(C61), 2));
    const double C1391 = 3.5876 * C1386;
    const double C1392 = C1384 + C1385;
    const double C1393 = 7.5957 * C1386 / (2 * xc_math::sqrt(C65)) -
                         7.5957 * xc_math::pow(C134, 2) /
                             (xc_math::sqrt(C65) * xc_math::pow(2 * xc_math::sqrt(C65), 2));
    const double C1394 = C1388;
    const double C1395 = C1392;
    const double C1396 = C1393 + C1391;
    const double C1397 = C1396 + C1390;
    const double C1398 = C1397 + C1389;
    const double C1399 = 0.062182 * C1398;
    const double C1400 =
        2 * C79 * xc_math::pow(C147, 2) / xc_math::pow(C79, 4) - C1399 / xc_math::pow(C79, 2);
    const double C1401 = C1400;
    const double C1402 = C1401 / C81 - xc_math::pow(C149, 2) / xc_math::pow(C81, 2);
    const double C1403 = ((C142 * C150 + C82 * C1394) + C150 * C142) + C74 * C1402;
    const double C1404 = 0.062182 * C1403;
    const double C1405 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1406 = 0.11125 * xc_math::log(1. / (0.033774 * (C1405 + 0.49671 * C66)) + 1.);
    const double C1407 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1408 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1409 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1410 = xc_math::pow(0.033774 * (C1408 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1409 + 0.49671 * C66)) + 1.);
    const double C1411 = 0.033774 * (C1406 - C1407 / C1410) * C75 * (1. - C58);
    const double C1412 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1413 = 0.20548 * xc_math::log(1. / (0.03109 * (C1412 + 0.62517 * C66)) + 1.);
    const double C1414 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1415 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1416 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1417 = xc_math::pow(0.03109 * (C1415 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1416 + 0.62517 * C66)) + 1.);
    const double C1418 = C58 * 0.03109 * (C1413 - C1414 / C1417) * C75 / (2. * C56);
    const double C1419 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1420 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1421 = xc_math::pow(0.033774 * (C1419 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1420 + 0.49671 * C66)) + 1.);
    const double C1422 = -0.0037573575 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231) / C1421;
    const double C1423 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1424 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1425 = xc_math::pow(0.033774 * (C1423 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1424 + 0.49671 * C66)) + 1.);
    const double C1426 = -0.349797318 * (0.11125 * C65 + 1.) /
                         (xc_math::sqrt(C65) * xc_math::pow(2 * xc_math::sqrt(C65), 2));
    const double C1427 =
        C1425 * (C1426 + 0.0037573575 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231));
    const double C1428 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1429 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1430 =
        (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231) * 0.033774 * (C1429 + 0.49671 * C66);
    const double C1431 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1432 = 0.067548 * C1430 * (1. / (0.033774 * (C1431 + 0.49671 * C66)) + 1.);
    const double C1433 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1434 = xc_math::pow(0.033774 * (C1433 + 0.49671 * C66), 2) * 0.033774 *
                         (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1435 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1436 = C1432 - C1434 / xc_math::pow(0.033774 * (C1435 + 0.49671 * C66), 2);
    const double C1437 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1438 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1439 = xc_math::pow(0.033774 * (C1437 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1438 + 0.49671 * C66)) + 1.);
    const double C1440 = (C1422 - (C1427 - C1428 * C1436) / xc_math::pow(C1439, 2)) * C75;
    const double C1441 = 0.033774 * C1440 * (1. - C58) / (3.4198418683227306 * C56);
    const double C1442 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1443 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1444 = xc_math::pow(0.03109 * (C1442 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1443 + 0.62517 * C66)) + 1.);
    const double C1445 = -0.0063883732 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977) / C1444;
    const double C1446 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1447 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1448 = xc_math::pow(0.03109 * (C1446 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1447 + 0.62517 * C66)) + 1.);
    const double C1449 = -0.0438956601e1 * (0.20548 * C65 + 1.) /
                         (xc_math::sqrt(C65) * xc_math::pow(2 * xc_math::sqrt(C65), 2));
    const double C1450 = C1449 + 0.0063883732 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1451 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1452 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1453 =
        (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977) * 0.03109 * (C1452 + 0.62517 * C66);
    const double C1454 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1455 = 0.06218 * C1453 * (1. / (0.03109 * (C1454 + 0.62517 * C66)) + 1.);
    const double C1456 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1457 = xc_math::pow(0.03109 * (C1456 + 0.62517 * C66), 2) * 0.03109 *
                         (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1458 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1459 = C1455 - C1457 / xc_math::pow(0.03109 * (C1458 + 0.62517 * C66), 2);
    const double C1460 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1461 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1462 = xc_math::pow(0.03109 * (C1460 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1461 + 0.62517 * C66)) + 1.);
    const double C1463 = C1445 - (C1448 * C1450 - C1451 * C1459) / xc_math::pow(C1462, 2);
    const double C1464 = C1441 - C58 * 0.03109 * C1463 * C75 / (2. * C56);
    const double C1465 = (C1411 / (3.4198418683227306 * C56) - C1418) * C121 + C46 * C1464 * C134;
    const double C1466 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1467 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1468 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1466 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1467 + 0.49671 * C66)) + 1.);
    const double C1469 =
        C1468 * 3.4198418683227306 * C56 * 0.033774 * (1. - C58) * -0.00330745151295 * C75;
    const double C1470 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C1471 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1472 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1473 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1471 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1472 + 0.49671 * C66)) + 1.);
    const double C1474 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1475 =
        (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231) * 0.033774 * (C1474 + 0.49671 * C66);
    const double C1476 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1477 =
        xc_math::sqrt(C61) * 0.067548 * C1475 * (1. / (0.033774 * (C1476 + 0.49671 * C66)) + 1.);
    const double C1478 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1479 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1478 + 0.49671 * C66), 2) *
                         0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1480 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1481 = C1477 - C1479 / xc_math::pow(0.033774 * (C1480 + 0.49671 * C66), 2);
    const double C1482 = C1470 * 2 * (0. * C1473 + C1481 * 3.4198418683227306 * C56);
    const double C1483 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1484 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1485 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1483 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1484 + 0.49671 * C66)) + 1.);
    const double C1486 =
        (2 * C1469 - 0.033774 * C1482) / xc_math::pow(2 * C1485 * 3.4198418683227306 * C56, 2);
    const double C1487 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1488 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1489 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1487 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1488 + 0.62517 * C66)) + 1.);
    const double C1490 = C1489 * 2. * C56 * C58 * -0.0006685762066089 * C75;
    const double C1491 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1492 =
        (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977) * 0.03109 * (C1491 + 0.62517 * C66);
    const double C1493 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1494 =
        xc_math::sqrt(C61) * 0.06218 * C1492 * (1. / (0.03109 * (C1493 + 0.62517 * C66)) + 1.);
    const double C1495 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1496 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1495 + 0.62517 * C66), 2) *
                         0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1497 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1498 = C1494 - C1496 / xc_math::pow(0.03109 * (C1497 + 0.62517 * C66), 2);
    const double C1499 =
        C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) * 2 * C1498 * 2. * C56;
    const double C1500 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1501 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1502 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1500 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1501 + 0.62517 * C66)) + 1.);
    const double C1503 = (2 * C1490 - C1499) / xc_math::pow(2 * C1502 * 2. * C56, 2);
    const double C1504 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1505 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1506 = xc_math::pow(0.033774 * (C1504 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1505 + 0.49671 * C66)) + 1.);
    const double C1507 =
        C1506 * 3.4198418683227306 * C56 * 0.033774 * (1. - C58) * -0.001866317043825 * C75;
    const double C1508 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C1509 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1510 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1511 = xc_math::pow(0.033774 * (C1509 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1510 + 0.49671 * C66)) + 1.);
    const double C1512 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1513 =
        (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231) * 0.033774 * (C1512 + 0.49671 * C66);
    const double C1514 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1515 = 0.067548 * C1513 * (1. / (0.033774 * (C1514 + 0.49671 * C66)) + 1.);
    const double C1516 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1517 = xc_math::pow(0.033774 * (C1516 + 0.49671 * C66), 2) * 0.033774 *
                         (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1518 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1519 = C1515 - C1517 / xc_math::pow(0.033774 * (C1518 + 0.49671 * C66), 2);
    const double C1520 = 0.033774 * C1508 * (0. * C1511 + C1519 * 3.4198418683227306 * C56);
    const double C1521 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1522 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1523 = xc_math::pow(0.033774 * (C1521 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1522 + 0.49671 * C66)) + 1.);
    const double C1524 = (C1507 - C1520) / xc_math::pow(C1523 * 3.4198418683227306 * C56, 2);
    const double C1525 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1526 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1527 = xc_math::pow(0.03109 * (C1525 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1526 + 0.62517 * C66)) + 1.);
    const double C1528 = C1527 * 2. * C56 * C58 * -0.0001241678412113 * C75;
    const double C1529 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1530 =
        (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977) * 0.03109 * (C1529 + 0.62517 * C66);
    const double C1531 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1532 = 0.06218 * C1530 * (1. / (0.03109 * (C1531 + 0.62517 * C66)) + 1.);
    const double C1533 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1534 = xc_math::pow(0.03109 * (C1533 + 0.62517 * C66), 2) * 0.03109 *
                         (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1535 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1536 = C1532 - C1534 / xc_math::pow(0.03109 * (C1535 + 0.62517 * C66), 2);
    const double C1537 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) * C1536 * 2. * C56;
    const double C1538 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1539 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1540 = xc_math::pow(0.03109 * (C1538 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1539 + 0.62517 * C66)) + 1.);
    const double C1541 = C1524 - (C1528 - C1537) / xc_math::pow(C1540 * 2. * C56, 2);
    const double C1542 = (C1465 + C46 * (C1486 - C1503) * C131) + C46 * C1541 * C135;
    const double C1543 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1544 = 0.11125 * xc_math::log(1. / (0.033774 * (C1543 + 0.49671 * C66)) + 1.);
    const double C1545 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1546 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1547 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1548 = xc_math::pow(0.033774 * (C1546 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1547 + 0.49671 * C66)) + 1.);
    const double C1549 =
        0.033774 * (C1544 - C1545 / C1548) * (1. - C58) / (3.4198418683227306 * C56);
    const double C1550 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1551 = 0.20548 * xc_math::log(1. / (0.03109 * (C1550 + 0.62517 * C66)) + 1.);
    const double C1552 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1553 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1554 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1555 = xc_math::pow(0.03109 * (C1553 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1554 + 0.62517 * C66)) + 1.);
    const double C1556 = C58 * 0.03109 * (C1551 - C1552 / C1555) / (2. * C56);
    const double C1557 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1558 = 0.11125 * xc_math::log(1. / (0.033774 * (C1557 + 0.49671 * C66)) + 1.);
    const double C1559 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1560 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1561 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1562 = xc_math::pow(0.033774 * (C1560 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1561 + 0.49671 * C66)) + 1.);
    const double C1563 = -0.033774 * (C1558 - C1559 / C1562) * C75 / (3.4198418683227306 * C56);
    const double C1564 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1565 = 0.20548 * xc_math::log(1. / (0.03109 * (C1564 + 0.62517 * C66)) + 1.);
    const double C1566 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1567 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1568 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1569 = xc_math::pow(0.03109 * (C1567 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1568 + 0.62517 * C66)) + 1.);
    const double C1570 = 0.03109 * (C1565 - C1566 / C1569) * C75 / (2. * C56);
    const double C1571 = (C1542 + C46 * (C1549 - C1556) * C143) + C46 * (C1563 - C1570) * C128;
    const double C1572 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C1573 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1574 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1575 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1573 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1574 + 0.49671 * C66)) + 1.);
    const double C1576 = 0.033774 * C1572 / (2 * C1575 * 3.4198418683227306 * C56);
    const double C1577 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1578 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1579 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1577 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1578 + 0.62517 * C66)) + 1.);
    const double C1580 =
        C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C1579 * 2. * C56);
    const double C1581 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1582 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1583 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1584 =
        2 * xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1583 + 0.49671 * C66), 2);
    const double C1585 =
        -0.02972990124 * xc_math::pow(0.033774 * (C1582 + 0.49671 * C66), 2) / C1584;
    const double C1586 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1587 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1588 = (1. / (0.033774 * (C1586 + 0.49671 * C66)) + 1.) * 0.0020081953689595 *
                         (C1587 + 0.49671 * C66);
    const double C1589 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1590 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1591 = xc_math::pow(0.033774 * (C1589 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1590 + 0.49671 * C66)) + 1.);
    const double C1592 =
        C1581 * (C1585 + C1588 / (2 * xc_math::sqrt(C61))) / xc_math::pow(C1591, 2);
    const double C1593 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1594 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1595 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1593 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1594 + 0.49671 * C66)) + 1.);
    const double C1596 = (C1592 - 0.00330745151295 / (2 * C1595)) * C75 * (1. - C58);
    const double C1597 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1598 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1599 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1600 =
        2 * xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1599 + 0.62517 * C66), 2);
    const double C1601 = -0.104655158 * xc_math::pow(0.03109 * (C1598 + 0.62517 * C66), 2) / C1600;
    const double C1602 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1603 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1604 = (1. / (0.03109 * (C1602 + 0.62517 * C66)) + 1.) * 0.00650745772444 *
                         (C1603 + 0.62517 * C66);
    const double C1605 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1606 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1607 = xc_math::pow(0.03109 * (C1605 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1606 + 0.62517 * C66)) + 1.);
    const double C1608 =
        C1597 * (C1601 + C1604 / (2 * xc_math::sqrt(C61))) / xc_math::pow(C1607, 2);
    const double C1609 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1610 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1611 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1609 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1610 + 0.62517 * C66)) + 1.);
    const double C1612 = 0.03109 * (C1608 - 0.02150454186584 / (2 * C1611)) * C75;
    const double C1613 = 0.033774 * C1596 / (3.4198418683227306 * C56) - C58 * C1612 / (2. * C56);
    const double C1614 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C1615 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1616 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1617 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1615 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1616 + 0.49671 * C66)) + 1.);
    const double C1618 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1619 =
        -0.02972990124 * xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1618 + 0.49671 * C66), 2);
    const double C1620 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1621 =
        2 * xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1620 + 0.49671 * C66), 2);
    const double C1622 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1623 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1624 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1625 = xc_math::sqrt(C61) * 0.0020081953689595 * (C1623 + 0.49671 * C66) +
                         xc_math::pow(0.033774 * (C1624 + 0.49671 * C66), 2);
    const double C1626 =
        (1. / (0.033774 * (C1622 + 0.49671 * C66)) + 1.) * C1625 / (2 * xc_math::sqrt(C61));
    const double C1627 = 0. * C1617 + (C1619 / C1621 + C1626) * 3.4198418683227306 * C56;
    const double C1628 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1629 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1630 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1628 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1629 + 0.49671 * C66)) + 1.);
    const double C1631 =
        (-0.033774 * C1614 * 2 * C1627) / xc_math::pow(2 * C1630 * 3.4198418683227306 * C56, 2);
    const double C1632 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1633 =
        -0.104655158 * xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1632 + 0.62517 * C66), 2);
    const double C1634 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1635 =
        2 * xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1634 + 0.62517 * C66), 2);
    const double C1636 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1637 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1638 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1639 = xc_math::sqrt(C61) * 0.00650745772444 * (C1637 + 0.62517 * C66) +
                         xc_math::pow(0.03109 * (C1638 + 0.62517 * C66), 2);
    const double C1640 =
        (1. / (0.03109 * (C1636 + 0.62517 * C66)) + 1.) * C1639 / (2 * xc_math::sqrt(C61));
    const double C1641 = C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) * 2 *
                         (C1633 / C1635 + C1640) * 2. * C56;
    const double C1642 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1643 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1644 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1642 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1643 + 0.62517 * C66)) + 1.);
    const double C1645 = C1631 - (-C1641) / xc_math::pow(2 * C1644 * 2. * C56, 2);
    const double C1646 = ((C1576 - C1580) * C121 + C46 * C1613 * C134) + C46 * C1645 * C131;
    const double C1647 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C1648 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1649 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1650 = xc_math::pow(0.033774 * (C1648 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1649 + 0.49671 * C66)) + 1.);
    const double C1651 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1652 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1653 =
        2 * xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1652 + 0.49671 * C66), 2);
    const double C1654 =
        -0.02972990124 * xc_math::pow(0.033774 * (C1651 + 0.49671 * C66), 2) / C1653;
    const double C1655 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1656 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1657 = (1. / (0.033774 * (C1655 + 0.49671 * C66)) + 1.) * 0.0020081953689595 *
                         (C1656 + 0.49671 * C66);
    const double C1658 = (C1654 + C1657 / (2 * xc_math::sqrt(C61))) * 3.4198418683227306 * C56;
    const double C1659 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1660 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1661 = xc_math::pow(0.033774 * (C1659 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1660 + 0.49671 * C66)) + 1.);
    const double C1662 = (-0.033774 * C1647 * (0. * C1650 + C1658)) /
                         xc_math::pow(C1661 * 3.4198418683227306 * C56, 2);
    const double C1663 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1664 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1665 =
        2 * xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1664 + 0.62517 * C66), 2);
    const double C1666 = -0.104655158 * xc_math::pow(0.03109 * (C1663 + 0.62517 * C66), 2) / C1665;
    const double C1667 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1668 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1669 = (1. / (0.03109 * (C1667 + 0.62517 * C66)) + 1.) * 0.00650745772444 *
                         (C1668 + 0.62517 * C66);
    const double C1670 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) *
                         (C1666 + C1669 / (2 * xc_math::sqrt(C61))) * 2. * C56;
    const double C1671 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1672 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1673 = xc_math::pow(0.03109 * (C1671 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1672 + 0.62517 * C66)) + 1.);
    const double C1674 = C1662 - (-C1670) / xc_math::pow(C1673 * 2. * C56, 2);
    const double C1675 = 0.033774 * (1. - C58) * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C1676 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1677 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1678 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1676 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1677 + 0.49671 * C66)) + 1.);
    const double C1679 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1680 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1681 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1679 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1680 + 0.62517 * C66)) + 1.);
    const double C1682 = C58 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C1681 * 2. * C56);
    const double C1683 = C1675 / (2 * C1678 * 3.4198418683227306 * C56) - C1682;
    const double C1684 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1685 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1686 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1684 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1685 + 0.49671 * C66)) + 1.);
    const double C1687 = -0.033774 * C75 * -0.02972990124 * (0.11125 * C65 + 1.) /
                         (2 * C1686 * 3.4198418683227306 * C56);
    const double C1688 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1689 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1690 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1688 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1689 + 0.62517 * C66)) + 1.);
    const double C1691 = C75 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C1690 * 2. * C56);
    const double C1692 =
        ((C1646 + C46 * C1674 * C135) + C46 * C1683 * C143) + C46 * (C1687 - C1691) * C128;
    const double C1693 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C1694 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1695 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1696 = xc_math::pow(0.033774 * (C1694 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1695 + 0.49671 * C66)) + 1.);
    const double C1697 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1698 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1699 = xc_math::pow(0.03109 * (C1697 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1698 + 0.62517 * C66)) + 1.);
    const double C1700 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C1699 * 2. * C56);
    const double C1701 = 0.033774 * C1693 / (C1696 * 3.4198418683227306 * C56) - C1700;
    const double C1702 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1703 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1704 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1705 = -0.01677588354 * xc_math::pow(0.033774 * (C1703 + 0.49671 * C66), 2) /
                         xc_math::pow(0.033774 * (C1704 + 0.49671 * C66), 2);
    const double C1706 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1707 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1708 = (C1706 + 0.49671 * C66) * (1. / (0.033774 * (C1707 + 0.49671 * C66)) + 1.);
    const double C1709 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1710 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1711 = xc_math::pow(0.033774 * (C1709 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1710 + 0.49671 * C66)) + 1.);
    const double C1712 = C1702 * (C1705 + 0.0011331773813599 * C1708) / xc_math::pow(C1711, 2);
    const double C1713 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1714 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1715 = xc_math::pow(0.033774 * (C1713 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1714 + 0.49671 * C66)) + 1.);
    const double C1716 = (C1712 - 0.001866317043825 / C1715) * C75 * (1. - C58);
    const double C1717 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1718 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1719 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1720 = -0.0194365353 * xc_math::pow(0.03109 * (C1718 + 0.62517 * C66), 2) /
                         xc_math::pow(0.03109 * (C1719 + 0.62517 * C66), 2);
    const double C1721 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1722 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1723 = (C1721 + 0.62517 * C66) * (1. / (0.03109 * (C1722 + 0.62517 * C66)) + 1.);
    const double C1724 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1725 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1726 = xc_math::pow(0.03109 * (C1724 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1725 + 0.62517 * C66)) + 1.);
    const double C1727 = C1717 * (C1720 + 0.001208563764954 * C1723) / xc_math::pow(C1726, 2);
    const double C1728 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1729 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1730 = xc_math::pow(0.03109 * (C1728 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1729 + 0.62517 * C66)) + 1.);
    const double C1731 = C58 * 0.03109 * (C1727 - 0.003993819273444 / C1730) * C75;
    const double C1732 = 0.033774 * C1716 / (3.4198418683227306 * C56) - C1731 / (2. * C56);
    const double C1733 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C1734 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1735 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1736 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1734 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1735 + 0.49671 * C66)) + 1.);
    const double C1737 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1738 =
        -0.01677588354 * xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1737 + 0.49671 * C66), 2);
    const double C1739 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1740 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1741 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1742 = xc_math::sqrt(C61) * 0.0011331773813599 * (C1740 + 0.49671 * C66) *
                         (1. / (0.033774 * (C1741 + 0.49671 * C66)) + 1.);
    const double C1743 = C1738 / xc_math::pow(0.033774 * (C1739 + 0.49671 * C66), 2) + C1742;
    const double C1744 = C1733 * 2 * (0. * C1736 + C1743 * 3.4198418683227306 * C56);
    const double C1745 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1746 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1747 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1745 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1746 + 0.49671 * C66)) + 1.);
    const double C1748 =
        (-0.033774 * C1744) / xc_math::pow(2 * C1747 * 3.4198418683227306 * C56, 2);
    const double C1749 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1750 =
        -0.0194365353 * xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1749 + 0.62517 * C66), 2);
    const double C1751 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1752 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1753 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1754 = xc_math::sqrt(C61) * 0.001208563764954 * (C1752 + 0.62517 * C66) *
                         (1. / (0.03109 * (C1753 + 0.62517 * C66)) + 1.);
    const double C1755 =
        (C1750 / xc_math::pow(0.03109 * (C1751 + 0.62517 * C66), 2) + C1754) * 2. * C56;
    const double C1756 = C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) * 2 * C1755;
    const double C1757 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1758 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1759 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1757 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1758 + 0.62517 * C66)) + 1.);
    const double C1760 = C1748 - (-C1756) / xc_math::pow(2 * C1759 * 2. * C56, 2);
    const double C1761 = (C1701 * C121 + C46 * C1732 * C134) + C46 * C1760 * C131;
    const double C1762 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C1763 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1764 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1765 = xc_math::pow(0.033774 * (C1763 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1764 + 0.49671 * C66)) + 1.);
    const double C1766 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1767 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1768 = -0.01677588354 * xc_math::pow(0.033774 * (C1766 + 0.49671 * C66), 2) /
                         xc_math::pow(0.033774 * (C1767 + 0.49671 * C66), 2);
    const double C1769 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1770 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1771 = (C1769 + 0.49671 * C66) * (1. / (0.033774 * (C1770 + 0.49671 * C66)) + 1.);
    const double C1772 =
        0. * C1765 + (C1768 + 0.0011331773813599 * C1771) * 3.4198418683227306 * C56;
    const double C1773 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1774 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1775 = xc_math::pow(0.033774 * (C1773 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1774 + 0.49671 * C66)) + 1.);
    const double C1776 =
        (-0.033774 * C1762 * C1772) / xc_math::pow(C1775 * 3.4198418683227306 * C56, 2);
    const double C1777 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1778 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1779 = -0.0194365353 * xc_math::pow(0.03109 * (C1777 + 0.62517 * C66), 2) /
                         xc_math::pow(0.03109 * (C1778 + 0.62517 * C66), 2);
    const double C1780 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1781 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1782 = (C1780 + 0.62517 * C66) * (1. / (0.03109 * (C1781 + 0.62517 * C66)) + 1.);
    const double C1783 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) *
                         (C1779 + 0.001208563764954 * C1782) * 2. * C56;
    const double C1784 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1785 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1786 = xc_math::pow(0.03109 * (C1784 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1785 + 0.62517 * C66)) + 1.);
    const double C1787 = C1776 - (-C1783) / xc_math::pow(C1786 * 2. * C56, 2);
    const double C1788 = 0.033774 * (1. - C58) * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C1789 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1790 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1791 = xc_math::pow(0.033774 * (C1789 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1790 + 0.49671 * C66)) + 1.);
    const double C1792 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1793 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1794 = xc_math::pow(0.03109 * (C1792 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1793 + 0.62517 * C66)) + 1.);
    const double C1795 = C58 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C1794 * 2. * C56);
    const double C1796 = C46 * (C1788 / (C1791 * 3.4198418683227306 * C56) - C1795);
    const double C1797 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1798 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1799 = xc_math::pow(0.033774 * (C1797 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1798 + 0.49671 * C66)) + 1.);
    const double C1800 = -0.033774 * C75 * -0.01677588354 * (0.11125 * C65 + 1.) /
                         (C1799 * 3.4198418683227306 * C56);
    const double C1801 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1802 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1803 = xc_math::pow(0.03109 * (C1801 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1802 + 0.62517 * C66)) + 1.);
    const double C1804 = C75 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C1803 * 2. * C56);
    const double C1805 =
        ((C1761 + C46 * C1787 * C135) + C1796 * C143) + C46 * (C1800 - C1804) * C128;
    const double C1806 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1807 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C1806 + 0.49671 * C66)) + 1.);
    const double C1808 = 0.033774 * C1807 * (1. - C58) / (3.4198418683227306 * C56);
    const double C1809 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1810 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C1809 + 0.62517 * C66)) + 1.);
    const double C1811 = C1808 + C58 * (C84 - 0.03109 * C1810) / (2. * C56);
    const double C1812 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1813 = 0.11125 * xc_math::log(1. / (0.033774 * (C1812 + 0.49671 * C66)) + 1.);
    const double C1814 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1815 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1816 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1817 = xc_math::pow(0.033774 * (C1815 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1816 + 0.49671 * C66)) + 1.);
    const double C1818 =
        0.033774 * (C1813 - C1814 / C1817) * (1. - C58) / (3.4198418683227306 * C56);
    const double C1819 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1820 = 0.20548 * xc_math::log(1. / (0.03109 * (C1819 + 0.62517 * C66)) + 1.);
    const double C1821 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1822 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1823 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1824 = xc_math::pow(0.03109 * (C1822 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1823 + 0.62517 * C66)) + 1.);
    const double C1825 = C58 * 0.03109 * (C1820 - C1821 / C1824) / (2. * C56);
    const double C1826 = 0.033774 * (1. - C58) * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C1827 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1828 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1829 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1827 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1828 + 0.49671 * C66)) + 1.);
    const double C1830 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1831 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1832 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1830 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1831 + 0.62517 * C66)) + 1.);
    const double C1833 = C58 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C1832 * 2. * C56);
    const double C1834 = C1826 / (2 * C1829 * 3.4198418683227306 * C56) - C1833;
    const double C1835 = (C1811 * C121 + C46 * (C1818 - C1825) * C134) + C46 * C1834 * C131;
    const double C1836 = 0.033774 * (1. - C58) * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C1837 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1838 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1839 = xc_math::pow(0.033774 * (C1837 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1838 + 0.49671 * C66)) + 1.);
    const double C1840 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1841 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1842 = xc_math::pow(0.03109 * (C1840 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1841 + 0.62517 * C66)) + 1.);
    const double C1843 = C58 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C1842 * 2. * C56);
    const double C1844 = C46 * (C1836 / (C1839 * 3.4198418683227306 * C56) - C1843);
    const double C1845 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1846 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C1845 + 0.49671 * C66)) + 1.);
    const double C1847 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1848 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C1847 + 0.62517 * C66)) + 1.);
    const double C1849 =
        -0.033774 * C1846 / (3.4198418683227306 * C56) + (C84 - 0.03109 * C1848) / (2. * C56);
    const double C1850 =
        ((C1835 + C1844 * C135) + C46 * C1849 * C128) + C152 * C46 * C58 / (2. * C56);
    const double C1851 = ((C1571 * C134 + C1692 * C131) + C1805 * C135) + C1850 * C143;
    const double C1852 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1853 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C1852 + 0.49671 * C66)) + 1.);
    const double C1854 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1855 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C1854 + 0.62517 * C66)) + 1.);
    const double C1856 = -0.033774 * C1853 * C75 / (3.4198418683227306 * C56) +
                         (C84 - 0.03109 * C1855) * C75 / (2. * C56);
    const double C1857 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1858 = 0.11125 * xc_math::log(1. / (0.033774 * (C1857 + 0.49671 * C66)) + 1.);
    const double C1859 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1860 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1861 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1862 = xc_math::pow(0.033774 * (C1860 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1861 + 0.49671 * C66)) + 1.);
    const double C1863 = -0.033774 * (C1858 - C1859 / C1862) * C75 / (3.4198418683227306 * C56);
    const double C1864 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1865 = 0.20548 * xc_math::log(1. / (0.03109 * (C1864 + 0.62517 * C66)) + 1.);
    const double C1866 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1867 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1868 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1869 = xc_math::pow(0.03109 * (C1867 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1868 + 0.62517 * C66)) + 1.);
    const double C1870 = 0.03109 * (C1865 - C1866 / C1869) * C75 / (2. * C56);
    const double C1871 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1872 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1873 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1871 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1872 + 0.49671 * C66)) + 1.);
    const double C1874 = -0.033774 * C75 * -0.02972990124 * (0.11125 * C65 + 1.) /
                         (2 * C1873 * 3.4198418683227306 * C56);
    const double C1875 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1876 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1877 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1875 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1876 + 0.62517 * C66)) + 1.);
    const double C1878 = C75 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C1877 * 2. * C56);
    const double C1879 =
        (C1856 * C121 + C46 * (C1863 - C1870) * C134) + C46 * (C1874 - C1878) * C131;
    const double C1880 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1881 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1882 = xc_math::pow(0.033774 * (C1880 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1881 + 0.49671 * C66)) + 1.);
    const double C1883 = -0.033774 * C75 * -0.01677588354 * (0.11125 * C65 + 1.) /
                         (C1882 * 3.4198418683227306 * C56);
    const double C1884 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1885 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1886 = xc_math::pow(0.03109 * (C1884 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1885 + 0.62517 * C66)) + 1.);
    const double C1887 = C75 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C1886 * 2. * C56);
    const double C1888 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1889 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C1888 + 0.49671 * C66)) + 1.);
    const double C1890 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1891 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C1890 + 0.62517 * C66)) + 1.);
    const double C1892 =
        -0.033774 * C1889 / (3.4198418683227306 * C56) + (C84 - 0.03109 * C1891) / (2. * C56);
    const double C1893 = (C1879 + C46 * (C1883 - C1887) * C135) + C46 * C1892 * C143;
    const double C1894 = C1851 + (C1893 + C152 * C46 * C75 / (2. * C56)) * C128;
    const double C1895 = (C58 * C75 / (2. * C56) - 1) * C121 + C143 * C46 * C58 / (2. * C56);
    const double C1896 = C1894 + (C1895 + C128 * C46 * C75 / (2. * C56)) * C152;
    const double C1897 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1898 = 0.11125 * xc_math::log(1. / (0.033774 * (C1897 + 0.49671 * C66)) + 1.);
    const double C1899 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1900 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1901 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1902 = xc_math::pow(0.033774 * (C1900 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1901 + 0.49671 * C66)) + 1.);
    const double C1903 = 0.033774 * (C1898 - C1899 / C1902) * C75 * (1. - C58);
    const double C1904 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1905 = 0.20548 * xc_math::log(1. / (0.03109 * (C1904 + 0.62517 * C66)) + 1.);
    const double C1906 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1907 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1908 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1909 = xc_math::pow(0.03109 * (C1907 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1908 + 0.62517 * C66)) + 1.);
    const double C1910 = C58 * 0.03109 * (C1905 - C1906 / C1909) * C75 / (2. * C56);
    const double C1911 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C1912 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1913 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1914 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1912 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1913 + 0.49671 * C66)) + 1.);
    const double C1915 = 0.033774 * C1911 / (2 * C1914 * 3.4198418683227306 * C56);
    const double C1916 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1917 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1918 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1916 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1917 + 0.62517 * C66)) + 1.);
    const double C1919 =
        C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C1918 * 2. * C56);
    const double C1920 =
        (C1903 / (3.4198418683227306 * C56) - C1910) * C134 + (C1915 - C1919) * C131;
    const double C1921 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C1922 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1923 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1924 = xc_math::pow(0.033774 * (C1922 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1923 + 0.49671 * C66)) + 1.);
    const double C1925 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1926 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1927 = xc_math::pow(0.03109 * (C1925 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1926 + 0.62517 * C66)) + 1.);
    const double C1928 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C1927 * 2. * C56);
    const double C1929 = 0.033774 * C1921 / (C1924 * 3.4198418683227306 * C56) - C1928;
    const double C1930 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1931 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C1930 + 0.49671 * C66)) + 1.);
    const double C1932 = 0.033774 * C1931 * (1. - C58) / (3.4198418683227306 * C56);
    const double C1933 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1934 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C1933 + 0.62517 * C66)) + 1.);
    const double C1935 = C1932 + C58 * (C84 - 0.03109 * C1934) / (2. * C56);
    const double C1936 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1937 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C1936 + 0.49671 * C66)) + 1.);
    const double C1938 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1939 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C1938 + 0.62517 * C66)) + 1.);
    const double C1940 = -0.033774 * C1937 * C75 / (3.4198418683227306 * C56) +
                         (C84 - 0.03109 * C1939) * C75 / (2. * C56);
    const double C1941 = (((C1920 + C1929 * C135) + C1935 * C143) + C1940 * C128) +
                         (C58 * C75 / (2. * C56) - 1) * C152;
    const double C1942 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1943 = 0.11125 * xc_math::log(1. / (0.033774 * (C1942 + 0.49671 * C66)) + 1.);
    const double C1944 =
        (0.11125 * C65 + 1.) * 0.033774 * (10.357 / (2 * xc_math::sqrt(C65)) + 3.6231);
    const double C1945 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1946 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1947 = xc_math::pow(0.033774 * (C1945 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1946 + 0.49671 * C66)) + 1.);
    const double C1948 = 0.033774 * (C1943 - C1944 / C1947) * C75 * (1. - C58);
    const double C1949 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1950 = 0.20548 * xc_math::log(1. / (0.03109 * (C1949 + 0.62517 * C66)) + 1.);
    const double C1951 =
        (0.20548 * C65 + 1.) * 0.03109 * (0.141189e2 / (2 * xc_math::sqrt(C65)) + 6.1977);
    const double C1952 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1953 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1954 = xc_math::pow(0.03109 * (C1952 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1953 + 0.62517 * C66)) + 1.);
    const double C1955 = C58 * 0.03109 * (C1950 - C1951 / C1954) * C75 / (2. * C56);
    const double C1956 = C46 * (C1948 / (3.4198418683227306 * C56) - C1955) * C1386;
    const double C1957 = (1. - C58) * C75 * -0.02972990124 * (0.11125 * C65 + 1.);
    const double C1958 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1959 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1960 = xc_math::sqrt(C61) * xc_math::pow(0.033774 * (C1958 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1959 + 0.49671 * C66)) + 1.);
    const double C1961 = 0.033774 * C1957 / (2 * C1960 * 3.4198418683227306 * C56);
    const double C1962 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1963 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1964 = xc_math::sqrt(C61) * xc_math::pow(0.03109 * (C1962 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1963 + 0.62517 * C66)) + 1.);
    const double C1965 =
        C58 * C75 * -0.00325372886222 * (0.20548 * C65 + 1.) / (2 * C1964 * 2. * C56);
    const double C1966 = ((C1896 + C1941 * C121) + C1956) + C46 * (C1961 - C1965) * C1383;
    const double C1967 = (1. - C58) * C75 * -0.01677588354 * (0.11125 * C65 + 1.);
    const double C1968 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1969 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1970 = xc_math::pow(0.033774 * (C1968 + 0.49671 * C66), 2) *
                         (1. / (0.033774 * (C1969 + 0.49671 * C66)) + 1.);
    const double C1971 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1972 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1973 = xc_math::pow(0.03109 * (C1971 + 0.62517 * C66), 2) *
                         (1. / (0.03109 * (C1972 + 0.62517 * C66)) + 1.);
    const double C1974 = C58 * C75 * -0.000604281882477 * (0.20548 * C65 + 1.) / (C1973 * 2. * C56);
    const double C1975 = 0.033774 * C1967 / (C1970 * 3.4198418683227306 * C56) - C1974;
    const double C1976 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1977 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C1976 + 0.49671 * C66)) + 1.);
    const double C1978 = 0.033774 * C1977 * (1. - C58) / (3.4198418683227306 * C56);
    const double C1979 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1980 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C1979 + 0.62517 * C66)) + 1.);
    const double C1981 = C1978 + C58 * (C84 - 0.03109 * C1980) / (2. * C56);
    const double C1982 =
        (10.357 * xc_math::sqrt(C65) + 3.6231 * C65) + 0.88026 * xc_math::sqrt(C61);
    const double C1983 =
        (0.11125 * C65 + 1.) * xc_math::log(1. / (0.033774 * (C1982 + 0.49671 * C66)) + 1.);
    const double C1984 =
        (14.1189 * xc_math::sqrt(C65) + 6.1977 * C65) + 3.3662 * xc_math::sqrt(C61);
    const double C1985 =
        (0.20548 * C65 + 1.) * xc_math::log(1. / (0.03109 * (C1984 + 0.62517 * C66)) + 1.);
    const double C1986 = -0.033774 * C1983 * C75 / (3.4198418683227306 * C56) +
                         (C84 - 0.03109 * C1985) * C75 / (2. * C56);
    const double C1987 =
        ((C1966 + C46 * C1975 * C1387) + C46 * C1981 * C1395) + C46 * C1986 * C1380;
    const double C1988 = C46 * (C58 * C75 / (2. * C56) - 1) * C1404;
    matrix.upper[2] = C1987 + C1988;
}

} // namespace excgrid::device::kernels
