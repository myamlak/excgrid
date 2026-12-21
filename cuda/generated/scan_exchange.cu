
// excgrid codegen source: the SCAN meta-GGA exchange.
// Sun, Ruzsinszky and Perdew, Phys. Rev. Lett. 115, 036402 (2015).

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

struct ExHelper2 {
    double v, d1, d2;
};

EXCGRID_HD inline ExHelper2 ScanFxAlphaX(double hA) noexcept {
    if (!(0.9924600310801044 < hA))
    {
        return {xc_math::exp(-0.667 * hA / (1. - hA)),
                -xc_math::exp(-0.667 * hA / (1. - hA)) * (0.667 * (1. - hA) - -0.667 * hA) /
                    xc_math::pow(1. - hA, 2),
                (xc_math::pow(1. - hA, 2) * xc_math::exp(-0.667 * hA / (1. - hA)) *
                     xc_math::pow(0.667 * (1. - hA) - -0.667 * hA, 2) / xc_math::pow(1. - hA, 2) +
                 xc_math::exp(-0.667 * hA / (1. - hA)) * (0.667 * (1. - hA) - -0.667 * hA) * -2 *
                     (1. - hA)) /
                    xc_math::pow(1. - hA, 4)};
    }
    if (hA < 1.0091316575011325)
    {
        return {0., 0, 0};
    }
    return {-1.24 * xc_math::exp(0.8 / (1. - hA)),
            -0.992 * xc_math::exp(0.8 / (1. - hA)) / xc_math::pow(1. - hA, 2),
            -(xc_math::pow(1. - hA, 2) * 0.7936 * xc_math::exp(0.8 / (1. - hA)) /
                  xc_math::pow(1. - hA, 2) -
              0.992 * xc_math::exp(0.8 / (1. - hA)) * -2 * (1. - hA)) /
                xc_math::pow(1. - hA, 4)};
}

EXCGRID_HD inline double ScanFxAlphaXValue(double hA) noexcept {
    return ScanFxAlphaX(hA).v;
}

EXCGRID_HD inline double ScanFxAlphaXD1(double hA) noexcept {
    return ScanFxAlphaX(hA).d1;
}

EXCGRID_HD inline double ScanFxAlphaXD2(double hA) noexcept {
    return ScanFxAlphaX(hA).d2;
}

EXCGRID_HD inline ExHelper2 ScanGx(double hA) noexcept {
    if (!(0.6124980463393032e-5 < hA))
    {
        return {1., 0, 0};
    }
    return {1. - xc_math::exp(-4.9479 * xc_math::pow(hA, -1. / 4.)),
            xc_math::exp(-4.9479 * xc_math::pow(hA, -1. / 4.)) * -4.9479 *
                xc_math::pow(hA, -5. / 4.) / 4.,
            (xc_math::exp(-4.9479 * xc_math::pow(hA, -1. / 4.)) * 0.247395e2 *
                 xc_math::pow(hA, -9. / 4.) / 4. -
             -4.9479 * xc_math::pow(hA, -5. / 4.) *
                 xc_math::exp(-4.9479 * xc_math::pow(hA, -1. / 4.)) * -4.9479 *
                 xc_math::pow(hA, -5. / 4.) / 4.) /
                4.};
}

EXCGRID_HD inline double ScanGxValue(double hA) noexcept {
    return ScanGx(hA).v;
}

EXCGRID_HD inline double ScanGxD1(double hA) noexcept {
    return ScanGx(hA).d1;
}

EXCGRID_HD inline double ScanGxD2(double hA) noexcept {
    return ScanGx(hA).d2;
}

EXCGRID_HD XcKernelValue ScanExchange(double rhoA,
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

    const double C2014 = 10. * sigmaAa;
    const double C2015 = 10. * sigmaBb;
    const double C2016 = 511. * sigmaAa;
    const double C2017 = 511. * sigmaBb;
    const double C2018 = 0.8163491822872593e15 * sigmaAa;
    const double C2019 = 0.8163491822872593e15 * sigmaBb;
    const double C2020 = rhoA + 1e-16;
    const double C2021 = rhoB + 1e-16;
    const double C2022 = 2. / 3.;
    const double C2023 = 4. / 3.;
    const double C2024 = 5. / 3.;
    const double C2025 = 8. / 3.;
    const double C2026 = xc_math::pow(Pi, 2);
    const double C2027 = 6. * C2026;
    const double C2028 = 8. * C2020;
    const double C2029 = 8. * C2021;
    const double C2030 = xc_math::pow(C2020, C2024);
    const double C2031 = xc_math::pow(C2020, C2025);
    const double C2032 = xc_math::pow(C2021, C2024);
    const double C2033 = xc_math::pow(C2021, C2025);
    const double C2034 = sigmaAa / C2028;
    const double C2035 = sigmaBb / C2029;
    const double C2036 = xc_math::pow(C2027, C2022);
    const double C2037 = 3. * C2036;
    const double C2038 = C2036 * C2031;
    const double C2039 = C2036 * C2033;
    const double C2040 = tauA - C2034;
    const double C2041 = tauB - C2035;
    const double C2042 = 4. * C2038;
    const double C2043 = 4. * C2039;
    const double C2044 = 10. * C2040;
    const double C2045 = 10. * C2041;
    const double C2046 = C2030 * C2037;
    const double C2047 = C2032 * C2037;
    const double C2048 = C2042 + 1e-16;
    const double C2049 = C2043 + 1e-16;
    const double C2050 = C2044 / C2046;
    const double C2051 = C2045 / C2047;
    const double C2052 = 81. * C2048;
    const double C2053 = 81. * C2049;
    const double C2054 = 0.3262422412870534e4 * C2048;
    const double C2055 = 0.3262422412870534e4 * C2049;
    const double C2056 = 0.82723959913725e15 * C2048;
    const double C2057 = 0.82723959913725e15 * C2049;
    const double C2058 = 1. - C2050;
    const double C2059 = 1. - C2051;
    const double C2060 = sigmaAa / C2048;
    const double C2061 = sigmaBb / C2049;
    const double C2062 = C2014 / C2052;
    const double C2063 = C2015 / C2053;
    const double C2064 = C2016 / C2054;
    const double C2065 = C2017 / C2055;
    const double C2066 = C2018 / C2056;
    const double C2067 = C2019 / C2057;
    const double C2068 = xc_math::pow(C2058, 2);
    const double C2069 = xc_math::pow(C2059, 2);
    const double C2070 = xc_math::pow(C2060, 2);
    const double C2071 = xc_math::pow(C2061, 2);
    const double C2072 = 0.5 * C2068;
    const double C2073 = 0.5 * C2069;
    const double C2074 = 0.1007838496650937e14 * C2070;
    const double C2075 = 0.1007838496650937e14 * C2071;
    const double C2076 = -C2066;
    const double C2077 = -C2067;
    const double C2078 = -C2072;
    const double C2079 = -C2073;
    const double C2080 = xc_math::exp(C2076);
    const double C2081 = xc_math::exp(C2077);
    const double C2082 = C2080 * C2074;
    const double C2083 = C2081 * C2075;
    const double C2084 = xc_math::exp(C2078);
    const double C2085 = xc_math::exp(C2079);
    const double C2086 = C2058 * C2084;
    const double C2087 = C2059 * C2085;
    const double C2088 = C2082 / 0.82723959913725e14;
    const double C2089 = C2083 / 0.82723959913725e14;
    const double C2090 = 0.12083045973594572 * C2086;
    const double C2091 = 0.12083045973594572 * C2087;
    const double C2092 = C2062 + C2088;
    const double C2093 = C2063 + C2089;
    const double C2094 = C2064 + C2090;
    const double C2095 = C2065 + C2091;
    const double C2096 = xc_math::pow(C2094, 2);
    const double C2097 = xc_math::pow(C2095, 2);
    const double C2098 = C2092 + C2096;
    const double C2099 = C2093 + C2097;
    const double C2100 = 0.065 * C2098;
    const double C2101 = 0.065 * C2099;
    const double C2102 = C2098 + 0.065;
    const double C2103 = C2099 + 0.065;
    const double C2104 = C2100 / C2102;
    const double C2105 = C2101 / C2103;

    result.exc =
        -0.9305257363491 * (xc_math::pow(rhoA, C2023) *
                                ((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) *
                                ScanGxValue(C2060) +
                            xc_math::pow(rhoB, C2023) *
                                ((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) *
                                ScanGxValue(C2061));

    const double C2107 = 1;
    const double C2108 = 8. * C2107;
    const double C2109 = C2024 * xc_math::pow(C2020, C2024 - 1) * C2107;
    const double C2110 = C2025 * xc_math::pow(C2020, C2025 - 1) * C2107;
    const double C2111 = (-C2108 * sigmaAa) / xc_math::pow(C2028, 2);
    const double C2112 = C2036 * C2110;
    const double C2113 = -C2111;
    const double C2114 = 4. * C2112;
    const double C2115 = 10. * C2113;
    const double C2116 = C2037 * C2109;
    const double C2117 = C2114;
    const double C2118 = C2115 / C2046 - C2116 * C2044 / xc_math::pow(C2046, 2);
    const double C2119 = 81. * C2117;
    const double C2120 = 0.3262422412870534e4 * C2117;
    const double C2121 = 0.82723959913725e15 * C2117;
    const double C2122 = -C2118;
    const double C2123 = (-C2117 * sigmaAa) / xc_math::pow(C2048, 2);
    const double C2124 = (-C2119 * C2014) / xc_math::pow(C2052, 2);
    const double C2125 = (-C2120 * C2016) / xc_math::pow(C2054, 2);
    const double C2126 = (-C2121 * C2018) / xc_math::pow(C2056, 2);
    const double C2127 = 2 * C2058 * C2122;
    const double C2128 = 2 * C2060 * C2123;
    const double C2129 = 0.5 * C2127;
    const double C2130 = 0.1007838496650937e14 * C2128;
    const double C2131 = -C2126;
    const double C2132 = -C2129;
    const double C2133 = xc_math::exp(C2076) * C2131;
    const double C2134 = C2074 * C2133 + C2080 * C2130;
    const double C2135 = xc_math::exp(C2078) * C2132;
    const double C2136 = C2084 * C2122 + C2058 * C2135;
    const double C2137 = C2134 / 0.82723959913725e14;
    const double C2138 = 0.1208304597359457 * C2136;
    const double C2139 = C2124 + C2137;
    const double C2140 = C2125 + C2138;
    const double C2141 = 2 * C2094 * C2140;
    const double C2142 = C2139 + C2141;
    const double C2143 = 0.065 * C2142;
    const double C2144 = C2142;
    const double C2145 = C2143 / C2102 - C2144 * C2100 / xc_math::pow(C2102, 2);

    result.vrhoA =
        -(0.9305257363491 *
              (xc_math::pow(rhoA, C2023) *
                   (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) *
                        ScanGxD1(C2060) +
                    0 * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
               xc_math::pow(rhoB, C2023) *
                   (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                    0 * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061))) *
              C2123 +
          (0.9305257363491 *
               (xc_math::pow(rhoA, C2023) *
                    (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                     ScanFxAlphaXD1(C2050) * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
                xc_math::pow(rhoB, C2023) *
                    (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                     0 * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061))) *
               C2118 +
           (0.9305257363491 *
                (xc_math::pow(rhoA, C2023) *
                     (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                      ((0 * (1.174 - (C2104 + 1.)) - ScanFxAlphaXValue(C2050)) + 1) *
                          ScanGxValue(C2060)) +
                 xc_math::pow(rhoB, C2023) *
                     (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                      0 * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061))) *
                C2145 +
            0.9305257363491 *
                ((xc_math::pow(rhoA, C2023) *
                      (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                       0 * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
                  C2023 * xc_math::pow(rhoA, C2023 - 1) *
                      ((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) *
                      ScanGxValue(C2060)) +
                 xc_math::pow(rhoB, C2023) *
                     (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                      0 * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061))))));

    const double C2157 = 1;
    const double C2158 = 8. * C2157;
    const double C2159 = C2024 * xc_math::pow(C2021, C2024 - 1) * C2157;
    const double C2160 = C2025 * xc_math::pow(C2021, C2025 - 1) * C2157;
    const double C2161 = (-C2158 * sigmaBb) / xc_math::pow(C2029, 2);
    const double C2162 = C2036 * C2160;
    const double C2163 = -C2161;
    const double C2164 = 4. * C2162;
    const double C2165 = 10. * C2163;
    const double C2166 = C2037 * C2159;
    const double C2167 = C2164;
    const double C2168 = C2165 / C2047 - C2166 * C2045 / xc_math::pow(C2047, 2);
    const double C2169 = 81. * C2167;
    const double C2170 = 0.3262422412870534e4 * C2167;
    const double C2171 = 0.82723959913725e15 * C2167;
    const double C2172 = -C2168;
    const double C2173 = (-C2167 * sigmaBb) / xc_math::pow(C2049, 2);
    const double C2174 = (-C2169 * C2015) / xc_math::pow(C2053, 2);
    const double C2175 = (-C2170 * C2017) / xc_math::pow(C2055, 2);
    const double C2176 = (-C2171 * C2019) / xc_math::pow(C2057, 2);
    const double C2177 = 2 * C2059 * C2172;
    const double C2178 = 2 * C2061 * C2173;
    const double C2179 = 0.5 * C2177;
    const double C2180 = 0.1007838496650937e14 * C2178;
    const double C2181 = -C2176;
    const double C2182 = -C2179;
    const double C2183 = xc_math::exp(C2077) * C2181;
    const double C2184 = C2075 * C2183 + C2081 * C2180;
    const double C2185 = xc_math::exp(C2079) * C2182;
    const double C2186 = C2085 * C2172 + C2059 * C2185;
    const double C2187 = C2184 / 0.82723959913725e14;
    const double C2188 = 0.1208304597359457 * C2186;
    const double C2189 = C2174 + C2187;
    const double C2190 = C2175 + C2188;
    const double C2191 = 2 * C2095 * C2190;
    const double C2192 = C2189 + C2191;
    const double C2193 = 0.065 * C2192;
    const double C2194 = C2192;
    const double C2195 = C2193 / C2103 - C2194 * C2101 / xc_math::pow(C2103, 2);

    result.vrhoB =
        -(0.9305257363491 *
              (xc_math::pow(rhoA, C2023) *
                   (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                    0 * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
               xc_math::pow(rhoB, C2023) *
                   (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) *
                        ScanGxD1(C2061) +
                    0 * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061))) *
              C2173 +
          (0.9305257363491 *
               (xc_math::pow(rhoA, C2023) *
                    (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                     0 * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
                xc_math::pow(rhoB, C2023) *
                    (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                     ScanFxAlphaXD1(C2051) * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061))) *
               C2168 +
           (0.9305257363491 *
                (xc_math::pow(rhoA, C2023) *
                     (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                      0 * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
                 xc_math::pow(rhoB, C2023) *
                     (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                      ((0 * (1.174 - (C2105 + 1.)) - ScanFxAlphaXValue(C2051)) + 1) *
                          ScanGxValue(C2061))) *
                C2195 +
            0.9305257363491 *
                (xc_math::pow(rhoA, C2023) *
                     (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                      0 * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
                 (xc_math::pow(rhoB, C2023) *
                      (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                       0 * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061)) +
                  C2023 * xc_math::pow(rhoB, C2023 - 1) *
                      ((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) *
                      ScanGxValue(C2061))))));

    const double C2207 = 10.;
    const double C2208 = 511.;
    const double C2209 = 0.8163491822872593e15;
    const double C2210 = 1 / C2028;
    const double C2211 = -C2210;
    const double C2212 = 10. * C2211;
    const double C2213 = C2212 / C2046;
    const double C2214 = -C2213;
    const double C2215 = 1 / C2048;
    const double C2216 = C2207 / C2052;
    const double C2217 = C2208 / C2054;
    const double C2218 = C2209 / C2056;
    const double C2219 = 2 * C2058 * C2214;
    const double C2220 = 2 * C2060 * C2215;
    const double C2221 = 0.5 * C2219;
    const double C2222 = 0.1007838496650937e14 * C2220;
    const double C2223 = -C2218;
    const double C2224 = -C2221;
    const double C2225 = xc_math::exp(C2076) * C2223;
    const double C2226 = C2074 * C2225 + C2080 * C2222;
    const double C2227 = xc_math::exp(C2078) * C2224;
    const double C2228 = C2084 * C2214 + C2058 * C2227;
    const double C2229 = C2226 / 0.82723959913725e14;
    const double C2230 = 0.1208304597359457 * C2228;
    const double C2231 = C2216 + C2229;
    const double C2232 = C2217 + C2230;
    const double C2233 = 2 * C2094 * C2232;
    const double C2234 = C2231 + C2233;
    const double C2235 = 0.065 * C2234;
    const double C2236 = C2234;
    const double C2237 = C2235 / C2102 - C2236 * C2100 / xc_math::pow(C2102, 2);

    result.vsigmaAa =
        -(0.9305257363491 *
              (xc_math::pow(rhoA, C2023) *
                   (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) *
                        ScanGxD1(C2060) +
                    0 * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
               xc_math::pow(rhoB, C2023) *
                   (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                    0 * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061))) *
              C2215 +
          (0.9305257363491 *
               (xc_math::pow(rhoA, C2023) *
                    (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                     ScanFxAlphaXD1(C2050) * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
                xc_math::pow(rhoB, C2023) *
                    (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                     0 * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061))) *
               C2213 +
           (0.9305257363491 *
                (xc_math::pow(rhoA, C2023) *
                     (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                      ((0 * (1.174 - (C2104 + 1.)) - ScanFxAlphaXValue(C2050)) + 1) *
                          ScanGxValue(C2060)) +
                 xc_math::pow(rhoB, C2023) *
                     (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                      0 * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061))) *
                C2237 +
            0.9305257363491 *
                (xc_math::pow(rhoA, C2023) *
                     (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                      0 * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
                 xc_math::pow(rhoB, C2023) *
                     (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                      0 * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061))))));

    result.vsigmaAb = -0.9305257363491 *
                      (xc_math::pow(rhoA, C2023) *
                           (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                            0 * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
                       xc_math::pow(rhoB, C2023) *
                           (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                            0 * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061)));

    const double C2238 = 10.;
    const double C2239 = 511.;
    const double C2240 = 0.8163491822872593e15;
    const double C2241 = 1 / C2029;
    const double C2242 = -C2241;
    const double C2243 = 10. * C2242;
    const double C2244 = C2243 / C2047;
    const double C2245 = -C2244;
    const double C2246 = 1 / C2049;
    const double C2247 = C2238 / C2053;
    const double C2248 = C2239 / C2055;
    const double C2249 = C2240 / C2057;
    const double C2250 = 2 * C2059 * C2245;
    const double C2251 = 2 * C2061 * C2246;
    const double C2252 = 0.5 * C2250;
    const double C2253 = 0.1007838496650937e14 * C2251;
    const double C2254 = -C2249;
    const double C2255 = -C2252;
    const double C2256 = xc_math::exp(C2077) * C2254;
    const double C2257 = C2075 * C2256 + C2081 * C2253;
    const double C2258 = xc_math::exp(C2079) * C2255;
    const double C2259 = C2085 * C2245 + C2059 * C2258;
    const double C2260 = C2257 / 0.82723959913725e14;
    const double C2261 = 0.1208304597359457 * C2259;
    const double C2262 = C2247 + C2260;
    const double C2263 = C2248 + C2261;
    const double C2264 = 2 * C2095 * C2263;
    const double C2265 = C2262 + C2264;
    const double C2266 = 0.065 * C2265;
    const double C2267 = C2265;
    const double C2268 = C2266 / C2103 - C2267 * C2101 / xc_math::pow(C2103, 2);

    result.vsigmaBb =
        -(0.9305257363491 *
              (xc_math::pow(rhoA, C2023) *
                   (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                    0 * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
               xc_math::pow(rhoB, C2023) *
                   (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) *
                        ScanGxD1(C2061) +
                    0 * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061))) *
              C2246 +
          (0.9305257363491 *
               (xc_math::pow(rhoA, C2023) *
                    (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                     0 * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
                xc_math::pow(rhoB, C2023) *
                    (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                     ScanFxAlphaXD1(C2051) * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061))) *
               C2244 +
           (0.9305257363491 *
                (xc_math::pow(rhoA, C2023) *
                     (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                      0 * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
                 xc_math::pow(rhoB, C2023) *
                     (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                      ((0 * (1.174 - (C2105 + 1.)) - ScanFxAlphaXValue(C2051)) + 1) *
                          ScanGxValue(C2061))) *
                C2268 +
            0.9305257363491 *
                (xc_math::pow(rhoA, C2023) *
                     (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                      0 * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
                 xc_math::pow(rhoB, C2023) *
                     (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                      0 * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061))))));

    const double C2269 = 1;
    const double C2270 = 10. * C2269;
    const double C2271 = C2270 / C2046;
    const double C2272 = -C2271;
    const double C2273 = 2 * C2058 * C2272;
    const double C2274 = 0.5 * C2273;
    const double C2275 = -C2274;
    const double C2276 = xc_math::exp(C2078) * C2275;
    const double C2277 = C2084 * C2272 + C2058 * C2276;
    const double C2278 = 0.1208304597359457 * C2277;
    const double C2279 = C2278;
    const double C2280 = 2 * C2094 * C2279;
    const double C2281 = C2280;
    const double C2282 = 0.065 * C2281;
    const double C2283 = C2281;
    const double C2284 = C2282 / C2102 - C2283 * C2100 / xc_math::pow(C2102, 2);

    result.vtauA =
        -(0.9305257363491 *
              (xc_math::pow(rhoA, C2023) *
                   (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                    ScanFxAlphaXD1(C2050) * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
               xc_math::pow(rhoB, C2023) *
                   (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                    0 * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061))) *
              C2271 +
          (0.9305257363491 *
               (xc_math::pow(rhoA, C2023) *
                    (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                     ((0 * (1.174 - (C2104 + 1.)) - ScanFxAlphaXValue(C2050)) + 1) *
                         ScanGxValue(C2060)) +
                xc_math::pow(rhoB, C2023) *
                    (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                     0 * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061))) *
               C2284 +
           0.9305257363491 *
               (xc_math::pow(rhoA, C2023) *
                    (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                     0 * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
                xc_math::pow(rhoB, C2023) *
                    (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                     0 * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061)))));

    const double C2285 = 1;
    const double C2286 = 10. * C2285;
    const double C2287 = C2286 / C2047;
    const double C2288 = -C2287;
    const double C2289 = 2 * C2059 * C2288;
    const double C2290 = 0.5 * C2289;
    const double C2291 = -C2290;
    const double C2292 = xc_math::exp(C2079) * C2291;
    const double C2293 = C2085 * C2288 + C2059 * C2292;
    const double C2294 = 0.1208304597359457 * C2293;
    const double C2295 = C2294;
    const double C2296 = 2 * C2095 * C2295;
    const double C2297 = C2296;
    const double C2298 = 0.065 * C2297;
    const double C2299 = C2297;
    const double C2300 = C2298 / C2103 - C2299 * C2101 / xc_math::pow(C2103, 2);

    result.vtauB =
        -(0.9305257363491 *
              (xc_math::pow(rhoA, C2023) *
                   (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                    0 * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
               xc_math::pow(rhoB, C2023) *
                   (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                    ScanFxAlphaXD1(C2051) * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061))) *
              C2287 +
          (0.9305257363491 *
               (xc_math::pow(rhoA, C2023) *
                    (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                     0 * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
                xc_math::pow(rhoB, C2023) *
                    (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                     ((0 * (1.174 - (C2105 + 1.)) - ScanFxAlphaXValue(C2051)) + 1) *
                         ScanGxValue(C2061))) *
               C2300 +
           0.9305257363491 *
               (xc_math::pow(rhoA, C2023) *
                    (((C2104 + ScanFxAlphaXValue(C2050) * (1.174 - (C2104 + 1.))) + 1.) * 0 +
                     0 * (1.174 - (C2104 + 1.)) * ScanGxValue(C2060)) +
                xc_math::pow(rhoB, C2023) *
                    (((C2105 + ScanFxAlphaXValue(C2051) * (1.174 - (C2105 + 1.))) + 1.) * 0 +
                     0 * (1.174 - (C2105 + 1.)) * ScanGxValue(C2061)))));

    return result;
}

EXCGRID_HD void ScanExchangeSecondDerivatives(double rhoA,
                                              double rhoB,
                                              double sigmaAa,
                                              double sigmaAb,
                                              double sigmaBb,
                                              double tauA,
                                              double tauB,
                                              double (&upper)[28]) {
    (void)sigmaAb;

    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;

    if (rhoA + rhoB < 2. * std::numeric_limits<double>::epsilon())
    {
        return;
    }

    const double C684 = 10. * sigmaAa;
    const double C685 = 10. * sigmaBb;
    const double C686 = 511. * sigmaAa;
    const double C687 = 511. * sigmaBb;
    const double C688 = 0.8163491822872593e15 * sigmaAa;
    const double C689 = 0.8163491822872593e15 * sigmaBb;
    const double C690 = rhoA + 1e-16;
    const double C691 = rhoB + 1e-16;
    const double C692 = 2. / 3.;
    const double C693 = 4. / 3.;
    const double C694 = 5. / 3.;
    const double C695 = 8. / 3.;
    const double C696 = xc_math::pow(Pi, 2);
    const double C697 = 6. * C696;
    const double C698 = 8. * C690;
    const double C699 = 8. * C691;
    const double C700 = xc_math::pow(C690, C694);
    const double C701 = xc_math::pow(C690, C695);
    const double C702 = xc_math::pow(C691, C694);
    const double C703 = xc_math::pow(C691, C695);
    const double C704 = sigmaAa / C698;
    const double C705 = sigmaBb / C699;
    const double C706 = xc_math::pow(C697, C692);
    const double C707 = 3. * C706;
    const double C708 = C706 * C701;
    const double C709 = C706 * C703;
    const double C710 = tauA - C704;
    const double C711 = tauB - C705;
    const double C712 = 4. * C708;
    const double C713 = 4. * C709;
    const double C714 = 10. * C710;
    const double C715 = 10. * C711;
    const double C716 = C700 * C707;
    const double C717 = C702 * C707;
    const double C718 = C712 + 1e-16;
    const double C719 = C713 + 1e-16;
    const double C720 = C714 / C716;
    const double C721 = C715 / C717;
    const double C722 = 81. * C718;
    const double C723 = 81. * C719;
    const double C724 = 0.3262422412870534e4 * C718;
    const double C725 = 0.3262422412870534e4 * C719;
    const double C726 = 0.82723959913725e15 * C718;
    const double C727 = 0.82723959913725e15 * C719;
    const double C728 = 1. - C720;
    const double C729 = 1. - C721;
    const double C730 = sigmaAa / C718;
    const double C731 = sigmaBb / C719;
    const double C732 = C684 / C722;
    const double C733 = C685 / C723;
    const double C734 = C686 / C724;
    const double C735 = C687 / C725;
    const double C736 = C688 / C726;
    const double C737 = C689 / C727;
    const double C738 = xc_math::pow(C728, 2);
    const double C739 = xc_math::pow(C729, 2);
    const double C740 = xc_math::pow(C730, 2);
    const double C741 = xc_math::pow(C731, 2);
    const double C742 = 0.5 * C738;
    const double C743 = 0.5 * C739;
    const double C744 = 0.1007838496650937e14 * C740;
    const double C745 = 0.1007838496650937e14 * C741;
    const double C746 = -C736;
    const double C747 = -C737;
    const double C748 = -C742;
    const double C749 = -C743;
    const double C750 = xc_math::exp(C746);
    const double C751 = xc_math::exp(C747);
    const double C752 = C750 * C744;
    const double C753 = C751 * C745;
    const double C754 = xc_math::exp(C748);
    const double C755 = xc_math::exp(C749);
    const double C756 = C728 * C754;
    const double C757 = C729 * C755;
    const double C758 = C752 / 0.82723959913725e14;
    const double C759 = C753 / 0.82723959913725e14;
    const double C760 = 0.12083045973594572 * C756;
    const double C761 = 0.12083045973594572 * C757;
    const double C762 = C732 + C758;
    const double C763 = C733 + C759;
    const double C764 = C734 + C760;
    const double C765 = C735 + C761;
    const double C766 = xc_math::pow(C764, 2);
    const double C767 = xc_math::pow(C765, 2);
    const double C768 = C762 + C766;
    const double C769 = C763 + C767;
    const double C770 = 0.065 * C768;
    const double C771 = 0.065 * C769;
    const double C772 = C768 + 0.065;
    const double C773 = C769 + 0.065;
    const double C774 = C770 / C772;
    const double C775 = C771 / C773;
    const double C780 = 1;
    const double C781 = 8. * C780;
    const double C782 = C694 * xc_math::pow(C690, C694 - 1) * C780;
    const double C783 = C695 * xc_math::pow(C690, C695 - 1) * C780;
    const double C784 = (-C781 * sigmaAa) / xc_math::pow(C698, 2);
    const double C785 = C706 * C783;
    const double C786 = -C784;
    const double C787 = 4. * C785;
    const double C788 = 10. * C786;
    const double C789 = C707 * C782;
    const double C790 = C787;
    const double C791 = C788 / C716 - C789 * C714 / xc_math::pow(C716, 2);
    const double C792 = 81. * C790;
    const double C793 = 0.3262422412870534e4 * C790;
    const double C794 = 0.82723959913725e15 * C790;
    const double C795 = -C791;
    const double C796 = (-C790 * sigmaAa) / xc_math::pow(C718, 2);
    const double C797 = (-C792 * C684) / xc_math::pow(C722, 2);
    const double C798 = (-C793 * C686) / xc_math::pow(C724, 2);
    const double C799 = (-C794 * C688) / xc_math::pow(C726, 2);
    const double C800 = 2 * C728 * C795;
    const double C801 = 2 * C730 * C796;
    const double C802 = 0.5 * C800;
    const double C803 = 0.1007838496650937e14 * C801;
    const double C804 = -C799;
    const double C805 = -C802;
    const double C806 = xc_math::exp(C746) * C804;
    const double C807 = C744 * C806 + C750 * C803;
    const double C808 = xc_math::exp(C748) * C805;
    const double C809 = C754 * C795 + C728 * C808;
    const double C810 = C807 / 0.82723959913725e14;
    const double C811 = 0.1208304597359457 * C809;
    const double C812 = C797 + C810;
    const double C813 = C798 + C811;
    const double C814 = 2 * C764 * C813;
    const double C815 = C812 + C814;
    const double C816 = 0.065 * C815;
    const double C817 = C815;
    const double C818 = C816 / C772 - C817 * C770 / xc_math::pow(C772, 2);
    const double C952 = C694 * (C694 - 1) * xc_math::pow(C690, C694 - 2) * xc_math::pow(C780, 2);
    const double C953 = C695 * (C695 - 1) * xc_math::pow(C690, C695 - 2) * xc_math::pow(C780, 2);
    const double C954 = C781 * C781 * sigmaAa * 2 * C698 / xc_math::pow(C698, 4);
    const double C955 = C706 * C953;
    const double C956 = -C954;
    const double C957 = 4. * C955;
    const double C958 = 10. * C956;
    const double C959 = C707 * C952;
    const double C960 = C957;
    const double C961 = ((C958 / C716 + ((-C788) / xc_math::pow(C716, 2) -
                                         (-C789 * C714 * 2 * C716) / xc_math::pow(C716, 4)) *
                                            C789) -
                         C959 * C714 / xc_math::pow(C716, 2)) -
                        C788 * C789 / xc_math::pow(C716, 2);
    const double C962 = 81. * C960;
    const double C963 = 0.3262422412870534e4 * C960;
    const double C964 = 0.82723959913725e15 * C960;
    const double C965 = -C961;
    const double C966 = C790 * C790 * sigmaAa * 2 * C718 / xc_math::pow(C718, 4) -
                        C960 * sigmaAa / xc_math::pow(C718, 2);
    const double C967 =
        C792 * C792 * C684 * 2 * C722 / xc_math::pow(C722, 4) - C962 * C684 / xc_math::pow(C722, 2);
    const double C968 =
        C793 * C793 * C686 * 2 * C724 / xc_math::pow(C724, 4) - C963 * C686 / xc_math::pow(C724, 2);
    const double C969 =
        C794 * C794 * C688 * 2 * C726 / xc_math::pow(C726, 4) - C964 * C688 / xc_math::pow(C726, 2);
    const double C970 = 2 * xc_math::pow(C795, 2) + 2 * C728 * C965;
    const double C971 = 2 * xc_math::pow(C796, 2) + 2 * C730 * C966;
    const double C972 = 0.5 * C970;
    const double C973 = 0.1007838496650937e14 * C971;
    const double C974 = -C969;
    const double C975 = -C972;
    const double C976 = xc_math::exp(C746) * xc_math::pow(C804, 2) + xc_math::exp(C746) * C974;
    const double C977 = ((C806 * C803 + C744 * C976) + C803 * C806) + C750 * C973;
    const double C978 = xc_math::exp(C748) * xc_math::pow(C805, 2) + xc_math::exp(C748) * C975;
    const double C979 = ((C795 * C808 + C754 * C965) + C808 * C795) + C728 * C978;
    const double C980 = C977 / 0.82723959913725e14;
    const double C981 = 0.1208304597359457 * C979;
    const double C982 = C967 + C980;
    const double C983 = C968 + C981;
    const double C984 = 2 * xc_math::pow(C813, 2) + 2 * C764 * C983;
    const double C985 = C982 + C984;
    const double C986 = 0.065 * C985;
    const double C987 = C985;
    const double C988 = ((C986 / C772 + ((-C816) / xc_math::pow(C772, 2) -
                                         (-C817 * C770 * 2 * C772) / xc_math::pow(C772, 4)) *
                                            C817) -
                         C987 * C770 / xc_math::pow(C772, 2)) -
                        C816 * C817 / xc_math::pow(C772, 2);
    const double C989 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                        0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C990 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                        0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C991 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxValue(C730);
    const double C992 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C991;
    const double C993 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                        0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C994 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C995 = xc_math::pow(rhoA, C693) * (C994 - 0 * ScanGxValue(C730)) * C818;
    const double C996 =
        0.9305257363491 *
        ((xc_math::pow(rhoA, C693) * C992 + xc_math::pow(rhoB, C693) * C993) + C995);
    const double C997 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                        0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C998 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C997;
    const double C999 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C990 * C791 + (C996 + C998);
    const double C1000 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C989 * C796 + C999) * C988;
    const double C1001 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1002 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1003 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1002;
    const double C1004 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1005 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1006 = (xc_math::pow(rhoA, C693) * C1003 + xc_math::pow(rhoB, C693) * C1004) +
                         xc_math::pow(rhoA, C693) * C1005 * C791;
    const double C1007 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1008 = xc_math::pow(rhoA, C693) * (C1007 - 0 * ScanGxValue(C730)) * C818;
    const double C1009 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1010 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1009;
    const double C1011 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1001 * C796 +
                         (0.9305257363491 * C1006 + (0.9305257363491 * C1008 + C1010));
    const double C1012 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * ScanGxD1(C730);
    const double C1013 =
        xc_math::pow(rhoA, C693) * (C1012 + 0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730));
    const double C1014 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1015 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1016 =
        (C1013 + xc_math::pow(rhoB, C693) * C1014) + xc_math::pow(rhoA, C693) * C1015 * C796;
    const double C1017 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1018 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1019 = xc_math::pow(rhoA, C693) * (C1018 - 0 * ScanGxValue(C730)) * C818;
    const double C1020 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1021 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1020;
    const double C1022 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1017 * C791 +
                         (0.9305257363491 * C1019 + C1021);
    const double C1023 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * ScanGxD2(C730);
    const double C1024 =
        xc_math::pow(rhoA, C693) * (C1023 + 0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730));
    const double C1025 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1026 =
        xc_math::pow(rhoA, C693) * (C1025 + 0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730));
    const double C1027 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxD1(C730);
    const double C1028 = xc_math::pow(rhoA, C693) * (C1027 - 0 * ScanGxValue(C730)) * C818;
    const double C1029 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * ScanGxD1(C730);
    const double C1030 = C693 * xc_math::pow(rhoA, C693 - 1) *
                         (C1029 + 0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730));
    const double C1031 =
        0.9305257363491 * C1026 * C791 + (0.9305257363491 * C1028 + 0.9305257363491 * C1030);
    const double C1032 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1033 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1032;
    const double C1034 = ScanFxAlphaXD2(C720) * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1035 =
        xc_math::pow(rhoA, C693) * (ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 + C1034);
    const double C1036 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1037 =
        xc_math::pow(rhoA, C693) * (C1036 - ScanFxAlphaXD1(C720) * ScanGxValue(C730));
    const double C1038 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1039 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1038;
    const double C1040 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1039;
    const double C1041 = 0.9305257363491 * C1035 * C791 + (0.9305257363491 * C1037 * C818 + C1040);
    const double C1042 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1033 * C796 + C1041) * C791;
    const double C1043 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxD1(C730);
    const double C1044 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1043;
    const double C1045 = (0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXD1(C720)) * ScanGxValue(C730);
    const double C1046 =
        xc_math::pow(rhoA, C693) * (ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 + C1045);
    const double C1047 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1048 = xc_math::pow(rhoA, C693) * (C1047 - 0 * ScanGxValue(C730)) * C818;
    const double C1049 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxValue(C730);
    const double C1050 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1049;
    const double C1051 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1050;
    const double C1052 = 0.9305257363491 * C1046 * C791 + (0.9305257363491 * C1048 + C1051);
    const double C1053 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1044 * C796 + C1052) * C818;
    const double C1054 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1055 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * ScanGxD1(C730);
    const double C1056 = C693 * xc_math::pow(rhoA, C693 - 1) *
                         (C1055 + 0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730));
    const double C1057 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1058 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1059 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1058;
    const double C1060 =
        xc_math::pow(rhoA, C693) * C1057 + C693 * xc_math::pow(rhoA, C693 - 1) * C1059;
    const double C1061 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1062 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxValue(C730);
    const double C1063 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1062;
    const double C1064 = xc_math::pow(rhoA, C693) * (C1061 - 0 * ScanGxValue(C730)) +
                         C693 * xc_math::pow(rhoA, C693 - 1) * C1063;
    const double C1065 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1066 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1067 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * ScanGxValue(C730);
    const double C1068 = C693 * (C693 - 1) * xc_math::pow(rhoA, C693 - 2) * C1067;
    const double C1069 = C693 * xc_math::pow(rhoA, C693 - 1) * C1065 +
                         (C693 * xc_math::pow(rhoA, C693 - 1) * C1066 + C1068);
    const double C1070 =
        0.9305257363491 * C1060 * C791 + (0.9305257363491 * C1064 * C818 + 0.9305257363491 * C1069);
    const double C1071 =
        0.9305257363491 * (xc_math::pow(rhoA, C693) * C1054 + C1056) * C796 + C1070;
    const double C1072 =
        (0.9305257363491 * C1024 * C796 + C1031) * C796 + (C1042 + (C1053 + C1071));
    const double C1073 = C1011 * C961 + ((0.9305257363491 * C1016 + C1022) * C966 + C1072);
    upper[0] = -(C1000 + C1073);

    const double C819 = 1;
    const double C820 = 8. * C819;
    const double C821 = C694 * xc_math::pow(C691, C694 - 1) * C819;
    const double C822 = C695 * xc_math::pow(C691, C695 - 1) * C819;
    const double C823 = (-C820 * sigmaBb) / xc_math::pow(C699, 2);
    const double C824 = C706 * C822;
    const double C825 = -C823;
    const double C826 = 4. * C824;
    const double C827 = 10. * C825;
    const double C828 = C707 * C821;
    const double C829 = C826;
    const double C830 = C827 / C717 - C828 * C715 / xc_math::pow(C717, 2);
    const double C831 = 81. * C829;
    const double C832 = 0.3262422412870534e4 * C829;
    const double C833 = 0.82723959913725e15 * C829;
    const double C834 = -C830;
    const double C835 = (-C829 * sigmaBb) / xc_math::pow(C719, 2);
    const double C836 = (-C831 * C685) / xc_math::pow(C723, 2);
    const double C837 = (-C832 * C687) / xc_math::pow(C725, 2);
    const double C838 = (-C833 * C689) / xc_math::pow(C727, 2);
    const double C839 = 2 * C729 * C834;
    const double C840 = 2 * C731 * C835;
    const double C841 = 0.5 * C839;
    const double C842 = 0.1007838496650937e14 * C840;
    const double C843 = -C838;
    const double C844 = -C841;
    const double C845 = xc_math::exp(C747) * C843;
    const double C846 = C745 * C845 + C751 * C842;
    const double C847 = xc_math::exp(C749) * C844;
    const double C848 = C755 * C834 + C729 * C847;
    const double C849 = C846 / 0.82723959913725e14;
    const double C850 = 0.1208304597359457 * C848;
    const double C851 = C836 + C849;
    const double C852 = C837 + C850;
    const double C853 = 2 * C765 * C852;
    const double C854 = C851 + C853;
    const double C855 = 0.065 * C854;
    const double C856 = C854;
    const double C857 = C855 / C773 - C856 * C771 / xc_math::pow(C773, 2);
    const double C1074 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1075 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1076 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1077 = xc_math::pow(rhoA, C693) * (C1076 - 0 * ScanGxValue(C730)) * C818;
    const double C1078 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1079 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1078;
    const double C1080 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1075 * C791 +
                         (0.9305257363491 * C1077 + C1079);
    const double C1081 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1074 * C796 + C1080) * C835;
    const double C1082 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1083 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1084 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1085 = xc_math::pow(rhoA, C693) * (C1084 - 0 * ScanGxValue(C730)) * C818;
    const double C1086 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1087 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1086;
    const double C1088 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1083 * C791 +
                         (0.9305257363491 * C1085 + C1087);
    const double C1089 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1082 * C796 + C1088) * C830;
    const double C1090 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1091 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1092 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1093 = xc_math::pow(rhoA, C693) * (C1092 - 0 * ScanGxValue(C730)) * C818;
    const double C1094 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1095 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1094;
    const double C1096 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1091 * C791 +
                         (0.9305257363491 * C1093 + C1095);
    const double C1097 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1090 * C796 + C1096) * C857;
    const double C1098 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1099 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1100 =
        xc_math::pow(rhoA, C693) * C1098 + C693 * xc_math::pow(rhoB, C693 - 1) * C1099;
    const double C1101 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1102 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1103 =
        xc_math::pow(rhoA, C693) * C1101 + C693 * xc_math::pow(rhoB, C693 - 1) * C1102;
    const double C1104 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1105 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1106 = xc_math::pow(rhoA, C693) * (C1104 - 0 * ScanGxValue(C730)) +
                         C693 * xc_math::pow(rhoB, C693 - 1) * C1105;
    const double C1107 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1108 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1109 =
        C693 * xc_math::pow(rhoA, C693 - 1) * C1107 + C693 * xc_math::pow(rhoB, C693 - 1) * C1108;
    const double C1110 =
        0.9305257363491 * C1103 * C791 + (0.9305257363491 * C1106 * C818 + 0.9305257363491 * C1109);
    const double C1111 = -(C1081 + (C1089 + (C1097 + (0.9305257363491 * C1100 * C796 + C1110))));
    upper[1] = C1111;

    const double C858 = 10.;
    const double C859 = 511.;
    const double C860 = 0.8163491822872593e15;
    const double C861 = 1 / C698;
    const double C862 = -C861;
    const double C863 = 10. * C862;
    const double C864 = C863 / C716;
    const double C865 = -C864;
    const double C866 = 1 / C718;
    const double C867 = C858 / C722;
    const double C868 = C859 / C724;
    const double C869 = C860 / C726;
    const double C870 = 2 * C728 * C865;
    const double C871 = 2 * C730 * C866;
    const double C872 = 0.5 * C870;
    const double C873 = 0.1007838496650937e14 * C871;
    const double C874 = -C869;
    const double C875 = -C872;
    const double C876 = xc_math::exp(C746) * C874;
    const double C877 = C744 * C876 + C750 * C873;
    const double C878 = xc_math::exp(C748) * C875;
    const double C879 = C754 * C865 + C728 * C878;
    const double C880 = C877 / 0.82723959913725e14;
    const double C881 = 0.1208304597359457 * C879;
    const double C882 = C867 + C880;
    const double C883 = C868 + C881;
    const double C884 = 2 * C764 * C883;
    const double C885 = C882 + C884;
    const double C886 = 0.065 * C885;
    const double C887 = C885;
    const double C888 = C886 / C772 - C887 * C770 / xc_math::pow(C772, 2);
    const double C1112 = (-C781) / xc_math::pow(C698, 2);
    const double C1113 = -C1112;
    const double C1114 = 10. * C1113;
    const double C1115 = C1114 / C716 - C789 * C863 / xc_math::pow(C716, 2);
    const double C1116 = -C1115;
    const double C1117 = (-C790) / xc_math::pow(C718, 2);
    const double C1118 = (-C792 * C858) / xc_math::pow(C722, 2);
    const double C1119 = (-C793 * C859) / xc_math::pow(C724, 2);
    const double C1120 = (-C794 * C860) / xc_math::pow(C726, 2);
    const double C1121 = 2 * C865 * C795 + 2 * C728 * C1116;
    const double C1122 = 2 * C866 * C796 + 2 * C730 * C1117;
    const double C1123 = 0.5 * C1121;
    const double C1124 = 0.1007838496650937e14 * C1122;
    const double C1125 = -C1120;
    const double C1126 = -C1123;
    const double C1127 = xc_math::exp(C746) * C874 * C804 + xc_math::exp(C746) * C1125;
    const double C1128 = ((C876 * C803 + C744 * C1127) + C873 * C806) + C750 * C1124;
    const double C1129 = xc_math::exp(C748) * C875 * C805 + xc_math::exp(C748) * C1126;
    const double C1130 = ((C865 * C808 + C754 * C1116) + C878 * C795) + C728 * C1129;
    const double C1131 = C1128 / 0.82723959913725e14;
    const double C1132 = 0.1208304597359457 * C1130;
    const double C1133 = C1118 + C1131;
    const double C1134 = C1119 + C1132;
    const double C1135 = 2 * C883 * C813 + 2 * C764 * C1134;
    const double C1136 = C1133 + C1135;
    const double C1137 = 0.065 * C1136;
    const double C1138 = C1136;
    const double C1139 = ((C1137 / C772 + ((-C886) / xc_math::pow(C772, 2) -
                                           (-C887 * C770 * 2 * C772) / xc_math::pow(C772, 4)) *
                                              C817) -
                          C1138 * C770 / xc_math::pow(C772, 2)) -
                         C816 * C887 / xc_math::pow(C772, 2);
    const double C1140 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1141 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1142 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxValue(C730);
    const double C1143 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1142;
    const double C1144 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1145 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1146 = xc_math::pow(rhoA, C693) * (C1145 - 0 * ScanGxValue(C730)) * C888;
    const double C1147 =
        0.9305257363491 *
        ((xc_math::pow(rhoA, C693) * C1143 + xc_math::pow(rhoB, C693) * C1144) + C1146);
    const double C1148 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1141 * C864 + (C1147 + 0.);
    const double C1149 =
        (0.9305257363491 * xc_math::pow(rhoA, C693) * C1140 * C866 + C1148) * C1139;
    const double C1150 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1151 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1152 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1151;
    const double C1153 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1154 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1155 = (xc_math::pow(rhoA, C693) * C1152 + xc_math::pow(rhoB, C693) * C1153) +
                         xc_math::pow(rhoA, C693) * C1154 * C864;
    const double C1156 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1157 = xc_math::pow(rhoA, C693) * (C1156 - 0 * ScanGxValue(C730)) * C888;
    const double C1158 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1150 * C866 +
                         (0.9305257363491 * C1155 + (0.9305257363491 * C1157 + 0.));
    const double C1159 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * ScanGxD1(C730);
    const double C1160 =
        xc_math::pow(rhoA, C693) * (C1159 + 0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730));
    const double C1161 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1162 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1163 =
        (C1160 + xc_math::pow(rhoB, C693) * C1161) + xc_math::pow(rhoA, C693) * C1162 * C866;
    const double C1164 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1165 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1166 = xc_math::pow(rhoA, C693) * (C1165 - 0 * ScanGxValue(C730)) * C888;
    const double C1167 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1164 * C864 + (0.9305257363491 * C1166 + 0.);
    const double C1168 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * ScanGxD2(C730);
    const double C1169 =
        xc_math::pow(rhoA, C693) * (C1168 + 0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730));
    const double C1170 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1171 =
        xc_math::pow(rhoA, C693) * (C1170 + 0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730));
    const double C1172 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxD1(C730);
    const double C1173 = xc_math::pow(rhoA, C693) * (C1172 - 0 * ScanGxValue(C730)) * C888;
    const double C1174 = 0.9305257363491 * C1169 * C866 +
                         (0.9305257363491 * C1171 * C864 + (0.9305257363491 * C1173 + 0.));
    const double C1175 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1176 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1175;
    const double C1177 = ScanFxAlphaXD2(C720) * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1178 =
        xc_math::pow(rhoA, C693) * (ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 + C1177);
    const double C1179 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1180 =
        xc_math::pow(rhoA, C693) * (C1179 - ScanFxAlphaXD1(C720) * ScanGxValue(C730));
    const double C1181 = 0.9305257363491 * C1178 * C864 + (0.9305257363491 * C1180 * C888 + 0.);
    const double C1182 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1176 * C866 + C1181) * C791;
    const double C1183 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxD1(C730);
    const double C1184 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1183;
    const double C1185 = (0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXD1(C720)) * ScanGxValue(C730);
    const double C1186 =
        xc_math::pow(rhoA, C693) * (ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 + C1185);
    const double C1187 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1188 = xc_math::pow(rhoA, C693) * (C1187 - 0 * ScanGxValue(C730)) * C888;
    const double C1189 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1184 * C866 +
                         (0.9305257363491 * C1186 * C864 + (0.9305257363491 * C1188 + 0.));
    const double C1190 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1191 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * ScanGxD1(C730);
    const double C1192 = C693 * xc_math::pow(rhoA, C693 - 1) *
                         (C1191 + 0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730));
    const double C1193 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1194 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1195 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1194;
    const double C1196 =
        xc_math::pow(rhoA, C693) * C1193 + C693 * xc_math::pow(rhoA, C693 - 1) * C1195;
    const double C1197 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1198 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxValue(C730);
    const double C1199 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1198;
    const double C1200 = xc_math::pow(rhoA, C693) * (C1197 - 0 * ScanGxValue(C730)) +
                         C693 * xc_math::pow(rhoA, C693 - 1) * C1199;
    const double C1201 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1202 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1201;
    const double C1203 = 0.9305257363491 * C1196 * C864 + (0.9305257363491 * C1200 * C888 + C1202);
    const double C1204 =
        0.9305257363491 * (xc_math::pow(rhoA, C693) * C1190 + C1192) * C866 + C1203;
    const double C1205 = (0.9305257363491 * C1163 + C1167) * C1117 +
                         (C1174 * C796 + (C1182 + (C1189 * C818 + C1204)));
    upper[2] = -(C1149 + (C1158 * C1115 + C1205));

    const double C1206 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1207 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1206;
    upper[3] = ((0. * C818 - C1207) + 0. * C791) + 0. * C796;

    const double C889 = 10.;
    const double C890 = 511.;
    const double C891 = 0.8163491822872593e15;
    const double C892 = 1 / C699;
    const double C893 = -C892;
    const double C894 = 10. * C893;
    const double C895 = C894 / C717;
    const double C896 = -C895;
    const double C897 = 1 / C719;
    const double C898 = C889 / C723;
    const double C899 = C890 / C725;
    const double C900 = C891 / C727;
    const double C901 = 2 * C729 * C896;
    const double C902 = 2 * C731 * C897;
    const double C903 = 0.5 * C901;
    const double C904 = 0.1007838496650937e14 * C902;
    const double C905 = -C900;
    const double C906 = -C903;
    const double C907 = xc_math::exp(C747) * C905;
    const double C908 = C745 * C907 + C751 * C904;
    const double C909 = xc_math::exp(C749) * C906;
    const double C910 = C755 * C896 + C729 * C909;
    const double C911 = C908 / 0.82723959913725e14;
    const double C912 = 0.1208304597359457 * C910;
    const double C913 = C898 + C911;
    const double C914 = C899 + C912;
    const double C915 = 2 * C765 * C914;
    const double C916 = C913 + C915;
    const double C917 = 0.065 * C916;
    const double C918 = C916;
    const double C919 = C917 / C773 - C918 * C771 / xc_math::pow(C773, 2);
    const double C1208 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1209 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1210 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1211 = xc_math::pow(rhoB, C693) * (C1210 - 0 * ScanGxValue(C731)) * C919;
    const double C1212 =
        0.9305257363491 * xc_math::pow(rhoB, C693) * C1209 * C895 + (0.9305257363491 * C1211 + 0.);
    const double C1213 = (0.9305257363491 * xc_math::pow(rhoB, C693) * C1208 * C897 + C1212) * C796;
    const double C1214 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1215 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1216 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1217 = xc_math::pow(rhoB, C693) * (C1216 - 0 * ScanGxValue(C731)) * C919;
    const double C1218 =
        0.9305257363491 * xc_math::pow(rhoB, C693) * C1215 * C895 + (0.9305257363491 * C1217 + 0.);
    const double C1219 = (0.9305257363491 * xc_math::pow(rhoB, C693) * C1214 * C897 + C1218) * C791;
    const double C1220 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1221 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1222 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1223 = xc_math::pow(rhoB, C693) * (C1222 - 0 * ScanGxValue(C731)) * C919;
    const double C1224 =
        0.9305257363491 * xc_math::pow(rhoB, C693) * C1221 * C895 + (0.9305257363491 * C1223 + 0.);
    const double C1225 = (0.9305257363491 * xc_math::pow(rhoB, C693) * C1220 * C897 + C1224) * C818;
    const double C1226 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1227 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1228 =
        C693 * xc_math::pow(rhoA, C693 - 1) * C1226 + xc_math::pow(rhoB, C693) * C1227;
    const double C1229 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1230 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1231 =
        C693 * xc_math::pow(rhoA, C693 - 1) * C1229 + xc_math::pow(rhoB, C693) * C1230;
    const double C1232 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1233 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1234 = C693 * xc_math::pow(rhoA, C693 - 1) * C1232 +
                         xc_math::pow(rhoB, C693) * (C1233 - 0 * ScanGxValue(C731));
    const double C1235 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1236 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1235;
    const double C1237 = 0.9305257363491 * C1231 * C895 + (0.9305257363491 * C1234 * C919 + C1236);
    const double C1238 = -(C1213 + (C1219 + (C1225 + (0.9305257363491 * C1228 * C897 + C1237))));
    upper[4] = C1238;

    const double C920 = 1;
    const double C921 = 10. * C920;
    const double C922 = C921 / C716;
    const double C923 = -C922;
    const double C924 = 2 * C728 * C923;
    const double C925 = 0.5 * C924;
    const double C926 = -C925;
    const double C927 = xc_math::exp(C748) * C926;
    const double C928 = C754 * C923 + C728 * C927;
    const double C929 = 0.1208304597359457 * C928;
    const double C930 = C929;
    const double C931 = 2 * C764 * C930;
    const double C932 = C931;
    const double C933 = 0.065 * C932;
    const double C934 = C932;
    const double C935 = C933 / C772 - C934 * C770 / xc_math::pow(C772, 2);
    const double C1239 = -C921 * C789 / xc_math::pow(C716, 2);
    const double C1240 = -C1239;
    const double C1241 = 2 * C795 * C923 + 2 * C728 * C1240;
    const double C1242 = 0.5 * C1241;
    const double C1243 = -C1242;
    const double C1244 = xc_math::exp(C748) * C805 * C926 + xc_math::exp(C748) * C1243;
    const double C1245 = ((C795 * C927 + C754 * C1240) + C808 * C923) + C728 * C1244;
    const double C1246 = 0.1208304597359457 * C1245;
    const double C1247 = C1246;
    const double C1248 = 2 * C813 * C930 + 2 * C764 * C1247;
    const double C1249 = C1248;
    const double C1250 = 0.065 * C1249;
    const double C1251 = C1249;
    const double C1252 = ((C1250 / C772 + ((-C816) / xc_math::pow(C772, 2) -
                                           (-C817 * C770 * 2 * C772) / xc_math::pow(C772, 4)) *
                                              C934) -
                          C1251 * C770 / xc_math::pow(C772, 2)) -
                         C933 * C817 / xc_math::pow(C772, 2);
    const double C1253 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1254 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1255 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxValue(C730);
    const double C1256 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1255;
    const double C1257 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1258 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1259 = xc_math::pow(rhoA, C693) * (C1258 - 0 * ScanGxValue(C730)) * C818;
    const double C1260 =
        0.9305257363491 *
        ((xc_math::pow(rhoA, C693) * C1256 + xc_math::pow(rhoB, C693) * C1257) + C1259);
    const double C1261 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1262 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1261;
    const double C1263 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1254 * C791 + (C1260 + C1262);
    const double C1264 =
        (0.9305257363491 * xc_math::pow(rhoA, C693) * C1253 * C796 + C1263) * C1252;
    const double C1265 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1266 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1267 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1266;
    const double C1268 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1269 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1270 = (xc_math::pow(rhoA, C693) * C1267 + xc_math::pow(rhoB, C693) * C1268) +
                         xc_math::pow(rhoA, C693) * C1269 * C791;
    const double C1271 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1272 = xc_math::pow(rhoA, C693) * (C1271 - 0 * ScanGxValue(C730)) * C818;
    const double C1273 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1274 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1273;
    const double C1275 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1265 * C796 +
                         (0.9305257363491 * C1270 + (0.9305257363491 * C1272 + C1274));
    const double C1276 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1277 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1276;
    const double C1278 = ScanFxAlphaXD2(C720) * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1279 =
        xc_math::pow(rhoA, C693) * (ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 + C1278);
    const double C1280 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1281 =
        xc_math::pow(rhoA, C693) * (C1280 - ScanFxAlphaXD1(C720) * ScanGxValue(C730));
    const double C1282 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1283 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1282;
    const double C1284 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1283;
    const double C1285 = 0.9305257363491 * C1279 * C791 + (0.9305257363491 * C1281 * C818 + C1284);
    const double C1286 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1277 * C796 + C1285) * C922;
    const double C1287 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxD1(C730);
    const double C1288 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1287;
    const double C1289 = (0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXD1(C720)) * ScanGxValue(C730);
    const double C1290 =
        xc_math::pow(rhoA, C693) * (ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 + C1289);
    const double C1291 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1292 = xc_math::pow(rhoA, C693) * (C1291 - 0 * ScanGxValue(C730)) * C818;
    const double C1293 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxValue(C730);
    const double C1294 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1293;
    const double C1295 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1294;
    const double C1296 = 0.9305257363491 * C1290 * C791 + (0.9305257363491 * C1292 + C1295);
    const double C1297 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1288 * C796 + C1296) * C935;
    const double C1298 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1299 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1300 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1301 = xc_math::pow(rhoA, C693) * (C1300 - 0 * ScanGxValue(C730)) * C818;
    const double C1302 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1303 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1302;
    const double C1304 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1299 * C791 +
                         (0.9305257363491 * C1301 + C1303);
    const double C1305 =
        C1297 + (0.9305257363491 * xc_math::pow(rhoA, C693) * C1298 * C796 + C1304);
    upper[5] = -(C1264 + (C1275 * C1239 + (C1286 + C1305)));

    const double C936 = 1;
    const double C937 = 10. * C936;
    const double C938 = C937 / C717;
    const double C939 = -C938;
    const double C940 = 2 * C729 * C939;
    const double C941 = 0.5 * C940;
    const double C942 = -C941;
    const double C943 = xc_math::exp(C749) * C942;
    const double C944 = C755 * C939 + C729 * C943;
    const double C945 = 0.1208304597359457 * C944;
    const double C946 = C945;
    const double C947 = 2 * C765 * C946;
    const double C948 = C947;
    const double C949 = 0.065 * C948;
    const double C950 = C948;
    const double C951 = C949 / C773 - C950 * C771 / xc_math::pow(C773, 2);
    const double C1306 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1307 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1308 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1309 = xc_math::pow(rhoA, C693) * (C1308 - 0 * ScanGxValue(C730)) * C818;
    const double C1310 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1311 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1310;
    const double C1312 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1307 * C791 +
                         (0.9305257363491 * C1309 + C1311);
    const double C1313 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1306 * C796 + C1312) * C938;
    const double C1314 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1315 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1316 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1317 = xc_math::pow(rhoA, C693) * (C1316 - 0 * ScanGxValue(C730)) * C818;
    const double C1318 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1319 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1318;
    const double C1320 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1315 * C791 +
                         (0.9305257363491 * C1317 + C1319);
    const double C1321 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1314 * C796 + C1320) * C951;
    const double C1322 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1323 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1324 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1325 = xc_math::pow(rhoA, C693) * (C1324 - 0 * ScanGxValue(C730)) * C818;
    const double C1326 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1327 = 0.9305257363491 * C693 * xc_math::pow(rhoA, C693 - 1) * C1326;
    const double C1328 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1323 * C791 +
                         (0.9305257363491 * C1325 + C1327);
    const double C1329 =
        C1321 + (0.9305257363491 * xc_math::pow(rhoA, C693) * C1322 * C796 + C1328);
    upper[6] = -(C1313 + C1329);

    const double C1330 = C694 * (C694 - 1) * xc_math::pow(C691, C694 - 2) * xc_math::pow(C819, 2);
    const double C1331 = C695 * (C695 - 1) * xc_math::pow(C691, C695 - 2) * xc_math::pow(C819, 2);
    const double C1332 = C820 * C820 * sigmaBb * 2 * C699 / xc_math::pow(C699, 4);
    const double C1333 = C706 * C1331;
    const double C1334 = -C1332;
    const double C1335 = 4. * C1333;
    const double C1336 = 10. * C1334;
    const double C1337 = C707 * C1330;
    const double C1338 = C1335;
    const double C1339 = ((C1336 / C717 + ((-C827) / xc_math::pow(C717, 2) -
                                           (-C828 * C715 * 2 * C717) / xc_math::pow(C717, 4)) *
                                              C828) -
                          C1337 * C715 / xc_math::pow(C717, 2)) -
                         C827 * C828 / xc_math::pow(C717, 2);
    const double C1340 = 81. * C1338;
    const double C1341 = 0.3262422412870534e4 * C1338;
    const double C1342 = 0.82723959913725e15 * C1338;
    const double C1343 = -C1339;
    const double C1344 = C829 * C829 * sigmaBb * 2 * C719 / xc_math::pow(C719, 4) -
                         C1338 * sigmaBb / xc_math::pow(C719, 2);
    const double C1345 = C831 * C831 * C685 * 2 * C723 / xc_math::pow(C723, 4) -
                         C1340 * C685 / xc_math::pow(C723, 2);
    const double C1346 = C832 * C832 * C687 * 2 * C725 / xc_math::pow(C725, 4) -
                         C1341 * C687 / xc_math::pow(C725, 2);
    const double C1347 = C833 * C833 * C689 * 2 * C727 / xc_math::pow(C727, 4) -
                         C1342 * C689 / xc_math::pow(C727, 2);
    const double C1348 = 2 * xc_math::pow(C834, 2) + 2 * C729 * C1343;
    const double C1349 = 2 * xc_math::pow(C835, 2) + 2 * C731 * C1344;
    const double C1350 = 0.5 * C1348;
    const double C1351 = 0.1007838496650937e14 * C1349;
    const double C1352 = -C1347;
    const double C1353 = -C1350;
    const double C1354 = xc_math::exp(C747) * xc_math::pow(C843, 2) + xc_math::exp(C747) * C1352;
    const double C1355 = ((C845 * C842 + C745 * C1354) + C842 * C845) + C751 * C1351;
    const double C1356 = xc_math::exp(C749) * xc_math::pow(C844, 2) + xc_math::exp(C749) * C1353;
    const double C1357 = ((C834 * C847 + C755 * C1343) + C847 * C834) + C729 * C1356;
    const double C1358 = C1355 / 0.82723959913725e14;
    const double C1359 = 0.1208304597359457 * C1357;
    const double C1360 = C1345 + C1358;
    const double C1361 = C1346 + C1359;
    const double C1362 = 2 * xc_math::pow(C852, 2) + 2 * C765 * C1361;
    const double C1363 = C1360 + C1362;
    const double C1364 = 0.065 * C1363;
    const double C1365 = C1363;
    const double C1366 = ((C1364 / C773 + ((-C855) / xc_math::pow(C773, 2) -
                                           (-C856 * C771 * 2 * C773) / xc_math::pow(C773, 4)) *
                                              C856) -
                          C1365 * C771 / xc_math::pow(C773, 2)) -
                         C855 * C856 / xc_math::pow(C773, 2);
    const double C1367 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1368 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1369 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1370 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxValue(C731);
    const double C1371 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1370;
    const double C1372 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1373 = xc_math::pow(rhoB, C693) * (C1372 - 0 * ScanGxValue(C731)) * C857;
    const double C1374 =
        0.9305257363491 *
        ((xc_math::pow(rhoA, C693) * C1369 + xc_math::pow(rhoB, C693) * C1371) + C1373);
    const double C1375 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1376 = 0.9305257363491 * C693 * xc_math::pow(rhoB, C693 - 1) * C1375;
    const double C1377 =
        0.9305257363491 * xc_math::pow(rhoB, C693) * C1368 * C830 + (C1374 + C1376);
    const double C1378 =
        (0.9305257363491 * xc_math::pow(rhoB, C693) * C1367 * C835 + C1377) * C1366;
    const double C1379 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1380 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1381 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1382 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1381;
    const double C1383 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1384 = (xc_math::pow(rhoA, C693) * C1380 + xc_math::pow(rhoB, C693) * C1382) +
                         xc_math::pow(rhoB, C693) * C1383 * C830;
    const double C1385 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1386 = xc_math::pow(rhoB, C693) * (C1385 - 0 * ScanGxValue(C731)) * C857;
    const double C1387 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1388 = 0.9305257363491 * C693 * xc_math::pow(rhoB, C693 - 1) * C1387;
    const double C1389 = 0.9305257363491 * xc_math::pow(rhoB, C693) * C1379 * C835 +
                         (0.9305257363491 * C1384 + (0.9305257363491 * C1386 + C1388));
    const double C1390 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1391 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * ScanGxD1(C731);
    const double C1392 =
        xc_math::pow(rhoB, C693) * (C1391 + 0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731));
    const double C1393 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1394 =
        (xc_math::pow(rhoA, C693) * C1390 + C1392) + xc_math::pow(rhoB, C693) * C1393 * C835;
    const double C1395 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1396 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1397 = xc_math::pow(rhoB, C693) * (C1396 - 0 * ScanGxValue(C731)) * C857;
    const double C1398 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1399 = 0.9305257363491 * C693 * xc_math::pow(rhoB, C693 - 1) * C1398;
    const double C1400 = 0.9305257363491 * xc_math::pow(rhoB, C693) * C1395 * C830 +
                         (0.9305257363491 * C1397 + C1399);
    const double C1401 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * ScanGxD2(C731);
    const double C1402 =
        xc_math::pow(rhoB, C693) * (C1401 + 0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731));
    const double C1403 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1404 =
        xc_math::pow(rhoB, C693) * (C1403 + 0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731));
    const double C1405 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxD1(C731);
    const double C1406 = xc_math::pow(rhoB, C693) * (C1405 - 0 * ScanGxValue(C731)) * C857;
    const double C1407 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * ScanGxD1(C731);
    const double C1408 = C693 * xc_math::pow(rhoB, C693 - 1) *
                         (C1407 + 0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731));
    const double C1409 =
        0.9305257363491 * C1404 * C830 + (0.9305257363491 * C1406 + 0.9305257363491 * C1408);
    const double C1410 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1411 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1410;
    const double C1412 = ScanFxAlphaXD2(C721) * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1413 =
        xc_math::pow(rhoB, C693) * (ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 + C1412);
    const double C1414 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1415 =
        xc_math::pow(rhoB, C693) * (C1414 - ScanFxAlphaXD1(C721) * ScanGxValue(C731));
    const double C1416 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1417 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1416;
    const double C1418 = 0.9305257363491 * C693 * xc_math::pow(rhoB, C693 - 1) * C1417;
    const double C1419 = 0.9305257363491 * C1413 * C830 + (0.9305257363491 * C1415 * C857 + C1418);
    const double C1420 = (0.9305257363491 * xc_math::pow(rhoB, C693) * C1411 * C835 + C1419) * C830;
    const double C1421 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxD1(C731);
    const double C1422 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1421;
    const double C1423 = (0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXD1(C721)) * ScanGxValue(C731);
    const double C1424 =
        xc_math::pow(rhoB, C693) * (ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 + C1423);
    const double C1425 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1426 = xc_math::pow(rhoB, C693) * (C1425 - 0 * ScanGxValue(C731)) * C857;
    const double C1427 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxValue(C731);
    const double C1428 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1427;
    const double C1429 = 0.9305257363491 * C693 * xc_math::pow(rhoB, C693 - 1) * C1428;
    const double C1430 = 0.9305257363491 * C1424 * C830 + (0.9305257363491 * C1426 + C1429);
    const double C1431 = (0.9305257363491 * xc_math::pow(rhoB, C693) * C1422 * C835 + C1430) * C857;
    const double C1432 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1433 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * ScanGxD1(C731);
    const double C1434 = C693 * xc_math::pow(rhoB, C693 - 1) *
                         (C1433 + 0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731));
    const double C1435 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1436 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1437 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1436;
    const double C1438 =
        xc_math::pow(rhoB, C693) * C1435 + C693 * xc_math::pow(rhoB, C693 - 1) * C1437;
    const double C1439 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1440 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxValue(C731);
    const double C1441 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1440;
    const double C1442 = xc_math::pow(rhoB, C693) * (C1439 - 0 * ScanGxValue(C731)) +
                         C693 * xc_math::pow(rhoB, C693 - 1) * C1441;
    const double C1443 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1444 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1445 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * ScanGxValue(C731);
    const double C1446 = C693 * (C693 - 1) * xc_math::pow(rhoB, C693 - 2) * C1445;
    const double C1447 = C693 * xc_math::pow(rhoB, C693 - 1) * C1443 +
                         (C693 * xc_math::pow(rhoB, C693 - 1) * C1444 + C1446);
    const double C1448 =
        0.9305257363491 * C1438 * C830 + (0.9305257363491 * C1442 * C857 + 0.9305257363491 * C1447);
    const double C1449 =
        0.9305257363491 * (xc_math::pow(rhoB, C693) * C1432 + C1434) * C835 + C1448;
    const double C1450 =
        (0.9305257363491 * C1402 * C835 + C1409) * C835 + (C1420 + (C1431 + C1449));
    const double C1451 = C1389 * C1339 + ((0.9305257363491 * C1394 + C1400) * C1344 + C1450);
    upper[7] = -(C1378 + C1451);

    const double C1452 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1453 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1454 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1455 = xc_math::pow(rhoA, C693) * (C1454 - 0 * ScanGxValue(C730)) * C888;
    const double C1456 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1453 * C864 + (0.9305257363491 * C1455 + 0.);
    const double C1457 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1452 * C866 + C1456) * C835;
    const double C1458 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1459 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1460 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1461 = xc_math::pow(rhoA, C693) * (C1460 - 0 * ScanGxValue(C730)) * C888;
    const double C1462 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1459 * C864 + (0.9305257363491 * C1461 + 0.);
    const double C1463 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1458 * C866 + C1462) * C830;
    const double C1464 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1465 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1466 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1467 = xc_math::pow(rhoA, C693) * (C1466 - 0 * ScanGxValue(C730)) * C888;
    const double C1468 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1465 * C864 + (0.9305257363491 * C1467 + 0.);
    const double C1469 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1464 * C866 + C1468) * C857;
    const double C1470 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1471 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1472 =
        xc_math::pow(rhoA, C693) * C1470 + C693 * xc_math::pow(rhoB, C693 - 1) * C1471;
    const double C1473 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1474 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1475 =
        xc_math::pow(rhoA, C693) * C1473 + C693 * xc_math::pow(rhoB, C693 - 1) * C1474;
    const double C1476 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1477 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1478 = xc_math::pow(rhoA, C693) * (C1476 - 0 * ScanGxValue(C730)) +
                         C693 * xc_math::pow(rhoB, C693 - 1) * C1477;
    const double C1479 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1480 = 0.9305257363491 * C693 * xc_math::pow(rhoB, C693 - 1) * C1479;
    const double C1481 = 0.9305257363491 * C1475 * C864 + (0.9305257363491 * C1478 * C888 + C1480);
    const double C1482 = -(C1457 + (C1463 + (C1469 + (0.9305257363491 * C1472 * C866 + C1481))));
    upper[8] = C1482;

    const double C1483 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1484 = 0.9305257363491 * C693 * xc_math::pow(rhoB, C693 - 1) * C1483;
    upper[9] = ((0. * C857 - C1484) + 0. * C830) + 0. * C835;

    const double C1485 = (-C820) / xc_math::pow(C699, 2);
    const double C1486 = -C1485;
    const double C1487 = 10. * C1486;
    const double C1488 = C1487 / C717 - C828 * C894 / xc_math::pow(C717, 2);
    const double C1489 = -C1488;
    const double C1490 = (-C829) / xc_math::pow(C719, 2);
    const double C1491 = (-C831 * C889) / xc_math::pow(C723, 2);
    const double C1492 = (-C832 * C890) / xc_math::pow(C725, 2);
    const double C1493 = (-C833 * C891) / xc_math::pow(C727, 2);
    const double C1494 = 2 * C896 * C834 + 2 * C729 * C1489;
    const double C1495 = 2 * C897 * C835 + 2 * C731 * C1490;
    const double C1496 = 0.5 * C1494;
    const double C1497 = 0.1007838496650937e14 * C1495;
    const double C1498 = -C1493;
    const double C1499 = -C1496;
    const double C1500 = xc_math::exp(C747) * C905 * C843 + xc_math::exp(C747) * C1498;
    const double C1501 = ((C907 * C842 + C745 * C1500) + C904 * C845) + C751 * C1497;
    const double C1502 = xc_math::exp(C749) * C906 * C844 + xc_math::exp(C749) * C1499;
    const double C1503 = ((C896 * C847 + C755 * C1489) + C909 * C834) + C729 * C1502;
    const double C1504 = C1501 / 0.82723959913725e14;
    const double C1505 = 0.1208304597359457 * C1503;
    const double C1506 = C1491 + C1504;
    const double C1507 = C1492 + C1505;
    const double C1508 = 2 * C914 * C852 + 2 * C765 * C1507;
    const double C1509 = C1506 + C1508;
    const double C1510 = 0.065 * C1509;
    const double C1511 = C1509;
    const double C1512 = ((C1510 / C773 + ((-C917) / xc_math::pow(C773, 2) -
                                           (-C918 * C771 * 2 * C773) / xc_math::pow(C773, 4)) *
                                              C856) -
                          C1511 * C771 / xc_math::pow(C773, 2)) -
                         C855 * C918 / xc_math::pow(C773, 2);
    const double C1513 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1514 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1515 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1516 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxValue(C731);
    const double C1517 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1516;
    const double C1518 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1519 = xc_math::pow(rhoB, C693) * (C1518 - 0 * ScanGxValue(C731)) * C919;
    const double C1520 =
        0.9305257363491 *
        ((xc_math::pow(rhoA, C693) * C1515 + xc_math::pow(rhoB, C693) * C1517) + C1519);
    const double C1521 = 0.9305257363491 * xc_math::pow(rhoB, C693) * C1514 * C895 + (C1520 + 0.);
    const double C1522 =
        (0.9305257363491 * xc_math::pow(rhoB, C693) * C1513 * C897 + C1521) * C1512;
    const double C1523 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1524 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1525 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1526 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1525;
    const double C1527 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1528 = (xc_math::pow(rhoA, C693) * C1524 + xc_math::pow(rhoB, C693) * C1526) +
                         xc_math::pow(rhoB, C693) * C1527 * C895;
    const double C1529 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1530 = xc_math::pow(rhoB, C693) * (C1529 - 0 * ScanGxValue(C731)) * C919;
    const double C1531 = 0.9305257363491 * xc_math::pow(rhoB, C693) * C1523 * C897 +
                         (0.9305257363491 * C1528 + (0.9305257363491 * C1530 + 0.));
    const double C1532 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1533 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * ScanGxD1(C731);
    const double C1534 =
        xc_math::pow(rhoB, C693) * (C1533 + 0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731));
    const double C1535 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1536 =
        (xc_math::pow(rhoA, C693) * C1532 + C1534) + xc_math::pow(rhoB, C693) * C1535 * C897;
    const double C1537 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1538 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1539 = xc_math::pow(rhoB, C693) * (C1538 - 0 * ScanGxValue(C731)) * C919;
    const double C1540 =
        0.9305257363491 * xc_math::pow(rhoB, C693) * C1537 * C895 + (0.9305257363491 * C1539 + 0.);
    const double C1541 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * ScanGxD2(C731);
    const double C1542 =
        xc_math::pow(rhoB, C693) * (C1541 + 0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731));
    const double C1543 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1544 =
        xc_math::pow(rhoB, C693) * (C1543 + 0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731));
    const double C1545 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxD1(C731);
    const double C1546 = xc_math::pow(rhoB, C693) * (C1545 - 0 * ScanGxValue(C731)) * C919;
    const double C1547 = 0.9305257363491 * C1542 * C897 +
                         (0.9305257363491 * C1544 * C895 + (0.9305257363491 * C1546 + 0.));
    const double C1548 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1549 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1548;
    const double C1550 = ScanFxAlphaXD2(C721) * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1551 =
        xc_math::pow(rhoB, C693) * (ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 + C1550);
    const double C1552 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1553 =
        xc_math::pow(rhoB, C693) * (C1552 - ScanFxAlphaXD1(C721) * ScanGxValue(C731));
    const double C1554 = 0.9305257363491 * C1551 * C895 + (0.9305257363491 * C1553 * C919 + 0.);
    const double C1555 = (0.9305257363491 * xc_math::pow(rhoB, C693) * C1549 * C897 + C1554) * C830;
    const double C1556 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxD1(C731);
    const double C1557 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1556;
    const double C1558 = (0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXD1(C721)) * ScanGxValue(C731);
    const double C1559 =
        xc_math::pow(rhoB, C693) * (ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 + C1558);
    const double C1560 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1561 = xc_math::pow(rhoB, C693) * (C1560 - 0 * ScanGxValue(C731)) * C919;
    const double C1562 = 0.9305257363491 * xc_math::pow(rhoB, C693) * C1557 * C897 +
                         (0.9305257363491 * C1559 * C895 + (0.9305257363491 * C1561 + 0.));
    const double C1563 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1564 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * ScanGxD1(C731);
    const double C1565 = C693 * xc_math::pow(rhoB, C693 - 1) *
                         (C1564 + 0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731));
    const double C1566 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1567 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1568 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1567;
    const double C1569 =
        xc_math::pow(rhoB, C693) * C1566 + C693 * xc_math::pow(rhoB, C693 - 1) * C1568;
    const double C1570 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1571 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxValue(C731);
    const double C1572 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1571;
    const double C1573 = xc_math::pow(rhoB, C693) * (C1570 - 0 * ScanGxValue(C731)) +
                         C693 * xc_math::pow(rhoB, C693 - 1) * C1572;
    const double C1574 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1575 = 0.9305257363491 * C693 * xc_math::pow(rhoB, C693 - 1) * C1574;
    const double C1576 = 0.9305257363491 * C1569 * C895 + (0.9305257363491 * C1573 * C919 + C1575);
    const double C1577 =
        0.9305257363491 * (xc_math::pow(rhoB, C693) * C1563 + C1565) * C897 + C1576;
    const double C1578 = (0.9305257363491 * C1536 + C1540) * C1490 +
                         (C1547 * C835 + (C1555 + (C1562 * C857 + C1577)));
    upper[10] = -(C1522 + (C1531 * C1488 + C1578));

    const double C1579 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1580 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1581 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1582 = xc_math::pow(rhoB, C693) * (C1581 - 0 * ScanGxValue(C731)) * C857;
    const double C1583 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1584 = 0.9305257363491 * C693 * xc_math::pow(rhoB, C693 - 1) * C1583;
    const double C1585 = 0.9305257363491 * xc_math::pow(rhoB, C693) * C1580 * C830 +
                         (0.9305257363491 * C1582 + C1584);
    const double C1586 = (0.9305257363491 * xc_math::pow(rhoB, C693) * C1579 * C835 + C1585) * C922;
    const double C1587 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1588 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1589 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1590 = xc_math::pow(rhoB, C693) * (C1589 - 0 * ScanGxValue(C731)) * C857;
    const double C1591 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1592 = 0.9305257363491 * C693 * xc_math::pow(rhoB, C693 - 1) * C1591;
    const double C1593 = 0.9305257363491 * xc_math::pow(rhoB, C693) * C1588 * C830 +
                         (0.9305257363491 * C1590 + C1592);
    const double C1594 = (0.9305257363491 * xc_math::pow(rhoB, C693) * C1587 * C835 + C1593) * C935;
    const double C1595 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1596 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1597 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1598 = xc_math::pow(rhoB, C693) * (C1597 - 0 * ScanGxValue(C731)) * C857;
    const double C1599 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1600 = 0.9305257363491 * C693 * xc_math::pow(rhoB, C693 - 1) * C1599;
    const double C1601 = 0.9305257363491 * xc_math::pow(rhoB, C693) * C1596 * C830 +
                         (0.9305257363491 * C1598 + C1600);
    const double C1602 =
        C1594 + (0.9305257363491 * xc_math::pow(rhoB, C693) * C1595 * C835 + C1601);
    upper[11] = -(C1586 + C1602);

    const double C1603 = -C937 * C828 / xc_math::pow(C717, 2);
    const double C1604 = -C1603;
    const double C1605 = 2 * C834 * C939 + 2 * C729 * C1604;
    const double C1606 = 0.5 * C1605;
    const double C1607 = -C1606;
    const double C1608 = xc_math::exp(C749) * C844 * C942 + xc_math::exp(C749) * C1607;
    const double C1609 = ((C834 * C943 + C755 * C1604) + C847 * C939) + C729 * C1608;
    const double C1610 = 0.1208304597359457 * C1609;
    const double C1611 = C1610;
    const double C1612 = 2 * C852 * C946 + 2 * C765 * C1611;
    const double C1613 = C1612;
    const double C1614 = 0.065 * C1613;
    const double C1615 = C1613;
    const double C1616 = ((C1614 / C773 + ((-C855) / xc_math::pow(C773, 2) -
                                           (-C856 * C771 * 2 * C773) / xc_math::pow(C773, 4)) *
                                              C950) -
                          C1615 * C771 / xc_math::pow(C773, 2)) -
                         C949 * C856 / xc_math::pow(C773, 2);
    const double C1617 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1618 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1619 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1620 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxValue(C731);
    const double C1621 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1620;
    const double C1622 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1623 = xc_math::pow(rhoB, C693) * (C1622 - 0 * ScanGxValue(C731)) * C857;
    const double C1624 =
        0.9305257363491 *
        ((xc_math::pow(rhoA, C693) * C1619 + xc_math::pow(rhoB, C693) * C1621) + C1623);
    const double C1625 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1626 = 0.9305257363491 * C693 * xc_math::pow(rhoB, C693 - 1) * C1625;
    const double C1627 =
        0.9305257363491 * xc_math::pow(rhoB, C693) * C1618 * C830 + (C1624 + C1626);
    const double C1628 =
        (0.9305257363491 * xc_math::pow(rhoB, C693) * C1617 * C835 + C1627) * C1616;
    const double C1629 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1630 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1631 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1632 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1631;
    const double C1633 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1634 = (xc_math::pow(rhoA, C693) * C1630 + xc_math::pow(rhoB, C693) * C1632) +
                         xc_math::pow(rhoB, C693) * C1633 * C830;
    const double C1635 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1636 = xc_math::pow(rhoB, C693) * (C1635 - 0 * ScanGxValue(C731)) * C857;
    const double C1637 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1638 = 0.9305257363491 * C693 * xc_math::pow(rhoB, C693 - 1) * C1637;
    const double C1639 = 0.9305257363491 * xc_math::pow(rhoB, C693) * C1629 * C835 +
                         (0.9305257363491 * C1634 + (0.9305257363491 * C1636 + C1638));
    const double C1640 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1641 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1640;
    const double C1642 = ScanFxAlphaXD2(C721) * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1643 =
        xc_math::pow(rhoB, C693) * (ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 + C1642);
    const double C1644 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1645 =
        xc_math::pow(rhoB, C693) * (C1644 - ScanFxAlphaXD1(C721) * ScanGxValue(C731));
    const double C1646 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1647 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1646;
    const double C1648 = 0.9305257363491 * C693 * xc_math::pow(rhoB, C693 - 1) * C1647;
    const double C1649 = 0.9305257363491 * C1643 * C830 + (0.9305257363491 * C1645 * C857 + C1648);
    const double C1650 = (0.9305257363491 * xc_math::pow(rhoB, C693) * C1641 * C835 + C1649) * C938;
    const double C1651 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxD1(C731);
    const double C1652 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1651;
    const double C1653 = (0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXD1(C721)) * ScanGxValue(C731);
    const double C1654 =
        xc_math::pow(rhoB, C693) * (ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 + C1653);
    const double C1655 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1656 = xc_math::pow(rhoB, C693) * (C1655 - 0 * ScanGxValue(C731)) * C857;
    const double C1657 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxValue(C731);
    const double C1658 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1657;
    const double C1659 = 0.9305257363491 * C693 * xc_math::pow(rhoB, C693 - 1) * C1658;
    const double C1660 = 0.9305257363491 * C1654 * C830 + (0.9305257363491 * C1656 + C1659);
    const double C1661 = (0.9305257363491 * xc_math::pow(rhoB, C693) * C1652 * C835 + C1660) * C951;
    const double C1662 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1663 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1664 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1665 = xc_math::pow(rhoB, C693) * (C1664 - 0 * ScanGxValue(C731)) * C857;
    const double C1666 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1667 = 0.9305257363491 * C693 * xc_math::pow(rhoB, C693 - 1) * C1666;
    const double C1668 = 0.9305257363491 * xc_math::pow(rhoB, C693) * C1663 * C830 +
                         (0.9305257363491 * C1665 + C1667);
    const double C1669 =
        C1661 + (0.9305257363491 * xc_math::pow(rhoB, C693) * C1662 * C835 + C1668);
    upper[12] = -(C1628 + (C1639 * C1603 + (C1650 + C1669)));

    const double C1670 = 2 * xc_math::pow(C865, 2);
    const double C1671 = 2 * xc_math::pow(C866, 2);
    const double C1672 = 0.5 * C1670;
    const double C1673 = 0.1007838496650937e14 * C1671;
    const double C1674 = -C1672;
    const double C1675 = xc_math::exp(C746) * xc_math::pow(C874, 2);
    const double C1676 = ((C876 * C873 + C744 * C1675) + C873 * C876) + C750 * C1673;
    const double C1677 = xc_math::exp(C748) * xc_math::pow(C875, 2) + xc_math::exp(C748) * C1674;
    const double C1678 = (C865 * C878 + C878 * C865) + C728 * C1677;
    const double C1679 = C1676 / 0.82723959913725e14;
    const double C1680 = 0.1208304597359457 * C1678;
    const double C1681 = C1679;
    const double C1682 = C1680;
    const double C1683 = 2 * xc_math::pow(C883, 2) + 2 * C764 * C1682;
    const double C1684 = C1681 + C1683;
    const double C1685 = 0.065 * C1684;
    const double C1686 = C1684;
    const double C1687 = ((C1685 / C772 + ((-C886) / xc_math::pow(C772, 2) -
                                           (-C887 * C770 * 2 * C772) / xc_math::pow(C772, 4)) *
                                              C887) -
                          C1686 * C770 / xc_math::pow(C772, 2)) -
                         C886 * C887 / xc_math::pow(C772, 2);
    const double C1688 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1689 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1690 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxValue(C730);
    const double C1691 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1690;
    const double C1692 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1693 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1694 = xc_math::pow(rhoA, C693) * (C1693 - 0 * ScanGxValue(C730)) * C888;
    const double C1695 =
        0.9305257363491 *
        ((xc_math::pow(rhoA, C693) * C1691 + xc_math::pow(rhoB, C693) * C1692) + C1694);
    const double C1696 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1689 * C864 + (C1695 + 0.);
    const double C1697 =
        (0.9305257363491 * xc_math::pow(rhoA, C693) * C1688 * C866 + C1696) * C1687;
    const double C1698 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * ScanGxD2(C730);
    const double C1699 =
        xc_math::pow(rhoA, C693) * (C1698 + 0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730));
    const double C1700 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1701 =
        xc_math::pow(rhoA, C693) * (C1700 + 0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730));
    const double C1702 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxD1(C730);
    const double C1703 = xc_math::pow(rhoA, C693) * (C1702 - 0 * ScanGxValue(C730)) * C888;
    const double C1704 = 0.9305257363491 * C1699 * C866 +
                         (0.9305257363491 * C1701 * C864 + (0.9305257363491 * C1703 + 0.));
    const double C1705 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1706 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1705;
    const double C1707 = ScanFxAlphaXD2(C720) * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1708 =
        xc_math::pow(rhoA, C693) * (ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 + C1707);
    const double C1709 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1710 =
        xc_math::pow(rhoA, C693) * (C1709 - ScanFxAlphaXD1(C720) * ScanGxValue(C730));
    const double C1711 = 0.9305257363491 * C1708 * C864 + (0.9305257363491 * C1710 * C888 + 0.);
    const double C1712 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1706 * C866 + C1711) * C864;
    const double C1713 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxD1(C730);
    const double C1714 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1713;
    const double C1715 = (0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXD1(C720)) * ScanGxValue(C730);
    const double C1716 =
        xc_math::pow(rhoA, C693) * (ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 + C1715);
    const double C1717 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1718 = xc_math::pow(rhoA, C693) * (C1717 - 0 * ScanGxValue(C730)) * C888;
    const double C1719 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1714 * C866 +
                         (0.9305257363491 * C1716 * C864 + (0.9305257363491 * C1718 + 0.));
    const double C1720 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1721 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1722 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1723 = xc_math::pow(rhoA, C693) * (C1722 - 0 * ScanGxValue(C730)) * C888;
    const double C1724 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1721 * C864 + (0.9305257363491 * C1723 + 0.);
    const double C1725 =
        C1719 * C888 + (0.9305257363491 * xc_math::pow(rhoA, C693) * C1720 * C866 + C1724);
    upper[13] = -(C1697 + (C1704 * C866 + (C1712 + C1725)));

    const double C1726 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1727 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1728 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1729 = xc_math::pow(rhoA, C693) * (C1728 - 0 * ScanGxValue(C730)) * C888;
    const double C1730 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1727 * C864 + (0.9305257363491 * C1729 + 0.);
    const double C1731 = -(0.9305257363491 * xc_math::pow(rhoA, C693) * C1726 * C866 + C1730);
    upper[14] = C1731;

    const double C1732 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1733 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1734 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1735 = xc_math::pow(rhoA, C693) * (C1734 - 0 * ScanGxValue(C730)) * C888;
    const double C1736 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1733 * C864 + (0.9305257363491 * C1735 + 0.);
    const double C1737 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1732 * C866 + C1736) * C897;
    const double C1738 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1739 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1740 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1741 = xc_math::pow(rhoA, C693) * (C1740 - 0 * ScanGxValue(C730)) * C888;
    const double C1742 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1739 * C864 + (0.9305257363491 * C1741 + 0.);
    const double C1743 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1738 * C866 + C1742) * C895;
    const double C1744 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1745 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1746 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1747 = xc_math::pow(rhoA, C693) * (C1746 - 0 * ScanGxValue(C730)) * C888;
    const double C1748 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1745 * C864 + (0.9305257363491 * C1747 + 0.);
    const double C1749 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1744 * C866 + C1748) * C919;
    const double C1750 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1751 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1752 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1753 = xc_math::pow(rhoA, C693) * (C1752 - 0 * ScanGxValue(C730)) * C888;
    const double C1754 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1751 * C864 + (0.9305257363491 * C1753 + 0.);
    const double C1755 =
        C1749 + (0.9305257363491 * xc_math::pow(rhoA, C693) * C1750 * C866 + C1754);
    upper[15] = -(C1737 + (C1743 + C1755));

    const double C1756 = 2 * C865 * C923;
    const double C1757 = 0.5 * C1756;
    const double C1758 = -C1757;
    const double C1759 = xc_math::exp(C748) * C875 * C926 + xc_math::exp(C748) * C1758;
    const double C1760 = (C865 * C927 + C878 * C923) + C728 * C1759;
    const double C1761 = 0.1208304597359457 * C1760;
    const double C1762 = C1761;
    const double C1763 = 2 * C883 * C930 + 2 * C764 * C1762;
    const double C1764 = C1763;
    const double C1765 = 0.065 * C1764;
    const double C1766 = C1764;
    const double C1767 = ((C1765 / C772 + ((-C886) / xc_math::pow(C772, 2) -
                                           (-C887 * C770 * 2 * C772) / xc_math::pow(C772, 4)) *
                                              C934) -
                          C1766 * C770 / xc_math::pow(C772, 2)) -
                         C933 * C887 / xc_math::pow(C772, 2);
    const double C1768 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1769 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1770 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxValue(C730);
    const double C1771 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1770;
    const double C1772 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1773 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1774 = xc_math::pow(rhoA, C693) * (C1773 - 0 * ScanGxValue(C730)) * C888;
    const double C1775 =
        0.9305257363491 *
        ((xc_math::pow(rhoA, C693) * C1771 + xc_math::pow(rhoB, C693) * C1772) + C1774);
    const double C1776 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1769 * C864 + (C1775 + 0.);
    const double C1777 =
        (0.9305257363491 * xc_math::pow(rhoA, C693) * C1768 * C866 + C1776) * C1767;
    const double C1778 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1779 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1778;
    const double C1780 = ScanFxAlphaXD2(C720) * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1781 =
        xc_math::pow(rhoA, C693) * (ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 + C1780);
    const double C1782 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1783 =
        xc_math::pow(rhoA, C693) * (C1782 - ScanFxAlphaXD1(C720) * ScanGxValue(C730));
    const double C1784 = 0.9305257363491 * C1781 * C864 + (0.9305257363491 * C1783 * C888 + 0.);
    const double C1785 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1779 * C866 + C1784) * C922;
    const double C1786 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxD1(C730);
    const double C1787 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1786;
    const double C1788 = (0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXD1(C720)) * ScanGxValue(C730);
    const double C1789 =
        xc_math::pow(rhoA, C693) * (ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 + C1788);
    const double C1790 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1791 = xc_math::pow(rhoA, C693) * (C1790 - 0 * ScanGxValue(C730)) * C888;
    const double C1792 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1787 * C866 +
                         (0.9305257363491 * C1789 * C864 + (0.9305257363491 * C1791 + 0.));
    const double C1793 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1794 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1795 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1796 = xc_math::pow(rhoA, C693) * (C1795 - 0 * ScanGxValue(C730)) * C888;
    const double C1797 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1794 * C864 + (0.9305257363491 * C1796 + 0.);
    const double C1798 =
        C1792 * C935 + (0.9305257363491 * xc_math::pow(rhoA, C693) * C1793 * C866 + C1797);
    upper[16] = -(C1777 + (C1785 + C1798));

    const double C1799 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1800 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1801 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1802 = xc_math::pow(rhoA, C693) * (C1801 - 0 * ScanGxValue(C730)) * C888;
    const double C1803 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1800 * C864 + (0.9305257363491 * C1802 + 0.);
    const double C1804 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1799 * C866 + C1803) * C938;
    const double C1805 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1806 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1807 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1808 = xc_math::pow(rhoA, C693) * (C1807 - 0 * ScanGxValue(C730)) * C888;
    const double C1809 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1806 * C864 + (0.9305257363491 * C1808 + 0.);
    const double C1810 = (0.9305257363491 * xc_math::pow(rhoA, C693) * C1805 * C866 + C1809) * C951;
    const double C1811 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxD1(C730);
    const double C1812 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1813 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1814 = xc_math::pow(rhoA, C693) * (C1813 - 0 * ScanGxValue(C730)) * C888;
    const double C1815 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1812 * C864 + (0.9305257363491 * C1814 + 0.);
    const double C1816 =
        C1810 + (0.9305257363491 * xc_math::pow(rhoA, C693) * C1811 * C866 + C1815);
    upper[17] = -(C1804 + C1816);

    upper[18] = 0.;

    upper[19] = ((0. * C919 + 0. * C895) + 0. * C897) + 0.;

    upper[20] = (0. * C935 + 0. * C922) + 0.;

    upper[21] = (0. * C951 + 0. * C938) + 0.;

    const double C1817 = 2 * xc_math::pow(C896, 2);
    const double C1818 = 2 * xc_math::pow(C897, 2);
    const double C1819 = 0.5 * C1817;
    const double C1820 = 0.1007838496650937e14 * C1818;
    const double C1821 = -C1819;
    const double C1822 = xc_math::exp(C747) * xc_math::pow(C905, 2);
    const double C1823 = ((C907 * C904 + C745 * C1822) + C904 * C907) + C751 * C1820;
    const double C1824 = xc_math::exp(C749) * xc_math::pow(C906, 2) + xc_math::exp(C749) * C1821;
    const double C1825 = (C896 * C909 + C909 * C896) + C729 * C1824;
    const double C1826 = C1823 / 0.82723959913725e14;
    const double C1827 = 0.1208304597359457 * C1825;
    const double C1828 = C1826;
    const double C1829 = C1827;
    const double C1830 = 2 * xc_math::pow(C914, 2) + 2 * C765 * C1829;
    const double C1831 = C1828 + C1830;
    const double C1832 = 0.065 * C1831;
    const double C1833 = C1831;
    const double C1834 = ((C1832 / C773 + ((-C917) / xc_math::pow(C773, 2) -
                                           (-C918 * C771 * 2 * C773) / xc_math::pow(C773, 4)) *
                                              C918) -
                          C1833 * C771 / xc_math::pow(C773, 2)) -
                         C917 * C918 / xc_math::pow(C773, 2);
    const double C1835 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1836 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1837 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1838 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxValue(C731);
    const double C1839 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1838;
    const double C1840 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1841 = xc_math::pow(rhoB, C693) * (C1840 - 0 * ScanGxValue(C731)) * C919;
    const double C1842 =
        0.9305257363491 *
        ((xc_math::pow(rhoA, C693) * C1837 + xc_math::pow(rhoB, C693) * C1839) + C1841);
    const double C1843 = 0.9305257363491 * xc_math::pow(rhoB, C693) * C1836 * C895 + (C1842 + 0.);
    const double C1844 =
        (0.9305257363491 * xc_math::pow(rhoB, C693) * C1835 * C897 + C1843) * C1834;
    const double C1845 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * ScanGxD2(C731);
    const double C1846 =
        xc_math::pow(rhoB, C693) * (C1845 + 0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731));
    const double C1847 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1848 =
        xc_math::pow(rhoB, C693) * (C1847 + 0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731));
    const double C1849 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxD1(C731);
    const double C1850 = xc_math::pow(rhoB, C693) * (C1849 - 0 * ScanGxValue(C731)) * C919;
    const double C1851 = 0.9305257363491 * C1846 * C897 +
                         (0.9305257363491 * C1848 * C895 + (0.9305257363491 * C1850 + 0.));
    const double C1852 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1853 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1852;
    const double C1854 = ScanFxAlphaXD2(C721) * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1855 =
        xc_math::pow(rhoB, C693) * (ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 + C1854);
    const double C1856 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1857 =
        xc_math::pow(rhoB, C693) * (C1856 - ScanFxAlphaXD1(C721) * ScanGxValue(C731));
    const double C1858 = 0.9305257363491 * C1855 * C895 + (0.9305257363491 * C1857 * C919 + 0.);
    const double C1859 = (0.9305257363491 * xc_math::pow(rhoB, C693) * C1853 * C897 + C1858) * C895;
    const double C1860 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxD1(C731);
    const double C1861 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1860;
    const double C1862 = (0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXD1(C721)) * ScanGxValue(C731);
    const double C1863 =
        xc_math::pow(rhoB, C693) * (ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 + C1862);
    const double C1864 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1865 = xc_math::pow(rhoB, C693) * (C1864 - 0 * ScanGxValue(C731)) * C919;
    const double C1866 = 0.9305257363491 * xc_math::pow(rhoB, C693) * C1861 * C897 +
                         (0.9305257363491 * C1863 * C895 + (0.9305257363491 * C1865 + 0.));
    const double C1867 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1868 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1869 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1870 = xc_math::pow(rhoB, C693) * (C1869 - 0 * ScanGxValue(C731)) * C919;
    const double C1871 =
        0.9305257363491 * xc_math::pow(rhoB, C693) * C1868 * C895 + (0.9305257363491 * C1870 + 0.);
    const double C1872 =
        C1866 * C919 + (0.9305257363491 * xc_math::pow(rhoB, C693) * C1867 * C897 + C1871);
    upper[22] = -(C1844 + (C1851 * C897 + (C1859 + C1872)));

    const double C1873 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1874 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1875 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1876 = xc_math::pow(rhoB, C693) * (C1875 - 0 * ScanGxValue(C731)) * C919;
    const double C1877 =
        0.9305257363491 * xc_math::pow(rhoB, C693) * C1874 * C895 + (0.9305257363491 * C1876 + 0.);
    const double C1878 = (0.9305257363491 * xc_math::pow(rhoB, C693) * C1873 * C897 + C1877) * C922;
    const double C1879 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1880 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1881 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1882 = xc_math::pow(rhoB, C693) * (C1881 - 0 * ScanGxValue(C731)) * C919;
    const double C1883 =
        0.9305257363491 * xc_math::pow(rhoB, C693) * C1880 * C895 + (0.9305257363491 * C1882 + 0.);
    const double C1884 = (0.9305257363491 * xc_math::pow(rhoB, C693) * C1879 * C897 + C1883) * C935;
    const double C1885 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1886 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1887 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1888 = xc_math::pow(rhoB, C693) * (C1887 - 0 * ScanGxValue(C731)) * C919;
    const double C1889 =
        0.9305257363491 * xc_math::pow(rhoB, C693) * C1886 * C895 + (0.9305257363491 * C1888 + 0.);
    const double C1890 =
        C1884 + (0.9305257363491 * xc_math::pow(rhoB, C693) * C1885 * C897 + C1889);
    upper[23] = -(C1878 + C1890);

    const double C1891 = 2 * C896 * C939;
    const double C1892 = 0.5 * C1891;
    const double C1893 = -C1892;
    const double C1894 = xc_math::exp(C749) * C906 * C942 + xc_math::exp(C749) * C1893;
    const double C1895 = (C896 * C943 + C909 * C939) + C729 * C1894;
    const double C1896 = 0.1208304597359457 * C1895;
    const double C1897 = C1896;
    const double C1898 = 2 * C914 * C946 + 2 * C765 * C1897;
    const double C1899 = C1898;
    const double C1900 = 0.065 * C1899;
    const double C1901 = C1899;
    const double C1902 = ((C1900 / C773 + ((-C917) / xc_math::pow(C773, 2) -
                                           (-C918 * C771 * 2 * C773) / xc_math::pow(C773, 4)) *
                                              C950) -
                          C1901 * C771 / xc_math::pow(C773, 2)) -
                         C949 * C918 / xc_math::pow(C773, 2);
    const double C1903 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1904 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1905 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1906 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxValue(C731);
    const double C1907 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1906;
    const double C1908 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1909 = xc_math::pow(rhoB, C693) * (C1908 - 0 * ScanGxValue(C731)) * C919;
    const double C1910 =
        0.9305257363491 *
        ((xc_math::pow(rhoA, C693) * C1905 + xc_math::pow(rhoB, C693) * C1907) + C1909);
    const double C1911 = 0.9305257363491 * xc_math::pow(rhoB, C693) * C1904 * C895 + (C1910 + 0.);
    const double C1912 =
        (0.9305257363491 * xc_math::pow(rhoB, C693) * C1903 * C897 + C1911) * C1902;
    const double C1913 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1914 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1913;
    const double C1915 = ScanFxAlphaXD2(C721) * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1916 =
        xc_math::pow(rhoB, C693) * (ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 + C1915);
    const double C1917 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1918 =
        xc_math::pow(rhoB, C693) * (C1917 - ScanFxAlphaXD1(C721) * ScanGxValue(C731));
    const double C1919 = 0.9305257363491 * C1916 * C895 + (0.9305257363491 * C1918 * C919 + 0.);
    const double C1920 = (0.9305257363491 * xc_math::pow(rhoB, C693) * C1914 * C897 + C1919) * C938;
    const double C1921 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxD1(C731);
    const double C1922 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1921;
    const double C1923 = (0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXD1(C721)) * ScanGxValue(C731);
    const double C1924 =
        xc_math::pow(rhoB, C693) * (ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 + C1923);
    const double C1925 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1926 = xc_math::pow(rhoB, C693) * (C1925 - 0 * ScanGxValue(C731)) * C919;
    const double C1927 = 0.9305257363491 * xc_math::pow(rhoB, C693) * C1922 * C897 +
                         (0.9305257363491 * C1924 * C895 + (0.9305257363491 * C1926 + 0.));
    const double C1928 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxD1(C731);
    const double C1929 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1930 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1931 = xc_math::pow(rhoB, C693) * (C1930 - 0 * ScanGxValue(C731)) * C919;
    const double C1932 =
        0.9305257363491 * xc_math::pow(rhoB, C693) * C1929 * C895 + (0.9305257363491 * C1931 + 0.);
    const double C1933 =
        C1927 * C951 + (0.9305257363491 * xc_math::pow(rhoB, C693) * C1928 * C897 + C1932);
    upper[24] = -(C1912 + (C1920 + C1933));

    const double C1934 = 2 * xc_math::pow(C923, 2);
    const double C1935 = 0.5 * C1934;
    const double C1936 = -C1935;
    const double C1937 = xc_math::exp(C748) * xc_math::pow(C926, 2) + xc_math::exp(C748) * C1936;
    const double C1938 = (C923 * C927 + C927 * C923) + C728 * C1937;
    const double C1939 = 0.1208304597359457 * C1938;
    const double C1940 = C1939;
    const double C1941 = 2 * xc_math::pow(C930, 2) + 2 * C764 * C1940;
    const double C1942 = C1941;
    const double C1943 = 0.065 * C1942;
    const double C1944 = C1942;
    const double C1945 = ((C1943 / C772 + ((-C933) / xc_math::pow(C772, 2) -
                                           (-C934 * C770 * 2 * C772) / xc_math::pow(C772, 4)) *
                                              C934) -
                          C1944 * C770 / xc_math::pow(C772, 2)) -
                         C933 * C934 / xc_math::pow(C772, 2);
    const double C1946 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1947 =
        ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * ScanGxValue(C730);
    const double C1948 =
        ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 + C1947;
    const double C1949 = ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1950 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1951 = xc_math::pow(rhoA, C693) * (C1950 - 0 * ScanGxValue(C730)) * C935;
    const double C1952 =
        0.9305257363491 *
        ((xc_math::pow(rhoA, C693) * C1948 + xc_math::pow(rhoB, C693) * C1949) + C1951);
    const double C1953 = 0.9305257363491 * xc_math::pow(rhoA, C693) * C1946 * C922 + (C1952 + 0.);
    const double C1954 = ScanFxAlphaXD2(C720) * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1955 =
        xc_math::pow(rhoA, C693) * (ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 + C1954);
    const double C1956 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1957 =
        xc_math::pow(rhoA, C693) * (C1956 - ScanFxAlphaXD1(C720) * ScanGxValue(C730));
    const double C1958 = 0.9305257363491 * C1955 * C922 + (0.9305257363491 * C1957 * C935 + 0.);
    const double C1959 = (0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXD1(C720)) * ScanGxValue(C730);
    const double C1960 =
        xc_math::pow(rhoA, C693) * (ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 + C1959);
    const double C1961 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1962 = xc_math::pow(rhoA, C693) * (C1961 - 0 * ScanGxValue(C730)) * C935;
    const double C1963 = (0.9305257363491 * C1960 * C922 + (0.9305257363491 * C1962 + 0.)) * C935;
    const double C1964 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1965 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1966 = xc_math::pow(rhoA, C693) * (C1965 - 0 * ScanGxValue(C730)) * C935;
    const double C1967 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1964 * C922 + (0.9305257363491 * C1966 + 0.);
    upper[25] = -(C1953 * C1945 + (C1958 * C922 + (C1963 + C1967)));

    const double C1968 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1969 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1970 = xc_math::pow(rhoA, C693) * (C1969 - 0 * ScanGxValue(C730)) * C935;
    const double C1971 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1968 * C922 + (0.9305257363491 * C1970 + 0.);
    const double C1972 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1973 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1974 = xc_math::pow(rhoA, C693) * (C1973 - 0 * ScanGxValue(C730)) * C935;
    const double C1975 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1972 * C922 + (0.9305257363491 * C1974 + 0.);
    const double C1976 = ScanFxAlphaXD1(C720) * (1.174 - (C774 + 1.)) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1977 = ((0 * (1.174 - (C774 + 1.)) - ScanFxAlphaXValue(C720)) + 1) * 0;
    const double C1978 = xc_math::pow(rhoA, C693) * (C1977 - 0 * ScanGxValue(C730)) * C935;
    const double C1979 =
        0.9305257363491 * xc_math::pow(rhoA, C693) * C1976 * C922 + (0.9305257363491 * C1978 + 0.);
    upper[26] = -(C1971 * C938 + (C1975 * C951 + C1979));

    const double C1980 = 2 * xc_math::pow(C939, 2);
    const double C1981 = 0.5 * C1980;
    const double C1982 = -C1981;
    const double C1983 = xc_math::exp(C749) * xc_math::pow(C942, 2) + xc_math::exp(C749) * C1982;
    const double C1984 = (C939 * C943 + C943 * C939) + C729 * C1983;
    const double C1985 = 0.1208304597359457 * C1984;
    const double C1986 = C1985;
    const double C1987 = 2 * xc_math::pow(C946, 2) + 2 * C765 * C1986;
    const double C1988 = C1987;
    const double C1989 = 0.065 * C1988;
    const double C1990 = C1988;
    const double C1991 = ((C1989 / C773 + ((-C949) / xc_math::pow(C773, 2) -
                                           (-C950 * C771 * 2 * C773) / xc_math::pow(C773, 4)) *
                                              C950) -
                          C1990 * C771 / xc_math::pow(C773, 2)) -
                         C949 * C950 / xc_math::pow(C773, 2);
    const double C1992 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C1993 = ((C774 + ScanFxAlphaXValue(C720) * (1.174 - (C774 + 1.))) + 1.) * 0 +
                         0 * (1.174 - (C774 + 1.)) * ScanGxValue(C730);
    const double C1994 =
        ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * ScanGxValue(C731);
    const double C1995 =
        ((C775 + ScanFxAlphaXValue(C721) * (1.174 - (C775 + 1.))) + 1.) * 0 + C1994;
    const double C1996 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C1997 = xc_math::pow(rhoB, C693) * (C1996 - 0 * ScanGxValue(C731)) * C951;
    const double C1998 =
        0.9305257363491 *
        ((xc_math::pow(rhoA, C693) * C1993 + xc_math::pow(rhoB, C693) * C1995) + C1997);
    const double C1999 = 0.9305257363491 * xc_math::pow(rhoB, C693) * C1992 * C938 + (C1998 + 0.);
    const double C2000 = ScanFxAlphaXD2(C721) * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C2001 =
        xc_math::pow(rhoB, C693) * (ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 + C2000);
    const double C2002 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C2003 =
        xc_math::pow(rhoB, C693) * (C2002 - ScanFxAlphaXD1(C721) * ScanGxValue(C731));
    const double C2004 = 0.9305257363491 * C2001 * C938 + (0.9305257363491 * C2003 * C951 + 0.);
    const double C2005 = (0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXD1(C721)) * ScanGxValue(C731);
    const double C2006 =
        xc_math::pow(rhoB, C693) * (ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 + C2005);
    const double C2007 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C2008 = xc_math::pow(rhoB, C693) * (C2007 - 0 * ScanGxValue(C731)) * C951;
    const double C2009 = (0.9305257363491 * C2006 * C938 + (0.9305257363491 * C2008 + 0.)) * C951;
    const double C2010 = ScanFxAlphaXD1(C721) * (1.174 - (C775 + 1.)) * 0 +
                         0 * (1.174 - (C775 + 1.)) * ScanGxValue(C731);
    const double C2011 = ((0 * (1.174 - (C775 + 1.)) - ScanFxAlphaXValue(C721)) + 1) * 0;
    const double C2012 = xc_math::pow(rhoB, C693) * (C2011 - 0 * ScanGxValue(C731)) * C951;
    const double C2013 =
        0.9305257363491 * xc_math::pow(rhoB, C693) * C2010 * C938 + (0.9305257363491 * C2012 + 0.);
    upper[27] = -(C1999 * C1991 + (C2004 * C938 + (C2009 + C2013)));
}

} // namespace excgrid::device::kernels
