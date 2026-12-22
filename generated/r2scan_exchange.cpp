// excgrid codegen source: the r2SCAN meta-GGA exchange.
// Furness, Kaplan, Ning, Perdew and Sun, J. Phys. Chem. Lett. 11, 8208 (2020)
// and 11, 9248 (2020).

// Auto-generated file, do not modify
#include "excgrid/kernel.hpp"

// The excgrid meta-GGA kernel skeleton (fresh authorship; BSD-3-Clause).  Emits the
// order-1 kernel and the second-derivative tier, plus the third-derivative tier
// when the source is in the tranche: the contract's upper triangle and symmetric
// upper simplex over the caller's mask; the Tiny guards keep every expression
// finite, so no edge branches.

#include "excgrid/xc_device_qualifiers.hpp"

#include <cmath>
#include <limits>

namespace excgrid {

struct ExHelper2 {
    double v, d1, d2;
};

EXCGRID_HD inline ExHelper2 R2ScanFxAlphaX(double hA) noexcept {
    if (!(0. < hA))
    {
        return {std::exp(-0.667 * hA / (1. - hA)),
                -std::exp(-0.667 * hA / (1. - hA)) * (0.667 * (1. - hA) - -0.667 * hA) /
                    std::pow(1. - hA, 2),
                (std::pow(1. - hA, 2) * std::exp(-0.667 * hA / (1. - hA)) *
                     std::pow(0.667 * (1. - hA) - -0.667 * hA, 2) / std::pow(1. - hA, 2) +
                 std::exp(-0.667 * hA / (1. - hA)) * (0.667 * (1. - hA) - -0.667 * hA) * -2 *
                     (1. - hA)) /
                    std::pow(1. - hA, 4)};
    }
    if (!(2.5 < hA))
    {
        return {((((((1. - 0.667 * hA) - 0.4445555 * std::pow(hA, 2)) -
                    0.663086601049 * std::pow(hA, 3)) +
                   1.45129704449 * std::pow(hA, 4)) -
                  0.887998041597 * std::pow(hA, 5)) +
                 0.234528941479 * std::pow(hA, 6)) -
                    0.023185843322 * std::pow(hA, 7),
                (((5.80518817796 * std::pow(hA, 3) -
                   ((0.889111 * hA + 1.989259803147 * std::pow(hA, 2)) + 0.667)) -
                  4.439990207985 * std::pow(hA, 4)) +
                 1.407173648874 * std::pow(hA, 5)) -
                    0.162300903254 * std::pow(hA, 6),
                (((0.1741556453388e2 * std::pow(hA, 2) - (3.978519606294 * hA + 0.889111)) -
                  0.1775996083194e2 * std::pow(hA, 3)) +
                 7.03586824437 * std::pow(hA, 4)) -
                    0.973805419524 * std::pow(hA, 5)};
    }
    return {-1.24 * std::exp(0.8 / (1. - hA)),
            -0.992 * std::exp(0.8 / (1. - hA)) / std::pow(1. - hA, 2),
            -(std::pow(1. - hA, 2) * 0.7936 * std::exp(0.8 / (1. - hA)) / std::pow(1. - hA, 2) -
              0.992 * std::exp(0.8 / (1. - hA)) * -2 * (1. - hA)) /
                std::pow(1. - hA, 4)};
}

EXCGRID_HD inline double R2ScanFxAlphaXValue(double hA) noexcept {
    return R2ScanFxAlphaX(hA).v;
}

EXCGRID_HD inline double R2ScanFxAlphaXD1(double hA) noexcept {
    return R2ScanFxAlphaX(hA).d1;
}

EXCGRID_HD inline double R2ScanFxAlphaXD2(double hA) noexcept {
    return R2ScanFxAlphaX(hA).d2;
}

EXCGRID_HD inline ExHelper2 ScanGx(double hA) noexcept {
    if (!(0.6124980463393032e-5 < hA))
    {
        return {1., 0, 0};
    }
    return {1. - std::exp(-4.9479 * std::pow(hA, -1. / 4.)),
            std::exp(-4.9479 * std::pow(hA, -1. / 4.)) * -4.9479 * std::pow(hA, -5. / 4.) / 4.,
            (std::exp(-4.9479 * std::pow(hA, -1. / 4.)) * 0.247395e2 * std::pow(hA, -9. / 4.) / 4. -
             -4.9479 * std::pow(hA, -5. / 4.) * std::exp(-4.9479 * std::pow(hA, -1. / 4.)) *
                 -4.9479 * std::pow(hA, -5. / 4.) / 4.) /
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

XcKernelValue R2ScanExchange(double rhoA,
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

    const double C3039 = rhoA + 1e-16;
    const double C3040 = rhoB + 1e-16;
    const double C3041 = 2. / 3.;
    const double C3042 = 4. / 3.;
    const double C3043 = 5. / 3.;
    const double C3044 = 8. / 3.;
    const double C3045 = std::pow(Pi, 2);
    const double C3046 = 6. * C3045;
    const double C3047 = 8. * C3039;
    const double C3048 = 8. * C3040;
    const double C3049 = std::pow(C3039, C3044);
    const double C3050 = std::pow(C3040, C3044);
    const double C3051 = std::pow(C3046, C3041);
    const double C3052 = 3. * C3051;
    const double C3053 = C3051 * C3049;
    const double C3054 = C3051 * C3050;
    const double C3055 = 4. * C3053;
    const double C3056 = 4. * C3054;
    const double C3057 = C3055 + 1e-16;
    const double C3058 = C3056 + 1e-16;
    const double C3059 = 81. * C3057;
    const double C3060 = 81. * C3058;
    const double C3061 = sigmaAa / C3057;
    const double C3062 = sigmaBb / C3058;
    const double C3063 = std::pow(C3061, 2);
    const double C3064 = std::pow(C3062, 2);
    const double C3065 = C3063 / 0.016983563041;
    const double C3066 = C3064 / 0.016983563041;
    const double C3067 = -C3065;
    const double C3068 = -C3066;
    const double C3069 = std::exp(C3067);
    const double C3070 = std::exp(C3068);
    const double C3071 = -0.9786503113089013e1 * C3069;
    const double C3072 = -0.9786503113089013e1 * C3070;
    const double C3073 = C3071 + 10.;
    const double C3074 = C3072 + 10.;
    const double C3075 = C3073 * sigmaAa;
    const double C3076 = C3074 * sigmaBb;
    const double C3077 = 0.065 * C3075;
    const double C3078 = 0.065 * C3076;
    const double C3079 = C3075 / C3059;
    const double C3080 = C3076 / C3060;
    const double C3081 = C3079 + 0.065;
    const double C3082 = C3080 + 0.065;
    const double C3083 = C3057 * C3081;
    const double C3084 = C3058 * C3082;
    const double C3085 = 81. * C3083;
    const double C3086 = 81. * C3084;
    const double C3087 = C3077 / C3085;
    const double C3088 = C3078 / C3086;

    result.exc = -0.9305257363491 *
                 (std::pow(rhoA, C3042) *
                      ((C3087 + R2ScanFxAlphaXValue((tauA - sigmaAa / C3047) /
                                                    (std::pow(C3039, C3043) * C3052 / 10. +
                                                     0.001 * sigmaAa / C3047)) *
                                    (1.174 - (C3087 + 1.))) +
                       1.) *
                      ScanGxValue(C3061) +
                  std::pow(rhoB, C3042) *
                      ((C3088 + R2ScanFxAlphaXValue((tauB - sigmaBb / C3048) /
                                                    (std::pow(C3040, C3043) * C3052 / 10. +
                                                     0.001 * sigmaBb / C3048)) *
                                    (1.174 - (C3088 + 1.))) +
                       1.) *
                      ScanGxValue(C3062));

    const double C3090 = 1;
    const double C3091 = 8. * C3090;
    const double C3092 = C3044 * std::pow(C3039, C3044 - 1) * C3090;
    const double C3093 = C3051 * C3092;
    const double C3094 = 4. * C3093;
    const double C3095 = C3094;
    const double C3096 = 81. * C3095;
    const double C3097 = (-C3095 * sigmaAa) / std::pow(C3057, 2);
    const double C3098 = 2 * C3061 * C3097;
    const double C3099 = C3098 / 0.016983563041;
    const double C3100 = -C3099;
    const double C3101 = std::exp(C3067) * C3100;
    const double C3102 = -9.7865031130890129 * C3101;
    const double C3103 = C3102;
    const double C3104 = sigmaAa * C3103;
    const double C3105 = 0.065 * C3104;
    const double C3106 = C3104 / C3059 - C3096 * C3075 / std::pow(C3059, 2);
    const double C3107 = C3106;
    const double C3108 = C3081 * C3095 + C3057 * C3107;
    const double C3109 = 81. * C3108;
    const double C3110 = C3105 / C3085 - C3109 * C3077 / std::pow(C3085, 2);

    result.vrhoA = -(
        0.9305257363491 *
            (std::pow(rhoA, C3042) *
                 (((C3087 + R2ScanFxAlphaXValue(
                                (tauA - sigmaAa / C3047) /
                                (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047)) *
                                (1.174 - (C3087 + 1.))) +
                   1.) *
                      ScanGxD1(C3061) +
                  0 * (1.174 - (C3087 + 1.)) * ScanGxValue(C3061)) +
             std::pow(rhoB, C3042) *
                 (((C3088 + R2ScanFxAlphaXValue(
                                (tauB - sigmaBb / C3048) /
                                (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048)) *
                                (1.174 - (C3088 + 1.))) +
                   1.) *
                      0 +
                  0 * (1.174 - (C3088 + 1.)) * ScanGxValue(C3062))) *
            C3097 +
        (0.9305257363491 *
             (std::pow(rhoA, C3042) *
                  (((C3087 + R2ScanFxAlphaXValue(
                                 (tauA - sigmaAa / C3047) /
                                 (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047)) *
                                 (1.174 - (C3087 + 1.))) +
                    1.) *
                       0 +
                   (-R2ScanFxAlphaXD1(
                        (tauA - sigmaAa / C3047) /
                        (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047)) *
                    (tauA - sigmaAa / C3047) * C3043 * std::pow(C3039, C3043 - 1) * C3052 / 10.) /
                       std::pow(std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047, 2) *
                       (1.174 - (C3087 + 1.)) * ScanGxValue(C3061)) +
              std::pow(rhoB, C3042) *
                  (((C3088 + R2ScanFxAlphaXValue(
                                 (tauB - sigmaBb / C3048) /
                                 (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048)) *
                                 (1.174 - (C3088 + 1.))) +
                    1.) *
                       0 +
                   0 * (1.174 - (C3088 + 1.)) * ScanGxValue(C3062))) *
             C3090 +
         (0.9305257363491 *
              (std::pow(rhoA, C3042) *
                   (((C3087 + R2ScanFxAlphaXValue((tauA - sigmaAa / C3047) /
                                                  (std::pow(C3039, C3043) * C3052 / 10. +
                                                   0.001 * sigmaAa / C3047)) *
                                  (1.174 - (C3087 + 1.))) +
                     1.) *
                        0 +
                    R2ScanFxAlphaXD1(
                        (tauA - sigmaAa / C3047) /
                        (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047)) *
                        ((std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047) *
                             sigmaAa / std::pow(C3047, 2) -
                         (-(tauA - sigmaAa / C3047) * 0.001 * sigmaAa) / std::pow(C3047, 2)) /
                        std::pow(std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047,
                                 2) *
                        (1.174 - (C3087 + 1.)) * ScanGxValue(C3061)) +
               std::pow(rhoB, C3042) *
                   (((C3088 + R2ScanFxAlphaXValue((tauB - sigmaBb / C3048) /
                                                  (std::pow(C3040, C3043) * C3052 / 10. +
                                                   0.001 * sigmaBb / C3048)) *
                                  (1.174 - (C3088 + 1.))) +
                     1.) *
                        0 +
                    0 * (1.174 - (C3088 + 1.)) * ScanGxValue(C3062))) *
              C3091 +
          (0.9305257363491 *
               (std::pow(rhoA, C3042) *
                    (((C3087 + R2ScanFxAlphaXValue((tauA - sigmaAa / C3047) /
                                                   (std::pow(C3039, C3043) * C3052 / 10. +
                                                    0.001 * sigmaAa / C3047)) *
                                   (1.174 - (C3087 + 1.))) +
                      1.) *
                         0 +
                     ((0 * (1.174 - (C3087 + 1.)) -
                       R2ScanFxAlphaXValue(
                           (tauA - sigmaAa / C3047) /
                           (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047))) +
                      1) *
                         ScanGxValue(C3061)) +
                std::pow(rhoB, C3042) *
                    (((C3088 + R2ScanFxAlphaXValue((tauB - sigmaBb / C3048) /
                                                   (std::pow(C3040, C3043) * C3052 / 10. +
                                                    0.001 * sigmaBb / C3048)) *
                                   (1.174 - (C3088 + 1.))) +
                      1.) *
                         0 +
                     0 * (1.174 - (C3088 + 1.)) * ScanGxValue(C3062))) *
               C3110 +
           0.9305257363491 *
               ((std::pow(rhoA, C3042) *
                     (((C3087 + R2ScanFxAlphaXValue((tauA - sigmaAa / C3047) /
                                                    (std::pow(C3039, C3043) * C3052 / 10. +
                                                     0.001 * sigmaAa / C3047)) *
                                    (1.174 - (C3087 + 1.))) +
                       1.) *
                          0 +
                      0 * (1.174 - (C3087 + 1.)) * ScanGxValue(C3061)) +
                 C3042 * std::pow(rhoA, C3042 - 1) *
                     ((C3087 + R2ScanFxAlphaXValue((tauA - sigmaAa / C3047) /
                                                   (std::pow(C3039, C3043) * C3052 / 10. +
                                                    0.001 * sigmaAa / C3047)) *
                                   (1.174 - (C3087 + 1.))) +
                      1.) *
                     ScanGxValue(C3061)) +
                std::pow(rhoB, C3042) *
                    (((C3088 + R2ScanFxAlphaXValue((tauB - sigmaBb / C3048) /
                                                   (std::pow(C3040, C3043) * C3052 / 10. +
                                                    0.001 * sigmaBb / C3048)) *
                                   (1.174 - (C3088 + 1.))) +
                      1.) *
                         0 +
                     0 * (1.174 - (C3088 + 1.)) * ScanGxValue(C3062)))))));

    const double C3141 = 1;
    const double C3142 = 8. * C3141;
    const double C3143 = C3044 * std::pow(C3040, C3044 - 1) * C3141;
    const double C3144 = C3051 * C3143;
    const double C3145 = 4. * C3144;
    const double C3146 = C3145;
    const double C3147 = 81. * C3146;
    const double C3148 = (-C3146 * sigmaBb) / std::pow(C3058, 2);
    const double C3149 = 2 * C3062 * C3148;
    const double C3150 = C3149 / 0.016983563041;
    const double C3151 = -C3150;
    const double C3152 = std::exp(C3068) * C3151;
    const double C3153 = -9.7865031130890129 * C3152;
    const double C3154 = C3153;
    const double C3155 = sigmaBb * C3154;
    const double C3156 = 0.065 * C3155;
    const double C3157 = C3155 / C3060 - C3147 * C3076 / std::pow(C3060, 2);
    const double C3158 = C3157;
    const double C3159 = C3082 * C3146 + C3058 * C3158;
    const double C3160 = 81. * C3159;
    const double C3161 = C3156 / C3086 - C3160 * C3078 / std::pow(C3086, 2);

    result.vrhoB = -(
        0.9305257363491 *
            (std::pow(rhoA, C3042) *
                 (((C3087 + R2ScanFxAlphaXValue(
                                (tauA - sigmaAa / C3047) /
                                (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047)) *
                                (1.174 - (C3087 + 1.))) +
                   1.) *
                      0 +
                  0 * (1.174 - (C3087 + 1.)) * ScanGxValue(C3061)) +
             std::pow(rhoB, C3042) *
                 (((C3088 + R2ScanFxAlphaXValue(
                                (tauB - sigmaBb / C3048) /
                                (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048)) *
                                (1.174 - (C3088 + 1.))) +
                   1.) *
                      ScanGxD1(C3062) +
                  0 * (1.174 - (C3088 + 1.)) * ScanGxValue(C3062))) *
            C3148 +
        (0.9305257363491 *
             (std::pow(rhoA, C3042) *
                  (((C3087 + R2ScanFxAlphaXValue(
                                 (tauA - sigmaAa / C3047) /
                                 (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047)) *
                                 (1.174 - (C3087 + 1.))) +
                    1.) *
                       0 +
                   0 * (1.174 - (C3087 + 1.)) * ScanGxValue(C3061)) +
              std::pow(rhoB, C3042) *
                  (((C3088 + R2ScanFxAlphaXValue(
                                 (tauB - sigmaBb / C3048) /
                                 (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048)) *
                                 (1.174 - (C3088 + 1.))) +
                    1.) *
                       0 +
                   (-R2ScanFxAlphaXD1(
                        (tauB - sigmaBb / C3048) /
                        (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048)) *
                    (tauB - sigmaBb / C3048) * C3043 * std::pow(C3040, C3043 - 1) * C3052 / 10.) /
                       std::pow(std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048, 2) *
                       (1.174 - (C3088 + 1.)) * ScanGxValue(C3062))) *
             C3141 +
         (0.9305257363491 *
              (std::pow(rhoA, C3042) *
                   (((C3087 + R2ScanFxAlphaXValue((tauA - sigmaAa / C3047) /
                                                  (std::pow(C3039, C3043) * C3052 / 10. +
                                                   0.001 * sigmaAa / C3047)) *
                                  (1.174 - (C3087 + 1.))) +
                     1.) *
                        0 +
                    0 * (1.174 - (C3087 + 1.)) * ScanGxValue(C3061)) +
               std::pow(rhoB, C3042) *
                   (((C3088 + R2ScanFxAlphaXValue((tauB - sigmaBb / C3048) /
                                                  (std::pow(C3040, C3043) * C3052 / 10. +
                                                   0.001 * sigmaBb / C3048)) *
                                  (1.174 - (C3088 + 1.))) +
                     1.) *
                        0 +
                    R2ScanFxAlphaXD1(
                        (tauB - sigmaBb / C3048) /
                        (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048)) *
                        ((std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048) *
                             sigmaBb / std::pow(C3048, 2) -
                         (-(tauB - sigmaBb / C3048) * 0.001 * sigmaBb) / std::pow(C3048, 2)) /
                        std::pow(std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048,
                                 2) *
                        (1.174 - (C3088 + 1.)) * ScanGxValue(C3062))) *
              C3142 +
          (0.9305257363491 *
               (std::pow(rhoA, C3042) *
                    (((C3087 + R2ScanFxAlphaXValue((tauA - sigmaAa / C3047) /
                                                   (std::pow(C3039, C3043) * C3052 / 10. +
                                                    0.001 * sigmaAa / C3047)) *
                                   (1.174 - (C3087 + 1.))) +
                      1.) *
                         0 +
                     0 * (1.174 - (C3087 + 1.)) * ScanGxValue(C3061)) +
                std::pow(rhoB, C3042) *
                    (((C3088 + R2ScanFxAlphaXValue((tauB - sigmaBb / C3048) /
                                                   (std::pow(C3040, C3043) * C3052 / 10. +
                                                    0.001 * sigmaBb / C3048)) *
                                   (1.174 - (C3088 + 1.))) +
                      1.) *
                         0 +
                     ((0 * (1.174 - (C3088 + 1.)) -
                       R2ScanFxAlphaXValue(
                           (tauB - sigmaBb / C3048) /
                           (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048))) +
                      1) *
                         ScanGxValue(C3062))) *
               C3161 +
           0.9305257363491 *
               (std::pow(rhoA, C3042) *
                    (((C3087 + R2ScanFxAlphaXValue((tauA - sigmaAa / C3047) /
                                                   (std::pow(C3039, C3043) * C3052 / 10. +
                                                    0.001 * sigmaAa / C3047)) *
                                   (1.174 - (C3087 + 1.))) +
                      1.) *
                         0 +
                     0 * (1.174 - (C3087 + 1.)) * ScanGxValue(C3061)) +
                (std::pow(rhoB, C3042) *
                     (((C3088 + R2ScanFxAlphaXValue((tauB - sigmaBb / C3048) /
                                                    (std::pow(C3040, C3043) * C3052 / 10. +
                                                     0.001 * sigmaBb / C3048)) *
                                    (1.174 - (C3088 + 1.))) +
                       1.) *
                          0 +
                      0 * (1.174 - (C3088 + 1.)) * ScanGxValue(C3062)) +
                 C3042 * std::pow(rhoB, C3042 - 1) *
                     ((C3088 + R2ScanFxAlphaXValue((tauB - sigmaBb / C3048) /
                                                   (std::pow(C3040, C3043) * C3052 / 10. +
                                                    0.001 * sigmaBb / C3048)) *
                                   (1.174 - (C3088 + 1.))) +
                      1.) *
                     ScanGxValue(C3062)))))));

    const double C3192 = 1 / C3057;
    const double C3193 = 2 * C3061 * C3192;
    const double C3194 = C3193 / 0.016983563041;
    const double C3195 = -C3194;
    const double C3196 = std::exp(C3067) * C3195;
    const double C3197 = -9.7865031130890129 * C3196;
    const double C3198 = C3197;
    const double C3199 = C3073 + sigmaAa * C3198;
    const double C3200 = 0.065 * C3199;
    const double C3201 = C3199 / C3059;
    const double C3202 = C3201;
    const double C3203 = C3057 * C3202;
    const double C3204 = 81. * C3203;
    const double C3205 = C3200 / C3085 - C3204 * C3077 / std::pow(C3085, 2);

    result.vsigmaAa = -(
        0.9305257363491 *
            (std::pow(rhoA, C3042) *
                 (((C3087 + R2ScanFxAlphaXValue(
                                (tauA - sigmaAa / C3047) /
                                (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047)) *
                                (1.174 - (C3087 + 1.))) +
                   1.) *
                      ScanGxD1(C3061) +
                  0 * (1.174 - (C3087 + 1.)) * ScanGxValue(C3061)) +
             std::pow(rhoB, C3042) *
                 (((C3088 + R2ScanFxAlphaXValue(
                                (tauB - sigmaBb / C3048) /
                                (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048)) *
                                (1.174 - (C3088 + 1.))) +
                   1.) *
                      0 +
                  0 * (1.174 - (C3088 + 1.)) * ScanGxValue(C3062))) *
            C3192 +
        (0.9305257363491 *
             (std::pow(rhoA, C3042) *
                  (((C3087 + R2ScanFxAlphaXValue(
                                 (tauA - sigmaAa / C3047) /
                                 (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047)) *
                                 (1.174 - (C3087 + 1.))) +
                    1.) *
                       0 +
                   ((0 * (1.174 - (C3087 + 1.)) -
                     R2ScanFxAlphaXValue(
                         (tauA - sigmaAa / C3047) /
                         (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047))) +
                    1) *
                       ScanGxValue(C3061)) +
              std::pow(rhoB, C3042) *
                  (((C3088 + R2ScanFxAlphaXValue(
                                 (tauB - sigmaBb / C3048) /
                                 (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048)) *
                                 (1.174 - (C3088 + 1.))) +
                    1.) *
                       0 +
                   0 * (1.174 - (C3088 + 1.)) * ScanGxValue(C3062))) *
             C3205 +
         0.9305257363491 *
             (std::pow(rhoA, C3042) *
                  (((C3087 + R2ScanFxAlphaXValue(
                                 (tauA - sigmaAa / C3047) /
                                 (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047)) *
                                 (1.174 - (C3087 + 1.))) +
                    1.) *
                       0 +
                   R2ScanFxAlphaXD1(
                       (tauA - sigmaAa / C3047) /
                       (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047)) *
                       ((-(std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047)) /
                            C3047 -
                        0.001 * (tauA - sigmaAa / C3047) / C3047) /
                       std::pow(std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047, 2) *
                       (1.174 - (C3087 + 1.)) * ScanGxValue(C3061)) +
              std::pow(rhoB, C3042) *
                  (((C3088 + R2ScanFxAlphaXValue(
                                 (tauB - sigmaBb / C3048) /
                                 (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048)) *
                                 (1.174 - (C3088 + 1.))) +
                    1.) *
                       0 +
                   0 * (1.174 - (C3088 + 1.)) * ScanGxValue(C3062)))));

    result.vsigmaAb = -0.9305257363491 *
                      (std::pow(rhoA, C3042) *
                           (((C3087 + R2ScanFxAlphaXValue((tauA - sigmaAa / C3047) /
                                                          (std::pow(C3039, C3043) * C3052 / 10. +
                                                           0.001 * sigmaAa / C3047)) *
                                          (1.174 - (C3087 + 1.))) +
                             1.) *
                                0 +
                            0 * (1.174 - (C3087 + 1.)) * ScanGxValue(C3061)) +
                       std::pow(rhoB, C3042) *
                           (((C3088 + R2ScanFxAlphaXValue((tauB - sigmaBb / C3048) /
                                                          (std::pow(C3040, C3043) * C3052 / 10. +
                                                           0.001 * sigmaBb / C3048)) *
                                          (1.174 - (C3088 + 1.))) +
                             1.) *
                                0 +
                            0 * (1.174 - (C3088 + 1.)) * ScanGxValue(C3062)));

    const double C3206 = 1 / C3058;
    const double C3207 = 2 * C3062 * C3206;
    const double C3208 = C3207 / 0.016983563041;
    const double C3209 = -C3208;
    const double C3210 = std::exp(C3068) * C3209;
    const double C3211 = -9.7865031130890129 * C3210;
    const double C3212 = C3211;
    const double C3213 = C3074 + sigmaBb * C3212;
    const double C3214 = 0.065 * C3213;
    const double C3215 = C3213 / C3060;
    const double C3216 = C3215;
    const double C3217 = C3058 * C3216;
    const double C3218 = 81. * C3217;
    const double C3219 = C3214 / C3086 - C3218 * C3078 / std::pow(C3086, 2);

    result.vsigmaBb = -(
        0.9305257363491 *
            (std::pow(rhoA, C3042) *
                 (((C3087 + R2ScanFxAlphaXValue(
                                (tauA - sigmaAa / C3047) /
                                (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047)) *
                                (1.174 - (C3087 + 1.))) +
                   1.) *
                      0 +
                  0 * (1.174 - (C3087 + 1.)) * ScanGxValue(C3061)) +
             std::pow(rhoB, C3042) *
                 (((C3088 + R2ScanFxAlphaXValue(
                                (tauB - sigmaBb / C3048) /
                                (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048)) *
                                (1.174 - (C3088 + 1.))) +
                   1.) *
                      ScanGxD1(C3062) +
                  0 * (1.174 - (C3088 + 1.)) * ScanGxValue(C3062))) *
            C3206 +
        (0.9305257363491 *
             (std::pow(rhoA, C3042) *
                  (((C3087 + R2ScanFxAlphaXValue(
                                 (tauA - sigmaAa / C3047) /
                                 (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047)) *
                                 (1.174 - (C3087 + 1.))) +
                    1.) *
                       0 +
                   0 * (1.174 - (C3087 + 1.)) * ScanGxValue(C3061)) +
              std::pow(rhoB, C3042) *
                  (((C3088 + R2ScanFxAlphaXValue(
                                 (tauB - sigmaBb / C3048) /
                                 (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048)) *
                                 (1.174 - (C3088 + 1.))) +
                    1.) *
                       0 +
                   ((0 * (1.174 - (C3088 + 1.)) -
                     R2ScanFxAlphaXValue(
                         (tauB - sigmaBb / C3048) /
                         (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048))) +
                    1) *
                       ScanGxValue(C3062))) *
             C3219 +
         0.9305257363491 *
             (std::pow(rhoA, C3042) *
                  (((C3087 + R2ScanFxAlphaXValue(
                                 (tauA - sigmaAa / C3047) /
                                 (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047)) *
                                 (1.174 - (C3087 + 1.))) +
                    1.) *
                       0 +
                   0 * (1.174 - (C3087 + 1.)) * ScanGxValue(C3061)) +
              std::pow(rhoB, C3042) *
                  (((C3088 + R2ScanFxAlphaXValue(
                                 (tauB - sigmaBb / C3048) /
                                 (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048)) *
                                 (1.174 - (C3088 + 1.))) +
                    1.) *
                       0 +
                   R2ScanFxAlphaXD1(
                       (tauB - sigmaBb / C3048) /
                       (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048)) *
                       ((-(std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048)) /
                            C3048 -
                        0.001 * (tauB - sigmaBb / C3048) / C3048) /
                       std::pow(std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048, 2) *
                       (1.174 - (C3088 + 1.)) * ScanGxValue(C3062)))));

    result.vtauA =
        -0.9305257363491 *
        (std::pow(rhoA, C3042) *
             (((C3087 + R2ScanFxAlphaXValue(
                            (tauA - sigmaAa / C3047) /
                            (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047)) *
                            (1.174 - (C3087 + 1.))) +
               1.) *
                  0 +
              R2ScanFxAlphaXD1((tauA - sigmaAa / C3047) /
                               (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047)) /
                  (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047) *
                  (1.174 - (C3087 + 1.)) * ScanGxValue(C3061)) +
         std::pow(rhoB, C3042) *
             (((C3088 + R2ScanFxAlphaXValue(
                            (tauB - sigmaBb / C3048) /
                            (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048)) *
                            (1.174 - (C3088 + 1.))) +
               1.) *
                  0 +
              0 * (1.174 - (C3088 + 1.)) * ScanGxValue(C3062)));

    result.vtauB =
        -0.9305257363491 *
        (std::pow(rhoA, C3042) *
             (((C3087 + R2ScanFxAlphaXValue(
                            (tauA - sigmaAa / C3047) /
                            (std::pow(C3039, C3043) * C3052 / 10. + 0.001 * sigmaAa / C3047)) *
                            (1.174 - (C3087 + 1.))) +
               1.) *
                  0 +
              0 * (1.174 - (C3087 + 1.)) * ScanGxValue(C3061)) +
         std::pow(rhoB, C3042) *
             (((C3088 + R2ScanFxAlphaXValue(
                            (tauB - sigmaBb / C3048) /
                            (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048)) *
                            (1.174 - (C3088 + 1.))) +
               1.) *
                  0 +
              R2ScanFxAlphaXD1((tauB - sigmaBb / C3048) /
                               (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048)) /
                  (std::pow(C3040, C3043) * C3052 / 10. + 0.001 * sigmaBb / C3048) *
                  (1.174 - (C3088 + 1.)) * ScanGxValue(C3062)));

    return result;
}

void R2ScanExchangeSecondDerivatives(double rhoA,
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

    const double C684 = rhoA + 1e-16;
    const double C685 = rhoB + 1e-16;
    const double C686 = 2. / 3.;
    const double C687 = 4. / 3.;
    const double C688 = 5. / 3.;
    const double C689 = 8. / 3.;
    const double C690 = std::pow(Pi, 2);
    const double C691 = 6. * C690;
    const double C692 = 8. * C684;
    const double C693 = 8. * C685;
    const double C694 = std::pow(C684, C689);
    const double C695 = std::pow(C685, C689);
    const double C696 = std::pow(C691, C686);
    const double C697 = 3. * C696;
    const double C698 = C696 * C694;
    const double C699 = C696 * C695;
    const double C700 = 4. * C698;
    const double C701 = 4. * C699;
    const double C702 = C700 + 1e-16;
    const double C703 = C701 + 1e-16;
    const double C704 = 81. * C702;
    const double C705 = 81. * C703;
    const double C706 = sigmaAa / C702;
    const double C707 = sigmaBb / C703;
    const double C708 = std::pow(C706, 2);
    const double C709 = std::pow(C707, 2);
    const double C710 = C708 / 0.016983563041;
    const double C711 = C709 / 0.016983563041;
    const double C712 = -C710;
    const double C713 = -C711;
    const double C714 = std::exp(C712);
    const double C715 = std::exp(C713);
    const double C716 = -0.9786503113089013e1 * C714;
    const double C717 = -0.9786503113089013e1 * C715;
    const double C718 = C716 + 10.;
    const double C719 = C717 + 10.;
    const double C720 = C718 * sigmaAa;
    const double C721 = C719 * sigmaBb;
    const double C722 = 0.065 * C720;
    const double C723 = 0.065 * C721;
    const double C724 = C720 / C704;
    const double C725 = C721 / C705;
    const double C726 = C724 + 0.065;
    const double C727 = C725 + 0.065;
    const double C728 = C702 * C726;
    const double C729 = C703 * C727;
    const double C730 = 81. * C728;
    const double C731 = 81. * C729;
    const double C732 = C722 / C730;
    const double C733 = C723 / C731;
    const double C738 = 1;
    const double C739 = 8. * C738;
    const double C740 = C689 * std::pow(C684, C689 - 1) * C738;
    const double C741 = C696 * C740;
    const double C742 = 4. * C741;
    const double C743 = C742;
    const double C744 = 81. * C743;
    const double C745 = (-C743 * sigmaAa) / std::pow(C702, 2);
    const double C746 = 2 * C706 * C745;
    const double C747 = C746 / 0.016983563041;
    const double C748 = -C747;
    const double C749 = std::exp(C712) * C748;
    const double C750 = -9.7865031130890129 * C749;
    const double C751 = C750;
    const double C752 = sigmaAa * C751;
    const double C753 = 0.065 * C752;
    const double C754 = C752 / C704 - C744 * C720 / std::pow(C704, 2);
    const double C755 = C754;
    const double C756 = C726 * C743 + C702 * C755;
    const double C757 = 81. * C756;
    const double C758 = C753 / C730 - C757 * C722 / std::pow(C730, 2);
    const double C808 = C689 * (C689 - 1) * std::pow(C684, C689 - 2) * std::pow(C738, 2);
    const double C809 = C696 * C808;
    const double C810 = 4. * C809;
    const double C811 = C810;
    const double C812 = 81. * C811;
    const double C813 =
        C743 * C743 * sigmaAa * 2 * C702 / std::pow(C702, 4) - C811 * sigmaAa / std::pow(C702, 2);
    const double C814 = 2 * std::pow(C745, 2) + 2 * C706 * C813;
    const double C815 = C814 / 0.016983563041;
    const double C816 = -C815;
    const double C817 = std::exp(C712) * std::pow(C748, 2) + std::exp(C712) * C816;
    const double C818 = -9.7865031130890129 * C817;
    const double C819 = C818;
    const double C820 = sigmaAa * C819;
    const double C821 = 0.065 * C820;
    const double C822 =
        ((C820 / C704 +
          ((-C752) / std::pow(C704, 2) - (-C744 * C720 * 2 * C704) / std::pow(C704, 4)) * C744) -
         C812 * C720 / std::pow(C704, 2)) -
        C752 * C744 / std::pow(C704, 2);
    const double C823 = C822;
    const double C824 = ((C743 * C755 + C726 * C811) + C755 * C743) + C702 * C823;
    const double C825 = 81. * C824;
    const double C826 =
        ((C821 / C730 +
          ((-C753) / std::pow(C730, 2) - (-C757 * C722 * 2 * C730) / std::pow(C730, 4)) * C757) -
         C825 * C722 / std::pow(C730, 2)) -
        C753 * C757 / std::pow(C730, 2);
    const double C827 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C828 = R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C827) * (1.174 - (C732 + 1.));
    const double C829 = ((C732 + C828) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C830 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C831 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C832 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C830) * C831;
    const double C833 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C834 = (-C832 / 10.) / std::pow(C833, 2) * (1.174 - (C732 + 1.));
    const double C835 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C836 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C837 =
        ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C835 / (10. * std::pow(C836, 2));
    const double C838 = 0.9305257363491 * std::pow(rhoA, C687) * (C834 * 0 - C837) * C738;
    const double C839 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C840 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C841 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C842 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C839) *
                        (C840 * sigmaAa / std::pow(C692, 2) - C841);
    const double C843 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C844 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C845 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C846 = (1.174 - (C732 + 1.)) * 0 * (C844 * sigmaAa / std::pow(C692, 2) - C845);
    const double C847 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C848 = C842 / std::pow(C843, 2) * (1.174 - (C732 + 1.)) * 0 +
                        ScanGxValue(C706) * C846 / std::pow(C847, 2);
    const double C849 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C850 = R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C849) * (1.174 - (C732 + 1.));
    const double C851 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C852 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C851);
    const double C853 =
        std::pow(rhoA, C687) * (((C732 + C850) + 1.) * 0 + (C852 + 1) * ScanGxValue(C706));
    const double C854 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C855 = R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C854) * (1.174 - (C733 + 1.));
    const double C856 = ((C733 + C855) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C857 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C858 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C857);
    const double C859 = std::pow(rhoA, C687) * ((C858 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C860 = 0.9305257363491 * ((C853 + std::pow(rhoB, C687) * C856) + C859 * C758);
    const double C861 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C862 = R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C861) * (1.174 - (C732 + 1.));
    const double C863 = ((C732 + C862) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C864 = 0.9305257363491 * C687 * std::pow(rhoA, C687 - 1) * C863;
    const double C865 = 0.9305257363491 * std::pow(rhoA, C687) * C848 * C739 + (C860 + C864);
    const double C866 = 0.9305257363491 * std::pow(rhoA, C687) * C829 * C745 + (C838 + C865);
    const double C867 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C868 = R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C867) * (1.174 - (C732 + 1.));
    const double C869 =
        ((C732 + C868) + 1.) * ScanGxD1(C706) + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C870 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C871 = R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C870) * (1.174 - (C733 + 1.));
    const double C872 = ((C733 + C871) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C873 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C874 = R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C873) * (1.174 - (C732 + 1.));
    const double C875 = ((C732 + C874) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C876 = (std::pow(rhoA, C687) * C869 + std::pow(rhoB, C687) * C872) +
                        std::pow(rhoA, C687) * C875 * C745;
    const double C877 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C878 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C879 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C877) * C878;
    const double C880 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C881 = (-C879 / 10.) / std::pow(C880, 2) * (1.174 - (C732 + 1.));
    const double C882 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C883 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C884 =
        ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C882 / (10. * std::pow(C883, 2));
    const double C885 = 0.9305257363491 * std::pow(rhoA, C687) * (C881 * 0 - C884) * C738;
    const double C886 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C887 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C888 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C889 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C886) *
                        (C887 * sigmaAa / std::pow(C692, 2) - C888);
    const double C890 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C891 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C892 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C893 = (1.174 - (C732 + 1.)) * 0 * (C891 * sigmaAa / std::pow(C692, 2) - C892);
    const double C894 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C895 = C889 / std::pow(C890, 2) * (1.174 - (C732 + 1.)) * 0 +
                        ScanGxValue(C706) * C893 / std::pow(C894, 2);
    const double C896 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C897 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C896);
    const double C898 = std::pow(rhoA, C687) * ((C897 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C899 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C900 = R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C899) * (1.174 - (C732 + 1.));
    const double C901 = ((C732 + C900) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C902 = 0.9305257363491 * C687 * std::pow(rhoA, C687 - 1) * C901;
    const double C903 = 0.9305257363491 * std::pow(rhoA, C687) * C895 * C739 +
                        (0.9305257363491 * C898 * C758 + C902);
    const double C904 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C905 = R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C904) * (1.174 - (C732 + 1.));
    const double C906 =
        ((C732 + C905) + 1.) * ScanGxD2(C706) + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C907 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C908 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C909 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C907) * C908;
    const double C910 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C911 = (-C909 / 10.) / std::pow(C910, 2) * (1.174 - (C732 + 1.));
    const double C912 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C913 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C914 =
        ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C912 / (10. * std::pow(C913, 2));
    const double C915 = std::pow(rhoA, C687) * (C911 * ScanGxD1(C706) - C914) * C738;
    const double C916 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C917 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C918 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C919 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C916) *
                        (C917 * sigmaAa / std::pow(C692, 2) - C918);
    const double C920 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C921 = C919 / std::pow(C920, 2) * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C922 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C923 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C924 = (1.174 - (C732 + 1.)) * 0 * (C922 * sigmaAa / std::pow(C692, 2) - C923);
    const double C925 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C926 =
        std::pow(rhoA, C687) * (C921 + ScanGxValue(C706) * C924 / std::pow(C925, 2));
    const double C927 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C928 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C927);
    const double C929 =
        std::pow(rhoA, C687) * ((C928 + 1) * ScanGxD1(C706) - 0 * ScanGxValue(C706));
    const double C930 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C931 = R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C930) * (1.174 - (C732 + 1.));
    const double C932 =
        ((C732 + C931) + 1.) * ScanGxD1(C706) + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C933 = 0.9305257363491 * C687 * std::pow(rhoA, C687 - 1) * C932;
    const double C934 = 0.9305257363491 * C926 * C739 + (0.9305257363491 * C929 * C758 + C933);
    const double C935 =
        0.9305257363491 * std::pow(rhoA, C687) * C906 * C745 + (0.9305257363491 * C915 + C934);
    const double C936 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C937 = R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C936) * (1.174 - (C732 + 1.));
    const double C938 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C939 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C940 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C938) * C939;
    const double C941 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C942 = (-C940 / 10.) / std::pow(C941, 2) * (1.174 - (C732 + 1.));
    const double C943 = std::pow(rhoA, C687) * (((C732 + C937) + 1.) * 0 + C942 * ScanGxD1(C706));
    const double C944 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C945 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C946 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C944) * C945;
    const double C947 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C948 = (-C946 / 10.) / std::pow(C947, 2) * (1.174 - (C732 + 1.));
    const double C949 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C950 = C949 * 2 * C688 * std::pow(C684, C688 - 1) * C697;
    const double C951 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C952 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C953 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C951) * C952;
    const double C954 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C955 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C956 = C688 * (C688 - 1) * std::pow(C684, C688 - 2) * C697;
    const double C957 =
        R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C955) * (tauA - sigmaAa / C692) * C956;
    const double C958 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C959 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C960 = R2ScanFxAlphaXD2((tauA - sigmaAa / C692) / C958) * C959;
    const double C961 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C962 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C963 = std::pow(C954, 2) * (C957 + (-C960 / 10.) / std::pow(C961, 2) * C962);
    const double C964 = (1.174 - (C732 + 1.)) * (C950 * C953 / 100. - C963 / 10.);
    const double C965 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C966 =
        std::pow(rhoA, C687) * (C948 * 0 + ScanGxValue(C706) * C964 / std::pow(C965, 4));
    const double C967 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C968 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C969 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C970 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C967) *
                        (C968 * sigmaAa / std::pow(C692, 2) - C969);
    const double C971 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C972 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C973 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C974 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C973) * sigmaAa * C688 *
                        std::pow(C684, C688 - 1) * C697;
    const double C975 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C976 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C977 = R2ScanFxAlphaXD2((tauA - sigmaAa / C692) / C975) * C976;
    const double C978 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C979 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C980 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C981 =
        (-C977 / 10.) / std::pow(C978, 2) * (C979 * sigmaAa / std::pow(C692, 2) - C980);
    const double C982 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C983 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C984 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C985 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C982) *
                        (C983 * sigmaAa / std::pow(C692, 2) - C984);
    const double C986 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C987 = C986 * 2 * C688 * std::pow(C684, C688 - 1) * C697;
    const double C988 =
        std::pow(C972, 2) * (C974 / (10. * std::pow(C692, 2)) + C981) - C985 * C987 / 10.;
    const double C989 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C990 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * C988 / std::pow(C989, 4);
    const double C991 = C970 / std::pow(C971, 2) * (1.174 - (C732 + 1.)) * 0 + C990;
    const double C992 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C993 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C992);
    const double C994 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C995 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C996 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C994) * C995;
    const double C997 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C998 = (-C996 / 10.) / std::pow(C997, 2) * ScanGxValue(C706);
    const double C999 = 0.9305257363491 * std::pow(rhoA, C687) * ((C993 + 1) * 0 - C998) * C758;
    const double C1000 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1001 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1000) * (1.174 - (C732 + 1.));
    const double C1002 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1003 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1004 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1002) * C1003;
    const double C1005 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1006 = (-C1004 / 10.) / std::pow(C1005, 2) * (1.174 - (C732 + 1.));
    const double C1007 =
        C687 * std::pow(rhoA, C687 - 1) * (((C732 + C1001) + 1.) * 0 + C1006 * ScanGxValue(C706));
    const double C1008 =
        0.9305257363491 * std::pow(rhoA, C687) * C991 * C739 + (C999 + 0.9305257363491 * C1007);
    const double C1009 = 0.9305257363491 * C943 * C745 + (0.9305257363491 * C966 * C738 + C1008);
    const double C1010 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1011 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1010) * (1.174 - (C732 + 1.));
    const double C1012 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1013 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1014 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1015 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1012) *
                         (C1013 * sigmaAa / std::pow(C692, 2) - C1014);
    const double C1016 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1017 = C1015 / std::pow(C1016, 2) * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C1018 =
        0.9305257363491 * std::pow(rhoA, C687) * (((C732 + C1011) + 1.) * 0 + C1017) * C745;
    const double C1019 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1020 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1021 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1019) * C1020;
    const double C1022 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1023 = (-C1021 / 10.) / std::pow(C1022, 2) * (1.174 - (C732 + 1.));
    const double C1024 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1025 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1026 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1027 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1025) * C1026;
    const double C1028 = C1024 * -0.002 * sigmaAa * C1027 / (10. * std::pow(C692, 2));
    const double C1029 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1030 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1031 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1030) * C688 *
                         std::pow(C684, C688 - 1) * C697 * sigmaAa;
    const double C1032 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1033 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1034 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1035 = R2ScanFxAlphaXD2((tauA - sigmaAa / C692) / C1032) *
                         (C1033 * sigmaAa / std::pow(C692, 2) - C1034);
    const double C1036 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1037 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1038 = C1031 / std::pow(C692, 2) + C1035 / std::pow(C1036, 2) * C1037;
    const double C1039 = (1.174 - (C732 + 1.)) * (C1028 - std::pow(C1029, 2) * C1038 / 10.);
    const double C1040 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1041 =
        std::pow(rhoA, C687) * (C1023 * 0 + ScanGxValue(C706) * C1039 / std::pow(C1040, 4));
    const double C1042 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1043 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1044 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1045 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1042) *
                         (C1043 * sigmaAa / std::pow(C692, 2) - C1044);
    const double C1046 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1047 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1048 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1049 = (-std::pow(C692, 2) * 0.001 * std::pow(sigmaAa, 2)) / std::pow(C692, 2);
    const double C1050 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1051 = (C1049 - C1050 * sigmaAa * 2 * C692) / std::pow(C692, 4);
    const double C1052 = (tauA - sigmaAa / C692) * 0.001 * sigmaAa * 2 * C692;
    const double C1053 = std::pow(C692, 2) * 0.001 * std::pow(sigmaAa, 2) / std::pow(C692, 2);
    const double C1054 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1048) *
                         (C1051 - (C1052 - C1053) / std::pow(C692, 4));
    const double C1055 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1056 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1057 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1058 = R2ScanFxAlphaXD2((tauA - sigmaAa / C692) / C1055) *
                         (C1056 * sigmaAa / std::pow(C692, 2) - C1057);
    const double C1059 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1060 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1061 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1062 = C1058 / std::pow(C1059, 2) * (C1060 * sigmaAa / std::pow(C692, 2) - C1061);
    const double C1063 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1064 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1065 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1066 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1063) *
                         (C1064 * sigmaAa / std::pow(C692, 2) - C1065);
    const double C1067 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1068 =
        std::pow(C1047, 2) * (C1054 + C1062) - C1066 * C1067 * -0.002 * sigmaAa / std::pow(C692, 2);
    const double C1069 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1070 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * C1068 / std::pow(C1069, 4);
    const double C1071 = C1045 / std::pow(C1046, 2) * (1.174 - (C732 + 1.)) * 0 + C1070;
    const double C1072 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1073 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1072);
    const double C1074 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1075 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1076 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1077 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1074) *
                         (C1075 * sigmaAa / std::pow(C692, 2) - C1076);
    const double C1078 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1079 = (C1073 + 1) * 0 - C1077 / std::pow(C1078, 2) * ScanGxValue(C706);
    const double C1080 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1081 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1080) * (1.174 - (C732 + 1.));
    const double C1082 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1083 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1084 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1085 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1082) *
                         (C1083 * sigmaAa / std::pow(C692, 2) - C1084);
    const double C1086 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1087 = C1085 / std::pow(C1086, 2) * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1088 = C687 * std::pow(rhoA, C687 - 1) * (((C732 + C1081) + 1.) * 0 + C1087);
    const double C1089 =
        0.9305257363491 * std::pow(rhoA, C687) * C1079 * C758 + 0.9305257363491 * C1088;
    const double C1090 = 0.9305257363491 * C1041 * C738 +
                         (0.9305257363491 * std::pow(rhoA, C687) * C1071 * C739 + C1089);
    const double C1091 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1092 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1091) * (1.174 - (C732 + 1.));
    const double C1093 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1094 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1093);
    const double C1095 =
        std::pow(rhoA, C687) * (((C732 + C1092) + 1.) * 0 + (C1094 + 1) * ScanGxD1(C706));
    const double C1096 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1097 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1098 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1096) * C1097;
    const double C1099 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1100 = (-C1098 / 10.) / std::pow(C1099, 2) * (1.174 - (C732 + 1.));
    const double C1101 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1102 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1103 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1101) * C1102;
    const double C1104 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1105 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1106 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1107 = (1.174 - (C732 + 1.)) * 0 * C1105 / (10. * std::pow(C1106, 2));
    const double C1108 = (C1103 / (10. * std::pow(C1104, 2)) - C1107) * ScanGxValue(C706);
    const double C1109 = 0.9305257363491 * std::pow(rhoA, C687) * (C1100 * 0 + C1108) * C738;
    const double C1110 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1111 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1112 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1113 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1110) *
                         (C1111 * sigmaAa / std::pow(C692, 2) - C1112);
    const double C1114 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1115 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1116 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1117 = (1.174 - (C732 + 1.)) * 0 * (C1115 * sigmaAa / std::pow(C692, 2) - C1116);
    const double C1118 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1119 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1120 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1121 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1122 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1119) *
                         (C1120 * sigmaAa / std::pow(C692, 2) - C1121);
    const double C1123 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1124 =
        (C1117 / std::pow(C1118, 2) - C1122 / std::pow(C1123, 2)) * ScanGxValue(C706);
    const double C1125 = C1113 / std::pow(C1114, 2) * (1.174 - (C732 + 1.)) * 0 + C1124;
    const double C1126 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1127 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1126);
    const double C1128 = std::pow(rhoA, C687) * ((C1127 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C1129 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1130 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1129) * (1.174 - (C732 + 1.));
    const double C1131 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1132 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1131);
    const double C1133 = C687 * std::pow(rhoA, C687 - 1) *
                         (((C732 + C1130) + 1.) * 0 + (C1132 + 1) * ScanGxValue(C706));
    const double C1134 = 0.9305257363491 * std::pow(rhoA, C687) * C1125 * C739 +
                         (0.9305257363491 * C1128 * C758 + 0.9305257363491 * C1133);
    const double C1135 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1136 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1135) * (1.174 - (C732 + 1.));
    const double C1137 = ((C732 + C1136) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C1138 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1139 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1138) * (1.174 - (C732 + 1.));
    const double C1140 =
        ((C732 + C1139) + 1.) * ScanGxD1(C706) + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1141 = std::pow(rhoA, C687) * C1137 + C687 * std::pow(rhoA, C687 - 1) * C1140;
    const double C1142 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1143 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1144 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1142) * C1143;
    const double C1145 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1146 = (-C1144 / 10.) / std::pow(C1145, 2) * (1.174 - (C732 + 1.));
    const double C1147 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1148 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1149 =
        ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C1147 / (10. * std::pow(C1148, 2));
    const double C1150 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1151 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1150) * (1.174 - (C732 + 1.));
    const double C1152 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1153 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1154 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1152) * C1153;
    const double C1155 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1156 = (-C1154 / 10.) / std::pow(C1155, 2) * (1.174 - (C732 + 1.));
    const double C1157 =
        C687 * std::pow(rhoA, C687 - 1) * (((C732 + C1151) + 1.) * 0 + C1156 * ScanGxValue(C706));
    const double C1158 = (std::pow(rhoA, C687) * (C1146 * 0 - C1149) + C1157) * C738;
    const double C1159 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1160 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1161 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1162 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1159) *
                         (C1160 * sigmaAa / std::pow(C692, 2) - C1161);
    const double C1163 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1164 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1165 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1166 = (1.174 - (C732 + 1.)) * 0 * (C1164 * sigmaAa / std::pow(C692, 2) - C1165);
    const double C1167 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1168 = C1162 / std::pow(C1163, 2) * (1.174 - (C732 + 1.)) * 0 +
                         ScanGxValue(C706) * C1166 / std::pow(C1167, 2);
    const double C1169 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1170 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1169) * (1.174 - (C732 + 1.));
    const double C1171 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1172 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1173 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1174 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1171) *
                         (C1172 * sigmaAa / std::pow(C692, 2) - C1173);
    const double C1175 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1176 = C1174 / std::pow(C1175, 2) * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1177 = C687 * std::pow(rhoA, C687 - 1) * (((C732 + C1170) + 1.) * 0 + C1176);
    const double C1178 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1179 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1178);
    const double C1180 = std::pow(rhoA, C687) * ((C1179 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C1181 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1182 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1181) * (1.174 - (C732 + 1.));
    const double C1183 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1184 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1183);
    const double C1185 = C687 * std::pow(rhoA, C687 - 1) *
                         (((C732 + C1182) + 1.) * 0 + (C1184 + 1) * ScanGxValue(C706));
    const double C1186 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1187 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1186) * (1.174 - (C732 + 1.));
    const double C1188 = ((C732 + C1187) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1189 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1190 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1189) * (1.174 - (C732 + 1.));
    const double C1191 = ((C732 + C1190) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1192 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1193 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1192) * (1.174 - (C732 + 1.));
    const double C1194 =
        C687 * (C687 - 1) * std::pow(rhoA, C687 - 2) * ((C732 + C1193) + 1.) * ScanGxValue(C706);
    const double C1195 =
        C687 * std::pow(rhoA, C687 - 1) * C1188 + (C687 * std::pow(rhoA, C687 - 1) * C1191 + C1194);
    const double C1196 = 0.9305257363491 * (C1180 + C1185) * C758 + 0.9305257363491 * C1195;
    const double C1197 = 0.9305257363491 * (std::pow(rhoA, C687) * C1168 + C1177) * C739 + C1196;
    const double C1198 = 0.9305257363491 * C1141 * C745 + (0.9305257363491 * C1158 + C1197);
    const double C1199 = (0.9305257363491 * C1095 * C745 + (C1109 + C1134)) * C758 + C1198;
    const double C1200 = C935 * C745 + (C1009 * C738 + ((C1018 + C1090) * C739 + C1199));
    const double C1201 = C866 * C826 + ((0.9305257363491 * C876 + (C885 + C903)) * C813 + C1200);
    matrix.upper[0] = -C1201;

    const double C759 = 1;
    const double C760 = 8. * C759;
    const double C761 = C689 * std::pow(C685, C689 - 1) * C759;
    const double C762 = C696 * C761;
    const double C763 = 4. * C762;
    const double C764 = C763;
    const double C765 = 81. * C764;
    const double C766 = (-C764 * sigmaBb) / std::pow(C703, 2);
    const double C767 = 2 * C707 * C766;
    const double C768 = C767 / 0.016983563041;
    const double C769 = -C768;
    const double C770 = std::exp(C713) * C769;
    const double C771 = -9.7865031130890129 * C770;
    const double C772 = C771;
    const double C773 = sigmaBb * C772;
    const double C774 = 0.065 * C773;
    const double C775 = C773 / C705 - C765 * C721 / std::pow(C705, 2);
    const double C776 = C775;
    const double C777 = C727 * C764 + C703 * C776;
    const double C778 = 81. * C777;
    const double C779 = C774 / C731 - C778 * C723 / std::pow(C731, 2);
    const double C1202 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1203 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1202) * (1.174 - (C732 + 1.));
    const double C1204 = ((C732 + C1203) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C1205 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1206 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1207 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1205) * C1206;
    const double C1208 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1209 = (-C1207 / 10.) / std::pow(C1208, 2) * (1.174 - (C732 + 1.));
    const double C1210 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1211 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1212 =
        ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C1210 / (10. * std::pow(C1211, 2));
    const double C1213 = 0.9305257363491 * std::pow(rhoA, C687) * (C1209 * 0 - C1212) * C738;
    const double C1214 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1215 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1216 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1217 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1214) *
                         (C1215 * sigmaAa / std::pow(C692, 2) - C1216);
    const double C1218 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1219 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1220 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1221 = (1.174 - (C732 + 1.)) * 0 * (C1219 * sigmaAa / std::pow(C692, 2) - C1220);
    const double C1222 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1223 = C1217 / std::pow(C1218, 2) * (1.174 - (C732 + 1.)) * 0 +
                         ScanGxValue(C706) * C1221 / std::pow(C1222, 2);
    const double C1224 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1225 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1224);
    const double C1226 = std::pow(rhoA, C687) * ((C1225 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C1227 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1228 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1227) * (1.174 - (C732 + 1.));
    const double C1229 = ((C732 + C1228) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1230 = 0.9305257363491 * C687 * std::pow(rhoA, C687 - 1) * C1229;
    const double C1231 = 0.9305257363491 * std::pow(rhoA, C687) * C1223 * C739 +
                         (0.9305257363491 * C1226 * C758 + C1230);
    const double C1232 = 0.9305257363491 * std::pow(rhoA, C687) * C1204 * C745 + (C1213 + C1231);
    const double C1233 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1234 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1233) * (1.174 - (C732 + 1.));
    const double C1235 = ((C732 + C1234) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C1236 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1237 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1238 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1236) * C1237;
    const double C1239 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1240 = (-C1238 / 10.) / std::pow(C1239, 2) * (1.174 - (C732 + 1.));
    const double C1241 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1242 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1243 =
        ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C1241 / (10. * std::pow(C1242, 2));
    const double C1244 = 0.9305257363491 * std::pow(rhoA, C687) * (C1240 * 0 - C1243) * C738;
    const double C1245 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1246 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1247 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1248 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1245) *
                         (C1246 * sigmaAa / std::pow(C692, 2) - C1247);
    const double C1249 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1250 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1251 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1252 = (1.174 - (C732 + 1.)) * 0 * (C1250 * sigmaAa / std::pow(C692, 2) - C1251);
    const double C1253 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1254 = C1248 / std::pow(C1249, 2) * (1.174 - (C732 + 1.)) * 0 +
                         ScanGxValue(C706) * C1252 / std::pow(C1253, 2);
    const double C1255 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1256 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1255);
    const double C1257 = std::pow(rhoA, C687) * ((C1256 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C1258 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1259 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1258) * (1.174 - (C732 + 1.));
    const double C1260 = ((C732 + C1259) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1261 = 0.9305257363491 * C687 * std::pow(rhoA, C687 - 1) * C1260;
    const double C1262 = 0.9305257363491 * std::pow(rhoA, C687) * C1254 * C739 +
                         (0.9305257363491 * C1257 * C758 + C1261);
    const double C1263 = 0.9305257363491 * std::pow(rhoA, C687) * C1235 * C745 + (C1244 + C1262);
    const double C1264 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1265 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1264) * (1.174 - (C732 + 1.));
    const double C1266 = ((C732 + C1265) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C1267 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1268 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1269 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1267) * C1268;
    const double C1270 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1271 = (-C1269 / 10.) / std::pow(C1270, 2) * (1.174 - (C732 + 1.));
    const double C1272 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1273 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1274 =
        ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C1272 / (10. * std::pow(C1273, 2));
    const double C1275 = 0.9305257363491 * std::pow(rhoA, C687) * (C1271 * 0 - C1274) * C738;
    const double C1276 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1277 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1278 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1279 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1276) *
                         (C1277 * sigmaAa / std::pow(C692, 2) - C1278);
    const double C1280 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1281 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1282 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1283 = (1.174 - (C732 + 1.)) * 0 * (C1281 * sigmaAa / std::pow(C692, 2) - C1282);
    const double C1284 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1285 = C1279 / std::pow(C1280, 2) * (1.174 - (C732 + 1.)) * 0 +
                         ScanGxValue(C706) * C1283 / std::pow(C1284, 2);
    const double C1286 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1287 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1286);
    const double C1288 = std::pow(rhoA, C687) * ((C1287 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C1289 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1290 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1289) * (1.174 - (C732 + 1.));
    const double C1291 = ((C732 + C1290) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1292 = 0.9305257363491 * C687 * std::pow(rhoA, C687 - 1) * C1291;
    const double C1293 = 0.9305257363491 * std::pow(rhoA, C687) * C1285 * C739 +
                         (0.9305257363491 * C1288 * C758 + C1292);
    const double C1294 = 0.9305257363491 * std::pow(rhoA, C687) * C1266 * C745 + (C1275 + C1293);
    const double C1295 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1296 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1295) * (1.174 - (C732 + 1.));
    const double C1297 = ((C732 + C1296) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C1298 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1299 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1300 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1298) * C1299;
    const double C1301 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1302 = (-C1300 / 10.) / std::pow(C1301, 2) * (1.174 - (C732 + 1.));
    const double C1303 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1304 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1305 =
        ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C1303 / (10. * std::pow(C1304, 2));
    const double C1306 = 0.9305257363491 * std::pow(rhoA, C687) * (C1302 * 0 - C1305) * C738;
    const double C1307 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1308 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1309 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1310 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1307) *
                         (C1308 * sigmaAa / std::pow(C692, 2) - C1309);
    const double C1311 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1312 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1313 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1314 = (1.174 - (C732 + 1.)) * 0 * (C1312 * sigmaAa / std::pow(C692, 2) - C1313);
    const double C1315 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1316 = C1310 / std::pow(C1311, 2) * (1.174 - (C732 + 1.)) * 0 +
                         ScanGxValue(C706) * C1314 / std::pow(C1315, 2);
    const double C1317 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1318 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1317);
    const double C1319 = std::pow(rhoA, C687) * ((C1318 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C1320 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1321 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1320) * (1.174 - (C732 + 1.));
    const double C1322 = ((C732 + C1321) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1323 = 0.9305257363491 * C687 * std::pow(rhoA, C687 - 1) * C1322;
    const double C1324 = 0.9305257363491 * std::pow(rhoA, C687) * C1316 * C739 +
                         (0.9305257363491 * C1319 * C758 + C1323);
    const double C1325 = 0.9305257363491 * std::pow(rhoA, C687) * C1297 * C745 + (C1306 + C1324);
    const double C1326 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1327 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1326) * (1.174 - (C732 + 1.));
    const double C1328 = ((C732 + C1327) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C1329 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1330 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1329) * (1.174 - (C733 + 1.));
    const double C1331 = ((C733 + C1330) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C1332 = std::pow(rhoA, C687) * C1328 + C687 * std::pow(rhoB, C687 - 1) * C1331;
    const double C1333 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1334 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1335 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1333) * C1334;
    const double C1336 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1337 = (-C1335 / 10.) / std::pow(C1336, 2) * (1.174 - (C732 + 1.));
    const double C1338 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1339 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1340 =
        ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C1338 / (10. * std::pow(C1339, 2));
    const double C1341 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1342 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1341) * (1.174 - (C733 + 1.));
    const double C1343 = ((C733 + C1342) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C1344 =
        std::pow(rhoA, C687) * (C1337 * 0 - C1340) + C687 * std::pow(rhoB, C687 - 1) * C1343;
    const double C1345 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1346 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1347 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1348 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1345) *
                         (C1346 * sigmaAa / std::pow(C692, 2) - C1347);
    const double C1349 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1350 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1351 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1352 = (1.174 - (C732 + 1.)) * 0 * (C1350 * sigmaAa / std::pow(C692, 2) - C1351);
    const double C1353 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1354 = C1348 / std::pow(C1349, 2) * (1.174 - (C732 + 1.)) * 0 +
                         ScanGxValue(C706) * C1352 / std::pow(C1353, 2);
    const double C1355 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1356 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1355) * (1.174 - (C733 + 1.));
    const double C1357 = ((C733 + C1356) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C1358 = std::pow(rhoA, C687) * C1354 + C687 * std::pow(rhoB, C687 - 1) * C1357;
    const double C1359 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1360 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1359);
    const double C1361 = std::pow(rhoA, C687) * ((C1360 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C1362 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1363 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1362) * (1.174 - (C733 + 1.));
    const double C1364 = ((C733 + C1363) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C1365 = (C1361 + C687 * std::pow(rhoB, C687 - 1) * C1364) * C758;
    const double C1366 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1367 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1366) * (1.174 - (C732 + 1.));
    const double C1368 = ((C732 + C1367) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1369 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1370 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1369) * (1.174 - (C733 + 1.));
    const double C1371 = ((C733 + C1370) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C1372 =
        C687 * std::pow(rhoA, C687 - 1) * C1368 + C687 * std::pow(rhoB, C687 - 1) * C1371;
    const double C1373 =
        0.9305257363491 * C1358 * C739 + (0.9305257363491 * C1365 + 0.9305257363491 * C1372);
    const double C1374 = 0.9305257363491 * C1332 * C745 + (0.9305257363491 * C1344 * C738 + C1373);
    const double C1375 = C1232 * C766 + (C1263 * C759 + (C1294 * C760 + (C1325 * C779 + C1374)));
    matrix.upper[1] = -C1375;

    const double C780 = 1 / C702;
    const double C781 = 2 * C706 * C780;
    const double C782 = C781 / 0.016983563041;
    const double C783 = -C782;
    const double C784 = std::exp(C712) * C783;
    const double C785 = -9.7865031130890129 * C784;
    const double C786 = C785;
    const double C787 = C718 + sigmaAa * C786;
    const double C788 = 0.065 * C787;
    const double C789 = C787 / C704;
    const double C790 = C789;
    const double C791 = C702 * C790;
    const double C792 = 81. * C791;
    const double C793 = C788 / C730 - C792 * C722 / std::pow(C730, 2);
    const double C1376 = (-C743) / std::pow(C702, 2);
    const double C1377 = 2 * C780 * C745 + 2 * C706 * C1376;
    const double C1378 = C1377 / 0.016983563041;
    const double C1379 = -C1378;
    const double C1380 = std::exp(C712) * C783 * C748 + std::exp(C712) * C1379;
    const double C1381 = -9.7865031130890129 * C1380;
    const double C1382 = C1381;
    const double C1383 = C751 + sigmaAa * C1382;
    const double C1384 = 0.065 * C1383;
    const double C1385 = C1383 / C704 - C744 * C787 / std::pow(C704, 2);
    const double C1386 = C1385;
    const double C1387 = C790 * C743 + C702 * C1386;
    const double C1388 = 81. * C1387;
    const double C1389 =
        ((C1384 / C730 +
          ((-C788) / std::pow(C730, 2) - (-C792 * C722 * 2 * C730) / std::pow(C730, 4)) * C757) -
         C1388 * C722 / std::pow(C730, 2)) -
        C753 * C792 / std::pow(C730, 2);
    const double C1390 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1391 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1390) * (1.174 - (C732 + 1.));
    const double C1392 = ((C732 + C1391) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C1393 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1394 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1393) * (1.174 - (C732 + 1.));
    const double C1395 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1396 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1395);
    const double C1397 =
        std::pow(rhoA, C687) * (((C732 + C1394) + 1.) * 0 + (C1396 + 1) * ScanGxValue(C706));
    const double C1398 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1399 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1398) * (1.174 - (C733 + 1.));
    const double C1400 = ((C733 + C1399) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C1401 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1402 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1401);
    const double C1403 = std::pow(rhoA, C687) * ((C1402 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C1404 = 0.9305257363491 * ((C1397 + std::pow(rhoB, C687) * C1400) + C1403 * C793);
    const double C1405 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1406 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1407 = (-C1406) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1408 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1405) * C1407;
    const double C1409 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1410 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1411 = (-C1410) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1412 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1413 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C1411 / std::pow(C1412, 2);
    const double C1414 = C1408 / std::pow(C1409, 2) * (1.174 - (C732 + 1.)) * 0 + C1413;
    const double C1415 = 0.9305257363491 * std::pow(rhoA, C687) * C1392 * C780 +
                         (C1404 + 0.9305257363491 * std::pow(rhoA, C687) * C1414);
    const double C1416 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1417 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1416) * (1.174 - (C732 + 1.));
    const double C1418 =
        ((C732 + C1417) + 1.) * ScanGxD1(C706) + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1419 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1420 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1419) * (1.174 - (C733 + 1.));
    const double C1421 = ((C733 + C1420) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C1422 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1423 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1422) * (1.174 - (C732 + 1.));
    const double C1424 = ((C732 + C1423) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C1425 = (std::pow(rhoA, C687) * C1418 + std::pow(rhoB, C687) * C1421) +
                         std::pow(rhoA, C687) * C1424 * C780;
    const double C1426 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1427 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1426);
    const double C1428 = std::pow(rhoA, C687) * ((C1427 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C1429 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1430 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1431 = (-C1430) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1432 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1429) * C1431;
    const double C1433 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1434 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1435 = (-C1434) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1436 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1437 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C1435 / std::pow(C1436, 2);
    const double C1438 = C1432 / std::pow(C1433, 2) * (1.174 - (C732 + 1.)) * 0 + C1437;
    const double C1439 =
        0.9305257363491 * C1428 * C793 + 0.9305257363491 * std::pow(rhoA, C687) * C1438;
    const double C1440 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1441 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1440) * (1.174 - (C732 + 1.));
    const double C1442 =
        ((C732 + C1441) + 1.) * ScanGxD2(C706) + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C1443 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1444 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1443);
    const double C1445 =
        std::pow(rhoA, C687) * ((C1444 + 1) * ScanGxD1(C706) - 0 * ScanGxValue(C706));
    const double C1446 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1447 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1448 = (-C1447) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1449 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1446) * C1448;
    const double C1450 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1451 = C1449 / std::pow(C1450, 2) * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C1452 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1453 = (-C1452) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1454 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1455 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C1453 / std::pow(C1454, 2);
    const double C1456 =
        0.9305257363491 * C1445 * C793 + 0.9305257363491 * std::pow(rhoA, C687) * (C1451 + C1455);
    const double C1457 = (0.9305257363491 * std::pow(rhoA, C687) * C1442 * C780 + C1456) * C745;
    const double C1458 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1459 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1458) * (1.174 - (C732 + 1.));
    const double C1460 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1461 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1462 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1460) * C1461;
    const double C1463 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1464 = (-C1462 / 10.) / std::pow(C1463, 2) * (1.174 - (C732 + 1.));
    const double C1465 =
        std::pow(rhoA, C687) * (((C732 + C1459) + 1.) * 0 + C1464 * ScanGxD1(C706));
    const double C1466 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1467 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1466);
    const double C1468 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1469 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1470 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1468) * C1469;
    const double C1471 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1472 = (-C1470 / 10.) / std::pow(C1471, 2) * ScanGxValue(C706);
    const double C1473 = 0.9305257363491 * std::pow(rhoA, C687) * ((C1467 + 1) * 0 - C1472) * C793;
    const double C1474 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1475 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1476 = (-C1475) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1477 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1474) * C1476;
    const double C1478 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1479 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1480 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1481 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1482 = R2ScanFxAlphaXD2((tauA - sigmaAa / C692) / C1480) * C1481;
    const double C1483 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1484 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1485 = (-C1484) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1486 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1487 =
        R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1486) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1488 = (-C1482 / 10.) / std::pow(C1483, 2) * C1485 - C1487 / (10. * C692);
    const double C1489 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1490 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1491 = (-C1490) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1492 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1489) * C1491;
    const double C1493 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1494 = C1493 * 2 * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1495 = (1.174 - (C732 + 1.)) * (std::pow(C1479, 2) * C1488 - C1492 * C1494 / 10.);
    const double C1496 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1497 = C1477 / std::pow(C1478, 2) * (1.174 - (C732 + 1.)) * 0 +
                         ScanGxValue(C706) * C1495 / std::pow(C1496, 4);
    const double C1498 =
        0.9305257363491 * C1465 * C780 + (C1473 + 0.9305257363491 * std::pow(rhoA, C687) * C1497);
    const double C1499 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1500 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1499) * (1.174 - (C732 + 1.));
    const double C1501 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1502 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1503 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1504 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1501) *
                         (C1502 * sigmaAa / std::pow(C692, 2) - C1503);
    const double C1505 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1506 = C1504 / std::pow(C1505, 2) * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C1507 =
        0.9305257363491 * std::pow(rhoA, C687) * (((C732 + C1500) + 1.) * 0 + C1506) * C780;
    const double C1508 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1509 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1508);
    const double C1510 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1511 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1512 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1513 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1510) *
                         (C1511 * sigmaAa / std::pow(C692, 2) - C1512);
    const double C1514 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1515 = (C1509 + 1) * 0 - C1513 / std::pow(C1514, 2) * ScanGxValue(C706);
    const double C1516 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1517 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1518 = (-C1517) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1519 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1516) * C1518;
    const double C1520 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1521 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1522 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1523 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1524 = (C692 * 0.001 * sigmaAa / std::pow(C692, 2) + C1523) / std::pow(C692, 2);
    const double C1525 =
        C692 * 0.001 * sigmaAa / std::pow(C692, 2) - 0.001 * (tauA - sigmaAa / C692);
    const double C1526 =
        R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1522) * (C1524 - C1525 / std::pow(C692, 2));
    const double C1527 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1528 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1529 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1530 = R2ScanFxAlphaXD2((tauA - sigmaAa / C692) / C1527) *
                         (C1528 * sigmaAa / std::pow(C692, 2) - C1529);
    const double C1531 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1532 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1533 = (-C1532) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1534 = std::pow(C1521, 2) * (C1526 + C1530 / std::pow(C1531, 2) * C1533);
    const double C1535 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1536 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1537 = (-C1536) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1538 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1535) * C1537;
    const double C1539 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1540 = C1534 - C1538 * C1539 * -0.002 * sigmaAa / std::pow(C692, 2);
    const double C1541 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1542 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * C1540 / std::pow(C1541, 4);
    const double C1543 = C1519 / std::pow(C1520, 2) * (1.174 - (C732 + 1.)) * 0 + C1542;
    const double C1544 = 0.9305257363491 * std::pow(rhoA, C687) * C1515 * C793 +
                         0.9305257363491 * std::pow(rhoA, C687) * C1543;
    const double C1545 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1546 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1545) * (1.174 - (C732 + 1.));
    const double C1547 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1548 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1547);
    const double C1549 =
        std::pow(rhoA, C687) * (((C732 + C1546) + 1.) * 0 + (C1548 + 1) * ScanGxD1(C706));
    const double C1550 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1551 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1550);
    const double C1552 = std::pow(rhoA, C687) * ((C1551 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C1553 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1554 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1555 = (-C1554) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1556 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1553) * C1555;
    const double C1557 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1558 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1559 = (-C1558) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1560 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1561 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1562 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1563 = (-C1562) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1564 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1561) * C1563;
    const double C1565 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1566 =
        (1.174 - (C732 + 1.)) * 0 * C1559 / std::pow(C1560, 2) - C1564 / std::pow(C1565, 2);
    const double C1567 =
        C1556 / std::pow(C1557, 2) * (1.174 - (C732 + 1.)) * 0 + C1566 * ScanGxValue(C706);
    const double C1568 =
        0.9305257363491 * C1552 * C793 + 0.9305257363491 * std::pow(rhoA, C687) * C1567;
    const double C1569 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1570 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1569) * (1.174 - (C732 + 1.));
    const double C1571 = ((C732 + C1570) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C1572 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1573 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1572) * (1.174 - (C732 + 1.));
    const double C1574 =
        ((C732 + C1573) + 1.) * ScanGxD1(C706) + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1575 = std::pow(rhoA, C687) * C1571 + C687 * std::pow(rhoA, C687 - 1) * C1574;
    const double C1576 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1577 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1576);
    const double C1578 = std::pow(rhoA, C687) * ((C1577 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C1579 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1580 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1579) * (1.174 - (C732 + 1.));
    const double C1581 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1582 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1581);
    const double C1583 = C687 * std::pow(rhoA, C687 - 1) *
                         (((C732 + C1580) + 1.) * 0 + (C1582 + 1) * ScanGxValue(C706));
    const double C1584 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1585 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1586 = (-C1585) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1587 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1584) * C1586;
    const double C1588 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1589 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1590 = (-C1589) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1591 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1592 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C1590 / std::pow(C1591, 2);
    const double C1593 = C1587 / std::pow(C1588, 2) * (1.174 - (C732 + 1.)) * 0 + C1592;
    const double C1594 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1595 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1594) * (1.174 - (C732 + 1.));
    const double C1596 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1597 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1598 = (-C1597) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C1599 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1596) * C1598;
    const double C1600 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1601 = C1599 / std::pow(C1600, 2) * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1602 = C687 * std::pow(rhoA, C687 - 1) * (((C732 + C1595) + 1.) * 0 + C1601);
    const double C1603 = 0.9305257363491 * (C1578 + C1583) * C793 +
                         0.9305257363491 * (std::pow(rhoA, C687) * C1593 + C1602);
    const double C1604 =
        (0.9305257363491 * C1549 * C780 + C1568) * C758 + (0.9305257363491 * C1575 * C780 + C1603);
    const double C1605 = (0.9305257363491 * C1425 + C1439) * C1376 +
                         (C1457 + (C1498 * C738 + ((C1507 + C1544) * C739 + C1604)));
    matrix.upper[2] = -(C1415 * C1389 + C1605);

    const double C1606 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1607 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1606) * (1.174 - (C732 + 1.));
    const double C1608 = ((C732 + C1607) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1609 = 0.9305257363491 * C687 * std::pow(rhoA, C687 - 1) * C1608;
    const double C1610 = (((0. * C758 - C1609) + 0. * C739) + 0. * C738) + 0. * C745;
    matrix.upper[3] = C1610;

    const double C794 = 1 / C703;
    const double C795 = 2 * C707 * C794;
    const double C796 = C795 / 0.016983563041;
    const double C797 = -C796;
    const double C798 = std::exp(C713) * C797;
    const double C799 = -9.7865031130890129 * C798;
    const double C800 = C799;
    const double C801 = C719 + sigmaBb * C800;
    const double C802 = 0.065 * C801;
    const double C803 = C801 / C705;
    const double C804 = C803;
    const double C805 = C703 * C804;
    const double C806 = 81. * C805;
    const double C807 = C802 / C731 - C806 * C723 / std::pow(C731, 2);
    const double C1611 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1612 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1611) * (1.174 - (C733 + 1.));
    const double C1613 = ((C733 + C1612) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C1614 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1615 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1614);
    const double C1616 = std::pow(rhoB, C687) * ((C1615 + 1) * 0 - 0 * ScanGxValue(C707));
    const double C1617 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1618 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1619 = (-C1618) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C1620 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1617) * C1619;
    const double C1621 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1622 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1623 = (-C1622) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C1624 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1625 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * 0 * C1623 / std::pow(C1624, 2);
    const double C1626 = C1620 / std::pow(C1621, 2) * (1.174 - (C733 + 1.)) * 0 + C1625;
    const double C1627 =
        0.9305257363491 * C1616 * C807 + 0.9305257363491 * std::pow(rhoB, C687) * C1626;
    const double C1628 = (0.9305257363491 * std::pow(rhoB, C687) * C1613 * C794 + C1627) * C745;
    const double C1629 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1630 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1629) * (1.174 - (C733 + 1.));
    const double C1631 = ((C733 + C1630) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C1632 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1633 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1632);
    const double C1634 = std::pow(rhoB, C687) * ((C1633 + 1) * 0 - 0 * ScanGxValue(C707));
    const double C1635 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1636 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1637 = (-C1636) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C1638 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1635) * C1637;
    const double C1639 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1640 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1641 = (-C1640) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C1642 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1643 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * 0 * C1641 / std::pow(C1642, 2);
    const double C1644 = C1638 / std::pow(C1639, 2) * (1.174 - (C733 + 1.)) * 0 + C1643;
    const double C1645 =
        0.9305257363491 * C1634 * C807 + 0.9305257363491 * std::pow(rhoB, C687) * C1644;
    const double C1646 = (0.9305257363491 * std::pow(rhoB, C687) * C1631 * C794 + C1645) * C738;
    const double C1647 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1648 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1647) * (1.174 - (C733 + 1.));
    const double C1649 = ((C733 + C1648) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C1650 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1651 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1650);
    const double C1652 = std::pow(rhoB, C687) * ((C1651 + 1) * 0 - 0 * ScanGxValue(C707));
    const double C1653 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1654 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1655 = (-C1654) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C1656 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1653) * C1655;
    const double C1657 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1658 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1659 = (-C1658) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C1660 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1661 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * 0 * C1659 / std::pow(C1660, 2);
    const double C1662 = C1656 / std::pow(C1657, 2) * (1.174 - (C733 + 1.)) * 0 + C1661;
    const double C1663 =
        0.9305257363491 * C1652 * C807 + 0.9305257363491 * std::pow(rhoB, C687) * C1662;
    const double C1664 = (0.9305257363491 * std::pow(rhoB, C687) * C1649 * C794 + C1663) * C739;
    const double C1665 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1666 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1665) * (1.174 - (C733 + 1.));
    const double C1667 = ((C733 + C1666) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C1668 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1669 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1668);
    const double C1670 = std::pow(rhoB, C687) * ((C1669 + 1) * 0 - 0 * ScanGxValue(C707));
    const double C1671 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1672 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1673 = (-C1672) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C1674 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1671) * C1673;
    const double C1675 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1676 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1677 = (-C1676) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C1678 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1679 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * 0 * C1677 / std::pow(C1678, 2);
    const double C1680 = C1674 / std::pow(C1675, 2) * (1.174 - (C733 + 1.)) * 0 + C1679;
    const double C1681 =
        0.9305257363491 * C1670 * C807 + 0.9305257363491 * std::pow(rhoB, C687) * C1680;
    const double C1682 = (0.9305257363491 * std::pow(rhoB, C687) * C1667 * C794 + C1681) * C758;
    const double C1683 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1684 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1683) * (1.174 - (C732 + 1.));
    const double C1685 = ((C732 + C1684) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1686 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1687 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1686) * (1.174 - (C733 + 1.));
    const double C1688 = ((C733 + C1687) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C1689 = C687 * std::pow(rhoA, C687 - 1) * C1685 + std::pow(rhoB, C687) * C1688;
    const double C1690 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1691 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1690) * (1.174 - (C732 + 1.));
    const double C1692 = ((C732 + C1691) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1693 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1694 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1693);
    const double C1695 = std::pow(rhoB, C687) * ((C1694 + 1) * 0 - 0 * ScanGxValue(C707));
    const double C1696 = (C687 * std::pow(rhoA, C687 - 1) * C1692 + C1695) * C807;
    const double C1697 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1698 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1697) * (1.174 - (C732 + 1.));
    const double C1699 = ((C732 + C1698) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1700 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1701 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1702 = (-C1701) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C1703 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1700) * C1702;
    const double C1704 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1705 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1706 = (-C1705) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C1707 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1708 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * 0 * C1706 / std::pow(C1707, 2);
    const double C1709 = C1703 / std::pow(C1704, 2) * (1.174 - (C733 + 1.)) * 0 + C1708;
    const double C1710 = C687 * std::pow(rhoA, C687 - 1) * C1699 + std::pow(rhoB, C687) * C1709;
    const double C1711 =
        0.9305257363491 * C1689 * C794 + (0.9305257363491 * C1696 + 0.9305257363491 * C1710);
    matrix.upper[4] = -(C1628 + (C1646 + (C1664 + (C1682 + C1711))));

    const double C1712 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1713 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1712) * (1.174 - (C732 + 1.));
    const double C1714 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1715 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1716 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1714) / C1715;
    const double C1717 = ((C732 + C1713) + 1.) * 0 + C1716 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C1718 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1719 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1720 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1718) * C1719;
    const double C1721 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1722 = (-C1720 / 10.) / std::pow(C1721, 2) * (1.174 - (C732 + 1.));
    const double C1723 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1724 =
        R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1723) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1725 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1726 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1727 = R2ScanFxAlphaXD2((tauA - sigmaAa / C692) / C1725) / C1726;
    const double C1728 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1729 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * (C1724 + C1727 * C1728);
    const double C1730 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1731 = std::pow(rhoA, C687) * (C1722 * 0 - C1729 / (10. * std::pow(C1730, 2)));
    const double C1732 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1733 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1734 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1735 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1732) *
                         (C1733 * sigmaAa / std::pow(C692, 2) - C1734);
    const double C1736 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1737 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1738 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1737) * 0.001 * sigmaAa;
    const double C1739 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1740 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1741 = R2ScanFxAlphaXD2((tauA - sigmaAa / C692) / C1739) / C1740;
    const double C1742 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1743 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1744 =
        C1738 / std::pow(C692, 2) + C1741 * (C1742 * sigmaAa / std::pow(C692, 2) - C1743);
    const double C1745 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1746 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * C1744 / std::pow(C1745, 2);
    const double C1747 = C1735 / std::pow(C1736, 2) * (1.174 - (C732 + 1.)) * 0 + C1746;
    const double C1748 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1749 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1748);
    const double C1750 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1751 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1752 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1750) / C1751;
    const double C1753 = std::pow(rhoA, C687) * ((C1749 + 1) * 0 - C1752 * ScanGxValue(C706));
    const double C1754 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1755 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1754) * (1.174 - (C732 + 1.));
    const double C1756 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1757 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1758 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1756) / C1757;
    const double C1759 =
        ((C732 + C1755) + 1.) * 0 + C1758 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1760 = 0.9305257363491 * C687 * std::pow(rhoA, C687 - 1) * C1759;
    const double C1761 = 0.9305257363491 * std::pow(rhoA, C687) * C1747 * C739 +
                         (0.9305257363491 * C1753 * C758 + C1760);
    const double C1762 = 0.9305257363491 * std::pow(rhoA, C687) * C1717 * C745 +
                         (0.9305257363491 * C1731 * C738 + C1761);
    matrix.upper[5] = -C1762;

    const double C1763 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1764 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1763) * (1.174 - (C732 + 1.));
    const double C1765 = ((C732 + C1764) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C1766 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1767 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1768 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1766) * C1767;
    const double C1769 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1770 = (-C1768 / 10.) / std::pow(C1769, 2) * (1.174 - (C732 + 1.));
    const double C1771 = (tauA - sigmaAa / C692) * C688 * std::pow(C684, C688 - 1) * C697;
    const double C1772 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1773 =
        ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C1771 / (10. * std::pow(C1772, 2));
    const double C1774 = 0.9305257363491 * std::pow(rhoA, C687) * (C1770 * 0 - C1773) * C738;
    const double C1775 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1776 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1777 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1778 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C1775) *
                         (C1776 * sigmaAa / std::pow(C692, 2) - C1777);
    const double C1779 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1780 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1781 = (-(tauA - sigmaAa / C692) * 0.001 * sigmaAa) / std::pow(C692, 2);
    const double C1782 = (1.174 - (C732 + 1.)) * 0 * (C1780 * sigmaAa / std::pow(C692, 2) - C1781);
    const double C1783 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1784 = C1778 / std::pow(C1779, 2) * (1.174 - (C732 + 1.)) * 0 +
                         ScanGxValue(C706) * C1782 / std::pow(C1783, 2);
    const double C1785 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1786 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1785);
    const double C1787 = std::pow(rhoA, C687) * ((C1786 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C1788 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1789 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1788) * (1.174 - (C732 + 1.));
    const double C1790 = ((C732 + C1789) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1791 = 0.9305257363491 * C687 * std::pow(rhoA, C687 - 1) * C1790;
    const double C1792 = 0.9305257363491 * std::pow(rhoA, C687) * C1784 * C739 +
                         (0.9305257363491 * C1787 * C758 + C1791);
    const double C1793 = 0.9305257363491 * std::pow(rhoA, C687) * C1765 * C745 + (C1774 + C1792);
    matrix.upper[6] = -C1793;

    const double C1794 = C689 * (C689 - 1) * std::pow(C685, C689 - 2) * std::pow(C759, 2);
    const double C1795 = C696 * C1794;
    const double C1796 = 4. * C1795;
    const double C1797 = C1796;
    const double C1798 = 81. * C1797;
    const double C1799 =
        C764 * C764 * sigmaBb * 2 * C703 / std::pow(C703, 4) - C1797 * sigmaBb / std::pow(C703, 2);
    const double C1800 = 2 * std::pow(C766, 2) + 2 * C707 * C1799;
    const double C1801 = C1800 / 0.016983563041;
    const double C1802 = -C1801;
    const double C1803 = std::exp(C713) * std::pow(C769, 2) + std::exp(C713) * C1802;
    const double C1804 = -9.7865031130890129 * C1803;
    const double C1805 = C1804;
    const double C1806 = sigmaBb * C1805;
    const double C1807 = 0.065 * C1806;
    const double C1808 =
        ((C1806 / C705 +
          ((-C773) / std::pow(C705, 2) - (-C765 * C721 * 2 * C705) / std::pow(C705, 4)) * C765) -
         C1798 * C721 / std::pow(C705, 2)) -
        C773 * C765 / std::pow(C705, 2);
    const double C1809 = C1808;
    const double C1810 = ((C764 * C776 + C727 * C1797) + C776 * C764) + C703 * C1809;
    const double C1811 = 81. * C1810;
    const double C1812 =
        ((C1807 / C731 +
          ((-C774) / std::pow(C731, 2) - (-C778 * C723 * 2 * C731) / std::pow(C731, 4)) * C778) -
         C1811 * C723 / std::pow(C731, 2)) -
        C774 * C778 / std::pow(C731, 2);
    const double C1813 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1814 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1813) * (1.174 - (C733 + 1.));
    const double C1815 = ((C733 + C1814) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C1816 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1817 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C1818 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1816) * C1817;
    const double C1819 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1820 = (-C1818 / 10.) / std::pow(C1819, 2) * (1.174 - (C733 + 1.));
    const double C1821 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C1822 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1823 =
        ScanGxValue(C707) * (1.174 - (C733 + 1.)) * 0 * C1821 / (10. * std::pow(C1822, 2));
    const double C1824 = 0.9305257363491 * std::pow(rhoB, C687) * (C1820 * 0 - C1823) * C759;
    const double C1825 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1826 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1827 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C1828 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1825) *
                         (C1826 * sigmaBb / std::pow(C693, 2) - C1827);
    const double C1829 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1830 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1831 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C1832 = (1.174 - (C733 + 1.)) * 0 * (C1830 * sigmaBb / std::pow(C693, 2) - C1831);
    const double C1833 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1834 = C1828 / std::pow(C1829, 2) * (1.174 - (C733 + 1.)) * 0 +
                         ScanGxValue(C707) * C1832 / std::pow(C1833, 2);
    const double C1835 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1836 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1835) * (1.174 - (C732 + 1.));
    const double C1837 = ((C732 + C1836) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1838 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1839 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1838) * (1.174 - (C733 + 1.));
    const double C1840 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1841 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1840);
    const double C1842 =
        std::pow(rhoB, C687) * (((C733 + C1839) + 1.) * 0 + (C1841 + 1) * ScanGxValue(C707));
    const double C1843 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1844 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1843);
    const double C1845 = std::pow(rhoB, C687) * ((C1844 + 1) * 0 - 0 * ScanGxValue(C707));
    const double C1846 = 0.9305257363491 * ((std::pow(rhoA, C687) * C1837 + C1842) + C1845 * C779);
    const double C1847 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1848 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1847) * (1.174 - (C733 + 1.));
    const double C1849 = ((C733 + C1848) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C1850 = 0.9305257363491 * C687 * std::pow(rhoB, C687 - 1) * C1849;
    const double C1851 = 0.9305257363491 * std::pow(rhoB, C687) * C1834 * C760 + (C1846 + C1850);
    const double C1852 = 0.9305257363491 * std::pow(rhoB, C687) * C1815 * C766 + (C1824 + C1851);
    const double C1853 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C1854 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C1853) * (1.174 - (C732 + 1.));
    const double C1855 = ((C732 + C1854) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C1856 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1857 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1856) * (1.174 - (C733 + 1.));
    const double C1858 =
        ((C733 + C1857) + 1.) * ScanGxD1(C707) + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C1859 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1860 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1859) * (1.174 - (C733 + 1.));
    const double C1861 = ((C733 + C1860) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C1862 = (std::pow(rhoA, C687) * C1855 + std::pow(rhoB, C687) * C1858) +
                         std::pow(rhoB, C687) * C1861 * C766;
    const double C1863 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1864 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C1865 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1863) * C1864;
    const double C1866 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1867 = (-C1865 / 10.) / std::pow(C1866, 2) * (1.174 - (C733 + 1.));
    const double C1868 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C1869 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1870 =
        ScanGxValue(C707) * (1.174 - (C733 + 1.)) * 0 * C1868 / (10. * std::pow(C1869, 2));
    const double C1871 = 0.9305257363491 * std::pow(rhoB, C687) * (C1867 * 0 - C1870) * C759;
    const double C1872 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1873 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1874 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C1875 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1872) *
                         (C1873 * sigmaBb / std::pow(C693, 2) - C1874);
    const double C1876 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1877 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1878 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C1879 = (1.174 - (C733 + 1.)) * 0 * (C1877 * sigmaBb / std::pow(C693, 2) - C1878);
    const double C1880 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1881 = C1875 / std::pow(C1876, 2) * (1.174 - (C733 + 1.)) * 0 +
                         ScanGxValue(C707) * C1879 / std::pow(C1880, 2);
    const double C1882 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1883 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1882);
    const double C1884 = std::pow(rhoB, C687) * ((C1883 + 1) * 0 - 0 * ScanGxValue(C707));
    const double C1885 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1886 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1885) * (1.174 - (C733 + 1.));
    const double C1887 = ((C733 + C1886) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C1888 = 0.9305257363491 * C687 * std::pow(rhoB, C687 - 1) * C1887;
    const double C1889 = 0.9305257363491 * std::pow(rhoB, C687) * C1881 * C760 +
                         (0.9305257363491 * C1884 * C779 + C1888);
    const double C1890 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1891 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1890) * (1.174 - (C733 + 1.));
    const double C1892 =
        ((C733 + C1891) + 1.) * ScanGxD2(C707) + 0 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C1893 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1894 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C1895 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1893) * C1894;
    const double C1896 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1897 = (-C1895 / 10.) / std::pow(C1896, 2) * (1.174 - (C733 + 1.));
    const double C1898 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C1899 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1900 =
        ScanGxValue(C707) * (1.174 - (C733 + 1.)) * 0 * C1898 / (10. * std::pow(C1899, 2));
    const double C1901 = std::pow(rhoB, C687) * (C1897 * ScanGxD1(C707) - C1900) * C759;
    const double C1902 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1903 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1904 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C1905 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1902) *
                         (C1903 * sigmaBb / std::pow(C693, 2) - C1904);
    const double C1906 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1907 = C1905 / std::pow(C1906, 2) * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C1908 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1909 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C1910 = (1.174 - (C733 + 1.)) * 0 * (C1908 * sigmaBb / std::pow(C693, 2) - C1909);
    const double C1911 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1912 =
        std::pow(rhoB, C687) * (C1907 + ScanGxValue(C707) * C1910 / std::pow(C1911, 2));
    const double C1913 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1914 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1913);
    const double C1915 =
        std::pow(rhoB, C687) * ((C1914 + 1) * ScanGxD1(C707) - 0 * ScanGxValue(C707));
    const double C1916 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1917 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1916) * (1.174 - (C733 + 1.));
    const double C1918 =
        ((C733 + C1917) + 1.) * ScanGxD1(C707) + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C1919 = 0.9305257363491 * C687 * std::pow(rhoB, C687 - 1) * C1918;
    const double C1920 = 0.9305257363491 * C1912 * C760 + (0.9305257363491 * C1915 * C779 + C1919);
    const double C1921 =
        0.9305257363491 * std::pow(rhoB, C687) * C1892 * C766 + (0.9305257363491 * C1901 + C1920);
    const double C1922 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1923 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1922) * (1.174 - (C733 + 1.));
    const double C1924 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1925 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C1926 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1924) * C1925;
    const double C1927 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1928 = (-C1926 / 10.) / std::pow(C1927, 2) * (1.174 - (C733 + 1.));
    const double C1929 =
        std::pow(rhoB, C687) * (((C733 + C1923) + 1.) * 0 + C1928 * ScanGxD1(C707));
    const double C1930 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1931 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C1932 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1930) * C1931;
    const double C1933 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1934 = (-C1932 / 10.) / std::pow(C1933, 2) * (1.174 - (C733 + 1.));
    const double C1935 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1936 = C1935 * 2 * C688 * std::pow(C685, C688 - 1) * C697;
    const double C1937 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1938 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C1939 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1937) * C1938;
    const double C1940 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1941 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1942 = C688 * (C688 - 1) * std::pow(C685, C688 - 2) * C697;
    const double C1943 =
        R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1941) * (tauB - sigmaBb / C693) * C1942;
    const double C1944 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1945 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C1946 = R2ScanFxAlphaXD2((tauB - sigmaBb / C693) / C1944) * C1945;
    const double C1947 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1948 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C1949 = std::pow(C1940, 2) * (C1943 + (-C1946 / 10.) / std::pow(C1947, 2) * C1948);
    const double C1950 = (1.174 - (C733 + 1.)) * (C1936 * C1939 / 100. - C1949 / 10.);
    const double C1951 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1952 =
        std::pow(rhoB, C687) * (C1934 * 0 + ScanGxValue(C707) * C1950 / std::pow(C1951, 4));
    const double C1953 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1954 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1955 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C1956 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1953) *
                         (C1954 * sigmaBb / std::pow(C693, 2) - C1955);
    const double C1957 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1958 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1959 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1960 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1959) * sigmaBb * C688 *
                         std::pow(C685, C688 - 1) * C697;
    const double C1961 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1962 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C1963 = R2ScanFxAlphaXD2((tauB - sigmaBb / C693) / C1961) * C1962;
    const double C1964 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1965 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1966 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C1967 =
        (-C1963 / 10.) / std::pow(C1964, 2) * (C1965 * sigmaBb / std::pow(C693, 2) - C1966);
    const double C1968 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1969 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1970 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C1971 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1968) *
                         (C1969 * sigmaBb / std::pow(C693, 2) - C1970);
    const double C1972 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1973 = C1972 * 2 * C688 * std::pow(C685, C688 - 1) * C697;
    const double C1974 =
        std::pow(C1958, 2) * (C1960 / (10. * std::pow(C693, 2)) + C1967) - C1971 * C1973 / 10.;
    const double C1975 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1976 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * C1974 / std::pow(C1975, 4);
    const double C1977 = C1956 / std::pow(C1957, 2) * (1.174 - (C733 + 1.)) * 0 + C1976;
    const double C1978 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1979 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1978);
    const double C1980 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1981 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C1982 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1980) * C1981;
    const double C1983 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1984 = (-C1982 / 10.) / std::pow(C1983, 2) * ScanGxValue(C707);
    const double C1985 = 0.9305257363491 * std::pow(rhoB, C687) * ((C1979 + 1) * 0 - C1984) * C779;
    const double C1986 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1987 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1986) * (1.174 - (C733 + 1.));
    const double C1988 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1989 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C1990 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1988) * C1989;
    const double C1991 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1992 = (-C1990 / 10.) / std::pow(C1991, 2) * (1.174 - (C733 + 1.));
    const double C1993 =
        C687 * std::pow(rhoB, C687 - 1) * (((C733 + C1987) + 1.) * 0 + C1992 * ScanGxValue(C707));
    const double C1994 =
        0.9305257363491 * std::pow(rhoB, C687) * C1977 * C760 + (C1985 + 0.9305257363491 * C1993);
    const double C1995 = 0.9305257363491 * C1929 * C766 + (0.9305257363491 * C1952 * C759 + C1994);
    const double C1996 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1997 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C1996) * (1.174 - (C733 + 1.));
    const double C1998 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C1999 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2000 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2001 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C1998) *
                         (C1999 * sigmaBb / std::pow(C693, 2) - C2000);
    const double C2002 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2003 = C2001 / std::pow(C2002, 2) * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C2004 =
        0.9305257363491 * std::pow(rhoB, C687) * (((C733 + C1997) + 1.) * 0 + C2003) * C766;
    const double C2005 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2006 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2007 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2005) * C2006;
    const double C2008 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2009 = (-C2007 / 10.) / std::pow(C2008, 2) * (1.174 - (C733 + 1.));
    const double C2010 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2011 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2012 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2013 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2011) * C2012;
    const double C2014 = C2010 * -0.002 * sigmaBb * C2013 / (10. * std::pow(C693, 2));
    const double C2015 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2016 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2017 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2016) * C688 *
                         std::pow(C685, C688 - 1) * C697 * sigmaBb;
    const double C2018 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2019 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2020 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2021 = R2ScanFxAlphaXD2((tauB - sigmaBb / C693) / C2018) *
                         (C2019 * sigmaBb / std::pow(C693, 2) - C2020);
    const double C2022 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2023 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2024 = C2017 / std::pow(C693, 2) + C2021 / std::pow(C2022, 2) * C2023;
    const double C2025 = (1.174 - (C733 + 1.)) * (C2014 - std::pow(C2015, 2) * C2024 / 10.);
    const double C2026 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2027 =
        std::pow(rhoB, C687) * (C2009 * 0 + ScanGxValue(C707) * C2025 / std::pow(C2026, 4));
    const double C2028 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2029 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2030 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2031 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2028) *
                         (C2029 * sigmaBb / std::pow(C693, 2) - C2030);
    const double C2032 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2033 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2034 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2035 = (-std::pow(C693, 2) * 0.001 * std::pow(sigmaBb, 2)) / std::pow(C693, 2);
    const double C2036 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2037 = (C2035 - C2036 * sigmaBb * 2 * C693) / std::pow(C693, 4);
    const double C2038 = (tauB - sigmaBb / C693) * 0.001 * sigmaBb * 2 * C693;
    const double C2039 = std::pow(C693, 2) * 0.001 * std::pow(sigmaBb, 2) / std::pow(C693, 2);
    const double C2040 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2034) *
                         (C2037 - (C2038 - C2039) / std::pow(C693, 4));
    const double C2041 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2042 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2043 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2044 = R2ScanFxAlphaXD2((tauB - sigmaBb / C693) / C2041) *
                         (C2042 * sigmaBb / std::pow(C693, 2) - C2043);
    const double C2045 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2046 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2047 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2048 = C2044 / std::pow(C2045, 2) * (C2046 * sigmaBb / std::pow(C693, 2) - C2047);
    const double C2049 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2050 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2051 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2052 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2049) *
                         (C2050 * sigmaBb / std::pow(C693, 2) - C2051);
    const double C2053 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2054 =
        std::pow(C2033, 2) * (C2040 + C2048) - C2052 * C2053 * -0.002 * sigmaBb / std::pow(C693, 2);
    const double C2055 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2056 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * C2054 / std::pow(C2055, 4);
    const double C2057 = C2031 / std::pow(C2032, 2) * (1.174 - (C733 + 1.)) * 0 + C2056;
    const double C2058 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2059 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2058);
    const double C2060 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2061 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2062 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2063 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2060) *
                         (C2061 * sigmaBb / std::pow(C693, 2) - C2062);
    const double C2064 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2065 = (C2059 + 1) * 0 - C2063 / std::pow(C2064, 2) * ScanGxValue(C707);
    const double C2066 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2067 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2066) * (1.174 - (C733 + 1.));
    const double C2068 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2069 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2070 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2071 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2068) *
                         (C2069 * sigmaBb / std::pow(C693, 2) - C2070);
    const double C2072 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2073 = C2071 / std::pow(C2072, 2) * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C2074 = C687 * std::pow(rhoB, C687 - 1) * (((C733 + C2067) + 1.) * 0 + C2073);
    const double C2075 =
        0.9305257363491 * std::pow(rhoB, C687) * C2065 * C779 + 0.9305257363491 * C2074;
    const double C2076 = 0.9305257363491 * C2027 * C759 +
                         (0.9305257363491 * std::pow(rhoB, C687) * C2057 * C760 + C2075);
    const double C2077 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2078 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2077) * (1.174 - (C733 + 1.));
    const double C2079 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2080 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2079);
    const double C2081 =
        std::pow(rhoB, C687) * (((C733 + C2078) + 1.) * 0 + (C2080 + 1) * ScanGxD1(C707));
    const double C2082 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2083 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2084 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2082) * C2083;
    const double C2085 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2086 = (-C2084 / 10.) / std::pow(C2085, 2) * (1.174 - (C733 + 1.));
    const double C2087 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2088 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2089 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2087) * C2088;
    const double C2090 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2091 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2092 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2093 = (1.174 - (C733 + 1.)) * 0 * C2091 / (10. * std::pow(C2092, 2));
    const double C2094 = (C2089 / (10. * std::pow(C2090, 2)) - C2093) * ScanGxValue(C707);
    const double C2095 = 0.9305257363491 * std::pow(rhoB, C687) * (C2086 * 0 + C2094) * C759;
    const double C2096 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2097 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2098 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2099 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2096) *
                         (C2097 * sigmaBb / std::pow(C693, 2) - C2098);
    const double C2100 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2101 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2102 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2103 = (1.174 - (C733 + 1.)) * 0 * (C2101 * sigmaBb / std::pow(C693, 2) - C2102);
    const double C2104 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2105 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2106 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2107 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2108 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2105) *
                         (C2106 * sigmaBb / std::pow(C693, 2) - C2107);
    const double C2109 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2110 =
        (C2103 / std::pow(C2104, 2) - C2108 / std::pow(C2109, 2)) * ScanGxValue(C707);
    const double C2111 = C2099 / std::pow(C2100, 2) * (1.174 - (C733 + 1.)) * 0 + C2110;
    const double C2112 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2113 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2112);
    const double C2114 = std::pow(rhoB, C687) * ((C2113 + 1) * 0 - 0 * ScanGxValue(C707));
    const double C2115 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2116 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2115) * (1.174 - (C733 + 1.));
    const double C2117 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2118 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2117);
    const double C2119 = C687 * std::pow(rhoB, C687 - 1) *
                         (((C733 + C2116) + 1.) * 0 + (C2118 + 1) * ScanGxValue(C707));
    const double C2120 = 0.9305257363491 * std::pow(rhoB, C687) * C2111 * C760 +
                         (0.9305257363491 * C2114 * C779 + 0.9305257363491 * C2119);
    const double C2121 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2122 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2121) * (1.174 - (C733 + 1.));
    const double C2123 = ((C733 + C2122) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C2124 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2125 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2124) * (1.174 - (C733 + 1.));
    const double C2126 =
        ((C733 + C2125) + 1.) * ScanGxD1(C707) + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C2127 = std::pow(rhoB, C687) * C2123 + C687 * std::pow(rhoB, C687 - 1) * C2126;
    const double C2128 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2129 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2130 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2128) * C2129;
    const double C2131 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2132 = (-C2130 / 10.) / std::pow(C2131, 2) * (1.174 - (C733 + 1.));
    const double C2133 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2134 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2135 =
        ScanGxValue(C707) * (1.174 - (C733 + 1.)) * 0 * C2133 / (10. * std::pow(C2134, 2));
    const double C2136 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2137 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2136) * (1.174 - (C733 + 1.));
    const double C2138 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2139 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2140 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2138) * C2139;
    const double C2141 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2142 = (-C2140 / 10.) / std::pow(C2141, 2) * (1.174 - (C733 + 1.));
    const double C2143 =
        C687 * std::pow(rhoB, C687 - 1) * (((C733 + C2137) + 1.) * 0 + C2142 * ScanGxValue(C707));
    const double C2144 = (std::pow(rhoB, C687) * (C2132 * 0 - C2135) + C2143) * C759;
    const double C2145 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2146 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2147 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2148 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2145) *
                         (C2146 * sigmaBb / std::pow(C693, 2) - C2147);
    const double C2149 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2150 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2151 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2152 = (1.174 - (C733 + 1.)) * 0 * (C2150 * sigmaBb / std::pow(C693, 2) - C2151);
    const double C2153 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2154 = C2148 / std::pow(C2149, 2) * (1.174 - (C733 + 1.)) * 0 +
                         ScanGxValue(C707) * C2152 / std::pow(C2153, 2);
    const double C2155 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2156 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2155) * (1.174 - (C733 + 1.));
    const double C2157 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2158 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2159 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2160 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2157) *
                         (C2158 * sigmaBb / std::pow(C693, 2) - C2159);
    const double C2161 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2162 = C2160 / std::pow(C2161, 2) * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C2163 = C687 * std::pow(rhoB, C687 - 1) * (((C733 + C2156) + 1.) * 0 + C2162);
    const double C2164 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2165 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2164);
    const double C2166 = std::pow(rhoB, C687) * ((C2165 + 1) * 0 - 0 * ScanGxValue(C707));
    const double C2167 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2168 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2167) * (1.174 - (C733 + 1.));
    const double C2169 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2170 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2169);
    const double C2171 = C687 * std::pow(rhoB, C687 - 1) *
                         (((C733 + C2168) + 1.) * 0 + (C2170 + 1) * ScanGxValue(C707));
    const double C2172 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2173 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2172) * (1.174 - (C733 + 1.));
    const double C2174 = ((C733 + C2173) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C2175 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2176 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2175) * (1.174 - (C733 + 1.));
    const double C2177 = ((C733 + C2176) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C2178 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2179 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2178) * (1.174 - (C733 + 1.));
    const double C2180 =
        C687 * (C687 - 1) * std::pow(rhoB, C687 - 2) * ((C733 + C2179) + 1.) * ScanGxValue(C707);
    const double C2181 =
        C687 * std::pow(rhoB, C687 - 1) * C2174 + (C687 * std::pow(rhoB, C687 - 1) * C2177 + C2180);
    const double C2182 = 0.9305257363491 * (C2166 + C2171) * C779 + 0.9305257363491 * C2181;
    const double C2183 = 0.9305257363491 * (std::pow(rhoB, C687) * C2154 + C2163) * C760 + C2182;
    const double C2184 = 0.9305257363491 * C2127 * C766 + (0.9305257363491 * C2144 + C2183);
    const double C2185 = (0.9305257363491 * C2081 * C766 + (C2095 + C2120)) * C779 + C2184;
    const double C2186 = C1921 * C766 + (C1995 * C759 + ((C2004 + C2076) * C760 + C2185));
    const double C2187 =
        C1852 * C1812 + ((0.9305257363491 * C1862 + (C1871 + C1889)) * C1799 + C2186);
    matrix.upper[7] = -C2187;

    const double C2188 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2189 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2188) * (1.174 - (C732 + 1.));
    const double C2190 = ((C732 + C2189) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C2191 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2192 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2191);
    const double C2193 = std::pow(rhoA, C687) * ((C2192 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C2194 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2195 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2196 = (-C2195) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2197 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2194) * C2196;
    const double C2198 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2199 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2200 = (-C2199) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2201 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2202 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C2200 / std::pow(C2201, 2);
    const double C2203 = C2197 / std::pow(C2198, 2) * (1.174 - (C732 + 1.)) * 0 + C2202;
    const double C2204 =
        0.9305257363491 * C2193 * C793 + 0.9305257363491 * std::pow(rhoA, C687) * C2203;
    const double C2205 = (0.9305257363491 * std::pow(rhoA, C687) * C2190 * C780 + C2204) * C766;
    const double C2206 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2207 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2206) * (1.174 - (C732 + 1.));
    const double C2208 = ((C732 + C2207) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C2209 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2210 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2209);
    const double C2211 = std::pow(rhoA, C687) * ((C2210 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C2212 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2213 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2214 = (-C2213) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2215 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2212) * C2214;
    const double C2216 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2217 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2218 = (-C2217) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2219 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2220 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C2218 / std::pow(C2219, 2);
    const double C2221 = C2215 / std::pow(C2216, 2) * (1.174 - (C732 + 1.)) * 0 + C2220;
    const double C2222 =
        0.9305257363491 * C2211 * C793 + 0.9305257363491 * std::pow(rhoA, C687) * C2221;
    const double C2223 = (0.9305257363491 * std::pow(rhoA, C687) * C2208 * C780 + C2222) * C759;
    const double C2224 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2225 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2224) * (1.174 - (C732 + 1.));
    const double C2226 = ((C732 + C2225) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C2227 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2228 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2227);
    const double C2229 = std::pow(rhoA, C687) * ((C2228 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C2230 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2231 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2232 = (-C2231) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2233 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2230) * C2232;
    const double C2234 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2235 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2236 = (-C2235) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2237 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2238 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C2236 / std::pow(C2237, 2);
    const double C2239 = C2233 / std::pow(C2234, 2) * (1.174 - (C732 + 1.)) * 0 + C2238;
    const double C2240 =
        0.9305257363491 * C2229 * C793 + 0.9305257363491 * std::pow(rhoA, C687) * C2239;
    const double C2241 = (0.9305257363491 * std::pow(rhoA, C687) * C2226 * C780 + C2240) * C760;
    const double C2242 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2243 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2242) * (1.174 - (C732 + 1.));
    const double C2244 = ((C732 + C2243) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C2245 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2246 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2245);
    const double C2247 = std::pow(rhoA, C687) * ((C2246 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C2248 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2249 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2250 = (-C2249) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2251 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2248) * C2250;
    const double C2252 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2253 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2254 = (-C2253) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2255 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2256 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C2254 / std::pow(C2255, 2);
    const double C2257 = C2251 / std::pow(C2252, 2) * (1.174 - (C732 + 1.)) * 0 + C2256;
    const double C2258 =
        0.9305257363491 * C2247 * C793 + 0.9305257363491 * std::pow(rhoA, C687) * C2257;
    const double C2259 = (0.9305257363491 * std::pow(rhoA, C687) * C2244 * C780 + C2258) * C779;
    const double C2260 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2261 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2260) * (1.174 - (C732 + 1.));
    const double C2262 = ((C732 + C2261) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C2263 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2264 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2263) * (1.174 - (C733 + 1.));
    const double C2265 = ((C733 + C2264) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C2266 = std::pow(rhoA, C687) * C2262 + C687 * std::pow(rhoB, C687 - 1) * C2265;
    const double C2267 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2268 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2267);
    const double C2269 = std::pow(rhoA, C687) * ((C2268 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C2270 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2271 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2270) * (1.174 - (C733 + 1.));
    const double C2272 = ((C733 + C2271) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C2273 = (C2269 + C687 * std::pow(rhoB, C687 - 1) * C2272) * C793;
    const double C2274 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2275 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2276 = (-C2275) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2277 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2274) * C2276;
    const double C2278 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2279 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2280 = (-C2279) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2281 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2282 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C2280 / std::pow(C2281, 2);
    const double C2283 = C2277 / std::pow(C2278, 2) * (1.174 - (C732 + 1.)) * 0 + C2282;
    const double C2284 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2285 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2284) * (1.174 - (C733 + 1.));
    const double C2286 = ((C733 + C2285) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C2287 = std::pow(rhoA, C687) * C2283 + C687 * std::pow(rhoB, C687 - 1) * C2286;
    const double C2288 =
        0.9305257363491 * C2266 * C780 + (0.9305257363491 * C2273 + 0.9305257363491 * C2287);
    matrix.upper[8] = -(C2205 + (C2223 + (C2241 + (C2259 + C2288))));

    const double C2289 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2290 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2289) * (1.174 - (C733 + 1.));
    const double C2291 = ((C733 + C2290) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C2292 = 0.9305257363491 * C687 * std::pow(rhoB, C687 - 1) * C2291;
    const double C2293 = (((0. * C779 - C2292) + 0. * C760) + 0. * C759) + 0. * C766;
    matrix.upper[9] = C2293;

    const double C2294 = (-C764) / std::pow(C703, 2);
    const double C2295 = 2 * C794 * C766 + 2 * C707 * C2294;
    const double C2296 = C2295 / 0.016983563041;
    const double C2297 = -C2296;
    const double C2298 = std::exp(C713) * C797 * C769 + std::exp(C713) * C2297;
    const double C2299 = -9.7865031130890129 * C2298;
    const double C2300 = C2299;
    const double C2301 = C772 + sigmaBb * C2300;
    const double C2302 = 0.065 * C2301;
    const double C2303 = C2301 / C705 - C765 * C801 / std::pow(C705, 2);
    const double C2304 = C2303;
    const double C2305 = C804 * C764 + C703 * C2304;
    const double C2306 = 81. * C2305;
    const double C2307 =
        ((C2302 / C731 +
          ((-C802) / std::pow(C731, 2) - (-C806 * C723 * 2 * C731) / std::pow(C731, 4)) * C778) -
         C2306 * C723 / std::pow(C731, 2)) -
        C774 * C806 / std::pow(C731, 2);
    const double C2308 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2309 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2308) * (1.174 - (C733 + 1.));
    const double C2310 = ((C733 + C2309) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C2311 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2312 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2311) * (1.174 - (C732 + 1.));
    const double C2313 = ((C732 + C2312) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C2314 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2315 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2314) * (1.174 - (C733 + 1.));
    const double C2316 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2317 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2316);
    const double C2318 =
        std::pow(rhoB, C687) * (((C733 + C2315) + 1.) * 0 + (C2317 + 1) * ScanGxValue(C707));
    const double C2319 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2320 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2319);
    const double C2321 = std::pow(rhoB, C687) * ((C2320 + 1) * 0 - 0 * ScanGxValue(C707));
    const double C2322 = 0.9305257363491 * ((std::pow(rhoA, C687) * C2313 + C2318) + C2321 * C807);
    const double C2323 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2324 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2325 = (-C2324) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2326 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2323) * C2325;
    const double C2327 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2328 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2329 = (-C2328) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2330 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2331 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * 0 * C2329 / std::pow(C2330, 2);
    const double C2332 = C2326 / std::pow(C2327, 2) * (1.174 - (C733 + 1.)) * 0 + C2331;
    const double C2333 = 0.9305257363491 * std::pow(rhoB, C687) * C2310 * C794 +
                         (C2322 + 0.9305257363491 * std::pow(rhoB, C687) * C2332);
    const double C2334 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2335 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2334) * (1.174 - (C732 + 1.));
    const double C2336 = ((C732 + C2335) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C2337 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2338 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2337) * (1.174 - (C733 + 1.));
    const double C2339 =
        ((C733 + C2338) + 1.) * ScanGxD1(C707) + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C2340 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2341 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2340) * (1.174 - (C733 + 1.));
    const double C2342 = ((C733 + C2341) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C2343 = (std::pow(rhoA, C687) * C2336 + std::pow(rhoB, C687) * C2339) +
                         std::pow(rhoB, C687) * C2342 * C794;
    const double C2344 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2345 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2344);
    const double C2346 = std::pow(rhoB, C687) * ((C2345 + 1) * 0 - 0 * ScanGxValue(C707));
    const double C2347 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2348 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2349 = (-C2348) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2350 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2347) * C2349;
    const double C2351 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2352 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2353 = (-C2352) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2354 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2355 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * 0 * C2353 / std::pow(C2354, 2);
    const double C2356 = C2350 / std::pow(C2351, 2) * (1.174 - (C733 + 1.)) * 0 + C2355;
    const double C2357 =
        0.9305257363491 * C2346 * C807 + 0.9305257363491 * std::pow(rhoB, C687) * C2356;
    const double C2358 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2359 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2358) * (1.174 - (C733 + 1.));
    const double C2360 =
        ((C733 + C2359) + 1.) * ScanGxD2(C707) + 0 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C2361 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2362 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2361);
    const double C2363 =
        std::pow(rhoB, C687) * ((C2362 + 1) * ScanGxD1(C707) - 0 * ScanGxValue(C707));
    const double C2364 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2365 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2366 = (-C2365) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2367 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2364) * C2366;
    const double C2368 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2369 = C2367 / std::pow(C2368, 2) * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C2370 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2371 = (-C2370) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2372 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2373 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * 0 * C2371 / std::pow(C2372, 2);
    const double C2374 =
        0.9305257363491 * C2363 * C807 + 0.9305257363491 * std::pow(rhoB, C687) * (C2369 + C2373);
    const double C2375 = (0.9305257363491 * std::pow(rhoB, C687) * C2360 * C794 + C2374) * C766;
    const double C2376 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2377 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2376) * (1.174 - (C733 + 1.));
    const double C2378 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2379 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2380 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2378) * C2379;
    const double C2381 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2382 = (-C2380 / 10.) / std::pow(C2381, 2) * (1.174 - (C733 + 1.));
    const double C2383 =
        std::pow(rhoB, C687) * (((C733 + C2377) + 1.) * 0 + C2382 * ScanGxD1(C707));
    const double C2384 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2385 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2384);
    const double C2386 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2387 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2388 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2386) * C2387;
    const double C2389 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2390 = (-C2388 / 10.) / std::pow(C2389, 2) * ScanGxValue(C707);
    const double C2391 = 0.9305257363491 * std::pow(rhoB, C687) * ((C2385 + 1) * 0 - C2390) * C807;
    const double C2392 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2393 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2394 = (-C2393) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2395 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2392) * C2394;
    const double C2396 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2397 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2398 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2399 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2400 = R2ScanFxAlphaXD2((tauB - sigmaBb / C693) / C2398) * C2399;
    const double C2401 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2402 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2403 = (-C2402) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2404 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2405 =
        R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2404) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2406 = (-C2400 / 10.) / std::pow(C2401, 2) * C2403 - C2405 / (10. * C693);
    const double C2407 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2408 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2409 = (-C2408) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2410 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2407) * C2409;
    const double C2411 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2412 = C2411 * 2 * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2413 = (1.174 - (C733 + 1.)) * (std::pow(C2397, 2) * C2406 - C2410 * C2412 / 10.);
    const double C2414 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2415 = C2395 / std::pow(C2396, 2) * (1.174 - (C733 + 1.)) * 0 +
                         ScanGxValue(C707) * C2413 / std::pow(C2414, 4);
    const double C2416 =
        0.9305257363491 * C2383 * C794 + (C2391 + 0.9305257363491 * std::pow(rhoB, C687) * C2415);
    const double C2417 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2418 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2417) * (1.174 - (C733 + 1.));
    const double C2419 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2420 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2421 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2422 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2419) *
                         (C2420 * sigmaBb / std::pow(C693, 2) - C2421);
    const double C2423 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2424 = C2422 / std::pow(C2423, 2) * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C2425 =
        0.9305257363491 * std::pow(rhoB, C687) * (((C733 + C2418) + 1.) * 0 + C2424) * C794;
    const double C2426 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2427 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2426);
    const double C2428 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2429 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2430 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2431 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2428) *
                         (C2429 * sigmaBb / std::pow(C693, 2) - C2430);
    const double C2432 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2433 = (C2427 + 1) * 0 - C2431 / std::pow(C2432, 2) * ScanGxValue(C707);
    const double C2434 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2435 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2436 = (-C2435) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2437 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2434) * C2436;
    const double C2438 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2439 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2440 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2441 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2442 = (C693 * 0.001 * sigmaBb / std::pow(C693, 2) + C2441) / std::pow(C693, 2);
    const double C2443 =
        C693 * 0.001 * sigmaBb / std::pow(C693, 2) - 0.001 * (tauB - sigmaBb / C693);
    const double C2444 =
        R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2440) * (C2442 - C2443 / std::pow(C693, 2));
    const double C2445 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2446 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2447 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2448 = R2ScanFxAlphaXD2((tauB - sigmaBb / C693) / C2445) *
                         (C2446 * sigmaBb / std::pow(C693, 2) - C2447);
    const double C2449 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2450 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2451 = (-C2450) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2452 = std::pow(C2439, 2) * (C2444 + C2448 / std::pow(C2449, 2) * C2451);
    const double C2453 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2454 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2455 = (-C2454) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2456 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2453) * C2455;
    const double C2457 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2458 = C2452 - C2456 * C2457 * -0.002 * sigmaBb / std::pow(C693, 2);
    const double C2459 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2460 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * C2458 / std::pow(C2459, 4);
    const double C2461 = C2437 / std::pow(C2438, 2) * (1.174 - (C733 + 1.)) * 0 + C2460;
    const double C2462 = 0.9305257363491 * std::pow(rhoB, C687) * C2433 * C807 +
                         0.9305257363491 * std::pow(rhoB, C687) * C2461;
    const double C2463 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2464 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2463) * (1.174 - (C733 + 1.));
    const double C2465 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2466 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2465);
    const double C2467 =
        std::pow(rhoB, C687) * (((C733 + C2464) + 1.) * 0 + (C2466 + 1) * ScanGxD1(C707));
    const double C2468 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2469 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2468);
    const double C2470 = std::pow(rhoB, C687) * ((C2469 + 1) * 0 - 0 * ScanGxValue(C707));
    const double C2471 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2472 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2473 = (-C2472) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2474 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2471) * C2473;
    const double C2475 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2476 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2477 = (-C2476) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2478 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2479 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2480 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2481 = (-C2480) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2482 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2479) * C2481;
    const double C2483 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2484 =
        (1.174 - (C733 + 1.)) * 0 * C2477 / std::pow(C2478, 2) - C2482 / std::pow(C2483, 2);
    const double C2485 =
        C2474 / std::pow(C2475, 2) * (1.174 - (C733 + 1.)) * 0 + C2484 * ScanGxValue(C707);
    const double C2486 =
        0.9305257363491 * C2470 * C807 + 0.9305257363491 * std::pow(rhoB, C687) * C2485;
    const double C2487 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2488 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2487) * (1.174 - (C733 + 1.));
    const double C2489 = ((C733 + C2488) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C2490 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2491 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2490) * (1.174 - (C733 + 1.));
    const double C2492 =
        ((C733 + C2491) + 1.) * ScanGxD1(C707) + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C2493 = std::pow(rhoB, C687) * C2489 + C687 * std::pow(rhoB, C687 - 1) * C2492;
    const double C2494 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2495 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2494);
    const double C2496 = std::pow(rhoB, C687) * ((C2495 + 1) * 0 - 0 * ScanGxValue(C707));
    const double C2497 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2498 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2497) * (1.174 - (C733 + 1.));
    const double C2499 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2500 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2499);
    const double C2501 = C687 * std::pow(rhoB, C687 - 1) *
                         (((C733 + C2498) + 1.) * 0 + (C2500 + 1) * ScanGxValue(C707));
    const double C2502 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2503 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2504 = (-C2503) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2505 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2502) * C2504;
    const double C2506 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2507 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2508 = (-C2507) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2509 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2510 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * 0 * C2508 / std::pow(C2509, 2);
    const double C2511 = C2505 / std::pow(C2506, 2) * (1.174 - (C733 + 1.)) * 0 + C2510;
    const double C2512 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2513 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2512) * (1.174 - (C733 + 1.));
    const double C2514 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2515 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2516 = (-C2515) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2517 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2514) * C2516;
    const double C2518 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2519 = C2517 / std::pow(C2518, 2) * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C2520 = C687 * std::pow(rhoB, C687 - 1) * (((C733 + C2513) + 1.) * 0 + C2519);
    const double C2521 = 0.9305257363491 * (C2496 + C2501) * C807 +
                         0.9305257363491 * (std::pow(rhoB, C687) * C2511 + C2520);
    const double C2522 =
        (0.9305257363491 * C2467 * C794 + C2486) * C779 + (0.9305257363491 * C2493 * C794 + C2521);
    const double C2523 = (0.9305257363491 * C2343 + C2357) * C2294 +
                         (C2375 + (C2416 * C759 + ((C2425 + C2462) * C760 + C2522)));
    matrix.upper[10] = -(C2333 * C2307 + C2523);

    const double C2524 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2525 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2524) * (1.174 - (C733 + 1.));
    const double C2526 = ((C733 + C2525) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C2527 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2528 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2529 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2527) * C2528;
    const double C2530 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2531 = (-C2529 / 10.) / std::pow(C2530, 2) * (1.174 - (C733 + 1.));
    const double C2532 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2533 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2534 =
        ScanGxValue(C707) * (1.174 - (C733 + 1.)) * 0 * C2532 / (10. * std::pow(C2533, 2));
    const double C2535 = 0.9305257363491 * std::pow(rhoB, C687) * (C2531 * 0 - C2534) * C759;
    const double C2536 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2537 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2538 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2539 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2536) *
                         (C2537 * sigmaBb / std::pow(C693, 2) - C2538);
    const double C2540 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2541 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2542 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2543 = (1.174 - (C733 + 1.)) * 0 * (C2541 * sigmaBb / std::pow(C693, 2) - C2542);
    const double C2544 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2545 = C2539 / std::pow(C2540, 2) * (1.174 - (C733 + 1.)) * 0 +
                         ScanGxValue(C707) * C2543 / std::pow(C2544, 2);
    const double C2546 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2547 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2546);
    const double C2548 = std::pow(rhoB, C687) * ((C2547 + 1) * 0 - 0 * ScanGxValue(C707));
    const double C2549 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2550 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2549) * (1.174 - (C733 + 1.));
    const double C2551 = ((C733 + C2550) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C2552 = 0.9305257363491 * C687 * std::pow(rhoB, C687 - 1) * C2551;
    const double C2553 = 0.9305257363491 * std::pow(rhoB, C687) * C2545 * C760 +
                         (0.9305257363491 * C2548 * C779 + C2552);
    const double C2554 = 0.9305257363491 * std::pow(rhoB, C687) * C2526 * C766 + (C2535 + C2553);
    matrix.upper[11] = -C2554;

    const double C2555 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2556 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2555) * (1.174 - (C733 + 1.));
    const double C2557 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2558 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2559 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2557) / C2558;
    const double C2560 = ((C733 + C2556) + 1.) * 0 + C2559 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C2561 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2562 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2563 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2561) * C2562;
    const double C2564 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2565 = (-C2563 / 10.) / std::pow(C2564, 2) * (1.174 - (C733 + 1.));
    const double C2566 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2567 =
        R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2566) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2568 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2569 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2570 = R2ScanFxAlphaXD2((tauB - sigmaBb / C693) / C2568) / C2569;
    const double C2571 = (tauB - sigmaBb / C693) * C688 * std::pow(C685, C688 - 1) * C697;
    const double C2572 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * (C2567 + C2570 * C2571);
    const double C2573 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2574 = std::pow(rhoB, C687) * (C2565 * 0 - C2572 / (10. * std::pow(C2573, 2)));
    const double C2575 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2576 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2577 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2578 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2575) *
                         (C2576 * sigmaBb / std::pow(C693, 2) - C2577);
    const double C2579 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2580 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2581 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2580) * 0.001 * sigmaBb;
    const double C2582 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2583 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2584 = R2ScanFxAlphaXD2((tauB - sigmaBb / C693) / C2582) / C2583;
    const double C2585 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2586 = (-(tauB - sigmaBb / C693) * 0.001 * sigmaBb) / std::pow(C693, 2);
    const double C2587 =
        C2581 / std::pow(C693, 2) + C2584 * (C2585 * sigmaBb / std::pow(C693, 2) - C2586);
    const double C2588 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2589 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * C2587 / std::pow(C2588, 2);
    const double C2590 = C2578 / std::pow(C2579, 2) * (1.174 - (C733 + 1.)) * 0 + C2589;
    const double C2591 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2592 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2591);
    const double C2593 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2594 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2595 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2593) / C2594;
    const double C2596 = std::pow(rhoB, C687) * ((C2592 + 1) * 0 - C2595 * ScanGxValue(C707));
    const double C2597 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2598 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2597) * (1.174 - (C733 + 1.));
    const double C2599 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2600 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2601 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2599) / C2600;
    const double C2602 =
        ((C733 + C2598) + 1.) * 0 + C2601 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C2603 = 0.9305257363491 * C687 * std::pow(rhoB, C687 - 1) * C2602;
    const double C2604 = 0.9305257363491 * std::pow(rhoB, C687) * C2590 * C760 +
                         (0.9305257363491 * C2596 * C779 + C2603);
    const double C2605 = 0.9305257363491 * std::pow(rhoB, C687) * C2560 * C766 +
                         (0.9305257363491 * C2574 * C759 + C2604);
    matrix.upper[12] = -C2605;

    const double C2606 = 2 * std::pow(C780, 2);
    const double C2607 = C2606 / 0.016983563041;
    const double C2608 = -C2607;
    const double C2609 = std::exp(C712) * std::pow(C783, 2) + std::exp(C712) * C2608;
    const double C2610 = -9.7865031130890129 * C2609;
    const double C2611 = C2610;
    const double C2612 = 2 * C786 + sigmaAa * C2611;
    const double C2613 = 0.065 * C2612;
    const double C2614 = C2612 / C704;
    const double C2615 = C2614;
    const double C2616 = C702 * C2615;
    const double C2617 = 81. * C2616;
    const double C2618 =
        ((C2613 / C730 +
          ((-C788) / std::pow(C730, 2) - (-C792 * C722 * 2 * C730) / std::pow(C730, 4)) * C792) -
         C2617 * C722 / std::pow(C730, 2)) -
        C788 * C792 / std::pow(C730, 2);
    const double C2619 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2620 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2619) * (1.174 - (C732 + 1.));
    const double C2621 = ((C732 + C2620) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C2622 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2623 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2622) * (1.174 - (C732 + 1.));
    const double C2624 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2625 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2624);
    const double C2626 =
        std::pow(rhoA, C687) * (((C732 + C2623) + 1.) * 0 + (C2625 + 1) * ScanGxValue(C706));
    const double C2627 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2628 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2627) * (1.174 - (C733 + 1.));
    const double C2629 = ((C733 + C2628) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxValue(C707);
    const double C2630 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2631 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2630);
    const double C2632 = std::pow(rhoA, C687) * ((C2631 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C2633 = 0.9305257363491 * ((C2626 + std::pow(rhoB, C687) * C2629) + C2632 * C793);
    const double C2634 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2635 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2636 = (-C2635) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2637 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2634) * C2636;
    const double C2638 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2639 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2640 = (-C2639) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2641 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2642 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C2640 / std::pow(C2641, 2);
    const double C2643 = C2637 / std::pow(C2638, 2) * (1.174 - (C732 + 1.)) * 0 + C2642;
    const double C2644 = 0.9305257363491 * std::pow(rhoA, C687) * C2621 * C780 +
                         (C2633 + 0.9305257363491 * std::pow(rhoA, C687) * C2643);
    const double C2645 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2646 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2645) * (1.174 - (C732 + 1.));
    const double C2647 =
        ((C732 + C2646) + 1.) * ScanGxD2(C706) + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C2648 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2649 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2648);
    const double C2650 =
        std::pow(rhoA, C687) * ((C2649 + 1) * ScanGxD1(C706) - 0 * ScanGxValue(C706));
    const double C2651 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2652 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2653 = (-C2652) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2654 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2651) * C2653;
    const double C2655 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2656 = C2654 / std::pow(C2655, 2) * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C2657 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2658 = (-C2657) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2659 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2660 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C2658 / std::pow(C2659, 2);
    const double C2661 =
        0.9305257363491 * C2650 * C793 + 0.9305257363491 * std::pow(rhoA, C687) * (C2656 + C2660);
    const double C2662 = (0.9305257363491 * std::pow(rhoA, C687) * C2647 * C780 + C2661) * C780;
    const double C2663 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2664 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2663) * (1.174 - (C732 + 1.));
    const double C2665 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2666 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2665);
    const double C2667 =
        std::pow(rhoA, C687) * (((C732 + C2664) + 1.) * 0 + (C2666 + 1) * ScanGxD1(C706));
    const double C2668 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2669 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2668);
    const double C2670 = std::pow(rhoA, C687) * ((C2669 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C2671 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2672 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2673 = (-C2672) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2674 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2671) * C2673;
    const double C2675 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2676 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2677 = (-C2676) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2678 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2679 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2680 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2681 = (-C2680) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2682 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2679) * C2681;
    const double C2683 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2684 =
        (1.174 - (C732 + 1.)) * 0 * C2677 / std::pow(C2678, 2) - C2682 / std::pow(C2683, 2);
    const double C2685 =
        C2674 / std::pow(C2675, 2) * (1.174 - (C732 + 1.)) * 0 + C2684 * ScanGxValue(C706);
    const double C2686 =
        0.9305257363491 * C2670 * C793 + 0.9305257363491 * std::pow(rhoA, C687) * C2685;
    const double C2687 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2688 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2687) * (1.174 - (C732 + 1.));
    const double C2689 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2690 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2691 = (-C2690) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2692 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2689) * C2691;
    const double C2693 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2694 = C2692 / std::pow(C2693, 2) * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C2695 =
        0.9305257363491 * std::pow(rhoA, C687) * (((C732 + C2688) + 1.) * 0 + C2694) * C780;
    const double C2696 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2697 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2696);
    const double C2698 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2699 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2700 = (-C2699) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2701 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2698) * C2700;
    const double C2702 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2703 = (C2697 + 1) * 0 - C2701 / std::pow(C2702, 2) * ScanGxValue(C706);
    const double C2704 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2705 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2706 = (-C2705) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2707 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2704) * C2706;
    const double C2708 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2709 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2710 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2711 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2712 = (-C2711) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2713 = R2ScanFxAlphaXD2((tauA - sigmaAa / C692) / C2710) * C2712;
    const double C2714 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2715 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2716 = (-C2715) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2717 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2718 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2719 = (-C2718) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2720 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2717) * C2719;
    const double C2721 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2722 =
        std::pow(C2709, 2) * C2713 / std::pow(C2714, 2) * C2716 - C2720 * 0.002 * C2721 / C692;
    const double C2723 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2724 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * C2722 / std::pow(C2723, 4);
    const double C2725 = C2707 / std::pow(C2708, 2) * (1.174 - (C732 + 1.)) * 0 + C2724;
    const double C2726 = 0.9305257363491 * std::pow(rhoA, C687) * C2703 * C793 +
                         0.9305257363491 * std::pow(rhoA, C687) * C2725;
    const double C2727 = (0.9305257363491 * C2667 * C780 + C2686) * C793 + (C2695 + C2726);
    matrix.upper[13] = -(C2644 * C2618 + (C2662 + C2727));

    const double C2728 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2729 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2728) * (1.174 - (C732 + 1.));
    const double C2730 = ((C732 + C2729) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C2731 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2732 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2731);
    const double C2733 = std::pow(rhoA, C687) * ((C2732 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C2734 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2735 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2736 = (-C2735) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2737 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2734) * C2736;
    const double C2738 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2739 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2740 = (-C2739) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2741 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2742 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C2740 / std::pow(C2741, 2);
    const double C2743 = C2737 / std::pow(C2738, 2) * (1.174 - (C732 + 1.)) * 0 + C2742;
    const double C2744 =
        0.9305257363491 * C2733 * C793 + 0.9305257363491 * std::pow(rhoA, C687) * C2743;
    const double C2745 = -(0.9305257363491 * std::pow(rhoA, C687) * C2730 * C780 + C2744);
    matrix.upper[14] = C2745;

    const double C2746 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2747 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2746) * (1.174 - (C732 + 1.));
    const double C2748 = ((C732 + C2747) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C2749 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2750 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2749);
    const double C2751 = std::pow(rhoA, C687) * ((C2750 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C2752 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2753 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2754 = (-C2753) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2755 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2752) * C2754;
    const double C2756 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2757 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2758 = (-C2757) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2759 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2760 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C2758 / std::pow(C2759, 2);
    const double C2761 = C2755 / std::pow(C2756, 2) * (1.174 - (C732 + 1.)) * 0 + C2760;
    const double C2762 =
        0.9305257363491 * C2751 * C793 + 0.9305257363491 * std::pow(rhoA, C687) * C2761;
    const double C2763 = (0.9305257363491 * std::pow(rhoA, C687) * C2748 * C780 + C2762) * C794;
    const double C2764 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2765 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2764) * (1.174 - (C732 + 1.));
    const double C2766 = ((C732 + C2765) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C2767 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2768 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2767);
    const double C2769 = std::pow(rhoA, C687) * ((C2768 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C2770 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2771 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2772 = (-C2771) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2773 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2770) * C2772;
    const double C2774 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2775 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2776 = (-C2775) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2777 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2778 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C2776 / std::pow(C2777, 2);
    const double C2779 = C2773 / std::pow(C2774, 2) * (1.174 - (C732 + 1.)) * 0 + C2778;
    const double C2780 =
        0.9305257363491 * C2769 * C793 + 0.9305257363491 * std::pow(rhoA, C687) * C2779;
    const double C2781 = (0.9305257363491 * std::pow(rhoA, C687) * C2766 * C780 + C2780) * C807;
    const double C2782 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2783 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2782) * (1.174 - (C732 + 1.));
    const double C2784 = ((C732 + C2783) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C2785 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2786 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2785);
    const double C2787 = std::pow(rhoA, C687) * ((C2786 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C2788 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2789 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2790 = (-C2789) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2791 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2788) * C2790;
    const double C2792 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2793 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2794 = (-C2793) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2795 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2796 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C2794 / std::pow(C2795, 2);
    const double C2797 = C2791 / std::pow(C2792, 2) * (1.174 - (C732 + 1.)) * 0 + C2796;
    const double C2798 =
        0.9305257363491 * C2787 * C793 + 0.9305257363491 * std::pow(rhoA, C687) * C2797;
    const double C2799 = C2781 + (0.9305257363491 * std::pow(rhoA, C687) * C2784 * C780 + C2798);
    matrix.upper[15] = -(C2763 + C2799);

    const double C2800 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2801 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2800) * (1.174 - (C732 + 1.));
    const double C2802 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2803 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2804 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2802) / C2803;
    const double C2805 = ((C732 + C2801) + 1.) * 0 + C2804 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C2806 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2807 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2806);
    const double C2808 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2809 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2810 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2808) / C2809;
    const double C2811 = std::pow(rhoA, C687) * ((C2807 + 1) * 0 - C2810 * ScanGxValue(C706));
    const double C2812 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2813 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2814 = (-C2813) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2815 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2812) * C2814;
    const double C2816 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2817 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2818 = -0.001 * R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2817);
    const double C2819 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2820 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2821 = R2ScanFxAlphaXD2((tauA - sigmaAa / C692) / C2819) / C2820;
    const double C2822 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2823 = (-C2822) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2824 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * (C2818 / C692 + C2821 * C2823);
    const double C2825 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2826 =
        C2815 / std::pow(C2816, 2) * (1.174 - (C732 + 1.)) * 0 + C2824 / std::pow(C2825, 2);
    const double C2827 =
        0.9305257363491 * C2811 * C793 + 0.9305257363491 * std::pow(rhoA, C687) * C2826;
    const double C2828 = -(0.9305257363491 * std::pow(rhoA, C687) * C2805 * C780 + C2827);
    matrix.upper[16] = C2828;

    const double C2829 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2830 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2829) * (1.174 - (C732 + 1.));
    const double C2831 = ((C732 + C2830) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxD1(C706);
    const double C2832 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2833 =
        0 * (1.174 - (C732 + 1.)) - R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2832);
    const double C2834 = std::pow(rhoA, C687) * ((C2833 + 1) * 0 - 0 * ScanGxValue(C706));
    const double C2835 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2836 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2837 = (-C2836) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2838 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C2835) * C2837;
    const double C2839 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2840 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2841 = (-C2840) / C692 - 0.001 * (tauA - sigmaAa / C692) / C692;
    const double C2842 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2843 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 * C2841 / std::pow(C2842, 2);
    const double C2844 = C2838 / std::pow(C2839, 2) * (1.174 - (C732 + 1.)) * 0 + C2843;
    const double C2845 =
        0.9305257363491 * C2834 * C793 + 0.9305257363491 * std::pow(rhoA, C687) * C2844;
    const double C2846 = -(0.9305257363491 * std::pow(rhoA, C687) * C2831 * C780 + C2845);
    matrix.upper[17] = C2846;

    matrix.upper[18] = 0.;

    matrix.upper[19] = (0. * C807 + 0. * C794) + 0.;

    matrix.upper[20] = 0.;

    matrix.upper[21] = 0.;

    const double C2847 = 2 * std::pow(C794, 2);
    const double C2848 = C2847 / 0.016983563041;
    const double C2849 = -C2848;
    const double C2850 = std::exp(C713) * std::pow(C797, 2) + std::exp(C713) * C2849;
    const double C2851 = -9.7865031130890129 * C2850;
    const double C2852 = C2851;
    const double C2853 = 2 * C800 + sigmaBb * C2852;
    const double C2854 = 0.065 * C2853;
    const double C2855 = C2853 / C705;
    const double C2856 = C2855;
    const double C2857 = C703 * C2856;
    const double C2858 = 81. * C2857;
    const double C2859 =
        ((C2854 / C731 +
          ((-C802) / std::pow(C731, 2) - (-C806 * C723 * 2 * C731) / std::pow(C731, 4)) * C806) -
         C2858 * C723 / std::pow(C731, 2)) -
        C802 * C806 / std::pow(C731, 2);
    const double C2860 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2861 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2860) * (1.174 - (C733 + 1.));
    const double C2862 = ((C733 + C2861) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C2863 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C2864 =
        R2ScanFxAlphaXValue((tauA - sigmaAa / C692) / C2863) * (1.174 - (C732 + 1.));
    const double C2865 = ((C732 + C2864) + 1.) * 0 + 0 * (1.174 - (C732 + 1.)) * ScanGxValue(C706);
    const double C2866 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2867 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2866) * (1.174 - (C733 + 1.));
    const double C2868 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2869 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2868);
    const double C2870 =
        std::pow(rhoB, C687) * (((C733 + C2867) + 1.) * 0 + (C2869 + 1) * ScanGxValue(C707));
    const double C2871 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2872 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2871);
    const double C2873 = std::pow(rhoB, C687) * ((C2872 + 1) * 0 - 0 * ScanGxValue(C707));
    const double C2874 = 0.9305257363491 * ((std::pow(rhoA, C687) * C2865 + C2870) + C2873 * C807);
    const double C2875 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2876 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2877 = (-C2876) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2878 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2875) * C2877;
    const double C2879 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2880 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2881 = (-C2880) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2882 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2883 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * 0 * C2881 / std::pow(C2882, 2);
    const double C2884 = C2878 / std::pow(C2879, 2) * (1.174 - (C733 + 1.)) * 0 + C2883;
    const double C2885 = 0.9305257363491 * std::pow(rhoB, C687) * C2862 * C794 +
                         (C2874 + 0.9305257363491 * std::pow(rhoB, C687) * C2884);
    const double C2886 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2887 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2886) * (1.174 - (C733 + 1.));
    const double C2888 =
        ((C733 + C2887) + 1.) * ScanGxD2(C707) + 0 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C2889 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2890 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2889);
    const double C2891 =
        std::pow(rhoB, C687) * ((C2890 + 1) * ScanGxD1(C707) - 0 * ScanGxValue(C707));
    const double C2892 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2893 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2894 = (-C2893) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2895 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2892) * C2894;
    const double C2896 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2897 = C2895 / std::pow(C2896, 2) * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C2898 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2899 = (-C2898) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2900 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2901 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * 0 * C2899 / std::pow(C2900, 2);
    const double C2902 =
        0.9305257363491 * C2891 * C807 + 0.9305257363491 * std::pow(rhoB, C687) * (C2897 + C2901);
    const double C2903 = (0.9305257363491 * std::pow(rhoB, C687) * C2888 * C794 + C2902) * C794;
    const double C2904 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2905 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2904) * (1.174 - (C733 + 1.));
    const double C2906 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2907 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2906);
    const double C2908 =
        std::pow(rhoB, C687) * (((C733 + C2905) + 1.) * 0 + (C2907 + 1) * ScanGxD1(C707));
    const double C2909 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2910 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2909);
    const double C2911 = std::pow(rhoB, C687) * ((C2910 + 1) * 0 - 0 * ScanGxValue(C707));
    const double C2912 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2913 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2914 = (-C2913) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2915 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2912) * C2914;
    const double C2916 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2917 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2918 = (-C2917) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2919 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2920 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2921 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2922 = (-C2921) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2923 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2920) * C2922;
    const double C2924 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2925 =
        (1.174 - (C733 + 1.)) * 0 * C2918 / std::pow(C2919, 2) - C2923 / std::pow(C2924, 2);
    const double C2926 =
        C2915 / std::pow(C2916, 2) * (1.174 - (C733 + 1.)) * 0 + C2925 * ScanGxValue(C707);
    const double C2927 =
        0.9305257363491 * C2911 * C807 + 0.9305257363491 * std::pow(rhoB, C687) * C2926;
    const double C2928 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2929 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2928) * (1.174 - (C733 + 1.));
    const double C2930 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2931 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2932 = (-C2931) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2933 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2930) * C2932;
    const double C2934 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2935 = C2933 / std::pow(C2934, 2) * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C2936 =
        0.9305257363491 * std::pow(rhoB, C687) * (((C733 + C2929) + 1.) * 0 + C2935) * C794;
    const double C2937 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2938 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2937);
    const double C2939 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2940 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2941 = (-C2940) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2942 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2939) * C2941;
    const double C2943 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2944 = (C2938 + 1) * 0 - C2942 / std::pow(C2943, 2) * ScanGxValue(C707);
    const double C2945 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2946 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2947 = (-C2946) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2948 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2945) * C2947;
    const double C2949 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2950 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2951 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2952 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2953 = (-C2952) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2954 = R2ScanFxAlphaXD2((tauB - sigmaBb / C693) / C2951) * C2953;
    const double C2955 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2956 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2957 = (-C2956) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2958 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2959 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2960 = (-C2959) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2961 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2958) * C2960;
    const double C2962 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2963 =
        std::pow(C2950, 2) * C2954 / std::pow(C2955, 2) * C2957 - C2961 * 0.002 * C2962 / C693;
    const double C2964 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2965 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * C2963 / std::pow(C2964, 4);
    const double C2966 = C2948 / std::pow(C2949, 2) * (1.174 - (C733 + 1.)) * 0 + C2965;
    const double C2967 = 0.9305257363491 * std::pow(rhoB, C687) * C2944 * C807 +
                         0.9305257363491 * std::pow(rhoB, C687) * C2966;
    const double C2968 = (0.9305257363491 * C2908 * C794 + C2927) * C807 + (C2936 + C2967);
    matrix.upper[22] = -(C2885 * C2859 + (C2903 + C2968));

    const double C2969 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2970 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2969) * (1.174 - (C733 + 1.));
    const double C2971 = ((C733 + C2970) + 1.) * 0 + 0 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C2972 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2973 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2972);
    const double C2974 = std::pow(rhoB, C687) * ((C2973 + 1) * 0 - 0 * ScanGxValue(C707));
    const double C2975 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2976 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2977 = (-C2976) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2978 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2975) * C2977;
    const double C2979 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2980 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2981 = (-C2980) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C2982 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2983 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * 0 * C2981 / std::pow(C2982, 2);
    const double C2984 = C2978 / std::pow(C2979, 2) * (1.174 - (C733 + 1.)) * 0 + C2983;
    const double C2985 =
        0.9305257363491 * C2974 * C807 + 0.9305257363491 * std::pow(rhoB, C687) * C2984;
    const double C2986 = -(0.9305257363491 * std::pow(rhoB, C687) * C2971 * C794 + C2985);
    matrix.upper[23] = C2986;

    const double C2987 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2988 =
        R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2987) * (1.174 - (C733 + 1.));
    const double C2989 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2990 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2991 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2989) / C2990;
    const double C2992 = ((C733 + C2988) + 1.) * 0 + C2991 * (1.174 - (C733 + 1.)) * ScanGxD1(C707);
    const double C2993 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2994 =
        0 * (1.174 - (C733 + 1.)) - R2ScanFxAlphaXValue((tauB - sigmaBb / C693) / C2993);
    const double C2995 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2996 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C2997 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2995) / C2996;
    const double C2998 = std::pow(rhoB, C687) * ((C2994 + 1) * 0 - C2997 * ScanGxValue(C707));
    const double C2999 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C3000 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C3001 = (-C3000) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C3002 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C2999) * C3001;
    const double C3003 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C3004 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C3005 = -0.001 * R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C3004);
    const double C3006 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C3007 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C3008 = R2ScanFxAlphaXD2((tauB - sigmaBb / C693) / C3006) / C3007;
    const double C3009 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C3010 = (-C3009) / C693 - 0.001 * (tauB - sigmaBb / C693) / C693;
    const double C3011 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * (C3005 / C693 + C3008 * C3010);
    const double C3012 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C3013 =
        C3002 / std::pow(C3003, 2) * (1.174 - (C733 + 1.)) * 0 + C3011 / std::pow(C3012, 2);
    const double C3014 =
        0.9305257363491 * C2998 * C807 + 0.9305257363491 * std::pow(rhoB, C687) * C3013;
    const double C3015 = -(0.9305257363491 * std::pow(rhoB, C687) * C2992 * C794 + C3014);
    matrix.upper[24] = C3015;

    const double C3016 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C3017 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C3018 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C3016) / C3017;
    const double C3019 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C3020 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C3021 = R2ScanFxAlphaXD2((tauA - sigmaAa / C692) / C3019) / C3020;
    const double C3022 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C3023 = ScanGxValue(C706) * (1.174 - (C732 + 1.)) * C3021 / C3022;
    const double C3024 = std::pow(rhoA, C687) * (C3018 * (1.174 - (C732 + 1.)) * 0 + C3023);
    matrix.upper[25] = -0.9305257363491 * C3024;

    const double C3025 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C3026 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C3027 = R2ScanFxAlphaXD1((tauA - sigmaAa / C692) / C3025) / C3026;
    const double C3028 = std::pow(C684, C688) * C697 / 10. + 0.001 * sigmaAa / C692;
    const double C3029 =
        C3027 * (1.174 - (C732 + 1.)) * 0 + ScanGxValue(C706) * (1.174 - (C732 + 1.)) * 0 / C3028;
    matrix.upper[26] = -0.9305257363491 * std::pow(rhoA, C687) * C3029;

    const double C3030 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C3031 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C3032 = R2ScanFxAlphaXD1((tauB - sigmaBb / C693) / C3030) / C3031;
    const double C3033 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C3034 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C3035 = R2ScanFxAlphaXD2((tauB - sigmaBb / C693) / C3033) / C3034;
    const double C3036 = std::pow(C685, C688) * C697 / 10. + 0.001 * sigmaBb / C693;
    const double C3037 = ScanGxValue(C707) * (1.174 - (C733 + 1.)) * C3035 / C3036;
    const double C3038 = std::pow(rhoB, C687) * (C3032 * (1.174 - (C733 + 1.)) * 0 + C3037);
    matrix.upper[27] = -0.9305257363491 * C3038;
}

} // namespace excgrid
