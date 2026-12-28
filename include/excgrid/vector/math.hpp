#pragma once

/// \file
/// Elementary functions for packs.
///
/// They use additions, multiplications, divisions, square roots and bit operations
/// only, so every pack type returns the same bits. The error bounds are measured by
/// tools/measure_accuracy.cpp.

#include "excgrid/vector/pack.hpp"

namespace excgrid::vector {
inline namespace EXCGRID_VECTOR_ABI {

namespace detail {

/// 2^52 + 2^51: adding it rounds a small number to an integer.
inline constexpr double kRoundingShift = 6755399441055744.0;
inline constexpr double kLn2High = 6.93147180369123816490e-01;
inline constexpr double kLn2Low = 1.90821492927058770002e-10;

/// x = 2^exponent * mantissa, with the mantissa between sqrt(1/2) and sqrt(2).
template <class T> struct SplitNumber {
    T exponent; ///< The power of two.
    T mantissa; ///< The remaining factor.
};

template <class T> EXCGRID_VECTOR_INLINE SplitNumber<T> Split(T x) noexcept {
    const auto bits = ToBits(x);
    // The bits of sqrt(1/2), minus 1024 in the exponent field.
    const auto field = FromExponentField(
        SubtractBits(bits, BroadcastBits(x, 0x3FE6A09E667F3BCDULL - 0x4000000000000000ULL)));
    const T exponent = FromBits(OrBits(field, BroadcastBits(x, 0x4330000000000000ULL))) -
                       T(4503599627370496.0 + 1024.0);
    const T mantissa =
        FromBits(SubtractBits(bits, ToExponentField(SubtractBits(field, BroadcastBits(x, 1024)))));
    return {exponent, mantissa};
}

/// value * 2^k for an integer k that was added to kRoundingShift.
template <class T> EXCGRID_VECTOR_INLINE T Scale(T value, T shiftedExponent) noexcept {
    return FromBits(AddBits(ToBits(value), ToExponentField(ToBits(shiftedExponent))));
}

template <std::size_t kCount> struct Coefficients {
    double values[kCount]; ///< From the constant to the highest power.
};

/// A polynomial by Horner's rule.
template <int kIndex = 0, std::size_t kCount, class T>
EXCGRID_VECTOR_INLINE T Polynomial(const Coefficients<kCount>& coefficients, T x) noexcept {
    if constexpr (kIndex + 1 == static_cast<int>(kCount))
    {
        return T(coefficients.values[kIndex]);
    } else
    {
        return T(coefficients.values[kIndex]) + x * Polynomial<kIndex + 1>(coefficients, x);
    }
}

} // namespace detail

/// The natural logarithm of a positive normal number.
/// \param x The argument.
/// \returns ln x.
/// \ingroup excgrid-vector
template <class T> EXCGRID_VECTOR_INLINE T Log(T x) noexcept {
    const auto parts = detail::Split(x);
    const T k = parts.exponent;
    const T f = parts.mantissa - T(1.0);
    const T s = f / (T(2.0) + f);
    const T z = s * s;
    const T w = z * z;
    const T odd = w * (T(3.999999999940941908e-01) +
                       w * (T(2.222219843214978396e-01) + w * T(1.531383769920937332e-01)));
    const T even = z * (T(6.666666666666735130e-01) +
                        w * (T(2.857142874366239149e-01) +
                             w * (T(1.818357216161805012e-01) + w * T(1.479819860511658591e-01))));
    const T half = T(0.5) * f * f;
    return k * T(detail::kLn2High) -
           ((half - (s * (half + (odd + even)) + k * T(detail::kLn2Low))) - f);
}

/// ln(1 + x) for x > -1, accurate for small x as well.
/// \param x The argument.
/// \returns ln(1 + x).
/// \ingroup excgrid-vector
template <class T> EXCGRID_VECTOR_INLINE T Log1p(T x) noexcept {
    const T sum = T(1.0) + x;
    // The part of x (or of 1, when x is the larger number) lost in the sum.
    const T lost = Select(x < T(1.0), x - (sum - T(1.0)), T(1.0) - (sum - x));
    return Log(sum) + lost / sum;
}

namespace detail {

/// exp(x) = 2^k (1 + remainder).
template <class T> struct ExponentialParts {
    T shifted; ///< k, added to kRoundingShift.
    T remainder; ///< The remainder.
};

template <class T> EXCGRID_VECTOR_INLINE ExponentialParts<T> SplitExponential(T argument) noexcept {
    const T x = Min(Max(argument, T(-708.0)), T(709.0));
    const T shifted = x * T(1.4426950408889634074) + T(kRoundingShift);
    const T k = shifted - T(kRoundingShift);
    const T high = x - k * T(kLn2High);
    const T low = k * T(kLn2Low);
    const T r = high - low;
    const T t = r * r;
    const T c =
        r -
        t * (T(1.66666666666666019037e-01) +
             t * (T(-2.77777777770155933842e-03) +
                  t * (T(6.61375632143793436117e-05) +
                       t * (T(-1.65339022054652515390e-06) + t * T(4.13813679705723846039e-08)))));
    return {shifted, high - (low - (r * c) / (T(2.0) - c))};
}

} // namespace detail

/// The exponential function; the argument is limited to [-708, 709], so that the
/// result is always a normal number.
/// \param x The argument.
/// \returns exp x.
/// \ingroup excgrid-vector
template <class T> EXCGRID_VECTOR_INLINE T Exp(T x) noexcept {
    const auto parts = detail::SplitExponential(x);
    return detail::Scale(T(1.0) + parts.remainder, parts.shifted);
}

/// exp(x) - 1, accurate for small x as well.
/// \param x The argument, at most 709.
/// \returns exp(x) - 1.
/// \ingroup excgrid-vector
template <class T> EXCGRID_VECTOR_INLINE T Expm1(T x) noexcept {
    const auto parts = detail::SplitExponential(x);
    const T power = detail::Scale(T(1.0), parts.shifted);
    return power * parts.remainder + (power - T(1.0));
}

/// The cube root of a positive normal number.
/// \param x The argument.
/// \returns The cube root.
/// \ingroup excgrid-vector
template <class T> EXCGRID_VECTOR_INLINE T Cbrt(T x) noexcept {
    const auto parts = detail::Split(x);
    const T shifted = parts.exponent * T(1.0 / 3.0) + T(detail::kRoundingShift);
    const T third = shifted - T(detail::kRoundingShift);
    // The exponent is 3 * third + rest, with rest -1, 0 or 1.
    const T rest = parts.exponent - T(3.0) * third;
    const T m = parts.mantissa;
    const T scaled = Select(rest < T(-0.5), T(0.5) * m, Select(T(0.5) < rest, T(2.0) * m, m));
    const T factor = Select(rest < T(-0.5),
                            T(0.79370052598409973738),
                            Select(T(0.5) < rest, T(1.25992104989487316477), T(1.0)));
    // A quadratic start, good to 0.06 percent, and two steps of Halley's method.
    const T start = factor * (T(0.55370566) + m * (T(0.55366203) - m * T(0.10747695)));
    const T cube = start * start * start;
    const T better = start * (cube + T(2.0) * scaled) / (T(2.0) * cube + scaled);
    const T betterCube = better * better * better;
    const T root = better - better * (betterCube - scaled) / (T(2.0) * betterCube + scaled);
    return detail::Scale(root, shifted);
}

/// The inverse tangent of a number that is not negative.
/// \param x The argument.
/// \returns arctan x.
/// \ingroup excgrid-vector
template <class T> EXCGRID_VECTOR_INLINE T Atan(T x) noexcept {
    const auto large = T(2.41421356237309504880) < x;
    const auto middle = T(0.41421356237309504880) < x;
    const T numerator = Select(large, T(-1.0), Select(middle, x - T(1.0), x));
    const T denominator = Select(large, x, Select(middle, x + T(1.0), T(1.0)));
    const T offset =
        Select(large, T(1.57079632679489655800), Select(middle, T(0.78539816339744827900), T(0.0)));
    const T offsetLow = Select(large,
                               T(6.12323399573676603587e-17),
                               Select(middle, T(3.06161699786838301793e-17), T(0.0)));
    const T y = numerator / denominator;
    const T z = y * y;
    constexpr detail::Coefficients<11> kSeries{{3.33333333333329318027e-01,
                                                -1.99999999998764832476e-01,
                                                1.42857142725034663711e-01,
                                                -1.11111104054623557880e-01,
                                                9.09088713343650656196e-02,
                                                -7.69187620504482999495e-02,
                                                6.66107313738753120669e-02,
                                                -5.83357013379057348645e-02,
                                                4.97687799461593236017e-02,
                                                -3.65315727442169155270e-02,
                                                1.62858201153657823623e-02}};
    return offset + (y - (y * z * detail::Polynomial(kSeries, z) - offsetLow));
}

/// exp(b^2) erfc(b) for b >= 1.
/// \param b The argument.
/// \returns The scaled complementary error function, with an absolute error below 1e-16.
/// \ingroup excgrid-vector
template <class T> EXCGRID_VECTOR_INLINE T ScaledErfc(T b) noexcept {
    // A polynomial in 1/(b + 2) - 1/6, fitted at the Chebyshev points; its largest
    // error is 9e-17.
    constexpr detail::Coefficients<20> kFit{
        {0.13699945762506147, 1.1658062194207726,  2.680364168963209,   4.303837045952718,
         3.2873920948881716,  -3.4612940224610727, -10.060646908330112, 3.1785750409370825,
         31.14599399252174,   -8.128248253688891,  -114.82893364805663, 72.08560049119407,
         463.70840403838747,  -663.2731252961289,  -1746.8555790106168, 5116.8421108424045,
         4666.138358118799,   -30369.629805087367, -3963.4544355492085, 103243.0781431623}};
    return detail::Polynomial(kFit, T(1.0) / (b + T(2.0)) - T(1.0 / 6.0));
}

/// A function's value and its first three derivatives.
/// \ingroup excgrid-vector
template <class T> struct Derivatives {
    T value; ///< The value.
    T first; ///< The first derivative.
    T second; ///< The second derivative.
    T third; ///< The third derivative.
};

/// W(u) = arsinh(sqrt(u)) / sqrt(u) and its derivatives by u, for u >= 0.
///
/// W is smooth at u = 0. Its derivatives are linked by
/// 2 u W' + W = (1 + u)^(-1/2) and by the derivatives of this equation. For u < 1
/// the third derivative comes from a polynomial and the equations are solved for
/// the lower ones; for u >= 1 the value comes from the logarithm and they are
/// solved for the higher ones. Both directions lose no digits.
/// \param u The argument.
/// \returns The value and three derivatives.
/// \ingroup excgrid-vector
template <class T> EXCGRID_VECTOR_INLINE Derivatives<T> ArsinhRatio(T u) noexcept {
    constexpr detail::Coefficients<23> kThird{
        {-0.0880060160193401,   0.16243290050886913,   -0.20173730539229998,  0.2104927062064847,
         -0.198991443850837,    0.17654579384598665,   -0.14985596749735544,  0.12312948029085453,
         -0.0986804745000099,   0.07754569280878075,   -0.059974952166788165, 0.0457778014560601,
         -0.03455999441563759,  0.025870365189928152,  -0.0191920448205455,   0.013981139734221104,
         -0.010240062733666556, 0.008160647514333302,  -0.005902879675366729, 0.00228223759605737,
         -0.001658252966532766, 0.0043508711377802526, -0.003092574092395085}};
    const T one(1.0);
    const T inverse = one / (one + u);
    const T r = Sqrt(inverse);
    const T r1 = T(-0.5) * r * inverse;
    const T r2 = T(-1.5) * r1 * inverse;

    const T small3 = detail::Polynomial(kThird, u - T(0.5));
    const T twice = T(2.0) * u;
    const T small2 = (r2 - twice * small3) * T(0.2);
    const T small1 = (r1 - twice * small2) * T(1.0 / 3.0);
    const T small0 = r - twice * small1;

    const T safe = Max(u, one);
    const T root = Sqrt(safe);
    const T half = T(0.5) / safe;
    const T large0 = Log(root + Sqrt(one + safe)) / root;
    const T large1 = (r - large0) * half;
    const T large2 = (r1 - T(3.0) * large1) * half;
    const T large3 = (r2 - T(5.0) * large2) * half;

    const auto isSmall = u < one;
    return {Select(isSmall, small0, large0),
            Select(isSmall, small1, large1),
            Select(isSmall, small2, large2),
            Select(isSmall, small3, large3)};
}

/// The attenuation of short-range exchange: a^2 F(a) and its derivatives, for a > 0,
/// where F(a) = 1 - (8/3) a [sqrt(pi) erf(1/(2a)) + (2a - 4a^3) exp(-1/(4a^2)) - 3a + 4a^3].
///
/// The factor a^2 makes the function flat for large a; its derivatives then have no
/// cancelling terms.
/// \param a The argument, omega / (2 k).
/// \returns The value and three derivatives.
/// \ingroup excgrid-vector
template <class T> EXCGRID_VECTOR_INLINE Derivatives<T> ShortRangeAttenuation(T a) noexcept {
    // For a >= 0.25, the Taylor series in 1/(4 a^2).
    constexpr detail::Coefficients<32> kValue{
        {0.027777777777777776,    -0.004166666666666667,   0.0005952380952380953,
         -7.716049382716049e-05,  9.018759018759019e-06,   -9.53907203907204e-07,
         9.185773074661964e-08,   -8.105093889407615e-09,  6.592660101432031e-10,
         -4.970656425682881e-11,  3.4910964862655686e-12,  -2.294149119545945e-13,
         1.4161414318184846e-14,  -8.240478159288595e-16,  4.53460847475084e-17,
         -2.3665465103918524e-18, 1.1743764638034756e-19,  -5.554483274746169e-21,
         2.509351418383495e-22,   -1.084974560054948e-23,  4.497872291431028e-25,
         -1.7908195234401314e-26, 6.858457749345184e-28,   -2.530200268596732e-29,
         9.003617513525045e-31,   -3.0942351293111676e-32, 1.0281784442225197e-33,
         -3.307006691943777e-35,  1.0306144419945067e-36,  -3.1150743892251994e-38,
         9.139948905374563e-40,   -2.60550579655474e-41}};
    constexpr detail::Coefficients<31> kFirst{
        {0.008333333333333333,   -0.002380952380952381,   0.000462962962962963,
         -7.215007215007215e-05, 9.539072039072039e-06,   -1.1022927689594355e-06,
         1.1347131445170662e-07, -1.054825616229125e-08,  8.947181566229185e-10,
         -6.982192972531136e-11, 5.047128063001079e-12,   -3.398739436364363e-13,
         2.1425243214150348e-14, -1.2696903729302351e-15, 7.099639531175558e-17,
         -3.758004684171122e-18, 1.8885243134136973e-19,  -9.033665106180582e-21,
         4.1229033282088024e-22, -1.799148916572411e-23,  7.521441998448552e-25,
         -3.017721409711881e-26, 1.1638921235544968e-27,  -4.3217364064920215e-29,
         1.5471175646555838e-30, -5.346527909957102e-32,  1.7857836136496394e-33,
         -5.771440875169238e-35, 1.8067431457506158e-36,  -5.483969343224738e-38,
         1.6154135938639387e-39}};
    constexpr detail::Coefficients<31> kSecond{{-0.025,
                                                0.011904761904761904,
                                                -0.0032407407407407406,
                                                0.0006493506493506494,
                                                -0.00010492979242979244,
                                                1.4329805996472663e-05,
                                                -1.702069716775599e-06,
                                                1.7932035475895124e-07,
                                                -1.6999644975835453e-08,
                                                1.4662605242315387e-09,
                                                -1.1608394544902481e-10,
                                                8.496848590910907e-12,
                                                -5.784815667820594e-13,
                                                3.682102081497682e-14,
                                                -2.200888254664423e-15,
                                                1.2401415457764704e-16,
                                                -6.609835096947941e-18,
                                                3.3424560892868155e-19,
                                                -1.607932298001433e-20,
                                                7.376510557946885e-22,
                                                -3.2342200593328775e-23,
                                                1.3579746343703465e-24,
                                                -5.470292980706135e-26,
                                                2.1176508391810905e-27,
                                                -7.890299579743478e-29,
                                                2.8336597922772643e-30,
                                                -9.821809875073018e-32,
                                                3.2897212988464656e-33,
                                                -1.0659784559928633e-34,
                                                3.34522129936709e-36,
                                                -1.0177105641342814e-37}};
    constexpr detail::Coefficients<31> kThird{{0.1,
                                               -0.07142857142857142,
                                               0.025925925925925925,
                                               -0.006493506493506494,
                                               0.0012591575091575092,
                                               -0.00020061728395061727,
                                               2.7233115468409585e-05,
                                               -3.2277663856611225e-06,
                                               3.3999289951670905e-07,
                                               -3.225773153309385e-08,
                                               2.7860146907765956e-09,
                                               -2.2091806336368358e-10,
                                               1.6197483869897664e-11,
                                               -1.1046306244493046e-12,
                                               7.042842414926154e-14,
                                               -4.216481255639999e-15,
                                               2.3795406349012586e-16,
                                               -1.2701333139289898e-17,
                                               6.431729192005732e-19,
                                               -3.0981344343376923e-20,
                                               1.4230568261064661e-21,
                                               -6.246683318103594e-23,
                                               2.6257406307389448e-24,
                                               -1.0588254195905453e-25,
                                               4.1029557814666084e-27,
                                               -1.5301762878297226e-28,
                                               5.50021353004089e-30,
                                               -1.90803835333095e-31,
                                               6.39587073595718e-33,
                                               -2.074037205607596e-34,
                                               6.513347610459401e-36}};
    const T large = Max(a, T(0.25));
    const T inverse = T(1.0) / large;
    const T y = T(0.25) * inverse * inverse;
    const T far1 = y * inverse;
    const T far2 = far1 * inverse;
    const T far3 = far2 * inverse;

    // For a < 0.25, the closed form.
    const T near = Max(Min(a, T(0.25)), T(1e-60));
    const T b = T(0.5) / near;
    const T decay = Exp(-(b * b));
    const T rest = T(1.0) - decay;
    const T square = near * near;
    const T cube = square * near;
    const T g = T(1.77245385090551602730) * (T(1.0) - decay * ScaledErfc(b)) +
                T(2.0) * near * decay - T(3.0) * near + T(4.0) * cube * rest;
    const T g1 = T(12.0) * square * rest - T(3.0);
    const T g2 = T(24.0) * near * rest - T(6.0) * decay / near;
    const T g3 = T(24.0) * rest - decay / square * (T(6.0) + T(3.0) / square);
    const T scale(-8.0 / 3.0);

    const auto isNear = a < T(0.25);
    return {Select(isNear, square + scale * (cube * g), detail::Polynomial(kValue, y)),
            Select(isNear,
                   T(2.0) * near + scale * (T(3.0) * square * g + cube * g1),
                   far1 * detail::Polynomial(kFirst, y)),
            Select(isNear,
                   T(2.0) + scale * (T(6.0) * (near * g + square * g1) + cube * g2),
                   far2 * detail::Polynomial(kSecond, y)),
            Select(isNear,
                   scale * (T(6.0) * g + T(18.0) * near * g1 + T(9.0) * square * g2 + cube * g3),
                   far3 * detail::Polynomial(kThird, y))};
}

} // namespace EXCGRID_VECTOR_ABI
} // namespace excgrid::vector
