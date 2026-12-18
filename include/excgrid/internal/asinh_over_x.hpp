// The removable 0/0 the asinh exchange channels carry at a zero gradient: the
// generated tiers write asinh(x)/x and x^-1 times an odd function through these
// helpers, which carry the exact limits at x = 0.
#pragma once

#include <cmath>

#include "excgrid/xc_device_qualifiers.hpp"

namespace excgrid::internal {

// asinh(x) / x, with the exact limit 1 at x = 0.
EXCGRID_HD inline double AsinhOverX(double x) noexcept
{
    return x == 0.0 ? 1.0 : std::asinh(x) / x;
}

// d/d(x^2) [asinh(x) / x], exact limit -1/6 at x = 0; below x^2 = 1e-4 the
// cancelling closed form is replaced by its series
//   -1/6 + 3 x^2/20 - 15 x^4/112 + 35 x^6/288.
EXCGRID_HD inline double AsinhOverXDerivX2(double x) noexcept
{
    const double z = x * x;
    if (z < 1e-4)
    {
        return -1.0 / 6.0 + z * (3.0 / 20.0 - z * (15.0 / 112.0 - z * (35.0 / 288.0)));
    }
    return (1.0 / std::sqrt(1.0 + z) - std::asinh(x) / x) / (2.0 * z);
}

// d/d(x^2) of AsinhOverXDerivX2, exact limit 3/20 at x = 0; below x^2 = 1e-2
// the closed form loses about 1e-12 to cancellation, so it is replaced by its
// series
//   3/20 - 15 x^2/56 + 35 x^4/96 - 315 x^6/704 + 3465 x^8/6656
//   - 3003 x^10/5120 + 45045 x^12/69632 - 109395 x^14/155648.
EXCGRID_HD inline double AsinhOverXDeriv2X2(double x) noexcept
{
    const double z = x * x;
    if (z < 1e-2)
    {
        return 3.0 / 20.0 +
               z * (-15.0 / 56.0 +
                    z * (35.0 / 96.0 +
                         z * (-315.0 / 704.0 +
                              z * (3465.0 / 6656.0 +
                                   z * (-3003.0 / 5120.0 +
                                        z * (45045.0 / 69632.0 - z * (109395.0 / 155648.0)))))));
    }
    const double root = std::sqrt(1.0 + z);
    const double r = 1.0 / root;
    const double a = std::asinh(x) / x;
    const double b = AsinhOverXDerivX2(x);
    const double rPrime = -0.5 / ((1.0 + z) * root);

    return (z * (rPrime - b) - (r - a)) / (2.0 * z * z);
}

// d/d(x^2) of AsinhOverXDeriv2X2, exact limit -15/56 at x = 0; below x^2 = 0.1
// the closed form loses digits to cancellation, so its series is used
//   -15/56 + 35 z/48 - 945 z^2/704 + 3465 z^3/1664 - 3003 z^4/1024
//   + 135135 z^5/34816 - 765765 z^6/155648 + 692835 z^7/114688
//   - 43648605 z^8/6029312 + 22309287 z^9/2621440 - 185910725 z^10/18874368
//   + 1368978975 z^11/121634816 - 13233463425 z^12/1040187392
//   + 10518906825 z^13/738197504 - 29753479305 z^14/1879048192
//   + 347123925225 z^15/19864223744 - 4281195077775 z^16/223338299392.
EXCGRID_HD inline double AsinhOverXDeriv3X2(double x) noexcept
{
    const double z = x * x;
    if (z < 0.1)
    {
        double value = -4281195077775.0 / 223338299392.0;
        value = value * z + 347123925225.0 / 19864223744.0;
        value = value * z - 29753479305.0 / 1879048192.0;
        value = value * z + 10518906825.0 / 738197504.0;
        value = value * z - 13233463425.0 / 1040187392.0;
        value = value * z + 1368978975.0 / 121634816.0;
        value = value * z - 185910725.0 / 18874368.0;
        value = value * z + 22309287.0 / 2621440.0;
        value = value * z - 43648605.0 / 6029312.0;
        value = value * z + 692835.0 / 114688.0;
        value = value * z - 765765.0 / 155648.0;
        value = value * z + 135135.0 / 34816.0;
        value = value * z - 3003.0 / 1024.0;
        value = value * z + 3465.0 / 1664.0;
        value = value * z - 945.0 / 704.0;
        value = value * z + 35.0 / 48.0;
        value = value * z - 15.0 / 56.0;
        return value;
    }
    const double root = std::sqrt(1.0 + z);
    const double r = 1.0 / root;
    const double a = std::asinh(x) / x;
    return 3.0 / (8.0 * z * (1.0 + z) * (1.0 + z) * root) +
           5.0 / (8.0 * z * z * (1.0 + z) * root) + 15.0 / (8.0 * z * z * z) * (r - a);
}

} // namespace excgrid::internal
