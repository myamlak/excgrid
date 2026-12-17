// The sigma-channel bracket of the short-range Becke 1988 exchange (ITYH) and
// its first two a-derivatives, for the hand-derived tier entries of the
// generated kernel.  The generic symbolic derivative of a channel writes
//   d(e_sigma)/d(sigma) = rho^(4/3) (dg/dsigma) [F(a) + (a/2) F'(a)],
// and the bracket cancels: F and (a/2) F' cancel to leading order at large a
// (their t^2 terms cancel, leaving t^4/60) and near a = 1 in the closed form.
// The bracket is carried directly, with its own branch at a = 0.5: the closed
// form for a < 0.5 and the exact t = 1/(2a) series for a >= 0.5.
//
//   B0(a) = F(a) + (a/2) F'(a),   B1(a) = B0'(a),   B2(a) = B0''(a)
//   B0 closed: (32 a^4 - 8 a^2) e + (-32 a^4 + 16 a^2 + 1) - 4 sqrt(pi) a erf(1/(2a))
//     with e = exp(-1/(4 a^2))
//   B0 = sum_{k=2..20} b_k t^(2k),   B1 = sum (-4k) b_k t^(2k+1),
//   B2 = sum 8k(2k+1) b_k t^(2k+2),   b_k = (1 - k) c_k.
// Measured against 50-digit mpmath over a grid of each branch the closed form
// is within 2e-14 relative and the series within 5e-16.
#pragma once

#include "excgrid/internal/xc_math.hpp"
#include "excgrid/xc_device_qualifiers.hpp"

namespace excgrid::internal {

namespace detail {

constexpr double kSrB88SqrtPi = 1.7724538509055160273;

} // namespace detail

// B0(a).
EXCGRID_HD inline double SrB88B0Closed(double a) noexcept {
    const double u = 0.5 / a;
    const double e = xc_math::exp(-u * u);
    const double a2 = a * a;
    const double a4 = a2 * a2;
    return (32.0 * a4 - 8.0 * a2) * e + (-32.0 * a4 + 16.0 * a2 + 1.0) -
           4.0 * detail::kSrB88SqrtPi * a * xc_math::erf(u);
}

EXCGRID_HD inline double SrB88B0Series(double t) noexcept {
    const double s = t * t;
    return s * s *
           (1.0 / 60.0 +
            s * (-1.0 / 210.0 +
                 s * (1.0 / 1080.0 +
                      s * (-1.0 / 6930.0 +
                           s * (1.0 / 52416.0 +
                                s * (-1.0 / 453600.0 +
                                     s * (1.0 / 4406400.0 +
                                          s * (-1.0 / 47401200.0 +
                                               s * (1.0 / 558835200.0 +
                                                    s * (-1.0 / 7161073920.0 +
                                                         s * (1.0 / 99066240000.0 +
                                                              s * (-1.0 / 1471133664000.0 +
                                                                   s * (1.0 / 23336957952000.0 +
                                                                        s * (-1.0 / 393796795392000.0 +
                                                                             s * (1.0 / 7042611076300800.0 +
                                                                                  s * (-1.0 / 133049328572160000.0 +
                                                                                       s * (1.0 / 2647569832427520000.0 +
                                                                                            s * (-1.0 / 55348520686018560000.0 +
                                                                                                 s * (1.0 / 1212737627338997760000.0)))))))))))))))))));
}

// B0'(a).
EXCGRID_HD inline double SrB88B1Closed(double a) noexcept {
    const double u = 0.5 / a;
    const double e = xc_math::exp(-u * u);
    const double a3 = a * a * a;
    return -128.0 * a3 + 128.0 * a3 * e + 32.0 * a - 4.0 * detail::kSrB88SqrtPi * xc_math::erf(u);
}

EXCGRID_HD inline double SrB88B1Series(double t) noexcept {
    const double s = t * t;
    return s * s * t *
           (-2.0 / 15.0 +
            s * (2.0 / 35.0 +
                 s * (-2.0 / 135.0 +
                      s * (2.0 / 693.0 +
                           s * (-1.0 / 2184.0 +
                                s * (1.0 / 16200.0 +
                                     s * (-1.0 / 137700.0 +
                                          s * (1.0 / 1316700.0 +
                                               s * (-1.0 / 13970880.0 +
                                                    s * (1.0 / 162751680.0 +
                                                         s * (-1.0 / 2063880000.0 +
                                                              s * (1.0 / 28291032000.0 +
                                                                   s * (-1.0 / 416731392000.0 +
                                                                        s * (1.0 / 6563279923200.0 +
                                                                             s * (-1.0 / 110040798067200.0 +
                                                                                  s * (1.0 / 1956607773120000.0 +
                                                                                       s * (-1.0 / 36771803228160000.0 +
                                                                                            s * (1.0 / 728270009026560000.0 +
                                                                                                 s * (-1.0 / 15159220341737472000.0)))))))))))))))))));
}

// B0''(a).
EXCGRID_HD inline double SrB88B2Closed(double a) noexcept {
    const double u = 0.5 / a;
    const double e = xc_math::exp(-u * u);
    const double a2 = a * a;
    if (e == 0.0) {
        return -384.0 * a2 + 32.0;
    }
    return -384.0 * a2 + 384.0 * a2 * e + 32.0 + 64.0 * e + 4.0 * e / a2;
}

EXCGRID_HD inline double SrB88B2Series(double t) noexcept {
    const double s = t * t;
    return s * s * s *
           (4.0 / 3.0 +
            s * (-4.0 / 5.0 +
                 s * (4.0 / 15.0 +
                      s * (-4.0 / 63.0 +
                           s * (1.0 / 84.0 +
                                s * (-1.0 / 540.0 +
                                     s * (1.0 / 4050.0 +
                                          s * (-1.0 / 34650.0 +
                                               s * (1.0 / 332640.0 +
                                                    s * (-1.0 / 3538080.0 +
                                                         s * (1.0 / 41277600.0 +
                                                              s * (-1.0 / 523908000.0 +
                                                                   s * (1.0 / 7185024000.0 +
                                                                        s * (-1.0 / 105859353600.0 +
                                                                             s * (1.0 / 1667284819200.0 +
                                                                                  s * (-1.0 / 27951539616000.0 +
                                                                                       s * (1.0 / 496916259840000.0 +
                                                                                            s * (-1.0 / 9336794987520000.0 +
                                                                                                 s * (1.0 / 184868540752896000.0)))))))))))))))))));
}

EXCGRID_HD inline double SrB88B0(double a) noexcept {
    return a < 0.5 ? SrB88B0Closed(a) : SrB88B0Series(0.5 / a);
}

EXCGRID_HD inline double SrB88B1(double a) noexcept {
    return a < 0.5 ? SrB88B1Closed(a) : SrB88B1Series(0.5 / a);
}

EXCGRID_HD inline double SrB88B2(double a) noexcept {
    return a < 0.5 ? SrB88B2Closed(a) : SrB88B2Series(0.5 / a);
}

} // namespace excgrid::internal
