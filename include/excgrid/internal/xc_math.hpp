#pragma once

/// \file
/// The generated kernels' only math entry points.
///
/// The host compilation maps every call to the standard library function; the
/// device compilation maps it to the device overload NVCC provides for the
/// same name.  The wrappers are a portability layer, not a claim that the two
/// sides round identically - the device parity harness is that evidence.
/// Every wrapper is plain enough to inline away on both sides.

#include <cmath>

#include "excgrid/xc_device_qualifiers.hpp"

namespace excgrid::xc_math {

EXCGRID_HD inline double pow(double base, double exponent) { return std::pow(base, exponent); }
EXCGRID_HD inline double sqrt(double value) { return std::sqrt(value); }
EXCGRID_HD inline double exp(double value) { return std::exp(value); }
EXCGRID_HD inline double log(double value) { return std::log(value); }
EXCGRID_HD inline double asinh(double value) { return std::asinh(value); }
EXCGRID_HD inline double erf(double value) { return std::erf(value); }
EXCGRID_HD inline double atan(double value) { return std::atan(value); }
EXCGRID_HD inline double abs(double value) { return value < 0.0 ? -value : value; }
EXCGRID_HD inline double cos(double value) { return std::cos(value); }
EXCGRID_HD inline double sin(double value) { return std::sin(value); }
EXCGRID_HD inline double acos(double value) { return std::acos(value); }
EXCGRID_HD inline double asin(double value) { return std::asin(value); }
EXCGRID_HD inline double tan(double value) { return std::tan(value); }
EXCGRID_HD inline double max(double first, double second) { return first > second ? first : second; }
EXCGRID_HD inline double min(double first, double second) { return first < second ? first : second; }

// The recipe composition's arithmetic, rounded exactly as the host loop's
// multiply-then-add: on the device the _rn intrinsics are never contracted,
// whatever --fmad says; the CPU build (where the device sources compile as
// plain C++ for the dispatch pin test) keeps the two operations in separate
// non-inlined calls, so the compiler cannot fuse them across the boundary.
#if defined(__CUDACC__)
EXCGRID_HD inline double MulRn(double first, double second) {
#if defined(__CUDA_ARCH__)
    return __dmul_rn(first, second);
#else
    return first * second;
#endif
}
EXCGRID_HD inline double AddRn(double first, double second) {
#if defined(__CUDA_ARCH__)
    return __dadd_rn(first, second);
#else
    return first + second;
#endif
}
#else
#if defined(_MSC_VER)
#define EXCGRID_XC_MATH_NOINLINE __declspec(noinline) inline
#else
#define EXCGRID_XC_MATH_NOINLINE __attribute__((noinline)) inline
#endif
EXCGRID_XC_MATH_NOINLINE double MulRn(double first, double second) { return first * second; }
EXCGRID_XC_MATH_NOINLINE double AddRn(double first, double second) { return first + second; }
#endif

} // namespace excgrid::xc_math
