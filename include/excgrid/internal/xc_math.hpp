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
EXCGRID_HD inline double atan(double value) { return std::atan(value); }
EXCGRID_HD inline double abs(double value) { return value < 0.0 ? -value : value; }
EXCGRID_HD inline double cos(double value) { return std::cos(value); }
EXCGRID_HD inline double sin(double value) { return std::sin(value); }
EXCGRID_HD inline double acos(double value) { return std::acos(value); }
EXCGRID_HD inline double asin(double value) { return std::asin(value); }
EXCGRID_HD inline double tan(double value) { return std::tan(value); }
EXCGRID_HD inline double max(double first, double second) { return first > second ? first : second; }
EXCGRID_HD inline double min(double first, double second) { return first < second ? first : second; }

} // namespace excgrid::xc_math
