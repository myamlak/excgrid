// libm-noise injector: each elementary call's correctly computed host result is moved by a
// random integer number of ulps in [-k, k] (k per function), when nz::on is set.
#pragma once
#include <cmath>
#include <cstdint>
namespace nz {
inline bool on = false;
inline int kexp = 2, klog = 1, kpow = 2, ksqrt = 0, katan = 2;
inline std::uint64_t state = 0x9E3779B97F4A7C15ull;
inline std::uint64_t next() { std::uint64_t z = (state += 0x9E3779B97F4A7C15ull);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; return z ^ (z >> 31); }
inline double jitter(double v, int k) {
  if (!on || k == 0 || !std::isfinite(v) || v == 0.0) return v;
  int n = int(next() % (2 * k + 1)) - k;
  for (; n > 0; --n) v = std::nextafter(v, INFINITY);
  for (; n < 0; ++n) v = std::nextafter(v, -INFINITY);
  return v; }
inline double exp_(double x) { return jitter(std::exp(x), kexp); }
inline double log_(double x) { return jitter(std::log(x), klog); }
template <class A, class B> inline double pow_(A a, B b) { return jitter(std::pow(double(a), double(b)), kpow); }
inline double sqrt_(double x) { return jitter(std::sqrt(x), ksqrt); }
inline double atan_(double x) { return jitter(std::atan(x), katan); }
}
