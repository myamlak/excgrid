// Conditioning study: dump tier-1 outputs (and tier-2 upper triangles) as hexfloats, noise off, so two
// builds (contraction off / contraction on with FMA) can be compared value by value.
#include "excgrid/kernel.hpp"
#include "noise.hpp"
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>
using namespace excgrid;
namespace excgrid {
XcKernelValue Becke88Exchange(double, double, double, double, double);
XcKernelValue LypCorrelation(double, double, double, double, double);
XcKernelValue PbeCorrelation(double, double, double, double, double);
XcKernelValue TpssCorrelation(double, double, double, double, double, double, double);
void Becke88ExchangeSecondDerivatives(double, double, double, double, double, PointSecondDerivativeMatrix&);
void TpssCorrelationSecondDerivatives(double, double, double, double, double, double, double, PointSecondDerivativeMatrix&);
}
struct P { double ra, rb, saa, sab, sbb, ta, tb; };
static std::vector<P> Points(std::size_t n, std::uint64_t seed) {
  std::mt19937_64 g(seed); std::uniform_real_distribution<double> u(0, 1);
  const double kf = 2.0 * std::cbrt(6.0 * M_PI * M_PI), cf = 0.6 * std::pow(6.0 * M_PI * M_PI, 2.0 / 3.0);
  std::vector<P> v;
  for (std::size_t i = 0; i < n; ++i) {
    double ra = std::pow(10.0, -10 + 12 * u(g)), rb = std::pow(10.0, -10 + 12 * u(g));
    double sa = std::pow(10.0, -3 + 7 * u(g)), sb = std::pow(10.0, -3 + 7 * u(g));  // wide: s in [1e-3, 1e4]
    double ga = kf * sa * std::pow(ra, 4.0 / 3.0), gb = kf * sb * std::pow(rb, 4.0 / 3.0);
    double c = 2 * u(g) - 1;
    double ta = ga * ga / (8 * ra) + std::pow(10.0, -3 + 4 * u(g)) * cf * std::pow(ra, 5.0 / 3.0);
    double tb = gb * gb / (8 * rb) + std::pow(10.0, -3 + 4 * u(g)) * cf * std::pow(rb, 5.0 / 3.0);
    v.push_back({ra, rb, ga * ga, c * ga * gb, gb * gb, ta, tb});
  }
  return v;
}
static void Out(const char* f, std::size_t i, const XcKernelValue& k) {
  std::printf("%s 1 %zu %a %a %a %a %a %a %a %a\n", f, i, k.exc, k.vrhoA, k.vrhoB, k.vsigmaAa, k.vsigmaAb, k.vsigmaBb, k.vtauA, k.vtauB); }
static void Out2(const char* f, std::size_t i, const PointSecondDerivativeMatrix& m, int n) {
  std::printf("%s 2 %zu", f, i); for (int k = 0; k < n; ++k) std::printf(" %a", m.upper[k]); std::printf("\n"); }
int main() {
  auto pts = Points(20000, 0x5843475249445834ull);
  for (std::size_t i = 0; i < pts.size(); ++i) { const P& p = pts[i];
    Out("becke88", i, Becke88Exchange(p.ra, p.rb, p.saa, p.sab, p.sbb));
    Out("lyp", i, LypCorrelation(p.ra, p.rb, p.saa, p.sab, p.sbb));
    Out("pbe_c", i, PbeCorrelation(p.ra, p.rb, p.saa, p.sab, p.sbb));
    Out("tpss_c", i, TpssCorrelation(p.ra, p.rb, p.saa, p.sab, p.sbb, p.ta, p.tb));
    PointSecondDerivativeMatrix a, b; Becke88ExchangeSecondDerivatives(p.ra, p.rb, p.saa, p.sab, p.sbb, a); Out2("becke88", i, a, 15);
    TpssCorrelationSecondDerivatives(p.ra, p.rb, p.saa, p.sab, p.sbb, p.ta, p.tb, b); Out2("tpss_c", i, b, 28); }
}
