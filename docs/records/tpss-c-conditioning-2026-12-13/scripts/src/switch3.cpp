// Conditioning study: are tpss_c's large libm-noise spreads at the max() switch inside the PKZB term?
// For each point: the switch margin m = min_sigma |eps_sigma - eps| / |eps| (eps = PBE eps_c,
// eps_sigma = the fully polarised channel's), and the noise spread of each tpss_c output.
#include "excgrid/kernel.hpp"
#include "noise.hpp"
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>
#include <algorithm>
#include <array>
#include <string>
using namespace excgrid;
namespace excgrid {
XcKernelValue PbeCorrelation(double, double, double, double, double);
XcKernelValue TpssCorrelation(double, double, double, double, double, double, double);
}
struct P { double ra, rb, saa, sab, sbb, ta, tb; };
static std::vector<P> Points(std::size_t n, std::uint64_t seed) {  // same generator as driver.cpp
  std::mt19937_64 g(seed); std::uniform_real_distribution<double> u(0, 1);
  const double kf = 2.0 * std::cbrt(6.0 * M_PI * M_PI), cf = 0.6 * std::pow(6.0 * M_PI * M_PI, 2.0 / 3.0);
  std::vector<P> v;
  for (std::size_t i = 0; i < n; ++i) {
    double ra = std::pow(10.0, -10 + 12 * u(g)), rb = std::pow(10.0, -10 + 12 * u(g));
    double sa = 3 * u(g), sb = 3 * u(g);
    double ga = kf * sa * std::pow(ra, 4.0 / 3.0), gb = kf * sb * std::pow(rb, 4.0 / 3.0);
    double c = 2 * u(g) - 1;
    double ta = ga * ga / (8 * ra) + std::pow(10.0, -3 + 4 * u(g)) * cf * std::pow(ra, 5.0 / 3.0);
    double tb = gb * gb / (8 * rb) + std::pow(10.0, -3 + 4 * u(g)) * cf * std::pow(rb, 5.0 / 3.0);
    v.push_back({ra, rb, ga * ga, c * ga * gb, gb * gb, ta, tb});
  }
  return v;
}
static std::array<double, 8> Arr(const XcKernelValue& k) { return {k.exc, k.vrhoA, k.vrhoB, k.vsigmaAa, k.vsigmaAb, k.vsigmaBb, k.vtauA, k.vtauB}; }
int main() {
  const double tiny = 1e-16; auto pts = Points(20000, 0x5843475249445834ull);
  struct R { double margin; std::array<double, 8> spread; std::array<double,8> h; P p; };
  std::vector<R> rs;
  for (const P& p : pts) {
    nz::on = false;
    double n = p.ra + p.rb;
    double eps = PbeCorrelation(p.ra, p.rb, p.saa, p.sab, p.sbb).exc / (n + tiny);
    double ea = PbeCorrelation(p.ra + tiny, 0, p.saa, 0, 0).exc / (p.ra + tiny + tiny);
    double eb = PbeCorrelation(0, p.rb + tiny, 0, 0, p.sbb).exc / (p.rb + tiny + tiny);
    double m = std::min(std::fabs(ea - eps), std::fabs(eb - eps)) / std::fabs(eps);
    auto h = Arr(TpssCorrelation(p.ra, p.rb, p.saa, p.sab, p.sbb, p.ta, p.tb));
    std::array<double, 8> s{}; nz::on = true;
    for (int r = 0; r < 8; ++r) { auto d = Arr(TpssCorrelation(p.ra, p.rb, p.saa, p.sab, p.sbb, p.ta, p.tb));
      for (int c = 0; c < 8; ++c) if (std::fabs(h[c]) >= 1e-14) s[c] = std::max(s[c], std::fabs(d[c] - h[c]) / std::fabs(h[c])); }
    rs.push_back({m, s, h, p});
  }
  const char* names[8] = {"exc", "vrhoA", "vrhoB", "vsigmaAa", "vsigmaAb", "vsigmaBb", "vtauA", "vtauB"};
  for (int c : {2, 3, 5}) {
    std::vector<R> v = rs; std::sort(v.begin(), v.end(), [c](const R& a, const R& b) { return a.spread[c] > b.spread[c]; });
    std::printf("tpss_c %s: top-10 noise spreads and their switch margins\n", names[c]);
    for (int i = 0; i < 10; ++i) std::printf("   spread %.3e   margin %.3e   h=%.3e  vsAa=%.3e vsBb=%.3e vrhoA=%.3e  rhoA=%.2e rhoB=%.2e\n", v[i].spread[c], v[i].margin, v[i].h[c], v[i].h[3], v[i].h[5], v[i].h[1], v[i].p.ra, v[i].p.rb);
    std::size_t near = 0, nearBig = 0, farBig = 0;
    for (const R& r : rs) { bool big = r.spread[c] > 1e-10; if (r.margin < 1e-8) { ++near; nearBig += big; } else farBig += big; }
    std::printf("   points with margin<1e-8: %zu (spread>1e-10 among them: %zu); spread>1e-10 with margin>=1e-8: %zu\n", near, nearBig, farBig);
  }
  for (double cut : {1e-12, 1e-8, 1e-6, 1e-4, 1e-2}) {
    std::size_t n = 0, bad[8] = {};
    for (const R& r : rs) { double q = std::min(r.p.ra, r.p.rb) / std::max(r.p.ra, r.p.rb); if (q < cut) continue; ++n;
      for (int c = 0; c < 8; ++c) bad[c] += r.spread[c] > 1e-10; }
    std::printf("points with minority/majority >= %.0e: %zu; spread>1e-10 by component exc..vtauB:", cut, n);
    for (int c = 0; c < 8; ++c) std::printf(" %zu", bad[c]); std::printf("\n"); }
  std::vector<double> ms; for (auto& r : rs) ms.push_back(r.margin); std::sort(ms.begin(), ms.end());
  std::printf("margin quantiles: min %.3e  p0.1 %.3e  p1 %.3e  median %.3e\n", ms[0], ms[20], ms[200], ms[10000]);
}
