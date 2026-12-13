// Conditioning experiment: how far does 1-2 ulp libm noise (CUDA's documented maxima:
// exp 2, log 1, pow 2, atan 2, sqrt 0 ulp) move each kernel output?  If the device's
// measured difference at a point is inside this spread, libm last-digit differences explain
// it; if it is far outside, something else (contraction, codegen) does.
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
static std::array<double, 8> Arr(const XcKernelValue& k) { return {k.exc, k.vrhoA, k.vrhoB, k.vsigmaAa, k.vsigmaAb, k.vsigmaBb, k.vtauA, k.vtauB}; }
static const char* kNames[8] = {"exc", "vrhoA", "vrhoB", "vsigmaAa", "vsigmaAb", "vsigmaBb", "vtauA", "vtauB"};
template <class F> static void Tier1(const char* name, const std::vector<P>& pts, int reps, double floor, F f) {
  std::array<double, 8> worstRel{}, worstAbs{}; std::array<std::vector<double>, 8> rels;
  for (const P& p : pts) {
    nz::on = false; auto h = Arr(f(p));
    std::array<double, 8> pr{};
    nz::on = true;
    for (int r = 0; r < reps; ++r) { auto d = Arr(f(p));
      for (int c = 0; c < 8; ++c) { double a = std::fabs(d[c] - h[c]); worstAbs[c] = std::max(worstAbs[c], a);
        if (std::fabs(h[c]) >= floor) pr[c] = std::max(pr[c], a / std::fabs(h[c])); } }
    for (int c = 0; c < 8; ++c) if (std::fabs(h[c]) >= floor) { worstRel[c] = std::max(worstRel[c], pr[c]); rels[c].push_back(pr[c]); }
  }
  nz::on = false;
  for (int c = 0; c < 8; ++c) { if (rels[c].empty()) continue; auto& r = rels[c]; std::sort(r.begin(), r.end());
    std::printf("%-9s tier1 %-8s n=%zu  worst_rel=%.3e  p99.9=%.3e  median=%.3e  worst_abs=%.3e\n", name, kNames[c], r.size(), worstRel[c],
                r[std::min(r.size() - 1, std::size_t(0.999 * r.size()))], r[r.size() / 2], worstAbs[c]); }
}
template <class F> static void Tier2(const char* name, const std::vector<P>& pts, int reps, double floor, std::size_t entries, F f) {
  std::vector<double> rels; double worstAbs = 0;
  for (const P& p : pts) {
    nz::on = false; PointSecondDerivativeMatrix h; f(p, h); double pr = 0; bool any = false;
    nz::on = true;
    for (int r = 0; r < reps; ++r) { PointSecondDerivativeMatrix d; f(p, d);
      for (std::size_t k = 0; k < entries; ++k) { double a = std::fabs(d.upper[k] - h.upper[k]); worstAbs = std::max(worstAbs, a);
        if (std::fabs(h.upper[k]) >= floor) { pr = std::max(pr, a / std::fabs(h.upper[k])); any = true; } } }
    if (any) rels.push_back(pr);
  }
  nz::on = false; std::sort(rels.begin(), rels.end());
  std::printf("%-9s tier2 all-entries n=%zu  worst_rel=%.3e  p99.9=%.3e  median=%.3e  worst_abs=%.3e\n", name, rels.size(), rels.back(),
              rels[std::size_t(0.999 * rels.size())], rels[rels.size() / 2], worstAbs);
}
int main(int argc, char** argv) {
  std::size_t n = argc > 1 ? std::stoul(argv[1]) : 20000; int reps = argc > 2 ? std::stoi(argv[2]) : 8;
  if (argc > 3) { int k = std::stoi(argv[3]); nz::kexp = nz::kpow = nz::katan = k; nz::klog = k; }
  auto pts = Points(n, 0x5843475249445834ull);
  const double floor1 = 1e-14, floor2 = 1e-12;  // the numeric contract's absolute floors
  std::printf("points=%zu reps=%d ulps exp=%d log=%d pow=%d atan=%d sqrt=%d; rel measured where |h|>=floor (tier1 %.0e, tier2 %.0e)\n",
              n, reps, nz::kexp, nz::klog, nz::kpow, nz::katan, nz::ksqrt, floor1, floor2);
  Tier1("becke88", pts, reps, floor1, [](const P& p) { return Becke88Exchange(p.ra, p.rb, p.saa, p.sab, p.sbb); });
  if (0) Tier1("lyp", pts, reps, floor1, [](const P& p) { return LypCorrelation(p.ra, p.rb, p.saa, p.sab, p.sbb); });
  if (0) Tier1("pbe_c", pts, reps, floor1, [](const P& p) { return PbeCorrelation(p.ra, p.rb, p.saa, p.sab, p.sbb); });
  Tier1("tpss_c", pts, reps, floor1, [](const P& p) { return TpssCorrelation(p.ra, p.rb, p.saa, p.sab, p.sbb, p.ta, p.tb); });
  Tier2("becke88", pts, reps, floor2, 15, [](const P& p, PointSecondDerivativeMatrix& m) { Becke88ExchangeSecondDerivatives(p.ra, p.rb, p.saa, p.sab, p.sbb, m); });
  Tier2("tpss_c", pts, reps, floor2, 28, [](const P& p, PointSecondDerivativeMatrix& m) { TpssCorrelationSecondDerivatives(p.ra, p.rb, p.saa, p.sab, p.sbb, p.ta, p.tb, m); });
}
