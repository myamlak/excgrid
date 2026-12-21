// r2SCAN and SCAN meta-GGAs (Furness et al. 2020; Sun, Ruzsinszky and Perdew
// 2015): Libxc 7.0.0 reference rows at three generic points, finite-difference
// checks of the second-derivative tier, the uniform-gas, scaling and
// one-electron exact conditions, the continuous switching function at its
// r2SCAN 2.5 join with its recorded second-derivative jump, and the
// zero-gradient and wide-sweep finiteness checks.

#include "excgrid/kernel.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <limits>
#include <string_view>
#include <tuple>
#include <vector>

namespace {

using excgrid::Component;
using excgrid::ComponentMask;
using excgrid::PointInputs;
using excgrid::PointResult;
using excgrid::PointSecondDerivativeMatrix;
using excgrid::XcFunctional;

constexpr double kPi = 3.14159265358979323846;

const double kSlaterSpinPrefactor = 0.75 * std::cbrt(6.0 / kPi);
const double kFermiConstant = 0.3 * std::pow(6.0 * kPi * kPi, 2.0 / 3.0);

double TauUniform(double rho) {
    return kFermiConstant * std::pow(rho, 5.0 / 3.0);
}

struct Point {
    double rhoA = 0.0;
    double rhoB = 0.0;
    double sigmaAa = 0.0;
    double sigmaAb = 0.0;
    double sigmaBb = 0.0;
    double tauA = 0.0;
    double tauB = 0.0;
};

PointInputs Inputs(const Point& p) {
    PointInputs inputs;
    inputs.Set(Component::RhoA, p.rhoA);
    inputs.Set(Component::RhoB, p.rhoB);
    inputs.Set(Component::SigmaAa, p.sigmaAa);
    inputs.Set(Component::SigmaAb, p.sigmaAb);
    inputs.Set(Component::SigmaBb, p.sigmaBb);
    inputs.Set(Component::TauA, p.tauA);
    inputs.Set(Component::TauB, p.tauB);
    return inputs;
}

const XcFunctional* Find(const std::string_view name) {
    const XcFunctional* functional = excgrid::FindFunctional(name);
    EXPECT_NE(functional, nullptr) << name;
    return functional;
}

PointResult Evaluate(const std::string_view name, const Point& point) {
    PointResult result;
    const XcFunctional* functional = Find(name);
    if (functional != nullptr)
    {
        EXPECT_EQ(functional->EvaluatePoint(Inputs(point), result), excgrid::KernelStatus::kOk)
            << name;
    }
    return result;
}

PointSecondDerivativeMatrix Tier(const std::string_view name, const Point& point) {
    PointSecondDerivativeMatrix matrix;
    const XcFunctional* functional = Find(name);
    if (functional != nullptr)
    {
        PointResult result;
        EXPECT_EQ(functional->EvaluatePointMaterialising(Inputs(point), result, matrix),
                  excgrid::KernelStatus::kOk)
            << name;
    }
    return matrix;
}

std::array<double, 8> Components(const PointResult& r) {
    return {r.exc,
            r.first[excgrid::IndexOf(Component::RhoA)],
            r.first[excgrid::IndexOf(Component::RhoB)],
            r.first[excgrid::IndexOf(Component::SigmaAa)],
            r.first[excgrid::IndexOf(Component::SigmaAb)],
            r.first[excgrid::IndexOf(Component::SigmaBb)],
            r.first[excgrid::IndexOf(Component::TauA)],
            r.first[excgrid::IndexOf(Component::TauB)]};
}

const std::array<Point, 3> kReferencePoints = {{
    {0.7, 0.3, 0.25, 0.02, 0.11, 0.45, 0.16},
    {1.3, 0.9, 0.8, 0.1, 0.5, 0.99, 0.63},
    {0.4, 0.4, 0.12, 0.0, 0.12, 0.3, 0.3},
}};

// Libxc 7.0.0, ids mgga_x_r2scan (497), mgga_c_r2scan (498), mgga_x_scan
// (263) and mgga_c_scan (267); order exc, vrhoA, vrhoB, vsigmaAa, vsigmaAb,
// vsigmaBb, vtauA, vtauB.
using Row = std::array<double, 8>;

const std::array<Row, 3> kR2ScanXReference = {{
    {-0.88159632654087849,
     -1.3004214225962114,
     -0.97635527673228206,
     -0.0060173761211752743,
     0.0,
     -0.019470274643023908,
     0.033619620691486427,
     0.04592984714993855},
    {-2.4621457140817409,
     -1.5964467707354371,
     -1.4127450173167089,
     -0.0025195508604790324,
     0.0,
     -0.0042175034794233318,
     0.02616463267871889,
     0.030302001257605137},
    {-0.62348095479515309,
     -1.0850179063061047,
     -1.0850179063061047,
     -0.014498599207153955,
     0.0,
     -0.014498599207153955,
     0.045985488810591592,
     0.045985488810591592},
}};

const std::array<Row, 3> kR2ScanCReference = {{
    {-0.028533360246666688,
     -0.011124219451754345,
     -0.040724057143210736,
     0.0020903380717920152,
     0.0041806761435840304,
     0.0020903380717920152,
     -0.012188481410656754,
     -0.012188481410656758},
    {-0.066511154484831414,
     -0.017070776450610552,
     -0.030115422481111549,
     0.00064686038649703725,
     0.0012937207729940745,
     0.00064686038649703725,
     -0.0085040992452269544,
     -0.0085040992452269544},
    {-0.027875346139036951,
     -0.017922880545587883,
     -0.017922880545587883,
     0.0040678903509236567,
     0.0081357807018473133,
     0.0040678903509236567,
     -0.018103900633871097,
     -0.018103900633871097},
}};

const std::array<Row, 3> kScanXReference = {{
    {-0.8823499603036381,
     -1.2998119919988569,
     -0.97557853381187998,
     -0.0061269619084265391,
     0.0,
     -0.019190146015986384,
     0.032289943171992817,
     0.043393628234595957},
    {-2.4635507300370798,
     -1.5959304649992996,
     -1.4121208466921225,
     -0.0025433037778715179,
     0.0,
     -0.0042675705828648589,
     0.025145191765645971,
     0.029057430694466143},
    {-0.62434140397450799,
     -1.0847175808203604,
     -1.0847175808203604,
     -0.01543338818451743,
     0.0,
     -0.01543338818451743,
     0.04519622779503555,
     0.04519622779503555},
}};

const std::array<Row, 3> kScanCReference = {{
    {-0.028336192188018562,
     -0.011768219242333273,
     -0.040900992689843471,
     0.0020043859073968547,
     0.0040087718147937094,
     0.0020043859073968547,
     -0.011380343718957915,
     -0.011380343718957919},
    {-0.066232910733795641,
     -0.017502060089904896,
     -0.030397543137074531,
     0.00062601188355627003,
     0.0012520237671125401,
     0.00062601188355627003,
     -0.0080538250850557425,
     -0.0080538250850557425},
    {-0.027465624908718733,
     -0.018719237036753794,
     -0.018719237036753794,
     0.0039104743840315936,
     0.0078209487680631871,
     0.0039104743840315936,
     -0.016894132957640619,
     -0.016894132957640619},
}};

TEST(ScanTest, PointValuesMatchLibxc) {
    struct Entry {
        std::string_view name;
        const std::array<Row, 3>* rows;
    };

    const std::array<Entry, 4> entries = {{
        {"r2scan_x", &kR2ScanXReference},
        {"r2scan_c", &kR2ScanCReference},
        {"scan_x", &kScanXReference},
        {"scan_c", &kScanCReference},
    }};

    for (const Entry& entry : entries)
    {
        for (std::size_t p = 0; p < kReferencePoints.size(); ++p)
        {
            const std::array<double, 8> got = Components(Evaluate(entry.name, kReferencePoints[p]));
            for (std::size_t k = 0; k < got.size(); ++k)
            {
                const double ref = (*entry.rows)[p][k];
                const double tol = (k == 0 ? 1e-12 : 1e-10) * std::max(1.0, std::abs(ref));
                EXPECT_NEAR(got[k], ref, tol) << entry.name << " point " << p << " slot " << k;
            }
        }
    }

    // The composite entries are the sum of the halves at unit weight.
    for (std::size_t p = 0; p < kReferencePoints.size(); ++p)
    {
        for (const auto& [whole, halfA, halfB, refA, refB] :
             {std::tuple{"r2scan", "r2scan_x", "r2scan_c", &kR2ScanXReference, &kR2ScanCReference},
              std::tuple{"scan", "scan_x", "scan_c", &kScanXReference, &kScanCReference}})
        {
            const std::array<double, 8> got = Components(Evaluate(whole, kReferencePoints[p]));
            const std::array<double, 8> a = Components(Evaluate(halfA, kReferencePoints[p]));
            const std::array<double, 8> b = Components(Evaluate(halfB, kReferencePoints[p]));
            for (std::size_t k = 0; k < got.size(); ++k)
            {
                const double ref = (1.0) * ((*refA)[p][k] + (*refB)[p][k]);
                EXPECT_NEAR(got[k], ref, 1e-12 * std::max(1.0, std::abs(ref)))
                    << whole << " point " << p << " slot " << k;
                EXPECT_NEAR(got[k], a[k] + b[k], 1e-14 * std::max(1.0, std::abs(ref)))
                    << whole << " halves point " << p << " slot " << k;
            }
        }
    }
}

double FirstDerivative(const std::string_view name, const Point& p, std::size_t component) {
    const std::array<double, 8> values = Components(Evaluate(name, p));
    return values[component + 1];
}

std::array<double, 7> AsArray(const Point& p) {
    return {p.rhoA, p.rhoB, p.sigmaAa, p.sigmaAb, p.sigmaBb, p.tauA, p.tauB};
}

Point FromArray(const std::array<double, 7>& x) {
    return {x[0], x[1], x[2], x[3], x[4], x[5], x[6]};
}

void CheckSecondTierAgainstFiniteDifferences(const std::string_view name, const Point& base) {
    const PointSecondDerivativeMatrix matrix = Tier(name, base);
    constexpr double kStep = 1e-5;
    const std::array<double, 7> x = AsArray(base);
    std::size_t index = 0;
    for (std::size_t i = 0; i < 7; ++i)
    {
        for (std::size_t j = i; j < 7; ++j)
        {
            const double h = kStep * std::max(1.0, std::abs(x[i]));
            std::array<double, 7> xp = x;
            std::array<double, 7> xm = x;
            xp[i] += h;
            xm[i] -= h;
            const Point plus = FromArray(xp);
            const Point minus = FromArray(xm);
            const double fd =
                (FirstDerivative(name, plus, j) - FirstDerivative(name, minus, j)) / (2.0 * h);
            const double tol = 1e-6 * std::max(1.0, std::abs(fd));
            EXPECT_NEAR(matrix.upper[index], fd, tol) << name << " entry (" << i << "," << j << ")";
            ++index;
        }
    }
}

TEST(ScanTest, SecondTierMatchesFiniteDifferencesOfFirst) {
    for (const std::string_view name :
         {"r2scan_x", "r2scan_c", "r2scan", "scan_x", "scan_c", "scan"})
    {
        CheckSecondTierAgainstFiniteDifferences(name, kReferencePoints[0]);
    }
}

TEST(ScanTest, UniformGasIsTheLdaLimit) {
    const double rhoA = 0.43;
    const double rhoB = 0.17;
    const Point uniform{rhoA, rhoB, 0.0, 0.0, 0.0, TauUniform(rhoA), TauUniform(rhoB)};

    const double slater =
        -kSlaterSpinPrefactor * (std::pow(rhoA, 4.0 / 3.0) + std::pow(rhoB, 4.0 / 3.0));
    const Point pbePoint = uniform;
    const PointResult pbe = Evaluate("pbe_c", pbePoint);

    for (const std::string_view xName : {"r2scan_x", "scan_x"})
    {
        EXPECT_NEAR(Evaluate(xName, uniform).exc, slater, 1e-12 * std::abs(slater)) << xName;
    }
    for (const std::string_view cName : {"r2scan_c", "scan_c"})
    {
        EXPECT_NEAR(Evaluate(cName, uniform).exc, pbe.exc, 1e-12 * std::abs(pbe.exc)) << cName;
    }

    // Broken controls: tau one tenth below the uniform gas moves exchange away
    // from Slater, and a nonzero gradient moves correlation away from the LDA
    // limit.
    Point brokenExchange = uniform;
    brokenExchange.tauA = 0.5 * uniform.tauA;
    brokenExchange.tauB = 0.5 * uniform.tauB;
    for (const std::string_view xName : {"r2scan_x", "scan_x"})
    {
        const double miss =
            std::abs(Evaluate(xName, brokenExchange).exc - slater) / std::abs(slater);
        EXPECT_GT(miss, 1e-5) << xName;
    }
    Point brokenCorrelation = uniform;
    brokenCorrelation.sigmaAa = 0.04;
    brokenCorrelation.sigmaAb = 0.01;
    brokenCorrelation.sigmaBb = 0.03;
    brokenCorrelation.tauA = 0.5 * uniform.tauA;
    brokenCorrelation.tauB = 0.5 * uniform.tauB;
    const PointResult pbeGradient =
        Evaluate("pbe_c", Point{rhoA, rhoB, 0.04, 0.01, 0.03, uniform.tauA, uniform.tauB});
    for (const std::string_view cName : {"r2scan_c", "scan_c"})
    {
        const double miss = std::abs(Evaluate(cName, brokenCorrelation).exc - pbeGradient.exc) /
                            std::abs(pbeGradient.exc);
        EXPECT_GT(miss, 1e-5) << cName;
    }
}

TEST(ScanTest, ExchangeUniformScalingHolds) {
    const Point base = kReferencePoints[0];
    const double lambda = 1.37;
    const Point scaled{base.rhoA * std::pow(lambda, 3.0),
                       base.rhoB * std::pow(lambda, 3.0),
                       base.sigmaAa * std::pow(lambda, 8.0),
                       base.sigmaAb * std::pow(lambda, 8.0),
                       base.sigmaBb * std::pow(lambda, 8.0),
                       base.tauA * std::pow(lambda, 5.0),
                       base.tauB * std::pow(lambda, 5.0)};

    for (const std::string_view name : {"r2scan_x", "scan_x"})
    {
        const std::array<double, 8> a = Components(Evaluate(name, base));
        const std::array<double, 8> b = Components(Evaluate(name, scaled));
        const std::array<double, 8> powers = {4.0, 1.0, 1.0, -4.0, -4.0, -4.0, -1.0, -1.0};
        for (std::size_t k = 0; k < a.size(); ++k)
        {
            const double expected = a[k] * std::pow(lambda, powers[k]);
            EXPECT_NEAR(b[k], expected, 1e-10 * std::max(1.0, std::abs(expected)))
                << name << " slot " << k;
        }

        // Broken scaling: an extra factor on tau is not a physical scaling.
        Point wrong = scaled;
        wrong.tauA *= lambda;
        wrong.tauB *= lambda;
        const double reference = a[0];
        const double miss =
            std::abs(Evaluate(name, wrong).exc / std::pow(lambda, 4.0) - reference) /
            std::abs(reference);
        EXPECT_GT(miss, 1e-6) << name;
    }
}

TEST(ScanTest, OneElectronCorrelationVanishes) {
    const double rhoA = 0.31;
    const double sigmaAa = 0.42;
    const double tauA = sigmaAa / (8.0 * rhoA); // tau_W: alpha = 0, one spin only
    const Point oneElectron{rhoA, 0.0, sigmaAa, 0.0, 0.0, tauA, 0.0};

    for (const std::string_view name : {"r2scan_c", "scan_c"})
    {
        const double exc = Evaluate(name, oneElectron).exc;
        EXPECT_LE(std::abs(exc), 1e-12) << name << " exc " << exc;

        Point broken = oneElectron;
        broken.tauA = 1.1 * tauA;
        const double brokenExc = Evaluate(name, broken).exc;
        const double reference =
            name == "r2scan_c" ? -0.00011905798865431783 : -0.00011890683530764203;
        EXPECT_NEAR(brokenExc, reference, 1e-8 * std::max(1.0, std::abs(reference)))
            << name << " broken control";
    }
}

// The r2SCAN switching function is continuous with a continuous first
// derivative at alpha = 2.5; its second derivative has a finite jump (the
// published polynomial coefficients are rounded, and the right branch is the
// exponential).  Recover f, f' and f'' from the kernel by varying tauA, and
// pin both branches and the jump.
TEST(ScanTest, R2ScanSwitchIsContinuousWithRecordedSecondDerivativeJump) {
    const XcFunctional* functional = Find("r2scan_x");
    ASSERT_NE(functional, nullptr);

    const double rhoA = 1.0;
    const double sigmaAa = 0.1;
    const double tauW = sigmaAa / (8.0 * rhoA);
    const double tauUnif = TauUniform(rhoA);
    const double eta = 0.001;
    const double slope = tauUnif + eta * tauW;
    const double c2 = 0.8;
    const double d = 1.24;
    const double h0 = 1.174;
    const double k1 = 0.065;
    const double muGE = 10.0 / 81.0;
    const double dp2 = 0.361;

    // The polynomial of the switching function on [0, 2.5], ascending powers.
    const std::array<double, 8> polynomial = {1.0,
                                              -0.667,
                                              -0.4445555,
                                              -0.663086601049,
                                              1.45129704449,
                                              -0.887998041597,
                                              0.234528941479,
                                              -0.023185843322};
    const auto polyValue = [&](double a) {
        double v = 0.0;
        for (std::size_t k = 0; k < polynomial.size(); ++k)
        {
            v += polynomial[k] * std::pow(a, static_cast<double>(k));
        }
        return v;
    };
    const auto polyD1 = [&](double a) {
        double v = 0.0;
        for (std::size_t k = 1; k < polynomial.size(); ++k)
        {
            v += static_cast<double>(k) * polynomial[k] * std::pow(a, static_cast<double>(k - 1));
        }
        return v;
    };
    const auto polyD2 = [&](double a) {
        double v = 0.0;
        for (std::size_t k = 2; k < polynomial.size(); ++k)
        {
            v += static_cast<double>(k * (k - 1)) * polynomial[k] *
                 std::pow(a, static_cast<double>(k - 2));
        }
        return v;
    };
    const auto rightValue = [&](double a) { return -d * std::exp(c2 / (1.0 - a)); };
    const auto rightD1 = [&](double a) {
        const double t = 1.0 - a;
        return rightValue(a) * c2 / (t * t);
    };
    const auto rightD2 = [&](double a) {
        const double t = 1.0 - a;
        return rightValue(a) * c2 * (c2 + 2.0 * t) / (t * t * t * t);
    };

    // The kernel prefactor: exc = base + A * f(alpha), vtauA = A f' / slope,
    // tier(tauA,tauA) = A f'' / slope^2.
    const double x2s = 1.0 / (2.0 * std::cbrt(6.0 * kPi * kPi));
    const double p = x2s * x2s * sigmaAa;
    const double c2x = -(1.0 * 1.0 + 2.0 * (-0.667) + 3.0 * (-0.4445555) + 4.0 * (-0.663086601049) +
                         5.0 * 1.45129704449 + 6.0 * (-0.887998041597) + 7.0 * 0.234528941479 +
                         8.0 * (-0.023185843322)) *
                       (1.0 - h0);
    const double xv =
        ((20.0 / 27.0 + eta * 5.0 / 3.0) * c2x * std::exp(-p * p / std::pow(dp2, 4.0)) + muGE) * p;
    const double h1 = 1.0 + k1 * xv / (k1 + xv);
    const double gx = 1.0 - std::exp(-4.9479 * std::pow(p, -0.25));
    const double base = -kSlaterSpinPrefactor * h1 * gx;
    const double A = -kSlaterSpinPrefactor * (h0 - h1) * gx;

    const auto pointAt = [&](double alpha) {
        return Point{rhoA, 0.0, sigmaAa, 0.0, 0.0, tauW + alpha * slope, 0.0};
    };
    const auto recover = [&](double alpha) {
        PointResult result;
        PointSecondDerivativeMatrix matrix;
        EXPECT_EQ(functional->EvaluatePointMaterialising(Inputs(pointAt(alpha)), result, matrix),
                  excgrid::KernelStatus::kOk);
        return std::array<double, 3>{(result.exc - base) / A,
                                     result.first[excgrid::IndexOf(Component::TauA)] * slope / A,
                                     matrix.upper[25] * slope * slope / A};
    };

    const std::array<double, 3> atJoin = recover(2.5);
    EXPECT_NEAR(atJoin[0], polyValue(2.5), 1e-12);
    EXPECT_NEAR(atJoin[1], polyD1(2.5), 1e-12);
    EXPECT_NEAR(atJoin[2], polyD2(2.5), 1e-11);

    const auto right = recover(2.5 + 1e-9);
    EXPECT_NEAR(right[0], rightValue(2.5 + 1e-9), 1e-12);
    EXPECT_NEAR(right[1], rightD1(2.5 + 1e-9), 1e-12);
    EXPECT_NEAR(right[0], atJoin[0], 1e-9);
    EXPECT_NEAR(right[1], atJoin[1], 1e-9);

    // Recorded offsets at the join of the published rounded coefficients:
    // polynomial minus right branch for value, slope and second derivative.
    // The double evaluations carry up to about 3e-14 of cancellation rounding
    // against the exact decimal offsets pinned here.
    EXPECT_NEAR(polyValue(2.5) - rightValue(2.5), 2.9400190528793155e-10, 1e-13);
    EXPECT_NEAR(polyD1(2.5) - rightD1(2.5), 7.883013718801534e-10, 1e-13);
    const double jump = polyD2(2.5) - rightD2(2.5);
    EXPECT_NEAR(jump, 1.816369214161628e-09, 1e-13);

    const auto further = recover(2.5 + 1e-5);
    EXPECT_NEAR(further[2], rightD2(2.5 + 1e-5), 1e-8);
}

TEST(ScanTest, ZeroGradientAndSpinEdgeStayFinite) {
    const double rhoA = 0.37;
    const double rhoB = 0.19;
    const std::array<Point, 4> points = {{
        {rhoA, rhoB, 0.0, 0.0, 0.0, TauUniform(rhoA), TauUniform(rhoB)},
        {rhoA, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
        {rhoA, 0.0, 1e-24, 0.0, 0.0, 1e-24 / (8.0 * rhoA), 0.0},
        {rhoA, rhoB, 1e-30, 0.0, 1e-30, 0.5, 0.7},
    }};
    for (const std::string_view name :
         {"r2scan_x", "r2scan_c", "r2scan", "scan_x", "scan_c", "scan"})
    {
        for (const Point& point : points)
        {
            const std::array<double, 8> values = Components(Evaluate(name, point));
            for (const double value : values)
            {
                EXPECT_TRUE(std::isfinite(value)) << name;
            }
        }
    }
}

TEST(ScanTest, LogGridSweepStaysFinite) {
    // Deterministic log sweep over (rho, gradient, alpha): every value and
    // first derivative of the two composites and their halved entries stays
    // finite.  This is the reduced CI-size companion of the million-point
    // sweep recorded in the release record.
    const std::array<double, 9> rhos = {1e-8, 1e-6, 1e-4, 1e-2, 0.1, 0.5, 1.0, 10.0, 100.0};
    const std::array<double, 7> grads = {0.0, 1e-12, 1e-6, 1e-2, 0.5, 2.0, 20.0};
    const std::array<double, 8> alphas = {0.0, 1e-12, 0.25, 1.0, 1.0 + 1e-6, 2.5, 3.5, 10.0};
    for (const double rho : rhos)
    {
        for (const double grad : grads)
        {
            for (const double alpha : alphas)
            {
                const double tauW = grad / (8.0 * rho);
                const PointInputs inputs = Inputs({rho,
                                                   rho * 0.3,
                                                   grad,
                                                   0.5 * grad,
                                                   grad,
                                                   tauW + alpha * TauUniform(rho),
                                                   tauW + alpha * TauUniform(rho * 0.3)});
                for (const std::string_view name :
                     {"r2scan_x", "r2scan_c", "r2scan", "scan_x", "scan_c", "scan"})
                {
                    PointResult result;
                    const XcFunctional* functional = Find(name);
                    ASSERT_NE(functional, nullptr);
                    ASSERT_EQ(functional->EvaluatePoint(inputs, result), excgrid::KernelStatus::kOk)
                        << name << " rho " << rho << " grad " << grad << " alpha " << alpha;
                    const std::array<double, 8> values = Components(result);
                    for (const double value : values)
                    {
                        ASSERT_TRUE(std::isfinite(value))
                            << name << " rho " << rho << " grad " << grad << " alpha " << alpha;
                    }
                }
            }
        }
    }
}

} // namespace
