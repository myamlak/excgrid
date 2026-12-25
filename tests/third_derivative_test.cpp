// The third-derivative tier: the contract's symmetric tensor, the contraction
// against a central difference of the analytic second tier, the pair layout,
// coverage, composition, and the zero-gradient corners.

#include "excgrid/kernel.hpp"
#include "excgrid/kernels.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <string_view>
#include <vector>

#include <gtest/gtest.h>

namespace {

using excgrid::Component;
using excgrid::ComponentMask;
using excgrid::KernelStatus;
using excgrid::PointInputs;
using excgrid::PointResult;
using excgrid::PointSecondDerivative;
using excgrid::PointThirdDerivativeTensor;
using excgrid::XcFunctional;

constexpr double kPi = 3.14159265358979323846;

// The Dirac constant as the generated sources print it.
constexpr double kCx = 0.9305257363491;

// (3/10)(6 pi^2)^(2/3) rho^(5/3), as the tau tier's definitions use.
double TauUniform(double rho) {
    return 0.3 * std::pow(6.0 * kPi * kPi, 2.0 / 3.0) * std::pow(rho, 5.0 / 3.0);
}

// The contract's upper-simplex index, grouped by the largest component.
constexpr std::size_t ThirdIndex(std::size_t a, std::size_t b, std::size_t c) {
    const std::size_t low = a < b ? (a < c ? a : c) : (b < c ? b : c);
    const std::size_t high = a > b ? (a > c ? a : c) : (b > c ? b : c);
    const std::size_t middle = a + b + c - low - high;

    return high * (high + 1) * (high + 2) / 6 + middle * (middle + 1) / 2 + low;
}

constexpr std::size_t ThirdEntryCount(std::size_t active) {
    return active * (active + 1) * (active + 2) / 6;
}

constexpr double kRhoA = 0.31;
constexpr double kRhoB = 0.22;
constexpr double kSigmaAa = 0.7;
constexpr double kSigmaAb = 0.15;
constexpr double kSigmaBb = 0.45;

struct Active {
    std::array<Component, excgrid::kThirdDerivativeCapacity> ids{};
    std::size_t count = 0;
};

Active ActiveComponents(const ComponentMask& requested, const ComponentMask& spanned) {
    const ComponentMask both{requested.bits & spanned.bits};
    Active active;

    for (std::size_t component = 0; component < excgrid::kComponentCapacity; ++component)
    {
        const auto id = static_cast<Component>(component);

        if (both.Test(id))
        {
            active.ids[active.count] = id;
            ++active.count;
        }
    }

    return active;
}

// One point over the functional's own required mask.
PointInputs MakePoint(const XcFunctional& functional,
                      double rhoA,
                      double rhoB,
                      double sigmaAa,
                      double sigmaAb,
                      double sigmaBb,
                      double tauA,
                      double tauB) {
    const ComponentMask required = functional.RequiredMask();
    PointInputs inputs;

    if (required.Test(Component::RhoA))
    {
        inputs.Set(Component::RhoA, rhoA);
    }

    if (required.Test(Component::RhoB))
    {
        inputs.Set(Component::RhoB, rhoB);
    }

    if (required.Test(Component::SigmaAa))
    {
        inputs.Set(Component::SigmaAa, sigmaAa);
    }

    if (required.Test(Component::SigmaAb))
    {
        inputs.Set(Component::SigmaAb, sigmaAb);
    }

    if (required.Test(Component::SigmaBb))
    {
        inputs.Set(Component::SigmaBb, sigmaBb);
    }

    if (required.Test(Component::TauA))
    {
        inputs.Set(Component::TauA, tauA);
    }

    if (required.Test(Component::TauB))
    {
        inputs.Set(Component::TauB, tauB);
    }

    return inputs;
}

PointInputs GenericPoint(const XcFunctional& functional) {
    return MakePoint(functional, kRhoA, kRhoB, kSigmaAa, kSigmaAb, kSigmaBb,
                     TauUniform(kRhoA), TauUniform(kRhoB));
}

PointInputs ZeroGradientPoint(const XcFunctional& functional, double sigma) {
    return MakePoint(functional, kRhoA, kRhoB, sigma, sigma, sigma, TauUniform(kRhoA),
                     TauUniform(kRhoB));
}

const XcFunctional* Find(std::string_view name) {
    const XcFunctional* functional =
        excgrid::ResolveFunctional(name, {.rangeSeparatedExchange = true}).value_or(nullptr);
    EXPECT_NE(functional, nullptr) << name;
    return functional;
}

// The tensor through the materialising entry point; a refusal is a test failure.
PointThirdDerivativeTensor Materialise(const XcFunctional& functional,
                                       const PointInputs& inputs,
                                       std::string_view name) {
    PointThirdDerivativeTensor tensor;
    PointResult result;

    EXPECT_EQ(functional.EvaluatePointMaterialisingThirdDerivatives(inputs, result, tensor),
              KernelStatus::kOk)
        << name;

    return tensor;
}

// The third contraction against a central difference of the analytic second
// tier: d/deps [second(q + eps v) u] = third(q; u, v).
void CheckAgainstSecondDerivativeDifference(const XcFunctional& functional,
                                            const PointInputs& inputs,
                                            std::string_view name) {
    const Active active = ActiveComponents(inputs.mask, functional.ThirdDerivativeMask());
    ASSERT_GT(active.count, 0u) << name;

    const std::size_t m = active.count;
    constexpr std::size_t kPairs = 3;

    // Three deterministic pairs; the direction is scaled by the component so a
    // step stays inside the point's physical neighbourhood.
    std::array<std::array<double, excgrid::kThirdDerivativeCapacity>, kPairs> u{};
    std::array<std::array<double, excgrid::kThirdDerivativeCapacity>, kPairs> v{};

    for (std::size_t pair = 0; pair < kPairs; ++pair)
    {
        for (std::size_t j = 0; j < m; ++j)
        {
            const double value = inputs.Get(active.ids[j]);
            const double scale = std::max(1.0, std::abs(value));
            u[pair][j] = (0.2 + 0.1 * static_cast<double>(pair) + 0.07 * static_cast<double>(j)) *
                         scale;
            v[pair][j] = (-0.3 + 0.05 * static_cast<double>(pair) - 0.04 * static_cast<double>(j)) *
                         scale;
        }
    }

    std::vector<double> rightHandSide(2 * kPairs * m);

    for (std::size_t pair = 0; pair < kPairs; ++pair)
    {
        for (std::size_t j = 0; j < m; ++j)
        {
            rightHandSide[(2 * pair) * m + j] = u[pair][j];
            rightHandSide[(2 * pair + 1) * m + j] = v[pair][j];
        }
    }

    std::vector<double> contracted(kPairs * m);
    PointResult result;
    ASSERT_EQ(functional.EvaluatePointWithThirdDerivatives(inputs, rightHandSide, result,
                                                           contracted),
              KernelStatus::kOk)
        << name;

    // The first tier is filled exactly as EvaluatePoint fills it.
    PointResult plain;
    ASSERT_EQ(functional.EvaluatePoint(inputs, plain), KernelStatus::kOk) << name;
    EXPECT_DOUBLE_EQ(result.exc, plain.exc) << name;

    for (std::size_t component = 0; component < excgrid::kComponentCapacity; ++component)
    {
        EXPECT_DOUBLE_EQ(result.first[component], plain.first[component]) << name;
    }

    constexpr double kStep = 1e-4;

    for (std::size_t pair = 0; pair < kPairs; ++pair)
    {
        PointInputs plus = inputs;
        PointInputs minus = inputs;

        for (std::size_t j = 0; j < m; ++j)
        {
            const double value = inputs.Get(active.ids[j]);
            const double delta = kStep * v[pair][j];
            plus.Set(active.ids[j], value + delta);
            minus.Set(active.ids[j], value - delta);
        }

        PointSecondDerivative plusSecond;
        PointSecondDerivative minusSecond;
        PointResult plusResult;
        PointResult minusResult;
        const std::span<const double> uSpan(u[pair].data(), m);

        ASSERT_EQ(functional.EvaluatePointWithSecondDerivatives(plus, uSpan, plusResult,
                                                                plusSecond),
                  KernelStatus::kOk)
            << name;
        ASSERT_EQ(functional.EvaluatePointWithSecondDerivatives(minus, uSpan, minusResult,
                                                                minusSecond),
                  KernelStatus::kOk)
            << name;

        for (std::size_t i = 0; i < m; ++i)
        {
            const double difference =
                (plusSecond.contracted[i] - minusSecond.contracted[i]) / (2.0 * kStep);
            const double tolerance = 1e-5 * std::max(1.0, std::abs(difference));

            EXPECT_NEAR(contracted[pair * m + i], difference, tolerance)
                << name << " pair " << pair << " component " << i;
        }
    }
}

const std::array<std::string_view, 42> kEveryShippedName = {
    "slater", "vwn5",    "vwn3",  "pw92",   "svwn",     "spw92",     "becke88", "sr_becke88_w033", "pw91_x",
    "pbe_x",  "revpbe_x", "rpbe_x", "mpw91_x", "pbesol_x", "lyp",     "pbe_c",   "pw91_c",
    "p86",    "pbe",     "pw91",  "revpbe", "rpbe",     "mpw91",     "pbesol",  "b3lyp",
    "cam_b3lyp", "lc_blyp", "pbe0", "b3pw91", "mpw1pw91", "bhandhlyp", "b3p86", "tau_x",  "tpss_x",
    "tpss_c", "tpss", "r2scan_x", "r2scan_c", "r2scan", "scan_x", "scan_c", "scan",
};

// The assembled tranche: the sixteen kernels with a third tier and every
// composite whose every term is covered (svwn and bhandhlyp included).  The
// tau/meta-GGA family still publishes an empty ThirdDerivativeMask and refuses
// by name.
const std::array<std::string_view, 32> kEveryThirdTieredName = {
    "slater", "vwn5", "vwn3", "pw92", "svwn", "spw92", "becke88", "sr_becke88_w033",
    "pw91_x", "pbe_x", "revpbe_x", "rpbe_x", "mpw91_x", "pbesol_x", "lyp", "pbe_c",
    "pw91_c", "p86", "pbe", "pw91", "revpbe", "rpbe", "mpw91", "pbesol", "b3lyp",
    "cam_b3lyp", "lc_blyp", "pbe0", "b3pw91", "mpw1pw91", "bhandhlyp", "b3p86",
};

} // namespace

TEST(ThirdDerivativeTest, SlaterDensityThirdDerivativeIsTheClosedForm) {
    const excgrid::PointThirdDerivativeTensor tensor =
        Materialise(*Find("slater"), GenericPoint(*Find("slater")), "slater");

    // e = -Cx rho^(4/3) => d3e/drho3 = (8/27) Cx rho^(-5/3); channels are independent.
    const double curvature = (8.0 / 27.0) * kCx * std::pow(kRhoA, -5.0 / 3.0);
    const double other = (8.0 / 27.0) * kCx * std::pow(kRhoB, -5.0 / 3.0);

    EXPECT_NEAR(tensor.upper[ThirdIndex(0, 0, 0)], curvature, 1e-12 * curvature);
    EXPECT_DOUBLE_EQ(tensor.upper[ThirdIndex(0, 0, 1)], 0.0);
    EXPECT_DOUBLE_EQ(tensor.upper[ThirdIndex(0, 1, 1)], 0.0);
    EXPECT_NEAR(tensor.upper[ThirdIndex(1, 1, 1)], other, 1e-12 * other);

    // The generated entry point and the registry's packing agree.
    excgrid::PointThirdDerivativeTensor direct;
    excgrid::SlaterExchangeThirdDerivatives(kRhoA, kRhoB, direct);
    EXPECT_DOUBLE_EQ(direct.upper[0], tensor.upper[0]);
    EXPECT_DOUBLE_EQ(direct.upper[3], tensor.upper[3]);
}

// Every shipped functional's third contraction is the derivative of its own
// analytic second tier, along three direction pairs.
TEST(ThirdDerivativeTest, TheContractionIsTheDerivativeOfTheSecondTier) {
    for (const std::string_view name : kEveryThirdTieredName)
    {
        const XcFunctional* functional = Find(name);
        ASSERT_NE(functional, nullptr);

        CheckAgainstSecondDerivativeDifference(*functional, GenericPoint(*functional), name);
    }
}

// The materialised tensor and the contraction cannot disagree: the contraction
// is the tensor's sum against the caller's pairs.
TEST(ThirdDerivativeTest, TheContractionIsTheMaterialisedTensorSum) {
    for (const std::string_view name : kEveryThirdTieredName)
    {
        const XcFunctional* functional = Find(name);
        const PointInputs inputs = GenericPoint(*functional);
        const PointThirdDerivativeTensor tensor = Materialise(*functional, inputs, name);
        const Active active = ActiveComponents(inputs.mask, functional->ThirdDerivativeMask());
        ASSERT_GT(active.count, 0u) << name;

        const std::size_t m = active.count;
        std::vector<double> rightHandSide(2 * m);
        std::vector<double> contracted(m);

        for (std::size_t j = 0; j < m; ++j)
        {
            rightHandSide[j] = 0.3 + 0.05 * static_cast<double>(j);
            rightHandSide[m + j] = -0.2 + 0.03 * static_cast<double>(j);
        }

        PointResult result;
        ASSERT_EQ(functional->EvaluatePointWithThirdDerivatives(inputs, rightHandSide, result,
                                                                contracted),
                  KernelStatus::kOk)
            << name;

        for (std::size_t i = 0; i < m; ++i)
        {
            double expected = 0.0;

            for (std::size_t j = 0; j < m; ++j)
            {
                for (std::size_t l = 0; l < m; ++l)
                {
                    expected += tensor.upper[ThirdIndex(i, j, l)] * rightHandSide[j] *
                                rightHandSide[m + l];
                }
            }

            EXPECT_NEAR(contracted[i], expected, 1e-12 * std::max(1.0, std::abs(expected)))
                << name << " component " << i;
        }
    }
}

TEST(ThirdDerivativeTest, ThePairLayoutIsBackToBack) {
    const XcFunctional* functional = Find("pbe");
    const PointInputs inputs = GenericPoint(*functional);
    const std::size_t m = functional->ThirdDerivativeMask().ActiveCount();
    ASSERT_EQ(m, 5u);

    std::array<std::array<double, 5>, 2> u{};
    std::array<std::array<double, 5>, 2> v{};

    for (std::size_t pair = 0; pair < 2; ++pair)
    {
        for (std::size_t j = 0; j < m; ++j)
        {
            u[pair][j] = 0.4 + 0.1 * static_cast<double>(pair) + 0.03 * static_cast<double>(j);
            v[pair][j] = -0.25 + 0.07 * static_cast<double>(pair) - 0.02 * static_cast<double>(j);
        }
    }

    std::vector<double> twoPairs(2 * 2 * m);

    for (std::size_t pair = 0; pair < 2; ++pair)
    {
        for (std::size_t j = 0; j < m; ++j)
        {
            twoPairs[(2 * pair) * m + j] = u[pair][j];
            twoPairs[(2 * pair + 1) * m + j] = v[pair][j];
        }
    }

    std::vector<double> both(2 * m);
    PointResult result;
    ASSERT_EQ(functional->EvaluatePointWithThirdDerivatives(inputs, twoPairs, result, both),
              KernelStatus::kOk);

    for (std::size_t pair = 0; pair < 2; ++pair)
    {
        std::vector<double> one(2 * m);

        for (std::size_t j = 0; j < m; ++j)
        {
            one[j] = u[pair][j];
            one[m + j] = v[pair][j];
        }

        std::vector<double> alone(m);
        ASSERT_EQ(functional->EvaluatePointWithThirdDerivatives(inputs, one, result, alone),
                  KernelStatus::kOk);

        for (std::size_t i = 0; i < m; ++i)
        {
            EXPECT_DOUBLE_EQ(both[pair * m + i], alone[i]) << "pair " << pair << " component "
                                                           << i;
        }
    }
}

TEST(ThirdDerivativeTest, AMalformedRequestIsRefusedByItsOwnName) {
    const XcFunctional* functional = Find("pbe_x");
    const PointInputs inputs = GenericPoint(*functional);
    const std::size_t m = functional->ThirdDerivativeMask().ActiveCount();

    PointResult result;
    std::vector<double> contracted(m, 0.0);

    // Not a whole number of pairs.
    std::vector<double> wrongLength(2 * m + 1, 0.0);
    EXPECT_EQ(functional->EvaluatePointWithThirdDerivatives(inputs, wrongLength, result,
                                                            contracted),
              KernelStatus::kRefusedUnsupportedCombination);

    // A contracted span shorter than one pair's output.
    std::vector<double> onePair(2 * m, 0.0);
    std::vector<double> tooShort(m - 1, 0.0);
    EXPECT_EQ(functional->EvaluatePointWithThirdDerivatives(inputs, onePair, result, tooShort),
              KernelStatus::kRefusedUnsupportedCombination);

    // No active component of the request is in the tier's span.
    PointInputs outside;
    outside.Set(Component::TauA, 0.5);
    std::vector<double> emptyContracted(1, 0.0);
    EXPECT_EQ(functional->EvaluatePointWithThirdDerivatives(outside, {}, result, emptyContracted),
              KernelStatus::kRefusedUnsupportedCombination);

    // No pairs is not a malformed request.
    EXPECT_EQ(functional->EvaluatePointWithThirdDerivatives(inputs, {}, result, {}),
              KernelStatus::kOk);
}

TEST(ThirdDerivativeTest, TheContractedSpanBeyondThePairsIsUntouched) {
    const XcFunctional* functional = Find("pbe_x");
    const PointInputs inputs = GenericPoint(*functional);
    const std::size_t m = functional->ThirdDerivativeMask().ActiveCount();
    std::vector<double> rightHandSide(2 * m, 0.25);
    std::vector<double> contracted(m + 2, 7.0);

    PointResult result;
    ASSERT_EQ(functional->EvaluatePointWithThirdDerivatives(inputs, rightHandSide, result,
                                                            contracted),
              KernelStatus::kOk);

    EXPECT_DOUBLE_EQ(contracted[m], 7.0);
    EXPECT_DOUBLE_EQ(contracted[m + 1], 7.0);
}

TEST(ThirdDerivativeTest, TheCoverageReportNamesWhatEachTierSpans) {
    std::size_t shipped = 0;
    for (const std::string_view name : excgrid::FunctionalNames())
    {
        ++shipped;
        EXPECT_NE(std::find(kEveryShippedName.begin(), kEveryShippedName.end(), name),
                  kEveryShippedName.end())
            << name;
    }
    EXPECT_EQ(shipped, kEveryShippedName.size());

    const auto served = [](std::string_view name) {
        return std::find(kEveryThirdTieredName.begin(), kEveryThirdTieredName.end(), name) !=
               kEveryThirdTieredName.end();
    };

    for (const std::string_view name : kEveryShippedName)
    {
        const XcFunctional* functional = Find(name);
        ASSERT_NE(functional, nullptr);

        const ComponentMask spanned = functional->ThirdDerivativeMask();
        const ComponentMask required = functional->RequiredMask();

        if (served(name))
        {
            EXPECT_EQ(spanned.bits, required.bits) << name;
            EXPECT_NE(spanned.ActiveCount(), 0u) << name;
            EXPECT_EQ(excgrid::ThirdDerivativeStatus(required, required, spanned),
                      KernelStatus::kOk)
                << name;
        } else
        {
            EXPECT_EQ(spanned.ActiveCount(), 0u) << name;
            EXPECT_EQ(excgrid::ThirdDerivativeStatus(required, required, spanned),
                      KernelStatus::kRefusedUnsupportedCapability)
                << name;
            EXPECT_EQ(excgrid::UnspannedRequestComponents(required, required, spanned).bits,
                      required.bits)
                << name;
        }
    }

    // The covered composites and the uncovered controls.
    EXPECT_EQ(Find("slater")->ThirdDerivativeMask().ActiveCount(), 2u);
    EXPECT_EQ(Find("slater")->ThirdDerivativeMask().bits,
              Find("slater")->RequiredMask().bits);
    EXPECT_EQ(Find("pbe_x")->ThirdDerivativeMask().ActiveCount(), 5u);
    EXPECT_EQ(Find("pbe")->ThirdDerivativeMask().ActiveCount(), 5u);
    EXPECT_EQ(Find("b3lyp")->ThirdDerivativeMask().ActiveCount(), 5u);
    EXPECT_EQ(Find("vwn3")->ThirdDerivativeMask().ActiveCount(), 2u);
    EXPECT_EQ(Find("pw92")->ThirdDerivativeMask().ActiveCount(), 2u);
    EXPECT_EQ(Find("spw92")->ThirdDerivativeMask().ActiveCount(), 2u);
    EXPECT_EQ(Find("pw91")->ThirdDerivativeMask().ActiveCount(), 5u);
    EXPECT_EQ(Find("p86")->ThirdDerivativeMask().ActiveCount(), 5u);
    EXPECT_EQ(Find("b3pw91")->ThirdDerivativeMask().ActiveCount(), 5u);
    EXPECT_EQ(Find("bhandhlyp")->ThirdDerivativeMask().ActiveCount(), 5u);
    EXPECT_EQ(Find("b3p86")->ThirdDerivativeMask().ActiveCount(), 5u);
    EXPECT_EQ(Find("tau_x")->ThirdDerivativeMask().ActiveCount(), 0u);
    EXPECT_EQ(Find("tpss")->ThirdDerivativeMask().ActiveCount(), 0u);
    EXPECT_EQ(Find("r2scan_x")->ThirdDerivativeMask().ActiveCount(), 0u);
    EXPECT_EQ(Find("r2scan_c")->ThirdDerivativeMask().ActiveCount(), 0u);
    EXPECT_EQ(Find("r2scan")->ThirdDerivativeMask().ActiveCount(), 0u);
    EXPECT_EQ(Find("scan_x")->ThirdDerivativeMask().ActiveCount(), 0u);
    EXPECT_EQ(Find("scan_c")->ThirdDerivativeMask().ActiveCount(), 0u);
    EXPECT_EQ(Find("scan")->ThirdDerivativeMask().ActiveCount(), 0u);
    EXPECT_EQ(Find("svwn")->ThirdDerivativeMask().ActiveCount(), 2u);
    EXPECT_EQ(Find("svwn")->ThirdDerivativeMask().bits, Find("svwn")->RequiredMask().bits);

    // A functional outside the tranche refuses through both entry points, and
    // leaves the caller's result and contracted span untouched.
    const XcFunctional* refused = Find("tpss_c");
    const PointInputs inputs = GenericPoint(*refused);
    PointResult result;
    result.exc = 11.0;
    std::vector<double> contracted(7, 13.0);
    const std::vector<double> rightHandSide(14, 0.5);

    EXPECT_EQ(refused->EvaluatePointWithThirdDerivatives(inputs, rightHandSide, result,
                                                         contracted),
              KernelStatus::kRefusedUnsupportedCapability);
    EXPECT_DOUBLE_EQ(result.exc, 11.0);
    for (const double value : contracted)
    {
        EXPECT_DOUBLE_EQ(value, 13.0);
    }

    excgrid::PointThirdDerivativeTensor tensor;
    tensor.upper[0] = 17.0;
    EXPECT_EQ(refused->EvaluatePointMaterialisingThirdDerivatives(inputs, result, tensor),
              KernelStatus::kRefusedUnsupportedCapability);
    EXPECT_DOUBLE_EQ(result.exc, 11.0);
    EXPECT_DOUBLE_EQ(tensor.upper[0], 17.0);
}

// An absent tier, a tier that does not span the request, and a component the
// functional does not read are three different answers.
namespace {

class StubWithoutThirdTier final : public XcFunctional {
public:
    [[nodiscard]] bool UsesGradient() const override { return false; }

    [[nodiscard]] double ExchangeFraction() const override { return 0.0; }

    [[nodiscard]] ComponentMask RequiredMask() const override {
        ComponentMask mask;
        mask.Set(Component::RhoA);
        mask.Set(Component::RhoB);
        return mask;
    }

    [[nodiscard]] KernelStatus EvaluatePoint(const PointInputs& inputs,
                                             PointResult& result) const override {
        excgrid::XcKernelValue value;
        value.exc = inputs.Get(Component::RhoA) + inputs.Get(Component::RhoB);
        excgrid::FoldIntoResult(value, inputs.mask, result);
        return KernelStatus::kOk;
    }
};

class PartialThirdTierFunctional final : public XcFunctional {
public:
    [[nodiscard]] bool UsesGradient() const override { return false; }

    [[nodiscard]] double ExchangeFraction() const override { return 0.0; }

    [[nodiscard]] ComponentMask RequiredMask() const override {
        ComponentMask mask;
        mask.Set(Component::RhoA);
        mask.Set(Component::RhoB);
        return mask;
    }

    [[nodiscard]] ComponentMask ThirdDerivativeMask() const noexcept override {
        ComponentMask mask;
        mask.Set(Component::RhoA);
        return mask;
    }

    [[nodiscard]] KernelStatus EvaluatePoint(const PointInputs& inputs,
                                             PointResult& result) const override {
        excgrid::XcKernelValue value;
        value.exc = inputs.Get(Component::RhoA) + inputs.Get(Component::RhoB);
        excgrid::FoldIntoResult(value, inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] KernelStatus EvaluatePointWithThirdDerivatives(
        const PointInputs& inputs,
        std::span<const double>,
        PointResult& result,
        std::span<double> contracted) const override {
        const KernelStatus status =
            excgrid::ThirdDerivativeStatus(inputs.mask, RequiredMask(), ThirdDerivativeMask());

        if (status != KernelStatus::kOk)
        {
            return status;
        }

        const std::size_t active =
            ComponentMask{inputs.mask.bits & ThirdDerivativeMask().bits}.ActiveCount();

        if (contracted.size() < active)
        {
            return KernelStatus::kRefusedUnsupportedCombination;
        }

        std::fill(contracted.begin(), contracted.begin() + static_cast<std::ptrdiff_t>(active),
                  0.0);
        excgrid::FoldIntoResult({}, inputs.mask, result);
        return KernelStatus::kOk;
    }
};

} // namespace

TEST(ThirdDerivativeTest, TheThreeRefusalsAreDistinct) {
    const StubWithoutThirdTier absent;

    PointInputs inputs;
    inputs.Set(Component::RhoA, 0.3);
    inputs.Set(Component::RhoB, 0.4);

    PointResult result;
    std::vector<double> contracted(2, 0.0);
    EXPECT_EQ(absent.ThirdDerivativeMask().ActiveCount(), 0u);
    EXPECT_EQ(absent.EvaluatePointWithThirdDerivatives(inputs, {}, result, contracted),
              KernelStatus::kRefusedUnsupportedCapability);

    PointThirdDerivativeTensor tensor;
    EXPECT_EQ(absent.EvaluatePointMaterialisingThirdDerivatives(inputs, result, tensor),
              KernelStatus::kRefusedUnsupportedCapability);

    const PartialThirdTierFunctional partial;
    EXPECT_EQ(partial.EvaluatePointWithThirdDerivatives(inputs, {}, result, contracted),
              KernelStatus::kRefusedThirdDerivativeCoverage);

    PointInputs alphaOnly;
    alphaOnly.Set(Component::RhoA, 0.4);
    EXPECT_EQ(partial.EvaluatePointWithThirdDerivatives(alphaOnly, {}, result, contracted),
              KernelStatus::kOk);

    // A component the functional does not read is not part of the request.
    PointInputs outside;
    outside.Set(Component::RhoA, 0.4);
    outside.Set(Component::TauA, 0.2);
    EXPECT_EQ(excgrid::UnspannedRequestComponents(outside.mask, partial.RequiredMask(),
                                                  partial.ThirdDerivativeMask())
                  .bits,
              0u);
    EXPECT_EQ(excgrid::ThirdDerivativeStatus(outside.mask, partial.RequiredMask(),
                                             partial.ThirdDerivativeMask()),
              KernelStatus::kOk);

    ComponentMask wideSpanned;
    wideSpanned.Set(Component::RhoA);
    wideSpanned.Set(Component::RhoB);
    wideSpanned.Set(Component::SigmaAa);
    const ComponentMask uncovered = excgrid::UnspannedRequestComponents(
        inputs.mask, partial.RequiredMask(), wideSpanned);
    EXPECT_EQ(uncovered.bits, 0u);
}

// At an exactly zero gradient every served tier must be finite wherever the
// kernel is, and equal the limit.  Pinned holes: mpw91_x's x^3.72 third
// curvature diverges there, the mpw91 family inherits it, p86's
// gamma exp(-a sqrt(gamma)) triple-sigma entries are non-finite, and its
// mixed rho-sigma-sigma entries (indices 7, 8, 13, 14, 16, 17, 23, 24, 26, 27,
// 30 and 31) are guard-scale finite values at zero while their continuum limit
// is non-finite; mpw1pw91 and b3p86 inherit their components' holes.  Every
// other entry of every pinned name, and every entry of every other served
// functional, must be finite and match the adjacent gradient.
const std::array<std::size_t, 6> kMpw91NonfiniteEntries = {4, 7, 9, 22, 31, 34};
const std::array<std::size_t, 10> kP86NonfiniteEntries = {
    9, 15, 18, 19, 25, 28, 29, 32, 33, 34};
const std::array<std::size_t, 12> kP86GuardScaleEntries = {
    7, 8, 13, 14, 16, 17, 23, 24, 26, 27, 30, 31};

TEST(ThirdDerivativeTest, TheZeroGradientCornerIsAnOrdinaryPointOfTheTier) {
    constexpr double kNearlyZeroGradient = 1e-30;

    const auto contains = [](const auto& indices, std::size_t k) {
        return std::find(indices.begin(), indices.end(), k) != indices.end();
    };

    for (const std::string_view name : kEveryThirdTieredName)
    {
        const XcFunctional* functional = Find(name);
        const std::size_t entries =
            ThirdEntryCount(functional->ThirdDerivativeMask().ActiveCount());
        const bool mpw91Family =
            name == "mpw91_x" || name == "mpw91" || name == "mpw1pw91";
        const bool p86Family = name == "p86" || name == "b3p86";

        const PointThirdDerivativeTensor atZero =
            Materialise(*functional, ZeroGradientPoint(*functional, 0.0), name);
        const PointThirdDerivativeTensor adjacent =
            Materialise(*functional, ZeroGradientPoint(*functional, kNearlyZeroGradient), name);

        for (std::size_t k = 0; k < entries; ++k)
        {
            const bool expectedNonfinite =
                (mpw91Family && contains(kMpw91NonfiniteEntries, k)) ||
                (p86Family && contains(kP86NonfiniteEntries, k));
            if (expectedNonfinite)
            {
                EXPECT_FALSE(std::isfinite(atZero.upper[k]))
                    << name << " expected non-finite entry " << k;
                continue;
            }
            if (p86Family && contains(kP86GuardScaleEntries, k))
            {
                EXPECT_TRUE(std::isfinite(atZero.upper[k]))
                    << name << " expected guard-scale finite entry " << k;
                continue;
            }
            ASSERT_TRUE(std::isfinite(atZero.upper[k]))
                << name << " unexpected non-finite entry " << k;
            if (std::isfinite(adjacent.upper[k]))
            {
                EXPECT_NEAR(atZero.upper[k], adjacent.upper[k],
                            1e-9 * std::max(1.0, std::abs(adjacent.upper[k])))
                    << name << " entry " << k;
            }
        }
    }
}

// The composition of a recipe is the weighted sum of its terms' tensors.
TEST(ThirdDerivativeTest, ARecipeWithEveryTermTieredIsTheWeightedSumOfThem) {
    const XcFunctional* hybrid = Find("b3lyp");
    const PointInputs inputs = GenericPoint(*hybrid);

    excgrid::PointThirdDerivativeTensor slater;
    excgrid::SlaterExchangeThirdDerivatives(kRhoA, kRhoB, slater);
    excgrid::PointThirdDerivativeTensor becke88;
    excgrid::Becke88ExchangeThirdDerivatives(kRhoA, kRhoB, kSigmaAa, kSigmaAb, kSigmaBb, becke88);
    excgrid::PointThirdDerivativeTensor vwn5;
    excgrid::Vwn5CorrelationThirdDerivatives(kRhoA, kRhoB, vwn5);
    excgrid::PointThirdDerivativeTensor lyp;
    excgrid::LypCorrelationThirdDerivatives(kRhoA, kRhoB, kSigmaAa, kSigmaAb, kSigmaBb, lyp);

    PointThirdDerivativeTensor expected;
    constexpr std::size_t kEntries = ThirdEntryCount(5);

    for (std::size_t k = 0; k < kEntries; ++k)
    {
        // The LDA tensors occupy the first four entries, the same prefix of
        // the GGA packing.
        const double lda = k < ThirdEntryCount(2) ? 0.08 * slater.upper[k] + 0.19 * vwn5.upper[k]
                                                  : 0.0;
        expected.upper[k] = lda + 0.72 * becke88.upper[k] + 0.81 * lyp.upper[k];
    }

    const PointThirdDerivativeTensor tensor = Materialise(*hybrid, inputs, "b3lyp");

    for (std::size_t k = 0; k < kEntries; ++k)
    {
        // The recipe adds its terms in table order; the expected sum above
        // groups the LSDA terms first, so the two differ by rounding only.
        EXPECT_NEAR(tensor.upper[k], expected.upper[k],
                    1e-15 * std::max(1.0, std::abs(expected.upper[k])))
            << "entry " << k;
    }
}

// The third contraction against a SECOND difference of the analytic FIRST
// tier: d^2/deps^2 [u . g(q + eps v)] = sum_ijl T_ijl u_i v_j v_l.  The second
// tier takes no part in this check, so it ties the third tier to the order-1
// kernel alone.
TEST(ThirdDerivativeTest, TheContractionIsTheSecondDifferenceOfTheFirstTier) {
    for (const std::string_view name : kEveryThirdTieredName)
    {
        const XcFunctional* functional = Find(name);
        const PointInputs inputs = GenericPoint(*functional);
        const Active active = ActiveComponents(inputs.mask, functional->ThirdDerivativeMask());
        ASSERT_GT(active.count, 0u) << name;

        const std::size_t m = active.count;
        std::vector<double> u(m);
        std::vector<double> v(m);

        for (std::size_t j = 0; j < m; ++j)
        {
            const double scale = std::max(1.0, std::abs(inputs.Get(active.ids[j])));
            u[j] = (0.3 + 0.05 * static_cast<double>(j)) * scale;
            v[j] = (-0.2 + 0.07 * static_cast<double>(j)) * scale;
        }

        // The second difference contracts the tensor with the direction twice,
        // so the pair is (v, v); the weight vector u is the outer dot.
        std::vector<double> rightHandSide(2 * m);

        for (std::size_t j = 0; j < m; ++j)
        {
            rightHandSide[j] = v[j];
            rightHandSide[m + j] = v[j];
        }

        std::vector<double> contracted(m);
        PointResult result;
        ASSERT_EQ(functional->EvaluatePointWithThirdDerivatives(inputs, rightHandSide, result,
                                                                contracted),
                  KernelStatus::kOk)
            << name;

        auto firstContraction = [&](const PointInputs& point) {
            PointResult plain;
            EXPECT_EQ(functional->EvaluatePoint(point, plain), KernelStatus::kOk) << name;
            double total = 0.0;

            for (std::size_t i = 0; i < m; ++i)
            {
                total += plain.first[excgrid::IndexOf(active.ids[i])] * u[i];
            }

            return total;
        };

        constexpr double kStep = 1e-3;
        PointInputs plus = inputs;
        PointInputs minus = inputs;

        for (std::size_t j = 0; j < m; ++j)
        {
            const double value = inputs.Get(active.ids[j]);
            plus.Set(active.ids[j], value + kStep * v[j]);
            minus.Set(active.ids[j], value - kStep * v[j]);
        }

        const double centre = firstContraction(inputs);
        const double secondDifference = (firstContraction(plus) - 2.0 * centre +
                                         firstContraction(minus)) /
                                        (kStep * kStep);

        double expected = 0.0;

        for (std::size_t i = 0; i < m; ++i)
        {
            expected += contracted[i] * u[i];
        }

        const double tolerance = 1e-4 * std::max(1.0, std::abs(secondDifference));
        EXPECT_NEAR(secondDifference, expected, tolerance) << name;
    }
}
