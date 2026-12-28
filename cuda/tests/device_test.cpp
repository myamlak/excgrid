// The functionals and the grid weights on the GPU against the host, bit for bit.

#include "device_array.hpp"
#include "excgrid/arrays.hpp"
#include "excgrid/cuda/arrays.hpp"
#include "excgrid/cuda/grid.hpp"

#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <gtest/gtest.h>
#include <random>
#include <vector>

namespace {

using excgrid::KernelStatus;
using excgrid::device::DeviceArray;
using excgrid::xc::XcStatus;

constexpr std::size_t kCount = 20000;

using Columns = std::vector<std::vector<double>>;

/// Points of a density, among them empty ones, one-spin ones and ones with a zero gradient.
Columns RandomPoints(bool polarized) {
    std::mt19937_64 generator(5);
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    Columns points(7, std::vector<double>(kCount));

    for (std::size_t i = 0; i < kCount; ++i)
    {
        const double rhoA = i % 97 == 0 ? 0.0 : std::exp(-30.0 + 36.0 * uniform(generator));
        const double rhoB = i % 53 == 0 ? 0.0 : (polarized ? rhoA * uniform(generator) : rhoA);
        const double s = i % 31 == 0 ? 0.0 : 3.0 * uniform(generator);
        const double a = s * std::pow(rhoA, 4.0 / 3.0);
        const double b = s * std::pow(rhoB, 4.0 / 3.0);
        points[0][i] = rhoA;
        points[1][i] = rhoB;
        points[2][i] = a * a;
        points[3][i] = a * b * (polarized ? 2.0 * uniform(generator) - 1.0 : 1.0);
        points[4][i] = b * b;
        points[5][i] =
            0.125 * a * s * std::cbrt(rhoA) + uniform(generator) * std::pow(rhoA, 5.0 / 3.0);
        points[6][i] =
            0.125 * b * s * std::cbrt(rhoB) + uniform(generator) * std::pow(rhoB, 5.0 / 3.0);
    }

    return points;
}

template <class T>
std::vector<T*> Addresses(std::vector<std::vector<double>>& columns, std::size_t count) {
    std::vector<T*> addresses;

    for (std::size_t i = 0; i < count; ++i)
    {
        addresses.push_back(columns[i].data());
    }

    return addresses;
}

/// How many numbers differ. Two results that are not numbers count as equal.
std::size_t CountDifferences(const std::vector<double>& a, const std::vector<double>& b) {
    std::size_t count = 0;

    for (std::size_t i = 0; i < a.size(); ++i)
    {
        const bool isSame =
            std::bit_cast<std::uint64_t>(a[i]) == std::bit_cast<std::uint64_t>(b[i]) ||
            (std::isnan(a[i]) && std::isnan(b[i]));
        count += isSame ? 0 : 1;
    }

    return count;
}

void CompareArrays(bool polarized) {
    Columns points = RandomPoints(polarized);
    std::array<DeviceArray<double>, 7> deviceInputs;

    for (std::size_t q = 0; q < 7; ++q)
    {
        ASSERT_TRUE(deviceInputs[q].Upload(points[q].data(), kCount));
    }

    for (const std::string_view name : excgrid::FunctionalNames())
    {
        const auto& functional =
            *excgrid::ResolveFunctional(
                 name, {.rangeSeparatedExchange = true, .nonlocalCorrelation = true})
                 .value();
        const std::size_t m = functional.RequiredMask().ActiveCount();
        const std::size_t k = polarized ? m : (m == 2 ? 1 : (m == 5 ? 2 : 3));

        for (int order = 1; order <= 3; ++order)
        {
            const std::size_t columns = excgrid::ArrayColumnCount(k, order);
            Columns host(columns, std::vector<double>(kCount));
            Columns device(columns, std::vector<double>(kCount));
            std::vector<DeviceArray<double>> deviceColumns(columns);
            std::vector<double*> outputs;
            std::vector<const double*> inputs;

            for (auto& column : deviceColumns)
            {
                ASSERT_TRUE(column.Allocate(kCount));
                outputs.push_back(column.Data());
            }

            for (std::size_t q = 0; q < k; ++q)
            {
                inputs.push_back(deviceInputs[q].Data());
            }

            const auto hostInputs = Addresses<const double>(points, k);
            const auto hostOutputs = Addresses<double>(host, columns);

            if (polarized)
            {
                ASSERT_EQ(excgrid::EvaluateOpenShellArrays(
                              functional, hostInputs, hostOutputs, kCount, order),
                          KernelStatus::kOk);
                ASSERT_EQ(excgrid::cuda::EvaluateOpenShellArrays(
                              functional, inputs, outputs, kCount, order),
                          XcStatus::kSuccess);
            } else
            {
                ASSERT_EQ(excgrid::EvaluateClosedShellArrays(
                              functional, hostInputs, hostOutputs, kCount, order),
                          KernelStatus::kOk);
                ASSERT_EQ(excgrid::cuda::EvaluateClosedShellArrays(
                              functional, inputs, outputs, kCount, order),
                          XcStatus::kSuccess);
            }

            ASSERT_EQ(cudaDeviceSynchronize(), cudaSuccess);

            for (std::size_t c = 0; c < columns; ++c)
            {
                ASSERT_TRUE(deviceColumns[c].Download(device[c].data()));
                EXPECT_EQ(CountDifferences(device[c], host[c]), 0u)
                    << name << ", order " << order << ", column " << c;
            }
        }
    }
}

/// The tests are skipped on a computer without a GPU.
class DeviceTest : public testing::Test {
protected:
    void SetUp() override {
        if (!excgrid::device::HasDevice())
        {
            GTEST_SKIP() << "no CUDA device";
        }
    }
};

} // namespace

TEST_F(DeviceTest, OpenShellArraysHaveTheBitsOfTheHost) {
    CompareArrays(true);
}

TEST_F(DeviceTest, ClosedShellArraysHaveTheBitsOfTheHost) {
    CompareArrays(false);
}

TEST_F(DeviceTest, BatchesHaveTheBitsAndTheRefusalsOfTheHost) {
    Columns points = RandomPoints(true);
    points[0][7] = -1.0; // Refused.
    points[2][9] = std::nan(""); // Refused.
    points[3][11] = 1e6; // Violates the Cauchy-Schwarz inequality; refused.

    for (const std::string_view name : {"svwn", "b3lyp", "tpss", "r2scan"})
    {
        const auto& functional = *excgrid::FindFunctional(name);
        excgrid::BatchPointInputs inputs{
            points[0], points[1], points[2], points[3], points[4], points[5], points[6]};
        inputs.mask = functional.RequiredMask();
        const std::size_t m = inputs.mask.ActiveCount();
        const std::size_t entries = m * (m + 1) / 2;
        std::array<Columns, 2> values{Columns(8, std::vector<double>(kCount, -3.0)),
                                      Columns(8, std::vector<double>(kCount, -3.0))};
        std::array<std::vector<double>, 2> upper{std::vector<double>(entries * kCount, -3.0),
                                                 std::vector<double>(entries * kCount, -3.0)};
        std::array<std::vector<KernelStatus>, 2> status{std::vector<KernelStatus>(kCount),
                                                        std::vector<KernelStatus>(kCount)};

        for (std::size_t side = 0; side < 2; ++side)
        {
            auto& v = values[side];
            excgrid::BatchPointOutputs outputs{
                v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], status[side]};
            excgrid::xc::BatchSecondDerivativeOutputs second{upper[side]};
            ASSERT_EQ(side == 0 ? excgrid::xc::EvaluateBatchHostSecondDerivatives(
                                      functional, inputs, outputs, second)
                                : excgrid::xc::EvaluateBatchCudaSecondDerivatives(
                                      functional, inputs, outputs, second),
                      XcStatus::kSuccess);
            EXPECT_EQ(second.entries, entries);
        }

        EXPECT_EQ(status[0], status[1]) << name;
        EXPECT_EQ(status[1][7], KernelStatus::kRefusedOutOfDomain);
        EXPECT_EQ(CountDifferences(upper[0], upper[1]), 0u) << name;

        for (std::size_t c = 0; c < 8; ++c)
        {
            EXPECT_EQ(CountDifferences(values[0][c], values[1][c]), 0u) << name << " " << c;
        }
    }
}

TEST_F(DeviceTest, WrongRequestsAreRefused) {
    const auto& pbe = *excgrid::FindFunctional("pbe");
    const std::array<const double*, 2> inputs{};
    const std::array<double*, 3> columns{};
    EXPECT_EQ(excgrid::cuda::EvaluateOpenShellArrays(pbe, inputs, columns, 1, 1),
              XcStatus::kInvalidSpan);
    EXPECT_EQ(excgrid::cuda::EvaluateOpenShellArrays(pbe, inputs, columns, 1, 4),
              XcStatus::kUnsupportedDerivativeOrder);
    EXPECT_EQ(excgrid::cuda::EvaluateClosedShellArrays(pbe, inputs, columns, 0, 1),
              XcStatus::kSuccess);
}

TEST_F(DeviceTest, AGridHasTheBitsOfTheHost) {
    excgrid::Geometry geometry;

    for (int i = 0; i < 24; ++i)
    {
        geometry.atoms.push_back(
            {i % 3 == 0 ? 6 : 1, {2.1 * i, i % 2 == 0 ? 0.0 : 1.3, 0.4 * (i % 5)}});
    }

    excgrid::GridParams params;
    const auto host = excgrid::BlockGrid::Create(geometry, params);
    params.partitionFunction = excgrid::cuda::ApplyPartition;
    const auto device = excgrid::BlockGrid::Create(geometry, params);
    ASSERT_TRUE(host.has_value());
    ASSERT_TRUE(device.has_value());
    ASSERT_EQ(device->BlockCount(), host->BlockCount());

    for (std::size_t b = 0; b < host->BlockCount(); ++b)
    {
        ASSERT_EQ(device->Blocks()[b].points, host->Blocks()[b].points);
        ASSERT_EQ(CountDifferences(device->Blocks()[b].weights, host->Blocks()[b].weights), 0u);
    }
}
