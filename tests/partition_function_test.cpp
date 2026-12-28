#include "../cuda/partition_molecule.hpp"
#include "excgrid/cuda/arrays.hpp"
#include "excgrid/cuda/grid.hpp"
#include "excgrid/grid.hpp"

#include <algorithm>
#include <gtest/gtest.h>
#include <numeric>

namespace {

using excgrid::ErrorCode;
using excgrid::Geometry;
using excgrid::PartitionKind;

/// The code of the GPU kernel, on the host.
excgrid::Result<void> KernelPartition(const Geometry& geometry,
                                      PartitionKind partition,
                                      std::span<const std::array<double, 3>> points,
                                      std::span<const std::size_t> owners,
                                      std::span<double> weights) {
    const auto data =
        excgrid::device::MakePartitionData(geometry, partition, points, owners, weights);

    if (!data)
    {
        return std::unexpected(data.error());
    }

    const auto molecule = data->View();

    for (std::size_t i = 0; i < points.size(); ++i)
    {
        weights[i] *= excgrid::internal::OwnerWeight<excgrid::vector::ScalarPack>(
            molecule, points[i].data(), owners[i], 0.0);
    }

    return {};
}

/// Molecules of one to 216 atoms with light and heavy elements.
std::vector<Geometry> Molecules() {
    Geometry chain;

    for (int i = 0; i < 40; ++i)
    {
        chain.atoms.push_back(
            {i % 3 == 0 ? 6 : 1, {2.1 * i, i % 2 == 0 ? 0.0 : 1.3, 0.4 * (i % 5)}});
    }

    Geometry cluster;

    for (int i = 0; i < 216; ++i)
    {
        const double x = i % 6;
        const double y = i / 6 % 6;
        const double z = i / 36;
        cluster.atoms.push_back({i % 5 == 0 ? 17 : (i % 2 == 0 ? 1 : 6),
                                 {3.1 * x + 0.3 * y, 3.2 * y - 0.2 * z, 3.0 * z + 0.1 * x}});
    }

    return {cluster,
            {{{8, {0.1, -0.2, 0.3}}}},
            {{{8, {0.0, 0.0, 0.2217}}, {1, {0.0, 1.4309, -0.8867}}, {1, {0.0, -1.4309, -0.8867}}}},
            {{{55, {0.0, 0.0, 0.0}}, {1, {0.0, 0.0, 4.7}}, {9, {2.0, 3.0, -1.0}}}},
            chain};
}

} // namespace

TEST(PartitionFunctionTest, TheKernelOfTheGpuGivesTheBitsOfTheGridBuild) {
    for (const Geometry& geometry : Molecules())
    {
        excgrid::GridParams params;
        params.radialPoints = geometry.atoms.size() > 100 ? 12 : 30;
        params.angularPoints = geometry.atoms.size() > 100 ? 14 : 50;
        const auto expected = excgrid::BlockGrid::Create(geometry, params);
        params.partitionFunction = KernelPartition;
        const auto grid = excgrid::BlockGrid::Create(geometry, params);
        ASSERT_TRUE(expected.has_value());
        ASSERT_TRUE(grid.has_value());
        ASSERT_EQ(grid->TotalPointCount(), expected->TotalPointCount());
        ASSERT_EQ(grid->BlockCount(), expected->BlockCount());

        for (std::size_t b = 0; b < grid->BlockCount(); ++b)
        {
            EXPECT_EQ(grid->Blocks()[b].points, expected->Blocks()[b].points);
            EXPECT_EQ(grid->Blocks()[b].weights, expected->Blocks()[b].weights);
            EXPECT_EQ(grid->Blocks()[b].atomIndex, expected->Blocks()[b].atomIndex);
        }

        for (std::size_t a = 0; a < geometry.atoms.size(); ++a)
        {
            EXPECT_EQ(grid->BuildRecord().atoms[a].retainedPoints,
                      expected->BuildRecord().atoms[a].retainedPoints);
        }
    }
}

TEST(PartitionFunctionTest, ASymmetricGridUsesTheFunctionToo) {
    const Geometry water = Molecules()[2];
    excgrid::GridParams params;
    params.symmetry.operations = {{1, 0, 0, 0, 1, 0, 0, 0, 1},
                                  {-1, 0, 0, 0, -1, 0, 0, 0, 1},
                                  {-1, 0, 0, 0, 1, 0, 0, 0, 1},
                                  {1, 0, 0, 0, -1, 0, 0, 0, 1}};
    const auto expected = excgrid::BlockGrid::Create(water, params);
    params.partitionFunction = KernelPartition;
    const auto grid = excgrid::BlockGrid::Create(water, params);
    ASSERT_TRUE(expected.has_value());
    ASSERT_TRUE(grid.has_value());
    ASSERT_EQ(grid->BlockCount(), expected->BlockCount());

    for (std::size_t b = 0; b < grid->BlockCount(); ++b)
    {
        EXPECT_EQ(grid->Blocks()[b].weights, expected->Blocks()[b].weights);
        EXPECT_EQ(grid->Blocks()[b].multiplicity, expected->Blocks()[b].multiplicity);
    }
}

// Every point to its nearest nucleus: Voronoi cells, as an example of an own partition.
TEST(PartitionFunctionTest, AnOwnPartitionCanBeUsed) {
    const Geometry water = Molecules()[2];
    excgrid::GridParams params;
    params.partitionFunction = [](const Geometry& geometry,
                                  PartitionKind,
                                  std::span<const std::array<double, 3>> points,
                                  std::span<const std::size_t> owners,
                                  std::span<double> weights) -> excgrid::Result<void> {
        for (std::size_t i = 0; i < points.size(); ++i)
        {
            const auto distance = [&](const excgrid::Atom& atom) {
                return std::hypot(points[i][0] - atom.position[0],
                                  points[i][1] - atom.position[1],
                                  points[i][2] - atom.position[2]);
            };
            const auto nearest = std::min_element(
                geometry.atoms.begin(), geometry.atoms.end(), [&](const auto& a, const auto& b) {
                    return distance(a) < distance(b);
                });

            if (static_cast<std::size_t>(nearest - geometry.atoms.begin()) != owners[i])
            {
                weights[i] = 0.0;
            }
        }

        return {};
    };
    const auto grid = excgrid::BlockGrid::Create(water, params);
    ASSERT_TRUE(grid.has_value());

    // The integral of exp(-r^2) around the oxygen atom is pi^(3/2).
    double integral = 0.0;

    for (const auto& block : grid->Blocks())
    {
        for (std::size_t i = 0; i < block.pointCount; ++i)
        {
            const auto& p = block.points[i];
            const double z = p[2] - 0.2217;
            integral += block.weights[i] * std::exp(-(p[0] * p[0] + p[1] * p[1] + z * z));
        }
    }

    EXPECT_NEAR(integral, 5.568327996831708, 5e-2);
}

TEST(PartitionFunctionTest, AnErrorOfTheFunctionEndsTheBuild) {
    excgrid::GridParams params;
    params.partitionFunction = [](auto&&...) -> excgrid::Result<void> {
        return std::unexpected(ErrorCode::kDeviceFailure);
    };
    const auto grid = excgrid::BlockGrid::Create(Molecules()[2], params);
    ASSERT_FALSE(grid.has_value());
    EXPECT_EQ(grid.error(), ErrorCode::kDeviceFailure);
}

TEST(PartitionFunctionTest, WrongArgumentsAreRefused) {
    const Geometry water = Molecules()[2];
    const std::vector<std::array<double, 3>> points(2);
    std::vector<std::size_t> owners{0, 1};
    std::vector<double> weights(2, 1.0);
    const auto errorOf = [&](const Geometry& geometry, PartitionKind kind) {
        return KernelPartition(geometry, kind, points, owners, weights).error();
    };
    EXPECT_EQ(errorOf(water, PartitionKind::kRadiusSumSsf), ErrorCode::kUnsupported);

    Geometry unknown = water;
    unknown.atoms[1].atomicNumber = 118;
    EXPECT_EQ(errorOf(unknown, PartitionKind::kDistanceSsf), ErrorCode::kMissingBraggSlaterRadius);

    Geometry coincident = water;
    coincident.atoms[1].position = coincident.atoms[0].position;
    EXPECT_EQ(errorOf(coincident, PartitionKind::kDistanceSsf), ErrorCode::kInvalidArgument);

    owners[1] = 3;
    EXPECT_EQ(errorOf(water, PartitionKind::kDistanceSsf), ErrorCode::kInvalidArgument);
    owners.pop_back();
    EXPECT_EQ(errorOf(water, PartitionKind::kDistanceSsf), ErrorCode::kInvalidArgument);
    EXPECT_EQ(weights, std::vector<double>(2, 1.0));
}

#if !defined(EXCGRID_TEST_HAS_CUDA_BACKEND)
TEST(PartitionFunctionTest, ABuildWithoutCudaSaysSo) {
    std::vector<double> weights;
    EXPECT_EQ(
        excgrid::cuda::ApplyPartition(Molecules()[1], PartitionKind::kDistanceSsf, {}, {}, weights)
            .error(),
        ErrorCode::kDeviceFailure);
    const auto& functional = *excgrid::FindFunctional("pbe");
    EXPECT_EQ(excgrid::cuda::EvaluateOpenShellArrays(functional, {}, {}, 0, 1),
              excgrid::xc::XcStatus::kCudaNotBuilt);
    EXPECT_EQ(excgrid::cuda::EvaluateClosedShellArrays(functional, {}, {}, 0, 1),
              excgrid::xc::XcStatus::kCudaNotBuilt);
}
#endif
