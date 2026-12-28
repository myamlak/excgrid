// The neighbour lists and the tree of the atom partition: nothing that matters is left out,
// and the work for a point does not grow with the molecule.

#include "excgrid/grid.hpp"
#include "partition_tables.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <gtest/gtest.h>
#include <limits>
#include <random>
#include <vector>

namespace {

using excgrid::Geometry;
using excgrid::internal::AtomAt;
using excgrid::internal::BoxGroup;
using excgrid::internal::BoxTest;
using excgrid::internal::Distance;
using excgrid::internal::MakePartitionTables;
using excgrid::internal::OwnerWeight;
using excgrid::internal::PartitionTables;
using excgrid::vector::NativePack;
using excgrid::vector::ScalarPack;
using Point = std::array<double, 3>;

/// A zigzag chain of carbon atoms with two hydrogen atoms each.
Geometry Chain(int units) {
    Geometry geometry;

    for (int i = 0; i < units; ++i)
    {
        const double side = i % 2 == 0 ? -1.0 : 1.0;
        geometry.atoms.push_back({6, {2.4 * i, 0.0, 0.82 * side}});
        geometry.atoms.push_back({1, {2.4 * i, 1.68, 2.02 * side}});
        geometry.atoms.push_back({1, {2.4 * i, -1.68, 2.02 * side}});
    }

    return geometry;
}

/// Atoms of six elements near the places of a cubic lattice.
Geometry Cluster(int side) {
    constexpr std::array<int, 6> kElements{1, 6, 8, 11, 17, 53};
    Geometry geometry;
    std::mt19937 random(7);
    std::uniform_real_distribution<double> shift(-0.7, 0.7);

    for (int i = 0; i < side * side * side; ++i)
    {
        const Point place{4.0 * (i % side), 4.0 * (i / side % side), 4.0 * (i / side / side)};
        geometry.atoms.push_back(
            {kElements[random() % kElements.size()],
             {place[0] + shift(random), place[1] + shift(random), place[2] + shift(random)}});
    }

    return geometry;
}

/// Points around random atoms, at distances from 0.01 to 60 bohr.
std::vector<Point> Points(const Geometry& geometry, int count) {
    std::mt19937 random(11);
    std::uniform_real_distribution<double> unit(-1.0, 1.0);
    std::vector<Point> points;

    for (int i = 0; i < count; ++i)
    {
        const auto& center = geometry.atoms[random() % geometry.atoms.size()].position;
        const double radius = std::pow(10.0, -0.1 + 1.9 * unit(random));
        const Point direction{unit(random), unit(random), unit(random)};
        const double length = std::hypot(direction[0], direction[1], direction[2]);
        points.push_back({center[0] + radius * direction[0] / length,
                          center[1] + radius * direction[1] / length,
                          center[2] + radius * direction[2] / length});
    }

    return points;
}

/// One factor, from the definition.
double Factor(const PartitionTables& tables, const Point& point, std::size_t a, std::size_t b) {
    const auto& own = tables.atoms[a];
    const auto& other = tables.atoms[b];
    const double mu =
        (Distance(point.data(), own.position) - Distance(point.data(), other.position)) /
        Distance(own.position, other.position);
    const double nu = mu + tables.shift[own.kind * tables.kinds + other.kind] * (1.0 - mu * mu);
    const double t = std::clamp(nu / 0.64, -1.0, 1.0);
    return std::pow(1.0 - t, 4) * (16.0 + 29.0 * t + 20.0 * t * t + 5.0 * t * t * t) / 32.0;
}

/// All cells, from the definition.
std::vector<double> Cells(const PartitionTables& tables, const Point& point) {
    std::vector<double> cells(tables.atoms.size(), 1.0);

    for (std::size_t a = 0; a < cells.size(); ++a)
    {
        for (std::size_t b = 0; b < cells.size() && cells[a] != 0.0; ++b)
        {
            cells[a] *= a == b ? 1.0 : Factor(tables, point, a, b);
        }
    }

    return cells;
}

} // namespace

TEST(PartitionWeightTest, SharesAreThoseOfTheDefinitionInLargeMolecules) {
    for (const Geometry& geometry : {Chain(100), Cluster(7)})
    {
        const auto tables = MakePartitionTables(geometry);
        ASSERT_TRUE(tables.has_value());
        const auto molecule = tables->View();
        std::size_t shared = 0;

        for (const Point& point : Points(geometry, 150))
        {
            const std::vector<double> cells = Cells(*tables, point);
            double total = 0.0;

            for (const double cell : cells)
            {
                total += cell;
            }

            double sum = 0.0;

            for (std::size_t a = 0; a < cells.size(); ++a)
            {
                const double share = OwnerWeight<NativePack>(molecule, point.data(), a, 0.0);
                ASSERT_NEAR(share, cells[a] / total, 1e-12 * cells[a] / total + 1e-17) << a;
                ASSERT_EQ(share, OwnerWeight<ScalarPack>(molecule, point.data(), a, 0.0)) << a;
                sum += share;
                shared += share > 0.0 && share < 1.0 ? 1U : 0U;
            }

            EXPECT_NEAR(sum, 1.0, 1e-14);
        }

        EXPECT_GT(shared, 300u);
    }
}

TEST(PartitionWeightTest, ANegligibleShareMayBecomeZeroAndNoOtherChanges) {
    const Geometry geometry = Cluster(5);
    const auto tables = MakePartitionTables(geometry);
    ASSERT_TRUE(tables.has_value());
    std::size_t dropped = 0;

    for (const Point& point : Points(geometry, 100))
    {
        for (std::size_t a = 0; a < geometry.atoms.size(); ++a)
        {
            const double exact = OwnerWeight<NativePack>(tables->View(), point.data(), a, 0.0);
            const double share = OwnerWeight<NativePack>(tables->View(), point.data(), a, 1e-6);

            if (share != exact)
            {
                EXPECT_EQ(share, 0.0);
                EXPECT_LT(exact, 1e-6);
                ++dropped;
            }
        }
    }

    EXPECT_GT(dropped, 0u);
}

TEST(PartitionWeightTest, TheListsHoldTheNearestNeighbours) {
    const Geometry geometry = Cluster(5);
    const auto tables = MakePartitionTables(geometry);
    ASSERT_TRUE(tables.has_value());
    const std::size_t length = tables->groupsPerAtom * excgrid::internal::kGroupSize;

    for (std::size_t a = 0; a < geometry.atoms.size(); ++a)
    {
        std::vector<double> distances;

        for (std::size_t b = 0; b < geometry.atoms.size(); ++b)
        {
            if (a != b)
            {
                distances.push_back(Distance(tables->atoms[a].position, tables->atoms[b].position));
            }
        }

        std::sort(distances.begin(), distances.end());
        EXPECT_EQ(tables->atoms[a].neighbourDistance, distances.front());
        EXPECT_EQ(tables->atoms[a].listEnd, distances[length]);

        for (std::size_t i = 0; i < length; ++i)
        {
            const auto& group = tables->lists[(a * length + i) / excgrid::internal::kGroupSize];
            const auto& other = tables->atoms[group.atom[i % excgrid::internal::kGroupSize]];
            EXPECT_EQ(Distance(tables->atoms[a].position, other.position), distances[i]);
        }
    }
}

TEST(PartitionWeightTest, TheTreeHoldsEveryAtomOnce) {
    for (const int side : {1, 2, 3, 5, 9})
    {
        const Geometry geometry = Cluster(side);
        const auto tables = MakePartitionTables(geometry);
        ASSERT_TRUE(tables.has_value());
        std::vector<int> visits(geometry.atoms.size(), 0);
        EXPECT_TRUE(excgrid::internal::WalkBoxes(
            tables->boxes.data(),
            [](const BoxGroup&) { return ~0U; },
            [&](std::uint32_t a) {
                ++visits[a];
                return true;
            }));
        EXPECT_EQ(visits, std::vector<int>(visits.size(), 1));
    }
}

TEST(PartitionWeightTest, TheTestOfABoxMissesNoAtom) {
    const Geometry geometry = Cluster(6);
    const auto tables = MakePartitionTables(geometry);
    ASSERT_TRUE(tables.has_value());
    const auto molecule = tables->View();
    std::vector<Point> points = Points(geometry, 100);
    // At an atom the test divides by zero.
    points.push_back(geometry.atoms[17].position);
    std::size_t visited = 0;
    std::size_t needed = 0;

    for (const Point& point : points)
    {
        for (std::size_t a = 0; a < geometry.atoms.size(); a += 7)
        {
            const double* const own = tables->atoms[a].position;

            for (const double slope : {0.0, 0.64, 0.81})
            {
                const double distance = Distance(point.data(), own) + (slope == 0.0 ? 1.0 : 0.0);
                const auto check = [&](const auto& test) {
                    std::vector<bool> found(geometry.atoms.size(), false);
                    excgrid::internal::WalkBoxes(tables->boxes.data(), test, [&](std::uint32_t b) {
                        found[b] = true;
                        ++visited;
                        return true;
                    });

                    for (std::size_t b = 0; b < found.size(); ++b)
                    {
                        const double* const other = tables->atoms[b].position;

                        if (Distance(point.data(), other) < distance + slope * Distance(own, other))
                        {
                            EXPECT_TRUE(found[b]);
                            ++needed;
                        }
                    }
                };
                check(BoxTest<NativePack>(molecule, point.data(), own, distance, slope));
                check(BoxTest<ScalarPack>(molecule, point.data(), own, distance, slope));
            }
        }
    }

    // A test that chooses everything would pass as well.
    EXPECT_LT(static_cast<double>(visited), 1.02 * static_cast<double>(needed));
}

TEST(PartitionWeightTest, TheDerivativesSeeEveryCellAndEveryFactor) {
    for (const Geometry& geometry : {Chain(40), Cluster(5)})
    {
        const auto tables = MakePartitionTables(geometry);
        ASSERT_TRUE(tables.has_value());
        std::vector<std::uint32_t> live;
        std::vector<std::uint32_t> others;

        for (const Point& point : Points(geometry, 100))
        {
            const std::vector<double> cells = Cells(*tables, point);
            LiveCells(*tables, point, live);
            EXPECT_TRUE(std::is_sorted(live.begin(), live.end()));

            for (std::size_t a = 0; a < cells.size(); ++a)
            {
                const bool found =
                    std::binary_search(live.begin(), live.end(), static_cast<std::uint32_t>(a));

                if (cells[a] > 1.0001e-60)
                {
                    EXPECT_TRUE(found) << a << " " << cells[a];
                }

                if (cells[a] == 0.0)
                {
                    EXPECT_FALSE(found) << a;
                }
            }

            for (const std::uint32_t a : live)
            {
                CellAtoms(*tables, point, a, others);
                EXPECT_TRUE(std::is_sorted(others.begin(), others.end()));

                for (std::size_t b = 0; b < cells.size(); ++b)
                {
                    if (b != a && Factor(*tables, point, a, b) != 1.0)
                    {
                        EXPECT_TRUE(std::binary_search(
                            others.begin(), others.end(), static_cast<std::uint32_t>(b)));
                    }
                }
            }
        }
    }
}

// Counts instead of times, so that the test does not depend on the computer.
TEST(PartitionWeightTest, TheWorkForAPointDoesNotGrowWithTheMolecule) {
    const auto work = [](int units) {
        const Geometry geometry = Chain(units);
        const auto tables = MakePartitionTables(geometry);
        std::vector<std::uint32_t> live;
        std::vector<std::uint32_t> others;
        std::size_t factors = 0;
        const auto& middle = geometry.atoms[3 * (static_cast<std::size_t>(units) / 2)].position;

        for (int i = 0; i < 50; ++i)
        {
            const double angle = 0.7 * i;
            const Point point{middle[0] + 0.1 * i * std::cos(angle),
                              middle[1] + 0.1 * i * std::sin(angle),
                              middle[2] + 0.05 * i};
            LiveCells(*tables, point, live);

            for (const std::uint32_t a : live)
            {
                CellAtoms(*tables, point, a, others);
                factors += others.size();
            }
        }

        return factors;
    };
    const std::size_t factors = work(100);
    EXPECT_GT(factors, 1000u);
    // Coordinate rounding at a boundary can change a couple of factors between two sizes.
    EXPECT_NEAR(static_cast<double>(work(1000)), static_cast<double>(factors), 16.0);
}

TEST(PartitionWeightTest, FindsWhetherAnAtomIsNear) {
    const Geometry geometry = Cluster(4);
    const auto tables = MakePartitionTables(geometry);
    ASSERT_TRUE(tables.has_value());

    for (const Point& point : Points(geometry, 200))
    {
        double nearest = std::numeric_limits<double>::infinity();

        for (const auto& atom : tables->atoms)
        {
            nearest = std::min(nearest, Distance(point.data(), atom.position));
        }

        EXPECT_TRUE(HasAtomWithin(*tables, point, 1.0001 * nearest));
        EXPECT_FALSE(HasAtomWithin(*tables, point, nearest));
        const AtomAt found = excgrid::internal::NearestAtom<NativePack>(
            tables->View(), point.data(), {std::numeric_limits<double>::infinity(), 0});
        EXPECT_EQ(found.distance, nearest);
    }
}

TEST(PartitionWeightTest, RefusesWhatItCannotUse) {
    Geometry geometry = Chain(3);
    geometry.atoms[4].position = geometry.atoms[0].position;
    EXPECT_EQ(MakePartitionTables(geometry).error(), excgrid::ErrorCode::kInvalidArgument);
    geometry = Chain(3);
    geometry.atoms[4].atomicNumber = 118;
    EXPECT_EQ(MakePartitionTables(geometry).error(), excgrid::ErrorCode::kMissingBraggSlaterRadius);
}

TEST(FarthestPointTest, OnlyPointsFarFromEveryNucleusAreDropped) {
    const Geometry geometry = Chain(12);
    excgrid::GridParams params;
    params.radialPoints = 40;
    params.angularPoints = 26;
    params.farthestPoint = std::numeric_limits<double>::infinity();
    const auto all = excgrid::BlockGrid::Create(geometry, params);
    params.farthestPoint = 10.0;
    const auto within = excgrid::BlockGrid::Create(geometry, params);
    params.partition = excgrid::PartitionKind::kRadiusSumSsf;
    const auto earlier = excgrid::BlockGrid::Create(geometry, params);
    ASSERT_TRUE(all.has_value());
    ASSERT_TRUE(within.has_value());
    ASSERT_TRUE(earlier.has_value());

    const auto points = [&](const excgrid::BlockGrid& grid, double limit) {
        std::vector<std::array<double, 4>> found;

        for (const auto& block : grid.Blocks())
        {
            for (std::size_t i = 0; i < block.pointCount; ++i)
            {
                const Point& p = block.points[i];
                const bool inside = std::any_of(
                    geometry.atoms.begin(), geometry.atoms.end(), [&](const excgrid::Atom& atom) {
                        return Distance(p.data(), atom.position.data()) < limit;
                    });

                if (inside)
                {
                    found.push_back({p[0], p[1], p[2], block.weights[i]});
                }
            }
        }

        std::sort(found.begin(), found.end());
        return found;
    };
    EXPECT_EQ(within->BuildRecord().farthestPoint, 10.0);
    EXPECT_EQ(earlier->BuildRecord().farthestPoint, std::numeric_limits<double>::infinity());
    EXPECT_LT(within->TotalPointCount(), all->TotalPointCount());
    EXPECT_EQ(points(*within, 1e300), points(*all, 10.0));
    EXPECT_LT(points(*earlier, 10.0).size(), earlier->TotalPointCount());
}

TEST(FarthestPointTest, TheDefaultLeavesTheIntegralOfADiffuseFunctionUnchanged) {
    const Geometry geometry{{{8, {0.0, 0.0, 0.2}}, {1, {0.0, 1.4, -0.9}}, {1, {0.0, -1.4, -0.9}}}};
    excgrid::GridParams params;
    const auto integral = [&] {
        double sum = 0.0;
        const auto grid = excgrid::BlockGrid::Create(geometry, params);

        for (const auto& block : grid->Blocks())
        {
            for (std::size_t i = 0; i < block.pointCount; ++i)
            {
                const Point& p = block.points[i];
                sum +=
                    block.weights[i] * std::exp(-0.02 * (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]));
            }
        }

        return sum;
    };
    const double within = integral();
    params.farthestPoint = std::numeric_limits<double>::infinity();
    EXPECT_NEAR(within, integral(), 1e-13 * within);
}

TEST(FarthestPointTest, RefusesADistanceThatIsNotPositive) {
    for (const double distance : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN()})
    {
        excgrid::GridParams params;
        params.farthestPoint = distance;
        EXPECT_EQ(excgrid::BlockGrid::Create(Chain(1), params).error(),
                  excgrid::ErrorCode::kInvalidArgument);
    }
}

// The blocks are made point by point: the next one is the nearest to the center of the block
// among the next 512 points of the list.
TEST(BlockAssemblyTest, EveryPointIsTheNearestCandidate) {
    const Geometry geometry = Chain(2);
    excgrid::GridParams params;
    params.radialPoints = 20;
    params.angularPoints = 38;
    params.blockTarget = 100;
    std::vector<Point> list;
    params.partitionFunction = [&](const Geometry&,
                                   excgrid::PartitionKind,
                                   std::span<const Point> points,
                                   std::span<const std::size_t>,
                                   std::span<double> weights) -> excgrid::Result<void> {
        list.assign(points.begin(), points.end());
        std::fill(weights.begin(), weights.end(), 1.0);
        return {};
    };
    const auto grid = excgrid::BlockGrid::Create(geometry, params);
    ASSERT_TRUE(grid.has_value());
    ASSERT_EQ(grid->TotalPointCount(), list.size());

    std::vector<bool> taken(list.size(), false);
    std::size_t cursor = 0;

    for (const auto& block : grid->Blocks())
    {
        std::size_t seed = cursor;

        while (taken[seed])
        {
            seed = (seed + 1) % list.size();
        }

        ASSERT_EQ(block.points.front(), list[seed]);
        taken[seed] = true;
        Point center = list[seed];

        for (std::size_t i = 1; i <= block.pointCount; ++i)
        {
            std::size_t best = list.size();
            double least = std::numeric_limits<double>::infinity();

            for (int probe = 0; probe < 512 && i < params.blockTarget; ++probe)
            {
                cursor = (cursor + 1) % list.size();
                const double dx = list[cursor][0] - center[0];
                const double dy = list[cursor][1] - center[1];
                const double dz = list[cursor][2] - center[2];
                const double square = dx * dx + dy * dy + dz * dz;

                if (!taken[cursor] && square < least)
                {
                    least = square;
                    best = cursor;
                }
            }

            if (i == block.pointCount)
            {
                // The block ended because it is full or because no candidate was left.
                break;
            }

            ASSERT_LT(best, list.size());
            ASSERT_EQ(block.points[i], list[best]);
            taken[best] = true;

            for (std::size_t k = 0; k < 3; ++k)
            {
                center[k] = (center[k] * static_cast<double>(i) + list[best][k]) /
                            (static_cast<double>(i) + 1.0);
            }
        }
    }
}
