// A grid reduced by symmetry integrates like the full grid, for any point group
// and any orientation of the molecule.

#include "excgrid/grid.hpp"
#include "excgrid/grid_derivatives.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <numbers>
#include <vector>

namespace {

using Vector = std::array<double, 3>;
using Matrix = std::array<double, 9>;

Vector Apply(const Matrix& m, const Vector& v) {
    return {m[0] * v[0] + m[1] * v[1] + m[2] * v[2],
            m[3] * v[0] + m[4] * v[1] + m[5] * v[2],
            m[6] * v[0] + m[7] * v[1] + m[8] * v[2]};
}

Matrix Multiply(const Matrix& a, const Matrix& b) {
    Matrix c{};

    for (std::size_t i = 0; i < 3; ++i)
    {
        for (std::size_t j = 0; j < 3; ++j)
        {
            for (std::size_t k = 0; k < 3; ++k)
            {
                c[3 * i + j] += a[3 * i + k] * b[3 * k + j];
            }
        }
    }

    return c;
}

Matrix Transpose(const Matrix& m) {
    return {m[0], m[3], m[6], m[1], m[4], m[7], m[2], m[5], m[8]};
}

// The rotation about an axis by an angle (Rodrigues).
Matrix Rotation(Vector axis, double angle) {
    const double length = std::hypot(axis[0], axis[1], axis[2]);
    const double x = axis[0] / length;
    const double y = axis[1] / length;
    const double z = axis[2] / length;
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    const double t = 1.0 - c;

    return {t * x * x + c,
            t * x * y - s * z,
            t * x * z + s * y,
            t * x * y + s * z,
            t * y * y + c,
            t * y * z - s * x,
            t * x * z - s * y,
            t * y * z + s * x,
            t * z * z + c};
}

Matrix Mirror(const Vector& normal) {
    Matrix m = Rotation(normal, std::numbers::pi);

    for (double& element : m)
    {
        element = -element;
    }

    return m;
}

// All products of the generators.
std::vector<Matrix> Closure(const std::vector<Matrix>& generators) {
    std::vector<Matrix> group = {{1, 0, 0, 0, 1, 0, 0, 0, 1}};

    for (std::size_t i = 0; i < group.size(); ++i)
    {
        for (const Matrix& generator : generators)
        {
            const Matrix product = Multiply(generator, group[i]);
            bool known = false;

            for (const Matrix& member : group)
            {
                double gap = 0.0;

                for (std::size_t k = 0; k < 9; ++k)
                {
                    gap = std::max(gap, std::abs(member[k] - product[k]));
                }

                known = known || gap < 1e-9;
            }

            if (!known)
            {
                group.push_back(product);
            }
        }
    }

    return group;
}

struct Molecule {
    const char* name;
    std::vector<excgrid::Atom> unique; // One atom of each kind of equivalent atoms.
    std::vector<Matrix> generators;
    std::size_t order;
    double leastSaving; // The full grid has at least so many times more points.
};

const Matrix kInversion = {-1, 0, 0, 0, -1, 0, 0, 0, -1};
const Vector kX = {1, 0, 0};
const Vector kY = {0, 1, 0};
const Vector kZ = {0, 0, 1};

std::vector<Molecule> Molecules() {
    const double pi = std::numbers::pi;
    const double golden = std::numbers::phi;

    return {
        {"water C2v", {{8, {0, 0, 0.2}}, {1, {0, 1.43, -0.9}}}, {Mirror(kX), Mirror(kY)}, 4, 3.0},
        {"ammonia C3v",
         {{7, {0, 0, 0.1}}, {1, {1.77, 0, -0.6}}},
         {Rotation(kZ, 2 * pi / 3), Mirror(kY)},
         6,
         4.5},
        {"methane Td",
         {{6, {0, 0, 0}}, {1, {1.19, 1.19, 1.19}}},
         {Rotation({1, 1, 1}, 2 * pi / 3), Rotation(kZ, pi), Mirror({1, -1, 0})},
         24,
         14.0},
        {"benzene D6h",
         {{6, {2.63, 0, 0}}, {1, {4.69, 0, 0}}},
         {Rotation(kZ, pi / 3), Mirror(kY), Mirror(kZ)},
         24,
         19.0},
        {"hydrogen peroxide C2",
         {{8, {1.33, 0.2, 0.1}}, {1, {1.8, 1.6, 1.0}}},
         {Rotation(kZ, pi)},
         2,
         1.9},
        {"boric acid C3h",
         {{5, {0, 0, 0}}, {8, {2.6, 0, 0}}, {1, {3.2, 1.7, 0}}},
         {Rotation(kZ, 2 * pi / 3), Mirror(kZ)},
         6,
         4.5},
        {"staggered ethane D3d",
         {{6, {0, 0, 1.45}}, {1, {1.95, 0, 2.2}}},
         {Rotation(kZ, 2 * pi / 3), Mirror(kY), kInversion},
         12,
         9.0},
        {"icosahedral C12 Ih",
         {{6, {0, 1.5, 1.5 * golden}}},
         {Rotation({0, 1, golden}, 2 * pi / 5), Rotation({1, 1, 1}, 2 * pi / 3), kInversion},
         120,
         20.0},
    };
}

struct Case {
    excgrid::Geometry geometry;
    excgrid::GridSymmetry symmetry;
};

// The molecule turned and moved as asked, with its operations.
Case Place(const Molecule& molecule, const Matrix& turn, const Vector& shift) {
    Case placed;
    placed.symmetry.center = shift;
    const std::vector<Matrix> group = Closure(molecule.generators);

    for (const Matrix& operation : group)
    {
        placed.symmetry.operations.push_back(Multiply(turn, Multiply(operation, Transpose(turn))));
    }

    for (const excgrid::Atom& atom : molecule.unique)
    {
        std::vector<Vector> images;

        for (const Matrix& operation : group)
        {
            const Vector image = Apply(operation, atom.position);
            bool known = false;

            for (const Vector& other : images)
            {
                known = known ||
                        std::hypot(image[0] - other[0], image[1] - other[1], image[2] - other[2]) <
                            1e-9;
            }

            if (!known)
            {
                images.push_back(image);
                const Vector turned = Apply(turn, image);
                placed.geometry.atoms.push_back(
                    {atom.atomicNumber,
                     {turned[0] + shift[0], turned[1] + shift[1], turned[2] + shift[2]}});
            }
        }
    }

    return placed;
}

excgrid::GridParams Params() {
    excgrid::GridParams params;
    params.radialPoints = 30;
    params.angularPoints = 110;

    return params;
}

// A function with the symmetry of the molecule: a sum over the atoms.
double Function(const excgrid::Geometry& geometry, const Vector& r) {
    double sum = 0.0;

    for (const excgrid::Atom& atom : geometry.atoms)
    {
        const double x = r[0] - atom.position[0];
        const double y = r[1] - atom.position[1];
        const double z = r[2] - atom.position[2];
        sum += atom.atomicNumber * std::exp(-1.1 * (x * x + y * y + z * z));
    }

    return std::pow(sum, 4.0 / 3.0);
}

double Integral(const excgrid::Geometry& geometry, const excgrid::BlockGrid& grid) {
    double sum = 0.0;

    for (const excgrid::Block& block : grid.Blocks())
    {
        for (std::size_t p = 0; p < block.pointCount; ++p)
        {
            sum += block.weights[p] * Function(geometry, block.points[p]);
        }
    }

    return sum;
}

// The part of the gradient that comes from the weights.
std::vector<double> WeightGradient(const excgrid::Geometry& geometry,
                                   const excgrid::GridParams& params,
                                   const excgrid::BlockGrid& grid) {
    const auto provider = excgrid::CreateGridDerivativeProvider(geometry, params);
    EXPECT_TRUE(provider.has_value());
    std::vector<double> gradient(3 * geometry.atoms.size(), 0.0);

    for (const excgrid::Block& block : grid.Blocks())
    {
        excgrid::BlockSparseWeightDerivatives rows;
        EXPECT_EQ((*provider)->EvaluateSparseWeights(block, gradient.size(), rows),
                  excgrid::DerivativeStatus::kOk);

        for (std::size_t p = 0; p < block.pointCount; ++p)
        {
            const double value = Function(geometry, block.points[p]);

            for (std::size_t e = rows.pointOffsets[p]; e < rows.pointOffsets[p + 1]; ++e)
            {
                for (std::size_t axis = 0; axis < 3; ++axis)
                {
                    gradient[3 * rows.atomIndices[e] + axis] += value * rows.values[3 * e + axis];
                }
            }
        }
    }

    return gradient;
}

// The average of a gradient over the operations.
std::vector<double> Average(const Case& molecule, const std::vector<double>& gradient) {
    const std::vector<excgrid::Atom>& atoms = molecule.geometry.atoms;
    const Vector& center = molecule.symmetry.center;
    const double share = 1.0 / static_cast<double>(molecule.symmetry.operations.size());
    std::vector<double> average(gradient.size(), 0.0);

    for (const Matrix& operation : molecule.symmetry.operations)
    {
        for (std::size_t a = 0; a < atoms.size(); ++a)
        {
            const Vector& p = atoms[a].position;
            const Vector image =
                Apply(operation, {p[0] - center[0], p[1] - center[1], p[2] - center[2]});
            const Vector turned =
                Apply(operation, {gradient[3 * a], gradient[3 * a + 1], gradient[3 * a + 2]});

            for (std::size_t b = 0; b < atoms.size(); ++b)
            {
                const Vector& q = atoms[b].position;

                if (std::hypot(image[0] + center[0] - q[0],
                               image[1] + center[1] - q[1],
                               image[2] + center[2] - q[2]) < 1e-6)
                {
                    for (std::size_t axis = 0; axis < 3; ++axis)
                    {
                        average[3 * b + axis] += share * turned[axis];
                    }
                }
            }
        }
    }

    return average;
}

const Matrix kNoTurn = {1, 0, 0, 0, 1, 0, 0, 0, 1};

TEST(GridSymmetryTest, AlignedAbelianGroupGivesTheIntegralOfTheFullGrid) {
    for (const Molecule& molecule : {Molecules()[0], Molecules()[4]})
    {
        SCOPED_TRACE(molecule.name);
        const Case placed = Place(molecule, kNoTurn, {0.3, -0.2, 0.5});
        excgrid::GridParams params = Params();
        const auto full = excgrid::BlockGrid::Create(placed.geometry, params);
        params.symmetry = placed.symmetry;
        const auto reduced = excgrid::BlockGrid::Create(placed.geometry, params);
        ASSERT_TRUE(full.has_value());
        ASSERT_TRUE(reduced.has_value());

        const double expected = Integral(placed.geometry, *full);
        EXPECT_NEAR(Integral(placed.geometry, *reduced), expected, 1e-12 * expected);

        std::size_t represented = 0;

        for (const excgrid::Block& block : reduced->Blocks())
        {
            ASSERT_EQ(block.multiplicity.size(), block.pointCount);

            for (const std::size_t multiplicity : block.multiplicity)
            {
                represented += multiplicity;
            }
        }

        EXPECT_EQ(represented, full->TotalPointCount());
        EXPECT_EQ(reduced->BuildRecord().symmetryOperations, molecule.order);
    }
}

TEST(GridSymmetryTest, AnyGroupInAnyOrientationSavesPointsAndKeepsTheAccuracy) {
    const Matrix turn = Rotation({0.3, -0.7, 0.5}, 1.234);
    const Vector shift = {1.1, -0.4, 0.7};

    for (const Molecule& molecule : Molecules())
    {
        SCOPED_TRACE(molecule.name);
        const Case plain = Place(molecule, kNoTurn, {0, 0, 0});
        const Case turned = Place(molecule, turn, shift);
        ASSERT_EQ(turned.symmetry.operations.size(), molecule.order);

        excgrid::GridParams fine;
        fine.radialPoints = 60;
        fine.angularPoints = 434;
        const auto reference = excgrid::BlockGrid::Create(plain.geometry, fine);
        ASSERT_TRUE(reference.has_value());
        const double expected = Integral(plain.geometry, *reference);

        const auto full = excgrid::BlockGrid::Create(turned.geometry, Params());
        ASSERT_TRUE(full.has_value());

        excgrid::GridParams params = Params();
        params.symmetry = turned.symmetry;
        const auto reduced = excgrid::BlockGrid::Create(turned.geometry, params);
        ASSERT_TRUE(reduced.has_value());
        const double value = Integral(turned.geometry, *reduced);
        const double fullError = std::abs(Integral(turned.geometry, *full) - expected);
        EXPECT_LT(std::abs(value - expected), 3.0 * fullError + 2e-4 * expected);

        const double saving = static_cast<double>(full->TotalPointCount()) /
                              static_cast<double>(reduced->TotalPointCount());
        EXPECT_GT(saving, molecule.leastSaving);
    }
}

TEST(GridSymmetryTest, WeightDerivativesAveragedOverTheGroupAreThoseOfTheFullGrid) {
    const Case placed = Place(Molecules()[0], kNoTurn, {0.3, -0.2, 0.5});
    excgrid::GridParams params = Params();
    params.radialPoints = 12;
    params.angularPoints = 50;
    const auto full = excgrid::BlockGrid::Create(placed.geometry, params);
    ASSERT_TRUE(full.has_value());
    const std::vector<double> expected = WeightGradient(placed.geometry, params, *full);

    params.symmetry = placed.symmetry;
    const auto reduced = excgrid::BlockGrid::Create(placed.geometry, params);
    ASSERT_TRUE(reduced.has_value());
    const std::vector<double> averaged =
        Average(placed, WeightGradient(placed.geometry, params, *reduced));

    for (std::size_t q = 0; q < expected.size(); ++q)
    {
        EXPECT_NEAR(averaged[q], expected[q], 1e-11) << "coordinate " << q;
    }
}

TEST(GridSymmetryTest, DerivativesOfATurnedRuleAreServed) {
    const Case placed = Place(Molecules()[1], Rotation({0.3, -0.7, 0.5}, 1.234), {0.1, 0.2, 0.3});
    excgrid::GridParams params = Params();
    params.radialPoints = 10;
    params.angularPoints = 50;
    params.symmetry = placed.symmetry;
    const auto grid = excgrid::BlockGrid::Create(placed.geometry, params);
    ASSERT_TRUE(grid.has_value());
    const std::vector<double> gradient =
        Average(placed, WeightGradient(placed.geometry, params, *grid));

    // Moving all atoms together changes no weight.
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
        double sum = 0.0;

        for (std::size_t a = 0; a < placed.geometry.atoms.size(); ++a)
        {
            sum += gradient[3 * a + axis];
        }

        EXPECT_NEAR(sum, 0.0, 1e-10);
    }
}

TEST(GridSymmetryTest, OperationsThatDoNotFitAreRefused) {
    const Case placed = Place(Molecules()[0], kNoTurn, {0, 0, 0});
    excgrid::GridParams params = Params();
    const auto refused = [&] {
        const auto grid = excgrid::BlockGrid::Create(placed.geometry, params);

        return !grid && grid.error() == excgrid::ErrorCode::kInvalidArgument;
    };

    params.symmetry.operations = {kInversion}; // Without the identity it is no group.
    EXPECT_TRUE(refused());

    params.symmetry.operations = {kNoTurn, kInversion}; // Water has no inversion center.
    EXPECT_TRUE(refused());

    params.symmetry.operations = {kNoTurn, {2, 0, 0, 0, 1, 0, 0, 0, 1}}; // Not orthogonal.
    EXPECT_TRUE(refused());

    params.symmetry = placed.symmetry;
    params.symmetry.center = {0.5, 0, 0};
    EXPECT_TRUE(refused());

    params.symmetry = placed.symmetry;
    EXPECT_FALSE(refused());
}

TEST(GridSymmetryTest, ARuleOfTheCallerIsReducedOnlyByItsOwnSymmetry) {
    const Case placed = Place(Molecules()[0], kNoTurn, {0, 0, 0});
    const auto lebedev = excgrid::AngularGrid::Create(50);
    ASSERT_TRUE(lebedev.has_value());
    const excgrid::AngularGrid turned = lebedev->Rotated(Rotation({0.2, 0.3, 0.9}, 0.4));

    for (const excgrid::AngularGrid& angular : {*lebedev, turned})
    {
        std::vector<Vector> nodes(angular.Size());
        std::vector<double> weights(angular.Size());

        for (std::size_t t = 0; t < angular.Size(); ++t)
        {
            nodes[t] = angular.Point(t);
            weights[t] = angular.Weight(t);
        }

        excgrid::GridParams params = Params();
        params.symmetry = placed.symmetry;
        const auto grid = excgrid::BlockGrid::Create(placed.geometry, params, {nodes, weights});
        ASSERT_TRUE(grid.has_value());

        const bool isTurned = nodes[0] != lebedev->Point(0);
        const excgrid::AtomGridRecord& oxygen = grid->BuildRecord().atoms[0];
        EXPECT_EQ(oxygen.rawProductPoints == params.radialPoints * angular.Size(), isTurned);
        EXPECT_EQ(grid->BuildRecord().atoms[1].equivalentAtoms, 2u);
        EXPECT_EQ(grid->BuildRecord().atoms[2].equivalentAtoms, 0u);
    }
}

} // namespace
