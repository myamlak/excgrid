// The grid's derivatives with respect to nuclear position.

#include "grid_derivs.hpp"

#include "bragg_slater.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace excgrid::derivs {

namespace {

// The SSF switch window a; must match the build's own kSwitchWindow in block_grid.cpp.
constexpr double kSwitchWindow = 0.64;

// The block-frame accumulator slots the cell walk fills: (0, 0) sums every live
// cell, (1, 1) the owner's own; block entries, never raw buffer offsets.
constexpr std::size_t kSecondSumRow = 0;
constexpr std::size_t kSecondSumColumn = 0;
constexpr std::size_t kSecondOwnRow = 1;
constexpr std::size_t kSecondOwnColumn = 1;

// The two smallest upper bounds: the smallest over the other atoms answers every
// cell at once, and a lone atom's cell is always live.
struct CellBounds {
    double smallest = 0.0; ///< The smallest upper bound.
    double secondSmallest = 0.0; ///< The next one up, infinite for one atom.
    std::size_t carrier = 0; ///< The atom the smallest belongs to.
};

CellBounds TwoSmallest(const std::vector<double>& hi) noexcept {
    CellBounds out;
    out.smallest = std::numeric_limits<double>::infinity();
    out.secondSmallest = std::numeric_limits<double>::infinity();

    for (std::size_t a = 0; a < hi.size(); ++a)
    {
        if (hi[a] < out.smallest)
        {
            out.secondSmallest = out.smallest;
            out.smallest = hi[a];
            out.carrier = a;
        } else if (hi[a] < out.secondSmallest)
        {
            out.secondSmallest = hi[a];
        }
    }

    return out;
}

// Appends one atom's Cartesian first derivatives to the sorted sparse point
// output, skipping an exactly zero triple so the CSR rows carry support only.
void AppendSparseFirst(std::size_t atom,
                       const std::array<double, 3>& values,
                       PointWeightDerivatives& out) {
    if (values[0] == 0.0 && values[1] == 0.0 && values[2] == 0.0)
    {
        return;
    }

    const auto position = std::lower_bound(out.firstAtoms.begin(), out.firstAtoms.end(), atom);
    const std::size_t index = static_cast<std::size_t>(position - out.firstAtoms.begin());
    out.firstAtoms.insert(position, atom);
    out.firstValues.insert(out.firstValues.begin() + static_cast<std::ptrdiff_t>(3U * index),
                           values.begin(), values.end());
}

} // namespace

SwitchValue SsfSwitch(double mu) noexcept {
    if (mu >= kSwitchWindow)
    {
        return {0.0, 0.0, 0.0};
    }

    if (mu <= -kSwitchWindow)
    {
        return {1.0, 0.0, 0.0};
    }

    // z(t) = t (35 - t^2 (35 - t^2 (21 - 5 t^2))) / 16, z'(t) = 35 (1 - t^2)^3 / 16,
    // z''(t) = -105 t (1 - t^2)^2 / 8; both vanish at |t| = 1, so the joins are C^2.
    const double t = mu / kSwitchWindow;
    const double t2 = t * t;
    const double z = t * (35.0 - t2 * (35.0 - t2 * (21.0 - 5.0 * t2))) / 16.0;
    const double window = 1.0 - t2;
    const double dz = 35.0 * window * window * window / 16.0;
    const double ddz = -105.0 * t * window * window / 8.0;
    const double inverseWindow = 1.0 / kSwitchWindow;
    SwitchValue out;
    out.value = 0.5 * (1.0 - z);
    out.first = -0.5 * dz * inverseWindow;
    out.second = -0.5 * ddz * inverseWindow * inverseWindow;

    return out;
}

namespace {

// The switch of the distance partition with its derivatives; the value is computed as in
// internal::PairSwitch, so that it agrees with the grid where it is small.
SwitchValue PairSwitchDerivatives(double nu) noexcept {
    SwitchValue out = SsfSwitch(nu);
    out.value = internal::PairSwitch(vector::ScalarPack(nu), vector::ScalarPack(0.0)).value;
    return out;
}

} // namespace

std::optional<double> BraggSlaterRadius(int atomicNumber) noexcept {
    return internal::BraggSlaterRadius(atomicNumber);
}

std::size_t DerivativeScratch::DoubleCount() const noexcept {
    // capacity(), not size(): this answers how much memory the pass holds.
    return radius.capacity() + distance.capacity() + lo.capacity() + hi.capacity() + u.capacity() +
           sumFirst.capacity() + ownFirst.capacity() + gradient.capacity() + chain.capacity() +
           member.capacity() + active.capacity() + mark.capacity() + switchValue.capacity() +
           switchFirst.capacity() + switchSecond.capacity() + prefix.capacity() + suffix.capacity() +
           sqrtRadius.capacity() + nucSumFirst.capacity() + nucOwnFirst.capacity() +
           factorGradient.capacity() + ownSecond.capacity();
}

std::size_t DerivativeScratch::PerPointDoubles(std::size_t atomCount,
                                               PartitionKind partition,
                                               DerivativeOrder order) noexcept {
    // Thirteen N-sized slots, the 3N unit vector and 3N chain, two N + 1 products: 21 N + 2.
    const std::size_t base = 21 * atomCount + 2;

    if (partition != PartitionKind::kDistanceSsf)
    {
        return base;
    }

    // sqrtRadius N, two 3N nuclear gradients, 9N factor gradients: 16 N more.
    const std::size_t distanceBase = base + 16 * atomCount;

    if (order != DerivativeOrder::kSecond)
    {
        return distanceBase;
    }

    return distanceBase + 9 * atomCount * atomCount;
}

Result<DerivativeScratch> MakeDerivativeScratch(const Geometry& geometry,
                                                DerivativeOrder order,
                                                PartitionKind partition) {
    if (partition != PartitionKind::kRadiusSumSsf &&
        partition != PartitionKind::kDistanceSsf)
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    DerivativeScratch scratch;
    const std::size_t atomCount = geometry.atoms.size();
    scratch.atomCount = atomCount;
    scratch.order = order;
    scratch.partition = partition;
    scratch.radius.reserve(atomCount);

    for (const Atom& atom : geometry.atoms)
    {
        const std::optional<double> radius = BraggSlaterRadius(atom.atomicNumber);

        if (!radius)
        {
            return std::unexpected(ErrorCode::kMissingBraggSlaterRadius);
        }

        scratch.radius.push_back(*radius);
    }

    scratch.distance.assign(atomCount, 0.0);
    scratch.lo.assign(atomCount, 0.0);
    scratch.hi.assign(atomCount, 0.0);
    scratch.u.assign(3 * atomCount, 0.0);
    scratch.sumFirst.assign(atomCount, 0.0);
    scratch.ownFirst.assign(atomCount, 0.0);
    scratch.gradient.assign(atomCount, 0.0);
    scratch.chain.assign(3 * atomCount, 0.0);
    scratch.member.assign(atomCount, 0);
    scratch.mark.assign(atomCount, 0u);
    scratch.switchValue.assign(atomCount, 0.0);
    scratch.switchFirst.assign(atomCount, 0.0);
    scratch.switchSecond.assign(atomCount, 0.0);
    scratch.prefix.assign(atomCount + 1, 0.0);
    scratch.suffix.assign(atomCount + 1, 0.0);
    scratch.active.reserve(atomCount);

    if (partition == PartitionKind::kDistanceSsf)
    {
        scratch.sqrtRadius.resize(atomCount);

        for (std::size_t a = 0; a < atomCount; ++a)
        {
            scratch.sqrtRadius[a] = std::sqrt(scratch.radius[a]);
        }

        Result<internal::PartitionTables> tables = internal::MakePartitionTables(geometry);

        if (!tables)
        {
            return std::unexpected(tables.error());
        }

        scratch.tables = std::move(*tables);
        scratch.nucSumFirst.assign(3 * atomCount, 0.0);
        scratch.nucOwnFirst.assign(3 * atomCount, 0.0);
        scratch.factorGradient.assign(9 * atomCount, 0.0);

        if (order == DerivativeOrder::kSecond)
        {
            const std::size_t width = 3 * atomCount;
            scratch.ownSecond.assign(width * width, 0.0);
        }
    }

    return scratch;
}

Result<GridBasis> MakeGridBasis(const GridParams& params) {
    auto radial = RadialGrid::Create(params.radialPoints, params.alpha, params.radialExponent);

    if (!radial)
    {
        return std::unexpected(radial.error());
    }

    auto angular = AngularGrid::Create(params.angularPoints);

    if (!angular)
    {
        return std::unexpected(angular.error());
    }

    return GridBasis{std::move(*radial), std::move(*angular)};
}

std::array<double, 3> PointPosition(const Geometry& geometry,
                                    const RadialGrid& radial,
                                    const AngularGrid& angular,
                                    const PointId& id) {
    const std::array<double, 3>& center = geometry.atoms[id.atom].position;
    const double radius = radial.Points()[id.radial];
    const std::array<double, 3> node = angular.Point(id.angular);

    return {center[0] + radius * node[0],
            center[1] + radius * node[1],
            center[2] + radius * node[2]};
}

std::array<double, 3> PointPosition(const Geometry& geometry,
                                    const GridBasis& basis,
                                    const PointId& id) {
    return PointPosition(geometry, basis.radial, basis.angular, id);
}

double PointQuadrature(const RadialGrid& radial,
                       const AngularGrid& angular,
                       const PointId& id) {
    const double radius = radial.Points()[id.radial];

    return radial.Weights()[id.radial] * radius * radius * angular.Weight(id.angular);
}

double PointQuadrature(const GridBasis& basis, const PointId& id) {
    return PointQuadrature(basis.radial, basis.angular, id);
}

void EvaluatePointCoordinates(std::size_t owner,
                              std::size_t atomCount,
                              DerivativeOrder order,
                              PointCoordinateDerivatives& out) {
    const std::size_t width = 3 * atomCount;
    out.first.assign(3 * width, 0.0);

    // The owner's own block is the identity; every other block is zero.
    for (std::size_t k = 0; k < 3; ++k)
    {
        out.first[k * width + 3 * owner + k] = 1.0;
    }

    if (order == DerivativeOrder::kSecond)
    {
        out.second.assign(width * width, 0.0);
    } else
    {
        out.second.clear();
    }
}

void EvaluatePointWeight(const Geometry& geometry,
                         const RadialGrid& radial,
                         const AngularGrid& angular,
                         const PointId& id,
                         DerivativeScratch& scratch,
                         PointWeightDerivatives& out) {
    EvaluatePartitionWeight(geometry, PointPosition(geometry, radial, angular, id), id.atom,
                            scratch, out);

    // q is constant in the geometry: it scales the value and every derivative alike.
    const double quadrature = PointQuadrature(radial, angular, id);
    out.value *= quadrature;

    for (double& entry : out.first)
    {
        entry *= quadrature;
    }

    if (scratch.order != DerivativeOrder::kSecond)
    {
        return;
    }

    const std::size_t width = 3 * geometry.atoms.size();

    for (const std::size_t b : out.dirty)
    {
        for (const std::size_t c : out.dirty)
        {
            for (std::size_t l = 0; l < 3; ++l)
            {
                for (std::size_t m = 0; m < 3; ++m)
                {
                    out.second[(3 * b + l) * width + 3 * c + m] *= quadrature;
                }
            }
        }
    }
}

void EvaluatePointWeight(const Geometry& geometry,
                         const GridBasis& basis,
                         const PointId& id,
                         DerivativeScratch& scratch,
                         PointWeightDerivatives& out) {
    EvaluatePointWeight(geometry, basis.radial, basis.angular, id, scratch, out);
}

void EvaluatePointWeightSparse(const Geometry& geometry,
                               const RadialGrid& radial,
                               const AngularGrid& angular,
                               const PointId& id,
                               DerivativeScratch& scratch,
                               PointWeightDerivatives& out) {
    const DerivativeOrder savedOrder = scratch.order;
    scratch.order = DerivativeOrder::kFirst;
    EvaluatePartitionWeight(geometry, PointPosition(geometry, radial, angular, id), id.atom,
                            scratch, out, true);
    scratch.order = savedOrder;

    const double quadrature = PointQuadrature(radial, angular, id);
    out.value *= quadrature;

    for (double& entry : out.firstValues)
    {
        entry *= quadrature;
    }

    out.first.clear();
    out.second.clear();
    out.dirty.clear();
}

namespace {

// Sets the blocks of all pairs of the atoms to zero in a width x width matrix.
void ClearBlocks(std::vector<double>& matrix,
                 const std::vector<std::size_t>& atoms,
                 std::size_t width) {
    for (const std::size_t b : atoms)
    {
        for (std::size_t row = 3 * b; row < 3 * b + 3; ++row)
        {
            for (const std::size_t c : atoms)
            {
                std::fill_n(
                    matrix.begin() + static_cast<std::ptrdiff_t>(row * width + 3 * c), 3, 0.0);
            }
        }
    }
}

// The distance-partition weight and its first two derivatives with respect to
// the nuclear coordinates, with the point attached to `owner`.  Each ordered
// switch depends on r_c, r_d and the internuclear distance R_cd; its local
// derivatives are accumulated in a three-slot frame (owner, c, d), then mapped
// to the nuclear coordinates (duplicate slots sum, which handles c == owner
// and d == owner without special forms).
void EvaluatePartitionWeightDistance(const Geometry& geometry,
                                     const std::array<double, 3>& point,
                                     std::size_t owner,
                                     DerivativeScratch& scratch,
                                     PointWeightDerivatives& out,
                                     bool sparseFirst) {
    const std::size_t atomCount = geometry.atoms.size();
    const std::size_t width = 3 * atomCount;
    const bool secondOrder = scratch.order == DerivativeOrder::kSecond;

    std::vector<double>& distance = scratch.distance;
    std::vector<double>& u = scratch.u;

    if (secondOrder)
    {
        // Only the blocks that the point before left set.
        if (out.second.size() != width * width)
        {
            out.second.assign(width * width, 0.0);
        } else
        {
            ClearBlocks(out.second, out.dirty, width);
        }

        out.dirty.clear();
    } else
    {
        out.second.clear();
    }

    std::vector<double>& sumGrad = scratch.nucSumFirst;
    std::vector<double>& ownGrad = scratch.nucOwnFirst;

    if (++scratch.generation == 0u)
    {
        std::fill(scratch.mark.begin(), scratch.mark.end(), 0u);
        scratch.generation = 1u;
    }

    std::vector<std::size_t>& active = scratch.active;
    std::vector<unsigned>& mark = scratch.mark;
    std::vector<std::size_t>& member = scratch.member;
    std::vector<double>& switchValue = scratch.switchValue;
    std::vector<double>& switchFirst = scratch.switchFirst;
    std::vector<double>& switchSecond = scratch.switchSecond;
    std::vector<double>& prefix = scratch.prefix;
    std::vector<double>& suffix = scratch.suffix;
    std::vector<double>& factorGradient = scratch.factorGradient;
    std::vector<double>& ownSecond = scratch.ownSecond;
    const std::vector<double>& radius = scratch.radius;
    const std::vector<double>& sqrtRadius = scratch.sqrtRadius;

    active.clear();

    const auto clearRow = [&](std::size_t a) {
        std::fill_n(sumGrad.begin() + static_cast<std::ptrdiff_t>(3 * a), 3, 0.0);
        std::fill_n(ownGrad.begin() + static_cast<std::ptrdiff_t>(3 * a), 3, 0.0);
    };
    const auto direction = [&](std::size_t a) {
        const std::array<double, 3>& center = geometry.atoms[a].position;
        const double dx = point[0] - center[0];
        const double dy = point[1] - center[1];
        const double dz = point[2] - center[2];
        const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
        const double inverse = r > 0.0 ? 1.0 / r : 0.0;
        distance[a] = r;
        u[3 * a] = dx * inverse;
        u[3 * a + 1] = dy * inverse;
        u[3 * a + 2] = dz * inverse;
    };
    const auto addActive = [&](std::size_t a) {
        if (mark[a] != scratch.generation)
        {
            mark[a] = scratch.generation;
            active.push_back(a);

            if (a != owner)
            {
                clearRow(a);
            }
        }
    };
    // The rows of the owner receive a part of every factor.
    clearRow(owner);

    double sumValue = 0.0;
    double ownValue = 0.0;

    internal::LiveCells(scratch.tables, point, scratch.cells);

    for (const std::size_t c : scratch.cells)
    {
        std::size_t memberCount = 0;
        bool dead = false;
        direction(c);
        internal::CellAtoms(scratch.tables, point, c, scratch.others);

        for (const std::size_t d : scratch.others)
        {
            direction(d);
            const std::array<double, 3>& cc = geometry.atoms[c].position;
            const std::array<double, 3>& cd = geometry.atoms[d].position;
            const double dx = cc[0] - cd[0];
            const double dy = cc[1] - cd[1];
            const double dz = cc[2] - cd[2];
            const double pairDistance = std::sqrt(dx * dx + dy * dy + dz * dz);
            const double mu =
                pairDistance > 0.0 ? (distance[c] - distance[d]) * (1.0 / pairDistance) : 0.0;
            const double denominator = 4.0 * sqrtRadius[c] * sqrtRadius[d];
            const double k = denominator > 0.0
                                  ? std::clamp((radius[d] - radius[c]) / denominator, -0.5, 0.5)
                                  : 0.0;
            const double nu = mu + k * (1.0 - mu * mu);
            const SwitchValue step = PairSwitchDerivatives(nu);

            if (step.value == 0.0 && step.first == 0.0 && step.second == 0.0)
            {
                dead = true;
                break;
            }

            if (step.value == 1.0 && step.first == 0.0 && step.second == 0.0)
            {
                continue; // the factor is exactly one with zero derivatives
            }

            member[memberCount] = d;
            switchValue[memberCount] = step.value;
            switchFirst[memberCount] = step.first;
            switchSecond[memberCount] = step.second;
            ++memberCount;
        }

        if (dead)
        {
            continue;
        }

        prefix[0] = 1.0;

        for (std::size_t i = 0; i < memberCount; ++i)
        {
            prefix[i + 1] = prefix[i] * switchValue[i];
        }

        suffix[memberCount] = 1.0;

        for (std::size_t i = memberCount; i > 0; --i)
        {
            suffix[i - 1] = suffix[i] * switchValue[i - 1];
        }

        const double cellValue = prefix[memberCount];
        const bool ownCell = c == owner;
        sumValue += cellValue;

        if (ownCell)
        {
            ownValue = cellValue;
        }

        addActive(c);

        for (std::size_t i = 0; i < memberCount; ++i)
        {
            addActive(member[i]);
        }

        if (memberCount == 0)
        {
            continue;
        }

        const auto globalIndex = [&](std::size_t local, std::size_t memberAtom) -> std::size_t {
            const std::size_t slot = local / 3;
            const std::size_t component = local % 3;
            const std::size_t atom = slot == 0 ? owner : (slot == 1 ? c : memberAtom);
            return 3 * atom + component;
        };

        for (std::size_t i = 0; i < memberCount; ++i)
        {
            const std::size_t d = member[i];
            const std::array<double, 3>& cc = geometry.atoms[c].position;
            const std::array<double, 3>& cd = geometry.atoms[d].position;
            const double dx = cc[0] - cd[0];
            const double dy = cc[1] - cd[1];
            const double dz = cc[2] - cd[2];
            const double pairDistance = std::sqrt(dx * dx + dy * dy + dz * dz);
            const double mu =
                pairDistance > 0.0 ? (distance[c] - distance[d]) * (1.0 / pairDistance) : 0.0;
            const double denominator = 4.0 * sqrtRadius[c] * sqrtRadius[d];
            const double k = denominator > 0.0
                                  ? std::clamp((radius[d] - radius[c]) / denominator, -0.5, 0.5)
                                  : 0.0;

            double A = 0.0;
            double P = 0.0;
            double A2 = 0.0;
            double B = 0.0;
            double C = 0.0;

            if (pairDistance > 0.0)
            {
                const double oneMinus = 1.0 - 2.0 * k * mu;
                const double gmu = switchFirst[i] * oneMinus;
                const double gpmu = switchSecond[i] * oneMinus * oneMinus -
                                    2.0 * k * switchFirst[i];
                const double inverse = 1.0 / pairDistance;
                const double inverseSquare = inverse * inverse;
                A = gmu * inverse;
                P = -mu * gmu * inverse;
                A2 = gpmu * inverseSquare;
                B = -(gmu + mu * gpmu) * inverseSquare;
                C = (2.0 * mu * gmu + mu * mu * gpmu) * inverseSquare;
            }

            std::array<double, 9> gC = {};
            std::array<double, 9> gM = {};
            std::array<double, 9> gR = {};
            std::array<std::array<double, 9>, 9> HC;
            std::array<std::array<double, 9>, 9> HM;
            std::array<std::array<double, 9>, 9> HR;

            if (secondOrder)
            {
                HC = {};
                HM = {};
                HR = {};
            }

            // Slot 0 is the owner atom, slot 1 is cell atom c, slot 2 is member d.
            if (c != owner)
            {
                const double* uc = u.data() + 3 * c;

                for (std::size_t p = 0; p < 3; ++p)
                {
                    gC[p] = uc[p];
                    gC[3 + p] = -uc[p];
                }

                const double rc = distance[c];

                if (secondOrder && rc > 0.0)
                {
                    const double inverse = 1.0 / rc;

                    for (std::size_t p = 0; p < 3; ++p)
                    {
                        for (std::size_t q = 0; q < 3; ++q)
                        {
                            const double block =
                                ((p == q ? 1.0 : 0.0) - uc[p] * uc[q]) * inverse;
                            HC[p][q] += block;
                            HC[3 + p][3 + q] += block;
                            HC[p][3 + q] -= block;
                            HC[3 + p][q] -= block;
                        }
                    }
                }
            }

            if (d != owner)
            {
                const double* um = u.data() + 3 * d;

                for (std::size_t p = 0; p < 3; ++p)
                {
                    gM[p] = um[p];
                    gM[6 + p] = -um[p];
                }

                const double rm = distance[d];

                if (secondOrder && rm > 0.0)
                {
                    const double inverse = 1.0 / rm;

                    for (std::size_t p = 0; p < 3; ++p)
                    {
                        for (std::size_t q = 0; q < 3; ++q)
                        {
                            const double block =
                                ((p == q ? 1.0 : 0.0) - um[p] * um[q]) * inverse;
                            HM[p][q] += block;
                            HM[6 + p][6 + q] += block;
                            HM[p][6 + q] -= block;
                            HM[6 + p][q] -= block;
                        }
                    }
                }
            }

            if (pairDistance > 0.0)
            {
                const double e[3] = {dx / pairDistance, dy / pairDistance, dz / pairDistance};

                for (std::size_t p = 0; p < 3; ++p)
                {
                    gR[3 + p] = e[p];
                    gR[6 + p] = -e[p];
                }

                const double inverse = 1.0 / pairDistance;

                for (std::size_t p = 0; secondOrder && p < 3; ++p)
                {
                    for (std::size_t q = 0; q < 3; ++q)
                    {
                        const double block =
                            ((p == q ? 1.0 : 0.0) - e[p] * e[q]) * inverse;
                        HR[3 + p][3 + q] += block;
                        HR[6 + p][6 + q] += block;
                        HR[3 + p][6 + q] -= block;
                        HR[6 + p][3 + q] -= block;
                    }
                }
            }

            std::array<double, 9> gradS = {};

            for (std::size_t a = 0; a < 9; ++a)
            {
                gradS[a] = A * gC[a] - A * gM[a] + P * gR[a];
            }

            const double cof = prefix[i] * suffix[i + 1];

            for (std::size_t a = 0; a < 9; ++a)
            {
                if (gradS[a] == 0.0)
                {
                    continue;
                }

                const std::size_t index = globalIndex(a, d);
                const double term = cof * gradS[a];
                sumGrad[index] += term;

                if (ownCell)
                {
                    ownGrad[index] += term;
                }
            }

            if (!secondOrder)
            {
                continue;
            }

            for (std::size_t a = 0; a < 9; ++a)
            {
                factorGradient[9 * i + a] = gradS[a];
            }

            std::array<std::array<double, 9>, 9> HS = {};

            for (std::size_t a = 0; a < 9; ++a)
            {
                for (std::size_t b = 0; b < 9; ++b)
                {
                    HS[a][b] =
                        A2 * gC[a] * gC[b] + A2 * gM[a] * gM[b] -
                        A2 * (gC[a] * gM[b] + gM[a] * gC[b]) +
                        B * (gC[a] * gR[b] + gR[a] * gC[b]) -
                        B * (gM[a] * gR[b] + gR[a] * gM[b]) +
                        C * gR[a] * gR[b] + A * HC[a][b] - A * HM[a][b] + P * HR[a][b];
                }
            }

            for (std::size_t a = 0; a < 9; ++a)
            {
                for (std::size_t b = a + 1; b < 9; ++b)
                {
                    HS[b][a] = HS[a][b];
                }
            }

            for (std::size_t a = 0; a < 9; ++a)
            {
                const std::size_t ga = globalIndex(a, d);

                for (std::size_t b = 0; b < 9; ++b)
                {
                    const double term = cof * HS[a][b];

                    if (term == 0.0)
                    {
                        continue;
                    }

                    const std::size_t gb = globalIndex(b, d);
                    out.second[ga * width + gb] += term;

                    if (ownCell)
                    {
                        ownSecond[ga * width + gb] += term;
                    }
                }
            }
        }

        if (!secondOrder || memberCount < 2)
        {
            continue;
        }

        for (std::size_t i = 0; i < memberCount; ++i)
        {
            double middle = prefix[i];

            for (std::size_t j = i + 1; j < memberCount; ++j)
            {
                const double cofij = middle * suffix[j + 1];

                for (std::size_t a = 0; a < 9; ++a)
                {
                    const double gi = factorGradient[9 * i + a];

                    if (gi == 0.0)
                    {
                        continue;
                    }

                    const std::size_t ga = globalIndex(a, member[i]);

                    for (std::size_t b = 0; b < 9; ++b)
                    {
                        const double gj = factorGradient[9 * j + b];

                        if (gj == 0.0)
                        {
                            continue;
                        }

                        const double term = cofij * gi * gj;
                        const std::size_t gb = globalIndex(b, member[j]);
                        out.second[ga * width + gb] += term;
                        out.second[gb * width + ga] += term;

                        if (ownCell)
                        {
                            ownSecond[ga * width + gb] += term;
                            ownSecond[gb * width + ga] += term;
                        }
                    }
                }

                middle *= switchValue[j];
            }
        }
    }

    const double weight = sumValue > 0.0 ? ownValue / sumValue : ownValue;
    out.value = weight;
    out.activeAtoms = active.size();
    out.firstAtoms.clear();
    out.firstValues.clear();
    const bool denseFirst = !sparseFirst || secondOrder;

    if (denseFirst)
    {
        out.first.assign(width, 0.0);
    } else
    {
        out.first.clear();
    }

    if (sumValue > 0.0)
    {
        const double inverseSum = 1.0 / sumValue;

        if (denseFirst)
        {
            for (const std::size_t atom : active)
            {
                for (std::size_t e = 3 * atom; e < 3 * atom + 3; ++e)
                {
                    out.first[e] = (ownGrad[e] - weight * sumGrad[e]) * inverseSum;
                }
            }
        }

        if (sparseFirst)
        {
            for (const std::size_t atom : active)
            {
                const std::array<double, 3> values = {
                    (ownGrad[3 * atom] - weight * sumGrad[3 * atom]) * inverseSum,
                    (ownGrad[3 * atom + 1] - weight * sumGrad[3 * atom + 1]) * inverseSum,
                    (ownGrad[3 * atom + 2] - weight * sumGrad[3 * atom + 2]) * inverseSum};
                AppendSparseFirst(atom, values, out);
            }
        }

        if (secondOrder && !active.empty())
        {
            for (std::size_t bi = 0; bi < active.size(); ++bi)
            {
                const std::size_t b = active[bi];

                for (std::size_t ci = bi; ci < active.size(); ++ci)
                {
                    const std::size_t c = active[ci];

                    for (std::size_t l = 0; l < 3; ++l)
                    {
                        const std::size_t mBegin = (b == c) ? l : 0;

                        for (std::size_t m = mBegin; m < 3; ++m)
                        {
                            const std::size_t row = 3 * b + l;
                            const std::size_t column = 3 * c + m;
                            const std::size_t upper = row * width + column;
                            const std::size_t lower = column * width + row;
                            const double value =
                                (ownSecond[upper] - weight * out.second[upper] -
                                 out.first[row] * sumGrad[column] -
                                 out.first[column] * sumGrad[row]) *
                                inverseSum;
                            out.second[upper] = value;

                            if (b != c || l != m)
                            {
                                out.second[lower] = value;
                            }
                        }
                    }
                }
            }
        }
    }

    addActive(owner);
    out.dirty.assign(active.begin(), active.end());

    if (secondOrder)
    {
        ClearBlocks(ownSecond, active, width);
    }
}

} // namespace

void EvaluatePartitionWeight(const Geometry& geometry,
                             const std::array<double, 3>& point,
                             std::size_t owner,
                             DerivativeScratch& scratch,
                             PointWeightDerivatives& out,
                             bool sparseFirst) {
    if (scratch.partition == PartitionKind::kDistanceSsf)
    {
        EvaluatePartitionWeightDistance(geometry, point, owner, scratch, out, sparseFirst);
        return;
    }

    const std::size_t atomCount = geometry.atoms.size();

    if (scratch.atomCount != atomCount)
    {
        // The scratch is sized for the geometry it was built for; a different
        // geometry is re-resolved here.  Its radii were validated when its
        // grid was created, so a missing entry is a caller contract violation
        // and nothing is computed.
        Result<DerivativeScratch> rebuilt =
            MakeDerivativeScratch(geometry, scratch.order, scratch.partition);

        if (!rebuilt)
        {
            return;
        }

        scratch = std::move(*rebuilt);
    }

    std::vector<double>& distance = scratch.distance;
    std::vector<double>& lo = scratch.lo;
    std::vector<double>& hi = scratch.hi;
    std::vector<double>& u = scratch.u;
    const std::vector<double>& radius = scratch.radius;
    const std::size_t width = 3 * atomCount;
    const bool secondOrder = scratch.order == DerivativeOrder::kSecond;

    if (secondOrder)
    {
        // Clear only the blocks `dirty` records; a fresh buffer is cleared once here.
        if (out.second.size() != width * width)
        {
            out.second.assign(width * width, 0.0);
            out.dirty.clear();
        } else
        {
            for (const std::size_t b : out.dirty)
            {
                for (const std::size_t c : out.dirty)
                {
                    for (std::size_t l = 0; l < 3; ++l)
                    {
                        for (std::size_t m = 0; m < 3; ++m)
                        {
                            out.second[(3 * b + l) * width + 3 * c + m] = 0.0;
                        }
                    }
                }
            }
        }
    } else
    {
        out.second.clear();
    }

    // Distances, unit vectors and the two smallest upper bounds, in one pass.
    for (std::size_t a = 0; a < atomCount; ++a)
    {
        const std::array<double, 3>& center = geometry.atoms[a].position;
        const double dx = point[0] - center[0];
        const double dy = point[1] - center[1];
        const double dz = point[2] - center[2];
        const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
        const double inverse = r > 0.0 ? 1.0 / r : 0.0;
        distance[a] = r;
        u[3 * a] = dx * inverse;
        u[3 * a + 1] = dy * inverse;
        u[3 * a + 2] = dz * inverse;
        const double window = kSwitchWindow * radius[a];
        lo[a] = r - window;
        hi[a] = r + window;
    }

    const CellBounds bounds = TwoSmallest(hi);

    // The live cells; `active` collects the atoms that end up with a non-zero row.
    if (++scratch.generation == 0u)
    {
        std::fill(scratch.mark.begin(), scratch.mark.end(), 0u);
        scratch.generation = 1u;
    }

    std::vector<std::size_t>& active = scratch.active;
    std::vector<unsigned>& mark = scratch.mark;
    std::vector<std::size_t>& member = scratch.member;
    std::vector<double>& sumFirst = scratch.sumFirst;
    std::vector<double>& ownFirst = scratch.ownFirst;
    std::vector<double>& switchValue = scratch.switchValue;
    std::vector<double>& switchFirst = scratch.switchFirst;
    std::vector<double>& switchSecond = scratch.switchSecond;
    std::vector<double>& prefix = scratch.prefix;
    std::vector<double>& suffix = scratch.suffix;

    active.clear();
    std::fill(sumFirst.begin(), sumFirst.end(), 0.0);
    std::fill(ownFirst.begin(), ownFirst.end(), 0.0);

    const auto addActive = [&](std::size_t a) {
        if (mark[a] != scratch.generation)
        {
            mark[a] = scratch.generation;
            active.push_back(a);
        }
    };

    // Two of the (x, y) block's nine entries accumulate while the cells are
    // walked; the assembly below reads both and overwrites the whole block.
    const auto slotAt = [&](std::size_t x,
                            std::size_t y,
                            std::size_t row,
                            std::size_t column) -> double& {
        return out.second[(3 * x + row) * width + 3 * y + column];
    };

    const auto addSecond = [&](std::size_t x, std::size_t y, double value, bool ownCell) {
        slotAt(x, y, kSecondSumRow, kSecondSumColumn) += value;

        if (ownCell)
        {
            slotAt(x, y, kSecondOwnRow, kSecondOwnColumn) += value;
        }

        if (x != y)
        {
            slotAt(y, x, kSecondSumRow, kSecondSumColumn) += value;

            if (ownCell)
            {
                slotAt(y, x, kSecondOwnRow, kSecondOwnColumn) += value;
            }
        }
    };

    double sumValue = 0.0;
    double ownValue = 0.0;

    for (std::size_t c = 0; c < atomCount; ++c)
    {
        const double otherSmallestHi = (c == bounds.carrier) ? bounds.secondSmallest : bounds.smallest;

        if (lo[c] >= otherSmallestHi)
        {
            continue; // raw_c = 0, with every derivative
        }

        std::size_t memberCount = 0;

        for (std::size_t d = 0; d < atomCount; ++d)
        {
            if (d == c || lo[d] >= hi[c])
            {
                continue; // the factor is exactly one, so it is left out
            }

            member[memberCount] = d;

            const double pairRadius = radius[c] + radius[d];
            const SwitchValue step = SsfSwitch((distance[c] - distance[d]) / pairRadius);
            switchValue[memberCount] = step.value;
            switchFirst[memberCount] = step.first / pairRadius;
            switchSecond[memberCount] = step.second / (pairRadius * pairRadius);
            ++memberCount;
        }

        // Running products: prefix[i] * suffix[i + 1] is the product over every other member.
        prefix[0] = 1.0;

        for (std::size_t i = 0; i < memberCount; ++i)
        {
            prefix[i + 1] = prefix[i] * switchValue[i];
        }

        suffix[memberCount] = 1.0;

        for (std::size_t i = memberCount; i > 0; --i)
        {
            suffix[i - 1] = suffix[i] * switchValue[i - 1];
        }

        const double cellValue = prefix[memberCount];
        double cellFirst = 0.0;

        // d(raw_c)/dr_c = sum_i cof_i S'(mu_i) / pairRadius; a member's own distance
        // takes the negative of its term, mu being linear in the distances.
        for (std::size_t i = 0; i < memberCount; ++i)
        {
            const double term = prefix[i] * suffix[i + 1] * switchFirst[i];
            cellFirst += term;
            sumFirst[member[i]] -= term;
        }

        sumValue += cellValue;
        sumFirst[c] += cellFirst;
        addActive(c);

        for (std::size_t i = 0; i < memberCount; ++i)
        {
            addActive(member[i]);
        }

        if (c == owner)
        {
            ownValue = cellValue;
            ownFirst[c] = cellFirst;

            for (std::size_t i = 0; i < memberCount; ++i)
            {
                ownFirst[member[i]] -= prefix[i] * suffix[i + 1] * switchFirst[i];
            }
        }

        if (secondOrder)
        {
            // The cell's distance Hessian, with s_i = S(mu_i), a_i = ds_i/dr_c,
            // b_i = d2s_i/dr_c2, cof_i = prod_{j != i} s_j, cof_ij = prod_{l != i,j} s_l:
            //     d2(raw_c)/dr_c2         = sum_i [ cof_i b_i + sum_{j != i} cof_ij a_i a_j ]
            //     d2(raw_c)/dr_c dr_m_i   = -cof_i b_i - sum_{j != i} cof_ij a_i a_j
            //     d2(raw_c)/dr_m_i2       =  cof_i b_i
            //     d2(raw_c)/dr_m_i dr_m_j =  cof_ij a_i a_j.
            const bool ownCell = c == owner;

            for (std::size_t i = 0; i < memberCount; ++i)
            {
                const double single = prefix[i] * suffix[i + 1] * switchSecond[i];
                addSecond(c, c, single, ownCell);
                addSecond(member[i], member[i], single, ownCell);
                addSecond(c, member[i], -single, ownCell);
            }

            for (std::size_t i = 0; i < memberCount; ++i)
            {
                double middle = prefix[i];

                for (std::size_t j = i + 1; j < memberCount; ++j)
                {
                    // middle * suffix[j + 1] is cof_ij: the product over the members between.
                    const double pair = middle * suffix[j + 1] * switchFirst[i] * switchFirst[j];
                    addSecond(c, c, 2.0 * pair, ownCell);
                    addSecond(member[i], member[j], pair, ownCell);
                    addSecond(c, member[i], -pair, ownCell);
                    addSecond(c, member[j], -pair, ownCell);
                    middle *= switchValue[j];
                }
            }
        }
    }

    // Quotient rule, then the chain rule to nuclear coordinates; atoms outside `active`
    // have g_c = 0, so their rows are exactly zero.
    const double weight = sumValue > 0.0 ? ownValue / sumValue : ownValue;
    out.value = weight;
    out.activeAtoms = active.size();
    out.firstAtoms.clear();
    out.firstValues.clear();
    const bool denseFirst = !sparseFirst;

    if (denseFirst)
    {
        out.first.assign(3 * atomCount, 0.0);
    } else
    {
        out.first.clear();
    }

    // A vanishing sum means no live cell: weight zero and every derivative zero.
    std::vector<double>& gradient = scratch.gradient;
    std::array<double, 3> pointGradient = {0.0, 0.0, 0.0};

    for (const std::size_t e : active)
    {
        gradient[e] = (ownFirst[e] - weight * sumFirst[e]) / sumValue;

        for (std::size_t k = 0; k < 3; ++k)
        {
            pointGradient[k] += gradient[e] * u[3 * e + k];
        }
    }

    if (denseFirst)
    {
        for (const std::size_t b : active)
        {
            for (std::size_t k = 0; k < 3; ++k)
            {
                out.first[3 * b + k] =
                    -gradient[b] * u[3 * b + k] + (b == owner ? pointGradient[k] : 0.0);
            }
        }
    } else
    {
        for (const std::size_t atom : active)
        {
            std::array<double, 3> values;
            for (std::size_t k = 0; k < 3; ++k)
            {
                values[k] = -gradient[atom] * u[3 * atom + k] +
                            (atom == owner ? pointGradient[k] : 0.0);
            }
            AppendSparseFirst(atom, values, out);
        }
    }

    if (!secondOrder)
    {
        return;
    }

    if (!active.empty())
    {
        const double inverseSquare = 1.0 / (sumValue * sumValue);

        // The distance Hessian at one pair:
        //     H_xy = [ N (D_xy - W N_xy) - D_x N_y - D_y N_x + 2 W N_x N_y ] / N^2,
        // D_xy the owner's own cell's second derivative, N_xy the sum over every live cell.
        const auto pairHessian = [&](std::size_t x, std::size_t y) {
            const double sumSecond = slotAt(x, y, kSecondSumRow, kSecondSumColumn);
            const double ownSecond = slotAt(x, y, kSecondOwnRow, kSecondOwnColumn);
            const double numerator = sumValue * (ownSecond - weight * sumSecond) -
                                     ownFirst[x] * sumFirst[y] - ownFirst[y] * sumFirst[x] +
                                     2.0 * weight * sumFirst[x] * sumFirst[y];

            return numerator * inverseSquare;
        };

        // v_c = sum_d H_cd u_d, read out of the accumulator blocks before the assembly
        // overwrites any of them.
        std::vector<double>& chain = scratch.chain;

        // P_c[p,q] = g_c T_c[p,q] + u_c[p] v_c[q], T_c = (I - u_c u_c^T)/r_c: the
        // curvature in the point's coordinates; only an active atom contributes.
        const auto curvatureAt = [&](std::size_t c, std::size_t p, std::size_t q) {
            const double t = ((p == q ? 1.0 : 0.0) - u[3 * c + p] * u[3 * c + q]) / distance[c];

            return gradient[c] * t + u[3 * c + p] * chain[3 * c + q];
        };

        for (const std::size_t c : active)
        {
            for (std::size_t k = 0; k < 3; ++k)
            {
                chain[3 * c + k] = 0.0;
            }

            for (const std::size_t d : active)
            {
                const double h = pairHessian(c, d);

                for (std::size_t k = 0; k < 3; ++k)
                {
                    chain[3 * c + k] += h * u[3 * d + k];
                }
            }
        }

        std::array<double, 9> curvatureSum = {};

        for (const std::size_t c : active)
        {
            for (std::size_t p = 0; p < 3; ++p)
            {
                for (std::size_t q = 0; q < 3; ++q)
                {
                    curvatureSum[3 * p + q] += curvatureAt(c, p, q);
                }
            }
        }

        // Upper triangle first: every H_bc is still the accumulator's when it is read.
        for (std::size_t bi = 0; bi < active.size(); ++bi)
        {
            const std::size_t b = active[bi];

            for (std::size_t ci = bi; ci < active.size(); ++ci)
            {
                const std::size_t c = active[ci];
                const double distanceHessian = pairHessian(b, c);

                for (std::size_t l = 0; l < 3; ++l)
                {
                    for (std::size_t m = 0; m < 3; ++m)
                    {
                        double entry = distanceHessian * u[3 * b + l] * u[3 * c + m];

                        if (b == c)
                        {
                            entry += gradient[b] *
                                     ((l == m ? 1.0 : 0.0) - u[3 * b + l] * u[3 * b + m]) /
                                     distance[b];
                        }

                        if (c == owner)
                        {
                            entry -= curvatureAt(b, l, m);
                        }

                        if (b == owner)
                        {
                            entry -= curvatureAt(c, m, l);
                        }

                        if (b == c && b == owner)
                        {
                            entry += curvatureSum[3 * l + m];
                        }

                        out.second[(3 * b + l) * width + 3 * c + m] = entry;
                    }
                }
            }
        }

        // Mirror, never recompute: the two halves must agree bit for bit.
        for (std::size_t bi = 0; bi < active.size(); ++bi)
        {
            const std::size_t b = active[bi];

            for (std::size_t l = 0; l < 3; ++l)
            {
                for (std::size_t m = l + 1; m < 3; ++m)
                {
                    out.second[(3 * b + m) * width + 3 * b + l] =
                        out.second[(3 * b + l) * width + 3 * b + m];
                }
            }

            for (std::size_t ci = bi + 1; ci < active.size(); ++ci)
            {
                const std::size_t c = active[ci];

                for (std::size_t l = 0; l < 3; ++l)
                {
                    for (std::size_t m = 0; m < 3; ++m)
                    {
                        out.second[(3 * c + l) * width + 3 * b + m] =
                            out.second[(3 * b + m) * width + 3 * c + l];
                    }
                }
            }
        }
    }

    out.dirty.assign(active.begin(), active.end());
}

} // namespace excgrid::derivs
