#include "bragg_slater.hpp"
#include "excgrid/grid.hpp"
#include "grid_level_internal.hpp"
#include "grid_symmetry.hpp"
#include "grid_validation.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <optional>
#include <utility>

namespace excgrid {

namespace {

constexpr double kSwitchWindow = 0.64; // SSF: |mu| <= a window.
constexpr std::size_t kCandidateCap = 512; // Nearest-neighbour search cap per step.
constexpr std::size_t kPairTableAtoms = 1024; // Largest molecule with stored pairs (16 MiB).

// The SSF switching function (Stratmann, Scuseria, Frisch, Chem. Phys. Lett. 257
// (1996) 213): 0 for mu >= a, 1 for mu <= -a, else 0.5 (1 - z(t)), t = mu / a,
//     z(t) = t(35 - t^2(35 - t^2(21 - 5 t^2)))/16.
double Switch(double mu) {
    if (mu >= kSwitchWindow)
    {
        return 0.0;
    }

    if (mu <= -kSwitchWindow)
    {
        return 1.0;
    }

    const double t = mu / kSwitchWindow;
    const double t2 = t * t;
    const double z = t * (35.0 - t2 * (35.0 - t2 * (21.0 - 5.0 * t2))) / 16.0;

    return 0.5 * (1.0 - z);
}

// What the distance partition needs of one ordered atom pair.
struct PartitionPair {
    double distance = 0.0; // R_ab.
    double shift = 0.0; // k_ab, the size adjustment of the cell boundary.
};

// The per-build work arrays of the partition pass.
struct PartitionScratch {
    PartitionKind kind = PartitionKind::kRadiusSumSsf; // The active partition.
    std::vector<double> radius; // Bragg-Slater radius, one per atom.
    std::vector<double> sqrtRadius; // sqrt(radius), distance partition only.
    std::vector<double> nearestNeighbourDistance; // R_nn, distance partition only.
    std::vector<PartitionPair> pairs; // N x N, distance partition; empty above kPairTableAtoms.
    std::vector<double> distance; // |point - atom|, per point.
    std::vector<double> lo; // distance - 0.64 radius, per point.
    std::vector<double> hi; // distance + 0.64 radius, per point.
    std::vector<double> raw; // the un-normalized cell weights.
    std::vector<std::size_t> window; // the atoms that can matter, per shell.
    double windowMargin = 0.0; // radius-sum path: 4 max over atoms of 0.64 x radius.
    double localityM = 0.0; // distance path: largest switch plateau threshold in the molecule.
    double localityF = 0.0; // distance path: (1 + m) / (1 - m).
    double shellBoundFactor = 0.0; // distance path: 1 + f^2.
};

PartitionPair MakePartitionPair(const Geometry& geometry,
                                const PartitionScratch& scratch,
                                std::size_t a,
                                std::size_t b) {
    const std::array<double, 3>& ca = geometry.atoms[a].position;
    const std::array<double, 3>& cb = geometry.atoms[b].position;
    const double dx = ca[0] - cb[0];
    const double dy = ca[1] - cb[1];
    const double dz = ca[2] - cb[2];
    const double denominator = 4.0 * scratch.sqrtRadius[a] * scratch.sqrtRadius[b];

    return {std::sqrt(dx * dx + dy * dy + dz * dz),
            std::clamp((scratch.radius[b] - scratch.radius[a]) / denominator, -0.5, 0.5)};
}

Result<PartitionScratch> MakePartitionScratch(const Geometry& geometry, PartitionKind kind) {
    if (kind != PartitionKind::kRadiusSumSsf && kind != PartitionKind::kDistanceSsf)
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    PartitionScratch scratch;
    scratch.kind = kind;
    const std::size_t atomCount = geometry.atoms.size();
    scratch.radius.reserve(atomCount);

    for (const Atom& atom : geometry.atoms)
    {
        const std::optional<double> radius = internal::BraggSlaterRadius(atom.atomicNumber);

        if (!radius)
        {
            return std::unexpected(ErrorCode::kMissingBraggSlaterRadius);
        }

        scratch.radius.push_back(*radius);
    }

    if (kind == PartitionKind::kRadiusSumSsf)
    {
        for (const double radius : scratch.radius)
        {
            scratch.windowMargin = std::max(scratch.windowMargin, kSwitchWindow * radius);
        }

        scratch.windowMargin *= 4.0;
    } else
    {
        scratch.sqrtRadius.resize(atomCount);

        for (std::size_t a = 0; a < atomCount; ++a)
        {
            scratch.sqrtRadius[a] = std::sqrt(scratch.radius[a]);
        }

        // The largest adjustment magnitude over the pairs actually present
        // fixes the molecule's plateau threshold m = o(+|k|max), where o(k)
        // solves nu(-o; k) = -0.64:
        //     o = 2 (0.64 + q) / (1 + sqrt(1 + 4 q (0.64 + q))),  q = |k|max.
        // o(k) increases with k, so this covers both directed thresholds of
        // every pair: o_cd <= m and z_cd = o_dc <= m.
        double maxAbsK = 0.0;
        scratch.nearestNeighbourDistance.assign(atomCount, std::numeric_limits<double>::infinity());

        if (atomCount <= kPairTableAtoms)
        {
            scratch.pairs.resize(atomCount * atomCount);
        }

        for (std::size_t a = 0; a < atomCount; ++a)
        {
            for (std::size_t b = a + 1; b < atomCount; ++b)
            {
                const PartitionPair pair = MakePartitionPair(geometry, scratch, a, b);
                maxAbsK = std::max(maxAbsK, std::abs(pair.shift));
                scratch.nearestNeighbourDistance[a] =
                    std::min(scratch.nearestNeighbourDistance[a], pair.distance);
                scratch.nearestNeighbourDistance[b] =
                    std::min(scratch.nearestNeighbourDistance[b], pair.distance);

                if (!scratch.pairs.empty())
                {
                    scratch.pairs[a * atomCount + b] = pair;
                    scratch.pairs[b * atomCount + a] = {pair.distance, -pair.shift};
                }
            }
        }

        const double sum = kSwitchWindow + maxAbsK;
        const double discriminant = 1.0 + 4.0 * maxAbsK * sum;
        scratch.localityM = 2.0 * sum / (1.0 + std::sqrt(discriminant));
        scratch.localityF = (1.0 + scratch.localityM) / (1.0 - scratch.localityM);
        scratch.shellBoundFactor = 1.0 + scratch.localityF * scratch.localityF;
    }

    scratch.distance.resize(atomCount);
    scratch.lo.resize(atomCount);
    scratch.hi.resize(atomCount);
    scratch.raw.resize(atomCount);
    scratch.window.reserve(atomCount);

    return scratch;
}

// The neighbour list of one shell.  Radius-sum path: the atoms with
// d_ab <= 2 radius + 4 kMax, kMax = 0.64 max_a radius_a.  Distance path: the
// atoms with R_ad <= (1 + f^2) radius; an atom farther has r_d > f^2 radius,
// inert to every cell that can be nonzero at the shell.
void BuildShellWindow(const Geometry& geometry,
                      std::size_t owner,
                      double radius,
                      const PartitionScratch& scratch,
                      std::vector<std::size_t>& window) {
    double bound = 2.0 * radius + scratch.windowMargin;

    if (scratch.kind == PartitionKind::kDistanceSsf)
    {
        bound = scratch.shellBoundFactor * radius * (1.0 + 1e-12);
    }

    const double bound2 = bound * bound;
    const std::size_t atomCount = geometry.atoms.size();
    window.clear();

    for (std::size_t b = 0; b < atomCount; ++b)
    {
        const double dx = geometry.atoms[b].position[0] - geometry.atoms[owner].position[0];
        const double dy = geometry.atoms[b].position[1] - geometry.atoms[owner].position[1];
        const double dz = geometry.atoms[b].position[2] - geometry.atoms[owner].position[2];

        if (dx * dx + dy * dy + dz * dz <= bound2)
        {
            window.push_back(b);
        }
    }
}

// The distance-denominator partition (Becke 1988; Treutler-Ahlrichs 1995;
// Stratmann-Scuseria-Frisch 1996), with the exact locality pruning:
//     mu = (r_a - r_b) / R_ab,  k_ab = clamp((R_b - R_a) / (4 sqrt(R_a R_b)), -1/2, 1/2),
//     nu = mu + k_ab (1 - mu^2),  s_ab = SSF switch of nu,
//     w_a = prod_{b != a} s_ab,  W_a = w_a / sum_c w_c.
double OwnerPartitionWeightDistance(const std::array<double, 3>& point,
                                    const Geometry& geometry,
                                    PartitionScratch& scratch,
                                    std::size_t owner) {
    const std::size_t atomCount = geometry.atoms.size();

    if (atomCount == 1)
    {
        return 1.0;
    }

    const std::span<const std::size_t> window = scratch.window;
    std::vector<double>& distance = scratch.distance;

    double nearest = std::numeric_limits<double>::infinity();
    std::size_t nearestAtom = 0;

    for (const std::size_t a : window)
    {
        const std::array<double, 3>& center = geometry.atoms[a].position;
        const double dx = point[0] - center[0];
        const double dy = point[1] - center[1];
        const double dz = point[2] - center[2];
        const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
        distance[a] = r;

        if (r < nearest)
        {
            nearest = r;
            nearestAtom = a;
        }
    }

    // Near-nucleus shortcut: r_nearest <= (1 - m) R_nn / 2 puts every switch
    // of the nearest cell on its one plateau and every other cell on zero.
    const double neighbourDistance = scratch.nearestNeighbourDistance[nearestAtom];

    if (std::isfinite(neighbourDistance) &&
        nearest <= 0.5 * (1.0 - scratch.localityM) * neighbourDistance)
    {
        return owner == nearestAtom ? 1.0 : 0.0;
    }

    const double f = scratch.localityF;

    // The switch of cell a against atom b.
    const auto directedSwitch = [&](std::size_t a, std::size_t b) {
        const PartitionPair pair = scratch.pairs.empty()
                                       ? MakePartitionPair(geometry, scratch, a, b)
                                       : scratch.pairs[a * atomCount + b];
        const double mu = (distance[a] - distance[b]) / pair.distance;
        return Switch(mu + pair.shift * (1.0 - mu * mu));
    };

    // The un-normalized weight of cell a.
    const auto cellWeight = [&](std::size_t a) {
        const double ra = distance[a];

        // A cell with r_a >= f r_nearest has a zero factor against the nearest
        // atom. The nearest atom also ends most of the other cells, so it is
        // tried before the product over the whole window.
        if (ra >= f * nearest || (a != nearestAtom && directedSwitch(a, nearestAtom) == 0.0))
        {
            return 0.0;
        }

        double weight = 1.0;

        for (const std::size_t b : window)
        {
            // r_b >= f r_a: the directed switch is exactly one, a constant factor.
            if (b == a || distance[b] >= f * ra)
            {
                continue;
            }

            weight *= directedSwitch(a, b);

            if (weight == 0.0)
            {
                break;
            }
        }

        return weight;
    };

    const double ownerWeight = cellWeight(owner);

    if (ownerWeight == 0.0)
    {
        return 0.0;
    }

    double total = 0.0;

    for (const std::size_t a : window)
    {
        total += a == owner ? ownerWeight : cellWeight(a);
    }

    return ownerWeight / total;
}

// Becke fuzzy-cell partition weight (Becke, J. Chem. Phys. 88 (1988) 2547),
// normalized to unity at the point; returns the OWNING atom's cell.  With
// lo[b] = r_b - kB[b] and hi[b] = r_b + kB[b], a cell is exactly zero unless
// lo[a] < min_{b != a} hi[b], and its product runs over {b : lo[b] < hi[a]} only.
double OwnerPartitionWeight(const std::array<double, 3>& point,
                            const Geometry& geometry,
                            PartitionScratch& scratch,
                            std::size_t owner) {
    if (scratch.kind == PartitionKind::kDistanceSsf)
    {
        return OwnerPartitionWeightDistance(point, geometry, scratch, owner);
    }

    const std::size_t atomCount = geometry.atoms.size();
    const std::span<const std::size_t> window = scratch.window;
    const std::vector<double>& radius = scratch.radius;
    std::vector<double>& distance = scratch.distance;
    std::vector<double>& lo = scratch.lo;
    std::vector<double>& hi = scratch.hi;
    std::vector<double>& raw = scratch.raw;

    double nearest = std::numeric_limits<double>::infinity();
    double secondNearest = std::numeric_limits<double>::infinity();
    double smallestHi = std::numeric_limits<double>::infinity();
    double secondSmallestHi = std::numeric_limits<double>::infinity();
    std::size_t nearestAtom = 0;
    std::size_t smallestHiAtom = atomCount;

    for (const std::size_t a : window)
    {
        const std::array<double, 3>& center = geometry.atoms[a].position;
        const double dx = point[0] - center[0];
        const double dy = point[1] - center[1];
        const double dz = point[2] - center[2];
        const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
        const double windowRadius = kSwitchWindow * radius[a];
        distance[a] = r;
        lo[a] = r - windowRadius;
        hi[a] = r + windowRadius;
        raw[a] = 0.0;

        if (r < nearest)
        {
            secondNearest = nearest;
            nearest = r;
            nearestAtom = a;
        } else if (r < secondNearest)
        { secondNearest = r; }

        if (hi[a] < smallestHi)
        {
            secondSmallestHi = smallestHi;
            smallestHi = hi[a];
            smallestHiAtom = a;
        } else if (hi[a] < secondSmallestHi)
        { secondSmallestHi = hi[a]; }
    }

    // The window's reductions can miss an atom, so the three flags below are
    // conservative tests for whether the values are the true ones; the scan
    // recomputes them in full when any fails.
    const double floor = distance[owner] + scratch.windowMargin;
    const bool windowComplete = window.size() == atomCount;
    const bool secondNearestExact = windowComplete || secondNearest <= floor;
    const bool secondHiExact = windowComplete || secondSmallestHi <= floor;
    const bool shortcutDecided = nearest <= 0.5 * (1.0 - kSwitchWindow) * floor;

    if ((!secondNearestExact && !shortcutDecided) || !secondHiExact)
    {
        secondNearest = std::numeric_limits<double>::infinity();
        secondSmallestHi = std::numeric_limits<double>::infinity();

        for (std::size_t b = 0; b < atomCount; ++b)
        {
            const double dx = point[0] - geometry.atoms[b].position[0];
            const double dy = point[1] - geometry.atoms[b].position[1];
            const double dz = point[2] - geometry.atoms[b].position[2];
            const double r = std::sqrt(dx * dx + dy * dy + dz * dz);

            if (b != nearestAtom && r < secondNearest)
            {
                secondNearest = r;
            }

            if (b != smallestHiAtom && r + kSwitchWindow * radius[b] < secondSmallestHi)
            {
                secondSmallestHi = r + kSwitchWindow * radius[b];
            }
        }
    }

    // Near-nucleus shortcut: within 0.5 (1 - a) of the nearest atom every switch
    // sits on the mu <= -a plateau; the renormalization below covers the tail.
    if (nearest > 0.5 * (1.0 - kSwitchWindow) * secondNearest)
    {
        for (const std::size_t a : window)
        {
            const double smallestOtherHi = (smallestHiAtom == a) ? secondSmallestHi : smallestHi;

            if (lo[a] >= smallestOtherHi)
            {
                continue; // the pair loop breaks here with weight 0
            }

            double weight = 1.0;
            const double upper = hi[a];

            for (const std::size_t b : window)
            {
                if (b == a || lo[b] >= upper)
                {
                    continue;
                }

                const double pairRadius = radius[a] + radius[b];
                weight *= Switch((distance[a] - distance[b]) / pairRadius);
            }

            raw[a] = weight;
        }
    } else
    {
        raw[nearestAtom] = 1.0;
    }

    // Atoms outside the window have a cell of exactly 0.0, so the total is unchanged.
    double total = 0.0;

    for (const std::size_t a : window)
    {
        total += raw[a];
    }

    return total > 0.0 ? raw[owner] / total : raw[owner];
}

// The first free index at or after `start`, or `count` when there is none.
std::size_t NextFree(const std::vector<std::uint64_t>& freeWords,
                     std::size_t start,
                     std::size_t count) {
    std::size_t word = start >> 6;
    std::uint64_t bits = freeWords[word] & (~0ull << (start & 63));

    while (true)
    {
        if (bits != 0)
        {
            const std::uint64_t lowest = bits & (0ull - bits);
            const std::size_t index =
                (word << 6) + static_cast<std::size_t>(std::popcount(lowest - 1ull));

            return index < count ? index : count;
        }

        ++word;

        if (word >= freeWords.size())
        {
            return count;
        }

        bits = freeWords[word];
    }
}

struct GridPoint {
    std::array<double, 3> position;
    double weight;
    std::size_t atom;
    std::size_t multiplicity = 1;
    bool assigned = false;
};

// Gives the points to the partition function of the caller and drops those that the trim
// drops.
Result<void> ApplyPartitionFunction(const Geometry& geometry,
                                    const GridParams& params,
                                    std::vector<GridPoint>& points) {
    std::vector<std::array<double, 3>> positions;
    std::vector<std::size_t> owners;
    std::vector<double> weights;
    positions.reserve(points.size());
    owners.reserve(points.size());
    weights.reserve(points.size());

    for (const GridPoint& point : points)
    {
        positions.push_back(point.position);
        owners.push_back(point.atom);
        weights.push_back(point.weight);
    }

    const Result<void> applied =
        params.partitionFunction(geometry, params.partition, positions, owners, weights);

    if (!applied)
    {
        return applied;
    }

    std::size_t kept = 0;

    for (std::size_t i = 0; i < points.size(); ++i)
    {
        if (std::abs(weights[i]) >= params.trimWeight)
        {
            points[kept] = points[i];
            points[kept].weight = weights[i] * static_cast<double>(points[i].multiplicity);
            ++kept;
        }
    }

    points.resize(kept);
    return {};
}

} // namespace

Result<void> ValidateAngularRule(const AngularRuleView& rule, double normalizationTolerance) {
    if (rule.points.empty() || rule.points.size() != rule.weights.size() ||
        !(normalizationTolerance >= 0.0) || !std::isfinite(normalizationTolerance))
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    long double sum = 0.0L;
    for (std::size_t i = 0; i < rule.points.size(); ++i)
    {
        const std::array<double, 3>& point = rule.points[i];
        for (const double coordinate : point)
        {
            if (!std::isfinite(coordinate))
            {
                return std::unexpected(ErrorCode::kInvalidArgument);
            }
        }
        const long double x = point[0];
        const long double y = point[1];
        const long double z = point[2];
        const long double norm = std::sqrt(x * x + y * y + z * z);
        if (std::abs(norm - 1.0L) > static_cast<long double>(normalizationTolerance))
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }
        const double weight = rule.weights[i];
        if (!std::isfinite(weight))
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }
        sum += static_cast<long double>(weight);
    }

    const long double target = 4.0L * std::numbers::pi_v<long double>;
    const long double allowance =
        static_cast<long double>(normalizationTolerance) * std::max(1.0L, target);
    if (!std::isfinite(sum) || std::abs(sum - target) > allowance)
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }
    return {};
}

Result<BlockGrid> BlockGrid::Create(const Geometry& geometry, const GridParams& params) {
    const Result<void> inputs = internal::ValidateGridInputs(geometry, params, true);
    if (!inputs)
    {
        return std::unexpected(inputs.error());
    }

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

    std::vector<std::array<double, 3>> nodes(angular->Size());
    std::vector<double> weights(angular->Size());

    for (std::size_t t = 0; t < angular->Size(); ++t)
    {
        nodes[t] = angular->Point(t);
        weights[t] = angular->Weight(t);
    }

    const std::vector<AtomQuadrature> perAtom(geometry.atoms.size(),
                                              AtomQuadrature{&*radial, nodes, weights});

    GridBuildRecord record;
    record.atoms.resize(geometry.atoms.size());
    record.radialMap = RadialMap::kMurrayHandyLaming;
    record.usedCustomAngularRule = false;

    for (std::size_t a = 0; a < geometry.atoms.size(); ++a)
    {
        record.atoms[a].atomIndex = a;
        record.atoms[a].level = kLegacyGridLevel;
        record.atoms[a].radialPoints = params.radialPoints;
        record.atoms[a].angularPoints = params.angularPoints;
    }

    return Build(geometry, params, perAtom, std::move(record));
}

Result<BlockGrid> BlockGrid::Create(const Geometry& geometry,
                                    const GridParams& params,
                                    const AngularRuleView& rule) {
    const Result<void> inputs = internal::ValidateGridInputs(geometry, params, true);
    if (!inputs)
    {
        return std::unexpected(inputs.error());
    }

    auto radial = RadialGrid::Create(params.radialPoints, params.alpha, params.radialExponent);

    if (!radial)
    {
        return std::unexpected(radial.error());
    }

    if (rule.points.empty() || rule.points.size() != rule.weights.size())
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    const std::vector<AtomQuadrature> perAtom(geometry.atoms.size(),
                                              AtomQuadrature{&*radial, rule.points, rule.weights});

    GridBuildRecord record;
    record.atoms.resize(geometry.atoms.size());
    record.radialMap = RadialMap::kMurrayHandyLaming;
    record.usedCustomAngularRule = true;

    for (std::size_t a = 0; a < geometry.atoms.size(); ++a)
    {
        record.atoms[a].atomIndex = a;
        record.atoms[a].level = kLegacyGridLevel;
        record.atoms[a].radialPoints = params.radialPoints;
        record.atoms[a].angularPoints = rule.points.size();
    }

    return Build(geometry, params, perAtom, std::move(record));
}

Result<BlockGrid> BlockGrid::Create(const Geometry& geometry,
                                    const GridParams& params,
                                    const GridLevelSet& levels) {
    const Result<void> inputs = internal::ValidateGridInputs(geometry, params, false);
    if (!inputs)
    {
        return std::unexpected(inputs.error());
    }

    const Result<internal::ResolvedLevels> resolved = internal::ResolveLevels(geometry, levels);

    if (!resolved)
    {
        return std::unexpected(resolved.error());
    }

    const Result<RadialMap> usedMap = internal::UsedRadialMap(*resolved);

    if (!usedMap)
    {
        return std::unexpected(usedMap.error());
    }

    const Result<void> mapInputs =
        internal::ValidateGridInputs(geometry, params, *usedMap == RadialMap::kMurrayHandyLaming);
    if (!mapInputs)
    {
        return std::unexpected(mapInputs.error());
    }

    const std::size_t catalog = resolved->catalog.size();
    std::vector<bool> used(catalog, false);
    for (const std::size_t index : resolved->perAtom)
    {
        used[index] = true;
    }
    std::vector<std::optional<RadialGrid>> radials(catalog);
    std::vector<std::vector<std::array<double, 3>>> nodes(catalog);
    std::vector<std::vector<double>> weights(catalog);
    std::vector<std::vector<AngularBasis>> levelBases(catalog);

    for (std::size_t i = 0; i < catalog; ++i)
    {
        if (!used[i])
        {
            continue;
        }
        const GridLevelDefinition& level = resolved->catalog[i];
        auto radial = RadialGrid::Create(
            level.radialPoints, params.alpha, params.radialExponent, level.radialMap);

        if (!radial)
        {
            return std::unexpected(radial.error());
        }

        if (level.pruning.empty())
        {
            auto angular = AngularGrid::Create(level.angularPoints);

            if (!angular)
            {
                return std::unexpected(ErrorCode::kAngularSizeUnavailable);
            }

            nodes[i].resize(angular->Size());
            weights[i].resize(angular->Size());

            for (std::size_t t = 0; t < angular->Size(); ++t)
            {
                nodes[i][t] = angular->Point(t);
                weights[i][t] = angular->Weight(t);
            }
        } else
        {
            std::vector<std::size_t> sizes;

            for (const AngularRegion& region : level.pruning)
            {
                if (std::find(sizes.begin(), sizes.end(), region.angularPoints) == sizes.end())
                {
                    sizes.push_back(region.angularPoints);
                }
            }

            std::sort(sizes.begin(), sizes.end());
            levelBases[i].reserve(sizes.size());

            for (const std::size_t size : sizes)
            {
                auto angular = AngularGrid::Create(size);

                if (!angular)
                {
                    return std::unexpected(ErrorCode::kAngularSizeUnavailable);
                }

                AngularBasis basis;
                basis.angularPoints = angular->Size();
                basis.nodes.resize(angular->Size());
                basis.weights.resize(angular->Size());

                for (std::size_t t = 0; t < angular->Size(); ++t)
                {
                    basis.nodes[t] = angular->Point(t);
                    basis.weights[t] = angular->Weight(t);
                }

                levelBases[i].push_back(std::move(basis));
            }
        }

        radials[i].emplace(std::move(*radial));
    }

    std::vector<AtomQuadrature> perAtom(geometry.atoms.size());

    for (std::size_t a = 0; a < geometry.atoms.size(); ++a)
    {
        const std::size_t index = resolved->perAtom[a];
        const GridLevelDefinition& level = resolved->catalog[index];
        AtomQuadrature quadrature;
        quadrature.radial = &*radials[index];
        quadrature.level = &level;
        quadrature.atomicNumber = geometry.atoms[a].atomicNumber;

        if (level.pruning.empty())
        {
            quadrature.nodes = nodes[index];
            quadrature.nodeWeights = weights[index];
        } else
        {
            const std::optional<double> radius =
                internal::BraggSlaterRadius(geometry.atoms[a].atomicNumber);

            if (!radius)
            {
                return std::unexpected(ErrorCode::kMissingBraggSlaterRadius);
            }

            quadrature.bases = levelBases[index];
            quadrature.braggSlaterRadius = *radius;
        }

        perAtom[a] = quadrature;
    }

    GridBuildRecord record;
    record.atoms.resize(geometry.atoms.size());
    record.radialMap = *usedMap;
    record.usedCustomAngularRule = false;

    for (std::size_t a = 0; a < geometry.atoms.size(); ++a)
    {
        record.atoms[a].atomIndex = a;
        const GridLevelDefinition& level = resolved->catalog[resolved->perAtom[a]];
        record.atoms[a].level = level.id;
        record.atoms[a].radialPoints = level.radialPoints;
        record.atoms[a].angularPoints = level.angularPoints;
    }

    for (std::size_t i = 0; i < catalog; ++i)
    {
        if (used[i] && !resolved->catalog[i].pruning.empty())
        {
            GridLevelScheduleRecord schedule;
            schedule.level = resolved->catalog[i].id;
            schedule.regions.assign(resolved->catalog[i].pruning.begin(),
                                    resolved->catalog[i].pruning.end());
            record.levelSchedules.push_back(std::move(schedule));
        }
    }

    return Build(geometry, params, perAtom, std::move(record));
}

Result<BlockGrid> BlockGrid::Create(const Geometry& geometry,
                                    const GridParams& params,
                                    const AngularRuleView& rule,
                                    const GridLevelSet& levels) {
    const Result<void> inputs = internal::ValidateGridInputs(geometry, params, false);
    if (!inputs)
    {
        return std::unexpected(inputs.error());
    }

    if (rule.points.empty() || rule.points.size() != rule.weights.size())
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    const Result<internal::ResolvedLevels> resolved = internal::ResolveLevels(geometry, levels);

    if (!resolved)
    {
        return std::unexpected(resolved.error());
    }

    const Result<RadialMap> usedMap = internal::UsedRadialMap(*resolved);

    if (!usedMap)
    {
        return std::unexpected(usedMap.error());
    }

    const Result<void> mapInputs =
        internal::ValidateGridInputs(geometry, params, *usedMap == RadialMap::kMurrayHandyLaming);
    if (!mapInputs)
    {
        return std::unexpected(mapInputs.error());
    }

    const std::size_t catalog = resolved->catalog.size();

    // The rule-to-level relation is explicit: every ASSIGNED level's angular
    // count must be the supplied rule's size.  The library's legacy entry sits
    // in the catalog unconditionally and is exempt when no atom uses it.
    std::vector<bool> used(catalog, false);

    for (const std::size_t index : resolved->perAtom)
    {
        used[index] = true;
    }

    std::vector<std::optional<RadialGrid>> radials(catalog);

    for (std::size_t i = 0; i < catalog; ++i)
    {
        if (!used[i])
        {
            continue;
        }

        if (!resolved->catalog[i].pruning.empty() ||
            resolved->catalog[i].angularPoints != rule.points.size())
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }

        auto radial = RadialGrid::Create(resolved->catalog[i].radialPoints,
                                         params.alpha,
                                         params.radialExponent,
                                         resolved->catalog[i].radialMap);

        if (!radial)
        {
            return std::unexpected(radial.error());
        }

        radials[i].emplace(std::move(*radial));
    }

    std::vector<AtomQuadrature> perAtom(geometry.atoms.size());

    for (std::size_t a = 0; a < geometry.atoms.size(); ++a)
    {
        const std::size_t index = resolved->perAtom[a];
        AtomQuadrature quadrature;
        quadrature.radial = &*radials[index];
        quadrature.nodes = rule.points;
        quadrature.nodeWeights = rule.weights;
        quadrature.level = &resolved->catalog[index];
        quadrature.atomicNumber = geometry.atoms[a].atomicNumber;
        perAtom[a] = quadrature;
    }

    GridBuildRecord record;
    record.atoms.resize(geometry.atoms.size());
    record.radialMap = *usedMap;
    record.usedCustomAngularRule = true;

    for (std::size_t a = 0; a < geometry.atoms.size(); ++a)
    {
        record.atoms[a].atomIndex = a;
        const GridLevelDefinition& level = resolved->catalog[resolved->perAtom[a]];
        record.atoms[a].level = level.id;
        record.atoms[a].radialPoints = level.radialPoints;
        record.atoms[a].angularPoints = level.angularPoints;
    }

    return Build(geometry, params, perAtom, std::move(record));
}

Result<BlockGrid> BlockGrid::Build(const Geometry& geometry,
                                   const GridParams& params,
                                   std::span<const AtomQuadrature> perAtom,
                                   GridBuildRecord record) {
    std::vector<GridPoint> kept;
    Result<PartitionScratch> partition = MakePartitionScratch(geometry, params.partition);

    if (!partition)
    {
        return std::unexpected(partition.error());
    }

    PartitionScratch& scratch = *partition;
    record.atoms.resize(geometry.atoms.size());

    // A rule supplied by the caller is used as it is and never turned.
    const Result<std::vector<internal::AtomSymmetry>> symmetry =
        internal::ResolveSymmetry(geometry, params.symmetry, !record.usedCustomAngularRule);

    if (!symmetry)
    {
        return std::unexpected(symmetry.error());
    }

    // The unique nodes of one angular rule, turned to the orientation of an atom.
    struct ReducedRule {
        const std::array<double, 3>* source = nullptr;
        std::vector<internal::UniqueNode> unique;
        std::vector<std::array<double, 3>> nodes;
    };

    const bool reduced = !params.symmetry.operations.empty();
    const bool ownPartition = static_cast<bool>(params.partitionFunction);
    record.symmetryOperations = std::max<std::size_t>(params.symmetry.operations.size(), 1);

    for (std::size_t a = 0; a < geometry.atoms.size(); ++a)
    {
        const AtomQuadrature& quadrature = perAtom[a];
        const std::array<double, 3>& center = geometry.atoms[a].position;

        record.atoms[a].atomIndex = a;
        const bool pruned = quadrature.level != nullptr && !quadrature.level->pruning.empty();
        auto& histogram = record.atoms[a].shellHistogram;
        std::size_t rawProduct = 0;
        const internal::AtomSymmetry& atomSymmetry = (*symmetry)[a];
        std::vector<ReducedRule> rules;
        record.atoms[a].equivalentAtoms = atomSymmetry.equivalentAtoms;

        if (atomSymmetry.equivalentAtoms == 0)
        {
            // Equivalent atoms with different levels do not make a symmetric grid.
            if (quadrature.level != perAtom[atomSymmetry.representative].level)
            {
                return std::unexpected(ErrorCode::kInvalidArgument);
            }

            record.atoms[a].rawProductPoints = 0;
            continue;
        }

        for (std::size_t r = 0; r < quadrature.radial->Size(); ++r)
        {
            const double radius = quadrature.radial->Points()[r];
            const double radialWeight = quadrature.radial->Weights()[r] * radius * radius;

            std::span<const std::array<double, 3>> shellNodes = quadrature.nodes;
            std::span<const double> shellWeights = quadrature.nodeWeights;

            if (pruned)
            {
                const std::size_t count =
                    internal::ShellAngularPoints(*quadrature.level,
                                                 quadrature.atomicNumber,
                                                 radius,
                                                 quadrature.braggSlaterRadius);
                bool found = false;

                for (const AngularBasis& basis : quadrature.bases)
                {
                    if (basis.angularPoints == count)
                    {
                        shellNodes = basis.nodes;
                        shellWeights = basis.weights;
                        found = true;
                        break;
                    }
                }

                if (!found)
                {
                    return std::unexpected(ErrorCode::kAngularSizeUnavailable);
                }
            }

            const ReducedRule* rule = nullptr;

            if (reduced)
            {
                auto known = std::find_if(rules.begin(), rules.end(), [&](const ReducedRule& r) {
                    return r.source == shellNodes.data();
                });

                if (known == rules.end())
                {
                    ReducedRule made;
                    made.source = shellNodes.data();
                    made.unique = internal::UniqueNodes(
                        shellNodes, shellWeights, atomSymmetry.siteOperations);

                    if (atomSymmetry.oriented)
                    {
                        const auto angular = AngularGrid::Create(shellNodes.size());

                        if (!angular)
                        {
                            return std::unexpected(angular.error());
                        }

                        const AngularGrid turned = angular->Rotated(atomSymmetry.orientation);
                        made.nodes.resize(turned.Size());

                        for (std::size_t t = 0; t < turned.Size(); ++t)
                        {
                            made.nodes[t] = turned.Point(t);
                        }
                    }

                    rules.push_back(std::move(made));
                    known = rules.end() - 1;
                }

                rule = &*known;

                if (atomSymmetry.oriented)
                {
                    shellNodes = rule->nodes;
                }
            }

            const std::size_t shellCount = reduced ? rule->unique.size() : shellNodes.size();
            rawProduct += shellCount;
            bool seen = false;

            for (std::pair<std::size_t, std::size_t>& entry : histogram)
            {
                if (entry.first == shellNodes.size())
                {
                    entry.second += 1;
                    seen = true;
                    break;
                }
            }

            if (!seen)
            {
                histogram.push_back({shellNodes.size(), 1});
            }

            BuildShellWindow(geometry, a, radius, scratch, scratch.window);

            for (std::size_t k = 0; k < shellCount; ++k)
            {
                const std::size_t t = reduced ? rule->unique[k].index : k;
                const std::size_t multiplicity =
                    reduced ? rule->unique[k].multiplicity * atomSymmetry.equivalentAtoms : 1;
                const std::array<double, 3>& node = shellNodes[t];
                const std::array<double, 3> position = {center[0] + radius * node[0],
                                                        center[1] + radius * node[1],
                                                        center[2] + radius * node[2]};
                const double nodeWeight = radialWeight * shellWeights[t];

                if (ownPartition)
                {
                    kept.push_back({position, nodeWeight, a, multiplicity});
                    continue;
                }

                const double weight =
                    nodeWeight * OwnerPartitionWeight(position, geometry, scratch, a);

                if (std::abs(weight) >= params.trimWeight)
                {
                    kept.push_back(
                        {position, weight * static_cast<double>(multiplicity), a, multiplicity});
                    record.atoms[a].retainedPoints += 1;
                }
            }
        }

        std::sort(histogram.begin(),
                  histogram.end(),
                  [](const std::pair<std::size_t, std::size_t>& left,
                     const std::pair<std::size_t, std::size_t>& right) {
                      return left.first < right.first;
                  });
        record.atoms[a].rawProductPoints = rawProduct;
    }

    if (ownPartition)
    {
        const Result<void> applied = ApplyPartitionFunction(geometry, params, kept);

        if (!applied)
        {
            return std::unexpected(applied.error());
        }

        for (const GridPoint& point : kept)
        {
            record.atoms[point.atom].retainedPoints += 1;
        }
    }

    std::vector<Block> blocks;
    std::size_t cursor = 0;
    const std::size_t count = kept.size();
    std::size_t remaining = count;

    // One bit per point, set while the point is free.
    std::vector<std::uint64_t> freeWords(count / 64 + 1, ~0ull);

    if (count % 64 != 0)
    {
        freeWords.back() &= (1ull << (count % 64)) - 1ull;
    }

    while (remaining > 0)
    {
        std::size_t seed = NextFree(freeWords, cursor, count);

        if (seed == count)
        {
            seed = NextFree(freeWords, 0, count);
        }

        Block block;
        std::array<double, 3> centroid = kept[seed].position;
        std::size_t centroidCount = 1;
        kept[seed].assigned = true;
        freeWords[seed >> 6] &= ~(1ull << (seed & 63));
        remaining -= 1;

        block.points.push_back(kept[seed].position);
        block.weights.push_back(kept[seed].weight);
        block.atomIndex.push_back(kept[seed].atom);

        if (reduced)
        {
            block.multiplicity.push_back(kept[seed].multiplicity);
        }

        while (block.points.size() < params.blockTarget && remaining > 0)
        {
            std::size_t best = count;
            double bestDistance = std::numeric_limits<double>::infinity();

            for (std::size_t probe = 0; probe < kCandidateCap && probe < count; ++probe)
            {
                if (++cursor == count)
                {
                    cursor = 0;
                }

                const GridPoint& candidate = kept[cursor];

                if (candidate.assigned)
                {
                    continue;
                }

                const double dx = candidate.position[0] - centroid[0];
                const double dy = candidate.position[1] - centroid[1];
                const double dz = candidate.position[2] - centroid[2];
                const double distanceSquared = dx * dx + dy * dy + dz * dz;

                if (distanceSquared < bestDistance)
                {
                    bestDistance = distanceSquared;
                    best = cursor;
                }
            }

            if (best == count)
            {
                break; // The remaining pool is out of this scan's reach; re-seed.
            }

            const GridPoint& chosen = kept[best];
            centroid = {(centroid[0] * centroidCount + chosen.position[0]) / (centroidCount + 1.0),
                        (centroid[1] * centroidCount + chosen.position[1]) / (centroidCount + 1.0),
                        (centroid[2] * centroidCount + chosen.position[2]) / (centroidCount + 1.0)};
            centroidCount += 1;
            kept[best].assigned = true;
            freeWords[best >> 6] &= ~(1ull << (best & 63));
            remaining -= 1;

            block.points.push_back(chosen.position);
            block.weights.push_back(chosen.weight);
            block.atomIndex.push_back(chosen.atom);

            if (reduced)
            {
                block.multiplicity.push_back(chosen.multiplicity);
            }
        }

        block.pointCount = block.points.size();
        blocks.push_back(std::move(block));
    }

    if (blocks.empty())
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    record.blockCount = blocks.size();
    record.totalRawPoints = 0;

    for (const AtomGridRecord& atom : record.atoms)
    {
        record.totalRawPoints += atom.rawProductPoints;
    }

    record.totalRetainedPoints = count;
    record.blockTarget = params.blockTarget;
    record.trimWeight = params.trimWeight;
    record.partition = params.partition;

    return BlockGrid(std::move(blocks), count, std::move(record));
}

BlockGrid::BlockGrid(std::vector<Block> blocks, std::size_t totalPoints, GridBuildRecord record) :
    _blocks(std::move(blocks)), _totalPoints(totalPoints), _record(std::move(record)) {}

Result<BlockGrid> BlockGrid::CreateFromBlocks(std::vector<Block> blocks) {
    if (blocks.empty())
    {
        return std::unexpected(ErrorCode::kInvalidArgument);
    }

    std::size_t total = 0;

    for (const Block& block : blocks)
    {
        if (block.pointCount == 0 || block.points.size() != block.pointCount ||
            block.weights.size() != block.pointCount ||
            block.atomIndex.size() != block.pointCount ||
            (!block.multiplicity.empty() && block.multiplicity.size() != block.pointCount) ||
            std::count(block.multiplicity.begin(), block.multiplicity.end(), 0u) != 0)
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }

        for (const std::array<double, 3>& point : block.points)
        {
            if (!std::isfinite(point[0]) || !std::isfinite(point[1]) || !std::isfinite(point[2]))
            {
                return std::unexpected(ErrorCode::kInvalidArgument);
            }
        }

        for (const double weight : block.weights)
        {
            if (!std::isfinite(weight))
            {
                return std::unexpected(ErrorCode::kInvalidArgument);
            }
        }

        total += block.pointCount;
    }

    GridBuildRecord record;
    record.imported = true;
    record.blockCount = blocks.size();
    record.totalRawPoints = total;
    record.totalRetainedPoints = total;
    return BlockGrid(std::move(blocks), total, std::move(record));
}

} // namespace excgrid
