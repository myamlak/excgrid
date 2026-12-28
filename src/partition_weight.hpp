#pragma once

// The atom partition of PartitionKind::kDistanceSsf at one point, for the processor and for
// the GPU.
//
// The cell of atom a is the product of s(nu_ab) over all other atoms b, and the share of a in
// a point is its cell divided by the sum of all cells.  Few of the factors matter.  With the
// threshold t of a pair,
//
//   s(nu_ab) = 1   where r_b >= r_a + t R_ab, so for every b with R_ab >= 2 r_a / (1 - t),
//   s(nu_ab) = 0   where r_a >= r_b + t R_ab,
//
// and cells that are too small to change the sum are left out.  A cell starts with the list of
// the nearest neighbours of its atom, which ends most cells; a tree of the atoms finds the
// other factors.  The time for a point then does not depend on the size of the molecule, once
// it is larger than the reach of the cells.

#include "excgrid/vector/pack.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>

#if defined(__CUDACC__)
#define EXCGRID_PARTITION_FUNCTION __host__ __device__ inline
#else
#include <bit>
#define EXCGRID_PARTITION_FUNCTION inline
#endif

namespace excgrid::internal {

/// The switch is constant for |nu| >= this value.
inline constexpr double kSwitchEnd = 0.64;

/// The number of atoms that are evaluated together.
inline constexpr std::size_t kGroupSize = 8;

/// The coordinates of an unused place of a group, in Bohr.  The factor there is one.
inline constexpr double kFarAway = 1e100;

/// Bounds are widened by this factor against rounding.
inline constexpr double kMargin = 1.0 + 1e-12;

/// Eight neighbours of one atom a.  An unused place has a position far away.
struct NeighbourGroup {
    double x[kGroupSize]; ///< The positions, in Bohr.
    double y[kGroupSize];
    double z[kGroupSize];
    double inverse[kGroupSize]; ///< 1 / R_ab.
    double shift[kGroupSize]; ///< k_ab.
    std::uint32_t atom[kGroupSize]; ///< The atoms b.
    double nearest; ///< The smallest R_ab of the group.
};

/// Eight boxes, or eight atoms, that are tested together.  The boxes are spheres around their
/// atoms; an atom is a sphere of radius zero.  Unused places are at the end.  Single
/// precision is enough, because the test only decides which factors are computed.
struct BoxGroup {
    float x[kGroupSize]; ///< The centers less PartitionView::origin, in Bohr.
    float y[kGroupSize];
    float z[kGroupSize];
    float radius[kGroupSize]; ///< The radii.
    std::uint32_t index[kGroupSize]; ///< The groups inside, or the atoms.
    std::uint32_t count; ///< The number of places in use.
    bool hasAtoms; ///< Whether these are atoms.
};

/// What the partition reads of one atom.
struct PartitionAtom {
    double position[3]; ///< The position, in Bohr.
    double threshold; ///< The largest threshold t of its pairs.
    double neighbourDistance; ///< The distance to the nearest other atom.
    double listEnd; ///< The list has every atom nearer than this.
    std::uint32_t kind; ///< The number of its element.
};

/// What the partition reads of a molecule.
struct PartitionView {
    const PartitionAtom* atoms = nullptr; ///< The atoms.
    const NeighbourGroup* lists = nullptr; ///< The lists, groupsPerAtom groups for each atom.
    const BoxGroup* boxes = nullptr; ///< The tree; the first group is its root.
    const double* shift = nullptr; ///< k_ab by the kinds of a and b, kinds x kinds.
    std::size_t groupsPerAtom = 0; ///< The length of a list.
    std::size_t kinds = 0; ///< The number of different elements.
    double plateau = 0.0; ///< The largest threshold t of the molecule.
    double reach = 0.0; ///< (1 + plateau) / (1 - plateau).
    double origin[3] = {0.0, 0.0, 0.0}; ///< The middle of the molecule.
};

/// An atom and its distance from a point.
struct AtomAt {
    double distance = 0.0; ///< The distance, in Bohr.
    std::uint32_t atom = 0; ///< The atom.
};

EXCGRID_PARTITION_FUNCTION double Distance(const double* a, const double* b) noexcept {
    const double dx = a[0] - b[0];
    const double dy = a[1] - b[1];
    const double dz = a[2] - b[2];
    return ::sqrt(dx * dx + dy * dy + dz * dz);
}

/// The places of a group that can have an atom b with r_b < distance + slope R_ab, where a is
/// the atom at own.  With b = c + d in a box around c with the radius q,
///
///   r_b >= r_c + d r_c/|r_c|   and   R_ab <= R_c + d R_c/|R_c| + q^2 / (2 R_c),
///
/// so r_b - slope R_ab is at least r_c - slope R_c - g q - slope q^2 / (2 R_c), where g is the
/// length of the difference of the two directions, the second times the slope.  Behind the
/// atom this is much sharper than the triangle inequality, which is used near it.
template <class Pack> class BoxTest {
public:
    EXCGRID_PARTITION_FUNCTION BoxTest(const PartitionView& molecule,
                                       const double* point,
                                       const double* own,
                                       double distance,
                                       double slope) noexcept :
        _distance(static_cast<float>(distance)), _slope(static_cast<float>(slope)) {
        for (int k = 0; k < 3; ++k)
        {
            _point[k] = static_cast<float>(point[k] - molecule.origin[k]);
            _own[k] = static_cast<float>(own[k] - molecule.origin[k]);
        }
    }

    /// Returns one bit for each place.
    EXCGRID_PARTITION_FUNCTION std::uint32_t operator()(const BoxGroup& group) const noexcept {
#if defined(EXCGRID_VECTOR_HAS_SSE2)
        if constexpr (Pack::kWidth > 1)
        {
            return TestFour(group, 0) | TestFour(group, 4) << 4;
        }
        else
#endif
        {
            std::uint32_t chosen = 0;

            for (std::size_t i = 0; i < group.count; ++i)
            {
                const float px = _point[0] - group.x[i];
                const float py = _point[1] - group.y[i];
                const float pz = _point[2] - group.z[i];
                const float ox = _own[0] - group.x[i];
                const float oy = _own[1] - group.y[i];
                const float oz = _own[2] - group.z[i];
                const float r = ::sqrtf(px * px + py * py + pz * pz);
                const float pair = ::sqrtf(ox * ox + oy * oy + oz * oz);
                const float q = group.radius[i];
                const float cosine = (px * ox + py * oy + pz * oz) / (r * pair);
                const float turn = 1.0F + _slope * _slope + 4.0F * kRounding - 2.0F * _slope * cosine;
                const float sharp = q * (::sqrtf(turn) + 0.5F * _slope * q / pair);
                const float wide = q + _slope * q;
                const float change = sharp < wide ? sharp : wide; // Also where sharp is no number.
                const float bound = (1.0F + kRounding) * (_distance + _slope * pair + change);
                chosen |= r < bound ? 1U << i : 0U;
            }

            return chosen;
        }
    }

private:
    // Covers the rounding and the approximate roots, whose relative error is below 4e-4.
    static constexpr float kRounding = 1e-3F;

#if defined(EXCGRID_VECTOR_HAS_SSE2)
    static __m128 Dot(__m128 ax, __m128 ay, __m128 az, __m128 bx, __m128 by, __m128 bz) noexcept {
        return _mm_add_ps(_mm_add_ps(_mm_mul_ps(ax, bx), _mm_mul_ps(ay, by)), _mm_mul_ps(az, bz));
    }

    std::uint32_t TestFour(const BoxGroup& group, std::size_t i) const noexcept {
        const __m128 slope = _mm_set1_ps(_slope);
        const __m128 x = _mm_loadu_ps(group.x + i);
        const __m128 y = _mm_loadu_ps(group.y + i);
        const __m128 z = _mm_loadu_ps(group.z + i);
        const __m128 px = _mm_sub_ps(_mm_set1_ps(_point[0]), x);
        const __m128 py = _mm_sub_ps(_mm_set1_ps(_point[1]), y);
        const __m128 pz = _mm_sub_ps(_mm_set1_ps(_point[2]), z);
        const __m128 ox = _mm_sub_ps(_mm_set1_ps(_own[0]), x);
        const __m128 oy = _mm_sub_ps(_mm_set1_ps(_own[1]), y);
        const __m128 oz = _mm_sub_ps(_mm_set1_ps(_own[2]), z);
        const __m128 square = Dot(px, py, pz, px, py, pz);
        const __m128 pairSquare = Dot(ox, oy, oz, ox, oy, oz);
        const __m128 inverse = _mm_rsqrt_ps(square);
        const __m128 pairInverse = _mm_rsqrt_ps(pairSquare);
        const __m128 r = _mm_mul_ps(square, inverse);
        const __m128 pair = _mm_mul_ps(pairSquare, pairInverse);
        const __m128 q = _mm_loadu_ps(group.radius + i);
        const __m128 scaled = _mm_mul_ps(slope, q);
        const __m128 cosine =
            _mm_mul_ps(Dot(px, py, pz, ox, oy, oz), _mm_mul_ps(inverse, pairInverse));
        const __m128 turn = _mm_sub_ps(_mm_set1_ps(1.0F + _slope * _slope + 4.0F * kRounding),
                                       _mm_mul_ps(_mm_set1_ps(2.0F * _slope), cosine));
        const __m128 sharp =
            _mm_mul_ps(q,
                       _mm_add_ps(_mm_mul_ps(turn, _mm_rsqrt_ps(turn)),
                                  _mm_mul_ps(_mm_mul_ps(_mm_set1_ps(0.5F), scaled), pairInverse)));
        const __m128 change = _mm_min_ps(sharp, _mm_add_ps(q, scaled));
        const __m128 limit = _mm_add_ps(_mm_set1_ps(_distance), _mm_mul_ps(slope, pair));
        const __m128 bound = _mm_mul_ps(_mm_set1_ps(1.0F + kRounding), _mm_add_ps(limit, change));
        // Also chosen where a center is at the point or at the atom and there is no number.
        return static_cast<std::uint32_t>(_mm_movemask_ps(_mm_cmpnge_ps(r, bound)));
    }
#endif

    float _point[3];
    float _own[3];
    float _distance;
    float _slope;
};

/// The place of the lowest bit that is set.
EXCGRID_PARTITION_FUNCTION std::uint32_t LowestBit(std::uint32_t bits) noexcept {
#if defined(__CUDA_ARCH__)
    return static_cast<std::uint32_t>(__ffs(static_cast<int>(bits)) - 1);
#elif defined(__CUDACC__)
    std::uint32_t place = 0;

    for (; (bits >> place & 1U) == 0U; ++place)
    {
    }

    return place;
#else
    return static_cast<std::uint32_t>(std::countr_zero(bits));
#endif
}

/// Calls visit(atom) for the atoms of all places that test(group) chooses, until visit returns
/// false.  The order of the atoms does not depend on the test.
/// \returns False if visit did.
template <class Test, class Visit>
EXCGRID_PARTITION_FUNCTION bool WalkBoxes(const BoxGroup* boxes,
                                          const Test& test,
                                          const Visit& visit) {
    // A level leaves at most seven groups behind and has at least four times as many groups
    // as the one above, so 16 levels are enough for every number of atoms.
    std::uint32_t open[7 * 16 + 1];
    std::size_t count = 1;
    open[0] = 0;

    while (count > 0)
    {
        const BoxGroup& group = boxes[open[--count]];
        std::uint32_t chosen = test(group) & ((1U << group.count) - 1U);

        for (; chosen != 0; chosen &= chosen - 1)
        {
            const std::uint32_t index = group.index[LowestBit(chosen)];

            if (!group.hasAtoms)
            {
                open[count++] = index;
            } else if (!visit(index))
            { return false; }
        }
    }

    return true;
}

/// The switching function of Stratmann, Scuseria and Frisch, Chem. Phys. Lett. 257, 213
/// (1996): 0 for nu >= a, 1 for nu <= -a, else 0.5 (1 - z(t)), t = nu / a,
///     z(t) = t(35 - t^2(35 - t^2(21 - 5 t^2)))/16,
/// written as (1 - t)^4 (16 + 29 t + 20 t^2 + 5 t^3) / 32, which keeps its digits where it is
/// small.  It is exact at |t| = 1, so a limited t gives exactly 0 and 1.
template <class Pack> EXCGRID_VECTOR_INLINE Pack PairSwitch(Pack mu, Pack shift) noexcept {
    const Pack nu = mu + shift * (Pack(1.0) - mu * mu);
    const Pack t = Max(Min(nu * Pack(1.0 / kSwitchEnd), Pack(1.0)), Pack(-1.0));
    const Pack rest = Pack(1.0) - t;
    const Pack square = rest * rest;
    const Pack cubic = ((Pack(5.0) * t + Pack(20.0)) * t + Pack(29.0)) * t + Pack(16.0);
    return square * square * cubic * Pack(0.03125);
}

/// The distances of a point from kWidth atoms.
template <class Pack>
EXCGRID_VECTOR_INLINE Pack
Distances(const double* point, const double* x, const double* y, const double* z) noexcept {
    const Pack dx = Pack(point[0]) - Pack::Load(x);
    const Pack dy = Pack(point[1]) - Pack::Load(y);
    const Pack dz = Pack(point[2]) - Pack::Load(z);
    return Sqrt(dx * dx + dy * dy + dz * dz);
}

/// Multiplies in the order of the atoms.  A factor of one changes nothing, so the result does
/// not depend on which of these were computed.
EXCGRID_PARTITION_FUNCTION double Multiply(double product, const double* factors) noexcept {
    for (std::size_t i = 0; i < kGroupSize; ++i)
    {
        product *= factors[i];
    }

    return product;
}

/// The point and the cell whose factors are computed.
struct CellAt {
    const PartitionView& molecule; ///< The molecule.
    const double* point; ///< The point.
    std::size_t atom; ///< The atom of the cell.
    double distance; ///< Its distance from the point.
};

/// The atoms beyond the list of a cell, collected until there are eight.
template <class Pack> class FarAtoms {
public:
    explicit EXCGRID_PARTITION_FUNCTION FarAtoms(const CellAt& cell) noexcept :
        _cell(cell), _own(cell.molecule.atoms[cell.atom]),
        _shifts(cell.molecule.shift + _own.kind * cell.molecule.kinds) {
        Clear();
    }

    /// Returns whether there are eight.
    EXCGRID_PARTITION_FUNCTION bool Add(std::uint32_t b) noexcept {
        const PartitionAtom& atom = _cell.molecule.atoms[b];
        _x[_count] = atom.position[0];
        _y[_count] = atom.position[1];
        _z[_count] = atom.position[2];
        _shift[_count] = _shifts[atom.kind];
        return ++_count == kGroupSize;
    }

    /// Multiplies the product with their factors.  The factor is one for the atoms of the list
    /// and for the atom of the cell itself.
    EXCGRID_PARTITION_FUNCTION double MultiplyAll(double product) noexcept {
        double factors[kGroupSize];

        for (std::size_t i = 0; i < kGroupSize; i += Pack::kWidth)
        {
            const Pack r = Distances<Pack>(_cell.point, _x + i, _y + i, _z + i);
            const Pack pair = Distances<Pack>(_own.position, _x + i, _y + i, _z + i);
            const Pack mu = (Pack(_cell.distance) - r) * (Pack(1.0) / pair);
            const Pack value = PairSwitch(mu, Pack::Load(_shift + i));
            Select(pair < Pack(_own.listEnd), Pack(1.0), value).Store(factors + i);
        }

        Clear();
        return Multiply(product, factors);
    }

private:
    EXCGRID_PARTITION_FUNCTION void Clear() noexcept {
        for (std::size_t i = 0; i < kGroupSize; ++i)
        {
            _x[i] = kFarAway;
            _y[i] = kFarAway;
            _z[i] = kFarAway;
            _shift[i] = 0.0;
        }

        _count = 0;
    }

    const CellAt& _cell;
    const PartitionAtom& _own;
    const double* _shifts;
    double _x[kGroupSize];
    double _y[kGroupSize];
    double _z[kGroupSize];
    double _shift[kGroupSize];
    std::size_t _count;
};

/// The factors of a cell for the atoms of its list.
/// \param stopBelow A product that is not larger is returned as zero.
/// \param done Receives whether all other factors are one.
/// \param visit Is called with the atoms of a group and their distances from the point.
template <class Pack, class Visit>
EXCGRID_PARTITION_FUNCTION double ListProduct(const CellAt& cell,
                                              double stopBelow,
                                              bool& done,
                                              const Visit& visit) {
    const PartitionView& molecule = cell.molecule;
    const PartitionAtom& own = molecule.atoms[cell.atom];
    // Beyond this distance from the atom every factor is one, because |R_ab - r_a| <= r_b.
    const double limit = 2.0 * cell.distance / (1.0 - own.threshold) * kMargin;
    double product = 1.0;
    done = true;

    for (std::size_t g = 0; g < molecule.groupsPerAtom; ++g)
    {
        const NeighbourGroup& group = molecule.lists[cell.atom * molecule.groupsPerAtom + g];

        if (group.nearest > limit)
        {
            return product;
        }

        double factors[kGroupSize];
        double distances[kGroupSize];

        for (std::size_t i = 0; i < kGroupSize; i += Pack::kWidth)
        {
            const Pack r = Distances<Pack>(cell.point, group.x + i, group.y + i, group.z + i);
            const Pack mu = (Pack(cell.distance) - r) * Pack::Load(group.inverse + i);
            PairSwitch(mu, Pack::Load(group.shift + i)).Store(factors + i);
            r.Store(distances + i);
        }

        visit(group.atom, distances);
        product = Multiply(product, factors);

        if (!(product > stopBelow))
        {
            return 0.0;
        }
    }

    done = own.listEnd > limit;
    return product;
}

/// Multiplies the product with the factors for the atoms beyond the list.
template <class Pack>
EXCGRID_PARTITION_FUNCTION double BoxProduct(const CellAt& cell, double product, double stopBelow) {
    const PartitionAtom& own = cell.molecule.atoms[cell.atom];
    FarAtoms<Pack> atoms(cell);
    const BoxTest<Pack> test(cell.molecule, cell.point, own.position, cell.distance, own.threshold);
    const bool alive = WalkBoxes(cell.molecule.boxes, test, [&](std::uint32_t b) {
        if (!atoms.Add(b))
        {
            return true;
        }

        product = atoms.MultiplyAll(product);
        return product > stopBelow;
    });

    if (!alive)
    {
        return 0.0;
    }

    product = atoms.MultiplyAll(product);
    return product > stopBelow ? product : 0.0;
}

/// The product of a cell; one that is not larger than stopBelow counts as zero.
template <class Pack>
EXCGRID_PARTITION_FUNCTION double CellValue(const CellAt& cell, double stopBelow) {
    bool done = true;
    const double product =
        ListProduct<Pack>(cell, stopBelow, done, [](const std::uint32_t*, const double*) {});
    return done ? product : BoxProduct<Pack>(cell, product, stopBelow);
}

/// The atom nearest to the point, or the given one if none is nearer.
template <class Pack>
EXCGRID_PARTITION_FUNCTION AtomAt NearestAtom(const PartitionView& molecule,
                                              const double* point,
                                              AtomAt nearest) {
    WalkBoxes(
        molecule.boxes,
        [&](const BoxGroup& group) {
            return BoxTest<Pack>(molecule, point, point, nearest.distance, 0.0)(group);
        },
        [&](std::uint32_t b) {
            const double r = Distance(point, molecule.atoms[b].position);

            if (r < nearest.distance)
            {
                nearest.distance = r;
                nearest.atom = b;
            }

            return true;
        });
    return nearest;
}

/// The share of an atom in a point.
/// \param molecule The molecule.
/// \param point The point, in Bohr.
/// \param owner The atom.
/// \param negligible A share below this value may be returned as zero.
/// \returns w_owner / sum_c w_c.
template <class Pack>
EXCGRID_PARTITION_FUNCTION double OwnerWeight(const PartitionView& molecule,
                                              const double* point,
                                              std::size_t owner,
                                              double negligible) {
    // A cell this much smaller than the sum of the others does not change it.
    constexpr double kNegligible = 1e-18;
    const PartitionAtom& atom = molecule.atoms[owner];
    const CellAt cell{molecule, point, owner, Distance(point, atom.position)};

    // Close to its nucleus the point belongs to the atom alone.
    if (cell.distance <= 0.5 * (1.0 - molecule.plateau) * atom.neighbourDistance)
    {
        return 1.0;
    }

    AtomAt nearest{cell.distance, static_cast<std::uint32_t>(owner)};
    // The neighbours of the owner end its cell at most points.
    bool done = true;
    double own = ListProduct<Pack>(
        cell, 0.0, done, [&](const std::uint32_t* atoms, const double* distances) {
            for (std::size_t i = 0; i < kGroupSize; ++i)
            {
                if (distances[i] < nearest.distance)
                {
                    nearest.distance = distances[i];
                    nearest.atom = atoms[i];
                }
            }
        });

    if (own == 0.0)
    {
        return 0.0;
    }

    if (atom.listEnd <= 2.0 * cell.distance * kMargin)
    {
        nearest = NearestAtom<Pack>(molecule, point, nearest);
    }

    // The sum of the cells is at least the cell of the nearest atom.
    const double nearestCell =
        nearest.atom == owner
            ? 0.0
            : CellValue<Pack>({molecule, point, nearest.atom, nearest.distance}, 0.0);

    if (!done)
    {
        own = BoxProduct<Pack>(cell, own, negligible * nearestCell);
    }

    if (!(own > negligible * nearestCell))
    {
        return 0.0;
    }

    double total = own + nearestCell;
    const double stopBelow = kNegligible * total;
    const PartitionAtom& nearestOne = molecule.atoms[nearest.atom];
    const double bound = molecule.reach * nearest.distance;
    const BoxTest<Pack> test(molecule, point, point, bound, 0.0);
    WalkBoxes(molecule.boxes, test, [&](std::uint32_t a) {
        const PartitionAtom& other = molecule.atoms[a];
        const double r = Distance(point, other.position);

        if (r >= bound || a == owner || a == nearest.atom)
        {
            return true;
        }

        // The nearest atom ends most of the other cells.
        const double mu = (r - nearest.distance) / Distance(other.position, nearestOne.position);
        const double shift = molecule.shift[other.kind * molecule.kinds + nearestOne.kind];

        if (mu + shift * (1.0 - mu * mu) < kSwitchEnd)
        {
            total += CellValue<Pack>({molecule, point, a, r}, stopBelow);
        }

        return true;
    });
    return own / total;
}

} // namespace excgrid::internal
