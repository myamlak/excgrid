#pragma once

// The atom partition of PartitionKind::kDistanceSsf for one point, for a processor that
// has no memory to spare per point: it stores no distances. The operations and their
// order are those of src/block_grid.cpp, so the weights have the same bits.

#include <cmath>
#include <cstddef>

#if defined(__CUDACC__)
#define EXCGRID_PARTITION_INLINE __host__ __device__ __forceinline__
#else
#define EXCGRID_PARTITION_INLINE inline
#endif

namespace excgrid::device {

/// What the partition reads of a molecule. The four arrays have `count` entries.
struct PartitionMolecule {
    const double* positions = nullptr; ///< x, y, z of every atom, in Bohr.
    const double* radius = nullptr; ///< The Bragg-Slater radii.
    const double* sqrtRadius = nullptr; ///< Their square roots.
    const double* neighbourDistance = nullptr; ///< The distance to the nearest other atom.
    std::size_t count = 0; ///< The number of atoms.
    double plateau = 0.0; ///< The largest |mu| for which a switch is not constant.
    double reach = 0.0; ///< (1 + plateau) / (1 - plateau).
};

EXCGRID_PARTITION_INLINE double AtomDistance(
    const PartitionMolecule& molecule, std::size_t atom, double x, double y, double z) noexcept {
    const double dx = x - molecule.positions[3 * atom];
    const double dy = y - molecule.positions[3 * atom + 1];
    const double dz = z - molecule.positions[3 * atom + 2];
    return ::sqrt(dx * dx + dy * dy + dz * dz);
}

/// The switch of cell a against atom b; rA and rB are the distances from the point.
EXCGRID_PARTITION_INLINE double CellSwitch(const PartitionMolecule& molecule,
                                           std::size_t a,
                                           std::size_t b,
                                           double rA,
                                           double rB) noexcept {
    constexpr double kSwitchWindow = 0.64;
    const double* const positions = molecule.positions;
    // The first atom of a pair is the one with the smaller index, as in the table of pairs.
    const std::size_t first = a < b ? a : b;
    const std::size_t second = a < b ? b : a;
    const double dx = positions[3 * first] - positions[3 * second];
    const double dy = positions[3 * first + 1] - positions[3 * second + 1];
    const double dz = positions[3 * first + 2] - positions[3 * second + 2];
    double shift = (molecule.radius[second] - molecule.radius[first]) /
                   (4.0 * molecule.sqrtRadius[first] * molecule.sqrtRadius[second]);
    shift = shift < -0.5 ? -0.5 : (shift > 0.5 ? 0.5 : shift);
    shift = a < b ? shift : -shift;

    const double mu = (rA - rB) / ::sqrt(dx * dx + dy * dy + dz * dz);
    const double nu = mu + shift * (1.0 - mu * mu);

    if (nu >= kSwitchWindow)
    {
        return 0.0;
    }

    if (nu <= -kSwitchWindow)
    {
        return 1.0;
    }

    const double t = nu / kSwitchWindow;
    const double t2 = t * t;
    return 0.5 * (1.0 - t * (35.0 - t2 * (35.0 - t2 * (21.0 - 5.0 * t2))) / 16.0);
}

/// The share of atom `owner` in the point (x, y, z).
EXCGRID_PARTITION_INLINE double PartitionWeight(
    const PartitionMolecule& molecule, std::size_t owner, double x, double y, double z) noexcept {
    if (molecule.count == 1)
    {
        return 1.0;
    }

    double nearest = 0.0;
    std::size_t nearestAtom = 0;

    for (std::size_t a = 0; a < molecule.count; ++a)
    {
        const double r = AtomDistance(molecule, a, x, y, z);

        if (a == 0 || r < nearest)
        {
            nearest = r;
            nearestAtom = a;
        }
    }

    // Close to a nucleus the point belongs to its atom alone.
    if (nearest <= 0.5 * (1.0 - molecule.plateau) * molecule.neighbourDistance[nearestAtom])
    {
        return owner == nearestAtom ? 1.0 : 0.0;
    }

    double ownerWeight = 0.0;
    double total = 0.0;

    // The owner first: its weight is zero at many points.
    for (std::size_t step = 0; step <= molecule.count; ++step)
    {
        const std::size_t a = step == 0 ? owner : step - 1;
        double weight = 0.0;

        if (step > 0 && a == owner)
        {
            total += ownerWeight;
            continue;
        }

        const double rA = AtomDistance(molecule, a, x, y, z);

        if (rA < molecule.reach * nearest)
        {
            weight = 1.0;

            for (std::size_t b = 0; b < molecule.count && weight != 0.0; ++b)
            {
                if (b == a)
                {
                    continue;
                }

                const double rB = AtomDistance(molecule, b, x, y, z);

                if (rB < molecule.reach * rA)
                {
                    weight *= CellSwitch(molecule, a, b, rA, rB);
                }
            }
        }

        if (step > 0)
        {
            total += weight;
        } else if (weight == 0.0)
        {
            return 0.0;
        } else
        {
            ownerWeight = weight;
        }
    }

    return ownerWeight / total;
}

} // namespace excgrid::device
