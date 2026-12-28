#pragma once

// What the atom partition of PartitionKind::kDistanceSsf reads of a molecule: the neighbour
// lists and the tree of the atoms.  Their construction takes the time N log N.

#include "bragg_slater.hpp"
#include "excgrid/error.hpp"
#include "excgrid/geometry.hpp"
#include "partition_weight.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <limits>
#include <optional>
#include <span>
#include <vector>

namespace excgrid::internal {

/// The arrays behind a PartitionView.
struct PartitionTables {
    std::vector<PartitionAtom> atoms; ///< PartitionView::atoms.
    std::vector<NeighbourGroup> lists; ///< PartitionView::lists.
    std::vector<BoxGroup> boxes; ///< PartitionView::boxes.
    std::vector<double> shift; ///< PartitionView::shift.
    std::size_t groupsPerAtom = 0; ///< PartitionView::groupsPerAtom.
    std::size_t kinds = 0; ///< PartitionView::kinds.
    double plateau = 0.0; ///< PartitionView::plateau.
    double reach = 0.0; ///< PartitionView::reach.
    std::array<double, 3> origin{}; ///< PartitionView::origin.
    float slack = 0.0F; ///< Added to the radii of the boxes against rounding.

    /// \returns The addresses of these arrays.
    [[nodiscard]] PartitionView View() const noexcept {
        PartitionView view;
        view.atoms = atoms.data();
        view.lists = lists.data();
        view.boxes = boxes.data();
        view.shift = shift.data();
        view.groupsPerAtom = groupsPerAtom;
        view.kinds = kinds;
        view.plateau = plateau;
        view.reach = reach;
        std::copy(origin.begin(), origin.end(), view.origin);
        return view;
    }
};

// The |mu| beyond which the switch of a pair with the adjustment k >= 0 is one:
//     nu(-t; k) = -0.64,  t = 2 (0.64 + k) / (1 + sqrt(1 + 4 k (0.64 + k))).
inline double PartitionThreshold(double k) noexcept {
    const double sum = kSwitchEnd + k;
    return 2.0 * sum / (1.0 + std::sqrt(1.0 + 4.0 * k * sum));
}

// A box with its atoms while the tree is built.
struct PartitionBox {
    double center[3] = {0.0, 0.0, 0.0};
    double radius = 0.0;
    std::span<std::uint32_t> atoms;
    std::size_t longest = 0; // The direction of the longest side.
};

inline PartitionBox MakeBox(const std::vector<PartitionAtom>& all, std::span<std::uint32_t> atoms) {
    constexpr double kInfinity = std::numeric_limits<double>::infinity();
    std::array<double, 3> low{kInfinity, kInfinity, kInfinity};
    std::array<double, 3> high{-kInfinity, -kInfinity, -kInfinity};

    for (const std::uint32_t a : atoms)
    {
        for (std::size_t k = 0; k < 3; ++k)
        {
            low[k] = std::min(low[k], all[a].position[k]);
            high[k] = std::max(high[k], all[a].position[k]);
        }
    }

    PartitionBox box;
    box.atoms = atoms;

    for (std::size_t k = 0; k < 3; ++k)
    {
        box.center[k] = 0.5 * (low[k] + high[k]);
        box.longest = high[k] - low[k] > high[box.longest] - low[box.longest] ? k : box.longest;
    }

    for (const std::uint32_t a : atoms)
    {
        box.radius = std::max(box.radius, Distance(all[a].position, box.center));
    }

    return box;
}

inline void SetPlace(PartitionTables& tables,
                     std::size_t group,
                     std::size_t place,
                     const double* center,
                     double radius,
                     std::uint32_t index) {
    BoxGroup& boxes = tables.boxes[group];
    boxes.x[place] = static_cast<float>(center[0] - tables.origin[0]);
    boxes.y[place] = static_cast<float>(center[1] - tables.origin[1]);
    boxes.z[place] = static_cast<float>(center[2] - tables.origin[2]);
    boxes.radius[place] = static_cast<float>(radius) + tables.slack;
    boxes.index[place] = index;
}

// Adds the group of the atoms, or of eight boxes with them, and the groups inside.
inline std::uint32_t AddGroup(PartitionTables& tables, std::span<std::uint32_t> atoms) {
    const std::size_t index = tables.boxes.size();
    tables.boxes.emplace_back();

    if (atoms.size() <= kGroupSize)
    {
        tables.boxes[index].hasAtoms = true;
        tables.boxes[index].count = static_cast<std::uint32_t>(atoms.size());

        for (std::size_t i = 0; i < atoms.size(); ++i)
        {
            SetPlace(tables, index, i, tables.atoms[atoms[i]].position, 0.0, atoms[i]);
        }

        return static_cast<std::uint32_t>(index);
    }

    // Halves the box with the most atoms until there are eight.
    std::vector<PartitionBox> boxes{MakeBox(tables.atoms, atoms)};

    while (boxes.size() < kGroupSize)
    {
        const auto largest = std::max_element(
            boxes.begin(), boxes.end(), [](const PartitionBox& a, const PartitionBox& b) {
                return a.atoms.size() < b.atoms.size();
            });
        const PartitionBox box = *largest;

        if (box.atoms.size() <= kGroupSize)
        {
            break;
        }

        // Full groups on the left.
        const std::size_t groups = (box.atoms.size() + kGroupSize - 1) / kGroupSize;
        const std::size_t middle = groups / 2 * kGroupSize;
        std::nth_element(box.atoms.begin(),
                         box.atoms.begin() + static_cast<std::ptrdiff_t>(middle),
                         box.atoms.end(),
                         [&](std::uint32_t a, std::uint32_t b) {
                             const double xa = tables.atoms[a].position[box.longest];
                             const double xb = tables.atoms[b].position[box.longest];
                             return xa < xb || (xa == xb && a < b);
                         });
        *largest = MakeBox(tables.atoms, box.atoms.first(middle));
        boxes.push_back(MakeBox(tables.atoms, box.atoms.subspan(middle)));
    }

    tables.boxes[index].count = static_cast<std::uint32_t>(boxes.size());

    for (std::size_t i = 0; i < boxes.size(); ++i)
    {
        const std::uint32_t inside = AddGroup(tables, boxes[i].atoms);
        SetPlace(tables, index, i, boxes[i].center, boxes[i].radius, inside);
    }

    return static_cast<std::uint32_t>(index);
}

// Fills the neighbour list of atom a.
inline void MakeList(PartitionTables& tables, std::size_t a, std::vector<AtomAt>& heap) {
    constexpr double kInfinity = std::numeric_limits<double>::infinity();
    PartitionAtom& atom = tables.atoms[a];
    const std::size_t length = tables.groupsPerAtom * kGroupSize;
    // One neighbour more than the list has: the distance at which the list ends.
    const std::size_t wanted = std::min(length + 1, tables.atoms.size() - 1);
    const auto nearer = [](const AtomAt& x, const AtomAt& y) {
        return x.distance < y.distance || (x.distance == y.distance && x.atom < y.atom);
    };
    const PartitionView molecule = tables.View();
    heap.clear();
    WalkBoxes(
        molecule.boxes,
        [&](const BoxGroup& group) {
            const double limit = heap.size() < wanted ? kInfinity : heap.front().distance;
            return BoxTest<vector::NativePack>(molecule, atom.position, atom.position, limit, 0.0)(
                group);
        },
        [&](std::uint32_t b) {
            if (b == a)
            {
                return true;
            }

            const AtomAt found{Distance(atom.position, tables.atoms[b].position), b};

            if (heap.size() == wanted)
            {
                if (!nearer(found, heap.front()))
                {
                    return true;
                }

                std::pop_heap(heap.begin(), heap.end(), nearer);
                heap.pop_back();
            }

            heap.push_back(found);
            std::push_heap(heap.begin(), heap.end(), nearer);
            return true;
        });
    std::sort(heap.begin(), heap.end(), nearer);
    atom.neighbourDistance = heap.front().distance;
    atom.listEnd = wanted > length ? heap.back().distance : kInfinity;

    for (std::size_t first = 0; first < length; first += kGroupSize)
    {
        NeighbourGroup& group = tables.lists[(a * length + first) / kGroupSize];
        std::fill_n(group.x, kGroupSize, kFarAway);
        std::fill_n(group.y, kGroupSize, kFarAway);
        std::fill_n(group.z, kGroupSize, kFarAway);
        std::fill_n(group.inverse, kGroupSize, 1.0 / kFarAway);
        group.nearest = first < heap.size() ? heap[first].distance : kInfinity;

        for (std::size_t i = 0; i < kGroupSize && first + i < heap.size(); ++i)
        {
            const AtomAt& found = heap[first + i];

            if (found.distance >= atom.listEnd)
            {
                break;
            }

            const PartitionAtom& other = tables.atoms[found.atom];
            group.x[i] = other.position[0];
            group.y[i] = other.position[1];
            group.z[i] = other.position[2];
            group.inverse[i] = 1.0 / found.distance;
            group.shift[i] = tables.shift[atom.kind * tables.kinds + other.kind];
            group.atom[i] = found.atom;
        }
    }
}

/// Collects the tables of a molecule.
/// \returns The tables, kInvalidArgument if two atoms are at one place, or
///          kMissingBraggSlaterRadius.
[[nodiscard]] inline Result<PartitionTables> MakePartitionTables(const Geometry& geometry) {
    constexpr std::size_t kGroupsPerAtom = 4;
    constexpr double kInfinity = std::numeric_limits<double>::infinity();
    PartitionTables tables;
    const std::size_t count = geometry.atoms.size();
    std::vector<int> elements;
    std::vector<double> radius;
    tables.atoms.reserve(count);

    for (const Atom& atom : geometry.atoms)
    {
        const std::optional<double> r = BraggSlaterRadius(atom.atomicNumber);

        if (!r)
        {
            return std::unexpected(ErrorCode::kMissingBraggSlaterRadius);
        }

        const auto known = std::find(elements.begin(), elements.end(), atom.atomicNumber);
        PartitionAtom made{};
        std::copy(atom.position.begin(), atom.position.end(), made.position);
        made.kind = static_cast<std::uint32_t>(known - elements.begin());
        made.neighbourDistance = kInfinity;
        made.listEnd = kInfinity;
        tables.atoms.push_back(made);

        if (known == elements.end())
        {
            elements.push_back(atom.atomicNumber);
            radius.push_back(*r);
        }
    }

    // The size adjustment of Treutler and Ahlrichs, J. Chem. Phys. 102, 346 (1995).
    const std::size_t kinds = elements.size();
    tables.kinds = kinds;
    tables.shift.assign(kinds * kinds, 0.0);
    std::vector<double> threshold(kinds, PartitionThreshold(0.0));

    for (std::size_t a = 0; a < kinds; ++a)
    {
        for (std::size_t b = 0; b < kinds; ++b)
        {
            const double denominator = 4.0 * std::sqrt(radius[a]) * std::sqrt(radius[b]);
            const double shift = std::clamp((radius[b] - radius[a]) / denominator, -0.5, 0.5);
            tables.shift[a * kinds + b] = shift;
            threshold[a] = std::max(threshold[a], PartitionThreshold(std::max(shift, 0.0)));
        }

        tables.plateau = std::max(tables.plateau, threshold[a]);
    }

    tables.reach = (1.0 + tables.plateau) / (1.0 - tables.plateau) * kMargin;

    for (PartitionAtom& atom : tables.atoms)
    {
        atom.threshold = threshold[atom.kind];
    }

    std::vector<std::uint32_t> order(count);

    for (std::size_t a = 0; a < count; ++a)
    {
        order[a] = static_cast<std::uint32_t>(a);
    }

    const PartitionBox all = MakeBox(tables.atoms, order);
    std::copy_n(all.center, 3, tables.origin.begin());
    tables.slack = static_cast<float>(1e-6 * all.radius);
    AddGroup(tables, order);
    tables.groupsPerAtom = std::min(kGroupsPerAtom, (count - 1 + kGroupSize - 1) / kGroupSize);
    tables.lists.resize(count * tables.groupsPerAtom);
    std::vector<AtomAt> heap;

    for (std::size_t a = 0; a < count && count > 1; ++a)
    {
        MakeList(tables, a, heap);

        if (!(tables.atoms[a].neighbourDistance > 0.0))
        {
            return std::unexpected(ErrorCode::kInvalidArgument);
        }
    }

    return tables;
}

/// Tells whether an atom is nearer to the point than a distance.
[[nodiscard]] inline bool HasAtomWithin(const PartitionTables& tables,
                                        const std::array<double, 3>& point,
                                        double distance) {
    const BoxTest<vector::NativePack> test(
        tables.View(), point.data(), point.data(), distance, 0.0);
    return !WalkBoxes(tables.boxes.data(), test, [&](std::uint32_t a) {
        return !(Distance(point.data(), tables.atoms[a].position) < distance);
    });
}

/// Finds the atoms whose cells matter for the derivatives of a weight.  The other cells are
/// zero or below 1e-60.
/// \param cells Receives the atoms in ascending order.
inline void LiveCells(const PartitionTables& tables,
                      const std::array<double, 3>& point,
                      std::vector<std::uint32_t>& cells) {
    using Pack = vector::NativePack;
    constexpr double kNothing = 1e-60;
    constexpr double kInfinity = std::numeric_limits<double>::infinity();
    const PartitionView molecule = tables.View();
    cells.clear();
    const AtomAt nearest = NearestAtom<Pack>(molecule, point.data(), {kInfinity, 0});
    const double bound = tables.reach * nearest.distance;
    const BoxTest<Pack> test(molecule, point.data(), point.data(), bound, 0.0);
    WalkBoxes(molecule.boxes, test, [&](std::uint32_t a) {
        const double r = Distance(point.data(), tables.atoms[a].position);

        // The nearest atom has a cell in any case.
        if (r <= bound && CellValue<Pack>({molecule, point.data(), a, r}, kNothing) > 0.0)
        {
            cells.push_back(a);
        }

        return true;
    });
    std::sort(cells.begin(), cells.end());
}

/// Finds the atoms with a factor in a cell.
/// \param cell The atom of the cell.
/// \param atoms Receives the other atoms in ascending order: all whose factor is not one,
///        and a few more.
inline void CellAtoms(const PartitionTables& tables,
                      const std::array<double, 3>& point,
                      std::size_t cell,
                      std::vector<std::uint32_t>& atoms) {
    using Pack = vector::NativePack;
    const PartitionAtom& own = tables.atoms[cell];
    const double r = Distance(point.data(), own.position);
    const PartitionView molecule = tables.View();
    atoms.clear();
    const BoxTest<Pack> test(molecule, point.data(), own.position, r, own.threshold);
    WalkBoxes(molecule.boxes, test, [&](std::uint32_t b) {
        if (b != cell)
        {
            atoms.push_back(b);
        }

        return true;
    });
    std::sort(atoms.begin(), atoms.end());
}

} // namespace excgrid::internal
