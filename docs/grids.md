# Grids

A molecular integral is a sum over the points of a grid. excgrid places a grid around every atom and weights its points so that
the atoms share the space between them (Becke, 1988). The radial points follow Murray, Handy and Laming (1993), the angular
points Lebedev and Laikov (1999). The points of all atoms are then sorted into blocks of neighbouring points.

```cpp
#include <excgrid/grid.hpp>

const auto grid = excgrid::BlockGrid::Create(geometry);

for (const excgrid::Block& block : grid->Blocks()) {
    // block.points[i], block.weights[i], block.atomIndex[i] for i < block.pointCount
}
```

A block holds about 1024 points that lie close together, so only some of the basis functions matter in it. Decide this once
per block, compute the basis functions at its points, and use matrix products over the block. Blocks are also a good unit for
threads.

## Parameters

`GridParams` is the second argument of `Create`:

| Field | Default | Meaning |
| --- | --- | --- |
| `radialPoints` | 75 | Radial points of each atom |
| `angularPoints` | 302 | Angular points: 6, 14, 26, 38, 50, 74, 86, 110, 146, 170, 194, 230, 266, 302, 350 or 434 |
| `alpha`, `radialExponent` | 0.5, 2 | Radial map r = alpha (x / (1 − x))^radialExponent, in bohr |
| `trimWeight` | 10⁻¹⁵ | Points whose weight is smaller in magnitude are left out |
| `farthestPoint` | 64 | Points farther than this from every nucleus are left out, in bohr |
| `blockTarget` | 1024 | Points in a block |
| `partition` | `kDistanceSsf` | How atoms share the space, see below |
| `symmetry` | none | Symmetry operations of the molecule, see [Symmetry](#symmetry) |
| `partitionFunction` | none | A function that computes the weights instead of the library, see below |

`farthestPoint` matters only for basis functions that reach much farther than usual: a Gaussian function with the exponent 0.01
has fallen to 10⁻¹⁸ of its largest value at 64 bohr. Infinity keeps all points. The partition `kRadiusSumSsf` always keeps them.

The sets with 74, 230 and 266 angular points contain negative weights. Avoid them unless you need to reproduce a published
result.

### Partition

Both partitions use the smooth step of Stratmann, Scuseria and Frisch (1996). They differ in the length by which the position
between two atoms is measured.

- `kDistanceSsf` (default since 1.0) uses the distance of the two nuclei, as in the original publications, and moves the
  boundary towards the smaller atom (Treutler and Ahlrichs, 1995).
- `kRadiusSumSsf` uses the sum of the Bragg-Slater radii. It was the default before 1.0 and remains for reproducing earlier
  results. The step between the atoms is steeper, and the same number of points gives a larger error: for a model density of
  methane with the default grid, 4·10⁻⁴ electrons instead of 4·10⁻⁶.

### Time

The weight of a point depends only on the atoms around it, and excgrid finds them with neighbour lists and a tree. The time per
atom therefore stops growing once a molecule is larger than the distance up to which atoms matter. In a chain this happens at once.
In a compact cluster it is 50 to 100 bohr, because the weight of a point between the atoms then depends on up to about 2000 pairs.

| Molecule | Atoms | Milliseconds per atom |
| --- | --- | --- |
| Hydrocarbon chain | 96 | 4.1 |
| | 384 | 5.2 |
| | 3072 | 5.8 |
| Cluster of water molecules | 81 | 4.8 |
| | 375 | 9.7 |
| | 1536 | 16.5 |

One core of an Intel Xeon at 2.6 GHz, GCC 13, 75 radial and 26 angular points, for the weights and the blocks together. The time is
proportional to the number of angular points.

### Another partition

`partitionFunction` receives the kept points with the atoms that own them and multiplies the weights. With the default
distance partition, points beyond `farthestPoint` are left out before the callback; set `farthestPoint` to infinity if
the callback needs every point. excgrid itself has one such function, which does the work [on a GPU](gpu.md#grid-weights).
Your own function can use any other partition:

```cpp
params.partitionFunction = [](const excgrid::Geometry& geometry, excgrid::PartitionKind,
                              std::span<const std::array<double, 3>> points,
                              std::span<const std::size_t> owners,
                              std::span<double> weights) -> excgrid::Result<void> {
    // weights[i] *= share of atom owners[i] at points[i]; the shares of all atoms add up to 1
    return {};
};
```

The derivatives of the weights are always those of `partition`, so use them only with a function that computes the same weights.

## Levels

A level is a named size of the grid. Pass a set of levels with an assignment for each atom:

```cpp
#include <excgrid/grid_level.hpp>

const std::array<excgrid::GridLevelDefinition, 1> definitions = {{excgrid::kFinePrunedGridLevelDefinition}};
const std::array<excgrid::AtomGridLevel, 3> assignments = {{{0, 3}, {1, 3}, {2, 3}}};  // atom, level
const excgrid::GridLevelSet levels{definitions, assignments};
const auto grid = excgrid::BlockGrid::Create(water, {}, levels);
```

| Level | Definition | Points of each atom |
| --- | --- | --- |
| 1 | `kLegacyGridLevelDefinition` | 75 radial × 302 angular, the default |
| 2 | `kFineGridLevelDefinition` | 90 radial × 434 angular |
| 3 | `kFinePrunedGridLevelDefinition` | 90 radial, 86 to 434 angular depending on the distance from the nucleus |

Your own `GridLevelDefinition` can have any of the angular sizes and its own pruning, a list of `AngularRegion`. For every
group of elements (H and He, Li to Ne, heavier) it gives the angular points up to a distance in units of the Bragg-Slater
radius; the last region of a group ends at infinity.

`grid->BuildRecord()` returns what was built: levels, points before and after trimming, and the angular sizes used.

## Symmetry

Water has two mirror planes, so its grid consists of sets of four points where the density is the same. With the symmetry
operations in the grid parameters, excgrid keeps one point of each set and adds up their weights:

```cpp
excgrid::GridParams params;
params.symmetry.operations = {{1, 0, 0, 0, 1, 0, 0, 0, 1},     // identity
                              {-1, 0, 0, 0, 1, 0, 0, 0, 1},    // mirror plane yz
                              {1, 0, 0, 0, -1, 0, 0, 0, 1},    // mirror plane xz
                              {-1, 0, 0, 0, -1, 0, 0, 0, 1}};  // rotation by 180 degrees about z
params.symmetry.center = {0, 0, 0};                            // a point that all of them keep in place
const auto grid = excgrid::BlockGrid::Create(water, params);
```

Each operation is an orthogonal matrix, row by row. They must form a group: the product of two of them is in the list as well.
Every point group and every orientation of the molecule will do, and a subgroup too. excgrid does not search for the symmetry
of a molecule; that is the task of the calling program.

| Molecule | Group | Operations | Points without symmetry | Points with symmetry |
| --- | --- | --- | --- | --- |
| Water | C₂ᵥ | 4 | 58,822 | 16,011 |
| Ammonia | C₃ᵥ | 6 | 77,422 | 14,598 |
| Methane | T_d | 24 | 96,202 | 5,516 |
| Benzene | D₆ₕ | 24 | 226,168 | 10,671 |

**What to do with the results.** The energy is right as it stands, because all points of a set contribute the same. A matrix or a
vector is only complete after an average over the operations:

- potential matrix: V = (1/n) Σ D(g) V' D(g)ᵀ, where D(g) is the matrix of operation g in the basis functions,
- gradient: turn the vector of every atom with the operation, assign it to the image of the atom, and average.

The density must have the symmetry of the molecule. An open-shell solution can have a lower one; then use the operations
that it still has, or no symmetry. A Hessian and the response to a field need care, because a displacement or a field breaks
the symmetry; a full grid is always right.

`block.multiplicity[i]` is the number of points for which point i stands; the weights contain it already. Weight derivatives
contain it too.

**Orientation of the angular points.** The Lebedev rules have the symmetry of an octahedron. When the operations at an atom fit
to it, the points stay as they are, and the integrals are those of the full grid to the last few digits. Otherwise excgrid turns the angular
points of that atom so that as many operations as possible fit. The integrals then differ from those of the full grid within the
error of the grid. All atoms of a set of equivalent atoms must have the same level.

## Your own points

`BlockGrid::CreateFromBlocks(blocks)` takes points and weights from another source without changing them. It refuses an empty
list, arrays of different lengths and numbers that are not finite. `BuildRecord().imported` is then true. The derivatives
below need to know how a grid was built and refuse such blocks.

`BlockGrid::Create` also accepts a rule of your own for the angular points (`AngularRuleView`). `ValidateAngularRule` checks it.

## Derivatives in the nuclear coordinates

When an atom moves, its points move with it and all weights change. A gradient that neglects this does not agree with the
energy; for a Hessian the difference matters even more.

```cpp
#include <excgrid/grid_derivatives.hpp>

const auto provider =
    excgrid::CreateGridDerivativeProvider(geometry, params, excgrid::DerivativeOrder::kFirst);

excgrid::BlockSparseWeightDerivatives weights;
const auto status = (*provider)->EvaluateSparseWeights(block, 3 * geometry.atoms.size(), weights);
```

Pass the same parameters, and the same levels, as for the grid. Row i of the result, from `pointOffsets[i]` to
`pointOffsets[i + 1]`, lists the atoms on which the weight of point i depends, with three derivatives each. `Evaluate` returns
dense arrays, and with `DerivativeOrder::kSecond` also the second derivatives. For large molecules use `EvaluateSparseWeights`: the
size of the dense arrays grows with the number of atoms for every point.

A provider has working memory. Give every thread its own.

## Elements

Atoms from Z = 1 to 94 are supported. The radii are those of Slater (1964); the noble gases, At and Fr are not in his table
and have estimated values.
