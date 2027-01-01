# excgrid

[![CI](https://github.com/myamlak/excgrid/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/myamlak/excgrid/actions/workflows/ci.yml)
[![license](https://img.shields.io/badge/license-BSD--3--Clause-blue)](LICENSE)
[![version](https://img.shields.io/github/v/tag/myamlak/excgrid?label=version)](https://github.com/myamlak/excgrid/tags)

`excgrid` is a C++23 library for the parts of density functional theory that do not depend on a basis set: integration
grids for molecules, exchange-correlation functionals, and dispersion corrections. The calling program supplies the
electron density. The library needs nothing but the C++ standard library.

- **Grids.** Atom-centred grids for the elements up to Z = 94, pruned or not, in compact blocks of points, with the
  first and second derivatives of points and weights in the nuclear coordinates.
- **Symmetry.** With the symmetry operations of a molecule, for any point group and orientation, a grid has up to
  20 times fewer points.
- **Functionals.** 494 functionals from LDA to meta-GGA and range-separated hybrids, with first, second and third
  derivatives, [compared with Libxc](docs/accuracy.md) in CI.
- **Speed.** Vector code for SSE2, AVX2, AVX-512 and NEON, chosen at run time: PBE takes 48 ns per point on one core with AVX2. The
  same source runs on [NVIDIA GPUs](docs/gpu.md). The results have the same bits everywhere.
- **Your own functional.** Write the energy density in about ten lines; derivatives, vector code and GPU code follow. The
  functionals are also a [header-only library](docs/own-functionals.md).
- **Dispersion.** D3 and D4 with analytic gradients and Hessians, including the response of the D4 charges.
- **Guaranteed bounds.** For LDA and PBE, intervals that contain the exact value of the energy density and its
  derivatives, and [bounds on what a quadratic model of the energy neglects](docs/bounds.md).
- **Errors have names.** Input outside the domain of a formula is refused with a status, not answered with NaN or zero.

**Contents:** [Quick start](#quick-start) · [Functionals](#functionals) · [How to](#how-to) ·
[Supported platforms](#supported-platforms) · [Questions and answers](#questions-and-answers) ·
[Documentation](#documentation)

## Quick start

Add the library to a CMake project:

```cmake
include(FetchContent)
FetchContent_Declare(excgrid GIT_REPOSITORY https://github.com/myamlak/excgrid.git GIT_SHALLOW ON GIT_TAG v1.3.0)
FetchContent_MakeAvailable(excgrid)
target_link_libraries(my_program PRIVATE excgrid::grid excgrid::xc)
```

The exchange energy of the hydrogen atom in the local density approximation:

```cpp
#include <excgrid/grid.hpp>
#include <excgrid/kernel.hpp>

#include <cmath>
#include <cstdio>
#include <numbers>

int main() {
    using excgrid::Component;

    excgrid::Geometry geometry;
    geometry.atoms = {{1, {0.0, 0.0, 0.0}}}; // atomic number, position in bohr

    const auto grid = excgrid::BlockGrid::Create(geometry);
    const auto functional = excgrid::ResolveFunctional("slater", {});

    if (!grid || !functional) {
        return 1;
    }

    double energy = 0.0;

    for (const excgrid::Block& block : grid->Blocks()) {
        for (std::size_t i = 0; i < block.pointCount; ++i) {
            const auto [x, y, z] = block.points[i];
            const double density = std::exp(-2.0 * std::hypot(x, y, z)) / std::numbers::pi;

            excgrid::PointInputs inputs;
            inputs.Set(Component::RhoA, 0.5 * density); // spin up
            inputs.Set(Component::RhoB, 0.5 * density); // spin down

            excgrid::PointResult result;

            if ((*functional)->EvaluatePointChecked(inputs, result) != excgrid::KernelStatus::kOk) {
                return 1;
            }

            energy += block.weights[i] * result.exc;
        }
    }

    std::printf("E_x = %.6f hartree\n", energy); // -0.212742
}
```

In a real calculation only the density changes: it comes from the orbitals of the calling program.
[Getting started](docs/getting-started.md) covers installation, a git submodule and the CMake options.

## Functionals

The common functionals:

| | Names |
| --- | --- |
| **LDA** | `slater`, `vwn3`, `vwn5`, `pw92`, `svwn`, `spw92` |
| **GGA** | `pbe`, `revpbe`, `rpbe`, `pbesol`, `pw91`, `mpw91` |
| **Global hybrids** | `b3lyp`, `pbe0`, `b3pw91`, `b3p86`, `mpw1pw91`, `bhandhlyp` |
| **Range-separated hybrids** | `cam_b3lyp`, `lc_blyp` |
| **Meta-GGA** | `tpss`, `r2scan`, `scan` |
| **Exchange or correlation alone** | `becke88`, `sr_becke88_w033`, `pbe_x`, `revpbe_x`, `rpbe_x`, `pbesol_x`, `pw91_x`, `mpw91_x`, `lyp`, `pbe_c`, `pw91_c`, `p86`, `tpss_x`, `tpss_c`, `r2scan_x`, `r2scan_c`, `scan_x`, `scan_c`, `tau_x` |

`b3lyp` contains VWN5, as in ORCA and GAMESS; Gaussian and Libxc use VWN3.
[Functionals](docs/functionals.md) gives the composition of each one.

The [list of functionals](docs/functional-list.md) has 452 more with their publications or compositions, among them `blyp`, `m06_2x`, `m06_l`,
`wb97x_v`, `wb97m_v`, `b97m_v`, `mn15`, `r2scan0`, `tpssh`, `pw6b95` and `hjs_pbe`.

## How to

### Evaluate many points at once

Pass arrays. [many_points.cpp](examples/many_points.cpp) is a complete program.

```cpp
#include <excgrid/arrays.hpp>

// A closed shell: arrays of the density n and of gamma = |grad n|^2.
const std::array<const double*, 2> inputs = {density.data(), gamma.data()};
const std::array<double*, 3> columns = {energy.data(), byDensity.data(), byGamma.data()};
excgrid::EvaluateClosedShellArrays(**pbe, inputs, columns, count, 1);     // 1: first derivatives
```

### Use a functional without linking

```cpp
#include <excgrid/vector.hpp>

namespace xc = excgrid::vector;
constexpr auto pbe0 = 0.75 * xc::PbeExchange{} + xc::PbeCorrelation{};
xc::EvaluateClosedShell<1>(pbe0, inputs, xc::Columns{columns}, count);
```

[own_functional.cpp](examples/own_functional.cpp) does the same with a new functional.

### Use the symmetry of the molecule

```cpp
excgrid::GridParams params;
params.symmetry.operations = operations;                  // 3x3 matrices, from your program
const auto grid = excgrid::BlockGrid::Create(water, params);
```

The energy is a sum over the remaining points. [Grids](docs/grids.md#symmetry) explains what to do with matrices and gradients.

### Compute dispersion

```cpp
#include <excgrid/d4.hpp>

excgrid::D4Request request;
request.derivativeOrder = 1;                              // 0: energy, 1: and gradient, 2: and Hessian
const auto result = excgrid::D4Evaluate(geometry, *excgrid::D4Preset("pbe"), request);
```

Link `excgrid::dispersion`. [dispersion.cpp](examples/dispersion.cpp) is a complete program.

### Do more

| Task | Page |
| --- | --- |
| Choose the size of a grid, prune it, import your own points | [Grids](docs/grids.md) |
| Compute forces and Hessians with moving grid points | [Grids](docs/grids.md#derivatives-in-the-nuclear-coordinates) |
| Get second and third derivatives for response theory | [Functionals](docs/functionals.md#derivatives) |
| Find a functional and its publication or composition | [List of functionals](docs/functional-list.md) |
| Build the exact exchange of a hybrid | [Functionals](docs/functionals.md#hybrids) |
| Bound the error of an evaluation or of a quadratic model | [Guaranteed bounds](docs/bounds.md) |
| Evaluate functionals and grid weights on an NVIDIA GPU | [CUDA](docs/gpu.md) |
| Write a functional | [Functionals as templates](docs/own-functionals.md#write-a-functional) |
| Measure accuracy and speed on your computer | [Measuring](docs/measuring.md) |

## Supported platforms

| | Tested in CI with |
| --- | --- |
| **x86-64** (SSE2, AVX2, AVX-512) | Linux (GCC, Clang), Windows (Visual C++), macOS (Apple Clang) |
| **64-bit ARM** (NEON) | Linux (GCC), Windows (Visual C++) |
| **NVIDIA GPUs** (CUDA 13) | compilation; the results are compared with those of the processor on a GPU before a release |

A compiler and a standard library with `std::expected` are required: GCC 13, Clang 18 with libstdc++ 13, Visual Studio 2022
17.6, or later. **CMake** 3.25 or later.

## Questions and answers

**Which grid should I use?**
The default, 75 radial and 302 angular points for each atom, is suitable for energies with LDA and GGA functionals. For
meta-GGA functionals, small energy differences and Hessians take level 2, or level 3 with fewer points and nearly the same
accuracy. [More](docs/grids.md#levels)

**My density is −10⁻¹⁸ at some points. What now?**
Call `RoundPointIntoDomain` before the functional. It repairs what rounding did and refuses anything larger.

**Where is the Hartree-Fock part of B3LYP?**
In the calling program. `ExactExchangeParts()` returns the fractions it has to add.

**Is it safe to call from several threads?**
Functionals, dispersion and a finished grid: yes. A `GridDerivativeProvider` has working memory, so every thread needs its own.

**How large are the rounding errors?**
They are [published](docs/accuracy.md#rounding-errors) for each functional and derivative, and CI fails when one becomes larger.

**Can two versions of the library give different numbers?**
In the last digits, yes. A change of the default grid or of a formula needs a new major version and is described in the
[release notes](https://github.com/myamlak/excgrid/releases).

**Something does not work.**
Open an [issue](https://github.com/myamlak/excgrid/issues).

## Documentation

The **[API reference](https://myamlak.github.io/excgrid/)** describes every class, function and option.

| | |
| --- | --- |
| **Use** | [Getting started](docs/getting-started.md) · [Grids](docs/grids.md) · [Functionals](docs/functionals.md) · [List of functionals](docs/functional-list.md) · [Own functionals](docs/own-functionals.md) · [Dispersion](docs/dispersion.md) · [Guaranteed bounds](docs/bounds.md) · [CUDA](docs/gpu.md) · [Examples](examples) |
| **Accuracy and speed** | [Accuracy](docs/accuracy.md) · [Measuring](docs/measuring.md) · [References](docs/mainpage.md) |
| **Development** | [Contributing](CONTRIBUTING.md) · [Maintainer guide](docs/maintainer-guide.md) |

## Citation and license

To cite excgrid, use [CITATION.cff](CITATION.cff); [CITATION.bib](CITATION.bib) has the references of the formulas.
The license is [BSD-3-Clause](LICENSE). [Third-party notices](THIRD_PARTY_NOTICES.md) lists the data and the
code generator that come from others.
