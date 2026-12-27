# excgrid

A C++23 library for density-functional integrations: molecular integration grids,
exchange–correlation kernels, and Grimme D3/D4 dispersion.

The CPU library has no mandatory third-party runtime dependency beyond the C++
standard library, and it is deliberately narrow: GoogleTest, Python, PySCF
and libxc, SymPy, and the CUDA toolkit are build, test, oracle or optional
dependencies. It gives you points, weights, per-point XC energy densities and
dispersion energies with their derivatives — not basis sets, not density
matrices, not a self-consistent field.

- **Molecular block grids** — Murray–Handy–Laming radial quadrature,
  Lebedev–Laikov angular quadrature, Becke/SSF fuzzy-cell partition, weight
  trimming and spatially compact block re-batching, with the pre-defined grid
  levels and the geometric derivatives of the grid points and weights (first
  and second order in the nuclear coordinates).
- **XC kernels** — the energy density and its first derivatives, a
  second-derivative tier for every functional, and a third-derivative
  contraction tier for every functional except the kinetic-energy meta-GGA
  entries. The LDA, GGA, hybrid and meta-GGA recipes are listed below and are
  generated from committed symbolic sources.
- **Interval remainder tier** — outward-rounded interval arithmetic and a
  bivariate truncated Taylor type, with straight-line templated closed-shell
  energy programs for the LDA names `slater`, `vwn5`, `vwn3`, `pw92`, `svwn` and
  `spw92` and the PBE-family names `pbe`, `pbe_x` and `pbe_c`, and an API
  enclosing the beyond-quadratic XC energy remainder at a grid point
  (`include/excgrid/xc_remainder.hpp`).
- **D3 dispersion** — the Grimme DFT-D3 correction in its zero-damping and
  Becke–Johnson forms: energies and analytic coordinate gradients.
- **D4 dispersion** — the charge- and coordination-number-dependent D4 model:
  two-body term and Axilrod–Teller–Muto three-body term, analytic coordinate
  gradient, and the analytic coordinate Hessian including charge response, for
  the 85 elements H–At and 107 fitted parameter sets.

**Full API documentation: <https://myamlak.github.io/excgrid/>**

## Quick start

```sh
git clone https://github.com/myamlak/excgrid.git
cd excgrid
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
```

The test suite fetches GoogleTest through CMake's FetchContent, so the first
configure needs network access. To install the libraries and headers:

```sh
cmake --install build --prefix /path/to/prefix
```

## Using the library

Build a grid for a molecule, then evaluate a functional at its points. The
library supplies the grid and the kernel; the density is yours.

```cpp
#include "excgrid/grid.hpp"
#include "excgrid/kernel.hpp"

#include <cmath>
#include <cstdio>

int main() {
    // Water, in Bohr.
    excgrid::Geometry water;
    water.atoms = {
        {8, {0.0, 0.0, 0.0}},
        {1, {0.0, 1.4309, 1.1078}},
        {1, {0.0, -1.4309, 1.1078}},
    };

    excgrid::GridParams params;
    params.radialPoints = 75;
    params.angularPoints = 302;

    excgrid::Result<excgrid::BlockGrid> grid = excgrid::BlockGrid::Create(water, params);
    if (!grid) {
        std::printf("grid build failed\n");
        return 1;
    }

    const auto resolved = excgrid::ResolveFunctional("slater", {});
    if (!resolved) {
        std::printf("unknown or unsupported functional\n");
        return 1;
    }
    const excgrid::XcFunctional& slater = **resolved;

    // Integrating a hydrogenic 1s density, exp(-2r)/pi, on the first atom.
    // A real calculation supplies rho and sigma per point from a basis set;
    // only this line changes.  The exact LDA exchange energy of that
    // density is -0.212742 Ha, and this prints -0.212742.
    constexpr double kPi = 3.14159265358979323846;
    double energy = 0.0;
    for (const excgrid::Block& block : grid->Blocks()) {
        for (std::size_t i = 0; i < block.pointCount; ++i) {
            const std::array<double, 3>& p = block.points[i];
            const double r = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
            const double rho = std::exp(-2.0 * r) / kPi;
            excgrid::PointInputs inputs;
            inputs.Set(excgrid::Component::RhoA, 0.5 * rho);
            inputs.Set(excgrid::Component::RhoB, 0.5 * rho);
            excgrid::PointResult k;
            if (slater.EvaluatePointChecked(inputs, k) != excgrid::KernelStatus::kOk) {
                std::printf("point evaluation refused\n");
                return 1;
            }
            energy += block.weights[i] * k.exc;
        }
    }

    std::printf("E_x = %.6f Ha over %zu points\n", energy, grid->TotalPointCount());
    return 0;
}
```

Functionals are resolved by name, never by an enum — your schema carries the
string, so a new release cannot renumber your choices. `FunctionalNames()`
lists every shipped name. The `XcFunctional` class also exposes the
derivative tiers (`EvaluatePointWithSecondDerivatives`,
`EvaluatePointWithThirdDerivatives`, and their materialised twins); the
refusal rules for unsupported components are in
[docs/kernel-api.md](docs/kernel-api.md).

For dispersion, `D3Preset` and `D3Evaluate` (or `GrimmeD3`) cover zero-damping
and Becke–Johnson D3; `D4Preset` and `D4Evaluate` cover D4 with the requested
derivative order (0 energy, 1 gradient, 2 Hessian), the optional three-body
term and total charge. `D4CoversElement` answers the element coverage
(Z = 1–85; heavier elements are refused by name rather than extrapolated).

## Consuming it from CMake

After `cmake --install`, a consumer uses the package directly:

```cmake
find_package(excgrid REQUIRED COMPONENTS grid xc dispersion)
target_link_libraries(myapp PRIVATE excgrid::grid excgrid::xc excgrid::dispersion)
```

The package exports `excgrid::grid`, `excgrid::xc`, `excgrid::dispersion`, the
optional `excgrid::xc-device` and the umbrella `excgrid::excgrid` (all three
CPU components); all components are always installed, and `COMPONENTS` selects
what the caller requires. The tree also works embedded with
`add_subdirectory(excgrid)` (or FetchContent) and the same targets.

Options: `EXCGRID_BUILD_TESTS` (ON at top level) builds the test suite;
`EXCGRID_BUILD_CUDA` (OFF) builds the optional CUDA XC evaluator;
`EXCGRID_ENABLE_MPFR_CERTIFIED_MATH` (OFF) builds the directed MPFR
transcendental backend for strict XC box evaluation, linking the system MPFR
and GMP libraries; with a static build, consumers of `excgrid::xc` must link
MPFR and GMP as well;
`BUILD_SHARED_LIBS` (OFF) builds the component libraries shared.

## Functionals

| Name | Kind | Notes |
| --- | --- | --- |
| `slater` | LDA exchange | Slater/Dirac |
| `vwn5`, `vwn3` | LDA correlation | interpolation-V and RPA parameters |
| `pw92` | LDA correlation | |
| `svwn`, `spw92` | LDA composite | Slater + VWN5, Slater + PW92 |
| `becke88`, `pw91_x`, `pbe_x`, `revpbe_x`, `rpbe_x`, `mpw91_x`, `pbesol_x` | GGA exchange | |
| `sr_becke88_w033` | GGA exchange, short-range | Becke 88 attenuated by the ITYH form at omega = 0.33 bohr^-1 |
| `lyp`, `pbe_c`, `pw91_c`, `p86` | GGA correlation | |
| `pbe`, `pw91`, `revpbe`, `rpbe`, `mpw91`, `pbesol` | GGA composite | |
| `b3lyp`, `pbe0`, `b3pw91`, `mpw1pw91`, `bhandhlyp`, `b3p86` | hybrid | see `ExactExchangeParts()` |
| `cam_b3lyp` | range-separated hybrid | 0.35 B88 + 0.46 short-range B88 + 0.19 VWN5 + 0.81 LYP; exact exchange {0.19, 0.46, 0.33} |
| `lc_blyp` | range-separated hybrid | short-range B88 + full LYP; exact exchange {0.0, 1.0, 0.33} (100% long-range HF) |
| `tau_x` | meta-GGA exchange | second-order tau expansion; shape reference |
| `tpss_x`, `tpss_c`, `tpss` | meta-GGA exchange, correlation and composite | TPSS; Libxc point-checked |
| `r2scan_x`, `r2scan_c`, `r2scan` | meta-GGA exchange, correlation and composite | r2SCAN; Libxc point-checked |
| `scan_x`, `scan_c`, `scan` | meta-GGA exchange, correlation and composite | SCAN; Libxc point-checked |

A hybrid's exact exchange is reported by `ExactExchangeParts()` as
`{fullRange, longRange, omega}`: the caller builds `fullRange K[1/r] +
longRange K[erf(omega r)/r]` through its own Fock path.  A global hybrid has
`longRange = omega = 0`, and `ExchangeFraction()` is its full-range fraction.
A range-separated name is resolved only through `ResolveFunctional(name,
ConsumerSupport{.rangeSeparatedExchange = true})`; the plain `FindFunctional`
refuses it, so a caller that builds only full-range exchange cannot silently
build the wrong operator.  excgrid evaluates only the density-functional part.

## Documentation

| Document | What it covers |
| --- | --- |
| [docs/kernel-api.md](docs/kernel-api.md) | The public API contract: types, units, preconditions, derivative tiers |
| [docs/mainpage.md](docs/mainpage.md) | The published formulas the kernels implement |
| [docs/maintainer-guide.md](docs/maintainer-guide.md) | Adding a functional; the codegen pipeline; the D4 reference data |
| [docs/reproducibility.md](docs/reproducibility.md) | Claim-to-command map, oracle pins, fixtures and mandatory vs long gates |
| [CITATION.bib](CITATION.bib) | BibTeX for those references |
| API reference | Built by Doxygen; published to GitHub Pages on each release tag |

To build the API reference locally (this is also a gate — see below):

```sh
cmake --build build --target excgrid-docs   # writes build/doxygen/html
```

## Verification

Several things are checked, and they check different things:

- **The test suite** (`ctest`) — quadrature exactness, partition and trimming
  behaviour, grid derivatives, D3 and D4 energies, gradients and Hessians
  (including the reference-data conventions and the analytic charge-response
  Hessian), and per-kernel accuracy against finite differences and exact
  conditions that need no external reference.
- **Libxc point checks** (Linux leg) — every shipped kernel is compared
  against pyscf/Libxc at sampled points, first and third derivatives included
  (the third check assembles Libxc's `eval_xc(deriv=3)` tensor).
- **Codegen freshness** (Windows leg) — the committed `generated/*.cpp` are
  re-derived from their `xc_defs/*.ey` sources and diffed byte-for-byte, so
  committed generated code cannot drift from the sources it claims to come
  from.
- **The zero-warning Doxygen gate** — a Doxygen warning fails the build, so
  the API reference cannot silently rot. It catches a misspelled or missing
  `\param`, an undocumented struct member, and an undocumented class or enum.

See [.github/workflows/ci.yml](.github/workflows/ci.yml) for the exact matrix.
The D4 convention test, its records and the scripts behind the accompanying
paper are in
[docs/records/d4-dispersion-specification-2026-12-14/](docs/records/d4-dispersion-specification-2026-12-14/).

## Codegen (maintainers)

The kernels are generated, not hand-written: Yacas expands `xc_defs/*.ey`
into `generated/*.cpp`, and the result is committed. Regeneration runs once
per functional change, never per build:

```sh
python tools/regenerate.py           # rewrite generated/ + the input manifest
python tools/regenerate.py --check   # verify the committed output is current
```

Only the `.ey` sources are edited by hand. See
[docs/maintainer-guide.md](docs/maintainer-guide.md) and
[tools/yacas/YACAS_PROVENANCE.md](tools/yacas/YACAS_PROVENANCE.md).

## Citation

If excgrid contributes to work you publish, please cite it — see
[CITATION.cff](CITATION.cff), or [CITATION.bib](CITATION.bib) for the BibTeX
of the formulas and data the kernels implement.

## License

BSD-3-Clause — see [LICENSE](LICENSE).

Third-party components and data are listed in
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md), which also carries the
license texts and provenance for the vendored Yacas codegen tool.
