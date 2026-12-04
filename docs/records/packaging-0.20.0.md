# The excgrid package

This record carries Q-654: the install/export rules, the per-component export
headers, the out-of-tree consumer, and the packaging evidence. It ships with
0.20.0.

## What the package is

One CMake package named `excgrid` with four imported targets:
`excgrid::grid`, `excgrid::xc`, `excgrid::dispersion` and the compatibility
umbrella `excgrid::excgrid`, which links the components in that order and owns
no object files. `BUILD_SHARED_LIBS` is supported; the version file is
`SameMinorVersion` (0.20 accepts 0.20.x, not 0.21). All three components are
always installed together; a `COMPONENTS` list in `find_package` selects what
the caller requires, not a partial installation. An unknown required component
fails through `check_required_components`; an unknown optional component is
reported not-found without failing.

Each component is its own export domain: `generate_export_header` produces
`excgrid/<component>_export.h`, installed with the headers and included by every
public header that carries component symbols. The annotations cover the
classes with out-of-line definitions (`RadialGrid`, `AngularGrid`, `BlockGrid`,
`GridDerivativeProvider`, `XcFunctional`), the free functions of the three
components, and the two instrument functions `tools/scale_record.cpp` links
(`CountD4Scale`, `CountD4TripleStream`); templates and `inline constexpr`
values stay bare. In static builds the component's `*_STATIC_DEFINE` travels
to consumers through the exported target and the macro expands to nothing.

Two boundary notes:

- The exported classes keep their std members private and never touch them
  from client-side inline code; MSVC's C4251 is suppressed around the class
  declarations in `grid.hpp` (scoped with push/pop) rather than disabling the
  warning for anyone else.
- The level-aware provider's counts come from the catalog for legacy atoms;
  this is a behaviour of the level overloads, unchanged by packaging.

## The consumer and the evidence

`tests/package-consumer` is a standalone CMake project that finds the
installed package and links one component (or the umbrella), with modes
`grid`, `xc`, `dispersion`, `umbrella`, `bad-component` (the configure must
fail) and `optional-component` (the package is found, the unknown optional
component is reported not-found). It includes installed headers only.

Measured locally on 2026-12-04, against clean install prefixes:

| Leg | Static | Shared |
|---|---|---|
| MSVC 19.51 x64 | all six modes as specified (bad-component refused, optional not-found, four programs ran) | four consumer programs ran with the DLL directory on `PATH` |
| GCC 15.2 x86-64 (WSL) | not run (the CI leg covers it) | four consumer programs ran with `LD_LIBRARY_PATH`; built with `-Wl,--no-undefined` on every component |

The shared consumer results are identical between the two operating systems
(`grid ok: 10 radial points, 43006 grid points, 1087 blocks`; `xc ok: exc
-0.39045768651492974 (33 functionals)`; `d3 -2.0657487829150455e-07 Hartree`).

Export domains, checked with `dumpbin /exports` on the installed DLLs: each
DLL exports its own component's symbols and none of the others'
(`BlockGrid` in `excgrid-grid.dll` only, `FindFunctional` in `excgrid-xc.dll`
only, `GrimmeD3`/`D4Preset` in `excgrid-dispersion.dll` only). This is the
Windows evidence the Linux `--no-undefined` check cannot provide.

The MSVC shared build required three fixes found by the local run: GoogleTest's
own install rules leaked into the prefix (`INSTALL_GTEST OFF` for the
FetchContent dependency), the consumer must match the package's configuration
(Debug objects against a Release import library is an LNK2038 refusal, not a
packaging defect), and the two instrument functions above had to be exported
for the in-tree tool in a hidden-visibility build.

## CI

Two jobs, both release-blocking:

- `package-linux (cmake 3.25, gcc 14)`: static and shared configurations in
  separate build directories, installed to clean prefixes; the full consumer
  matrix on each; `-Wl,--no-undefined` on the shared components.
- `package-windows-msvc-shared`: MSVC x64 shared configure/build/install, the
  consumer matrix with the DLL directory on `PATH`, and the per-DLL export
  domain check plus import-library presence.

## What remains

- A pkg-config file waits for a demonstrated non-CMake consumer; the CMake
  package export is the package metadata this release ships.
- Header directories stay shared under one include root; moving them per
  component would be a source-compatibility break and has no ownership map.
