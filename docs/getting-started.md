# Getting started

## Requirements

A C++23 compiler with `std::expected` (GCC 13, Clang 18 with libstdc++ 13, Visual Studio 2022 17.6, or later) and CMake 3.25
or later. The library itself depends only on the C++ standard library. The tests download GoogleTest.

## Installation

**FetchContent.** CMake downloads and builds the library with your project:

```cmake
include(FetchContent)
FetchContent_Declare(excgrid GIT_REPOSITORY https://github.com/myamlak/excgrid.git GIT_SHALLOW ON GIT_TAG v1.1.0)
FetchContent_MakeAvailable(excgrid)
target_link_libraries(my_program PRIVATE excgrid::grid excgrid::xc excgrid::dispersion)
```

**Git submodule.** Add the repository and its directory:

```sh
git submodule add https://github.com/myamlak/excgrid.git external/excgrid
```

```cmake
add_subdirectory(external/excgrid EXCLUDE_FROM_ALL)
target_link_libraries(my_program PRIVATE excgrid::grid excgrid::xc)
```

**Installed library.**

```sh
cmake -S excgrid -B build -DCMAKE_BUILD_TYPE=Release -DEXCGRID_BUILD_TESTS=OFF
cmake --build build --parallel
cmake --install build --prefix /path/to/prefix
```

```cmake
find_package(excgrid 1.0 REQUIRED COMPONENTS grid xc)
target_link_libraries(my_program PRIVATE excgrid::grid excgrid::xc)
```

With the Visual Studio generator, add `--config Release` to the build and the installation.

A first build takes about a minute on four cores.

**Headers only.** The [functionals as templates](own-functionals.md) need no library: link `excgrid::headers`, or add the folder
`include` to the include path.

## Components

| Target | Headers | Content |
| --- | --- | --- |
| `excgrid::grid` | `grid.hpp`, `grid_level.hpp`, `grid_derivatives.hpp` | [Grids](grids.md) and the derivatives of points and weights |
| `excgrid::xc` | `kernel.hpp`, `arrays.hpp`, `xc_remainder.hpp`, `xc_spin_remainder.hpp` | [Functionals](functionals.md) and [guaranteed bounds](bounds.md) |
| `excgrid::dispersion` | `dispersion.hpp`, `d4.hpp` | [D3 and D4](dispersion.md) |
| `excgrid::xc-device` | `cuda/arrays.hpp`, `cuda/xc_batch.hpp`, `cuda/grid.hpp` | Functionals and grid weights on [NVIDIA GPUs](gpu.md) |
| `excgrid::headers`, nothing to link | `vector.hpp` | [Functionals as templates](own-functionals.md) |
| `excgrid::excgrid` | | the first three together |

## CMake options

| Option | Default | Meaning |
| --- | --- | --- |
| `BUILD_SHARED_LIBS` | `OFF` | Build shared libraries |
| `EXCGRID_BUILD_TESTS` | `ON` in the project itself, `OFF` inside another | Build the tests |
| `EXCGRID_BUILD_EXAMPLES` | `ON` in the project itself, `OFF` inside another | Build the [examples](../examples) |
| `EXCGRID_BUILD_MEASURE` | `ON` in the project itself, `OFF` inside another | Build the programs for [measuring](measuring.md) |
| `EXCGRID_FORCE_INLINE` | `ON` | `OFF` makes the library compile faster and the functionals slower; debug builds behave as with `OFF` |
| `EXCGRID_WERROR` | `ON` in the project itself, `OFF` inside another | Treat compiler warnings as errors |
| `EXCGRID_ALL_FUNCTIONALS` | `ON` | `OFF` compiles only the [common functionals](functionals.md#composition), in about a tenth of the time |
| `EXCGRID_ENABLE_MPFR_CERTIFIED_MATH` | `OFF` | Build the directed MPFR backend for strict XC box bounds; links system MPFR and GMP, and without it a strict box request returns `kMathBackendUnverified` |
| `EXCGRID_BUILD_CUDA` | `OFF` | Build the CUDA part, see [CUDA](gpu.md) |
| `EXCGRID_CUDA_ARCHITECTURES` | none | The architectures of the GPUs, for example `75` |

## Errors

Functions that build something return `excgrid::Result<T>`, which is `std::expected<T, excgrid::ErrorCode>`:

```cpp
const auto grid = excgrid::BlockGrid::Create(geometry);

if (!grid) {
    // grid.error() is an excgrid::ErrorCode, for example kInvalidArgument
}
```

The evaluation of a functional at a point returns a `KernelStatus`; `DescribeStatus(status)` gives its text. No function of the
library throws for wrong input, and none returns zeros in place of a result that it cannot compute.

## Units

Everything is in atomic units: positions in bohr, energies in hartree, densities in electrons per cubic bohr.
