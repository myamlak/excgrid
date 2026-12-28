# Functionals as templates

The functionals of excgrid are C++ templates in `excgrid/vector.hpp`. A program can use them without linking anything. This is
the way to choose when

- the functional is known when the program is compiled, and its evaluation shall be inlined into a loop,
- the program has a functional of its own,
- the functional shall run inside the program's own CUDA kernel,
- the program uses its own type of number.

For a functional chosen by name at run time, use [arrays](functionals.md#arrays-of-points).

## Use a functional

```cpp
#include <excgrid/vector.hpp>

namespace xc = excgrid::vector;

const auto pbe0 = 0.75 * xc::PbeExchange{} + xc::PbeCorrelation{};

const double* const inputs[] = {density, gamma};          // n and |grad n|^2 of a closed shell
double* const columns[] = {energy, byDensity, byGamma};
xc::EvaluateClosedShell<1>(pbe0, inputs, xc::Columns{columns}, count);
```

`EvaluateClosedShell<order>` and `EvaluateOpenShell<order>` give derivatives up to `order`, 0 to 3. Variables and columns
are those of the [arrays](functionals.md#arrays-of-points). A null address skips a column. `xc::Block{values, stride}` writes
all columns into one array.

The code uses the widest vectors that the compiler options allow: AVX-512 with `-mavx512f`, AVX2 with `-mavx2` (`/arch:AVX512` and
`/arch:AVX2` with Visual C++), otherwise two numbers at a time. NEON is always on for ARM64. A second template argument
chooses another width, for example `xc::EvaluateClosedShell<1, xc::ScalarPack>`.

With `-ffp-contract=off` (`/fp:precise`) the results have the same bits for every width and on the GPU, and are those of the
library. Never compile with `-ffast-math`.

`xc::VisitFunctional("b3lyp", visitor)` calls `visitor` with the object of a name. The compiler then compiles the visitor for every
functional, which takes minutes; `xc::VisitCommonFunctional` knows only the [common ones](functionals.md#composition).

The types and their parameters are in [`vector/catalogue.inc`](../include/excgrid/vector/catalogue.inc) and
[`vector/catalogue_more.inc`](../include/excgrid/vector/catalogue_more.inc). Copy a line, and change the parameters if needed.

## Write a functional

Write the energy per volume. Derivatives, vector code and GPU code follow from it. This is the exchange functional of Becke,
J. Chem. Phys. 84, 4524 (1986), complete:

```cpp
struct Becke86Exchange {
    static constexpr xc::Form kForm = xc::Form::kExchange;    // written for one spin
    static constexpr xc::Level kLevel = xc::Level::kGradient; // reads rho and sigma
    double beta = 0.0036;
    double gamma = 0.004;

    template <class Rho, class Sigma, class Tau>
    EXCGRID_VECTOR_INLINE auto Channel(const Rho& rho, const Sigma& sigma, const Tau&) const {
        const auto power = rho * Cbrt(rho);             // rho^(4/3)
        const auto x2 = sigma / Square(power);          // reduced gradient, squared
        return -power * (0.9305257363491 + beta * (x2 / (1.0 + gamma * x2)));
    }
};
```

It can be combined with all others: `Becke86Exchange{} + xc::LypCorrelation{}`.
[own_functional.cpp](../examples/own_functional.cpp) is the complete program.

### Forms

| `kForm` | Function | For |
| --- | --- | --- |
| `kExchange` | `Channel(rho, sigma, tau)`: energy of one spin | exchange; the energy is the sum over both spins |
| `kTotal` | `Total(point)` with `point.n`, `point.up` = 1 + ζ, `point.down` = 1 − ζ, `point.gamma` = \|∇n\|², `point.tau` | most correlation functionals |
| `kSpin` | `Spin(point)` with `point.rhoA`, `rhoB`, `sigmaAa`, `sigmaAb`, `sigmaBb`, `tauA`, `tauB` | everything else |

`kLevel` is `kDensity`, `kGradient` or `kKineticEnergy`.

### Operations

`+`, `-`, `*`, `/`, `Square`, `Cube`, `Sqrt`, `Cbrt`, `Power(u, exponent)`, `Exp`, `Expm1`, `Log`, `Log1p` and `Atan`. `Select(mask, a, b)` chooses
between two formulas, where the mask comes from a comparison of values: `Select(u.Value() < T(1.0), a, b)`. Both formulas are
computed, so both must be finite.

For another function f of one variable, compute f and its first three derivatives and call `Compose(u, derivatives)`. The
functions at the end of `vector/math.hpp` are examples.

### Rounding errors

A formula that is right on paper can lose most of its digits. Write differences of close numbers in another way: `Expm1(x)` and not
`Exp(x) - 1.0`, `u / (1.0 + u)` and not `1.0 - 1.0 / (1.0 + u)`. A quantity such as √σ has an infinite derivative at σ = 0;
write the formula in σ where possible.

[Measuring](measuring.md#your-own-functional) shows how to measure the errors of your functional against 32 digits.

## CUDA

The same header works in a `.cu` file. Call the functional for one point inside your kernel:

```cpp
#include <excgrid/vector.hpp>

template <class F>
__global__ void EvaluateAll(F functional, const double* n, const double* gamma, double* values, std::size_t count) {
    const std::size_t i = blockIdx.x * std::size_t(blockDim.x) + threadIdx.x;

    if (i < count) {
        const double* const inputs[] = {n + i, gamma + i};
        excgrid::vector::EvaluateClosedShell<1>(functional, inputs, excgrid::vector::Block{values + i, count}, 1);
    }
}
```

Compile it with C++20, `--expt-relaxed-constexpr` and, for the same bits as on the processor, `--fmad=false`.

## Your own type of number

`T` in `EvaluateClosedShell<order, T>` can be any type with the constant `kWidth`, a type `Mask`, the functions `Load` and `Store`, the
arithmetic operators and the elementary functions of `vector/math.hpp`. The type `DoubleDouble` in `measure/double_double.hpp`, with 32
digits, is a complete example.

## Compile time

Third derivatives of a correlation functional take the compiler several seconds. For a debug build, define
`EXCGRID_VECTOR_PLAIN_INLINE` before the first include: the compiler then decides about inlining, which makes compilation faster and the
program slower.
