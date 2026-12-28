# Dispersion

D3 and D4 are corrections that a density functional needs for the attraction between distant electrons. They depend only on the
geometry, for D4 also on the total charge, and on a few parameters of the functional. Both return the energy, the gradient and
the Hessian in one call. Link `excgrid::dispersion`.

## D4

```cpp
#include <excgrid/d4.hpp>

const auto parameters = excgrid::D4Preset("pbe0");

excgrid::D4Request request;
request.derivativeOrder = 2;     // 0: energy, 1: and gradient, 2: and Hessian
request.totalCharge = -1.0;

const auto result = excgrid::D4Evaluate(geometry, *parameters, request);
// result->energy, ->gradient[atom][xyz], ->hessian, ->charges, ->coordinationNumbers
```

The Hessian is dense, row by row, with 3N rows. It contains the response of the atomic charges to the motion of the nuclei. The
three-body term is included; `request.threeBody = false` leaves it out, and `threeBodyCutoffBohr` limits its range.

There are parameters for 107 functionals. The elements H to At (Z = 1 to 85) are supported; `D4CoversElement` tells whether an
element is. The results agree with those of the program dftd4 4.3.1, see [Accuracy](accuracy.md).

## D3

```cpp
#include <excgrid/dispersion.hpp>

const auto parameters = excgrid::D3Preset("pbe0", excgrid::D3Damping::kBeckeJohnson);
const auto result = excgrid::D3Evaluate(geometry, *parameters, excgrid::D3Request{.derivativeOrder = 1});
```

`D3Damping::kZero` selects the original damping of 2010, `kBeckeJohnson` that of 2011. A set of parameters belongs to one
damping, and its type says which: `D3ZeroDampingParameters` or `D3BeckeJohnsonParameters`. The elements H to Pu (Z = 1 to 94) are
supported. The three-body term of D3 is not included.

Pairs farther apart than `pairCutoffSquaredBohr` (2000 bohr², or 44.7 bohr) are left out.

## Refusals

| Code | Cause |
| --- | --- |
| `kUnsupported` | An element without parameters |
| `kInvalidArgument` | A functional without a preset, atoms at the same position, a position that is not finite, a cutoff that is not positive, a derivative order above 2, or parameters of the other damping |
