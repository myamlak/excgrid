# Measuring accuracy and speed

Three programs measure excgrid on your computer. They are built with the library when it is the main project:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel --target excgrid-accuracy excgrid-speed
```

Inside another project, add `-DEXCGRID_BUILD_MEASURE=ON`.

## Accuracy

```sh
build/excgrid-accuracy                    # all functionals, about 3 minutes
build/excgrid-accuracy pbe_x pbe_c        # some of them
build/excgrid-accuracy --points 100000 --seed 7
build/excgrid-accuracy --check            # fails when an error is larger than its limit
```

The program evaluates each functional and its derivatives up to the third order twice at random points: in double precision, and
with 32 digits. Both calculations use the same source, so the difference is the rounding error of the double precision result.
Densities lie between 10⁻¹⁰ and 10³ electrons per cubic bohr, reduced gradients between 0 and 5, with every polarisation.

The table has the largest error found, for the energy and the derivatives of each order. An error of a derivative
is multiplied by the variables it is taken by and divided by the energy. The number 10⁻¹² thus means: this error changes the energy
in the twelfth digit at most, when a variable changes by its own size.

The [common functionals](functionals.md#composition) are evaluated at 10,000 points and the others at 1,000, unless `--points` says otherwise.

Sums such as `pbe` are not in the table. Their error is at most the sum of the errors of their parts.

The table for the current version is in [Accuracy](accuracy.md#rounding-errors). CTest runs the program with `--check`, on every system in
CI; the limits are in `measure/published_errors.inc`.

### Your own functional

```cpp
#include "measure/accuracy.hpp" // from the excgrid repository

const auto errors = excgrid::measure::MeasureErrors<false>(Becke86Exchange{}, 10000); // <true>: open shell
// errors.largest[0] for the energy, [1] to [3] for the derivatives
```

An error far above 10⁻¹² usually shows a difference of two close numbers in the formula, see
[Rounding errors](own-functionals.md#rounding-errors).

Compile this file with `-DEXCGRID_VECTOR_PLAIN_INLINE`; it then compiles in a few seconds.

## Speed on the processor

```sh
build/excgrid-speed                       # the common functionals, about 2 minutes
build/excgrid-speed pbe b3lyp m06_2x
build/excgrid-speed --all                 # every functional
build/excgrid-speed --set avx2 pbe        # baseline, avx2 or avx512
build/excgrid-speed --grid                # construction of grids
```

The numbers are nanoseconds per point on one core: energy with first derivatives, with first and second, and with first to third.
Smaller is better. Blocks of 1024 points are evaluated repeatedly for 50 milliseconds, and the shortest time counts.

For useful numbers build in Release, close other programs, connect the power supply of a laptop, and repeat the
measurement: two runs should agree within a few percent. Give the processor, the compiler and the instruction set with
the numbers.

## Speed on the GPU

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DEXCGRID_BUILD_CUDA=ON -DEXCGRID_CUDA_ARCHITECTURES=75
cmake --build build --parallel --target excgrid-device-speed
build/excgrid-device-speed                # the common functionals
build/excgrid-device-speed pbe m06_2x
```

The first table has nanoseconds per point for each functional, with the data on the GPU. The second one has the time to build
grids with the weights computed by one core of the processor and by the GPU.
[CUDA](gpu.md) explains the options.
