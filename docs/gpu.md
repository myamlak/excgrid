# CUDA

The optional library `excgrid::xc-device` evaluates all functionals and the weights of a grid on an NVIDIA GPU. The results
have the same bits as on the processor.

```sh
cmake -B build -DEXCGRID_BUILD_CUDA=ON -DEXCGRID_CUDA_ARCHITECTURES=75
```

`EXCGRID_CUDA_ARCHITECTURES` lists the architectures of the GPUs that will run the program; 75 stands for the Turing generation. The
CUDA Toolkit 13 is needed. Without the option the library exists as well, and its functions return an error, so a program
needs no special case.

## Functionals

```cpp
#include <excgrid/cuda/arrays.hpp>

// density, gamma and the columns are addresses in the memory of the GPU.
const std::array<const double*, 2> inputs = {density, gamma};
const std::array<double*, 3> columns = {energy, byDensity, byGamma};
const auto status =
    excgrid::cuda::EvaluateClosedShellArrays(**functional, inputs, columns, count, 1, stream);
```

This is the function of the [processor](functionals.md#arrays-of-points) for arrays on the GPU: all functionals, closed and open shells,
derivatives up to the third order. It copies nothing and does not wait; later work in the same stream sees the results.

| Function | Data |
| --- | --- |
| `cuda::EvaluateClosedShellArrays`, `cuda::EvaluateOpenShellArrays` | on the GPU |
| `xc::EvaluateBatchCuda`, `xc::EvaluateBatchCudaSecondDerivatives` | in the main memory; copied to the GPU and back |
| `xc::EvaluateBatchCudaResident`, `xc::EvaluateBatchCudaResidentSecondDerivatives` | on the GPU, with a status for each point |

Each [common functional](functionals.md#composition) has a kernel of its own. The [others](functional-list.md) are evaluated term by term: a call starts one
kernel for each term, one after the other in its stream. `-DEXCGRID_ALL_FUNCTIONALS=OFF` leaves them out.

To use a functional inside a kernel of your own program, include the [templates](own-functionals.md#cuda).

## Grid weights

The cost of a grid grows with the square of the number of atoms, because every point is weighted against every nucleus nearby. One
line moves this part to the GPU:

```cpp
#include <excgrid/cuda/grid.hpp>

excgrid::GridParams params;
params.partitionFunction = excgrid::cuda::ApplyPartition;
const auto grid = excgrid::BlockGrid::Create(geometry, params);
```

The grid is the same as without the line, bit for bit. The derivatives of the weights, dispersion and the guaranteed bounds run on the
processor.

## Tests

The continuous integration compiles the CUDA code but has no GPU to run it. On a computer with a GPU:

```sh
cmake -B build -DCMAKE_BUILD_TYPE=Release -DEXCGRID_BUILD_CUDA=ON -DEXCGRID_CUDA_ARCHITECTURES=75
cmake --build build --parallel --target excgrid-cuda-tests
ctest --test-dir build -R Device --output-on-failure
```

The tests compare the results of the GPU with those of the processor bit by bit. [Measuring](measuring.md#speed-on-the-gpu)
describes the speed measurement.
