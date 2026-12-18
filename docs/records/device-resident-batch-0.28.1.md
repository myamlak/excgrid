# Device-resident batch evaluation (0.28.1)

This record carries the caller-owned device-pointer batch entry points that let
a device SCF pipeline evaluate the XC kernel without host-span staging or
per-call allocations and copies.

## What ships

`include/excgrid/cuda/xc_batch.hpp` adds the device-resident SoA vocabulary
and two entry points:

- `DeviceBatchPointInputs`: seven `const double*` device pointers (`rhoA`,
  `rhoB`, `sigmaAa`, `sigmaAb`, `sigmaBb`, `tauA`, `tauB`), the same
  `ComponentMask` as `BatchPointInputs`, and the batch `count`.
- `DeviceBatchPointOutputs`: eight `double*` device output pointers (`exc`,
  `vrhoA`, `vrhoB`, `vsigmaAa`, `vsigmaAb`, `vsigmaBb`, `vtauA`, `vtauB`) and
  a `KernelStatus*` device status array.
- `DeviceBatchSecondDerivativeOutputs`: a `double*` device pointer for the
  packed entry-major upper triangle (`entries * count` values, the same layout
  as `BatchSecondDerivativeOutputs::upper`), plus the host-written `mask` and
  `entries`.
- `EvaluateBatchCudaResident(functional, inputs, outputs, stream = nullptr)`
  and
  `EvaluateBatchCudaResidentSecondDerivatives(functional, inputs, outputs,
  second, stream = nullptr)`.

`stream` is an opaque `void*` carrying a `cudaStream_t`, or null for the
default stream. Every pointer in the device structs is caller-owned device
memory. The resident path allocates nothing, copies nothing and does not
synchronise: it validates the pointers and mask, resolves the functional,
checks for a device and launches the same point kernel as the copying entry
points on the caller's stream. The kernel writes `KernelStatus::kOk` into the
device status array; a second-derivative tier-coverage refusal fills the
device status array with the coverage status on the stream and returns
`kSuccess`, mirroring the per-point outcome of the host path. A missing
pointer or a mask missing a required component refuses with `kInvalidSpan`
before any launch; a host-only row refuses with `kInvalidFunctional`; a
CPU-only build answers `kCudaNotBuilt`.

## Evidence

`tests/cuda_batch_test.cpp`:

- CPU-only build: the new entry points answer `kCudaNotBuilt` by name, as the
  existing device entries do.
- CUDA build: `TheResidentDeviceBatchMatchesTheCopyBatchBitwise` allocates
  device buffers, uploads the deterministic 257-point batch, calls each
  resident entry point on a created non-default stream and compares every
  output value, status and packed upper-triangle entry bit for bit against
  `EvaluateBatchCuda` / `EvaluateBatchCudaSecondDerivatives` on the same
  inputs, for `slater`, `pbe` and `tpss`.
- `TheResidentEntryPointsValidateShapeBeforeLaunch` checks the null-pointer,
  missing-mask, null-upper and host-only refusals before any launch.

Local runs: CPU-only CudaBatchTest 5/5 (the CPU-only build keeps the five
existing tests; the new validation test is under the CUDA backend guard). The
CUDA build in WSL Ubuntu 26.04 (gcc 15.2.0, NVCC 13.3, Quadro T1000) built and
ran CudaBatchTest 7/7; the bit-identity parity test passed in 42 ms with a real
device present, comparing every first-tier value, status and packed
second-derivative entry for slater, pbe and tpss. The CI CUDA leg is
compile-and-device-link only and claims no execution; the parity run is the
local GPU measurement.

## What remains

- The consumer's device XC engine and its transfer gate are the consumer
  acceptance.
- The fp32 lane is consumer-side; excgrid evaluates in fp64 only.
- The resident path is first- and second-tier only, matching the device
  dispatch; the third tier remains host-only.
