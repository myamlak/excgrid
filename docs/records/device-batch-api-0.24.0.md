# The device batch API foundation

This record carries the first stage of Q-656: the always-present device batch
API, its host implementation, and the named no-CUDA answer. It ships with
0.24.0. The CUDA backend itself - the optional `EXCGRID_BUILD_CUDA` path, the
device kernels and generated dispatch, the parity harness and the compile-only
CI job - is the next stage of the same item; this stage is what every build
carries so a caller never links a declaration without a definition.

## The API

`include/excgrid/cuda/xc_batch.hpp` declares one batch vocabulary, the
ordinary one: `BatchPointInputs` and `BatchPointOutputs` from the kernel
contract, one mask interpretation, no second "device mask". The two entry
points are `excgrid::xc::EvaluateBatchHost` and `EvaluateBatchCuda`, with a
named `XcStatus` outcome (`kSuccess`, `kInvalidSpan`, `kInvalidFunctional`,
`kUnsupportedDerivativeOrder`, `kCudaNotBuilt`, `kNoDevice`,
`kAllocationFailure`, `kLaunchFailure`, `kDeviceRuntimeFailure`).

The host batch is a loop over the scalar evaluator, the semantic reference the
device path will be compared against. It validates the batch's shape (every
array's length against the point count; the mask against the functional's
required components) before writing any point, records each point's outcome in
its `pointStatus`, and leaves a refused point's slots untouched. It also gives
the tau functionals a batch entry, which the class-level batch contract did
not have.

A CPU-only build links `src/xc_cuda_unavailable.cpp`: `EvaluateBatchCuda`
answers `kCudaNotBuilt`, never a silent call of the host evaluator under a
device name, and never an unresolved symbol.

## The target and its export domain

`excgrid::xc-device` always exists and carries its own generated export
header, `excgrid/xc_device_export.h`, so its symbols belong to their own DLL
domain. The umbrella `excgrid::excgrid` does not link it; a device consumer
links `excgrid::xc-device` explicitly. The package's known components gain
`xc-device`, and the out-of-tree consumer matrix gains a `device` mode on
every package leg (Linux static, Linux shared, Windows MSVC shared): it links
the installed target and confirms the CPU-only answer `kCudaNotBuilt`; the
Windows leg's export-domain check confirms `EvaluateBatchCuda` is exported
from `excgrid-xc-device.dll` and not from the other components.

## Evidence

232/232 local tests, including the batch suite: the host batch equals the
per-point scalar path bitwise on a deterministic 257-point SoA batch for a GGA
(`pbe`) and a tau functional (`tpss`), a structurally mismatched batch is
refused with `kInvalidSpan` before any point, and the device entry answers
`kCudaNotBuilt` in a CPU-only build. The zero-warning Doxygen gate passes; the
package consumer matrix runs the new `device` mode on its CI legs.

## What remains

The backend stage: the CMake option with the NVCC and architecture checks,
`cuda/` sources, the device-compatible printer (`EXCGRID_HD` arithmetic with
the `xc_math` wrappers) and the regenerated host and device outputs, the
100,000-point-per-functional parity harness with its JSON record, and the
compile-only CUDA CI job with the planted host-call negative test - per
`.claude/lane-status/phase2-consult-2026-11-29/q656/Q-656-answer.md`. The
local GPU is a Quadro T1000 (compute capability 7.5) with NVCC 13.3.73 and a
driver reporting CUDA 13.2; whether a 13.3-built binary runs under that
driver is an external-tool fact to record, not to fight.
