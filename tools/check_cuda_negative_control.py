#!/usr/bin/env python3
"""The planted host-only-call control for the CUDA compile-only job.

Three assertions, in order, so an unrelated failure cannot be read as the
expected rejection:

  1. the positive control - the target's include environment and flags, a
     device function calling the printer's math wrappers - compiles;
  2. the planted translation unit - identical except one call, to a plain,
     non-constexpr host function - fails to compile;
  3. its stderr carries the device-compilation diagnostic naming the planted
     symbol, and no other error line (a syntax error cannot hide beside it).

The trap this closes: --expt-relaxed-constexpr, which the device target
passes, makes constexpr host functions callable from device code; the planted
function is therefore a non-constexpr definition.  The call is host-only, so
the rejection is a compile-time diagnostic, not a device-link error; the
device link is covered by building the parity executable and the package
consumer in the job.

The diagnostic shape is the version's own: NVCC 13.3 reports a user-defined
host function reached from device code as `identifier "X" is undefined in
device code` (measured 2026-12-13 with the pinned pair); library functions
earn the `calling a __host__ function` phrasing instead.  Both are accepted,
and both must name the planted symbol.

Implemented as a CTest rather than WILL_FAIL, which passes on any failure -
exactly the hole this closes.
"""

from __future__ import annotations

import argparse
import pathlib
import re
import subprocess
import sys

CONTROL = """\
// The positive control: the device target's include environment and flags.
#include "excgrid/xc_device_qualifiers.hpp"
#include "excgrid/internal/xc_math.hpp"

__device__ double ExcgridPlantedProbe(double value) {
    return excgrid::xc_math::sqrt(excgrid::xc_math::exp(value))
           + excgrid::xc_math::pow(value, 2.0);
}
"""

PLANTED = """\
// Identical to the control except one call: a plain, non-constexpr,
// __host__ function reached from a __device__ function.  It is defined, not
// merely declared, so the rejection cannot be a missing-device-definition
// accident; it must be the front end's device-compilation diagnostic.
#include "excgrid/xc_device_qualifiers.hpp"
#include "excgrid/internal/xc_math.hpp"

__host__ double ExcgridPlantedHostOnly(double value) { return value; }

__device__ double ExcgridPlantedProbe(double value) {
    return ExcgridPlantedHostOnly(value);
}
"""

EXPECTED = re.compile(
    r'(?:identifier "ExcgridPlantedHostOnly" is undefined in device code'
    r"|calling a __host__ function.*ExcgridPlantedHostOnly.*from a "
    r"(?:__device__|__host__ __device__|__global__) function)")


def compile_one(nvcc, source, arguments, work_dir):
    # Absolute paths: the child runs with cwd=work_dir, and a relative source
    # path would be resolved against it twice.
    command = [nvcc, str(source.resolve()), "-c", "-o",
               str(source.with_suffix(".o").resolve())]
    command += arguments
    return subprocess.run(command, capture_output=True, text=True, errors="replace",
                          cwd=work_dir, timeout=300)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--nvcc", required=True)
    parser.add_argument("--work-dir", required=True)
    parser.add_argument("--arch", required=True,
                        help="EXCGRID_CUDA_ARCHITECTURES, ';' or ',' separated")
    parser.add_argument("--include", action="append", default=[])
    arguments = parser.parse_args()

    work_dir = pathlib.Path(arguments.work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)

    control = work_dir / "cuda_negative_control.cu"
    planted = work_dir / "cuda_negative_planted.cu"
    control.write_text(CONTROL, encoding="utf-8", newline="\n")
    planted.write_text(PLANTED, encoding="utf-8", newline="\n")

    flags = ["-std=c++20", "--expt-relaxed-constexpr"]
    for include in arguments.include:
        flags += ["-I", include]
    for arch in re.split(r"[;,]", arguments.arch):
        arch = arch.strip()
        if arch:
            flags.append(f"-gencode=arch=compute_{arch},code=sm_{arch}")

    control_result = compile_one(arguments.nvcc, control, flags, work_dir)
    if control_result.returncode != 0:
        print("the positive control did not compile, so the environment or the flags are "
              "broken and the planted rejection is not examined:", file=sys.stderr)
        print(control_result.stdout, file=sys.stderr)
        print(control_result.stderr, file=sys.stderr)
        return 1

    planted_result = compile_one(arguments.nvcc, planted, flags, work_dir)
    if planted_result.returncode == 0:
        print("the planted host-only call COMPILED; the control does not guard device code",
              file=sys.stderr)
        return 1

    errors = [line for line in (planted_result.stdout + planted_result.stderr).splitlines()
              if "error:" in line]

    if not errors:
        print("the planted TU failed without an error diagnostic; refusing to read that as "
              "the expected rejection:", file=sys.stderr)
        print(planted_result.stdout, file=sys.stderr)
        print(planted_result.stderr, file=sys.stderr)
        return 1

    unexpected = [line for line in errors if not EXPECTED.search(line)]
    if unexpected:
        print("the planted TU failed, but with an unexpected diagnostic (a syntax error "
              "cannot stand in for the host/device rejection):", file=sys.stderr)
        for line in unexpected:
            print(line, file=sys.stderr)
        return 1

    if not any(EXPECTED.search(line) for line in errors):
        print("the expected host/device diagnostic was not found", file=sys.stderr)
        return 1

    print("the control compiles, the planted host-only call is rejected, and the "
          "diagnostic names the planted symbol")
    for line in errors:
        print("  " + line)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
