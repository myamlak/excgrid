# Reproducibility and verification map

This document is the claim-to-command index for the article/release.  A green
compile is not an oracle comparison; a documented variant is not a pass; and a
measurement-only benchmark is not a deterministic CI assertion.  Commands run
from the repository root.  Oracle regeneration changes committed evidence and
belongs in a dedicated change with the record hash, program version, fixture
hash and numerical deltas explained.

| Claim family | Exact reproduction | Oracle / tool pins | Expected result and scope | Gate |
|---|---|---|---|---|
| Core C++ tests | `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release`; `cmake --build build -j 4`; `ctest --test-dir build --output-on-failure` | CI toolchain matrix; C++23 | Full `excgrid-tests` suite; fixture sources live under `tests/` | Mandatory on every host CI leg |
| Pointwise Libxc agreement | `python3 -m pip install -r requirements-verif.txt`; `python3 tools/verify_pyscf.py`; `python3 tools/verify_scan.py`; `python3 tools/verify_rsh_controls.py` | Python 3.12; `pyscf==2.14.0`, `numpy==2.5.3` | Per-functional and per-slot residuals; documented variants (`p86`, `pw91_c`) stay named variants, never silent passes | Mandatory on Linux oracle legs |
| Numeric contract | `build/excgrid-numeric-contract --fixture tests/numeric_contract/fixture.txt --revision <sha> > numeric-contract.json`; `python3 tools/numeric_contract_compare.py --reference tests/numeric_contract/reference/linux-gcc-release.json --candidate numeric-contract.json --fixture tests/numeric_contract/fixture.txt --summary numeric-contract-summary.json` | Linux GCC Release reference, FP contraction off, committed fixture and reference JSON | Tier-1/tier-2 numeric contract bars from `numeric_contract_compare.py`; report the comparison summary | Mandatory on each supported CI architecture |
| Symbolic source freshness | `python tools/regenerate.py --check`; fast guard `python tools/check_freshness.py` | Vendored Yacas 1.8.0 (native win64, `tools/yacas/YACAS_PROVENANCE.md`); `clang-format==22.1.3` | All generated `generated/*.cpp` and `cuda/generated/*.cu` match `.ey`/`.ys` inputs; the full check is deliberately long | Mandatory Windows codegen leg; controlled long run elsewhere |
| Second derivatives | `python3 tools/verify_second_derivatives_sympy.py --group blocking`; planted control `EXCGRID_TEST_CORRUPT_D2=1 python3 tools/verify_second_derivatives_sympy.py --group blocking` | `sympy==1.14.0`, `mpmath==1.3.0` | Blocking kernels cross-checked; the corrupt control must detect the injected error | Mandatory Linux oracle leg |
| Interval / remainder | `python3 tools/verify_xc_remainder.py --probe build/excgrid-xc-remainder-probe --rows lda`; `python3 tools/verify_xc_remainder_two_sided.py --probe build/excgrid-xc-remainder-probe --samples 10000 --jobs 4` | `mpmath==1.3.0`; committed XC fixture rows; default water grid `--water-grid pyscf` | Verify path validity, lower/upper enclosure, C2 coefficient and deliberate invalid-domain controls; preserve sample counts and minimum slack as measurement records | Mandatory deterministic C++/Python gate; larger random sweeps are long runs |
| Spin interval / remainder | `python3 tools/verify_xc_spin_remainder.py --probe build/excgrid-xc-spin-remainder-probe --rows all --samples 256 --functional all` | `mpmath==1.3.0`; committed spin fixture rows; optional PySCF/Libxc oracle | Verify spin lower-bound enclosures, spin-edge refusals, segment levels and broken controls; preserve the sample count | Deterministic C++/Python gate; oracle row optional |
| D3 oracle | `python tools/oracle/run_dftd3_oracles.py --fixtures tests/data/dispersion_fixtures.json --out-dir tests/data/oracles`; then `python tools/oracle/build_dftd3_oracle_header.py --records tests/data/oracles --output tests/data/generated/dftd3_oracle.hpp` | `dftd3==1.7.0` | Water, benzene, CsF and equilateral argon trimer; 13 D3 families, both damping forms; energy/gradient/Hessian records | Controlled oracle regeneration; offline tests mandatory |
| D4 properties | `python tools/oracle/run_dftd4_properties.py --fixtures tests/data/dispersion_fixtures.json --out tests/data/oracles/dftd4_4.3.1_properties.json`; then `python tools/oracle/build_dftd4_properties_header.py` | `dftd4==4.3.1` public Python interface | Per-atom CN, charges, C6 and polarizabilities for 54 fixtures; charged systems retain their charge | Controlled oracle regeneration; offline tests mandatory |
| D4 derivatives | `python tools/oracle/run_dftd4_derivatives.py --fixtures tests/data/dispersion_fixtures.json --out tests/data/oracles/dftd4_4.3.1_derivatives.json`; then `python tools/oracle/build_dftd4_derivatives_header.py` | `dftd4==4.3.1`; finite differences of oracle analytic gradient at `1e-3` and `5e-4` Bohr | Energies/gradients for 54 fixtures; numerical Hessians for water, benzene, CsF, H3O+ and acetate (not analytic oracle Hessians) | Controlled oracle regeneration; offline tests mandatory |
| CUDA compile / device-link | CI `cuda-build` job; configure `-DEXCGRID_BUILD_CUDA=ON -DEXCGRID_CUDA_ARCHITECTURES=75` and build `excgrid-xc-device` and `excgrid-cuda-parity` | CI image `nvidia/cuda:13.3.1-devel-ubuntu24.04`; target arch 75 | NVCC compilation and device link only; **no GPU execution** | Mandatory compile-only CI; GPU parity is a separate real-GPU gate |
| CUDA runtime parity | `build/excgrid-cuda-parity` on an actual CUDA runner; regenerate only via `tools/gen_cuda_parity_bounds.py` after recording the measured run | Real GPU; architecture/model and driver captured in the parity record | Device outputs against committed measured bounds; never infer GPU success from compile-only CI | Long-running/manual until dedicated GPU CI exists |

## Environment pins

- CI oracle Python dependencies are pinned in `requirements-verif.txt`:
  Python 3.12, `pyscf==2.14.0`, `numpy==2.5.3`, `sympy==1.14.0`,
  `mpmath==1.3.0`.  PySCF oracle jobs run on Linux because upstream PySCF has
  no Windows wheels in the supported workflow.
- Vendored Yacas is 1.8.0 win64; its release asset and SHA-256 are recorded in
  `tools/yacas/YACAS_PROVENANCE.md`.
- The D3/D4 oracle records are offline fixtures under `tests/data/oracles/`;
  the reference programs are not build dependencies.
- The host CI matrix covers Windows/MSVC x64 Debug and Release, Windows ARM64/
  MSVC Release, Linux/GCC Debug and Release, Linux/Clang Debug and Release,
  Linux ASan+UBSan, Linux ARM64/GCC Release and macOS Intel/AppleClang Release.
- Current CUDA CI proves compile and device-link only; it is not a CUDA
  numerical test.  Device parity requires real GPU hardware.

## Verification commands

```bash
# Linux Release, full mandatory tests
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 4
ctest --test-dir build --output-on-failure

# Focused grid / radial / derivative / XC regression tests
ctest --test-dir build --output-on-failure \
  -R 'RadialGridTest|GridValidationTest|GridDerivativeSizeTest|GridDerivativeProviderTest|KernelTest|RegistryTest'

# Symbolic and numerical verification (Python 3.12; requirements-verif.txt)
python3 -m pip install -r requirements-verif.txt
python3 tools/verify_pyscf.py
python3 tools/verify_second_derivatives_sympy.py --group blocking
python3 tools/verify_xc_remainder_two_sided.py
python3 tools/verify_xc_spin_remainder.py --probe build/excgrid-xc-spin-remainder-probe --rows all --samples 256 --functional all

# Code-generation freshness (deliberately long)
python tools/regenerate.py --check

# CUDA compile/device-link only; no numerical execution implied
cmake -S . -B build-cuda \
  -DEXCGRID_BUILD_CUDA=ON -DEXCGRID_CUDA_ARCHITECTURES=75 -DEXCGRID_BUILD_TESTS=OFF
cmake --build build-cuda --target excgrid-xc-device excgrid-cuda-parity -j 4
```
