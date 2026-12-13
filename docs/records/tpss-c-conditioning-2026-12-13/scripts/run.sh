#!/usr/bin/env bash
# Reproduces the host-side conditioning experiments on Linux (GCC 13+, x86-64 with FMA).
# Usage: bash run.sh /path/to/excgrid-checkout   (tested at main 39322cb)
set -euo pipefail
X=$(realpath "$1"); H=$(cd "$(dirname "$0")" && pwd); W=$(mktemp -d)
mkdir -p "$W/src" "$W/stub/excgrid" "$W/obj" "$W/obj_fma"
printf '#pragma once\n#define EXCGRID_XC_EXPORT\n' > "$W/stub/excgrid/xc_export.h"
cp "$H"/src/*.cpp "$H"/src/noise.hpp "$W/src/"
# The generated kernels, with every elementary call routed through the noise injector.
for f in becke88_exchange lyp_correlation tpss_correlation pbe_correlation; do
  sed -e 's/std::exp(/nz::exp_(/g; s/std::log(/nz::log_(/g; s/std::pow(/nz::pow_(/g; s/std::sqrt(/nz::sqrt_(/g; s/std::atan(/nz::atan_(/g' \
      -e 's|#include "excgrid/kernel.hpp"|#include "excgrid/kernel.hpp"\n#include "noise.hpp"|' "$X/generated/$f.cpp" > "$W/src/$f.cpp"
done
F="-std=c++23 -O2 -w -I$X/include -I$W/stub -I$W/src"
for f in becke88_exchange lyp_correlation tpss_correlation pbe_correlation; do
  g++ $F -ffp-contract=off -c "$W/src/$f.cpp" -o "$W/obj/$f.o" &
  g++ $F -ffp-contract=fast -mfma -c "$W/src/$f.cpp" -o "$W/obj_fma/$f.o" &
done; wait
cd "$W"
g++ $F -ffp-contract=off src/driver.cpp obj/*.o -o noise && ./noise 20000 8 > noise_narrow.txt
g++ $F -ffp-contract=off src/driver_wide.cpp obj/*.o -o noisew && ./noisew 20000 8 > noise_wide.txt
g++ $F -ffp-contract=off src/switch3.cpp obj/pbe_correlation.o obj/tpss_correlation.o -o sw && ./sw > tpss_c_switch_and_polarisation.txt
for v in "" _wide; do
  g++ $F -ffp-contract=off src/dump$v.cpp obj/*.o -o d_off && g++ $F -ffp-contract=off src/dump$v.cpp obj_fma/*.o -o d_fma
  ./d_off > off.txt && ./d_fma > fma.txt && python3 -I "$H/compare_dumps.py" off.txt fma.txt > fma${v:-_narrow}.txt
done
echo "results in $W"
