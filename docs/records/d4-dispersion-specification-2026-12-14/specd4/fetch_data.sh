#!/bin/sh
# Fetch the numerical tables read by specd4.py: dftd4 v4.3.1 and the multicharge
# revision that dftd4 4.3.1 was built against in this work. The files are LGPL-3.0
# (dftd4) and Apache-2.0 (multicharge); they are downloaded, not redistributed here.
set -e
mkdir -p data
D=https://raw.githubusercontent.com/dftd4/dftd4/v4.3.1/src/dftd4
M=https://raw.githubusercontent.com/grimme-lab/multicharge/f77ae0e5eb475d946d5ceaea017da8f739acfe78/src/multicharge/param
curl -fsSL -o data/reference.inc "$D/reference.inc"
for f in hardness zeff r4r2 en covrad; do curl -fsSL -o "data/$f.f90" "$D/data/$f.f90"; done
curl -fsSL -o data/eeq2019.f90 "$M/eeq2019.f90"
