#!/bin/bash
# Build the FUSE BMI wrapper + test driver on Plato.
# Requires: module load netcdf-fortran/4.6.1   (gcc/12.3 + StdEnv/2023 are default)
set -e
: "${WORK:?set WORK first}"
BUILD=$WORK/fuse-chearth/build
BMIDIR=$WORK/fuse-chearth/bmi
OUT=$WORK/bmi_build
mkdir -p "$OUT"; cd "$OUT"

# FUSE sources, in compile order, taken from the project's own Makefile
SRCS=$(cd "$BUILD" && make -Bn 2>/dev/null \
      | grep -o "[^ ]*FUSE_SRC[^ ]*\.f90" | awk '!seen[$0]++' \
      | grep -v 'fuse_driver\.f90' | grep -v '/functn\.f90' | grep -v '/sobol\.f90')
echo "compiling $(echo "$SRCS" | wc -l) FUSE sources + wrapper + test driver"

gfortran -O2 -cpp -ffree-line-length-none -J"$OUT" -I"$OUT" \
  -I"$(nf-config --includedir)" \
  "$OUT/bmif_2_0_iso.o" \
  $SRCS \
  "$BMIDIR/fuse_bmi.f90" \
  "$BMIDIR/test_fuse_bmi.f90" \
  $(nf-config --flibs) \
  -o "$OUT/test_fuse_bmi.exe"

echo "OK: $OUT/test_fuse_bmi.exe"
