#!/bin/bash
# Build the FUSE BMI wrapper + test driver on the CH-Earth base.
# Reuses the exact source list (in module order) from the verified fuse.exe
# build log, minus the standalone driver / SCE / sobol sources.
set -e

BUILD=$HOME/fuse-chearth/build
BMIDIR=$HOME/fuse-chearth/bmi
OUT=$BMIDIR/build_bmi
HDF5_LIB=/usr/lib/x86_64-linux-gnu/hdf5/serial
LOG=$BUILD/build3.log

mkdir -p "$OUT"
cd "$OUT"

# BMI 2.0 Fortran spec module (reused from the old verified build)
cp $HOME/fuse/bmi_build/bmif_2_0_iso.o .
cp $HOME/fuse/bmi_build/bmif_2_0_iso.mod .

# FUSE sources in compile order, from the successful build log
SRCS=$(grep -o "$HOME/fuse-chearth[^ ]*\.f90" "$LOG" | awk '!seen[$0]++' \
      | grep -v 'fuse_driver\.f90' \
      | grep -v '/functn\.f90' \
      | grep -v '/sobol\.f90')

N=$(echo "$SRCS" | wc -l)
echo "Compiling $N FUSE sources + BMI wrapper + test driver..."

gfortran -O2 -cpp -ffree-line-length-none -I. -I/usr/include \
  bmif_2_0_iso.o \
  $SRCS \
  "$BMIDIR/fuse_bmi.f90" \
  "$BMIDIR/test_fuse_bmi.f90" \
  -L"$HDF5_LIB" -lhdf5 -lhdf5_hl \
  -L/usr/lib/x86_64-linux-gnu -lnetcdff -lnetcdf \
  -o "$OUT/test_fuse_bmi.exe"

echo "OK: built $OUT/test_fuse_bmi.exe"
