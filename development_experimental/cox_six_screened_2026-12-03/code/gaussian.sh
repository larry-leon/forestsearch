#!/usr/bin/env bash
# The input directory contains pop_{-1,0,1}.npz. The output holds atomic per-scramble records.
set -eu
src=$(dirname "$0")
pop=$1
out=$2
mkdir -p "$out"
g++ -O3 -march=native -fopenmp -fPIC -shared "$src/moments.cpp" -o "$out/moments.so"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for label in coarse primary fine; do
  case "$label" in
    coarse) n=10; b=9; m=9; reps=8 ;;
    primary) n=11; b=10; m=10; reps=12 ;;
    fine) n=10; b=11; m=11; reps=8 ;;
  esac
  python3 "$src/gaussian.py" --pop "$pop" --lib "$out/moments.so" --out "$out" --label "$label" --n "$n" --b "$b" --m "$m" --reps "$reps" --jobs "${SIX_GAUSS_JOBS:-6}" --threads "${SIX_GAUSS_THREADS:-5}"
done
