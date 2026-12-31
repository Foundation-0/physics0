#!/usr/bin/env bash
set -euo pipefail
export CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1
ulimit -v 524288
cd "$(dirname "$0")"
scratch=$(mktemp -d)
trap 'rm -f "$scratch/probe" "$scratch/output"; rmdir "$scratch"' EXIT
echo 'grid,method,steps,relative_stationarity_defect,signed_phase,relative_L2' > "$scratch/output"
for n in 128 256 512; do
  gcc -std=c11 -march=native -O3 -Wall -Wextra -pedantic -Werror -DFIELD_GRID_SIZE="$n" fields_resolution.c -lm -o "$scratch/probe"
  taskset -c "${CPU:-6}" "$scratch/probe" >> "$scratch/output"
done
mv "$scratch/output" nls_resolution.csv
