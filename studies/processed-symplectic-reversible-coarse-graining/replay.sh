#!/usr/bin/env bash
# All outputs are placed in a new directory, including regenerated receipts.
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
dir=$(mktemp -d)
echo "Replaying in $dir"
cd "$dir"
export CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
ulimit -v 1048576
cp "$src"/*.h "$src"/*.c "$src"/*.py "$src"/*.sh "$src"/published_receipt.txt "$src"/requirements.txt .
./r4.sh
if [[ ${1:-} == verify ]]; then exit 0; fi
cflags=(-std=c11 -O3 -march=native -Wall -Wextra -Werror)
gcc "${cflags[@]}" bench.c -lm -o bench
gcc "${cflags[@]}" entropy.c -lm -o entropy
gcc "${cflags[@]}" avf.c -lm -o avf
taskset -c "${CPU:-2}" ./bench convergence
taskset -c "${CPU:-2}" ./avf >avf.csv
taskset -c "${CPU:-15}" ./bench fields
taskset -c "${CPU:-15}" ./bench solar >solar_reference.txt
taskset -c "${CPU:-4}" ./entropy >entropy.csv
taskset -c "${CPU:-4}" ./entropy --ensemble >ensemble.csv
./fields_resolution.sh
taskset -c "${CPU:-3}" ./bench kepler
taskset -c "${CPU:-15}" ./bench eccentric
taskset -c "${CPU:-2}" ./bench lift
taskset -c "${CPU:-11}" ./bench refine
taskset -c "${CPU:-15}" ./bench repeats
python3 -I -B -W error tables.py >tables.md
echo "New data and tables in $dir"
