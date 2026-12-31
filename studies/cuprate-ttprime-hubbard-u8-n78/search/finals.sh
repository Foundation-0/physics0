#!/bin/bash
# final certificates, one after another; each capped at 2 GiB; waits for 2 GiB of free host memory
cd "$(dirname "$0")"
for j in "$@"; do set -- $j
  until [ $(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo) -ge 2 ]; do sleep 5; done
  OPENBLAS_NUM_THREADS=1 TH=6 CAP=500 TOL=3e-6 TP_EXACT=$2 systemd-run --user --scope -q -p MemoryMax=2G -p MemorySwapMax=0 ${PYTHON:-python3} -u final.py $1 'S_("J_125")' 40 > log/final_$1.log 2>&1
  echo "$1 rc $?" >> log/finals.out
done
