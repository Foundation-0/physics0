#!/bin/bash
# run.sh tag 'seed expression' : capped float run (TP=t', UU=U, NN=density); 6 GiB hard memory cap
t=$1; shift; cd "$(dirname "$0")"
OPENBLAS_NUM_THREADS=1 TOL=${TOL:-1e-4} TH=${TH:-6} CAP=${CAP:-90} systemd-run --user --scope -q -p MemoryMax=${MEM:-6G} -p MemorySwapMax=0 timeout $(( ${CAP:-90} + 60 )) ${PYTHON:-python3} -u s1.py $t "$@" > log/$t.log 2>&1
{ head -1 log/$t.log; tail -1 log/$t.log; } | cut -c1-330
