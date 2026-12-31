#!/bin/bash
# build, axioms and leanchecker inside one lock acquisition; refuses to start without 12 GiB available
cd "$(dirname "$0")"; a=$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo); g=$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits 2>/dev/null || echo 0)
echo "lock acquired $(date +%T) MemAvailable=${a}GiB gpu=${g}MiB"; [ "$a" -ge 12 ] && [ "$g" -lt 200 ] || { echo "guard: not starting"; exit 3; }
s=$SECONDS; timeout 280 lake build 2>&1 | tail -n 15; b=${PIPESTATUS[0]}; echo "lake build rc=$b seconds=$((SECONDS-s))"; [ $b -eq 0 ] || exit 1
printf 'import KagomeHeisenberg\nopen Kagome\n#print axioms kagome_energy_bound\n#print axioms cluster_nonneg\n#print axioms chk_sound\n#print axioms cert_ok\n#print axioms weight_rest\n' > /tmp/kagome_ax.lean
lake env lean /tmp/kagome_ax.lean 2>&1
s=$SECONDS; timeout 300 lake env $HOME/.local/bin/leanchecker --fresh KagomeHeisenberg 2>&1 | tail -n 5; r=${PIPESTATUS[0]}; echo "leanchecker --fresh rc=$r seconds=$((SECONDS-s))"
