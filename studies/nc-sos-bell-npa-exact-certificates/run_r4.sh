#!/usr/bin/env bash
# 3x R4 parity: verify_nc_sos_bell.py, independent_recheck.py and mutate_nc_sos_bell.py are each run under
#   -I -B   |   -I -O -B   |   -I -B -W error
# and must exit 0 with 0 stderr bytes and byte-identical stdout across the three modes.
# Writes verification_report.json, independent_recheck_report.json, mutation_report.json and R4.json.
# Sealing (SHA256SUMS) is a separate step: ./seal_sha256sums.sh (run after the final report is written).
set -u
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
find . -name '__pycache__' -prune -exec rm -rf {} +
rm -rf r4_runs
mkdir -p r4_runs
modes=("-I -B" "-I -O -B" "-I -B -W error")
tags=("IB" "IOB" "IBWerror")
for script in verify_nc_sos_bell.py independent_recheck.py mutate_nc_sos_bell.py; do
  base="${script%.py}"
  for i in 0 1 2; do
    start=$(date +%s.%N)
    # shellcheck disable=SC2086
    /usr/bin/python3 ${modes[$i]} "$script" > "r4_runs/${base}.${tags[$i]}.out" 2> "r4_runs/${base}.${tags[$i]}.err"
    echo $? > "r4_runs/${base}.${tags[$i]}.rc"
    end=$(date +%s.%N)
    echo "$start $end" > "r4_runs/${base}.${tags[$i]}.time"
  done
done
cp r4_runs/verify_nc_sos_bell.IB.out verification_report.json
cp r4_runs/independent_recheck.IB.out independent_recheck_report.json
cp r4_runs/mutate_nc_sos_bell.IB.out mutation_report.json
/usr/bin/python3 -I -B -W error - <<'EOF'
import hashlib, json, sys
from fractions import Fraction


def rd(path, mode="rb"):
    with open(path, mode) as fh:
        return fh.read()


runs = {}
ok = True
for base in ("verify_nc_sos_bell", "independent_recheck", "mutate_nc_sos_bell"):
    entry = {}
    hashes = set()
    for tag, flags in (("IB", "-I -B"), ("IOB", "-I -O -B"), ("IBWerror", "-I -B -W error")):
        out = rd("r4_runs/%s.%s.out" % (base, tag))
        err = rd("r4_runs/%s.%s.err" % (base, tag))
        rc = int(rd("r4_runs/%s.%s.rc" % (base, tag), "r").strip())
        t0, t1 = rd("r4_runs/%s.%s.time" % (base, tag), "r").split()
        h = hashlib.sha256(out).hexdigest()
        hashes.add(h)
        entry[tag] = {"flags": flags, "exit": rc, "stderr_bytes": len(err), "stdout_sha256": h,
                      "stdout_bytes": len(out), "wall_seconds": "%d.%d" % divmod(round((Fraction(t1) - Fraction(t0)) * 10), 10)}
        ok = ok and rc == 0 and len(err) == 0
    entry["byte_identical_stdout"] = len(hashes) == 1
    ok = ok and len(hashes) == 1
    runs[base + ".py"] = entry
ver = json.loads(rd("verification_report.json"))
ind = json.loads(rd("independent_recheck_report.json"))
mut = json.loads(rd("mutation_report.json"))
rep = {"environment": {"CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1", "LC_ALL": "C",
                       "python": sys.version.split()[0], "interpreter": "/usr/bin/python3"},
       "runs": runs,
       "summary": {"verify_ALL_PASS": ver["ALL_PASS"], "verify_n_verified": ver["n_verified"],
                   "verify_manifest": ver["manifest"],
                   "independent_ALL_PASS": ind["ALL_PASS"], "independent_n_rechecked": ind["n_rechecked"],
                   "mutation_ALL_KILLED": mut["ALL_KILLED"], "mutation_kill_rate": mut["kill_rate"],
                   "mutation_n_classes": mut["n_classes"], "kernel_kats_pass": mut["kernel_kats_pass"]},
       }
rep["R4_pass"] = bool(ok and ver["ALL_PASS"] and ind["ALL_PASS"] and mut["ALL_KILLED"])
with open("R4.json", "w", encoding="ascii", newline="\n") as fh:
    fh.write(json.dumps(rep, indent=1, sort_keys=True) + "\n")
print("R4_pass", rep["R4_pass"])
sys.exit(0 if rep["R4_pass"] else 1)
EOF
rc=$?
rm -rf r4_runs
find . -name '__pycache__' -prune -exec rm -rf {} +
exit $rc
