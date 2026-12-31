#!/bin/bash
# 3x R4: the three interpreter modes run at the same time; receipt in R4.txt
cd "$(dirname "$0")"; V=verify_cuprate_ttprime_hubbard.py; T=$(mktemp -d)
run(){ n=$1; shift; s=$(date +%s); "$@" $V > $T/$n.out 2> $T/$n.err; echo "$* $V rc=$? stderr_bytes=$(stat -c %s $T/$n.err) stdout_sha256=$(sha256sum < $T/$n.out | cut -c1-64) wall=$(( $(date +%s)-s ))s" > $T/$n.line; }
run a python3 -I -B & run b python3 -I -O -B & run c python3 -I -B -W error & wait
{ echo "3x R4 parity of $V  ($(python3 -V), $(date '+%Y-%m-%d %H:%M:%S %Z'))"; sha256sum $V cert_t*.json.gz; echo; cat $T/a.line $T/b.line $T/c.line; echo
  cmp $T/a.out $T/b.out && cmp $T/a.out $T/c.out && echo "stdout byte-identical in all three runs"
  python3 -I - $V <<'P'
import ast,sys
t=ast.parse(open(sys.argv[1]).read());n=list(ast.walk(t))
print('static scan: assert statements %d, float literals %d, uses of the name float %d'%(sum(isinstance(z,ast.Assert) for z in n),sum(isinstance(z,ast.Constant) and isinstance(z.value,(float,complex)) for z in n),sum(isinstance(z,ast.Name) and z.id=='float' for z in n)))
P
  echo; echo "---- stdout ----"; cat $T/a.out; } > R4.txt 2>&1; cat $T/a.line $T/b.line $T/c.line; rm -r $T
