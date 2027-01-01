#!/usr/bin/env python3
"""Corrupted certificates that both verifiers must reject.  Usage: negative_controls.py CHECKER_BINARY [fast|psd]"""
import sys, os, subprocess, tempfile
import verify_crown as V
from concurrent.futures import ProcessPoolExecutor
here = os.path.dirname(os.path.abspath(__file__)); src = os.path.join(here, "certificates", "crown18-four-spin-null.txt")
ic = os.path.abspath(sys.argv[1]); mode = sys.argv[2] if len(sys.argv) > 2 else "fast"
L0 = open(src).read().splitlines()
bi = [i for i, l in enumerate(L0) if l.startswith("b ")]; qi = [i for i, l in enumerate(L0) if l.startswith("q ")]; si = [i for i, l in enumerate(L0) if l.startswith("site ")]
def edit(i, k, f):
    M = list(L0); t = M[i].split(); t[k] = str(f(int(t[k]))); M[i] = " ".join(t); return M
def setL(x): return ["L %d" % x if l.startswith("L ") else l for l in L0]
fast = {}
for i in bi[::12]: fast[f"bond weight +1, line {i+1}"] = edit(i, 3, lambda x: x+1)
for i in qi[::150]: fast[f"quad weight +1, line {i+1}"] = edit(i, 5, lambda x: x+1)
for i in qi[::500]: fast[f"quad deleted, line {i+1}"] = L0[:i]+L0[i+1:]
for i in si[::4]: fast[f"site moved, line {i+1}"] = edit(i, 2, lambda x: x+2)
fast["site duplicated"] = edit(si[3], 2, lambda x: int(L0[si[2]].split()[3])) 
fast["D changed"] = ["D 1000000001" if l.startswith("D ") else l for l in L0]
fast["duplicate L"] = L0+["L -1"]; fast["duplicate term"] = L0+[L0[qi[0]]]; fast["float token"] = L0+["b 0 1 1.5"]; fast["unknown record"] = L0+["x 1"]
# compensated edit: keeps every lattice class at its target but breaks the cluster symmetry
k1, k2 = bi[0], next(i for i in bi[1:] if "b 0 5 " in L0[i]); M = edit(k1, 3, lambda x: x+1000); t = M[k2].split(); t[3] = str(int(t[3])-1000); M[k2] = " ".join(t); fast["cover-neutral symmetry breaking"] = M
psd = {"L raised to -0.5387129 (2e-7 above the cluster minimum)": setL(-538712900), "L raised to -0.5380": setL(-538000000)}
def both(name, lines):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f: f.write("\n".join(lines)+"\n")
    try:
        try: V.verify(f.name, log=lambda *_: None, cover_only=(mode == "fast")); a = "ACCEPTED"
        except V.Reject as e: a = f"reject ({e})"
        r = subprocess.run([ic, f.name], capture_output=True, text=True); b = r.stdout.strip().splitlines()[-1] if r.returncode == 1 else "ACCEPTED" if r.returncode == 0 else f"crash {r.returncode}"
    finally: os.unlink(f.name)
    return name, a, b
bad = 0; todo = fast if mode == "fast" else psd
with ProcessPoolExecutor(4 if mode == "fast" else 1) as ex:
    for name, a, b in ex.map(both, list(todo), list(todo.values())):
        ok = a.startswith("reject") and b.startswith("REJECT"); bad += not ok; print("killed" if ok else "SURVIVED", "|", name, "|", a, "|", b)
print(f"{len(todo)-bad}/{len(todo)} rejected by both verifiers"); sys.exit(bad > 0)
