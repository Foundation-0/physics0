#!/usr/bin/env python3
"""Reproduce the sealed R4 record, or explicitly regenerate it after an edit."""
import hashlib
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
v = type("Verifier",(),runpy.run_path(str(ROOT/"verify_3d_magnets.py")))
FLAGS = [["-I","-B"],["-I","-O","-B"],["-I","-B","-W","error"]]
PROGRAMS = ["verify_3d_magnets.py","mutate_3d_magnets.py"]
ENV = dict(os.environ,CUDA_VISIBLE_DEVICES="",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")


def seal():
    lines = [v.digest((ROOT/p).read_bytes())+"  "+p+"\n" for p in sorted(v.FILES|v.CERTS)]
    (ROOT/"SHA256SUMS").write_text("".join(lines),encoding="ascii")


def execute(script,flags):
    cmd = ["python3",*flags,script]
    result = subprocess.run(cmd,capture_output=True,cwd=ROOT,env=ENV,check=False)
    if result.returncode or result.stderr:
        raise RuntimeError((cmd,result.returncode,result.stderr,result.stdout))
    obj = v.parse(result.stdout)
    v.check(obj["status"]=="ok","replay")
    return result.stdout


def record(reference):
    runs = []
    for script,raw in reference.items():
        for flags in FLAGS:
            runs.append(dict(argv=["python3",*flags,script],returncode=0,stderr_bytes=0,
                             stdout_bytes=len(raw),stdout_sha256=hashlib.sha256(raw).hexdigest()))
    return v.packed({"environment":{"CUDA_VISIBLE_DEVICES":""},"runs":runs,
                     "stdout":{s:v.parse(raw) for s,raw in reference.items()}})+b"\n"


def main():
    receipt = ROOT/"R4.json"
    if sys.argv[1:]==["--seal"]:
        if not receipt.exists():
            receipt.write_bytes(b"{}\n")
        seal()
        # Bootstrap expected bytes, then run all six commands against the
        # finished receipt and finished checksums to avoid circular hashes.
        reference = {s:execute(s,FLAGS[0]) for s in PROGRAMS}
        receipt.write_bytes(record(reference))
        seal()
    elif sys.argv[1:]:
        raise SystemExit("usage: replay_3d_magnets.py [--seal]")
    v.load()
    reference = {}
    for script in PROGRAMS:
        for flags in FLAGS:
            raw = execute(script,flags)
            v.check(reference.setdefault(script,raw)==raw,"stdout parity")
    v.check(record(reference)==receipt.read_bytes(),"R4 mismatch")
    result = subprocess.run(["sha256sum","-c","SHA256SUMS"],cwd=ROOT,capture_output=True,env=ENV)
    v.check(result.returncode==0 and not result.stderr,"manifest replay")
    print(v.packed({"status":"ok","runs":len(PROGRAMS)*len(FLAGS),"byte_identical":True,
                    "manifest":"ok","receipt_sha256":v.digest(receipt.read_bytes())}).decode("ascii"))


if __name__=="__main__":
    main()
