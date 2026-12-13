"""Exercise file boundaries in disposable copies, bypassing the checksum gate."""

import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent

# Each edit targets the first occurrence. Include well-formed, wrong answers.
TRIALS = (
    ("levels", b'"n":0', b'"n":false', "transport_verify", "levels.n integer"),
    ("landau", b'"A":"3/2"', b'"A":"6/4"', "transport_verify", "landau.A reduced rational"),
    ("landau", b'"N_phi":1', b'"N_phi":2', "transport_verify", "torus orbitals"),
    ("gaps", b'"s":0,"t":1', b'"s":-1,"t":4', "tknn_verify", "centered solution"),
    ("gaps", b'"q":3', b'"q":3,"q":3', "tknn_verify", "gaps encoding or duplicate key"),
    ("centers", b'"s_pos":0', b'"s_pos":1', "dirac_verify", "wrong boundary intercept"),
    ("bands", b'[1,-2,1]', b'[2,-4,2]', "tknn_verify", "partial Chern sum"),
    ("hall", b'"y":32', b'"y":-32', "transport_verify", "integer residual"),
    ("drift", b'"a32":', b'"a32":9', "drift_verify", "invalid binary32 word"),
    ("drude", b'"slope":"1"', b'"slope":"0"', "transport_verify", "nonflat Hall law"),
)


def must_reject(work, command, reason):
    result = subprocess.run(command, cwd=work, capture_output=True, text=True, timeout=30)
    if result.returncode != 1 or reason not in result.stderr:
        raise ValueError(f"{command[-1]} failed to reject {reason!r}: {result.stderr}")


def run_tests(work):
    shutil.copytree(ROOT / "data", work / "data")
    shutil.copyfile(ROOT / "SHA256SUMS", work / "SHA256SUMS")
    for script in {trial[3] for trial in TRIALS} | {"generate"}:
        shutil.copyfile(ROOT / (script + ".py"), work / (script + ".py"))
    python = [sys.executable, "-I", "-B"]
    if sys.flags.optimize:
        python.append("-O")
    if "error" in sys.warnoptions:
        python.extend(("-W", "error"))

    native = 0
    for name, old, new, script, message in TRIALS:
        path = work / "data" / (name + ".jsonl")
        original = path.read_bytes()
        if old not in original:
            raise ValueError(f"absent fault target {name}")
        path.write_bytes(original.replace(old, new, 1))
        must_reject(work, [*python, script + ".py"], "ValueError: " + message)
        if len(sys.argv) == 2 and name in ("gaps", "hall"):
            must_reject(work, [str(Path(sys.argv[1]).resolve())], "native verification failed")
            native += 1
        path.write_bytes(original)

    (work / "SHA256SUMS").write_bytes(b"")
    must_reject(work, [*python, "generate.py"], "snapshot mismatch in SHA256SUMS")
    print(f"file corruptions rejected python={len(TRIALS)+1} native={native}")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        run_tests(Path(directory))
