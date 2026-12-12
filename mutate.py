"""Exercise controlled algorithm faults in disposable source copies."""

import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
MODES = (("-I", "-B"), ("-I", "-O", "-B"), ("-I", "-B", "-W", "error"))


def edit(file, old, new):
    source = (ROOT / file).read_text(encoding="utf-8")
    if source.count(old) != 1:
        raise RuntimeError(f"stale mutation site in {file}: {old}")
    return source.replace(old, new)


def python_faults(work):
    # Each altered producer writes its own matching hashes. Only the
    # independent certificate checks can reject the modified mathematics.
    shutil.copy(ROOT / "verify.py", work)
    shutil.copytree(ROOT / "certs", work / "certs")
    changes = [
        ("(1 - eps[i]) * f", "(1 - eps[i]/2) * f", "radiosity residual"),
        ("(b - Q(1, 3))", "(b - Q(1, 4))", "S4 second moment"),
        ("x+(s-x)*2*dt", "x+(s-x)*dt", "diamond balance"),
        ("1 + dt/mu", "1 + 2*dt/mu", "step attenuation"),
        ("cast(1-eps)", "cast(1-eps/2)", "wrong binary32"),
    ]
    for before, after, diagnostic in changes:
        (work / "generate.py").write_text(edit("generate.py", before, after), encoding="utf-8")
        subprocess.run([sys.executable, "-I", "-B", "-W", "error", "generate.py", "--write"],
                       cwd=work, check=True, stdout=subprocess.DEVNULL)
        for mode in MODES:
            result = subprocess.run([sys.executable, *mode, "verify.py"], cwd=work,
                                    text=True, capture_output=True)
            if result.returncode != 1 or diagnostic not in result.stderr.splitlines()[-1]:
                raise RuntimeError(f"expected {diagnostic} for {before}\n{result.stderr}")
    print(f"Python producer mutants rejected={len(changes)} modes={len(MODES)}", flush=True)


def native_faults(work, compiler):
    folder = work / "native"
    shutil.copytree(ROOT / "native", folder)
    exe = work / "verifier"

    def build_and_run():
        subprocess.run([*compiler, "native/verify.c", "native/kernels.c", "-o", str(exe)],
                       cwd=work, check=True)
        return subprocess.run([str(exe)], text=True, capture_output=True)

    control = build_and_run()
    control.check_returncode()
    changes = [
        ("kernels.c", "(2*m - t)*x", "(2*m + t)*x"),
        ("kernels.c", "t*src)*q", "t*src)*p"),
        ("kernels.c", "net += y->q", "net -= 2*y->q"),
        ("kernels.c", "aj - x->r", "aj + x->r"),
    ]
    if "preferred=avx" in control.stdout:
        changes.extend([
            ("vectors.inc", "SIGNBIT(x)", "SIGNBIT(y)"),
            ("vectors.inc", "MUL(ts, q)", "MUL(ts, p)"),
            ("vectors.inc", "MUL(r, dot)", "MUL(r, aj)"),
            ("vectors.inc", "ADD(net, q)", "ADD(net, aj)"),
        ])
    for filename, before, after in changes:
        (folder / filename).write_text(edit("native/" + filename, before, after), encoding="utf-8")
        result = build_and_run()
        shutil.copy(ROOT / "native" / filename, folder)
        if result.returncode != 1 or not result.stderr.startswith("failed at line "):
            raise RuntimeError(f"expected a native check failure for {before}\n{result.stderr}")
    print(f"C kernel mutants rejected={len(changes)}")


if __name__ == "__main__":
    with TemporaryDirectory() as temp:
        python_faults(Path(temp))
        native_faults(Path(temp), sys.argv[1:] or ["cc", "-std=c11"])
