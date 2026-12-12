"""Change individual formulas in disposable source copies and check diagnoses."""

from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parent
# A mutant must reach the intended independent check. Compilation failures,
# crashes and incidental exceptions do not count as detections.
PYTHON_FAULTS = (
    ("chain", "x/y))", "x*y))", "chain rational trace mismatch"),
    ("spins", "state[a] * state[b]", "state[a] * state[b] + 1", "Laurent coefficient mismatch"),
    ("transfer", "vertical[i] + vertical[j]", "vertical[i] - vertical[j]",
     "Laurent coefficient mismatch"),
    ("loops", "(-1) ** a", "1 ** a", "Laurent coefficient mismatch"),
    ("walls", "w ^ row_twist for", "w ^ col_twist for", "loop and wall edge sets differ"),
    ("duality", "other.b**2", "other.b**2 + 1", "fixed-point residual"),
    ("lee_yang", "new[j] -= c", "new[j] += c", "Chebyshev lift mismatch"),
    ("obstructions", "yield _overflow(100, Fraction(3), Fraction(4, 5))",
     "yield _overflow(100, Fraction(3), Fraction(3, 5))", "incorrect normalized correlation"),
)
C_FAULTS = (
    ("scalar", "broken << 1", "broken << 0", "spins"),
    ("scalar", "s ^ v ^ above", "(s ^ v) | above", "loops"),
    ("scalar", "(u - v) << 1", "(u + v) << 1", "algebra"),
    ("scalar", "MUL32(d, f)) << 2", "MUL32(d, f)) << 1", "algebra"),
    ("AVX2", "LOAD(bits + i)", "LOAD(bits + i) ^ SPLAT(LANES == 4)", "spins"),
    ("AVX-512F", "STORE(out->field[DUAL]", "if (LANES != 8) STORE(out->field[DUAL]", "algebra"),
)


def change(original, old, new):
    text = original.read_text(encoding="utf-8")
    if text.count(old) != 1:
        raise ValueError(f"mutation site changed in {original.name}: {old}")
    return text.replace(old, new)


def rejected(work, command, diagnosis):
    result = subprocess.run(command, cwd=work, capture_output=True, text=True)
    lines = result.stderr.splitlines()
    if result.returncode != 1 or not lines or diagnosis not in lines[-1]:
        raise ValueError(f"expected {diagnosis!r}, got exit {result.returncode} {result.stderr}")


def test_python(work):
    shutil.copytree(ROOT / "certs", work / "certs")
    for name, old, new, diagnosis in PYTHON_FAULTS:
        path = Path("certs") / f"{name}.py"
        (work / path).write_text(change(ROOT / path, old, new), encoding="utf-8")
        module = "strip" if name in ("spins", "transfer", "loops", "walls") else name
        run = (f"import sys; sys.path.insert(0, '.'); from certs import {module}; "
               f"list({module}.records())")
        rejected(work, [sys.executable, "-I", "-B", "-W", "error", "-c", run],
                 f"ValueError: {diagnosis}")
        shutil.copyfile(ROOT / path, work / path)


def test_native(work):
    shutil.copytree(ROOT / "native", work / "native")
    shutil.copyfile(ROOT / "Makefile", work / "Makefile")
    path = Path("native/kernels.inc")
    baseline = subprocess.check_output([ROOT / "build/ising"], text=True)
    killed = 0
    for backend, old, new, kernel in C_FAULTS:
        if f"{backend} differing_bits=0" not in baseline.splitlines():
            continue
        (work / path).write_text(change(ROOT / path, old, new), encoding="utf-8")
        subprocess.run(["make", "-sB", "build/ising"], cwd=work, check=True)
        rejected(work, ["./build/ising"], f"FAIL {backend} {kernel} output mismatch")
        killed += 1
    if killed < 4:
        raise ValueError("incomplete source mutations")
    return killed


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=ROOT / "build") as directory:
        test_python(Path(directory))
        c_killed = test_native(Path(directory))
    print(f"source mutants killed: {len(PYTHON_FAULTS)} Python, {c_killed} C")
