"""Require algebraic and native source faults to compile, run and be detected."""

import subprocess
import sys
import tempfile
from pathlib import Path


PROOF_FAULTS = (
    ("2*x, 1 - x*x", "2*x, 1 + x*x"),
    ("h, c = x + y, 1 + x*y", "h, c = x + y, 1"),
    ("m = multiply(by, bx)", "m = multiply(bx, by)"),
    ("a*e + b*d, s*t", "a*e + b*d + g - k, s*t"),
    ("(0, r, -z)", "(0, r, z)"),
)
SCALAR_FAULTS = (
    ("- a[3]*b[3]", "+ a[3]*b[3]"),
    ("A+4*j+k", "A+4*j+(k+1)%4"),
    ("- d*d*inner(p, p)", "- d*inner(p, p)"),
    ("j == 1 ? r[j]", "j == 2 ? r[j]"),
    ("- inner(r[j], r[j])", "+ inner(r[j], r[j])"),
)
VECTOR_FAULTS = (
    ("SUB(NORM(ap), NORM(dp))", "ADD(NORM(ap), NORM(dp))"),
    ("STORE(T, t)", "STORE(T, u)"),
)


def replace_once(source, old, new):
    if source.count(old) != 1:
        raise ValueError(f"stale mutation site {old!r}")
    return source.replace(old, new)


def reject(command, diagnostic):
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 1 or diagnostic not in result.stderr:
        raise ValueError(f"mutant escaped or failed unexpectedly: {result}")


def proof_tests(directory):
    source = Path("proofs.py").read_text(encoding="utf-8")
    path = directory / "proof.py"
    for fault in PROOF_FAULTS:
        path.write_text(replace_once(source, *fault), encoding="utf-8")
        reject([sys.executable, "-I", "-B", "-W", "error", path], " failed at (")


def native_tests(directory, binary, compiler):
    output = subprocess.check_output([binary], text=True)
    scalar = Path("native/engine.c").read_text(encoding="ascii")
    simd = Path("native/simd.inc").read_text(encoding="ascii")
    tests = [(replace_once(scalar, *fault), simd) for fault in SCALAR_FAULTS]
    if "AVX" in output:
        tests.extend((scalar, replace_once(simd, *fault)) for fault in VECTOR_FAULTS)
    engine = directory / "engine.c"
    exe = directory / "mutant"
    for c, inc in tests:
        engine.write_text(c, encoding="ascii")
        (directory / "simd.inc").write_text(inc, encoding="ascii")
        subprocess.run([*compiler, "-Inative", engine, "native/main.c", "-o", exe],
                       check=True)
        reject([exe], "result mismatch in ")
    return len(tests)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir="build") as tmp:
        proof_tests(Path(tmp))
        count = native_tests(Path(tmp), sys.argv[1], sys.argv[2:])
        print(f"Source faults detected: {len(PROOF_FAULTS)} Python, {count} native")
