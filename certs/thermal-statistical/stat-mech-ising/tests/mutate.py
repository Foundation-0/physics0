"""Reject damaged certificates and detect source faults in disposable copies."""
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys

CORPUS = Path("corpus/certificates.txt")
BAD = Path(".build/damaged.txt")
PYTHON = [sys.executable, "-I", "-O", "-B", "-W", "error"]
COPY = Path(".build/python")
BINARIES = [PYTHON + ["python/verify.py"], [".build/verify"], [".build/verify-san"]]

# Prefix, zero-based field, index within its comma vector, replacement.
FIELDS = (
    ("TM 4", 2, 3, "1"),
    ("CHAIN", 3, 1, "0"),
    ("RING 9", 2, 0, "1"),
    ("RING 16", 7, 2, "-99"),
    ("TORUS 2 2", 3, 4, "6"),
    ("TORUS 4 4", 3, 16, "20525"),
    ("KW cube", 5, 1, "1"),
    ("KW torus3", 8, 3, "0"),
    ("KW fixed", 2, 0, "1"),
    ("FK k4", 4, 3, "47"),
    ("FK prism4", 6, 0, "65537"),
    ("FK petersen9", 7, 1, "127"),
    ("LY T3x3 3/5", 4, 1, "1"),
    ("LY C5 2/3", 6, 0, "0"),
    ("LY K4 1/2", 7, 0, "+++++"),
    ("LY K2 2", 11, 0, "2"),
    ("LY K3 3/2", 5, 2, "-2"),
    ("DRIVE erase", 4, 2, "2"),
    ("DRIVE three", 7, 0, "1"),
    ("DRIVE four", 11, 0, "6/4"),
    ("DRIVE scale", 13, 0, "-1"),
    ("DRIVE broken", 12, 0, "0"),
)


def damaged(data):
    lines = data.decode("ascii").splitlines(keepends=True)
    for prefix, field, slot, replacement in FIELDS:
        index, = [i for i, line in enumerate(lines) if line.startswith(prefix + " ")]
        fields = lines[index].split()
        vector = fields[field].split(",")
        vector[slot] = replacement
        fields[field] = ",".join(vector)
        changed = lines.copy()
        changed[index] = " ".join(fields) + "\n"
        yield prefix, "".join(changed).encode(), index + 1

    yield "empty", b"", 1
    yield "truncated", data[:-1], len(lines)
    yield "missing", "".join(lines[1:]).encode(), 1
    yield "reordered", "".join([lines[1], lines[0], *lines[2:]]).encode(), 1
    yield "duplicate", lines[0].encode() + data, 2
    yield "leading zero", data.replace(b"TM 1", b"TM 01", 1), 1
    yield "oversized", data.replace(b"TM 1", b"TM " + b"9"*8192, 1), 1
    yield "CRLF", data.replace(b"\n", b"\r\n"), 1
    yield "NUL", b"\0" + data, 1
    yield "appended", data + b"\n", None


# Each entry changes exactly one source expression. The last item is the
# precise failed invariant. Tracebacks, build failures and crashes never count.
PY_MUTANTS = (
    ("ising", "start == end", "start != end", "transfer trace"),
    ("ising", "gap == [0, 4, 0]", "gap == [0, 3, 0]", "difference of squared eigenvalues"),
    ("ising", "a + b for a, b in zip(direct", "a - b for a, b in zip(direct", "ring correlation"),
    ("duality", "if odd == 0:", "if odd != 0:", "cycle dimension"),
    ("duality", "wall = mask ^ twist", "wall = mask", "dual walls must cover each even set twice"),
    ("duality", "(1 << m) * c", "(1 << n) * c", "cleared Kramers-Wannier transform"),
    ("duality", "det < 0", "det > 0", "decreasing involution"),
    ("duality", "spin[k] += comb(equal, k)", "spin[k] += comb(equal, k) + 1", "FK spin polynomial"),
    ("duality", "- sum(coeff[1::2])", "+ sum(coeff[1::2])", "chromatic limit"),
    ("lee", "q, infinity = cayley(p)", "p[1] = 2 * p[0]\n    q, infinity = cayley(p)",
     "repeated root at infinity"),
    ("lee", "minus, plus = sturm(q)", "q[0] = 0\n    minus, plus = sturm(q)",
     "multiple finite Lee-Yang root"),
    ("lee", "[-c for c in remainder]", "[c for c in remainder]", "Lee-Yang verdict"),
    ("lee", "finite < degree if control", "finite == degree if control", "Lee-Yang verdict"),
    ("drive", "if corrupt and i == 1:", "if full_refresh and i == 1:", "detailed balance"),
    ("drive", "weights[t + 1][i], weights[t][i]", "weights[t + 1][j], weights[t][j]", "Crooks ratio"),
    ("drive", "Fraction(1, 12) if broken", "Fraction(0) if broken", "Jarzynski residual"),
    ("drive", "low > end_high", "low < end_high", "Landauer bound"),
)
C_MUTANTS = (
    ("ising", "result.p[j][j].c[k]", "result.p[j][j ^ 1].c[k]", "transfer trace"),
    ("ising", "gap.c[1] == 4", "gap.c[1] == 3", "spectral gap"),
    ("ising", "spin(bits, r) ? 1 : -1", "spin(bits, r) ? -1 : 1", "ring closed form"),
    ("duality", "boundary == 0", "boundary != 0", "dual subset coverage"),
    ("duality", "t & 1 ? seam_x : 0", "t & 1 ? seam_y : 0", "repeated domain wall"),
    ("duality", "power(2, m), spins[j]", "power(2, n), spins[j]", "high-temperature expansion"),
    ("duality", "det < 0", "det > 0", "decreasing on unit interval"),
    ("duality", "power(i + 2, c)", "power(i + 3, c)", "FK polynomial"),
    ("duality", "sub(cluster[i][k], chromatic)", "add(cluster[i][k], chromatic)", "proper colorings"),
    ("lee", "int infinity;", "p.c[1] = mul(2, p.c[0]);\n    int infinity;", "Cayley degree"),
    ("lee", "sturm(q, minus, plus);", "q.c[0] = 0;\n    sturm(q, minus, plus);",
     "nonconstant gcd in Sturm sequence"),
    ("lee", "a.c[j] = neg(a.c[j]);", "a.c[j] = add(0, a.c[j]);", "Lee-Yang verdict"),
    ("lee", "control ? finite < q.deg", "control ? finite == q.deg", "Lee-Yang verdict"),
    ("drive", "id == BROKEN && t == 1", "id == BIT && t == 1", "detailed balance"),
    ("drive", "s->w[t - 1][i], s->w[t][i]", "s->w[t - 1][j], s->w[t][j]", "Crooks"),
    ("drive", "rat(1, 12) : ri(0)", "ri(0) : ri(0)", "Jarzynski"),
    ("drive", "end.upper).n > 0", "end.upper).n < 0", "Landauer"),
)


def check(command, path, *, success=None, error=None):
    run = subprocess.run([*command, path], capture_output=True)
    wanted = ((0, success, b"") if error is None else
              (1, b"", f"verification failed: {error}\n".encode()))
    if (run.returncode, run.stdout, run.stderr) != wanted:
        raise ValueError(f"expected {wanted!r} from {command}, got {run}")


def edit(source, old, new):
    text = source.read_text()
    if text.count(old) != 1 or old == new:
        raise ValueError(f"ambiguous mutation site in {source}: {old!r}")
    return text.replace(old, new)


def certificates(data):
    seen = set()
    for name, changed, line in damaged(data):
        if changed == data or changed in seen:
            raise ValueError(f"ineffective mutation {name}")
        seen.add(changed)
        BAD.write_bytes(changed)
        for command in BINARIES:
            reason = "trailing data" if line is None else f"record {line} differs"
            if line is None and command != BINARIES[0]:
                reason += " or read error"
            check(command, BAD, error=reason)
    return len(seen)


def sources():
    # For the guard removal probes the mutant must wrongly accept an extra
    # byte. A valid-corpus replay alone could never expose this weakening.
    BAD.write_bytes(CORPUS.read_bytes() + b"\n")
    digest = hashlib.sha256(CORPUS.read_bytes()).hexdigest().encode() + b"\n"
    COPY.mkdir(exist_ok=True)
    for source in Path("python").glob("*.py"):
        shutil.copyfile(source, COPY / source.name)
    eof_py = ("verify", 'stream.read(1) == b""', "True", None)
    eof_c = ("io", "fgetc(source) == EOF && !ferror(source)", "!ferror(source)", None)
    for module, old, new, reason in (*PY_MUTANTS, eof_py):
        source = Path(f"python/{module}.py")
        target = COPY / source.name
        target.write_text(edit(source, old, new))
        check(PYTHON + [COPY / "verify.py"], CORPUS if reason else BAD, error=reason, success=digest)
        shutil.copyfile(source, target)
    for module, old, new, reason in (*C_MUTANTS, eof_c):
        Path(".build/mutant.c").write_text(edit(Path(f"c/{module}.c"), old, new))
        subprocess.run(["make", "-s", "mutant", f"MODULE={module}"], check=True,
                       env={**os.environ, "MAKEFLAGS": ""})
        for exe in (".build/mutant", ".build/mutant-san"):
            check([exe], CORPUS if reason else BAD, error=reason, success=digest)
    return len(PY_MUTANTS) + 1, len(C_MUTANTS) + 1


def main():
    os.chdir(Path(__file__).resolve().parents[1])
    data = CORPUS.read_bytes()
    for command in BINARIES:
        check(command, CORPUS, success=hashlib.sha256(data).hexdigest().encode() + b"\n")
    records = certificates(data)
    print(f"{records} record mutants killed by each of three verifiers", flush=True)
    py, c = sources()
    total = records + py + c
    print(f"{total}/{total} distinct mutants killed | records {records} | Python {py} | C {c}")
    print(f"{3*records + py + 2*c} mutant executions | no sanitizer diagnostics")


if __name__ == "__main__":
    main()
