"""Run targeted source mutations in a disposable copy of the package.

Each edit must have one source site, import successfully, and either violate
an exact identity or change a result. The original package must pass first.
"""

import importlib
from fractions import Fraction as F
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]

# Pair the original expression with its replacement. Probe groups keep runs
# short and identify the mathematical consequence of each change.
EDITS = {
    ("exact", "algebra"): [
        ("self.re + b.re", "self.re - b.re"),
        ("self.im + b.im", "self.im - b.im"),
        ("-self.re, -self.im", "self.re, -self.im"),
        ("-self.re, -self.im", "-self.re, self.im"),
        ("self.re * b.re -", "self.re * b.re +"),
        ("self.re * b.im +", "self.re * b.im -"),
        ("self.re / d", "self.re * d"),
        ("self.im / d", "self.im * d"),
        ("self.re or self.im", "self.re and self.im"),
        ("Q(self.re, -self.im)", "Q(self.re, self.im)"),
        ("self.re ** 2 +", "self.re ** 2 -"),
        ("z.conj() for z", "z for z"),
        ("x * y for x, y", "x * y.conj() for x, y"),
        ("i == j else ZERO", "i != j else ZERO"),
        ("mul(mul(k, a), adj(k))", "mul(mul(k, a), transpose(k))"),
        ("lower[j][r].conj()", "lower[j][r]"),
        ("a[i][j] - correction", "a[i][j] + correction"),
        ("residual[i - j] / d", "residual[i - j] * d"),
        ("pivots[r] * lower", "pivots[r] + lower"),
        ("ld, adj(lower)", "ld, transpose(lower)"),
        ("i*n + k][j*n + k", "i*n][j*n + k"),
        ("j*n + k] for k", "j*n] for k"),
        ("(i // n)*n + j % n", "(i // n)*n + i % n"),
        ("(j // n)*n + i % n", "(j // n)*n + j % n"),
    ],
    ("channels", "channels"): [
        ("Q(1, 1) / 2, eye", "Q(1, 0) / 2, eye"),
        ("F(1, 2), unit", "F(1, 3), unit"),
        ("unit(2, 0, 0), unit(2, 1, 1)", "unit(2, 0, 0), unit(2, 0, 1)"),
        ("F(3, 5), X", "F(3, 5), Y"),
        ("F(4, 5), Z", "F(4, 5), X"),
        ("F(4, 5)]]", "F(3, 5)]]"),
        ("F(3, 5), unit(2, 0, 1)", "F(3, 5), unit(2, 1, 0)"),
        ("scale(-1, unit(3", "scale(1, unit(3"),
        ("(0, 2), (1, 2)", "(0, 2), (0, 1)"),
        ("1, 2, 4, 10", "2, 1, 4, 10"),
        ("[0, I]]", "[0, -I]]"),
        ("[0, -I], [I, 0]", "[0, I], [I, 0]"),
        ("scale(-1, transpose(a))", "scale(-1, a)"),
        ("(x + w) / 4", "(x - w) / 4"),
        ("[[x, 0], [0, w]]", "[[w, 0], [0, x]]"),
        ("16*x + 9*w", "16*x - 9*w"),
        ("16*y + 9*z", "16*y - 9*z"),
        ("-7*z / 25", "7*z / 25"),
        ("9*w / 25", "9*x / 25"),
        ("4*y / 5", "4*z / 5"),
        ("16*w / 25", "16*w / 24"),
        ("101*x + 20*w", "101*x + 20*x"),
        ("-99*y - 12*z", "-99*y + 12*z"),
        ("-99*z - 12*y", "-99*y - 12*z"),
        ("-I*y", "I*y"),
        ("mul(adj(k), k)", "mul(k, adj(k))"),
        ("action(unit(n, i, j))", "action(unit(n, j, i))"),
        ("r // n][c // n", "c // n][r // n"),
        ("r % n][c % n", "c % n][r % n"),
        ("ks[r % count][r // count]", "ks[r // n][r % n]"),
        ("for col in transpose(k)", "for col in k"),
        ("name != \"amplitude-damping\"", "name == \"amplitude-damping\""),
    ],
    ("channels", "negative"): [
        ("j = choi(2, transpose)", "j = choi(2, lambda a: a)"),
        ("0, 1, -1, 0", "0, 1, 1, 0"),
        ("vector, -1", "vector, 1"),
        ("expectation == -2", "expectation == -1"),
        ('["amplitude-damping"][:1]', '["amplitude-damping"][1:]'),
        ("ONE - total", "ONE + total"),
    ],
    ("states", "states"): [
        ("(0, 1, -1, 0)", "(0, 1, 1, 0)"),
        ("(1-p)/4", "(1+p)/4"),
        ("(1-3*p)/4", "(1-2*p)/4"),
        ("(1+p)/4", "(1-p)/4"),
        ("(1, 0, 0, -1)", "(1, 0, 0, 1)"),
        ("vectors[-1]", "vectors[0]"),
        ("pt(projector, 2, 2)", "projector"),
        ("(1 + 3*p)/2", "(1 - 3*p)/2"),
        ("(1, -I)", "(1, I)"),
        ("axis[1-i if", "axis[i if"),
        ("F(1, 6)", "F(1, 5)"),
        ("p <= F(1, 3)", "p < F(1, 3)"),
        ("(6, 8, 2)", "(6, 8, 1)"),
        ("(0, 8, 3)", "(0, 8, 2)"),
        ("(4, 8, 3)", "(4, 8, 4)"),
        ("4, 3, 4))", "4, 3, 3))"),
        ("F(1, 29)", "F(1, 28)"),
        ("pt(rho, 3, 3)", "transpose(rho)"),
        ("sum(d > 0", "sum(d >= 0"),
        ("(7, 6)", "(6, 7)"),
        ("Q(0, 1)", "Q(0, 0)"),
    ],
    ("range_proof", "range"): [
        ("-1, 0, 0, 0, 0)", "1, 0, 0, 0, 0)"),
        ("1, 0, -2)", "1, 0, -1)"),
        ("0, 1, 0, -1, 0, 0, 0, 0, 0", "0, 1, 0, 1, 0, 0, 0, 0, 0"),
        ("0, 1, 0, -1, 0)", "0, 1, 0, 1, 0)"),
        ("-2, 0, 1)", "-1, 0, 1)"),
        ("second[k % 3]", "second[k // 3]"),
        ("key.swapcase()", "key"),
        ('(1, "E", g3)', '(1, "D", g3)'),
        ('(-2, "F", g1)', '(2, "F", g1)'),
        ('(-2, "D", g2)', '(-1, "D", g2)'),
        ('(2, "C", g3)', '(1, "C", g3)'),
        ("right << 3", "right << 2"),
        ("range(1, 8)", "range(1, 7)"),
        ("m.lower()", "m"),
        ("<= support", "< support"),
        ("equation) == 1", "equation) == 2"),
    ],
    ("states", "cloning"): [
        ("overlap.norm2() / norm", "overlap.norm2() * norm"),
        ("for b in x", "for b in y"),
        ("for a in y for b in y", "for a in y for b in x"),
        ("copies == s**2", "copies == s"),
        ("s - copies", "s + copies"),
        ("0 < s < 1", "0 <= s < 1"),
        ("overlap - overlap*overlap", "overlap + overlap*overlap"),
        ("adj(left), right", "transpose(left), right"),
    ],
    ("processing", "processing"): [
        ("4*b[0][1].norm2()", "2*b[0][1].norm2()"),
        ("trace(b).real() / 2", "trace(b).real() / 3"),
        ("center + gap/2", "center - gap/2"),
        ("scale(-lo", "scale(lo"),
        ("1/gap", "gap"),
        ("(a[2][2].real()", "(a[1][1].real()"),
        ("scale(-1, p)", "scale(1, p)"),
        ("p/q", "q/p"),
        ("p * trace", "q * trace"),
        ("int(c * common)", "int(c / common)"),
        ("r**e", "r**(-e)"),
        ("ratio > 1", "ratio >= 1"),
        ("scale(-1, sigma)", "scale(1, sigma)"),
        ("delta)).real() / 2", "delta)).real() / 4"),
        ("-3*I/10", "3*I/10"),
        ("2*a[i][j]/3", "a[i][j]/3"),
        ("apply(ks, rho)", "apply(ks, sigma)"),
        ("before >= after", "before <= after"),
        ("(-c, r)", "(c, r)"),
    ],
    ("drift", "drift"): [
        ("F(1, 10**11)", "F(1, 10**10)"),
        ("4*10**11", "4*10**12"),
        ("1, 10**14", "1, 10**15"),
        ("float(a) - abs", "float(a) + abs"),
        ("F(1, 2)+EPS", "F(1, 2)-EPS"),
        ("-EPS, (1", "EPS, (1"),
        ("[0, t]", "[1, t]"),
        ("t*t*(a", "t*(a"),
        ("- l10*l10", "+ l10*l10"),
        ("1, 2**18", "1, 2**3"),
    ],
}


def probe(group, ref):
    from qcert import channels as c, states as s, processing as p
    from qcert import exact as e
    from qcert.records import canonical, drift, NEAR

    def same(name, payload):
        return canonical(name, payload) == ref[name]

    if group == "channels":
        return all(same("channel/" + k, c.certify(v, k)) for k, v in c.examples().items())
    if group == "negative":
        return (same("obstruction/transpose", c.transpose_obstruction())
                and same("obstruction/non-tp", c.non_tp()))
    if group == "range":
        return same("horodecki/3x3", s.horodecki())
    if group == "states":
        return (all(same(f"werner/{x}", s.werner(x)) for x in (F(1, 3), NEAR))
                and same("horodecki/3x3", s.horodecki())
                and same("obstruction/non-hermitian", s.fake_density()))
    if group == "processing":
        return all(same("processing/" + k, p.processing(v)) for k, v in c.examples().items())
    if group == "cloning":
        return (same("cloning/plus", s.cloning((1, 0), (1, 1)))
                and same("cloning/orthogonal", s.cloning((1, 0), (0, 1)))
                and same("cloning/complex", s.cloning((1, 0), (3*e.I/5, F(4, 5))))
                and s.cloning((e.I, 0), (1, 0))["amplitude_residual"] == e.Q(1, -1))
    if group == "drift":
        return all(same("drift/" + kind, drift(kind)) for kind in ("ppt", "choi"))
    if group == "algebra":
        z = e.Q(2, 3)
        return (z.norm2() == 13 and z/2 == e.Q(1, F(3, 2))
                and z*z == e.Q(-5, 12) and z-z == e.ZERO
                and same("channel/phase-gate", c.certify((c.S,), "phase-gate"))
                and same("channel/depolarizing", c.certify(c.examples()["depolarizing"]))
                and same("werner/1", s.werner(1)))
    raise RuntimeError("unrecognized probe")


def load():
    for key in list(sys.modules):
        if key == "qcert" or key.startswith("qcert."):
            del sys.modules[key]
    importlib.invalidate_caches()
    importlib.import_module("qcert.records")


def main():
    import json
    lines = (ROOT / "data" / "certificates.jsonl").read_bytes().splitlines(keepends=True)
    ref = {json.loads(line)["id"]: line for line in lines}
    sys.dont_write_bytecode = True
    failures = []
    killed = 0
    seen = set()
    with TemporaryDirectory() as directory:
        copy = shutil.copytree(ROOT / "src" / "qcert", Path(directory) / "qcert",
                               ignore=shutil.ignore_patterns("__pycache__"))
        sys.path.insert(0, directory)
        load()
        for _, group in EDITS:
            if not probe(group, ref):
                raise RuntimeError("unmodified baseline failed " + group)
        for (module, group), edits in EDITS.items():
            path = copy / (module + ".py")
            original = path.read_text(encoding="utf-8")
            for before, after in edits:
                if original.count(before) != 1 or before == after:
                    failures.append((module, before, "ambiguous edit"))
                    continue
                mutant = original.replace(before, after)
                if mutant in seen:
                    raise RuntimeError("duplicate mutant")
                seen.add(mutant)
                path.write_text(mutant, encoding="utf-8")
                load()
                try:
                    passed = probe(group, ref)
                except ValueError:
                    passed = False
                if passed:
                    failures.append((module, before, "survived"))
                else:
                    killed += 1
            path.write_text(original, encoding="utf-8")
    if failures or killed < 100:
        raise RuntimeError(f"{killed} killed, failures {failures}")
    print(f"source mutations killed {killed}/{killed}")


if __name__ == "__main__":
    main()
