"""Inject mathematical defects, certificate edits and exceptions in isolated replays."""

import argparse
import ast
import json
import os
from pathlib import Path
import stat
import subprocess
import sys
import tempfile


ENGINES = ("verify_bell_sos.py", "independent_oracle.py")
PYTHON_FILES = (*ENGINES, "mutate_bell_sos.py", "verify_bundle.py")

# Each row changes the same obligation in two independently written engines.
SEMANTIC_MUTANTS = (
    ("party order", ("return \"\".join(word)", "return \"\".join(sorted(word))"),
     ("b=alice.tensor(local)", "b=flip.tensor(local)")),
    ("involutions", ("if word and word[-1] == letter:", "if letter != 'a' and word and word[-1] == letter:"),
     ("(Laurent(1, (1, 0, 0)), zero)", "(Laurent(1, (2, 0, 0)), zero)")),
    ("parameter lift", ("p * q, p ^ q", "0, p ^ q"),
     ("u = unit.scaled(Laurent(1, (0, 0, 2)))", "u = unit.scaled(Laurent(1, (0, 0, 3)))")),
    ("tilted remainder", ("- u.scale(4)).scale(Q(1, 4))", "+ u.scale(4)).scale(Q(1, 4))"),
     ("- u.scaled(Laurent(4))).scaled", "+ u.scaled(Laurent(4))).scaled")),
    ("tilted remainder", ("X = (a*b + b*a)", "X = (a*b - b*a)"),
     ("X = (a @ b + b @ a)", "X = (a @ b - b @ a)")),
    ("SOS identity", ("Y = (c*d + d*c)", "Y = (c*d - d*c)"),
     ("Y = (c @ d + d @ c)", "Y = (c @ d - d @ c)")),
    ("commutation", ("commutator = X*Y - Y*X", "commutator = X*Y + Y*X"),
     ("commutator = X @ Y - Y @ X", "commutator = X @ Y + Y @ X")),
    ("positivity", ("positive = one - X.square()", "positive = one + X.square()"),
     ("positive = unit - X @ X", "positive = unit + X @ X")),
    ("positivity", ("positive - Z.adjoint()*Z", "positive - Z*Z"),
     ("Z_star = (b @ a - a @ b)", "Z_star = (a @ b - b @ a)")),
    ("SOS identity", ("gap = (one+u).square() - R.square()", "gap = (one-u).square() - R.square()"),
     ("gap = (unit+u) @ (unit+u) - r_squared", "gap = (unit-u) @ (unit-u) - r_squared")),
    ("Hermitian squares", ("- second.adjoint()*second).terms", "+ second.adjoint()*second).terms"),
     ("+ second @ Z_star @ Z @ second,", "- second @ Z_star @ Z @ second,")),
    ("matrix involutions", ("d = kron(i, scale(combine(pz, scale(px, z), -1), h.inverse()))",
                            "d = kron(i, scale(combine(pz, scale(px, z+one), -1), h.inverse()))"),
     ("hd = i.tensor(z-off_diagonal)", "hd = i.tensor(z-off_diagonal-i)")),
    ("curve expectations", ("d = kron(i, scale(combine(pz, scale(px, z), -1), h.inverse()))",
                             "d = kron(i, scale(combine(pz, scale(px, z), 1), h.inverse()))"),
     ("hd = i.tensor(z-off_diagonal)", "hd = i.tensor(z+off_diagonal)")),
    ("guessing probability", ("scale(combine(identity, ag, 1), lift(Q(1, 2)))",
                              "scale(combine(identity, ag, -1), lift(Q(1, 2)))"),
     ("moment((eye+ag).scaled", "moment((eye-ag).scaled")),
    ("saturation", ("T = combine(S, scale(ag, tilt), 1)", "T = combine(S, scale(ag, tilt), -1)"),
     ("scaled_chsh+ag.scaled(2*x)", "scaled_chsh-ag.scaled(2*x)")),
    ("Hardy annihilation", ("psi = (0, 1, 1, -1)", "psi = (0, 1, 1, 1)"),
     ("vector = Matrix(((0,), (1,), (1,), (-1,)))", "vector = Matrix(((0,), (1,), (1,), (1,)))")),
    ("Hardy cross terms", ("multiply(probe, event, 0)", "multiply(probe, unit, 0)"),
     ("bra @ probe @ event @ vector", "bra @ probe @ identity @ vector")),
    ("cross-party commutation", ("left*right - right*left", "left*right + right*left"),
     ("left @ right == right @ left, \"cross-party commutation\"",
      "left @ right != right @ left, \"cross-party commutation\"")),
    ("Eve commutation", ("g*op - op*g", "g*op + op*g"),
     ("g @ op == op @ g", "g @ op != op @ g")),
    ("factor commutation", ("Z*Y - Y*Z", "Z*Y + Y*Z"),
     ("Z @ Y == Y @ Z", "Z @ Y != Y @ Z")),
    ("matrix commutation", ("multiply(left, right, zero) == multiply(right, left, zero)",
                            "multiply(left, right, zero) != multiply(right, left, zero)"),
     ("left @ right == right @ left, \"matrix commutation\"",
      "left @ right != right @ left, \"matrix commutation\"")),
    ("state norm", ("dot(psi, psi, zero) == norm", "dot(psi, psi, zero) != norm"),
     ("(bra @ vector).entry() == norm", "(bra @ vector).entry() != norm")),
    ("correlations", ("expectation(kron(pz, pz)) == one", "expectation(kron(pz, pz)) != one"),
     ("moment(z.tensor(z)) == 1", "moment(z.tensor(z)) != 1")),
    ("tilted value", ("eigenvalue*eigenvalue == lift(8)", "eigenvalue*eigenvalue != lift(8)"),
     ("16 == 8*h2+8*x*x", "16 != 8*h2+8*x*x")),
    ("Hardy projectors", ("multiply(event, event, 0) == event", "multiply(event, event, 0) != event"),
     ("event @ event == event, \"Hardy projectors\"",
      "event @ event != event, \"Hardy projectors\"")),
    ("Hardy success", ("probability == Q(1, 12)", "probability != Q(1, 12)"),
     ("probability == Fraction(1, 12)", "probability != Fraction(1, 12)")),
)

# Checks that exist in only one engine, each anchored on its own check line.
SINGLE_MUTANTS = (
    ("field parameters", "verify_bell_sos.py",
     ("t*t == lift(t_squared)", "t*t != lift(t_squared)")),
    ("Pythagorean relations", "verify_bell_sos.py",
     ("one+z*z == h*h", "one+z*z != h*h")),
)

CRASH_CLASSES = ("OSError", "ValueError", "KeyError", "ZeroDivisionError", "TypeError", "RuntimeError")
CRASH_SITES = ("    normal = v*g*", "    expected = ((g @")


class HarnessFailure(Exception):
    pass


def verify(condition, message):
    if not condition:
        raise HarnessFailure(message)


def checked_root(argument):
    path = Path(argument)
    if not path.is_absolute():
        path = Path.cwd().joinpath(path)
    prefix = Path(path.anchor)
    for component in path.parts[1:]:
        prefix = prefix.parent if component == ".." else prefix.joinpath(component)
        if not stat.S_ISDIR(os.lstat(prefix).st_mode):
            raise HarnessFailure("root components must be real directories")
    return prefix.resolve()


def inside_root(candidate, root):
    path = Path(candidate)
    if not path.is_absolute():
        path = Path.cwd().joinpath(path)
    if Path(os.path.normpath(path)).is_relative_to(root):
        return True
    try:
        return path.resolve().is_relative_to(root)
    except (OSError, RuntimeError):
        return True


def temporary_parent(root):
    candidates = []
    for variable in ("TMPDIR", "TEMP", "TMP"):
        configured = os.environ.get(variable)
        if configured:
            candidates.append((variable, configured))
    candidates.extend(("fallback", value)
                      for value in ("/tmp", "/var/tmp", "/usr/tmp", os.getcwd()))
    for label, value in candidates:
        path = Path(value)
        if not path.is_absolute():
            path = Path.cwd().joinpath(path)
        verify(not inside_root(path, root), f"{label} temporary path is inside the root")
        if path.is_dir() and os.access(path, os.W_OK):
            return path.resolve()
    raise HarnessFailure("no temporary directory outside the root")


FORBIDDEN_NAMES = {
    "eval", "exec", "compile", "getattr", "setattr", "delattr", "__import__", "importlib",
    "builtins", "vars", "globals", "locals", "float", "complex", "pow", "from_float",
    "sqrt", "cos", "sin", "exp", "log", "decimal", "numpy", "scipy", "sympy", "statistics",
    "__builtins__", "__dict__", "__globals__", "__closure__", "__class__", "__base__",
    "__subclasses__", "__mro__", "__float__", "__code__", "__func__", "__self__",
    "__getattribute__", "__setattr__", "__delattr__", "__reduce__", "__reduce_ex__",
}
ALLOWED_IMPORTS = {"argparse", "ast", "collections", "fractions", "hashlib", "itertools", "json",
                   "os", "pathlib", "stat", "subprocess", "sys", "tempfile"}
ALLOWED_FROM_IMPORTS = ALLOWED_IMPORTS | {"math"}
MATH_EXACT_OPS = {"isqrt", "gcd", "lcm", "comb", "perm", "factorial"}


def import_violations(node):
    violations = []
    if isinstance(node, ast.Import):
        for alias in node.names:
            if alias.name == "math":
                violations.append("math module import")
            elif alias.name not in ALLOWED_IMPORTS:
                violations.append("module outside standard allowlist")
            if alias.asname and alias.asname in FORBIDDEN_NAMES:
                violations.append("forbidden import alias")
        return violations
    if node.level:
        return ["relative import"]
    module = node.module or ""
    if module == "math":
        for alias in node.names:
            if alias.name == "*":
                violations.append("star import")
            elif alias.name not in MATH_EXACT_OPS:
                violations.append("inexact math import")
            if alias.asname and alias.asname in FORBIDDEN_NAMES:
                violations.append("forbidden import alias")
    elif module not in ALLOWED_FROM_IMPORTS:
        violations.append("module outside standard allowlist")
    else:
        for alias in node.names:
            if alias.name == "*":
                violations.append("star import")
            elif alias.name in FORBIDDEN_NAMES:
                violations.append("forbidden import")
            if alias.asname and alias.asname in FORBIDDEN_NAMES:
                violations.append("forbidden import alias")
    return violations


def scan(source):
    violations = []
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Constant) and type(node.value) not in (int, bool, str, bytes, type(None)):
            violations.append("inexact literal")
        elif isinstance(node, ast.Div):
            violations.append("true division")
        elif isinstance(node, ast.Assert):
            violations.append("assertion")
        elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if (not isinstance(node.right, ast.Constant) or type(node.right.value) is not int
                    or node.right.value < 0):
                violations.append("unchecked exponent")
        elif isinstance(node, ast.AugAssign) and isinstance(node.op, ast.Pow):
            if (not isinstance(node.value, ast.Constant) or type(node.value.value) is not int
                    or node.value.value < 0):
                violations.append("unchecked augmented exponent")
        elif isinstance(node, (ast.Name, ast.Attribute)):
            name = node.id if isinstance(node, ast.Name) else node.attr
            if name in FORBIDDEN_NAMES:
                violations.append(name)
            elif (isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name)
                    and node.value.id == "math"):
                violations.append("math module attribute")
        elif isinstance(node, ast.Call):
            function = node.func
            if isinstance(function, ast.Name):
                called = function.id
            elif isinstance(function, ast.Attribute):
                called = function.attr
            else:
                called = None
            if called == "loads" and any(isinstance(arg, ast.Constant)
                                         and type(arg.value) in (str, bytes) for arg in node.args):
                violations.append("literal JSON parse")
        elif isinstance(node, (ast.Import, ast.ImportFrom)):
            violations.extend(import_violations(node))
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef, ast.arg)):
            name = node.arg if isinstance(node, ast.arg) else node.name
            if name in FORBIDDEN_NAMES:
                violations.append(name)
    return violations


def scan_controls():
    negatives = (
        "x = 1e0", "x = 2j", "x = float", "x = float(1)", "x = complex(1)", "m = 3 / 2",
        "m = 3 ** -2", "x = 2 ** y", "n = 2\nn **= -1", "x **= y", "value /= 2",
        "math.sqrt(2)", "math.cos(0)", "math.sin(0)", "math.exp(0)", "math.log(1)",
        "import math", "import math as m\nm.tan(1)", "import math\nx = math.pi",
        "from math import sqrt", "from math import hypot as f", "from math import *",
        "import decimal", "import numpy as np", "import scipy", "import sympy",
        "import statistics", "from scipy import special", "import importlib",
        "eval('0')", "exec('x = 1')", "compile('x', '', 'exec')", "__import__('math')",
        "getattr(math, 'sqrt')", "setattr(x, 'y', 1)", "vars(__builtins__)['eval']('0')",
        "globals()['x']", "locals()['x']", "x.__dict__['sqrt']", "x.__float__()",
        "x.from_float(y)", "json.loads('0.5')", "assert True",
        "def f(float): pass", "import os as numpy", "from . import sibling",
    )
    positives = (
        "from fractions import Fraction as Q\nx = Q(1, 2)",
        "from math import isqrt\nx = isqrt(4) + 2**3",
        "from math import gcd as divisor\nx = divisor(4, 6) + 7 // 2",
        "from math import comb, perm, factorial, lcm\nx = comb(4, 2) + perm(4, 2) + factorial(3) + lcm(2, 3)",
    )
    for source in negatives:
        verify(scan(source), f"scanner accepted control {source}")
    for source in positives:
        verify(not scan(source), f"scanner rejected control {source}")
    return len(negatives) + len(positives)


def changed(source, edit):
    old, new = edit
    verify(source.count(old) == 1, f"mutation anchor is absent or ambiguous: {old}")
    return source.replace(old, new, 1)


def replays(scratch, engine, *options):
    flags = ["-I", "-B", "-W", "error", *(["-O"] * sys.flags.optimize)]
    argv = [sys.executable, *flags, str(scratch.joinpath(engine)), "--root", str(scratch), *options]
    return subprocess.run(argv, capture_output=True, timeout=30, check=False)


def classify(result):
    if result.returncode == 0 and not result.stderr and result.stdout.startswith(b"PASS "):
        return "pass", result.stdout.decode().strip()
    if not result.stdout and result.stderr.count(b"\n") == 1 and result.stderr.endswith(b"\n"):
        for status, prefix, category in ((1, b"MATH REJECT ", "math"),
                                         (2, b"CERTIFICATE REJECT ", "certificate"),
                                         (3, b"CRASH ", "crash")):
            if result.returncode == status and result.stderr.startswith(prefix):
                return category, result.stderr[len(prefix):].decode().strip()
    return "unexpected", repr((result.returncode, result.stdout, result.stderr))


def canonical(doc):
    return (json.dumps(doc, sort_keys=True, separators=(",", ":")) + "\n").encode("ascii")


def certificate_mutants(raw):
    changes = (
        ("schema", lambda doc: doc.update(schema=2)),
        ("unknown key", lambda doc: doc.update(unexpected=0)),
        ("coefficient", lambda doc: doc["operators"]["gap"][0].__setitem__(5, "9")),
        ("reduced word", lambda doc: doc["operators"]["R"][0].__setitem__(2, "aa")),
        ("parameter parity", lambda doc: doc["operators"]["R"][0].__setitem__(1, 3)),
        ("missing term", lambda doc: doc["operators"]["positivity"].pop()),
        ("spurious commutator", lambda doc: doc["operators"].update(commutator=[[0, 0, "", "", 0, "1"]])),
        ("score", lambda doc: doc["curve"][1].update(chsh=["2", "0"])),
        ("guess", lambda doc: doc["curve"][1].update(guess="1")),
        ("Hardy state", lambda doc: doc["hardy"]["state"].__setitem__(3, 1)),
        ("Hardy image", lambda doc: doc["hardy"]["images"][0].__setitem__(0, "1")),
    )
    for name, edit in changes:
        doc = json.loads(raw)
        edit(doc)
        yield name, canonical(doc)
    yield "duplicate key", b'{"schema":1,' + raw[1:]
    yield "nonintegral JSON syntax", raw.replace(b'"schema":1', b'"schema":1e0')
    yield "CRLF", raw.replace(b"\n", b"\r\n")


def read_regular(root, name):
    path = root.joinpath(name)
    verify(stat.S_ISREG(os.lstat(path).st_mode), f"not a regular file: {name}")
    data = path.read_bytes()
    verify(b"\r" not in data, f"carriage return in {name}")
    return data


GUARD_RUNNERS = (
    ("verify_bell_sos.py", (), 2, b"INPUT REJECT"),
    ("independent_oracle.py", (), 2, b"INPUT REJECT"),
    ("mutate_bell_sos.py", (), 1, b"HARNESS REJECT"),
    ("verify_bundle.py", ("--check",), 1, b"BUNDLE REJECT"),
)


def clean_env(**extra):
    env = {key: value for key, value in os.environ.items()
           if key not in ("TMPDIR", "TEMP", "TMP")}
    env.update(extra)
    return env


def invoke(entry, name, root_arg, *options, env):
    flags = ["-I", "-B", "-W", "error", *(["-O"] * sys.flags.optimize)]
    argv = [sys.executable, *flags, str(entry.joinpath(name)), "--root", str(root_arg), *options]
    return subprocess.run(argv, capture_output=True, timeout=300, check=False, env=env)


def expect_guard(entry, name, options, code, prefix, root_arg, env):
    result = invoke(entry, name, root_arg, *options, env=env)
    verify(result.returncode == code and not result.stdout
           and result.stderr.startswith(prefix),
           f"guard control failed for {name} at {root_arg}: "
           f"{(result.returncode, result.stdout, result.stderr)}")


def guard_controls(root, scratch, payloads):
    files = dict(payloads)
    for name in ("CERTIFICATES.json", "README.md", "MANUSCRIPT.md",
                 "BUNDLE_RECEIPT.json", "SHA256SUMS.txt"):
        files[name] = read_regular(root, name)
    entry = scratch.joinpath("entry")
    entry.mkdir()
    for name in PYTHON_FILES:
        entry.joinpath(name).write_bytes(files[name])
    fixtures = scratch.joinpath("fixtures")
    fixtures.mkdir()

    def copy_bundle(name):
        target = fixtures.joinpath(name)
        target.mkdir()
        for filename, data in files.items():
            target.joinpath(filename).write_bytes(data)
        return target

    count = 0
    link_root = fixtures.joinpath("root_link")
    os.symlink(root, link_root)
    real_parent = fixtures.joinpath("real_parent")
    real_parent.mkdir()
    real_parent.joinpath("bundle").mkdir()
    link_parent = fixtures.joinpath("parent_link")
    os.symlink(real_parent, link_parent)
    for name, options, code, prefix in GUARD_RUNNERS:
        expect_guard(entry, name, options, code, prefix, link_root, clean_env())
        expect_guard(entry, name, options, code, prefix,
                     link_parent.joinpath("bundle"), clean_env())
        count += 2

    link_cert = copy_bundle("link_cert")
    link_cert.joinpath("CERTIFICATES.json").unlink()
    os.symlink(root.joinpath("CERTIFICATES.json"), link_cert.joinpath("CERTIFICATES.json"))
    for name, options, code, prefix in GUARD_RUNNERS:
        if name in ENGINES:
            prefix = b"CERTIFICATE REJECT"
        expect_guard(entry, name, options, code, prefix, link_cert, clean_env())
        count += 1

    temp_root = copy_bundle("temp_root")
    probe = temp_root.joinpath("probe")
    probe.mkdir()
    for name, variable in (("mutate_bell_sos.py", "TMPDIR"), ("mutate_bell_sos.py", "TEMP"),
                           ("verify_bundle.py", "TMPDIR"), ("verify_bundle.py", "TMP")):
        if name == "verify_bundle.py":
            options, code, prefix = ("--check",), 1, b"BUNDLE REJECT"
        else:
            options, code, prefix = (), 1, b"HARNESS REJECT"
        expect_guard(entry, name, options, code, prefix, temp_root,
                     clean_env(**{variable: str(probe)}))
        verify(not any(probe.iterdir()), f"probe file written inside the root by {variable}")
        count += 1

    crlf_manifest = copy_bundle("crlf_manifest")
    manifest = crlf_manifest.joinpath("SHA256SUMS.txt")
    manifest.write_bytes(manifest.read_bytes().replace(b"\n", b"\r\n"))
    expect_guard(entry, "verify_bundle.py", ("--check",), 1, b"BUNDLE REJECT",
                 crlf_manifest, clean_env())
    count += 1

    crlf_source = copy_bundle("crlf_source")
    engine = crlf_source.joinpath("verify_bell_sos.py")
    engine.write_bytes(engine.read_bytes().replace(b"\n", b"\r\n"))
    expect_guard(entry, "mutate_bell_sos.py", (), 1, b"HARNESS REJECT", crlf_source, clean_env())
    count += 1

    ast_bad = copy_bundle("ast_bad")
    target = ast_bad.joinpath("independent_oracle.py")
    target.write_bytes(target.read_bytes() + b"\nimport math\nx = 1e0\n")
    expect_guard(entry, "mutate_bell_sos.py", (), 1, b"HARNESS REJECT", ast_bad, clean_env())
    count += 1
    return count


def run_suite(root, scratch):
    controls = scan_controls()
    payloads = {}
    for filename in PYTHON_FILES:
        payloads[filename] = read_regular(root, filename)
        violations = scan(payloads[filename])
        verify(not violations, f"exactness scan for {filename}: {violations}")
    cert = read_regular(root, "CERTIFICATES.json")
    target = scratch.joinpath("CERTIFICATES.json")
    target.write_bytes(cert)
    for engine in ENGINES:
        scratch.joinpath(engine).write_bytes(payloads[engine])
        for mode in ((), ("--pure-math",)):
            result = classify(replays(scratch, engine, *mode))
            verify(result[0] == "pass", f"baseline failed in {engine}: {result}")

    semantic_count = 0
    for label, *edits in SEMANTIC_MUTANTS:
        for engine, edit in zip(ENGINES, edits):
            source = payloads[engine].decode()
            mutated = changed(source, edit)
            verify(not scan(mutated), f"semantic mutation is outside exact arithmetic: {label}")
            scratch.joinpath(engine).write_text(mutated, encoding="utf-8")
            result = classify(replays(scratch, engine, "--pure-math"))
            verify(result == ("math", label), f"semantic {label} in {engine}: {result}")
            scratch.joinpath(engine).write_bytes(payloads[engine])
            semantic_count += 1
    for label, engine, edit in SINGLE_MUTANTS:
        source = payloads[engine].decode()
        mutated = changed(source, edit)
        verify(not scan(mutated), f"semantic mutation is outside exact arithmetic: {label}")
        scratch.joinpath(engine).write_text(mutated, encoding="utf-8")
        result = classify(replays(scratch, engine, "--pure-math"))
        verify(result == ("math", label), f"semantic {label} in {engine}: {result}")
        scratch.joinpath(engine).write_bytes(payloads[engine])
        semantic_count += 1

    crash_count = 0
    crash_classified = 0
    for engine, anchor in zip(ENGINES, CRASH_SITES):
        source = payloads[engine].decode()
        for exception in CRASH_CLASSES:
            injected = changed(source, (anchor, f"    raise {exception}('injected')\n{anchor}"))
            scratch.joinpath(engine).write_text(injected, encoding="utf-8")
            result = classify(replays(scratch, engine, "--pure-math"))
            crash_count += 1
            if result[0] == "crash":
                crash_classified += 1
            verify(result == ("crash", exception), f"crash control in {engine}: {result}")
        scratch.joinpath(engine).write_bytes(payloads[engine])

    certificate_count = 0
    certificate_rejections = 0
    for label, corrupted in certificate_mutants(cert):
        verify(corrupted != cert, f"empty certificate edit {label}")
        target.write_bytes(corrupted)
        for engine in ENGINES:
            result = classify(replays(scratch, engine))
            if result[0] == "certificate":
                certificate_rejections += 1
            verify(result[0] == "certificate", f"certificate {label} in {engine}: {result}")
        certificate_count += 1
    target.write_bytes(cert)
    for engine in ENGINES:
        result = classify(replays(scratch, engine))
        verify(result[0] == "pass", f"restored baseline failed in {engine}: {result}")
    guards = guard_controls(root, scratch, payloads)
    return dict(semantic_pairs=len(SEMANTIC_MUTANTS), semantic_singles=len(SINGLE_MUTANTS),
                semantic_mutants=semantic_count, certificate_mutants=certificate_count,
                certificate_rejections=certificate_rejections, crash_controls=crash_count,
                crash_classified=crash_classified, crash_as_kill=crash_count - crash_classified,
                exactness_controls=controls, guard_controls=guards)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", default=Path(__file__).parent)
    args = cli.parse_args()
    if os.name != "posix" or sys.version_info[:2] < (3, 10):
        print("POSIX and Python 3.10 or later are required", file=sys.stderr)
        return 2
    try:
        root = checked_root(args.root)
        with tempfile.TemporaryDirectory(dir=temporary_parent(root)) as scratch:
            result = run_suite(root, Path(scratch))
    except (HarnessFailure, OSError, RuntimeError, ValueError, SyntaxError, subprocess.TimeoutExpired) as issue:
        print(f"HARNESS REJECT {issue}", file=sys.stderr)
        return 1
    print(json.dumps(result, sort_keys=True, separators=(",", ":")))
    return 0


if __name__ == "__main__":
    sys.exit(main())
