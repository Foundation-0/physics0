"""Exercise both mathematical verifiers and classify live negative controls."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import stat
import subprocess
import sys
import tempfile


ENGINES = ("verify_glennie_slot.py", "independent_oracle.py")
ENTRYPOINTS = (*ENGINES, "mutate_glennie_slot.py", "verify_bundle.py")
SEALED = tuple(sorted((*ENTRYPOINTS, "README.md", "MANUSCRIPT.md", "CERTIFICATES.json",
                       "BUNDLE_RECEIPT.json")))
MANIFEST = "SHA256SUMS.txt"
CERT = "CERTIFICATES.json"

# Each row changes the same mathematical feature through a different implementation.
# The last two elements are the MATH REJECT claim each engine must report.
PAIRS = (
    ("fano_orientation", ('"176"', '"167"'),
     ("return sign, index + half", "return -sign, index + half"),
     "polarized left alternativity", "doubling agrees with the oriented cycles"),
    ("jordan_factor", ("weight=F(1, 2)", "weight=F(1, 3)"),
     ("diagonal.append(2 *", "diagonal.append(3 *"),
     "Jordan unit", "generic cubic adjugate relation"),
    ("uc_slot", ("w = U(C, ab)", "w = U(B, ab)"),
     ("w = self.twice_u(C, pq)", "w = self.twice_u(B, pq)"),
     "entire trace polynomial", "full trace expansion"),
    ("quadratic_representation", ("(2, J(x, J(x, y)))", "(3, J(x, J(x, y)))"),
     ("self.scale(x, 2 * self.pairing(x, y))", "self.scale(x, 3 * self.pairing(x, y))"),
     "entire trace polynomial", "full trace expansion"),
    ("operator_sign", ("R = J(C, combine((1, ba), (-1, ab_order)))", "R = J(C, combine((-1, ba), (1, ab_order)))"),
     ("difference = self.add(ba, self.scale(ab, -1))", "difference = self.add(ab, self.scale(ba, -1))"),
     "entire trace polynomial", "full trace expansion"),
    ("glennie_coefficient", ("(2, triple(U(A, U(B, C)), C, ab))", "(3, triple(U(A, U(B, C)), C, ab))"),
     ("self.add(self.add(left, self.scale(right, -1)), difference)", "self.add(self.add(self.scale(left, 2), self.scale(right, -1)), difference)"),
     "full Glennie closed form", "Glennie diagonal vanishes"),
    ("trace_projection", ("q = trace(operator)", "q = operator[(0, 0, 0)]"),
     ("q32 = sum(operator[0])", "q32 = operator[0][0]"),
     "entire trace polynomial", "full trace expansion"),
    ("mixing_sign", ("(d * e + c * f) * transverse", "(d * e - c * f) * transverse"),
     ("(e*d + f*c) * inner", "(e*d - f*c) * inner"),
     "entire trace polynomial", "full trace expansion"),
    ("drop_h7", ("for value in h[4:]", "for value in h[4:7]"),
     ("inner(h[4:], h[4:])\n\n\ndef entry_map", "inner(h[4:7], h[4:7])\n\n\ndef entry_map"),
     "entire trace polynomial", "full trace expansion"),
    ("admit_h0", ("transverse = sum(value ** 2 for value in h[4:])",
                  "transverse = h[0]**2 + sum(value ** 2 for value in h[4:])"),
     ("(e*d + f*c) * inner(h[4:], h[4:])", "(e*d + f*c) * (inner(h[4:], h[4:]) + h[0]**2)"),
     "entire trace polynomial", "full trace expansion"),
    ("bound_constant", ("BOUND = F(4, 27)", "BOUND = F(4, 26)"),
     ("LIMIT = Fraction(4, 27)", "LIMIT = Fraction(4, 26)"),
     "cubic square", "direct signed witness value"),
    ("sos_cubic_center", ("(v - F(1, 3)) ** 2", "(v - F(1, 4)) ** 2"),
     ("center = Fraction(1, 3)", "center = Fraction(1, 4)"),
     "cubic square", "cubic deficit"),
    ("lagrange_square", ('(c * e - d * f) ** 2, "Lagrange square"',
                         '(c * e + d * f) ** 2, "Lagrange square"'),
     ("align, balance = (e*c - f*d)**2", "align, balance = (e*c + f*d)**2"),
     "Lagrange square", "alignment square"),
    ("signed_saturation", ("sign * BOUND\n", "-sign * BOUND\n"),
     ("yield f\"{sign:+d}_{label}\", p, sign * LIMIT", "yield f\"{sign:+d}_{label}\", p, -sign * LIMIT"),
     "signed witness target", "direct signed witness value"),
    ("radical_multiplication", ("(1, 2, 3, 6)[i & j]", "(1, 3, 3, 6)[i & j]"),
     ("a*w + 2*b*x + 3*c*y + 6*d*z", "a*w + 3*b*x + 3*c*y + 6*d*z"),
     "witness on unit slice", "unit slice"),
    ("polarized_jordan", ("for p, q, r in ((i, j, k), (j, k, i), (k, i, j))",
                          "for p, q, r in ((i, j, k), (j, k, i), (k, j, i))"),
     ("for p, q, r in ((i, j, k), (j, k, i), (k, i, j))",
      "for p, q, r in ((i, j, k), (j, k, i), (k, j, i))"),
     "fully polarized Jordan identity", "fully polarized Jordan identity"),
    ("moufang_middle", ("multiply(multiply(x, y), multiply(z, v)),",
                        "multiply(multiply(x, y), multiply(v, z)),"),
     ("(mul(xy, mul(z, x)), mul(mul(x, mul(y, z)), x)",
      "(mul(xy, mul(x, z)), mul(mul(x, mul(y, z)), x)"),
     "middle Moufang", "middle Moufang identity"),
    ("alternativity_left", ("(multiply(x, multiply(v, y)), multiply(v, multiply(x, y))))",
                            "(multiply(v, multiply(x, y)), multiply(v, multiply(x, y))))"),
     ("mul(mul(x, x), y) == mul(x, xy)", "mul(mul(x, x), y) == mul(x, mul(y, x))"),
     "polarized left alternativity", "octonion alternativity"),
    ("triple_product", ("(-2, J(J(x, z), y))", "(-3, J(J(x, z), y))"),
     ("self.cross(self.cross(x, z), y), -1)), 2)", "self.cross(self.cross(x, z), y), -1)), 3)"),
     "full Glennie closed form", "Glennie diagonal vanishes"),
    ("sos_square_coefficient", ("p * r * (c ** 2 - d ** 2) ** 2", "p * x * (c ** 2 - d ** 2) ** 2"),
     ("cubic(t)*p", "cubic(t)*r"),
     "full squared bound certificate", "expanded squared bound"),
    ("slice_correction", ("(1 - x + a ** 2) * u * l * z ** 2", "(1 - x + a ** 2) * u * l * z ** 3"),
     ("* split * mixing * transverse**2,", "* split * mixing * transverse**3,"),
     "full squared bound certificate", "expanded squared bound"),
)

CERTIFICATE_EDITS = (
    ("schema", ("version",), 2),
    ("variable", ("variables", 13), "h6"),
    ("fano", ("fano", 1, 2), -4),
    ("polarizations", ("algebra", "jordan_polarizations"), 3653),
    ("trace_coefficient", ("polynomials", "Q", 0, 1), "3"),
    ("trace_exponent", ("polynomials", "Q", 0, 0, 8), 9),
    ("glennie_entry", ("polynomials", "G8", 0, 1, 0, 1), "0"),
    ("operator_entry", ("polynomials", "R", 0, 1, 0, 1), "7"),
    ("trace_glennie", ("polynomials", "trace_G8"), [[[], "1"]]),
    ("sos_bound", ("sos", "bound"), "4/26"),
    ("signed_value", ("witnesses", "-1_axis", "Q"), "4/27"),
    ("interior_coordinate", ("witnesses", "interior_axis", "point", 0), "4/5"),
)

CRASHES = (
    ("OSError", 'raise OSError("control")'),
    ("SyntaxError", 'import ast\n    ast.parse("(")'),
    ("NameError", "unknown_control_name"),
    ("TypeError", "len(0)"),
    ("ZeroDivisionError", "1 // 0"),
    ("ImportError", 'raise ImportError("control")'),
)
ENTRY_ANCHORS = (
    ("def mathematics():\n", "def compare_certificate(root, computed):\n"),
    ("def computations():\n", "def validate_certificate(root, results):\n"),
)

AST_CASES = (
    ("literal", ENGINES[0], "result = 0.25"),
    ("eval", ENGINES[1], 'result = eval("1")'),
    ("aliased_math", ENTRYPOINTS[2], "import math as m\nresult = m.sqrt(2)"),
    ("math_escape", ENTRYPOINTS[3], "import math as m\nother = m"),
    ("math_from", ENGINES[0], "from math import sqrt as square_root"),
    ("imaginary_literal", ENGINES[1], "result = 1j"),
    ("builtins_dispatch", ENTRYPOINTS[2], "import builtins as b"),
    ("builtin_alias", ENTRYPOINTS[3], "f = getattr"),
    ("true_division", ENGINES[0], "result = 1 / 2"),
    ("module_registry", ENGINES[1], 'from sys import modules as registry\nresult = registry["math"].sqrt(2)'),
    ("dunder_float", ENGINES[0], "result = F(1, 2).__float__()"),
    ("dunder_truediv", ENGINES[0], "result = (1).__truediv__(2)"),
    ("negative_power", ENGINES[0], "result = 2 ** -1"),
    ("pow_builtin", ENGINES[1], "result = pow(2, -1)"),
    ("fraction_power", ENGINES[0], "result = F(2) ** F(1, 2)"),
    ("json_float", ENTRYPOINTS[3], 'result = json.loads("0.5")'),
    ("json_nan", ENTRYPOINTS[2], 'result = json.loads("NaN")'),
    ("fractions_math_alias", ENGINES[0], "from fractions import math as m\nresult = m.sqrt(2)"),
    ("module_reexport", ENGINES[1], "import fractions\nresult = fractions.math.sqrt(2)"),
    ("float_info", ENGINES[1], "result = sys.float_info.epsilon"),
    ("decimal_call", ENGINES[0], "from decimal import Decimal\nresult = Decimal(1)"),
    ("round_call", ENGINES[0], "result = round(F(1, 2))"),
    ("complex_call", ENGINES[1], "result = complex(1)"),
    ("float_annotation", ENGINES[0], "def annotated(x: float):\n    return x"),
)


class SuiteFailure(Exception):
    pass


def insist(condition, detail):
    if not condition:
        raise SuiteFailure(detail)


def exact_json_token(token):
    raise SuiteFailure(f"non-exact JSON number: {token}")


def guarded_root(argument, unsealed, guard_skip):
    raw = os.path.join(os.getcwd(), os.fspath(argument))
    if guard_skip:
        # The invoking bundle checker already guarded this root.
        return Path(raw).resolve(strict=True)
    current = os.sep
    for part in raw.split(os.sep):
        if part:
            current = os.path.join(current, part)
        insist(stat.S_ISDIR(os.lstat(current).st_mode), "root contains a symlink or non-directory")
    # The guard runs next to this script; the audited root is passed as data.
    checker = Path(__file__).resolve().parent.joinpath("verify_bundle.py")
    insist(stat.S_ISREG(os.lstat(checker).st_mode), "guard must be a regular file")
    outcome = invoke(checker, raw, "--guard-only", *(["--unsealed"] if unsealed else []))
    insist(outcome.returncode == 0 and not outcome.stderr,
           outcome.stderr.decode("utf-8", errors="replace").strip())
    return Path(raw).resolve(strict=True)


def invoke(script, root, *flags, env=None):
    python_flags = ["-I", "-B", "-W", "error", *(["-O"] * sys.flags.optimize)]
    return subprocess.run([sys.executable, *python_flags, str(script), "--root", str(root), *flags],
                          capture_output=True, check=False, env=env, timeout=45)


def classify(result):
    if result.returncode == 0 and not result.stderr:
        return "survivor"
    if result.stdout:
        return "unexpected"
    if result.returncode == 2 and result.stderr.startswith(b"MATH REJECT "):
        return "kill"
    if result.returncode == 3 and result.stderr.startswith(b"CERTIFICATE REJECT "):
        return "certificate"
    if result.returncode == 5 and result.stderr.startswith(b"CRASH "):
        return "crash"
    if result.returncode == 4 and result.stderr.startswith(b"GUARD REJECT "):
        return "guard"
    return "unexpected"


def replace_once(path, old, new):
    source = path.read_text(encoding="utf-8")
    insist(source.count(old) == 1, f"mutation anchor count in {path.name}: {old}")
    path.write_text(source.replace(old, new, 1), encoding="utf-8")


def clone(payloads, place):
    place.mkdir()
    for name, data in payloads.items():
        (place.joinpath(name)).write_bytes(data)
    return place


def snapshot(root):
    # The guard already checked every source. A temporary seal supports a first write.
    files = {name: (root.joinpath(name)).read_bytes() for name in SEALED if name != "BUNDLE_RECEIPT.json"}
    files["BUNDLE_RECEIPT.json"] = b"{}\n"
    files[MANIFEST] = b"".join(f"{sha256(files[name]).hexdigest()}  {name}\n".encode("ascii")
                               for name in SEALED)
    return files


def totals_problems(trials):
    problems = []
    if trials["semantic_kills"] != trials["semantic_mutants"]:
        problems.append(f"semantic kills {trials['semantic_kills']}/{trials['semantic_mutants']}")
    if trials["survivors"]:
        problems.append(f"survivors {trials['survivors']}")
    if trials["crash_as_kill"]:
        problems.append(f"crash_as_kill {trials['crash_as_kill']}")
    if trials["certificate_rejections"] != 2 * trials["certificate_cases"]:
        problems.append(f"certificate rejections {trials['certificate_rejections']}")
    if trials["crash_detector_probes"] < 1:
        problems.append("crash detector probe blind")
    return problems


def math_trials(payloads, directory):
    def semantic(engine, pair, edit, claim):
        case = clone(payloads, directory.joinpath(f"math-{pair}-{engine}"))
        replace_once(case.joinpath(engine), *edit)
        result = invoke(case.joinpath(engine), case, "--pure-math")
        return f"{pair} / {engine}", claim, result

    def certificate(label, path, bad):
        case = clone(payloads, directory.joinpath(f"certificate-{label}"))
        data = json.loads(payloads[CERT], parse_float=exact_json_token,
                          parse_constant=exact_json_token)
        node = data
        for key in path[:-1]:
            node = node[key]
        insist(node[path[-1]] != bad, f"certificate edit changes no value: {label}")
        node[path[-1]] = bad
        (case.joinpath(CERT)).write_text(json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n",
                                 encoding="ascii")
        return [(f"{label} / {engine}", invoke(case.joinpath(engine), case, "--unsealed"))
                for engine in ENGINES]

    def crash(engine, phase, error, statement, anchor):
        case = clone(payloads, directory.joinpath(f"crash-{phase}-{error}-{engine}"))
        replace_once(case.joinpath(engine), anchor, anchor + "    " + statement + "\n")
        flags = ("--pure-math",) if phase == "math" else ("--unsealed",)
        result = invoke(case.joinpath(engine), case, *flags)
        return phase, error, engine, result

    def probe():
        # Live detector check: an injected failure surfacing as MATH REJECT must
        # classify as a kill, and the totals must fail on crash_as_kill != 0.
        case = clone(payloads, directory.joinpath("crash-detector-probe"))
        anchor = ENTRY_ANCHORS[0][0]
        replace_once(case.joinpath(ENGINES[0]), anchor,
                     anchor + "    raise MathFailure(\"control\")\n")
        return invoke(case.joinpath(ENGINES[0]), case, "--pure-math")

    with ThreadPoolExecutor(max_workers=4) as workers:
        semantic_futures = []
        for label, primary, oracle, primary_claim, oracle_claim in PAIRS:
            for engine, edit, claim in zip(ENGINES, (primary, oracle), (primary_claim, oracle_claim)):
                semantic_futures.append(workers.submit(semantic, engine, label, edit, claim))
        certificate_futures = [workers.submit(certificate, *edit) for edit in CERTIFICATE_EDITS]
        crash_futures = []
        for engine, (math_anchor, cert_anchor) in zip(ENGINES, ENTRY_ANCHORS):
            for phase, anchor in (("math", math_anchor), ("certificate", cert_anchor)):
                for error, statement in CRASHES:
                    crash_futures.append(workers.submit(crash, engine, phase, error, statement, anchor))
        probe_future = workers.submit(probe)
        semantic_results = [future.result() for future in semantic_futures]
        certificate_results = [future.result() for future in certificate_futures]
        crash_results = [future.result() for future in crash_futures]
        probe_result = probe_future.result()

    # Classify everything first, then assert on the totals.
    problems = []
    semantic_kills = 0
    survivors = 0
    claims = {}
    for label, claim, result in semantic_results:
        kind = classify(result)
        message = result.stderr.decode("utf-8", errors="replace").strip()
        if kind == "kill":
            semantic_kills += 1
            claims[label] = message
            if message != f"MATH REJECT {claim}":
                problems.append(f"{label} killed by wrong claim: {message}")
        elif kind == "survivor":
            survivors += 1
            problems.append(f"{label} survived")
        else:
            problems.append(f"{label} misclassified as {kind}: {message}")

    certificate_rejections = 0
    for outcomes in certificate_results:
        for label, result in outcomes:
            kind = classify(result)
            if kind == "certificate":
                certificate_rejections += 1
            else:
                message = result.stderr.decode("utf-8", errors="replace").strip()
                problems.append(f"certificate {label} misclassified as {kind}: {message}")

    crash_as_kill = 0
    certificate_stage_crashes = 0
    for phase, error, engine, result in crash_results:
        kind = classify(result)
        message = result.stderr.decode("utf-8", errors="replace").strip()
        if kind == "kill":
            crash_as_kill += 1
        if kind != "crash":
            problems.append(f"crash {phase} {error} / {engine} misclassified as {kind}: {message}")
        elif message != f"CRASH {phase} {error}":
            problems.append(f"crash {phase} {error} / {engine} wrong stage or type: {message}")
        elif phase == "certificate":
            certificate_stage_crashes += 1

    probe_class = classify(probe_result)
    if probe_class != "kill":
        problems.append(f"crash detector probe classified as {probe_class}")

    trials = {
        "semantic_pairs": len(PAIRS), "semantic_mutants": len(semantic_results),
        "semantic_kills": semantic_kills, "survivors": survivors,
        "semantic_features": [name for name, *_ in PAIRS],
        "semantic_claims": claims,
        "certificate_cases": len(CERTIFICATE_EDITS),
        "certificate_rejections": certificate_rejections,
        "certificate_edits": [name for name, *_ in CERTIFICATE_EDITS],
        "crash_controls": len(crash_results), "crash_as_kill": crash_as_kill,
        "certificate_stage_crashes": certificate_stage_crashes,
        "crash_types": [name for name, _ in CRASHES],
        "crash_detector_probes": 1 if probe_class == "kill" else 0,
    }
    # Live check that the suite fails when a crash is treated as a kill.
    probe_trials = dict(trials)
    probe_trials["crash_as_kill"] = trials["crash_as_kill"] + 1
    insist(totals_problems(probe_trials), "suite does not fail on crash_as_kill != 0")
    problems.extend(totals_problems(trials))
    insist(not problems, "; ".join(problems))
    return trials


def guard_trials(payloads, directory):
    reference = clone(payloads, directory.joinpath("reference"))
    before = sorted(entry.name for entry in os.scandir(reference))
    controls = []

    def record(label, scripts, root, message, env=None, bypass_hashes=False):
        controls.append((label, scripts, root, message, env, bypass_hashes))

    root_link = directory.joinpath("linked-root")
    root_link.symlink_to(reference, target_is_directory=True)
    record("symlinked_root", reference, root_link, "symlink or non-directory")

    parent = directory.joinpath("real-parent")
    parent.mkdir()
    nested = clone(payloads, parent.joinpath("nested"))
    parent_link = directory.joinpath("linked-parent")
    parent_link.symlink_to(parent, target_is_directory=True)
    record("symlinked_parent", reference, parent_link.joinpath(nested.name), "symlink or non-directory")
    record("symlinked_parent_before_dotdot", reference, root_link.joinpath("..", reference.name),
           "symlink or non-directory")

    file_link = clone(payloads, directory.joinpath("linked-file"))
    (file_link.joinpath(CERT)).unlink()
    (file_link.joinpath(CERT)).symlink_to(reference.joinpath(CERT))
    record("symlinked_file", reference, file_link, f"bundle file is not regular: {CERT}")

    record("tmpdir_inside", reference, reference, "TMPDIR is inside the root",
           {**os.environ, "TMPDIR": str(reference)})
    record("tmpdir_resolves_inside", reference, reference, "TMPDIR is inside the root",
           {**os.environ, "TMPDIR": str(root_link)})
    record("temp_inside", reference, reference, "TEMP is inside the root",
           {**os.environ, "TEMP": str(reference)})
    record("tmp_inside", reference, reference, "TMP is inside the root",
           {**os.environ, "TMP": str(reference)})

    readonly = clone(payloads, directory.joinpath("tmpdir-readonly"))
    for entry in os.scandir(readonly):
        os.chmod(entry.path, 0o444)
    os.chmod(readonly, 0o555)
    record("tmpdir_inside_readonly", reference, readonly, "TMPDIR is inside the root",
           {**os.environ, "TMPDIR": str(readonly)})

    for label, data, message in (
        ("manifest_crlf", payloads[MANIFEST].replace(b"\n", b"\r\n"), "manifest format"),
        ("manifest_garbage", payloads[MANIFEST] + b"extra", "manifest format"),
        ("manifest_missing_entry", payloads[MANIFEST].split(b"\n", 1)[1], "manifest format"),
        ("manifest_duplicate", b"\n".join([payloads[MANIFEST].split(b"\n", 1)[0],
                                         *payloads[MANIFEST].split(b"\n")[0:-2]]) + b"\n",
         "manifest filenames"),
    ):
        case = clone(payloads, directory.joinpath(label))
        (case.joinpath(MANIFEST)).write_bytes(data)
        record(label, reference, case, message)
    for label, name in (("extra_file", "extra.txt"), ("missing_file", CERT)):
        case = clone(payloads, directory.joinpath(label))
        if label == "extra_file":
            (case.joinpath(name)).touch()
        else:
            (case.joinpath(name)).unlink()
        record(label, reference, case, "bundle file inventory")
    changed = clone(payloads, directory.joinpath("hash"))
    (changed.joinpath("README.md")).write_bytes(payloads["README.md"] + b"\n")
    record("manifest_digest", reference, changed, "manifest digest mismatch")

    for label, script, snippet in AST_CASES:
        case = clone(payloads, directory.joinpath(f"ast-{label}"))
        with (case.joinpath(script)).open("ab") as stream:
            stream.write(("\n" + snippet + "\n").encode("ascii"))
        record(f"ast_{label}", reference, case, "AST ", bypass_hashes=True)

    def demand(control, engine):
        label, scripts, root, message, env, unsealed = control
        if engine == ENTRYPOINTS[3]:
            flags = ("--guard-only", "--unsealed") if unsealed else ("--check",)
        else:
            flags = ("--unsealed",) if unsealed else ()
        result = invoke(scripts.joinpath(engine), root, *flags, env=env)
        kind = classify(result)
        return label, engine, kind, message.encode("ascii") in result.stderr, result

    try:
        with ThreadPoolExecutor(max_workers=4) as workers:
            tasks = [workers.submit(demand, control, engine)
                     for control in controls for engine in ENTRYPOINTS]
            outcomes = [task.result() for task in tasks]
    finally:
        # Restore write permission so the workspace can be removed.
        os.chmod(readonly, 0o755)
        for entry in os.scandir(readonly):
            os.chmod(entry.path, 0o644)

    rejections = 0
    problems = []
    for label, engine, kind, message_ok, result in outcomes:
        if kind == "guard" and message_ok:
            rejections += 1
        else:
            detail = result.stderr.decode("utf-8", errors="replace").strip()
            problems.append(f"{label} / {engine} classified {kind}: {detail}")
    insist(not problems, "; ".join(problems))
    after = sorted(entry.name for entry in os.scandir(reference))
    insist(after == before, "guard control left a file inside the root")
    return {"guard_cases": len(controls), "guard_rejections": rejections,
            "guards": [label for label, *_ in controls]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=Path(__file__).parent)
    parser.add_argument("--unsealed", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--guard-skip", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    try:
        root = guarded_root(args.root, args.unsealed, args.guard_skip)
    except (OSError, RuntimeError, SuiteFailure, subprocess.TimeoutExpired) as error:
        print(f"GUARD REJECT {error}", file=sys.stderr)
        return 4
    try:
        payloads = snapshot(root)
        with tempfile.TemporaryDirectory(prefix="glennie-mutations-") as directory:
            workspace = Path(directory)
            trials = math_trials(payloads, workspace)
            trials.update(guard_trials(payloads, workspace))
    except (OSError, RuntimeError, SuiteFailure, subprocess.TimeoutExpired) as error:
        print(f"SUITE REJECT {error}", file=sys.stderr)
        return 1
    print(json.dumps(trials, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
