"""Run each mathematical fault, certificate tamper, and staged crash in a child."""

import argparse
import json
import os
import shutil
import signal
import stat
import subprocess
import sys
import tempfile
import time

PRIMARY = "verify_pv_kk_audit.py"
ORACLE = "independent_oracle.py"
SUITE = "mutate_pv_kk_audit.py"
MEMBERS = (
    PRIMARY, ORACLE, "README.md", "MANUSCRIPT.md", "mutate_pv_kk_audit.py",
    "verify_bundle.py", "CERTIFICATES.json", "BUNDLE_RECEIPT.json", "SHA256SUMS.txt",
)
CRASH_CLASSES = (OSError, ValueError, TypeError, KeyError, IndexError, RuntimeError, SyntaxError,
                 ZeroDivisionError, AttributeError)
ENGINE_SECONDS = 60
DESCENDANT_SECONDS = 6
DESCENDANT_OUTER_SECONDS = 60
ALIVE_SECONDS = 5
DEATH_SECONDS = 15
SECOND_NS = 1_000_000_000

# Each row changes the same mathematical quantity in both engines, upstream in
# the derivation rather than at the assertion. The last field of each edit is
# the prefix of its live rejection.
PAIRED = (
    ("series reversion recurrence", "geometry",
     ('out[k] = Fraction(-compose(series, out)[k], series[1])',
      'out[k] = Fraction(compose(series, out)[k], series[1])', "redshift"),
     ('pv = -Fraction(repeated(k - 1, k - 1), factorial(k))',
      'pv = -Fraction(repeated(k - 1, k), factorial(k))', "redshift identity")),
    ("isotropic speed binomial scale", "geometry",
     ('gr_speed = product([1, Fraction(-1, 2)], binomial(-3, Fraction(1, 2)))',
      'gr_speed = product([1, Fraction(-1, 2)], binomial(-3, Fraction(1, 3)))',
      "isotropic light speed"),
     ('speed.append(Fraction(repeated(-2, k), factorial(k)) - schwarzschild * Fraction(1, 1 << k))',
      'speed.append(Fraction(repeated(-3, k), factorial(k)) - schwarzschild * Fraction(1, 1 << k))',
      "isotropic light speed")),
    ("deflection integral recurrence", "geometry",
     ('value *= Fraction(j - 1, j)', 'value *= Fraction(j - 1, j + 1)', "PV second order"),
     ('moment = Fraction(central, 2) if k % 2 == 0 else Fraction(1, (2 * m + 1) * central)',
      'moment = Fraction(central, 3) if k % 2 == 0 else Fraction(1, (2 * m + 1) * central)',
      "second-order PV")),
    ("Schwarzschild log index series", "geometry",
     ('gr_log[k] = Fraction(3 * (-1 if k % 2 == 0 else 1) + 1, k * half_degree)',
      'gr_log[k] = Fraction(2 * (-1 if k % 2 == 0 else 1) + 1, k * half_degree)',
      "GR impact coefficients"),
     ('generalized_binomial(3 * k, j) * generalized_binomial(-k, k - j)',
      'generalized_binomial(3 * k + 1, j) * generalized_binomial(-k, k - j)',
      "low-order bending")),
    ("PV deflection argument series", "geometry",
     ('pv_angles = deflection(exponential(-2), [0, 2])',
      'pv_angles = deflection(exponential(-1), [0, 2])', "PV second order"),
     ('density_pv = Fraction(repeated(2 * k, k), factorial(k))',
      'density_pv = Fraction(repeated(2 * k, k - 1), factorial(k))', "second-order PV")),
    ("photon turning point exponent", "geometry",
     ("optical_exponent = 2", "optical_exponent = 3", "photon sphere"),
     ("stationary_u = Fraction(1, 2)", "stationary_u = Fraction(1, 3)", "photon turning point")),
    ("radial curvature derivative coefficients", "geometry",
     ('a1, a2 = [0, 1], [0, -2]', 'a1, a2 = [0, 1], [0, -3]', "phantom radial Ricci"),
     ('hessian = [2, -1, -1]', 'hessian = [3, -1, -1]', "phantom radial Ricci")),
    ("cubic discriminant coefficient", "moduli",
     ('discriminant = param_subtract(param_multiply(p, p), param_scale(q, 4))',
      'discriminant = param_subtract(param_multiply(p, p), param_scale(q, 3))',
      "cubic discriminants"),
     ('return p * p - 4 * q', 'return p * p - 3 * q', "parameter window discriminants")),
    ("quartic discriminant coefficient", "moduli",
     ('discriminant = param_subtract(param_scale(cubed, -4), param_scale(param_multiply(q, q), 27))',
      'discriminant = param_subtract(param_scale(cubed, -4), param_scale(param_multiply(q, q), 26))',
      "quartic discriminants"),
     ('return -4 * repeated(p, 3) - 27 * q * q', 'return -4 * repeated(p, 3) - 26 * q * q',
      "parameter window discriminants")),
    ("stationary window map", "moduli",
     ('cubic_a = poly_scale(forms[3][2], -1)', 'cubic_a = poly_scale(forms[3][2], -2)',
      "cubic window map"),
     ('a_poly3 = [-c for c in first3]', 'a_poly3 = [-2 * c for c in first3]', "cubic window map")),
    ("cubic midpoint barrier evaluation", "moduli",
     ('barrier = poly_eval(potential, lower_root) - poly_eval(potential, upper_root)',
      'barrier = poly_eval(potential, upper_root) - poly_eval(potential, lower_root)',
      "cubic midpoint barrier"),
     ('barrier = Fraction(repeated(separation, 3), 2)', 'barrier = Fraction(repeated(separation, 3), 3)',
      "cubic midpoint barrier")),
    ("Q(sqrt 5) multiplication", "moduli",
     ('return a * c + 5 * b * d, a * d + b * c', 'return a * c + 6 * b * d, a * d + b * c',
      "quartic midpoint barrier"),
     ('c1 = -8 * beta + 2 * alpha', 'c1 = -8 * beta + 3 * alpha', "barrier minimal polynomial")),
    ("kinetic Weyl coefficient", "moduli",
     ("weyl = Fraction(3, 2)", "weyl = Fraction(5, 2)", "kinetic gap"),
     ("weyl = Fraction(3, 2)", "weyl = Fraction(5, 2)", "kinetic gap")),
    ("Casimir leading coefficient", "moduli",
     ("casimir_potential = [0, 1, -1, 0, -1]", "casimir_potential = [0, 1, -1, 0, 1]",
      "Casimir obstruction"),
     ("potential_casimir = [0, 1, -1, 0, -1]", "potential_casimir = [0, 1, -1, 0, 1]",
      "Casimir obstruction")),
    ("finite golden factor expansion", "finite_field",
     ('a - root * b for a, b in zip([0] + polynomial, polynomial + [0])',
      'a + root * b for a, b in zip([0] + polynomial, polynomial + [0])', "finite golden roots"),
     ("golden = [14, 168]", "golden = [15, 168]", "finite-field root")),
    ("finite cyclotomic factorization", "finite_field",
     ("[7, 26, 155, 174]", "[7, 27, 155, 174]", "finite cyclotomic roots"),
     ("polys = [[p - 1, p - 1, 1], [1, 0, p - 1, 0, 1]]",
      "polys = [[p - 1, p - 1, 1], [1, 0, p - 2, 0, 1]]", "finite-field root")),
    ("Welch bound algebra", "frames",
     ("welch = [Fraction(d * d - d, d * (d * d - 1)) for d in (6, 12)]",
      "welch = [Fraction(d * d - d, d * (d * d + 1)) for d in (6, 12)]", "Welch equality values"),
     ("welch = [Fraction(n - 1, n * n - 1) for n in (d, 2 * d)]",
      "welch = [Fraction(n - 1, n * n + 1) for n in (d, 2 * d)]", "Welch values")),
    ("SIC fiducial coordinate", "frames",
     ("        252, 12, -52, -4, 0, 0, 0, 0, 0, 0, 4, 4,",
      "        253, 12, -52, -4, 0, 0, 0, 0, 0, 0, 4, 4,", "SIC displaced overlap"),
     ("        252, -104, 0, 52, 0, 8, 0, -4, 0, 40, 0, -20,",
      "        253, -104, 0, 52, 0, 8, 0, -4, 0, 40, 0, -20,", "SIC overlap table")),
    ("SIC clock phase", "frames",
     ("    phase_table = [{0: 1}]", "    omega = algebra_multiply(omega, omega)\n    phase_table = [{0: 1}]",
      "primitive phase"),
     ("(2 * b * row) % 12", "(4 * b * row) % 12", "SIC overlap table")),
    ("icosahedral cone hub edges", "graph",
     ("cone = edges + [(i, 12) for i in range(12)]", "cone = edges + [(i, 12) for i in range(11)]",
      "icosahedral cone trace"),
     ("spokes = [(12, i) for i in range(12)]", "spokes = [(12, i) for i in range(11)]", "cone degrees")),
    ("cut enumeration recurrence", "graph",
     ("cut = cut_sizes[rest] + neighbors[vertex].bit_count() - 2 * touching",
      "cut = cut_sizes[rest] + neighbors[vertex].bit_count() - touching", "integer cut optimum"),
     ("cut = sum(len(side.intersection(edge)) == 1 for edge in shell)",
      "cut = sum(len(side.intersection(edge)) == 2 for edge in shell)", "cone connectivity")),
    ("integer cut optimum search", "graph",
     ("if s * len(edges) + h * len(shell) <= cost and connectivity(s, h) >= 26",
      "if s * len(edges) + h * len(shell) < cost and connectivity(s, h) >= 26", "integer cut optimum"),
     ("best = min(options)", "best = max(options)", "integer cut optimum")),
    ("Landauer balance solve", "thermodynamics",
     ("return generated - state", "return state - generated", "Landauer ledger sign"),
     ("balance = (1, 1, -1)", "balance = (1, 2, -1)", "Landauer heat versus generation")),
    ("Carnot deficit identity", "thermodynamics",
     ("rhs = ratio_add(ratio_mul(ratio_sub(one, eta_c), ratio_sub(one, xi)),",
      "rhs = ratio_add(ratio_mul(ratio_sub(one, eta_c), xi),", "Carnot deficit identity"),
     ("rhs = r_add(r_mul(r_sub(one, eta_c), r_sub(one, xi)),",
      "rhs = r_add(r_mul(r_sub(one, eta_c), xi),", "Carnot work balance")),
    ("Carnot heat guard", "thermodynamics",
     ("if qh < 0 or work < 0 or not 0 < cold <= hot", "if work < 0 or not 0 < cold <= hot",
      "Carnot heat guard"),
     ("admissible_heat = hot_input >= 0", "admissible_heat = True", "negative heat guard")),
    ("Carnot work guard", "thermodynamics",
     ("if qh < 0 or work < 0 or", "if qh < 0 or", "Carnot work guard"),
     ("admissible_work = electrical >= 0", "admissible_work = True", "negative work guard")),
)

TAMPER_PATHS = (
    ("geometry", "redshift", 6, 0), ("geometry", "coordinate_speed", 4, 1),
    ("geometry", "deflection_pv", 1, 0), ("moduli", "cubic_parameter_window", 0, 1),
    ("moduli", "quartic_midpoint", 3, 0), ("moduli", "kinetic_gap", 1),
    ("finite_field", "roots", 1, 1), ("frames", "sic_ordered_pairs"),
    ("graph", "trace_A2"), ("thermodynamics", "released_heat_coefficients", 1),
)

# Crash injection sites: (stage, anchor, indent, arguments). Each engine is
# crashed at probe entry, inside the mathematics, at certificate entry, and
# inside the certificate comparison.
CRASH_SITES = {
    PRIMARY: (
        ("math", "def math_probe(probe):", "    ", ("--math-only",)),
        ("math", "    u = invert_argument([0] + exponential(-1)[:-1])", "    ", ("--math-only",)),
        ("certificate", "def certificate_probe(path, result):", "    ", ()),
        ("certificate", "        raw = handle.read()", "        ", ()),
    ),
    ORACLE: (
        ("math", "def math_probe(section):", "    ", ("--math-only",)),
        ("math", "    tree = [Fraction(repeated(k, k - 1), factorial(k)) for k in range(1, size + 1)]",
         "    ", ("--math-only",)),
        ("certificate", "def certificate_probe(base, expected):", "    ", ()),
        ("certificate", "        contents = source.read()", "        ", ()),
    ),
}


class Refuse(Exception):
    pass


class Deadline(Exception):
    pass


active_child = None


def reject_float(token):
    raise Refuse("non-integer JSON token")


def render(data):
    return (json.dumps(data, sort_keys=True, ensure_ascii=True, separators=(",", ":")) + "\n").encode("ascii")


def inspect_root(text):
    path = os.path.join(os.getcwd(), text)
    root = os.sep
    for bit in path.split(os.sep):
        if not bit:
            continue
        root = os.path.join(root, bit)
        if not stat.S_ISDIR(os.lstat(root).st_mode):
            raise Refuse("root is not an unresolved plain directory")
    root = os.path.abspath(root)
    for member in MEMBERS:
        if not stat.S_ISREG(os.lstat(os.path.join(root, member)).st_mode):
            raise Refuse("member is not an unresolved regular file")
    temporary = []
    for var in ("TMPDIR", "TEMP", "TMP"):
        value = os.environ.get(var)
        if value:
            for path in (os.path.abspath(value), os.path.realpath(value)):
                if os.path.commonpath((root, path)) == root:
                    raise Refuse("contained temporary directory")
            temporary.append(os.path.realpath(value))
    selected = temporary[0] if temporary else os.path.realpath(os.path.join(os.sep, "tmp"))
    if os.path.commonpath((root, selected)) == root:
        raise Refuse("contained default temporary directory")
    return root, selected


def reap(child):
    # SIGTERM first, then always a final SIGKILL, so a descendant that ignores
    # SIGTERM or keeps the pipes open cannot survive the process group.
    try:
        os.killpg(child.pid, signal.SIGTERM)
    except ProcessLookupError:
        pass
    try:
        child.communicate(timeout=1)
    except subprocess.TimeoutExpired:
        pass
    try:
        os.killpg(child.pid, signal.SIGKILL)
    except ProcessLookupError:
        pass
    child.communicate()


def terminate(signum, frame):
    if active_child is not None:
        try:
            os.killpg(active_child.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    sys.exit(13)


def execute(script, *arguments, deadline=ENGINE_SECONDS):
    global active_child
    flags = ["-O"] if sys.flags.optimize else []
    environment = dict(os.environ)
    environment["PYTHONDONTWRITEBYTECODE"] = "1"
    # Block SIGTERM across the spawn and the handle assignment so the signal
    # handler always sees the child it must reap.
    signal.pthread_sigmask(signal.SIG_BLOCK, {signal.SIGTERM})
    try:
        child = subprocess.Popen(
            [sys.executable, "-I", *flags, "-B", "-W", "error", script, *arguments],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=environment, start_new_session=True,
        )
        active_child = child
    finally:
        signal.pthread_sigmask(signal.SIG_UNBLOCK, {signal.SIGTERM})
    try:
        stdout, stderr = child.communicate(timeout=deadline)
    except subprocess.TimeoutExpired as failure:
        reap(child)
        raise Deadline("engine exceeded its deadline") from failure
    finally:
        active_child = None
    return child.returncode, stdout, stderr


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise Refuse("mutation anchor must occur once")
    return text.replace(old, new, 1)


def rejected(run, code, prefix):
    actual, out, err = run
    return actual == code and not err and out.startswith(prefix) and out.count(b"\n") == 1


def crash_count(score, crash_rows):
    return sum(score(result) for result in crash_rows)


def run_source_faults(root, scripts):
    results = []
    for name, probe, *edits in PAIRED:
        pair = []
        for (filename, source), (old, new, label) in zip(scripts.items(), edits):
            path = os.path.join(root, filename)
            with open(path, "w", encoding="utf-8", newline="\n") as output:
                output.write(replace_once(source, old, new))
            result = execute(path, "--root", root, "--math-only", "--probe", probe)
            with open(path, "w", encoding="utf-8", newline="\n") as output:
                output.write(source)
            target = ("MATH-REJECT " + label + "\n").encode("ascii")
            pair.append(rejected(result, 10, target))
        if pair != [True, True]:
            raise Refuse("paired semantic control failed: " + name + " " + str(pair))
        results.extend(pair)
    return len(results) // len(scripts), len(results)


def tampered_certificates(original):
    for path in TAMPER_PATHS:
        document = json.loads(original.decode("utf-8"), parse_float=reject_float, parse_constant=reject_float)
        place = document
        for key in path[:-1]:
            place = place[key]
        place[path[-1]] += 1
        yield render(document)
    yield bytes((239, 187, 191)) + original
    yield bytes((255,)) + original
    yield original.rstrip(b"\n") + b"\r\n"
    yield original.replace(b'"redshift":', b'"redshift":[],"redshift":', 1)
    yield original.replace(b'"trace_A2":84', b'"trace_A2":84.0', 1)
    yield original.replace(b'"trace_A2":84', b'"trace_A2":84e0', 1)
    yield original.replace(b'"trace_A2":84', b'"trace_A2":NaN', 1)
    yield original.replace(b'"trace_A2":84', b'"trace_A2":Infinity', 1)
    yield original.replace(b'"trace_A2":84', b'"trace_A2":-Infinity', 1)


def run_certificate_faults(root, scripts, original):
    certificate = os.path.join(root, "CERTIFICATES.json")
    seen = set()
    trials = 0
    for malformed in tampered_certificates(original):
        if malformed == original or malformed in seen:
            raise Refuse("certificate control is unchanged or duplicated")
        seen.add(malformed)
        with open(certificate, "wb") as output:
            output.write(malformed)
        for filename in scripts:
            if not rejected(execute(os.path.join(root, filename), "--root", root), 11, b"CERT-REJECT "):
                raise Refuse("certificate tamper was not rejected by " + filename)
            trials += 1
    with open(certificate, "wb") as output:
        output.write(original)
    return len(seen), trials


def run_crashes(root, scripts):
    crashes = []
    for filename, source in scripts.items():
        path = os.path.join(root, filename)
        for stage, anchor, indent, arguments in CRASH_SITES[filename]:
            for exception in CRASH_CLASSES:
                label = exception.__name__
                marker = "REACHED " + stage + " " + label
                body = (anchor + "\n" + indent + "print(" + repr(marker) + ", file=sys.stderr)"
                        + "\n" + indent + "raise " + label + "(\"control\")")
                with open(path, "w", encoding="utf-8", newline="\n") as output:
                    output.write(replace_once(source, anchor, body))
                result = execute(path, "--root", root, *arguments)
                stderr = (marker + "\nCRASH " + stage + " " + label + "\n").encode("ascii")
                if result != (1, b"", stderr):
                    raise Refuse("incorrect dynamic crash observation: " + stage + " " + label)
                crashes.append(result)
        with open(path, "w", encoding="utf-8", newline="\n") as output:
            output.write(source)
    return crashes


def verify_no_crash_kills(score, crashes):
    count = crash_count(score, crashes)
    if count:
        raise Refuse("a crash was scored as a rejection")
    return count


def descendant_scenario(directory):
    """Nested mode: spawn a victim whose SIGTERM-ignoring grandchild sleeps.
    The short deadline must reap the whole process group; the Deadline
    propagates to main, which exits 13."""
    sleeper = os.path.join(directory, "sleeper.py")
    victim = os.path.join(directory, "victim.py")
    victim_pid = os.path.join(directory, "victim.pid")
    grandchild_pid = os.path.join(directory, "grandchild.pid")
    with open(sleeper, "w", encoding="utf-8", newline="\n") as output:
        output.write(
            "import os, signal, sys, time\n"
            "signal.signal(signal.SIGTERM, signal.SIG_IGN)\n"
            "with open(sys.argv[1], \"w\") as handle:\n"
            "    handle.write(str(os.getpid()))\n"
            "time.sleep(300)\n"
        )
    with open(victim, "w", encoding="utf-8", newline="\n") as output:
        output.write(
            "import os, subprocess, sys, time\n"
            "with open(sys.argv[2], \"w\") as handle:\n"
            "    handle.write(str(os.getpid()))\n"
            "subprocess.Popen([sys.executable, \"-I\", \"-B\", sys.argv[1], sys.argv[3]])\n"
            "time.sleep(300)\n"
        )
    execute(victim, sleeper, victim_pid, grandchild_pid, deadline=DESCENDANT_SECONDS)
    raise Refuse("descendant scenario finished without a timeout")


def descendant_control(root, workspace):
    """Live nested-session control. A child copy of this suite spawns a victim
    whose SIGTERM-ignoring grandchild sleeps. The inner deadline must produce
    exit 13, reap the entire process group, and leave both descendant PIDs
    dead afterward."""
    global active_child
    directory = os.path.join(workspace, "descendant")
    os.mkdir(directory)
    victim_pid_path = os.path.join(directory, "victim.pid")
    grandchild_pid_path = os.path.join(directory, "grandchild.pid")
    flags = ["-O"] if sys.flags.optimize else []
    environment = dict(os.environ)
    environment["PYTHONDONTWRITEBYTECODE"] = "1"
    signal.pthread_sigmask(signal.SIG_BLOCK, {signal.SIGTERM})
    try:
        child = subprocess.Popen(
            [sys.executable, "-I", *flags, "-B", "-W", "error", os.path.join(root, SUITE),
             "--root", workspace, "--descendant-dir", directory],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=environment, start_new_session=True,
        )
        active_child = child
    finally:
        signal.pthread_sigmask(signal.SIG_UNBLOCK, {signal.SIGTERM})

    def alive(pid):
        try:
            os.kill(pid, 0)
        except ProcessLookupError:
            return False
        return True

    try:
        pids = {}
        deadline = time.monotonic_ns() + ALIVE_SECONDS * SECOND_NS
        while len(pids) < 2 and time.monotonic_ns() < deadline:
            for name, path in (("victim", victim_pid_path), ("grandchild", grandchild_pid_path)):
                if name in pids:
                    continue
                try:
                    with open(path) as handle:
                        pid = int(handle.read().strip())
                    if alive(pid):
                        pids[name] = pid
                except (OSError, ValueError):
                    pass
            if len(pids) < 2:
                time.sleep(1)
        if len(pids) != 2:
            reap(child)
            raise Refuse("descendant sleeper never started")
        try:
            stdout, stderr = child.communicate(timeout=DESCENDANT_OUTER_SECONDS)
        except subprocess.TimeoutExpired:
            reap(child)
            raise Refuse("nested suite ignored its deadline")
        if child.returncode != 13 or stderr or not stdout.startswith(b"TIMEOUT "):
            raise Refuse("nested suite did not exit 13 on the descendant timeout")
        # Poll because a killed descendant can linger briefly as a zombie
        # before init reaps it.
        deadline = time.monotonic_ns() + DEATH_SECONDS * SECOND_NS
        surviving = dict(pids)
        while surviving and time.monotonic_ns() < deadline:
            surviving = {name: pid for name, pid in surviving.items() if alive(pid)}
            if surviving:
                time.sleep(1)
        if surviving:
            for pid in surviving.values():
                try:
                    os.kill(pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            raise Refuse("descendant sleeper survived the group kill: " + str(surviving))
    finally:
        active_child = None
    return 1


def controls(root, workspace):
    scripts = {}
    for filename in (PRIMARY, ORACLE):
        with open(os.path.join(root, filename), encoding="utf-8") as source:
            scripts[filename] = source.read()
    for name in MEMBERS:
        shutil.copyfile(os.path.join(root, name), os.path.join(workspace, name))
    with open(os.path.join(root, "CERTIFICATES.json"), "rb") as certificate:
        original = certificate.read()
    timeouts = descendant_control(root, workspace)
    pairs_checked, mutations = run_source_faults(workspace, scripts)
    tampers, tamper_rejections = run_certificate_faults(workspace, scripts, original)
    crashes = run_crashes(workspace, scripts)

    def actual_score(result):
        return rejected(result, 10, b"MATH-REJECT ") or rejected(result, 11, b"CERT-REJECT ")

    crash_as_kill = verify_no_crash_kills(actual_score, crashes)
    wrong_score = lambda result: result[0] != 0
    wrong_crash_as_kill = crash_count(wrong_score, crashes)
    try:
        verify_no_crash_kills(wrong_score, crashes)
    except Refuse:
        if wrong_crash_as_kill != len(crashes):
            raise Refuse("bad scorer did not count every crash")
    else:
        raise Refuse("bad crash scorer unexpectedly passed")
    return {
        "semantic_pairs": pairs_checked, "semantic_rejections": mutations,
        "certificate_tampers": tampers, "certificate_rejections": tamper_rejections,
        "crash_controls": len(crashes), "crash_as_kill": crash_as_kill,
        "wrong_crash_as_kill": wrong_crash_as_kill, "timeout_controls": timeouts,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", default=".")
    parser.add_argument("--descendant-dir", default=None)
    options = parser.parse_args()
    try:
        root, outside = inspect_root(options.root)
    except (OSError, ValueError, Refuse):
        print("GUARD-REJECT path")
        return 12
    signal.signal(signal.SIGTERM, terminate)
    if options.descendant_dir is not None:
        try:
            descendant_scenario(options.descendant_dir)
        except Deadline as failure:
            print("TIMEOUT", failure)
            return 13
        except (OSError, Refuse) as failure:
            print("CONTROL-FAIL", failure)
            return 1
        return 1
    try:
        with tempfile.TemporaryDirectory(prefix="exact-mutation-", dir=outside) as workspace:
            results = controls(root, workspace)
    except Deadline as failure:
        print("TIMEOUT", failure)
        return 13
    except (OSError, Refuse) as failure:
        print("CONTROL-FAIL", failure)
        return 1
    sys.stdout.buffer.write(render(results))
    return 0


if __name__ == "__main__":
    sys.exit(main())
