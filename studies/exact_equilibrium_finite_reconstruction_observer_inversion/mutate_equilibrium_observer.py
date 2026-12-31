#!/usr/bin/env python3
"""Paired semantic mutation suite with negative control for the equilibrium bundle.

Each semantic edit to the primary verifier is paired with its unmodified
baseline under both standard and optimised execution. A mutation must produce
a clean mathematical rejection (exit 1 with the expected label on stderr).
crash_as_kill counts mutations that crash unexpectedly; it must be zero.
"""

import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import shutil
import signal
import stat
import subprocess
import sys
import tempfile


def checked_path(path):
    current = Path("/")
    raw = Path(path)
    for part in (raw if raw.is_absolute() else Path.cwd().joinpath(raw)).parts[1:]:
        current = current.joinpath(part)
        mode = os.lstat(current).st_mode
        if stat.S_ISLNK(mode):
            raise ValueError("path.symlink")
        if part == "..":
            current = current.parent.parent
    return current


def checked_root(path):
    checked_path(sys.argv[0])
    root = checked_path(path)
    if not root.is_dir():
        raise ValueError("path.root")
    for name in ("TMPDIR", "TEMP", "TMP"):
        if value := os.environ.get(name):
            raw = Path(os.path.abspath(value))
            if raw.is_relative_to(root):
                raise ValueError("path.temp_inside")
            try:
                actual = checked_path(value)
            except FileNotFoundError:
                continue
            if actual.is_relative_to(root):
                raise ValueError("path.temp_inside")
    return root


def require(condition, label):
    if not condition:
        raise ValueError(label)


def json_bytes(obj):
    return (json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()


def python(flags, *args):
    return [sys.executable, "-I", *flags, "-B", *map(str, args)]


def terminate_group(process):
    try:
        os.killpg(process.pid, signal.SIGTERM)
    except ProcessLookupError:
        pass
    try:
        output = process.communicate(timeout=1)
    except subprocess.TimeoutExpired:
        output = None
    try:
        os.killpg(process.pid, signal.SIGKILL)
    except ProcessLookupError:
        pass
    if output is None:
        output = process.communicate()
    return output


def execute(command, cwd, env=None, timeout=120):
    previous = signal.pthread_sigmask(signal.SIG_BLOCK, {signal.SIGTERM, signal.SIGINT})
    try:
        with subprocess.Popen(command, cwd=cwd, env=env, stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE, start_new_session=True) as process:
            try:
                try:
                    output, errors = process.communicate(timeout=timeout)
                except subprocess.TimeoutExpired:
                    terminate_group(process)
                    return "timeout", b"", b""
                return process.returncode, output, errors
            finally:
                if process.poll() is None:
                    terminate_group(process)
    finally:
        signal.pthread_sigmask(signal.SIG_SETMASK, previous)


# Each edit is (name, original_snippet, replacement_snippet, expected_label).
# The original snippet must appear exactly once in the primary verifier source.
# The mutated verifier must exit 1 with "verify: <expected_label>" on stderr.
MUTATIONS = [
    ("depth_bound",
     "require(h <= n - m + 1, \"prediction_depth_bound\")",
     "require(h <= n - m, \"prediction_depth_bound\")",
     "prediction_depth_bound"),
    ("collision_equiv",
     "require((D == 0) == deterministic, \"collision_defect_equivalence\")",
     "require((D == 0) != deterministic, \"collision_defect_equivalence\")",
     "collision_defect_equivalence"),
    ("info_lower_bound",
     "require(m ** k >= n, \"information_lower_bound\")",
     "require(m ** k > n, \"information_lower_bound\")",
     "information_lower_bound"),
    ("symmetry_obstruction",
     "require(sym == (k is None), \"symmetry_obstruction\")",
     "require(sym != (k is None), \"symmetry_obstruction\")",
     "symmetry_obstruction"),
    ("strict_refinement",
     "require(counts[:h] == sorted(set(counts)), \"strict_refinement\")",
     "require(counts[:h] == sorted(counts), \"strict_refinement\")",
     "strict_refinement"),
    ("stabilization",
     "require(counts[h - 1:] == [counts[-1]] * (n - h + 1), \"stabilization\")",
     "require(counts[h - 1:] == [counts[-1]] * (n - h), \"stabilization\")",
     "stabilization"),
    ("depth_one_iff",
     "require((h == 1) == (D == 0), \"depth_one_iff_deterministic\")",
     "require((h == 1) != (D == 0), \"depth_one_iff_deterministic\")",
     "depth_one_iff_deterministic"),
    ("double_stochastic",
     "require(all(sum(col) == 1 for col in zip(*P)), \"double_stochastic\")",
     "require(all(sum(col) == 2 for col in zip(*P)), \"double_stochastic\")",
     "double_stochastic"),
    ("stationarity",
     "require(sum(size[i] * P[i][j] for i in range(m)) == size[j], \"stationarity\")",
     "require(sum(size[i] * P[i][j] for i in range(m)) == size[j] + 1, \"stationarity\")",
     "stationarity"),
    ("torus_delta",
     "require(D == F(q - 1, q), \"torus_delta\")",
     "require(D == F(q - 1, q + 1), \"torus_delta\")",
     "torus_delta"),
    ("torus_kstar",
     "require(k == 2, \"torus_kstar\")",
     "require(k == 3, \"torus_kstar\")",
     "torus_kstar"),
    ("sl2_delta",
     "require(D == F(1, 4), \"sl2_delta\")",
     "require(D == F(1, 2), \"sl2_delta\")",
     "sl2_delta"),
    ("sl2_detailed_balance",
     "require(mu[0] * P[0][1] != mu[1] * P[1][0], \"sl2_detailed_balance_fails\")",
     "require(mu[0] * P[0][1] == mu[1] * P[1][0], \"sl2_detailed_balance_fails\")",
     "sl2_detailed_balance_fails"),
    ("equal_fiber_delta",
     "require(D == F(1, 2), \"equal_fiber_delta\")",
     "require(D == F(1, 3), \"equal_fiber_delta\")",
     "equal_fiber_delta"),
    ("minimal_branching_delta",
     "require(D == F(1, 3), \"minimal_branching_delta\")",
     "require(D == F(1, 2), \"minimal_branching_delta\")",
     "minimal_branching_delta"),
    ("binary_shift_kstar",
     "require(k == l, \"binary_shift_kstar\")",
     "require(k == l + 1, \"binary_shift_kstar\")",
     "binary_shift_kstar"),
    ("cycle_sharp_upper",
     "require(k == a, \"cycle_sharp_upper\")",
     "require(k == a + 1, \"cycle_sharp_upper\")",
     "cycle_sharp_upper"),
    ("balanced_depth",
     "require(len(set(W)) == min(n, m ** j), \"balanced_depth\")",
     "require(len(set(W)) == min(n, m ** j) + 1, \"balanced_depth\")",
     "balanced_depth"),
    ("mp_AQA_eq_A",
     "require(mul(A, Q) == A, \"mp_AQA_eq_A\")",
     "require(mul(A, Q) != A, \"mp_AQA_eq_A\")",
     "mp_AQA_eq_A"),
    ("trace_identity",
     "require(mul(R, tr(R)) == G, \"trace_identity\")",
     "require(mul(R, tr(R)) != G, \"trace_identity\")",
     "trace_identity"),
    ("coordinate_exchange_amp",
     "expected = F(1, k // 2) + F(1, (k + 1) // 2)",
     "expected = F(1, k // 2) + F(1, (k + 1) // 2 + 1)",
     "coordinate_exchange_amp"),
    ("two_mode_k2_law",
     "require(a == F(3 + b * b, (1 - b) ** 2), \"two_mode_k2_law\")",
     "require(a == F(3 + b * b, (1 - b) ** 2 + 1), \"two_mode_k2_law\")",
     "two_mode_k2_law"),
    ("rank_deficient_inverse",
     "require(R_def == [[F(1, 4)] * 2] * 2, \"rank_deficient_inverse\")",
     "require(R_def == [[F(1, 2)] * 2] * 2, \"rank_deficient_inverse\")",
     "rank_deficient_inverse"),
    ("weighted_inverse",
     "require(R_w == expected_Rw, \"weighted_inverse\")",
     "require(R_w != expected_Rw, \"weighted_inverse\")",
     "weighted_inverse"),
    ("gauge_decomposition",
     "require(norm2(X) == norm2(K) + norm2(V), \"gauge_decomposition\")",
     "require(norm2(X) != norm2(K) + norm2(V), \"gauge_decomposition\")",
     "gauge_decomposition"),
    ("risk_lower_bound",
     "require(e >= 4 * F(4 - len(groups), 8), \"risk_lower_bound\")",
     "require(e >= 4 * F(4 - len(groups), 4), \"risk_lower_bound\")",
     "risk_lower_bound"),
    ("risk_A_m3",
     "require(risk(A, 3) == 1, \"risk_A_m3\")",
     "require(risk(A, 3) == 2, \"risk_A_m3\")",
     "risk_A_m3"),
    ("risk_B_m2",
     "require(risk(B, 2) == F(4, 3), \"risk_B_m2\")",
     "require(risk(B, 2) == F(4, 3) + 1, \"risk_B_m2\")",
     "risk_B_m2"),
    ("census_check",
     "require(got == expected, f\"census_N{n}\")",
     "require(got != expected, f\"census_N{n}\")",
     "census_N2"),
]


def paired_semantics(root, temp):
    source_path = root.joinpath("verify_equilibrium_observer.py")
    source = source_path.read_text()
    target = temp.joinpath("mutated_verifier.py")
    scored = Counter()

    for name, original, replacement, expected_label in MUTATIONS:
        require(source.count(original) == 1, f"mutation.anchor {name}")
        for flags in ((), ("-O",)):
            command = python(flags, target, "--root", root)
            # Baseline: unmodified source must pass
            target.write_text(source)
            status, out, err = execute(command, temp)
            require(status == 0 and not err and out, f"mutation.baseline {name}")
            scored["baselines"] += 1
            # Mutated: must fail with the expected label
            target.write_text(source.replace(original, replacement, 1))
            status, out, err = execute(command, temp)
            expected_err = f"verify: {expected_label}".encode()
            if status == 1 and expected_err in err and b"Traceback" not in err:
                scored["mathematical"] += 1
            elif status == 0:
                scored["survived"] += 1
                require(False, f"mutation.survived {name}")
            else:
                scored["crash"] += 1
                require(False, f"mutation.crash {name} rc={status} err={err[:200]}")

    # Negative control: a program that crashes intentionally.
    # It must be classified as "crash" for every expected label.
    target.write_text('raise RuntimeError("intentional scorer control")\n')
    status, out, err = execute(python((), target), temp)
    require(status != 0 and b"intentional scorer control" in err, "mutation.crash_control")
    crash_controls = 0
    wrong_scorer = 0
    for _, _, _, expected_label in MUTATIONS:
        expected_err = f"verify: {expected_label}".encode()
        if status == 1 and expected_err in err and b"Traceback" not in err:
            wrong_scorer += 1
        else:
            crash_controls += 1
    require(wrong_scorer == 0, "mutation.scorer_control")
    require(crash_controls == len(MUTATIONS), "mutation.scorer_control_count")

    return {
        "semantic_baselines": scored["baselines"],
        "semantic_mutants": scored["mathematical"],
        "crash_as_kill": scored["crash"],
        "crash_controls": crash_controls,
        "wrong_scorer_crash_as_kill": wrong_scorer,
    }


def sha(data):
    return hashlib.sha256(data).hexdigest()


def manifest(root):
    rows = []
    for path in sorted(root.iterdir()):
        if path.name != "SHA256SUMS.txt":
            rows.append(f"{sha(path.read_bytes())}  {path.name}\n")
    return "".join(rows).encode()


def clean_rejection(result, message):
    return (result[0] == 1 and not result[1] and message.encode() in result[2]
            and b"Traceback" not in result[2])


def tamper_checks(root, temp):
    """Verify that tampered certificates and manifests are rejected."""
    stage = temp.joinpath("tamper")
    stage.mkdir()
    for source in root.iterdir():
        shutil.copyfile(source, stage.joinpath(source.name))
    seal = stage.joinpath("SHA256SUMS.txt")
    original_seal = seal.read_bytes()
    cert = stage.joinpath("CERTIFICATES.json")
    good_cert = cert.read_bytes()
    command = python((), root.joinpath("verify_bundle.py"), "--root", stage, "--check")
    hits = Counter()

    # Tamper 1: corrupt a certificate value (oracle detects the mismatch)
    data = json.loads(good_cert)
    data["census"]["5"][0] += 1
    bad_cert = json_bytes(data)
    require(bad_cert != good_cert, "tamper.ineffective")
    cert.write_bytes(bad_cert)
    seal.write_bytes(manifest(stage))
    require(clean_rejection(execute(command, temp), "cert_census_N5"), "tamper.cert_value")
    hits["certificate"] += 1
    cert.write_bytes(good_cert)
    seal.write_bytes(original_seal)

    # Tamper 2: corrupt the manifest itself
    seal.write_bytes(original_seal.replace(b"\n", b"\r\n"))
    require(clean_rejection(execute(command, temp), "manifest.encoding"), "tamper.manifest_crlf")
    hits["manifest"] += 1
    seal.write_bytes(original_seal)

    return {"certificate_tampers": hits["certificate"], "manifest_tampers": hits["manifest"]}


def path_checks(root, temp):
    """Verify that symlinked and temp-inside-root paths are rejected."""
    link = temp.joinpath("link")
    link.symlink_to(root)
    unresolved = str(link) + "/../" + root.name
    checked = Counter()
    commands = [
        ("verify_equilibrium_observer.py", ()),
        ("independent_oracle.py", ()),
        ("mutate_equilibrium_observer.py", ()),
        ("verify_bundle.py", ("--check",)),
    ]
    for program, args in commands:
        command = python((), root.joinpath(program), "--root", unresolved, *args)
        require(clean_rejection(execute(command, temp), "path.symlink"), "path.root_component")
        checked["symlink"] += 1
        for name in ("TMPDIR", "TEMP", "TMP"):
            env = os.environ.copy()
            env[name] = str(root.joinpath("unused", "..", "scratch-area"))
            command = python((), root.joinpath(program), "--root", root, *args)
            require(clean_rejection(execute(command, temp, env=env), "path.temp_inside"),
                    "path.temp_component")
            checked["temp"] += 1
    return {"symlink_rejections": checked["symlink"], "temp_rejections": checked["temp"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=Path(__file__).parent)
    args = parser.parse_args()
    try:
        root = checked_root(args.root)
        require(all(stat.S_ISREG(os.lstat(path).st_mode) for path in root.iterdir()),
                "inventory.file_type")
        parent = checked_path(os.environ.get("TMPDIR") or os.environ.get("TEMP")
                              or os.environ.get("TMP") or "/tmp")
        require(not parent.is_relative_to(root), "path.temp_inside")
        with tempfile.TemporaryDirectory(prefix="eq-mutations-", dir=parent) as name:
            temp = Path(name)
            result = paired_semantics(root, temp)
            result.update(tamper_checks(root, temp))
            result.update(path_checks(root, temp))
    except (ValueError, OSError) as error:
        parser.exit(1, f"mutation: {error}\n")
    print(json_bytes(result).decode(), end="")


if __name__ == "__main__":
    main()
