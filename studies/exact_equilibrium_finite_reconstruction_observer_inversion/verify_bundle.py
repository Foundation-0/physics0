#!/usr/bin/env python3
"""Verify or regenerate the exact equilibrium-observer study seal."""

import argparse
import ast
import hashlib
import json
import os
from pathlib import Path
import re
import signal
import stat
import subprocess
import sys
import tempfile
from time import monotonic_ns


def checked_path(path):
    """Inspect each component before interpreting its successor, including '..'."""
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


SOURCES = (
    "README.md", "MANUSCRIPT.md", "verify_equilibrium_observer.py",
    "independent_oracle.py", "mutate_equilibrium_observer.py", "verify_bundle.py",
)
CERTIFICATE = "CERTIFICATES.json"
RECEIPT = "BUNDLE_RECEIPT.json"
MANIFEST = "SHA256SUMS.txt"
SEALED = (*SOURCES, CERTIFICATE, RECEIPT, MANIFEST)
PRIMARY = "verify_equilibrium_observer.py"
ORACLE = "independent_oracle.py"
MUTATION = "mutate_equilibrium_observer.py"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def json_bytes(data, pretty=False):
    opts = {"indent": 2} if pretty else {"separators": (",", ":")}
    return (json.dumps(data, sort_keys=True, allow_nan=False, **opts) + "\n").encode()


def reject_float(token):
    raise ValueError("noninteger")


def strict_json(raw, label, pretty=False):
    def unique(pairs):
        result = dict(pairs)
        require(len(result) == len(pairs), "duplicate_key")
        return result

    def exact(data):
        if isinstance(data, dict):
            return all(exact(v) for v in data.values())
        if isinstance(data, list):
            return all(exact(v) for v in data)
        return type(data) in (int, str, type(None))

    try:
        data = json.loads(raw, parse_float=reject_float, parse_constant=reject_float,
                          object_pairs_hook=unique)
        require(isinstance(data, dict) and exact(data), "schema")
        require(raw == json_bytes(data, pretty), "canonical")
    except (ValueError, UnicodeError) as error:
        raise ValueError(f"{label}.{error}") from None
    return data


def inventory(root, sealing=False):
    files = {}
    for path in root.iterdir():
        require(stat.S_ISREG(os.lstat(path).st_mode), "inventory.file_type")
        files[path.name] = path.read_bytes()
    names = set(files)
    require(names == set(SEALED) or (sealing and names == set(SOURCES)), "inventory.names")
    return files


def manifest_bytes(files):
    return "".join(f"{sha(files[name])}  {name}\n"
                   for name in sorted(set(files) - {MANIFEST})).encode()


def check_manifest(files):
    blob = files[MANIFEST]
    require(blob.endswith(b"\n") and b"\r" not in blob and blob.isascii(), "manifest.encoding")
    names = sorted(set(SEALED) - {MANIFEST})
    lines = blob.splitlines()
    require(len(lines) == len(names), "manifest.entries")
    for line, name in zip(lines, names):
        require(re.fullmatch(rb"[0-9a-f]{64}  " + re.escape(name.encode()), line),
                "manifest.format")
        require(line[:64].decode() == sha(files[name]), f"manifest.digest {name}")
    return len(lines)


def static_checks(files):
    private = (r"(?:AS" + r"TRA|OP" + r"US|QW" + r"EN|SO" + r"L|LP" + r"I)\d"
               r"|EX" + r"P-Q\d|SO" + r"P-\d|mat" + r"h0#\d|/ho" + r"me/")
    for name in (*SOURCES, CERTIFICATE, RECEIPT):
        if name not in files:
            continue
        code = files[name].decode()
        require(not re.search(private, code), f"source.private_reference {name}")
        require(b"\r" not in files[name], f"source.line_endings {name}")
        if not name.endswith(".py"):
            continue
        for node in ast.walk(ast.parse(code, filename=name)):
            forbidden_node = isinstance(node, ast.Assert)
            forbidden_value = (isinstance(node, ast.Constant)
                               and type(node.value) in (float, complex))
            require(not (forbidden_node or forbidden_value),
                    f"source.arithmetic {name}")


def flags_for_mode():
    optimization = ("-" + "O" * sys.flags.optimize,) if sys.flags.optimize else ()
    warnings = ("-W", "error") if "error" in sys.warnoptions else ()
    return optimization + warnings


def terminate_group(process):
    """SIGTERM grace of at most one second, then unconditional SIGKILL."""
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


def run(root, name, flags=(), timeout=300):
    argv = [sys.executable, "-I", *flags, "-B", str(root.joinpath(name)), "--root", str(root)]
    started = monotonic_ns()
    previous = signal.pthread_sigmask(signal.SIG_BLOCK, {signal.SIGTERM, signal.SIGINT})
    try:
        with subprocess.Popen(argv, cwd=root, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              start_new_session=True) as process:
            try:
                try:
                    stdout, stderr = process.communicate(timeout=timeout)
                except subprocess.TimeoutExpired:
                    terminate_group(process)
                    raise ValueError(f"replay.timeout {name}") from None
            finally:
                if process.poll() is None:
                    terminate_group(process)
    finally:
        signal.pthread_sigmask(signal.SIG_SETMASK, previous)
    wall = monotonic_ns() - started
    if process.returncode != 0 or stderr or not stdout:
        reason = stderr.decode(errors="replace").strip()
        raise ValueError(reason or f"replay.failed {name} {process.returncode}")
    return stdout, {"wall_ns": wall, "stderr_bytes": len(stderr), "stdout_bytes": len(stdout),
                    "stdout_sha256": sha(stdout)}


def oracle_parity(root):
    standard, normal = run(root, ORACLE, timeout=120)
    optimized, opt = run(root, ORACLE, ("-O",), timeout=120)
    require(standard == optimized, "parity.oracle")
    return strict_json(standard, "oracle"), {"standard": normal, "optimized": opt}


RECEIPT_KEYS = {"certificate_sha256", "manifest_entries", "mutation_counts", "mutation_run",
                "oracle_counts", "oracle_modes", "primary_modes", "sealed_file_count",
                "verification_wall_ns"}
MODE_KEYS = {"stderr_bytes", "stdout_bytes", "stdout_sha256", "wall_ns"}
ORACLE_KEYS = {"balanced_cases", "binary_shift_verified", "census_verified",
               "coordinate_exchange_verified", "cycle_cases", "equal_fiber_verified",
               "isospectral_verified", "minimal_branching_verified",
               "rank_deficient_verified", "sl2_verified", "torus_witnesses",
               "two_mode_verified", "weighted_verified"}
MUTATION_KEYS = {"certificate_tampers", "crash_as_kill", "crash_controls",
                 "manifest_tampers", "semantic_baselines", "semantic_mutants",
                 "symlink_rejections", "temp_rejections", "wrong_scorer_crash_as_kill"}


def exact_keys(mapping, keys, label):
    require(isinstance(mapping, dict) and set(mapping) == keys, label)


def check_receipt(receipt, cert, oracle, files):
    exact_keys(receipt, RECEIPT_KEYS, "receipt.keys")
    exact_keys(receipt["oracle_counts"], ORACLE_KEYS, "receipt.oracle_keys")
    exact_keys(receipt["mutation_counts"], MUTATION_KEYS, "receipt.mutation_keys")
    exact_keys(receipt["mutation_run"], MODE_KEYS, "receipt.mutation_run_keys")
    require(receipt["certificate_sha256"] == sha(cert), "receipt.certificate")
    require(receipt["oracle_counts"] == oracle, "receipt.oracle")
    require(receipt["sealed_file_count"] == len(files), "receipt.file_count")
    require(receipt["manifest_entries"] == len(files) - 1, "receipt.manifest_count")
    for key in ("primary_modes", "oracle_modes"):
        modes = receipt[key]
        exact_keys(modes, {"standard", "optimized"}, "receipt.modes")
        normal, optimized = modes["standard"], modes["optimized"]
        for mode in modes.values():
            exact_keys(mode, MODE_KEYS, "receipt.mode_keys")
        require(normal["stdout_sha256"] == optimized["stdout_sha256"] and
                normal["stdout_bytes"] == optimized["stdout_bytes"], "receipt.parity")
        for mode in modes.values():
            require(mode["wall_ns"] > 0 and mode["stderr_bytes"] == 0 and mode["stdout_bytes"] > 0,
                    "receipt.timing")
        expected = cert if key == "primary_modes" else json_bytes(oracle)
        require(normal["stdout_sha256"] == sha(expected) and normal["stdout_bytes"] == len(expected),
                "receipt.output")
    mutation = receipt["mutation_run"]
    content = json_bytes(receipt["mutation_counts"])
    require(mutation["wall_ns"] > 0 and mutation["stderr_bytes"] == 0 and
            mutation["stdout_sha256"] == sha(content) and mutation["stdout_bytes"] == len(content),
            "receipt.mutation_output")
    require(receipt["verification_wall_ns"] >= sum(
        [mutation["wall_ns"]] + [mode["wall_ns"] for label in ("primary_modes", "oracle_modes")
                                  for mode in receipt[label].values()]), "receipt.wall_total")


def summary(files, oracle, mutation):
    def counts(label, values):
        return f"{label} " + " ".join(f"{key}={v}" for key, v in sorted(values.items()))

    print(f"Certificates SHA-256 {sha(files[CERTIFICATE])}")
    print(counts("Mathematics", oracle))
    print(counts("Controls", mutation))
    print(f"PASS {len(files)} files, {len(files) - 1} SHA-256 entries, PYCACHE=0")


def check(root):
    files = inventory(root)
    check_manifest(files)
    static_checks(files)
    raw = files[CERTIFICATE]
    strict_json(raw, "certificate")
    oracle, _ = oracle_parity(root)
    receipt = strict_json(files[RECEIPT], "receipt", pretty=True)
    check_receipt(receipt, raw, oracle, files)
    replay, _ = run(root, PRIMARY, flags_for_mode())
    require(replay == raw, "certificate.replay")
    mutation, _ = run(root, MUTATION, flags_for_mode(), timeout=600)
    counts = strict_json(mutation, "mutation")
    require(counts == receipt["mutation_counts"], "receipt.mutation")
    require(inventory(root) == files, "inventory.changed_during_check")
    summary(files, oracle, counts)


def temp_parent(root):
    value = next((os.environ[k] for k in ("TMPDIR", "TEMP", "TMP") if os.environ.get(k)), "/tmp")
    parent = checked_path(value)
    require(parent.is_dir() and not parent.is_relative_to(root), "path.temp_inside")
    return parent


def install(root, stage, original):
    require(inventory(root, sealing=True) == original, "inventory.changed_during_seal")
    for name in (CERTIFICATE, RECEIPT, MANIFEST):
        destination = root.joinpath(name)
        destination.write_bytes(stage.joinpath(name).read_bytes())
    require(inventory(root) == inventory(stage), "inventory.install_mismatch")


def seal(root):
    started = monotonic_ns()
    original = inventory(root, sealing=True)
    static_checks(original)
    with tempfile.TemporaryDirectory(prefix="eq-seal-", dir=temp_parent(root)) as folder:
        stage = Path(folder)
        for name in SOURCES:
            stage.joinpath(name).write_bytes(original[name])
        cert, normal = run(stage, PRIMARY)
        optimized_cert, optimized = run(stage, PRIMARY, ("-O",))
        require(cert == optimized_cert, "parity.primary")
        strict_json(cert, "certificate")
        stage.joinpath(CERTIFICATE).write_bytes(cert)
        oracle, oracle_modes = oracle_parity(stage)
        receipt = {
            "certificate_sha256": sha(cert), "oracle_counts": oracle, "oracle_modes": oracle_modes,
            "primary_modes": {"standard": normal, "optimized": optimized},
            "sealed_file_count": len(list(stage.iterdir())) + 2,
        }
        stage.joinpath(RECEIPT).write_bytes(json_bytes(receipt, pretty=True))
        files = {p.name: p.read_bytes() for p in stage.iterdir()}
        stage.joinpath(MANIFEST).write_bytes(manifest_bytes(files))
        mutation, duration = run(stage, MUTATION, timeout=600)
        counts = strict_json(mutation, "mutation")
        receipt.update({"mutation_counts": counts, "mutation_run": duration,
                        "manifest_entries": len(files), "verification_wall_ns": monotonic_ns() - started})
        files[RECEIPT] = json_bytes(receipt, pretty=True)
        stage.joinpath(RECEIPT).write_bytes(files[RECEIPT])
        stage.joinpath(MANIFEST).write_bytes(manifest_bytes(files))
        files = inventory(stage)
        check_manifest(files)
        check_receipt(receipt, cert, oracle, files)
        install(root, stage, original)
    summary(files, oracle, counts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=Path(__file__).parent)
    operation = parser.add_mutually_exclusive_group(required=True)
    operation.add_argument("--check", action="store_true")
    operation.add_argument("--seal", action="store_true")
    args = parser.parse_args()
    try:
        root = checked_root(args.root)
        (check if args.check else seal)(root)
    except (KeyError, ValueError, OSError, TypeError, SyntaxError) as error:
        parser.exit(1, f"bundle: {error}\n")


if __name__ == "__main__":
    main()
