"""Verify the file inventory, exact arithmetic, and live mutation evidence."""

import argparse
import ast
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import stat
import subprocess
import sys
import tempfile


SOURCES = ("verify_glennie_slot.py", "independent_oracle.py", "mutate_glennie_slot.py", "verify_bundle.py")
INPUTS = ("README.md", "MANUSCRIPT.md", "CERTIFICATES.json", *SOURCES)
RECEIPT = "BUNDLE_RECEIPT.json"
MANIFEST = "SHA256SUMS.txt"
SEALED = tuple(sorted((*INPUTS, RECEIPT)))
FILES = frozenset((*SEALED, MANIFEST))
EXACT_MATH = {"isqrt", "gcd", "lcm", "comb", "perm", "factorial"}
MEMBERS = {
    "argparse": {"ArgumentParser", "SUPPRESS"},
    "ast": {"Assert", "AsyncFunctionDef", "Attribute", "BinOp", "Call", "ClassDef",
            "Constant", "Div", "FunctionDef", "Import", "ImportFrom", "Name", "Pow",
            "arg", "parse", "walk"},
    "collections": {"defaultdict"},
    "concurrent.futures": {"ThreadPoolExecutor"},
    "fractions": {"Fraction"},
    "hashlib": {"sha256"},
    "itertools": {"combinations_with_replacement", "product"},
    "json": {"dumps", "loads"},
    "math": EXACT_MATH,
    "os": {"W_OK", "access", "chmod", "environ", "fspath", "getcwd", "lstat", "path",
           "replace", "scandir", "sep"},
    "pathlib": {"Path"},
    "re": {"fullmatch"},
    "stat": {"S_ISDIR", "S_ISREG"},
    "subprocess": {"TimeoutExpired", "run"},
    "sys": {"executable", "exit", "flags", "stderr", "stdout"},
    "tempfile": {"TemporaryDirectory"},
}
MODULES = set(MEMBERS)
FORBIDDEN_NAMES = {"float", "complex", "Float", "eval", "exec", "getattr", "setattr",
                   "delattr", "hasattr", "__import__", "importlib", "builtins",
                   "__builtins__", "numpy", "scipy", "sympy", "decimal", "Decimal",
                   "statistics", "compile", "globals", "locals", "vars", "__dict__",
                   "__getattribute__", "__getattr__", "__subclasses__", "__code__",
                   "__globals__", "__class__", "__mro__", "__loader__", "__spec__",
                   "modules", "literal_eval", "load_module", "run_module", "run_path",
                   "round", "pow"}
FORBIDDEN_ATTRS = FORBIDDEN_NAMES | {"__float__", "__complex__", "__truediv__",
                                     "__rtruediv__", "__div__", "__rdiv__", "__pow__",
                                     "__rpow__", "float_info", "from_float", "fromhex",
                                     "__reduce__", "__reduce_ex__"}
TEMP_VARIABLES = ("TMPDIR", "TEMP", "TMP")
TEMP_FALLBACKS = ("/tmp", "/var/tmp", "/usr/tmp")
COUNT_KEYS = ("variables", "q_monomials", "g8_terms", "r_terms", "g8_trace_terms",
              "albert_basis", "octonion_basis", "jordan_polarizations", "moufang_identities",
              "bound", "square_groups", "slice_corrections", "saturation_witnesses",
              "rational_slice_witnesses", "oracle_grid_points")


class GuardFailure(Exception):
    pass


class EngineFailure(Exception):
    pass


def require(condition, explanation):
    if not condition:
        raise GuardFailure(explanation)


def require_engine(condition, explanation):
    if not condition:
        raise EngineFailure(explanation)


def exact_json_token(token):
    raise ValueError(f"non-exact JSON number: {token}")


def walk_root(argument):
    # Preserve the original order of components, including any component before '..'.
    raw = os.path.join(os.getcwd(), os.fspath(argument))
    cursor = os.sep
    for component in raw.split(os.sep):
        if component:
            cursor = os.path.join(cursor, component)
        require(stat.S_ISDIR(os.lstat(cursor).st_mode), "root contains a symlink or non-directory")
    return raw


def check_temp_path(root, label, raw):
    # Pure path validation: no probe file is ever created.
    lexical = Path(os.path.abspath(raw))
    require(not lexical.is_relative_to(root), f"{label} is inside the root")
    require(not Path(raw).resolve().is_relative_to(root), f"{label} is inside the root")
    cursor = os.sep
    for component in raw.split(os.sep):
        if not component:
            continue
        cursor = os.path.join(cursor, component)
        try:
            mode = os.lstat(cursor).st_mode
        except FileNotFoundError:
            break
        require(stat.S_ISDIR(mode), f"{label} contains a symlink or non-directory")


def usable_directory(raw):
    try:
        mode = os.lstat(raw).st_mode
    except FileNotFoundError:
        return False
    return stat.S_ISDIR(mode) and os.access(raw, os.W_OK)


def temporary_guard(raw_root):
    root = Path(raw_root).resolve(strict=True)
    configured = []
    for variable in TEMP_VARIABLES:
        value = os.environ.get(variable)
        if value:
            raw = os.path.join(os.getcwd(), value)
            check_temp_path(root, variable, raw)
            configured.append(raw)
    if any(usable_directory(raw) for raw in configured):
        return
    for fallback in TEMP_FALLBACKS:
        check_temp_path(root, fallback, fallback)
        if usable_directory(fallback):
            return
    check_temp_path(root, "working directory", os.getcwd())


def inventory(raw_root, allow_unsealed):
    expected = set(INPUTS) if allow_unsealed else FILES
    names = {entry.name for entry in os.scandir(raw_root)}
    require(expected <= names <= FILES, "bundle file inventory differs")
    # The parent chain has already been checked on the unresolved spelling of the root.
    for name in sorted(names):
        path = os.path.join(raw_root, name)
        require(stat.S_ISREG(os.lstat(path).st_mode), f"bundle file is not regular: {name}")
    payloads = {}
    for name in sorted(names):
        with open(os.path.join(raw_root, name), "rb") as stream:
            payloads[name] = stream.read()
    return payloads


def call_target(node, module_aliases, from_imports):
    func = node.func
    if isinstance(func, ast.Name):
        return from_imports.get(func.id)
    if isinstance(func, ast.Attribute):
        root = func.value
        while isinstance(root, ast.Attribute):
            root = root.value
        if isinstance(root, ast.Name) and root.id in module_aliases:
            return module_aliases[root.id], func.attr
    return None


def exact_source(contents, name):
    try:
        tree = ast.parse(contents, filename=name)
    except (SyntaxError, ValueError) as error:
        raise GuardFailure(f"AST syntax in {name}") from error
    nodes = tuple(ast.walk(tree))
    module_aliases = {}
    from_imports = {}
    for node in nodes:
        if isinstance(node, ast.Import):
            for alias in node.names:
                require(alias.name in MODULES and (alias.asname or "") not in FORBIDDEN_NAMES,
                        f"AST import in {name}")
                module_aliases[alias.asname or alias.name] = alias.name
        elif isinstance(node, ast.ImportFrom):
            require(node.level == 0 and node.module in MODULES, f"AST import in {name}")
            for alias in node.names:
                require(alias.name != "*" and alias.name in MEMBERS[node.module]
                        and alias.name not in FORBIDDEN_NAMES
                        and (alias.asname or "") not in FORBIDDEN_NAMES,
                        f"AST import member in {name}")
                from_imports[alias.asname or alias.name] = (node.module, alias.name)

    receivers = set()
    for node in nodes:
        if isinstance(node, ast.Attribute):
            require(node.attr not in FORBIDDEN_ATTRS, f"AST attribute in {name}")
            root = node.value
            chain = [node.attr]
            while isinstance(root, ast.Attribute):
                chain.append(root.attr)
                root = root.value
            if isinstance(root, ast.Name) and root.id in module_aliases:
                require(chain[-1] in MEMBERS[module_aliases[root.id]],
                        f"AST module member in {name}")
                receivers.add(id(root))

    for node in nodes:
        if isinstance(node, ast.Constant):
            require(type(node.value) in {int, str, bytes, bool, type(None)},
                    f"AST literal in {name}")
        elif isinstance(node, ast.Name):
            require(node.id not in FORBIDDEN_NAMES, f"AST name in {name}")
            if node.id in module_aliases:
                require(id(node) in receivers, f"AST module reference in {name}")
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef, ast.arg)):
            identifier = node.arg if isinstance(node, ast.arg) else node.name
            require(identifier not in FORBIDDEN_NAMES, f"AST binding in {name}")
        elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            require(isinstance(node.right, ast.Constant) and type(node.right.value) is int
                    and node.right.value >= 0, f"AST exponent in {name}")
        elif isinstance(node, ast.Call):
            target = call_target(node, module_aliases, from_imports)
            if target is not None and target[0] == "json" and target[1] in {"load", "loads"}:
                hooks = {keyword.arg for keyword in node.keywords}
                require({"parse_float", "parse_constant"} <= hooks, f"AST JSON hook in {name}")
        elif isinstance(node, ast.Assert):
            raise GuardFailure(f"AST optimization-sensitive assertion in {name}")
        elif isinstance(node, ast.Div):
            raise GuardFailure(f"AST true division in {name}")


def manifest_for(payloads):
    return b"".join(f"{sha256(payloads[name]).hexdigest()}  {name}\n".encode("ascii") for name in SEALED)


def check_manifest(payloads, skip_hashes):
    if MANIFEST not in payloads:
        return
    raw = payloads[MANIFEST]
    pattern = rb"[0-9a-f]{64}  ([A-Za-z0-9_.]+)\n"
    lines = raw.splitlines(keepends=True)
    require(len(lines) == 8, "manifest format or entry count")
    matches = [re.fullmatch(pattern, line) for line in lines]
    require(all(matches), "manifest format or entry count")
    names = tuple(match[1].decode("ascii") for match in matches)
    require(names == SEALED, "manifest filenames, order or coverage")
    if not skip_hashes:
        require(raw == manifest_for(payloads), "manifest digest mismatch")


def guarded_payloads(argument, allow_unsealed, skip_hashes):
    raw = walk_root(argument)
    payloads = inventory(raw, allow_unsealed)
    temporary_guard(raw)
    check_manifest(payloads, skip_hashes)
    for name in SOURCES:
        exact_source(payloads[name], name)
    return Path(raw).resolve(strict=True), payloads


def child(root, name, *options):
    flags = ["-I", "-B", "-W", "error", *(["-O"] * sys.flags.optimize)]
    command = [sys.executable, *flags, str(root.joinpath(name)), "--root", str(root),
               "--guard-skip", *options]
    try:
        result = subprocess.run(command, capture_output=True, timeout=300, check=False)
    except subprocess.TimeoutExpired as error:
        raise EngineFailure(f"{name} timed out") from error
    except OSError as error:
        raise EngineFailure(f"{name} failed to start: {error}") from error
    if result.returncode or result.stderr:
        detail = result.stderr.decode("utf-8", errors="replace").strip()
        raise EngineFailure(f"{name} exited {result.returncode}: {detail}")
    return result.stdout


def engine_counts(raw, pass_line, name):
    lines = raw.split(b"\n")
    require_engine(len(lines) == 3 and lines[0] == pass_line and lines[2] == b"",
                   f"unexpected {name} output")
    try:
        counts = json.loads(lines[1], parse_float=exact_json_token,
                            parse_constant=exact_json_token)
    except ValueError as error:
        raise EngineFailure(f"{name} count line is not exact JSON") from error
    require_engine(isinstance(counts, dict), f"unexpected {name} counts")
    return counts


def run_checks(root, writing):
    options = ["--unsealed"] if writing else []
    primary_counts = engine_counts(child(root, SOURCES[0], *options),
                                   b"PASS sparse Hermitian matrices", SOURCES[0])
    oracle_counts = engine_counts(child(root, SOURCES[1], *options),
                                  b"PASS cyclic Albert coordinates", SOURCES[1])
    for key in sorted(set(primary_counts) & set(oracle_counts)):
        require_engine(primary_counts[key] == oracle_counts[key],
                       f"engine count disagreement: {key}")
    counts = {**primary_counts, **oracle_counts}
    for key in COUNT_KEYS:
        require_engine(key in counts, f"missing engine count: {key}")
    try:
        trials = json.loads(child(root, SOURCES[2], *options),
                            parse_float=exact_json_token, parse_constant=exact_json_token)
    except ValueError as error:
        raise EngineFailure("mutation suite output is not exact JSON") from error
    require_engine(trials["semantic_pairs"] >= 21
                   and trials["semantic_mutants"] == 2 * trials["semantic_pairs"]
                   and trials["semantic_kills"] == trials["semantic_mutants"]
                   and trials["survivors"] == 0, "semantic mutation coverage")
    require_engine(trials["certificate_cases"] >= 12
                   and trials["certificate_rejections"] == 2 * trials["certificate_cases"],
                   "certificate coverage")
    require_engine(trials["crash_controls"] >= 24 and trials["crash_as_kill"] == 0
                   and trials["certificate_stage_crashes"] == trials["crash_controls"] // 2
                   and trials["crash_detector_probes"] >= 1, "crash classification")
    require_engine(trials["guard_cases"] >= 26
                   and trials["guard_rejections"] == 4 * trials["guard_cases"],
                   "entrypoint guard coverage")
    return trials, counts


def check_inputs(root, payloads, writing):
    if FILES <= payloads.keys():
        return run_checks(root, writing)
    # On a first write, give the child entrypoints a complete temporary inventory.
    staged = {**payloads, RECEIPT: b"{}\n"}
    staged[MANIFEST] = manifest_for(staged)
    with tempfile.TemporaryDirectory(prefix="glennie-bootstrap-") as directory:
        copy = Path(directory)
        for name, data in staged.items():
            copy.joinpath(name).write_bytes(data)
        return run_checks(copy, False)


def stdout_bytes(trials, counts):
    return (
        f"PASS Albert algebra | {counts['variables']} variables | {counts['q_monomials']} trace monomials | {counts['bound']} sharp\n"
        f"PASS 2 exact engines | {counts['saturation_witnesses']} saturation witnesses | {counts['rational_slice_witnesses']} rational slice witnesses\n"
        f"PASS {trials['semantic_kills']}/{trials['semantic_mutants']} semantic mutants"
        f" | {trials['certificate_rejections']} certificate rejections"
        f" | {trials['crash_controls']} crash controls | crash_as_kill={trials['crash_as_kill']}\n"
        f"PASS {trials['guard_rejections']} guard rejections | 8 SHA-256 entries\n"
    ).encode("ascii")


def make_receipt(trials, counts, stdout):
    return {"schema": 1, "files": sorted(FILES), "manifest_entries": len(SEALED),
            "arithmetic": "exact integers and rationals",
            "engines": ["sparse Hermitian matrices", "cyclic Albert coordinates"],
            "algebra": {"octonion_basis": counts["octonion_basis"],
                        "albert_basis": counts["albert_basis"],
                        "jordan_polarizations": counts["jordan_polarizations"],
                        "moufang_identities": counts["moufang_identities"]},
            "mixing_slot": {"variables": counts["variables"],
                            "Q_monomials": counts["q_monomials"],
                            "G8_monomials": counts["g8_terms"],
                            "R_monomials": counts["r_terms"],
                            "G8_trace": str(counts["g8_trace_terms"]),
                            "Q": "Tr(R) = Tr(C Jordan G8)/6",
                            "bound": counts["bound"],
                            "square_groups": counts["square_groups"],
                            "saturation_witnesses": counts["saturation_witnesses"],
                            "rational_slice_witnesses": counts["rational_slice_witnesses"],
                            "oracle_grid_points": counts["oracle_grid_points"]},
            "stdout_sha256": sha256(stdout).hexdigest(), "trials": trials}


def save(root, artifacts):
    # Each file is staged on the destination filesystem before replacement.
    with tempfile.TemporaryDirectory(prefix=".write-", dir=root) as directory:
        stage = Path(directory)
        for name, contents in artifacts.items():
            (stage.joinpath(name)).write_bytes(contents)
        for name in artifacts:
            os.replace(stage.joinpath(name), root.joinpath(name))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--guard-only", action="store_true", help=argparse.SUPPRESS)
    cli.add_argument("--unsealed", action="store_true", help=argparse.SUPPRESS)
    cli.add_argument("--root", default=Path(__file__).parent)
    opts = cli.parse_args()
    if opts.unsealed and not opts.guard_only:
        cli.error("--unsealed requires --guard-only")
    if not (opts.check or opts.write or opts.guard_only):
        opts.check = True
    try:
        root, payloads = guarded_payloads(opts.root, opts.write, opts.write or opts.unsealed)
        if opts.guard_only:
            return 0
        trials, counts = check_inputs(root, payloads, opts.write)
        output = stdout_bytes(trials, counts)
        receipt = (json.dumps(make_receipt(trials, counts, output), sort_keys=True, indent=2) + "\n").encode("ascii")
        final = {**payloads, RECEIPT: receipt}
        final[MANIFEST] = manifest_for(final)
        require(inventory(str(root), opts.write) == payloads, "bundle changed during verification")
        if opts.write:
            save(root, {RECEIPT: receipt, MANIFEST: final[MANIFEST]})
        else:
            require(payloads[RECEIPT] == receipt, "receipt differs from live results")
        require(inventory(str(root), False) == final, "seal differs from verified payloads")
    except GuardFailure as error:
        print(f"GUARD REJECT {error}", file=sys.stderr)
        return 4
    except EngineFailure as error:
        print(f"ENGINE REJECT {error}", file=sys.stderr)
        return 5
    except (OSError, ValueError, TypeError, RuntimeError, KeyError) as error:
        print(f"GUARD REJECT {error}", file=sys.stderr)
        return 4
    sys.stdout.buffer.write(output)
    return 0


if __name__ == "__main__":
    sys.exit(main())
