"""Replay the study, validate its contents, and write its seal."""

import argparse
import ast
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
import re
import shutil
import signal
import stat
import subprocess
import sys
import tempfile
import time

ENGINES = ("verify_pv_kk_audit.py", "independent_oracle.py")
SUITE = "mutate_pv_kk_audit.py"
BUNDLE = "verify_bundle.py"
CERTIFICATE = "CERTIFICATES.json"
RECEIPT = "BUNDLE_RECEIPT.json"
MANIFEST = "SHA256SUMS.txt"
PY_FILES = (*ENGINES, SUITE, BUNDLE)
BASE_FILES = tuple(sorted((*PY_FILES, "README.md", "MANUSCRIPT.md", CERTIFICATE)))
HASHED_FILES = tuple(sorted((*BASE_FILES, RECEIPT)))
ALL_FILES = (*HASHED_FILES, MANIFEST)
CHILD_SECONDS = 120
OUTER_SECONDS = 600
SECOND_NS = 1_000_000_000


class GuardReject(Exception):
    pass


class RunFailure(Exception):
    pass


class Deadline(Exception):
    pass


class ChildRejection(Exception):
    pass


def reject_float(token):
    raise GuardReject("JSON requires integer tokens")


def dump_json(data):
    return (json.dumps(data, sort_keys=True, ensure_ascii=True, separators=(",", ":")) + "\n").encode("ascii")


def read_json(data):
    try:
        decoded = data.decode("utf-8", errors="strict")
        parsed = json.loads(decoded, parse_float=reject_float, parse_constant=reject_float)
    except (UnicodeError, json.JSONDecodeError) as error:
        raise GuardReject("invalid UTF-8 JSON") from error
    if data != dump_json(parsed):
        raise GuardReject("noncanonical JSON")
    return parsed


def examine_root(path, sealing):
    raw = os.path.join(os.getcwd(), path)
    directory = os.sep
    for bit in raw.split(os.sep):
        if bit:
            directory = os.path.join(directory, bit)
            if not stat.S_ISDIR(os.lstat(directory).st_mode):
                raise GuardReject("non-directory in unresolved root path")
    root = os.path.normpath(directory)
    for name in ALL_FILES:
        try:
            mode = os.lstat(os.path.join(root, name)).st_mode
        except FileNotFoundError:
            if sealing and name in (RECEIPT, MANIFEST):
                continue
            raise
        if not stat.S_ISREG(mode):
            raise GuardReject("bundle file is not an unresolved regular file")
    actual = set(os.listdir(root))
    if actual - set(ALL_FILES) or set(BASE_FILES) - actual:
        raise GuardReject("unexpected bundle member")
    return root


def outside_temporary_path(root):
    choices = []
    for key in ("TMPDIR", "TEMP", "TMP"):
        value = os.environ.get(key)
        if value:
            choices.append(value)
    if not choices:
        choices.append(os.path.join(os.sep, "tmp"))
    for value in choices:
        for path in (os.path.abspath(value), os.path.realpath(value)):
            if os.path.commonpath((root, path)) == root:
                raise GuardReject("temporary path lies inside the bundle")
    return os.path.realpath(choices[0])


def read_member(root, name):
    descriptor = os.open(os.path.join(root, name), os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    with os.fdopen(descriptor, "rb") as handle:
        if not stat.S_ISREG(os.fstat(handle.fileno()).st_mode):
            raise GuardReject("irregular bundle member on open")
        return handle.read()


def check_hygiene(data):
    decoded = data.decode("utf-8", errors="strict")
    if any((ord(ch) < 32 and ch != "\n") or 127 <= ord(ch) <= 159 for ch in decoded):
        raise GuardReject("control characters in bundle text")
    if decoded.startswith(chr(65279)):
        raise GuardReject("text starts with a byte order mark")
    host_path = r"(?i)(?:/(?:home|users)/|[a-z]:[\\/]users[\\/])[^\s/\\]+"
    if re.search(host_path, decoded):
        raise GuardReject("absolute user-home path in bundle")


# The subset covers the four entrypoints. In particular, module names are
# usable only in the qualified attribute forms listed below.
MODULE_ATTRIBUTES = {
    "argparse": {"ArgumentParser"},
    "ast": {"parse", "walk", "iter_child_nodes", "arg", "Assert",
            "Attribute", "AugAssign", "BinOp", "Call", "ClassDef",
            "Constant", "ExceptHandler", "FunctionDef", "AsyncFunctionDef",
            "Import", "ImportFrom", "Name", "Load", "Raise", "Starred", "Match",
            "Global", "Nonlocal"},
    "hashlib": {"sha256"},
    "json": {"loads", "dumps", "JSONDecodeError"},
    "os": {"sep", "environ", "environ.get", "path.abspath", "path.commonpath", "path.isabs", "path.join",
           "path.normpath", "path.realpath", "getcwd", "lstat", "listdir", "killpg", "kill",
           "open", "fdopen", "fstat", "O_NOFOLLOW", "O_NONBLOCK", "O_RDONLY", "O_WRONLY",
           "O_CREAT", "O_TRUNC", "symlink", "rename", "unlink", "mkdir", "mkfifo"},
    "re": {"fullmatch", "search"},
    "shutil": {"copyfile"},
    "signal": {"signal", "SIGTERM", "SIGKILL", "pthread_sigmask", "SIG_BLOCK", "SIG_UNBLOCK"},
    "stat": {"S_ISDIR", "S_ISREG"},
    "subprocess": {"Popen", "PIPE", "TimeoutExpired"},
    "sys": {"executable", "exit", "flags.optimize", "stdout.buffer.write", "stderr",
            "version_info", "platform"},
    "tempfile": {"TemporaryDirectory"},
    "time": {"monotonic_ns", "sleep"},
}
METHODS = {
    "join", "append", "extend", "items", "values", "keys", "get", "update", "read", "write", "decode", "encode",
    "startswith", "endswith", "split", "splitlines", "strip", "rstrip", "replace", "add", "count",
    "intersection", "bit_count", "bit_length", "hexdigest", "fileno", "st_mode", "st_mtime_ns",
    "numerator", "denominator", "add_argument", "add_mutually_exclusive_group", "parse_args",
    "error", "root", "probe", "math_only", "emit_certificate", "seal", "check", "descendant_dir", "pid", "communicate",
    "returncode", "submit", "result", "__name__", "name", "id", "ctx", "names", "module", "level", "value",
    "attr", "arg", "asname", "func", "args", "keywords", "body", "exc", "decorator_list", "op",
    "lineno", "group",
}
FORBIDDEN_NAMES = {
    "p" "ow", "truediv", "float", "complex", "round", "Decimal", "decimal", "math", "cmath",
    "eval", "exec", "getattr", "setattr", "delattr", "__import__", "__builtins__", "builtins",
    "globals", "locals", "vars", "dir", "compile", "breakpoint", "operator", "object",
    "staticmethod", "classmethod", "property", "memoryview", "help",
}
FROM_IMPORTS = {"fractions": "Fraction", "functools": "cache", "concurrent.futures": "ThreadPoolExecutor"}
PROTECTED = set(MODULE_ATTRIBUTES) | set(FROM_IMPORTS.values()) | {"reject_float"}


def attribute_chain(node):
    parts = []
    while isinstance(node, ast.Attribute):
        parts.append(node.attr)
        node = node.value
    if isinstance(node, ast.Name):
        return node.id, ".".join(reversed(parts))
    return None, ""


def direct_json_call(node, parent):
    if not isinstance(parent, ast.Call) or parent.func is not node:
        raise GuardReject("JSON parser must be called directly")
    named = {part.arg: part.value for part in parent.keywords}
    if len(parent.args) != 1 or isinstance(parent.args[0], ast.Starred) or set(named) != {"parse_float", "parse_constant"}:
        raise GuardReject("JSON parser requires explicit rejection callbacks")
    if len(parent.keywords) != len(named):
        raise GuardReject("duplicate JSON parser keyword")
    for callback in named.values():
        if not isinstance(callback, ast.Name) or callback.id != "reject_float":
            raise GuardReject("JSON parser callback must be reject_float")


def scanner(source):
    try:
        tree = ast.parse(source)
    except (SyntaxError, ValueError) as error:
        raise GuardReject("invalid source syntax") from error
    parents = {child: node for node in ast.walk(tree) for child in ast.iter_child_nodes(node)}
    for node in ast.walk(tree):
        parent = parents.get(node)
        if isinstance(node, ast.Import):
            if parent is not tree or any(item.asname or item.name not in MODULE_ATTRIBUTES for item in node.names):
                raise GuardReject("module import outside the exact subset")
        if isinstance(node, ast.ImportFrom):
            if parent is not tree or node.level or len(node.names) != 1:
                raise GuardReject("from-import outside the exact subset")
            item = node.names[0]
            if item.asname or FROM_IMPORTS.get(node.module) != item.name:
                raise GuardReject("from-import outside the exact subset")
        if isinstance(node, (ast.Assert, ast.Match, ast.Global, ast.Nonlocal)):
            # The mutation supervisor keeps one handle for its signal handler.
            if not isinstance(node, ast.Global) or node.names != ["active_child"]:
                raise GuardReject("unsupported control or binding syntax")
        if isinstance(node, ast.Constant) and type(node.value) not in (int, bool, str, bytes, type(None)):
            raise GuardReject("inexact literal")
        if isinstance(node, (ast.BinOp, ast.AugAssign)) and type(node.op).__name__ in ("P" "ow", "Div"):
            raise GuardReject("unsupported arithmetic operator")
        if isinstance(node, ast.Name):
            if node.id in FORBIDDEN_NAMES or (node.id.startswith("__") and node.id != "__name__"):
                raise GuardReject("unsupported dynamic or inexact name")
            if node.id in PROTECTED and not isinstance(node.ctx, ast.Load):
                raise GuardReject("protected name rebound")
            if node.id in MODULE_ATTRIBUTES and (not isinstance(parent, ast.Attribute) or parent.value is not node):
                raise GuardReject("module value escapes qualified use")
        if isinstance(node, (ast.arg, ast.ExceptHandler)):
            name = node.arg if isinstance(node, ast.arg) else node.name
            if name in PROTECTED or name in FORBIDDEN_NAMES:
                raise GuardReject("protected argument or exception binding")
        if isinstance(node, (ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)):
            if node.name in FORBIDDEN_NAMES or (node.name in PROTECTED and node.name != "reject_float"):
                raise GuardReject("protected definition")
            if node.name == "reject_float":
                statement = node.body[0] if len(node.body) == 1 else None
                raised = statement.exc if isinstance(statement, ast.Raise) else None
                if (parent is not tree or not isinstance(node, ast.FunctionDef) or node.decorator_list
                        or not isinstance(raised, ast.Call) or not isinstance(raised.func, ast.Name)
                        or raised.func.id not in ("GuardReject", "Refuse", "CertReject", "CertificateFailure", "ValueError")
                        or len(raised.args) != 1 or raised.keywords
                        or not isinstance(raised.args[0], ast.Constant) or not isinstance(raised.args[0].value, str)):
                    raise GuardReject("JSON rejection callback must raise directly")
        if isinstance(node, ast.Attribute):
            base, chain = attribute_chain(node)
            if base in MODULE_ATTRIBUTES:
                allowed = MODULE_ATTRIBUTES[base]
                prefix = isinstance(parent, ast.Attribute) and parent.value is node
                if chain not in allowed and not (prefix and any(path.startswith(chain + ".") for path in allowed)):
                    raise GuardReject("module attribute outside the exact subset")
                if base == "json" and chain == "loads":
                    direct_json_call(node, parent)
            elif node.attr not in METHODS:
                raise GuardReject("attribute outside the exact subset")
            if not isinstance(node.ctx, ast.Load):
                raise GuardReject("attribute rebinding is outside the exact subset")
        if isinstance(node, ast.Call):
            base, chain = attribute_chain(node.func)
            if base == "os" and chain in ("lstat", "fstat"):
                if not isinstance(parent, ast.Attribute) or parent.attr not in ("st_mode", "st_mtime_ns"):
                    raise GuardReject("file status requires a named integer field")
            if base == "subprocess" and chain == "Popen":
                if any(part.arg in (None, "shell", "executable") for part in node.keywords):
                    raise GuardReject("unapproved subprocess dispatch")
        if isinstance(node, ast.Constant) and node.value in ("-" + "c", "-" + "m"):
            raise GuardReject("unapproved interpreter dispatch flag")
    for node in ast.walk(tree):
        if isinstance(node, ast.Name) and node.id == "reject_float":
            callbacks = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "reject_float"]
            if len(callbacks) != 1:
                raise GuardReject("JSON requires one local rejection callback")
            break


def scanner_controls():
    without_callback = "import json\n"
    with_callback = without_callback + "def reject_float(value):\n    raise ValueError('token')\n"
    positive = with_callback + "json.loads('1', parse_float=reject_float, parse_constant=reject_float)"
    scanner(positive)
    negatives = {
        "power operator": "2 " + "*" + "* 3",
        "augmented power": "x *= 2\nx " + "*" + "*= 2",
        "builtin exponent": "p" + "ow(2,3)",
        "true division": "1 / 2",
        "augmented division": "x = 2\nx /= 2",
        "division helper": "truediv(1,2)",
        "dunder division": "x.__truediv__(2)",
        "real literal": "x = 1e0",
        "imaginary literal": "x = 1j",
        "fraction module import": "import fractions",
        "fraction import alias": "from fractions import Fraction as Q",
        "fraction alternative entrypoint": "from fractions import Fraction\nFraction.from_float(1)",
        "module alias": "import json as j",
        "star import": "from json import *",
        "operator import": "from operator import truediv",
        "bare module value": "import json\nj = json",
        "qualified re-export": "import json\njson.decoder.JSONDecoder()",
        "chained module re-export": "import argparse\nargparse._os.stat('x').st_mtime",
        "process module re-export": "import subprocess\nsubprocess.time.monotonic()",
        "shell access": "import os\nos.system('true')",
        "timestamp accessor": "import os\nos.lstat('x').st_mtime",
        "access time accessor": "status.st_atime",
        "change time accessor": "status.st_ctime",
        "timestamp index": "import os\nos.lstat('x')[8]",
        "file status export": "import os\ns = os.fstat(0)",
        "interpreter code flag": "command = ['-c', text]",
        "interpreter module flag": "command = ['-m', name]",
        "subprocess shell": "import subprocess\nsubprocess.Popen(command,shell=True)",
        "timer accessor": "import time\ntime.monotonic()",
        "JSON missing callback": without_callback + "json.loads('1')",
        "JSON wrong callback": with_callback + "json.loads('1',parse_float=int,parse_constant=reject_float)",
        "JSON missing constant callback": with_callback + "json.loads('1',parse_float=reject_float)",
        "JSON wrong constant callback": with_callback + "json.loads('1',parse_float=reject_float,parse_constant=int)",
        "JSON callback alias": with_callback + "alias = reject_float\njson.loads('1',parse_float=alias,parse_constant=alias)",
        "JSON module shadow": with_callback + "json = x",
        "JSON module parameter shadow": with_callback + "def f(json):\n    return json",
        "JSON parser alias": with_callback + "loader = json.loads",
        "JSON parser rebind": with_callback + "json.loads = f",
        "JSON from import": "from json import loads",
        "JSON direct decoder": without_callback + "json.JSONDecoder()",
        "JSON file parser": without_callback + "json.load(stream)",
        "JSON callback rebound": with_callback + "reject_float = int",
        "JSON callback absent": without_callback + "json.loads('1',parse_float=reject_float,parse_constant=reject_float)",
        "JSON callback nested": without_callback + "def f():\n    def reject_float(token):\n        raise ValueError(token)",
        "JSON callback redeclared": positive + "\ndef reject_float(token):\n    raise ValueError('token')",
        "JSON callback returns": without_callback + "def reject_float(value):\n    return int(value)",
        "JSON callback bare raise": without_callback + "def reject_float(value):\n    raise",
        "JSON callback exception alias": without_callback + "def reject_float(value):\n    raise other('token')",
        "JSON callback async": without_callback + "async def reject_float(value):\n    raise ValueError('token')",
        "JSON callback decorated": without_callback + "@decorator\ndef reject_float(value):\n    raise ValueError('token')",
        "JSON expanded keyword": with_callback + "json.loads('1',**opts)",
        "JSON expanded positional": with_callback + "json.loads(*tokens,parse_float=reject_float,parse_constant=reject_float)",
        "JSON duplicate keyword": positive.replace("parse_float=", "parse_float=int, parse_float="),
        "JSON fallback by offset": "json.loads.__call__('1')",
        "assertion": "assert 1",
        "dynamic attribute table": "some_value.__dict__['a']",
        "exception binding shadow": "try:\n    pass\nexcept ValueError as reject_float:\n    pass",
        "class binding shadow": "class json:\n    pass",
        "module delete": "import json\ndel json",
        "arbitrary attribute write": "value.attr = 1",
        "global protected binding": "global reject_float",
        "nonlocal protected binding": "nonlocal reject_float",
        "source syntax": "if :",
        "nested import": "def f():\n    import json",
        "relative import": "from .fractions import Fraction",
        "executor module re-export": "from concurrent.futures import _base",
    }
    for name in ("float", "complex", "round", "Decimal", "eval", "exec", "getattr", "__import__",
                 "globals", "locals", "vars", "setattr", "delattr", "compile", "dir"):
        negatives["dynamic name " + name] = name + "(1)"
    for name in ("math", "cmath", "decimal", "operator", "builtins", "statistics", "_json", "importlib"):
        negatives["inexact or dynamic import " + name] = "import " + name
    expected = {
        'power operator': 'unsupported arithmetic operator',
        'augmented power': 'unsupported arithmetic operator',
        'builtin exponent': 'unsupported dynamic or inexact name',
        'true division': 'unsupported arithmetic operator',
        'augmented division': 'unsupported arithmetic operator',
        'division helper': 'unsupported dynamic or inexact name',
        'dunder division': 'attribute outside the exact subset',
        'real literal': 'inexact literal',
        'imaginary literal': 'inexact literal',
        'fraction module import': 'module import outside the exact subset',
        'fraction import alias': 'from-import outside the exact subset',
        'fraction alternative entrypoint': 'attribute outside the exact subset',
        'module alias': 'module import outside the exact subset',
        'star import': 'from-import outside the exact subset',
        'operator import': 'from-import outside the exact subset',
        'bare module value': 'module value escapes qualified use',
        'qualified re-export': 'module attribute outside the exact subset',
        'chained module re-export': 'attribute outside the exact subset',
        'process module re-export': 'module attribute outside the exact subset',
        'shell access': 'module attribute outside the exact subset',
        'timestamp accessor': 'attribute outside the exact subset',
        'access time accessor': 'attribute outside the exact subset',
        'change time accessor': 'attribute outside the exact subset',
        'timestamp index': 'file status requires a named integer field',
        'file status export': 'file status requires a named integer field',
        'interpreter code flag': 'unapproved interpreter dispatch flag',
        'interpreter module flag': 'unapproved interpreter dispatch flag',
        'subprocess shell': 'unapproved subprocess dispatch',
        'timer accessor': 'module attribute outside the exact subset',
        'JSON missing callback': 'JSON parser requires explicit rejection callbacks',
        'JSON wrong callback': 'JSON parser callback must be reject_float',
        'JSON missing constant callback': 'JSON parser requires explicit rejection callbacks',
        'JSON wrong constant callback': 'JSON parser callback must be reject_float',
        'JSON callback alias': 'JSON parser callback must be reject_float',
        'JSON module shadow': 'protected name rebound',
        'JSON module parameter shadow': 'protected argument or exception binding',
        'JSON parser alias': 'JSON parser must be called directly',
        'JSON parser rebind': 'JSON parser must be called directly',
        'JSON from import': 'from-import outside the exact subset',
        'JSON direct decoder': 'module attribute outside the exact subset',
        'JSON file parser': 'module attribute outside the exact subset',
        'JSON callback rebound': 'protected name rebound',
        'JSON callback absent': 'JSON requires one local rejection callback',
        'JSON callback nested': 'JSON rejection callback must raise directly',
        'JSON callback redeclared': 'JSON requires one local rejection callback',
        'JSON callback returns': 'JSON rejection callback must raise directly',
        'JSON callback bare raise': 'JSON rejection callback must raise directly',
        'JSON callback exception alias': 'JSON rejection callback must raise directly',
        'JSON callback async': 'JSON rejection callback must raise directly',
        'JSON callback decorated': 'JSON rejection callback must raise directly',
        'JSON expanded keyword': 'JSON parser requires explicit rejection callbacks',
        'JSON expanded positional': 'JSON parser requires explicit rejection callbacks',
        'JSON duplicate keyword': 'duplicate JSON parser keyword',
        'JSON fallback by offset': 'module attribute outside the exact subset',
        'assertion': 'unsupported control or binding syntax',
        'dynamic attribute table': 'attribute outside the exact subset',
        'exception binding shadow': 'protected argument or exception binding',
        'class binding shadow': 'protected definition',
        'module delete': 'protected name rebound',
        'arbitrary attribute write': 'attribute rebinding is outside the exact subset',
        'global protected binding': 'unsupported control or binding syntax',
        'nonlocal protected binding': 'unsupported control or binding syntax',
        'source syntax': 'invalid source syntax',
        'nested import': 'module import outside the exact subset',
        'relative import': 'from-import outside the exact subset',
        'executor module re-export': 'from-import outside the exact subset',
        'dynamic name float': 'unsupported dynamic or inexact name',
        'dynamic name complex': 'unsupported dynamic or inexact name',
        'dynamic name round': 'unsupported dynamic or inexact name',
        'dynamic name Decimal': 'unsupported dynamic or inexact name',
        'dynamic name eval': 'unsupported dynamic or inexact name',
        'dynamic name exec': 'unsupported dynamic or inexact name',
        'dynamic name getattr': 'unsupported dynamic or inexact name',
        'dynamic name __import__': 'unsupported dynamic or inexact name',
        'dynamic name globals': 'unsupported dynamic or inexact name',
        'dynamic name locals': 'unsupported dynamic or inexact name',
        'dynamic name vars': 'unsupported dynamic or inexact name',
        'dynamic name setattr': 'unsupported dynamic or inexact name',
        'dynamic name delattr': 'unsupported dynamic or inexact name',
        'dynamic name compile': 'unsupported dynamic or inexact name',
        'dynamic name dir': 'unsupported dynamic or inexact name',
        'inexact or dynamic import math': 'module import outside the exact subset',
        'inexact or dynamic import cmath': 'module import outside the exact subset',
        'inexact or dynamic import decimal': 'module import outside the exact subset',
        'inexact or dynamic import operator': 'module import outside the exact subset',
        'inexact or dynamic import builtins': 'module import outside the exact subset',
        'inexact or dynamic import statistics': 'module import outside the exact subset',
        'inexact or dynamic import _json': 'module import outside the exact subset',
        'inexact or dynamic import importlib': 'module import outside the exact subset',
    }
    if set(expected) != set(negatives):
        raise GuardReject("AST control expectation mismatch")
    passed = 0
    for label, source in negatives.items():
        try:
            scanner(source)
        except GuardReject as error:
            if str(error) != expected[label]:
                raise GuardReject("AST control rejected by the wrong rule: " + label) from error
            passed += 1
        else:
            raise GuardReject("AST control accepted: " + label)
    return passed


def manifest_bytes(files):
    return "".join(hashlib.sha256(files[name]).hexdigest() + "  " + name + "\n" for name in HASHED_FILES).encode("ascii")


def check_manifest(manifest, payloads):
    if not manifest.endswith(b"\n") or b"\r" in manifest:
        raise GuardReject("manifest must use LF line endings")
    lines = manifest.split(b"\n")[:-1]
    if len(lines) != len(HASHED_FILES):
        raise GuardReject("manifest entry count")
    for line, name in zip(lines, HASHED_FILES):
        match = re.fullmatch(b"([0-9a-f]{64})  ([A-Za-z0-9_.]+)", line)
        if match is None or match.group(2) != name.encode("ascii"):
            raise GuardReject("malformed or misordered manifest entry")
        if match.group(1) != hashlib.sha256(payloads[name]).hexdigest().encode("ascii"):
            raise GuardReject("manifest digest mismatch")


def manifest_controls(files):
    good = manifest_bytes(files)
    check_manifest(good, files)
    first = b"1" if good.startswith(b"0") else b"0"
    lines = good.split(b"\n")
    controls = (
        (good.replace(b"\n", b"\r\n"), "manifest must use LF line endings"),
        (first + good[1:], "manifest digest mismatch"),
        (good.replace(b"  ", b" ", 1), "malformed or misordered manifest entry"),
        (b"\n".join(lines[:-2]) + b"\n", "manifest entry count"),
        (b"\n".join([lines[1], lines[0], *lines[2:]]), "malformed or misordered manifest entry"),
        (good + lines[0] + b"\n", "manifest entry count"),
    )
    for bad, expected in controls:
        try:
            check_manifest(bad, files)
        except GuardReject as error:
            if str(error) != expected:
                raise GuardReject("manifest control failed in the wrong check") from error
        else:
            raise GuardReject("a malformed manifest was accepted")
    return len(controls)


def remaining_seconds(deadline):
    left = deadline - time.monotonic_ns()
    if left <= 0:
        raise Deadline("bundle exceeded its deadline")
    return min(CHILD_SECONDS, (left + SECOND_NS - 1) // SECOND_NS)


def signal_group(child, sig):
    try:
        os.killpg(child.pid, sig)
    except ProcessLookupError:
        pass


def invoke(path, root, deadline, *, optimized=False, extra=(), overrides=None):
    flags = ["-O"] if optimized else []
    environment = dict(os.environ)
    if overrides:
        environment.update(overrides)
    environment["PYTHONDONTWRITEBYTECODE"] = "1"
    with subprocess.Popen(
        [sys.executable, "-I", *flags, "-B", "-W", "error", path, "--root", root, *extra],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=environment, start_new_session=True,
    ) as child:
        try:
            out, err = child.communicate(timeout=remaining_seconds(deadline))
        except (subprocess.TimeoutExpired, Deadline) as error:
            signal_group(child, signal.SIGTERM)
            try:
                child.communicate(timeout=1)
            except subprocess.TimeoutExpired:
                pass
            # Always send a final SIGKILL: a descendant that ignores SIGTERM
            # or keeps the pipes open must not survive the group.
            signal_group(child, signal.SIGKILL)
            child.communicate()
            raise Deadline("supervised process exceeded its deadline") from error
        return child.returncode, out, err


def expect_path_failure(command):
    if command != (12, b"GUARD-REJECT path\n", b""):
        raise GuardReject("path control did not return a clean guard rejection")


def path_controls(root, outside, deadline):
    def trial(program, fixture, requested, environment=None):
        options = ("--check",) if program == BUNDLE else ()
        command = invoke(os.path.join(fixture, program), requested, deadline,
                         extra=options, overrides=environment)
        expect_path_failure(command)

    count = 0
    with tempfile.TemporaryDirectory(prefix="exact-guards-", dir=outside) as workspace:
        fixture = os.path.join(workspace, "bundle")
        alias = os.path.join(workspace, "alias")
        os.mkdir(fixture)
        os.symlink(fixture, alias)
        for name in BASE_FILES:
            shutil.copyfile(os.path.join(root, name), os.path.join(fixture, name))
        for name in (RECEIPT, MANIFEST):
            with open(os.path.join(fixture, name), "wb") as placeholder:
                placeholder.write(b"\n")
        contents_before = sorted(os.listdir(fixture))
        initial_directory_time = os.lstat(fixture).st_mtime_ns
        for program in PY_FILES:
            for variable in ("TMPDIR", "TEMP", "TMP"):
                for target in (os.path.join(fixture, "absent"), os.path.join(alias, "absent")):
                    trial(program, fixture, fixture, {variable: target})
                    count += 1
            trial(program, fixture, alias)
            trial(program, fixture, os.path.join(alias, "..", "bundle"))
            count += 2
        if sorted(os.listdir(fixture)) != contents_before or os.lstat(fixture).st_mtime_ns != initial_directory_time:
            raise GuardReject("path control caused a file creation")
        # An extra bundle member and a FIFO member must both be rejected.
        extra = os.path.join(fixture, "extra.txt")
        with open(extra, "wb") as output:
            output.write(b"\n")
        trial(BUNDLE, fixture, fixture)
        count += 1
        os.unlink(extra)
        member = os.path.join(fixture, "README.md")
        displaced = os.path.join(workspace, "displaced_fifo")
        os.rename(member, displaced)
        os.mkfifo(member)
        for program in PY_FILES:
            trial(program, fixture, fixture)
            count += 1
        os.unlink(member)
        os.rename(displaced, member)
        for name in ALL_FILES:
            member = os.path.join(fixture, name)
            displaced = os.path.join(workspace, "displaced")
            os.rename(member, displaced)
            os.symlink(displaced, member)
            for program in PY_FILES:
                trial(program, fixture, fixture)
                count += 1
            os.unlink(member)
            os.rename(displaced, member)
    return count


def run_success(result, description):
    code, output, error = result
    if code == 13:
        raise Deadline(description)
    rejections = {10: b"MATH-REJECT ", 11: b"CERT-REJECT ", 12: b"GUARD-REJECT "}
    if code in rejections and not error and output.startswith(rejections[code]) and output.count(b"\n") == 1:
        raise ChildRejection(code, output.decode("ascii").strip())
    if code or error:
        raise RunFailure(description + " exited " + str(code) + ": " +
                         (output + error).decode("utf-8", errors="replace").strip())
    return output


def live_replay(root, deadline, outside, files):
    performance = {}
    counts = {}
    started = time.monotonic_ns()
    for name in BASE_FILES:
        check_hygiene(files[name])
    for program in PY_FILES:
        scanner(files[program].decode("utf-8"))
    counts["ast_rejections"] = scanner_controls()
    counts["manifest_rejections"] = manifest_controls(files)
    performance["source_manifest_ns"] = time.monotonic_ns() - started

    started = time.monotonic_ns()
    counts["guard_rejections"] = path_controls(root, outside, deadline)
    performance["guards_ns"] = time.monotonic_ns() - started

    sections = []
    for program in ENGINES:
        outputs = []
        for mode in (False, True):
            started = time.monotonic_ns()
            outputs.append(run_success(invoke(os.path.join(root, program), root, deadline, optimized=mode), program))
            performance[program + (".optimized_ns" if mode else ".normal_ns")] = time.monotonic_ns() - started
        if outputs[0] != outputs[1] or not outputs[0].startswith(b"PASS "):
            raise RunFailure("engine optimization parity failed")
        sections.append(outputs[0].decode("ascii").split()[1:])
    if not sections[0] or sections[0] != sections[1]:
        raise RunFailure("engine coverage differs")
    counts["engines"] = len(sections)
    counts["engine_sections"] = len(sections[0])
    counts["engine_parity_pairs"] = sum(len(row) > 0 for row in sections)

    def timed_suite(optimized):
        started = time.monotonic_ns()
        out = run_success(invoke(os.path.join(root, SUITE), root, deadline, optimized=optimized), SUITE)
        return out, time.monotonic_ns() - started

    started = time.monotonic_ns()
    with ThreadPoolExecutor(max_workers=2) as executor:
        ordinary = executor.submit(timed_suite, False)
        optimized = executor.submit(timed_suite, True)
        suite_outputs, durations = zip(ordinary.result(), optimized.result())
    performance["mutation_suite_normal_ns"], performance["mutation_suite_optimized_ns"] = durations
    performance["mutation_suite_wall_ns"] = time.monotonic_ns() - started
    if suite_outputs[0] != suite_outputs[1]:
        raise RunFailure("fault suite optimization parity failed")
    suite_counts = read_json(suite_outputs[0])
    counts["suite_parity_pairs"] = len(suite_outputs) // 2
    if (suite_counts["semantic_pairs"] < 16 or suite_counts["certificate_tampers"] < 16
            or suite_counts["semantic_rejections"] != counts["engines"] * suite_counts["semantic_pairs"]
            or suite_counts["certificate_rejections"] != counts["engines"] * suite_counts["certificate_tampers"]
            or suite_counts["crash_controls"] < 56 or suite_counts["crash_as_kill"] != 0
            or suite_counts["wrong_crash_as_kill"] != suite_counts["crash_controls"]
            or suite_counts["timeout_controls"] < 1):
        raise RunFailure("invalid suite control counts")
    counts.update(suite_counts)
    return counts, performance


def write_seal(root, files, counts, performance, elapsed):
    receipt = {"counts": counts, "runtime_ns": performance, "replay_elapsed_ns": elapsed,
               "interpreter": {"platform": sys.platform, "version_info": list(sys.version_info)}}
    files[RECEIPT] = dump_json(receipt)
    for name, data in ((RECEIPT, files[RECEIPT]), (MANIFEST, manifest_bytes(files))):
        flags = os.O_WRONLY | os.O_NOFOLLOW | os.O_NONBLOCK | os.O_CREAT | os.O_TRUNC
        descriptor = os.open(os.path.join(root, name), flags, 0o644)
        with os.fdopen(descriptor, "wb") as output:
            output.write(data)


def verify_receipt(raw, counts, performance):
    check_hygiene(raw)
    receipt = read_json(raw)
    if not isinstance(receipt, dict) or set(receipt) != {"counts", "runtime_ns", "replay_elapsed_ns",
                                                         "interpreter"}:
        raise GuardReject("receipt schema")
    if receipt["interpreter"] != {"platform": sys.platform, "version_info": list(sys.version_info)}:
        raise GuardReject("receipt interpreter differs from this replay")
    if dump_json(receipt["counts"]) != dump_json(counts):
        raise GuardReject("receipt counts differ from live replay")
    runtimes = receipt["runtime_ns"]
    elapsed = receipt["replay_elapsed_ns"]
    if (not isinstance(runtimes, dict) or set(runtimes) != set(performance)
            or any(type(value) is not int or value <= 0 for value in runtimes.values()) or type(elapsed) is not int):
        raise GuardReject("receipt timing schema")
    parallel = [runtimes[key] for key in ("mutation_suite_normal_ns", "mutation_suite_optimized_ns")]
    wall = runtimes["mutation_suite_wall_ns"]
    if max(parallel) > wall or not sum(runtimes.values()) - sum(parallel) <= elapsed < OUTER_SECONDS * SECOND_NS:
        raise GuardReject("receipt timing intervals are inconsistent")


def replay_for_seal(root, outside, deadline, files):
    if all(name in os.listdir(root) for name in (RECEIPT, MANIFEST)):
        return live_replay(root, deadline, outside, files)
    with tempfile.TemporaryDirectory(prefix="exact-initial-seal-", dir=outside) as staging:
        for name in ALL_FILES:
            with open(os.path.join(staging, name), "wb") as output:
                output.write(files.get(name, b"\n"))
        return live_replay(staging, deadline, outside, files)


def main():
    arguments = argparse.ArgumentParser()
    arguments.add_argument("--root", default=".")
    mode = arguments.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--seal", action="store_true")
    settings = arguments.parse_args()
    start = time.monotonic_ns()
    deadline = start + OUTER_SECONDS * SECOND_NS
    try:
        root = examine_root(settings.root, settings.seal)
        outside = outside_temporary_path(root)
    except (GuardReject, ValueError, OSError):
        print("GUARD-REJECT path")
        return 12
    try:
        files = {name: read_member(root, name) for name in BASE_FILES}
        files[RECEIPT] = b"{}\n" if settings.seal else read_member(root, RECEIPT)
        if settings.check:
            check_manifest(read_member(root, MANIFEST), files)
        if settings.seal:
            counts, performance = replay_for_seal(root, outside, deadline, files)
        else:
            counts, performance = live_replay(root, deadline, outside, files)
        remaining_seconds(deadline)
        examine_root(settings.root, settings.seal)
        input_names = BASE_FILES if settings.seal else HASHED_FILES
        if any(read_member(root, name) != files[name] for name in input_names):
            raise GuardReject("bundle inputs changed during replay")
        if settings.seal:
            write_seal(root, files, counts, performance, time.monotonic_ns() - start)
        else:
            check_manifest(read_member(root, MANIFEST), files)
            verify_receipt(files[RECEIPT], counts, performance)
    except Deadline as error:
        print("TIMEOUT", error)
        return 13
    except ChildRejection as error:
        code, label = error.args
        print(label)
        return code
    except GuardReject as error:
        print("GUARD-REJECT", error)
        return 12
    except (RunFailure, OSError, UnicodeError, ValueError) as error:
        print("REPLAY-FAIL", error)
        return 1
    print("PASS exact audit bundle")
    print(dump_json(counts).decode("ascii"), end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
