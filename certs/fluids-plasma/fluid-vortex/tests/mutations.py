"""Replace arithmetic operators in the actual source, one site per replay."""

import ast
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import certificates as cert

# Each target names a calculation, never a line number. Only mutate local
# arithmetic, leaving traversal, polynomial loop termination and fixtures intact.
TARGETS = {
    "vortex": {"_dot", "_cross", "_sub", "_velocity", "_impulse", "_triple",
               "_binary64", "invariants", "polygon", "_square_root"},
    "flow": {"cylinder_velocity", "circle_rule", "_cylinder", "_poiseuille",
             "_evaluate", "_derivative", "rayleigh"},
    "mac": {"_difference", "_dot", "_div", "curl", "_grad", "rotated_gradient",
            "stokes", "decompose"},
}
REPLACE = {ast.Add: ast.Sub, ast.Sub: ast.Add, ast.Mult: ast.Add, ast.Div: ast.Mult,
           ast.Pow: ast.Mult, ast.USub: ast.UAdd}


def sites(tree, kind):
    for func in ast.walk(tree):
        if not isinstance(func, ast.FunctionDef) or func.name not in TARGETS[kind]:
            continue
        for node in ast.walk(func):
            if not isinstance(node, (ast.BinOp, ast.UnaryOp)):
                continue
            if type(node.op) not in REPLACE:
                continue
            # Skip sequence construction. Stencil offsets and rectangle
            # extents are part of the mathematics under test.
            if isinstance(node, ast.BinOp) and isinstance(node.left, (ast.List, ast.Tuple)):
                continue
            yield node


def killed(check, fixtures):
    for record in fixtures:
        try:
            actual = check(record["input"])
        except (ArithmeticError, ValueError):
            return True
        if cert.encode(actual) != cert.encode(record["result"]):
            return True
    return False


def main():
    records = [cert.verify_line(line) for line in cert.DATA.read_bytes().splitlines(True)]
    counts = Counter()
    survivors = []
    for kind, names in TARGETS.items():
        module = cert.MODULES[kind]
        path = Path(module.__file__)
        tree = ast.parse(path.read_text(encoding="utf-8"))
        fixtures = [r for r in records if r["kind"] == kind]
        if killed(module.certify, fixtures):
            raise RuntimeError(f"unmodified {kind} fails replay")
        if names - {f.name for f in ast.walk(tree) if isinstance(f, ast.FunctionDef)}:
            raise RuntimeError(f"missing mutation target in {kind}")
        for node in sites(tree, kind):
            original = node.op
            node.op = REPLACE[type(original)]()
            code = compile(tree, path.name, "exec")
            node.op = original
            scope = {"__name__": module.__name__}
            exec(code, scope)
            counts[kind] += 1
            if not killed(scope["certify"], fixtures):
                survivors.append((kind, node.lineno, node.col_offset, ast.unparse(node)))
    total = sum(counts.values())
    print(f"mutations killed {total - len(survivors)}/{total}", dict(counts))
    if survivors or total < 100:
        raise RuntimeError(f"mutation coverage failed, survivors {survivors}")


if __name__ == "__main__":
    main()
