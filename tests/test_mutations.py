"""Run arithmetic operator mutants against the frozen reference certificates."""

import ast
from fractions import Fraction
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import certify


# Limit the experiment to the physical equations. Exclude input parsing, root
# search loop control, fixture generation and the binary64 demonstrations.
EQUATIONS = {
    "cycles": ("_compression", "_loss", "_flow", "_cycle", "_gas_cycle", "evaluate"),
    "stability": ("_solution", "_fluid"),
    "transport": ("_direction", "evaluate"),
}
REPLACE = {ast.Add: ast.Sub, ast.Sub: ast.Add, ast.Mult: ast.Add,
           ast.Div: ast.Mult, ast.Pow: ast.Mult}


def sites(tree, module):
    for function in tree.body:
        if not isinstance(function, ast.FunctionDef) or function.name not in EQUATIONS[module]:
            continue
        for node in ast.walk(function):
            if isinstance(node, ast.BinOp) and type(node.op) in REPLACE:
                if isinstance(node.left, ast.Constant) and isinstance(node.left.value, str):
                    continue  # Stream property names use concatenation.
                yield node


def killed(evaluate, fixtures):
    for kind, inputs, expected in fixtures:
        try:
            result = evaluate(kind, inputs)
        except (ArithmeticError, ValueError):
            return True
        if {k: str(v) for k, v in result.items()} != expected:
            return True
    return False


class ArithmeticMutations(unittest.TestCase):
    def test_equations(self):
        records = [json.loads(line) for line in certify.CORPUS.read_bytes().splitlines()]
        counts, survivors = {}, []
        for module in certify.MODULES:
            name = module.__name__.split(".")[-1]
            fixtures = [(r["kind"], {k: Fraction(v) for k, v in r["inputs"].items()},
                         r["certificate"]) for r in records if r["kind"] in module.KINDS]
            self.assertFalse(killed(module.evaluate, fixtures), "unmutated baseline failed")
            path = Path(module.__file__)
            tree = ast.parse(path.read_text(encoding="utf-8"))
            counts[name] = 0
            for node in sites(tree, name):
                old = node.op
                node.op = REPLACE[type(old)]()
                namespace = {}
                exec(compile(tree, path.name, "exec"), namespace)
                if not killed(namespace["evaluate"], fixtures):
                    survivors.append((name, node.lineno, node.col_offset, ast.unparse(node)))
                counts[name] += 1
                node.op = old
        self.assertGreaterEqual(sum(counts.values()), 100)
        self.assertEqual(survivors, [])
        print(f"Python arithmetic mutants killed: {sum(counts.values())} {counts}")


if __name__ == "__main__":
    unittest.main()
