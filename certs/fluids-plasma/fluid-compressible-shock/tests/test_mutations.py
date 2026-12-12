"""Compile one arithmetic fault at a time and replay known answers in memory."""

import ast
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from certificates import CORPUS, decode

OPERATORS = {ast.Add: ast.Sub, ast.Sub: ast.Add, ast.Mult: ast.Sub,
             ast.Div: ast.Mult, ast.FloorDiv: ast.Mult, ast.Pow: ast.Mult}
TARGETS = {
    "shock": ("_jump", "entropy_ratio_power", "residuals", "_verify_jump",
              "isentropic", "_verify_isentropic"),
    "balance": ("_flux", "front_speeds"),
    "flux": ("_physical", "_update"),
}


def shock_probes(ns):
    oblique = next(r for r in PROBES if r[0] == "S")
    invalid_angle = oblique[:12] + (Q(2), oblique[13])
    try:
        ns["residuals"](invalid_angle)
    except ValueError:
        pass
    else:
        return False
    for row in PROBES:
        ns["verify"](row)
        if row[0] == "I":
            if ns["isentropic"](*row[1:3]) != row:
                return False
        else:
            if ns["_jump"](*row[:5]) != row or any(ns["residuals"](row).values()):
                return False
            g, rho, p = row[1], row[5], row[6]
            if ns["entropy_ratio_power"](g, p, rho) * rho**g.numerator != (p*g)**g.denominator:
                return False
    return True


def balance_probes(ns):
    # u=1 and a=1. A bound of 7/4 is too small, equality at 2 is valid.
    state = [(1, 1, 1)]
    try:
        ns["rusanov"](state, Q(1, 10), Q(7, 4), g=2)
    except ValueError:
        pass
    else:
        return False
    if ns["rusanov"](state, Q(1, 10), 2, g=2) != tuple(state):
        return False
    grid = [(1, 1, 3), (2, -1, 2), (3, 0, 2)]
    return (
        ns["front_speeds"](3, 1) == (2, 1)
        and ns["rusanov"]([(2,), (1,), (-1,)], Q(1, 10), 3) ==
        ((Q(7, 5),), (Q(37, 40),), (Q(-13, 40),))
        and ns["rusanov"](grid, Q(1, 10), 3, "zero") ==
        ((Q(23, 20), Q(27, 50), Q(1087, 400)), (Q(41, 20), -Q(49, 100), Q(47, 20)),
         (Q(14, 5), -Q(1, 20), Q(773, 400)))
    )


def flux_probes(ns):
    grid = ([81920, 90007, 110000], [-12555, 15000, 401], [65535, 54561, 77007])
    return (
        ns["evolve"](([-75000, 22003, 0, 122091, 5],), 1) ==
        ([-32229, -5066, 29146, 61047, 16201],)
        and ns["evolve"](grid, 1) ==
        ([90049, 92174, 99704], [-1102, 3805, 143], [64571, 61635, 70897])
        and ns["evolve"](grid, 1, "zero") ==
        ([83789, 92174, 105964], [-13310, 3805, 12351], [62915, 61635, 72553])
    )


# Include both sonic branches, the expansion and moving oblique shocks.
PROBES = [r for r in map(decode, CORPUS.read_bytes().splitlines(keepends=True))
          if r[0] == "X" or (r[0] == "S" and r[2:5] == (Q(9, 8), Q(-2, 3), Q(3, 4)))
          or (r[0] == "I" and r[2] in (Q(1, 2), 1, 3))]
CHECK = {"shock": shock_probes, "balance": balance_probes, "flux": flux_probes}


def load(tree, path):
    ns = {"__name__": path.stem}
    exec(compile(tree, str(path), "exec"), ns)
    return ns


def mutations(tree, targets):
    for func in tree.body:
        if not isinstance(func, ast.FunctionDef) or func.name not in targets:
            continue
        for node in ast.walk(func):
            if not isinstance(node, ast.BinOp) or type(node.op) not in OPERATORS:
                continue
            if isinstance(node.left, ast.Subscript) and isinstance(node.left.slice, ast.Slice):
                continue  # list concatenation
            original = node.op
            node.op = OPERATORS[type(original)]()
            yield func.name, node.lineno, node.col_offset
            node.op = original


class MutationTests(unittest.TestCase):
    def test_arithmetic_mutations(self):
        counts = Counter()
        survived = []
        for name, targets in TARGETS.items():
            path = ROOT / "src" / (name + ".py")
            tree = ast.parse(path.read_text(encoding="utf-8"))
            check = CHECK[name]
            self.assertTrue(check(load(tree, path)), "unmodified source failed")
            for function, line, column in mutations(tree, targets):
                counts[name] += 1
                mutant = load(tree, path)  # compilation errors cannot count as kills
                try:
                    if check(mutant):
                        survived.append(f"{name}.{function} at {line}:{column}")
                except (ArithmeticError, ValueError):
                    pass  # a previously valid calculation failed
        total = sum(counts.values())
        print(f"Killed {total-len(survived)}/{total} source mutations {dict(counts)}")
        self.assertGreaterEqual(total, 100)
        self.assertEqual(survived, [])


if __name__ == "__main__":
    unittest.main()
