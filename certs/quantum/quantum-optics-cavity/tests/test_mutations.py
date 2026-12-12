"""Single-site source mutations, replayed against the fixed certificate corpus."""

import ast
import sys
import unittest
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from optics import drift, physics, records


# Change each arithmetic operator in the science functions, including the
# complex and matrix primitives. Leave input grids and record parsing intact.
REPLACE = {
    ast.Add: ast.Sub, ast.Sub: ast.Add, ast.Mult: ast.Add, ast.Div: ast.Mult,
    ast.FloorDiv: ast.Mod, ast.Pow: ast.Add, ast.USub: ast.UAdd,
}
FAMILIES = {
    "_multiply": ("splitter", "cavity"),
    "_det": ("splitter", "cavity", "jc", "squeeze"),
    "covariance_det": ("squeeze",),
    "half_power_bracket": ("airy",),
}


def targets(tree, name):
    for top in tree.body:
        if not isinstance(top, (ast.FunctionDef, ast.ClassDef)) or top.name == "cases":
            continue
        family = top.name.lstrip("_")
        kinds = ("drift",) if name == "drift" else FAMILIES.get(
            top.name, (family if family in physics.SCHEMA else "splitter",))
        for node in ast.walk(top):
            if isinstance(node, (ast.BinOp, ast.UnaryOp)) and type(node.op) in REPLACE:
                yield kinds, node, "op", REPLACE[type(node.op)]
            # Tighten the inclusive cavity interval at each endpoint. Weaken
            # the strict JC threshold and permit creation at the cutoff.
            if isinstance(node, ast.Compare):
                if family == "cavity" and len(node.ops) == 2:
                    for i in range(2):
                        yield kinds, node, i, ast.Lt
                if family == "jc" and isinstance(node.left, ast.Name) and node.left.id == "gap":
                    yield kinds, node, 0, ast.GtE
                if family == "fock" and isinstance(node.ops[0], ast.Lt):
                    yield kinds, node, 0, ast.LtE


def mutants(module):
    name = module.__name__.split(".")[-1]
    tree = ast.parse(Path(module.__file__).read_text(encoding="utf-8"))
    for kinds, node, slot, replacement in targets(tree, name):
        if slot == "op":
            original, node.op = node.op, replacement()
        else:
            original, node.ops[slot] = node.ops[slot], replacement()
        label = (f"{name}:{node.lineno}:{node.col_offset}:{slot} "
                 f"{type(original).__name__} to {replacement.__name__}")
        namespace = {"__name__": module.__name__}
        # The only code compiled here is the local model with one operator
        # substituted. Compilation and import failures fail the entire suite.
        exec(compile(tree, name, "exec"), namespace)
        if slot == "op":
            node.op = original
        else:
            node.ops[slot] = original
        yield label, kinds, namespace


def killed(namespace, kinds, examples):
    # Probe correlated covariances, an invalid upper bracket and an exact
    # halfway tie. These cover helper contracts beyond the generated outputs.
    try:
        if "squeeze" in kinds:
            if namespace["covariance_det"](Q(5,16), Q(5,16), Q(3,16)) != Q(1,16):
                return True
        if "airy" in kinds and namespace["half_power_bracket"](Q(9,16), Q(1,4), Q(1,2)):
            return True
        if "drift" in kinds and namespace["rounded"](Q(257,256), 8) != 1:
            return True
    except (ValueError, ArithmeticError):
        return True
    compute = namespace["compute"]
    for kind in kinds:
        for inputs, expected in examples[kind]:
            try:
                if compute(kind, *inputs) != expected:
                    return True
            except (ValueError, ArithmeticError):
                # A valid fixture must neither violate an invariant nor raise.
                return True
    return False


class MutationTests(unittest.TestCase):
    def test_formula_mutations(self):
        examples = defaultdict(list)
        for line in (ROOT / "data/records.txt").read_bytes().splitlines(keepends=True):
            kind, inputs, expected = records.verify(line)
            examples[kind].append((inputs, expected))
        self.assertEqual(set(examples), set(records.SCHEMA))
        totals = Counter()
        survivors = []
        for model in (physics, drift):
            self.assertFalse(killed(vars(model), model.SCHEMA, examples))
            for label, kinds, namespace in mutants(model):
                totals[model.__name__] += 1
                if not killed(namespace, kinds, examples):
                    survivors.append(label)
        count = sum(totals.values())
        self.assertGreaterEqual(count, 100)
        self.assertEqual(survivors, [])
        print(f"formula mutations killed={count}/{count} "
              f"physics={totals['optics.physics']} drift={totals['optics.drift']}")


if __name__ == "__main__":
    unittest.main()
