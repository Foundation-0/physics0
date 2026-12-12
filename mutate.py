"""Require detection of forged certificates, invalid inputs and formula changes."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parent))
from proof import boundary, local, quantum, storage


def reject(check, candidate, label, reason=None):
    try:
        check(candidate)
    except ValueError as exc:
        if reason is None or str(exc) == reason:
            return
        raise RuntimeError(f"{label} failed for an unexpected reason: {exc}") from exc
    raise RuntimeError(f"surviving mutation: {label}")


def forgeries(records):
    total = 0
    for name, module in (("local", local), ("quantum", quantum), ("boundary", boundary)):
        original = records[name]
        module.verify(original)
        labels = set()
        for label, altered in module.mutations(original):
            if altered == original or label in labels:
                raise ValueError(f"ineffective mutation: {label}")
            labels.add(label)
            reject(module.verify, altered, label)
        total += len(labels)
    if total != 33:
        raise ValueError("incomplete certificate mutations")
    return total


def invalid_inputs():
    # First prove the unaltered input has a primal witness.
    table = [[Fraction(1, 4)] * 4 for _ in range(4)]
    if "joint" not in local.certify(table):
        raise ValueError("white noise")
    cases = [
        ([1, 0, 0], "table shape"),
        ([1, 0, 0, 1], "probability"),
        ([1, -1, 0, 1], "probability"),
        ([0, 0, Fraction(1, 2), Fraction(1, 2)], "Alice marginal"),
        ([0, Fraction(1, 2), 0, Fraction(1, 2)], "Bob marginal"),
    ]
    for changed, why in cases:
        reject(local.certify, [changed, *table[1:]], why, why)
    bad_json = (b'{"x":1,"x":2}\n', b'true\n', b'1.0\n', b'NaN\n', b'null\n')
    for raw in bad_json:
        reject(storage.decode, raw, raw)
    return len(cases) + len(bad_json)


# Mutate the actual calculation in a temporary generator. The unchanged
# verifier must detect the intended mathematical fault. A crash is a failure.
CHANGES = (
    (local, "_dot(CHSH, e)", "sum(e)", "vertex"),
    (local, "scores[-1] - sum(scores[:3])", "sum(scores)", "Mermin assignment"),
    (local, 'word.count("Y") // 2', 'word.count("Y")', "Pauli eigenvector"),
    (quantum, '"bd": (-1, 0)', '"bd": (1, 0)', "commutator identity"),
    (quantum, "2*b*d, a*d", "3*b*d, a*d", "linear sum of squares"),
    (quantum, "1+a*b*e, 4", "1-a*b*e, 4", "correlation from probabilities"),
    (quantum, "[det3**2]", "[det3]", "principal minors"),
    (boundary, "(t*t - t*r)**2", "(t*t + t*r)**2", "exact values"),
    (boundary, "p = nearest(x * x)", "p = x * x",
     "round-to-nearest interval"),
)


def formulas(records):
    with TemporaryDirectory() as directory:
        for i, (module, old, new, reason) in enumerate(CHANGES):
            source = Path(module.__file__)
            text = source.read_text(encoding="utf-8")
            if text.count(old) != 1:
                raise ValueError(f"ambiguous mutation site: {old}")
            altered = Path(directory) / f"formula_{i}.py"
            altered.write_text(text.replace(old, new), encoding="utf-8")
            result = run_path(str(altered))["generate"]()
            if result == records[source.stem]:
                raise ValueError(f"ineffective formula change: {old}")
            reject(module.verify, result, old, reason)
    return len(CHANGES)


if __name__ == "__main__":
    records = storage.read()
    counts = forgeries(records), invalid_inputs(), formulas(records)
    print(f"Python mutations killed: {sum(counts)}/{sum(counts)} "
          f"({counts[0]} certificate, {counts[1]} input, {counts[2]} source)")
