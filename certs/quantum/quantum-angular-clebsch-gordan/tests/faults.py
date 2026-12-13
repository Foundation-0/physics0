"""Negative controls for selection, phases, integer reduction, rounding and files."""

from fractions import Fraction
from itertools import product
from unittest.mock import patch

import coupling
import drift
import products
import racah


def reject(check, *args, error=ValueError):
    try:
        check(*args)
    except error:
        return
    raise RuntimeError(f"missed mutation in {check.__name__}")


def _mask_faults():
    # Exercise all four individual mask bits on every record.
    count = 0
    for a, b in product(range(1, 7), repeat=2):
        for labels in coupling._selection_grid(a, b):
            mask = racah.obstruction(*labels)
            for bit in (1, 2, 4, 8):
                reject(coupling.selection, labels, lambda *_: mask ^ bit)
                count += 1
    return count


def _phase_faults():
    count = 0
    for a, b in product(range(1, 7), repeat=2):
        # Reverse the reflected extremal coefficient. At nonzero m the two
        # calls are distinct even if the two spins coincide.
        def wrong_phase(*args):
            s, q = racah.threej(*args)
            return (-s, q) if args == (a, -a, b, -b, a+b, a+b) else (s, q)

        reject(coupling.symmetries, (a, a, b, b, a+b, a+b), wrong_phase)
        count += 1

    def inverted(*args):
        s, q = racah.threej(*args)
        return -s, q

    # A global sign change survives the permutation and reflection checks.
    for j in range(1, 7):
        reject(coupling.symmetries, (j, j, j, -j, 0, 0), inverted)
        count += 1
    return count


def _dot_faults():
    plus = (1, Fraction(1, 2))
    minus = (-1, Fraction(1, 2))
    row = [plus, plus]
    products.job(1, row, row, 1)
    products.job(2, row, [plus, minus], 0)
    reject(products.job, 1, row[:1], row[:1], 1)
    reject(products.job, 2, row, row, 0)
    reject(products.job, 3, row, [plus, (-1, Fraction(1, 3))], 0)
    reject(products.job, 3, row, [plus, (0, Fraction(1, 2))], 1)
    reject(products.job, 1, [], [], 1)
    denominator = 2**63 + 1
    huge = [(1, Fraction(1, denominator)), (1, Fraction(denominator-1, denominator))]
    reject(products.job, 1, huge, huge, 1, error=ArithmeticError)
    return 6


def _rounding_faults():
    # Reject a dropped term in the exact replay for each rounded computation.
    for bits in (24, 53):
        tie = 1 + Fraction(1, 2**bits)
        if drift.nearest(tie, bits) != 1 or drift.nearest(-tie, bits) != -1:
            raise RuntimeError("ties-to-even lost")
        with patch.object(drift, "nearest", return_value=Fraction(0)):
            reject(drift.accumulate, [Fraction(1)], bits, error=ArithmeticError)
    return 2


def _file_faults(data):
    for name, source in data.files.items():
        altered = bytearray(source)
        altered[len(altered)//2] ^= 1
        reject(data.compare, {**data.files, name: altered})
    reject(data.compare, {**data.files, "extra.jsonl": b""})
    reject(data.compare, {})
    return len(data.files) + 2


def run(data):
    return {"mask_faults": _mask_faults(), "phase_faults": _phase_faults(),
            "dot_faults": _dot_faults(), "rounding_faults": _rounding_faults(),
            "file_faults": _file_faults(data)}
