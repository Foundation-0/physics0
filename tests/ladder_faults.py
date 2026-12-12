"""Inject one fault at a time into every allowed Racah coordinate."""

from fractions import Fraction
from itertools import product

import lowering
import racah


def _reject(table, key, replacement):
    injected = False

    def corrupted(*labels):
        nonlocal injected
        if labels == key:
            injected = True
            return replacement
        return table[labels]

    a, _, b, _, c, _ = key
    try:
        lowering._check_chain(a, b, c, corrupted)
    except ValueError:
        if not injected:
            raise
        return
    raise RuntimeError(f"undetected coefficient mutation at {key} to {replacement}")


def _chain(a, b, c):
    table = {}
    for m in range(-a, a + 1, 2):
        for n in range(-b, b + 1, 2):
            if abs(m + n) <= c:
                key = a, m, b, n, c, m + n
                table[key] = racah.cg(*key)

    # Every unmodified chain must pass before any rejections count.
    lowering._check_chain(a, b, c, lambda *labels: table[labels])
    killed = 0
    for key, (sign, square) in table.items():
        if sign:
            _reject(table, key, (-sign, square))
            _reject(table, key, (sign, 2*square))
            killed += 2
        else:
            _reject(table, key, (1, Fraction(1)))
            killed += 1
    return killed


def run():
    killed = sum(_chain(a, b, c)
                 for a, b in product(range(1, 7), repeat=2)
                 for c in range(abs(a - b), a + b + 1, 2))
    if killed != 4646:
        raise RuntimeError(f"incomplete ladder mutation coverage: {killed}")
    return killed
