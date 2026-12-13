"""Replay isolated faults through the production recoupling checks."""

from fractions import Fraction
from itertools import product

import recouple


def _reject(check, *args):
    try:
        check(*args)
    except ValueError:
        return
    raise RuntimeError(f"undetected mutation in {check.__name__} at {args[0]}")


def _block_faults(rows, cs, fs):
    def check(matrix):
        recouple.orthogonal(matrix, cs, fs, lambda *_: None)

    check(rows)
    # The first column corresponds to an extremal channel. Changing its
    # first magnitude must break normalization. Reversing its first sign
    # alone preserves normalization but breaks row orthogonality.
    sign, square = rows[0][0]
    if not sign:
        raise RuntimeError("unexpected zero at the extremal channel")
    rest = rows[0][1:]
    _reject(check, [[(sign, 4*square), *rest], *rows[1:]])
    if len(rows) == 1:
        return 1
    _reject(check, [[(-sign, square), *rest], *rows[1:]])
    return 2


def _sixj_faults():
    values = blocks = 0
    for a, b, d in product(range(7), repeat=3):
        for e in range(a + b + d + 1):
            cs = sorted(set(range(abs(a-b), a+b+1, 2)) & set(range(abs(d-e), d+e+1, 2)))
            fs = sorted(set(range(abs(b-d), b+d+1, 2)) & set(range(abs(a-e), a+e+1, 2)))
            if not cs:
                continue
            rows = []
            for c in cs:
                row = []
                for f in fs:
                    spins = a, b, c, d, e, f
                    s, q = recouple.sixj(*spins)
                    recouple._check_contraction(spins, (s, q))
                    row.append((s, q))
                    if s:
                        _reject(recouple._check_contraction, spins, (-s, q))
                        _reject(recouple._check_contraction, spins, (s, 2*q))
                        values += 2
                    else:
                        _reject(recouple._check_contraction, spins, (1, Fraction(1)))
                        values += 1
                rows.append(row)
            blocks += _block_faults(rows, cs, fs)
    return values, blocks


def _pentagon_faults():
    killed = 0
    for spins in recouple._pentagon_grid():
        xs, terms = recouple._pentagon_terms(spins, recouple.sixj)
        clean = recouple._check_pentagon(spins, xs, terms)
        # One fault per two-symbol product and per weighted x summand.
        # Replace zeros within the same square class so that rejection
        # always requires testing the signed identity.
        for i, (sign, square) in enumerate(terms):
            bad = terms.copy()
            bad[i] = (-sign, square) if sign else (1, clean["scale2"])
            _reject(recouple._check_pentagon, spins, xs, bad)
            killed += 1

    def wrong_phase(*spins):
        sign, square = recouple.sixj(*spins)
        return -sign, square

    # An end-to-end phase fault reverses the triple products only.
    _reject(recouple.pentagon, (2,) * 9, wrong_phase)
    return killed + 1


def run():
    values, blocks = _sixj_faults()
    pentagons = _pentagon_faults()
    if (values, blocks, pentagons) != (16902, 2563, 22693):
        raise RuntimeError("incomplete recoupling mutation coverage")

    valid = (1, Fraction(1))
    recouple._common([valid, (-1, Fraction(4, 9))])
    bad = [(1, Fraction(2)), (0, Fraction(1)), (-1, Fraction(0)),
           (2, Fraction(1)), (1, Fraction(-1))]
    for term in bad:
        _reject(recouple._common, [valid, term])
    return {"sixj_faults": values, "sixj_orthogonality_faults": blocks,
            "pentagon_faults": pentagons, "radical_faults": len(bad)}
