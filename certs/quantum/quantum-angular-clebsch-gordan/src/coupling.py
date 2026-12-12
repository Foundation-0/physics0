"""Finite tensor products, 3j symmetries and selection-rule witnesses."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product

import lowering
import racah


def weights(j):
    return range(-j, j + 1, 2)


def selection(labels, classify=racah.obstruction):
    """Compare the mask with explicit enumeration of the allowed lattices."""
    a, m, b, n, c, p = labels
    mask = classify(*labels)
    expected = sum((
        int(c not in range(abs(a-b), a+b+1)),
        2 * int(m+n != p),
        4 * int(c % 2 != (a+b) % 2),
        8 * int(m not in weights(a) or n not in weights(b) or p not in weights(c)),
    ))
    if mask != expected:
        raise ValueError(f"bad obstruction at {labels}")
    if mask and (racah.cg(*labels) != racah.ZERO or lowering.cg(*labels) != racah.ZERO):
        raise ValueError(f"forbidden coupling at {labels}")
    return mask


def _selection_grid(a, b):
    for m, n in product(weights(a), weights(b)):
        for c in range(a+b+3):
            for p in weights(c):
                yield a, m, b, n, c, p
            if m+n not in weights(c):
                yield a, m, b, n, c, m+n
    for m in (a-1, a+2, -a-2):
        yield a, m, b, -b, a+b, m-b
    for n in (b-1, b+2, -b-2):
        yield a, -a, b, n, a+b, n-a


def regge(a, m, b, n, c, r):
    """Regge transform of three columns, DLMF 34.3.12."""
    u, v, w = a+b, b+c, a+c
    return ((u-r)//2, c-(u+r)//2, (v-m)//2, a-(v+m)//2, (w-n)//2, b-(w+n)//2)


def reflection_zero(a, b, c):
    """At a reflection fixed point k and u-k have opposite phases."""
    labels = (a, 0, b, 0, c, 0)
    if (a+b+c) % 4 != 2 or racah.obstruction(*labels):
        raise ValueError("expected admissible zero weights with odd spin sum")
    _, lo, terms = racah.expansion(*labels)
    u = (a+b-c)//2
    if (2*lo + len(terms) - 1 != u or
            any(x != -y for x, y in zip(terms, reversed(terms))) or
            racah.threej(*labels) != racah.ZERO):
        raise ValueError(f"reflection pairing failed at {labels}")


def symmetries(labels, symbol=racah.threej):
    a, m, b, n, c, p = labels
    columns = (a, m), (b, n), (c, -p)
    sign, q = symbol(a, m, b, n, c, -p)
    if c == 0 and (sign, q) != ((-1)**((a-m)//2), Fraction(1, a+1)):
        raise ValueError(f"3j singlet phase failed at {labels}")
    phase = (-1)**((a+b+c)//2)
    for order in permutations(range(3)):
        odd = sum(order[i] > order[j] for i, j in ((0, 1), (1, 2), (0, 2))) % 2
        for reflect in (0, 1):
            args = tuple(x for i in order for x in (columns[i][0], (-1)**reflect * columns[i][1]))
            if symbol(*args) != (phase**(odd+reflect) * sign, q):
                raise ValueError(f"3j symmetry failed at {args}")
    if symbol(*regge(a, m, b, n, c, -p)) != (sign, q):
        raise ValueError(f"Regge transform failed at {labels}")
    if m == n == p == 0 and phase == -1:
        reflection_zero(a, b, c)
    return sign, q


def _pairs(lines, dot, counts, axis):
    for i, row in enumerate(lines):
        for j, other in enumerate(lines):
            kind = 1 if i == j else 2
            dot(kind, row, other, int(i == j))
            counts[axis + ("_norms" if i == j else "_cross")] += 1


def _blocks(a, b, record, dot, counts):
    channels = range(abs(a-b), a+b+1, 2)
    for p in weights(a+b):
        columns = [(m, p-m) for m in weights(a) if p-m in weights(b)]
        rows = [c for c in channels if p in weights(c)]
        if len(columns) != len(rows):
            raise ValueError("multiplicities disagree")
        matrix = []
        for c in rows:
            row = []
            for m, n in columns:
                labels = (a, m, b, n, c, p)
                value = racah.cg(*labels)
                if value != lowering.cg(*labels):
                    raise ValueError(f"lowering disagrees at {labels}")
                symbol = symmetries(labels)
                record("cg", {"labels": labels, "cg": value, "threej": symbol})
                counts["cg"] += 1
                if value == racah.ZERO:
                    reason = "reflection" if m == n == p == 0 else "cancellation"
                    factor, lo, terms = racah.expansion(*labels)
                    if (len(terms) < 2 or sum(terms) or
                            (reason == "reflection" and (a+b+c) % 4 != 2)):
                        raise ValueError("invalid zero witness")
                    record("zeros", {"labels": labels, "reason": reason, "first_k": lo,
                                     "terms": terms, "prefactor_squared": factor})
                    counts[reason] += 1
                row.append(value)
            matrix.append(row)
        _pairs(matrix, dot, counts, "row")
        _pairs(list(zip(*matrix)), dot, counts, "column")
        counts["cg_blocks"] += 1


# Include the three candidate zeros as signed nonzero regression cases.
EXAMPLES = {
    (6, 0, 4, 2, 6, 2): (-1, Fraction(1, 30)),
    (4, 2, 4, -2, 6, 0): (1, Fraction(2, 5)),
    (5, 1, 4, 0, 5, 1): (-1, Fraction(8, 35)),
    (2, 0, 2, 0, 2, 0): racah.ZERO,
    (4, 0, 2, 0, 4, 0): racah.ZERO,
    (6, 4, 6, -4, 4, 0): racah.ZERO,
    (3, 1, 6, 2, 7, 3): racah.ZERO,
    (9, 5, 15, 5, 16, 10): racah.ZERO,
}


def certify(record, dot, classify):
    counts = Counter()
    for a, b in product(range(1, 7), repeat=2):
        checks = lowering.certify(a, b, racah.cg)
        counts.update(checks)
        counts["pairs"] += 1
        record("algebra", {"spins": (a, b), "dimension": (a+1)*(b+1),
                           "channels": list(range(abs(a-b), a+b+1, 2)), **checks})
        _blocks(a, b, record, dot, counts)
        for labels in _selection_grid(a, b):
            mask = selection(labels)
            record("selection", (*labels, mask))
            classify(0, *labels, mask)
            counts["selections"] += 1
            counts["forbidden"] += int(bool(mask))
            for bit, name in enumerate(("triangle", "projection", "parity", "weight")):
                counts[name] += (mask >> bit) & 1
    if counts["selections"] - counts["forbidden"] != counts["cg"]:
        raise ValueError("admissible domains disagree")
    for labels, expected in EXAMPLES.items():
        factor, lo, terms = racah.expansion(*labels)
        if racah.cg(*labels) != expected or lowering.cg(*labels) != expected:
            raise ValueError(f"example failed at {labels}")
        record("examples", {"labels": labels, "value": expected, "terms": terms,
                            "first_k": lo, "prefactor_squared": factor})
    return counts
