"""Exclude every product ray for the two ranges of the 3/5 Horodecki state."""

from fractions import Fraction
from itertools import product


_KERNEL = (
    (1, 0, 0, 0, -1, 0, 0, 0, 0),
    (2, 0, 0, 0, 0, 0, 1, 0, -2),
)
_KERNEL_PT = (
    (0, 1, 0, -1, 0, 0, 0, 0, 0),
    (0, 0, 0, 0, 0, 1, 0, -1, 0),
    (0, 0, 2, 0, 0, 0, -2, 0, 1),
)


def _check_matrices(rho, pt):
    for matrix in (rho, pt):
        if type(matrix) not in (tuple, list) or len(matrix) != 9:
            raise ValueError("expected nine rows")
        for row in matrix:
            if type(row) not in (tuple, list) or len(row) != 9:
                raise ValueError("expected nine columns")
            if any(type(x) not in (int, Fraction) for x in row):
                raise ValueError("expected exact real entries")
        if sum(matrix[i][i] for i in range(9)) != 1:
            raise ValueError("expected trace one")
    for i, j in product(range(9), repeat=2):
        if rho[i][j] != rho[j][i]:
            raise ValueError("state is not symmetric")
        a, b = divmod(i, 3)
        c, d = divmod(j, 3)
        if pt[i][j] != rho[3 * a + d][3 * c + b]:
            raise ValueError("incorrect partial transpose")


def _equation(matrix, vector, second):
    """Verify a real null vector and form its product-vector constraint."""
    if any(sum(row[k] * vector[k] for k in range(9)) for row in matrix):
        raise ValueError("claimed kernel vector has nonzero residual")
    return {
        "abc"[k // 3] + second[k % 3]: coeff
        for k, coeff in enumerate(vector) if coeff
    }


def _combine(*terms):
    """Expand a sum of variable times polynomial, collecting like factors."""
    result = {}
    for scale, variable, polynomial in terms:
        for monomial, coeff in polynomial.items():
            key = "".join(sorted(variable + monomial))
            result[key] = result.get(key, 0) + scale * coeff
    return {key: value for key, value in result.items() if value}


def _exclude_supports(equations):
    # A coordinate and its complex conjugate vanish together.
    excluded = dict.fromkeys(equations, 0)
    for left, right in product(range(1, 8), repeat=2):
        mask = left | (right << 3)
        support = {v for i, v in enumerate("abcdef") if mask & (1 << i)}
        for name, equation in equations.items():
            if sum(set(m.lower()) <= support for m in equation) == 1:
                excluded[name] += 1
                break
        else:
            raise ValueError(f"unresolved product support {left}, {right}")
    if sum(excluded.values()) != 49:
        raise ValueError("incomplete support enumeration")
    return excluded


def prove_range(rho, pt):
    """Return exact range exclusions. The caller checks positivity separately."""
    _check_matrices(rho, pt)
    h1, h2 = (_equation(rho, v, "def") for v in _KERNEL)
    g1, g2, g3 = (_equation(pt, v, "DEF") for v in _KERNEL_PT)
    conjugate_h2 = {key.swapcase(): value for key, value in h2.items()}

    # Uppercase letters denote conjugate variables. See docs/range.md.
    p = _combine((1, "E", g3), (-2, "F", g1), (-2, "D", g2))
    q = _combine((1, "c", conjugate_h2), (2, "C", g3))
    if p != {"EFc": 1} or q != {"ADc": 2, "CFa": 4, "CDc": -3}:
        raise ValueError("incorrect elimination identities")
    excluded = _exclude_supports({
        "h1": h1, "h2": h2, "g1": g1, "g2": g2, "g3": g3, "p": p, "q": q,
    })
    return {
        "kernel": [list(v) for v in _KERNEL],
        "kernel_pt": [list(v) for v in _KERNEL_PT],
        "derived": {"p": p, "q": q},
        "excluded": excluded,
        "support_pairs": sum(excluded.values()),
    }
