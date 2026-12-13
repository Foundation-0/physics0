"""Integer ladder matrices, factorial metric and the finite trace obstruction."""

from collections import Counter
from fractions import Fraction
from math import factorial


LEVELS = 64


def _ladders(d):
    # Sparse (row, column) entries. The last column of the creator vanishes.
    lower = {(j - 1, j): j for j in range(1, d)}
    raise_ = {(j + 1, j): 1 for j in range(d - 1)}
    return lower, raise_


def _matmul(left, right):
    result = {}
    for (i, k), a in left.items():
        for (l, j), b in right.items():
            if k == l:
                result[i, j] = result.get((i, j), 0) + a * b
    return {ij: value for ij, value in result.items() if value}


def _combine(left, right, sign):
    result = left.copy()
    for key, value in right.items():
        result[key] = result.get(key, 0) + sign * value
    return {ij: value for ij, value in result.items() if value}


def _fock(levels):
    # One extra row is essential when raising the final tested ket.
    a, c = _ladders(levels + 1)
    metric = [1]
    for j in range(1, levels + 1):
        metric.append(j * metric[-1])
    if {(j, i): metric[i] * v for (i, j), v in a.items()} != {
        (i, j): metric[i] * v for (i, j), v in c.items()
    }:
        raise ValueError("metric adjoint")
    number = _matmul(c, a)
    comm = _combine(_matmul(a, c), number, -1)
    x = _combine(c, a, 1)   # sqrt(2) x
    y = _combine(c, a, -1)  # -i sqrt(2) p
    x_sq, y_sq = _matmul(x, x), _matmul(y, y)
    if _combine(_matmul(x, y), _matmul(y, x), -1) != {
        ij: 2 * v for ij, v in comm.items()
    }:
        raise ValueError("quadrature commutator")
    if number != {(j, j): j for j in range(1, levels + 1)}:
        raise ValueError("number operator")
    if any(i != j for i, j in comm) or any((j, j) in x or (j, j) in y
                                          for j in range(levels)):
        raise ValueError("unexpected matrix element")
    for n in range(levels):
        dx = Fraction(x_sq[n, n], 2)
        dp = Fraction(-y_sq[n, n], 2)
        eigenvalue = number.get((n, n), 0)
        yield dict(n=n, metric=metric[n], lower=a.get((n - 1, n), 0),
                   raise_by=c[n + 1, n], commutator=comm[n, n], number=eigenvalue,
                   energy=str(eigenvalue + Fraction(1, 2)),
                   dx2=str(dx), dp2=str(dp), kinetic=str(dp / 2),
                   potential=str(dx / 2), product=str(dx * dp),
                   slack=str(dx * dp - Fraction(1, 4)))


def _boundary(d):
    a, c = _ladders(d)
    comm = _combine(_matmul(a, c), _matmul(c, a), -1)
    if any(i != j for i, j in comm):
        raise ValueError("off-diagonal defect")
    diag = [comm[j, j] for j in range(d)]
    return dict(d=d, diagonal=diag, top=diag[-1], trace=sum(diag),
                identity_trace=d, top_defect=diag[-1] - 1)


def generate():
    return {"fock": list(_fock(LEVELS)),
            "boundary": [_boundary(d) for d in range(2, 33)]}


def _action(*terms):
    """Act on a formal ket n. Store integer polynomials in n by final shift."""
    result = {}
    for sign, word in terms:
        shift, poly = 0, [sign]
        for op in reversed(word):
            if op == "+":
                shift += 1
            elif op == "-":
                # Multiplication by (n + shift) before lowering. A path
                # crossing the vacuum acquires a zero at that input n.
                poly = [shift * a + b for a, b in zip(poly + [0], [0] + poly)]
                shift -= 1
            else:
                raise ValueError("unknown ladder")
        coeffs = result.setdefault(shift, Counter())
        coeffs.update(dict(enumerate(poly)))
    return {s: {k: v for k, v in p.items() if v}
            for s, p in result.items() if any(p.values())}


def _unbounded_identities():
    # No truncation or sampling of n. The keys within each shift are powers of n.
    if _action((1, "-+"), (-1, "+-")) != {0: {0: 1}}:
        raise ValueError("formal commutator")
    if _action((1, "+-")) != {0: {1: 1}}:
        raise ValueError("formal number")
    x = [(1, "+"), (1, "-")]
    y = [(1, "+"), (-1, "-")]

    def product(left, right, sign=1):
        return [(sign * a * b, u + v) for a, u in left for b, v in right]

    if _action(*product(x, y), *product(y, x, -1)) != {0: {0: 2}}:
        raise ValueError("formal position-momentum commutator")
    if _action(*product(x, y), *product(y, x)).get(0):
        raise ValueError("nonzero symmetrised covariance")
    xx, pp = product(x, x), product(y, y, -1)
    for op, square in ((x, xx), (y, pp)):
        if _action(*op).get(0) or _action(*square).get(0) != {0: 1, 1: 2}:
            raise ValueError("formal quadrature moments")
    if _action(*xx, *pp, (-4, "+-"), (-2, "")):
        raise ValueError("formal Hamiltonian")


def _verify_fock(rows):
    if len(rows) != LEVELS:
        raise ValueError("missing Fock levels")
    for n, row in enumerate(rows):
        # Independent norm route. The two shifted kets are orthogonal for
        # either sign. The lowering coefficient follows from the adjoint.
        g = factorial(n)
        prev = factorial(n - 1) if n else 1
        lower = g // prev if n else 0
        up_norm = Fraction(factorial(n + 1), g)
        down_norm = Fraction(lower**2 * prev, g)
        energy = (up_norm + down_norm) / 2
        if row != dict(n=n, metric=g, lower=lower, raise_by=1,
                       commutator=1, number=n, energy=str(energy),
                       dx2=str(energy), dp2=str(energy), kinetic=str(energy / 2),
                       potential=str(energy / 2), product=str(energy**2),
                       slack=str(n * (n + 1))):
            raise ValueError(f"Fock certificate at n={n}")
        if (up_norm - down_norm != 1 or down_norm != n or
                energy != n + Fraction(1, 2) or energy <= 0 or
                energy**2 - Fraction(1, 4) != n * (n + 1) or
                (energy**2 == Fraction(1, 4)) != (n == 0)):
            raise ValueError("Fock spectrum or uncertainty")


def _verify_trace(rows):
    if len(rows) != 31:
        raise ValueError("missing truncations")
    for d, row in enumerate(rows, 2):
        # In Q[A_ij, B_kl], key each monomial by the A indices followed
        # by the B indices. Cancellation holds before any substitution.
        terms = Counter()
        for i in range(d):
            for j in range(d):
                terms[i, j, j, i] += 1  # (AB)_ii
                terms[j, i, i, j] -= 1  # (BA)_ii
        if any(terms.values()):
            raise ValueError("symbolic trace")
        if row != dict(d=d, diagonal=[1] * (d - 1) + [1 - d], top=1 - d,
                       trace=0, identity_trace=d, top_defect=-d):
            raise ValueError(f"finite commutator at d={d}")


def verify(datasets):
    _unbounded_identities()
    _verify_trace(datasets["boundary"])
    _verify_fock(datasets["fock"])


def mutations():
    yield "fock", 0, "energy", "0"
    yield "fock", 5, "metric", 1
    yield "fock", 1, "product", "1/4"
    yield "fock", 12, "kinetic", "25/2"
    yield "fock", -1, "commutator", -63
    yield "boundary", 0, "diagonal", [1, 1]
    yield "boundary", 3, "top_defect", 0
    yield "boundary", -1, "trace", 32
