"""Small dense matrices over Q(i). Inputs are exact and matrices are immutable."""

from dataclasses import dataclass
from fractions import Fraction as F
from typing import Callable


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def rational(value: int | F) -> F:
    if type(value) is F:
        return value
    if type(value) is int:
        return F(value)
    raise TypeError("expected an integer or Fraction")


@dataclass(frozen=True, slots=True)
class Q:
    re: F = F(0)
    im: F = F(0)

    def __post_init__(self):
        object.__setattr__(self, "re", rational(self.re))
        object.__setattr__(self, "im", rational(self.im))

    def __add__(self, other):
        b = scalar(other)
        return Q(self.re + b.re, self.im + b.im)

    __radd__ = __add__

    def __neg__(self):
        return Q(-self.re, -self.im)

    def __sub__(self, other):
        return self + (-scalar(other))

    def __rsub__(self, other):
        return scalar(other) + (-self)

    def __mul__(self, other):
        b = scalar(other)
        if not self or not b:
            return ZERO
        return Q(self.re * b.re - self.im * b.im,
                 self.re * b.im + self.im * b.re)

    __rmul__ = __mul__

    def __truediv__(self, divisor):
        if isinstance(divisor, Q):
            return (self * divisor.conj()) / divisor.norm2()
        d = rational(divisor)
        return Q(self.re / d, self.im / d)

    def __rtruediv__(self, other):
        return scalar(other) / self

    def __bool__(self):
        return bool(self.re or self.im)

    def conj(self):
        return Q(self.re, -self.im)

    def real(self):
        require(self.im == 0, "expected a real scalar")
        return self.re

    def norm2(self):
        return self.re ** 2 + self.im ** 2


ZERO = Q()
ONE = Q(1)
I = Q(0, 1)
Matrix = tuple[tuple[Q, ...], ...]


def scalar(value):
    return value if isinstance(value, Q) else Q(value)


def matrix(rows) -> Matrix:
    a = tuple(tuple(map(scalar, row)) for row in rows)
    require(bool(a and a[0]) and all(len(row) == len(a[0]) for row in a),
            "empty or ragged matrix")
    return a


def tabulate(m: int, n: int, entry: Callable) -> Matrix:
    return matrix(tuple(entry(i, j) for j in range(n)) for i in range(m))


def eye(n):
    return tabulate(n, n, lambda i, j: ONE if i == j else ZERO)


def unit(n, r, c):
    require(0 <= r < n and 0 <= c < n, "matrix unit out of bounds")
    return tabulate(n, n, lambda i, j: ONE if (i, j) == (r, c) else ZERO)


def transpose(a):
    return tuple(zip(*a, strict=True))


def adj(a):
    return tuple(tuple(z.conj() for z in row) for row in transpose(a))


def scale(factor, a):
    z = scalar(factor)
    return tuple(tuple(z * x for x in row) for row in a)


def add(*terms):
    require(bool(terms), "empty matrix sum")
    return tuple(tuple(sum(col, ZERO) for col in zip(*rows, strict=True))
                 for rows in zip(*terms, strict=True))


def mul(a, b):
    require(len(a[0]) == len(b), "incompatible matrix product")
    columns = transpose(b)
    return tuple(tuple(sum((x * y for x, y in zip(row, col, strict=True) if x and y),
                           ZERO) for col in columns) for row in a)


def sandwich(k, a):
    return mul(mul(k, a), adj(k))


def square(a, size=None):
    require(bool(a) and (size is None or len(a) == size)
            and all(len(row) == len(a) for row in a), "expected square matrix")


def trace(a):
    square(a)
    return sum((row[i] for i, row in enumerate(a)), ZERO)


def outer(vector):
    v = matrix([vector])
    return mul(transpose(v), adj(transpose(v)))


def pure(vector):
    p = outer(vector)
    norm = trace(p).real()
    require(norm > 0, "zero ray")
    return scale(1 / norm, p)


def trace_b(a, m, n):
    require(m > 0 and n > 0, "bad tensor shape")
    square(a, m*n)
    return tabulate(m, m, lambda i, j: sum(
        (a[i*n + k][j*n + k] for k in range(n)), ZERO))


def pt(a, m, n):
    require(m > 0 and n > 0, "bad tensor shape")
    square(a, m*n)
    return tabulate(m*n, m*n, lambda i, j:
                    a[(i // n)*n + j % n][(j // n)*n + i % n])


class NotPSD(ValueError):
    """First obstruction in Hermitian elimination."""

    def __init__(self, index, pivot):
        self.index = index
        self.pivot = pivot
        reason = "negative pivot" if pivot < 0 else "coupled zero pivot"
        super().__init__(f"{reason} at {index} ({pivot})")


def check_ldl(a, lower, pivots):
    n = len(a)
    square(a)
    square(lower, n)
    require(n == len(pivots), "factor shape")
    require(all(type(d) is F and d >= 0 for d in pivots), "invalid diagonal")
    require(all(lower[i][i:] == eye_row[i:] for i, eye_row in enumerate(eye(n))),
            "factor must be unit lower triangular")
    ld = tabulate(n, n, lambda i, j: lower[i][j] * pivots[j])
    require(mul(ld, adj(lower)) == a, "LDL reconstruction failed")


def ldl(a):
    """Hermitian LDL*. A zero pivot is legal only for a zero residual column."""
    square(a)
    a = matrix(a)
    require(a == adj(a), "matrix is not Hermitian")
    n = len(a)
    lower = [list(row) for row in eye(n)]
    pivots = []
    for j in range(n):
        residual = []
        for i in range(j, n):
            correction = sum((lower[i][r] * pivots[r] * lower[j][r].conj()
                              for r in range(j)), ZERO)
            residual.append(a[i][j] - correction)
        d = residual[0].real()
        if d < 0 or (d == 0 and any(residual[1:])):
            raise NotPSD(j, d)
        pivots.append(d)
        if d:
            for i in range(j + 1, n):
                lower[i][j] = residual[i - j] / d
    lower = matrix(lower)
    check_ldl(a, lower, pivots)
    return {"L": lower, "d": tuple(pivots)}


def obstruction(a):
    try:
        ldl(a)
    except NotPSD as err:
        return {"index": err.index, "pivot": err.pivot}
    raise ValueError("expected an indefinite matrix")


def density(a):
    require(trace(a) == ONE, "density operator must have trace one")
    return ldl(a)


def eigenvalue(a, vector, value):
    v = transpose(matrix([vector]))
    require(any(row[0] for row in v), "zero eigenvector")
    require(mul(a, v) == scale(value, v), "eigenpair mismatch")
    return mul(adj(v), mul(a, v))[0][0].real()
