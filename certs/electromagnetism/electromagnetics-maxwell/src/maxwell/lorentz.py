"""Rational proper Lorentz transformations in coordinates (ct, x, y, z)."""

from fractions import Fraction as Q
from itertools import permutations
from math import isqrt


def _q(x):
    if type(x) not in (int, Q):
        raise TypeError("an integer or Fraction is required")
    return Q(x)


def _vector(v):
    x, y, z = v
    return _q(x), _q(y), _q(z)


def _speed(c):
    c = _q(c)
    if c <= 0:
        raise ValueError("c must be positive")
    return c


def _dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True)), Q(0))


def _cross(a, b):
    x, y, z = a
    u, v, w = b
    return y * w - z * v, z * u - x * w, x * v - y * u


def _matrix(rows):
    matrix = tuple(tuple(_q(x) for x in row) for row in rows)
    if len(matrix) != 4 or any(len(row) != 4 for row in matrix):
        raise ValueError("expected a 4 by 4 matrix")
    return matrix


def _transpose(a):
    return tuple(zip(*a, strict=True))


def _product(a, b):
    columns = _transpose(b)
    return tuple(tuple(_dot(row, col) for col in columns) for row in a)


def _determinant(a):
    result = Q(0)
    for p in permutations(range(4)):
        term = Q(1)
        for i, j in enumerate(p):
            term *= a[i][j]
            if sum(k > j for k in p[:i]) % 2:
                term = -term
        result += term
    return result


_SIGN = (1, -1, -1, -1)
_METRIC = tuple(tuple(s if i == j else 0 for j in range(4)) for i, s in enumerate(_SIGN))


def _proper(matrix):
    m = _matrix(matrix)
    if _product(_product(_transpose(m), _METRIC), m) != _METRIC:
        raise ValueError("transformation does not preserve the metric")
    if m[0][0] < 1 or _determinant(m) != 1:
        raise ValueError("expected a proper orthochronous transformation")
    return m


def parameters(t):
    """Return beta and gamma from t = tanh(rapidity / 2)."""
    t = _q(t)
    if abs(t) >= 1:
        raise ValueError("t must lie strictly between -1 and 1")
    return 2 * t / (1 + t * t), (1 + t * t) / (1 - t * t)


def boost_vector(beta):
    """Construct a pure boost from v/c when its Lorentz factor is rational."""
    beta = _vector(beta)
    speed2 = _dot(beta, beta)
    if speed2 >= 1:
        raise ValueError("boost speed must be below c")
    gamma2 = 1 / (1 - speed2)
    gamma = Q(isqrt(gamma2.numerator), isqrt(gamma2.denominator))
    if gamma * gamma != gamma2:
        raise ValueError("this boost has irrational gamma")
    mixed = tuple(-gamma * x for x in beta)
    scale = gamma2 / (gamma + 1)
    rows = [(gamma, *mixed)]
    for i, u in enumerate(beta):
        spatial = tuple(int(i == j) + scale * u * v for j, v in enumerate(beta))
        rows.append((mixed[i], *spatial))
    return tuple(rows)


def _axis(axis):
    if type(axis) is not int or axis not in range(3):
        raise ValueError("axis must be 0, 1 or 2")
    return axis


def boost(axis, t):
    """Return the coordinate boost along x, y or z (axis 0, 1 or 2)."""
    axis = _axis(axis)
    beta, gamma = parameters(t)
    m = boost_vector(tuple(beta if i == axis else 0 for i in range(3)))
    if m[0][0] != gamma:
        raise ArithmeticError("inconsistent Lorentz factor")
    return m


def rotation(axis, t):
    """Return a right-handed spatial rotation with t = tan(angle / 2)."""
    axis = _axis(axis)
    t = _q(t)
    cos = (1 - t * t) / (1 + t * t)
    sin = 2 * t / (1 + t * t)
    i, j = (axis + 1) % 3 + 1, (axis + 2) % 3 + 1
    m = [[Q(int(a == b)) for a in range(4)] for b in range(4)]
    m[i][i] = m[j][j] = cos
    m[i][j], m[j][i] = -sin, sin
    return tuple(map(tuple, m))


def tensor(e, b, c=1):
    """Contravariant F with F^(0i) = -E_i/c and F^(12) = -B_z."""
    c = _speed(c)
    x, y, z = (u / c for u in _vector(e))
    u, v, w = _vector(b)
    return ((Q(0), -x, -y, -z), (x, Q(0), -w, v),
            (y, w, Q(0), -u), (z, -v, u, Q(0)))


def _antisymmetric(f):
    f = _matrix(f)
    if any(f[i][j] != -f[j][i] for i in range(4) for j in range(i + 1)):
        raise ValueError("field tensor must be antisymmetric")
    return f


def fields(f, c=1):
    """Decode E and B from an antisymmetric tensor."""
    f = _antisymmetric(f)
    c = _speed(c)
    return tuple(c * row[0] for row in f[1:]), (f[3][2], f[1][3], f[2][1])


def transform(f, matrix):
    """Transform F by congruence, validating the spacetime orientation."""
    m = _proper(matrix)
    return _product(_product(m, _antisymmetric(f)), _transpose(m))


def invariants(e, b, c=1):
    """Return E² - c² B² and E dot B."""
    e, b, c = _vector(e), _vector(b), _speed(c)
    return _dot(e, e) - c * c * _dot(b, b), _dot(e, b)


def tensor_invariants(f, c=1):
    """Recover the invariants from the metric contraction and Pfaffian."""
    f, c = _antisymmetric(f), _speed(c)
    contraction = sum(_SIGN[i] * _SIGN[j] * f[i][j] ** 2
                      for i in range(4) for j in range(4))
    pf = f[0][1] * f[2][3] - f[0][2] * f[1][3] + f[0][3] * f[1][2]
    return -c * c * contraction / 2, c * pf


def classify(e, b, c=1):
    """Distinguish balanced non-null fields and the zero field as well."""
    e, b = _vector(e), _vector(b)
    i1, i2 = invariants(e, b, c)
    if i1:
        return "electric-like" if i1 > 0 else "magnetic-like"
    if i2:
        return "balanced"
    return "null" if any(e + b) else "zero"


def reduce_frame(e, b, c=1):
    """Find the perpendicular boost to a pure field, if rational."""
    e, b, c = _vector(e), _vector(b), _speed(c)
    i1, i2 = invariants(e, b, c)
    if i2 or not i1:
        raise ValueError("reduction requires I2 = 0 and I1 nonzero")
    scale = c / max(_dot(e, e), c * c * _dot(b, b))
    m = boost_vector(tuple(scale * x for x in _cross(e, b)))
    ep, bp = fields(transform(tensor(e, b, c), m), c)
    if any(bp if i1 > 0 else ep):
        raise ArithmeticError("frame reduction failed")
    return m


def _csv(values):
    return ",".join(map(str, values))


def _case(name, e, b, moves, c=1):
    start = f = tensor(e, b, c)
    composite = boost(0, 0)
    target = invariants(e, b, c)
    for move in moves:
        f = transform(f, move)
        composite = _product(move, composite)
        ep, bp = fields(f, c)
        if tensor_invariants(f, c) != target or invariants(ep, bp, c) != target:
            raise ArithmeticError("field invariant changed")
    if f != transform(start, composite):
        raise ArithmeticError("composite transformation disagrees")
    ep, bp = fields(f, c)
    return {
        "id": "lorentz-" + name, "kind": "lorentz", "c": str(c),
        "e": _csv(e), "b": _csv(b), "e_prime": _csv(ep), "b_prime": _csv(bp),
        "matrix": _csv(x for row in composite for x in row), "steps": len(moves),
        "classification": classify(e, b, c), "i1": str(target[0]), "i2": str(target[1]),
    }


def _cancellation():
    t = Q(999999, 1000000)
    beta, gamma = parameters(t)
    e, b = (0, Q(65537, 512), 0), (0, 0, Q(-65535, 512))
    row = _case("cancellation", e, b, [boost(0, t)])
    # Use correctly rounded matrix entries and exactly representable input fields.
    g, gb = float(gamma), float(gamma * beta)
    y = g * float(e[1]) - gb * float(b[2])
    z = g * float(b[2]) - gb * float(e[1])
    approximate = y * y - z * z
    if row["i1"] != "1" or approximate != 0.0:
        raise ArithmeticError("expected cancellation in binary64")
    row.update(t=str(t), beta=str(beta), gamma=str(gamma), binary64_i1=approximate.hex())
    return row


def records():
    """Produce exact transformation witnesses and explicit speed obstructions."""
    sequence = [boost(0, Q(1, 3)), rotation(2, Q(-2, 5)), boost(1, Q(-3, 7)),
                rotation(0, Q(7, 4)), boost(2, Q(1, 8)), rotation(1, Q(1, 2))]
    rows = [
        _case("null", (0, 3, 0), (0, 0, 2), sequence, Q(3, 2)),
        _case("balanced", (1, 2, 3), (3, 2, 1), sequence),
        _case("mixed", (1, Q(-2, 3), 3), (-3, 5, Q(2, 7)), sequence * 3, Q(4, 3)),
    ]
    for name, e, b in (("electric", (3, 4, 0), (0, 0, 2)),
                       ("magnetic", (0, 0, 6), (3, 4, 0))):
        c = 2
        rows.append(_case(name, e, b, [reduce_frame(e, b, c)], c))
    rows.append(_cancellation())
    for i, beta in enumerate((-1, 1, Q(-1001, 1000), Q(1001, 1000))):
        try:
            boost_vector((beta, 0, 0))
        except ValueError:
            rows.append({"id": f"lorentz-invalid-{i}", "kind": "invalid-boost",
                         "beta": str(beta), "outcome": "rejected"})
        else:
            raise ArithmeticError("a boost reached or exceeded c")
    return rows
