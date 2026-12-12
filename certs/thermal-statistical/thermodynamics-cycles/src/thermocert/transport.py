"""Two entropy-conjugate forces, with equal time-reversal parity."""

from fractions import Fraction as Q


KINDS = frozenset(("onsager", "casimir"))
_BASE = {"l11", "l12", "l21", "l22", "x1", "x2"}
_REVERSE = {"field", "m11", "m12", "m21", "m22"}


def _direction(a, b, d):
    """Return a rational negative direction of a non-PSD symmetric form."""
    if a < 0:
        return Q(1), Q(0)
    if d < 0:
        return Q(0), Q(1)
    if a > 0:
        return -b / a, Q(1)
    # Zero first pivot and nonzero off-diagonal.
    return -(d + 1) / (2 * b), Q(1)


def evaluate(kind: str, inputs: dict[str, Q]) -> dict[str, Q | str]:
    """Classify a response, including an explicit witness if dissipation fails."""
    if type(kind) is not str or kind not in KINDS or type(inputs) is not dict:
        raise ValueError("unknown transport model")
    names = _BASE if kind == "onsager" else _BASE | _REVERSE
    if inputs.keys() != names or any(type(v) is not Q for v in inputs.values()):
        raise ValueError("expected the exact rational transport fields")
    a, b, c, d, x, y = (inputs[k] for k in ("l11", "l12", "l21", "l22", "x1", "x2"))
    if kind == "onsager":
        reciprocal = b == c
    else:
        if inputs["field"] == 0:
            raise ValueError("use onsager at zero field")
        reverse = tuple(inputs[k] for k in ("m11", "m12", "m21", "m22"))
        reciprocal = reverse == (a, c, b, d)

    # The skew part can change the currents but cancels from their power.
    h = (b + c) / 2
    det = a * d - h * h
    j1, j2 = a * x + b * y, c * x + d * y
    sigma = j1 * x + j2 * y
    psd = a >= 0 and d >= 0 and det >= 0
    pd = psd and det > 0
    status = "positive_definite" if pd else "semidefinite"
    if not psd:
        status = "negative_production"
    if not reciprocal:
        status = "reciprocity_violation"
    out = dict(status=status, reciprocal="yes" if reciprocal else "no",
               symmetric_det=det, symmetric_offdiag=h, j1=j1, j2=j2, sigma=sigma)
    if a != 0 or h == 0:
        multiplier = h / a if a else Q(0)
        second = d - multiplier * h
        out.update(d1=a, ell=multiplier, d2=second)
        if (a * multiplier != h or a * second != det or
                a * (x + multiplier * y) ** 2 + second * y ** 2 != sigma):
            raise ArithmeticError("inconsistent LDL factorization")
    if not psd:
        u, v = _direction(a, h, d)
        negative = u * (a * u + b * v) + v * (c * u + d * v)
        if negative >= 0:
            raise ArithmeticError("missing negative direction")
        out.update(witness_x1=u, witness_x2=v, witness_sigma=negative)
    elif sigma < 0:
        raise ArithmeticError("dissipation failed for a positive semidefinite form")

    if pd and reciprocal and b == c:
        coupling = b * b / (a * d)
        if not 0 <= coupling < 1:
            raise ArithmeticError("invalid thermoelectric coupling")
        out.update(coupling_squared=coupling, zt=coupling / (1 - coupling))
    return out


def _matrix(a, b, c, d, x, y):
    return dict(zip(("l11", "l12", "l21", "l22", "x1", "x2"),
                    map(Q, (a, b, c, d, x, y)), strict=True))


def near_singular():
    """In both cases X=(-b,a) gives sigma = a det(L)."""
    for a, b, sign in ((11, 7, 1), (7, 15, -1)):
        d = (b * b + Q(sign, 10 ** 16)) / a
        yield _matrix(a, b, b, d, -b, a)


def binary64(inputs):
    """Illustrative rounded calculation, outside the verifier."""
    a, b, c, d, x, y = (float(inputs[k]) for k in ("l11", "l12", "l21", "l22", "x1", "x2"))
    return a * d - b * c, x * (a * x + b * y) + y * (c * x + d * y)


def cases():
    for n in range(-5, 6):
        b = Q(n, 3)
        yield "onsager", _matrix(2, b, b, 3, Q(n, 2), -2)
    for row in ((1, 2, 2, 1, 1, -1), (2, 1, 0, 2, 1, 2), (1, 1, 1, 1, 1, -1),
                (0, 0, 0, 2, 3, 5), (0, 2, 2, 1, 1, 0), (-1, 1, 1, 1, 1, 0),
                (1, 1, 1, -2, 1, 0), (0, 0, 0, 0, 1, 0), (0, -1, -1, 3, 1, 2)):
        yield "onsager", _matrix(*row)
    for state in near_singular():
        yield "onsager", state
    for field in (-2, -1, 1, 2):
        state = _matrix(3, 1 + field, 1 - field, 4, 3, -5)
        state.update(field=Q(field), m11=Q(3), m12=Q(1 - field),
                     m21=Q(1 + field), m22=Q(4))
        yield "casimir", state
        yield "casimir", {**state, "m21": Q(1 - field)}

    # det(L) is positive while its dissipative part is indefinite.
    state = _matrix(1, 5, -1, 1, 1, -1)
    state.update(field=Q(3), m11=Q(1), m12=Q(-1), m21=Q(5), m22=Q(1))
    yield "casimir", state
