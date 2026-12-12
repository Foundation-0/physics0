"""A binary32 collision across both the CHSH and Gram boundaries."""

from copy import deepcopy
from fractions import Fraction as Q
from itertools import permutations
from math import prod


def check(condition, message):
    if not condition:
        raise ValueError(message)


def encode(x):
    """Nearest binary32, ties to even. Only positive normal results are needed."""
    check(x > 0, "unsigned normal required")
    e = x.numerator.bit_length() - x.denominator.bit_length()
    if x < Q(2) ** e:
        e -= 1
    scaled = x * Q(2) ** (23 - e)
    k, rest = divmod(scaled.numerator, scaled.denominator)
    if 2 * rest > scaled.denominator or (2 * rest == scaled.denominator and k % 2):
        k += 1
    word = ((e + 126) << 23) + k
    check(1 << 23 <= word < 255 << 23, "outside normal range")
    return word


def decode(word):
    check(1 << 23 <= word < 255 << 23, "invalid normal")
    return ((1 << 23) + word % (1 << 23)) * Q(2) ** ((word >> 23) - 150)


def steps(t, r, nearest):
    """Apply rounding to inputs and every operation, including each square."""
    x, y = nearest(t), nearest(r)
    check(x == y, "expected a collision")
    # S = (x+x) + (x+y), and both Schur diagonals are 1-2*x*x.
    # The off-diagonal is zero by cancellation of identical products.
    s = nearest(nearest(x + x) + nearest(x + y))
    square = nearest(s * s)
    p = nearest(x * x)
    schur = nearest(1 - nearest(p + p))
    return square, nearest(schur * schur)


def generate():
    cases = []
    for a, b in ((70710677, 70710677), (70710679, 70710676)):
        t, r = Q(a, 10**8), Q(b, 10**8)
        words = []

        def nearest(value):
            word = encode(value)
            words.append(f"{word:08x}")
            return decode(word)

        s2, det = steps(t, r, nearest)
        cases.append({
            "correlators": list(map(str, (t, t, t, -r))),
            "S_squared": str((3*t + r)**2),
            "det": str((1 - 2*t*t)*(1 - t*t - r*r) - (t*t - t*r)**2),
            "binary32": {"words": words, "S_squared": str(s2), "det": str(det)},
        })
    return cases


def determinant(g):
    """Leibniz formula, independent of the Schur complement calculation."""
    total = 0
    for p in permutations(range(4)):
        inversions = sum(x > y for i, x in enumerate(p) for y in p[i+1:])
        total += (-1)**inversions * prod(g[i][j] for i, j in enumerate(p))
    return total


def verify(data):
    check(len(data) == 2, "need both sides of the boundary")
    for i, case in enumerate(data):
        a, b, c, d = map(Q, case["correlators"])
        check(0 < a == b == c < 1 and -1 < d < 0, "invalid correlators")
        g = [[1, 0, a, b], [0, 1, c, d], [a, c, 1, 0], [b, d, 0, 1]]
        s2 = (a + b + c - d)**2
        det = determinant(g)
        check(Q(case["S_squared"]) == s2 and Q(case["det"]) == det, "exact values")
        if i == 0:
            check(s2 < 8 and 1 - a*a - c*c > 0 and det > 0, "inside control")
        else:
            check(s2 > 8 and 1 - a*a - c*c < 0 and det < 0, "outside witness")

        # Certify rounding via adjacent representable midpoints, independently
        # of the bit-length and integer-division implementation of encode.
        rounded = case["binary32"]
        trace = iter(rounded["words"])

        def nearest(value):
            entry = next(trace, None)
            check(type(entry) is str and len(entry) == 8, "missing word")
            w = int(entry, 16)
            v = decode(w)
            lo, hi = decode(w - 1) + v, v + decode(w + 1)
            check(lo < 2*value < hi or (w % 2 == 0 and 2*value in (lo, hi)),
                  "round-to-nearest interval")
            return v

        result = steps(a, -d, nearest)
        check(next(trace, None) is None, "trailing words")
        check(result == (Q(rounded["S_squared"]), Q(rounded["det"])), "rounded values")
        check(result == (8 - Q(1, 2**21), Q(1, 2**48)), "false acceptance")
    check(data[0]["binary32"] == data[1]["binary32"], "different traces")


def mutations(data):
    for field in ("S_squared", "det", "correlators", "binary32"):
        changed = deepcopy(data)
        changed[1][field] = deepcopy(data[0][field])
        if field == "binary32":
            changed[1][field]["words"][0] = "3f3504f4"
        yield "outside " + field, changed
    changed = deepcopy(data)
    changed[0]["binary32"]["det"] = "0"
    yield "rounded determinant", changed
