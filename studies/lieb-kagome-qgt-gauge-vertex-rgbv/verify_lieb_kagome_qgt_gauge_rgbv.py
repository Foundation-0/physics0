#!/usr/bin/env python3
"""Independent exact checks for the Lieb/Kagome QGT and RGBV study.

Only integer and Fraction arithmetic is used. The program has no third-party
imports and no floating point operations. Every failure raises ValueError
with a stable message.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import product
import sys


class CheckFailure(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise CheckFailure(message)


def F(value):
    return value if isinstance(value, Fraction) else Fraction(value)


class G:
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = F(re)
        self.im = F(im)

    def __add__(self, other):
        return G(self.re + other.re, self.im + other.im)

    def __neg__(self):
        return G(-self.re, -self.im)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        return G(self.re * other.re - self.im * other.im,
                 self.re * other.im + self.im * other.re)

    def conj(self):
        return G(self.re, -self.im)

    def scale(self, scalar):
        scalar = F(scalar)
        return G(self.re * scalar, self.im * scalar)

    def norm(self):
        return self.re * self.re + self.im * self.im

    def zero(self):
        return self.re == 0 and self.im == 0


Z = G(0)
ONE = G(1)


def dot(u, v):
    result = Z
    for a, b in zip(u, v):
        result = result + a.conj() * b
    return result


def qgt(u, x, y):
    n = dot(u, u).re
    ux = dot(u, x)
    uy = dot(u, y)
    hxx = n * dot(x, x).re - ux.norm()
    hyy = n * dot(y, y).re - uy.norm()
    hxy = dot(x, y).scale(n) - ux.conj() * uy
    detq = hxx * hyy - hxy.norm()
    detg = hxx * hyy - hxy.re * hxy.re
    return n, hxx, hyy, hxy, detq, detg


def vec2(coords):
    return (G(coords[0], coords[1]), G(coords[2], coords[3]))


def embed3(v):
    return (Z, v[0], v[1])


def coordinate_cases():
    fixed = [
        (1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 1, 0),
        (1, 0, 2, 0, 0, 0, 1, 0, 1, 0, -1, 0),
        (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
        (1, 1, -1, 0, 0, 1, 1, -1, 1, 0, 0, 1),
    ]
    state = 17
    generated = []
    for _ in range(192):
        coords = []
        for _ in range(12):
            state = (1103515245 * state + 12345) % (2 ** 31)
            coords.append(state % 5 - 2)
        generated.append(tuple(coords))
    return fixed + generated


def check_family_a():
    cases = coordinate_cases()
    normalized = 0
    for coords in cases:
        u = vec2(coords[0:4])
        x = vec2(coords[4:8])
        y = vec2(coords[8:12])
        n, hxx, hyy, hxy, detq, detg = qgt(u, x, y)
        require(detq == 0, "A detQ identity")
        require(detg == hxy.im * hxy.im, "A detg/Fhalf identity")
        require((detg == 0) == (hxy.im == 0), "A detg zero iff curvature zero")
        if all(coords[i] == 0 for i in (1, 3, 5, 7, 9, 11)):
            require(hxy.im == 0 and detg == 0, "A real slice")
        u3, x3, y3 = embed3(u), embed3(x), embed3(y)
        require(qgt(u3, x3, y3)[4] == 0, "A Lieb CP1 embedding")
        if n != 0 and normalized < 40:
            n2 = n * n
            qxx = hxx / n2
            qyy = hyy / n2
            qxy_re = hxy.re / n2
            qxy_im = hxy.im / n2
            normalized_detq = qxx * qyy - (qxy_re * qxy_re + qxy_im * qxy_im)
            normalized_detg = qxx * qyy - qxy_re * qxy_re
            require(normalized_detq == 0, "A normalized detQ")
            require(normalized_detg == qxy_im * qxy_im, "A normalized detg")
            normalized += 1
    u = vec2((1, 0, 0, 1))
    x = vec2((1, 0, 0, 0))
    y = vec2((0, 0, 1, 0))
    n, hxx, hyy, hxy, detq, detg = qgt(u, x, y)
    require((detg, detq, hxy.im) == (1, 0, 1), "A complex witness")
    require(detg / (n * n * n * n) == Fraction(1, 16), "A complex normalized witness")
    require(hxy.im / (n * n) == Fraction(1, 4), "A complex curvature witness")
    return len(cases), normalized


def quad(q0, b, a, s):
    return q0 + 2 * b * s + a * s * s


def quad_ratnum(q0, b, a, n, d):
    return q0 * d * d + 2 * b * n * d + a * n * n


def quad_fraction(q0, b, a, s):
    s = F(s)
    return F(q0) + 2 * F(b) * s + F(a) * s * s


def check_family_b():
    cases = 0
    for a, b, q0, s, t in product(range(-2, 4), range(-3, 4), (-2, 0, 3), range(-3, 4), range(-3, 4)):
        f = quad(q0, b, a, s)
        require(a * f == (a * s + b) ** 2 + (a * q0 - b * b), "B complete square")
        if a * t + b == 0:
            require(f - quad(q0, b, a, t) == a * (s - t) ** 2, "B vertex difference")
            if a >= 0:
                require(quad(q0, b, a, t) <= f, "B integer minimum")
        stationary = all(quad(q0, b, a, t + k) - quad(q0, b, a, t) == a * k * k
                         for k in range(-2, 3))
        require(stationary == (a * t + b == 0), "B stationary iff")
        cases += 1
    for a, b, q0, t in product((1, 2, 3), range(-3, 4), (-1, 4), range(-2, 3)):
        cross = a * t + b
        if cross == 0:
            for n, d in product(range(-3, 4), range(1, 4)):
                require(quad(q0, b, a, t) * d * d <= quad_ratnum(q0, b, a, n, d),
                        "B rational minimum")
        else:
            vertex = Fraction(-b, a)
            require(quad_fraction(q0, b, a, vertex) < quad_fraction(q0, b, a, t),
                    "B rational counterexample")
        cases += 1
    q0, a, tau = 7, 2, 3
    b = a * tau
    require(quad(q0, b, a, -tau) < quad(q0, b, a, tau), "B corrected minus tau sign")
    for s in range(-5, 6):
        require(quad(q0, b, a, s - tau) == (q0 - a * tau * tau) + a * s * s,
                "B embedding cross free")
        require(quad(q0, b, a, s - tau) == quad(q0, b, a, -s - tau),
                "B embedding evenness")
    require(Fraction(-6, 2) == -3 and 2 * (-3) + 6 == 0, "B exact vertex division")
    return cases


def vdot(u, v):
    return sum(a * b for a, b in zip(u, v))


def vnorm(u):
    return vdot(u, u)


def metric(u, i, j):
    w = [x * x for x in u]
    n = sum(w)
    if i == j:
        return w[i] * n - w[i] * w[i]
    return -w[i] * w[j]


def metric_matrix(u):
    return [[metric(u, i, j) for j in range(3)] for i in range(3)]


def metric_det(u):
    m = metric_matrix(u)
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def metric_minor(u):
    m = metric_matrix(u)
    return m[0][0] * m[1][1] - m[0][1] * m[1][0]


def q3(u, x, y):
    n = vnorm(u)
    hxx = n * vdot(x, x) - vdot(u, x) ** 2
    hyy = n * vdot(y, y) - vdot(u, y) ** 2
    hxy = n * vdot(x, y) - vdot(u, x) * vdot(u, y)
    return hxx * hyy - hxy * hxy


def rank_fraction(matrix):
    a = [[F(value) for value in row] for row in matrix]
    rank = 0
    for col in range(3):
        pivot = next((r for r in range(rank, 3) if a[r][col] != 0), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        divisor = a[rank][col]
        a[rank] = [value / divisor for value in a[rank]]
        for r in range(3):
            if r != rank and a[r][col] != 0:
                factor = a[r][col]
                a[r] = [x - factor * y for x, y in zip(a[r], a[rank])]
        rank += 1
    return rank


def check_family_c():
    cases = 0
    for u in product(range(-2, 3), repeat=3):
        m = metric_matrix(u)
        for i in range(3):
            require(sum(m[i]) == 0, "C metric kernel")
        require(metric_det(u) == 0, "C metric determinant")
        a, b, c = u
        expected_minor = (a * a) * (b * b) * (a * a + b * b + c * c) * (c * c)
        require(metric_minor(u) == expected_minor, "C minor formula")
        if u != (0, 0, 0):
            expected_rank = sum(x != 0 for x in u) - 1
            require(rank_fraction(m) == expected_rank, "C exact rank law")
        cases += 1
    for b, c in product(range(-3, 4), range(-3, 4)):
        u = (0, b, c)
        m = metric_matrix(u)
        direction = (0, 1, -1)
        scale = b * b * c * c
        for i, j in product(range(3), repeat=2):
            require(m[i][j] == scale * direction[i] * direction[j], "C Lieb outer form")
        require(metric_minor(u) == 0, "C Lieb minor")
        if b != 0 and c != 0:
            require(m[1][1] != 0 and rank_fraction(m) == 1, "C Lieb rank one")
    u = (-28, -60, 80)
    x = (-117, -45, 120)
    y = (96, -80, 0)
    require(all(value != 0 for value in u), "C Kagome active components")
    require(q3(u, x, y) == 194795274240000 and q3(u, x, y) > 0, "C Kagome detQ witness")
    expected = [[7840000, -2822400, -5017600],
                [-2822400, 25862400, -23040000],
                [-5017600, -23040000, 28057600]]
    require(metric_matrix(u) == expected, "C Kagome metric matrix")
    require(rank_fraction(expected) == 2 and metric_det(u) == 0, "C Kagome rank two")
    require(25 * (15 * 15 + 20 * 20 + 24 * 24) - 2 * 15 * 20 * 24 == 25 ** 3,
            "C Kagome cosine identity")
    require(q3((0, 50, -78), (0, 0, 52), (0, -60, 0)) == 0, "C Lieb QGT contrast")
    return cases


def rgbv(x, y):
    g = x * x + y * y
    b = x * x - y * y
    r = 2 * x * y
    return g, b, r


def qd_add(x, y):
    return x[0] + y[0], x[1] + y[1]


def qd_sub(x, y):
    return x[0] - y[0], x[1] - y[1]


def qd_scale(x, c):
    c = F(c)
    return x[0] * c, x[1] * c


def qd_mul(x, y, s):
    a, b = x
    c, d = y
    return a * c + b * d, a * d + b * c + b * d * F(s)


def q2_mul(x, y):
    a, b = x
    c, d = y
    return a * c + 2 * b * d, a * d + b * c


def q2_scale(x, c):
    c = F(c)
    return x[0] * c, x[1] * c


def q2_pow(x, n):
    result = (F(1), F(0))
    for _ in range(n):
        result = q2_mul(result, x)
    return result


def check_family_d():
    cases = 0
    for x, y in product(range(-20, 21), repeat=2):
        g, b, r = rgbv(x, y)
        require(r * r + b * b == g * g, "D null cone")
        require(g * b == x ** 4 - y ** 4, "D GB identity")
        require(g ** 4 - b * b * g * g - (r * g) ** 2 == 0, "D universal quartic")
        cases += 1
    satisfying = 0
    for x, y, s in product(range(-4, 5), range(-4, 5), range(-8, 9)):
        g, b, r = rgbv(x, y)
        hr = r * g == s or r * g == -s
        hb = b == s or b == -s
        if hr and hb:
            satisfying += 1
            require(g ** 4 - s * s * g * g - s * s == 0, "D signed quartic")
            require((x, y, s) == (0, 0, 0), "D signed hypothesis collapse")
    require(satisfying == 1, "D signed hypothesis witness count")
    for s in range(1, 7):
        delta = (F(0), F(1))
        y1 = qd_mul((F(s), F(0)), delta, s)
        y2 = qd_scale(qd_sub(delta, (F(s), F(0))), -s)
        for y in (y1, y2):
            residual = qd_sub(qd_mul(y, y, s),
                              qd_add(qd_scale(y, s * s), (F(s * s), F(0))))
            require(residual == (0, 0), "D metallic root")
        r2 = qd_scale(qd_sub(delta, (F(s), F(0))), s)
        require(y1 == qd_add((F(s * s), F(0)), r2), "D metallic null cone")
        p = -s * s
        q = -s * s
        require(16 * q * (p * p - 4 * q) ** 2 == -16 * s ** 6 * (s * s + 4) ** 2,
                "D quartic discriminant")
    require(all(2 * s * s != 1 for s in range(-100, 101)), "D no integer purple crossing")
    crossing_s = (F(0), Fraction(1, 2))
    crossing_g = (F(1), F(0))
    require(q2_scale(q2_mul(crossing_s, crossing_s), 2) == (F(1), F(0)),
            "D real purple crossing")
    quartic = q2_pow(crossing_g, 4)
    quartic = (quartic[0] - q2_mul(q2_mul(crossing_s, crossing_s), q2_pow(crossing_g, 2))[0] - q2_mul(crossing_s, crossing_s)[0],
               quartic[1] - q2_mul(q2_mul(crossing_s, crossing_s), q2_pow(crossing_g, 2))[1] - q2_mul(crossing_s, crossing_s)[1])
    require(quartic == (0, 0), "D real purple quartic")
    for p, q, g in product(range(-2, 3), range(-2, 3), (-1, 1)):
        if 2 * p * p == q * q and g * g == 1:
            require(q * q * g ** 4 - p * p * g * g - p * p == 0, "D cleared crossing")
    return cases, satisfying


def check_mutations():
    traps = 0
    u = vec2((1, 0, 0, 1))
    x = vec2((1, 0, 0, 0))
    y = vec2((0, 0, 1, 0))
    n, hxx, hyy, hxy, detq, detg = qgt(u, x, y)
    require(detg + hxy.im * hxy.im != 0, "mutation A curvature sign escaped")
    traps += 1
    require(any(quad(7, 6, 2, s) != (2 * s + 6) ** 2 + (2 * 7 + 36)
                for s in range(-3, 4)), "mutation B square sign escaped")
    traps += 1
    require(quad(7, 6, 2, 3) != quad(7, 6, 2, -3), "mutation B plus tau escaped")
    traps += 1
    mutated_matrix = metric_matrix((1, 2, 3))
    mutated_matrix[0][0] += 1
    require(any(sum(row) != 0 for row in mutated_matrix),
            "mutation C kernel entry escaped")
    traps += 1
    require(metric_minor((1, 2, 3)) != (1 * 1) * (2 * 2) * (1 * 1 + 2 * 2 + 3 * 3),
            "mutation C missing factor escaped")
    traps += 1
    require(rank_fraction(metric_matrix((-28, -60, 80))) != 1,
            "mutation C Kagome rank escaped")
    traps += 1
    g, b, r = rgbv(2, 1)
    require(r * r - b * b != g * g, "mutation D cone sign escaped")
    traps += 1
    require(g ** 4 - b * b * g * g != 0, "mutation D missing quartic term escaped")
    traps += 1
    wrong_s = (F(0), F(1))
    require(q2_scale(q2_mul(wrong_s, wrong_s), 2) != (F(1), F(0)),
            "mutation D crossing denominator escaped")
    traps += 1
    return traps


def main():
    a_cases, normalized = check_family_a()
    b_cases = check_family_b()
    c_cases = check_family_c()
    d_cases, satisfying = check_family_d()
    traps = check_mutations()
    lines = [
        "LIEB_KAGOME_QGT_GAUGE_RGBV_EXACT_VERIFIER",
        "PASS family_A cases=%d normalized=%d" % (a_cases, normalized),
        "PASS family_B cases=%d" % b_cases,
        "PASS family_C cases=%d" % c_cases,
        "PASS family_D cases=%d signed_witnesses=%d" % (d_cases, satisfying),
        "PASS mutation_traps=%d" % traps,
        "SUMMARY failures=0",
    ]
    digest = sha256("\n".join(lines).encode("utf-8")).hexdigest()
    lines.append("RESULT_SHA256=" + digest)
    sys.stdout.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except CheckFailure as exc:
        sys.stderr.write("FAIL " + str(exc) + "\n")
        sys.exit(1)
