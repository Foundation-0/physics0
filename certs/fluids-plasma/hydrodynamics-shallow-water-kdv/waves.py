"""Hirota coefficients over Z[p,q] and rational shock certificates."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations


def require(ok, what):
    if not ok:
        raise ValueError(what)


class Poly:
    """Sparse polynomials in two independent indeterminates."""

    def __init__(self, terms):
        self.terms = {m: a for m, a in terms.items() if a}

    def __add__(self, other):
        result = defaultdict(int, self.terms)
        for m, a in other.terms.items():
            result[m] += a
        return Poly(result)

    def __sub__(self, other):
        return self + (-1 * other)

    def __rmul__(self, n):
        return Poly({m: n * a for m, a in self.terms.items()})

    def __mul__(self, other):
        result = defaultdict(int)
        for (i, j), a in self.terms.items():
            for (k, l), b in other.terms.items():
                result[i + k, j + l] += a * b
        return Poly(result)

    def __pow__(self, n):
        result = ONE
        for _ in range(n):
            result = result * self
        return result

    def derivative(self):
        return Poly({(i - 1, j): i * a for (i, j), a in self.terms.items() if i})


ONE = Poly({(0, 0): 1})
P = Poly({(1, 0): 1})
QVAR = Poly({(0, 1): 1})


def bilinear(pair, interaction=1, dispersion=-1):
    """Clear the tau denominator, collect each exponential independently."""
    p, q = P, QVAR  # p = 2*k_fast, q = 2*k_slow
    scale = (p + q)**2 if pair else ONE
    tau = {(0, 0): scale, (1, 0): scale}
    if pair:
        tau[0, 1] = scale
        tau[1, 1] = interaction * (p - q)**2
    coeff = defaultdict(lambda: Poly({}))
    for (i, j), a in tau.items():
        for (k, l), b in tau.items():
            dx = (i - k) * p + (j - l) * q
            dt = dispersion * ((i - k) * p**3 + (j - l) * q**3)
            coeff[i + k, j + l] += a * b * (dx**4 + dx * dt)
    require(len(coeff) == (9 if pair else 3), "missing exponential")
    for power, residual in coeff.items():
        require(not residual.terms, f"Hirota residual {power}")


def profile(speed_factor=4):
    """z = exp(theta)/(1+exp(theta)), k = inverse length."""
    z, k = P, QVAR

    def dx(f):
        return 2 * k * z * (ONE - z) * f.derivative()

    u = 8 * k**2 * z * (ONE - z)
    velocity = speed_factor * k**2
    hopf = (6 * u - velocity) * dx(u)
    require(bool(hopf.terms), "expected a nonzero dispersionless residual")
    require(not (hopf + dx(dx(dx(u)))).terms, "travelling wave equation")
    require(not (2 * k**2 - u - 2 * k**2 * (ONE - 2 * z)**2).terms,
            "peak of the wave")


def minimum(gap_constant=3):
    """The derivative of -y/(1+a*y^2) has global minimum -1 at y=0."""
    y, a = P, QVAR
    d = ONE + a * y**2
    numerator = y * d.derivative() - d
    gap = a * y**2 * (gap_constant * ONE + a * y**2)
    require(not (numerator + d**2 - gap).terms, "slope lower bound")


def wave(k):
    k = Q(k)
    require(k > 0, "positive wave number")
    speed = 4 * k**2
    return {"kind": "single", "k": str(k), "peak": str(speed / 2),
            "speed": str(speed), "omega": str(-2 * k * speed)}


def collision(k, l):
    k, l = map(Q, (k, l))
    require(k > l > 0, "overtaking requires distinct positive wave numbers")
    a = ((k - l) / (k + l))**2
    require(0 < a < 1 and (1 - a) * (k + l)**2 == 4 * k * l,
            "interaction range")
    # The multiplier of exp(theta_i) goes from 1 to A in the fast
    # frame and A to 1 in the slow frame. Store exp(2*k_i*Delta x_i).
    return {"kind": "pair", "fast": str(k), "slow": str(l),
            "interaction": str(a), "fast_shift_exp": str(1 / a),
            "slow_shift_exp": str(a)}


def breaking_time(min_slope):
    """First positive zero of 1 + 6 t s over slopes s >= min_slope."""
    m = Q(min_slope)
    require(m < 0, "no finite forward breaking time")
    tb = -1 / (6 * m)
    # Normalize T = t/tb and S = (s-m)/(-m). For T in [0,1), S >= 0
    # implies J = (1-T) + T*S > 0. At T=1 the minimum gives J=0.
    t, s = P, QVAR
    jac = ONE + (6 * tb * m) * t * (ONE - s)
    require(not (jac - (ONE - t + t * s)).terms, "Jacobian lower bound")
    return tb


def shock(b, p, k, center):
    """Initial data b - p*y/(1+k^2*y^2), y = label - center."""
    b, p, k, center = map(Q, (b, p, k, center))
    require(k > 0 and p > 0, "shock parameters")
    tb = breaking_time(-p)

    def characteristic(y, t):
        return center + y + 6 * (b - p * y / (1 + (k * y)**2)) * t

    def jacobian_at_center(t):
        return 1 - 6 * p * t

    require(jacobian_at_center(tb) == 0, "breaking Jacobian")
    for n in (2, 3, 11, 1000):
        jac = jacobian_at_center(tb * (1 - Q(1, n)))
        require(jac == Q(1, n) and -p / jac == -p * n, "pre-break gradient")
    meet = characteristic(0, 2 * tb)
    require(characteristic(-1 / k, 2 * tb) == meet ==
            characteristic(1 / k, 2 * tb), "post-break crossing")
    return {"kind": "shock", "b": str(b), "k": str(k), "center": str(center),
            "min_slope": str(-p), "time": str(tb),
            "break_x": str(characteristic(0, tb)), "cross_x": str(meet),
            "left_label": str(center - 1 / k), "right_label": str(center + 1 / k)}


def records():
    bilinear(False)
    bilinear(True)
    profile()
    minimum()
    require(wave(1) == wave(Q(1)) and collision(2, 1) == collision(Q(2), Q(1))
            and shock(0, 1, 1, 0) == shock(Q(0), Q(1), Q(1), Q(0)),
            "integer and rational inputs must agree")
    scales = [Q(1, 7), Q(1, 3), Q(1, 2), Q(3, 4), Q(1), Q(5, 3), Q(2), Q(7, 2)]
    result = [wave(k) for k in scales]
    result += [collision(k, l) for l, k in combinations(scales, 2)]
    result += [shock(b, p, k, center)
               for b in (Q(-3, 5), Q(0), Q(5, 4))
               for p in (Q(1, 11), Q(1), Q(7, 3))
               for k in (Q(2, 3), Q(3))
               for center in (Q(-1, 2), Q(0))]
    return result


def mutations():
    bad = (lambda: bilinear(False, dispersion=1),
           lambda: bilinear(True, dispersion=0),
           lambda: bilinear(True, interaction=-1),
           lambda: bilinear(True, interaction=0),
           lambda: profile(2), lambda: minimum(2),
           lambda: collision(Q(3), Q(3)), lambda: collision(Q(1), Q(2)),
           lambda: shock(Q(0), Q(-1), Q(1), Q(0)), lambda: wave(0),
           lambda: breaking_time(0), lambda: breaking_time(1))
    for fault in bad:
        try:
            fault()
        except ValueError:
            continue
        raise RuntimeError("wave mutation survived")
    return len(bad)
