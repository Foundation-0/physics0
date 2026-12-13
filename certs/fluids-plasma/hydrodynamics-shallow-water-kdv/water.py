"""Exact Saint-Venant and stationary-jump certificates, with binary32 witnesses."""

from fractions import Fraction as Q
from itertools import product


class Rejected(ValueError):
    """A proposed water certificate violates an identity or domain restriction."""


def _require(condition, reason):
    if not condition:
        raise Rejected(reason)


class _Poly(dict):
    """Integer polynomials keyed by sorted words, e.g. 'rr' means r squared."""

    @staticmethod
    def lift(value):
        return value if isinstance(value, _Poly) else _Poly({"": value})

    def __add__(self, other):
        out = _Poly(self)
        for key, value in self.lift(other).items():
            out[key] = out.get(key, 0) + value
            if not out[key]:
                del out[key]
        return out

    __radd__ = __add__

    def __mul__(self, other):
        out = _Poly()
        for a, x in self.items():
            for b, y in self.lift(other).items():
                out += _Poly({"".join(sorted(a + b)): x * y})
        return out

    __rmul__ = __mul__

    def __sub__(self, other):
        return self + (-1) * other

    def __rsub__(self, other):
        return other + (-1) * self

    def __pow__(self, n):
        out = _Poly({"": 1})
        for _ in range(n):
            out *= self
        return out


def _eigenvectors(u, c, speed, invariant):
    # Conservative coordinates (h,q). A = [[0,1],[a,b]].
    # h grad R = (ell,1) since h u_h = -u and h c_h = c/2 at fixed q.
    a, b = c**2 - u**2, 2 * u
    twice_ell = -2 * u + (invariant - u)
    _require(a + b * speed == speed**2, "right eigenvector (1, speed)")
    _require(2 * a == twice_ell * speed and twice_ell + 2 * b == 2 * speed,
             "Riemann invariant gradient")


def _identities():
    """Prove the polynomial identities coefficient by coefficient."""
    u, c, r, f = (_Poly({k: 1}) for k in "ucrf")
    for sign in (-1, 1):
        _eigenvectors(u, c, u + sign * c, u + 2 * sign * c)

    # r = h2/h1, f = Fr1^2. Common q gives u2 = u1/r.
    # Scale momentum flux difference by 2r/(g h1^2).
    residual = 2 * f - r * (r + 1)
    _require(2 * r * f + r - 2 * f - r**3 == (r - 1) * residual,
             "momentum factorization")
    _require(1 + 8 * f - (2 * r + 1)**2 == 4 * residual,
             "squared conjugate-depth equation")

    # Substitute 2f = r(r+1) in 4r^2 (E1-E2)/h1.
    twice_f = r * (r + 1)
    head = 4 * r**2 * (1 - r) + twice_f * (r**2 - 1)
    _require(head == r * (r - 1)**3, "head-loss factorization")
    # Fr2^2 = f/r^3. The remaining factors are positive for r > 0.
    _require(twice_f - 2 == (r - 1) * (r + 2), "upstream criticality")
    _require(2 * r**3 - twice_f == r * (r - 1) * (2 * r + 1),
             "downstream criticality")


def _normal32(x):
    """Round an exact rational to binary32, restricted to normals and zero."""
    if not x:
        return Q(0)
    e = x.numerator.bit_length() - x.denominator.bit_length()
    if abs(x) < Q(2)**e:
        e -= 1
    step = Q(2)**(e - 23)
    value = round(x / step) * step  # Exact nearest integer, ties to even.
    _require(-126 <= e and abs(value) < 2**128, "outside normal range")
    return value


def _rounded(g, h1, h2, u1, u2):
    rnd = _normal32
    g, h1, h2, u1, u2 = map(rnd, (g, h1, h2, u1, u2))

    def energy(h, u):
        return rnd(h + rnd(rnd(u * u) / rnd(2 * g)))

    a, b = energy(h1, u1), energy(h2, u2)
    d = rnd(h2 - h1)
    cube = rnd(rnd(d * d) * d)
    return a, b, rnd(a - b), rnd(cube / rnd(rnd(4 * h1) * h2))


def _characteristic(g, h, u, c, lambda_minus, lambda_plus, r_minus, r_plus,
                    fr2, regime):
    _require(min(g, h, c) > 0 and g * h == c**2, "positive wave speed")
    _require(lambda_minus < lambda_plus, "strict hyperbolicity")
    _eigenvectors(u, c, lambda_minus, r_minus)
    _eigenvectors(u, c, lambda_plus, r_plus)
    _require(fr2 * g * h == u**2, "Froude number")
    signs = lambda_minus * lambda_plus
    label = "critical" if signs == 0 else "subcritical" if signs < 0 else "supercritical"
    _require(regime == label, "characteristic signs")


def _jump(g, h1, h2, q, u1, u2, loss, fr1_sq, fr2_sq, entropy):
    _require(min(g, h1, h2, q) > 0 and h1 != h2, "distinct wet states, positive flow")
    _require(q == h1 * u1 == h2 * u2, "mass flux")
    _require(q * u1 + g * h1**2 / 2 == q * u2 + g * h2**2 / 2, "momentum flux")
    _require(fr1_sq * g * h1 == u1**2 and fr2_sq * g * h2 == u2**2, "Froude pair")
    r = h2 / h1
    _require(2 * fr1_sq == r * (r + 1), "Belanger relation")
    _require((2 * r + 1)**2 == 1 + 8 * fr1_sq, "squared relation")
    _require(loss == (h1 + u1**2 / (2 * g)) - (h2 + u2**2 / (2 * g)), "head")
    _require(loss == (h2 - h1)**3 / (4 * h1 * h2), "cubic loss")
    # The mechanical entropy flux is (hu^2/2 + gh^2)u.
    flux1 = (h1 * u1**2 / 2 + g * h1**2) * u1
    flux2 = (h2 * u2**2 / 2 + g * h2**2) * u2
    _require(flux1 - flux2 == g * q * loss, "mechanical energy dissipation")
    # With q > 0, u+c stays positive and sign(u-c) = sign(Fr^2-1).
    if r > 1:
        _require(fr1_sq > 1 > fr2_sq and loss > 0 and entropy == "compressive",
                 "stationary Lax compression")
    else:
        _require(fr1_sq < 1 < fr2_sq and loss < 0 and entropy == "expansive",
                 "inadmissible expansion")


def _binary32(g, h1, h2, q, u1, u2, loss, e1_32, e2_32, naive_32, cubic_32):
    _require(h1 > 0 and g > 0 and h2 / h1 == Q(1001, 1000), "weak jump")
    _jump(g, h1, h2, q, u1, u2, loss, u1**2 / (g * h1), u2**2 / (g * h2),
          "compressive")
    _require((e1_32, e2_32, naive_32, cubic_32) == _rounded(g, h1, h2, u1, u2),
             "binary32 replay")
    _require(naive_32 <= 0 < cubic_32 and abs(cubic_32 - loss) < loss / 1000,
             "loss of sign or cancellation")


_CHECKS = {"characteristic": _characteristic, "jump": _jump, "binary32": _binary32}


def _cases():
    gravities = (Q(1), Q(981, 100), Q(7, 3))
    speeds = (Q(1, 4), Q(1), Q(3, 2), Q(7, 3), Q(5))
    for g, c, k in product(gravities, speeds, range(-3, 4)):
        u = k * c / 2
        fr2 = (u / c)**2
        regime = "critical" if fr2 == 1 else "subcritical" if fr2 < 1 else "supercritical"
        yield "characteristic", dict(g=g, h=c**2 / g, u=u, c=c, lambda_minus=u - c,
                                     lambda_plus=u + c, r_minus=u - 2 * c,
                                     r_plus=u + 2 * c, fr2=fr2, regime=regime)

    depths = (Q(1, 3), Q(1), Q(7, 4), Q(5))
    ratios = (Q(1001, 1000), Q(6, 5), Q(3, 2), Q(2), Q(4))
    for a, ratio, speed in product(depths, ratios, (Q(1), Q(5, 3), Q(3))):
        b, q = a * ratio, a * speed
        g = 2 * q**2 / (a * b * (a + b))
        for h1, h2 in ((a, b), (b, a)):
            u1, u2 = q / h1, q / h2
            state = dict(g=g, h1=h1, h2=h2, q=q, u1=u1, u2=u2,
                         loss=(h2 - h1)**3 / (4 * h1 * h2))
            yield "jump", dict(**state, fr1_sq=q**2 / (g * h1**3),
                               fr2_sq=q**2 / (g * h2**3),
                               entropy="compressive" if h2 > h1 else "expansive")
            if h1 in (1, 5) and u1 == 1 and h2 / h1 == ratios[0]:
                e1, e2, naive, cubic = _rounded(g, h1, h2, u1, u2)
                yield "binary32", dict(**state, e1_32=e1, e2_32=e2,
                                       naive_32=naive, cubic_32=cubic)


def records():
    _identities()
    rows = []
    for kind, fields in _cases():
        _CHECKS[kind](**fields)
        rows.append({"kind": kind, **{key: str(x) for key, x in fields.items()}})
    return rows


def mutations():
    """Change every value in turn, requiring a mathematical rejection."""
    relabel = {"critical": "subcritical", "subcritical": "supercritical",
               "supercritical": "critical", "compressive": "expansive",
               "expansive": "compressive"}
    count = 0
    for kind, fields in _cases():
        check = _CHECKS[kind]
        check(**fields)
        for key, value in fields.items():
            changed = relabel[value] if isinstance(value, str) else value + Q(1, 97)
            try:
                check(**{**fields, key: changed})
            except Rejected:
                count += 1
            else:
                raise RuntimeError(f"undetected {kind} mutation in {key}")
    return count
