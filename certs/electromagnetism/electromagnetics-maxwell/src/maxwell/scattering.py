"""Exact guide dispersion, two-port passivity and spherical channel bounds."""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt


def _rational(x):
    if type(x) not in (int, Q):
        raise TypeError("expected int or Fraction")
    return Q(x)


def _lengths(a, b):
    a, b = _rational(a), _rational(b)
    if min(a, b) <= 0:
        raise ValueError("side lengths must be positive")
    return a, b


def cutoff(a, b, family, m, n):
    """Return (k_c / pi)^2 for a hollow perfectly conducting rectangle."""
    a, b = _lengths(a, b)
    if any(type(i) is not int or i < 0 for i in (m, n)):
        raise ValueError("indices must be nonnegative integers")
    if family not in ("TE", "TM") or m + n == 0 or (family == "TM" and m*n == 0):
        raise ValueError("inadmissible mode")
    return (m / a)**2 + (n / b)**2


def modes(a, b, limit):
    """List every mode at or below the normalized squared cutoff limit."""
    a, b = _lengths(a, b)
    limit = _rational(limit)
    if limit < 0:
        raise ValueError("negative limit")
    output = []
    for m in range(isqrt(int(limit * a*a)) + 1):
        for n in range(isqrt(int((limit - (m/a)**2) * b*b)) + 1):
            if m + n:
                kc2 = cutoff(a, b, "TE", m, n)
                output.append((kc2, "TE", m, n))
                if m*n:
                    output.append((kc2, "TM", m, n))
    return sorted(output)


def dispersion(k2, kc2):
    """Both inputs are squared wavenumbers in units of pi squared."""
    k2, kc2 = _rational(k2), _rational(kc2)
    if k2 < 0 or kc2 <= 0:
        raise ValueError("invalid squared wavenumbers")
    longitudinal = k2 - kc2
    return longitudinal, ("propagating" if longitudinal > 0 else
                          "evanescent" if longitudinal < 0 else "cutoff")


@dataclass(frozen=True)
class Gaussian:
    """One member of Q(i), serialized as a pair of rational components."""
    re: Q
    im: Q = Q(0)

    def __post_init__(self):
        object.__setattr__(self, "re", _rational(self.re))
        object.__setattr__(self, "im", _rational(self.im))

    def __str__(self):
        return f"{self.re},{self.im}"

    def __add__(self, other):
        return Gaussian(self.re + other.re, self.im + other.im)

    def __mul__(self, other):
        return Gaussian(self.re * other.re - self.im * other.im,
                        self.re * other.im + self.im * other.re)

    def conjugate(self):
        return Gaussian(self.re, -self.im)

    def norm2(self):
        return self.re**2 + self.im**2


def two_port(matrix):
    """Test symmetry, unitarity and contraction for power-normalized ports."""
    (a, b), (c, d) = matrix
    if any(not isinstance(z, Gaussian) for z in (a, b, c, d)):
        raise TypeError("expected four Gaussian rationals")
    # Independent entries of S* S and principal minors of I - S* S.
    u = a.norm2() + c.norm2()
    v = b.norm2() + d.norm2()
    w = a.conjugate() * b + c.conjugate() * d
    det = (1-u) * (1-v) - w.norm2()
    return dict(gram11=str(u), gram22=str(v), gram12=str(w), defect_det=str(det),
                reciprocal=int(b == c), lossless=int(u == v == 1 and w.norm2() == 0),
                passive=int(u <= 1 and v <= 1 and det >= 0))


def multipole(ell, coefficient):
    """One uncoupled electric or magnetic partial wave, in units of 2 pi / k^2."""
    if type(ell) is not int or ell < 1:
        raise ValueError("electromagnetic order starts at one")
    if not isinstance(coefficient, Gaussian):
        raise TypeError("expected a Gaussian rational")
    weight = 2*ell + 1
    scattering = weight * coefficient.norm2()
    absorption = weight * coefficient.re - scattering
    return dict(scattering=str(scattering), absorption=str(absorption),
                scattering_bound=str(weight), absorption_bound=str(Q(weight, 4)),
                passive=int(absorption >= 0))


def records():
    a, b, limit, k2, c = Q(2), Q(1), Q(5), Q(5, 4), Q(3, 2)
    rows = []
    for rank, (kc2, family, m, n) in enumerate(modes(a, b, limit), 1):
        kz2, regime = dispersion(k2, kc2)
        rows.append(dict(id=f"guide-{family}-{m}-{n}", kind="guide", rank=rank,
                         a=str(a), b=str(b), family=family, m=m, n=n, limit=str(limit),
                         c=str(c), fc2=str(c*c*kc2 / 4), kc2=str(kc2), k2=str(k2),
                         kz2=str(kz2), regime=regime))

    r, s = Q(3, 5), Q(4, 5)
    z, one, ir, t = Gaussian(0), Gaussian(1), Gaussian(0, r), Gaussian(s)
    for name, matrix in (
        ("through", ((z, one), (one, z))),
        ("splitter", ((ir, t), (t, ir))),
        ("phase", ((Gaussian(r), Gaussian(0, s)), (Gaussian(0, s), Gaussian(r)))),
        ("gyrator", ((z, one), (Gaussian(-1), z))),
        ("attenuator", ((z, ir), (ir, z))),
        ("gain", ((z, Gaussian(2)), (Gaussian(2), z))),
        ("forged", ((ir, t), (t, ir.conjugate()))),
    ):
        rows.append(dict(id="port-" + name, kind="port",
                         matrix=",".join(str(z) for row in matrix for z in row),
                         **two_port(matrix)))
    for ell in (1, 2, 3, 8):
        for name, value in (("resonance", one), ("critical", Gaussian(Q(1, 2))),
                            ("lossless", Gaussian(r*r, r*s)), ("lossy", Gaussian(r, r/2)),
                            ("active", Gaussian(1, Q(1, 1000)))):
            rows.append(dict(id=f"partial-{ell}-{name}", kind="partial", ell=ell,
                             coefficient=str(value), **multipole(ell, value)))
    return rows
