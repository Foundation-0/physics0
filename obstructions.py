"""A slab with k = kappa and exp(kappa L) = q, between two optional deltas.

Right-to-left transfer maps compose in physical order. Every prefix has
an exact closed form from the attenuation 1 / q**n.
"""

from fractions import Fraction as F
from math import copysign, inf, isfinite
from struct import Struct
from sys import float_info
from typing import NamedTuple


class Ports(NamedTuple):
    left: complex
    backward: complex
    forward: complex
    right: complex


BINARY32 = Struct("=f")
DEPTH = 64


def single(x):
    try:
        return BINARY32.unpack(BINARY32.pack(x))[0]
    except OverflowError:
        return copysign(inf, x)


class Arithmetic:
    """Round after each real operation, including both products in a sum."""

    def __init__(self, bits):
        self.cast = single if bits == 32 else float
        self.eps = 2.0 ** (-23 if bits == 32 else -52)
        self.tiny = 2.0 ** (-149 if bits == 32 else -1074)
        self.maximum = float.fromhex("0x1.fffffep127") if bits == 32 else float_info.max

    def rounded(self, z):
        return complex(self.cast(z.real), self.cast(z.imag))

    def add(self, z, w):
        return self.rounded(z + w)

    def mul(self, z, w):
        r = self.cast
        return complex(r(r(z.real * w.real) - r(z.imag * w.imag)),
                       r(r(z.real * w.imag) + r(z.imag * w.real)))

    def inverse(self, z):
        norm = self.mul(z, z.conjugate()).real
        return complex(self.cast(z.real / norm), self.cast(-z.imag / norm))

    def product(self, x, y):
        a, b, c, d = x
        e, f, g, h = y
        mul, add = self.mul, self.add
        return (add(mul(a, e), mul(b, g)), add(mul(a, f), mul(b, h)),
                add(mul(c, e), mul(d, g)), add(mul(c, f), mul(d, h)))

    def determinant(self, m):
        a, b, c, d = m
        return self.add(self.mul(a, d), -self.mul(b, c))

    def ports(self, m, determinant):
        a, b, c, _ = m
        t = self.inverse(a)
        mul = self.mul
        return Ports(mul(c, t), mul(determinant, t), t, mul(-b, t))

    def star(self, x, y):
        mul, add = self.mul, self.add
        inverse = self.inverse(add(1, -mul(x.right, y.left)))
        f = mul(x.forward, inverse)
        b = mul(y.backward, inverse)
        return Ports(add(x.left, mul(x.backward, mul(y.left, f))),
                     mul(x.backward, b), mul(y.forward, f),
                     add(y.right, mul(y.forward, mul(x.right, b))))


def delta(g):
    return (complex(1, g), complex(0, g), complex(0, -g), complex(1, -g))


def slab(q):
    c = F(q*q + 1, 2*q)
    s = F(q*q - 1, 2*q)
    return (complex(c), complex(0, s), complex(0, -s), complex(c))


def oracle(power, g, h):
    """Analytic scattering of two endpoint deltas enclosing a uniform slab."""
    c = F(power*power + 1, 2*power)
    s = F(power*power - 1, 2*power)
    # The top row of the exact matrix is (x + i y, u + i v).
    x, y = c + (g+h)*s, (g+h)*c + 2*g*h*s
    u, v = (h-g)*s, s + y
    norm = x*x + y*y
    if norm - u*u - v*v != 1:
        raise ValueError("inconsistent closed form")
    t = (x/norm, -y/norm)
    left = ((u*x-v*y)/norm, (-u*y-v*x)/norm)
    right = ((-u*x-v*y)/norm, (u*y-v*x)/norm)
    return left, t, t, right


class Failure(ValueError):
    pass


def require(ok, message):
    if not ok:
        raise Failure(message)


def finite(values):
    return all(isfinite(z.real) and isfinite(z.imag) for z in values)


def check_star(fp, n, ports, exact):
    """Measure the flux of the stored components in exact arithmetic."""
    require(finite(ports), "nonfinite star result")
    norms = [F(z.real)**2 + F(z.imag)**2 for z in ports]
    require(max(norms) < 1, "amplitude outside open disk")
    l2, b2, f2, r2 = norms
    error = max(abs(l2 + f2 - 1), abs(r2 + b2 - 1))
    require(error <= 4*fp.eps, "star flux residual")
    orthogonal = (ports.left.conjugate()*ports.backward
                  + ports.forward.conjugate()*ports.right)
    require(abs(orthogonal) <= 4*fp.eps, "star column overlap")
    for i, (z, (x, y)) in enumerate(zip(ports, exact)):
        limit = 4*F(fp.eps)
        if i in (1, 2):
            # Relative accuracy until the final subnormal rounding steps.
            limit = limit*n*(abs(x) + abs(y)) + 4*F(fp.tiny)
        require(max(abs(F(z.real)-x), abs(F(z.imag)-y)) <= limit,
                "amplitude differs from closed form")
    return error


def mutations(fp, ports, exact):
    # Swapping the two reflections or reversing both transmission signs
    # can preserve unitarity. The complex amplitude check catches both.
    damaged = (ports._replace(left=complex(inf, 0)),
               ports._replace(right=1j),
               ports._replace(left=0j),
               ports._replace(forward=0j),
               ports._replace(left=ports.right, right=ports.left),
               ports._replace(forward=-ports.forward, backward=-ports.backward))
    for case in damaged:
        try:
            check_star(fp, 1, case, exact)
        except Failure:
            continue
        raise Failure("undetected scattering mutation")
    return len(damaged)


def trial(bits, q, g, h):
    fp = Arithmetic(bits)
    left, right, layer = (tuple(map(fp.rounded, m))
                          for m in (delta(g), delta(h), slab(q)))
    # Use reciprocity for the primitive scattering blocks. In the naive
    # conversion below, recompute the determinant of the whole product.
    x, y, step = (fp.ports(m, 1) for m in (left, right, layer))
    m = left
    det_loss = overflow = extinct = faults = 0
    worst = F(0)
    bad_n, bad_flux = 0, 0
    for n in range(1, DEPTH + 1):
        m = fp.product(m, layer)
        combined = fp.product(m, right)
        determinant = fp.determinant(combined)
        if not finite(combined):
            overflow = overflow or n
            require(not finite([determinant]), "finite determinant after overflow")
        elif finite([determinant]):
            if abs(determinant-1) > 0.1:
                det_loss = det_loss or n
            direct = fp.ports(combined, determinant)
            if finite(direct) and not bad_n:
                error = abs(abs(direct.right)**2 + abs(direct.backward)**2 - 1)
                if error > 1:
                    bad_n, bad_flux = n, error

        x = fp.star(x, step)
        ports = fp.star(x, y)
        exact = oracle(q**n, g, h)
        worst = max(worst, check_star(fp, n, ports, exact))
        if not ports.forward:
            extinct = extinct or n
        if n == 1 and g != h:
            faults = mutations(fp, ports, exact)

    require(0 < det_loss < overflow < extinct <= DEPTH, "missing numerical obstruction")
    require(32 <= overflow, "premature transfer overflow")
    # The exact bare slab's diagonal exceeds the format's finite range.
    power = q**overflow
    require(F(power**2 + 1, 2*power) > fp.maximum, "unexplained overflow")
    if g != h:
        require(det_loss < bad_n < overflow and bad_flux > 100, "missing finite flux failure")
    suffix = f" right_flux_error[{bad_n}]={bad_flux:.6g}" if bad_n else ""
    print(f"binary{bits} q={q} deltas=({g},{h}) det_loss={det_loss} "
          f"overflow={overflow} t_zero={extinct} "
          f"max_star_flux_error={float(worst):.3g}{suffix}")
    return faults


def main():
    faults = 0
    formats = ((32, 10), (64, 520_000))
    endpoints = ((F(0), F(0)), (F(3, 4), F(5, 4)))
    for bits, q in formats:
        for g, h in endpoints:
            faults += trial(bits, q, g, h)
    count = len(formats) * len(endpoints) * DEPTH
    print(f"obstructions PASS prefixes={count} mutations={faults}")


if __name__ == "__main__":
    main()
