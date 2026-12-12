"""Exact differential polynomials for KdV, mKdV and the Schrödinger Lax pair.

A monomial is the sorted tuple of its factors' x derivative orders. The only
additional indeterminates used are v_t (-2) and v_xt (-1) in the Miura test.
"""

from collections import defaultdict
from fractions import Fraction as Q
from math import comb


class Poly:
    def __init__(self, terms=()):
        coefficients = defaultdict(int)
        for orders, coefficient in terms:
            coefficients[tuple(sorted(orders))] += Q(coefficient)
        self.terms = {m: c for m, c in coefficients.items() if c}

    def __add__(self, other):
        return Poly((*self.terms.items(), *other.terms.items()))

    def __neg__(self):
        return self * -1

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if isinstance(other, (int, Q)):
            return Poly((m, c * other) for m, c in self.terms.items())
        return Poly((m + n, a * b) for m, a in self.terms.items()
                    for n, b in other.terms.items())

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            raise ValueError("negative exponent")
        out = term(())
        for _ in range(n):
            out = out * self
        return out

    def dx(self, n=1):
        if n < 0:
            raise ValueError("negative derivative order")
        out = self
        for _ in range(n):
            if any(-1 in m for m in out.terms):
                raise ValueError("time jet beyond v_xt")
            out = Poly((m[:i] + (order + 1,) + m[i+1:], c)
                       for m, c in out.terms.items()
                       for i, order in enumerate(m))
        return out

    def _jets_of(self, field):
        orders = {j for m in self.terms for j in m}
        return {j: field.dx(j) for j in orders}

    def dt(self, flow):
        """Prolong the evolution equation by D_t u_j = D_x^j(flow)."""
        jets = self._jets_of(flow)
        return Poly((m[:i] + m[i+1:] + k, c * a)
                    for m, c in self.terms.items() for i, j in enumerate(m)
                    for k, a in jets[j].terms.items())

    def substitute(self, field):
        jets = self._jets_of(field)
        out = Poly()
        for m, c in self.terms.items():
            piece = term((), c)
            for j in m:
                piece = piece * jets[j]
            out = out + piece
        return out

    def encode(self):
        return [[str(c), list(m)] for m, c in sorted(self.terms.items())]


def term(orders, coefficient=1):
    return Poly([(orders, coefficient)])


def primitive(p):
    """Invert D_x on its image, with zero constant of integration.

    The highest jet j in a total derivative comes only from differentiating
    a factor of order j-1 in a primitive. It occurs linearly. Lower that
    factor, divide by its new multiplicity, and subtract the full derivative.
    """
    out = Poly()
    while p.terms:
        m = max(p.terms, key=lambda k: k[-1] if k else -1)
        if not m or m[-1] <= 0 or m.count(m[-1]) != 1:
            raise ValueError(f"no polynomial primitive at {m}")
        j = m[-1] - 1
        piece = term(m[:-1] + (j,), p.terms[m] / (1 + m.count(j)))
        p = p - piece.dx()
        out = out + piece
    return out


u, ux, uxx, uxxx = (term((i,)) for i in range(4))
KDV = -6*u*ux - uxxx
MKDV = 6*u**2*ux - uxxx
MIURA = u**2 + ux


def laws():
    """Return five plus-sign KdV laws, then pull each back along -Miura."""
    densities = (
        u,
        Q(1, 2)*u**2,
        u**3 - Q(1, 2)*ux**2,
        Q(5, 2)*u**4 - 5*u*ux**2 + Q(1, 2)*uxx**2,
        7*u**5 - 35*u**2*ux**2 + 7*u*uxx**2 - Q(1, 2)*uxxx**2,
    )
    pairs = [(rho, primitive(-rho.dt(KDV))) for rho in densities]
    for n, (rho, flux) in enumerate(pairs, 1):
        yield "kdv", n, KDV, rho, flux
    for n, (rho, flux) in enumerate(pairs, 1):
        yield "mkdv", n, MKDV, rho.substitute(-MIURA), flux.substitute(-MIURA)


def miura(slope=1, multiplier=2, advection=6):
    """Keep v_t free in the factorization for w = v² + v_x and minus-sign KdV."""
    v, vx, vt = u, ux, term((-2,))
    w = v**2 + slope*vx
    wt = 2*v*vt + slope*vt.dx()
    residual = vt - MKDV
    return wt - advection*w*w.dx() + w.dx(3), multiplier*v*residual + residual.dx()


def compose(a, b):
    """Normal order the product of two operators using the Leibniz rule."""
    out = [Poly() for _ in range(len(a) + len(b) - 1)]
    for i, left in enumerate(a):
        for j, right in enumerate(b):
            for k in range(i + 1):
                out[i+j-k] = out[i+j-k] + comb(i, k)*left*right.dx(k)
    return out


def lax(cubic=-4, linear=6, constant=3):
    """For L = -D² + u, P = -4D³ + 6uD + 3u_x, L_t = PL - LP."""
    l_op = [u, Poly(), term((), -1)]
    p_op = [constant*ux, linear*u, Poly(), term((), cubic)]
    pl, lp = compose(p_op, l_op), compose(l_op, p_op)
    return [a - b for a, b in zip(pl, lp)]


def check_zero(residual, label):
    if residual.terms:
        raise ValueError(f"{label} residual {residual.encode()}")


def check_lax(bracket):
    lt = 6*u*ux - uxxx
    if len(bracket) != 6:
        raise ValueError("missing operator coefficients")
    for j, coefficient in enumerate(bracket):
        check_zero(coefficient - (lt if j == 0 else Poly()), f"Lax D^{j}")
    return lt


def records():
    rows = []
    for kind, n, flow, rho, flux in laws():
        check_zero(rho.dt(flow) + flux.dx(), f"{kind} law {n}")
        rows.append(dict(kind=kind, n=n, density=rho.encode(), flux=flux.encode()))
    lhs, rhs = miura()
    check_zero(lhs - rhs, "Miura")
    rows.append(dict(kind="miura", lhs=lhs.encode(), rhs=rhs.encode()))
    bracket = lax()
    lt = check_lax(bracket)
    rows.append(dict(kind="lax", pl_minus_lp=[p.encode() for p in bracket], lt=lt.encode()))
    return rows


def mutations():
    """Corrupt conservation coefficients, the Miura map and the operators."""
    rejected = 0

    def reject(test, *args):
        nonlocal rejected
        try:
            test(*args)
        except ValueError:
            rejected += 1
        else:
            raise RuntimeError(f"accepted mutation {test.__name__}")

    for kind, n, flow, rho, flux in laws():
        dt, dx = rho.dt(flow), flux.dx()
        label = f"{kind} law {n}"
        check_zero(dt + dx, label)
        for m in rho.terms:
            reject(check_zero, (rho + term(m)).dt(flow) + dx, label)
        for m in flux.terms:
            reject(check_zero, dt + (flux + term(m)).dx(), label)
        reject(check_zero, rho.dt(-flow) + dx, label)
    for lhs, rhs in (miura(slope=-1), miura(multiplier=-2), miura(advection=-6)):
        reject(check_zero, lhs - rhs, "Miura")
    bracket = lax()
    reject(check_lax, [-p for p in bracket])  # LP - PL has the opposite sign.
    for changed in (lax(cubic=4), lax(linear=-6), lax(constant=-3)):
        reject(check_lax, changed)
    for j in range(len(bracket)):
        changed = bracket.copy()
        changed[j] = changed[j] + term(())
        reject(check_lax, changed)
    return rejected
