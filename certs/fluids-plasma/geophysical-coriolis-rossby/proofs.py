"""Polynomial identities over Z with a translation quotient for periodic sums."""

from itertools import chain


class Poly(dict):
    """Map a sorted tuple of (field, x, y) factors to a nonzero coefficient."""

    def __init__(self, terms):
        super().__init__()
        for m, c in terms:
            self[m] = self.get(m, 0) + c
            if self[m] == 0:
                del self[m]

    def __add__(self, other):
        return Poly(chain(self.items(), other.items()))

    def __sub__(self, other):
        return self + (-1) * other

    def __rmul__(self, scale):
        return Poly((m, c * scale) for m, c in self.items())

    def __mul__(self, other):
        return Poly((tuple(sorted(m + n)), c * d)
                    for m, c in self.items() for n, d in other.items())

    def partial(self, name):
        return Poly((m[:i] + m[i+1:], c)
                    for m, c in self.items() for i, factor in enumerate(m)
                    if factor == (name, 0, 0))


def variable(name):
    return Poly([(((name, 0, 0),), 1)])


def translate(m, dx, dy):
    return tuple((field, x + dx, y + dy) for field, x, y in m)


def shift(p, dx, dy):
    return Poly((translate(m, dx, dy), c) for m, c in p.items())


def periodic_sum(p):
    # Common translation preserves factor order. Move the first factor to
    # the origin because every translate has exactly the same periodic sum.
    return Poly((translate(m, -m[0][1], -m[0][2]) if m else m, c)
                for m, c in p.items())


def dx(p):
    return shift(p, 1, 0) - shift(p, -1, 0)


def dy(p):
    return shift(p, 0, 1) - shift(p, 0, -1)


def laplacian(p):
    return (shift(p, 1, 0) + shift(p, -1, 0) +
            shift(p, 0, 1) + shift(p, 0, -1) - 4 * p)


def jacobians(a, b):
    """All three components carry the same omitted denominator 4 hx hy."""
    return (dx(a) * dy(b) - dy(a) * dx(b),
            dx(a * dy(b)) - dy(a * dx(b)),
            dy(b * dx(a)) - dx(b * dy(a)))


def zero(name, residual):
    if residual:
        raise ValueError(f"{name} failed at {next(iter(residual.items()))}")


def moments(a, b):
    pp, px, xp = jacobians(a, b)
    energy = periodic_sum(a * pp)
    enstrophy = periodic_sum(b * pp)
    zero("energy of ++ and +x", energy + periodic_sum(a * px))
    zero("energy of x+", periodic_sum(a * xp))
    zero("enstrophy of ++ and x+", enstrophy + periodic_sum(b * xp))
    zero("enstrophy of +x", periodic_sum(b * px))
    return energy, enstrophy


def arakawa():
    a, b = variable("psi"), variable("zeta")
    pp, px, xp = jacobians(a, b)
    rev_pp, rev_px, rev_xp = jacobians(b, a)
    zero("++ swap", pp + rev_pp)
    zero("+x swap", px + rev_xp)
    zero("x+ swap", xp + rev_px)
    for j in (pp, px, xp):
        zero("total vorticity", periodic_sum(j))
    moments(a, b)

    # On the Laplacian graph, each nonzero coefficient e or z supplies
    # the row (e,-e,0) or (z,0,-z). Append (1,1,1) for normalization.
    energy, enstrophy = moments(a, laplacian(a))
    # Every unshifted cubic fits in [-2,2]^2. On a period >=9 in each
    # direction, differences in [-4,4] have distinct residues. Thus the
    # indicator of just these three sites selects one translation of this
    # orbit, provided that every surviving term uses three distinct sites.
    sites = (("psi", 0, 0), ("psi", 1, -1), ("psi", 2, -1))
    if any(len(set(m)) != 3 for m in chain(energy, enstrophy)):
        raise ValueError("repeated site in a cubic moment")
    e, z = energy.get(sites), enstrophy.get(sites)
    if (e, z) != (1, -3):
        raise ValueError("three-site obstruction changed")
    determinant = 3 * e * z
    print(f"Laplacian moments  energy_orbits={len(energy)} "
          f"enstrophy_orbits={len(enstrophy)} determinant={determinant} "
          "normalized_weights=(1/3,1/3,1/3)")
    return [
        ("negated flux", pp - px + xp + rev_pp + rev_px + rev_xp),
        ("double +x weight", periodic_sum(a * (pp + 2 * px + xp))),
        ("double x+ weight", periodic_sum(b * (pp + px + 2 * xp))),
        ("omitted flux", periodic_sum(b * (pp + px))),
    ]


def local_balance():
    # The linear and quadratic coefficients span arbitrary first derivatives
    # and symmetric Hessians at the origin. Clear the constant density factor.
    x, y, z, f0, beta, g = map(variable, ("x", "y", "z", "f0", "beta", "g"))
    px, py, xx, xy, yy = map(variable, ("px", "py", "xx", "xy", "yy"))
    rho = variable("rho") + variable("rx")*x + variable("ry")*y
    p = px*x + py*y + xx*x*x + xy*x*y + yy*y*y + g*z*rho
    f = f0 + beta*y
    a, b = (-1)*p.partial("y"), p.partial("x")  # rho0*f times (u,v)
    zero("zonal shear", a.partial("z") + g*rho.partial("y"))
    zero("meridional shear", b.partial("z") - g*rho.partial("x"))
    zero("weighted divergence", a.partial("x") + b.partial("y"))
    # Numerators of the quotient derivatives with common denominator rho0*f².
    ux = f*a.partial("x") - a*f.partial("x")
    vy = f*b.partial("y") - b*f.partial("y")
    zero("Sverdrup stretching", ux + vy + beta*b)
    return [
        ("reversed shear", b.partial("z") + g*rho.partial("x")),
        ("omitted stretching", ux + vy),
    ]


def rotation_and_waves():
    u, v, f, p = map(variable, ("u", "v", "f", "p"))
    work = v * (f * u) - u * (f * v)
    zero("Coriolis work", work)
    zero("geostrophic divergence", dy(dx(p)) - dx(dy(p)))

    beta, h = variable("beta"), variable("dy")
    north, south = shift(v, 0, 1), shift(v, 0, -1)
    flux = (f + beta * h) * north - (f - beta * h) * south
    zero("linear f product", flux - f * dy(v) - beta * h * (north + south))

    x, y, g = map(variable, ("kx", "ky", "gamma"))
    n = (-1) * beta * x
    d = x * x + y * y + g
    zero("phase numerator", n + beta * x)
    derivative = n.partial("kx") * d - n * d.partial("kx")
    zero("group numerator", derivative - beta * (x * x - y * y - g))
    return [
        ("Coriolis sign", v * (f * u) + u * (f * v)),
        ("center value for mean", flux - f * dy(v) - 2 * beta * h * v),
        ("wrong deformation sign", derivative - beta * (x * x - y * y + g)),
    ]


def main():
    faults = arakawa() + local_balance() + rotation_and_waves()
    for name, residual in faults:
        try:
            zero(name, residual)
        except ValueError:
            continue
        raise ValueError(f"undetected mutation {name}")
    print(f"Polynomial certificates PASS  mutations_rejected={len(faults)}")


if __name__ == "__main__":
    main()
