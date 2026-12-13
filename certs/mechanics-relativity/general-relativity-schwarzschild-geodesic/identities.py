"""Formal coefficient checks in a sparse Laurent polynomial ring over Z."""

NAMES = "m r x j k v u w a b"


class Poly:
    def __init__(self, terms):
        self.terms = {key: c for key, c in terms.items() if c}

    def __add__(self, other):
        out = self.terms.copy()
        for key, c in polynomial(other).terms.items():
            out[key] = out.get(key, 0) + c
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -c for key, c in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        out = {}
        for left, c in self.terms.items():
            for right, d in polynomial(other).terms.items():
                key = tuple(i+h for i, h in zip(left, right))
                out[key] = out.get(key, 0) + c*d
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            if len(self.terms) != 1 or next(iter(self.terms.values())) != 1:
                raise ValueError("only unit monomials may be inverted")
            return Poly({tuple(n*i for i in next(iter(self.terms))): 1})
        result = polynomial(1)
        for _ in range(n):
            result *= self
        return result

    def diff(self, name):
        idx = NAMES.split().index(name)
        out = {}
        for key, c in self.terms.items():
            out[key[:idx] + (key[idx]-1,) + key[idx+1:]] = c*key[idx]
        return Poly(out)


def polynomial(x):
    if type(x) is int:
        return Poly({(0,)*len(NAMES.split()): x})
    if isinstance(x, Poly):
        return x
    raise TypeError("non-integral coefficient")


def variables():
    indices = range(len(NAMES.split()))
    return [Poly({tuple(int(i == j) for j in indices): 1}) for i in indices]


def identities():
    m, r, x, j, k, v, u, w, a, b = variables()
    f = 1 - 2*m*r**-1

    # EF geodesic flow with (v,u,w) = (dv/dλ,dr/dλ,dφ/dλ).
    av = -m*r**-2*v**2 + r*w**2
    au = f*av + 2*m*r**-2*v*u
    aw = -2*r**-1*u*w

    def flow(p):
        return u*p.diff("r") + av*p.diff("v") + au*p.diff("u") + aw*p.diff("w")

    e, ell = f*v-u, r**2*w
    norm = -f*v**2 + 2*v*u + r**2*w**2
    yield "Killing energy", flow(e), 0
    yield "Killing angular momentum", flow(ell), 0
    yield "normalisation", flow(norm), 0
    yield "radial integral", e**2-u**2, f*(-norm + ell**2*r**-2)
    yield "radial force", au*r**4, m*r**2*norm + (r-3*m)*ell**2
    # A times the future frame vector plus B times its radial unit spatial vector.
    radial = (f-1)*a + (f+1)*b
    yield "causal frame", -f*(a+b)**2 + (a+b)*radial, b**2-a**2
    # Spherical sectional curvatures, with multiplicities 1,4,1.
    kretschmann = (f.diff("r").diff("r")**2 + 4*(f.diff("r")*r**-1)**2
                   + 4*((1-f)*r**-2)**2)
    yield "curvature scalar", kretschmann, 48*m**2*r**-6

    potential = f*(k+j*r**-2)
    d1 = potential.diff("r")
    yield "stationarity", r**4*d1, 2*(k*m*r**2-(r-3*m)*j)
    yield "curvature", r**5*d1.diff("r"), -4*k*m*r**2+6*j*(r-4*m)

    # x denotes a fixed circular radius. Multiply by D = x-3m to
    # clear the denominator in L² before differentiating in r.
    d = x-3*m
    j_num = m*x**2
    e_num = (x-2*m)**2*x**-1
    trial = f*(d+j_num*r**-2)
    yield "escape and plunge", (e_num-trial)*x*r**3, (
        m*(r-x)**2*((4*m-x)*r+2*m*x))
    yield "binding", x*(d-e_num), m*(x-4*m)
    # Evaluate at x=r only after taking fixed-J derivatives. For
    # each derivative the k and J terms enter linearly.
    def at_circle(p):
        return p.diff("k")*(r-3*m) + p.diff("j")*m*r**2

    energy = at_circle(potential)
    yield "circular energy", energy*r, (r-2*m)**2
    yield "Kepler law", f**2*m*r**2, m*r*energy
    yield "circular first derivative", at_circle(d1), 0
    yield "circular second derivative", at_circle(d1.diff("r"))*r**3, 2*m*(r-6*m)
    isco = f*(1+12*m**2*r**-2)
    yield "ISCO cubic", (8-9*isco)*r**3, -(r-6*m)**3
    yield "ISCO slope", isco.diff("r")*r**4, 2*m*(r-6*m)**2
    yield "ISCO curvature", isco.diff("r").diff("r")*r**5, 4*m*(r-6*m)*(12*m-r)

    light = f*j*r**-2
    yield "photon extremum", r**4*light.diff("r"), -2*j*(r-3*m)
    yield "photon maximum", (j-27*m**2*light)*r**3, j*(r-3*m)**2*(r+6*m)
    yield "capture sign", 27*m**2*a-j, a*(27*m**2-b)+(a*b-j)

    # Use x = 1/r and L² = j. Along a nonradial orbit, dr/dλ = -L dx/dφ.
    inverse_potential = (1-2*m*x)*(k+j*x**2)
    yield "Binet forcing", 2*j*x-inverse_potential.diff("x"), 2*m*k+6*m*j*x**2

    # Now x represents cos(φ). This is the operator d²/dφ² + 1.
    def oscillator(y):
        return (1-x**2)*y.diff("x").diff("x") - x*y.diff("x") + y

    yield "light perturbation", oscillator(1+x**2), 3*(1-x**2)
    # a is eccentricity. In units M/(2p²), the secular term 6a φ sin(φ)
    # contributes 12a cos(φ). The remaining terms are constant and cos(2φ).
    periodic = 6 + 3*a**2 - a**2*(2*x**2-1)
    yield "perihelion forcing", oscillator(periodic)+12*a*x, 6*(1+a*x)**2

    # In isotropic radius ρ put x=M/(2ρ). The optical index is
    # (1+x)^3/(1-x), whose linear coefficient gives the delay prefactor.
    yield "Shapiro order", (1+x)**3-(1-x)*(1+4*x), x**2*(7+x)
    # a,b denote endpoint radii, x,u positive distances along the ray,
    # w the impact parameter. The two right triangle residuals vanish.
    yield "Shapiro argument", (
        (a+b-x-u)*(a+x)*(b+u)-(a+b+x+u)*w**2), (
        (a**2-x**2-w**2)*(b+u)+(b**2-u**2-w**2)*(a+x))


def main():
    checked = 0
    for name, lhs, rhs in identities():
        residual = lhs-rhs
        if residual.terms:
            raise ArithmeticError(f"{name}: nonzero coefficients {residual.terms}")
        checked += 1
    print(f"identities PASS polynomials={checked} nonzero_coefficients=0")


if __name__ == "__main__":
    main()
