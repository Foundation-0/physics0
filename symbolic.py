"""Exact rational functions over integer polynomials. No input tables."""


def add(p, q):
    result = p.copy()
    for m, c in q.items():
        result[m] = result.get(m, 0) + c
    return {m: c for m, c in result.items() if c}


def multiply(p, q):
    # Each sorted string is a monomial. For example, 'VVb' denotes V²b.
    result = {}
    for m, c in p.items():
        for n, d in q.items():
            key = "".join(sorted(m + n))
            result[key] = result.get(key, 0) + c * d
    return {m: c for m, c in result.items() if c}


def derivative(p, variable):
    return {m.replace(variable, "", 1): c * m.count(variable)
            for m, c in p.items() if variable in m}


def rational(value):
    if isinstance(value, Function):
        return value
    if type(value) is int:
        return Function({"": value} if value else {})
    raise TypeError("expected an integer or a rational function")


def symbol(letter):
    return Function({letter: 1})


class Function:
    """Keep denominators explicit. Equality is tested by cross multiplication."""

    def __init__(self, numerator, denominator=None):
        self.n = numerator
        self.d = {"": 1} if denominator is None else denominator
        if not self.d:
            raise ZeroDivisionError("zero denominator polynomial")

    def __add__(self, other):
        other = rational(other)
        return Function(add(multiply(self.n, other.d), multiply(other.n, self.d)),
                        multiply(self.d, other.d))

    __radd__ = __add__

    def __neg__(self):
        return Function({m: -c for m, c in self.n.items()}, self.d)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        other = rational(other)
        return Function(multiply(self.n, other.n), multiply(self.d, other.d))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = rational(other)
        return self * Function(other.d, other.n)

    def __rtruediv__(self, other):
        return rational(other) / self

    def __pow__(self, exponent):
        if type(exponent) is not int or exponent < 0:
            raise ValueError("expected a nonnegative integer power")
        result = rational(1)
        for _ in range(exponent):
            result *= self
        return result

    def diff(self, variable):
        return (Function(derivative(self.n, variable)) -
                self * Function(derivative(self.d, variable))) / Function(self.d)

    def at(self, **values):
        """Simultaneous substitution, including into the denominator."""
        def evaluate(poly):
            result = rational(0)
            for m, c in poly.items():
                term = rational(c)
                for letter in m:
                    term *= values.get(letter, symbol(letter))
                result += term
            return result
        return evaluate(self.n) / evaluate(self.d)


def verify():
    counts = {"identities": 0, "positive": 0, "symbolic_mutations": 0}

    def equal(label, left, right):
        if (left - right).n:
            raise ValueError(f"nonzero polynomial residual in {label}")
        counts["identities"] += 1

    def positive(label, expr):
        # After parametrization every free symbol is strictly positive.
        # All coefficients in the numerator and denominator must share a sign.
        coeffs = [*expr.n.values(), *expr.d.values()]
        if not expr.n or not (min(coeffs) > 0 or max(coeffs) < 0):
            raise ValueError(f"missing positive coefficient proof for {label}")
        counts["positive"] += 1

    a, b, R, V, T, v, t, r, x, y = map(symbol, "abRVTvtrxy")
    P = R*T/(V-b) - a/V**2
    Vc, Tc, Pc = 3*b, 8*a/(27*b*R), a/(27*b**2)
    critical = {"V": Vc, "T": Tc}
    first = P.diff("V")
    second = first.diff("V")
    third = second.diff("V")
    stationary = 2*a*(V-b)**2/(R*V**3)
    equal("first derivative", first, R*(stationary-T)/(V-b)**2)
    equal("unique inflection on stationary curve", second.at(T=stationary),
          2*a*(3*b-V)/(V**4*(V-b)))
    equal("stationary temperature", stationary.at(V=Vc), Tc)
    equal("critical pressure", P.at(**critical), Pc)
    equal("zero critical slope", first.at(**critical), 0)
    equal("zero critical curvature", second.at(**critical), 0)
    cubic = third.at(**critical)
    equal("third derivative", cubic, -a/(81*b**5))
    positive("negative critical third derivative", -cubic)
    equal("compressibility factor", 8*Pc*Vc, 3*R*Tc)
    equal("nonattractive slope", first.at(a=0), -R*T/(V-b)**2)
    positive("repulsive gas rigidity", -first.at(a=0, V=b+x))
    positive("ideal gas rigidity", -first.at(a=0, b=0))

    # r is the density. Differentiate the regular extension at r = 0.
    Z = 1/(1-b*r) - a*r/(R*T)
    equal("density equation", P.at(V=1/r), r*R*T*Z)
    equal("dilute limit", Z.at(r=0), 1)
    B2 = Z.diff("r").at(r=0)
    TB = a/(b*R)
    equal("second virial coefficient", B2, b-a/(R*T))
    equal("Boyle root", B2.at(T=TB), 0)
    equal("Boyle ratio", 8*TB, 27*Tc)

    # For finite positive C_P and nonzero P_V, inversion requires T P_T + V P_V = 0.
    Ti = 2*TB*(1-b*r)**2
    Pi = a*r*(2-3*b*r)/b
    equal("inversion equation", T*P.diff("T")+V*first,
          b*R*(Ti.at(r=1/V)-T)/(V-b)**2)
    equal("inversion pressure", P.at(V=1/r, T=Ti), Pi)
    inversion_slope = first.at(T=Ti.at(r=1/V))
    equal("inversion slope", inversion_slope, -2*a*(V-b)/(b*V**3))
    positive("rigidity along inversion locus", -inversion_slope.at(V=b+x))
    equal("zero pressure, dilute", Pi.at(r=0), 0)
    equal("upper inversion temperature", Ti.at(r=0), 2*TB)
    equal("upper inversion ratio", 4*Ti.at(r=0), 27*Tc)
    dense = 2/(3*b)
    equal("zero pressure, dense", Pi.at(r=dense), 0)
    equal("lower inversion ratio", 4*Ti.at(r=dense), 3*Tc)

    wall = rational(1)/3
    gap = 3*v-1
    reduced = P.at(V=Vc*v, T=Tc*t)/Pc
    p = 8*t/gap - 3/v**2
    equal("corresponding states", (reduced+3/v**2)*gap, 8*t)
    equal("pressure reduction", reduced, p)
    ts = gap**2/(4*v**3)
    ps = (3*v-2)/v**3
    slope = p.diff("v")
    equal("spinodal", stationary.at(V=Vc*v), Tc*ts)
    equal("spinodal pressure", p.at(t=ts), ps)
    equal("zero spinodal slope", slope.at(t=ts), 0)
    equal("mechanical slope", slope, 24*(ts-t)/gap**2)
    equal("compressibility", -1/(v*slope), gap**2/(24*v*(t-ts)))
    equal("temperature bound", 1-ts, (v-1)**2*(4*v-1)/(4*v**3))
    positive("bound factor", (4*v-1).at(v=wall+x))
    equal("temperature derivative", ts.diff("v"), 3*gap*(1-v)/(4*v**4))
    equal("pressure derivative", ps.diff("v"), 6*(1-v)/v**4)
    equal("temperature maximum", ts.at(v=1), 1)
    equal("pressure maximum", ps.at(v=1), 1)
    equal("tensile sample", ps.at(v=rational(1)/2), -4)
    equal("pressure infimum", ps.at(v=wall), -27)
    equal("zero-pressure spinodal", ps.at(v=2*wall), 0)
    equal("superheating limit", 32*ts.at(v=2*wall), 27)
    positive("tensile interval", -ps.at(v=(1+2*x)/(3+3*x)))
    positive("compressed interval", ps.at(v=2*wall+x))
    positive("rising pressure", ps.diff("v").at(v=(1+3*x)/(3+3*x)))
    positive("falling pressure", -ps.diff("v").at(v=1+x))

    # x is distance from the wall. The two temperature charts span each
    # side of the spinodal at positive temperature for arbitrary y > 0.
    volume = wall+x
    spin = ts.at(v=volume)
    inside = slope.at(v=volume, t=spin/(1+y))
    outside = slope.at(v=volume, t=spin+y)
    positive("unstable slope", inside)
    positive("negative compressibility", 1/(volume*inside))
    positive("stable slope magnitude", -outside)
    positive("positive compressibility", -1/(volume*outside))
    equal("pole residue", (v-wall)*(p+3/v**2), 8*t/3)
    positive("wall lower bound", p.at(v=volume)+27-8*t/(3*x))
    positive("negative pressure below wall", -p.at(v=1/(3+x)))
    positive("formal extension to negative volume", -p.at(v=-x))
    offset = p.at(t=1)-1
    equal("critical isotherm", offset, -3*(v-1)**3/(v**2*gap))
    equal("critical isotherm derivative", offset.diff("v"),
          -6*(v-1)**2*(4*v-1)/(v**3*gap**2))
    positive("pressure below critical volume", offset.at(v=(1+3*x)/(3+3*x)))
    positive("pressure above critical volume", -offset.at(v=1+x))

    for label, observed, corrupted in (
        ("third derivative", cubic, -a/(9*b**5)),
        ("false tensile extremum", ps.diff("v").at(v=rational(1)/2), 0),
        ("inversion", Ti.at(r=0), TB),
        ("isotherm sign", offset, 3*(v-1)**3/(v**2*gap)),
    ):
        try:
            equal(label, observed, corrupted)
        except ValueError:
            counts["symbolic_mutations"] += 1
        else:
            raise RuntimeError(f"accepted false identity in {label}")
    for bad_volume in (0, wall):
        try:
            p.at(v=bad_volume)
        except ZeroDivisionError:
            counts["symbolic_mutations"] += 1
        else:
            raise RuntimeError("accepted pressure at a pole")
    return counts


if __name__ == "__main__":
    print(verify())
