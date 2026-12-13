"""Hydrogen radial equations and angular splitting, with oscillator controls."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, prod


def require(condition, label):
    if not condition:
        raise ValueError(label)


def reject(label, function, *args):
    try:
        function(*args)
    except ValueError as exc:
        if str(exc) == label:
            return
        raise
    raise ValueError(f"undetected corruption in {label}")


def move(i, j, source):
    """E_ij = x_i ∂_j on monomials. Return one coefficient and its destination."""
    power = source[j]
    dest = list(source)
    if power:
        dest[j] -= 1
        dest[i] += 1
    return power, tuple(dest)


def check_brackets(states, units):
    # [E_ij,E_kl] = δ_jk E_il − δ_il E_kj, including the diagonal components.
    checks = 0
    for i, j, k, h in product(range(3), repeat=4):
        for s in states:
            residual = defaultdict(int)
            for a, b, c, d, sign in ((i, j, k, h, 1), (k, h, i, j, -1)):
                x, middle = units[c, d, s]
                y, dest = units[a, b, middle]
                residual[dest] += sign*x*y
                if b == c:
                    z, dest = units[a, d, s]
                    residual[dest] -= sign*z
            require(not any(residual.values()), "oscillator commutator")
            checks += 1
    return checks


def oscillator(number):
    states = [s for s in product(range(number+1), repeat=3) if sum(s) == number]
    require(len(states) == comb(number+2, 2), "oscillator dimension")
    squared_norms = {s: prod(map(factorial, s)) for s in states}
    units = {(i, j, s): move(i, j, s) for i, j in product(range(3), repeat=2)
             for s in states}
    traceless = {}
    for (i, j, s), (value, dest) in units.items():
        require(dest in squared_norms, "number conservation")
        if value:
            back, origin = units[j, i, dest]
            require(origin == s and value*squared_norms[dest] == back*squared_norms[s],
                    "oscillator adjoint")
        traceless[i, j, s] = (value - F(number, 3) if i == j else value), dest
    for s in states:
        require(sum(traceless[i, i, s][0] for i in range(3)) == 0, "trace relation")
    for i, j in product(range(3), repeat=2):
        columns = (traceless[i, j, s] for s in states)
        trace = sum(c for s, (c, dest) in zip(states, columns) if s == dest)
        require(trace == 0, "generator trace")
    checks = check_brackets(states, units) + check_brackets(states, traceless)
    if number:
        damaged = dict(units)
        damaged[0, 1, (0, number, 0)] = 0, (0, number, 0)
        reject("oscillator commutator", check_brackets, states, damaged)
    return len(states), checks


def laguerre(degree, parameter):
    """Ascending coefficients of L_degree^parameter, allowing rational parameter."""
    def choose(top, k):
        return F(prod(top-i for i in range(k)), factorial(k))

    return [(-1)**i * choose(degree+parameter, degree-i) / factorial(i)
            for i in range(degree+1)]


def differentiate(t, polynomial):
    # Strip x^(t−1) exp(−x/2) after differentiating x^t exp(−x/2) P(x).
    result = [0] * (len(polynomial)+1)
    for i, c in enumerate(polynomial):
        result[i] += (t+i)*c
        result[i+1] -= F(c, 2)
    return result


def radial(ell, alpha, t, nu, energy, polynomial):
    """Atomic units, x=2r/ν. Check r²u'' + (2Er² + 2r − B)u = 0."""
    barrier = ell*(ell+1) - 2*alpha
    require(t > F(1, 2) and t*(t-1) == barrier, "larger indicial root")
    require(nu > 0 and polynomial[0] and polynomial[-1], "radial boundary")
    residual = differentiate(t-1, differentiate(t, polynomial))
    for i, c in enumerate(polynomial):
        residual[i] -= barrier*c
        residual[i+1] += nu*c
        residual[i+2] += energy*nu**2*F(c, 2)
    require(not any(residual), "radial equation")


def moment(polynomial, power):
    # Integral of x^power exp(−x) P(x)^2 on the positive half-line.
    result = sum(a*b*factorial(power+i+j) for i, a in enumerate(polynomial)
                 for j, b in enumerate(polynomial))
    require(result > 0, "positive radial integral")
    return result


def coulomb(n):
    slopes = []
    for ell in range(n):
        t = ell+1
        poly = laguerre(n-t, 2*t-1)
        radial(ell, 0, t, n, F(-1, 2*n*n), poly)
        # A central perturbation is diagonal in (ℓ,m) inside each Coulomb shell.
        slope = -F(4, n*n) * moment(poly, 2*t-2) / moment(poly, 2*t)
        slopes.append(slope)
    require(len(set(slopes)) == n, "distinct first-order shifts")
    return slopes


def split_pair():
    # Subcritical attractive perturbation, with the larger exponent at the origin.
    alpha = F(35, 288)
    levels = []
    for ell, t, energy in ((0, F(7, 12), -F(72, 361)), (1, F(23, 12), -F(72, 529))):
        degree = 1-ell
        nu = degree+t
        poly = laguerre(degree, 2*t-1)
        radial(ell, alpha, t, nu, energy, poly)
        require(len(poly) == degree+1 and (not degree or poly[0]*poly[1] < 0),
                "radial node count")
        levels.append(energy)
        reject("radial equation", radial, ell, alpha, t, nu, -F(1, 8), poly)
        reject("larger indicial root", radial, ell, alpha, 1-t, nu, energy, poly)
    require(levels[0] < levels[1] < -F(1, 8), "2s and 2p splitting")
    reject("radial equation", radial, 0, alpha, F(7, 12), F(19, 12), -F(72, 361),
           [F(7, 6), 1])


def check_row(row, n, count, slopes):
    orbital = sum(2*ell+1 for ell in range(n))
    require(orbital == n*n and (count == orbital) == (n == 1), "shell dimensions")
    spin = F(n-1, 2)
    casimir = 4*spin*(spin+1)
    require(casimir.denominator == 1, "integral Casimir")
    integers = dict(n=n, orbital=orbital, capacity=2*orbital, oscillator=count,
                    casimir=int(casimir))
    expected = dict(integers, energy=str(F(-1, casimir+1)), j=str(spin),
                    shifts=list(map(str, slopes)))
    require(row == expected and all(type(row[key]) is int for key in integers), "shell row")


def verify(rows):
    records = list(rows)
    require(len(records) == 6, "shell coverage")
    split_pair()
    mutations = 5
    states = checks = shifts = 0
    for n, row in enumerate(records, 1):
        count, tests = oscillator(n-1)
        slopes = coulomb(n)
        check_row(row, n, count, slopes)
        states += count
        checks += tests
        shifts += len(slopes)
        mutations += int(n > 1)
        for key, value in row.items():
            if type(value) is int:
                bad = value + 1
            elif key == "shifts":
                bad = ["0", *value[1:]]
            else:
                bad = str(F(value)+1)
            reject("shell row", check_row, {**row, key: bad}, n, count, slopes)
            mutations += 1
    return dict(shells=len(records), oscillator_states=states, bracket_actions=checks,
                coulomb_radials=shifts, shifts=shifts, perturbed_radials=2, mutations=mutations)
