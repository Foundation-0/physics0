"""Exact matrix, orbital, density and classical transport checks."""

import itertools
import json
from fractions import Fraction as F
from math import gcd
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def records(name, fields, integers):
    keys = fields.split()
    for line in (DATA / (name + ".jsonl")).read_bytes().splitlines(keepends=True):
        row = json.loads(line)
        require(type(row) is dict and list(row) == keys, f"{name} schema")
        require(json.dumps(row, separators=(",", ":")).encode() + b"\n" == line,
                f"{name} encoding or duplicate key")
        for field, value in row.items():
            if field in integers:
                require(type(value) is int, f"{name}.{field} integer")
            else:
                require(type(value) is str and str(F(value)) == value,
                        f"{name}.{field} reduced rational")
                row[field] = F(value)
        yield tuple(row.values())


def reject(check, *args):
    try:
        check(*args)
    except ValueError:
        return 1
    raise ValueError(f"missed {check.__name__} fault in {args[0]}")


def mutate(check, row, *args):
    count = 0
    for i, value in enumerate(row):
        fault = row[:i] + (value + 1,) + row[i+1:]
        count += reject(check, fault, *args)
    return count


def level(row, index):
    n, energy = row
    # In the unnormalized monomial basis lowering differentiates, raising
    # multiplies by the indeterminate. H is their symmetrized product.
    raise_lower, lower_raise = index, index + 1
    require(n == index and n >= 0, "level index")
    require(2 * energy == lower_raise + raise_lower, "oscillator eigenvalue")


def landau(row, key):
    p, m, sign, k, area, b0, b1, flux, n0, n1, nu, density0, density1, sigma, rho = row
    require((p, m, sign, k, area) == key, "sequence or sample")
    require(min(area, b0, flux, n0, nu) > 0 and b1 > b0, "physical domain")
    require(flux == area * b0 and n0 == k * p, "torus orbitals or population")
    q, rem = divmod(flux, k)
    require(rem == 0 and q % 2 and gcd(p, q) == 1, "odd reduced denominator")
    require(q - 2 * m * p == sign and nu * flux == n0, "filling law")
    require(area * b1 - flux == q and n1 - n0 == p, "flux step")
    require(n1 == nu * area * b1, "same phase")
    require(area * density0 == n0 and area * density1 == n1, "density")
    require((density1 - density0) / (b1 - b0) == sigma == nu, "Streda slope")
    require(-rho * sigma == 1, "plateau sign")


def orbit_count(area, field, expected):
    # Choose L_y=1, L_x=A. One axial flux quantum advances the guiding
    # center by 1/field. Count distinct positions before the first return.
    displacement = (1 / field) / area
    period = displacement.denominator
    step = displacement.numerator
    require(step == 1 and period > 0, "nonintegral magnetic flux")
    position = 0
    for count in range(1, expected + 1):
        position = (position + step) % period
        if position == 0:
            require(count == expected, "premature orbit closure")
            return count
    raise ValueError("orbit did not close")


def tensor(a, b):
    return ((a, b), (-b, a))


def determinant(matrix):
    (a, b), (c, d) = matrix
    return a * d - b * c


def inverse(left, right):
    # Check every entry in both orders, including the two off-diagonal signs.
    for first, second in ((left, right), (right, left)):
        for i, row in enumerate(first):
            for j, column in enumerate(zip(*second)):
                value = row[0] * column[0] + row[1] * column[1]
                require(value == int(i == j), "matrix residual")
    require(determinant(left) * determinant(right) == 1, "determinant residual")


def hall(row, key):
    u, v, h, x, y, d = row
    require((u, v, h) == key and h > 0, "conductivity sample")
    require(d == u*u + v*v and d > 0, "singular or incorrect determinant")
    require(u*x - v*y == d and u*y + v*x == 0, "integer residual")
    a, b, rx, ry = F(u, h), F(v, h), F(h*x, d), F(h*y, d)
    sigma = tensor(a, b)
    inverse(sigma, tensor(rx, ry))
    if a == 0:
        require(rx == 0 and ry == -1 / b, "dissipationless plateau")
        # Check the symmetric bilinear form on a basis and its sum.
        for i, j in ((1, 0), (0, 1), (1, 1)):
            require(i * (rx*i + ry*j) + j * (-ry*i + rx*j) == 0, "Joule power")
    elif b == 0:
        require(rx == 1 / a and ry == 0, "zero Hall response")
    else:
        require(1 / a - rx == b*b / (a * determinant(sigma)) > 0, "scalar obstruction")
        require(0 < rx < a / (b*b), "vanishing longitudinal bound")
    return rx, ry


def hall_domain(fractions):
    # Primitive triples represent rational first rows without repeated scales.
    keys = set()
    for h in range(1, 10):
        for v in range(-32, 33):
            for u in range(25):
                if (u or v) and gcd(gcd(u, v), h) == 1:
                    keys.add((u, v, h))
    for nu in fractions:
        keys.add((0, nu.numerator, nu.denominator))
        keys.add((0, -nu.numerator, nu.denominator))
    for scale in (10, 100, 1000, 10000, 100000, 1000000):
        keys.update(((1, 0, scale), (1, scale, scale), (1, -scale, scale)))
    keys.add((1000000, -999999, 1))
    return sorted(keys)


def drude(row, sample):
    n, e, mass, tau, field, step, xx, xy, xy1, slope = row
    require(row[:6] == sample and min(n, e, mass, tau, step) > 0, "Drude sample")
    require(0 < slope == (xy1 - xy) / step and slope * n * e == 1, "nonflat Hall law")
    require(xx > 0 and xx * n * e**2 * tau == mass, "longitudinal dissipation")
    # Reconstruct the conductivity from the zero-field response and Hall angle.
    for b, transverse in ((field, xy), (field + step, xy1)):
        angle = e * tau * b / mass
        diagonal = n * e**2 * tau / (mass * (1 + angle**2))
        inverse(tensor(diagonal, -diagonal * angle), tensor(xx, transverse))


def check_landau():
    mutations = 0
    levels = records("levels", "n E", {"n"})
    for index, row in zip(range(64), levels, strict=True):
        level(row, index)
        mutations += mutate(level, row, index)
    keys = [(p, 0, 1) for p in range(1, 13)]
    keys.extend((p, m, sign) for m in range(1, 5) for p in range(1, 9) for sign in (-1, 1))
    sizes = {1: F(3, 2), 3: F(7, 5), 11: F(11), 37: F(29, 7)}
    samples = [(*key, k, area) for key in keys for k, area in sizes.items()]
    rows = records("landau", "p m sign k A B B1 N_phi N N1 nu n n1 sigma_xy rho_xy",
                   {"p", "m", "sign", "k", "N_phi", "N", "N1"})
    plateaus = {}
    orbitals = 0
    for key, row in zip(samples, rows, strict=True):
        landau(row, key)
        mutations += mutate(landau, row, key)
        area, b0, b1, flux, _, _, nu = row[4:11]
        orbitals += orbit_count(area, b0, flux)
        orbitals += orbit_count(area, b1, flux + nu.denominator)
        plateaus[nu] = row[-1]
    mutations += reject(orbit_count, F(1), F(3, 2), 2)
    mutations += reject(orbit_count, F(1), F(3), 2)
    mutations += reject(orbit_count, F(1), F(3), 4)
    require(orbitals == 156816, "guiding center coverage")
    require(len(plateaus) == 72 and F(1, 3) in plateaus and F(2, 5) in plateaus,
            "integer, Laughlin and Jain coverage")
    print(f"Landau levels=64 samples={len(samples)} fillings={len(plateaus)} "
          f"orbitals={orbitals} mutations_rejected={mutations}")
    return plateaus


def check_hall(plateaus):
    singular = (0, 0, 1, 0, 0, 0)
    mutations = reject(hall, singular, singular[:3])
    pure = controls = mixed = 0
    keys = hall_domain(plateaus)
    rows = records("hall", "u v h x y D", {"u", "v", "h", "x", "y", "D"})
    inverses = {}
    for key, row in zip(keys, rows, strict=True):
        inverses[key] = hall(row, key)
        mutations += mutate(hall, row, key)
        if key[0] == 0:
            pure += 1
        elif key[1] == 0:
            controls += 1
        else:
            mixed += 1
    for nu, rho in plateaus.items():
        require(inverses[(0, nu.numerator, nu.denominator)] == (0, rho),
                "density and Hall tables disagree")
    previous = 1
    for k in range(1, 7):
        h = 10**k
        rx = inverses[(1, h, h)][0]
        require(0 < rx < previous and inverses[(1, 0, h)][0] == h, "scalar limit")
        previous = rx
    require((pure, controls, mixed) == (472, 147, 11789), "Hall coverage")
    print(f"Hall rows={len(keys)} plateaus={pure} zero_field={controls} "
          f"scalar_obstructions={mixed} residual=0 mutations_rejected={mutations}")


def check_drude():
    samples = itertools.product(map(F, ("1", "2/3", "5", "7/11")), map(F, ("1", "3/2")),
                                map(F, ("1", "2", "5/7")), map(F, ("1", "11/3", "1/5")),
                                map(F, ("-5", "-2/3", "0", "3/4", "9")), map(F, ("1/7", "3")))
    rows = records("drude", "n e mass tau B delta xx xy xy1 slope", set())
    count = mutations = 0
    for sample, row in zip(samples, rows, strict=True):
        drude(row, sample)
        mutations += mutate(drude, row, sample)
        count += 1
    require(count == 720, "Drude coverage")
    print(f"Drude intervals={count} flat=0 mutations_rejected={mutations}")


if __name__ == "__main__":
    check_hall(check_landau())
    check_drude()
