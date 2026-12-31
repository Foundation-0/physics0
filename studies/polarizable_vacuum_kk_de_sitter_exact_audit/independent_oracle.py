"""Lagrange coefficients, discriminants, and an explicit orbit table."""

import argparse
from fractions import Fraction
from functools import cache
import json
import os
import stat
import sys

MEMBERS = (
    "CERTIFICATES.json", "README.md", "MANUSCRIPT.md", "BUNDLE_RECEIPT.json",
    "SHA256SUMS.txt", "independent_oracle.py", "verify_bundle.py",
    "verify_pv_kk_audit.py", "mutate_pv_kk_audit.py",
)


class IdentityFailure(Exception):
    pass


class CertificateFailure(Exception):
    pass


class UnsafePath(Exception):
    pass


def confirm(condition, name):
    if not condition:
        raise IdentityFailure(name)


def pairs(*numbers):
    result = []
    for number in numbers:
        value = Fraction(number)
        result.append([value.numerator, value.denominator])
    return result


def repeated(base, count):
    value = 1
    for _ in range(count):
        value *= base
    return value


def factorial(k):
    value = 1
    for integer in range(2, k + 1):
        value *= integer
    return value


def generalized_binomial(top, bottom):
    numerator = 1
    for j in range(bottom):
        numerator *= top - j
    return Fraction(numerator, factorial(bottom))


def pv_geometry():
    size = 8
    tree = [Fraction(repeated(k, k - 1), factorial(k)) for k in range(1, size + 1)]
    red = [0]
    for k in range(1, 7):
        pv = -Fraction(repeated(k - 1, k - 1), factorial(k))
        gr = generalized_binomial(Fraction(1, 2), k) * repeated(-2, k)
        red.append(pv - gr)
    confirm(red == [0, 0, 0, Fraction(-1, 6), Fraction(-1, 2), Fraction(-151, 120), Fraction(-109, 36)],
            "redshift identity")
    speed = []
    for k in range(5):
        schwarzschild = generalized_binomial(-3, k)
        if k:
            schwarzschild -= generalized_binomial(-3, k - 1)
        speed.append(Fraction(repeated(-2, k), factorial(k)) - schwarzschild * Fraction(1, 1 << k))
    confirm(speed == [0, 0, Fraction(-1, 4), Fraction(2, 3), Fraction(-43, 48)], "isotropic light speed")

    angles_pv, angles_gr = [], []
    for k in range(1, size + 1):
        # Coefficient of n(u)^k from Lagrange inversion after integration.
        density_pv = Fraction(repeated(2 * k, k), factorial(k))
        density_gr = sum(
            generalized_binomial(3 * k, j) * generalized_binomial(-k, k - j) * (-1 if (k - j) % 2 else 1)
            for j in range(k + 1)
        ) * Fraction(1, 1 << k)
        m = k // 2
        central = Fraction(factorial(2 * m), repeated(factorial(m), 2) * (1 << (2 * m)))
        moment = Fraction(central, 2) if k % 2 == 0 else Fraction(1, (2 * m + 1) * central)
        angles_pv.append(2 * density_pv * moment)
        angles_gr.append(2 * density_gr * moment)
    confirm(angles_pv[1] == 4, "second-order PV")
    confirm(angles_pv[2] == 48, "third-order PV")
    confirm(angles_pv[0] == 4 and angles_gr[:4] == [4, Fraction(15, 4), Fraction(128, 3), Fraction(3465, 64)],
            "low-order bending")
    ratios = [Fraction(angles_pv[k] - angles_gr[k], angles_gr[k]) for k in (1, 2)]
    confirm(ratios == [Fraction(1, 15), Fraction(1, 8)], "relative bending")

    stationary_u = Fraction(1, 2)
    radius = Fraction(1, stationary_u)
    confirm(1 - 2 * stationary_u == 0 and radius == 2, "photon turning point")
    # For h=e^{2u} delta and N=e^{-u}, use R_ij(h)-N^{-1} Hess_h N.
    # r*grad u is (-u,0,0); r² Hess u has diagonal (2u,-u,-u).
    hessian = [2, -1, -1]
    gradient_square = [1, 0, 0]
    laplacian = sum(hessian)
    diagonal = []
    for h, g in zip(hessian, gradient_square):
        spatial_ricci = [0, -h - laplacian, g - 1]
        lapse_hessian = [0, -h, 3 * g - 1]
        diagonal.append([a - b for a, b in zip(spatial_ricci, lapse_hessian)])
    ricci = [[0, -laplacian, 0], *diagonal]
    confirm(ricci == [[0, 0, 0], [0, 0, -2], [0, 0, 0], [0, 0, 0]], "phantom radial Ricci")
    source = [row[2] - Fraction(sum(r[2] for r in ricci), 2) for row in ricci]
    confirm(source == [1, -1, 1, 1] and source[1] - source[0] < 0, "radial null energy")
    return {
        "lambert_u": pairs(*tree), "redshift": pairs(*red), "coordinate_speed": pairs(*speed),
        "deflection_pv": pairs(*angles_pv), "deflection_gr": pairs(*angles_gr),
        "deflection_relative_excess": pairs(*ratios),
        "photon_radius_impact": pairs(radius, stationary_u, 2 * stationary_u),
        "ricci_polynomials": ricci, "einstein_coefficients": [int(n) for n in source],
    }


def stabilized_potentials():
    # Normalized potential V = a x - x^2 + x^m (b = c = 1). This engine derives
    # the windows from the discriminants of V' and V/x, solved by exact
    # evaluation at three parameter values, and from the repeated-root
    # condition V'' = 0; the primary instead reads linear roots in y = x^(m-2).
    def evaluate(coefficients, x):
        value = 0
        for c in reversed(coefficients):
            value = value * x + c
        return value

    def differentiate(coefficients):
        return [k * coefficients[k] for k in range(1, len(coefficients))]

    def multiply(left, right):
        out = [0] * (len(left) + len(right) - 1)
        for i, x in enumerate(left):
            for j, y in enumerate(right):
                out[i + j] += x * y
        return out

    def divide(numerator, denominator):
        rest = list(numerator) + [0] * len(denominator)
        out = [0] * (len(numerator) - len(denominator) + 1)
        for k in range(len(out) - 1, -1, -1):
            factor = Fraction(rest[k + len(denominator) - 1], denominator[-1])
            out[k] = factor
            for j in range(len(denominator)):
                rest[k + j] -= factor * denominator[j]
        confirm(all(v == 0 for v in rest), "polynomial division remainder")
        return out

    def remainder(numerator, modulus):
        rest = list(numerator) + [0] * len(modulus)
        for k in range(len(numerator) - len(modulus), -1, -1):
            factor = Fraction(rest[k + len(modulus) - 1], modulus[-1])
            for j in range(len(modulus)):
                rest[k + j] -= factor * modulus[j]
        result = rest[:len(modulus) - 1]
        while result and result[-1] == 0:
            result = result[:-1]
        return result

    def square_root(value):
        value = Fraction(value)
        n, d = value.numerator, value.denominator
        rn = 0
        while (rn + 1) * (rn + 1) <= n:
            rn += 1
        rd = 0
        while (rd + 1) * (rd + 1) <= d:
            rd += 1
        if rn * rn == n and rd * rd == d:
            return Fraction(rn, rd)
        return None

    def exact_sqrt(value):
        root = square_root(value)
        confirm(root is not None, "rational square root")
        return root

    def forms(m, a):
        W = [0, 0, -1] + [0] * (m - 3) + [1]
        first = differentiate(W)
        over = W[1:]
        return [a + first[0]] + first[1:], [a + over[0]] + over[1:], first, W

    def monic(coefficients):
        return [Fraction(c, coefficients[-1]) for c in coefficients]

    def discriminant_at(coefficients):
        mono = monic(coefficients)
        degree = len(mono) - 1
        q = mono[0]
        if degree == 2:
            p = mono[1]
            return p * p - 4 * q
        confirm(degree == 3 and mono[2] == 0, "depressed cubic shape")
        p = mono[1]
        return -4 * repeated(p, 3) - 27 * q * q

    def discriminant_root(m, which):
        # D(a) has degree at most two in a; recover it from D(0), D(1), D(-1).
        values = [discriminant_at(forms(m, a)[which]) for a in (0, 1, -1)]
        d0 = values[0]
        d1 = Fraction(values[1] - values[2], 2)
        d2 = Fraction(values[1] + values[2], 2) - d0
        if d2 == 0:
            confirm(d1 != 0, "linear discriminant")
            return Fraction(-d0, d1)
        confirm(d1 == 0 and d2 != 0, "even discriminant")
        return Fraction(-d0, d2)

    def repeated_root(m, which):
        # At a discriminant root the derivative has a repeated root; V'' = 0
        # gives x = -p/2 for a quadratic and x^2 = -p/3 for a depressed cubic.
        mono = monic(forms(m, 0)[which])
        p = mono[1]
        if len(mono) == 3:
            return Fraction(-p, 2)
        confirm(len(mono) == 4 and mono[2] == 0, "depressed cubic shape")
        return Fraction(-p, 3)

    cubic_min_t = repeated_root(3, 0)
    cubic_zero_t = repeated_root(3, 1)
    quartic_min_y = repeated_root(4, 0)
    quartic_zero_y = repeated_root(4, 1)
    cubic_params = sorted([discriminant_root(3, 1), discriminant_root(3, 0)])
    quartic_params = sorted([discriminant_root(4, 1), discriminant_root(4, 0)])
    confirm((cubic_min_t, cubic_zero_t) == (Fraction(1, 3), Fraction(1, 2))
            and (quartic_min_y, quartic_zero_y) == (Fraction(1, 6), Fraction(1, 3)),
            "stationary window bounds")
    confirm(cubic_params == [Fraction(1, 4), Fraction(1, 3)]
            and quartic_params == [Fraction(4, 27), Fraction(8, 27)],
            "parameter window discriminants")

    # Cross-check: the stationary endpoints map to the parameter endpoints.
    first3 = forms(3, 0)[2]
    a_poly3 = [-c for c in first3]
    confirm(sorted([evaluate(a_poly3, t) for t in (cubic_min_t, cubic_zero_t)]) == cubic_params,
            "cubic window map")
    first4 = forms(4, 0)[2]
    a_poly4 = [-c for c in first4]
    squared = multiply(a_poly4, a_poly4)
    confirm(all(squared[k] == 0 for k in range(1, len(squared), 2)), "quartic square shape")
    in_y = [squared[2 * k] for k in range(len(squared) // 2 + 1)]
    confirm(sorted([evaluate(in_y, t) for t in (quartic_min_y, quartic_zero_y)]) == quartic_params,
            "quartic window map")

    # Cubic midpoint: the window average, with the barrier from the closed
    # form (separation of the stationary roots)^3 / 2.
    t_mid = Fraction(cubic_min_t + cubic_zero_t, 2)
    a_mid = evaluate(a_poly3, t_mid)
    coeffs = [a_mid] + first3[1:]
    disc = coeffs[1] * coeffs[1] - 4 * coeffs[2] * coeffs[0]
    root = exact_sqrt(disc)
    separation = Fraction(root, coeffs[2])
    barrier = Fraction(repeated(separation, 3), 2)
    upper = Fraction(-coeffs[1] + root, 2 * coeffs[2])
    confirm(upper == t_mid
            and (t_mid, a_mid, barrier) == (Fraction(5, 12), Fraction(5, 16), Fraction(1, 432)),
            "cubic midpoint barrier")

    # Quartic midpoint in y = x^2: factor V' at the minimum, reduce the
    # barrier D(t) = V(t) - V(x_min) modulo the remaining quadratic, eliminate
    # t for the minimal polynomial of D, and solve it in Q(sqrt 5).
    y_mid = Fraction(quartic_min_y + quartic_zero_y, 2)
    a_squared_mid = evaluate(in_y, y_mid)
    x_min = exact_sqrt(y_mid)
    quartic_a_mid = exact_sqrt(a_squared_mid)
    derivative = [quartic_a_mid] + first4[1:]
    confirm(evaluate(derivative, x_min) == 0, "quartic midpoint stationary")
    quotient = divide(derivative, [-x_min, 1])
    confirm(quotient == [Fraction(-1), Fraction(2), Fraction(4)], "quartic quotient")
    potential = list(forms(4, 0)[3])
    potential[1] += quartic_a_mid
    minimum = evaluate(potential, x_min)
    shifted = list(potential)
    shifted[0] -= minimum
    reduced = remainder(shifted, quotient)
    confirm(len(reduced) == 2, "reduced barrier shape")
    beta, alpha = reduced[0], reduced[1]
    # Minimal polynomial: substitute t = (D - beta)/alpha into 4t^2 + 2t - 1.
    c2 = 4
    c1 = -8 * beta + 2 * alpha
    c0 = 4 * beta * beta - 2 * alpha * beta - alpha * alpha
    confirm([c0, c1, c2] == [Fraction(-1, 64), Fraction(11, 4), Fraction(4)]
            and [64 * c0, 64 * c1, 64 * c2] == [Fraction(-1), Fraction(176), Fraction(256)],
            "barrier minimal polynomial")

    def pair_sign_of(pair):
        r, s = pair
        if s == 0:
            return (r > 0) - (r < 0)
        if r == 0:
            return (s > 0) - (s < 0)
        if (r > 0) == (s > 0):
            return 1 if r > 0 else -1
        comparison = r * r - 5 * s * s
        if comparison == 0:
            return 0
        if comparison > 0:
            return 1 if r > 0 else -1
        return 1 if s > 0 else -1

    def pair_sqrt_value(value):
        root = square_root(value)
        if root is not None:
            return root, Fraction(0)
        scaled = square_root(Fraction(value, 5))
        confirm(scaled is not None, "pair square root")
        return Fraction(0), scaled

    disc_pair = pair_sqrt_value(c1 * c1 - 4 * c2 * c0)
    denominator = 2 * c2
    root_plus = (Fraction(-c1 + disc_pair[0], denominator), Fraction(disc_pair[1], denominator))
    root_minus = (Fraction(-c1 - disc_pair[0], denominator), Fraction(-disc_pair[1], denominator))
    barrier_pair = root_plus if pair_sign_of(root_plus) > 0 else root_minus
    other = root_minus if barrier_pair is root_plus else root_plus
    confirm(pair_sign_of(barrier_pair) > 0 > pair_sign_of(other), "quartic peak sign")
    rational, radical = barrier_pair
    confirm(minimum == Fraction(1, 16)
            and (y_mid, a_squared_mid, rational, radical)
            == (Fraction(1, 4), Fraction(1, 4), Fraction(-11, 32), Fraction(5, 32)),
            "quartic midpoint barrier")

    # Shape kinetic term from the inputs k_j (internal metric) and weyl
    # (Einstein-frame rescaling): K~ = k_j/(1-z) + weyl z/(1-z)^2 in z = chi^2.
    k_j = Fraction(1, 2)
    weyl = Fraction(3, 2)
    numerator = [int(2 * k_j), int(2 * (weyl - k_j)), 0]
    denominator_poly = multiply([1, -1], [1, -1])
    gap = [a - b for a, b in zip(numerator, denominator_poly)]
    confirm(numerator == [1, 2, 0] and gap == [0, 4, -1], "kinetic gap")

    # Attractive Casimir term leading as L -> 0+: V = a x - b x^2 - x^4 with
    # a = b = 1. The highest power sets the limit sign; V = -x(x^3 + x - 1)
    # with an increasing cubic factor, and V'' has only nonpositive coefficients.
    potential_casimir = [0, 1, -1, 0, -1]
    leading = 0
    for coefficient in reversed(potential_casimir):
        if coefficient != 0:
            leading = coefficient
            break
    sign = 1 if leading > 0 else -1
    second = differentiate(differentiate(potential_casimir))
    factor = [-1, 1, 0, 1]
    slope = differentiate(factor)
    confirm(multiply([0, -1], factor) == potential_casimir
            and evaluate(factor, 1) > 0
            and all(c >= 0 for c in slope) and any(c > 0 for c in slope)
            and all(c <= 0 for c in second) and any(c < 0 for c in second)
            and sign < 0, "Casimir obstruction")

    exponents = [(p + 4 - 2) // 2 for p in range(0, 7, 2)]
    confirm(exponents == [1, 2, 3, 4], "Einstein scaling")
    return {
        "cubic_stationary_window": pairs(cubic_min_t, cubic_zero_t),
        "cubic_parameter_window": pairs(*cubic_params),
        "cubic_midpoint": pairs(t_mid, a_mid, barrier),
        "quartic_stationary_window": pairs(quartic_min_y, quartic_zero_y),
        "quartic_parameter_window": pairs(*quartic_params),
        "quartic_midpoint": pairs(y_mid, a_squared_mid, rational, radical),
        "kinetic_numerator": numerator, "kinetic_gap": gap,
        "casimir_leading_sign": sign, "einstein_scaling": exponents,
    }


def arithmetic():
    p = 181
    confirm(p > 1 and all(p % k for k in range(2, p) if k * k <= p), "field characteristic")
    golden = [14, 168]
    cyclotomic = [7, 26, 155, 174]
    polys = [[p - 1, p - 1, 1], [1, 0, p - 1, 0, 1]]
    for roots, coefficients in zip((golden, cyclotomic), polys):
        for x in roots:
            result = 0
            for c in reversed(coefficients):
                result = (result * x + c) % p
            confirm(result == 0, "finite-field root")
        confirm(len(set(roots)) == len(coefficients) - 1 and coefficients[-1] == 1, "factorization degree")
    squares = {j * j % p for j in range(p)}
    confirm(21 not in squares, "non-split SIC base")
    return {"prime": p, "roots": [golden, cyclotomic], "coefficients": polys, "sic_base_nonsquare": 21}


# The same published vector in the basis a^i B^j t^k z^l.
CYCLOTOMIC_VECTOR = (
    (
        252, -104, 0, 52, 0, 8, 0, -4, 0, 40, 0, -20,
        24, 0, -48, 0, 24, 0, -48, 0, -6, 0, 12, 0,
        12, -8, 0, 4, 0, 8, 0, -4, 0, -8, 0, 4,
        -12, 0, 24, -12, -4, 0, 8, 0, 2, 0, -4, 0,
    ),
    (
        208, -224, 112, 64, -16, -28, -28, 8, 4, 28, -56, -44,
        48, -90, 18, 66, 6, -6, -24, 24, -12, 12, 6, -6,
        0, 56, -24, -40, 8, 20, -4, -16, -4, -12, 8, 12,
        -24, 18, 6, -18, -2, 2, 4, -4, 4, -4, -2, 2,
    ),
    (
        0, 52, -252, 52, 0, -4, 0, -4, 0, -20, 0, -20,
        0, 42, -114, 42, 0, 0, 12, 0, 0, 0, 18, 0,
        0, -20, 60, -20, 0, -4, 0, -4, 0, 4, 0, 4,
        0, -6, 30, -6, 0, 0, 0, 0, 0, 0, -6, 0,
    ),
    (
        -44, 184, 88, -92, -16, -40, 32, 20, 4, -32, -8, 16,
        -48, 48, 96, -24, -6, -36, 12, 18, 12, -12, -24, 6,
        36, -40, -72, 20, 8, 8, -16, -4, -4, 0, 8, 0,
        12, -24, -24, 12, 2, 4, -4, -2, -4, 4, 8, -2,
    ),
    (
        0, -224, 0, -80, 0, 56, 0, -52, 0, 28, 0, -8,
        -24, -42, 18, -42, -24, 0, 18, 0, 6, 0, 6, 0,
        0, -8, 24, 40, 0, -16, 0, 20, 0, 4, 0, -8,
        0, 18, 6, -6, 4, 0, -2, 0, -2, 0, -2, 0,
    ),
    (
        88, -92, -44, -92, 32, 20, -16, 20, -8, 16, 4, 16,
        0, -30, -42, 30, 0, -30, -42, 30, 0, 18, 0, -18,
        -24, -4, 12, -4, -16, -4, 8, -4, 8, 0, -4, 0,
        0, 18, 6, -18, 0, 6, 6, -6, 0, -6, 0, 6,
    ),
)


# z^k for k modulo 12, in the basis (1,z,z²,z³).
PHASES = (
    ((0, 1),), ((1, 1),), ((2, 1),), ((3, 1),), ((0, -1), (2, 1)), ((1, -1), (3, 1)),
    ((0, -1),), ((1, -1),), ((2, -1),), ((3, -1),), ((0, 1), (2, -1)), ((1, 1), (3, -1)),
)


def rotate(vector, phase, conjugate=False):
    out = [0] * 48
    for index, n in enumerate(vector):
        if n:
            block, degree = divmod(index, 4)
            exponent = (phase - degree if conjugate else phase + degree) % 12
            sign = -1 if conjugate and (block // 3) % 2 else 1
            for target, entry in PHASES[exponent]:
                out[4 * block + target] += n * sign * entry
    return tuple(out)


@cache
def multiplication_table():
    # Build each generator's small table directly, then take their tensor products.
    a_table = (((0, 1),), ((1, 1),), ((0, 21),), ((1, 21),))
    b_table = (((0, 0, 1),), ((1, 0, 1),), ((0, 0, -6), (0, 1, -2)))
    t_table = (((0, 1),), ((1, 1),), ((2, 1),), ((0, 2), (1, 6)), ((1, 2), (2, 6)))
    monomials = [(a, b, t, z) for a in range(2) for b in range(2) for t in range(3) for z in range(4)]
    return tuple(
        tuple(
            tuple((((a * 2 + b) * 3 + t) * 4 + z, c1 * c2 * c3 * c4)
                  for b, extra, c2 in b_table[b1 + b2]
                  for a, c1 in a_table[a1 + a2 + extra]
                  for t, c3 in t_table[t1 + t2]
                  for z, c4 in PHASES[z1 + z2])
            for a2, b2, t2, z2 in monomials
        )
        for a1, b1, t1, z1 in monomials
    )


def field_multiply(a, b, table):
    out = [0] * 48
    entries = [(j, v) for j, v in enumerate(b) if v]
    for i, value in enumerate(a):
        if value:
            row = table[i]
            for j, term in entries:
                weight = value * term
                for k, factor in row[j]:
                    out[k] += factor * weight
    return tuple(out)


def sic_orbit():
    d = len(CYCLOTOMIC_VECTOR)
    welch = [Fraction(n - 1, n * n - 1) for n in (d, 2 * d)]
    confirm(welch == [Fraction(1, 7), Fraction(1, 13)], "Welch values")
    table = multiplication_table()
    base = list(CYCLOTOMIC_VECTOR)
    # Sparse monomial matrices Z^b X^a act by (input column, z exponent).
    displacements = [
        [((row - a) % d, (2 * b * row) % 12) for row in range(d)]
        for a in range(d) for b in range(d)
    ]
    base_products = {
        (i, j): field_multiply(rotate(left, 0, conjugate=True), right, table)
        for i, left in enumerate(base) for j, right in enumerate(base)
    }

    @cache
    def term(i, j, shift):
        return rotate(base_products[i, j], shift)

    def gram(left, right):
        terms = [term(i, j, (rphase - lphase) % 12) for (i, lphase), (j, rphase) in zip(left, right)]
        return tuple(map(sum, zip(*terms)))

    norm = gram(displacements[0], displacements[0])
    # Certify Re(v0) > 0 from the stored vector by exact interval arithmetic.
    # The monomial a^i B^j t^k z^l evaluates to a^i t^k w^j exp(i pi (3j+l)/6)
    # with w = sqrt(6 + 2a); the cosine factor is exact in Q(sqrt 3).
    a_lo, a_hi = Fraction(9, 2), Fraction(23, 5)
    t_lo, t_hi = Fraction(5, 2), Fraction(8, 3)
    w_lo, w_hi = Fraction(19, 5), Fraction(4)
    r_lo, r_hi = Fraction(17, 10), Fraction(7, 4)
    confirm(a_lo * a_lo < 21 < a_hi * a_hi and r_lo * r_lo < 3 < r_hi * r_hi
            and w_lo * w_lo < 6 + 2 * a_lo < 6 + 2 * a_hi < w_hi * w_hi
            and repeated(t_lo, 3) - 6 * t_lo < 2 < repeated(t_hi, 3) - 6 * t_hi,
            "real embedding bounds")
    cosines = ((1, 0), (0, Fraction(1, 2)), (Fraction(1, 2), 0), (0, 0),
              (Fraction(-1, 2), 0), (0, Fraction(-1, 2)), (-1, 0))

    def interval_multiply(left, right):
        products = (left[0] * right[0], left[0] * right[1],
                    left[1] * right[0], left[1] * right[1])
        return min(products), max(products)

    def monomial_interval(index):
        a = index // 24
        b = (index // 12) % 2
        t = (index // 4) % 3
        z = index % 4
        interval = (Fraction(1), Fraction(1))
        for _ in range(a):
            interval = interval_multiply(interval, (a_lo, a_hi))
        for _ in range(t):
            interval = interval_multiply(interval, (t_lo, t_hi))
        for _ in range(b):
            interval = interval_multiply(interval, (w_lo, w_hi))
        c0, c1 = cosines[3 * b + z]
        if c1 >= 0:
            factor = (c0 + c1 * r_lo, c0 + c1 * r_hi)
        else:
            factor = (c0 + c1 * r_hi, c0 + c1 * r_lo)
        return interval_multiply(interval, factor)

    lower = Fraction(0)
    for index, coefficient in enumerate(base[0]):
        if coefficient:
            interval = monomial_interval(index)
            if coefficient >= 0:
                lower += coefficient * interval[0]
            else:
                lower += coefficient * interval[1]
    confirm(lower > 0 and any(norm), "positive norm")
    norm_square = field_multiply(norm, norm, table)

    @cache
    def modulus_seven(amplitude):
        return tuple(7 * n for n in field_multiply(amplitude, rotate(amplitude, 0, conjugate=True), table))

    count = 0
    for i, left in enumerate(displacements):
        for j, right in enumerate(displacements):
            amplitude = gram(left, right)
            if i == j:
                confirm(amplitude == norm, "SIC equal norm")
            else:
                confirm(modulus_seven(amplitude) == norm_square, "SIC overlap table")
                count += 1
    confirm(len(displacements) == 36 and count == 1260, "SIC pair count")
    return {"welch": pairs(*welch), "sic_dimension": d, "sic_states": len(displacements),
            "sic_ordered_pairs": count, "sic_overlap_squared": pairs(Fraction(1, 7))[0]}


def graph_cuts():
    # North pole 10, south pole 11, with two staggered pentagons.
    upper = tuple(range(5))
    lower = tuple(range(5, 10))
    shell = []
    for i in range(5):
        nxt = (i + 1) % 5
        shell.extend(((upper[i], upper[nxt]), (lower[i], lower[nxt]),
                      (upper[i], lower[i]), (upper[nxt], lower[i]),
                      (10, upper[i]), (11, lower[i])))
    spokes = [(12, i) for i in range(12)]
    vertices = {v for edge in shell + spokes for v in edge}
    degrees = {v: sum(v in edge for edge in shell + spokes) for v in vertices}
    trace = sum(degrees.values())
    confirm(len(vertices) == 13 and len(shell) + len(spokes) == 42 and trace == 84
            and sorted(degrees.values()) == [6] * 12 + [12], "cone degrees")
    minima = {}
    leaves = 0
    for code in range(1, 1 << 12):
        side = {i for i in range(12) if code & (1 << i)}
        cut = sum(len(side.intersection(edge)) == 1 for edge in shell)
        k = len(side)
        minima[k] = min(minima.get(k, len(shell)), cut)
        leaves += 1
    plain = min(k + v for k, v in minima.items())
    weighted = min(3 * k + 5 * v for k, v in minima.items())
    confirm(plain == 6 and weighted == 28 and leaves == 4095, "cone connectivity")
    # Any optimum costs at most the known feasible pair. For each shell weight
    # choose the smallest hub weight satisfying every integer cut constraint.
    ceiling = 5 * len(shell) + 3 * len(spokes)
    options = []
    for shell_weight in range(ceiling // len(shell) + 1):
        hub_weight = max(0, max(-((v * shell_weight - 26) // k) for k, v in minima.items()))
        options.append((len(shell) * shell_weight + len(spokes) * hub_weight, shell_weight, hub_weight))
    best = min(options)
    confirm(best == (186, 5, 3) and sum(cost == best[0] for cost, _, _ in options) == 1, "integer cut optimum")
    return {"vertices": len(vertices), "edges": len(shell) + len(spokes), "trace_A2": trace,
            "shell_min_boundaries": [minima[k] for k in range(1, 13)], "cuts": leaves,
            "edge_connectivity": plain, "weighted_connectivity": weighted,
            "optimal_weights": list(best[1:]), "optimal_cost": best[0]}


def ledger():
    # Balance at T = 1, in units of k_B ln 2 per bit: S_state = Q_bnd + S_gen.
    # Solve for the coefficients of (Pi_gen, T S_state) in -Q_bnd by
    # eliminating Q_bnd with the balance relation, an exact triangular system
    # over the basis (Q_bnd, S_gen, S_state).
    balance = (1, 1, -1)
    target = (-1, 0, 0)
    gamma = Fraction(target[0], balance[0])
    alpha = target[1] - gamma * balance[1]
    beta = target[2] - gamma * balance[2]
    released = [int(alpha), int(beta)]
    confirm(released == [1, -1], "Landauer heat versus generation")
    for generated, state in ((0, -1), (1, 0), (2, 1), (1, 3), (3, 2)):
        confirm(generated - state == alpha * generated + beta * state,
                "Landauer ledger identity")

    # Reversible erasure of one equiprobable bit: S_gen = 0, S_state = -1.
    memory_entropy = Fraction(-1)
    produced = Fraction(0)
    incoming = memory_entropy - produced
    q_out = -incoming
    confirm(produced == 0 and q_out == 1 > produced
            and q_out == alpha * produced + beta * memory_entropy,
            "Landauer heat versus generation")

    # Cyclic balance as an exact polynomial identity in
    # (Q_H, P_EM, S_gen, T_C, T_H). A monomial is encoded as an integer whose
    # base-8 digits are the exponents; rational expressions are
    # numerator/denominator pairs compared coefficient by coefficient.
    def encode(exponents):
        key = 0
        place = 1
        for e in exponents:
            key += e * place
            place *= 8
        return key

    def decode(key):
        out = []
        for _ in range(5):
            out.append(key % 8)
            key //= 8
        return out

    def variable(index):
        return {encode([1 if k == index else 0 for k in range(5)]): Fraction(1)}

    def add(left, right):
        out = {}
        for key in set(left) | set(right):
            value = left.get(key, 0) + right.get(key, 0)
            if value != 0:
                out[key] = value
        return out

    def mul(left, right):
        out = {}
        for k1, v1 in left.items():
            e1 = decode(k1)
            for k2, v2 in right.items():
                e2 = decode(k2)
                key = encode([a + b for a, b in zip(e1, e2)])
                out[key] = out.get(key, 0) + v1 * v2
        return {k: v for k, v in out.items() if v != 0}

    def scale(poly, factor):
        return {k: factor * v for k, v in poly.items()}

    def r_add(left, right):
        return (add(mul(left[0], right[1]), mul(right[0], left[1])), mul(left[1], right[1]))

    def r_mul(left, right):
        return mul(left[0], right[0]), mul(left[1], right[1])

    def r_div(left, right):
        return mul(left[0], right[1]), mul(left[1], right[0])

    def r_sub(left, right):
        return r_add(left, (scale(right[0], -1), right[1]))

    unit = {encode([0] * 5): Fraction(1)}
    qh, pem, sg, tc, th = (variable(k) for k in range(5))
    one = (unit, unit)
    total = r_add((qh, unit), (pem, unit))
    cold = r_mul((tc, unit), r_add(r_div((qh, unit), (th, unit)), (sg, unit)))
    work = r_sub(total, cold)
    eta = r_div(work, total)
    eta_c = r_sub(one, r_div((tc, unit), (th, unit)))
    xi = r_div((pem, unit), total)
    lhs = r_sub(one, eta)
    rhs = r_add(r_mul(r_sub(one, eta_c), r_sub(one, xi)),
                r_div(r_mul((tc, unit), (sg, unit)), total))
    difference = r_sub(lhs, rhs)
    confirm(not difference[0] and difference[1], "Carnot work balance")

    def cold_rejection(hot_input, electrical, ratio, generated):
        admissible_heat = hot_input >= 0
        admissible_work = electrical >= 0
        if not (admissible_heat and admissible_work and hot_input + electrical > 0
                and 0 < ratio <= 1 and generated >= 0):
            return None
        return ratio * hot_input + generated

    confirm(cold_rejection(-1, 2, Fraction(1, 2), 0) is None, "negative heat guard")
    confirm(cold_rejection(2, -1, Fraction(1, 2), 0) is None, "negative work guard")
    confirm(cold_rejection(1, 2, Fraction(1, 2), -1) is None, "negative entropy guard")
    # Unguarded counterexample, evaluated from the balance at
    # (Q_H, P_EM, T_C, T_H, S_gen) = (-1, 2, 1, 2, 0).
    total_value = -1 + 2
    failure = Fraction(total_value - 1 * (Fraction(-1, 2) + 0), total_value)
    confirm(failure == Fraction(3, 2), "unguarded rational failure")
    return {"released_heat_coefficients": released,
            "reversible_erasure": pairs(memory_entropy, -q_out, produced, q_out),
            "carnot_negative_heat_efficiency": pairs(failure)[0]}


QUESTIONS = (
    ("geometry", pv_geometry), ("moduli", stabilized_potentials), ("finite_field", arithmetic),
    ("frames", sic_orbit), ("graph", graph_cuts), ("thermodynamics", ledger),
)


def math_probe(section):
    answer = {}
    for name, question in QUESTIONS:
        if section in (name, "all"):
            answer[name] = question()
    return answer


def reject_float(token):
    raise CertificateFailure("JSON value violates the integer grammar")


def certificate_probe(base, expected):
    path = os.path.join(base, "CERTIFICATES.json")
    with open(path, "rb") as source:
        contents = source.read()
    if contents.startswith(bytes((239, 187, 191))):
        raise CertificateFailure("unexpected BOM")
    try:
        document = json.loads(contents.decode("utf-8"), parse_float=reject_float, parse_constant=reject_float)
    except (json.JSONDecodeError, UnicodeError) as issue:
        raise CertificateFailure("invalid certificate encoding") from issue
    payload = json.dumps(document, separators=(",", ":"), sort_keys=True, ensure_ascii=True)
    correct = json.dumps(expected, separators=(",", ":"), sort_keys=True, ensure_ascii=True)
    if contents != (payload + "\n").encode("ascii") or payload != correct:
        raise CertificateFailure("certificate differs from the independent result")


def root_directory(raw):
    full = raw if os.path.isabs(raw) else os.getcwd() + os.sep + raw
    current = os.sep
    for segment in full.split(os.sep):
        if segment:
            current = os.path.join(current, segment)
            if not stat.S_ISDIR(os.lstat(current).st_mode):
                raise UnsafePath("unresolved directory")
    directory = os.path.normpath(current)
    for member in MEMBERS:
        if not stat.S_ISREG(os.lstat(os.path.join(directory, member)).st_mode):
            raise UnsafePath("irregular input file")
    entries = [os.environ.get(variable) for variable in ("TMP", "TEMP", "TMPDIR")]
    for entry in (list(filter(None, entries)) or [os.path.join(os.sep, "tmp")]):
        for candidate in (os.path.normpath(os.path.join(os.getcwd(), entry)), os.path.realpath(entry)):
            if os.path.commonpath((directory, candidate)) == directory:
                raise UnsafePath("contained temporary location")
    return directory


def run():
    arg = argparse.ArgumentParser()
    arg.add_argument("--root", default=".")
    arg.add_argument("--math-only", action="store_true")
    arg.add_argument("--probe", choices=["all", *(name for name, _ in QUESTIONS)], default="all")
    options = arg.parse_args()
    if options.probe != "all" and not options.math_only:
        arg.error("a single probe requires math-only mode")
    try:
        directory = root_directory(options.root)
    except (UnsafePath, ValueError, OSError):
        print("GUARD-REJECT path")
        return 12
    current_stage = "math"
    try:
        answer = math_probe(options.probe)
        if not options.math_only:
            current_stage = "certificate"
            certificate_probe(directory, answer)
    except IdentityFailure as failure:
        print("MATH-REJECT", failure)
        return 10
    except CertificateFailure as failure:
        print("CERT-REJECT", failure)
        return 11
    except (OSError, ValueError, TypeError, KeyError, IndexError, RuntimeError, SyntaxError,
            ZeroDivisionError, AttributeError) as failure:
        print("CRASH", current_stage, type(failure).__name__, file=sys.stderr)
        return 1
    print("PASS", *answer.keys())
    return 0


if __name__ == "__main__":
    sys.exit(run())
