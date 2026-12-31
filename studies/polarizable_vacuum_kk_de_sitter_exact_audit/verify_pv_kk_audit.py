"""Composition, coefficient identities, and displacement covariance."""

import argparse
from fractions import Fraction
from functools import cache
import json
import os
import stat
import sys

SIZE = 9
FILES = (
    "README.md", "MANUSCRIPT.md", "verify_pv_kk_audit.py",
    "independent_oracle.py", "mutate_pv_kk_audit.py", "verify_bundle.py",
    "CERTIFICATES.json", "BUNDLE_RECEIPT.json", "SHA256SUMS.txt",
)


class MathReject(Exception):
    pass


class CertReject(Exception):
    pass


class GuardReject(Exception):
    pass


def require(label, result):
    if not result:
        raise MathReject(label)


def rational_list(values):
    return [[Fraction(value).numerator, Fraction(value).denominator] for value in values]


def product(a, b):
    out = [0] * SIZE
    for i, x in enumerate(a):
        for j, y in enumerate(b[:SIZE - i]):
            out[i + j] += x * y
    return out


def compose(outer, inner):
    out = [0] * SIZE
    for coefficient in reversed(outer):
        out = product(out, inner)
        out[0] += coefficient
    return out


def invert_argument(series):
    out = [0, Fraction(1, series[1])] + [0] * (SIZE - 2)
    for k in range(2, SIZE):
        out[k] = Fraction(-compose(series, out)[k], series[1])
    return out


def binomial(exponent, scale):
    out = [1]
    for k in range(1, SIZE):
        out.append(Fraction(out[-1] * (exponent + 1 - k) * scale, k))
    return out


def exponential(scale):
    out = [1]
    for k in range(1, SIZE):
        out.append(Fraction(out[-1] * scale, k))
    return out


def wallis(k):
    value = Fraction(1, 2) if k % 2 == 0 else Fraction(1)
    for j in range(k, 1, -2):
        value *= Fraction(j - 1, j)
    return value


def deflection(argument_factor, log_index):
    inverse = invert_argument([0] + argument_factor[:-1])
    optical_log = compose(log_index, inverse)
    return [2 * k * optical_log[k] * wallis(k) for k in range(1, SIZE)]


def radial_curvature():
    # Coefficients of u after scaling derivatives by r or r squared.
    a1, a2 = [0, 1], [0, -2]
    b1, c1, c2 = [0, -1], [1, -1], [-1, 2]
    combo = [a + 2 * c - b for a, b, c in zip(a1, b1, c1)]
    temporal = [-v - w for v, w in zip(a2 + [0], product(a1, combo))]
    radial = [
        -v - w - 2 * (z + t)
        for v, w, z, t in zip(
            a2 + [0], product(a1, [a - b for a, b in zip(a1, b1)]),
            c2 + [0], product(c1, [c - b for c, b in zip(c1, b1)]),
        )
    ]
    angle = [v - w - z for v, w, z in zip([1, 0, 0], c2 + [0], product(c1, combo))]
    return [temporal, radial, angle, angle]


def geometry():
    u = invert_argument([0] + exponential(-1)[:-1])
    pv = compose(exponential(-1), u)
    gr = binomial(Fraction(1, 2), -2)
    redshift = [p - g for p, g in zip(pv, gr)][:7]
    require("redshift", redshift == [0, 0, 0, Fraction(-1, 6), Fraction(-1, 2),
                                    Fraction(-151, 120), Fraction(-109, 36)])
    gr_speed = product([1, Fraction(-1, 2)], binomial(-3, Fraction(1, 2)))
    speed = [p - g for p, g in zip(exponential(-2), gr_speed)][:5]
    require("isotropic light speed", speed == [0, 0, Fraction(-1, 4), Fraction(2, 3), Fraction(-43, 48)])

    pv_angles = deflection(exponential(-2), [0, 2])
    gr_log = [0] * SIZE
    half_degree = 1
    for k in range(1, SIZE):
        half_degree *= 2
        gr_log[k] = Fraction(3 * (-1 if k % 2 == 0 else 1) + 1, k * half_degree)
    gr_angles = deflection(gr_speed, gr_log)
    require("PV second order", pv_angles[1] == 4)
    require("PV third order", pv_angles[2] == 48)
    require("GR impact coefficients", gr_angles[:4] == [4, Fraction(15, 4), Fraction(128, 3), Fraction(3465, 64)])
    for k, value in enumerate(pv_angles, 1):
        coefficient = 1
        for j in range(1, k + 1):
            coefficient *= Fraction(2 * k, j)
        require("PV Lagrange coefficient " + str(k), value == 2 * wallis(k) * coefficient)
    excess = [Fraction(pv_angles[i], gr_angles[i]) - 1 for i in (1, 2)]
    require("deflection excess", excess == [Fraction(1, 15), Fraction(1, 8)])

    optical_exponent = 2
    photon = [optical_exponent, Fraction(1, optical_exponent), 1]
    slopes = [1 - Fraction(optical_exponent, r) for r in
              (photon[0] - 1, photon[0], photon[0] + 1)]
    require("photon sphere", photon == [2, Fraction(1, 2), 1]
            and slopes[0] < slopes[1] == 0 < slopes[2])
    curvature = radial_curvature()
    require("phantom radial Ricci", curvature == [[0, 0, 0], [0, 0, -2], [0, 0, 0], [0, 0, 0]])
    einstein = [2 * row[2] - sum(item[2] for item in curvature) for row in curvature]
    require("Einstein source", einstein == [2, -2, 2, 2])
    return {
        "lambert_u": rational_list(u[1:]), "redshift": rational_list(redshift),
        "coordinate_speed": rational_list(speed), "deflection_pv": rational_list(pv_angles),
        "deflection_gr": rational_list(gr_angles), "deflection_relative_excess": rational_list(excess),
        "photon_radius_impact": rational_list(photon), "ricci_polynomials": curvature,
        "einstein_coefficients": [v // 2 for v in einstein],
    }


def quadratic_multiply(left, right):
    a, b = left
    c, d = right
    return a * c + 5 * b * d, a * d + b * c


def quadratic_subtract(left, right):
    return tuple(a - b for a, b in zip(left, right))


# Exact polynomial helpers. Coefficient lists run from the constant term up.


def poly_differentiate(coefficients):
    return [k * coefficients[k] for k in range(1, len(coefficients))]


def poly_add(left, right):
    size = max(len(left), len(right))
    out = []
    for k in range(size):
        a = left[k] if k < len(left) else 0
        b = right[k] if k < len(right) else 0
        out.append(a + b)
    return out


def poly_subtract(left, right):
    size = max(len(left), len(right))
    out = []
    for k in range(size):
        a = left[k] if k < len(left) else 0
        b = right[k] if k < len(right) else 0
        out.append(a - b)
    return out


def poly_scale(coefficients, factor):
    return [factor * c for c in coefficients]


def poly_multiply(left, right):
    out = [0] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            out[i + j] += x * y
    return out


def poly_eval(coefficients, x):
    value = 0
    for coefficient in reversed(coefficients):
        value = value * x + coefficient
    return value


def poly_divide(numerator, denominator):
    # Exact quotient; the division must leave no remainder.
    require("polynomial division shape", len(numerator) >= len(denominator) > 0)
    rest = list(numerator) + [0] * len(denominator)
    quotient = [0] * (len(numerator) - len(denominator) + 1)
    for k in range(len(quotient) - 1, -1, -1):
        factor = Fraction(rest[k + len(denominator) - 1], denominator[-1])
        quotient[k] = factor
        for j in range(len(denominator)):
            rest[k + j] -= factor * denominator[j]
    require("polynomial division remainder", all(v == 0 for v in rest))
    return quotient


def integer_sqrt(value):
    require("integer square root argument", value >= 0)
    root = 0
    while (root + 1) * (root + 1) <= value:
        root += 1
    return root


def perfect_square_root(value):
    value = Fraction(value)
    numerator = integer_sqrt(value.numerator)
    denominator = integer_sqrt(value.denominator)
    if numerator * numerator == value.numerator and denominator * denominator == value.denominator:
        return Fraction(numerator, denominator)
    return None


def rational_sqrt(value):
    root = perfect_square_root(value)
    require("rational square root", root is not None)
    return root


def quadratic_roots(coefficients):
    # Exact rational roots of a x^2 + b x + c from [c, b, a].
    c, b, a = coefficients
    discriminant = b * b - 4 * a * c
    root = rational_sqrt(discriminant)
    return [Fraction(-b + root, 2 * a), Fraction(-b - root, 2 * a)]


# Arithmetic in Q(sqrt 5): a pair (r, s) means r + s sqrt 5.


def pair_add(left, right):
    return left[0] + right[0], left[1] + right[1]


def pair_scale(pair, factor):
    return factor * pair[0], factor * pair[1]


def pair_sign(pair):
    rational, radical = pair
    if radical == 0:
        return (rational > 0) - (rational < 0)
    if rational == 0:
        return (radical > 0) - (radical < 0)
    if (rational > 0) == (radical > 0):
        return 1 if rational > 0 else -1
    comparison = rational * rational - 5 * radical * radical
    if comparison == 0:
        return 0
    return 1 if (comparison > 0) == (rational > 0) else -1


def pair_sqrt(value):
    # Exact square root of a rational pair known to be a square in Q(sqrt 5).
    rational, radical = value
    require("pair square root input", radical == 0)
    root = perfect_square_root(rational)
    if root is not None:
        return root, Fraction(0)
    scaled = perfect_square_root(Fraction(rational, 5))
    require("pair square root", scaled is not None)
    return Fraction(0), scaled


# Polynomials in the parameter a, stored as triples (c0, c1, c2) for
# c0 + c1 a + c2 a^2. Only the constant term of V' or V/x carries a.


def param_constant(value):
    return Fraction(value), Fraction(0), Fraction(0)


def param_add(left, right):
    return tuple(left[k] + right[k] for k in range(3))


def param_subtract(left, right):
    return tuple(left[k] - right[k] for k in range(3))


def param_scale(value, factor):
    return tuple(factor * value[k] for k in range(3))


def param_multiply(left, right):
    out = [Fraction(0)] * 5
    for i in range(3):
        for j in range(3):
            out[i + j] += left[i] * right[j]
    require("parameter degree", out[3] == 0 and out[4] == 0)
    return tuple(out[:3])


def linear_window_root(coefficients, step, label):
    # The polynomial has only a constant and an x^step term; read linearly in y.
    require(label + " window shape",
            all(coefficients[k] == 0 for k in range(len(coefficients)) if k != 0 and k != step))
    return Fraction(-coefficients[0], coefficients[step])


def discriminant_root(coefficients, label):
    # Discriminant in x of the monic form, solved exactly for the parameter.
    # Quadratic x^2 + p x + q: D = p^2 - 4q (linear in a).
    # Depressed cubic x^3 + p x + q: D = -4p^3 - 27q^2 (even in a).
    leading = coefficients[-1]
    require(label + " leading coefficient",
            leading[1] == 0 and leading[2] == 0 and leading[0] != 0)
    monic = [param_scale(c, Fraction(1, leading[0])) for c in coefficients]
    degree = len(monic) - 1
    q = monic[0]
    if degree == 2:
        require(label + " quadratic shape", monic[2] == param_constant(1))
        p = monic[1]
        discriminant = param_subtract(param_multiply(p, p), param_scale(q, 4))
    else:
        require(label + " cubic shape",
                degree == 3 and monic[2] == param_constant(0) and monic[3] == param_constant(1))
        p = monic[1]
        cubed = param_multiply(param_multiply(p, p), p)
        discriminant = param_subtract(param_scale(cubed, -4), param_scale(param_multiply(q, q), 27))
    d0, d1, d2 = discriminant
    if d2 == 0:
        require(label + " linear discriminant", d1 != 0)
        return Fraction(-d0, d1)
    require(label + " even discriminant", d1 == 0 and d2 != 0)
    return Fraction(-d0, d2)


def moduli():
    # Normalized size potential V = a x - x^2 + x^m (b = c = 1); every window
    # below is a scale-invariant ratio, so the normalization loses nothing.
    # W = V - a x collects the known terms; a cancels from V - x V'.
    windows = {}
    forms = {}
    for m in (3, 4):
        step = m - 2
        W = [0, 0, -1] + [0] * (m - 3) + [1]
        first = poly_differentiate(W)
        second = poly_differentiate(first)
        stationary = poly_subtract(W, [0] + first)
        require("height window factor " + str(m), stationary[0] == 0 and stationary[1] == 0)
        # V'' = -2 + m(m-1) y and (V - xV')/x^2 = 1 - (m-1) y, y = x^step.
        lo = linear_window_root(second, step, "curvature")
        hi = linear_window_root(stationary[2:], step, "height")
        require("nonempty window " + str(m), lo < hi)
        windows[m] = (lo, hi)
        # V' = a + W' and V/x = a + W/x; only the constant term carries a.
        over = W[1:]
        require("quotient shape " + str(m), over[0] == 0)
        derivative_form = [(Fraction(0), Fraction(1), Fraction(0))] + \
            [param_constant(c) for c in first[1:]]
        quotient_form = [(Fraction(0), Fraction(1), Fraction(0))] + \
            [param_constant(c) for c in over[1:]]
        forms[m] = (derivative_form, quotient_form, first, W)

    # Parameter windows from the discriminants of V' and V/x.
    cubic_params = sorted([discriminant_root(forms[3][1], "cubic quotient"),
                           discriminant_root(forms[3][0], "cubic derivative")])
    quartic_params = sorted([discriminant_root(forms[4][1], "quartic quotient"),
                             discriminant_root(forms[4][0], "quartic derivative")])
    require("cubic discriminants", cubic_params == [Fraction(1, 4), Fraction(1, 3)])
    require("quartic discriminants", quartic_params == [Fraction(4, 27), Fraction(8, 27)])

    # Cross-check: the stationary endpoints map to the parameter endpoints.
    cubic_a = poly_scale(forms[3][2], -1)
    require("cubic window map",
            sorted([poly_eval(cubic_a, t) for t in windows[3]]) == cubic_params)
    quartic_a = poly_scale(forms[4][2], -1)
    squared = poly_multiply(quartic_a, quartic_a)
    require("quartic square shape", all(squared[k] == 0 for k in range(1, len(squared), 2)))
    in_y = [squared[2 * k] for k in range(len(squared) // 2 + 1)]
    require("quartic window map",
            sorted([poly_eval(in_y, t) for t in windows[4]]) == quartic_params)

    # Cubic midpoint: average of the window, stationary points by exact
    # quadratic solution, barrier by direct evaluation of V.
    lo, hi = windows[3]
    midpoint = Fraction(lo + hi, 2)
    cubic_a_mid = poly_eval(cubic_a, midpoint)
    potential = list(forms[3][3])
    potential[1] += cubic_a_mid
    roots = quadratic_roots([cubic_a_mid] + forms[3][2][1:])
    lower_root, upper_root = min(roots), max(roots)
    require("cubic midpoint location", upper_root == midpoint)
    barrier = poly_eval(potential, lower_root) - poly_eval(potential, upper_root)
    require("cubic midpoint barrier",
            (midpoint, cubic_a_mid, barrier) == (Fraction(5, 12), Fraction(5, 16), Fraction(1, 432)))

    # Quartic midpoint in y = x^2: factor V' at the minimum, solve the
    # remaining quadratic in Q(sqrt 5), and evaluate the barrier there.
    lo, hi = windows[4]
    y_mid = Fraction(lo + hi, 2)
    a_squared_mid = poly_eval(in_y, y_mid)
    x_min = rational_sqrt(y_mid)
    quartic_a_mid = rational_sqrt(a_squared_mid)
    derivative = [quartic_a_mid] + forms[4][2][1:]
    require("quartic midpoint stationary", poly_eval(derivative, x_min) == 0)
    quotient = poly_divide(derivative, [-x_min, 1])
    require("quartic quotient shape", quotient == [Fraction(-1), Fraction(2), Fraction(4)])
    c, b, a = quotient
    discriminant = pair_sqrt((b * b - 4 * a * c, Fraction(0)))
    roots = [pair_scale(pair_add((-b, Fraction(0)), discriminant), Fraction(1, 2 * a)),
             pair_scale(pair_add((-b, Fraction(0)), pair_scale(discriminant, -1)), Fraction(1, 2 * a))]
    peak = roots[0] if pair_sign(roots[0]) > 0 else roots[1]
    require("quartic peak sign", pair_sign(peak) > 0 > pair_sign(roots[1] if peak is roots[0] else roots[0]))

    def pair_potential(x):
        x2 = quadratic_multiply(x, x)
        x4 = quadratic_multiply(x2, x2)
        return pair_add(pair_scale(x, quartic_a_mid), quadratic_subtract(x4, x2))

    minimum_value = pair_potential((x_min, Fraction(0)))
    bar = quadratic_subtract(pair_potential(peak), minimum_value)
    require("quartic midpoint barrier",
            (y_mid, a_squared_mid, bar) == (Fraction(1, 4), Fraction(1, 4),
                                             (Fraction(-11, 32), Fraction(5, 32)))
            and minimum_value == (Fraction(1, 16), Fraction(0)))
    require("positive barrier", pair_sign(bar) > 0)
    identity = pair_add(pair_add(pair_scale(quadratic_multiply(bar, bar), 256),
                                 pair_scale(bar, 176)), (Fraction(-1), Fraction(0)))
    require("barrier minimal polynomial", identity == (Fraction(0), Fraction(0)))

    # Shape kinetic term. Inputs from the internal metric and the Weyl
    # rescaling: F = sqrt(1 - chi^2), K_J = k_j / F, and the Einstein-frame
    # term weyl * (F'/F)^2. In z = chi^2, clearing 2(1-z)^2 gives the
    # numerator (1 - z) * 2 k_j + 2 weyl z and the gap numerator minus (1-z)^2.
    k_j = Fraction(1, 2)
    weyl = Fraction(3, 2)
    denominator = poly_multiply([1, -1], [1, -1])
    numerator = poly_add(poly_scale([1, -1], int(2 * k_j)), [0, int(2 * weyl)])
    numerator = numerator + [0] * (len(denominator) - len(numerator))
    gap = poly_subtract(numerator, denominator)
    require("kinetic gap", numerator == [1, 2, 0] and gap == [0, 4, -1])
    require("kinetic gap factor",
            poly_multiply([0, 1], [4, -1]) == gap and poly_eval([4, -1], 1) > 0)

    # Attractive Casimir term leading as L -> 0+: V = a x - b x^2 - x^4 with
    # a = b = 1. The highest power sets the limit sign, and V'' < 0 everywhere.
    casimir_potential = [0, 1, -1, 0, -1]
    leading = 0
    for coefficient in reversed(casimir_potential):
        if coefficient != 0:
            leading = coefficient
            break
    casimir_sign = 1 if leading > 0 else -1
    second = poly_differentiate(poly_differentiate(casimir_potential))
    require("Casimir obstruction", casimir_sign < 0
            and all(c <= 0 for c in second) and any(c < 0 for c in second))
    # Exact limit: V = -x (x^3 + x - 1); the cubic factor has a nonnegative
    # derivative and value 1 at x = 1, so V < 0 for every x >= 1.
    cubic_factor = [-1, 1, 0, 1]
    slope = poly_differentiate(cubic_factor)
    require("Casimir limit",
            poly_multiply([0, -1], cubic_factor) == casimir_potential
            and poly_eval(cubic_factor, 1) > 0
            and all(c >= 0 for c in slope) and any(c > 0 for c in slope))

    scaling = [1 + Fraction(p, 2) for p in (0, 2, 4, 6)]
    require("Einstein scaling", scaling == [1, 2, 3, 4])
    return {
        "cubic_stationary_window": rational_list(windows[3]),
        "cubic_parameter_window": rational_list(cubic_params),
        "cubic_midpoint": rational_list([midpoint, cubic_a_mid, barrier]),
        "quartic_stationary_window": rational_list(windows[4]),
        "quartic_parameter_window": rational_list(quartic_params),
        "quartic_midpoint": rational_list([y_mid, a_squared_mid, bar[0], bar[1]]),
        "kinetic_numerator": numerator, "kinetic_gap": gap,
        "casimir_leading_sign": casimir_sign, "einstein_scaling": [int(v) for v in scaling],
    }


def finite_factors():
    modulus = 181
    require("modulus prime", all(modulus % d for d in range(2, 14)))
    roots = [[14, 168], [7, 26, 155, 174]]
    expanded = []
    for group in roots:
        polynomial = [1]
        for root in group:
            polynomial = [v % modulus for v in [
                a - root * b for a, b in zip([0] + polynomial, polynomial + [0])
            ]]
        expanded.append(polynomial)
    require("finite golden roots", expanded[0] == [180, 180, 1])
    require("finite cyclotomic roots", expanded[1] == [1, 0, 180, 0, 1])
    require("quadratic obstruction at 181", all(v * v % modulus != 21 for v in range(modulus)))
    return {"prime": modulus, "roots": roots, "coefficients": expanded, "sic_base_nonsquare": 21}


# Unnormalised exact 6a fiducial. Basis degrees are 2, 2, 2, 3, 2.
FIDUCIAL = (
    (
        252, 12, -52, -4, 0, 0, 0, 0, 0, 0, 4, 4,
        0, 0, 0, 0, 0, 0, 20, -4, 0, 0, 0, 0,
        0, 0, 0, 0, 0, -12, -24, 12, 0, 0, 0, 0,
        0, 0, -24, 4, 0, 0, 0, 0, 0, 0, 6, -2,
    ),
    (
        264, -12, -112, 28, 57, -21, -45, 9, -30, 6, -14, 10,
        -6, 0, -3, 1, -24, 0, 14, -6, -9, 3, 6, -2,
        -48, -12, 56, -12, 21, -9, 9, 3, -6, -6, -14, -2,
        21, -3, -12, 2, -30, 6, -28, 4, 0, 0, 3, -1,
    ),
    (
        -126, 30, 26, -10, -57, 15, 21, -3, 0, 0, -2, -2,
        6, 0, 0, 0, 0, 0, -10, 2, 9, -3, 0, 0,
        78, -30, -126, 30, 63, -9, -57, 15, -6, -6, 0, 0,
        0, 0, 6, 0, -30, 6, 0, 0, 0, 0, 9, -3,
    ),
    (
        0, 0, 92, -20, 0, 0, 24, -12, 0, 0, -20, 4,
        0, 0, -18, 2, 0, 0, -16, 0, 0, 0, -6, 2,
        0, 0, 44, -36, 0, 0, 48, -12, 0, 0, 16, -8,
        0, 0, 6, -2, 0, 0, -4, 4, 0, 0, -12, 4,
    ),
    (
        0, 12, -112, -4, -15, 3, -21, 9, 0, 0, 28, -8,
        -15, 3, 0, 0, 0, 0, 14, 2, 9, -3, 0, 0,
        -192, 36, 0, 12, -63, 3, 9, 3, -24, 12, 0, 0,
        0, 0, 9, -1, 6, -6, 0, 0, 0, 0, 3, -1,
    ),
    (
        66, -18, -46, -2, -21, 3, -15, 9, 24, -12, 10, -2,
        -21, 3, -15, 3, -6, 6, 8, 0, 0, 0, 9, -3,
        -138, -6, -22, 6, 15, -9, -21, 3, 30, -6, -8, 4,
        15, -3, -21, 3, 24, 0, 2, -2, -9, 3, 0, 0,
    ),
)


BASIS = tuple(
    (i % 2, (i // 2) % 2, (i // 4) % 2, (i // 8) % 3, i // 24)
    for i in range(48)
)
RADICALS = (
    ((21, 0, 0),), ((3, 0, 0),),
    ((-6, 0, 0), (-2, 0, 1)), ((2, 0, 0), (6, 1, 0)), ((-1, 0, 0),),
)


@cache
def reduce_monomial(exponents):
    for j in range(4, -1, -1):
        degree = 3 if j == 3 else 2
        if exponents[j] >= degree:
            result = {}
            for coefficient, retained, extra_a in RADICALS[j]:
                replacement = list(exponents)
                replacement[j] += retained - degree
                replacement[0] += extra_a
                for index, count in reduce_monomial(tuple(replacement)):
                    result[index] = result.get(index, 0) + coefficient * count
            return tuple(result.items())
    return ((sum(v * step for v, step in zip(exponents, (1, 2, 4, 8, 24))), 1),)


@cache
def basis_product(i, j):
    return reduce_monomial(tuple(a + b for a, b in zip(BASIS[i], BASIS[j])))


def algebra_multiply(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            for index, coefficient in basis_product(i, j):
                out[index] = out.get(index, 0) + coefficient * x * y
    return {i: v for i, v in out.items() if v}


def algebra_sum(values):
    result = {}
    for value in values:
        for i, v in value.items():
            result[i] = result.get(i, 0) + v
    return {i: v for i, v in result.items() if v}


def algebra_conjugate(a):
    return {i: -v if (BASIS[i][2] + BASIS[i][4]) % 2 else v for i, v in a.items()}


def first_coordinate_bounds(vector):
    a0, a1 = Fraction(4582, 1000), Fraction(4583, 1000)
    r0, r1 = Fraction(1732, 1000), Fraction(1733, 1000)
    w0, w1 = Fraction(3894, 1000), Fraction(3895, 1000)
    t0, t1 = Fraction(2600, 1000), Fraction(2602, 1000)
    require("fiducial embedding bounds", a0 * a0 < 21 < a1 * a1 and r0 * r0 < 3 < r1 * r1
            and w0 * w0 < 6 + 2 * a0 < 6 + 2 * a1 < w1 * w1
            and t0 * t0 * t0 - 6 * t0 < 2 < t1 * t1 * t1 - 6 * t1)
    lower = 0
    for i, v in vector.items():
        a, r, w, t, imaginary = BASIS[i]
        require("real first coordinate", w == imaginary)
        endpoints = [v * (-1 if w else 1)]
        for exponent, lo, hi in ((a, a0, a1), (r, r0, r1), (w, w0, w1), (t, t0, t1)):
            for _ in range(exponent):
                endpoints = [min(endpoints) * lo, min(endpoints) * hi,
                             max(endpoints) * lo, max(endpoints) * hi]
        lower += min(endpoints)
    return lower


def frames():
    welch = [Fraction(d * d - d, d * (d * d - 1)) for d in (6, 12)]
    require("Welch equality values", welch == [Fraction(1, 7), Fraction(1, 13)])
    vec = [{i: value for i, value in enumerate(row) if value} for row in FIDUCIAL]
    require("nonzero fiducial", first_coordinate_bounds(vec[0]) > 0)
    omega = {0: Fraction(1, 2), 26: Fraction(1, 2)}
    phase_table = [{0: 1}]
    for _ in range(6):
        phase_table.append(algebra_multiply(phase_table[-1], omega))
    require("primitive phase", phase_table[6] == {0: 1} and phase_table[3] == {0: -1}
            and phase_table[2] != {0: 1})
    # Only the phase table needs rational coefficients. Double the amplitudes
    # to make the contractions and squared moduli integer operations.
    doubled_phases = []
    for phase in phase_table:
        require("phase denominators", all(Fraction(2 * v).denominator == 1 for v in phase.values()))
        doubled_phases.append({i: int(2 * v) for i, v in phase.items()})
    dual = [algebra_conjugate(v) for v in vec]
    norm = algebra_sum(algebra_multiply(v, z) for v, z in zip(vec, dual))
    norm_squared = algebra_multiply(norm, norm)
    modulus_by_shift = {}
    for shift in range(6):
        contractions = [algebra_multiply(dual[j], vec[(j + shift) % 6]) for j in range(6)]
        for clock in range(6):
            if shift == clock == 0:
                continue
            amplitude = algebra_sum(
                algebra_multiply(part, doubled_phases[(clock * j) % 6])
                for j, part in enumerate(contractions)
            )
            square = algebra_multiply(amplitude, algebra_conjugate(amplitude))
            require("SIC displaced overlap",
                    {i: 7 * v for i, v in square.items()} == {i: 4 * v for i, v in norm_squared.items()})
            modulus_by_shift[shift, clock] = Fraction(1, 7)
    states = [(a, b) for a in range(6) for b in range(6)]
    certified = [
        modulus_by_shift[(p - r) % 6, (q - s) % 6]
        for p, q in states for r, s in states if (p, q) != (r, s)
    ]
    require("SIC orbit size", len(states) == 36 and len(certified) == 1260)
    return {"welch": rational_list(welch), "sic_dimension": len(vec), "sic_states": len(states),
            "sic_ordered_pairs": len(certified), "sic_overlap_squared": rational_list([certified[0]])[0]}


def hub_graph():
    phi = (Fraction(1, 2), Fraction(1, 2))
    shell = []
    for i in (-1, 1):
        for j in (-1, 1):
            v = ((0, 0), (i, 0), (j * phi[0], j * phi[1]))
            shell.extend((v, v[1:] + v[:1], v[2:] + v[:2]))
    edges = []
    for i, vi in enumerate(shell):
        for j in range(i):
            squares = []
            for a, b in zip(vi, shell[j]):
                diff = quadratic_subtract(a, b)
                squares.append(quadratic_multiply(diff, diff))
            if tuple(map(sum, zip(*squares))) == (4, 0):
                edges.append((j, i))
    cone = edges + [(i, 12) for i in range(12)]
    adj = [[0] * 13 for _ in range(13)]
    for i, j in cone:
        adj[i][j] = adj[j][i] = 1
    trace = sum(adj[i][j] * adj[j][i] for i in range(13) for j in range(13))
    require("icosahedral cone trace", (len(adj), len(cone), trace) == (13, 42, 84)
            and [sum(row) for row in adj] == [6] * 12 + [12])
    boundaries = [len(edges)] * 12
    neighbors = [sum(adj[i][j] << j for j in range(12)) for i in range(12)]
    cut_sizes = [0] * (1 << 12)
    cuts = 0
    for mask in range(1, 1 << 12):
        bit = mask & -mask
        vertex = bit.bit_length() - 1
        rest = mask ^ bit
        touching = (neighbors[vertex] & rest).bit_count()
        cut = cut_sizes[rest] + neighbors[vertex].bit_count() - 2 * touching
        cut_sizes[mask] = cut
        size = mask.bit_count()
        boundaries[size - 1] = min(boundaries[size - 1], cut)
        cuts += 1

    def connectivity(shell_weight, hub_weight):
        return min(shell_weight * bd + hub_weight * k for k, bd in enumerate(boundaries, 1))

    weighted = connectivity(5, 3)
    require("weighted cone cut", cuts == 4095 and weighted == 28 and connectivity(1, 1) == 6)
    cost = 5 * len(edges) + 3 * len(shell)
    feasible = [
        (s, h) for s in range(cost // len(edges) + 1) for h in range(cost // len(shell) + 1)
        if s * len(edges) + h * len(shell) <= cost and connectivity(s, h) >= 26
    ]
    require("integer cut optimum", feasible == [(5, 3)] and cost == 186)
    return {"vertices": len(adj), "edges": len(cone), "trace_A2": trace,
            "shell_min_boundaries": boundaries, "cuts": cuts, "edge_connectivity": connectivity(1, 1),
            "weighted_connectivity": weighted, "optimal_weights": list(feasible[0]), "optimal_cost": cost}


def thermodynamics():
    # Entropy balance at bath temperature T = 1, in units of k_B ln 2 per bit:
    # S_state = Q_bnd + S_gen. Solve the balance symbolically for the
    # coefficients (alpha, beta) in -Q_bnd = alpha * Pi_gen + beta * T S_state.
    def released_heat(generated, state):
        return generated - state

    rows = ((2, 1), (1, 3))
    values = [released_heat(g, s) for g, s in rows]
    determinant = rows[0][0] * rows[1][1] - rows[0][1] * rows[1][0]
    require("ledger determinant", determinant != 0)
    alpha = Fraction(values[0] * rows[1][1] - values[1] * rows[0][1], determinant)
    beta = Fraction(rows[0][0] * values[1] - rows[1][0] * values[0], determinant)
    released = [int(alpha), int(beta)]
    require("Landauer ledger sign", released == [1, -1]
            and all(released_heat(g, s) == alpha * g + beta * s
                    for g, s in ((0, -1), (1, 0), (2, 1), (1, 3), (3, 2))))

    # Reversible erasure of one equiprobable bit: S_gen = 0, S_state = -1.
    state, generated = Fraction(-1), Fraction(0)
    incoming = state - generated
    require("reversible erasure", generated == 0 and -incoming == 1 > generated
            and -incoming == alpha * generated + beta * state)

    # Cyclic balance as an exact polynomial identity in
    # (Q_H, P_EM, S_gen, T_C, T_H). Polynomials are sparse maps from exponent
    # tuples to coefficients; rational expressions are numerator/denominator
    # pairs. The deficit identity is compared coefficient by coefficient.
    def variable(index):
        return {tuple(1 if k == index else 0 for k in range(5)): Fraction(1)}

    def poly_add_sparse(left, right):
        out = {}
        for key in set(left) | set(right):
            value = left.get(key, 0) + right.get(key, 0)
            if value != 0:
                out[key] = value
        return out

    def poly_mul_sparse(left, right):
        out = {}
        for k1, v1 in left.items():
            for k2, v2 in right.items():
                key = tuple(a + b for a, b in zip(k1, k2))
                out[key] = out.get(key, 0) + v1 * v2
        return {k: v for k, v in out.items() if v != 0}

    def poly_scale_sparse(poly, factor):
        return {k: factor * v for k, v in poly.items()}

    def ratio_add(left, right):
        return (poly_add_sparse(poly_mul_sparse(left[0], right[1]),
                                poly_mul_sparse(right[0], left[1])),
                poly_mul_sparse(left[1], right[1]))

    def ratio_mul(left, right):
        return poly_mul_sparse(left[0], right[0]), poly_mul_sparse(left[1], right[1])

    def ratio_div(left, right):
        return poly_mul_sparse(left[0], right[1]), poly_mul_sparse(left[1], right[0])

    def ratio_sub(left, right):
        return ratio_add(left, (poly_scale_sparse(right[0], -1), right[1]))

    unit = {(0, 0, 0, 0, 0): Fraction(1)}
    qh, pem, sg, tc, th = (variable(k) for k in range(5))
    one = (unit, unit)
    total = ratio_add((qh, unit), (pem, unit))
    cold = ratio_mul((tc, unit), ratio_add(ratio_div((qh, unit), (th, unit)), (sg, unit)))
    work = ratio_sub(total, cold)
    eta = ratio_div(work, total)
    eta_c = ratio_sub(one, ratio_div((tc, unit), (th, unit)))
    xi = ratio_div((pem, unit), total)
    lhs = ratio_sub(one, eta)
    rhs = ratio_add(ratio_mul(ratio_sub(one, eta_c), ratio_sub(one, xi)),
                    ratio_div(ratio_mul((tc, unit), (sg, unit)), total))
    difference = ratio_sub(lhs, rhs)
    require("Carnot deficit identity", not difference[0] and difference[1])

    def pump(qh, work, cold, hot, entropy):
        if qh < 0 or work < 0 or not 0 < cold <= hot or entropy < 0 or qh + work <= 0:
            return None
        return Fraction(qh + work - cold * (Fraction(qh, hot) + entropy), qh + work)

    require("Carnot heat guard", pump(-1, 2, 1, 2, 0) is None)
    require("Carnot work guard", pump(2, -1, 1, 2, 0) is None)
    # Unguarded counterexample, evaluated from the same balance at
    # (Q_H, P_EM, T_C, T_H, S_gen) = (-1, 2, 1, 2, 0).
    total = -1 + 2
    rejected = 1 * (Fraction(-1, 2) + 0)
    unsafe = Fraction(total - rejected, total)
    require("unguarded counterexample", unsafe == Fraction(3, 2))
    return {"released_heat_coefficients": released,
            "reversible_erasure": rational_list([state, incoming, generated, -incoming]),
            "carnot_negative_heat_efficiency": rational_list([unsafe])[0]}


PROBES = {
    "geometry": geometry, "moduli": moduli, "finite_field": finite_factors,
    "frames": frames, "graph": hub_graph, "thermodynamics": thermodynamics,
}


def math_probe(probe):
    selected = PROBES if probe == "all" else {probe: PROBES[probe]}
    return {name: function() for name, function in selected.items()}


def reject_float(token):
    raise CertReject("non-integer JSON token")


def canonical(data):
    return (json.dumps(data, ensure_ascii=True, sort_keys=True, separators=(",", ":")) + "\n").encode("ascii")


def certificate_probe(path, result):
    with open(path, "rb") as handle:
        raw = handle.read()
    try:
        decoded = raw.decode("utf-8", errors="strict")
        data = json.loads(decoded, parse_float=reject_float, parse_constant=reject_float)
    except (UnicodeError, json.JSONDecodeError) as error:
        raise CertReject("invalid UTF-8 or JSON") from error
    if raw != canonical(data) or raw != canonical(result):
        raise CertReject("canonical certificate or exact value mismatch")


def guarded_root(path):
    unresolved = os.path.join(os.getcwd(), path)
    walk = os.sep
    for part in unresolved.split(os.sep):
        walk = os.path.join(walk, part)
        if not stat.S_ISDIR(os.lstat(walk).st_mode):
            raise GuardReject("root includes a non-directory or link")
    root = os.path.abspath(walk)
    for name in FILES:
        if not stat.S_ISREG(os.lstat(os.path.join(root, name)).st_mode):
            raise GuardReject("bundle member is not a regular file")
    values = [os.environ.get(key) for key in ("TMPDIR", "TEMP", "TMP")]
    for value in (list(filter(None, values)) or [os.path.join(os.sep, "tmp")]):
        for candidate in (os.path.abspath(value), os.path.realpath(value)):
            if os.path.commonpath((root, candidate)) == root:
                raise GuardReject("temporary path inside bundle")
    return root


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", default=".")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--math-only", action="store_true")
    mode.add_argument("--emit-certificate", action="store_true")
    parser.add_argument("--probe", choices=["all", *PROBES], default="all")
    args = parser.parse_args()
    if args.probe != "all" and not args.math_only:
        parser.error("a single probe requires math-only mode")
    try:
        root = guarded_root(args.root)
    except (OSError, ValueError, GuardReject):
        print("GUARD-REJECT path")
        return 12

    stage = "math"
    try:
        result = math_probe(args.probe)
        if args.emit_certificate:
            sys.stdout.buffer.write(canonical(result))
            return 0
        if not args.math_only:
            stage = "certificate"
            certificate_probe(os.path.join(root, "CERTIFICATES.json"), result)
    except MathReject as error:
        print("MATH-REJECT", error)
        return 10
    except CertReject as error:
        print("CERT-REJECT", error)
        return 11
    except (OSError, ValueError, TypeError, KeyError, IndexError, RuntimeError, SyntaxError,
            ZeroDivisionError, AttributeError) as error:
        print("CRASH", stage, type(error).__name__, file=sys.stderr)
        return 1
    print("PASS", *result)
    return 0


if __name__ == "__main__":
    sys.exit(main())
