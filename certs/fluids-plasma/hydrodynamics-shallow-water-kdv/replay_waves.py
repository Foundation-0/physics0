"""Independent wave checks via the nonlinear PDE and the characteristic map."""

from fractions import Fraction as Q


def need(ok, label):
    if not ok:
        raise ValueError(label)


def combine(*terms):
    out = {}
    for factor, terms_by_power in terms:
        for power, coefficient in terms_by_power.items():
            out[power] = out.get(power, 0) + factor * coefficient
    return {m: a for m, a in out.items() if a}


def multiply(left, right):
    out = {}
    for (i, j), x in left.items():
        for (k, l), y in right.items():
            key = (i+k, j+l)
            out[key] = out.get(key, 0) + x*y
    return out


def kdv(tau, spatial, temporal):
    """Clear tau^5 from the PDE for u = 2 (log tau)_xx.

    Keys are powers of the two independent exponentials. Each derivative acts
    diagonally before the quotient rule is applied.
    """
    def derivative(poly, rate):
        return {(i, j): (i*rate[0] + j*rate[1])*c for (i, j), c in poly.items()}

    def quotient(numerator, power, rate):
        return combine((1, multiply(tau, derivative(numerator, rate))),
                       (-power, multiply(derivative(tau, rate), numerator)))

    tx = derivative(tau, spatial)
    u = combine((2, multiply(tau, derivative(tx, spatial))), (-2, multiply(tx, tx)))
    ut = quotient(u, 2, temporal)
    ux = quotient(u, 2, spatial)
    uxxx = quotient(quotient(ux, 3, spatial), 4, spatial)
    residual = combine((1, multiply(multiply(ut, tau), tau)), (6, multiply(u, ux)),
                       (1, uxxx))
    need(not residual and u and uxxx, "nonlinear soliton residual")


def single(k, peak, speed, omega):
    need(k > 0 and speed == 2*peak == 4*k*k and omega == -2*k*speed, "lock")
    kdv({(0, 0): 1, (1, 0): 1}, (2*k, 0), (omega, 0))


def pair(fast, slow, interaction, fast_shift_exp, slow_shift_exp):
    p, q = 2*fast, 2*slow
    need(p > q > 0 and 0 < interaction < 1, "scattering domain")
    tau = {(0, 0): 1, (1, 0): 1, (0, 1): 1, (1, 1): interaction}
    kdv(tau, (p, q), (-p**3, -q**3))
    need((p+q)**2 * interaction == (p-q)**2, "interaction coefficient")
    # Limiting tau polynomials in either frame after removing an exponential.
    # For B0+B1 exp(theta), the peak has exp(theta) = B0/B1.
    fast_before, fast_after = Q(tau[0, 0], tau[1, 0]), Q(tau[0, 1], tau[1, 1])
    slow_before, slow_after = Q(tau[1, 0], tau[1, 1]), Q(tau[0, 0], tau[0, 1])
    need(fast_after / fast_before == fast_shift_exp > 1 and
         slow_after / slow_before == slow_shift_exp < 1, "phase shift")


def shock(b, k, center, min_slope, time, break_x, cross_x, left_label, right_label):
    need(min_slope < 0 and k > 0 and time > 0, "breaking domain")
    # In z = (k * (label-center))² the Jacobian numerator is
    # (1+z)² + 6t * min_slope * (1-z). Only its constant can vanish first.
    linear = -6*time*min_slope
    need(1-linear == 0 and 2+linear > 0, "first zero of the Jacobian")
    need(break_x == center + 6*time*b, "caustic")
    values = set()
    for scaled, label in enumerate((left_label, center, right_label), start=-1):
        y = label - center
        need(k*y == scaled, "crossing label")
        velocity = b + min_slope*y / (1 + scaled**2)
        need(center + y + 12*time*velocity == cross_x, "characteristic crossing")
        values.add(velocity)
    need(len(values) == 3, "triple crossing must be multivalued")


def check(row):
    routine = {"single": single, "pair": pair, "shock": shock}.get(row["kind"])
    need(routine is not None, "wave type")
    args = {k: Q(v) for k, v in row.items() if k != "kind"}
    need(all(str(v) == row[k] for k, v in args.items()), "rational encoding")
    routine(**args)
