"""Compute an independent transcript for the native --samples interface."""

from fractions import Fraction as Q

# Keep unreduced representatives because the output columns include their scales.
PAIRS = [(i, j) for j in range(1, 18) for i in range(1-j, j)]
DIRECTIONS = [(r, v) for r in range(-7, 8) for v in range(-7, 8) if r or v]


def integer(x):
    if x.denominator != 1:
        raise ArithmeticError(f"nonintegral scaled result {x}")
    return x.numerator


def expected(j):
    row, col = divmod(j, len(PAIRS))
    a, b = PAIRS[col]
    c, d = PAIRS[row]
    t, r = Q(a, b), Q(c, d)
    e, x, y, z = ((j*k) % 8193 - 4096 for k in (271, 631, 997, 43))
    if j % 8 in (0, 1):
        e, x, y, z = 4096, 4096*(j % 8), 0, 0

    scale = b*b*(1 - t*t)
    speed = 2*t/(1 + t*t)
    gamma = (1 + t*t)/(1 - t*t)
    boosted_x = scale*gamma*(x - speed*e)
    norm = scale**2 * (e**2 - x**2 - y**2 - z**2)

    combined = (t + r)/(1 + t*r)
    den = b*d*(1 + t*r)
    gap = den**2 * (1 - combined**2)
    doppler = den*(1 - combined)*(b + a)*(d + c)

    m, w = 1 + j % 31, 1 + (j // 31) % 31
    p, q = DIRECTIONS[j % len(DIRECTIONS)]
    angle_den = p*p + q*q
    cosine = Q(p*p - q*q, angle_den)
    scattered = 1/(1/Q(w) + (1 - cosine)/m)
    factor = m*w*angle_den/scattered
    s = m**2 + 2*m*w
    transfer = -2*m*(w - scattered)
    u = m**2 - 2*m*scattered
    return (boosted_x, norm, den, gap, doppler, factor*scattered,
            factor**2 * s, factor**2 * transfer, factor**2 * u) + (0,)*10


if __name__ == "__main__":
    for index in range(256):
        number = 327*index
        print(number, *map(integer, expected(number)))
