"""Produce candidate coexistence enclosures and exact polynomial witnesses."""

from fractions import Fraction as Q
from itertools import product
from math import ceil, floor


PRESSURE = 1 << 40
VOLUME = 1 << 80
RESPONSE = 1 << 32
SCALE = 1 << 112


def _log_unit(x):
    """Fixed-point continued fraction for log(x) on [1,2], for search only."""
    z = floor(SCALE * (x - 1) / (x + 1))
    tail = 0
    for i in range(18, 0, -1):
        tail = (i * z) ** 2 // ((2 * i + 1) * SCALE - tail)
    return (2 * z * SCALE) // (SCALE - tail)


def _entropy(liquid, gas):
    ratio = (3 * gas - 1) / (3 * liquid - 1)
    powers = 0
    while ratio > 2:
        powers += 1
        ratio /= 2
    log_estimate = _log_unit(ratio) + powers * _log_unit(Q(2))
    return Q(8 * log_estimate, 3 * SCALE)


def _volumes(t, index, left, right):
    """Isolate one downward crossing by bisecting the integer cubic."""
    a = t.denominator
    b = 8 * t.numerator * PRESSURE * VOLUME
    c = 3 * PRESSURE * VOLUME ** 2
    while right - left > 1:
        m = (left + right) // 2
        if (index * m * m + c) * (3 * m - VOLUME) * a < b * m * m:
            left = m
        else:
            right = m
    return Q(left, VOLUME), Q(right, VOLUME)


def _maxwell(t):
    # A coarse scan locates the two extrema sufficiently well to seed bisection.
    inside = [i for i in range(32, 161) if (3*i - 64)**2 * 64 > 4*t*i**3]
    end = (min(inside) - 1) * (VOLUME // 64)
    start = (max(inside) + 1) * (VOLUME // 64)

    def pressure(v):
        return 8 * t / (3 * v - 1) - Q(3) / v**2

    def phases(k):
        return (_volumes(t, k, 3 * VOLUME // 8, end),
                _volumes(t, k, start, 8 * VOLUME))

    lo = ceil(PRESSURE * max(pressure(Q(end, VOLUME)), pressure(8)))
    hi = floor(PRESSURE * pressure(Q(start, VOLUME)))
    while hi - lo > 1:
        mid = (lo + hi) // 2
        (l, _), (g, _) = phases(mid)
        gap = (g - l) * (Q(mid, PRESSURE) + 3 / (l * g)) - t * _entropy(l, g)
        if gap < 0:
            lo = mid
        else:
            hi = mid

    l0, g0 = phases(lo)
    l1, g1 = phases(hi)
    s_min = _entropy(l0[1], g1[0])
    s_max = _entropy(l1[0], g0[1])

    def outward(x, y):
        return Q(floor(RESPONSE*x), RESPONSE), Q(ceil(RESPONSE*y), RESPONSE)

    return _record("maxwell", t=t, p=(Q(lo, PRESSURE), Q(hi, PRESSURE)),
                   liquid_low_p=l0, gas_low_p=g0, liquid_high_p=l1, gas_high_p=g1,
                   entropy=outward(s_min, s_max), latent=outward(t*s_min, t*s_max),
                   slope=outward(s_min / (g0[1] - l1[0]), s_max / (g1[0] - l0[1])))


def _record(kind, **fields):
    return {"kind": kind, **{
        key: list(map(str, value)) if isinstance(value, tuple) else str(value)
        for key, value in fields.items()
    }}


def records():
    for t in ("3/4", "4/5", "27/32", "7/8", "9/10", "15/16", "19/20", "31/32",
              "63/64", "99/100"):
        yield _maxwell(Q(t))

    for t, p, v, dv, slope in product(
        (Q(1, 2), Q(1), Q(5, 3)), (Q(1, 3), Q(2, 3)), (Q(1, 2), Q(3, 2)),
        (Q(1, 4), Q(2)), (Q(1, 3), Q(7, 4))
    ):
        ds = slope * dv
        u = t - p*v
        yield _record("clapeyron", t=t, p=p, volume=(v, v+dv), entropy=(1, 1+ds),
                      energy=(u, u+t*ds-p*dv), latent=t*ds, slope=slope)

    for tc, a, b, v, coupling, m in product(
        (Q(2), Q(7, 3)), (Q(2, 3), Q(5, 4)), (Q(3, 4), Q(4, 3)),
        (Q(1, 2), Q(5, 3)), (Q(-1, 2), Q(2, 3)), (Q(1, 4), Q(1, 2), Q(3, 4))
    ):
        tau = b*m**2/a
        k = a*a/(2*b)
        yield _record("landau", tc=tc, a=a, b=b, volume=v, coupling=coupling,
                      phi=m, t=tc-tau, minimum=-b*m**4/4, field=b*m**3,
                      susceptibility=(1/(a*tau), 1/(2*a*tau)),
                      cp_jump=k*tc, expansion_jump=k*coupling/v,
                      compressibility_jump=k*coupling**2/v,
                      exponents=(0, Q(1, 2), 1, 3))
