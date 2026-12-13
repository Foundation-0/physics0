"""Construct exact dispersion, cutoff, coupling and stability certificates."""

from fractions import Fraction as Q
from math import gcd, isqrt


def _encode(value):
    if isinstance(value, dict):
        return {key: _encode(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_encode(item) for item in value]
    return str(value)


def _velocities(k2, w2, slope):
    # With w and k positive, group speed is slope times k/w.
    phase2 = w2 / k2
    return dict(phase2=phase2, group2=slope**2 / phase2, product=slope)


def _plasma(count, j, frequency_ratio2):
    eps = Q(j + 1, j + 2)
    c2 = Q(17 + j, 2) ** 2
    thermal2 = Q(j, count + 7)
    charge = Q(j + 2, j + 3)
    mass = Q(count + 2, j + 5)
    density = Q(2 * j, count + 1)

    # The first species is electronic. Multiple mobile species are neutral
    # together and have a common k_B T_s / m_s for the warm-fluid branch.
    ions = [(density * i, i * charge, (1600 + j) * i * mass)
            for i in range(1, count)]
    ne = sum(n * q / charge for n, q, _ in ions) if ions else density
    species = []
    for n, q, m in [(ne, -charge, mass)] + ions:
        species.append(dict(n=n, q=q, m=m, q_over_m=q / m, kBT=m * thermal2,
                            wp2=n * q**2 / (eps * m)))
    wp2 = sum(s["wp2"] for s in species)
    k2 = Q(j + 2, j + 3 * count) ** 2
    w2 = wp2 + 3 * thermal2 * k2
    bg = dict(k2=k2, w2=w2, **_velocities(k2, w2, 3 * thermal2))

    w2 = wp2 * frequency_ratio2
    k2 = (w2 - wp2) / c2
    em = dict(w2=w2, k2=k2)
    if k2 > 0:
        em.update(state="propagating", **_velocities(k2, w2, c2))
    elif k2 == 0:
        em.update(state="cutoff", group2=0)
    else:
        # Normal incidence on a lossless plasma half-space, index i*eta.
        eta2 = -k2 * c2 / w2
        re = (1 - eta2) / (1 + eta2)
        im2 = 4 * eta2 / (1 + eta2)**2
        em.update(state="evanescent", skin_inv2=-k2, skin2=-1 / k2,
                  eta2=eta2, reflection_re=re, reflection_im2=im2,
                  reflectance=re**2 + im2)
    return dict(kind="plasma", eps0=eps, mu0=1 / (eps * c2), c2=c2,
                species=species, vth2=thermal2, wp2=wp2, bg=bg, em=em)


def _magnetic(u, v, scale):
    # Euclid's construction with legs wc, 2 wp. Use positive frequencies.
    wp = scale * u * v
    wc = scale * (u**2 - v**2)
    s = scale * (u**2 + v**2)
    eps, mu = Q(u + 1, u + 2), Q(1, v + 17)
    me, qe = Q(v, u + 1), -Q(u + 3, v + 2)
    field = wc * me / abs(qe)
    ne = eps * me * (wp / qe)**2

    # The cutoffs use the electron response with immobile ions. Separately
    # compute the low-frequency Alfvén speed using the ion mass density.
    z = 1 + v % 3
    mi, qi, ni = 1836 * z * me, -z * qe, ne / z
    return dict(kind="magnetic", eps0=eps, mu0=mu, c2=1 / (eps * mu),
                B=field, ne=ne, me=me, qe=qe, wp=wp, wc=wc, s=s,
                R=(s + wc) / 2, L=(s - wc) / 2, upper2=wp**2 + wc**2,
                ni=ni, mi=mi, qi=qi, omega_i=qi * field / mi,
                wpi2=ni * qi**2 / (eps * mi), alfven2=field**2 / (mu * ni * mi))


def _streams(b, k, v0):
    a = (k * v0)**2
    center = a + b
    d = b * (b + 4 * a)
    if a == 0:
        state = "collapsed"
    elif a < 2 * b:
        state = "unstable"
    elif a == 2 * b:
        state = "marginal"
    else:
        state = "stable"
    row = dict(kind="streams", k=k, k2=k*k, v0=v0, v02=v0*v0, a=a,
               beam2=b, wp2=2*b, center=center, radicand=d,
               constant=a * (a - 2*b), discriminant=4*d, state=state,
               peak_a=3*b/4, peak_growth2=b/4, peak_square=(a - 3*b/4)**2)
    # Irrational roots remain exactly center ± sqrt(radicand).
    root = Q(isqrt(d.numerator), isqrt(d.denominator))
    if root**2 == d:
        row["roots"] = [center - root, center + root]
    return row


def rows():
    """Yield normalized JSON objects without consulting stored witnesses."""
    step = Q(1, 100000)
    ratios2 = (Q(1, 10000), Q(1, 4), Q(1, 2), (1 - step)**2, Q(1),
               (1 + step)**2, Q(4), Q(10**6))
    for count in range(1, 5):
        for j in range(1, 7):
            for ratio2 in ratios2:
                yield _encode(_plasma(count, j, ratio2))

    for scale in (Q(1), Q(2, 3), Q(7, 5)):
        for u in range(2, 9):
            for v in range(1, u):
                if gcd(u, v) == 1:
                    yield _encode(_magnetic(u, v, scale))

        peak = Q(3, 2)
        modes = (Q(0), Q(1, 3), Q(2, 3), Q(1), peak - step, peak, peak + step,
                 Q(12, 7), 2 - step, Q(2), 2 + step, Q(3), Q(7))
        for coefficient in (1, 2, 3):
            b = coefficient * scale**2
            for k in modes:
                yield _encode(_streams(b, k, scale))
            yield _encode(_streams(b, Q(1), Q(0)))
