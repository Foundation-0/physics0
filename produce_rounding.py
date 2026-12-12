"""Record each binary32 operation with the standard library's float packer."""

from fractions import Fraction as F
from struct import pack, unpack


def _single(x):
    return unpack(">f", pack(">f", float(x)))[0]


def _bits(x):
    return pack(">f", x).hex()


def _experiment(p, ratio, terms):
    w = ratio * p
    w2 = _single(_single(w) * _single(w))
    contribution = (p**2 - 1) / terms if terms else F(0)
    if terms:
        increment = _single(contribution)
        p2 = 1.0
        for _ in range(terms):
            p2 = _single(p2 + increment)
    else:
        p2 = _single(_single(p) * _single(p))

    gap = w**2 - p**2
    rounded = _single(w2 - p2)
    return {
        "p": str(p), "ratio": str(ratio), "terms": terms, "term_wp2": str(contribution),
        "omega": str(w), "k2": str(gap), "inverse_skin2": str(max(-gap, 0)),
        "w2_bits": _bits(w2), "p2_bits": _bits(p2), "gap_bits": _bits(rounded),
        "rounded_k2": str(F(rounded)), "error": str(F(rounded) - gap),
    }


def rows():
    """Use c=1. A positive term count denotes additions to a unit species."""
    above = F(100001, 100000)
    below = F(99999, 100000)
    for ratio in (above, below):
        yield _experiment(F(1), ratio, 0)
        yield _experiment(F(1, 2**70), ratio, 0)
    for ratio in (1 + F(1, 2**25), 1 - F(1, 2**26)):
        yield _experiment(F(1), ratio, 0)
    p = 1 + F(1, 2**15)
    for n in (680, 1024):
        yield _experiment(p, above, n)
    yield _experiment(p, below, 2048)
