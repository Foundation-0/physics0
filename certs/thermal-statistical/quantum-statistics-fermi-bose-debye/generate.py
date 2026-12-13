"""Generate exact, canonical JSON Lines certificates using the standard library."""

import argparse
import json
from fractions import Fraction
from math import ceil, comb, factorial, floor, gcd
from pathlib import Path


def occupation(p, q):
    """Per-mode moments in FD, MB, BE order. Second moments are raw."""
    w = Fraction(p, q)
    fd, mb, be = 1 / (w + 1), 1 / w, 1 / (w - 1)
    return {
        "p": p, "q": q, "z": 1 / w,
        "empty_fd": w / (w + 1), "empty_be": (w - 1) / w,
        "mean": [fd, mb, be],
        "second": [fd, (w + 1) / w**2, (w + 1) / (w - 1)**2],
        "variance": [w / (w + 1)**2, mb, w / (w - 1)**2],
        "gaps": [1 / (w * (w + 1)), 1 / (w * (w - 1))],
    }


def occupations():
    for q in range(1, 33):
        for p in range(q + 1, 97):
            if gcd(p, q) == 1:
                yield occupation(p, q)
    yield occupation(10**40 + 1, 10**40)
    yield occupation(10**40, 1)


def states():
    for g in range(1, 25):
        for n in range(33):
            coefficient = sum(
                (-1)**k * comb(g, n - k) * comb(k + g - 1, k)
                for k in range(n + 1)
            )
            yield {
                "g": g, "n": n, "fd": comb(g, n), "dist": g**n,
                "be": comb(n + g - 1, n), "duality": coefficient,
                "corrected": Fraction(g**n, factorial(n)),
            }


def gas():
    for d in range(1, 17):
        for s in range(1, 7):
            yield {
                "d": d, "s": s, "pv_u": Fraction(s, d),
                "number_integral": Fraction(1, d),
                "energy_integral": Fraction(1, d + s),
                "mean_ef": Fraction(d, d + s),
                "pressure": Fraction(s, d + s),
            }


def heat():
    """Expand -x^2 times the derivative of 1/(exp(x)-1)."""
    bernoulli = [Fraction(1)]
    for k in range(33):
        if k:
            # The coefficient of x^(k+1) in (exp(x)-1) sum B_j x^j/j! vanishes.
            total = sum(comb(k + 1, j) * b for j, b in enumerate(bernoulli))
            bernoulli.append(-total / (k + 1))
        einstein = (1 - k) * bernoulli[k] / factorial(k)
        yield {
            "k": k, "bernoulli": bernoulli[k],
            "einstein": einstein, "debye": 3 * einstein / (k + 3),
        }


def boundary():
    for q in range(1, 25):
        for p in range(1, q + 1):
            if gcd(p, q) == 1:
                yield {
                    "p": p, "q": q, "fd": Fraction(q, p + q),
                    "be": None if p == q else Fraction(q, p - q),
                    "status": "pole" if p == q else "negative",
                    "approach": 1 / (Fraction(q + 1, q) - 1),
                }


def mixing():
    for n in (*range(1, 129), 256, 512, 1024):
        volume = 3 * n
        raw = (2 * volume)**(2 * n) // (volume**n)**2
        central = comb(2 * n, n)
        yield {
            "n": n, "volume": volume, "raw": raw, "central": central,
            "corrected": Fraction(raw, central),
        }


def cold():
    """Enclose exp(-90) between consecutive multiples of 2^-256."""
    x = 90
    term = partial = Fraction(1)
    for k in range(1, 321):
        term *= Fraction(x, k)
        partial += term
    # From term 321 onward the next/current ratio is at most x/322.
    tail_bound = term * Fraction(x, 321) / (1 - Fraction(x, 322))
    scale = 1 << 256
    lower = floor(scale / (partial + tail_bound))
    upper = ceil(scale / partial)
    if upper != lower + 1 or lower <= 0:
        raise ArithmeticError("Taylor enclosure too wide or too close to zero")
    lo, hi = Fraction(lower, scale), Fraction(upper, scale)
    yield {
        "x": x, "exp_lo": lo, "exp_hi": hi,
        "heat_lo": x**2 * lo / (1 - lo)**2,
        "heat_hi": x**2 * hi / (1 - hi)**2,
    }


def encode(value):
    if isinstance(value, Fraction):
        return str(value)
    raise TypeError(type(value).__name__)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent / "data")
    output = parser.parse_args().directory
    output.mkdir(parents=True, exist_ok=True)
    for rows in (occupations, states, gas, heat, boundary, mixing, cold):
        path = output / (rows.__name__ + ".jsonl")
        with path.open("w", encoding="ascii", newline="\n") as stream:
            for row in rows():
                line = json.dumps(row, default=encode, sort_keys=True,
                                  separators=(",", ":"), allow_nan=False)
                stream.write(line + "\n")


if __name__ == "__main__":
    main()
