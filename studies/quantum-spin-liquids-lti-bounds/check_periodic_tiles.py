#!/usr/bin/env python3
"""Cross-check upper witnesses on a full periodic lattice and give trial lines.

Uses the strict decoder from the main verifier. Geometry, amplitudes and the
swap expectation are evaluated independently of its tile-energy routines.
"""

from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product, combinations
from pathlib import Path

spec = spec_from_file_location("verifier", Path(__file__).with_name("verify_spin_liquids_lti.py"))
checker = module_from_spec(spec)
spec.loader.exec_module(checker)
require = checker.require
SIDE = 12


def finite_product(job):
    data = checker.loads((checker.ROOT / checker.filename(job)).read_bytes())
    lat, a, b = job
    tile = data["tile"]
    dx, dy = tile["lx"], tile["ly"]
    require(all(checker.is_int(x) and x > 0 and SIDE % x == 0 for x in (dx, dy)), "periods")
    n = dx * dy
    require(2 <= n <= 16 and n % 2 == 0, "area")
    require(lat != "ss" or dx % 2 == dy % 2 == 0, "SS periods")
    cells = {}
    for x, y in product(range(0, SIDE, dx), range(0, SIDE, dy)):
        for i, (u, w) in enumerate(checker.coordinates(tile["sites"], n)):
            cells[(x + u) % SIDE, (y + w) % SIDE] = ((x, y), i)
    require(len(cells) == SIDE**2, "coverage")

    half = [z for z in range(1 << (n - 1)) if z.bit_count() == n // 2]
    coeff = checker.integers(tile["amplitudes"], len(half))
    state = dict(zip(half, coeff))
    state.update({(1 << n) - 1 - z: state[z] for z in half})
    norm = sum(c * c for c in state.values())
    require(norm > 0, "norm")
    moment = [sum(c * c * (2 * ((z >> i) & 1) - 1) for z, c in state.items()) for i in range(n)]
    # Every transverse one-point function vanishes by the fixed weight.
    require(not any(moment), "longitudinal magnetization")
    count, outside, energy = [0, 0], [0, 0], [0, 0]
    memo = {}
    for (x, y), (cell, i) in cells.items():
        offsets = [(1, 0, 0), (0, 1, 0)]
        if lat == "ss":
            if x % 2 == 0:
                offsets.append(((-1) ** y, 1, 1))
        else:
            offsets += [(1, -1, 0), (-1, 2, 1), (-1, -1, 1), (2, -1, 1)]
        for u, w, k in offsets:
            other, j = cells[(x + u) % SIDE, (y + w) % SIDE]
            count[k] += 1
            if cell != other:
                outside[k] += 1
                energy[k] += Fraction(moment[i] * moment[j], 4 * norm**2)
                continue
            key = tuple(sorted((i, j)))
            if key not in memo:
                swap = 0
                for z, c in state.items():
                    different = ((z >> i) ^ (z >> j)) & 1
                    swap += c * state[z ^ (different * ((1 << i) + (1 << j)))]
                memo[key] = Fraction(swap, 2 * norm) - Fraction(1, 4)
            energy[k] += memo[key]
    require(count == ([288, 72] if lat == "ss" else [432, 432]), "bond multiplicity")
    first, second = [v / SIDE**2 for v in energy]
    intercept, slope = (second, first) if lat == "ss" else (first, second)
    require(intercept + slope * Fraction(a, b) == checker.fraction(data["e_ub"]), "upper mismatch")
    return outside, intercept, slope


def check_width(lat, samples, lines, left, right, limit):
    # Adjacent lower chords and the envelope of the trial lines are affine
    # on each interval between these breakpoints.
    samples.sort()
    knots = {left, right} | {q for q, _ in samples}
    for (a, b), (c, d) in combinations(lines, 2):
        if b != d:
            knots.add((c - a) / (b - d))
    widths = []
    for x in knots:
        if left <= x <= right:
            lo = next(
                l + (r - l) * (x - q) / (p - q)
                for (q, l), (p, r) in zip(samples, samples[1:])
                if q <= x <= p
            )
            hi = min(a + b * x for a, b in lines)
            require(lo <= hi, "reversed enclosure")
            widths.append((hi - lo, x))
    width, x = max(widths)
    require(width < limit, "width")
    print(f"PASS {lat} [{left}, {right}] maximum width={width} at {x}")


if __name__ == "__main__":
    print("Periodic 12x12 trial energies per spin, intercept + slope times coupling")
    samples = {"ss": [], "tri": []}
    lines = {"ss": [], "tri": []}
    for item in checker.roster():
        lat, a, b = item
        cuts, c0, c1 = finite_product(item)
        cert = checker.loads((checker.ROOT / checker.filename(item)).read_bytes())
        samples[lat].append((Fraction(a, b), checker.fraction(cert["e_lb"])))
        lines[lat].append((c0, c1))
        print(f"PASS {checker.filename(item)}  crossing={cuts}  intercept={c0}  slope={c1}")
    # Lower endpoints are inputs to this calculation. Run the main verifier for their proofs.
    check_width(
        "ss",
        samples["ss"],
        lines["ss"],
        Fraction(19, 25),
        Fraction(41, 50),
        Fraction(511831, 10**7),
    )
    check_width(
        "tri",
        samples["tri"],
        lines["tri"],
        Fraction(3, 50),
        Fraction(4, 25),
        Fraction(872447, 10**7),
    )
