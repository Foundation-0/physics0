#!/usr/bin/env python3
"""Recheck each energy by a separate construction using exact arithmetic."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from multiprocessing import get_context
import os
from pathlib import Path
import stat


class MathematicalRejection(Exception):
    """An exact oracle test failed."""


class CertificateRefusal(Exception):
    """The oracle refused the certificate encoding or claims."""


class CommitmentMismatch(Exception):
    """A recomputed block digest differs from its stored commitment."""


class Ledger:
    def __init__(self):
        self.count = 0

    def __call__(self, truth, reason, exception=MathematicalRejection):
        if not truth:
            raise exception(reason)
        self.count += 1


DIMER_ENERGY = F(-3, 8)
TARGET = F(11223529618243007, 15706160136742410)
GRID = (-196824654693986708, -196824654693986707, 10**18)


def integer_power(base, power):
    if type(base) is not int or type(power) is not int or power < 0:
        raise MathematicalRejection("integer power domain")
    result = 1
    for bit in bin(power)[2:]:
        result *= result
        if bit == "1":
            result *= base
    return result


def solid_json(obj):
    return (json.dumps(obj, separators=(",", ":"), sort_keys=True) + "\n").encode("ascii")


def only_integral(value):
    raise CertificateRefusal(f"invalid JSON number {value!r}")


def unique(items):
    out = {}
    for key, value in items:
        if key in out:
            raise CertificateRefusal("repeated property")
        out[key] = value
    return out


def input_types(value):
    pending = [value]
    while pending:
        item = pending.pop()
        if type(item) is dict:
            pending.extend(item.values())
        elif type(item) is list:
            pending.extend(item)
        elif type(item) not in (int, str):
            return False
    return True


def options(raw):
    try:
        obj = json.loads(raw, object_pairs_hook=unique,
                         parse_constant=only_integral, parse_float=only_integral)
    except (ValueError, UnicodeError, RecursionError) as error:
        raise CertificateRefusal("unreadable JSON") from error
    if (type(obj) is not dict or sorted(obj) != ["inputs", "results"]
            or type(obj["results"]) is not dict or type(obj["inputs"]) is not dict
            or sorted(obj["inputs"]) != ["magnet_rows", "patch_proof", "witnesses"]
            or solid_json(obj) != raw):
        raise CertificateRefusal("noncanonical document")
    if not input_types(obj["inputs"]):
        raise CertificateRefusal("invalid input value type")
    return obj


def ss_shell(p, q):
    x, y = p
    u, v = q
    dx, dy = x - u, y - v
    if abs(dx) + abs(dy) == 1:
        return 0
    col, row = min(x, u), min(y, v)
    if abs(dx) == abs(dy) == 1 and (col - row) % 2 == 0 and dx * dy == integer_power(-1, col % 2):
        return 1
    return None


def half_filled(n):
    return [z for z in range(1 << n) if z.bit_count() == n // 2]


def witness_proof(data, prove):
    decreasing = {
        "3/4": (-7853080068371205, 14343113088161848, 466194802121621, 28686226176323696),
        "39/50": (-7439478379059343, 13501063260900584, 511347572823203, 27002126521801168),
        "4/5": (-450643903887578, 814920693506547, 267122900066327, 13038731096104752),
        "17/20": (-964787138199399, 1732365440929648, 287669355440357, 12126558086507536),
        "1": (-5938771435193655, 10532775387034768, 316570527300897, 10532775387034768),
    }
    labels = set(decreasing) | {"1/2", "27/40", "7/10"}
    tiles = data["witnesses"]
    prove(type(tiles) is dict and set(tiles) == labels, "fixed tile roster")
    lines, crossings = {}, []
    for name in sorted(labels):
        tile = tiles[name]
        period = (4, 4) if name in decreasing else (2, 2)
        positions = list(map(tuple, tile["sites"]))
        n = len(positions)
        prove(set(tile) == {"lx", "ly", "sites", "amplitudes"}
              and (tile["lx"], tile["ly"]) == period
              and n == period[0] * period[1]
              and len({(x % period[0], y % period[1]) for x, y in positions}) == n,
              "compatible tile periods")
        if n == 4:
            prove(positions == [(0, 0), (1, 1), (2, 1), (1, 2)], "dimer tile coordinates")
        else:
            prove(positions == [(k // 4 + 1, k % 4) for k in range(16)], "square tile coordinates")
        half = tile["amplitudes"]
        shell = half_filled(n)
        prove(type(half) is list and len(half) * 2 == len(shell)
              and all(type(v) is int for v in half) and any(half), "even reversing state")
        full = (1 << n) - 1
        wave = {z: v for z, v in zip(shell[:len(half)], half, strict=True)}
        wave.update({full ^ z: v for z, v in list(wave.items())})
        norm = sum(v**2 for v in wave.values())
        terms = [[], []]
        for i, p in enumerate(positions):
            for j in range(i):
                tag = ss_shell(p, positions[j])
                if tag is not None:
                    flip = (1 << i) + (1 << j)
                    loss = sum((v - wave[z ^ flip])**2 for z, v in wave.items()
                               if z & flip == 1 << i)
                    terms[tag].append(norm - 2 * loss)
        prove(tuple(map(len, terms)) == ((24, 4) if n == 16 else (2, 2)),
              "square and diagonal internal bonds")
        slope, offset = (F(sum(group), 4 * n * norm) for group in terms)
        cut = None
        if name in decreasing:
            an, ad, bn, bd = decreasing[name]
            prove((slope, offset) == (F(an, ad), F(bn, bd)) and slope < 0 and offset > DIMER_ENERGY,
                  "source affine coefficients")
            cut = F(offset - DIMER_ENERGY, -slope)
            crossings.append((cut, name))
        else:
            prove((slope, offset) == (0, DIMER_ENERGY), "singlet energy at all couplings")
        lines[name] = {"slope": str(slope), "intercept": str(offset),
                       "crossing": None if cut is None else str(cut)}
    crossings.sort()
    prove(crossings[0] == (TARGET, "3/4") and crossings[1][0] > TARGET,
          "unique first crossing")
    chosen = lines["3/4"]
    prove(F(chosen["slope"]) * TARGET + F(chosen["intercept"]) == DIMER_ENERGY
          and F(chosen["slope"]) < 0, "slope and equality at threshold")
    return {"lines": lines, "first_crossing": str(TARGET)}


def permuted(term, permutation):
    return tuple(sorted(tuple(sorted((permutation[a], permutation[b]))) for a, b in term))


def source_patch(row, borders, prove):
    plane = tuple(map(tuple, row["sites"]))
    sites, m = borders
    prove(plane == sites and set(row) == {"sites", "permutations", "floor", "terms", "blocks"}
          and type(row["floor"]) is int and len(row["blocks"]) == m, "source patch description")
    n = len(sites)
    if n == 14:
        transforms = (lambda p: p, lambda p: (p[1], p[0]),
                      lambda p: (3 - p[1], 3 - p[0]), lambda p: (3 - p[0], 3 - p[1]))
    else:
        transforms = (lambda p: p, lambda p: (5 - p[0], 3 - p[1]))
    actions = tuple(tuple(sites.index(action(p)) for p in sites) for action in transforms)
    prove(len(set(actions)) == len(actions)
          and all(tuple(actions[i][actions[j][k]] for k in range(n)) == actions[i ^ j]
                  for i in range(len(actions)) for j in range(len(actions))),
          "patch symmetry group law")
    prove(actions == tuple(map(tuple, row["permutations"])), "patch symmetries")
    edges = {}
    for weight, raw in row["terms"]:
        term = tuple(map(tuple, raw))
        used = sum(term, ())
        prove(len(term) in (1, 2) and all(len(edge) == 2 for edge in term)
              and len(used) == len(set(used)) and all(type(i) is int and 0 <= i < n for i in used)
              and type(weight) is int and weight != 0, "source local exchange terms")
        orbit = {permuted(term, action) for action in actions}
        prove(not edges.keys() & orbit and term == min(orbit), "distinct orbit representatives")
        for image in orbit:
            edges[image] = weight
    return sites, actions, edges


def rotate_all(x, y):
    yield x, y
    yield 2 - y, 1 + x
    yield 1 - x, 3 - y
    yield y - 1, 2 - x
    yield y, x
    yield 2 - x, 1 + y
    yield 1 - y, 3 - x
    yield x - 1, 2 - y


def periodic_cover(sources, side, prove):
    n = side * side
    labels = tuple(product(range(side), repeat=2))
    actual = defaultdict(int)
    for sites, _, terms in sources:
        for image in zip(*(rotate_all(*point) for point in sites), strict=True):
            placed = tuple((x % side) * side + y % side for x, y in image)
            prove(len(set(placed)) == len(sites), "injective periodic patch")
            for dx, dy in product(range(0, side, 2), repeat=2):
                shift = tuple(((x + dx) % side) * side + (y + dy) % side for x, y in labels)
                place = tuple(shift[k] for k in placed)
                for term, weight in terms.items():
                    actual[permuted(term, place)] += weight
    expected = {}
    for a in range(n):
        x, y = labels[a]
        for dx, dy, coefficient in [(1, 0, 7500000), (0, 1, 7500000)] + (
                [(1 - 2 * (y % 2), 1, 10000000)] if x % 2 == 0 else []):
            b = ((x + dx) % side) * side + (y + dy) % side
            expected[((min(a, b), max(a, b)),)] = coefficient
    prove({k: c for k, c in actual.items() if c} == expected, "periodic swap coefficient identity")


def projected_blocks(sites, actions, terms, floor):
    n = len(sites)
    middle = half_filled(n)
    unseen = set(middle)
    groups = []
    full_mask = (1 << n) - 1
    for z in middle:
        if z not in unseen:
            continue
        images = [sum(1 << p[i] for i in range(n) if z & (1 << i)) for p in actions]
        images.extend([full_mask - v for v in images])
        unseen.difference_update(images)
        groups.append(images)

    # Build a sparse action on each orbit representative before projecting any character.
    actions_at_root = []
    for group in groups:
        z = group[0]
        moved = defaultdict(int, {z: -floor})
        for term, c in terms.items():
            new = z
            for a, b in term:
                shift = ((z >> a) ^ (z >> b)) & 1
                new ^= (shift << a) | (shift << b)
            moved[new] += c
        actions_at_root.append(moved)
    for char in range(2 * len(actions)):
        vectors = []
        for i, group in enumerate(groups):
            vector = {}
            for g, z in enumerate(group):
                val = integer_power(-1, (g & char).bit_count() % 2)
                if vector.get(z, val) != val:
                    break
                vector[z] = val
            else:
                vectors.append((i, vector))
        index = {z: (i, val) for i, (_, vector) in enumerate(vectors)
                 for z, val in vector.items()}
        for_matrix = []
        for k, vector in vectors:
            row = [0] * len(vectors)
            for end, weight in actions_at_root[k].items():
                if end in index:
                    j, val = index[end]
                    row[j] += len(vector) * val * weight
            for_matrix.append(row)
        yield for_matrix


def rounded_schur(matrix, prove):
    # The exact Schur complement dominates each rounded, shifted matrix.
    pivots = []
    n = len(matrix)
    prove(n and all(len(row) == n for row in matrix)
          and all(matrix[i][j] == matrix[j][i] for i in range(n) for j in range(i)),
          "oracle symmetric block")
    scale = 1 << 32
    work = [[v * scale for v in row[:i + 1]] for i, row in enumerate(matrix)]
    for k, row in enumerate(work):
        pivot = row[k]
        pivots.append(pivot)
        prove(pivot > 0, "nonpositive rounded Schur pivot")
        column = [tail[k] for tail in work[k + 1:]]
        bits = max((abs(v).bit_length() for v in column), default=0) + 2
        half = 1 << (bits - 1)
        for tail in work[k + 1:]:
            ratio = (tail[k] << bits) // pivot
            tail[k + 1:] = [v - ((ratio * c + half) >> bits)
                            for v, c in zip(tail[k + 1:], column)]
            tail[-1] -= len(column)
    return tuple(pivots)


def schur_task(matrix):
    ledger = Ledger()
    rounded_schur(matrix, ledger)
    return ledger.count


def schur_controls(prove):
    pivots = rounded_schur([[4, -3], [-3, 4]], prove)
    try:
        rounded_schur([[1, 2], [2, 1]], Ledger())
    except MathematicalRejection as error:
        prove(str(error) == "nonpositive rounded Schur pivot", "oracle indefinite control")
    else:
        raise MathematicalRejection("oracle indefinite control accepted")
    prove(pivots == (17179869184, 7516192767), "oracle schur error shift")


def patch_proof(data, prove, parallel=False):
    proof = data["patch_proof"]
    rows = proof["patches"]
    prove(len(rows) == 2 and set(proof) == {"denominator", "identity", "patches", "e_lb"}
          and proof["denominator"] == 10000000 and proof["identity"] == -5000000,
          "source normalization")
    square = tuple((i // 4, i % 4) for i in range(16) if i not in (3, 12))
    cross = tuple((i // 4 + 1, i % 4) for i in range(16) if i not in (0, 3, 12, 15))
    sources = [source_patch(row, spec, prove) for row, spec in
               zip(rows, ((square, 8), (cross, 4)), strict=True)]
    for side in (6, 8):
        periodic_cover(sources, side, prove)
    result = F(proof["identity"] + sum(row["floor"] for row in rows), proof["denominator"])
    prove(result == F(-4403443, 10000000) == F(*proof["e_lb"]), "periodic lower density")
    schur_controls(prove)
    sizes, all_blocks = [], []
    for row, source in zip(rows, sources, strict=True):
        dims = []
        for matrix, stated in zip(projected_blocks(*source, row["floor"]), row["blocks"], strict=True):
            digest = sha256()
            for vector in matrix:
                digest.update((",".join(str(v) for v in vector) + "\n").encode("ascii"))
            dim = len(matrix)
            prove(stated == {"size": dim, "sha256": digest.hexdigest()},
                  "recovered exact local matrix", CommitmentMismatch)
            dims.append(dim)
            all_blocks.append(matrix)
        prove(sum(dims) == len(half_filled(len(source[0]))), "character basis exhausts middle weight")
        sizes.append(dims)
    if parallel:
        with get_context("fork").Pool(4) as pool:
            prove.count += sum(pool.map(schur_task, all_blocks))
    else:
        for matrix in all_blocks:
            rounded_schur(matrix, prove)
    return {"lower_at_three_quarters": str(result), "block_dimensions": sizes}


def torus_bonds(lattice, order, j, prove):
    side = 4
    points = [p for p in product(range(side), repeat=3)
              if lattice == "sc" or sum(p) % 2 == 0]
    fcc = lattice == "fcc"
    signs = {p: integer_power(-1, (p[0] + (0 if fcc else p[1])
                       + (p[2] if order == "neel" else 0)) % 2) for p in points}
    matching = {(a, b) for a in points for b in points if a < b
                and a[0] // 2 == b[0] // 2 and b[0] == a[0] + 1
                and b[1] == (a[1] ^ int(fcc)) and b[2] == a[2]}
    prove(sorted(p for edge in matching for p in edge) == points,
          "torus admits a perfect dimer matching")
    degrees = defaultdict(lambda: [0, 0])
    edges = {}
    for i, a in enumerate(points):
        for b in points[i + 1:]:
            d2 = sum(min(abs(x - y), side - abs(x - y))**2
                     for x, y in zip(a, b, strict=True))
            if (fcc and d2 == 2) or (not fcc and d2 in (1, 2)):
                edges[a, b] = F(1) if fcc or d2 == 1 else j
                for u in (a, b):
                    degrees[u][int(not fcc and d2 == 2)] += 1
    prove(all(degrees[p] == ([12, 0] if fcc else [6, 12]) for p in points),
          "literal torus coordination")
    prove(all(edges.get(edge) == 1 and signs[edge[0]] * signs[edge[1]] == -1
              for edge in matching), "torus dimer exchange and orientation")
    signed = F(sum((c * signs[a] * signs[b] for (a, b), c in edges.items()
                  if (a, b) not in matching), F(0)), len(points))
    return len(points), edges, matching, signs, signed


def cluster_proof(prove):
    # Swap expectation on all six pairs of the four-spin tensor product.
    for p, q in ((0, 1), (1, 5), (2, 3), (1, 1)):
        for orientation in (0, 1):
            vector = [0] * 16
            vector[6 ^ (orientation * 12)] = q * q
            vector[5 ^ (orientation * 12)] = -q * p
            vector[10 ^ (orientation * 12)] = -p * q
            vector[9 ^ (orientation * 12)] = p * p
            norm = sum(a * a for a in vector)
            polarization = [sum((1 - 2 * ((z >> i) & 1)) * a * a for z, a in enumerate(vector))
                            for i in range(4)]
            for i in range(4):
                for j in range(i):
                    swapped = [z ^ ((((z >> i) ^ (z >> j)) & 1) * ((1 << i) + (1 << j)))
                               for z in range(16)]
                    value = F(sum(a * (2 * vector[s] - a) for a, s in zip(vector, swapped, strict=True)),
                              4 * norm)
                    if i // 2 == j // 2:
                        target = -F(1, 4) - F(p * q, p * p + q * q)
                    else:
                        target = F(polarization[i] * polarization[j], 4 * norm * norm)
                    prove(value == target, "independent four-spin swap expectation")


def integer_root(value):
    if value == 0:
        return 0
    x = 1 << ((value.bit_length() + 1) // 2)
    while True:
        y = (x + value // x) // 2
        if y >= x:
            return x
        x = y


def magnet_proof(data, prove):
    cluster_proof(prove)
    expected = {
        ("sc", "0"): (("star",), "neel", 10, 31623, 40804, -31, 40),
        ("sc", "1/4"): (("square", "cube", "twin stars"), "neel", 4, 1011, 2312, -7, 16),
        ("sc", "1/5"): (("twin stars",), "neel", 5, 259, 520, -259, 520),
        ("sc", "3/10"): (("twin stars",), "stripe", 5, 3079, 6760, -201, 440),
        ("sc", "1/2"): (("twin stars",), "stripe", 6, 1483, 2738, -13, 24),
        ("fcc", "0"): (("tetrahedron", "octahedron", "pyramid", "first shell"),
                       "typeI", 6, 1483, 2738, -13, 24),
    }
    docket = {}
    for row in data["magnet_rows"]:
        key = row["lattice"], row["j"], row["motif"]
        prove(set(row) == {"lattice", "j", "motif", "pattern", "t", "upper"}
              and key not in docket, "distinct file names by model and motif")
        docket[key] = row["pattern"], row["t"], row["upper"]
    prove(set(docket) == {(model, j, motif) for (model, j), (names, *_) in expected.items()
                         for motif in names}, "all eleven original trial files")
    results = {}
    for (model, j), (names, order, denom, old_n, old_d, new_n, new_d) in expected.items():
        t = F(1, denom)
        size, edges, pairs, signs, signed = torus_bonds(model, order, F(j), prove)
        predicted = {"neel": F(j) * 6 - F(5, 2), "stripe": F(-(1 + 4 * F(j)), F(2)),
                     "typeI": F(-3, 2)}[order]
        prove(signed == predicted and signed < 0, "independent signed torus count")
        t2 = t**2
        m2 = (F(1 - t2, 2 + 2 * t2))**2
        previous = F(sum(c * (-F(1, 4) - F(t, 1 + t2) if (a, b) in pairs
                            else signs[a] * signs[b] * m2) for (a, b), c in edges.items()), F(size))
        prove(previous == F(-old_n, old_d), "old exact torus Rayleigh quotient")
        x = F(F(-1, 2), signed)
        y2 = 1 - x**2
        prove(0 < x <= 1 and 0 <= y2 < 1, "exact amplitude domain")
        p, q = y2.numerator, y2.denominator
        r, s = integer_root(p), integer_root(q)
        rational = r * r == p and s * s == q
        if rational:
            a = F(x, 1 + F(r, s))
            prove(0 < a <= 1 and x * (1 + a * a) == 2 * a, "attainable rational ratio")
        # Use physical bond energies with the algebraic moment squared, which is rational.
        best = F(sum(c * (-F(1, 4) - F(x, F(2)) if (a, b) in pairs
                        else F(signs[a] * signs[b] * y2, F(4))) for (a, b), c in edges.items()), F(size))
        prove(best == F(new_n, new_d) and best == F(signed, F(4)) - F(1, 8) - F(x, F(8)),
              "optimal Rayleigh quotient and stationary energy")
        gap = previous - best
        u = F(2 * t, 1 + t2)
        prove(gap == F((u - x)**2 * (-signed), F(4))
              and (gap == 0 if (model, j) == ("sc", "1/5") else gap > 0),
              "old to new strict gap or equality control")
        for motif in names:
            prove(docket[model, j, motif] == (order, str(t), str(previous)),
                  "independent published endpoint binding")
            results[f"{model} {j} {motif}"] = {
                "A": str(signed), "x": str(x), "radicand": str(y2), "rational_t": rational,
                "old": str(previous), "new": str(best), "margin": str(gap)}
    return results


def endpoint_division(n, d, upper):
    quotient, remainder = divmod(n, d)
    return quotient + int(upper and remainder != 0)


def arc_interval(q):
    # An odd number of terms ends just above arctan(1/q).
    high = sum(F(integer_power(-1, i), (2 * i + 1) * integer_power(q, 2 * i + 1)) for i in range(81))
    return high - F(1, 163 * q**163), high


def reverse_integral(scale, m, upper, pi_bound):
    r = integer_root(3 * scale**2) + int(upper)
    seed = F(sum(F(1, (2*j + 1) * integer_power(3, j)) for j in range(110)), F(3))
    if upper:
        seed += F(1, 2 * 3**110)
    n = endpoint_division(seed.numerator * r, seed.denominator, upper)
    c = scale
    total = r
    for j in range(1, m + 1):
        c = endpoint_division(c * (2 * j - 3)**2, (2 * j)**2, upper)
        if j >= 2:
            n = endpoint_division((2*j - 3) * n + r, 8 * (j - 1), upper)
        total += endpoint_division(c * n, scale, upper)
    moment = endpoint_division(scale, 2*m, True) if upper else 0
    for j in range(m, 0, -1):
        total += endpoint_division(c * moment, scale, upper)
        moment = endpoint_division(2 * j * moment + r, 4 * (2*j - 1), upper)
        c = endpoint_division(c * (2 * j)**2, (2*j - 3)**2, upper)
    # The constant moment is exactly pi/6. The reverse sweep supplies the rest.
    total += endpoint_division(scale * pi_bound.numerator, 6 * pi_bound.denominator, upper)
    tail = 0
    if upper:
        tail = endpoint_division(5 * scale, 24 * m**3, True)
        total += tail
    return F(total, scale), tail


def rounding_proof(prove):
    p, q = -2066127693271926161 * 10**9, 4829407549405484400
    bucket, rem = divmod(p, q)
    near = bucket + int(2 * rem >= q)
    above = bucket + int(rem != 0)
    prove((near, above) == (-427822186, -427822185), "signed display rounding")
    prove(near * q < p < above * q, "nearest endpoint can be below exact energy")


def kitaev_proof(_data, prove):
    rounding_proof(prove)
    a, b = arc_interval(2)
    c, d = arc_interval(3)
    pi_left, pi_right = 4 * (a + c), 4 * (b + d)
    prove(3 < pi_left < pi_right < 4, "independent angle addition bracket")
    terms = 400000
    li, _ = reverse_integral(10**54, terms, False, pi_left)
    ui, tail = reverse_integral(10**54, terms, True, pi_right)
    prove(tail == 3255208333333333333333333333333333334, "oracle upper tail allowance")
    prove(0 < li < ui, "independent positive moment sum")
    left, right, divisor = GRID
    lower_sign, upper_sign = F(-ui, 4 * pi_left), F(-li, 4 * pi_right)
    prove(F(left, divisor) <= lower_sign < upper_sign <= F(right, divisor),
          "independent conditional signed interval")
    prove((lower_sign * divisor // 1, -((-upper_sign * divisor) // 1)) == (left, right),
          "independent outward endpoints")
    return {"conditional_energy": list(GRID)}


PARTS = {"witnesses": witness_proof, "patch": patch_proof,
         "magnets": magnet_proof, "kitaev": kitaev_proof}


def verify(inputs, sections=tuple(PARTS), parallel=False):
    ledger = Ledger()
    out = {}
    for name in sections:
        task = PARTS[name]
        out[name] = task(inputs, ledger, parallel) if name == "patch" else task(inputs, ledger)
    return out, ledger.count


def verify_document(raw, sections=tuple(PARTS), parallel=False, compare=True):
    parsed = options(raw)
    result, count = verify(parsed["inputs"], sections, parallel)
    if compare:
        expected = parsed["results"]
        if sorted(expected) != sorted(PARTS) or any(
                solid_json(expected[name]) != solid_json(result[name]) for name in sections):
            raise CertificateRefusal("claims differ from independent proof")
    return parsed, result, count


def certificate_path():
    target = Path(__file__).absolute()
    walk = Path(target.anchor)
    for name in target.parts[1:]:
        walk = walk.joinpath(name)
        if stat.S_ISLNK(os.lstat(walk).st_mode):
            raise CertificateRefusal("symlinked program path")
    return target.with_name("CERTIFICATES.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.parse_args()
    try:
        cert = certificate_path()
        _, results, count = verify_document(cert.read_bytes(), parallel=True)
    except (MathematicalRejection, CertificateRefusal) as error:
        parser.exit(1, f"{type(error).__name__}: {error}\n")
    print(json.dumps({"checks": count, "results": results}, sort_keys=True))


if __name__ == "__main__":
    main()
