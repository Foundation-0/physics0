#!/usr/bin/env python3
"""Reconstruct the exact variational energies and local matrix certificate."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
from math import isqrt
from multiprocessing import get_context
from operator import mul
import os
from pathlib import Path
import stat


class MathematicalRejection(Exception):
    """An exact condition in a proof failed."""


class CertificateRefusal(Exception):
    """The serialized claims or their encoding failed validation."""


class CommitmentMismatch(Exception):
    """A recomputed matrix digest differs from its stored commitment."""


class Checks:
    def __init__(self):
        self.count = 0

    def __call__(self, condition, name, exception=MathematicalRejection):
        if not condition:
            raise exception(name)
        self.count += 1


ANCHORS = {
    "1/2": "-3/8", "27/40": "-3/8", "7/10": "-3/8",
    "3/4": "-22626850600870373/57372452352647392",
    "39/50": "-138677983731367151/337526581522514600",
    "4/5": "-27505595348473357/65193655480523760",
    "17/20": "-109056282336921341/242531161730150720",
    "1": "-401585779135197/752341099073912",
}
DIMER = Q(-3, 8)
CROSSING = Q(11223529618243007, 15706160136742410)
INTERVAL = (-196824654693986708, -196824654693986707, 10**18)

# A file is identified by its physical coupling and the name of its lower-bound motif.
MAGNETS = {
    ("sc", "0", "star"): ("neel", "1/10", "-31623/40804", "-31/40"),
    ("sc", "1/4", "square"): ("neel", "1/4", "-1011/2312", "-7/16"),
    ("sc", "1/4", "cube"): ("neel", "1/4", "-1011/2312", "-7/16"),
    ("sc", "1/4", "twin stars"): ("neel", "1/4", "-1011/2312", "-7/16"),
    ("sc", "1/5", "twin stars"): ("neel", "1/5", "-259/520", "-259/520"),
    ("sc", "3/10", "twin stars"): ("stripe", "1/5", "-3079/6760", "-201/440"),
    ("sc", "1/2", "twin stars"): ("stripe", "1/6", "-1483/2738", "-13/24"),
    **{("fcc", "0", motif): ("typeI", "1/6", "-1483/2738", "-13/24")
       for motif in ("tetrahedron", "octahedron", "pyramid", "first shell")},
}


def integer_power(base, power):
    if type(base) is not int or type(power) is not int or power < 0:
        raise MathematicalRejection("integer power domain")
    result = 1
    while power:
        if power & 1:
            result *= base
        base *= base
        power //= 2
    return result


def encode(data):
    return (json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n").encode("ascii")


def no_number(token):
    raise CertificateRefusal("noninteger JSON number")


def unique_fields(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise CertificateRefusal("duplicate JSON field")
    return obj


def input_types(value):
    if type(value) is dict:
        return all(input_types(item) for item in value.values())
    if type(value) is list:
        return all(input_types(item) for item in value)
    return type(value) in (int, str)


def decode(raw):
    try:
        data = json.loads(raw, object_pairs_hook=unique_fields,
                          parse_float=no_number, parse_constant=no_number)
    except (ValueError, UnicodeError, RecursionError) as error:
        raise CertificateRefusal("invalid JSON") from error
    if (type(data) is not dict or set(data) != {"inputs", "results"}
            or type(data["inputs"]) is not dict
            or set(data["inputs"]) != {"witnesses", "patch_proof", "magnet_rows"}
            or type(data["results"]) is not dict or raw != encode(data)):
        raise CertificateRefusal("certificate format")
    if not input_types(data["inputs"]):
        raise CertificateRefusal("invalid input value type")
    return data


def ss_bonds(x, y):
    yield (x, y), (x + 1, y), 0
    yield (x, y), (x, y + 1), 0
    if x % 2 == y % 2:
        parity = x % 2
        yield (x + parity, y), (x + 1 - parity, y + 1), 1


def states_of_weight(n):
    return sorted(sum(1 << k for k in selection)
                  for selection in combinations(range(n), n // 2))


def exchange_mask(state, mask):
    bits = state & mask
    return state ^ mask if bits and bits != mask else state


def witness_check(inputs, check):
    cases = inputs["witnesses"]
    check(type(cases) is dict and set(cases) == set(ANCHORS), "eight fixed witnesses")
    lines = {}
    crossings = {}
    for label, published in ANCHORS.items():
        tile = cases[label]
        lx, ly = tile["lx"], tile["ly"]
        sites = tuple(map(tuple, tile["sites"]))
        expected = ((0, 0), (1, 1), (2, 1), (1, 2)) if lx == 2 else tuple(
            product(range(1, 5), range(4)))
        check(set(tile) == {"lx", "ly", "sites", "amplitudes"}
              and (lx, ly) == ((2, 2) if Q(label) <= Q(7, 10) else (4, 4))
              and sites == expected
              and len({(x % lx, y % ly) for x, y in sites}) == lx * ly,
              "tile translation representatives")
        states = states_of_weight(len(sites))
        amps = tile["amplitudes"]
        check(type(amps) is list and len(states) == 2 * len(amps)
              and all(type(a) is int for a in amps) and any(amps), "fixed weight and norm")
        wave = dict(zip(states, amps + amps[::-1], strict=True))
        norm = 2 * sum(a * a for a in amps)
        totals = [0, 0]
        site_index = {point: k for k, point in enumerate(sites)}
        counts = [0, 0]
        for x, y in product(range(min(x for x, _ in sites) - 1, max(x for x, _ in sites) + 1),
                            range(min(y for _, y in sites) - 1, max(y for _, y in sites) + 1)):
            for left, right, shell in ss_bonds(x, y):
                if left in site_index and right in site_index:
                    mask = (1 << site_index[left]) | (1 << site_index[right])
                    overlap = sum(a * wave[exchange_mask(z, mask)] for z, a in wave.items())
                    totals[shell] += 2 * overlap - norm
                    counts[shell] += 1
        check(counts == ([2, 2] if lx == 2 else [24, 4]), "tile physical bond counts")
        a, b = (Q(total, 4 * norm * len(sites)) for total in totals)
        check(a * Q(label) + b == Q(published), "source anchor energy")
        if a:
            check(a < 0 and b > DIMER, "decreasing witness starts above dimer")
            crossings[label] = Q(DIMER - b, a)
        else:
            check(b == DIMER, "constant dimer witness")
        lines[label] = {"slope": str(a), "intercept": str(b),
                        "crossing": str(crossings[label]) if a else None}
    check(len(crossings) == 5 and crossings["3/4"] == CROSSING, "exact crossing")
    check(all(CROSSING < value for label, value in crossings.items() if label != "3/4"),
          "first strict crossing")
    a, b = (Q(lines["3/4"][name]) for name in ("slope", "intercept"))
    check(a == Q(-7853080068371205, 14343113088161848)
          and a * CROSSING + b == DIMER, "crossing equality and strict slope")
    return {"lines": lines, "first_crossing": str(CROSSING)}


def patch_coordinates(kind):
    if kind == 0:
        return tuple(p for p in product(range(4), repeat=2) if p not in ((0, 3), (3, 0)))
    return tuple((x, y) for x, y in product(range(1, 5), range(4))
                 if x in (2, 3) or y in (1, 2))


def matching(pairs):
    return tuple(sorted(tuple(sorted(pair)) for pair in pairs))


def orient(x, y, group):
    if group >= 4:
        x, y = y, x
    for _ in range(group % 4):
        x, y = 2 - y, x + 1
    return x, y


def plane_key(pairs):
    keys = []
    for group in range(8):
        moved = [tuple(orient(*p, group) for p in edge) for edge in pairs]
        sx, sy = (min(p[k] for edge in moved for p in edge) // 2 * 2 for k in (0, 1))
        keys.append(matching(((x - sx, y - sy) for x, y in edge) for edge in moved))
    return min(keys)


def parse_patch(patch, kind, check):
    sites = patch_coordinates(kind)
    n = len(sites)
    check(set(patch) == {"sites", "permutations", "terms", "floor", "blocks"}
          and tuple(map(tuple, patch["sites"])) == sites, "local patch support")
    images = ([(x, y), (y, x), (3 - y, 3 - x), (3 - x, 3 - y)] if kind == 0
              else [(x, y), (5 - x, 3 - y)] for x, y in sites)
    permutations = tuple(tuple(sites.index(p) for p in row) for row in zip(*images))
    check(tuple(map(tuple, patch["permutations"])) == permutations
          and all(tuple(p[x] for x in q) == permutations[i ^ j]
                  for i, p in enumerate(permutations) for j, q in enumerate(permutations)),
          "spatial character group")
    terms = {}
    for weight, pairs in patch["terms"]:
        indices = [i for edge in pairs for i in edge]
        check(type(weight) is int and weight and len(pairs) in (1, 2)
              and all(len(edge) == 2 for edge in pairs)
              and all(type(i) is int and 0 <= i < n for i in indices)
              and len(set(indices)) == len(indices), "valid disjoint swaps")
        orbit = {matching((p[i], p[j]) for i, j in pairs) for p in permutations}
        check(tuple(map(tuple, pairs)) == min(orbit) and not orbit.intersection(terms),
              "one coefficient per spatial orbit")
        terms.update(dict.fromkeys(orbit, weight))
    check(type(patch["floor"]) is int and len(patch["blocks"]) == 2 * len(permutations),
          "patch floor and block roster")
    return sites, permutations, terms


def character_matrices(n, permutations, terms, floor):
    all_states = states_of_weight(n)
    full = (1 << n) - 1
    covered = set()
    orbits = []
    for state in all_states:
        if state in covered:
            continue
        images = tuple(sum(((state >> i) & 1) << j for i, j in enumerate(p))
                       for p in permutations)
        images += tuple(full ^ z for z in images)
        covered.update(images)
        orbits.append(images)
    operators = [(tuple((1 << i) | (1 << j) for i, j in pairs), c)
                 for pairs, c in terms.items()]
    for char in range(2 * len(permutations)):
        signs = tuple(1 - 2 * ((g & char).bit_count() % 2)
                      for g in range(2 * len(permutations)))
        lookup, reps, sizes = {}, [], []
        for images in orbits:
            if any(sign < 0 and image == images[0]
                   for sign, image in zip(signs, images, strict=True)):
                continue
            reps.append(images[0])
            sizes.append(len(set(images)))
            lookup.update((image, sign * len(reps))
                          for sign, image in zip(signs, images, strict=True))
        matrix = []
        for i, (state, size) in enumerate(zip(reps, sizes, strict=True)):
            row = [0] * len(reps)
            row[i] = -floor
            for masks, coefficient in operators:
                end = state
                for mask in masks:
                    end = exchange_mask(end, mask)
                dest = lookup.get(end, 0)
                if dest:
                    row[abs(dest) - 1] += coefficient if dest > 0 else -coefficient
            matrix.append([size * v for v in row])
        yield matrix


def gram_digest(matrix):
    return sha256("".join(",".join(map(str, row)) + "\n" for row in matrix).encode("ascii")).hexdigest()


def dominant_factor(matrix, check):
    n = len(matrix)
    check(n > 0 and all(len(row) == n for row in matrix)
          and all(matrix[i][j] == matrix[j][i] for i in range(n) for j in range(i)),
          "symmetric Gram block")
    bits = max(row[i].bit_length() for i, row in enumerate(matrix))
    scale = 1 << (bits + 2 * n.bit_length() + 12)
    reserve = scale // 4
    factors, slack = [], []
    for i, row in enumerate(matrix):
        current = []
        radius = 0
        for j, previous in enumerate(factors):
            residual = scale * row[j] - sum(map(mul, current, previous))
            factor = (residual + previous[-1] // 2) // previous[-1]
            error = abs(residual - factor * previous[-1])
            slack[j] -= error
            radius += error
            current.append(factor)
        pivot = scale * row[i] - sum(map(mul, current, current)) - reserve
        if pivot <= 0:
            raise MathematicalRejection("integer Cholesky pivot")
        diagonal = isqrt(pivot)
        check(diagonal > 0, "positive factor diagonal")
        slack.append(pivot + reserve - diagonal * diagonal - radius)
        factors.append(current + [diagonal])
    check(min(slack) > 0, "strict residual row dominance")
    return min(slack)


def factor_task(matrix):
    checks = Checks()
    dominant_factor(matrix, checks)
    return checks.count


def matrix_control(check):
    margin = dominant_factor([[4, -3], [-3, 4]], check)
    try:
        dominant_factor([[1, 2], [2, 1]], Checks())
    except MathematicalRejection as error:
        check(str(error) == "integer Cholesky pivot", "indefinite matrix control")
    else:
        raise MathematicalRejection("indefinite control accepted")
    check(margin == 131368, "residual error charge")


def patch_check(inputs, check, parallel=False):
    proof = inputs["patch_proof"]
    scale, scalar = proof["denominator"], proof["identity"]
    patches = proof["patches"]
    check(set(proof) == {"denominator", "identity", "patches", "e_lb"}
          and scale == 10**7 and scalar == -5000000 and len(patches) == 2,
          "local lower certificate normalization")
    coeffs = Counter()
    assemblies = []
    for kind, patch in enumerate(patches):
        sites, permutations, terms = parse_patch(patch, kind, check)
        for pairs, coefficient in terms.items():
            coeffs[plane_key(tuple((sites[i], sites[j]) for i, j in pairs))] += coefficient
        assemblies.append((patch, sites, permutations, terms))
    expected = {plane_key((((0, 0), (1, 0)),)): 7500000,
                plane_key((((0, 0), (1, 1)),)): 2500000}
    check({key: v for key, v in coeffs.items() if v} == expected, "plane cover and gauge cancellation")
    lower = Q(scalar + sum(p["floor"] for p in patches), scale)
    check(lower == Q(*proof["e_lb"]) == Q(-4403443, 10**7), "local lower energy")
    matrix_control(check)
    matrices, dimensions = [], []
    for patch, sites, permutations, terms in assemblies:
        blocks = character_matrices(len(sites), permutations, terms, patch["floor"])
        sizes = []
        for matrix, descriptor in zip(blocks, patch["blocks"], strict=True):
            check(descriptor == {"sha256": gram_digest(matrix), "size": len(matrix)},
                  "source Gram commitment", CommitmentMismatch)
            sizes.append(len(matrix))
            matrices.append(matrix)
        check(sum(sizes) == len(states_of_weight(len(sites))), "complete middle spin sector")
        dimensions.append(sizes)
    if parallel:
        with get_context("fork").Pool(4) as pool:
            check.count += sum(pool.map(factor_task, matrices))
    else:
        for matrix in matrices:
            dominant_factor(matrix, check)
    return {"lower_at_three_quarters": str(lower), "block_dimensions": dimensions}


def geometry(lattice, pattern, j, check):
    fcc = lattice == "fcc"
    basis = tuple(p for p in product(range(2), repeat=3) if not fcc or sum(p) % 2 == 0)
    axes = {"neel": (1, 1, 1), "stripe": (1, 1, 0), "typeI": (1, 0, 0)}[pattern]
    steps = []
    for step in product((-1, 0, 1), repeat=3):
        distance = sum(x * x for x in step)
        if (fcc and distance == 2) or (not fcc and distance in (1, 2)):
            weight = j if distance == 2 and not fcc else Q(1)
            steps.append((step, weight))
    check(len(steps) == (12 if fcc else 18), "3D coordination")
    signed = Q(0)
    for x in basis:
        y = (x[0] ^ 1, x[1] ^ int(fcc), x[2])
        delta = tuple(b - a for a, b in zip(x, y, strict=True))
        check((delta, Q(1)) in steps and y in basis
              and sum(a * b for a, b in zip(delta, axes, strict=True)) % 2 == 1,
              "3D matched nearest neighbor with opposite signs")
        for step, weight in steps:
            if step != delta:
                parity = sum(a * b for a, b in zip(step, axes, strict=True)) % 2
                signed += (1 - 2 * parity) * weight
    return Q(signed, Q(2 * len(basis)))


def variational(x, signed):
    return Q(-(1 + 2 * x), Q(8)) + Q(signed * (1 - x * x), Q(4))


def plaquette_check(check):
    # Twice the imaginary phase of a single Y is unnecessary: on two sites
    # Y_i Y_j flips both bits with real sign -Z_i Z_j.
    for t in (Q(0), Q(1, 5), Q(2, 3), Q(1)):
        norm = (1 + t * t) ** 2
        for reverse in (0, 1):
            wave = {a | (b << 2): w * v
                    for a, w in ((1, Q(1)), (2, -t))
                    for b, v in ((1 + reverse, Q(1)), (2 - reverse, -t))}
            z = Q(1 - t * t, 2 * (1 + t * t))
            targets = (-Q(1, 4) - Q(t, 1 + t * t),
                       (1 - 2 * reverse) * z * z)
            for (i, j), target in zip(((0, 1), (0, 2)), targets, strict=True):
                mask = (1 << i) | (1 << j)
                zz = xx = yy = Q(0)
                for state, amp in wave.items():
                    sign = 1 - 2 * (((state >> i) ^ (state >> j)) & 1)
                    flipped = amp * wave.get(state ^ mask, 0)
                    zz += sign * amp * amp
                    xx += flipped
                    yy -= sign * flipped
                check(Q(xx + yy + zz, 4 * norm) == target, "exact four-spin Pauli expectation")


def magnets_check(inputs, check):
    plaquette_check(check)
    rows = inputs["magnet_rows"]
    keys = [(row["lattice"], row["j"], row["motif"]) for row in rows]
    check(len(keys) == len(MAGNETS) and set(keys) == set(MAGNETS), "3D file roster")
    results = {}
    for key, row in zip(keys, rows, strict=True):
        lattice, j, motif = key
        pattern, t, previous, optimum = MAGNETS[key]
        check(set(row) == {"lattice", "j", "motif", "pattern", "t", "upper"}
              and (row["pattern"], row["t"], row["upper"]) == (pattern, t, previous),
              "original 3D file endpoint and trial")
        signed = geometry(lattice, pattern, Q(j), check)
        order_sum = {"neel": 6 * Q(j) - Q(5, 2), "stripe": -Q(1, 2) - 2 * Q(j),
                     "typeI": -Q(3, 2)}[pattern]
        check(signed == order_sum and signed < 0, "off-dimer signed coupling")
        t = Q(t)
        old_x = Q(2 * t, 1 + t * t)
        old = variational(old_x, signed)
        check(old == Q(previous), "old variational energy")
        optimum_x = Q(-1, 2 * signed)
        radicand = 1 - optimum_x * optimum_x
        check(0 < optimum_x <= 1 and 0 <= radicand < 1, "realizing amplitude radicand")
        num, den = radicand.as_integer_ratio()
        point_is_rational = isqrt(num)**2 == num and isqrt(den)**2 == den
        if point_is_rational:
            root = Q(isqrt(num), isqrt(den))
            amplitude = Q(optimum_x, 1 + root)
            check(0 < amplitude <= 1 and Q(2 * amplitude, 1 + amplitude * amplitude) == optimum_x,
                  "rational realizing amplitude")
        new = variational(optimum_x, signed)
        closed = Q(4 * signed * signed - 2 * signed + 1, 16 * signed)
        check(new == closed == Q(optimum) and new < 0, "optimized exact energy")
        margin = old - new
        check(margin == Q(-signed * (old_x - optimum_x)**2, Q(4))
              and (margin == 0 if j == "1/5" else margin > 0),
              "strict file improvement or attained control")
        results[f"{lattice} {j} {motif}"] = {
            "A": str(signed), "x": str(optimum_x), "radicand": str(radicand),
            "rational_t": point_is_rational, "old": str(old), "new": str(new), "margin": str(margin)}
    return results


def ceil_div(a, b):
    return -((-a) // b)


def atan_bounds(d):
    total = sum(Q(integer_power(-1, k), (2 * k + 1) * integer_power(d, 2 * k + 1)) for k in range(40))
    return total, total + Q(1, 81 * d**81)


def forward_series(scale, limit, up):
    divide = ceil_div if up else int.__floordiv__
    root = isqrt(3 * scale * scale) + int(up)
    seed = sum(Q(1, (2 * k + 1) * integer_power(3, k + 1)) for k in range(85))
    if up:
        seed += Q(1, 2 * 3**85)
    moment_n = divide(root * seed.numerator, seed.denominator)
    coefficient = remaining = scale
    total = root
    for j in range(1, limit + 1):
        total += divide(remaining * root, scale * (8 * j - 4))
        coefficient = divide(coefficient * (2 * j - 3)**2, 4 * j * j)
        remaining = coefficient + divide(2 * j * remaining, 8 * j - 4)
        if j > 1:
            moment_n = divide(root + (2 * j - 3) * moment_n, 8 * j - 8)
        total += divide(coefficient * moment_n, scale)
    tail = 0
    if up:
        tail = divide(remaining, 2 * limit) + divide(scale, 4 * limit**3)
        total += tail
    return Q(total, scale), tail


def rounding_check(check):
    sample = Q(-2066127693271926161, 4829407549405484400) * 10**9
    upward = ceil_div(sample.numerator, sample.denominator)
    nearest = (sample + Q(1, 2)) // 1
    check((nearest, upward) == (-427822186, -427822185)
          and nearest < sample < upward, "upward and nearest differ")


def kitaev_check(_inputs, check):
    rounding_check(check)
    scale, limit = 10**36, 400000
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    pi_lo, pi_hi = 16 * a - 4 * d, 16 * b - 4 * c
    check(3 < pi_lo < pi_hi < 4, "positive pi interval")
    lo, _ = forward_series(scale, limit, False)
    hi, tail = forward_series(scale, limit, True)
    check(tail == 3906252072339918168, "upper tail allowance")
    check(0 < lo < hi, "positive integral interval")
    energy_lo, energy_hi = Q(-hi, 4 * pi_lo), Q(-lo, 4 * pi_hi)
    left, right, denominator = INTERVAL
    check(Q(left, denominator) <= energy_lo < energy_hi <= Q(right, denominator),
          "conditional 18-digit enclosure")
    check(energy_lo * denominator // 1 == left and -((-energy_hi * denominator) // 1) == right,
          "outward grid endpoints")
    return {"conditional_energy": list(INTERVAL)}


SECTIONS = {"witnesses": witness_check, "patch": patch_check,
            "magnets": magnets_check, "kitaev": kitaev_check}


def verify(inputs, sections=tuple(SECTIONS), parallel=False):
    checks = Checks()
    results = {}
    for name in sections:
        method = SECTIONS[name]
        results[name] = method(inputs, checks, parallel) if name == "patch" else method(inputs, checks)
    return results, checks.count


def verify_document(raw, sections=tuple(SECTIONS), parallel=False, compare=True):
    data = decode(raw)
    result, count = verify(data["inputs"], sections, parallel)
    if compare:
        published = data["results"]
        if set(published) != set(SECTIONS) or any(
                encode(result[name]) != encode(published[name]) for name in sections):
            raise CertificateRefusal("published mathematical result")
    return data, result, count


def bundle_dir():
    path = Path(__file__).absolute()
    node = Path(path.anchor)
    for part in path.parts[1:]:
        node = node.joinpath(part)
        if stat.S_ISLNK(os.lstat(node).st_mode):
            raise CertificateRefusal("symlinked program path")
    return path.parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    try:
        root = bundle_dir()
        path = root.joinpath("CERTIFICATES.json")
        data, result, count = verify_document(path.read_bytes(), parallel=True, compare=not args.write)
        if args.write:
            if not stat.S_ISREG(os.lstat(path).st_mode):
                raise CertificateRefusal("certificate target is not a regular file")
            data["results"] = result
            path.write_bytes(encode(data))
    except (MathematicalRejection, CertificateRefusal) as error:
        parser.exit(1, f"{type(error).__name__}: {error}\n")
    print(json.dumps({"checks": count, "results": result}, sort_keys=True))


if __name__ == "__main__":
    main()
