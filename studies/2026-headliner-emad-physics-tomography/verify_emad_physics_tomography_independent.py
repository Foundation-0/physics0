#!/usr/bin/env python3
"""Independent rational checks. The default run needs only this file.

Use --lean PATH to check the exact reviewed source as well. There is no
compiler invocation and no repository access in either mode.
"""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import re
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unit(n, i):
    return tuple(int(i == j) for j in range(n))


def move(x, direction, amount):
    return tuple(a + b * amount for a, b in zip(x, direction, strict=True))


def inner(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def det(rows):
    """Expansion by minors, including the determinant of the empty matrix."""
    if not rows:
        return 1
    return sum((-1)**j * a * det(tuple(r[:j] + r[j+1:] for r in rows[1:]))
               for j, a in enumerate(rows[0]) if a)


def normal(rows, n):
    return tuple((-1)**(n-1+j) * det(tuple(r[:j] + r[j+1:] for r in rows)) for j in range(n))


def null_witness(rows):
    """Extend a maximal independent set of rows using coordinate vectors."""
    n = len(rows)
    chosen = ()
    for row in (*rows, *(unit(n, i) for i in range(n))):
        test = chosen + (row,)
        if any(det(tuple(tuple(r[j] for j in cols) for r in test))
               for cols in combinations(range(n), len(test))):
            chosen = test
        if len(chosen) == n - 1:
            break
    result = normal(chosen, n)
    require(any(result) and all(inner(r, result) == 0 for r in rows), 'null certificate')
    return result


def profile(matrix, c, x):
    shifted = tuple(t + c for t in x)

    def entry(i):
        z = move(shifted, unit(len(x), i), -1)
        return inner(z, tuple(inner(row, z) for row in matrix))

    return tuple(map(entry, range(len(x))))


def classify(matrix):
    """Intersect the score contrasts first. No matrix inverse is needed."""
    n = len(matrix)
    origin = (0,) * n
    centre = Q(1, n)
    volume = det(matrix)
    contrasts = tuple(move(r, matrix[-1], -1) for r in matrix[:-1])
    w = normal(contrasts, n)
    require(all(inner(row, w) == volume for row in matrix), 'cofactor sign')
    border = tuple(r + (1,) for r in matrix) + ((1,) * n + (0,),)
    require(det(border) == -sum(w), 'border determinant')
    if not volume or not sum(w):
        direction = null_witness(matrix) if not volume else w
        for shift in (centre, Q(-2, 5)):
            base = move(origin, unit(n, 0), 1 - n * shift)
            line = {move(base, direction, j) for j in (-1, 0, 1)}
            require(len(line) == 3 and len({profile(matrix, shift, p) for p in line}) == 1,
                    'three distinct points must collide')
        return 'singular' if not volume else 'isotropic'
    # A fixed non-zero displacement in the zero fibre prevents linearity.
    other = move(origin, w, Q(2, sum(w)))
    require(other != origin and profile(matrix, 0, other) == profile(matrix, 0, origin),
            'wrong shift obstruction')
    return 'regular'


def exhaustive():
    # Every ternary symmetric 3 by 3 form is a signed sum of outer
    # products of unit vectors and sums of two distinct unit vectors.
    ids = range(3)
    slots = tuple(combinations_with_replacement(ids, 2))
    census = Counter()
    for values in product((-1, 0, 1), repeat=len(slots)):
        table = dict(zip(slots, values, strict=True))
        a = tuple(tuple(table[min(i, j), max(i, j)] for j in ids) for i in ids)
        census[classify(a)] += 1
    return census


def direct(rows, shift, x, loss):
    """Evaluate each answer row before summing. Independent of the Gram routine."""
    def value(i):
        return sum(p * loss(inner(row, x) + shift * sum(row) - row[i]) for row, p in rows)
    return tuple(map(value, range(len(x))))


def quadratic_checks(rows, expected, scale=1):
    n = len(expected)
    index = range(n)
    zero = (0,) * n
    basis = tuple(unit(n, i) for i in index)
    c = Q(1, n)
    # Interpolate the cost by polarisation on the input rows.
    def cost(x):
        return sum(p * scale * inner(r, x)**2 for r, p in rows)
    gram = tuple(tuple(Q(cost(move(u, v, 1)) - cost(move(u, v, -1)), 4)
                       for u in basis) for v in basis)
    require(gram == expected, 'answer row cost')
    require(classify(gram) == 'regular', 'expected a reflection')
    w = normal(tuple(move(row, gram[-1], -1) for row in gram[:-1]), n)

    def mirror(x):
        return move(x, w, Q(-2 * sum(x), sum(w)))

    # A determining set for all polynomials of degree at most two.
    nodes = (zero, *basis, *(move(u, v, 1) for u, v in combinations_with_replacement(basis, 2)))
    for x in nodes:
        target = profile(gram, c, x)
        require(mirror(mirror(x)) == x and sum(mirror(x)) == -sum(x), 'reflection')
        for y in (x, mirror(x)):
            require(direct(rows, c, y, lambda t: scale * t**2) == target, 'raw row profile')
    # Pairwise soundness and completeness, including singleton fibres.
    points = set(nodes) | set(map(mirror, nodes)) | set(product((-1, 0, 1), repeat=n))
    fibres = {}
    for x in points:
        fibres.setdefault(profile(gram, c, x), set()).add(x)
    for fibre in fibres.values():
        for x in fibre:
            require(fibre == (points & {x, mirror(x)}), 'spurious or missing companion')
    return tuple(Q(t, det(gram)) for t in w)


def scores():
    for n in (3, 4, 5):
        cube = tuple(product((-1, 1), repeat=n))
        mass = Q(1, len(cube))
        for word in cube:
            orbit = {tuple(a*b for a, b in zip(word, mask, strict=True)) for mask in cube}
            require(orbit == set(cube), 'answer reversal transitivity')
        fair = tuple((s, mass) for s in cube)
        require(sum(p for _, p in fair) == 1, 'total mass')
        require(quadratic_checks(fair, tuple(unit(n, j) for j in range(n))) == (1,)*n,
                'uniform companion')
        odd = lambda t: t*t + 7*t**3 - 2*t
        require(odd(1) + odd(-1) == 2 and odd(1) != 1, 'even part only')
        x = tuple(Q(i - 2, i + 1) for i in range(n))
        require(direct(fair, Q(1, n), x, odd) == direct(fair, Q(1, n), x, lambda t: t*t),
                'odd term survived pairing')
    signs = tuple(product((-1, 1), repeat=3))
    tilted = tuple((s, Q(2 + s[0]*s[1], 16)) for s in signs)
    require(sum(p for _, p in tilted) == 1 and min(p for _, p in tilted) > 0, 'tilt mass')
    require(dict(tilted)[(1,1,1)] != dict(tilted)[(-1,1,1)], 'tilt must break a reversal')
    a = ((1, Q(1,2), 0), (Q(1,2), 1, 0), (0,0,1))
    v = quadratic_checks(tilted, a)
    require(v == (Q(2,3), Q(2,3), 1) and sum(v) == Q(7,3), 'tilt direction')
    pure = tuple((s, Q(1,8)) for s in signs)
    require(quadratic_checks(pure, ((2,0,0), (0,2,0), (0,0,2)), 2) == (Q(1,2),)*3,
            'loss rescaling')
    require(2 * (1**2 + (-1)**2) == 4, 'unit broken')
    # Non-binary row alphabet, including non-diagonal correlations.
    ternary = (((-1,0,1), 1), ((1,1,0), 2), ((0,0,1), 3))
    quadratic_checks(ternary, ((3,2,-1), (2,2,0), (-1,0,4)))
    require(classify(((1,0,0),(0,1,0),(0,0,Q(-1,2)))) == 'isotropic', 'exceptional sum')
    require(classify(((1,1,0),(1,1,0),(0,0,1))) == 'singular', 'dependent columns')


def trace_matrix():
    """Three-dimensional Weyl symmetries leave six bivector entries."""
    edges = tuple(combinations(range(3), 2))
    slots = tuple(combinations_with_replacement(edges, 2))

    def tensor(a, b, c, d, slot):
        if a == b or c == d:
            return 0
        pair = tuple(sorted((tuple(sorted((a,b))), tuple(sorted((c,d))))))
        sign = 1 if (a < b) == (c < d) else -1
        return sign * int(pair == slot)

    return tuple(tuple(sum(weight * tensor(i,b,i,d,slot) for i, weight in enumerate((-1,1,1)))
                       for slot in slots) for b,d in combinations_with_replacement(range(3), 2))


def vacua():
    # Only the singleton case is reconstructed from the field equations here.
    # Other rows are finite incidence representatives of the proved set types.
    determinant = det(trace_matrix())
    require(abs(determinant) == 2, 'three-dimensional trace kernel')
    # (dimension index, field count, response truth tables). Repetition checks
    # that uniqueness counts sets rather than witnesses.
    for d, size, responses in ((0,2,()), (1,1,(0,1)), (2,2,(1,1)), (3,3,(1,3)), (3,3,())):
        full = (1 << size) - 1
        counts = []
        for empty, universe in product((False, True), repeat=2):
            keep = {v for v in range(full + 1) if (v != 0 or empty) and (v != full or universe)}
            count = len(keep.intersection(responses))
            require((count == 1) == (d == 2 or (d == 1 and empty != universe)), 'Q filter')
            counts.append(count)
        if d == 1:
            require(counts == [0,1,1,2], 'singleton endpoint counts')
        require(all(k == 1 for k in counts) == (d == 2), 'uniform stability')
    return determinant


def readout():
    # Flat frame. The intrinsic slot stays -H^2. Only a fresh external
    # cosmological term is allowed to vary in this counter-interpretation.
    metric = (-1, 1, 1, 1)
    indices = range(4)
    def residual(h, term):
        scalar = sum(metric[i] * (3*h*h * metric[i]) for i in indices)
        return tuple(tuple((3*h*h - Q(scalar,2) + term) * metric[i] * int(i == j)
                           for j in indices) for i in indices)
    zero = ((0,)*4,)*4
    for h in (0, 1, -1, Q(2,3)):
        require(residual(h, 3*h*h) == zero, 'native Ricci trace')
    require(residual(0, 1)[0][0] == -1 and residual(0, 1) != zero, 'free external readout')


def occupation():
    # Five-mode energy is written in doubled units. Subtracting its
    # entries from their mean and multiplying by five gives hypercharge.
    levels = (5,5,5,3,3)
    hyper = tuple(Q(sum(levels)-5*e, 2) for e in levels)
    require(hyper == (-2,-2,-2,3,3), 'hypercharge normalisation')
    charge = (-1,-1,-1,3,0)
    even = [v for v in product((0,1), repeat=5) if sum(v) % 2 == 0]
    moving = [v for v in product((0,1), repeat=3) if (2*sum(v)-3) % 3 == 2]
    require(len(moving) == 3 and len(moving)*len(even) == 48, 'occupation packets')
    y = tuple(inner(x, hyper) for x in even)
    q = tuple(inner(x, charge) for x in even)
    t = tuple(2*a-b for a,b in zip(q, y, strict=True))
    require((inner(t,t), inner(y,y), inner(q,q), inner(t,y)) == (72,120,48,0), 'relative trace')
    require(Q(inner(t,t), 4*inner(q,q)) == Q(3,8), 'trace ratio')


def observation():
    states = tuple(product((0, 1), repeat=4))
    for step, sizes, impurities in (
        (lambda t: t, (2,2,2,2), (0,0,0)),
        (lambda t: t[1:3] + t[:1] + t[3:], (2,4,8,8), (Q(1,2),Q(1,2),0)),
    ):
        require(set(map(step, states)) == set(states), 'stationarity')
        windows = {x: (x[0],) for x in states}
        for length, expected in enumerate(impurities, 1):
            require(len(set(windows.values())) == sizes[length-1], 'window cardinality')
            # Conditional expectation on the full state space. Compare every
            # pair of label indicators, checking the complete defect form.
            labels = sorted(set(windows.values()))
            groups = {i: [x for x in states if windows[x] == i] for i in labels}
            columns = {}
            residuals = {}
            for j in labels:
                target = {x: int(windows[step(x)] == j) for x in states}
                prediction = {i: Q(sum(target[x] for x in g), len(g)) for i, g in groups.items()}
                columns[j] = tuple(prediction[windows[x]] for x in states)
                residuals[j] = tuple(target[x] - prediction[windows[x]] for x in states)
            for i, j in product(labels, repeat=2):
                require(inner(columns[i], residuals[j]) == 0, 'conditional orthogonality')
                observed = inner(columns[i], columns[j]) + inner(residuals[i], residuals[j])
                require(observed == int(i == j) * len(groups[i]), 'guarded recovery identity')
            impurity = Q(sum(inner(r, r) for r in residuals.values()), len(states))
            require(impurity == expected, 'window impurity')
            splits = any(len({windows[step(x)] for x in g}) > 1 for g in groups.values())
            require(splits == bool(impurity), 'successor guard')
            windows = {x: (x[0],) + windows[step(x)] for x in states}
        require(len(set(windows.values())) == sizes[-1], 'last window')
    euclidean = tuple(unit(3, j) for j in range(3))
    def q(x):
        return profile(euclidean, Q(1,3), x)
    require(q((1,1,1)) == q((-1,-1,-1)) and q((-1,1,1)) != q((1,-1,-1)),
            'norm-preserving sign change fails to descend')


def source_check(data):
    text = data.decode('utf-8')
    forbidden = r'(?i)\b(?:sorry|admit|axiom|unsafe|partial|opaque|extern|implemented_by|native_decide|sorryAx|run_tac|run_cmd|set_option|elab|macro|syntax|initialize|nonrec|ofReduceBool|ofReduceNat)\b'
    require(not re.search(forbidden, text) and not re.search(r'^\s*#', text, re.M),
            'excluded source construct')
    require(sha256(data).hexdigest() == 'ad7046d2c4797d84107ffd4ae75a2ae2f5a82fca0a8764d010f3553592911845', 'source differs from reviewed bytes')


def source_mode(path):
    data = path.read_bytes()
    source_check(data)
    for mutant in (data + b'\naxiom fake : False\n', data + b'\n', data[:-10]):
        try:
            source_check(mutant)
        except ValueError:
            continue
        raise ValueError('altered source accepted')
    print('PASS  reviewed Lean source digest, static exclusions and three mutations')


def main():
    scores()
    census = exhaustive()
    require(census == {'regular':492, 'singular':213, 'isotropic':24}, 'ternary census')
    determinant = vacua()
    readout()
    occupation()
    observation()
    print('PASS  XOR transitivity, quadratic profiles, odd freedom, weight and unit drops')
    print('PASS  symmetric ternary forms', *[f'{key}={census[key]}' for key in sorted(census)])
    print(f'PASS  Weyl trace determinant={determinant}, endpoint counts=0,1,1,2, universal stability')
    print('PASS  48 occupation words, orthogonal charges, trace ratio=3/8')
    print('PASS  Ricci trace and changed external readout, flat residual=-1')


if __name__ == '__main__':
    try:
        if len(sys.argv) == 3 and sys.argv[1] == '--lean':
            source_mode(Path(sys.argv[2]))
        elif len(sys.argv) != 1:
            raise ValueError('usage: verifier [--lean PATH]')
        main()
        print('PASS  four-bit horizons 1 and 3, guarded recovery, mask obstruction')
    except (OSError, ValueError) as err:
        print('FAIL', err)
        sys.exit(1)
