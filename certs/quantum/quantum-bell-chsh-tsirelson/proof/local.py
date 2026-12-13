"""Local vertices, constructive Fine certificate and three-party parity."""

from copy import deepcopy
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import prod


SIGNS = (-1, 1)
SETTINGS = tuple(product(range(2), repeat=2))
OUTCOMES = tuple(product(SIGNS, repeat=2))
VERTICES = tuple(product(SIGNS, repeat=4))
FACETS = tuple(s for s in VERTICES if prod(s) == -1)
CHSH = (1, 1, 1, -1)
CONTEXTS = ("XYY", "YXY", "YYX", "XXX")


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _dot(u, v):
    return sum(a * b for a, b in zip(u, v, strict=True))


def _deterministic(z):
    return [[int((z[x], z[y + 2]) == outcome) for outcome in OUTCOMES]
            for x, y in SETTINGS]


def _correlations(table):
    return [p - q - r + s for p, q, r, s in table]


def _check_table(table):
    _require(len(table) == 4 and all(len(row) == 4 for row in table), "table shape")
    for row in table:
        _require(all(type(p) in (int, Fraction) and p >= 0 for p in row)
                 and sum(row) == 1, "probability")
    for k in range(2):
        _require(sum(table[2*k][2:]) == sum(table[2*k+1][2:]), "Alice marginal")
        _require(sum(table[k][1::2]) == sum(table[k+2][1::2]), "Bob marginal")


def _slices(table, y):
    """For B_y = b return its mass and both P(A_x = +, B_y = b)."""
    return [(table[y][b] + table[y][2+b], table[y][2+b], table[y+2][2+b])
            for b in range(2)]


def _bounds(table):
    """Expand the two sums of maxima and minima into affine forms."""
    lower, upper = [], []
    for y in range(2):
        (m, a, c), (n, b, d) = _slices(table, y)
        for i, j in SETTINGS:
            lower.append(i * (a + c - m) + j * (b + d - n))
            upper.append((a, c)[i] + (b, d)[j])
    return lower, upper


def certify(table):
    """Return a 16-atom joint distribution or a separating CHSH inequality.

    Rows are ordered by 00, 01, 10, 11 and columns by --, -+, +-, ++.
    A joint is in lexicographic order of (A0, A1, B0, B1) with - before +.
    """
    _check_table(table)
    lower, upper = _bounds(table)
    t = max(lower)  # common P(A0 = +, A1 = +)
    if t > min(upper):
        for signs in FACETS:
            value = _dot(signs, _correlations(table))
            if value > 2:
                return {"facet": list(signs), "value": str(value)}
        raise ValueError("unexplained empty intersection")

    triples = []
    for y in range(2):
        slices = _slices(table, y)
        # Split t across b = -, +. Fill the first slice as far as possible
        # while reserving the lower bound of the second.
        _, a, c = slices[0]
        n, b, d = slices[1]
        u = min(a, c, t - max(0, b + d - n))
        triples.append([[mass - p - q + r, q - r, p - r, r]
                        for (mass, p, q), r in zip(slices, (u, t-u), strict=True)])

    # Couple B0 and B1 conditionally independently over each (A0, A1).
    joint = []
    for k in range(4):
        mass = sum(row[k] for row in triples[0])
        for i, j in SETTINGS:
            weight = Fraction(triples[0][i][k] * triples[1][j][k], mass) if mass else 0
            joint.append(str(weight))
    return {"joint": joint}


def _identities():
    """Find a positivity or CHSH witness for each upper minus lower form."""
    tables = [_deterministic(z) for z in VERTICES]
    flat = [sum(table, []) for table in tables]
    lookup = {tuple(row[i] + row[j] for row in flat): [i, j]
              for i, j in combinations_with_replacement(range(16), 2)}
    for signs in FACETS:
        signature = tuple(Fraction(2 - _dot(signs, _correlations(table)), 4)
                          for table in tables)
        lookup[signature] = list(signs)
    gaps = [[hi - lo for lo in lower for hi in upper]
            for lower, upper in map(_bounds, tables)]
    return [lookup[column] for column in zip(*gaps, strict=True)]


def _examples():
    tables = [_deterministic(z) for z in VERTICES]
    yield from tables
    yield [[Fraction(1, 4)] * 4 for _ in SETTINGS]
    weights = list(range(1, 17))
    yield [[Fraction(_dot(column, weights), sum(weights))
            for column in zip(*rows, strict=True)]
           for rows in zip(*tables, strict=True)]
    for strength in (Fraction(1, 2), Fraction(1)):
        for signs in FACETS:
            yield [[(1 + a*b*s*strength) / 4 for a, b in OUTCOMES] for s in signs]


def generate():
    vertices = []
    for z in VERTICES:
        e = [z[x] * z[2+y] for x, y in SETTINGS]
        vertices.append([*z, *e, _dot(CHSH, e)])
    examples = [{"table": [list(map(str, row)) for row in table], **certify(table)}
                for table in _examples()]

    classical = []
    for x, y, z, a, b, c in product(SIGNS, repeat=6):
        scores = [x*b*c, a*y*c, a*b*z, x*y*z]
        classical.append([x, y, z, a, b, c, *scores, scores[-1] - sum(scores[:3])])
    # Factor out the common 1/sqrt(2). Each pair of Y operators
    # contributes i^2 on 000 and (-i)^2 on 111.
    state = [1, 0, 0, 0, 0, 0, 0, 1]
    values = [(-1)**(word.count("Y") // 2) for word in CONTEXTS]
    return {
        "vertices": vertices, "fine": _identities(), "examples": examples,
        "ghz": {"classical": classical, "state": state, "eigenvalues": values,
                "images": [[s*x for x in state] for s in values],
                "mermin": values[-1] - sum(values[:3])},
    }


def _rank(rows):
    """Fraction-free row elimination on small integer matrices."""
    pivots = {}
    for row in rows:
        for j in range(len(row)):
            if row[j] == 0:
                continue
            if j not in pivots:
                pivots[j] = row
                break
            pivot = pivots[j]
            row = [pivot[j]*a - row[j]*b for a, b in zip(row, pivot, strict=True)]
    return len(pivots)


def _verify_polytope(vertices, identities):
    for z, row in zip(VERTICES, vertices, strict=True):
        e = _correlations(_deterministic(z))
        a, b, c, d = z
        _require(row == [*z, *e, a*(c+d) + b*(c-d)], "vertex")
    _require(sorted(row[-1] for row in vertices) == [-2]*8 + [2]*8, "CHSH distribution")

    # On a normalised non-signalling table the four means and four
    # correlators determine every cell by 4p = 1 + a<A> + b<B> + ab<E>.
    # Rank nine thus makes evaluation on these vertices faithful for all
    # affine identities, including those evaluated on non-local tables.
    basis = [[1, *row[:-1]] for row in vertices]
    _require(_rank(basis) == 9, "affine span")
    cells = [sum(_deterministic(z), []) for z in VERTICES]
    for k in range(16):
        _require(_rank([r for r, p in zip(basis, cells, strict=True) if p[k] == 0]) == 8,
                 "positivity facet")
    for signs in FACETS:
        scores = [_dot(signs, r[-4:]) for r in basis]
        _require(max(scores) == 2 and _rank([r for r, s in zip(basis, scores, strict=True)
                                            if s == 2]) == 8, "CHSH facet")

    _require(len(identities) == 64 and
             sorted(tuple(w) for w in identities if len(w) == 4) == list(FACETS),
             "Fine coverage")
    for z, p, r in zip(VERTICES, cells, basis, strict=True):
        a, c, b0, b1 = [(s+1)//2 for s in z]
        lower, upper = [], []
        for q in (b0, b1):
            h = a + c - 1
            lower.extend([0, q*h, (1-q)*h, h])
            upper.extend([a, (1-q)*a+q*c, (1-q)*c+q*a, c])
        _require((lower, upper) == _bounds(_deterministic(z)), "Fréchet expansion")
        for k, witness in enumerate(identities):
            gap = upper[k % 8] - lower[k // 8]
            if len(witness) == 2:
                i, j = witness
                _require(0 <= i <= j < 16 and gap == p[i]+p[j], "cell sum")
            else:
                _require(len(witness) == 4 and 4*gap == 2-_dot(witness, r[-4:]),
                         "facet slack")


def _rational(text):
    value = Fraction(text)
    _require(str(value) == text, "rational encoding")
    return value


def _verify_witness(table, witness):
    # Compute the largest oriented CHSH score independently of the
    # interval construction, then check the supplied dual or primal proof.
    e = [2*(row[0] + row[3]) - 1 for row in table]
    total = sum(e)
    score = max(abs(total - 2*x) for x in e)
    if score > 2:
        _require(set(witness) == {"facet", "value"}, "separating witness")
        s = tuple(witness["facet"])
        _require(s in FACETS and _dot(s, e) == _rational(witness["value"]) > 2,
                 "facet violation")
        return False

    _require(set(witness) == {"joint"}, "local witness")
    w = list(map(_rational, witness["joint"]))
    _require(len(w) == 16 and min(w) >= 0 and sum(w) == 1, "convex weights")
    for row, (x, y) in zip(table, SETTINGS, strict=True):
        for p, (a, b) in zip(row, OUTCOMES, strict=True):
            mass = sum(t for z, t in zip(VERTICES, w, strict=True)
                       if z[x] == a and z[y+2] == b)
            _require(mass == p, "joint marginal")
    return True


def _verify_examples(examples):
    local = 0
    for cert, expected in zip(examples, _examples(), strict=True):
        table = [list(map(_rational, row)) for row in cert["table"]]
        _check_table(table)
        _require(table == expected, "example")
        local += _verify_witness(table, {k: v for k, v in cert.items() if k != "table"})
    _require(local == 26 and len(examples) == 34, "Fine examples")


def check_grid():
    """Enumerate all non-signalling tables whose cells are multiples of 1/4."""
    local = separated = 0
    for marginals in product(range(5), repeat=4):
        rows = []
        for x, y in SETTINGS:
            a, b = marginals[x], marginals[2+y]
            # Once the marginal counts are fixed, the ++ count fixes each row.
            rows.append([[Fraction(k, 4) for k in (4-a-b+t, b-t, a-t, t)]
                         for t in range(max(0, a+b-4), min(a, b)+1)])
        for table in product(*rows):
            if _verify_witness(table, certify(table)):
                local += 1
            else:
                separated += 1
    _require((local, separated) == (2809, 296), "quarter grid")
    return local, separated


def _pauli(word, state):
    """Apply the tensor product using integer real and imaginary parts."""
    result = [[0, 0] for _ in range(8)]
    for source, amplitude in enumerate(state):
        real, imag = amplitude, 0
        for bit, op in enumerate(reversed(word)):
            if op == "Y":
                sign = 1 - 2*((source >> bit) & 1)
                real, imag = -sign*imag, sign*real
        result[source ^ 7] = [real, imag]  # both X and Y flip the bit
    return result


def _verify_ghz(ghz):
    scores = []
    for assignment, row in zip(product(SIGNS, repeat=6), ghz["classical"], strict=True):
        values = [prod(assignment[i + (3 if op == "Y" else 0)]
                       for i, op in enumerate(word)) for word in CONTEXTS]
        _require(prod(values) == prod(assignment)**2 == 1, "classical parity")
        m = _dot((-1, -1, -1, 1), values)
        _require(row == [*assignment, *values, m], "Mermin assignment")
        scores.append(m)
    _require(sorted(scores) == [-2]*32 + [2]*32, "Mermin distribution")
    state, eigen = ghz["state"], ghz["eigenvalues"]
    _require(state == [1] + [0]*6 + [1] and _dot(state, state) == 2, "GHZ state")
    for word, value, image in zip(CONTEXTS, eigen, ghz["images"], strict=True):
        _require(_pauli(word, state) == [[x, 0] for x in image]
                 and image == [value*x for x in state], "Pauli eigenvector")
    _require(eigen == [-1, -1, -1, 1] and prod(eigen) == -1, "quantum parity")
    _require(_dot((-1, -1, -1, 1), eigen) == ghz["mermin"] == 4, "quantum Mermin")


def verify(data):
    _verify_polytope(data["vertices"], data["fine"])
    _verify_examples(data["examples"])
    _verify_ghz(data["ghz"])


def mutations(data):
    for label, path, value in (
        ("CHSH sign", ("vertices", 0, -1), -2),
        ("missing affine gap", ("fine", 0), [0, 0]),
        ("forged facet slack", ("fine", data["fine"].index(list(CHSH))), list(FACETS[0])),
        ("broken mixture", ("examples", 16, "joint", 0), "-1"),
        ("signalling", ("examples", 16, "table", 0), ["1/2", "1/2", "0", "0"]),
        ("wrong PR orientation", ("examples", -1, "facet"), list(FACETS[0])),
        ("classical parity", ("ghz", "classical", 0, 6), 1),
        ("spurious basis amplitude", ("ghz", "images", 1, 3), 1),
        ("Pauli sign", ("ghz", "eigenvalues", 0), 1),
        ("quantum score", ("ghz", "mermin"), 2),
    ):
        bad = deepcopy(data)
        node = bad
        for key in path[:-1]:
            node = node[key]
        node[path[-1]] = value
        yield label, bad
