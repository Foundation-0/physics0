"""Exact CHSH operator identities, qubit realisations and obstructions."""

from copy import deepcopy
from fractions import Fraction as F
from itertools import combinations, product


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


# Each word is a product of reflections a,b (Alice), c,d (Bob).
# Only opposite parties commute. A pair [p,q] denotes p + q sqrt(2).
def reduce_word(word):
    result = []
    for party in ("ab", "cd"):
        for letter in word:
            if letter in party:
                if result and result[-1] == letter:
                    result.pop()
                else:
                    result.append(letter)
    return "".join(result) or "I"


def radical_product(x, y):
    a, b = x
    c, d = y
    return a*c + 2*b*d, a*d + b*c


def squares(*polynomials):
    """Normal form of the sum of P* P. The adjoint reverses the word."""
    terms = {}
    for polynomial in polynomials:
        for left, right in product(polynomial, repeat=2):
            key = reduce_word(left[::-1] + right)
            p, q = radical_product(polynomial[left], polynomial[right])
            a, b = terms.get(key, [0, 0])
            terms[key] = [a+p, b+q]
    return {k: v for k, v in terms.items() if any(v)}


def operator():
    def linear(sign):
        return squares({"a": (0, 1), "c": (-sign, 0), "d": (-sign, 0)},
                       {"b": (0, 1), "c": (-sign, 0), "d": (sign, 0)})

    return {
        "square": squares({"ac": (1, 0), "ad": (1, 0), "bc": (1, 0), "bd": (-1, 0)}),
        "quadratic_gap": squares({"": (1, 0), "abcd": (1, 0)},
                                 {"": (1, 0), "abdc": (-1, 0)}),
        "upper": linear(1), "lower": linear(-1),
    }


def verify_operator(data):
    # Independently expand [a,b][c,d] and 2 sqrt(2) (2 sqrt(2) I ± S).
    comm = {"abcd": 1, "abdc": -1, "bacd": -1, "badc": 1}
    for name, sign in (("square", -1), ("quadratic_gap", 1)):
        expected = {"I": [4, 0], **{k: [sign*x, 0] for k, x in comm.items()}}
        require(data[name] == expected, "commutator identity")
    for name, k in (("upper", -2), ("lower", 2)):
        require(data[name] == {"I": [8, 0], "ac": [0, k], "ad": [0, k],
                               "bc": [0, k], "bd": [0, -k]}, "linear sum of squares")


# For each pair the cross block is [[x,y],[y,-x]]. The two same-party
# off-diagonal moments vanish. List principal minors by order, then lexically.
def record(x, y):
    gram = [[1, 0, x, y], [0, 1, y, -x], [x, y, 1, 0], [y, -x, 0, 1]]
    det3 = 1 - x*x - y*y
    minors = ([1]*4 + [1, 1-x*x, 1-y*y, 1-y*y, 1-x*x, 1] +
              [det3]*4 + [det3**2])
    return {
        "gram": [list(map(str, row)) for row in gram],
        "minors": list(map(str, minors)),
        "probabilities": [[str(F(1+a*b*e, 4)) for a, b in product((-1, 1), repeat=2)]
                          for e in (x, y, y, -x)],
        "S": str(2*(x+y)),
    }


PAIRS = 8


def generate():
    witnesses = []
    u, v = 2, 1
    for _ in range(PAIRS):
        d = u*u + v*v
        c, s = F(u*u - v*v, d), F(2*u*v, d)
        for r in (F(1), 1 - F(1, d*d)):
            witnesses.append(dict(record(r*c, r*s), u=u, v=v, visibility=str(r)))
        u, v = 2*u + v, u
    return {
        "operator": operator(),
        "witnesses": witnesses,
        "pr": dict(record(1, 1), eigenvalue=[1, -1],
                   eigenvector=[[0, 1], [0, 0], [-1, 0], [-1, 0]],
                   minor_sum_coefficients=[-2, 0, -2]),
        "werner": {"entanglement_boundary": "1/3", "chsh_boundary_squared": "1/2",
                   "axis_mixture": ["1/3"]*3, "transpose_eigenvalue": ["1/4", "-3/4"]},
    }


def determinant(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    return sum((-1)**j * a * determinant([r[:j] + r[j+1:] for r in matrix[1:]])
               for j, a in enumerate(matrix[0]) if a)


def minor(gram, indices):
    return determinant([[gram[i][j] for j in indices] for i in indices])


def verify_record(row):
    table = [list(map(F, p)) for p in row["probabilities"]]
    gram = [list(map(F, g)) for g in row["gram"]]
    require(len(table) == len(gram) == 4 and all(len(r) == 4 for r in table + gram),
            "four settings and four outcomes")
    for i in range(4):
        require(gram[i][i] == 1 and gram[i] == [r[i] for r in gram], "unit Gram")
    require(gram[0][1] == gram[2][3] == 0, "orthogonal settings")
    for (i, j), p in zip(product(range(2), (2, 3)), table):
        require(min(p) >= 0 and sum(p) == 1, "probability simplex")
        require(p[0]+p[1] == p[0]+p[2] == F(1, 2), "uniform non-signalling marginals")
        require(p[0]-p[1]-p[2]+p[3] == gram[i][j], "correlation from probabilities")
    score = gram[0][2] + gram[0][3] + gram[1][2] - gram[1][3]
    require(score == F(row["S"]), "CHSH score")
    minors = [minor(gram, ij) for k in range(1, 5) for ij in combinations(range(4), k)]
    require(minors == list(map(F, row["minors"])), "principal minors")
    return gram, score, minors


def tensor(a, b):
    return [[x*y for x in ar for y in br] for ar in a for br in b]


def multiply(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def combine(s, a, t, b):
    return [[s*x + t*y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def trace_product(a, b):
    return sum(a[i][j]*b[j][i] for i, j in product(range(4), repeat=2))


I = [[1, 0], [0, 1]]
X = [[0, 1], [1, 0]]
Z = [[1, 0], [0, -1]]
J = [[0, -1], [1, 0]]  # Y = i J
I4 = tensor(I, I)


def werner(r):
    # The singlet has amplitudes (0,1,-1,0) divided by sqrt(2).
    ket = [[0], [1], [-1], [0]]
    return combine(F(1-r, 4), I4, F(r, 2), multiply(ket, [[0, 1, -1, 0]]))


def verify_witnesses(rows):
    require(len(rows) == PAIRS*2, "Pell sequence length")
    u, v = 2, 1
    for index, row in enumerate(rows):
        require((row["u"], row["v"]) == (u, v), "Pell recurrence")
        d = u*u + v*v
        c, s = F(u*u-v*v, d), F(2*u*v, d)
        r = F(row["visibility"])
        require(r == 1 - F(index % 2, d*d), "visibility")
        # (2u+v)^2 - 2(2u+v)u - u^2 = -(u^2 - 2uv - v^2).
        # Thus |c-s| = 1/d for all pairs, while d grows without bound.
        require(c*c + s*s == 1 and abs(c-s)*d == 1, "unit circle approaching diagonal")
        gram, score, minors = verify_record(row)
        require(score > 2 and score**2 == r*r*(8 - F(4, d*d)), "strict violation")
        require(0 < (8 - score**2)*d*d <= 20, "convergence bound")
        leading = [minors[i] for i in (0, 4, 10, 14)]
        require(leading == [1, 1, 1-r*r, (1-r*r)**2], "leading minors")
        require(min(minors) >= 0 and (min(minors) > 0) == (r < 1), "Gram positivity")

        # Trace against explicit two-qubit operators. Zero means and these
        # moments determine all four Born probabilities for each setting pair.
        a0, a1, b0, b1 = Z, X, combine(-c, Z, -s, X), combine(-s, Z, c, X)
        ops = [tensor(a0, I), tensor(a1, I), tensor(I, b0), tensor(I, b1)]
        rho = werner(r)
        for i, op in enumerate(ops):
            require(multiply(op, op) == I4 and op == list(map(list, zip(*op))),
                    "Hermitian reflection")
            left = multiply(rho, op)
            require(sum(left[k][k] for k in range(4)) == 0, "zero mean")
            for j, other in enumerate(ops):
                require(trace_product(left, other) == gram[i][j], "two-qubit moment")
        if index % 2:
            u, v = 2*u + v, u


def verify_pr(row):
    gram, score, minors = verify_record(row)
    require(score == 4 and score**2 > 8 and min(minors) == -1, "PR obstruction")
    lam, vec = row["eigenvalue"], row["eigenvector"]
    require(lam == [1, -1] and len(vec) == 4 and any(any(x) for x in vec),
            "negative eigenvalue 1 - sqrt(2)")
    for g, w in zip(gram, vec):
        component = tuple(sum(a*b for a, b in zip(g, col)) for col in zip(*vec))
        require(component == radical_product(lam, w), "PR eigenvector")

    # A real PSD completion would also exist for any complex PSD completion
    # by taking the real part. Each minor below contains t at most twice.
    # Three samples identify the polynomial sum for every t. Neither minor
    # involves the other free same-party moment.
    coeffs = row["minor_sum_coefficients"]
    require(coeffs == [-2, 0, -2], "strictly negative sum")
    for t in (-1, 0, 1):
        gram[0][1] = gram[1][0] = t
        total = minor(gram, (0, 1, 2)) + minor(gram, (0, 1, 3))
        require(total == sum(c*t**i for i, c in enumerate(coeffs)), "all PR completions")


def verify_werner(row):
    boundary = F(row["entanglement_boundary"])
    weights = list(map(F, row["axis_mixture"]))
    require(len(weights) == 3 and min(weights) >= 0 and sum(weights) == 1, "axis mixture")
    mixture = [[0]*4 for _ in range(4)]
    # For each traceless Hermitian reflection P, (I⊗I - P⊗P)/4 is the
    # equiprobable mixture of its two anti-aligned eigenprojector products.
    for w, (p, sign) in zip(weights, ((X, 1), (J, -1), (Z, 1))):
        require(p[0][0]+p[1][1] == 0 and p[0][1] == sign*p[1][0], "Pauli axis")
        require(multiply(p, p) == [[sign, 0], [0, sign]], "Pauli square")
        pair = combine(F(1, 4), I4, F(-sign, 4), tensor(p, p))
        mixture = combine(1, mixture, w, pair)
    require(mixture == werner(boundary), "separable boundary mixture")

    # Partial transpose preserves positivity of each product state. The
    # eigenvector (1,0,0,1) works at both endpoints, hence on the whole line.
    a, b = map(F, row["transpose_eigenvalue"])
    for r in (0, 1):
        rho = werner(r)
        pt = [[rho[2*(i//2)+j%2][2*(j//2)+i%2] for j in range(4)] for i in range(4)]
        require([p[0]+p[3] for p in pt] == [a+b*r, 0, 0, a+b*r], "partial transpose")
    require(0 < boundary < 1 and b < 0 and a+b*boundary == 0, "entanglement threshold")

    # Nonconstant binary projective qubit observables are traceless. White
    # noise contributes zero, so the sharp squared ceiling scales as 8 r².
    # A constant observable makes the local commutator vanish instead.
    # Exhibit equality by scaling Bob's observables and S by sqrt(2).
    b0, b1 = combine(-1, Z, -1, X), combine(-1, Z, 1, X)
    for bob in (b0, b1):
        require(multiply(bob, bob) == [[2, 0], [0, 2]], "scaled reflection")
    scaled = combine(1, tensor(Z, combine(1, b0, 1, b1)),
                     1, tensor(X, combine(1, b0, -1, b1)))
    amplitude = trace_product(werner(1), scaled)
    require(trace_product(werner(0), scaled) == 0 and amplitude == 4, "saturation")
    require(amplitude**2 * F(row["chsh_boundary_squared"]) == 2 * 2**2, "CHSH threshold")


def verify(data):
    verify_operator(data["operator"])
    verify_pr(data["pr"])
    verify_werner(data["werner"])
    verify_witnesses(data["witnesses"])


def mutations(data):
    cases = [
        ("commutator sign", ("operator", "square", "abcd", 0), 1),
        ("quadratic gap", ("operator", "quadratic_gap", "I", 0), 8),
        ("upper SOS", ("operator", "upper", "ac", 1), 2),
        ("lower SOS", ("operator", "lower", "bd", 1), 2),
        ("Pell parameter", ("witnesses", 2, "v"), 1),
        ("visibility", ("witnesses", 1, "visibility"), "1"),
        ("Born probabilities", ("witnesses", 0, "probabilities", 0), ["1/4"]*4),
        ("strict minor", ("witnesses", 1, "minors", 14), "0"),
        ("singular minor", ("witnesses", 0, "minors", 10), "1"),
        ("Gram entry", ("witnesses", 1, "gram", 0, 1), "1"),
        ("CHSH value", ("witnesses", 0, "S"), "4"),
        ("PR marginal", ("pr", "probabilities", 0), ["1", "0", "0", "0"]),
        ("PR eigenvector", ("pr", "eigenvector", 0, 1), -1),
        ("PR polynomial", ("pr", "minor_sum_coefficients", 2), 2),
        ("separable decomposition", ("werner", "axis_mixture"), ["1/2", "1/2", "0"]),
        ("partial transpose", ("werner", "transpose_eigenvalue", 1), "-1/4"),
        ("entanglement threshold", ("werner", "entanglement_boundary"), "1/2"),
        ("Werner CHSH threshold", ("werner", "chsh_boundary_squared"), "1/3"),
    ]
    for name, path, replacement in cases:
        copy = deepcopy(data)
        target = copy
        for key in path[:-1]:
            target = target[key]
        target[path[-1]] = replacement
        yield name, copy
