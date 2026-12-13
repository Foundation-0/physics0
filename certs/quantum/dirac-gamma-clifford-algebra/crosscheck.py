"""Independent Clifford certificates using signed permutations of bit strings."""

import json
from itertools import combinations, product
from math import gcd, lcm
from pathlib import Path
from typing import NamedTuple


UNITS = ((1, 0), (0, 1), (-1, 0), (0, -1))


class Word(NamedTuple):
    """i^k X^x Z^z. Each mask selects the bits on which its operator acts."""

    x: int
    z: int
    k: int = 0

    def rotate(self, turns):
        return Word(self.x, self.z, (self.k + turns) % 4)

    def __matmul__(self, other):
        swaps = (self.z & other.x).bit_count()
        return Word(self.x ^ other.x, self.z ^ other.z,
                    (self.k + other.k + 2 * swaps) % 4)

    def adjoint(self):
        return Word(self.x, self.z, (2 * (self.x & self.z).bit_count() - self.k) % 4)

    def trace4(self):
        # A nonzero x has no fixed point. A nonzero z balances the signs.
        return [0, 0] if self.x or self.z else [4 * c for c in UNITS[self.k]]

    def matrix4(self):
        matrix = [[[0, 0] for _ in range(4)] for _ in range(4)]
        for col in range(4):
            phase = self.k + 2 * (self.z & col).bit_count()
            matrix[col ^ self.x][col] = list(UNITS[phase % 4])
        return matrix


ONE = Word(0, 0)


def pauli(symbols, phase=0):
    """Encode a tensor product from high bit to low bit, using Y = iXZ."""
    x = z = 0
    for letter in symbols:
        x = 2 * x + (letter in "XY")
        z = 2 * z + (letter in "YZ")
    return Word(x, z, (phase + symbols.count("Y")) % 4)


FRAMES = {
    "dirac": (pauli("ZI"), pauli("YX", 1), pauli("YY", 1), pauli("YZ", 1)),
    "weyl": (pauli("XI"), pauli("YX", 3), pauli("YY", 3), pauli("YZ", 3)),
    "majorana": (pauli("XY"), pauli("IZ", 1), pauli("YY", 3), pauli("IX", 3)),
}
PAIRS = tuple(combinations(range(4), 2))


class Residual(ValueError):
    """A certificate failed at the given identity."""


def equal(label, actual, expected):
    if actual != expected:
        raise Residual(label, actual, expected)


def vanishes(label, *terms):
    # The distinct X^x Z^z form a basis. Split each coefficient into real and
    # imaginary components, absorbing the sign of i^k into the coefficient.
    components = {}
    for factor, (x, z, k) in terms:
        key = (x, z, k % 2)
        components[key] = components.get(key, 0) + (-factor if k >= 2 else factor)
    if any(components.values()):
        raise Residual(label, components)


def eta(i, j):
    return 0 if i != j else (1 if i == 0 else -1)


def multiply(words):
    result = ONE
    for w in words:
        result = result @ w
    return result


def signature(g):
    for i, j in product(range(len(g)), repeat=2):
        vanishes("Clifford", (1, g[i] @ g[j]), (1, g[j] @ g[i]), (-2 * eta(i, j), ONE))


def contractions(g):
    # Multilinearity reduces every input to a tuple of coordinate vectors.
    for size in range(4):
        for indices in product(range(4), repeat=size):
            words = [g[i] for i in indices]
            w = multiply(words)
            terms = [(eta(i, i), v @ w @ v) for i, v in enumerate(g)]
            if size == 0:
                rhs = (-4, ONE)
            elif size == 2:
                rhs = (-4 * eta(*indices), ONE)
            else:
                rhs = (2, multiply(reversed(words)))
            vanishes(("contraction", indices), *terms, rhs)


def lorentz(g):
    # T^ab = -2i S^ab is gamma^a gamma^b for distinct indices, zero otherwise.
    def twice_t(a, b, coefficient):
        return (0 if a == b else 2 * coefficient, g[a] @ g[b])

    for (a, b), (c, d) in product(PAIRS, repeat=2):
        u, v = g[a] @ g[b], g[c] @ g[d]
        vanishes(("Lorentz", a, b, c, d), (1, u @ v), (-1, v @ u),
                 twice_t(a, d, -eta(b, c)), twice_t(b, d, eta(a, c)),
                 twice_t(a, c, eta(b, d)), twice_t(b, c, -eta(a, d)))


def trace_table(g, five, rows):
    for size in (1, 2, 3):
        for indices in product(range(4), repeat=size):
            w = multiply(g[i] for i in indices)
            expected = 4 * eta(*indices) if size == 2 else 0
            equal(("trace", indices), w.trace4(), [expected, 0])
            equal(("trace5", indices), (five @ w).trace4(), [0, 0])
    for row, indices in zip(rows, product(range(4), repeat=4), strict=True):
        w = multiply(g[i] for i in indices)
        equal("indices", row["indices"], list(indices))
        equal(("trace", indices), w.trace4(), row["trace"])
        equal(("trace5", indices), (five @ w).trace4(), row["trace5"])


def frame(g, row, traces):
    equal("matrix entries", [w.matrix4() for w in g], row["gamma"])
    signature(g)
    five = multiply(g).rotate(1)
    equal("chirality square", five @ five, ONE)
    equal("chirality trace", five.trace4(), [0, 0])
    for w in g:
        equal("adjoint", w.adjoint(), g[0] @ w @ g[0])
        equal("chirality", w @ five, (five @ w).rotate(2))
    sigma = [(g[a] @ g[b]).rotate(1) for a, b in PAIRS]
    basis = [ONE, *g, *sigma, *(five @ w for w in g), five]
    equal("basis labels", {(w.x, w.z) for w in basis}, set(product(range(4), repeat=2)))
    for i, j in product(range(16), repeat=2):
        equal(("dual pairing", i, j), (basis[i] @ basis[j].adjoint()).trace4(),
              [4 * (i == j), 0])
    trace_table(g, five, traces)
    contractions(g)
    lorentz(g)


def expand(left, right):
    return [(a * b, u @ v) for a, u in left for b, v in right]


def momentum(g, row):
    """Clear denominators before expanding products of linear combinations."""
    p, mass, norm = row["p"], row["mass"], row["p2"]
    fields = [*p, norm] if mass is None else [*p, norm, mass]
    for num, den in fields:
        if type(num) is not int or type(den) is not int or den <= 0 or gcd(num, den) != 1:
            raise Residual("invalid rational", num, den)
    scale = lcm(*(d for _, d in fields))
    slash = [(eta(i, i) * a * (scale // b), w)
             for i, ((a, b), w) in enumerate(zip(p, g, strict=True))]
    square = norm[0] * (scale ** 2 // norm[1])
    vanishes("dispersion", *expand(slash, slash), (-square, ONE))
    if mass is None:
        return
    m = mass[0] * (scale // mass[1])
    equal("positive mass", m > 0, True)
    # N_± = 2m Lambda_±. Both cross products also give the Dirac equations.
    plus = [(m, ONE), *slash]
    minus = [(m, ONE), *((-a, w) for a, w in slash)]
    vanishes("completeness", *plus, *minus, (-2 * m, ONE))
    for u, v in ((plus, minus), (minus, plus)):
        vanishes("idempotence", *expand(u, u), *((-2 * m * a, w) for a, w in u))
        vanishes("orthogonality", *expand(u, v))


def odd_spacetime(n):
    """In d = 2n + 1, moving a vector generator through the volume takes 2n
    swaps with the other generators. Thus the volume is central and invertible.
    On a complex irreducible module it is scalar. An operator anticommuting
    with each generator must anticommute with this odd product, hence is zero.
    """
    g = [Word(0, (1 << n) - 1)]
    for j in range(n):
        bit = 1 << j
        g.extend([Word(bit, bit - 1, 1), Word(bit, 2 * bit - 1, 2)])
    signature(g)
    omega = multiply(g)
    equal("scalar volume", omega, ONE.rotate(-n))
    for v in g:
        equal("centrality", omega @ v, v @ omega)
    # Products span all operators on n bits, proving irreducibility.
    blades = {ONE}
    for v in g:
        blades |= {w @ v for w in blades}
    equal("full algebra", len({(w.x, w.z) for w in blades}), 4 ** n)
    # Conjugation acts diagonally on the words, so examining them suffices.
    candidates = [w for w in blades if all(v @ w == (w @ v).rotate(2) for v in g)]
    equal("odd chirality", candidates, [])


def reject(label, function, *args):
    try:
        function(*args)
    except Residual as error:
        if error.args[0] == label:
            return
        raise
    raise RuntimeError("missed corruption", label)


def mutations(traces, momenta):
    g = FRAMES["dirac"]
    reject("Clifford", signature, (g[0].rotate(1), *g[1:]))
    reject("Clifford", signature, (*g[:3], g[2]))
    five = multiply(g).rotate(1)
    reject(("trace5", (0, 1, 2, 3)), trace_table, g, five.rotate(2), traces)
    damaged = [dict(traces[0], trace=[3, 0]), *traces[1:]]
    reject(("trace", (0, 0, 0, 0)), trace_table, g, five, damaged)
    reject("dispersion", momentum, g, dict(momenta[0], p2=[1, 1]))
    rest = next(row for row in momenta if row["mass"] == [1, 1])
    reject("idempotence", momentum, g, dict(rest, mass=[2, 1]))


def read_rows(name):
    path = Path(__file__).resolve().parent / "data" / name
    return [json.loads(line) for line in path.read_text(encoding="ascii").splitlines()]


def main():
    frames, traces = read_rows("frames.jsonl"), read_rows("traces.jsonl")
    momenta = read_rows("momenta.jsonl")
    equal("sample size", len(momenta), 80)
    equal("on-shell count", sum(p["mass"] is not None for p in momenta), 32)
    for (name, g), row in zip(FRAMES.items(), frames, strict=True):
        equal("frame label", row["basis"], name)
        frame(g, row, traces)
        for sample in momenta:
            momentum(g, sample)
    for n in (1, 2):
        odd_spacetime(n)
    mutations(traces, momenta)
    print("Pauli words PASS  frames=3  traces=3x256x2  contractions=3x85  "
          "Lorentz=3x36  momenta=3x80  on_shell=3x32  odd_spacetime=3,5  mutations=6/6")


if __name__ == "__main__":
    main()
