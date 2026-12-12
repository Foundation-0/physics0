"""Exact Pauli generators and a constructive Clebsch–Gordan basis, in units of ℏ."""

from fractions import Fraction as Q
from itertools import product
from math import comb, factorial


class Matrix(dict):
    """Sparse (row, column) → (real, imaginary) with finite support over Q(i)."""

    def __init__(self, entries=()):
        super().__init__((key, z) for key, z in entries if z != (0, 0))

    def adjoint(self):
        return Matrix(((j, i), (a, -b)) for (i, j), (a, b) in self.items())

    def scale(self, real, imag=0):
        return Matrix((key, (real*a - imag*b, real*b + imag*a))
                      for key, (a, b) in self.items())

    def __add__(self, other):
        result = dict(self)
        for key, (a, b) in other.items():
            u, v = result.get(key, (0, 0))
            result[key] = u + a, v + b
        return Matrix(result.items())

    def __sub__(self, other):
        return self + other.scale(-1)

    def __matmul__(self, other):
        rows = {}
        for (k, j), (u, v) in other.items():
            rows.setdefault(k, []).append((j, u, v))
        result = {}
        for (i, k), (a, b) in self.items():
            for j, u, v in rows.get(k, ()):
                x, y = result.get((i, j), (0, 0))
                result[i, j] = x + a*u - b*v, y + a*v + b*u
        return Matrix(result.items())


def diagonal(values):
    return Matrix(((k, k), (v, 0)) for k, v in enumerate(values))


def generators(p, q, factor):
    """Spin (d−1)/2 on x^s y^(d−1−s), acting on one tensor factor."""
    d, stride = ((p, q), (q, 1))[factor]
    up, down, twice_z = Matrix(), Matrix(), []
    for i, j in product(range(p), range(q)):
        col, s = i*q + j, (i, j)[factor]
        if s < d - 1:
            up[col + stride, col] = d - 1 - s, 0
        if s:
            down[col - stride, col] = s, 0
        twice_z.append(2*s - d + 1)
    return ((up + down).scale(Q(1, 2)),
            (up - down).scale(0, Q(-1, 2)),
            diagonal(twice_z).scale(Q(1, 2)))


def metric(p, q):
    # The squared norm of x^s y^t is s! t!, so raising and lowering are adjoints.
    return diagonal(factorial(i)*factorial(p-1-i)*factorial(j)*factorial(q-1-j)
                    for i, j in product(range(p), range(q)))


def require(condition, label):
    if not condition:
        raise ValueError(label)


def bracket(a, b):
    return a @ b - b @ a


def dot(a, b):
    return sum((x @ y for x, y in zip(a, b)), Matrix())


def check_brackets(left, right, orbital, hidden):
    # Antisymmetry gives reversed pairs. Test all nine mixed pairs in each basis.
    for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        for triple in (left, right, orbital):
            require(bracket(triple[a], triple[b]) == triple[c].scale(0, 1),
                    "angular commutator")
        require(bracket(hidden[a], hidden[b]) == orbital[c].scale(0, 1),
                "hidden commutator")
    for i, j in product(range(3), repeat=2):
        require(not bracket(left[i], right[j]), "mixed commutator")
        sign = (0, 1, -1)[(j-i) % 3]
        require(bracket(orbital[i], hidden[j]) == hidden[(-i-j) % 3].scale(0, sign),
                "orbital action")


def check_casimirs(p, q, left, right, orbital, hidden, unit):
    a, b = dot(left, left), dot(right, right)
    for d, actual in ((p, a), (q, b)):
        spin = Q(d-1, 2)
        require(actual == unit.scale(spin*(spin+1)), "spin Casimir")
    require(dot(orbital, hidden) == dot(hidden, orbital) == a - b,
            "orthogonality identity")
    require((a == b) == (p == q), "Pauli constraint")
    first = dot(orbital, orbital) + dot(hidden, hidden)
    require(first == (a + b).scale(2), "quadratic Casimir")
    return first


def check_energy(n, shifted, unit):
    # Cross-multiply the dimensional Pauli equation at two exact scales.
    for mass, coupling, hbar in ((1, 1, 1), (Q(3, 2), Q(7, 3), Q(2, 5))):
        rydberg = Q(mass * coupling**2, 2 * hbar**2)
        energy = -rydberg / (n*n)
        require(shifted.scale(-2*hbar**2*energy) == unit.scale(mass*coupling**2),
                "energy shift")


def coupled_basis(n, lower):
    """Columns from (x₁y₂−y₁x₂)^(n−1−ℓ) (x₁x₂)^ℓ and its descendants."""
    basis = Matrix()
    col = 0
    for ell in range(n):
        r = n-1-ell
        v = Matrix((((n-1-s)*n + ell+s, 0), ((-1)**s * comb(r, s), 0))
                   for s in range(r+1))
        for _ in range(2*ell+1):
            for (row, _), value in v.items():
                basis[row, col] = value
            col += 1
            v = lower @ v
    return basis


def check_basis(n, orbital, gram, basis):
    """Check full rank and both intertwiners, including every block boundary."""
    labels = [(ell, m) for ell in range(n) for m in range(ell, -ell-1, -1)]
    d = len(labels)
    require(d == n*n and 2*d == (2, 8, 18, 32, 50, 72)[n-1], "shell capacity")
    norms = basis.adjoint() @ gram @ basis
    lengths = (norms.get((k, k), (0, 0)) for k in range(d))
    require(len(norms) == d and all(a > 0 and b == 0 for a, b in lengths),
            "basis rank and orthogonality")
    up, down = Matrix(), Matrix()
    for k, (ell, m) in enumerate(labels):
        if m < ell:
            up[k-1, k] = (ell-m)*(ell+m+1), 0
        if m > -ell:
            down[k+1, k] = 1, 0
    x, y, z = orbital
    require((x + y.scale(0, 1)) @ basis == basis @ up, "raising action")
    require((x - y.scale(0, 1)) @ basis == basis @ down, "lowering action")
    require(z @ basis == basis @ diagonal(m for _, m in labels), "weight")
    require(dot(orbital, orbital) @ basis == basis @ diagonal(ell*(ell+1) for ell, _ in labels),
            "orbital Casimir")
    return d


def reject(label, function, *args):
    try:
        function(*args)
    except ValueError as exc:
        if str(exc) == label:
            return
        raise
    raise ValueError(f"escaped mutation in {label}")


def verify():
    counts = dict(equal_spins=0, unequal_spins=0, brackets=0, multiplets=0,
                  eigenvectors=0, mutations=0)
    # Ordered unequal dimensions exercise both signs of the Pauli constraint.
    for p, q in product(range(1, 7), repeat=2):
        unit = diagonal([1] * (p*q))
        left, right = generators(p, q, 0), generators(p, q, 1)
        orbital = tuple(a+b for a, b in zip(left, right))
        hidden = tuple(a-b for a, b in zip(left, right))
        gram = metric(p, q)
        for j in left + right:
            require(j.adjoint() @ gram == gram @ j, "weighted adjoint")
        for a, b, orb, k in zip(left, right, orbital, hidden):
            require(orb+k == a.scale(2) and orb-k == b.scale(2), "inverse Pauli map")
        check_brackets(left, right, orbital, hidden)
        counts["brackets"] += 30
        first = check_casimirs(p, q, left, right, orbital, hidden, unit)
        if p != q:
            counts["unequal_spins"] += 1
            continue
        n = p
        require(first == unit.scale(n*n-1), "principal Casimir")
        check_energy(n, first + unit, unit)
        basis = coupled_basis(n, orbital[0] - orbital[1].scale(0, 1))
        counts["eigenvectors"] += check_basis(n, orbital, gram, basis)
        counts["multiplets"] += n
        counts["equal_spins"] += 1
        if n > 1:
            defect = Matrix([((0, 1), (0, Q(1, 2)))])
            bad = (left[0], left[1] + defect, left[2])
            reject("angular commutator", check_brackets, bad, right, orbital, hidden)
            reject("mixed commutator", check_brackets, left, left, orbital, hidden)
            reject("orthogonality identity", check_casimirs,
                   p, q, left, right, orbital, orbital, unit)
            reject("energy shift", check_energy, n, first, unit)
            reject("basis rank and orthogonality", check_basis,
                   n, orbital, gram, Matrix((key, z) for key, z in basis.items() if key[1]))
            reject("raising action", check_basis, n, orbital, gram,
                   basis @ diagonal([1, -1] + [1] * (n*n-2)))
            counts["mutations"] += 6
    return counts


if __name__ == "__main__":
    print(verify())
