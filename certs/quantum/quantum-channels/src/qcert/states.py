"""Entanglement certificates and algebraic obstructions."""

from fractions import Fraction as F

if __name__ == "__main__":
    from pathlib import Path
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from qcert.exact import (
    I, ONE, Q, add, adj, density, eigenvalue, eye, ldl, matrix, mul,
    obstruction, pt, pure, rational, require, scale, tabulate, trace, transpose,
)
from qcert.range_proof import prove_range


def werner_state(p):
    p = rational(p)
    require(F(-1, 3) <= p <= 1, "unphysical Werner parameter")
    return add(scale(p, pure((0, 1, -1, 0))), scale((1-p)/4, eye(4)))


def product_mixture(sign):
    """Uniform mixture over three spin axes and both orientations."""
    axes = (((1, 0), (0, 1)), ((1, 1), (1, -1)), ((1, I), (1, -I)))
    products = []
    for axis in axes:
        for i in (0, 1):
            x, y = axis[i], axis[1-i if sign > 0 else i]
            products.append(pure(tuple(a*b for a in x for b in y)))
    return scale(F(1, 6), add(*products))


def werner(p):
    p = rational(p)
    rho = werner_state(p)
    t = pt(rho, 2, 2)
    require(pt(t, 2, 2) == rho, "partial transpose involution")
    lam = (1-3*p)/4
    spectrum = ((1+p)/4,) * 3 + (lam,)
    vectors = ((1, 0, 0, -1), (0, 1, 0, 0), (0, 0, 1, 0), (1, 0, 0, 1))
    for v, w in zip(vectors, spectrum, strict=True):
        eigenvalue(t, v, w)
    gram = mul(matrix(vectors), adj(matrix(vectors)))
    require(gram == tabulate(4, 4, lambda i, j: (2, 1, 1, 2)[i] if i == j else 0),
            "incomplete eigenbasis")

    # W = Q^{T_B}. On product states its expectation is a squared overlap.
    projector = pure(vectors[-1])
    witness = pt(projector, 2, 2)
    expectation = trace(mul(witness, rho)).real()
    require(expectation == lam, "decomposable witness identity")
    proof = {"p": p, "rho": rho, "factor": density(rho), "pt": t,
             "spectrum": spectrum, "vectors": vectors, "witness": witness,
             "witness_source": ldl(projector), "expectation": expectation}
    if p <= F(1, 3):
        weight = (1 + 3*p)/2
        mixture = add(scale(weight, product_mixture(1)),
                      scale(1-weight, product_mixture(-1)))
        require(0 <= weight <= 1 and mixture == rho, "separable decomposition")
        proof.update(ppt=True, pt_factor=ldl(t), mixture_weight=weight)
    else:
        failure = obstruction(t)
        require(expectation < 0 and failure["pivot"] <= 0, "missing obstruction")
        proof.update(ppt=False, obstruction=failure)
    return proof


def horodecki():
    raw = [[0]*9 for _ in range(9)]
    for i, value in enumerate((3, 3, 3, 3, 3, 3, 4, 3, 4)):
        raw[i][i] = value
    for i, j, value in ((0, 4, 3), (0, 8, 3), (4, 8, 3), (6, 8, 2)):
        raw[i][j] = raw[j][i] = value
    rho = scale(F(1, 29), matrix(raw))
    t = pt(rho, 3, 3)
    left, right = density(rho), density(t)
    ranks = tuple(sum(d > 0 for d in f["d"]) for f in (left, right))
    require(ranks == (7, 6), "Horodecki ranks")

    def real(a):
        return tuple(tuple(x.real() for x in row) for row in a)

    return {"a": F(3, 5), "rho": rho, "factor": left, "pt": t,
            "pt_factor": right, "ranks": ranks, "range": prove_range(real(rho), real(t))}


def cloning(x, y):
    """Represent rays by nonzero exact vectors, allowing arbitrary normalization."""
    left, right = transpose(matrix([x])), transpose(matrix([y]))
    overlap = mul(adj(left), right)[0][0]
    norm = trace(mul(adj(left), left)).real() * trace(mul(adj(right), right)).real()
    require(norm > 0, "zero ray")
    s = overlap.norm2() / norm
    require(0 <= s <= 1 and trace(mul(pure(x), pure(y))).real() == s, "overlap")
    xx = pure(tuple(a*b for a in x for b in x))
    yy = pure(tuple(a*b for a in y for b in y))
    copies = trace(mul(xx, yy)).real()
    require(copies == s**2, "tensor overlap")
    result = {"x": x, "y": y, "s": s, "copies": copies,
              "residual": s - copies, "obstructed": 0 < s < 1}
    if trace(mul(adj(left), left)) == trace(mul(adj(right), right)) == ONE:
        result["amplitude_residual"] = overlap - overlap*overlap
    return result


def fake_density():
    a = matrix([[F(1, 2), Q(0, 1)], [0, F(1, 2)]])
    require(trace(a) == ONE and a != adj(a), "expected non-Hermitian input")
    try:
        density(a)
    except ValueError as exc:
        require(str(exc) == "matrix is not Hermitian", "wrong rejection")
        return {"input": a, "rejected": "non-Hermitian"}
    raise ValueError("accepted non-Hermitian input")
