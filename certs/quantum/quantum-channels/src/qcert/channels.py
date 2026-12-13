"""Channel fixtures, independent action formulas and basis-complete certificates."""

from fractions import Fraction as F

if __name__ == "__main__":
    from pathlib import Path
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from qcert.exact import (
    I, ONE, Q, add, adj, density, eigenvalue, eye, ldl, matrix, mul,
    obstruction, outer, pure, require, sandwich, scale, square, tabulate, trace,
    trace_b, transpose, unit,
)

X = matrix([[0, 1], [1, 0]])
Y = matrix([[0, -I], [I, 0]])
Z = matrix([[1, 0], [0, -1]])
S = matrix([[1, 0], [0, I]])


def examples():
    """Kraus lists with exact amplitudes. Complex phases avoid radicals."""
    return {
        "depolarizing": (scale(Q(1, 1) / 2, eye(2)),) + tuple(
            scale(F(1, 2), unit(2, i, j)) for i in range(2) for j in range(2)),
        "dephasing": (unit(2, 0, 0), unit(2, 1, 1)),
        "bit-flip": (scale(F(4, 5), eye(2)), scale(F(3, 5), X)),
        "phase-flip": (scale(F(3, 5), eye(2)), scale(F(4, 5), Z)),
        "amplitude-damping": (matrix([[1, 0], [0, F(4, 5)]]),
                              scale(F(3, 5), unit(2, 0, 1))),
        "werner-holevo": tuple(
            scale(Q(1, 1) / 2, add(unit(3, i, j), scale(-1, unit(3, j, i))))
            for i, j in ((0, 1), (0, 2), (1, 2))),
        "pauli": tuple(scale(F(w, 11), u)
                       for w, u in zip((1, 2, 4, 10), (eye(2), X, Y, Z), strict=True)),
        "phase-gate": (S,),
    }


def formula(name, a):
    """Independent specification on arbitrary inputs, including non-Hermitian ones."""
    if name == "werner-holevo":
        return scale(F(1, 2), add(scale(trace(a), eye(3)), scale(-1, transpose(a))))
    (x, y), (z, w) = a
    if name == "depolarizing":
        return add(scale(F(1, 2), a), scale((x + w) / 4, eye(2)))
    if name == "dephasing":
        return matrix([[x, 0], [0, w]])
    if name == "bit-flip":
        return scale(F(1, 25), matrix([[16*x + 9*w, 16*y + 9*z],
                                       [16*z + 9*y, 16*w + 9*x]]))
    if name == "phase-flip":
        return matrix([[x, -7*y / 25], [-7*z / 25, w]])
    if name == "amplitude-damping":
        return matrix([[x + 9*w / 25, 4*y / 5], [4*z / 5, 16*w / 25]])
    if name == "pauli":
        return scale(F(1, 121), matrix([[101*x + 20*w, -99*y - 12*z],
                                        [-99*z - 12*y, 101*w + 20*x]]))
    if name == "phase-gate":
        return matrix([[x, -I*y], [I*z, w]])
    raise ValueError("unknown channel")


def operators(ks):
    """Coerce exact entries and check the common square shape."""
    ks = tuple(matrix(k) for k in ks)
    require(bool(ks), "empty Kraus list")
    for k in ks:
        square(k, len(ks[0]))
    return ks


def apply(ks, a):
    return add(*(sandwich(k, a) for k in ks))


def completeness(ks):
    return add(*(mul(adj(k), k) for k in ks))


def choi(n, action):
    """Unnormalized input-first Choi matrix."""
    blocks = [[action(unit(n, i, j)) for j in range(n)] for i in range(n)]
    for row in blocks:
        for block in row:
            square(block, n)
    return tabulate(n*n, n*n, lambda r, c: blocks[r // n][c // n][r % n][c % n])


def certify(ks, name=None):
    """Certify a square channel. Optionally enforce a specific action."""
    ks = operators(ks)
    n, count = len(ks[0]), len(ks)
    tp = completeness(ks)
    require(tp == eye(n), "Kraus set violates trace preservation")
    v = tabulate(n*count, n, lambda r, j: ks[r % count][r // count][j])
    require(mul(adj(v), v) == eye(n), "dilation is not isometric")

    def checked_action(a):
        b = apply(ks, a)
        require(trace_b(sandwich(v, a), n, count) == b, "dilation mismatch")
        if name is not None:
            require(formula(name, a) == b, "wrong named channel")
        return b

    j = choi(n, checked_action)
    gram = add(*(outer(tuple(z for col in transpose(k) for z in col)) for k in ks))
    require(j == gram, "Kraus Gram mismatch")
    require(trace_b(j, n, n) == eye(n), "Choi partial trace")
    unital = apply(ks, eye(n)) == eye(n)
    if name is not None:
        require(unital == (name != "amplitude-damping"), "wrong unitality")
    return {"kraus": ks, "tp": tp, "choi": j, "factor": ldl(j),
            "isometry": v, "basis_checks": n*n, "unital": unital}


def transpose_obstruction():
    probes = (pure((1, 0)), pure((1, 1)), pure((1, I)), pure((3, Q(2, -1))),
              scale(F(1, 2), eye(2)), matrix([[F(2, 3), I/4], [-I/4, F(1, 3)]]))
    for rho in probes:
        density(rho)
        density(transpose(rho))
    j = choi(2, transpose)
    swap = matrix([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]])
    require(j == swap and trace_b(j, 2, 2) == eye(2), "expected SWAP")
    vector = (0, 1, -1, 0)
    expectation = eigenvalue(j, vector, -1)
    require(expectation == -2, "transpose obstruction")
    return {"inputs": probes, "choi": j, "eigenvector": vector, "eigenvalue": -1,
            "quadratic_form": expectation, "obstruction": obstruction(j)}


def non_tp():
    ks = examples()["amplitude-damping"][:1]
    total = completeness(ks)
    require(total != eye(2) and total[1][1] == Q(F(16, 25)), "lost trace")
    j = choi(2, lambda a: apply(ks, a))
    require(trace_b(j, 2, 2) == total, "wrong trace deficit")
    return {"kraus": ks, "sum": total, "choi": j, "factor": ldl(j),
            "lost_on_one": (ONE - total[1][1]).real()}
