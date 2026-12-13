"""Two deliberately unsafe binary64 decisions, isolated from certification."""

from fractions import Fraction as F
from math import sqrt

if __name__ == "__main__":
    from pathlib import Path
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from qcert.exact import (
    add, eigenvalue, eye, matrix, mul, obstruction, pt, require, scale,
    trace_b, transpose, unit,
)
from qcert.states import werner_state

NEAR = F(1, 3) + F(1, 10**11)
EPS = F(1, 10**14)


def _unsafe(a, b, t):
    # Analytic binary64 eigensolver for [[a,b],[b,a]], with a loose cutoff.
    low = float(a) - abs(float(b))
    require(-1e-10 <= low < 0, "unexpected binary64 estimate")

    # Unshifted Cholesky of this same form in a poorly conditioned basis.
    # Round each entry of the exact congruence to nearest binary64 just once.
    block = matrix([[a, b], [b, a]])
    basis = matrix([[1, 1], [0, t]])
    change = mul(mul(transpose(basis), block), basis)
    pivot = obstruction(change)["pivot"]
    require(t != 0 and pivot == t*t*(a - b*b/a) < 0, "bad congruence")
    l00 = sqrt(float(change[0][0].real()))
    l10 = float(change[1][0].real()) / l00
    residual = float(change[1][1].real()) - l10*l10
    require(residual > 0 and sqrt(residual) > 0, "expected false positive")
    return {"binary64_min_hex": low.hex(), "tolerance": "1e-10", "t": t,
            "exact_changed_pivot": pivot, "binary64_changed_pivot_hex": residual.hex()}


def drift(kind):
    if kind == "ppt":
        rho = werner_state(NEAR)
        a = pt(rho, 2, 2)
        smallest, vector = -F(3, 4*10**11), (1, 0, 0, 1)
    elif kind == "choi":
        # Only the |00><11| coherence and its adjoint change, preserving TP.
        a = add(scale(F(1, 2), eye(4)),
                scale(F(1, 2)+EPS, add(unit(4, 0, 3), unit(4, 3, 0))))
        require(trace_b(a, 2, 2) == eye(2), "trace preservation")
        smallest, vector = -EPS, (1, 0, 0, -1)
    else:
        raise ValueError("unknown drift demonstration")
    failure = obstruction(a)
    require(failure["pivot"] < 0, "expected negative pivot")
    eigenvalue(a, vector, smallest)
    require(a[0][0] == a[3][3] and a[1][1].real() > 0 and a[2][2].real() > 0
            and all(not a[i][j] for i in (1, 2) for j in range(4) if i != j),
            "expected isolated block")
    return {"matrix": a, "minimum": smallest, "obstruction": failure,
            "demo": _unsafe(a[0][0].real(), a[0][3].real(), F(1, 2**18))}
