#!/usr/bin/env python3
"""Exact rational certificates for equilibrium, reconstruction, and observer inversion.

All arithmetic uses int and Fraction. No floats, no asserts.
Emits a deterministic JSON certificate to stdout.
"""

import argparse
import json
import os
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path
import stat
import sys


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def checked_path(path):
    current = Path("/")
    raw = Path(path)
    for part in (raw if raw.is_absolute() else Path.cwd().joinpath(raw)).parts[1:]:
        current = current.joinpath(part)
        mode = os.lstat(current).st_mode
        if stat.S_ISLNK(mode):
            raise ValueError("path.symlink")
        if part == "..":
            current = current.parent.parent
    return current


def checked_root(path):
    checked_path(sys.argv[0])
    root = checked_path(path)
    if not root.is_dir():
        raise ValueError("path.root")
    for name in ("TMPDIR", "TEMP", "TMP"):
        if value := os.environ.get(name):
            raw = Path(os.path.abspath(value))
            if raw.is_relative_to(root):
                raise ValueError("path.temp_inside")
            try:
                actual = checked_path(value)
            except FileNotFoundError:
                continue
            if actual.is_relative_to(root):
                raise ValueError("path.temp_inside")
    return root


# ---------- Part I: reversible dynamics ----------

def histories(t, p):
    """Yield the list of length-k observation words for k = 1, 2, ..., len(t)."""
    w = [()] * len(t)
    for _ in t:
        w = [(p[i],) + w[j] for i, j in enumerate(t)]
        yield w


def audit(t, p):
    """Audit one (permutation, partition) pair. Returns (P, Delta, counts, k_star)."""
    n, m = len(t), max(p) + 1
    size = Counter(p)
    c = Counter(zip(p, (p[j] for j in t)))
    P = [[F(c[i, j], size[i]) for j in range(m)] for i in range(m)]
    # Theorem 2: stationarity mu*P = mu
    for j in range(m):
        require(sum(size[i] * P[i][j] for i in range(m)) == size[j], "stationarity")
    # Equal fibers imply double stochasticity
    if len(set(size.values())) == 1:
        require(all(sum(col) == 1 for col in zip(*P)), "double_stochastic")
    # Theorem 1: collision defect and its equivalence with determinism
    D = 1 - sum(size[i] * a * a for i, row in enumerate(P) for a in row) / n
    deterministic = all(
        len({p[t[i]] for i in range(n) if p[i] == b}) == 1 for b in range(m)
    )
    require((D == 0) == deterministic, "collision_defect_equivalence")
    # Theorem 3: finite stabilization
    counts = [len(set(w)) for w in histories(t, p)]
    h = counts.index(counts[-1]) + 1
    require(h <= n - m + 1, "prediction_depth_bound")
    require(counts[:h] == sorted(set(counts)), "strict_refinement")
    require(counts[h - 1:] == [counts[-1]] * (n - h + 1), "stabilization")
    require((h == 1) == (D == 0), "depth_one_iff_deterministic")
    # Theorem 4: reconstruction threshold
    k = h if counts[-1] == n else None
    if k is not None:
        require(m ** k >= n, "information_lower_bound")
    return P, D, counts, k


def census(n):
    """Exhaustive census over all permutations and proper canonical partitions."""
    X = tuple(range(n))
    perms = list(permutations(X))
    totals = [0, 0, 0]
    for p in product(X, repeat=n):
        if max(p) == n - 1 or any(
            a > 1 + max(p[:i], default=-1) for i, a in enumerate(p)
        ):
            continue
        group = [s for s in perms if s != X and tuple(p[j] for j in s) == p]
        for t in perms:
            P, D, counts, k = audit(t, p)
            # Theorem 5: centralizer symmetry obstruction
            sym = any(all(t[s[i]] == s[t[i]] for i in X) for s in group)
            require(sym == (k is None), "symmetry_obstruction")
            totals[0 if not D else 1 if k else 2] += 1
    return totals


def cycle(n):
    return tuple(range(1, n)) + (0,)


def verify_cycle_construction():
    """Sharp upper-bound construction: k* = N - m + 1 for every admissible N, m."""
    cases = 0
    for n in range(3, 13):
        for m in range(2, n):
            a = n - m + 1
            P, D, counts, k = audit(cycle(n), (0,) * a + tuple(range(1, m)))
            require(k == a, "cycle_sharp_upper")
            cases += 1
    return cases


def balanced(n, m):
    """Sharp lower-bound construction: D_j = min(N, m^j) through first reconstruction."""
    letters = range(m)
    c = {(i,): n // m + int(i < n % m) for i in letters}
    while max(c.values()) > 1:
        h = len(next(iter(c)))
        a = n // m ** (h + 1)
        new = {}
        for w in product(letters, repeat=h - 1):
            cols = sorted(letters, key=lambda j: -c[w + (j,)])
            pos = 0
            for i in letters:
                r = c[(i,) + w] - m * a
                chosen = {cols[(pos + j) % m] for j in range(r)}
                pos += r
                for j in letters:
                    new[(i,) + w + (j,)] = a + int(j in chosen)
        c = new
    words = [w for w in c if c[w]]
    starts = {}
    for i, w in enumerate(words):
        starts.setdefault(w[:-1], []).append(i)
    t = tuple(starts[w[1:]].pop() for w in words)
    p = tuple(w[0] for w in words)
    for j, W in enumerate(histories(t, p), 1):
        require(len(set(W)) == min(n, m ** j), "balanced_depth")
        if m ** j >= n:
            break
    return True


def verify_balanced_construction():
    cases = 0
    for m in range(2, 9):
        for n in range(m + 1, 65):
            balanced(n, m)
            cases += 1
    return cases


def torus(q, b):
    """Algebraic torus witness: T_b = [[1,b],[0,1]] on (Z/qZ)^2, pi(x,y) = x."""
    t = tuple(((x + b * y) % q) * q + y for x, y in product(range(q), repeat=2))
    return t, tuple(i // q for i in range(q * q))


def verify_torus_witnesses():
    results = []
    for q in range(2, 9):
        t, p = torus(q, 1)
        P, D, counts, k = audit(t, p)
        require(D == F(q - 1, q), "torus_delta")
        require(counts == [q] + [q * q] * (q * q - 1), "torus_counts")
        require(k == 2, "torus_kstar")
        # Observing y instead gives Delta = 0, k* = infinity
        P2, D2, counts2, k2 = audit(t, tuple(i % q for i in range(q * q)))
        require(D2 == 0, "torus_y_observe_delta")
        require(k2 is None, "torus_y_observe_kstar")
        results.append({"q": q, "b": 1, "delta": str(D), "D1": q, "D2": q * q, "kstar": 2})
    # q=4, b=2: gcd(2,4)=2 > 1, so k* = infinity
    t, p = torus(4, 2)
    P, D, counts, k = audit(t, p)
    require(D == F(1, 2), "torus_q4b2_delta")
    require(counts == [4] + [8] * 15, "torus_q4b2_counts")
    require(k is None, "torus_q4b2_kstar")
    results.append({"q": 4, "b": 2, "delta": str(D), "D1": 4, "D2": 8, "kstar": None})
    return results


def verify_sl2_counterexample():
    """Minimal detailed-balance counterexample on the SL2 torus (Z/2Z)^2."""
    # T = [[0,1],[1,1]] mod 2, fibers F0={00,11}, F1={10}, F2={01}
    # States: 00->0, 01->1, 10->2, 11->3
    # T: 00->00, 01->11, 11->10, 10->01
    t = (0, 3, 1, 2)
    p = (0, 2, 1, 0)
    P, D, counts, k = audit(t, p)
    expected_P = [[F(1, 2), F(1, 2), 0], [0, 0, 1], [1, 0, 0]]
    require(P == expected_P, "sl2_P")
    require(D == F(1, 4), "sl2_delta")
    # Detailed balance fails: mu_0 * P_01 != mu_1 * P_10
    mu = [F(1, 2), F(1, 4), F(1, 4)]
    require(mu[0] * P[0][1] != mu[1] * P[1][0], "sl2_detailed_balance_fails")
    return {
        "P": [[str(x) for x in row] for row in P],
        "delta": str(D),
        "mu": [str(x) for x in mu],
        "mu0_P01": str(mu[0] * P[0][1]),
        "mu1_P10": str(mu[1] * P[1][0]),
    }


def verify_equal_fiber_counterexample():
    """Six microstates, T = (0 1 2)(3)(4)(5), fibers F_i = {i, i+3}."""
    t = (1, 2, 0, 3, 4, 5)
    p = (0, 1, 2, 0, 1, 2)
    P, D, counts, k = audit(t, p)
    require(D == F(1, 2), "equal_fiber_delta")
    # Doubly stochastic but detailed balance fails
    require(all(sum(col) == 1 for col in zip(*P)), "equal_fiber_doubly_stochastic")
    require(P[0][1] != P[1][0], "equal_fiber_detailed_balance_fails")
    return {
        "P": [[str(x) for x in row] for row in P],
        "delta": str(D),
    }


def verify_minimal_branching_obstruction():
    """Four-state shear with positive branching and permanent reconstruction failure."""
    t = (0, 1, 3, 2)
    p = (0, 0, 0, 1)
    P, D, counts, k = audit(t, p)
    require(D == F(1, 3), "minimal_branching_delta")
    require(counts == [2, 3, 3, 3], "minimal_branching_counts")
    require(k is None, "minimal_branching_kstar")
    return {"delta": str(D), "counts": counts, "kstar": None}


def verify_binary_shift():
    """Reversible binary shift on {0,1}^l with pi(x) = x_0 and pi'(x) = x_0 ^ x_1."""
    results = []
    for l in range(2, 7):
        X = list(product(range(2), repeat=l))
        t = tuple(X.index(x[1:] + x[:1]) for x in X)
        # pi(x) = x_0: k* = l, achieves information-theoretic lower bound
        P, D, counts, k = audit(t, tuple(x[0] for x in X))
        require(k == l, "binary_shift_kstar")
        require(D == F(1, 2), "binary_shift_delta")
        # pi'(x) = x_0 ^ x_1: h = l-1, k* = infinity (complement symmetry)
        P2, D2, counts2, k2 = audit(t, tuple(x[0] ^ x[1] for x in X))
        require(k2 is None, "binary_shift_xor_kstar")
        require(counts2[:l] == [2 ** min(i, l - 1) for i in range(1, l + 1)],
                "binary_shift_xor_counts")
        results.append({
            "ell": l,
            "pi_x0": {"delta": str(D), "kstar": k},
            "pi_xor": {"delta": str(D2), "counts": counts2[:l], "kstar": None},
        })
    return results


# ---------- Part III: observer-medium inversion ----------

def tr(A):
    return [list(row) for row in zip(*A)]


def mul(A, B):
    return [[sum(x * y for x, y in zip(r, c)) for c in tr(B)] for r in A]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def reduce_rows(A):
    """Gauss-Jordan elimination over Q. Returns (reduced_matrix, pivot_columns)."""
    B = [list(map(F, r)) for r in A]
    piv = []
    for j in range(len(B[0])):
        i = len(piv)
        u = next((u for u in range(i, len(B)) if B[u][j]), None)
        if u is None:
            continue
        B[i], B[u] = B[u], B[i]
        B[i] = [a / B[i][j] for a in B[i]]
        for v, row in enumerate(B):
            if v != i:
                B[v] = [a - row[j] * b for a, b in zip(row, B[i])]
        piv.append(j)
    return B, piv


def inv(A):
    n = len(A)
    B, piv = reduce_rows([r + s for r, s in zip(A, eye(n))])
    require(piv[:n] == list(range(n)), "inverse_exists")
    return [r[n:] for r in B]


def obs(O, M, k):
    """Observability matrix A_k = [O; OM; ...; OM^{k-1}]."""
    A = []
    for _ in range(k):
        A.extend(O)
        O = mul(O, M)
    return A


def filt(A, W=None):
    """Exact rational minimum-norm weighted inverse (Moore-Penrose for W=I)."""
    W = eye(len(A)) if W is None else W
    B, piv = reduce_rows(A)
    if not piv:
        return tr(A)
    U = tr(B[:len(piv)])
    C = mul(A, U)
    H = mul(tr(C), W)
    R = mul(U, mul(inv(mul(H, C)), H))
    Q, J = mul(R, A), mul(A, R)
    # Moore-Penrose equations
    require(mul(A, Q) == A, "mp_AQA_eq_A")
    require(mul(Q, R) == R, "mp_QRQ_eq_R")
    require(Q == tr(Q), "mp_RA_symmetric")
    require(mul(W, J) == tr(mul(W, J)), "mp_WAR_symmetric")
    return R


def amp(A):
    """Squared Frobenius amplification = Tr((A^T A)^{-1})."""
    G = inv(mul(tr(A), A))
    R = filt(A)
    require(mul(R, tr(R)) == G, "trace_identity")
    return sum(row[i] for i, row in enumerate(G))


def medium(b):
    return [[1, 0], [0, b]]


def verify_observer_inversion():
    results = {}
    O = [[1, 1]]

    # Rank-deficient witness: M = I_2, O = (1,1), k = 2
    A_def = obs(O, eye(2), 2)
    R_def = filt(A_def)
    require(R_def == [[F(1, 4)] * 2] * 2, "rank_deficient_inverse")
    results["rank_deficient"] = {
        "A": [[str(x) for x in row] for row in A_def],
        "R": [[str(x) for x in row] for row in R_def],
    }

    # Weighted witness: M = diag(1,0), O = (1,1), W = diag(1,2,3)
    A_w = obs(O, medium(0), 3)
    W_w = [[1, 0, 0], [0, 2, 0], [0, 0, 3]]
    R_w = filt(A_w, W_w)
    expected_Rw = [[0, F(2, 5), F(3, 5)], [1, F(-2, 5), F(-3, 5)]]
    require(R_w == expected_Rw, "weighted_inverse")
    require(mul(R_w, A_w) == eye(2), "weighted_inverse_recovers")
    results["weighted"] = {
        "A": [[str(x) for x in row] for row in A_w],
        "W": [[str(x) for x in row] for row in W_w],
        "R": [[str(x) for x in row] for row in R_w],
    }

    # Coordinate-exchange medium: M = [[0,1],[1,0]], O = (1,0)
    exchange = {}
    for k in range(2, 8):
        a = amp(obs([[1, 0]], [[0, 1], [1, 0]], k))
        expected = F(1, k // 2) + F(1, (k + 1) // 2)
        require(a == expected, "coordinate_exchange_amp")
        exchange[str(k)] = str(a)
    results["coordinate_exchange"] = exchange

    # Two-mode spectral model: M_b = diag(1,b), O = (1,1)
    two_mode = {}
    for k in range(2, 8):
        for b in [0, F(1, 2), F(9, 10), F(99, 100)]:
            z = [b ** i for i in range(k)]
            L = sum((z[i] - z[j]) ** 2 for i in range(k) for j in range(i))
            a = amp(obs(O, medium(b), k))
            require(a == F(k + sum(x * x for x in z), L), "two_mode_amp")
            if k == 2:
                require(a == F(3 + b * b, (1 - b) ** 2), "two_mode_k2_law")
                two_mode[str(b)] = str(a)
    results["two_mode_k2"] = two_mode

    return results


# ---------- Part IV: finite-codebook reconstruction error ----------

def center(rows):
    mu = [F(sum(c), len(rows)) for c in zip(*rows)]
    return [[x - y for x, y in zip(r, mu)] for r in rows]


def norm2(A):
    return sum(x * x for r in A for x in r)


def risk(A, m):
    """Exact minimum mean squared reconstruction error for the 4-point codebook."""
    groups = {}
    for s in product((-1, 1), repeat=2):
        y = mul([s], tr(A))[0]
        require(all(-2 <= v <= 2 for v in y), "risk_range")
        w = tuple(min(m - 1, ((v + 2) * m) // 4) for v in y)
        groups.setdefault(w, []).append(s)
    R = filt(A)
    total = 0
    for S in groups.values():
        X = center(S)
        Z = mul(X, tr(A))
        V = mul(Z, tr(R))
        K = [[x - y for x, y in zip(u, v)] for u, v in zip(X, V)]
        # Orthogonal decomposition: gauge error + projected within-bin covariance
        require(norm2(X) == norm2(K) + norm2(V), "gauge_decomposition")
        total += norm2(X)
    e = F(total, 4)
    # Lower bound from finite resolution
    require(e >= 4 * F(4 - len(groups), 8), "risk_lower_bound")
    # Upper bound from amplification (full-rank case)
    if len(reduce_rows(A)[1]) == 2:
        require(e <= amp(A) * len(A) * F(4, m * m), "risk_upper_bound")
    return e


def verify_isospectral_channels():
    """Three media with identical eigenvalues {1, 1/2} but different risks."""
    O = [[1, 1]]
    media = (
        ("A", medium(F(1, 2))),
        ("B", [[F(3, 4), F(1, 4)], [F(1, 4), F(3, 4)]]),
        ("C", [[1, F(-3, 2)], [0, F(1, 2)]]),
    )
    # Isospectral premise: each medium has characteristic polynomial
    # z^2 - (3/2) z + 1/2 = (z - 1)(z - 1/2), checked by exact root tests.
    for name, M in media:
        tr = M[0][0] + M[1][1]
        det = M[0][0] * M[1][1] - M[0][1] * M[1][0]
        require(tr == F(3, 2) and det == F(1, 2), f"isospectral_spectrum_{name}")
        require(1 - tr + det == 0, f"isospectral_root_one_{name}")
        require(F(1, 4) - tr * F(1, 2) + det == 0, f"isospectral_root_half_{name}")
    A = obs(O, media[0][1], 2)
    B = obs(O, media[1][1], 2)
    C = obs(O, media[2][1], 2)

    risks = {}
    for name, M in (("A", A), ("B", B), ("C", C)):
        row = {}
        for m in (2, 3, 4):
            row[str(m)] = str(risk(M, m))
        risks[name] = row

    # Specific verified values
    require(risk(A, 2) == F(1, 2), "risk_A_m2")
    require(risk(A, 4) == 0, "risk_A_m4")
    require(risk(obs(O, medium(F(1, 2)), 3), 2) == F(1, 2), "risk_A_k3_m2")
    require(amp(C) == 1, "amp_C")
    require(risk(A, 3) == 1, "risk_A_m3")
    require(risk(C, 3) == 0, "risk_C_m3")
    require(risk(C, 2) == F(1, 2), "risk_C_m2")
    require(risk(C, 4) == 0, "risk_C_m4")
    require(risk(B, 3) == 1, "risk_B_m3")
    require(risk(B, 2) == F(4, 3), "risk_B_m2")
    require(risk(B, 4) == 1, "risk_B_m4")

    return {
        "A_matrix": [[str(x) for x in row] for row in A],
        "B_matrix": [[str(x) for x in row] for row in B],
        "C_matrix": [[str(x) for x in row] for row in C],
        "risks": risks,
        "amp_C": str(amp(C)),
    }


# ---------- Main ----------

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=Path(__file__).parent)
    args = parser.parse_args()
    try:
        root = checked_root(args.root)

        cert = {}

        # Part I: exhaustive census
        census_counts = {}
        for n, expected in enumerate(
            ([2, 0, 0], [12, 12, 0], [96, 216, 24], [720, 4320, 1080]), 2
        ):
            got = census(n)
            require(got == expected, f"census_N{n}")
            census_counts[str(n)] = got
        cert["census"] = census_counts

        # Part II: construction verification
        cert["cycle_construction_cases"] = verify_cycle_construction()
        cert["balanced_construction_cases"] = verify_balanced_construction()

        # Part I witnesses
        cert["torus_witnesses"] = verify_torus_witnesses()
        cert["sl2_counterexample"] = verify_sl2_counterexample()
        cert["equal_fiber_counterexample"] = verify_equal_fiber_counterexample()
        cert["minimal_branching_obstruction"] = verify_minimal_branching_obstruction()
        cert["binary_shift"] = verify_binary_shift()

        # Part III: observer inversion
        cert["observer_inversion"] = verify_observer_inversion()

        # Part IV: isospectral channels
        cert["isospectral_channels"] = verify_isospectral_channels()

    except (RuntimeError, ValueError, OSError, KeyError, TypeError, IndexError) as error:
        parser.exit(1, f"verify: {error}\n")

    print(json.dumps(cert, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
