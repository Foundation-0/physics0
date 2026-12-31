#!/usr/bin/env python3
"""Independent exact recomputation of every theorem and counterexample.

Zero shared code with the primary verifier. Different algorithms, different
data structures, same mathematical conclusions. Reads CERTIFICATES.json and
recomputes every value from first principles using only int and Fraction.
"""

import argparse
import json
import os
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
import stat
import sys


class OracleFailure(Exception):
    pass


def check(condition, label):
    if not condition:
        raise OracleFailure(label)


def certified_path(raw):
    path = Path(raw)
    if not path.is_absolute():
        path = Path.cwd().joinpath(path)
    prefix = Path(path.anchor)
    for name in path.parts[1:]:
        candidate = prefix.joinpath(name)
        check(not stat.S_ISLNK(os.lstat(candidate).st_mode), "path.symlink")
        prefix = prefix.parent if name == ".." else candidate
    return prefix


def read_root(raw):
    certified_path(sys.argv[0])
    root = certified_path(raw)
    check(root.is_dir(), "path.root")
    for variable in ("TMPDIR", "TEMP", "TMP"):
        value = os.environ.get(variable)
        if value:
            lexical = Path(os.path.abspath(value))
            check(not lexical.is_relative_to(root), "path.temp_inside")
            try:
                real = certified_path(value)
            except FileNotFoundError:
                continue
            check(not real.is_relative_to(root), "path.temp_inside")
    return root


def reject_float(token):
    raise OracleFailure("certificate.noninteger")


def unique_object(pairs):
    obj = dict(pairs)
    check(len(obj) == len(pairs), "certificate.duplicate_key")
    return obj


# ---------- Independent recomputation: Part I ----------

def word_counts_direct(t, p, max_depth):
    """Compute D_k by direct enumeration of length-k words, no generator."""
    n = len(t)
    result = []
    for k in range(1, max_depth + 1):
        words = set()
        for x in range(n):
            w = []
            cur = x
            for _ in range(k):
                w.append(p[cur])
                cur = t[cur]
            words.add(tuple(w))
        result.append(len(words))
    return result


def collision_defect_direct(t, p):
    """Compute Delta_coll by direct probability computation."""
    n = len(t)
    m = max(p) + 1
    fiber_size = {}
    for label in p:
        fiber_size[label] = fiber_size.get(label, 0) + 1
    # For each fiber i, compute sum_j P_ij^2 directly
    total = Fraction(0)
    for i in range(m):
        if i not in fiber_size:
            continue
        ni = fiber_size[i]
        row_sum_sq = Fraction(0)
        for j in range(m):
            count = sum(1 for x in range(n) if p[x] == i and p[t[x]] == j)
            pij = Fraction(count, ni)
            row_sum_sq += pij * pij
        total += Fraction(ni, n) * row_sum_sq
    return 1 - total


def transition_matrix_direct(t, p):
    """Compute P_ij = C_ij / n_i and mu_i = n_i / N from raw transition counts."""
    n = len(t)
    m = max(p) + 1
    size = [0] * m
    for label in p:
        size[label] += 1
    counts = [[0] * m for _ in range(m)]
    for x in range(n):
        counts[p[x]][p[t[x]]] += 1
    P = [[Fraction(counts[i][j], size[i]) for j in range(m)] for i in range(m)]
    mu = [Fraction(size[i], n) for i in range(m)]
    return P, mu


def is_deterministic_factor(t, p):
    """Check whether each fiber maps into a single fiber under T."""
    n = len(t)
    m = max(p) + 1
    for i in range(m):
        targets = set()
        for x in range(n):
            if p[x] == i:
                targets.add(p[t[x]])
        if len(targets) > 1:
            return False
    return True


def find_prediction_depth(t, p):
    """Find h = min{k >= 1 : B_k = 0} by direct D_k computation."""
    n = len(t)
    counts = word_counts_direct(t, p, n)
    for k in range(n):
        if counts[k] == counts[-1]:
            return k + 1, counts
    return n, counts


def find_kstar(t, p):
    """Find k* = min{k : Phi_k injective}, or None."""
    n = len(t)
    counts = word_counts_direct(t, p, n)
    for k in range(n):
        if counts[k] == n:
            return k + 1
    return None


def centralizer_symmetry_exists(t, p):
    """Check whether a non-identity observation-preserving centralizer element exists."""
    n = len(t)
    X = tuple(range(n))
    for s in permutations(X):
        if s == X:
            continue
        # Check pi o s = pi
        if any(p[s[i]] != p[i] for i in X):
            continue
        # Check s o T = T o s
        if all(t[s[i]] == s[t[i]] for i in X):
            return True
    return False


def independent_census(n):
    """Exhaustive census using direct word enumeration, no shared code."""
    X = tuple(range(n))
    perms = list(permutations(X))
    totals = [0, 0, 0]
    for p in product(X, repeat=n):
        # Canonical restricted growth string, non-discrete
        if max(p) == n - 1:
            continue
        ok = True
        seen_max = -1
        for a in p:
            if a > seen_max + 1:
                ok = False
                break
            seen_max = max(seen_max, a)
        if not ok:
            continue
        for t in perms:
            delta = collision_defect_direct(t, p)
            det = is_deterministic_factor(t, p)
            check((delta == 0) == det, "oracle.collision_equivalence")
            h, counts = find_prediction_depth(t, p)
            check(h <= n - max(p), "oracle.depth_bound")
            kstar = find_kstar(t, p)
            sym = centralizer_symmetry_exists(t, p)
            check(sym == (kstar is None), "oracle.symmetry_obstruction")
            if delta == 0:
                totals[0] += 1
            elif kstar is not None:
                totals[1] += 1
            else:
                totals[2] += 1
    return totals


# ---------- Independent recomputation: constructions ----------

def verify_cycle_upper_independent(n, m):
    """Verify k* = N - m + 1 for the marked cycle construction."""
    a = n - m + 1
    t = tuple((i + 1) % n for i in range(n))
    p = tuple(0 if i < a else i - a + 1 for i in range(n))
    kstar = find_kstar(t, p)
    check(kstar == a, "oracle.cycle_upper")
    return kstar


def verify_torus_independent(q, b):
    """Verify torus witness values by direct computation."""
    n = q * q
    # State (x,y) -> index x*q + y
    # T_b(x,y) = (x + b*y mod q, y)
    t = tuple(((x + b * y) % q) * q + y for x in range(q) for y in range(q))
    p = tuple(x for x in range(q) for y in range(q))  # pi(x,y) = x
    delta = collision_defect_direct(t, p)
    counts = word_counts_direct(t, p, n)
    kstar = find_kstar(t, p)
    g = _gcd(b, q)
    expected_delta = 1 - Fraction(g, q)
    expected_d2 = q * q // g
    check(delta == expected_delta, "oracle.torus_delta")
    check(counts[0] == q, "oracle.torus_d1")
    check(counts[1] == expected_d2, "oracle.torus_d2")
    if g == 1:
        check(kstar == 2, "oracle.torus_kstar_g1")
    else:
        check(kstar is None, "oracle.torus_kstar_g2")
    return {"delta": str(delta), "d1": counts[0], "d2": counts[1], "kstar": kstar}


def _gcd(a, b):
    while b:
        a, b = b, a % b
    return a


def balanced_words_independent(n, m):
    """Rebuild the sharp lower-bound construction and return (t, p, K).

    Words of length K = ceil(log_m n) carry multiplicities extended one
    letter at a time; each extension solves an m by m transportation
    problem per middle word with bipartite Havel-Hakimi placement
    (greedy max-degree), then states ending in a (K-1)-word are matched
    bijectively to states beginning with it.
    """
    K = 1
    while m ** K < n:
        K += 1
    letters = range(m)
    c = {(i,): n // m + (1 if i < n % m else 0) for i in letters}
    h = 1
    while max(c.values()) > 1:
        a = n // m ** (h + 1)
        new = {}
        for w in product(letters, repeat=h - 1):
            row_need = [c[(i,) + w] - m * a for i in letters]
            col_need = [c[w + (j,)] - m * a for j in letters]
            check(sum(row_need) == sum(col_need), "oracle.balanced_marginal")
            check(all(0 <= r <= m for r in row_need + col_need), "oracle.balanced_range")
            place = [[0] * m for _ in letters]
            rows_left = list(row_need)
            cols_left = list(col_need)
            while sum(rows_left) > 0:
                i = max(letters, key=lambda i: (rows_left[i], -i))
                check(rows_left[i] > 0, "oracle.balanced_flow")
                targets = sorted(letters, key=lambda j: (-cols_left[j], j))[:rows_left[i]]
                for j in targets:
                    check(cols_left[j] > 0, "oracle.balanced_flow")
                    place[i][j] = 1
                    cols_left[j] -= 1
                rows_left[i] = 0
            check(sum(cols_left) == 0, "oracle.balanced_flow")
            for i in letters:
                for j in letters:
                    new[(i,) + w + (j,)] = a + place[i][j]
        c = new
        h += 1
        check(h <= K, "oracle.balanced_depth")
    words = sorted(w for w in c if c[w] > 0)
    check(len(words) == n, "oracle.balanced_count")
    check(all(c[w] == 1 for w in words), "oracle.balanced_unit")
    ends = {}
    begins = {}
    for idx, w in enumerate(words):
        ends.setdefault(w[1:], []).append(idx)
        begins.setdefault(w[:-1], []).append(idx)
    check(set(ends) == set(begins), "oracle.balanced_match")
    t = [0] * n
    for u in ends:
        check(len(ends[u]) == len(begins[u]), "oracle.balanced_match")
        for src, dst in zip(ends[u], begins[u]):
            t[src] = dst
    p = tuple(w[0] for w in words)
    return tuple(t), p, K


# ---------- Independent recomputation: Part III linear algebra ----------

def mat_mul(A, B):
    """Matrix multiplication with explicit indexing, no zip shortcuts."""
    rows = len(A)
    inner = len(B)
    cols = len(B[0])
    result = [[Fraction(0) for _ in range(cols)] for _ in range(rows)]
    for i in range(rows):
        for k in range(inner):
            aik = A[i][k]
            if aik == 0:
                continue
            for j in range(cols):
                result[i][j] += aik * B[k][j]
    return result


def mat_transpose(A):
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def mat_identity(n):
    return [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]


def gauss_jordan_inverse(M):
    """Compute M^{-1} by augmenting with identity and eliminating."""
    n = len(M)
    aug = [list(row) + list(idrow) for row, idrow in zip(M, mat_identity(n))]
    for col in range(n):
        pivot = None
        for row in range(col, n):
            if aug[row][col] != 0:
                pivot = row
                break
        check(pivot is not None, "oracle.singular")
        aug[col], aug[pivot] = aug[pivot], aug[col]
        scale = aug[col][col]
        aug[col] = [x / scale for x in aug[col]]
        for row in range(n):
            if row != col and aug[row][col] != 0:
                factor = aug[row][col]
                aug[row] = [a - factor * b for a, b in zip(aug[row], aug[col])]
    return [row[n:] for row in aug]


def observability_matrix(O, M, k):
    """Build A_k by repeated matrix multiplication."""
    blocks = []
    current = [list(row) for row in O]
    for _ in range(k):
        blocks.extend(current)
        current = mat_mul(current, M)
    return blocks


def frobenius_norm_sq(A):
    total = Fraction(0)
    for row in A:
        for x in row:
            total += x * x
    return total


def trace(M):
    return sum(M[i][i] for i in range(len(M)))


def independent_amplification(O, M, k):
    """Compute Tr((A_k^T A_k)^{-1}) and cross-check ||R_k||_F^2 (trace identity)."""
    A = observability_matrix(O, M, k)
    At = mat_transpose(A)
    G = mat_mul(At, A)
    Ginv = gauss_jordan_inverse(G)
    R = mat_mul(Ginv, At)
    check(frobenius_norm_sq(R) == trace(Ginv), "oracle.trace_identity")
    return trace(Ginv)


def gram_schmidt_basis(vectors):
    """Exact rational Gram-Schmidt: an orthogonal basis of the span."""
    basis = []
    for v in vectors:
        w = list(v)
        for b in basis:
            coeff = sum(x * y for x, y in zip(w, b)) / sum(y * y for y in b)
            w = [x - coeff * y for x, y in zip(w, b)]
        if any(x != 0 for x in w):
            basis.append(w)
    return basis


def independent_minimum_norm_inverse(A):
    """Moore-Penrose pseudoinverse via column-space Gram-Schmidt factorization.

    Factor A = C R with C an orthogonal basis of the column space (full
    column rank) and R = (C^T C)^{-1} C^T A (full row rank); then
    A^+ = R^T (R R^T)^{-1} (C^T C)^{-1} C^T.
    """
    rows = len(A)
    cols = len(A[0])
    columns = [[A[i][j] for i in range(rows)] for j in range(cols)]
    basis = gram_schmidt_basis(columns)
    if not basis:
        return [[Fraction(0) for _ in range(rows)] for _ in range(cols)]
    r = len(basis)
    C = [[basis[k][i] for k in range(r)] for i in range(rows)]
    Ct = mat_transpose(C)
    Ginv = gauss_jordan_inverse(mat_mul(Ct, C))
    R = mat_mul(mat_mul(Ginv, Ct), A)
    Rt = mat_transpose(R)
    Hinv = gauss_jordan_inverse(mat_mul(R, Rt))
    return mat_mul(Rt, mat_mul(Hinv, mat_mul(Ginv, Ct)))


# ---------- Independent recomputation: Part IV risk ----------

def quantize_value(v, m):
    """Quantize v in [-2,2] into m bins."""
    scaled = (v + 2) * m
    idx = scaled // 4
    if idx >= m:
        idx = m - 1
    return int(idx)


def independent_risk(A, m):
    """Compute minimum MSE risk by direct cell enumeration."""
    codebook = [(-1, -1), (-1, 1), (1, -1), (1, 1)]
    cells = {}
    for s in codebook:
        y = [sum(Fraction(s[j]) * A[i][j] for j in range(2)) for i in range(len(A))]
        w = tuple(quantize_value(v, m) for v in y)
        cells.setdefault(w, []).append(s)
    total = Fraction(0)
    for members in cells.values():
        n_w = len(members)
        mean = [Fraction(sum(s[j] for s in members), n_w) for j in range(2)]
        for s in members:
            for j in range(2):
                diff = Fraction(s[j]) - mean[j]
                total += diff * diff
    return total / 4


# ---------- Main oracle ----------

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=Path(__file__).parent)
    args = parser.parse_args()
    try:
        root = read_root(args.root)
        cert_path = certified_path(root.joinpath("CERTIFICATES.json"))
        check(cert_path.is_file(), "certificate.file_type")
        cert = json.loads(
            cert_path.read_bytes(),
            parse_float=reject_float,
            parse_constant=reject_float,
            object_pairs_hook=unique_object,
        )

        summary = {}

        # Census: independently recompute all four N values
        census_expected = {2: [2, 0, 0], 3: [12, 12, 0], 4: [96, 216, 24], 5: [720, 4320, 1080]}
        census_got = {}
        for n in (2, 3, 4, 5):
            got = independent_census(n)
            check(got == census_expected[n], f"oracle.census_N{n}")
            check(cert["census"][str(n)] == got, f"oracle.cert_census_N{n}")
            census_got[str(n)] = got
        summary["census_verified"] = sum(sum(v) for v in census_got.values())

        # Cycle construction: verify a sample of (N, m) pairs
        cycle_checked = 0
        for n in range(3, 13):
            for m in range(2, n):
                verify_cycle_upper_independent(n, m)
                cycle_checked += 1
        check(cert["cycle_construction_cases"] == cycle_checked, "oracle.cycle_count")
        summary["cycle_cases"] = cycle_checked

        # Torus witnesses
        torus_verified = 0
        for record in cert["torus_witnesses"]:
            q, b = record["q"], record["b"]
            result = verify_torus_independent(q, b)
            check(result["delta"] == record["delta"], "oracle.torus_cert_delta")
            check(result["d1"] == record["D1"], "oracle.torus_cert_d1")
            check(result["d2"] == record["D2"], "oracle.torus_cert_d2")
            check(result["kstar"] == record["kstar"], "oracle.torus_cert_kstar")
            torus_verified += 1
        summary["torus_witnesses"] = torus_verified

        # SL2 counterexample: rebuild the witness from its matrix definition,
        # then recompute P, mu, and the detailed-balance products from counts.
        sl2 = cert["sl2_counterexample"]
        # T = [[0,1],[1,1]] mod 2 on (Z/2Z)^2; states 00,01,10,11 index 0..3.
        t_sl2 = tuple(2 * y + (x + y) % 2 for x in range(2) for y in range(2))
        # Fibers F_0 = {00,11}, F_1 = {10}, F_2 = {01}.
        fiber = {(0, 0): 0, (1, 1): 0, (1, 0): 1, (0, 1): 2}
        p_sl2 = tuple(fiber[(x, y)] for x in range(2) for y in range(2))
        P_sl2, mu_sl2 = transition_matrix_direct(t_sl2, p_sl2)
        check([[str(x) for x in row] for row in P_sl2] == sl2["P"], "oracle.sl2_P")
        check([str(x) for x in mu_sl2] == sl2["mu"], "oracle.sl2_mu")
        for j in range(len(mu_sl2)):
            check(sum(mu_sl2[i] * P_sl2[i][j] for i in range(len(mu_sl2))) == mu_sl2[j],
                  "oracle.sl2_stationarity")
        delta_sl2 = collision_defect_direct(t_sl2, p_sl2)
        check(str(delta_sl2) == sl2["delta"], "oracle.sl2_delta")
        # Detailed balance fails: mu_0 * P_01 != mu_1 * P_10 from recomputed values.
        mu0_p01 = mu_sl2[0] * P_sl2[0][1]
        mu1_p10 = mu_sl2[1] * P_sl2[1][0]
        check(mu0_p01 != mu1_p10, "oracle.sl2_detailed_balance")
        check(str(mu0_p01) == sl2["mu0_P01"], "oracle.sl2_mu0p01")
        check(str(mu1_p10) == sl2["mu1_P10"], "oracle.sl2_mu1p10")
        summary["sl2_verified"] = 1

        # Equal-fiber counterexample: recompute P and mu from raw counts.
        ef = cert["equal_fiber_counterexample"]
        t_ef = (1, 2, 0, 3, 4, 5)
        p_ef = (0, 1, 2, 0, 1, 2)
        P_ef, mu_ef = transition_matrix_direct(t_ef, p_ef)
        check([[str(x) for x in row] for row in P_ef] == ef["P"], "oracle.equal_fiber_P")
        check(len(set(mu_ef)) == 1, "oracle.equal_fiber_uniform_mu")
        # Equal fibers give double stochasticity; detailed balance still fails.
        for j in range(len(P_ef)):
            check(sum(P_ef[i][j] for i in range(len(P_ef))) == 1,
                  "oracle.equal_fiber_doubly_stochastic")
        check(P_ef[0][1] != P_ef[1][0], "oracle.equal_fiber_detailed_balance")
        delta_ef = collision_defect_direct(t_ef, p_ef)
        check(str(delta_ef) == ef["delta"], "oracle.equal_fiber_delta")
        summary["equal_fiber_verified"] = 1

        # Minimal branching obstruction
        mb = cert["minimal_branching_obstruction"]
        t_mb = (0, 1, 3, 2)
        p_mb = (0, 0, 0, 1)
        delta_mb = collision_defect_direct(t_mb, p_mb)
        counts_mb = word_counts_direct(t_mb, p_mb, 4)
        check(str(delta_mb) == mb["delta"], "oracle.minimal_branching_delta")
        check(counts_mb == mb["counts"], "oracle.minimal_branching_counts")
        check(find_kstar(t_mb, p_mb) == mb["kstar"], "oracle.minimal_branching_kstar")
        check(centralizer_symmetry_exists(t_mb, p_mb), "oracle.minimal_branching_symmetry")
        summary["minimal_branching_verified"] = 1

        # Binary shift
        bs_verified = 0
        for record in cert["binary_shift"]:
            ell = record["ell"]
            X = list(product(range(2), repeat=ell))
            index = {x: i for i, x in enumerate(X)}
            t_bs = tuple(index[x[1:] + x[:1]] for x in X)
            p_x0 = tuple(x[0] for x in X)
            p_xor = tuple(x[0] ^ x[1] for x in X)
            k_x0 = find_kstar(t_bs, p_x0)
            k_xor = find_kstar(t_bs, p_xor)
            check(k_x0 == record["pi_x0"]["kstar"], "oracle.bs_kstar_x0")
            check(k_xor == record["pi_xor"]["kstar"], "oracle.bs_kstar_xor")
            delta_x0 = collision_defect_direct(t_bs, p_x0)
            check(str(delta_x0) == record["pi_x0"]["delta"], "oracle.bs_delta_x0")
            delta_xor = collision_defect_direct(t_bs, p_xor)
            check(str(delta_xor) == record["pi_xor"]["delta"], "oracle.bs_delta_xor")
            counts_xor = word_counts_direct(t_bs, p_xor, ell)
            check(counts_xor == record["pi_xor"]["counts"], "oracle.bs_counts_xor")
            check(counts_xor == [2 ** min(i, ell - 1) for i in range(1, ell + 1)],
                  "oracle.bs_counts_xor_closed")
            bs_verified += 1
        summary["binary_shift_verified"] = bs_verified

        # Observer inversion: coordinate exchange amplification
        oi = cert["observer_inversion"]
        ce = oi["coordinate_exchange"]
        M_ex = [[Fraction(0), Fraction(1)], [Fraction(1), Fraction(0)]]
        O_ex = [[Fraction(1), Fraction(0)]]
        for k_str, expected in ce.items():
            k = int(k_str)
            got = independent_amplification(O_ex, M_ex, k)
            check(str(got) == expected, f"oracle.ce_k{k}")
        summary["coordinate_exchange_verified"] = len(ce)

        # Two-mode k=2 amplification law
        tm = oi["two_mode_k2"]
        O_tm = [[Fraction(1), Fraction(1)]]
        for b_str, expected in tm.items():
            b = Fraction(b_str)
            M_tm = [[Fraction(1), Fraction(0)], [Fraction(0), b]]
            got = independent_amplification(O_tm, M_tm, 2)
            check(str(got) == expected, f"oracle.tm_b{b_str}")
            # Verify the closed form (3+b^2)/(1-b)^2
            closed = (3 + b * b) / ((1 - b) * (1 - b))
            check(got == closed, f"oracle.tm_closed_b{b_str}")
        summary["two_mode_verified"] = len(tm)

        # Rank-deficient pseudoinverse
        rd = oi["rank_deficient"]
        A_rd = [[Fraction(x) for x in row] for row in rd["A"]]
        R_got = independent_minimum_norm_inverse(A_rd)
        R_expected = [[Fraction(x) for x in row] for row in rd["R"]]
        check(R_got == R_expected, "oracle.rank_deficient_R")
        summary["rank_deficient_verified"] = 1

        # Weighted inverse: recompute R_W = (A^T W A)^{-1} A^T W from the
        # certificate's A and W, then verify the weighted Moore-Penrose equations.
        wi = oi["weighted"]
        A_w = [[Fraction(x) for x in row] for row in wi["A"]]
        W_w = [[Fraction(x) for x in row] for row in wi["W"]]
        R_w_expected = [[Fraction(x) for x in row] for row in wi["R"]]
        At_w = mat_transpose(A_w)
        G_w = mat_mul(mat_mul(At_w, W_w), A_w)
        R_w_got = mat_mul(gauss_jordan_inverse(G_w), mat_mul(At_w, W_w))
        check(R_w_got == R_w_expected, "oracle.weighted_R")
        RA = mat_mul(R_w_got, A_w)
        check(RA == mat_identity(2), "oracle.weighted_RA_eq_I")
        check(mat_mul(A_w, RA) == A_w, "oracle.weighted_ARA_eq_A")
        check(mat_mul(RA, R_w_got) == R_w_got, "oracle.weighted_RAR_eq_R")
        check(RA == mat_transpose(RA), "oracle.weighted_RA_symmetric")
        WAR = mat_mul(W_w, mat_mul(A_w, R_w_got))
        check(WAR == mat_transpose(WAR), "oracle.weighted_WAR_symmetric")
        summary["weighted_verified"] = 1

        # Isospectral channels: reconstruct the observation matrices from the
        # media, verify the isospectral premise, and recompute all risks.
        iso = cert["isospectral_channels"]
        O_iso = [[Fraction(1), Fraction(1)]]
        media = {
            "A": [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1, 2)]],
            "B": [[Fraction(3, 4), Fraction(1, 4)], [Fraction(1, 4), Fraction(3, 4)]],
            "C": [[Fraction(1), Fraction(-3, 2)], [Fraction(0), Fraction(1, 2)]],
        }
        got_risks = {}
        risks_verified = 0
        for name in ("A", "B", "C"):
            M = media[name]
            # Isospectral premise: characteristic polynomial z^2 - tr z + det
            # has roots 1 and 1/2, so each medium has eigenvalues {1, 1/2}.
            tr_m = M[0][0] + M[1][1]
            det_m = M[0][0] * M[1][1] - M[0][1] * M[1][0]
            check(tr_m == Fraction(3, 2) and det_m == Fraction(1, 2),
                  f"oracle.isospectral_spectrum_{name}")
            check(1 - tr_m + det_m == 0, f"oracle.isospectral_root_one_{name}")
            check(Fraction(1, 4) - tr_m * Fraction(1, 2) + det_m == 0,
                  f"oracle.isospectral_root_half_{name}")
            # Reconstruct A_2 = [O; O M] from the medium, not from the certificate.
            A_mat = observability_matrix(O_iso, M, 2)
            check([[str(x) for x in row] for row in A_mat] == iso[f"{name}_matrix"],
                  f"oracle.isospectral_matrix_{name}")
            for m_str, expected in iso["risks"][name].items():
                m = int(m_str)
                got = independent_risk(A_mat, m)
                check(str(got) == expected, f"oracle.risk_{name}_m{m}")
                got_risks[(name, m)] = got
                risks_verified += 1
        # Amplification of channel C recomputed from its medium.
        amp_C_got = independent_amplification(O_iso, media["C"], 2)
        check(str(amp_C_got) == iso["amp_C"], "oracle.isospectral_amp_C")
        # The falsification: A and C share eigenvalues but differ in risk at m=3.
        check(got_risks[("A", 3)] != got_risks[("C", 3)], "oracle.isospectral_falsification")
        summary["isospectral_verified"] = risks_verified

        # Balanced lower-bound construction: independently rebuild every case.
        balanced_checked = 0
        for m in range(2, 9):
            for n in range(m + 1, 65):
                t_bal, p_bal, K = balanced_words_independent(n, m)
                counts_bal = word_counts_direct(t_bal, p_bal, K)
                check(counts_bal == [min(n, m ** j) for j in range(1, K + 1)],
                      f"oracle.balanced_depth_m{m}_n{n}")
                kstar_bal = next((k + 1 for k in range(K) if counts_bal[k] == n), None)
                check(kstar_bal == K, f"oracle.balanced_kstar_m{m}_n{n}")
                balanced_checked += 1
        check(balanced_checked == cert["balanced_construction_cases"], "oracle.balanced_cases")
        summary["balanced_cases"] = balanced_checked

    except (OracleFailure, OSError, KeyError, TypeError, ValueError, IndexError) as error:
        parser.exit(1, f"oracle: {error}\n")

    print(json.dumps(summary, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
