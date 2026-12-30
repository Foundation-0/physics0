#!/usr/bin/env python3
"""Zero-shared-code independent recheck of the 14 spin-liquid energy certificates.

Pure standard library: int, fractions.Fraction, json, math (plus sys/os/operator and
multiprocessing for orchestration).  No floating point, no bare asserts, nothing imported
from the candidate scripts.

Mathematical route (deliberately different from the candidate verifier):

  * Lattices are rebuilt from metric geometry.  SS: Euclidean unit-distance square bonds
    plus an explicitly constructed orthogonal-dimer set; Triangular: oblique basis with
    quadratic form Q(x,y)=x^2+xy+y^2, first shell Q=1, second shell Q=3.
  * The space group modulo translations is *derived* by brute force over metric-preserving
    integer affine maps that preserve the bond-family labelling (not taken from the
    candidate).  Expected |G/T| = 8 (SS, 2Z^2 translations) and 12 (triangular).
  * Plane identity: instead of space-group orbit totals we compute, for every translation
    class of lattice operator, the exact coefficient it receives in sum_{g in G} g(A_a).
    Every class must equal mu*J (bond) or 0 (anything else), for one common mu > 0.
    The lower bound then follows as
        e_0 >= ( |G/T| * sum_a f_a / (2 mu) - sum_{bonds in cell} J / 4 ) / (sites per cell)
    which is compared with the candidate's e_lb and with (identity + sum f)/denominator.
  * PSD: sparse exact operator on the S^z=0 sector (sufficient by SU(2) ladder argument for
    an even number of spins), explicit check that every symmetry commutes with it, explicit
    projection vectors u = sum_h chi(h) h|z>, Gram blocks <u_r,(A-f)u_s> computed by literal
    matrix-vector products, and an exact integer certificate K*B = C C^T + R with R strictly
    diagonally dominant (computed in a separate verification pass).  If the support of A is
    small (control point) the full 2^|S| matrix is checked by exact rational LDL^T with
    zero-pivot handling (PSD, not PD).
  * Upper bound: energy per site of the infinite tensor product of tile copies, computed by
    visiting every site of a tile and every lattice neighbour (half weight per endpoint),
    with spin operators S^z S^z + (S^+S^- + S^-S^+)/2 for intra-tile pairs and products of
    explicitly computed one-site expectation values for inter-tile pairs.
"""
import json
import math
import os
import sys
from fractions import Fraction
from operator import mul

SNAP = os.path.dirname(os.path.abspath(__file__))
ROSTER = (
    ("ss", 1, 2), ("ss", 27, 40), ("ss", 7, 10), ("ss", 3, 4), ("ss", 39, 50),
    ("ss", 4, 5), ("ss", 17, 20), ("ss", 1, 1),
    ("tri", 0, 1), ("tri", 3, 50), ("tri", 1, 10), ("tri", 1, 8), ("tri", 3, 20), ("tri", 1, 5),
)


class CheckError(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise CheckError(msg)


# ----------------------------------------------------------------------------------------
# strict JSON
# ----------------------------------------------------------------------------------------
def _pairs(items):
    out = {}
    for k, v in items:
        need(k not in out, "duplicate JSON key %r" % (k,))
        out[k] = v
    return out


def _no_real(token):
    raise CheckError("non-integer JSON number %r" % (token,))


def strict_load(raw):
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        raise CheckError("not UTF-8")
    try:
        return json.loads(text, object_pairs_hook=_pairs, parse_float=_no_real,
                          parse_constant=_no_real)
    except CheckError:
        raise
    except (ValueError, RecursionError) as exc:
        raise CheckError("JSON decode: %s" % type(exc).__name__)


def is_int(v):
    return type(v) is int


def exact_fields(d, names):
    need(type(d) is dict, "object expected")
    need(sorted(d.keys()) == sorted(names), "field set %r != %r" % (sorted(d.keys()), sorted(names)))


def int_list(v, length=None):
    need(type(v) is list, "array expected")
    if length is not None:
        need(len(v) == length, "array length %d != %d" % (len(v), length))
    for x in v:
        need(is_int(x), "integer expected, got %s" % type(x).__name__)
    return list(v)


def rational(v):
    a, b = int_list(v, 2)
    need(b > 0, "denominator must be positive")
    need(math.gcd(a, b) == 1, "fraction not reduced")
    return Fraction(a, b)


# ----------------------------------------------------------------------------------------
# lattices from geometry
# ----------------------------------------------------------------------------------------
def ss_partner(p):
    """Orthogonal dimer partner.  Type I dimers (x,y)-(x+1,y+1) on squares with even-even
    lower-left corner, type II dimers (x+1,y)-(x,y+1) on squares with odd-odd corner."""
    x, y = p
    if x % 2 == 0 and y % 2 == 0:
        return (x + 1, y + 1)
    if x % 2 == 1 and y % 2 == 1:
        return (x - 1, y - 1)
    if x % 2 == 0 and y % 2 == 1:
        return (x - 1, y + 1)
    return (x + 1, y - 1)


def family(lat, p, q):
    """Bond family label of the unordered pair {p,q}: 0 = first family, 1 = second family,
    None = not a Hamiltonian bond.  SS: 0 square (coupling g), 1 dimer (coupling 1).
    Tri: 0 first shell (coupling 1), 1 second shell (coupling q)."""
    dx, dy = q[0] - p[0], q[1] - p[1]
    if lat == "ss":
        if dx * dx + dy * dy == 1:
            return 0
        if ss_partner(p) == q:
            return 1
        return None
    form = dx * dx + dx * dy + dy * dy
    if form == 1:
        return 0
    if form == 3:
        return 1
    return None


def period(lat):
    return 2 if lat == "ss" else 1


def neighbours(lat, p):
    out = []
    for dx in range(-2, 3):
        for dy in range(-2, 3):
            q = (p[0] + dx, p[1] + dy)
            if q != p:
                f = family(lat, p, q)
                if f is not None:
                    out.append((q, f))
    return out


def lattice_selfcheck(lat):
    """Geometry facts claimed in the brief/report, derived from the bond definition."""
    P = period(lat)
    cell = [(x, y) for x in range(P) for y in range(P)]
    counts = [0, 0]
    for p in cell:
        nb = neighbours(lat, p)
        per = [sum(1 for _, f in nb if f == k) for k in (0, 1)]
        if lat == "ss":
            need(per == [4, 1], "SS coordination %r at %r" % (per, p))
            need(ss_partner(ss_partner(p)) == p, "dimer involution")
        else:
            need(per == [6, 6], "triangular coordination %r" % (per,))
        for q, f in nb:
            if q > p:            # each undirected bond once: lexicographically smaller end in cell
                counts[f] += 1
    if lat == "ss":
        need(counts == [8, 2], "SS bonds per 4-site cell %r" % (counts,))
        # translations: 2Z^2 are symmetries, (1,0),(0,1),(1,1) are not
        for t, ok in (((2, 0), True), ((0, 2), True), ((1, 0), False), ((0, 1), False), ((1, 1), False)):
            sym = all(family(lat, p, q) == family(lat, (p[0] + t[0], p[1] + t[1]), (q[0] + t[0], q[1] + t[1]))
                      for p in [(x, y) for x in range(-2, 4) for y in range(-2, 4)]
                      for q, _ in neighbours(lat, p))
            need(sym == ok, "SS translation %r symmetry=%r" % (t, sym))
        # orthogonal-dimer property: each square bond lies in exactly one triangle with a dimer
        for p in cell:
            for q, f in neighbours(lat, p):
                if f != 0:
                    continue
                tri = 0
                if family(lat, q, ss_partner(p)) == 0:
                    tri += 1
                if family(lat, p, ss_partner(q)) == 0:
                    tri += 1
                need(tri == 1, "SS square bond %r-%r in %d dimer triangles" % (p, q, tri))
    else:
        need(counts == [3, 3], "triangular bonds per site %r" % (counts,))
    return counts


def space_group(lat):
    """All maps p -> M p + b (b mod translations) preserving the family labelling."""
    P = period(lat)
    gram = ((1, 0), (0, 1)) if lat == "ss" else ((2, 1), (1, 2))
    mats = []
    for a in (-1, 0, 1):
        for b in (-1, 0, 1):
            for c in (-1, 0, 1):
                for d in (-1, 0, 1):
                    if a * d - b * c not in (1, -1):
                        continue
                    M = ((a, b), (c, d))
                    # M^T G M == G
                    ok = True
                    for i in range(2):
                        for j in range(2):
                            s = 0
                            for k in range(2):
                                for l in range(2):
                                    s += M[k][i] * gram[k][l] * M[l][j]
                            if s != gram[i][j]:
                                ok = False
                    if ok:
                        mats.append(M)
    probe = [(x, y) for x in range(-3, 4) for y in range(-3, 4)]
    group = []
    for M in mats:
        for bx in range(P):
            for by in range(P):
                def g(p, M=M, bx=bx, by=by):
                    return (M[0][0] * p[0] + M[0][1] * p[1] + bx, M[1][0] * p[0] + M[1][1] * p[1] + by)
                ok = True
                for p in probe:
                    for dx in range(-3, 4):
                        for dy in range(-3, 4):
                            q = (p[0] + dx, p[1] + dy)
                            if q != p and family(lat, p, q) != family(lat, g(p), g(q)):
                                ok = False
                                break
                        if not ok:
                            break
                    if not ok:
                        break
                if ok:
                    group.append((M, (bx, by)))
    return group


def apply(gel, p):
    M, b = gel
    return (M[0][0] * p[0] + M[0][1] * p[1] + b[0], M[1][0] * p[0] + M[1][1] * p[1] + b[1])


def translation_key(lat, pairs):
    P = period(lat)
    pts = [p for e in pairs for p in e]
    m = min(pts)
    sx, sy = P * (m[0] // P), P * (m[1] // P)
    return tuple(sorted(tuple(sorted(((a[0] - sx, a[1] - sy), (b[0] - sx, b[1] - sy)))) for a, b in pairs))


# ----------------------------------------------------------------------------------------
# certificate decoding
# ----------------------------------------------------------------------------------------
EXPECTED_PATCH = {
    ("ss", 0): sorted((x, y) for x in range(4) for y in range(4) if (x, y) not in ((0, 3), (3, 0))),
    ("ss", 1): sorted((x, y) for x in range(1, 5) for y in range(4)
                      if (x, y) not in ((1, 0), (1, 3), (4, 0), (4, 3))),
    ("tri", 0): sorted([(1, -2), (2, -2), (0, -1), (1, -1), (2, -1), (-1, 0), (0, 0), (1, 0), (2, 0),
                        (-1, 1), (0, 1), (1, 1), (-1, 2), (0, 2)]),
}
# geometric maps the report says generate each patch's reduction group
STATED_MAPS = {
    ("ss", 0): [lambda x, y: (y, x), lambda x, y: (3 - y, 3 - x)],
    ("ss", 1): [lambda x, y: (5 - x, 3 - y)],
    ("tri", 0): [lambda x, y: (x + y, -y), lambda x, y: (1 - x - y, y)],
}


def decode_patch(lat, kind, obj):
    exact_fields(obj, ["sites", "permutations", "terms", "floor", "blocks"])
    need(type(obj["sites"]) is list, "sites array")
    sites = [tuple(int_list(s, 2)) for s in obj["sites"]]
    n = len(sites)
    need(len(set(sites)) == n, "duplicate patch site")
    need(sorted(sites) == EXPECTED_PATCH[(lat, kind)], "patch support differs from documented support")
    need(n % 2 == 0, "odd patch")
    need(type(obj["permutations"]) is list and len(obj["permutations"]) >= 1, "permutations")
    perms = [tuple(int_list(p, n)) for p in obj["permutations"]]
    for p in perms:
        need(sorted(p) == list(range(n)), "permutation is not a bijection")
    need(tuple(range(n)) in perms, "identity missing")
    pset = set(perms)
    need(len(pset) == len(perms), "repeated permutation")
    for p in perms:
        for q in perms:
            need(tuple(p[q[i]] for i in range(n)) in pset, "permutations not closed")
            need(tuple(p[q[i]] for i in range(n)) == tuple(q[p[i]] for i in range(n)), "non-abelian")
        need(tuple(p[p[i]] for i in range(n)) == tuple(range(n)), "non-involution")
    # the listed permutations must be induced by the stated geometric maps (documentation check)
    where = {s: i for i, s in enumerate(sites)}
    gen = []
    for f in STATED_MAPS[(lat, kind)]:
        need(all(f(*s) in where for s in sites), "stated map leaves patch")
        gen.append(tuple(where[f(*s)] for s in sites))
    closure = {tuple(range(n))}
    grow = True
    while grow:
        grow = False
        for a in list(closure):
            for b in gen:
                c = tuple(b[a[i]] for i in range(n))
                if c not in closure:
                    closure.add(c)
                    grow = True
    need(closure == pset, "listed permutations differ from documented geometric group")
    need(is_int(obj["floor"]), "floor integer")
    need(type(obj["terms"]) is list and len(obj["terms"]) > 0, "terms array")
    expanded = {}
    for entry in obj["terms"]:
        need(type(entry) is list and len(entry) == 2, "term entry")
        c, match = entry
        need(is_int(c) and c != 0, "term coefficient must be a nonzero integer")
        need(type(match) is list and len(match) in (1, 2), "matching must have 1 or 2 pairs")
        pairs = [tuple(int_list(e, 2)) for e in match]
        flat = [i for e in pairs for i in e]
        need(all(0 <= i < n for i in flat), "site index out of range")
        need(len(set(flat)) == len(flat), "matching not disjoint")
        images = set()
        for p in perms:
            images.add(tuple(sorted(tuple(sorted((p[a], p[b]))) for a, b in pairs)))
        canon = tuple(sorted(tuple(sorted(e)) for e in pairs))
        need(canon == min(images) and [list(e) for e in canon] == match, "non-canonical representative")
        for im in images:
            need(im not in expanded, "matching listed twice (directly or as an image)")
            expanded[im] = c
    need(type(obj["blocks"]) is list, "blocks array")
    for b in obj["blocks"]:
        exact_fields(b, ["size", "sha256"])
        need(is_int(b["size"]) and b["size"] > 0, "block size")
        need(type(b["sha256"]) is str and len(b["sha256"]) == 64, "block digest")
    return {"sites": sites, "perms": perms, "terms": expanded, "floor": obj["floor"],
            "block_sizes": [b["size"] for b in obj["blocks"]]}


# ----------------------------------------------------------------------------------------
# plane identity via translation classes
# ----------------------------------------------------------------------------------------
def plane_identity(lat, couplings, patches, G):
    coeff = {}
    for pt in patches:
        sites = pt["sites"]
        for match, c in pt["terms"].items():
            lattice_pairs = [(sites[a], sites[b]) for a, b in match]
            for gel in G:
                key = translation_key(lat, [(apply(gel, a), apply(gel, b)) for a, b in lattice_pairs])
                coeff[key] = coeff.get(key, 0) + c
    P = period(lat)
    cell = [(x, y) for x in range(P) for y in range(P)]
    bond_keys = {}
    for p in cell:
        for q, f in neighbours(lat, p):
            if q > p:
                bond_keys[translation_key(lat, [(p, q)])] = f
    for key, val in coeff.items():
        if val != 0:
            need(key in bond_keys, "non-cancelling non-bond class %r (coefficient %d)" % (key, val))
    mu = None
    for key, f in sorted(bond_keys.items()):
        J = couplings[f]
        val = coeff.get(key, 0)
        if J == 0:
            need(val == 0, "zero-coupling bond has weight")
            continue
        r = Fraction(val) / J
        if mu is None:
            mu = r
        need(r == mu, "bond weights not proportional to couplings")
    need(mu is not None and mu > 0, "no positive bond scale")
    sum_floor = sum(pt["floor"] for pt in patches)
    sumJ = sum(couplings[f] for f in bond_keys.values())
    s = P * P
    lower = (Fraction(len(G)) * sum_floor / (2 * mu) - sumJ / 4) / s
    nonzero = sum(1 for v in coeff.values() if v != 0)
    return lower, mu, len(coeff), nonzero


# ----------------------------------------------------------------------------------------
# exact operator on the S^z = 0 sector and symmetry blocks
# ----------------------------------------------------------------------------------------
def popcount(z):
    return bin(z).count("1")


def middle_states(n):
    return [z for z in range(1 << n) if popcount(z) == n // 2]


def build_rows(n, terms, floor, states):
    singles = []
    doubles = []
    for match, c in terms.items():
        ms = [(1 << a) | (1 << b) for a, b in match]
        if len(ms) == 1:
            singles.append((ms[0], c))
        else:
            doubles.append((ms[0], ms[1], c))
    rows = {}
    for z in states:
        diag = -floor
        row = {}
        for m, c in singles:
            b = z & m
            if b == 0 or b == m:
                diag += c
            else:
                y = z ^ m
                row[y] = row.get(y, 0) + c
        for m1, m2, c in doubles:
            y = z
            b = z & m1
            if b != 0 and b != m1:
                y ^= m1
            b = z & m2
            if b != 0 and b != m2:
                y ^= m2
            if y == z:
                diag += c
            else:
                row[y] = row.get(y, 0) + c
        if diag:
            row[z] = row.get(z, 0) + diag
        rows[z] = {k: v for k, v in row.items() if v}
    return rows


def permute_state(z, p):
    out = 0
    i = 0
    while z:
        if z & 1:
            out |= 1 << p[i]
        z >>= 1
        i += 1
    return out


def symmetry_blocks(n, rows, perms, states):
    full = (1 << n) - 1
    elements = []                     # (perm, flip)
    for p in perms:
        for flip in (0, 1):
            elements.append((p, flip))

    def act(el, z):
        y = permute_state(z, el[0])
        return y ^ full if el[1] else y

    # explicit commutation check: rows[g z] == g(rows[z]) for every element
    for el in elements:
        for z in states:
            gz = act(el, z)
            moved = {act(el, y): v for y, v in rows[z].items()}
            need(rows[gz] == moved, "symmetry does not commute with patch operator")
    # explicit hermiticity
    for z in states:
        for y, v in rows[z].items():
            need(rows[y].get(z) == v, "operator not symmetric")
    # composition table and all +-1 characters by brute force
    E = len(elements)
    comp = {}
    for i, a in enumerate(elements):
        for j, b in enumerate(elements):
            pa, fa = a
            pb, fb = b
            prod = (tuple(pa[pb[k]] for k in range(n)), fa ^ fb)
            comp[(i, j)] = elements.index(prod)
    chars = []
    for mask in range(1 << E):
        chi = [(-1 if (mask >> k) & 1 else 1) for k in range(E)]
        if chi[elements.index((tuple(range(n)), 0))] != 1:
            continue
        if all(chi[comp[(i, j)]] == chi[i] * chi[j] for i in range(E) for j in range(E)):
            chars.append(chi)
    need(len(chars) == E, "abelian group must have |H| characters")
    # orbits
    seen = set()
    orbits = []
    for z in states:
        if z in seen:
            continue
        imgs = [act(el, z) for el in elements]
        seen.update(imgs)
        orbits.append(imgs)
    blocks = []
    total = 0
    for chi in chars:
        vecs = []
        for imgs in orbits:
            u = {}
            for k, y in enumerate(imgs):
                u[y] = u.get(y, 0) + chi[k]
            u = {y: v for y, v in u.items() if v}
            if u:
                vecs.append(u)
        total += len(vecs)
        where = {}
        for r, u in enumerate(vecs):
            for y, v in u.items():
                where[y] = (r, v)
        m = len(vecs)
        norms = [sum(v * v for v in u.values()) for u in vecs]
        B = [[0] * m for _ in range(m)]
        for s, u in enumerate(vecs):
            w = {}
            for y, v in u.items():
                for t, a in rows[y].items():
                    w[t] = w.get(t, 0) + v * a
            col = [0] * m
            touched = set()
            for t, a in w.items():
                hit = where.get(t)
                if hit is None:
                    # states of orbits that vanish in this character carry no isotypic weight
                    need(a == 0, "operator leaves the character subspace")
                    continue
                col[hit[0]] += hit[1] * a
                touched.add(hit[0])
            # (A-f)u_s restricted to orbit r must be exactly proportional to u_r
            for r in touched:
                nr = norms[r]
                for t, v in vecs[r].items():
                    need(w.get(t, 0) * nr == col[r] * v, "image not proportional to orbit vector")
            for r in range(m):
                B[r][s] = col[r]
        for r in range(m):
            for s in range(r):
                need(B[r][s] == B[s][r], "Gram block not symmetric")
        blocks.append(B)
    need(total == len(states), "character decomposition does not span the sector")
    return blocks


# ----------------------------------------------------------------------------------------
# exact positivity
# ----------------------------------------------------------------------------------------
def _round_div(a, b):
    q, r = divmod(a, b)
    if 2 * r >= b:
        q += 1
    return q


def _cholesky_witness(B, K, reserve):
    n = len(B)
    C = []
    for i in range(n):
        Bi = B[i]
        row = []
        for j in range(i):
            Cj = C[j]
            s = K * Bi[j] - sum(map(mul, row, Cj))
            row.append(_round_div(s, Cj[j]))
        d = K * Bi[i] - sum(map(mul, row, row)) - reserve
        if d <= 0:
            return None
        row.append(math.isqrt(d))
        C.append(row)
    return C


def _verify_witness(B, K, C):
    """R = K B - C C^T computed exactly; require R_ii > sum_{j != i} |R_ij|."""
    n = len(B)
    off = [0] * n
    diag = [0] * n
    for i in range(n):
        Ci = C[i]
        Bi = B[i]
        for j in range(i + 1):
            r = K * Bi[j] - sum(map(mul, Ci, C[j]))
            if i == j:
                diag[i] = r
            else:
                a = r if r >= 0 else -r
                off[i] += a
                off[j] += a
    return min(diag[i] - off[i] for i in range(n))


def positive_definite(B):
    n = len(B)
    need(n > 0, "empty block")
    bits = max(max(abs(B[i][i]).bit_length() for i in range(n)), 1)
    for extra in (16, 28, 48):
        K = 1 << (bits + 2 * n.bit_length() + extra)
        for shift in (3, 2, 5):
            C = _cholesky_witness(B, K, K >> shift)
            if C is None:
                continue
            margin = _verify_witness(B, K, C)
            if margin > 0:
                return True, K.bit_length() - 1
    return False, None


def exact_psd(M):
    """Exact rational symmetric elimination: PSD iff all pivots >= 0 and every zero pivot
    has an identically zero remaining row."""
    n = len(M)
    a = [[Fraction(v) for v in row] for row in M]
    for i in range(n):
        for j in range(n):
            need(a[i][j] == a[j][i], "not symmetric")
    for k in range(n):
        p = a[k][k]
        if p < 0:
            return False
        if p == 0:
            if any(a[k][j] != 0 for j in range(k + 1, n)):
                return False
            continue
        for i in range(k + 1, n):
            if a[i][k] == 0:
                continue
            r = a[i][k] / p
            for j in range(k + 1, n):
                a[i][j] -= r * a[k][j]
            a[i][k] = Fraction(0)
    return True


def full_space_matrix(support, terms, floor):
    """2^|S| matrix of A_S - f I in the computational basis of the support sites."""
    idx = {s: i for i, s in enumerate(support)}
    m = len(support)
    D = 1 << m
    M = [[0] * D for _ in range(D)]
    for z in range(D):
        M[z][z] -= floor
        for match, c in terms.items():
            y = z
            for a, b in match:
                mask = (1 << idx[a]) | (1 << idx[b])
                bb = z & mask
                if bb != 0 and bb != mask:
                    y ^= mask
            M[y][z] += c
    return M


def patch_positive(pt):
    n = len(pt["sites"])
    support = sorted({i for match in pt["terms"] for e in match for i in e})
    if len(support) <= 6:
        # spectrum of A - f on n spins equals that of A_S - f on the support (tensor with I)
        M = full_space_matrix(support, pt["terms"], pt["floor"])
        ok = exact_psd(M)
        return ok, "support=%d full exact-LDL PSD" % len(support), [len(M)], "psd"
    states = middle_states(n)
    rows = build_rows(n, pt["terms"], pt["floor"], states)
    blocks = symmetry_blocks(n, rows, pt["perms"], states)
    sizes = [len(B) for B in blocks]
    scales = []
    for B in blocks:
        ok, k = positive_definite(B)
        if not ok:
            return False, "block of size %d not certified" % len(B), sizes, "pd"
        scales.append(k)
    return True, "support=%d sector=%d K=2^%d..2^%d" % (len(support), len(states), min(scales), max(scales)), sizes, "pd"


# ----------------------------------------------------------------------------------------
# variational upper bound
# ----------------------------------------------------------------------------------------
def tile_energy(lat, couplings, tile):
    exact_fields(tile, ["lx", "ly", "sites", "amplitudes"])
    lx, ly = tile["lx"], tile["ly"]
    need(is_int(lx) and is_int(ly) and lx > 0 and ly > 0, "tile periods")
    P = period(lat)
    need(lx % P == 0 and ly % P == 0, "tile periods must be lattice translations")
    n = lx * ly
    need(n % 2 == 0 and 2 <= n <= 16, "tile area")
    need(type(tile["sites"]) is list and len(tile["sites"]) == n, "tile site count")
    sites = [tuple(int_list(s, 2)) for s in tile["sites"]]
    residue = {}
    for i, (x, y) in enumerate(sites):
        r = (x % lx, y % ly)
        need(r not in residue, "tile sites are not a transversal")
        residue[r] = i
    states = middle_states(n)
    half = len(states) // 2
    amps = int_list(tile["amplitudes"], half)
    full = (1 << n) - 1
    psi = {}
    for k in range(half):
        z = states[k]
        need(z not in psi and (full ^ z) not in psi, "complement pairing conflict")
        psi[z] = amps[k]
        psi[full ^ z] = amps[k]
    need(len(psi) == len(states), "amplitude layout")
    norm = sum(v * v for v in psi.values())
    need(norm > 0, "zero vector")
    # one-site expectation values (2 S^z and sigma^x; sigma^y vanishes for a real vector)
    mz = []
    mx = []
    for i in range(n):
        b = 1 << i
        mz.append(Fraction(sum(v * v * (1 if z & b else -1) for z, v in psi.items()), 2 * norm))
        mx.append(Fraction(sum(v * psi.get(z ^ b, 0) for z, v in psi.items()), 2 * norm))
    memo = {}

    def pair(i, k):
        key = (min(i, k), max(i, k))
        if key not in memo:
            bi, bk = 1 << i, 1 << k
            zz = 0
            fl = 0
            for z, v in psi.items():
                si = 1 if z & bi else -1
                sk = 1 if z & bk else -1
                zz += v * v * si * sk
                if si != sk:
                    fl += v * psi[z ^ bi ^ bk]
            # <S^z S^z> = zz/(4 norm), <(S^+S^- + S^-S^+)/2> = fl/(2 norm)
            memo[key] = Fraction(zz, 4 * norm) + Fraction(fl, 2 * norm)
        return memo[key]

    E = [Fraction(0), Fraction(0)]
    crossing = [0, 0]
    internal = [0, 0]
    for i, p in enumerate(sites):
        for q, f in neighbours(lat, p):
            k = residue[(q[0] % lx, q[1] % ly)]
            same = (q == sites[k])
            if same:
                e = pair(i, k)
                internal[f] += 1
            else:
                e = mz[i] * mz[k] + mx[i] * mx[k]
                crossing[f] += 1
            E[f] += e / 2
    per_site = [E[0] / n, E[1] / n]
    U = couplings[0] * per_site[0] + couplings[1] * per_site[1]
    return U, per_site, [c // 2 for c in internal], [c // 2 for c in crossing], max(abs(v) for v in mz + mx)


# ----------------------------------------------------------------------------------------
# one certificate
# ----------------------------------------------------------------------------------------
def check_certificate(args):
    cert_dir, job = args
    name = "%s_%d_%d.json" % job
    with open(os.path.join(cert_dir, name), "rb") as fh:
        raw = fh.read()
    return verify_bytes(raw, job)


def verify_bytes(raw, job):
    lat, a, b = job
    x = Fraction(a, b)
    name = "%s_%d_%d.json" % job
    out = {"name": name, "job": job, "ok": False}
    try:
        obj = strict_load(raw)
        exact_fields(obj, ["lattice", "couplings", "denominator", "identity", "patches", "e_lb", "tile", "e_ub"])
        need(obj["lattice"] == lat, "lattice label")
        names = ["J", "Jp"] if lat == "ss" else ["J1", "J2"]
        exact_fields(obj["couplings"], names)
        cpl = [rational(obj["couplings"][k]) for k in names]
        want = [x, Fraction(1)] if lat == "ss" else [Fraction(1), x]
        need(cpl == want, "couplings %r do not match file name parameter %s" % (cpl, x))
        den, ident = obj["denominator"], obj["identity"]
        need(is_int(den) and den > 0 and is_int(ident), "denominator/identity")
        e_lb, e_ub = rational(obj["e_lb"]), rational(obj["e_ub"])
        need(type(obj["patches"]) is list and len(obj["patches"]) in (1, 2), "patch list")
        patches = [decode_patch(lat, k, p) for k, p in enumerate(obj["patches"])]
        G = space_group(lat)
        need(len(G) == (8 if lat == "ss" else 12), "|G/T| = %d" % len(G))
        lower, mu, classes, nonzero = plane_identity(lat, want, patches, G)
        out["mu"] = mu
        out["classes"] = classes
        out["nonzero_classes"] = nonzero
        cand_lower = Fraction(ident + sum(p["floor"] for p in patches), den)
        need(lower == e_lb, "independent lower %s != e_lb %s" % (lower, e_lb))
        need(cand_lower == e_lb, "(identity+sum floor)/denominator != e_lb")
        U, per_site, internal, crossing, onesite = tile_energy(lat, want, obj["tile"])
        need(U == e_ub, "independent upper %s != e_ub %s" % (U, e_ub))
        need(onesite == 0, "nonzero one-site moment")
        need(lower <= U, "L > U")
        if lat == "ss" and x == Fraction(1, 2):
            need(lower == U == Fraction(-3, 8), "control point is not -3/8 = L = U")
        psd_notes = []
        block_sizes = []
        for p in patches:
            ok, note, sizes, kind = patch_positive(p)
            need(ok, "patch not positive: " + note)
            psd_notes.append(note)
            block_sizes.append(sizes)
            if kind == "pd":
                need(sorted(sizes) == sorted(p["block_sizes"]), "block sizes differ from certificate records")
        out.update(ok=True, L=lower, U=U, per_site=per_site, psd=psd_notes, blocks=block_sizes,
                   internal=internal, crossing=crossing, tile=(obj["tile"]["lx"], obj["tile"]["ly"]))
    except CheckError as exc:
        out["error"] = str(exc)
    return out


# ----------------------------------------------------------------------------------------
# continuous windows
# ----------------------------------------------------------------------------------------
def window_width(samples, lines, left, right):
    samples = sorted(samples)
    knots = {left, right}
    knots.update(s for s, _ in samples)
    for i in range(len(lines)):
        for j in range(i + 1, len(lines)):
            (a0, a1), (b0, b1) = lines[i], lines[j]
            if a1 != b1:
                knots.add((b0 - a0) / (a1 - b1))
    best = None
    for t in sorted(knots):
        if t < left or t > right:
            continue
        lo = None
        for (s0, l0), (s1, l1) in zip(samples, samples[1:]):
            if s0 <= t <= s1:
                lo = l0 + (l1 - l0) * (t - s0) / (s1 - s0)
                break
        need(lo is not None, "window outside sampled range")
        hi = min(c0 + c1 * t for c0, c1 in lines)
        need(lo <= hi, "reversed enclosure inside window")
        if best is None or hi - lo > best[0]:
            best = (hi - lo, t)
    return best


def decimal(fr, places, mode):
    scale = 10 ** places
    num = fr.numerator * scale
    den = fr.denominator
    if mode == "up":
        q = -((-num) // den)
    elif mode == "down":
        q = num // den
    else:
        q, r = divmod(num, den)
        if 2 * r >= den:
            q += 1
    sign = "-" if q < 0 else ""
    q = abs(q)
    return "%s%d.%0*d" % (sign, q // scale, places, q % scale)


def candidate_transcript(path):
    table = {}
    try:
        with open(path, "r", encoding="ascii") as fh:
            for line in fh:
                if line.startswith("PASS ") and "[" in line:
                    name = line.split()[1]
                    inner = line[line.index("[") + 1:line.index("]")]
                    lo, hi = [Fraction(s.strip()) for s in inner.split(",")]
                    table[name] = (lo, hi)
    except OSError:
        pass
    return table


def main():
    argv = sys.argv[1:]
    jobs = 4
    root = SNAP
    while argv:
        a = argv.pop(0)
        if a == "--jobs":
            jobs = int(argv.pop(0))
        elif a == "--root":
            root = argv.pop(0)
        else:
            raise SystemExit("usage: independent_spin_liquids_recheck.py [--root DIR] [--jobs N]")
    cert_dir = os.path.join(root, "certificates")
    listing = sorted(os.listdir(cert_dir))
    print("Independent recheck (zero shared code)")
    print("certificate directory roster: %d files, matches expected 14: %s"
          % (len(listing), listing == sorted("%s_%d_%d.json" % j for j in ROSTER)))
    for lat in ("ss", "tri"):
        counts = lattice_selfcheck(lat)
        G = space_group(lat)
        print("lattice %-3s bonds per cell (family0, family1) = %s, sites per cell = %d, |G/T| = %d"
              % (lat, counts, period(lat) ** 2, len(G)))
    work = [(cert_dir, j) for j in ROSTER]
    if jobs > 1:
        import multiprocessing
        with multiprocessing.get_context("fork").Pool(jobs) as pool:
            results = pool.map(check_certificate, work, chunksize=1)
    else:
        results = [check_certificate(w) for w in work]
    transcript = candidate_transcript(os.path.join(root, "verification.txt"))
    print("")
    print("| certificate | exact L | exact U | width U-L | L (7dp) | U (9dp, up) | verdict | candidate match |")
    print("|---|---|---|---|---|---|---|---|")
    passed = 0
    for r in results:
        if not r["ok"]:
            print("| %s | - | - | - | - | - | FAIL: %s | - |" % (r["name"], r["error"]))
            continue
        passed += 1
        cand = transcript.get(r["name"])
        match = "yes" if cand == (r["L"], r["U"]) else "NO"
        print("| %s | %s | %s | %s | %s | %s | PASS | %s |" % (
            r["name"], r["L"], r["U"], r["U"] - r["L"], decimal(r["L"], 7, "down"),
            decimal(r["U"], 9, "up"), match))
    print("")
    for r in results:
        if r["ok"]:
            print("detail %s: mu=%s classes=%d nonzero=%d blocks=%s psd=%s tile=%dx%d internal=%s crossing=%s"
                  % (r["name"], r["mu"], r["classes"], r["nonzero_classes"], r["blocks"],
                     "; ".join(r["psd"]), r["tile"][0], r["tile"][1], r["internal"], r["crossing"]))
    print("")
    by = {r["name"]: r for r in results if r["ok"]}
    for lat, left, right, claim in (("ss", Fraction(19, 25), Fraction(41, 50), Fraction(511831, 10 ** 7)),
                                    ("tri", Fraction(3, 50), Fraction(4, 25), Fraction(872447, 10 ** 7))):
        samples, lines = [], []
        for j in ROSTER:
            if j[0] != lat:
                continue
            r = by.get("%s_%d_%d.json" % j)
            if r is None:
                continue
            samples.append((Fraction(j[1], j[2]), r["L"]))
            e0, e1 = r["per_site"]
            lines.append((e1, e0) if lat == "ss" else (e0, e1))   # intercept, slope
        if len(samples) < 2:
            print("window %s: insufficient verified samples" % lat)
            continue
        width, at = window_width(samples, lines, left, right)
        print("window %s [%s, %s]: max width = %s (= %s) at %s; claimed < %s: %s"
              % (lat, left, right, width, decimal(width, 10, "up"), at, decimal(claim, 7, "near"),
                 "CONFIRMED" if width < claim else "REFUTED"))
    print("")
    print("RESULT %d/%d certificates independently verified" % (passed, len(results)))
    return 0 if passed == len(results) else 1


if __name__ == "__main__":
    sys.exit(main())
