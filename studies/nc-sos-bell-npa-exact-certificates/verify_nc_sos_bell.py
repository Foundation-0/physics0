#!/usr/bin/env python3
"""verify_nc_sos_bell.py -- TRUSTED zero-float verifier for exact-rational NC-SOS (NPA dual) certificates.

Pure standard library (int, fractions.Fraction, json, hashlib, ast, sys, os, pathlib, re,
collections, itertools).  No float literals, no float() calls, no true division operator, no power
operator, no assert statements: all of this is enforced by a self-audit of this very file (AST walk)
before anything else runs.

What is checked for every certificate in ./certificates (see SPEC at the bottom of this docstring):

  1. strict canonical JSON (duplicate keys, floats, NaN/Inf, booleans-as-ints, unknown / missing keys,
     non-canonical rationals such as "2/4", "-0", "+1", "01", "3/1" are all rejected; the file must be
     byte-identical to its canonical re-serialisation);
  2. the problem (letters, operator kinds, commutation / orthogonality relations, Bell / contextuality
     polynomial, equality constraints) is rebuilt from the BUILT-IN registry keyed by certificate id;
     the objective written in the certificate must coincide with the built-in one term by term;
  3. the classical (local / noncontextual) bound is recomputed by exhaustive enumeration of all
     deterministic assignments;
  4. the identity U*1 - B + sum_i [mu_i (C_i - c_i*1) + f_i C_i + C_i f_i^dagger]
     == sum_{a,b} Q_ab red(m_a^dagger m_b) (nonzero f_i only for zero-mean projections)
     is checked EXACTLY, coefficient by coefficient, after reduction to normal form in the quotient
     *-algebra (involutions X^2=1 or projectors P^2=P, orthogonality PQ=0, commutation of letters
     declared compatible).  Every rewriting step used by red() is an identity valid in every
     representation of the relations, so a zero residual is a proof; a non-canonical normal form could
     only cause a false REJECTION, never a false acceptance;
  5. Q = Q^T >= 0 by fraction-free (Bareiss) symmetric LDL^T on the integer-scaled Gram matrix: every
     pivot must be >= 0 and a zero pivot forces its whole remaining row to vanish;
  6. the exact finite-dimensional realization: every operator Hermitian, involutive / idempotent,
     declared-compatible operators commute, declared-exclusive projectors multiply to 0, implied
     last-outcome projectors are projectors, rho Hermitian with trace 1 and rho >= 0 (Bareiss LDL^T on
     the real 2d x 2d embedding), equality constraints hold exactly, and L = Tr(rho B) <= U;
  7. every claim (U, L, gap, sharpness, classical bound, constraint values, basis size, Gram rank,
     decimal expansions, SHA-256 digest of the reduced certificate data) matches the recomputation;
  8. statement / inventory binding: the id must re.fullmatch ID_RE and be in the registry; the proven
     (U, L) pair must equal the STATEMENTS table pinned in this file (a valid but weaker certificate is
     rejected); MANIFEST.json (strict canonical JSON) must list exactly the registry ids in sorted order
     with file name, SHA-256 of the certificate bytes, family, NPA level and the pinned (U, L).
  Every decoded JSON string must be printable ASCII (0x20..0x7e): this rejects control characters and
  escaped lone UTF-16 surrogates, which pass both the pure-ASCII byte check and canonical re-serialisation.
  Rationals and ids are matched with re.fullmatch (never re.match): '-0', '1\\n', ' 1', '1_000' all fail.

Consequence of 4+5: for every state and every operators satisfying the relations, in a Hilbert space
of any dimension, <B> <= U (whenever the equality constraints <C_i> = c_i hold).
"""
import ast
import hashlib
import json
import os
import re
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path

HERE = Path(os.path.abspath(__file__)).parent
CERT_DIR = HERE.joinpath("certificates")
SCHEMA = "nc-sos-bell-cert/v1"
DECIMAL_DIGITS = 15
NOVELTY_TAGS = ("N0",)  # release policy: all 24 certificates are tagged N0 (see PRIOR_ART_NC_SOS_BELL.md)


class CertError(Exception):
    """Raised on any rejection."""


def need(cond, msg):
    if not cond:
        raise CertError(msg)


# ----------------------------------------------------------------------------------------------
# 0. self audit
# ----------------------------------------------------------------------------------------------
ALLOWED_IMPORTS = frozenset(["ast", "hashlib", "json", "os", "re", "sys", "fractions", "itertools",
                             "pathlib", "collections"])
FORBIDDEN_NAMES = frozenset(["float", "complex", "eval", "exec", "compile", "__import__", "math",
                             "decimal", "numpy", "pow"])


def self_audit(path=None, source=None):
    if source is None:
        source = Path(path if path is not None else os.path.abspath(__file__)).read_text(encoding="utf-8")
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return ["source does not parse"]
    bad = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and type(node.value) not in (int, str, bool, bytes, type(None)):
            bad.append("non-integer numeric literal at line %d" % node.lineno)
        if isinstance(node, (ast.BinOp, ast.AugAssign)):
            if isinstance(node.op, ast.Div):
                bad.append("true division at line %d" % node.lineno)
            if isinstance(node.op, ast.Pow):
                bad.append("power operator at line %d" % node.lineno)
        if isinstance(node, ast.Assert):
            bad.append("assert at line %d" % node.lineno)
        if isinstance(node, ast.Import):
            for a in node.names:
                if a.name.split(".")[0] not in ALLOWED_IMPORTS:
                    bad.append("import %s at line %d" % (a.name, node.lineno))
        if isinstance(node, ast.ImportFrom):
            if node.level != 0 or (node.module or "").split(".")[0] not in ALLOWED_IMPORTS:
                bad.append("from-import %s at line %d" % (node.module, node.lineno))
        if isinstance(node, ast.Name) and node.id in FORBIDDEN_NAMES:
            bad.append("forbidden name %s at line %d" % (node.id, node.lineno))
        if isinstance(node, ast.Attribute) and node.attr in ("__truediv__", "__rtruediv__", "__pow__",
                                                              "__rpow__", "__float__"):
            bad.append("forbidden attribute %s at line %d" % (node.attr, node.lineno))
    return bad


# ----------------------------------------------------------------------------------------------
# 1. strict JSON and canonical rationals
# ----------------------------------------------------------------------------------------------
RAT_RE = re.compile(r"-?(0|[1-9][0-9]*)(/[1-9][0-9]*)?", re.ASCII)
ID_RE = re.compile(r"[ABC][0-9]{2}_[A-Za-z0-9_]{1,60}", re.ASCII)
HEX64_RE = re.compile(r"[0-9a-f]{64}", re.ASCII)


def _check_strings(obj, depth=0):
    """Every string (keys included) must be printable ASCII 0x20..0x7e: rejects control characters and
    escaped non-ASCII code points, in particular unpaired UTF-16 surrogates written as \\udXXX escapes
    (which survive both the pure-ASCII check and the canonical re-serialisation)."""
    need(depth <= 64, "JSON nesting too deep")
    if type(obj) is str:
        for ch in obj:
            o = ord(ch)
            need(0x20 <= o <= 0x7e, "non-printable or non-ASCII code point U+%04X in string" % o)
    elif type(obj) is dict:
        for k, v in obj.items():
            _check_strings(k, depth + 1)
            _check_strings(v, depth + 1)
    elif type(obj) is list:
        for v in obj:
            _check_strings(v, depth + 1)


def _pairs_no_dupes(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            raise CertError("duplicate JSON key %r" % (k,))
        out[k] = v
    return out


def _reject_float(s):
    raise CertError("float literal %r in JSON" % (s,))


def _reject_constant(s):
    raise CertError("non-finite constant %r in JSON" % (s,))


def canonical_dumps(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True) + "\n"


def strict_load(raw):
    need(type(raw) is bytes, "raw certificate must be bytes")
    try:
        text = raw.decode("ascii")
    except UnicodeDecodeError:
        raise CertError("certificate is not pure ASCII")
    try:
        obj = json.loads(text, object_pairs_hook=_pairs_no_dupes, parse_float=_reject_float,
                         parse_constant=_reject_constant)
    except CertError:
        raise
    except ValueError as exc:
        raise CertError("malformed JSON: %s" % (exc,))
    need(canonical_dumps(obj) == text, "file is not in canonical JSON form")
    _check_strings(obj)
    return obj


def rat(s):
    """Parse a canonical rational string 'p' or 'p/q' (lowest terms, q>1, no -0)."""
    need(type(s) is str, "rational must be a string, got %r" % (type(s).__name__,))
    need(RAT_RE.fullmatch(s) is not None, "malformed rational %r" % (s,))
    if "/" in s:
        p, q = s.split("/")
        x = Fraction(int(p), int(q))
    else:
        x = Fraction(int(s))
    need(str(x) == s, "non-canonical rational %r (canonical %s)" % (s, x))
    return x


def rstr(x):
    return str(Fraction(x))


def an_int(v, lo=None, hi=None):
    need(type(v) is int, "expected integer, got %r" % (type(v).__name__,))
    need(lo is None or v >= lo, "integer %d below %d" % (v, lo if lo is not None else 0))
    need(hi is None or v <= hi, "integer %d above %d" % (v, hi if hi is not None else 0))
    return v


def a_str(v):
    need(type(v) is str, "expected string")
    return v


def a_list(v):
    need(type(v) is list, "expected list")
    return v


def a_dict(v, keys):
    need(type(v) is dict, "expected object")
    need(set(v.keys()) == set(keys), "object keys %s != expected %s" % (sorted(v.keys()), sorted(keys)))
    return v


def decimal_str(x, digits=DECIMAL_DIGITS):
    """Exact truncation (toward -infinity) of a rational to `digits` decimals, integer arithmetic only."""
    x = Fraction(x)
    scale = 1
    for _ in range(digits):
        scale *= 10
    n = (x.numerator * scale) // x.denominator
    sign = "-" if n < 0 else ""
    n = -n if n < 0 else n
    ip, fp = divmod(n, scale)
    return "%s%d.%s" % (sign, ip, str(fp).rjust(digits, "0"))


# ----------------------------------------------------------------------------------------------
# 2. quotient *-algebra: words, normal forms, polynomials
# ----------------------------------------------------------------------------------------------
class Algebra:
    """Letters are Hermitian; kind 'inv' (X^2 = 1) or 'proj' (P^2 = P).  comm[a][b] True iff the two
    letters are declared to commute; orth[a][b] True iff P_a P_b = 0 (implies commutation)."""

    def __init__(self, letters, kinds, commuting_pairs, orthogonal_pairs):
        self.names = list(letters)
        self.index = {}
        for i, n in enumerate(self.names):
            need(n not in self.index, "duplicate letter")
            self.index[n] = i
        self.kind = list(kinds)
        n = len(self.names)
        self.comm = [[False] * n for _ in range(n)]
        self.orth = [[False] * n for _ in range(n)]
        for a, b in commuting_pairs:
            i, j = self.index[a], self.index[b]
            need(i != j, "self-commutation pair")
            self.comm[i][j] = self.comm[j][i] = True
        for a, b in orthogonal_pairs:
            i, j = self.index[a], self.index[b]
            need(i != j and self.kind[i] == "proj" and self.kind[j] == "proj", "bad orthogonal pair")
            self.orth[i][j] = self.orth[j][i] = True
            self.comm[i][j] = self.comm[j][i] = True
        self._cache = {}

    def reduce(self, word):
        """Return the normal form (tuple) of a word, or None if it reduces to 0."""
        word = tuple(word)
        hit = self._cache.get(word, 0)
        if hit != 0:
            return hit
        res = self._reduce(word)
        self._cache[word] = res
        return res

    def _reduce(self, word):
        w = list(word)
        comm = self.comm
        while True:
            act = None
            n = len(w)
            for j in range(n):
                below = []
                b = w[j]
                for i in range(j - 1, -1, -1):
                    a = w[i]
                    free = True
                    for c in below:
                        if not comm[a][c]:
                            free = False
                            break
                    if free:
                        if a == b:
                            act = ("merge", i, j)
                            break
                        if self.orth[a][b]:
                            return None
                    if (not comm[a][b]) or (not free):
                        below.append(a)
                if act is not None:
                    break
            if act is None:
                break
            _, i, j = act
            if self.kind[w[i]] == "proj":
                del w[j]
            else:
                del w[j]
                del w[i]
        # lexicographically least linearisation of the trace (Anisimov-Knuth normal form)
        rest = w
        out = []
        while rest:
            best = None
            for k in range(len(rest)):
                x = rest[k]
                ok = True
                for y in rest[:k]:
                    if x == y or not comm[x][y]:
                        ok = False
                        break
                if ok and (best is None or x < rest[best]):
                    best = k
            out.append(rest[best])
            rest = rest[:best] + rest[best + 1:]
        return tuple(out)

    def adjoint(self, word):
        return self.reduce(tuple(reversed(word)))

    def parse_word(self, names):
        a_list(names)
        out = []
        for nm in names:
            a_str(nm)
            need(nm in self.index, "unknown letter %r" % (nm,))
            out.append(self.index[nm])
        return tuple(out)

    def word_names(self, word):
        return [self.names[i] for i in word]


def padd(p, w, c):
    if w is None or c == 0:
        return
    v = p.get(w, 0) + c
    if v == 0:
        p.pop(w, None)
    else:
        p[w] = v


def pmul(alg, p, q):
    out = {}
    for w1, c1 in p.items():
        for w2, c2 in q.items():
            padd(out, alg.reduce(w1 + w2), c1 * c2)
    return out


def plin(*terms):
    out = {}
    for c, p in terms:
        for w, v in p.items():
            padd(out, w, Fraction(c) * v)
    return out


def pconst(c):
    return {(): Fraction(c)} if c != 0 else {}


def pletter(alg, name):
    return {(alg.index[name],): Fraction(1)}


def pprod(alg, factors):
    out = pconst(1)
    for f in factors:
        out = pmul(alg, out, f)
    return out


# ----------------------------------------------------------------------------------------------
# 3. built-in problem registry
# ----------------------------------------------------------------------------------------------
def bell_algebra(parties, extra_orth=()):
    """parties: list of lists of (name, kind); letters of different parties commute."""
    letters, kinds, comm = [], [], []
    for pi, party in enumerate(parties):
        for (n, k) in party:
            letters.append(n)
            kinds.append(k)
    for pi, party in enumerate(parties):
        for pj, other in enumerate(parties):
            if pi < pj:
                for (n1, _) in party:
                    for (n2, _) in other:
                        comm.append((n1, n2))
    return Algebra(letters, kinds, comm, extra_orth)


def _inv_party(prefix, settings):
    return [("%s%d" % (prefix, x), "inv") for x in settings]


def _chsh(alg):
    L = lambda n: pletter(alg, n)
    return plin((1, pmul(alg, L("A0"), L("B0"))), (1, pmul(alg, L("A0"), L("B1"))),
                (1, pmul(alg, L("A1"), L("B0"))), (-1, pmul(alg, L("A1"), L("B1"))))


def prob_chsh(params):
    alg = bell_algebra([_inv_party("A", (0, 1)), _inv_party("B", (0, 1))])
    return dict(alg=alg, objective=_chsh(alg), constraints=[], groups=[],
                classical_target="objective", desc="CHSH: A0B0 + A0B1 + A1B0 - A1B1")


def prob_tilted(params):
    alpha = rat(params["alpha"])
    alg = bell_algebra([_inv_party("A", (0, 1)), _inv_party("B", (0, 1))])
    obj = plin((alpha, pletter(alg, "A0")), (1, _chsh(alg)))
    return dict(alg=alg, objective=obj, constraints=[], groups=[], classical_target="objective",
                desc="tilted CHSH: alpha*A0 + A0B0 + A0B1 + A1B0 - A1B1, alpha=%s" % rstr(alpha))


def _tripartite_inv():
    return bell_algebra([_inv_party("A", (0, 1)), _inv_party("B", (0, 1)), _inv_party("C", (0, 1))])


def _corr_poly(alg, terms):
    out = {}
    for c, names in terms:
        p = pprod(alg, [pletter(alg, n) for n in names])
        for w, v in p.items():
            padd(out, w, Fraction(c) * v)
    return out


def prob_mermin3(params):
    alg = _tripartite_inv()
    obj = _corr_poly(alg, [(1, ("A0", "B0", "C0")), (-1, ("A0", "B1", "C1")), (-1, ("A1", "B0", "C1")),
                           (-1, ("A1", "B1", "C0"))])
    return dict(alg=alg, objective=obj, constraints=[], groups=[], classical_target="objective",
                desc="Mermin-3: A0B0C0 - A0B1C1 - A1B0C1 - A1B1C0")


def prob_svetlichny3(params):
    alg = _tripartite_inv()
    terms = []
    for x, y, z in product((0, 1), repeat=3):
        s = -1 if (x * y + y * z + z * x) % 2 == 1 else 1   # standard Svetlichny sign pattern
        terms.append((s, ("A%d" % x, "B%d" % y, "C%d" % z)))
    obj = _corr_poly(alg, terms)
    return dict(alg=alg, objective=obj, constraints=[], groups=[], classical_target="objective",
                desc="Svetlichny-3: sum_xyz (-1)^(xy+yz+zx) AxByCz")


def prob_gyni3(params):
    parties = [[("%s%d" % (p, x), "proj") for x in (0, 1)] for p in ("A", "B", "C")]
    alg = bell_algebra(parties)
    one = pconst(1)
    obj = {}
    for x in product((0, 1), repeat=3):
        if (x[0] + x[1] + x[2]) % 2 != 0:
            continue
        want = (x[1], x[2], x[0])          # a_i must equal the neighbour's input x_{i+1}
        facs = []
        for i, p in enumerate(("A", "B", "C")):
            P = pletter(alg, "%s%d" % (p, x[i]))   # projector onto outcome 0 for input x_i
            facs.append(P if want[i] == 0 else plin((1, one), (-1, P)))
        for w, v in pprod(alg, facs).items():
            padd(obj, w, Fraction(1, 4) * v)
    return dict(alg=alg, objective=obj, constraints=[], groups=[], classical_target="objective",
                desc="GYNI-3: (1/4) sum_{x1+x2+x3 even} P(a1=x2,a2=x3,a3=x1|x)")


def prob_peres_mermin(params):
    names = ["M%d%d" % (i, j) for i in (1, 2, 3) for j in (1, 2, 3)]
    comm = []
    for i in (1, 2, 3):
        for j in (1, 2, 3):
            for k in (1, 2, 3):
                if j < k:
                    comm.append(("M%d%d" % (i, j), "M%d%d" % (i, k)))   # same row
                    comm.append(("M%d%d" % (j, i), "M%d%d" % (k, i)))   # same column
    alg = Algebra(names, ["inv"] * 9, comm, [])
    terms = []
    for i in (1, 2, 3):
        terms.append((1, tuple("M%d%d" % (i, j) for j in (1, 2, 3))))
    for j in (1, 2, 3):
        terms.append((-1 if j == 3 else 1, tuple("M%d%d" % (i, j) for i in (1, 2, 3))))
    obj = _corr_poly(alg, terms)
    return dict(alg=alg, objective=obj, constraints=[], groups=[], classical_target="objective",
                desc="Peres-Mermin square: R1+R2+R3+C1+C2-C3 (rows/columns = products of compatible observables)")


def prob_kcbs(params):
    names = ["P%d" % i for i in range(5)]
    orth = [("P%d" % i, "P%d" % ((i + 1) % 5)) for i in range(5)]
    alg = Algebra(names, ["proj"] * 5, [], orth)
    obj = plin(*[(1, pletter(alg, n)) for n in names])
    return dict(alg=alg, objective=obj, constraints=[], groups=[], classical_target="objective",
                desc="KCBS pentagon: P0+P1+P2+P3+P4 with P_i P_(i+1) = 0")


def prob_elegant(params):
    alg = bell_algebra([_inv_party("A", (1, 2, 3)), _inv_party("B", (1, 2, 3, 4))])
    signs = {1: (1, 1, -1, -1), 2: (1, -1, 1, -1), 3: (1, -1, -1, 1)}
    terms = []
    for x in (1, 2, 3):
        for y in (1, 2, 3, 4):
            terms.append((signs[x][y - 1], ("A%d" % x, "B%d" % y)))
    obj = _corr_poly(alg, terms)
    return dict(alg=alg, objective=obj, constraints=[], groups=[], classical_target="objective",
                desc="Gisin elegant Bell: A1(B1+B2-B3-B4)+A2(B1-B2+B3-B4)+A3(B1-B2-B3+B4)")


def prob_hardy(params):
    alg = bell_algebra([[("A0", "proj"), ("A1", "proj")], [("B0", "proj"), ("B1", "proj")]])
    L = lambda n: pletter(alg, n)
    one = pconst(1)
    obj = pmul(alg, L("A0"), L("B0"))                                   # P(A0=0,B0=0)
    z1 = pmul(alg, L("A0"), plin((1, one), (-1, L("B1"))))             # P(A0=0,B1=1)
    z2 = pmul(alg, plin((1, one), (-1, L("A1"))), L("B0"))             # P(A1=1,B0=0)
    z3 = pmul(alg, L("A1"), L("B1"))                                    # P(A1=0,B1=0)
    cons = [("P(A0=0,B1=1)", z1, Fraction(0)), ("P(A1=1,B0=0)", z2, Fraction(0)),
            ("P(A1=0,B1=0)", z3, Fraction(0))]
    return dict(alg=alg, objective=obj, constraints=cons, groups=[], classical_target="objective",
                desc="Hardy: maximise P(A0=0,B0=0) s.t. P(A0=0,B1=1)=P(A1=1,B0=0)=P(A1=0,B1=0)=0")


def prob_chained(params):
    N = params["N"]
    alg = bell_algebra([_inv_party("A", range(N)), _inv_party("B", range(N))])
    terms = []
    for k in range(N):
        terms.append((1, ("A%d" % k, "B%d" % k)))
        if k + 1 < N:
            terms.append((1, ("A%d" % (k + 1), "B%d" % k)))
        else:
            terms.append((-1, ("A0", "B%d" % k)))
    obj = _corr_poly(alg, terms)
    return dict(alg=alg, objective=obj, constraints=[], groups=[], classical_target="objective",
                desc="Braunstein-Caves chained N=%d: sum_k AkBk + sum_{k<N-1} A(k+1)Bk - A0B(N-1)" % N)


def prob_i3322(params):
    alg = bell_algebra([[("A1", "proj"), ("A2", "proj"), ("A3", "proj")],
                        [("B1", "proj"), ("B2", "proj"), ("B3", "proj")]])
    L = lambda n: pletter(alg, n)
    # Collins-Gisin 2004 table: marginals A:(-1,0,0), B:(-2,-1,0); correlations
    # [[1,1,1],[1,1,-1],[1,-1,0]].  (The brief's variant with the A1B3, A2B3, A3B1, A3B2 signs flipped
    # has local bound 2, not 0; see PRIOR_ART_NC_SOS_BELL.md.)
    terms = [(-1, ("A1",)), (-2, ("B1",)), (-1, ("B2",)),
             (1, ("A1", "B1")), (1, ("A1", "B2")), (1, ("A2", "B1")), (1, ("A2", "B2")),
             (1, ("A1", "B3")), (-1, ("A2", "B3")), (1, ("A3", "B1")), (-1, ("A3", "B2"))]
    obj = _corr_poly(alg, terms)
    return dict(alg=alg, objective=obj, constraints=[], groups=[], classical_target="objective",
                desc="I3322 (Collins-Gisin projector form): -A1-2B1-B2+A1B1+A1B2+A1B3+A2B1+A2B2-A2B3+A3B1-A3B2")


def _cg_party(prefix, nset, d):
    letters = []
    orth = []
    groups = []
    for x in range(nset):
        g = ["%s%d_%d" % (prefix, x, a) for a in range(d - 1)]
        groups.append(g)
        for a in g:
            letters.append((a, "proj"))
        for i in range(len(g)):
            for j in range(i + 1, len(g)):
                orth.append((g[i], g[j]))
    return letters, orth, groups


def _cg_proj(alg, prefix, x, a, d):
    """Projector onto outcome a of setting x; the last outcome is 1 - sum of the others."""
    if a < d - 1:
        return pletter(alg, "%s%d_%d" % (prefix, x, a))
    return plin((1, pconst(1)), *[(-1, pletter(alg, "%s%d_%d" % (prefix, x, b))) for b in range(d - 1)])


def prob_cglmp(params):
    d = params["d"]
    la, oa, ga = _cg_party("A", 2, d)
    lb, ob, gb = _cg_party("B", 2, d)
    alg = bell_algebra([la, lb], extra_orth=oa + ob)

    def prob_eq(x, y, shift, a_first):
        # sum over outcomes of P(A_x = B_y + shift) if a_first, else P(B_y = A_x + shift)   (mod d)
        out = {}
        for a in range(d):
            for b in range(d):
                ok = ((a - b - shift) % d == 0) if a_first else ((b - a - shift) % d == 0)
                if ok:
                    p = pmul(alg, _cg_proj(alg, "A", x, a, d), _cg_proj(alg, "B", y, b, d))
                    for w, v in p.items():
                        padd(out, w, v)
        return out

    obj = {}
    for k in range(d // 2):
        wk = Fraction(d - 1 - 2 * k, d - 1)
        plus = [prob_eq(0, 0, k, True), prob_eq(1, 0, k + 1, False), prob_eq(1, 1, k, True),
                prob_eq(0, 1, k, False)]
        minus = [prob_eq(0, 0, -k - 1, True), prob_eq(1, 0, -k, False), prob_eq(1, 1, -k - 1, True),
                 prob_eq(0, 1, -k - 1, False)]
        for p in plus:
            for w, v in p.items():
                padd(obj, w, wk * v)
        for p in minus:
            for w, v in p.items():
                padd(obj, w, -wk * v)
    return dict(alg=alg, objective=obj, constraints=[], groups=ga + gb, classical_target="objective",
                desc="CGLMP I_%d (settings 0,1 = CGLMP 1,2; outcome d-1 eliminated, Collins-Gisin projectors)" % d)


I4422_TABLE = None   # filled below (Collins-Gisin table form)


def prob_i4422(params):
    alg = bell_algebra([[("A%d" % x, "proj") for x in (1, 2, 3, 4)],
                        [("B%d" % y, "proj") for y in (1, 2, 3, 4)]])
    ma, mb, corr = I4422_TABLE
    terms = []
    for x in range(4):
        if ma[x] != 0:
            terms.append((ma[x], ("A%d" % (x + 1),)))
    for y in range(4):
        if mb[y] != 0:
            terms.append((mb[y], ("B%d" % (y + 1),)))
    for x in range(4):
        for y in range(4):
            if corr[x][y] != 0:
                terms.append((corr[x][y], ("A%d" % (x + 1), "B%d" % (y + 1))))
    obj = _corr_poly(alg, terms)
    return dict(alg=alg, objective=obj, constraints=[], groups=[], classical_target="objective",
                desc="I4422 (Collins-Gisin projector table, Brunner-Gisin 2008 numbering)")


def prob_di_guess(params):
    s = rat(params["s"])
    alg = bell_algebra([_inv_party("A", (0, 1)), _inv_party("B", (0, 1)), [("E", "proj")]])
    L = lambda n: pletter(alg, n)
    one = pconst(1)
    pa0 = plin((Fraction(1, 2), one), (Fraction(1, 2), L("A0")))      # P(A0 = +1) projector
    pa1 = plin((Fraction(1, 2), one), (Fraction(-1, 2), L("A0")))
    e1 = plin((1, one), (-1, L("E")))
    obj = plin((1, pmul(alg, pa0, L("E"))), (1, pmul(alg, pa1, e1)))
    cons = [("CHSH", _chsh(alg), s)]
    return dict(alg=alg, objective=obj, constraints=cons, groups=[], classical_target="constraint0",
                desc="DI guessing probability of A0 by a commuting projective Eve E, given <CHSH> = s = %s;"
                     " objective P(A0=+1,E=1)+P(A0=-1,E=0) (E=1 <-> guess '+1')" % rstr(s))


PROBLEMS = {
    "CHSH": prob_chsh, "tilted_CHSH": prob_tilted, "Mermin3": prob_mermin3, "Svetlichny3": prob_svetlichny3,
    "GYNI3": prob_gyni3, "PeresMermin": prob_peres_mermin, "KCBS": prob_kcbs, "Elegant": prob_elegant,
    "Hardy": prob_hardy, "Chained": prob_chained, "I3322": prob_i3322, "CGLMP": prob_cglmp,
    "I4422": prob_i4422, "DI_guess_CHSH": prob_di_guess,
}

# certificate id -> (problem name, params, family, NPA level label)
REGISTRY = {}


def build_problem(name, params):
    need(name in PROBLEMS, "unknown problem %r" % (name,))
    return PROBLEMS[name](params)


# ----------------------------------------------------------------------------------------------
# 4. exact linear algebra
# ----------------------------------------------------------------------------------------------
def lcm(a, b):
    x, y = a, b
    while y:
        x, y = y, x % y
    return a // x * b


def bareiss_psd(M):
    """Fraction-free symmetric elimination on an integer symmetric matrix (list of lists, copied).
    Returns (is_psd, rank, message).  Pivot k of Bareiss equals det of the leading principal minor on
    the chosen pivot set, so LDL^T pivot d_k = p_k // p_prev has the sign of p_k (p_prev > 0)."""
    n = len(M)
    A = [list(r) for r in M]
    for i in range(n):
        for j in range(i):
            if A[i][j] != A[j][i]:
                return False, 0, "not symmetric"
    prev = 1
    rank = 0
    alive = list(range(n))
    for step in range(n):
        k = alive[0]
        alive = alive[1:]
        p = A[k][k]
        if p < 0:
            return False, rank, "negative pivot at index %d" % k
        if p == 0:
            for j in alive:
                if A[k][j] != 0:
                    return False, rank, "zero pivot with nonzero row at index %d" % k
            continue
        rank += 1
        for i in alive:
            aik = A[i][k]
            row = A[i]
            for j in alive:
                if j < i:
                    continue
                num = p * row[j] - aik * A[k][j]
                q, r = divmod(num, prev)
                if r != 0:
                    return False, rank, "Bareiss exactness failure"
                row[j] = q
                if j != i:
                    A[j][i] = q
        prev = p
    return True, rank, "ok"


def rational_psd(Q):
    """Q: list of lists of Fractions (symmetric). Scale by common denominator and run Bareiss."""
    D = 1
    for r in Q:
        for x in r:
            D = lcm(D, x.denominator)
    M = [[(x.numerator * (D // x.denominator)) for x in r] for r in Q]
    return bareiss_psd(M)


# Gaussian-rational dense matrices: pair (re, im) of lists of lists of Fractions
def cm_zero(d):
    return ([[Fraction(0)] * d for _ in range(d)], [[Fraction(0)] * d for _ in range(d)])


def cm_eye(d):
    Z = cm_zero(d)
    for i in range(d):
        Z[0][i][i] = Fraction(1)
    return Z


def _rmul(A, B):
    n = len(A)
    m = len(B[0])
    kk = len(B)
    out = []
    for i in range(n):
        Ai = A[i]
        row = []
        for j in range(m):
            s = Fraction(0)
            for k in range(kk):
                a = Ai[k]
                if a:
                    b = B[k][j]
                    if b:
                        s += a * b
            row.append(s)
        out.append(row)
    return out


def _is_zero(A):
    for r in A:
        for x in r:
            if x:
                return False
    return True


def _radd(A, B, sb=1):
    return [[a + sb * b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def cm_mul(X, Y):
    ar, ai = X
    br, bi = Y
    zi_a, zi_b = _is_zero(ai), _is_zero(bi)
    rr = _rmul(ar, br)
    if not (zi_a or zi_b):
        rr = _radd(rr, _rmul(ai, bi), -1)
    d = len(ar)
    ii = [[Fraction(0)] * len(br[0]) for _ in range(d)]
    if not zi_b:
        ii = _radd(ii, _rmul(ar, bi))
    if not zi_a:
        ii = _radd(ii, _rmul(ai, br))
    return (rr, ii)


def cm_add(X, Y, c=1):
    c = Fraction(c)
    return (_radd(X[0], [[c * x for x in r] for r in Y[0]]), _radd(X[1], [[c * x for x in r] for r in Y[1]]))


def cm_eq(X, Y):
    return X[0] == Y[0] and X[1] == Y[1]


def cm_adj(X):
    re_, im_ = X
    d = len(re_)
    return ([[re_[j][i] for j in range(d)] for i in range(d)], [[-im_[j][i] for j in range(d)] for i in range(d)])


def cm_trace(X):
    d = len(X[0])
    return (sum((X[0][i][i] for i in range(d)), Fraction(0)), sum((X[1][i][i] for i in range(d)), Fraction(0)))


def cm_trace_prod(X, Y):
    """Tr(X Y) without forming the product."""
    d = len(X[0])
    tr, ti = Fraction(0), Fraction(0)
    xr, xi = X
    yr, yi = Y
    for i in range(d):
        for k in range(d):
            a, b = xr[i][k], xi[i][k]
            if a or b:
                c, e = yr[k][i], yi[k][i]
                tr += a * c - b * e
                ti += a * e + b * c
    return tr, ti


def parse_cmatrix(obj, d):
    a_dict(obj, ("re", "im"))
    out = []
    for part in ("re", "im"):
        rows = a_list(obj[part])
        need(len(rows) == d, "matrix has wrong number of rows")
        M = []
        for r in rows:
            a_list(r)
            need(len(r) == d, "matrix row has wrong length")
            M.append([rat(x) for x in r])
        out.append(M)
    return (out[0], out[1])


def hermitian_psd(X):
    """PSD test of a Hermitian Gaussian-rational matrix through the real symmetric embedding
    [[R, -I], [I, R]] (which is PSD iff X is)."""
    R, I = X
    d = len(R)
    E = [[Fraction(0)] * (2 * d) for _ in range(2 * d)]
    for i in range(d):
        for j in range(d):
            E[i][j] = R[i][j]
            E[i + d][j + d] = R[i][j]
            E[i][j + d] = -I[i][j]
            E[i + d][j] = I[i][j]
    return rational_psd(E)


# ----------------------------------------------------------------------------------------------
# 5. certificate verification
# ----------------------------------------------------------------------------------------------
TOP_KEYS = ("schema", "id", "problem", "family", "npa_level", "objective", "constraints", "upper_bound",
            "multipliers", "ideal_multipliers", "basis", "gram", "realization", "reference", "claims",
            "novelty", "notes")
CLAIM_KEYS = ("upper_bound", "upper_bound_decimal", "lower_bound", "lower_bound_decimal", "gap",
              "gap_decimal", "sharp", "classical_bound", "constraint_values", "basis_size", "gram_rank",
              "gram_nonzeros", "reference_check", "reduced_digest")


def poly_to_json(alg, p):
    items = sorted(p.items(), key=lambda t: (len(t[0]), t[0]))
    return [[alg.word_names(w), rstr(c)] for w, c in items]


def poly_from_json(alg, obj):
    a_list(obj)
    out = {}
    seen = set()
    for t in obj:
        a_list(t)
        need(len(t) == 2, "polynomial term must be [word, coeff]")
        w = alg.parse_word(t[0])
        nf = alg.reduce(w)
        need(nf == w, "polynomial word not in normal form")
        need(w not in seen, "duplicate polynomial word")
        seen.add(w)
        c = rat(t[1])
        need(c != 0, "explicit zero coefficient")
        out[w] = c
    return out


def eval_classical(prob):
    """Exhaustive deterministic (commutative, consistent) assignments.  inv -> +-1, proj -> 0/1 with
    declared-orthogonal projectors never simultaneously 1.  Returns the max of the classical target
    over assignments satisfying all equality constraints (None if no assignment satisfies them)."""
    alg = prob["alg"]
    n = len(alg.names)
    if prob["classical_target"] == "objective":
        target, cons = prob["objective"], prob["constraints"]
    else:
        target, cons = prob["constraints"][0][1], []
    choices = [(-1, 1) if alg.kind[i] == "inv" else (0, 1) for i in range(n)]
    best = None
    count = 0
    for vals in product(*choices):
        bad = False
        for i in range(n):
            if vals[i] == 1 and alg.kind[i] == "proj":
                for j in range(i + 1, n):
                    if alg.orth[i][j] and vals[j] == 1:
                        bad = True
        if bad:
            continue
        count += 1

        def ev(p):
            s = Fraction(0)
            for w, c in p.items():
                t = c
                for l in w:
                    t *= vals[l]
                s += t
            return s
        if any(ev(cp) != cv for (_, cp, cv) in cons):
            continue
        v = ev(target)
        if best is None or v > best:
            best = v
    return best, count


def reduced_digest(cid, U, mults, ideals, basis_nf, gram_entries, alg):
    h = hashlib.sha256()
    payload = {"id": cid, "U": rstr(U), "mu": [rstr(m) for m in mults],
               "ideal": [poly_to_json(alg, f) for f in ideals],
               "basis": [alg.word_names(w) for w in basis_nf],
               "gram": [[i, j, rstr(v)] for (i, j, v) in gram_entries]}
    h.update(canonical_dumps(payload).encode("ascii"))
    return h.hexdigest()


def cmp_a_csqrt(x, a, c, r):
    """sign of x - (a + c*sqrt(r)) for rationals, c > 0, r >= 0."""
    y = x - a
    if y < 0:
        return -1
    yy = y * y
    cr = c * c * r
    return (yy > cr) - (yy < cr)


def cmp_ref(x, ref):
    kind = ref["kind"]
    if kind == "rational":
        v = rat(ref["value"])
        return (x > v) - (x < v)
    if kind == "sqrt":
        a, c, r = rat(ref["a"]), rat(ref["c"]), rat(ref["r"])
        need(c > 0 and r >= 0, "bad sqrt reference")
        return cmp_a_csqrt(x, a, c, r)
    if kind == "nested_sqrt":
        p, q, r = rat(ref["p"]), rat(ref["q"]), rat(ref["r"])
        need(q > 0 and r >= 0 and p >= 0, "bad nested sqrt reference")
        if x < 0:
            return -1
        return cmp_a_csqrt(x * x, p, q, r)
    raise CertError("unknown reference kind")


REF_KEYS = {"rational": ("kind", "label", "value", "tolerance"),
            "sqrt": ("kind", "label", "a", "c", "r", "tolerance"),
            "nested_sqrt": ("kind", "label", "p", "q", "r", "tolerance")}


def check_reference(ref, U, L):
    if ref is None:
        return None
    need(type(ref) is dict and ref.get("kind") in REF_KEYS, "bad reference object")
    a_dict(ref, REF_KEYS[ref["kind"]])
    a_str(ref["label"])
    tol = rat(ref["tolerance"])
    need(tol >= 0, "negative tolerance")
    need(cmp_ref(L, ref) <= 0, "realization value exceeds the analytic reference")
    need(cmp_ref(U, ref) >= 0, "upper bound below the analytic reference")
    need(cmp_ref(U - tol, ref) <= 0, "upper bound further than tolerance from the analytic reference")
    return "L <= %s <= U <= %s + %s" % (ref["label"], ref["label"], rstr(tol))


def expected_reference(cid):
    """Bind the claimed reference, including its label and tolerance."""
    problem = REGISTRY[cid][0]
    exact_labels = {"tilted_CHSH": "sqrt(8+2*alpha^2)", "Mermin3": "4", "GYNI3": "1/4",
                    "PeresMermin": "6", "DI_guess_CHSH": "1/2+sqrt(2-s^2/4)/2"}
    if problem in exact_labels:
        return dict(kind="rational", value=STATEMENTS[cid][0], label=exact_labels[problem], tolerance="0")
    key = cid[:3]
    tol = "1/10000000000"
    if key == "A12":
        return dict(kind="nested_sqrt", label="8*cos(pi/8)", p="32", q="16", r="2", tolerance=tol)
    if key in ("B04", "B05"):
        return dict(kind="sqrt", label="1+sqrt(11/3)", a="1", c="1", r="11/3", tolerance="1/10000000")
    roots = {"A01": ("2*sqrt(2)", "0", "2", "2"), "A05": ("4*sqrt(2)", "0", "4", "2"),
             "A08": ("sqrt(5)", "0", "1", "5"), "A09": ("4*sqrt(3)", "0", "4", "3"),
             "A10": ("(5*sqrt(5)-11)/2", "-11/2", "5/2", "5"), "A11": ("3*sqrt(3)", "0", "3", "3")}
    if key in roots:
        label, a, c, r = roots[key]
        return dict(kind="sqrt", label=label, a=a, c=c, r=r, tolerance=tol)
    return None


def check_level(prob, level, words, ideals):
    """Verify the actual generating set. Permuting it and Q together is harmless."""
    alg = prob["alg"]
    if level in ("1+ABC_terms", "1+contexts"):
        wanted = {(), *prob["objective"]}
    elif level in ("1", "2", "3"):
        wanted = {alg.reduce(w) for n in range(int(level) + 1)
                  for w in product(range(len(alg.names)), repeat=n)}
        wanted.discard(None)
    else:
        need(level in ("1+AB", "1+AB+AC+BC", "1+AB+AC+BC+ABC", "1+AB+E"), "unknown level")
        # At most one letter from each party. The Eve basis includes AE, BE, ABE.
        groups = {}
        for i, name in enumerate(alg.names):
            groups.setdefault(name[0], [()]).append((i,))
        limit = 2 if level == "1+AB+AC+BC" else 3
        wanted = {sum(t, ()) for t in product(*groups.values()) if sum(map(len, t)) <= limit}
    need(words == wanted, "basis differs from declared NPA level")
    need(all(w in wanted for f in ideals for w in f), "ideal multiplier outside basis")


def verify_certificate(raw, expected_id=None):
    obj = strict_load(raw)
    a_dict(obj, TOP_KEYS)
    need(obj["schema"] == SCHEMA, "wrong schema")
    cid = a_str(obj["id"])
    need(ID_RE.fullmatch(cid) is not None, "malformed certificate id %r" % (cid,))
    need(cid in REGISTRY, "certificate id %r not in registry" % (cid,))
    need(expected_id is None or cid == expected_id, "id does not match file name")
    pname, params, family, level = REGISTRY[cid]
    prob_obj = a_dict(obj["problem"], ("name", "params"))
    need(prob_obj["name"] == pname, "problem name mismatch")
    need(prob_obj["params"] == params, "problem params mismatch")
    need(obj["family"] == family, "family mismatch")
    need(obj["npa_level"] == level, "NPA level label mismatch")
    need(obj["novelty"] == "N0", "invalid novelty tag")
    a_str(obj["notes"])
    prob = build_problem(pname, params)
    alg = prob["alg"]

    # objective and constraints must coincide with the built-in definitions
    need(poly_from_json(alg, obj["objective"]) == prob["objective"], "objective differs from built-in")
    cl = a_list(obj["constraints"])
    need(len(cl) == len(prob["constraints"]), "constraint count mismatch")
    for c_json, (cname, cpoly, cval) in zip(cl, prob["constraints"]):
        a_dict(c_json, ("name", "poly", "value"))
        need(c_json["name"] == cname, "constraint name mismatch")
        need(poly_from_json(alg, c_json["poly"]) == cpoly, "constraint polynomial differs from built-in")
        need(rat(c_json["value"]) == cval, "constraint value differs from built-in")

    U = rat(obj["upper_bound"])
    mults = [rat(m) for m in a_list(obj["multipliers"])]
    need(len(mults) == len(prob["constraints"]), "multiplier count mismatch")

    # ideal multipliers: f_i C_i + C_i f_i^dagger may be added for a constraint <C_i> = 0 whose operator
    # C_i is a Hermitian projector in the algebra: then Tr(rho C_i) = 0 forces C_i rho = 0, hence
    # Tr(rho f C_i) = Tr(C_i rho f) = 0 for every polynomial f.
    il = a_list(obj["ideal_multipliers"])
    need(len(il) == len(prob["constraints"]), "ideal multiplier count mismatch")
    ideals = []
    for f_json, (cname, cpoly, cval) in zip(il, prob["constraints"]):
        f = poly_from_json(alg, f_json)
        if f:
            need(cval == 0, "ideal multiplier on a constraint with nonzero value")
            adj = {}
            for w, c in cpoly.items():
                padd(adj, alg.adjoint(w), c)
            need(adj == cpoly, "ideal constraint %s is not Hermitian" % cname)
            need(pmul(alg, cpoly, cpoly) == cpoly, "ideal constraint %s is not a projector" % cname)
        ideals.append(f)

    # basis
    basis = a_list(obj["basis"])
    need(len(basis) >= 1, "empty basis")
    basis_nf = []
    seen = set()
    for b in basis:
        w = alg.parse_word(b)
        nf = alg.reduce(w)
        need(nf is not None and nf == w, "basis word not a nonzero normal form")
        need(w not in seen, "duplicate basis word")
        seen.add(w)
        basis_nf.append(w)
    check_level(prob, level, seen, ideals)
    m = len(basis_nf)

    # Gram matrix (upper triangle, nonzero entries, strictly sorted)
    g = a_dict(obj["gram"], ("size", "entries"))
    need(an_int(g["size"], 1) == m, "gram size mismatch")
    Q = [[Fraction(0)] * m for _ in range(m)]
    entries = []
    last = None
    for e in a_list(g["entries"]):
        a_list(e)
        need(len(e) == 3, "gram entry must be [i, j, value]")
        i = an_int(e[0], 0, m - 1)
        j = an_int(e[1], 0, m - 1)
        need(i <= j, "gram entry below diagonal")
        need(last is None or (i, j) > last, "gram entries not strictly sorted")
        last = (i, j)
        v = rat(e[2])
        need(v != 0, "explicit zero gram entry")
        Q[i][j] = v
        Q[j][i] = v
        entries.append((i, j, v))

    # exact polynomial identity
    lhs = {}
    padd(lhs, (), U)
    for w, c in prob["objective"].items():
        padd(lhs, w, -c)
    for mu, (_, cpoly, cval) in zip(mults, prob["constraints"]):
        for w, c in cpoly.items():
            padd(lhs, w, mu * c)
        padd(lhs, (), -mu * cval)
    for f, (_, cpoly, _) in zip(ideals, prob["constraints"]):
        fdag = {}
        for w, c in f.items():
            padd(fdag, alg.adjoint(w), c)
        for w, c in pmul(alg, f, cpoly).items():
            padd(lhs, w, c)
        for w, c in pmul(alg, cpoly, fdag).items():
            padd(lhs, w, c)
    rhs = {}
    for (i, j, v) in entries:
        w1 = alg.reduce(tuple(reversed(basis_nf[i])) + basis_nf[j])
        padd(rhs, w1, v)
        if i != j:
            w2 = alg.reduce(tuple(reversed(basis_nf[j])) + basis_nf[i])
            padd(rhs, w2, v)
    resid = dict(lhs)
    for w, c in rhs.items():
        padd(resid, w, -c)
    need(len(resid) == 0, "polynomial identity fails: %d nonzero residual words" % len(resid))

    # exact PSD
    ok, rank, msg = rational_psd(Q)
    need(ok, "Gram matrix not PSD: " + msg)

    # classical bound
    cb, _ = eval_classical(prob)
    need(cb is not None, "no classical assignment satisfies the constraints")

    # realization
    rz = a_dict(obj["realization"], ("dim", "rho", "operators"))
    d = an_int(rz["dim"], 1, 64)
    ops_json = rz["operators"]
    need(type(ops_json) is dict and set(ops_json.keys()) == set(alg.names), "realization operator set mismatch")
    ops = {}
    I = cm_eye(d)
    Z = cm_zero(d)
    for i, nm in enumerate(alg.names):
        X = parse_cmatrix(ops_json[nm], d)
        need(cm_eq(X, cm_adj(X)), "operator %s not Hermitian" % nm)
        X2 = cm_mul(X, X)
        if alg.kind[i] == "inv":
            need(cm_eq(X2, I), "operator %s is not an involution" % nm)
        else:
            need(cm_eq(X2, X), "operator %s is not idempotent" % nm)
        ops[i] = X
    n = len(alg.names)
    for i in range(n):
        for j in range(i + 1, n):
            if alg.comm[i][j] or alg.orth[i][j]:
                XY = cm_mul(ops[i], ops[j])
                if alg.orth[i][j]:
                    need(cm_eq(XY, Z), "projectors %s,%s not orthogonal" % (alg.names[i], alg.names[j]))
                need(cm_eq(XY, cm_mul(ops[j], ops[i])), "operators %s,%s do not commute" % (alg.names[i], alg.names[j]))
    for grp in prob["groups"]:
        last_p = I
        for nm in grp:
            last_p = cm_add(last_p, ops[alg.index[nm]], -1)
        need(cm_eq(cm_mul(last_p, last_p), last_p), "implied last-outcome operator is not a projector")
    rho = parse_cmatrix(rz["rho"], d)
    need(cm_eq(rho, cm_adj(rho)), "rho not Hermitian")
    tr = cm_trace(rho)
    need(tr == (Fraction(1), Fraction(0)), "Tr(rho) != 1")
    okr, _, msgr = hermitian_psd(rho)
    need(okr, "rho not PSD: " + msgr)

    memo = {(): I}

    def wmat(w):
        if w in memo:
            return memo[w]
        M = cm_mul(wmat(w[:-1]), ops[w[-1]])
        memo[w] = M
        return M

    def expect(p):
        sr, si = Fraction(0), Fraction(0)
        for w, c in p.items():
            r_, i_ = cm_trace_prod(rho, wmat(w))
            sr += c * r_
            si += c * i_
        need(si == 0, "expectation has nonzero imaginary part")
        return sr

    L = expect(prob["objective"])
    cvals = []
    for (cname, cpoly, cval) in prob["constraints"]:
        v = expect(cpoly)
        need(v == cval, "realization violates constraint %s" % cname)
        cvals.append(v)
    need(L <= U, "realization value exceeds the certified upper bound (impossible for a valid certificate)")

    # analytic reference value (optional): verify L <= ref <= U <= ref + tolerance exactly
    refres = check_reference(obj["reference"], U, L)

    # claims
    cm = a_dict(obj["claims"], CLAIM_KEYS)
    nnz = len(entries)
    dig = reduced_digest(cid, U, mults, ideals, basis_nf, entries, alg)
    expect_claims = {
        "upper_bound": rstr(U), "upper_bound_decimal": decimal_str(U),
        "lower_bound": rstr(L), "lower_bound_decimal": decimal_str(L),
        "gap": rstr(U - L), "gap_decimal": decimal_str(U - L), "sharp": (U == L),
        "classical_bound": rstr(cb), "constraint_values": [rstr(v) for v in cvals],
        "basis_size": m, "gram_rank": rank, "gram_nonzeros": nnz, "reference_check": refres,
        "reduced_digest": dig,
    }
    for k in CLAIM_KEYS:
        if k == "sharp":
            need(type(cm[k]) is bool and cm[k] == expect_claims[k], "claim sharp mismatch")
        elif k in ("basis_size", "gram_rank", "gram_nonzeros"):
            need(type(cm[k]) is int and cm[k] == expect_claims[k], "claim %s mismatch" % k)
        else:
            need(cm[k] == expect_claims[k], "claim %s mismatch" % k)
    # statement binding: the proven (U, L) pair is pinned per id in this file
    need(cid in STATEMENTS, "no pinned statement for %s" % cid)
    need((rstr(U), rstr(L)) == STATEMENTS[cid], "certified bounds differ from the pinned statement for %s" % cid)
    need(obj["reference"] == expected_reference(cid), "reference differs from registered problem")
    out = dict(expect_claims)
    out.update({"id": cid, "problem": pname, "family": family, "npa_level": level, "novelty": obj["novelty"],
                "dim": d, "file_sha256": hashlib.sha256(raw).hexdigest(), "status": "VERIFIED"})
    return out


# ----------------------------------------------------------------------------------------------
# 6. registry contents and main
# ----------------------------------------------------------------------------------------------
I4422_TABLE = (
    # Collins-Gisin 2004 eq. (38) (top row = Alice marginals, left column = Bob marginals, table
    # symmetric): marginals A1..A4 = (-1,0,0,0), B1..B4 = (-3,-2,-1,0), correlations c[i][j] for A_i B_j.
    # Equivalent (relabelings) to Brunner-Gisin 2008 I^1_4422 = Pal-Vertesi A7; local bound 0.
    (-1, 0, 0, 0), (-3, -2, -1, 0),
    ((1, 1, 1, 1), (1, 1, 1, -1), (1, 1, -1, 0), (1, -1, 0, 0)),
)

REGISTRY.update({
    "A01_CHSH": ("CHSH", {}, "A", "1"),
    "A02_tilted_CHSH_alpha_2_7": ("tilted_CHSH", {"alpha": "2/7"}, "A", "1+AB"),
    "A03_tilted_CHSH_alpha_14_17": ("tilted_CHSH", {"alpha": "14/17"}, "A", "1+AB"),
    "A04_Mermin3": ("Mermin3", {}, "A", "1+ABC_terms"),
    "A05_Svetlichny3": ("Svetlichny3", {}, "A", "1+AB+AC+BC"),
    "A06_GYNI_3party": ("GYNI3", {}, "A", "1+AB+AC+BC+ABC"),
    "A07_Peres_Mermin": ("PeresMermin", {}, "A", "1+contexts"),
    "A08_KCBS_pentagon": ("KCBS", {}, "A", "1"),
    "A09_Elegance_Gisin": ("Elegant", {}, "A", "1"),
    "A10_Hardy_paradox": ("Hardy", {}, "A", "1+AB"),
    "A11_BC3_chained": ("Chained", {"N": 3}, "A", "1"),
    "A12_BC4_chained": ("Chained", {"N": 4}, "A", "1"),
    "B01_I3322_L1AB": ("I3322", {}, "B", "1+AB"),
    "B02_I3322_L2": ("I3322", {}, "B", "2"),
    "B03_I3322_L3": ("I3322", {}, "B", "3"),
    "B04_CGLMP3_L1AB": ("CGLMP", {"d": 3}, "B", "1+AB"),
    "B05_CGLMP3_L2": ("CGLMP", {"d": 3}, "B", "2"),
    "B06_CGLMP4_L1AB": ("CGLMP", {"d": 4}, "B", "1+AB"),
    "B07_CGLMP4_L2": ("CGLMP", {"d": 4}, "B", "2"),
    "B08_I4422_L1AB": ("I4422", {}, "B", "1+AB"),
    "B09_I4422_L2": ("I4422", {}, "B", "2"),
    "C01_DI_randomness_CHSH_s46_17": ("DI_guess_CHSH", {"s": "46/17"}, "C", "1+AB+E"),
    "C02_DI_randomness_CHSH_s14_5": ("DI_guess_CHSH", {"s": "14/5"}, "C", "1+AB+E"),
    "C03_DI_randomness_CHSH_s82_29": ("DI_guess_CHSH", {"s": "82/29"}, "C", "1+AB+E"),
})

# Pinned statements: the exact (upper_bound U, realized lower bound L) proven for each id.  A certificate
# that verifies but proves a different (e.g. weaker) bound, or a swapped certificate, is rejected.
STATEMENTS = {
    "A01_CHSH": (
        "141421356237477/50000000000000",
        "14567670317120411820851692309549126871012776999952500736836/5150449233664945868863278446575906863869785691034681371151"),
    "A02_tilted_CHSH_alpha_2_7": (
        "20/7",
        "20/7"),
    "A03_tilted_CHSH_alpha_14_17": (
        "52/17",
        "52/17"),
    "A04_Mermin3": (
        "4",
        "4"),
    "A05_Svetlichny3": (
        "141421356237503/25000000000000",
        "76315305948121856885016293221338060491025611772656744559306237583719434268899617216/13490767586078150152414740616444559806127614794428090395296778872044406443971776723"),
    "A06_GYNI_3party": (
        "1/4",
        "1/4"),
    "A07_Peres_Mermin": (
        "6",
        "6"),
    "A08_KCBS_pentagon": (
        "223606797750083/100000000000000",
        "1857328938438742011343653189789299832878995499732959127648036102053928339184389085317263523447674189988022239022875908774136274155980754179622006651525900412357199282497592479335034079149937162851878604158749373293006401149382752333709217401292752559/830622752585313577769462427803435468416126856149563481077863575501694276183646015493311922668274659758638221908662607623612066864235002791412087539710740788123077146067066817043330363663263454660660293589079208587322350238455396319873348525422386934"),
    "A09_Elegance_Gisin": (
        "692820323029917/100000000000000",
        "1756709683880835661060444365168279074086539347549647372864667844346859122646965211820540899/253559202219318637096407611753156038220628434289684579403341043062703807754564859300173265"),
    "A10_Hardy_paradox": (
        "4508497189971/50000000000000",
        "127812300776175578881701776098600549218345194747236025318132924011742261437154048791076618720357686939524/1417460136509542817692093382570525566218068959061654999425660198736233740917833738576413448022070444318025"),
    "A11_BC3_chained": (
        "519615242274533/100000000000000",
        "1502143493381502425464019177334454587434999400823724739774290038144429284261507568/289087650088663529466802113968000662167149967305627338594154435663228517158226495"),
    "A12_BC4_chained": (
        "739103626015037/100000000000000",
        "518115586235432555549988826868314234995937521117611429958939387271551825702178256722801510941190399895/70100533673939693043128089607785402870709381434641158892478616374655363590409056593831847388175597293"),
    "B01_I3322_L1AB": (
        "6286774943697/25000000000000",
        "1/4"),
    "B02_I3322_L2": (
        "12546986569639/50000000000000",
        "1/4"),
    "B03_I3322_L3": (
        "1254427955181/5000000000000",
        "1/4"),
    "B04_CGLMP3_L1AB": (
        "291485421601271/100000000000000",
        "4631915398204597061764391592469070753886146085501612186688575393464882059984052230336598994275071546757253930872287651474361575178432808275380473198509811/1589072747982603153563102186342676901587319689318554944320006641449684421033141343507832750509449947854214341201625865216688331675994888411186886591687064"),
    "B05_CGLMP3_L2": (
        "145742710780631/50000000000000",
        "4631915398204597061764391592469070753886146085501612186688575393464882059984052230336598994275071546757253930872287651474361575178432808275380473198509811/1589072747982603153563102186342676901587319689318554944320006641449684421033141343507832750509449947854214341201625865216688331675994888411186886591687064"),
    "B06_CGLMP4_L1AB": (
        "59453965344473/20000000000000",
        "2535083574526439016183353233959280205581236302351253101976588414274510643855851696229675297256600298352394955357794726633894744892515158661192453920015921097396099382366909189898289140823153487120906930945647158980232775020599004921401853066772425602909047321846119706828116188351716165817/852788728202845775283545537999852822075615685833889118081823778776797071629721795530421518746368259057865439957729016548353871321070810484429762132449874190883664826323112983977879706025710920146962482226688429692795999554543097189233816778425936566302297908895491160640646461100337697660"),
    "B07_CGLMP4_L2": (
        "148634913379947/50000000000000",
        "2535083574526439016183353233959280205581236302351253101976588414274510643855851696229675297256600298352394955357794726633894744892515158661192453920015921097396099382366909189898289140823153487120906930945647158980232775020599004921401853066772425602909047321846119706828116188351716165817/852788728202845775283545537999852822075615685833889118081823778776797071629721795530421518746368259057865439957729016548353871321070810484429762132449874190883664826323112983977879706025710920146962482226688429692795999554543097189233816778425936566302297908895491160640646461100337697660"),
    "B08_I4422_L1AB": (
        "14700898234977/50000000000000",
        "3862772035569859729216085735595746270115908800019311177107481694047541150200734768758324218648783748178075325309708652598708112856070388364764312728062865913221969029/13418538876137557577558472736321843795210500845749605277781221290045137656415813689344313052094232046792883881946467511272165020881640486332562639584459154092291681000"),
    "B09_I4422_L2": (
        "28826698193287/100000000000000",
        "3862772035569859729216085735595746270115908800019311177107481694047541150200734768758324218648783748178075325309708652598708112856070388364764312728062865913221969029/13418538876137557577558472736321843795210500845749605277781221290045137656415813689344313052094232046792883881946467511272165020881640486332562639584459154092291681000"),
    "C01_DI_randomness_CHSH_s46_17": (
        "12/17",
        "12/17"),
    "C02_DI_randomness_CHSH_s14_5": (
        "3/5",
        "3/5"),
    "C03_DI_randomness_CHSH_s82_29": (
        "15/29",
        "15/29"),
}

MANIFEST_SCHEMA = "nc-sos-bell-manifest/v1"
MANIFEST_ENTRY_KEYS = ("file", "family", "id", "lower_bound", "npa_level", "sha256", "upper_bound")


def check_manifest(manifest_raw, files):
    """MANIFEST.json binds the inventory: exactly one entry per registry id, in sorted id order, each
    pinning the file name, SHA-256 of the certificate bytes, family, NPA level and the (U, L) statement."""
    need(STATEMENTS.keys() == REGISTRY.keys(), "statement table and registry disagree")
    man = strict_load(manifest_raw)
    a_dict(man, ("certificates", "schema"))
    need(man["schema"] == MANIFEST_SCHEMA, "wrong manifest schema")
    ents = a_list(man["certificates"])
    ids = sorted(REGISTRY)
    need(len(ents) == len(ids), "manifest has %d entries, registry has %d" % (len(ents), len(ids)))
    for e, cid in zip(ents, ids):
        a_dict(e, MANIFEST_ENTRY_KEYS)
        need(a_str(e["id"]) == cid and ID_RE.fullmatch(e["id"]) is not None, "manifest id/order mismatch at %s" % cid)
        need(e["file"] == cid + ".json", "manifest file name mismatch for %s" % cid)
        need(e["family"] == REGISTRY[cid][2], "manifest family mismatch for %s" % cid)
        need(e["npa_level"] == REGISTRY[cid][3], "manifest NPA level mismatch for %s" % cid)
        need((rstr(rat(e["upper_bound"])), rstr(rat(e["lower_bound"]))) == STATEMENTS[cid],
             "manifest bounds differ from pinned statement for %s" % cid)
        need(type(e["sha256"]) is str and HEX64_RE.fullmatch(e["sha256"]) is not None,
             "malformed manifest sha256 for %s" % cid)
        need(e["file"] in files, "manifest file %s not present" % e["file"])
        need(hashlib.sha256(files[e["file"]]).hexdigest() == e["sha256"], "manifest sha256 mismatch for %s" % cid)
    # Authenticate this release even if both the files and their hashes were edited.
    # Refresh only after reviewing a newly sealed inventory.
    need(hashlib.sha256(manifest_raw).hexdigest() ==
         "dae38180539edfaabf85931e28dc902ffdaedc5df4dfdb1c4f90ed13d0aaa30e",
         "manifest differs from sealed release")
    return "OK"


def run_all(files, manifest_raw=None):
    """files: dict filename -> raw bytes; manifest_raw: bytes of MANIFEST.json (None = absent).
    Returns the full deterministic report (dict)."""
    report = {"verifier": "verify_nc_sos_bell.py", "schema": SCHEMA, "certificates": [], "missing": [],
              "unexpected": [], "rejected": []}
    if manifest_raw is None:
        report["manifest"] = "MISSING"
    else:
        try:
            report["manifest"] = check_manifest(manifest_raw, files)
        except CertError as exc:
            report["manifest"] = "REJECTED: %s" % (exc,)
        except Exception as exc:
            report["manifest"] = "REJECTED: internal error %s" % type(exc).__name__
    present = sorted(files)
    expected = sorted(k + ".json" for k in REGISTRY)
    report["missing"] = [f for f in expected if f not in files]
    report["unexpected"] = [f for f in present if f not in expected]
    for fname in present:
        if fname not in expected:
            continue
        try:
            res = verify_certificate(files[fname], expected_id=fname[:-5])
            report["certificates"].append(res)
        except CertError as exc:
            report["rejected"].append({"file": fname, "reason": str(exc)})
        except Exception as exc:          # fail closed on anything unexpected
            report["rejected"].append({"file": fname, "reason": "internal error: %s" % type(exc).__name__})
    report["n_verified"] = len(report["certificates"])
    report["n_expected"] = len(REGISTRY)
    report["ALL_PASS"] = (not report["missing"] and not report["unexpected"] and not report["rejected"]
                          and report["n_verified"] == len(REGISTRY) and report["manifest"] == "OK")
    return report


def main(argv):
    audit = self_audit()
    files = {}
    if not audit:
        try:
            need(not CERT_DIR.is_symlink() and CERT_DIR.is_dir(), "invalid certificate directory")
            for p in sorted(CERT_DIR.iterdir()):
                need(not p.is_symlink() and p.is_file(), "invalid certificate file")
                if p.name in {cid + ".json" for cid in REGISTRY}:
                    files[p.name] = p.read_bytes()
                else:
                    files[p.name] = b""
            mpath = HERE.joinpath("MANIFEST.json")
            need(not mpath.is_symlink(), "invalid manifest link")
            report = run_all(files, mpath.read_bytes() if mpath.is_file() else None)
        except (OSError, CertError) as exc:
            report = {"ALL_PASS": False, "input_error": str(exc)}
    else:
        report = {"ALL_PASS": False}
    report["self_audit"] = {"violations": audit, "rules": "no float/complex literals, no '/', no '**', no assert, "
                                                          "no float()/eval/exec, imports from allowlist only"}
    report["ALL_PASS"] = bool(report["ALL_PASS"]) and not audit
    sys.stdout.write(json.dumps(report, indent=1, sort_keys=True) + "\n")
    return 0 if report["ALL_PASS"] else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
