#!/usr/bin/env python3
"""mutate_nc_sos_bell.py -- adversarial mutation suite for verify_nc_sos_bell.py (pure stdlib, no floats).

Every mutant is a corrupted certificate (or corrupted manifest / verifier source) that MUST be rejected.
A mutant is KILLED when the verifier raises CertError (or the manifest/self-audit reports failure); when
an expected-reason fragment is given, the rejection message must contain it, so that each mutation
class is caught by the check it was designed to exercise.  Any other exception is a CRASH.
Output: deterministic JSON (no timings)."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import verify_nc_sos_bell as V  # noqa: E402
from fractions import Fraction  # noqa: E402

E3 = int("1" + "0" * 3)
E4 = int("1" + "0" * 4)
E6 = int("1" + "0" * 6)
E9 = int("1" + "0" * 9)
E12 = int("1" + "0" * 12)
E15 = int("1" + "0" * 15)
E30 = int("1" + "0" * 30)

CERTS = {}
for _fn in sorted(os.listdir(os.path.join(HERE, "certificates"))):
    if _fn.endswith(".json"):
        with open(os.path.join(HERE, "certificates", _fn), "rb") as _fh:
            CERTS[_fn[:-5]] = _fh.read()

with open(os.path.join(HERE, "MANIFEST.json"), "rb") as _fh:
    MANIFEST = _fh.read()

SMALL = ["A01_CHSH", "A02_tilted_CHSH_alpha_2_7", "A04_Mermin3", "A07_Peres_Mermin", "A08_KCBS_pentagon",
         "A10_Hardy_paradox", "C02_DI_randomness_CHSH_s14_5", "A06_GYNI_3party"]
SMALL = [c for c in SMALL if c in CERTS]


def load(cid):
    return json.loads(CERTS[cid].decode("ascii"))


def dump(obj):
    return V.canonical_dumps(obj).encode("ascii")


def bump(s, num=1, den=E12):
    return V.rstr(V.rat(s) + Fraction(num, den))


# ----------------------------------------------------------------------------------- mutators
# each returns raw bytes (or None if not applicable to this certificate)
def m_pretty(cid):
    return (json.dumps(load(cid), indent=1, sort_keys=True) + "\n").encode("ascii")


def m_trailing_space(cid):
    return CERTS[cid][:-1] + b" \n"


def m_dup_key(cid):
    raw = CERTS[cid].decode("ascii")
    return ('{"novelty":"N0",' + raw[1:]).encode("ascii")


def m_float_literal(cid):
    o = load(cid)
    o["realization"]["dim"] = "__FLOAT__"
    return dump(o).replace(b'"__FLOAT__"', b"%d.0" % load(cid)["realization"]["dim"])


def m_nan(cid):
    o = load(cid)
    o["gram"]["size"] = "__NAN__"
    return dump(o).replace(b'"__NAN__"', b"NaN")


def m_bool_int(cid):
    o = load(cid)
    if o["realization"]["dim"] != 1:
        return None
    o["realization"]["dim"] = True
    return dump(o)


def m_bool_size(cid):
    o = load(cid)
    o["gram"]["size"] = True
    return dump(o)


def m_unknown_key(cid):
    o = load(cid)
    o["extra_field"] = "x"
    return dump(o)


def m_missing_key(key):
    def f(cid):
        o = load(cid)
        del o[key]
        return dump(o)
    return f


def m_non_ascii(cid):
    o = load(cid)
    o["notes"] = o["notes"] + "\u00e9"
    return (json.dumps(o, sort_keys=True, separators=(",", ":"), ensure_ascii=False) + "\n").encode("utf-8")


def m_truncated(cid):
    return CERTS[cid][: len(CERTS[cid]) // 2]


def m_schema(cid):
    o = load(cid)
    o["schema"] = "nc-sos-bell-cert/v0"
    return dump(o)


def m_id_swap(cid):
    o = load(cid)
    o["id"] = "A01_CHSH" if cid != "A01_CHSH" else "A04_Mermin3"
    return dump(o)


def m_problem_name(cid):
    o = load(cid)
    o["problem"]["name"] = "CHSH" if o["problem"]["name"] != "CHSH" else "Mermin3"
    return dump(o)


def m_problem_params(cid):
    o = load(cid)
    p = o["problem"]["params"]
    if "alpha" in p:
        p["alpha"] = "3/7"
    elif "s" in p:
        p["s"] = "13/5"
    elif "d" in p:
        p["d"] = p["d"] + 1
    elif "N" in p:
        p["N"] = p["N"] + 1
    else:
        p["alpha"] = "1"
    return dump(o)


def m_family(cid):
    o = load(cid)
    o["family"] = "Z"
    return dump(o)


def m_level(cid):
    o = load(cid)
    o["npa_level"] = o["npa_level"] + "+X"
    return dump(o)


def m_novelty(cid):
    o = load(cid)
    o["novelty"] = "N2"
    return dump(o)


def m_notes_type(cid):
    o = load(cid)
    o["notes"] = 7
    return dump(o)


def m_rat_form(kind):
    def f(cid):
        o = load(cid)
        s = o["upper_bound"]
        if kind == "nonlowest":
            x = V.rat(s)
            s2 = "%d/%d" % (2 * x.numerator, 2 * x.denominator)
        elif kind == "plus":
            s2 = "+" + s
        elif kind == "lead0":
            s2 = "0" + s if not s.startswith("-") else None
        elif kind == "den1":
            s2 = s + "/1" if "/" not in s else None
        elif kind == "space":
            s2 = " " + s
        elif kind == "asint":
            o["upper_bound"] = 3
            return dump(o)
        elif kind == "zeroden":
            s2 = "1/0"
        elif kind == "decimal":
            s2 = "2.5"
        else:
            raise ValueError
        if s2 is None:
            return None
        o["upper_bound"] = s2
        return dump(o)
    return f


def m_neg_zero(cid):
    o = load(cid)
    if not o["realization"]["rho"]["im"]:
        return None
    o["realization"]["rho"]["im"][0][0] = "-0"
    return dump(o)


def m_obj_coeff(cid):
    o = load(cid)
    o["objective"][0][1] = bump(o["objective"][0][1], 1, 7)
    return dump(o)


def m_obj_drop(cid):
    o = load(cid)
    if len(o["objective"]) < 2:
        return None
    o["objective"] = o["objective"][1:]
    return dump(o)


def m_obj_nonnormal(cid):
    o = load(cid)
    w = o["objective"][-1][0]
    if not w:
        return None
    o["objective"][-1][0] = list(reversed(w)) if len(w) > 1 and list(reversed(w)) != w else w + w
    return dump(o)


def m_constraint_value(cid):
    o = load(cid)
    if not o["constraints"]:
        return None
    o["constraints"][0]["value"] = bump(o["constraints"][0]["value"], 1, 100)
    return dump(o)


def m_constraint_poly(cid):
    o = load(cid)
    if not o["constraints"]:
        return None
    o["constraints"][0]["poly"][0][1] = bump(o["constraints"][0]["poly"][0][1], 1, 3)
    return dump(o)


def m_U_down(cid):
    o = load(cid)
    o["upper_bound"] = bump(o["upper_bound"], -1)
    return dump(o)


def m_U_up(cid):
    o = load(cid)
    o["upper_bound"] = bump(o["upper_bound"], 1, E3)
    return dump(o)


def _find(entries, i, j):
    for k, e in enumerate(entries):
        if e[0] == i and e[1] == j:
            return k
    return None


def m_U_down_consistent(cid):
    """Lower U and Q_00 by the same eps: identity still holds; only PSD (or L<=U) can catch it on a sharp
    certificate (the Gram matrix is singular on the face of the optimal realization)."""
    o = load(cid)
    if o["claims"]["sharp"] is not True:
        return None
    eps = Fraction(1, E9)
    o["upper_bound"] = V.rstr(V.rat(o["upper_bound"]) - eps)
    ents = o["gram"]["entries"]
    k = _find(ents, 0, 0)
    if k is None:
        return None
    v = V.rat(ents[k][2]) - eps
    if v == 0:
        del ents[k]
    else:
        ents[k][2] = V.rstr(v)
    return dump(o)


def m_mult(cid):
    o = load(cid)
    if not o["multipliers"]:
        return None
    o["multipliers"][0] = bump(o["multipliers"][0], 1, E6)
    return dump(o)


def m_mult_count(cid):
    o = load(cid)
    o["multipliers"] = o["multipliers"] + ["1"]
    return dump(o)


def m_ideal_perturb(cid):
    o = load(cid)
    for f in o["ideal_multipliers"]:
        if f:
            f[0][1] = bump(f[0][1], 1, E6)
            return dump(o)
    return None


def m_ideal_on_nonprojector(cid):
    o = load(cid)
    if not o["constraints"] or V.rat(o["constraints"][0]["value"]) == 0:
        return None
    o["ideal_multipliers"][0] = [[[], "1"]]
    return dump(o)


def m_ideal_count(cid):
    o = load(cid)
    o["ideal_multipliers"] = o["ideal_multipliers"] + [[]]
    return dump(o)


def m_basis_swap(cid):
    o = load(cid)
    b = o["basis"]
    if len(b) < 3:
        return None
    b[1], b[2] = b[2], b[1]
    return dump(o)


def m_basis_dup(cid):
    o = load(cid)
    o["basis"][-1] = list(o["basis"][1])
    return dump(o)


def m_basis_unknown(cid):
    o = load(cid)
    o["basis"][1] = ["Q7"]
    return dump(o)


def m_basis_nonnormal(cid):
    o = load(cid)
    w = o["basis"][1]
    o["basis"][1] = w + w[-1:]
    return dump(o)


def m_basis_zero(cid):
    o = load(cid)
    if not o["id"].startswith("B04") and not o["id"].startswith("A08"):
        return None
    o["basis"][1] = ["A0_0", "A0_1"] if o["id"].startswith("B04") else ["P0", "P1"]
    return dump(o)


def m_gram_perturb(cid):
    o = load(cid)
    e = o["gram"]["entries"][len(o["gram"]["entries"]) // 2]
    e[2] = bump(e[2], 1, E30)
    return dump(o)


def m_gram_sign(cid):
    o = load(cid)
    for e in o["gram"]["entries"]:
        if e[0] != e[1]:
            e[2] = V.rstr(-V.rat(e[2]))
            return dump(o)
    return None


def m_gram_size(cid):
    o = load(cid)
    o["gram"]["size"] += 1
    return dump(o)


def m_gram_lower(cid):
    o = load(cid)
    for e in o["gram"]["entries"]:
        if e[0] != e[1]:
            e[0], e[1] = e[1], e[0]
            return dump(o)
    return None


def m_gram_unsorted(cid):
    o = load(cid)
    ents = o["gram"]["entries"]
    if len(ents) < 2:
        return None
    ents[0], ents[1] = ents[1], ents[0]
    return dump(o)


def m_gram_dup(cid):
    o = load(cid)
    ents = o["gram"]["entries"]
    ents.insert(1, list(ents[0]))
    return dump(o)


def m_gram_zero(cid):
    o = load(cid)
    ents = o["gram"]["entries"]
    m = o["gram"]["size"]
    have = set((e[0], e[1]) for e in ents)
    for i in range(m):
        for j in range(i, m):
            if (i, j) not in have:
                ents.append([i, j, "0"])
                ents.sort(key=lambda e: (e[0], e[1]))
                return dump(o)
    return None


def m_gram_oob(cid):
    o = load(cid)
    o["gram"]["entries"][-1][1] = o["gram"]["size"]
    return dump(o)


def m_gram_malformed(cid):
    o = load(cid)
    o["gram"]["entries"][0] = o["gram"]["entries"][0][:2]
    return dump(o)


def _classes(cid):
    """ordered pairs grouped by reduced word (uses the verifier's algebra, as an attacker would)."""
    o = load(cid)
    pname, params, _, _ = V.REGISTRY[cid]
    alg = V.build_problem(pname, params)["alg"]
    basis = [alg.parse_word(b) for b in o["basis"]]
    groups = {}
    for i in range(len(basis)):
        for j in range(i, len(basis)):
            w = alg.reduce(tuple(reversed(basis[i])) + basis[j])
            w2 = alg.reduce(tuple(reversed(basis[j])) + basis[i])
            if w is None:
                continue
            key = (w, w2) if i != j else (w, w)
            groups.setdefault(key, []).append((i, j))
    return o, groups


def _setentry(ents, i, j, v):
    k = _find(ents, i, j)
    if k is None:
        if v != 0:
            ents.append([i, j, V.rstr(v)])
            ents.sort(key=lambda e: (e[0], e[1]))
    elif v == 0:
        del ents[k]
    else:
        ents[k][2] = V.rstr(v)


def _getentry(ents, i, j):
    k = _find(ents, i, j)
    return Fraction(0) if k is None else V.rat(ents[k][2])


def m_psd_break_diag(cid):
    """Identity-preserving: move a large amount of weight between two DIAGONAL entries of the same word
    class so that one diagonal becomes negative.  Only the PSD check can catch it."""
    o, groups = _classes(cid)
    ents = o["gram"]["entries"]
    for key, prs in sorted(groups.items(), key=lambda t: str(t[0])):
        diag = [p for p in prs if p[0] == p[1]]
        if len(diag) >= 2:
            (a, _), (b, _) = diag[0], diag[1]
            qa = _getentry(ents, a, a)
            t = qa + 1
            _setentry(ents, a, a, qa - t)
            _setentry(ents, b, b, _getentry(ents, b, b) + t)
            return dump(o)
    return None


def m_psd_break_offdiag(cid):
    """Identity-preserving: +T on one off-diagonal pair, -T on another pair of the same class (T huge)."""
    o, groups = _classes(cid)
    ents = o["gram"]["entries"]
    T = Fraction(E6)
    for key, prs in sorted(groups.items(), key=lambda t: str(t[0])):
        off = [p for p in prs if p[0] != p[1]]
        if len(off) >= 2:
            (a, b), (c, d) = off[0], off[1]
            _setentry(ents, a, b, _getentry(ents, a, b) + T)
            _setentry(ents, c, d, _getentry(ents, c, d) - T)
            return dump(o)
    return None


def _mat(o, name=None):
    rz = o["realization"]
    return rz["rho"] if name is None else rz["operators"][name]


def m_rho_nonherm(cid):
    o = load(cid)
    d = o["realization"]["dim"]
    if d < 2:
        return None
    M = _mat(o)
    M["im"][0][1] = bump(M["im"][0][1], 1, 3)
    return dump(o)


def m_rho_trace(cid):
    o = load(cid)
    M = _mat(o)
    M["re"][0][0] = bump(M["re"][0][0], 1, 1000)
    return dump(o)


def m_rho_notpsd(cid):
    o = load(cid)
    d = o["realization"]["dim"]
    if d < 2:
        return None
    M = _mat(o)
    M["re"] = [["0"] * d for _ in range(d)]
    M["im"] = [["0"] * d for _ in range(d)]
    M["re"][0][0] = "2"
    M["re"][1][1] = "-1"
    return dump(o)


def _first_op(o, kind):
    pname, params, _, _ = V.REGISTRY[o["id"]]
    alg = V.build_problem(pname, params)["alg"]
    for i, n in enumerate(alg.names):
        if kind is None or alg.kind[i] == kind:
            return n, alg
    return None, alg


def m_op_nonherm(cid):
    o = load(cid)
    n, _ = _first_op(o, None)
    d = o["realization"]["dim"]
    M = _mat(o, n)
    if d < 2:
        M["im"][0][0] = "1"
    else:
        M["re"][0][1] = bump(M["re"][0][1], 1, 5)
    return dump(o)


def m_op_relation(cid):
    o = load(cid)
    n, _ = _first_op(o, None)
    M = _mat(o, n)
    d = o["realization"]["dim"]
    for i in range(d):
        M["re"][i][i] = V.rstr(V.rat(M["re"][i][i]) * 2 + 1)
    return dump(o)


def m_op_commute(cid):
    o = load(cid)
    _, alg = _first_op(o, None)
    n = len(alg.names)
    for i in range(n):
        for j in range(n):
            if i != j and alg.comm[i][j] and alg.kind[i] == alg.kind[j]:
                # replace operator j by a copy of a NON-commuting partner of i (keeps hermiticity and relation)
                for k in range(n):
                    if k != i and not alg.comm[i][k] and alg.kind[k] == alg.kind[j]:
                        o["realization"]["operators"][alg.names[j]] = o["realization"]["operators"][alg.names[k]]
                        return dump(o)
    return None


def m_op_orth(cid):
    o = load(cid)
    _, alg = _first_op(o, None)
    n = len(alg.names)
    for i in range(n):
        for j in range(i + 1, n):
            if alg.orth[i][j]:
                o["realization"]["operators"][alg.names[j]] = o["realization"]["operators"][alg.names[i]]
                return dump(o)
    return None


def m_op_missing(cid):
    o = load(cid)
    ops = o["realization"]["operators"]
    del ops[sorted(ops)[0]]
    return dump(o)


def m_op_extra(cid):
    o = load(cid)
    ops = o["realization"]["operators"]
    ops["Z9"] = ops[sorted(ops)[0]]
    return dump(o)


def m_op_shape(cid):
    o = load(cid)
    ops = o["realization"]["operators"]
    M = ops[sorted(ops)[0]]
    M["re"] = M["re"][:-1]
    return dump(o)


def m_dim(cid):
    o = load(cid)
    o["realization"]["dim"] += 1
    return dump(o)


def m_rho_constraint(cid):
    """replace rho by the maximally mixed state: valid state, but equality constraints (or value) change."""
    o = load(cid)
    if not o["constraints"]:
        return None
    d = o["realization"]["dim"]
    M = _mat(o)
    M["re"] = [[V.rstr(Fraction(1, d)) if i == j else "0" for j in range(d)] for i in range(d)]
    M["im"] = [["0"] * d for _ in range(d)]
    return dump(o)


def m_claim(key):
    def f(cid):
        o = load(cid)
        v = o["claims"][key]
        if key == "sharp":
            o["claims"][key] = not v
        elif key in ("basis_size", "gram_rank", "gram_nonzeros"):
            o["claims"][key] = v + 1
        elif key == "constraint_values":
            if not v:
                o["claims"][key] = ["0"]
            else:
                v[0] = bump(v[0], 1, E9)
        elif key == "reference_check":
            if v is None:
                o["claims"][key] = "L <= U"
            else:
                o["claims"][key] = v + " "
        elif key.endswith("_decimal"):
            o["claims"][key] = v[:-1] + ("1" if v[-1] != "1" else "2")
        elif key == "reduced_digest":
            o["claims"][key] = ("0" if v[0] != "0" else "1") + v[1:]
        else:
            o["claims"][key] = bump(v, 1, E15)
        return dump(o)
    return f


def m_ref_tol(cid):
    o = load(cid)
    r = o["reference"]
    if r is None or o["claims"]["sharp"]:
        return None
    r["tolerance"] = "0"
    return dump(o)


def m_ref_value(cid):
    o = load(cid)
    r = o["reference"]
    if r is None:
        return None
    if r["kind"] == "rational":
        r["value"] = bump(r["value"], 1, E6)
    elif r["kind"] == "sqrt":
        r["r"] = bump(r["r"], 1, E4)
    else:
        r["p"] = bump(r["p"], 1, E4)
    return dump(o)


def m_ref_kind(cid):
    o = load(cid)
    if o["reference"] is None:
        return None
    o["reference"]["kind"] = "cuberoot"
    return dump(o)


def m_ref_neg_tol(cid):
    o = load(cid)
    if o["reference"] is None:
        return None
    o["reference"]["tolerance"] = "-1"
    return dump(o)



# ----------------------------------------------------------------------------------- added hardening mutators
def m_rat_trailing_newline(cid):
    o = load(cid)
    o["upper_bound"] = o["upper_bound"] + "\n"
    return dump(o)


def m_rat_neg_zero_newline(cid):
    o = load(cid)
    if not o["realization"]["rho"]["im"]:
        return None
    o["realization"]["rho"]["im"][0][0] = "-0\n"
    return dump(o)


def m_rat_leading_newline(cid):
    o = load(cid)
    o["upper_bound"] = "\n" + o["upper_bound"]
    return dump(o)


def m_rat_denominator_malformed(cid):
    o = load(cid)
    o["upper_bound"] = o["upper_bound"] + "/"
    return dump(o)


def m_rat_double_slash(cid):
    o = load(cid)
    o["upper_bound"] = "1/2/3"
    return dump(o)


def m_id_trailing_newline(cid):
    o = load(cid)
    o["id"] = cid + "\n"
    return dump(o)


def m_id_malformed(cid):
    o = load(cid)
    o["id"] = "a" + cid[1:]
    return dump(o)


def m_lone_surrogate(cid):
    o = load(cid)
    o["notes"] = o["notes"] + "\ud800"
    return dump(o)


def m_lone_low_surrogate_in_label(cid):
    o = load(cid)
    if o["reference"] is None:
        return None
    o["reference"]["label"] = o["reference"]["label"] + "\udfff"
    return dump(o)


def m_control_char(cid):
    o = load(cid)
    o["notes"] = o["notes"] + "\u0007"
    return dump(o)


def m_infinity(cid):
    o = load(cid)
    o["gram"]["size"] = "__INF__"
    return dump(o).replace(b'"__INF__"', b"Infinity")


def m_neg_infinity(cid):
    o = load(cid)
    o["realization"]["dim"] = "__INF__"
    return dump(o).replace(b'"__INF__"', b"-Infinity")


def m_float_exponent(cid):
    o = load(cid)
    o["gram"]["size"] = "__EXP__"
    return dump(o).replace(b'"__EXP__"', b"%de0" % load(cid)["gram"]["size"])


def m_bool_gram_index(cid):
    o = load(cid)
    e = o["gram"]["entries"][0]
    if e[0] != 0:
        return None
    e[0] = False
    return dump(o)


def m_bool_claim_int(cid):
    o = load(cid)
    if o["claims"]["basis_size"] != 1 and o["claims"]["gram_rank"] != 1:
        o["claims"]["gram_nonzeros"] = True
    else:
        o["claims"]["basis_size"] = True
    return dump(o)


def m_dup_key_nested(cid):
    raw = CERTS[cid].decode("ascii")
    k = raw.index('"gram":{')
    return (raw[:k + 8] + '"size":1,' + raw[k + 8:]).encode("ascii")


def m_basis_commutator_swap(cid):
    """replace a basis word u = ..xy.. (x, y noncommuting letters of one party) by ..yx..: both are normal
    forms but different elements of the free *-algebra; the identity must break."""
    o = load(cid)
    pname, params, _, _ = V.REGISTRY[cid]
    alg = V.build_problem(pname, params)["alg"]
    words = [alg.parse_word(c) for c in o["basis"]]
    for bi, w in enumerate(words):
        for k in range(len(w) - 1):
            x, y = w[k], w[k + 1]
            if x != y and not alg.comm[x][y]:
                w2 = w[:k] + (y, x) + w[k + 2:]
                if alg.reduce(w2) != w2:
                    continue
                if w2 in words:          # level >= 2: swap the positions of xy and yx (Gram rows stay put)
                    bj = words.index(w2)
                    o["basis"][bi], o["basis"][bj] = o["basis"][bj], o["basis"][bi]
                else:
                    o["basis"][bi] = alg.word_names(w2)
                return dump(o)
    return None


def m_objective_commutator(cid):
    """append the commutator term  xy - yx  (x, y noncommuting involutions of one party) to the objective"""
    o = load(cid)
    pname, params, _, _ = V.REGISTRY[cid]
    alg = V.build_problem(pname, params)["alg"]
    n = len(alg.names)
    for i in range(n):
        for j in range(n):
            if i != j and not alg.comm[i][j] and alg.kind[i] == alg.kind[j] == "inv":
                o["objective"].append([[alg.names[i], alg.names[j]], "1"])
                o["objective"].append([[alg.names[j], alg.names[i]], "-1"])
                return dump(o)
    return None


def m_psd_zero_pivot_schur(cid):
    """Identity-preserving (Q_00 and Q_11 multiply the same reduced word): move the whole of Q_00 onto
    Q_11 so that pivot 0 is EXACTLY zero while row 0 keeps nonzero off-diagonal entries.  Only the
    zero-pivot / remaining-Schur-row check can catch it."""
    o, groups = _classes(cid)
    ents = o["gram"]["entries"]
    for key, prs in groups.items():
        if (0, 0) in prs and (1, 1) in prs:
            if not any(e[0] == 0 and e[1] != 0 for e in ents):
                return None
            q00 = _getentry(ents, 0, 0)
            if q00 == 0:
                return None
            _setentry(ents, 0, 0, Fraction(0))
            _setentry(ents, 1, 1, _getentry(ents, 1, 1) + q00)
            return dump(o)
    return None


def m_rho_scaled(cid):
    """exact witness violation: rho -> 2*rho (trace 2)"""
    o = load(cid)
    M = o["realization"]["rho"]
    for part in ("re", "im"):
        M[part] = [[V.rstr(2 * V.rat(x)) for x in r] for r in M[part]]
    return dump(o)


def m_operator_sign_flip(cid):
    """exact witness tampering: A -> -A on one involution keeps all relations, so L changes and the
    lower-bound claim (or a constraint) must catch it."""
    o = load(cid)
    rz = o["realization"]
    pname, params, _, _ = V.REGISTRY[cid]
    alg = V.build_problem(pname, params)["alg"]
    for i, nm in enumerate(alg.names):
        if alg.kind[i] == "inv":
            M = rz["operators"][nm]
            for part in ("re", "im"):
                M[part] = [[V.rstr(-V.rat(x)) for x in r] for r in M[part]]
            return dump(o)
    return None


NL = ("malformed rational", "U+000A")      # caught by the string walk first, by re.fullmatch otherwise

CLASSES = [
    # (name, mutator, expected reason fragment or None)
    ("json_pretty_printed", m_pretty, "canonical JSON"),
    ("json_trailing_space", m_trailing_space, "canonical JSON"),
    ("json_duplicate_key", m_dup_key, "duplicate JSON key"),
    ("json_float_literal", m_float_literal, "float literal"),
    ("json_nan", m_nan, "non-finite"),
    ("json_bool_as_int_size", m_bool_size, "expected integer"),
    ("json_bool_as_int_dim", m_bool_int, "expected integer"),
    ("json_unknown_key", m_unknown_key, "object keys"),
    ("json_missing_gram", m_missing_key("gram"), "object keys"),
    ("json_missing_claims", m_missing_key("claims"), "object keys"),
    ("json_missing_realization", m_missing_key("realization"), "object keys"),
    ("json_non_ascii", m_non_ascii, "ASCII"),
    ("json_truncated", m_truncated, "malformed JSON"),
    ("schema_version", m_schema, "wrong schema"),
    ("id_relabelled", m_id_swap, None),
    ("problem_name", m_problem_name, "problem name"),
    ("problem_params", m_problem_params, "params"),
    ("family_label", m_family, "family"),
    ("npa_level_label", m_level, "NPA level"),
    ("novelty_tag", m_novelty, "novelty"),
    ("notes_type", m_notes_type, "expected string"),
    ("rational_not_lowest_terms", m_rat_form("nonlowest"), "non-canonical rational"),
    ("rational_plus_sign", m_rat_form("plus"), "malformed rational"),
    ("rational_leading_zero", m_rat_form("lead0"), "malformed rational"),
    ("rational_den_one", m_rat_form("den1"), "non-canonical rational"),
    ("rational_whitespace", m_rat_form("space"), "malformed rational"),
    ("rational_as_json_int", m_rat_form("asint"), "rational must be a string"),
    ("rational_zero_den", m_rat_form("zeroden"), None),
    ("rational_decimal_string", m_rat_form("decimal"), "malformed rational"),
    ("rational_negative_zero", m_neg_zero, "non-canonical rational"),
    ("objective_coefficient", m_obj_coeff, "objective differs"),
    ("objective_term_dropped", m_obj_drop, "objective differs"),
    ("objective_word_not_normal", m_obj_nonnormal, None),
    ("constraint_value", m_constraint_value, "constraint value"),
    ("constraint_poly", m_constraint_poly, "constraint polynomial"),
    ("U_lowered", m_U_down, "identity fails"),
    ("U_raised", m_U_up, "identity fails"),
    ("U_and_Q00_lowered_consistently", m_U_down_consistent, "not PSD"),
    ("multiplier_perturbed", m_mult, "identity fails"),
    ("multiplier_count", m_mult_count, "multiplier count"),
    ("ideal_multiplier_perturbed", m_ideal_perturb, "identity fails"),
    ("ideal_on_nonzero_constraint", m_ideal_on_nonprojector, "ideal multiplier on a constraint"),
    ("ideal_multiplier_count", m_ideal_count, "ideal multiplier count"),
    # a swap can leave a valid (symmetric) certificate -> then only the digest binds it
    ("basis_words_swapped", m_basis_swap, ("identity fails", "reduced_digest")),
    ("basis_duplicate", m_basis_dup, "duplicate basis word"),
    ("basis_unknown_letter", m_basis_unknown, "unknown letter"),
    ("basis_not_normal_form", m_basis_nonnormal, "basis word not"),
    ("basis_zero_word", m_basis_zero, "basis word not"),
    # entries whose word reduces to 0 (orthogonal projectors) are free: then only the digest binds them
    ("gram_entry_perturbed", m_gram_perturb, ("identity fails", "reduced_digest")),
    ("gram_offdiag_sign", m_gram_sign, None),
    ("gram_size_mismatch", m_gram_size, "gram size"),
    ("gram_below_diagonal", m_gram_lower, "below diagonal"),
    ("gram_unsorted", m_gram_unsorted, "not strictly sorted"),
    ("gram_duplicate_entry", m_gram_dup, "not strictly sorted"),
    ("gram_explicit_zero", m_gram_zero, "explicit zero"),
    ("gram_index_out_of_range", m_gram_oob, "integer"),
    ("gram_entry_malformed", m_gram_malformed, "gram entry must be"),
    ("gram_identity_preserving_diag_psd_break", m_psd_break_diag, "not PSD"),
    ("gram_identity_preserving_offdiag_psd_break", m_psd_break_offdiag, "not PSD"),
    ("rho_not_hermitian", m_rho_nonherm, "rho not Hermitian"),
    ("rho_trace", m_rho_trace, None),
    ("rho_not_psd", m_rho_notpsd, "rho not PSD"),
    ("operator_not_hermitian", m_op_nonherm, "not Hermitian"),
    ("operator_relation_broken", m_op_relation, None),
    ("operators_do_not_commute", m_op_commute, ("do not commute", "not orthogonal")),
    ("projectors_not_orthogonal", m_op_orth, "not orthogonal"),
    ("operator_missing", m_op_missing, "operator set"),
    ("operator_extra", m_op_extra, "operator set"),
    ("operator_wrong_shape", m_op_shape, "matrix has wrong"),
    ("dimension_mismatch", m_dim, None),
    ("realization_constraint_violated", m_rho_constraint, "violates constraint"),
    ("reference_tolerance_zero", m_ref_tol, "further than tolerance"),
    ("reference_value_changed", m_ref_value, "reference"),
    ("reference_kind_unknown", m_ref_kind, "reference"),
    ("reference_negative_tolerance", m_ref_neg_tol, "negative tolerance"),
    ("rational_trailing_newline", m_rat_trailing_newline, NL),
    ("rational_negative_zero_newline", m_rat_neg_zero_newline, NL),
    ("rational_leading_newline", m_rat_leading_newline, NL),
    ("rational_empty_denominator", m_rat_denominator_malformed, "malformed rational"),
    ("rational_double_slash", m_rat_double_slash, "malformed rational"),
    ("id_trailing_newline", m_id_trailing_newline, ("malformed certificate id", "U+000A")),
    ("id_malformed_prefix", m_id_malformed, "malformed certificate id"),
    ("json_lone_high_surrogate", m_lone_surrogate, "non-printable or non-ASCII"),
    ("json_lone_low_surrogate", m_lone_low_surrogate_in_label, "non-printable or non-ASCII"),
    ("json_control_character", m_control_char, "non-printable or non-ASCII"),
    ("json_infinity", m_infinity, "non-finite"),
    ("json_negative_infinity", m_neg_infinity, "non-finite"),
    ("json_float_exponent", m_float_exponent, "float literal"),
    ("json_bool_as_int_gram_index", m_bool_gram_index, "expected integer"),
    ("json_bool_as_int_claim", m_bool_claim_int, "claim"),
    ("json_duplicate_key_nested", m_dup_key_nested, "duplicate JSON key"),
    ("nc_basis_commutator_swap", m_basis_commutator_swap, ("identity fails", "reduced_digest", "not PSD")),
    ("nc_objective_commutator_term", m_objective_commutator, "objective differs"),
    ("gram_zero_pivot_nonzero_schur_row", m_psd_zero_pivot_schur, "zero pivot with nonzero row"),
    ("witness_rho_scaled", m_rho_scaled, "Tr(rho)"),
    ("witness_operator_sign_flip", m_operator_sign_flip, ("claim", "violates constraint", "exceeds")),
] + [("claim_" + k, m_claim(k), "claim") for k in V.CLAIM_KEYS]

ALL = sorted(CERTS)


def targets_for(name):
    # structural / realization / gram classes are exercised on every certificate that is cheap to verify;
    # the big level-3 / level-2 certificates are included for gram/identity/PSD classes.
    heavy = [c for c in ALL if c not in SMALL]
    if name.startswith(("gram_", "U_", "basis_words", "claim_reduced", "objective_coefficient", "nc_basis")):
        return SMALL + heavy
    return SMALL


def run_mutant(raw, cid, expect):
    try:
        V.verify_certificate(raw, expected_id=cid)
    except V.CertError as exc:
        msg = str(exc)
        frags = (expect,) if isinstance(expect, str) else expect
        if expect is None or any(f in msg for f in frags):
            return "killed", msg
        return "killed_wrong_reason", msg
    except Exception as exc:          # noqa: BLE001
        return "crash", "%s: %s" % (type(exc).__name__, exc)
    return "survived", ""


def audit_mutants():
    with open(os.path.join(HERE, "verify_nc_sos_bell.py"), encoding="utf-8") as fh:
        src = fh.read()
    marker = "\ndef need(cond, msg):\n"
    inj = {
        "audit_float_literal": "_X = 0.5\n",
        "audit_true_division": "_X = 1 / 2\n",
        "audit_power": "_X = 2 ** 3\n",
        "audit_assert": "assert True\n",
        "audit_import_math": "import math\n",
        "audit_from_import_numpy": "from numpy import array\n",
        "audit_float_call": "_X = float(1)\n",
        "audit_eval_call": "_X = eval('1')\n",
        "audit_complex_literal": "_X = 1j\n",
        "audit_augassign_div": "_X = 4\n_X /= 2\n",
        "audit_float_dunder": "_X = (1).__float__()\n",
        "audit_relative_import": "from . import x\n",
    }
    out = []
    for name, code in sorted(inj.items()):
        mutated = src.replace(marker, "\n" + code + marker, 1)
        bad = V.self_audit(source=mutated)
        out.append({"class": name, "target": "verify_nc_sos_bell.py", "outcome": "killed" if bad else "survived",
                    "reason": bad[0] if bad else ""})
    return out


def _recompute_claims(o, cid):
    """recompute the claims affected by a change of U / Gram with the verifier's own primitives"""
    pname, params, _, _ = V.REGISTRY[cid]
    alg = V.build_problem(pname, params)["alg"]
    U = V.rat(o["upper_bound"])
    L = V.rat(o["claims"]["lower_bound"])
    mults = [V.rat(x) for x in o["multipliers"]]
    ideals = [V.poly_from_json(alg, f) for f in o["ideal_multipliers"]]
    basis = [alg.parse_word(b) for b in o["basis"]]
    ents = [(e[0], e[1], V.rat(e[2])) for e in o["gram"]["entries"]]
    m = len(basis)
    Q = [[Fraction(0)] * m for _ in range(m)]
    for i, j, v in ents:
        Q[i][j] = Q[j][i] = v
    ok, rank, _ = V.rational_psd(Q)
    c = o["claims"]
    c.update({"upper_bound": V.rstr(U), "upper_bound_decimal": V.decimal_str(U), "gap": V.rstr(U - L),
              "gap_decimal": V.decimal_str(U - L), "sharp": U == L, "gram_rank": rank, "gram_nonzeros": len(ents),
              "reduced_digest": V.reduced_digest(cid, U, mults, ideals, basis, ents, alg)})
    return ok


def statement_mutants():
    """VALID-BUT-WEAKER certificates: U -> U + eps and Q_00 -> Q_00 + eps (basis word 0 is the identity), all
    claims recomputed.  Each mutant is first shown to be a fully valid certificate when its own (weaker)
    statement is pinned; only the pinned statement table can then reject it."""
    out = []
    eps = Fraction(1, E15 * 10)
    for cid in ALL:
        o = load(cid)
        if o["basis"][0] != []:
            continue
        o["upper_bound"] = V.rstr(V.rat(o["upper_bound"]) + eps)
        ents = o["gram"]["entries"]
        _setentry(ents, 0, 0, _getentry(ents, 0, 0) + eps)
        if not _recompute_claims(o, cid):
            continue
        raw = dump(o)
        saved = V.STATEMENTS[cid]
        V.STATEMENTS[cid] = (o["claims"]["upper_bound"], o["claims"]["lower_bound"])
        try:
            V.verify_certificate(raw, expected_id=cid)
            valid_when_pinned = True
        except V.CertError:
            valid_when_pinned = False
        finally:
            V.STATEMENTS[cid] = saved
        if not valid_when_pinned:
            continue      # e.g. reference tolerance 0 already forbids any weakening: not a statement test
        outcome, msg = run_mutant(raw, cid, "pinned statement")
        out.append({"class": "statement_valid_but_weaker_bound", "target": cid, "outcome": outcome,
                    "reason": msg[:160]})
    return out


def psd_kernel_mutants():
    """adversarial NON-PSD symmetric matrices fed straight to the exact LDL^T kernel (rational_psd).  The
    zero-pivot cases have a zero pivot whose remaining Schur row is NONZERO; a kernel that only checks
    'pivot >= 0' would accept them.  Two PSD controls must be accepted."""
    F = Fraction
    cases = {
        "psd_kernel_zero_pivot_2x2": [[0, 1], [1, 0]],
        "psd_kernel_zero_pivot_after_elimination": [[1, 1, 0], [1, 1, 1], [0, 1, 5]],
        "psd_kernel_zero_pivot_last_row_coupled": [[2, 0, 1], [0, 0, 0], [1, 0, 0]],
        "psd_kernel_zero_pivot_rational": [[F(1, 3), F(1, 3), F(1, 7)], [F(1, 3), F(1, 3), F(2, 7)],
                                            [F(1, 7), F(2, 7), F(9)]],
        "psd_kernel_negative_diagonal": [[1, 0], [0, -1]],
        "psd_kernel_negative_schur": [[1, 2], [2, 1]],
        "psd_kernel_tiny_negative_eigen": [[1, 1], [1, 1 + F(-1, E30)]],
        "psd_kernel_asymmetric": [[1, 0], [1, 1]],
    }
    out = []
    for name in sorted(cases):
        M = [[F(x) for x in r] for r in cases[name]]
        ok, _, msg = V.rational_psd(M)
        out.append({"class": name, "target": "rational_psd", "outcome": "survived" if ok else "killed",
                    "reason": msg})
    return out


def parser_kernel_mutants():
    """adversarial strings / values fed straight to the strict scalar parsers.  These exercise the
    re.fullmatch layer on its own (the certificate-level string walk would catch control characters
    first).  int() alone would accept several of them (' 1', '1_000', Unicode digits, '1\n')."""
    out = []
    bad_rats = ["-0", "-0\n", "0\n", "1\n", "\n1", " 1", "1 ", "+1", "01", "-01", "2/4", "3/1", "1/0", "1/",
                "/2", "1/-2", "0/5", "1.0", "1e3", "1_000", "\u0661", "1/\u0662", "", "-", "1//2", "1/2/3",
                "0x10", "\t1", "1\r", "NaN", "Infinity"]
    for i, t in enumerate(bad_rats):
        try:
            V.rat(t)
            res = "survived"
            msg = ""
        except V.CertError as exc:
            res, msg = "killed", str(exc)
        out.append({"class": "parser_kernel_rational_%02d" % i, "target": "rat(%r)" % t, "outcome": res,
                    "reason": msg[:120]})
    bad_ids = ["A01_CHSH\n", "\nA01_CHSH", " A01_CHSH", "A01_CHSH ", "a01_CHSH", "A1_CHSH", "D01_X", "A01-CHSH",
               "A01_", "A01_CH\u0405H", "A01_CHSH\x00"]
    for i, t in enumerate(bad_ids):
        res = "killed" if V.ID_RE.fullmatch(t) is None else "survived"
        out.append({"class": "parser_kernel_id_%02d" % i, "target": "ID_RE.fullmatch(%r)" % t, "outcome": res,
                    "reason": "rejected by ID_RE.fullmatch" if res == "killed" else ""})
    for i, v in enumerate([True, False, "1", None, [1]]):
        try:
            V.an_int(v)
            res, msg = "survived", ""
        except V.CertError as exc:
            res, msg = "killed", str(exc)
        out.append({"class": "parser_kernel_int_%02d" % i, "target": "an_int(%r)" % (v,), "outcome": res,
                    "reason": msg})
    return out


def kernel_known_answer_tests():
    """positive controls (NOT mutants): the kernels must ACCEPT these.  Reported separately."""
    F = Fraction
    out = []
    for name, M in (("psd_control_singular_psd", [[1, 1, 0], [1, 1, 0], [0, 0, 0]]),
                    ("psd_control_full_rank_psd", [[2, 1], [1, 2]]),
                    ("psd_control_zero_matrix", [[0, 0], [0, 0]])):
        ok, _, msg = V.rational_psd([[F(x) for x in r] for r in M])
        out.append({"test": name, "pass": ok, "detail": msg})
    alg = V.build_problem("CHSH", {})["alg"]          # involutions X^2 = 1
    ix = alg.index
    a0, a1, b0 = ix["A0"], ix["A1"], ix["B0"]
    kat = [
        ("nc_same_party_letters_do_not_commute", alg.reduce((a0, a1)) != alg.reduce((a1, a0))),
        ("nc_cross_party_letters_commute", alg.reduce((a0, b0)) == alg.reduce((b0, a0))),
        ("nc_involution_squares_to_one", alg.reduce((a0, a0)) == ()),
        ("nc_involution_cancels_through_commuting_letter", alg.reduce((a0, b0, a0)) == (b0,)),
        ("nc_no_cancellation_through_noncommuting_letter", alg.reduce((a0, a1, a0)) == (a0, a1, a0)),
    ]
    qalg = V.build_problem("I3322", {})["alg"]         # Collins-Gisin projectors P^2 = P
    q1, q2, r1 = qalg.index["A1"], qalg.index["A2"], qalg.index["B1"]
    kat += [("nc_projector_merges_through_commuting_letter", qalg.reduce((q1, r1, q1)) == qalg.reduce((q1, r1))),
            ("nc_projectors_same_party_do_not_commute", qalg.reduce((q1, q2)) != qalg.reduce((q2, q1)))]
    palg = V.build_problem("KCBS", {})["alg"]
    p0, p1 = palg.index["P0"], palg.index["P1"]
    kat += [("nc_projector_idempotent", palg.reduce((p0, p0)) == (p0,)),
            ("nc_exclusive_projectors_annihilate", palg.reduce((p0, p1)) is None)]
    for name, ok in kat:
        out.append({"test": name, "pass": bool(ok), "detail": ""})
    return out


def _manifest_attack(name, man_raw, files, expect):
    try:
        V.check_manifest(man_raw, files)
    except V.CertError as exc:
        msg = str(exc)
        frags = (expect,) if isinstance(expect, str) else expect
        return {"class": name, "target": "MANIFEST.json", "outcome": "killed" if any(f in msg for f in frags)
                else "killed_wrong_reason", "reason": msg[:160]}
    except Exception as exc:          # noqa: BLE001
        return {"class": name, "target": "MANIFEST.json", "outcome": "crash", "reason": type(exc).__name__}
    return {"class": name, "target": "MANIFEST.json", "outcome": "survived", "reason": ""}


def manifest_tamper_mutants(files):
    def mk(fn):
        m = json.loads(MANIFEST.decode("ascii"))
        r = fn(m)
        return r if isinstance(r, bytes) else dump(m)

    def sha_flip(m):
        e = m["certificates"][3]
        e["sha256"] = ("0" if e["sha256"][0] != "0" else "1") + e["sha256"][1:]

    def ub(m):
        e = m["certificates"][5]
        e["upper_bound"] = bump(e["upper_bound"], 1, E15)

    def lb(m):
        e = m["certificates"][-1]
        e["lower_bound"] = bump(e["lower_bound"], 1, E15)

    def order(m):
        c = m["certificates"]
        c[0], c[1] = c[1], c[0]

    def drop(m):
        m["certificates"].pop()

    def extra(m):
        m["certificates"].append(dict(m["certificates"][0]))

    def schema(m):
        m["schema"] = "nc-sos-bell-manifest/v0"

    def upper_hex(m):
        m["certificates"][2]["sha256"] = m["certificates"][2]["sha256"].upper()

    def bool_sha(m):
        m["certificates"][2]["sha256"] = True

    def fam(m):
        m["certificates"][0]["family"] = "B"

    def lvl(m):
        m["certificates"][0]["npa_level"] = "2"

    def fname(m):
        m["certificates"][0]["file"] = m["certificates"][1]["file"]

    def idnl(m):
        m["certificates"][0]["id"] = m["certificates"][0]["id"] + "\n"

    def negzero(m):
        m["certificates"][0]["upper_bound"] = "-0\n"

    def dupkey(m):
        t = dump(m).decode("ascii")
        return ('{"schema":"x",' + t[1:]).encode("ascii")

    def floatlit(m):
        return dump(m).replace(b'"schema"', b'"pad":1.5,"schema"', 1)

    def surrogate(m):
        m["certificates"][0]["file"] = m["certificates"][0]["file"] + "\ud800"

    def pretty(m):
        return (json.dumps(m, indent=1, sort_keys=True) + "\n").encode("ascii")

    attacks = [
        ("manifest_sha256_flipped", sha_flip, "sha256 mismatch"),
        ("manifest_upper_bound_changed", ub, "pinned statement"),
        ("manifest_lower_bound_changed", lb, "pinned statement"),
        ("manifest_entries_reordered", order, "id/order mismatch"),
        ("manifest_entry_dropped", drop, "entries"),
        ("manifest_entry_duplicated", extra, "entries"),
        ("manifest_schema", schema, "manifest schema"),
        ("manifest_sha256_uppercase", upper_hex, "malformed manifest sha256"),
        ("manifest_sha256_bool", bool_sha, "malformed manifest sha256"),
        ("manifest_family_swapped", fam, "family"),
        ("manifest_level_swapped", lvl, "NPA level"),
        ("manifest_file_name_swapped", fname, "file name"),
        ("manifest_id_trailing_newline", idnl, ("id/order mismatch", "U+000A")),
        ("manifest_bound_negative_zero_newline", negzero, ("malformed rational", "U+000A")),
        ("manifest_duplicate_key", dupkey, "duplicate JSON key"),
        ("manifest_float_literal", floatlit, "float literal"),
        ("manifest_lone_surrogate", surrogate, "non-printable or non-ASCII"),
        ("manifest_not_canonical", pretty, "canonical JSON"),
    ]
    out = []
    for name, fn, expect in attacks:
        out.append(_manifest_attack(name, mk(fn), files, expect))
    # certificate bytes edited in a math-neutral place (notes): only the manifest binding catches it
    tgt = sorted(files)[0]
    f2 = dict(files)
    o = json.loads(f2[tgt].decode("ascii"))
    o["notes"] = o["notes"] + " (edited)"
    f2[tgt] = dump(o)
    out.append(_manifest_attack("manifest_cert_notes_edited", MANIFEST, f2, "sha256 mismatch"))
    f3 = dict(files)
    f3[tgt] = files[sorted(files)[1]]
    out.append(_manifest_attack("manifest_cert_bytes_replaced", MANIFEST, f3, "sha256 mismatch"))
    return out


def manifest_mutants():
    out = []
    files = {k + ".json": v for k, v in CERTS.items()}
    base = V.run_all(dict(files), MANIFEST)
    out.append({"class": "manifest_baseline_passes", "target": "manifest",
                "outcome": "ok" if base["ALL_PASS"] else "baseline_failed", "reason": ""})
    f2 = dict(files)
    del f2[sorted(f2)[0]]
    r = V.run_all(f2, MANIFEST)
    out.append({"class": "manifest_missing_certificate", "target": "manifest",
                "outcome": "killed" if (not r["ALL_PASS"] and r["missing"]) else "survived", "reason": str(r["missing"])})
    f3 = dict(files)
    f3["Z99_rogue.json"] = files[sorted(files)[0]]
    r = V.run_all(f3, MANIFEST)
    out.append({"class": "manifest_unexpected_certificate", "target": "manifest",
                "outcome": "killed" if (not r["ALL_PASS"] and r["unexpected"]) else "survived",
                "reason": str(r["unexpected"])})
    f4 = dict(files)
    a, b = sorted(files)[0], sorted(files)[1]
    f4[a], f4[b] = files[b], files[a]
    r = V.run_all(f4, MANIFEST)
    out.append({"class": "manifest_files_swapped", "target": "manifest",
                "outcome": "killed" if (not r["ALL_PASS"] and len(r["rejected"]) == 2) else "survived",
                "reason": "; ".join(x["reason"] for x in r["rejected"])})
    r = V.run_all(dict(files), None)
    out.append({"class": "manifest_absent", "target": "manifest",
                "outcome": "killed" if (not r["ALL_PASS"] and r["manifest"] == "MISSING") else "survived",
                "reason": r["manifest"]})
    out.extend(manifest_tamper_mutants(files))
    return out


def main():
    results = []
    for name, fn, expect in CLASSES:
        for cid in targets_for(name):
            raw = fn(cid)
            if raw is None or raw == CERTS[cid]:
                continue
            outcome, msg = run_mutant(raw, cid, expect)
            results.append({"class": name, "target": cid, "outcome": outcome, "reason": msg[:160]})
    results.extend(statement_mutants())
    results.extend(psd_kernel_mutants())
    results.extend(parser_kernel_mutants())
    results.extend(audit_mutants())
    man = manifest_mutants()
    baseline_ok = man[0]["outcome"] == "ok"
    results.extend(man[1:])
    classes = sorted(set(r["class"] for r in results))
    n = len(results)
    killed = sum(1 for r in results if r["outcome"] == "killed")
    survived = [r for r in results if r["outcome"] == "survived"]
    crashes = [r for r in results if r["outcome"] == "crash"]
    wrong = [r for r in results if r["outcome"] == "killed_wrong_reason"]
    per_class = {}
    for r in results:
        pc = per_class.setdefault(r["class"], {"mutants": 0, "killed": 0})
        pc["mutants"] += 1
        pc["killed"] += r["outcome"] == "killed"
    rep = {"suite": "mutate_nc_sos_bell.py", "baseline_all_pass": baseline_ok, "n_mutants": n,
           "n_classes": len(classes), "n_killed": killed, "kill_rate": "%d/%d" % (killed, n),
           "survivors": survived, "crashes": crashes, "killed_wrong_reason": wrong, "per_class": per_class,
           "mutants": results}
    kats = kernel_known_answer_tests()
    rep["kernel_known_answer_tests"] = kats
    rep["kernel_kats_pass"] = "%d/%d" % (sum(1 for t in kats if t["pass"]), len(kats))
    own = [v for v in V.self_audit(path=os.path.abspath(__file__)) if "verify_nc_sos_bell" not in v]
    rep["self_audit_violations"] = own
    rep["ALL_KILLED"] = (not own and baseline_ok and all(t["pass"] for t in kats) and killed == n and not survived and not crashes and not wrong
                         and n >= 200 and len(classes) >= 40)
    sys.stdout.write(json.dumps(rep, indent=1, sort_keys=True) + "\n")
    return 0 if rep["ALL_KILLED"] else 1


if __name__ == "__main__":
    sys.exit(main())
