#!/usr/bin/env python3
"""Adversarial mutation and source-audit suite for verify_heisenberg_lti.py.

Every mutant must be rejected.  A mutant is a certificate that is no longer a
proof of its stated bound (or a verifier whose internal data has been damaged at
run time); an accepted mutant is a survivor and makes this script exit 1.
Unmutated controls must be accepted, so that "reject everything" cannot pass.
"""
import ast
import copy
import json
import os
import sys

BASE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE)
sys.dont_write_bytecode = True
import verify_heisenberg_lti as V  # noqa: E402

CERTS = os.path.join(BASE, "certificates")
MG = "chain_J2_0p5_majumdar_ghosh_3site.json"
C8 = "chain_J2_0p0_aux_8site.json"
STAR = "kagome_aux_star12.json"
DIA = "square_J2_0p5_aux_diamond13_6spin.json"
BIG = "square_J2_0p5_b16.json"
UP = "square_J2_0p5_upper_tile4x4.json"


def load(name):
    with open(os.path.join(CERTS, name), "rb") as fh:
        return json.loads(fh.read())


# ------------------------------------------------------------ source audit

def audit(path, modules):
    """No float literal, no true division, no assert, no float/complex names."""
    with open(path, "rb") as fh:
        tree = ast.parse(fh.read())
    problems = []
    for node in ast.walk(tree):
        line = getattr(node, "lineno", 0)
        if isinstance(node, ast.Assert):
            problems.append("assert at %d" % line)
        if isinstance(node, ast.Constant) and type(node.value).__name__ in ("float", "complex"):
            problems.append("float literal at %d" % line)
        if isinstance(node, (ast.BinOp, ast.AugAssign)) and isinstance(node.op, ast.Div):
            problems.append("true division at %d" % line)
        if isinstance(node, ast.Name) and node.id in ("float", "complex", "round", "eval", "exec"):
            problems.append("name %s at %d" % (node.id, line))
        if isinstance(node, ast.Attribute) and node.attr in ("sqrt", "exp", "log", "fsum", "limit_denominator"):
            problems.append("attribute %s at %d" % (node.attr, line))
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            mods = [a.name for a in node.names] if isinstance(node, ast.Import) else [node.module]
            for m in mods:
                if m not in modules:
                    problems.append("import %s at %d" % (m, line))
    return problems


# --------------------------------------------------------------- mutations

def bump_e(num, den):
    def f(c):
        a, b = c["e_lb"]
        c["e_lb"] = [a*den + num*b, b*den]
    return f


def term_index(c, pairs, skip=0):
    return [i for i, t in enumerate(c["terms"]) if len(t[1]) == pairs][skip]


def bump_term(pairs, delta, skip=0):
    def f(c):
        c["terms"][term_index(c, pairs, skip)][0] += delta
    return f


def drop_term(pairs, skip=0):
    def f(c):
        del c["terms"][term_index(c, pairs, skip)]
    return f


def dup_term(c):
    c["terms"].append(copy.deepcopy(c["terms"][0]))


def setter(key, value):
    def f(c):
        c[key] = value
    return f


def edit(fn):
    return fn


def gauge_shift(pairs, amount):
    """Move weight between two terms of the same lattice orbit: the sum rule still
    holds, so only the positivity test can reject the mutant."""
    def f(c):
        lat = V.Lattice(c["lattice"])
        sites = [tuple(s) for s in c["sites"]]
        group = [tuple(p) for p in c["group"]]
        seen = {}
        for i, (_, pi) in enumerate(c["terms"]):
            if len(pi) != pairs:
                continue
            key = lat.canon(tuple(sorted(tuple(sorted((sites[a], sites[b]))) for a, b in pi)))[0]
            size = len({V.map_pairs([tuple(e) for e in pi], p) for p in group})
            if key in seen:
                j, other = seen[key]
                c["terms"][i][0] += amount*c["denominator"]*other
                c["terms"][j][0] -= amount*c["denominator"]*size
                return
            seen[key] = (i, size)
        raise RuntimeError("no gauge pair")
    return f


def swap_sites(c):
    c["sites"][0], c["sites"][-1] = c["sites"][-1], c["sites"][0]


def move_site(dx, dy):
    def f(c):
        c["sites"][-1] = [c["sites"][-1][0]+dx, c["sites"][-1][1]+dy]
    return f


def group_op(kind):
    def f(c):
        g = c["group"]
        if kind == "drop":
            g.pop()
        elif kind == "repeat":
            g.append(list(g[-1]))
        elif kind == "noident":
            g[0], g[1] = g[1], g[0]
        elif kind == "fake":
            p = list(g[0])
            p[0], p[1] = p[1], p[0]
            c["group"] = [g[0], p]
        elif kind == "notperm":
            g[-1] = [0]*len(g[0])
        elif kind == "trivial":
            c["group"] = [g[0]]
        elif kind == "empty":
            c["group"] = []
    return f


def pair_op(kind):
    def f(c):
        t = c["terms"][term_index(c, 1)]
        if kind == "same":
            t[1] = [[0, 0]]
        elif kind == "range":
            t[1] = [[0, len(c["sites"])]]
        elif kind == "overlap":
            t[1] = [[0, 1], [1, 2]]
        elif kind == "order":
            t[1] = [[t[1][0][1], t[1][0][0]]]
        elif kind == "empty":
            t[1] = []
        elif kind == "float":
            t[0] = Half()
    return f


class Half:
    """Serialised as a floating literal (see to_json)."""


def to_json(c):
    return json.dumps(c, default=lambda o: "@@HALF@@").replace('"@@HALF@@"', "0" + "." + "5")


# run-time damage to the verifier's internal data

def patch_drop_sector(which):
    orig = V.sector_plan

    def f(*a):
        plan, partners = orig(*a)
        plan = list(plan)
        del plan[which]
        return plan, partners
    V.sector_plan = f


def patch_double_sector():
    orig = V.sector_plan

    def f(*a):
        plan, partners = orig(*a)
        return [plan[0]] + [plan[0]] + list(plan[2:]), partners
    V.sector_plan = f


def patch_character():
    orig = V.sector_plan

    def f(*a):
        plan, partners = orig(*a)
        h, chi, m = plan[0]
        bad = dict(chi)
        bad[h[-1]] = -bad[h[-1]]
        return [(h, bad, m)] + list(plan[1:]), partners
    V.sector_plan = f


def patch_multiplicity():
    orig = V.sector_plan

    def f(*a):
        plan, partners = orig(*a)
        h, chi, m = plan[0]
        return [(h, chi, m+1)] + list(plan[1:]), partners
    V.sector_plan = f


def patch_su2_diagonal():
    """Replace every swap by its diagonal (Ising) part: no longer SU(2) invariant."""
    def f(terms, vec):
        out = {}
        for s, a in vec.items():
            for c, pairs in terms:
                if all(not ((s >> i ^ s >> j) & 1) for i, j in pairs):
                    out[s] = out.get(s, 0) + c*a
        return {k: v for k, v in out.items() if v}
    V.apply_terms = f


def patch_su2_sign():
    """Swap with a minus sign on antiparallel spins: breaks [W,S^-]=0."""
    def f(terms, vec):
        out = {}
        for s, a in vec.items():
            for c, pairs in terms:
                t, sg = s, 1
                for i, j in pairs:
                    if (t >> i ^ t >> j) & 1:
                        t ^= (1 << i) | (1 << j)
                        sg = -sg
                out[t] = out.get(t, 0) + sg*c*a
        return {k: v for k, v in out.items() if v}
    V.apply_terms = f


def patch_ldl_entry(delta, diagonal):
    orig = V.ldl_fraction

    def f(rows):
        r = [list(x) for x in rows]
        if diagonal or len(r) == 1:
            r[-1][-1] -= delta
        else:
            r[0][-1] += delta
            r[-1][0] += delta
        return orig(r)
    V.ldl_fraction = f


def patch_chol_entry(where):
    """Damage one matrix entry so strongly that a 2x2 minor becomes negative."""
    orig = V.cholesky_dominant

    def f(rows, dmax, shift):
        n = len(rows)
        rows = list(rows)
        if where == "offdiagonal":
            rows[0] += (dmax + dmax//2) << (V.SLOT*(n-2))
        else:
            j = n//2
            rows[j] -= (dmax + 1) << (V.SLOT*(n-1-j))
        return orig(rows, dmax, shift)
    V.cholesky_dominant = f


def patch_no_shift():
    """Without the diagonal shift the remainder is not diagonally dominant."""
    orig = V.cholesky_dominant
    V.cholesky_dominant = lambda rows, dmax, shift: orig(rows, dmax, 0)


def patch_flip_orbit():
    """Assign a wrong orbit length, damaging block normalisation and dimensions."""
    orig = V.compose
    V.compose = lambda p, q: tuple(reversed(orig(p, q)))


def upper_op(kind):
    def f(c):
        if kind == "lower":
            a, b = c["e_ub"]
            c["e_ub"] = [a*1000 - b//1000, b*1000]
        elif kind == "amp":
            c["amplitudes"][0][1] += 40000
        elif kind == "dup":
            c["amplitudes"].append(list(c["amplitudes"][0]))
        elif kind == "sz":
            c["amplitudes"][0][0] ^= 1
        elif kind == "zero":
            for a in c["amplitudes"]:
                a[1] = 0
        elif kind == "j2":
            c["couplings"]["J2"] = [3, 5]
            c["e_ub"] = [c["e_ub"][0]*2, c["e_ub"][1]]
        elif kind == "tile":
            c["tile"] = [4, 5]
        elif kind == "cheaper":
            a, b = c["couplings"]["J2"]
            c["couplings"]["J2"] = [a*10 - b, b*10]
            c["e_ub"] = [c["e_ub"][0]*11, c["e_ub"][1]*10]
    return f


def per_certificate(add):
    """Generic mutants applied to every file of the certificate directory."""
    names = sorted(f for f in os.listdir(CERTS) if f.endswith(".json"))
    for name in names:
        c, tag = load(name), "[%s]" % name[:-5]
        if c["kind"] == "upper":
            add(tag + " e_ub lowered by 1e-6", name,
                lambda c: c.__setitem__("e_ub", [c["e_ub"][0]*10**6 - c["e_ub"][1],
                                                 c["e_ub"][1]*10**6]))
            add(tag + " one amplitude changed", name, upper_op("amp"))
            add(tag + " J2 lowered, energy lowered", name, upper_op("cheaper"))
            continue
        add(tag + " e_lb + 2e-5", name, bump_e(2, 10**5))
        add(tag + " one 2-spin coefficient + 1 unit", name, bump_term(1, 1))
        add(tag + " last coefficient - 1 unit", name,
            lambda c: c["terms"][-1].__setitem__(0, c["terms"][-1][0]-1))
        add(tag + " last coefficient dropped", name, lambda c: c["terms"].pop())
        add(tag + " identity coefficient - 1", name,
            lambda c: c.__setitem__("identity", c["identity"]-1))
        add(tag + " J1 = 1 + 1e-9", name,
            lambda c: c["couplings"].__setitem__("J1", [10**9+1, 10**9]))
        add(tag + " last site moved far away", name, move_site(40, 0))
        if len(c["terms"]) > 2:
            add(tag + " zero-sum 2-spin gauge move", name, gauge_shift(1, 1))
        if len(c["group"]) > 1:
            add(tag + " symmetry operation repeated", name, group_op("repeat"))
    return names


def build():
    m = []

    def add(name, cert, change=None, patch=None):
        m.append((name, cert, change, patch))
    # energy raised
    add("MG: e_lb + 1e-12", MG, bump_e(1, 10**12))
    add("MG: e_lb + 1e-30", MG, bump_e(1, 10**30))
    for tag, cert in (("chain8", C8), ("star12", STAR), ("diamond13", DIA)):
        for k, den in (("1e-5", 10**5), ("1e-4", 10**4), ("1e-2", 100)):
            add("%s: e_lb + %s" % (tag, k), cert, bump_e(1, den))
    add("b16: e_lb + 2e-5", BIG, bump_e(2, 10**5))
    # single coefficients: 2-, 4- and 6-spin orbits
    for tag, cert, sizes in (("MG", MG, (1,)), ("chain8", C8, (1,)), ("star12", STAR, (1, 2)),
                             ("diamond13", DIA, (1, 2, 3)), ("b16", BIG, (1, 2))):
        for s in sizes:
            add("%s: one %d-spin coefficient + 1 unit" % (tag, 2*s), cert, bump_term(s, 1))
            add("%s: one %d-spin coefficient dropped" % (tag, 2*s), cert, drop_term(s))
    add("diamond13: other 4-spin coefficient - 1 unit", DIA, bump_term(2, -1, 7))
    add("diamond13: other 6-spin coefficient - 1 unit", DIA, bump_term(3, -1, 11))
    # gauge moves that keep the sum rule but destroy positivity
    add("chain8: large zero-sum 2-spin gauge move", C8, gauge_shift(1, 1))
    add("star12: large zero-sum 2-spin gauge move", STAR, gauge_shift(1, 1))
    add("diamond13: large zero-sum 2-spin gauge move", DIA, gauge_shift(1, 1))
    add("diamond13: large zero-sum 4-spin gauge move", DIA, gauge_shift(2, 1))
    add("diamond13: large zero-sum 6-spin gauge move", DIA, gauge_shift(3, 1))
    # constants and couplings
    for tag, cert in (("MG", MG), ("diamond13", DIA), ("b16", BIG)):
        add("%s: identity coefficient + 1" % tag, cert,
            edit(lambda c: c.__setitem__("identity", c["identity"]+1)))
        add("%s: denominator + 1" % tag, cert,
            edit(lambda c: c.__setitem__("denominator", c["denominator"]+1)))
    add("diamond13: claims J2=0.6", DIA, edit(lambda c: c["couplings"].__setitem__("J2", [3, 5])))
    add("diamond13: claims J2=0", DIA, edit(lambda c: c["couplings"].__setitem__("J2", [0, 1])))
    add("diamond13: claims J1=2", DIA, edit(lambda c: c["couplings"].__setitem__("J1", [2, 1])))
    add("star12: J2 on kagome", STAR, edit(lambda c: c["couplings"].__setitem__("J2", [1, 2])))
    add("diamond13: chain lattice", DIA, setter("lattice", "chain"))
    add("diamond13: triangular lattice", DIA, setter("lattice", "triangular"))
    add("star12: triangular lattice", STAR, setter("lattice", "triangular"))
    add("star12: unknown lattice", STAR, setter("lattice", "hyperkagome"))
    # geometry
    add("diamond13: site moved", DIA, move_site(1, 0))
    add("diamond13: two sites exchanged", DIA, swap_sites)
    add("star12: site moved onto a void", STAR, move_site(0, 1))
    add("diamond13: repeated site", DIA,
        edit(lambda c: c["sites"].__setitem__(1, list(c["sites"][0]))))
    # symmetry group
    for k in ("drop", "repeat", "noident", "fake", "notperm", "trivial", "empty"):
        add("diamond13: group %s" % k, DIA, group_op(k))
    # operators
    for k in ("same", "range", "overlap", "order", "empty", "float"):
        add("diamond13: pair %s" % k, DIA, pair_op(k))
    add("diamond13: duplicate term", DIA, dup_term)
    add("diamond13: e_lb denominator 0", DIA, setter("e_lb", [-1, 0]))
    add("diamond13: e_lb as string", DIA, setter("e_lb", "-0.5"))
    add("diamond13: unknown kind", DIA, setter("kind", "axiom"))
    # damaged verifier state
    for w in (0, 2, 4):
        add("diamond13: symmetry sector %d dropped" % w, DIA, None, lambda w=w: patch_drop_sector(w))
    add("chain8: symmetry sector dropped", C8, None, lambda: patch_drop_sector(1))
    add("star12: symmetry sector dropped", STAR, None, lambda: patch_drop_sector(3))
    add("diamond13: sector used twice (not orthogonal)", DIA, None, patch_double_sector)
    add("star12: sector used twice (not orthogonal)", STAR, None, patch_double_sector)
    add("diamond13: sign of one character flipped", DIA, None, patch_character)
    add("star12: sign of one character flipped", STAR, None, patch_character)
    add("diamond13: wrong multiplicity", DIA, None, patch_multiplicity)
    add("MG: swaps replaced by Ising part", MG, None, patch_su2_diagonal)
    add("diamond13: swaps replaced by Ising part", DIA, None, patch_su2_diagonal)
    add("diamond13: antiparallel sign flipped", DIA, None, patch_su2_sign)
    add("MG: one diagonal matrix entry - 1", MG, None, lambda: patch_ldl_entry(1, True))
    add("chain8: one off-diagonal entry damaged", C8, None, lambda: patch_ldl_entry(1 << 40, False))
    add("star12: one off-diagonal entry damaged", STAR, None, lambda: patch_chol_entry("offdiagonal"))
    add("diamond13: one off-diagonal entry damaged", DIA, None, lambda: patch_chol_entry("offdiagonal"))
    add("diamond13: one diagonal entry damaged", DIA, None, lambda: patch_chol_entry("diagonal"))
    add("diamond13: remainder not dominated", DIA, None, patch_no_shift)
    add("diamond13: group law corrupted", DIA, None, patch_flip_orbit)
    # upper bounds
    for k in ("lower", "amp", "dup", "sz", "zero", "j2", "tile"):
        add("upper bound: %s" % k, UP, upper_op(k))
    names = per_certificate(add)
    return m, names


def outcome(cert_name, change, patch):
    """'accepted', 'rejected: why', or 'broken mutant: ...' (never counted as a kill).

    The exception list is the one that verify_heisenberg_lti.process treats as FAIL."""
    c = load(cert_name)
    try:
        if change is not None:
            change(c)
        text = to_json(c)
        if change is not None and text == to_json(load(cert_name)):
            return "broken mutant: certificate unchanged"
        if patch is not None:
            patch()
    except Exception as exc:
        return "broken mutant: %s %s" % (type(exc).__name__, exc)
    try:
        c = json.loads(text, parse_float=V._no_float, parse_constant=V._no_float)
        if c["kind"] == "lower":
            V.verify_lower(c, {})
        elif c["kind"] == "upper":
            V.verify_upper(c)
        else:
            raise V.Reject("unknown kind")
    except V.Reject as exc:
        return "rejected: %s" % exc
    except (KeyError, TypeError, ValueError, OverflowError, IndexError) as exc:
        return "rejected: %s (%s)" % (type(exc).__name__, exc)
    return "accepted"


def in_child(tasks, jobs):
    """Run outcome(*task) in forked children, so run-time patches cannot leak."""
    res, live, k = [None]*len(tasks), {}, 0
    order = sorted(range(len(tasks)), key=lambda i: -os.path.getsize(
        os.path.join(CERTS, tasks[i][0])))
    while k < len(order) or live:
        while k < len(order) and len(live) < jobs:
            i = order[k]
            k += 1
            rd, wr = os.pipe()
            pid = os.fork()
            if pid == 0:
                code = 1
                try:
                    os.close(rd)
                    with os.fdopen(wr, "w") as out:
                        out.write(outcome(*tasks[i]))
                    code = 0
                finally:
                    os._exit(code)
            os.close(wr)
            live[pid] = (i, rd)
        pid, status = os.wait()
        i, rd = live.pop(pid)
        with os.fdopen(rd, "r") as inp:
            text = inp.read()
        res[i] = text if status == 0 and text else "crash: worker died"
    return res


def main():
    bad = 0
    allowed = ("hashlib", "json", "os", "sys", "fractions", "math")
    for f, mods in (("verify_heisenberg_lti.py", allowed),
                    ("mutate_heisenberg_lti.py", ("ast", "copy", "json", "os", "sys",
                                                  "verify_heisenberg_lti"))):
        p = audit(os.path.join(BASE, f), mods)
        print("audit %s: %s" % (f, "clean (0 float literals, 0 true divisions, 0 asserts)"
                                if not p else "; ".join(p)))
        bad += len(p)
    muts, files = build()
    names = [m[0] for m in muts]
    if len(set(names)) != len(names) or len(names) < 60:
        print("mutation list is not >= 60 distinct entries")
        bad += 1
    controls = files      # every unmutated file must be accepted
    tasks = [(c, None, None) for c in controls] + [m[1:] for m in muts]
    res = in_child(tasks, min(6, os.cpu_count() or 1))
    for c, r in zip(controls, res):
        print("control %s: %s" % (c, r))
        bad += r != "accepted"
    killed = 0
    for name, r in zip(names, res[len(controls):]):
        ok = r.startswith("rejected")
        killed += ok
        print("%s %s -> %s" % ("killed  " if ok else "SURVIVED", name, r))
    print("certificate files covered: %d of %d" % (
        len({m[1] for m in muts} & set(files)), len(files)))
    bad += {m[1] for m in muts} != set(files)
    print("mutants: %d, killed: %d, survivors: %d" % (len(names), killed, len(names)-killed))
    bad += len(names) - killed
    print("RESULT: %s" % ("PASS" if bad == 0 else "FAIL"))
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
