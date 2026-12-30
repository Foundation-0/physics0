#!/usr/bin/env python3
"""Boundary-condition / adversarial-input tests of the candidate verifier.

Every case is run against the candidate entry points (loaded read-only from the snapshot,
never modified) and, where meaningful, against the independent recheck in this directory.
A case is "as expected" when the candidate behaves as the expected column states
(reject = raises ValueError; accept = returns).  Non-ValueError exceptions are recorded
separately: they fail closed but bypass the candidate's own error contract.

Usage:  python3 -I -B check_boundaries.py [--candidate DIR]
"""
import copy
import hashlib
import json
import os
import sys
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location

HERE = os.path.dirname(os.path.abspath(__file__))
SNAP = HERE


def load_module(name, path):
    spec = spec_from_file_location(name, path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


ARGS = sys.argv[1:]
CAND_DIR = SNAP
if ARGS[:1] == ["--candidate"]:
    CAND_DIR = ARGS[1]
v = load_module("candidate_verifier", os.path.join(CAND_DIR, "verify_spin_liquids_lti.py"))
r = load_module("independent_recheck", os.path.join(HERE, "independent_spin_liquids_recheck.py"))

RESULTS = []


def raw_of(job):
    with open(os.path.join(CAND_DIR, "certificates", "%s_%d_%d.json" % job), "rb") as fh:
        return fh.read()


def run_candidate(raw, job):
    try:
        v.verify(v.loads(raw), job)
    except ValueError as exc:
        return "reject", "ValueError: %s" % str(exc)[:60]
    except Exception as exc:                       # fail-closed, but outside the contract
        return "crash", "%s" % type(exc).__name__
    return "accept", ""


def run_recheck(raw, job):
    out = r.verify_bytes(raw, job)
    if out["ok"]:
        return "accept"
    return "reject"


def case(cid, category, desc, raw, job, expect="reject", recheck=True, ref="", ind_expect=None):
    """ind_expect: expected independent-recheck outcome when it deliberately differs (format-only
    rules such as permutation order or sha256 commitments are not mathematical conditions)."""
    got, msg = run_candidate(raw, job)
    ind = run_recheck(raw, job) if recheck else "n/a"
    ok = (got == expect) or (expect == "reject" and got == "crash")
    contract = "" if got != "crash" else " (non-ValueError)"
    ind_ok = ind in ("n/a", ind_expect or expect)
    if ind_expect and ind == ind_expect:
        ind = ind + " (format-only rule; same operator)"
    RESULTS.append((cid, category, desc, expect, got + contract, msg, ind,
                    "as expected" if ok and ind_ok else "UNEXPECTED", ref))


def direct(cid, category, desc, func, args, expect, ref=""):
    try:
        func(*args)
        got, msg = "accept", ""
    except ValueError as exc:
        got, msg = "reject", "ValueError: %s" % str(exc)[:60]
    except Exception as exc:
        got, msg = "crash", type(exc).__name__
    ok = got == expect or (expect == "reject" and got == "crash")
    RESULTS.append((cid, category, desc, expect, got, msg, "n/a", "as expected" if ok else "UNEXPECTED", ref))


def dumps(obj):
    return json.dumps(obj, separators=(",", ":")).encode("ascii")


def mutate(job, path, value, delete=False):
    obj = json.loads(raw_of(job))
    tgt = obj
    for k in path[:-1]:
        tgt = tgt[k]
    if delete:
        del tgt[path[-1]]
    else:
        tgt[path[-1]] = value
    return dumps(obj)


def text_sub(job, old, new):
    raw = raw_of(job).decode("ascii")
    if old not in raw:
        raise SystemExit("locator missing: " + old)
    return raw.replace(old, new, 1).encode("utf-8")


def recommit(obj, lat):
    """Recompute the candidate's block digests so that only the mathematics can reject."""
    for k, p in enumerate(obj["patches"]):
        parsed = v.parse_patch(lat, k, p)
        p["blocks"] = [v.descriptor(M) for M in v.blocks(parsed)]
    return obj


def lower_from(obj):
    q = Fraction(obj["identity"] + sum(p["floor"] for p in obj["patches"]), obj["denominator"])
    return [q.numerator, q.denominator]


def wrapped_tile_energy(lat, couplings, tile):
    """WRONG accounting on purpose: every bond whose far end has the residue of a tile site is
    evaluated as an intra-tile correlation (periodic wrap inside a single tile)."""
    lx, ly = tile["lx"], tile["ly"]
    sites = [tuple(s) for s in tile["sites"]]
    n = len(sites)
    res = {(x % lx, y % ly): i for i, (x, y) in enumerate(sites)}
    states = r.middle_states(n)
    half = len(states) // 2
    full = (1 << n) - 1
    psi = {}
    for k in range(half):
        psi[states[k]] = tile["amplitudes"][k]
        psi[full ^ states[k]] = tile["amplitudes"][k]
    norm = sum(c * c for c in psi.values())

    def corr(i, k):
        if i == k:
            return Fraction(3, 4)
        bi, bk = 1 << i, 1 << k
        s = 0
        for z, c in psi.items():
            if bool(z & bi) == bool(z & bk):
                s += c * c
            else:
                s += c * (2 * psi[z ^ bi ^ bk] - c)
        return Fraction(s, 4 * norm)
    E = Fraction(0)
    for i, p in enumerate(sites):
        for q, f in r.neighbours(lat, p):
            k = res[(q[0] % lx, q[1] % ly)]
            E += couplings[f] * corr(i, k) / 2
    return E / n


def main():
    ctl = ("ss", 1, 2)
    tri = ("tri", 1, 8)
    ss45 = ("ss", 4, 5)
    base_ctl = json.loads(raw_of(ctl))

    # --- baselines
    case("B1", "baseline", "unmodified control ss_1_2", raw_of(ctl), ctl, "accept")
    case("B2", "baseline", "unmodified tri_1_8", raw_of(tri), tri, "accept")
    case("B3", "baseline", "coupling keys reordered {Jp,J} (semantics unchanged)",
         text_sub(ctl, '"couplings":{"J":[1,2],"Jp":[1,1]}', '"couplings":{"Jp":[1,1],"J":[1,2]}'), ctl, "accept")

    # --- strict JSON
    case("J1", "json", "duplicate top-level key identity",
         text_sub(ctl, '"identity":', '"identity":0,"identity":'), ctl, ref="L134-139")
    case("J2", "json", "duplicate key inside couplings",
         text_sub(ctl, '"J":[1,2]', '"J":[1,3],"J":[1,2]'), ctl, ref="L134-139")
    case("J3", "json", "duplicate key inside tile",
         text_sub(ctl, '"lx":2', '"lx":4,"lx":2'), ctl, ref="L134-139")
    case("J4", "json", "duplicate key inside a block record",
         text_sub(ctl, '"size":460', '"size":1,"size":460'), ctl, ref="L134-139")
    for i, tok in enumerate(("1.0", "1e3", "-0.0", "NaN", "Infinity", "-Infinity")):
        case("J5.%d" % i, "json", "real/nonfinite token %s as identity" % tok,
             text_sub(ctl, '"identity":-3750000', '"identity":' + tok), ctl, ref="L142-148")
    case("J6", "json", "invalid UTF-8 byte", raw_of(ctl)[:-1] + b"\xff}", ctl, ref="L146")
    case("J7", "json", "trailing garbage after document", raw_of(ctl) + b" x", ctl, ref="L146")
    case("J8", "json", "top-level array", b"[1,2,3]", ctl, ref="L152")
    case("J9", "json", "5000-digit integer (int-string limit)",
         text_sub(ctl, '"identity":-3750000', '"identity":' + "9" * 5000), ctl, ref="L146")
    case("J10", "json", "deeply nested arrays (100000 levels) in extra field",
         text_sub(ctl, '"identity":', '"zz":' + "[" * 100000 + "]" * 100000 + ',"identity":'), ctl, ref="L146")

    # --- schema
    case("S1", "schema", "unknown top-level field", mutate(ctl, ["extra"], 0), ctl, ref="L439")
    case("S2", "schema", "missing e_ub", mutate(ctl, ["e_ub"], None, True), ctl, ref="L439")
    case("S3", "schema", "unknown field in patch", mutate(ctl, ["patches", 0, "note"], 1), ctl, ref="L179")
    case("S4", "schema", "unknown field in tile", mutate(ctl, ["tile", "energy"], [0, 1]), ctl, ref="L384")
    case("S5", "schema", "unknown field in block record", mutate(ctl, ["patches", 0, "blocks", 0, "rank"], 1), ctl, ref="L192")
    case("S6", "schema", "denominator as string", mutate(ctl, ["denominator"], "10000000"), ctl, ref="L447")
    case("S7", "schema", "lattice label tri in SS file", mutate(ctl, ["lattice"], "tri"), ctl, ref="L440")
    case("S8", "schema", "extra coupling J3", mutate(ctl, ["couplings", "J3"], [0, 1]), ctl, ref="L443")

    # --- bool-as-int
    for cid, path in (("T1", ["patches", 0, "sites", 1, 1]), ("T2", ["patches", 0, "permutations", 0, 1]),
                      ("T3", ["patches", 0, "terms", 0, 1, 0, 0]), ("T4", ["patches", 0, "terms", 0, 0]),
                      ("T5", ["patches", 0, "floor"]), ("T6", ["tile", "amplitudes", 1]),
                      ("T7", ["couplings", "Jp", 0]), ("T8", ["couplings", "Jp", 1]),
                      ("T9", ["e_lb", 0]), ("T10", ["patches", 0, "blocks", 0, "size"])):
        obj = json.loads(raw_of(ctl))
        tgt = obj
        for k in path[:-1]:
            tgt = tgt[k]
        val = tgt[path[-1]]
        tgt[path[-1]] = bool(val) if val in (0, 1) else True
        case(cid, "bool", "boolean %r at %s" % (tgt[path[-1]], "/".join(map(str, path))), dumps(obj), ctl, ref="L29-30")
    obj = json.loads(raw_of(ctl))
    obj["tile"]["lx"] = True
    case("T11", "bool", "boolean tile lx", dumps(obj), ctl, ref="L386")

    # --- denominators and fractions
    case("D1", "fraction", "e_lb denominator 0", mutate(ctl, ["e_lb"], [-3, 0]), ctl, ref="L165-170")
    case("D2", "fraction", "e_lb negative denominator [3,-8]", mutate(ctl, ["e_lb"], [3, -8]), ctl, ref="L167")
    case("D3", "fraction", "e_lb unreduced [-6,16]", mutate(ctl, ["e_lb"], [-6, 16]), ctl, ref="L169")
    case("D4", "fraction", "coupling unreduced J=[2,4]", mutate(ctl, ["couplings", "J"], [2, 4]), ctl, ref="L169")
    case("D5", "fraction", "scale denominator 10^7+1", mutate(ctl, ["denominator"], 10 ** 7 + 1), ctl, ref="L447")
    case("D6", "fraction", "scale denominator 0", mutate(ctl, ["denominator"], 0), ctl, ref="L447")
    case("D7", "fraction", "scale denominator -10^7", mutate(ctl, ["denominator"], -10 ** 7), ctl, ref="L447")
    case("D8", "fraction", "e_ub denominator 0", mutate(ctl, ["e_ub"], [-3, 0]), ctl, ref="L448")

    # --- coupling / filename consistency
    case("C1", "coupling", "ss_4_5 with J shifted to 41/50", mutate(ss45, ["couplings", "J"], [41, 50]), ss45, ref="L445")
    case("C2", "coupling", "ss_4_5 content replayed as job ss_17_20", raw_of(ss45), ("ss", 17, 20), ref="L445")
    case("C3", "coupling", "tri_1_8 content replayed as job tri_3_20", raw_of(tri), ("tri", 3, 20), ref="L445")
    case("C4", "coupling", "control dimer coupling Jp=2", mutate(ctl, ["couplings", "Jp"], [2, 1]), ctl, ref="L445")

    # --- site indices / matchings
    case("I1", "index", "term index 14 (out of range)", mutate(ctl, ["patches", 0, "terms", 0, 1], [[5, 14]]), ctl, ref="L206")
    case("I2", "index", "term index -1", mutate(ctl, ["patches", 0, "terms", 0, 1], [[-1, 5]]), ctl, ref="L206")
    case("I3", "index", "repeated site [[5,5]]", mutate(ctl, ["patches", 0, "terms", 0, 1], [[5, 5]]), ctl, ref="L206")
    case("I4", "index", "overlapping double swap [[4,5],[5,8]]", mutate(ctl, ["patches", 0, "terms", 0, 1], [[4, 5], [5, 8]]), ctl, ref="L206")
    case("I5", "index", "three-pair matching", mutate(ctl, ["patches", 0, "terms", 0, 1], [[0, 1], [2, 3], [5, 8]]), ctl, ref="L203")
    case("I6", "index", "empty matching", mutate(ctl, ["patches", 0, "terms", 0, 1], []), ctl, ref="L203")
    case("I7", "index", "zero coefficient", mutate(ctl, ["patches", 0, "terms", 0, 0], 0), ctl, ref="L202")
    case("I8", "index", "pair given as [5,8,9]", mutate(ctl, ["patches", 0, "terms", 0, 1], [[5, 8, 9]]), ctl, ref="L204")
    case("I9", "index", "site coordinate moved off support", mutate(ctl, ["patches", 0, "sites", 0], [9, 9]), ctl, ref="L182")
    obj = json.loads(raw_of(ctl))
    obj["patches"][0]["sites"][0], obj["patches"][0]["sites"][1] = obj["patches"][0]["sites"][1], obj["patches"][0]["sites"][0]
    case("I10", "index", "two patch sites swapped (relabelling)", dumps(obj), ctl, ref="L182")
    case("I11", "index", "duplicate site in patch list", mutate(ctl, ["patches", 0, "sites", 1], [0, 0]), ctl, ref="L182")

    # --- symmetry images / representatives
    case("G1", "symmetry", "unsorted representative [[8,5]]", mutate(ctl, ["patches", 0, "terms", 0, 1], [[8, 5]]), ctl, ref="L208")
    case("G2", "symmetry", "non-minimal image (4,8) instead of (4,5)", mutate(ctl, ["patches", 0, "terms", 1, 1], [[4, 8]]), ctl, ref="L208")
    obj = json.loads(raw_of(ctl))
    obj["patches"][0]["terms"].append([1250000, [[4, 8]]])
    case("G3", "symmetry", "same orbit listed twice via an image", dumps(obj), ctl, ref="L208")
    obj = json.loads(raw_of(ctl))
    del obj["patches"][0]["permutations"][2]
    case("G4", "symmetry", "one permutation (symmetry image) missing", dumps(obj), ctl, ref="L184-185")
    obj = json.loads(raw_of(ctl))
    pm = obj["patches"][0]["permutations"]
    pm[1], pm[2] = pm[2], pm[1]
    case("G5", "symmetry", "permutations reordered", dumps(obj), ctl, ref="L185", ind_expect="accept")
    obj = json.loads(raw_of(ctl))
    obj["patches"][0]["permutations"][1] = list(range(14))
    case("G6", "symmetry", "non-group permutation set (identity twice)", dumps(obj), ctl, ref="L185-189")

    # --- floors, identity, enclosure
    case("E1", "enclosure", "identity off by one", mutate(ctl, ["identity"], -3749999), ctl, ref="L452")
    case("E2", "enclosure", "floor +1 without e_lb update", mutate(ctl, ["patches", 0, "floor"], 1), ctl, ref="L452")
    obj = json.loads(raw_of(ctl))
    obj["patches"][0]["floor"] = 1
    obj["identity"] = -3750001
    case("E3", "enclosure", "floor +1 and identity -1 (e_lb kept)", dumps(obj), ctl, ref="L230")
    case("E4", "enclosure", "control e_lb=-3/8-1e-7 with matching identity",
         dumps(dict(base_ctl, identity=-3750001, e_lb=[-3750001, 10000000])), ctl, ref="L230/L453")
    obj = json.loads(raw_of(tri))
    obj["e_ub"] = [-3, 5]
    case("E5", "enclosure", "tri_1_8 e_ub below e_lb", dumps(obj), tri, ref="L453")

    # --- PSD soundness on real operators
    obj = copy.deepcopy(base_ctl)
    obj["patches"][0]["terms"] = [[1, [[0, 1]]], [2500000, [[5, 8]]], [1249999, [[4, 5]]]]
    recommit(obj, "ss")
    case("P1", "psd", "control: move 4x1 weight from triangle edges to isolated edge orbit (identity intact, indefinite)",
         dumps(obj), ctl, ref="L329-341")
    obj = copy.deepcopy(base_ctl)
    obj["patches"][0]["terms"] = [[2500000, [[5, 8]]], [1250000, [[4, 5]]], [1, [[0, 1], [2, 3]]], [-1, [[0, 2], [1, 3]]]]
    recommit(obj, "ss")
    case("P2", "psd", "control: +/-1 double-swap pair from two different plane orbits (identity broken), digests recomputed",
         dumps(obj), ctl, ref="L220-230")
    obj = json.loads(raw_of(tri))
    terms = obj["patches"][0]["terms"]
    # two representatives of the same first-shell plane orbit: shift a large weight between them
    sites = [tuple(s) for s in obj["patches"][0]["sites"]]
    reps = [k for k, t in enumerate(terms) if len(t[1]) == 1 and
            r.family("tri", sites[t[1][0][0]], sites[t[1][0][1]]) == 0]
    sizes = {}
    for k in reps:
        a, b = terms[k][1][0]
        imgs = {tuple(sorted((p[a], p[b]))) for p in obj["patches"][0]["permutations"]}
        sizes[k] = len(imgs)
    k1, k2 = None, None
    for i in reps:
        for j in reps:
            if i < j and sizes[i] == sizes[j]:
                k1, k2 = i, j
                break
        if k1 is not None:
            break
    terms[k1][0] += 4000000
    terms[k2][0] -= 4000000
    if terms[k2][0] == 0 or terms[k1][0] == 0:
        raise SystemExit("weight shift produced a zero coefficient")
    recommit(obj, "tri")
    case("P4", "psd", "tri_1_8: +/-4e6 weight shift between two NN representatives (identity intact), digests recomputed",
         dumps(obj), tri, ref="L295-326")
    obj = json.loads(raw_of(tri))
    obj["patches"][0]["floor"] += 500000
    obj["e_lb"] = lower_from(obj)
    recommit(obj, "tri")
    case("P5", "psd", "tri_1_8: floor +500000, e_lb and digests recomputed (indefinite)", dumps(obj), tri, ref="L295-326")
    obj = json.loads(raw_of(tri))
    obj["patches"][0]["blocks"][0]["sha256"] = "0" * 64
    case("P6", "psd", "block digest corrupted", dumps(obj), tri, ref="L463", ind_expect="accept")
    obj = json.loads(raw_of(tri))
    del obj["patches"][0]["blocks"][-1]
    case("P7", "psd", "one block record missing", dumps(obj), tri, ref="L462 strict zip")
    obj = json.loads(raw_of(tri))
    obj["patches"][0]["blocks"][0]["size"] += 1
    case("P8", "psd", "block size wrong", dumps(obj), tri, ref="L463")

    n = 1 << 200
    for cid, M, exp in (("M1", [[n, n], [n, n - 1]], "reject"),
                        ("M2", [[1, 0, 0], [0, n, n + 1], [0, n + 1, n + 2]], "reject"),
                        ("M3", [[2, -1, 0], [-1, 2, -1], [0, -1, 2]], "accept"),
                        ("M4", [[1, 1], [1, 1]], "reject"),
                        ("M5", [[0, 0], [0, 1]], "reject"),
                        ("M6", [[10 ** 30, 10 ** 30 - 1], [10 ** 30 - 1, 10 ** 30]], "accept"),
                        ("M7", [[1, 2], [3, 4]], "reject"),
                        ("M8", [[1]], "accept"),
                        ("M9", [[-1]], "reject")):
        direct(cid, "matrix", "cholesky %s" % ("2x2/3x3 test" if len(M) > 1 else str(M)), v.cholesky, (M,), exp, "L303-326")
    for cid, M, exp in (("L1", [[1, 1], [1, 1]], "accept"),
                        ("L2", [[0, 0], [0, 1]], "accept"),
                        ("L3", [[0, 1], [1, 0]], "reject"),
                        ("L4", [[0, 0, 1], [0, 0, 0], [1, 0, 5]], "reject"),
                        ("L5", [[1, 1, 1], [1, 1, 1], [1, 1, 1 - 1]], "reject"),
                        ("L6", [[4, 2, 2], [2, 1, 1], [2, 1, 1]], "accept"),
                        ("L7", [[n, n], [n, n - 1]], "reject"),
                        ("L8", [[True]], "reject")):
        direct(cid, "matrix", "semidefinite_ldl", v.semidefinite_ldl, (M,), exp, "L329-341")

    # --- tiles / upper bounds
    ss_t = json.loads(raw_of(("ss", 27, 40)))
    obj = copy.deepcopy(ss_t)
    obj["tile"]["sites"][1] = [2, 2]
    case("U1", "tile", "tile sites not a transversal (two sites same residue)", dumps(obj), ("ss", 27, 40), ref="L391")
    obj = copy.deepcopy(ss_t)
    obj["tile"]["lx"], obj["tile"]["ly"] = 1, 4
    obj["tile"]["sites"] = [[0, 0], [0, 1], [0, 2], [0, 3]]
    case("U2", "tile", "SS tile with odd period lx=1", dumps(obj), ("ss", 27, 40), ref="L389")
    obj = copy.deepcopy(ss_t)
    obj["tile"]["sites"] = [[x + 1, y] for x, y in obj["tile"]["sites"]]
    case("U3", "tile", "SS singlet tile shifted by (1,0) (sublattice change), e_ub kept", dumps(obj), ("ss", 27, 40), ref="L455")
    Ushift = r.tile_energy("ss", [Fraction(27, 40), Fraction(1)], obj["tile"])[0]
    obj["e_ub"] = [Ushift.numerator, Ushift.denominator]
    case("U4", "tile", "same shifted tile with its true energy %s as e_ub" % Ushift, dumps(obj), ("ss", 27, 40),
         expect="accept", ref="L383-418")
    t45 = json.loads(raw_of(ss45))
    wrong = wrapped_tile_energy("ss", [Fraction(4, 5), Fraction(1)], t45["tile"])
    obj = copy.deepcopy(t45)
    obj["e_ub"] = [wrong.numerator, wrong.denominator]
    case("U5", "tile", "ss_4_5 e_ub replaced by wrapped (wrong inter-tile bond) energy %s" % wrong, dumps(obj), ss45, ref="L404-409")
    t18 = json.loads(raw_of(tri))
    wrong = wrapped_tile_energy("tri", [Fraction(1), Fraction(1, 8)], t18["tile"])
    obj = copy.deepcopy(t18)
    obj["e_ub"] = [wrong.numerator, wrong.denominator]
    case("U6", "tile", "tri_1_8 e_ub replaced by wrapped (wrong inter-tile bond) energy", dumps(obj), tri, ref="L404-409")
    obj = copy.deepcopy(ss_t)
    obj["tile"]["amplitudes"] = [0, 0, 0]
    case("U7", "tile", "zero amplitude vector", dumps(obj), ("ss", 27, 40), ref="L399")
    obj = copy.deepcopy(ss_t)
    obj["tile"]["amplitudes"] = [0, 1]
    case("U8", "tile", "amplitude list too short", dumps(obj), ("ss", 27, 40), ref="L394")
    obj = copy.deepcopy(ss_t)
    obj["tile"]["amplitudes"] = [0, 2, -2]
    case("U9", "tile", "rescaled amplitudes (same ray) -> same e_ub", dumps(obj), ("ss", 27, 40), expect="accept", ref="L396-418")
    obj = copy.deepcopy(t18)
    obj["tile"]["lx"], obj["tile"]["ly"] = 2, 8
    case("U10", "tile", "tri tile periods changed to 2x8 (not transversal)", dumps(obj), tri, ref="L391")
    obj = copy.deepcopy(t18)
    obj["tile"]["amplitudes"][0] += 1
    case("U11", "tile", "one amplitude perturbed, e_ub kept", dumps(obj), tri, ref="L455")

    # --- torus imbalance (optional replay) and roster
    d = v.loads(raw_of(tri))
    ps = [v.parse_patch("tri", 0, d["patches"][0])]
    cpl = tuple(v.fraction(q) for q in d["couplings"].values())
    t = next(iter(ps[0][2]))
    ps[0][2][t] += 1
    direct("R1", "torus", "torus replay with one expanded term +1", v.torus, ("tri", ps, d["denominator"], d["identity"], cpl, 6), "reject", "L234-282")

    # report
    print("| id | category | case | expected | candidate | candidate message | independent recheck | status | candidate lines |")
    print("|---|---|---|---|---|---|---|---|---|")
    for row in RESULTS:
        print("| %s |" % " | ".join(str(c).replace("|", "/") for c in row))
    bad = [row for row in RESULTS if row[7] != "as expected"]
    crashes = [row[0] for row in RESULTS if row[4].startswith("crash")]
    print("")
    print("TOTAL %d cases, %d as expected, %d unexpected; non-ValueError fail-closed cases: %s"
          % (len(RESULTS), len(RESULTS) - len(bad), len(bad), ", ".join(crashes) if crashes else "none"))
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
