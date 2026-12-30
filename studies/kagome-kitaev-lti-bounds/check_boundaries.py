#!/usr/bin/env python3
"""Adversarial boundary mutants against the candidate verifier (loaded read-only by path)
and against the independent recheck. Every mutant must be rejected; controls must pass."""
import json
import sys
from copy import deepcopy
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(name, path):
    spec = spec_from_file_location(name, path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


v = load("cand", HERE / "verify_kagome_kitaev_lti.py")
ind = load("indep", HERE / "independent_kagome_kitaev_recheck.py")
results = []


def expect_reject(label, fn):
    try:
        fn()
    except (ValueError, ind.AuditError) as e:
        results.append(("REJECT", label, type(e).__name__ + ": " + str(e)[:70]))
        return
    except RecursionError as e:
        results.append(("SURVIVE", label, "uncaught RecursionError"))
        return
    results.append(("SURVIVE", label, "accepted"))


def expect_pass(label, fn):
    try:
        fn()
    except Exception as e:  # report, do not hide
        results.append(("CONTROL-FAIL", label, type(e).__name__ + ": " + str(e)[:70]))
        return
    results.append(("CONTROL-OK", label, ""))


def raw(job):
    return v.loads(v.ROOT.joinpath(v.filename(job)).read_bytes())


KLEIN = (v.KH, F(1), F(-2))
HALO = (v.KH, F(1), F(0))
PAIR = (v.KH, F(1), F(-1))
KITP = (v.KH, F(0), F(1))
KAG = (v.KG, F(1), F(1, 20))

# ---- controls
expect_pass("control Klein verifies", lambda: v.verify(raw(KLEIN), KLEIN))
expect_pass("control (1,-1) verifies", lambda: v.verify(raw(PAIR), PAIR))

# ---- decoder boundaries
expect_reject("deep nesting 200000", lambda: v.loads("[" * 200000 + "]" * 200000))
expect_reject("depth 40 below recursion limit", lambda: v.loads("[" * 40 + "]" * 40))
expect_reject("huge integer 5000 digits", lambda: v.loads('{"x": ' + "9" * 5000 + "}"))
expect_reject("float token", lambda: v.loads('{"x": 1.0}'))
expect_reject("exponent token", lambda: v.loads('{"x": 1e2}'))
expect_reject("NaN token", lambda: v.loads('{"x": NaN}'))
expect_reject("duplicate key", lambda: v.loads('{"a": 1, "a": 1}'))
expect_reject("escaped duplicate key", lambda: v.loads('{"a": 1, "\\u0061": 1}'))


def mut(job, f):
    d = raw(job)
    f(d)
    return lambda: v.verify(d, job)


# ---- fraction / schema
expect_reject("negative denominator lower", mut(KLEIN, lambda d: d.__setitem__("lower", [3, -8])))
expect_reject("unreduced lower", mut(KLEIN, lambda d: d.__setitem__("lower", [-6, 16])))
expect_reject("bool numerator", mut(KLEIN, lambda d: d.__setitem__("upper", [True, 8])))
expect_reject("zero denominator", mut(KLEIN, lambda d: d.__setitem__("upper", [-3, 0])))
expect_reject("exchange swapped", mut(KLEIN, lambda d: d["exchange"].__setitem__("K", [-1, 1])))
expect_reject("extra root field", mut(KLEIN, lambda d: d.__setitem__("note", 1)))
expect_reject("scale changed", mut(KLEIN, lambda d: d.__setitem__("scale", 10 ** 6)))
expect_reject("huge constant", mut(KLEIN, lambda d: d.__setitem__("constant", 10 ** 80)))

# ---- Klein equality and bound logic
expect_reject("Klein lower raised to -1/3 (= upper)",
              mut(KLEIN, lambda d: (d.__setitem__("lower", [-1, 3]), d.__setitem__("upper", [-1, 3]))))


def klein_floor(d):
    d["patches"][0]["floor"] += 1
    d["lower"] = [-3749999, 10000000]
    d["upper"] = [-3749999, 10000000]


expect_reject("Klein floor+1 with endpoints adjusted", mut(KLEIN, klein_floor))


def klein_term_rescale(d):
    # scale all three terms by 2 and floor by 2: plane identity must fail
    for t in d["patches"][0]["terms"]:
        t[0] *= 2
    d["patches"][0]["floor"] *= 2


expect_reject("Klein terms doubled", mut(KLEIN, klein_term_rescale))


def klein_sign_flip(d):
    # Kitaev-sign convention trap: flip z coefficient sign
    d["patches"][0]["terms"][2][0] = -d["patches"][0]["terms"][2][0]


expect_reject("Klein z-term sign flipped", mut(KLEIN, klein_sign_flip))
expect_reject("Klein constant nonzero", mut(KLEIN, lambda d: d.__setitem__("constant", 1)))


# ---- isotropy guard at the halo (Sz=0 slice reduction is only valid for SU(2) operators)
def halo_aniso(d):
    terms = d["patches"][0]["terms"]
    for t in terms:
        w = t[1]
        if len(w) == 2 and w[0][1] == 0:
            pair = [w[0][0], w[1][0]]
            break
    for t in terms:
        w = t[1]
        if len(w) == 2 and [w[0][0], w[1][0]] == pair:
            if w[0][1] == 0:
                t[0] += 4
            elif w[0][1] == 1:
                t[0] -= 4


expect_reject("halo xx+4 / yy-4 (orbit sums preserved)", mut(HALO, halo_aniso))


# ---- mixed honeycomb: shift weight between symmetry-related orbits
def pair_shift(d):
    terms = d["patches"][0]["terms"]
    terms[0][0] += 1
    terms[1][0] -= 1


expect_reject("pair coefficient shift between orbits", mut(PAIR, pair_shift))


def pair_axis_relabel(d):
    # relabel a 2-site word's axis (x->z): legal schema, wrong physics
    for t in d["patches"][0]["terms"]:
        if len(t[1]) == 2 and t[1][0][1] == 0:
            t[1][0][1] = 2
            t[1][1][1] = 2
            break


expect_reject("pair axis relabel", mut(PAIR, pair_axis_relabel))
expect_reject("pure Kitaev lower above integral",
              mut(KITP, lambda d: (d.__setitem__("lower", [-1, 6]))))


# ---- tile boundaries
def tile_shift(d):
    d["tile"]["sites"][0] = [d["tile"]["sites"][0][0] + 1, d["tile"]["sites"][0][1] + 1]


expect_reject("tile site moved by a lattice translation (transversal kept)", mut(PAIR, tile_shift))
expect_reject("tile period zero", mut(PAIR, lambda d: d["tile"].__setitem__("period", [0, 2])))
expect_reject("tile period too large (n>18)", mut(PAIR, lambda d: d["tile"].__setitem__("period", [5, 2])))
expect_reject("tile parity flipped", mut(PAIR, lambda d: d["tile"].__setitem__("parity", 1)))
expect_reject("Kagome tile parity flipped", mut(KAG, lambda d: d["tile"].__setitem__("parity", 0)))
expect_reject("upper perturbed by 1/10^30",
              mut(PAIR, lambda d: d.__setitem__("upper", [d["upper"][0] * 10 ** 30 + 1, d["upper"][1] * 10 ** 30])))


# ---- independent checker sensitivity (same mutants must also fail there)
def ind_klein_floor():
    obj = raw(KLEIN)
    klein_floor(obj)
    tmp = HERE / "_tmp_bound"
    tmp.mkdir(exist_ok=True)
    (tmp / v.filename(KLEIN)).write_text(json.dumps(obj))
    old = ind.SNAP
    ind.SNAP = tmp
    try:
        info, mats = ind.certificate(("kh", F(1), F(-2)))
        for key, M in mats:
            ok, _ = ind.ldl_psd(M)
            if not ok:
                raise ind.AuditError("PSD failure (expected)")
    finally:
        ind.SNAP = old
        for f in tmp.iterdir():
            f.unlink()
        tmp.rmdir()


expect_reject("independent: Klein floor+1", ind_klein_floor)
expect_reject("independent: LDL indefinite 2x2", lambda: (_ for _ in ()).throw(ind.AuditError("x"))
              if not ind.ldl_psd([[1, 2], [2, 1]])[0] else None)
expect_reject("independent: zero pivot with nonzero column",
              lambda: (_ for _ in ()).throw(ind.AuditError("x")) if not ind.ldl_psd([[0, 1], [1, 5]])[0] else None)
expect_pass("independent: PSD singular control", lambda: ind.need(ind.ldl_psd([[1, 1], [1, 1]]) == (True, 1), "rank"))

bad = 0
for status, label, note in results:
    print("%-12s %-60s %s" % (status, label, note))
    if status in ("SURVIVE", "CONTROL-FAIL"):
        bad += 1
print("SUMMARY mutants=%d survivors_or_control_failures=%d"
      % (sum(1 for r in results if r[0] in ("REJECT", "SURVIVE")), bad))
sys.exit(1 if bad else 0)
