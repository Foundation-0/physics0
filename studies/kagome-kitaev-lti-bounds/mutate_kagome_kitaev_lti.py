#!/usr/bin/env python3
"""Adversarial tests of the exact replay. Python >= 3.10."""
from collections import Counter
from copy import copy, deepcopy
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

spec = spec_from_file_location("proof", Path(__file__).with_name("verify_kagome_kitaev_lti.py"))
v = module_from_spec(spec)
spec.loader.exec_module(v)
killed = Counter()
survived = []


def reject(label, function, *args, reason=None):
    try:
        function(*args)
    except ValueError as error:
        if reason is not None:
            v.require(str(error) == reason, "unexpected rejection "+str(error))
        killed[label] += 1
    else:
        survived.append(label)


def replace(data, path, value, remove=False):
    out = copy(data)
    node = out
    for key in path[:-1]:
        node[key] = copy(node[key])
        node = node[key]
    if remove:
        del node[path[-1]]
    else:
        node[path[-1]] = value
    return out


def exercise(job):
    text = v.ROOT.joinpath(v.filename(job)).read_text(encoding="utf8")
    original = v.loads(text)
    kg = job[0] == v.KG
    first, last = ("J1", "J2") if kg else ("J", "K")
    p = ["patches", 0]
    t = p+["terms", 0]
    b = p+["blocks", 0]
    tile = ["tile"]
    patch = original["patches"][0]

    def check(label, path, value, remove=False):
        reject(label, v.verify, replace(original, path, value, remove), job)

    for key in ("model", "scale", "lower", "upper", "exchange", "constant", "patches", "tile"):
        check("missing root field", [key], None, True)
    check("switched model", ["model"], v.KH if kg else v.KG)
    for path in ([], ["exchange"], p, b, tile):
        check("unknown field", path+["alien"], True)
    for key in (first, last):
        check("missing exchange", ["exchange", key], None, True)
        check("wrong coupling", ["exchange", key], [23, 19])
        for loc in (0, 1):
            check("boolean coupling", ["exchange", key, loc], True)
    for key in ("lower", "upper"):
        for value in ([1, 0], [1, -1], [1, False], [True, 1], [-2, 4], [1], "1"):
            check("malformed fraction", [key], value)
        check("changed endpoint", [key], [0, 1])
    for x in (True, 0, -1, v.D+1):
        check("scale", ["scale"], x)
    for x in (False, original["constant"]+1):
        check("constant", ["constant"], x)
    check("patch count", ["patches"], [])
    check("patch label", p+["name"], "ring")
    check("patch geometry", p+["sites", 0, 0], True)
    check("patch geometry", p+["sites", 1], patch["sites"][0])
    for x in (False, patch["floor"]+1):
        check("patch floor", p+["floor"], x)
    for x in (0, True, [], None):
        check("bad coefficient", t+[0], x)
    for loc in (0, 1):
        for x in (-1, 999, True):
            check("indices or axes", t+[1, 0, loc], x)
    for word in ([], [[0, 0]], [[0, 1], [0, 1]], [[1, 2], [2, 0]],
                 [[0, 1], [2, 3], [4, 5]]):
        check("invalid operator", t+[1], word)
    check("duplicated orbit", p+["terms"], patch["terms"][:1]*2)
    for x in (0, True, -1):
        check("block size", b+["order"], x)
    check("block count", p+["blocks"], [])
    check("block hash type", b+["sha256"], 1)
    check("block hash length", b+["sha256"], "abc")
    for i in (0, 1):
        for x in (True, 0, -1):
            check("tile period", tile+["period", i], x)
    check("tile period", tile+["period"], [-x for x in original["tile"]["period"]])
    check("tile collision", tile+["sites", 1], original["tile"]["sites"][0])
    check("tile vacancy", tile+["sites", 0], [0, 0])
    check("tile coordinate", tile+["sites", 0, 0], False)
    for x in (False, -1, 2):
        check("parity", tile+["parity"], x)
    check("boolean amplitude", tile+["amplitudes", 0], True)
    check("tile amplitude count", tile+["amplitudes"], [])
    check("vanishing ray", tile+["amplitudes"], [0]*len(original["tile"]["amplitudes"]))
    for marker in ("scale", "floor", first, "name", "parity", "sha256"):
        key = '"'+marker+'":'
        v.require(key in text, "missing marker")
        reject("duplicate key", v.loads, text.replace(key, key+"0,"+key, 1), reason="duplicate JSON key")
    for x in ("0.0", "-0.125", "1e3", "NaN", "-Infinity", "Infinity"):
        reject("real or nonfinite", v.loads, '{"x":'+x+'}', reason="noninteger JSON token")
    if job in (v.JOBS[1], v.JOBS[9], v.JOBS[11], v.JOBS[-1]):
        check("false commitment", b+["sha256"], "0"*64)
        check("false commitment", b+["order"], 7)
        a = original["tile"]["amplitudes"]
        i = min(range(len(a)), key=lambda i: abs(a[i]))
        check("perturbed state", tile+["amplitudes", i], a[i]+10000000)
        parts = [v.parse(job[0], name, obj) for name, obj in
                 zip(v.names(job), original["patches"], strict=True)]
        for h, (name, table, floor) in enumerate(parts):
            for length in sorted({len(word) for word in table}):
                word = next(w for w in table if len(w) == length)
                table[word] += 1
                reject("plane imbalance", v.plane, job, parts, original["constant"],
                       reason="infinite plane identity")
                for side in (6, 8):
                    reject("torus imbalance", v.periodic, job, parts, original["constant"], side,
                           reason="torus coefficient")
                table[word] -= 1
        check("noncancelling term", t+[0], patch["terms"][0][0]+1000001)


def coordinated(job):
    data = deepcopy(v.read(job))
    p = data["patches"][0]
    delta = 100000
    p["floor"] += delta
    lower = v.frac(data["lower"]) + v.Q(delta, v.D)
    v.require(lower < v.frac(data["upper"]), "choose a smaller forgery")
    data["lower"] = [lower.numerator, lower.denominator]
    part = v.parse(job[0], p["name"], p)
    p["blocks"] = [v.record(m) for m in v.blocks(job[0], *part)]
    reject("raised floor with fresh hashes", v.verify, data, job, reason="negative Bareiss pivot")


def main():
    v.roster()
    for job in v.JOBS:
        exercise(job)
    for job in (v.JOBS[1], v.JOBS[9]):
        coordinated(job)
    raw = v.read(v.JOBS[13])["patches"][0]
    for degree in (2, 4):
        bad = deepcopy(raw)
        term = next(t for t in bad["terms"] if len(t[1]) == degree)
        term[0] += 1
        reject("broken rotational invariance", v.parse, v.KH, "halo", bad,
               reason="anisotropic "+("exchange" if degree == 2 else "contraction"))
    reject("deep nesting", v.loads, "["*100000+"1"+"]"*100000, reason="JSON nesting too deep")
    for a, b in (("[", "]"), ('{"x":', "}")):
        reject("deep nesting", v.loads, a*20000+"1"+b*20000, reason="JSON nesting too deep")
    reject("escaped duplicate", v.loads, r'{"A":1,"\u0041":0}', reason="duplicate JSON key")
    for n in (30, 63, 64, 96, 128, 256, 1024, 4096):
        k = 1 << n
        for mat in ([[k, k+1], [k+1, k]], [[1, k], [k, k*k-1]], [[0, k], [k, 1]],
                    [[-k]], [[1, k, k], [k, k*k, k*k-1], [k, k*k-1, k*k]]):
            reject("indefinite", v.bareiss, mat)
        v.require(v.bareiss([[k, k, 0], [k, k, 0], [0, 0, k]]) == 2, "singular rank")
        v.require(v.bareiss([[1, k], [k, k*k+1]]) == 2, "positive control")
    for mat in ([], [[True]], [[1, 0], [1, 2]], [[2, 3]], [[v.Q(1)]]):
        reject("matrix format", v.bareiss, mat)
    for key in sorted(killed):
        print(f"{killed[key]:4d} rejected  {key}")
    print(f"{sum(killed.values())} killed, {len(survived)} survivors")
    v.require(not survived, "survived "+repr(survived))
    v.require(sum(killed.values()) >= 1500, "test inventory")
    print("PASS 100% kill rate")


if __name__ == "__main__":
    main()
