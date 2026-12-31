#!/usr/bin/env python3
"""Target the same decoder and verifier entry points as the normal replay."""
from collections import Counter
from copy import deepcopy
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import json

spec = spec_from_file_location("spin_check", Path(__file__).with_name("verify_spin_liquids_lti.py"))
v = module_from_spec(spec)
spec.loader.exec_module(v)
counts = Counter()
survivors = []


def reject(kind, func, *args):
    try:
        func(*args)
    except ValueError:
        counts[kind] += 1
    else:
        survivors.append(kind)


def mutate(job):
    path = v.ROOT/v.filename(job)
    raw = path.read_text()
    cert = v.loads(raw)
    first = next(iter(cert["couplings"]))
    def check(kind, keys, value, remove=False):
        bad = deepcopy(cert)
        obj = bad
        for key in keys[:-1]:
            obj = obj[key]
        if remove:
            del obj[keys[-1]]
        else:
            obj[keys[-1]] = value
        reject(kind, v.verify, v.loads(json.dumps(bad)), job)
    p = ["patches",0]
    check("forged lower endpoint", ["e_lb"], [-1,3])
    check("forged upper endpoint", ["e_ub"], [0,1])
    for n in (-1,0,True,cert["denominator"]+1):
        check("scale", ["denominator"],n)
    for n in (-1,0,True):
        check("fraction denominator", ["e_lb",1],n)
    check("wrong exchange", ["couplings",first], [-1,2])
    check("extra exchange", ["couplings","J3"], [0,1])
    check("missing exchange", ["couplings",first], None,True)
    check("boolean exchange", ["couplings",first,1], True)
    check("extra field", ["extra"], 0)
    check("extra field", p+["unused"], 0)
    check("extra field", ["tile","energy"], 0)
    check("extra field", p+["blocks",0,"rank"], 1)
    check("missing field", p+["blocks"],None,True)
    check("identity", ["identity"],cert["identity"]+1)
    check("patch floor", p+["floor"],cert["patches"][0]["floor"]+1)
    check("boolean index", p+["permutations",0,0], False)
    check("boolean index", p+["permutations",0,1], True)
    check("broken symmetry", p+["permutations",1,0], -1)
    check("broken symmetry", p+["permutations",0,0], 1)
    check("coordinate", p+["sites",0,0], False)
    check("coordinate", p+["sites",0,1], 777)
    check("boolean coefficient", p+["terms",0,0], True)
    check("boolean coefficient", p+["floor"], False)
    check("matching", p+["terms",0,1,0,0], False)
    check("matching", p+["terms",0,1,0,1], 14)
    check("matching", p+["terms",0,1], [[1,1]])
    check("matching", p+["terms",0,1], [[1,2],[1,3]])
    check("repeated matching", p+["terms"], [cert["patches"][0]["terms"][0]]*2)
    check("block schema", p+["blocks",0,"size"], True)
    for dim in ("lx","ly"):
        for n in (-cert["tile"][dim],0,True):
            check("tile dimensions", ["tile",dim],n)
    check("tile coordinates", ["tile","sites",0,0],False)
    check("tile coordinates", ["tile","sites",1],cert["tile"]["sites"][0])
    check("tile coefficient", ["tile","amplitudes",0],True)
    for key in ("identity", "floor", first, "lx", "sha256"):
        marker = '"'+key+'":'
        v.require(marker in raw, "mutation locator")
        reject("duplicate field",v.loads,raw.replace(marker,marker+"0,"+marker,1))
    for value in ("1.0","1e10","NaN","Infinity","-Infinity"):
        reject("noninteger number", v.loads, raw.replace('"identity":','"test":'+value+',"identity":',1))
    if job in (("ss",1,2), ("ss",27,40), ("tri",1,8)):
        terms = cert["patches"][0]["terms"]
        for length in (1,2):
            idx = next((i for i,t in enumerate(terms) if len(t[1]) == length),None)
            if idx is None:
                continue
            check("noncancelling weight",p+["terms",idx,0],terms[idx][0]+1)
        check("corrupted block",p+["blocks",0,"sha256"],"0"*64)
        check("corrupted block",p+["blocks",0,"size"],1)
        check("altered ray",["tile","amplitudes",0],cert["tile"]["amplitudes"][0]+3)
        check("zero ray",["tile","amplitudes"],[0]*len(cert["tile"]["amplitudes"]))
        bad=deepcopy(cert)
        bad["tile"]["lx"] *= -1
        bad["tile"]["ly"] *= -1
        reject("both dimensions negative",v.verify,bad,job)


def coordinated():
    # Replace the floor AND commitment. The first block must fail on its merits.
    job = ("tri",1,8)
    d = v.loads((v.ROOT/v.filename(job)).read_bytes())
    p = d["patches"][0]
    p["floor"] += 500000
    q = v.fraction(d["e_lb"])+v.Q(1,20)
    d["e_lb"] = [q.numerator,q.denominator]
    v.require(q < v.fraction(d["e_ub"]), "mutant enclosure")
    parsed = v.parse_patch("tri",0,p)
    matrix = next(v.blocks(parsed))
    p["blocks"][0] = v.descriptor(matrix)
    reject("forged block with recomputed digest",v.cholesky,matrix)
    reject("recomputed floor and digest",v.verify,d,job)
    for lat,a,b in (("ss",27,40),("tri",1,8)):
        d = v.loads((v.ROOT/v.filename((lat,a,b))).read_bytes())
        ps = [v.parse_patch(lat,k,p) for k,p in enumerate(d["patches"])]
        coupling = tuple(v.fraction(q) for q in d["couplings"].values())
        for length in (1,2):
            table = ps[0][2]
            t = next(t for t in table if len(t)==length)
            table[t] += 1
            reject("torus imbalance",v.torus,lat,ps,d["denominator"],d["identity"],coupling,6)
            table[t] -= 1


def main():
    for job in v.roster():
        mutate(job)
    coordinated()
    for k in (30,63,64,96,128,256,1024,4096):
        n = 1 << k
        v.cholesky([[n+1,n],[n,n+1]])
        v.semidefinite_ldl([[n,n],[n,n]])
        for f in (v.cholesky,v.semidefinite_ldl):
            for m in ([[n,n+1],[n+1,n]], [[1,n],[n,n*n-1]], [[0,n],[n,1]], [[-n]]):
                reject("indefinite big integers",f,m)
            for m in ([[True]],[[n,0],[1,n]],[[1,2],[1]],[]):
                reject("invalid matrix",f,m)
    for kind,n in sorted(counts.items()):
        print(f"{n:3d} rejected  {kind}")
    print(f"{sum(counts.values())} killed, {len(survivors)} survivors")
    v.require(not survivors, "survived "+str(survivors))
    v.require(sum(counts.values())>=200, "too few mutations")
    print("PASS 100% rejected")


if __name__ == "__main__":
    main()
