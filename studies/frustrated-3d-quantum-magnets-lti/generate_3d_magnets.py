#!/usr/bin/env python3
"""Optional CPU search and exact witness builder. Only the search needs SciPy."""
import os
import runpy
from pathlib import Path
from fractions import Fraction as F
from collections import Counter, defaultdict
import itertools as it
import sys
import json
import math

root = Path(__file__).resolve().parent
v = type("Verifier",(),runpy.run_path(str(root/"verify_3d_magnets.py")))
Z = v.ZERO
unit = ((1,0,0),(0,1,0),(0,0,1))
nei = tuple(u for u in it.product((-1,0,1),repeat=3) if v.length2(u)==2)


def nb(lat,x):
    return sorted(y for d in nei if v.mod(y:=v.add(x,d),v.SIDE[lat]) in v.crystal(lat))


def groups(lat,x):
    ns = nb(lat,x)
    while ns:
        group = [y for y in ns if y==ns[0] or v.length2(v.sub(y,ns[0]))==2]
        yield group
        ns = [y for y in ns if y not in group]


def cycle(lat,n):
    def search(w):
        if len(w)==n:
            return w if Z in nb(lat,w[-1]) else None
        for y in nb(lat,w[-1]):
            if y in w or any(y in nb(lat,x) for x in (w[1:-1] if len(w)==n-1 else w[:-1])):
                continue
            ans = search(w+[y])
            if ans:
                return ans
    return search([Z])


def sites(lat,name):
    if lat=="pyro":
        if name=="tet":
            return list(v.TET)
        if name=="hour":
            return list(v.TET)+[v.sub(Z,x) for x in v.TET[1:]]
        if name=="tree":
            base = list(v.TET)
            return base+[y for x in base[:2] for y in nb(lat,x) if y not in base]
        if name.startswith("hex"):
            w = cycle(lat,6)
            return w+[y for i in map(int,name[3:]) for y in nb(lat,w[i]) if y in nb(lat,w[i-1])]
    if lat=="hyper":
        if name=="tri":
            return [Z]+next(groups(lat,Z))
        if name in ("wind","branch"):
            base = [Z]+(nb(lat,Z) if name=="branch" else next(groups(lat,Z)))
            return base+[y for x in base for y in nb(lat,x) if y not in base]
        if name.startswith("loop"):
            w = cycle(lat,10)
            return w+[y for i in map(int,name[4:]) for y in nb(lat,w[i]) if y in nb(lat,w[i-1])]
    if lat=="sc":
        if name in ("star","twins"):
            base = [Z,unit[0]] if name=="twins" else [Z]
            return sorted({f(x,d) for f in (v.add,v.sub) for x in base for d in (Z,*unit)})
        return list(it.product(range(dict(square=1,cube=2,box=3)[name]),range(2),range(2)))
    if lat=="fcc":
        if name=="tet":
            return list(v.TET)
        if name=="oct":
            return [f(unit[0],x) for f in (v.add,v.sub) for x in unit]
        if name=="pyr":
            return sorted({v.add(x,y) for x in v.TET for y in v.TET})
        if name=="prism":
            return [x for x in it.product(range(4),range(3),range(2)) if sum(x)%2==0]
        if name=="shell":
            return [Z]+list(nei)
    raise ValueError(name)


def automorphisms(n,colors):
    # Backtrack with colored degrees, choosing the most constrained site.
    def col(i,j):
        return colors.get(v.edge(i,j))
    degrees = [Counter(col(i,j) for j in range(n)) for i in range(n)]
    def rec(p,available):
        if len(p)==n:
            yield tuple(p[i] for i in range(n))
            return
        def choices(i):
            return [j for j in available if degrees[i]==degrees[j] and
                    all(col(i,a)==col(j,b) for a,b in p.items())]
        _,i,js = min((len(s),i,s) for i in available_indices if i not in p and (s:=choices(i)) is not None)
        for j in js:
            yield from rec({**p,i:j},available-{j})
    available_indices = range(n)
    return list(rec({},set(available_indices)))


def generators(autos):
    def mul(p,q):
        return tuple(p[i] for i in q)
    ident = tuple(range(len(autos[0])))
    group = {ident}
    pool = {a for a in autos if mul(a,a)==ident and a!=ident}
    gens = []
    while pool:
        def rank(a):
            return (sum(mul(a,b)==mul(b,a) for b in pool),sum(i!=j for i,j in enumerate(a)),a)
        a = max(pool,key=rank)
        gens.append(a)
        group |= {mul(a,b) for b in group}
        pool = {b for b in pool-group if mul(a,b)==mul(b,a)}
    return gens


def design(lat,name,ratio):
    pts = sites(lat,name)
    n = len(pts)
    edges = {}
    goals = dict(pyro={"J1":3},hyper={"J1":2},sc={"J1":3},fcc={"J1":6})[lat]
    if lat=="pyro" and ratio.startswith("b"):
        goals = {"A":F(3,2),"B":F(3,2)*F(ratio[1:])}
    elif lat in ("pyro","sc") and ratio!="nn":
        goals["J2"] = 6*F(ratio)
    for i,j in it.combinations(range(n),2):
        k = v.kind(lat,pts[i],pts[j])
        if k in ("A","B") and "A" not in goals:
            k = "J1"
        if k in goals:
            edges[i,j] = k
    autos = automorphisms(n,edges)
    orbits = []
    for i,j in edges:
        if not any((i,j) in o for o in orbits):
            orbits.append(sorted({v.edge(a[i],a[j]) for a in autos}))
    labels = [edges[o[0]] for o in orbits]
    return pts,generators(autos),orbits,labels,goals


def operators(n,gens,orbits):
    import numpy as np
    output = []
    for c,cols in v.orbit_basis(n,gens):
        inv = {x:(i,a) for i,col in enumerate(cols) for x,a in col.items()}
        norm = np.sqrt([len(col) for col in cols])
        h = np.zeros((len(orbits),len(cols),len(cols)))
        for i,col in enumerate(cols):
            x = next(iter(col))
            for k,o in enumerate(orbits):
                for u,w in o:
                    if (x>>u ^ x>>w)&1:
                        h[k,i,i] -= 1
                        j,a = inv.get(x^(1<<u)^(1<<w),(0,0))
                        h[k,i,j] += 2*a
                    else:
                        h[k,i,i] += 1
        output.append(h*norm[None,:,None]/norm[None,None,:]/4)
    return output


def solve(lat,name,ratio,verbose=True):
    import numpy as np
    from scipy.optimize import linprog
    pts,gens,orbits,labels,goals = design(lat,name,ratio)
    h = operators(len(pts),gens,orbits)
    m = len(orbits)
    A = [[len(o) if t==k else 0 for o,t in zip(orbits,labels)]+[0] for k in goals]
    b = [float(x) for x in goals.values()]
    x = np.linalg.lstsq(np.array(A)[:,:-1],b,rcond=None)[0]
    cuts = []
    best = -100
    upper = 100
    for step in range(400):
        data = []
        for a in h:
            mat = np.einsum('i,ijk->jk',x,a)
            d,U = np.linalg.eigh(mat)
            data.append((d,U,a))
        low = min(d[0] for d,U,a in data)
        if low>best:
            best = low
            optimal = x.copy()
        if upper-best<2e-8 or m==len(b):
            break
        for d,U,a in data:
            for i,e in enumerate(d[:6]):
                if e>min(upper+1e-7,low+0.02):
                    break
                cuts.append([*-np.einsum('j,ijk,k->i',U[:,i],a,U[:,i]),1])
        res = linprog([0]*m+[-1],cuts,[0]*len(cuts),A,b,bounds=(-3,3),
                      options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
        if not res.success:
            break
        x,upper = res.x[:-1],res.x[-1]
    if verbose:
        print(lat,name,ratio,[len(o) for o in orbits],labels,len(gens),max(a.shape[-1] for a in h),
              step,round(best,10),round(upper,10),[round(float(t),8) for t in optimal],flush=True)
    return optimal,h



def proposal(lat,name,ratio):
    import numpy as np
    pts,gens,orbits,labels,goals = design(lat,name,ratio)
    exact = {"tet":F(-3,4) if lat=="pyro" else F(-3,2),"oct":F(-3,2),
             "tri":F(-1,2),"square":F(-9,8),"star":F(-1)}
    if name=="hour" and ratio in ("nn","1/10","1/4"):
        exact[name] = {"nn":F(-9,16),"1/10":F(-3,5),"1/4":F(-3,4)}[ratio]
    if name=="cube" and ratio in ("3/10","1/2"):
        exact[name] = {"3/10":F(-9,10),"1/2":F(-1)}[ratio]
    if name=="loop05":
        # A connected comparison with all ten ring bonds present.
        op = operators(len(pts),gens,orbits)
        x = [F(1,24),F(5,18),F(5,18),F(1,24)]
    else:
        opt,op = solve(lat,name,ratio,False)
        x = [F(round(float(f)*1000000),1000000) for f in opt]
    for k,total in goals.items():
        i = min((j for j,t in enumerate(labels) if t==k),key=lambda j:len(orbits[j]))
        x[i] += (total-sum(len(o)*f for t,o,f in zip(labels,orbits,x) if t==k))/len(orbits[i])
    val = min(np.linalg.eigvalsh(np.einsum('i,ijk->jk',[float(f) for f in x],a))[0] for a in op)
    prec = 10**(6 if name in ("branch","shell","loop05","prism") else 8)
    bound = exact.get(name,F(math.floor(val*prec-0.0001),prec))
    print(lat,name,ratio,','.join(map(str,x)),str(bound),val,flush=True)
    return [list(map(str,x)),str(bound)]


def ring_amplitudes(js):
    # Rational power iteration from a product of the three A singlets.
    terms = v.ring_terms(v.hexagons()[0],js)
    unit = math.lcm(*(q.denominator for i,j,q in terms))
    wave = {x:(-1)**((x&21).bit_count()) if
            ((x^(x>>1))&21)==21 else 0 for x in range(64) if x.bit_count()==3}
    for _ in range(60):
        nxt = {}
        for x,c in wave.items():
            y = 12*unit*c
            for i,j,q in terms:
                if (x>>i ^ x>>j)&1:
                    y -= int(unit*q)*(2*wave[x^(1<<i)^(1<<j)]-c)
                else:
                    y -= int(unit*q)*c
            nxt[x] = y
        wave = nxt
    peak = max(map(abs,wave.values()))
    return [round(F(1000*c,peak)) for c in wave.values()]


def pick_trial(lat,js):
    if lat=="hyper":
        return "singlet",F(1)
    if lat=="fcc":
        return "typeI",F(1,6)
    j = js["J2"]
    return ("neel" if j<=F(1,4) else "stripe"),{F(0):F(1,10),F(1,5):F(1,5),
                F(1,4):F(1,4),F(3,10):F(1,5),F(1,2):F(1,6)}[j]


def extra(name,pts,gens):
    if name=="shell":
        return gens,[[pts.index(tuple(x[i] for i in p)) for x in pts]
                    for p in ((1,0,2),(0,2,1),(2,1,0))]
    if name=="branch":
        def flips(*pairs):
            p = list(range(13))
            for i,j in pairs:
                p[i],p[j] = j,i
            return p
        return [flips((i,i+1)) for i in (5,7,9,11)],[
            flips((1,2),(5,7),(6,8)),flips((3,4),(9,11),(10,12)),
            flips((1,3),(2,4),(5,9),(6,10),(7,11),(8,12))]
    return gens,[]


def build(key,recipes):
    lat,ratio,*motifs = v.CASES[key]
    js = v.model(lat,ratio)
    if lat=="pyro":
        amps = ring_amplitudes(js)
        top = v.ring_upper(tuple(sorted(js.items())),tuple(amps))
        trial = dict(pattern="hexagons",amplitudes=amps,upper=str(top))
    else:
        pattern,t = pick_trial(lat,js)
        top = v.trial(lat,tuple(sorted(js.items())),pattern,t)
        trial = dict(pattern=pattern,t=str(t),upper=str(top))
    record = dict(id=key,lattice=lat,spins="S=1/2",supercell=[v.TORUS[lat]]*3,
                  couplings={k:str(q) for k,q in js.items()},
                  trial=trial,proofs=[])
    for name in motifs:
        pts,gens,orbits,labels,goals = design(lat,name,ratio)
        weights,e = recipes[key][name]
        terms = {pair:F(w) for o,w in zip(orbits,weights,strict=True) for pair in o if F(w)}
        cover = v.cover(lat,js,pts,terms)
        print(key,name,e,flush=True)
        gens,split = extra(name,pts,gens)
        proof = v.spectrum(len(pts),terms,F(e),gens,split)
        record["proofs"].append(dict(motif=name,points=pts,permutations=gens,split=split,
                                  terms=[[i,j,str(w)] for (i,j),w in sorted(terms.items())],
                                  lower=e,cover=cover,proof=proof))
    return record


def main():
    recipes = root/"recipes.json"
    if sys.argv[1:]==["--search"]:
        data = {key:{name:proposal(lat,name,ratio) for name in motifs}
                for key,(lat,ratio,*motifs) in v.CASES.items()}
        recipes.write_text(json.dumps(data,indent=2,sort_keys=True)+"\n")
        return
    if sys.argv[1:2]==["--explore"]:
        for case in sys.argv[2:]:
            solve(*case.split(":"))
        return
    dest = root/"certificates"
    dest.mkdir(exist_ok=True)
    data = json.loads(recipes.read_text())
    for key in sys.argv[1:] or v.CASES:
        obj = build(key,data)
        (dest/(key+".json")).write_bytes(v.packed(obj)+b"\n")


if __name__=="__main__":
    main()
