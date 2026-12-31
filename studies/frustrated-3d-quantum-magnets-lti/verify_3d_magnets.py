#!/usr/bin/env python3
"""Check infinite-crystal identities, finite tori and replay integer LDL witnesses."""
import hashlib
import itertools as it
import json
import math
import re
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ZERO = (0, 0, 0)
HK = ((-2,0,2),(-1,3,2),(-2,3,1),(-1,1,0),(-2,1,3),(-1,2,3),
      (-3,2,1),(0,2,2),(0,1,1),(-3,3,0),(0,0,0),(-3,0,3))
TET = (ZERO,(0,1,1),(1,0,1),(1,1,0))
SHELLS = {"pyro":{2:6,6:12}, "hyper":{2:4}, "sc":{1:6,2:12}, "fcc":{2:12}}
SIDE = {"pyro":4, "hyper":4, "sc":1, "fcc":2}
TORUS = {"pyro":4, "hyper":4, "sc":6, "fcc":6}


class Invalid(ValueError):
    pass


def check(ok, reason):
    if not ok:
        raise Invalid(reason)


def add(a,b):
    return (a[0]+b[0], a[1]+b[1], a[2]+b[2])


def sub(a,b):
    return (a[0]-b[0], a[1]-b[1], a[2]-b[2])


def mod(a,m):
    return (a[0]%m, a[1]%m, a[2]%m)


def length2(a):
    return sum(t*t for t in a)


def rot(a,r):
    return tuple(a[abs(i)-1] if i>0 else -a[-i-1] for i in r)


def edge(a,b):
    return (a,b) if a < b else (b,a)


@lru_cache(None)
def crystal(lat):
    if lat == "sc":
        return (ZERO,)
    if lat == "fcc":
        return TET
    if lat == "hyper":
        return tuple(sorted(mod(a,4) for a in HK))
    return tuple(sorted(add(add(a,a),b) for a in TET for b in TET))


def kind(lat,a,b):
    d = length2(sub(b,a))
    if d not in SHELLS[lat]:
        return None
    if lat == "pyro" and d == 2:
        # A tetrahedra have all four corners in one even-origin box.
        return "A" if all(x//2 == y//2 for x,y in zip(a,b)) else "B"
    return "J1" if d == min(SHELLS[lat]) else "J2"


@lru_cache(None)
def motions(lat,breathing):
    basis = set(crystal(lat))
    m = SIDE[lat]
    result = []
    for p in it.permutations((1,2,3)):
        for signs in it.product((-1,1),repeat=3):
            r = tuple(x*y for x,y in zip(p,signs))
            for t in sorted(basis):  # the origin belongs to the basis
                if {mod(add(rot(x,r),t),m) for x in basis} != basis:
                    continue
                if breathing and any(kind(lat,t,add(rot(x,r),t))!="A" for x in TET[1:]):
                    continue
                result.append((r,t))
    return tuple(result)


def orbit_basis(n,gens):
    """Disjoint configuration orbits, Fourier columns for commuting involutions."""
    identity = tuple(range(n))
    for p in gens:
        check(sorted(p)==list(identity) and all(p[p[i]]==i for i in identity),"involution")
        for q in gens:
            check(all(p[q[i]]==q[p[i]] for i in identity),"commutation")
    mid = n//2
    moves = [tuple(sum(1<<p[i] for i in identity if x>>i&1) for x in range(1<<n))
             for p in gens]
    if not n%2:
        moves.append(tuple(x^((1<<n)-1) for x in range(1<<n)))
    order = 1<<len(moves)
    seen = set()
    blocks = defaultdict(list)
    for root in range(1<<n):
        if root.bit_count()!=mid or root in seen:
            continue
        walk = [root]
        for move in moves:
            walk += [move[x] for x in walk]
        reps = {}
        for g,x in enumerate(walk):
            reps.setdefault(x,g)
        check(not seen.intersection(reps),"disjoint")
        seen.update(reps)
        stab = [g for g,x in enumerate(walk) if x==root]
        local = []
        for c in range(order):
            if any((c&g).bit_count()%2 for g in stab):
                continue
            col = {x:1-2*((c&g).bit_count()%2) for x,g in reps.items()}
            local.append(col)
            blocks[c].append(col)
        gram(local,len(reps))
    check(len(seen)==math.comb(n,mid),"dimension")
    return sorted(blocks.items())


def gram(cols,dim):
    check(len(cols)==dim and dim>0,"basis size")
    for i,v in enumerate(cols):
        for j in range(i+1):
            prod = sum(a*cols[j].get(x,0) for x,a in v.items())
            check(prod==(len(v) if i==j else 0) and len(v)>0,"basis Gram")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def packed(obj):
    return json.dumps(obj,sort_keys=True,separators=(",",":"),allow_nan=False).encode("ascii")


def rational(s):
    check(type(s) is str and 0<len(s)<=80,"rational type")
    check(re.fullmatch(r"-?[0-9]+(?:/[0-9]+)?",s),"rational syntax")
    try:
        q = F(s)
    except (ZeroDivisionError,ValueError):
        raise Invalid("rational syntax") from None
    check(str(q)==s,"rational form")
    return q


def check_keys(d,names):
    check(type(d) is dict and sorted(d)==sorted(names.split()),"fields")


def as_tuple(a,n):
    check(type(a) is list and len(a)==n and all(type(x) is int for x in a),"integer vector")
    return tuple(a)


def primitive(lat,a,b):
    # Unoriented bond modulo translations only. Keep the full signed displacement.
    m = SIDE[lat]
    return min((mod(a,m),sub(b,a)),(mod(b,m),sub(a,b)))


@lru_cache(None)
def targets(lat):
    m = SIDE[lat]
    L = TORUS[lat]*m
    basis = set(crystal(lat))
    shells = SHELLS[lat]
    cell = {}
    for a in basis:
        degree = Counter()
        for d in it.product(range(-2,3),repeat=3):
            b = add(a,d)
            if length2(d) in shells and mod(b,m) in basis:
                degree[length2(d)] += 1
                cell[primitive(lat,a,b)] = kind(lat,a,b)
        check(degree==shells,"coordination")
    # Independent minimum-image enumeration, no candidate coefficients or motifs.
    points = sorted(add(a,t) for a in basis for t in it.product(range(0,L,m),repeat=3))
    torus = {}
    half = L//2
    def delta(a,b):
        u = abs(a-b)
        return min(u,L-u)
    for i,a in enumerate(points):
        for b in points[:i]:
            dx = delta(a[0],b[0])
            if dx>2:
                continue
            dy = delta(a[1],b[1])
            dz = delta(a[2],b[2])
            if dx*dx+dy*dy+dz*dz in shells:
                w = tuple((y-x+half)%L-half for x,y in zip(a,b))
                torus[b,a] = kind(lat,a,add(a,w))
    check(len(torus)==len(cell)*TORUS[lat]**3,"torus size")
    return cell,torus,points


def cover(lat,js,points,terms):
    side = SIDE[lat]
    L = side*TORUS[lat]
    basis = set(crystal(lat))
    check(len(set(mod(p,L) for p in points))==len(points),"injective cluster")
    check(all(mod(p,side) in basis for p in points),"lattice site")
    ops = motions(lat,lat=="pyro" and js["A"]!=js["B"])
    scale = F(len(basis),len(ops))
    cell,torus,_ = targets(lat)
    tally = defaultdict(F)
    for r,t in ops:
        image = [add(rot(p,r),t) for p in points]
        for (i,j),q in terms.items():
            a,b = image[i],image[j]
            check(all(abs(x)<L//2 for x in sub(a,b)),"bond alias")
            tally[primitive(lat,a,b)] += q*scale
    want = {e:js[k] for e,k in cell.items()}
    check(all(tally[e]==want.get(e,0) for e in set(tally)|set(want)),"infinite cover")
    periodic = defaultdict(F)
    for (a,d),q in tally.items():
        for t in it.product(range(0,L,side),repeat=3):
            x = add(a,t)
            periodic[edge(x,mod(add(x,d),L))] += q
    check(all(periodic[e]==js[k] for e,k in torus.items()) and
          all(e in torus or not q for e,q in periodic.items()),"periodic cover")
    return {"motions":len(ops),"image_weight":str(scale),"bonds":dict(Counter(torus.values()))}


def hexagons():
    # 32 disjoint rings modulo the rectangular period (8,8,12).
    target = {add(b,t) for b in crystal("pyro")
              for t in it.product((0,4),(0,4),(0,4,8))}
    rings = []
    for layer,x in it.product(range(4),range(8)):
        dy = 1 if layer%2 else -1
        dz = 1 if (x+layer)%2 else -1
        y = ((2,3,0,1)[layer]-3*x*dy)%8
        z = 3*layer+1-dz
        ring = [(x+a,y+dy*b,z+dz*c) for a,b,c in
                ((0,0,0),(0,1,1),(1,1,2),(2,0,2),(2,-1,1),(1,-1,0))]
        if kind("pyro",ring[0],ring[1])=="B":
            ring = ring[1:]+ring[:1]
        for i,(u,w,h) in enumerate(ring):
            site = (u%8,w%8,h%12)
            check(site in target,"hexagon overlap")
            target.remove(site)
            check(kind("pyro",ring[i],ring[(i+1)%6])==("B" if i%2 else "A"),"hexagon order")
        rings.append(ring)
    check(not target,"hexagon hole")
    return rings


def ring_terms(ring,js):
    return tuple((i,j,js[k]) for i,j in it.combinations(range(6),2)
                 if (k:=kind("pyro",ring[i],ring[j])) is not None and js[k])


def rayleigh(terms,wave):
    # Reconstruct the quadratic form from two-spin matrix elements.
    norm = sum(c*c for c in wave.values())
    check(norm>0 and all(x.bit_count()==3 and wave.get(63-x)==-c
                         for x,c in wave.items()),"ring spin")
    total = F(0)
    for i,j,q in terms:
        for x,c in wave.items():
            if (x>>i ^ x>>j)&1:
                total += q*c*(2*wave[x^(1<<i)^(1<<j)]-c)
            else:
                total += q*c*c
    return total/(4*norm)


@lru_cache(None)
def ring_upper(couplings,amps):
    js = dict(couplings)
    wave = dict(zip((x for x in range(64) if x.bit_count()==3),amps,strict=True))
    rings = hexagons()
    counts = Counter(ring_terms(r,js) for r in rings)
    # Each site has zero polarization by fixed Sz and spin reversal.
    # Inter-ring terms thus vanish, even across cell boundaries.
    sites = 6*len(rings)
    check(sites==192,"hexagon count")
    return sum(m*rayleigh(ts,wave) for ts,m in counts.items())/sites


def partner(lat,x):
    # Periodic matching. Hyper pairs use the numbering in Parymuda et al. Eq. (1).
    if lat=="sc":
        return (x[0]^1,x[1],x[2])
    if lat=="fcc":
        return (x[0]^1,x[1]^1,x[2])
    a = mod(x,4)
    for i,j in ((1,5),(2,6),(3,7),(4,11),(8,9),(10,12)):
        b,c = mod(HK[i-1],4),mod(HK[j-1],4)
        if a in (b,c):
            y = c if a==b else b
            return add(x,tuple((u-w+2)%4-2 for u,w in zip(y,a)))
    raise Invalid("matching")


@lru_cache(None)
def trial(lat,couplings,pattern,t):
    js = dict(couplings)
    _,torus,pts = targets(lat)
    L = SIDE[lat]*TORUS[lat]
    check(0<=t<=1 and pattern in ("singlet","neel","stripe","typeI"),"trial")
    if lat=="hyper":
        check(pattern=="singlet" and t==1,"singlets")
    elif lat=="fcc":
        check(pattern=="typeI","fcc trial")
    else:
        check(pattern in ("neel","stripe"),"sc trial")
    def sign(x):
        k = {"neel":sum(x),"stripe":x[0]+x[1],"typeI":x[0],"singlet":0}[pattern]
        return 1-2*(k%2)
    # On each dimer the two nonzero amplitudes are 1 and -t in the
    # antiparallel basis. <Sx>=<Sy>=0. Off-dimer correlations factorize.
    norm = 1+t*t
    internal = -F(1,4)-t/norm
    mag = (1-t*t)/(2*norm)
    match = {}
    for x in pts:
        y = partner(lat,x)
        check(partner(lat,y)==x and kind(lat,x,y) in ("A","J1"),"dimer geometry")
        check(not mag or sign(x)==-sign(y),"dimer order")
        for i in range(3):
            shift = tuple(L if j==i else 0 for j in range(3))
            check(partner(lat,add(x,shift))==add(y,shift) and sign(x)==sign(add(x,shift)),"periodic trial")
        match[x] = mod(y,L)
        check(edge(x,match[x]) in torus,"dimer torus")
    total = sum(js[k]*(internal if match[x]==y else sign(x)*sign(y)*mag*mag)
                for (x,y),k in torus.items())
    return total/len(pts)


def ldl(a,den):
    """Symmetric fraction-free LDL. Check the rank-one identity at every step.

    Active Schur matrix is a/(den*prev). Column k below the diagonal
    is a[i,k]/p, D[k]=p/(den*prev). Zeros use the unit column.
    The integer transcript contains p and all strictly lower numerators.
    """
    size = len(a)
    prev = 1
    h = hashlib.sha256()
    zeros = 0
    entry = None
    first = None
    for k in range(size):
        row = a[k]
        p = row[k]
        check(p>=0,"negative pivot")
        if first is None and p:
            first = [k,str(F(p,den*prev))]
        h.update((",".join(map(hex,row[k:]))+";").encode("ascii"))
        if not p:
            check(not any(row[k+1:]),"nonzero null row")
            zeros += 1
            continue
        for i in range(k+1,size):
            u = row[i]
            if u and entry is None:
                entry = [i,k,str(F(u,p))]
            ai = a[i]
            for j in range(i,size):
                value,rem = divmod(p*ai[j]-u*row[j],prev)
                if rem:
                    raise Invalid("LDL identity")
                ai[j] = value
        prev = p
    return {"dim":size,"null":zeros,"D":first,"L":entry,"ldl_sha256":h.hexdigest()}


def split_blocks(blocks,p):
    """Refine a character space only if p acts on its columns by signed permutation."""
    n = len(p)
    check(sorted(p)==list(range(n)) and all(p[p[i]]==i for i in range(n)),"split symmetry")
    move = [sum(1<<p[i] for i in range(n) if x>>i&1) for x in range(1<<n)]
    def action(cols):
        idx = {tuple(sorted(col.items())):i for i,col in enumerate(cols)}
        out = []
        for col in cols:
            for s in (1,-1):
                j = idx.get(tuple(sorted((move[x],s*b) for x,b in col.items())))
                if j is not None:
                    out.append((j,s))
                    break
            else:
                return None
        return out
    refined = []
    for c,cols in blocks:
        perm = action(cols)
        if perm is None:
            refined.append((3*c,cols))
            continue
        parts = {1:[],-1:[]}
        for i,(j,s) in enumerate(perm):
            check(perm[j]==(i,s),"signed involution")
            if i==j:
                parts[s].append(cols[i])
            elif i<j:
                a,b = cols[i],cols[j]
                check(len(a)==len(b) and a.keys().isdisjoint(b),"split supports")
                # Orthogonal pair of equal squared norm d becomes a pair of norm^2 2d.
                pair = [a | {x:k*s*y for x,y in b.items()} for k in (1,-1)]
                gram(pair,2)
                parts[1].append(pair[0])
                parts[-1].append(pair[1])
        check(sum(map(len,parts.values()))==len(cols),"split dimension")
        for i,part in enumerate(parts.values(),1):
            if part:
                refined.append((3*c+i,part))
    return refined


def spectrum(n,terms,e,gens,extra):
    # H commutes with total spin because 4 S_i.S_j = 2 Swap_ij - I.
    # Every SU(2) multiplet occurs at minimal |Sz|. No other sector can
    # introduce a new eigenvalue. Also check invariance of each column below.
    for p in [*gens,*extra]:
        check({edge(p[i],p[j]):q for (i,j),q in terms.items()}==terms,"symmetry")
    blocks = orbit_basis(n,gens)
    for p in extra:
        blocks = split_blocks(blocks,p)
    den = math.lcm(e.denominator,*(4*q.denominator for q in terms.values()))
    interactions = [(i,j,(1<<i)|(1<<j),int(q*den/4)) for (i,j),q in terms.items()]
    shift = -int(e*den)
    proof = []
    for c,cols in blocks:
        h = hashlib.sha256()
        a = [[0]*len(cols) for _ in cols]
        inv = {x:(j,b) for j,col in enumerate(cols) for x,b in col.items()}
        for i,col in enumerate(cols):
            h.update(packed(sorted(col.items())))
            out = defaultdict(int)
            for x,b in col.items():
                z = shift
                for u,w,mask,q in interactions:
                    if (x>>u ^ x>>w)&1:
                        z -= q
                        out[x^mask] += 2*q*b
                    else:
                        z += q
                out[x] += z*b
            for y,value in out.items():
                if value:
                    check(y in inv,"block leakage")
                    j,b = inv[y]
                    a[i][j] += b*value
            # Check HP=P(P^T P)^(-1)P^T HP including the zero entries.
            for j,v in enumerate(cols):
                if a[i][j] or any(out.get(y) for y in v):
                    check(all(out.get(y,0)*len(v)==b*a[i][j] for y,b in v.items()),"block residual")
            check(all(a[i][j]==a[j][i] for j in range(i)),"symmetric")
        proof.append({"char":c,"basis_sha256":h.hexdigest(),**ldl(a,den)})
    return {"denominator":den,"blocks":proof}


# File names bind the physical problem independently of the certificate text.
CASES = {
    "P04":("pyro","nn","tet"), "P07":("pyro","nn","hour"),
    "P10":("pyro","nn","tree"), "P12":("pyro","nn","hex012"),
    "B02":("pyro","b1/5","tree","hour"), "B05":("pyro","b1/2","tree","hour"),
    "B08":("pyro","b4/5","tree","hour"), "Jm25":("pyro","-1/4","tree","hour"),
    "J10":("pyro","1/10","tree","hour"), "J25":("pyro","1/4","tree","hour"),
    "H03":("hyper","nn","tri"), "H09":("hyper","nn","wind","loop"),
    "H13":("hyper","nn","branch","loop05"),
    "S00":("sc","nn","star","cube","box"), "S04":("sc","1/4","square"),
    "S08":("sc","1/4","cube"), "S20":("sc","1/5","twins","cube"),
    "S25":("sc","1/4","twins","box"), "S30":("sc","3/10","twins","cube"),
    "S50":("sc","1/2","twins","cube","box"),
    "F04":("fcc","nn","tet"), "F06":("fcc","nn","oct"),
    "F10":("fcc","nn","pyr"), "F13":("fcc","nn","shell","prism"),
}
SIZES = dict(tet=4,hour=7,tree=10,hex012=12,tri=3,wind=9,branch=13,loop=10,
             loop05=12,star=7,square=4,cube=8,twins=12,box=12,oct=6,pyr=10,shell=13,prism=12)


def model(lat,ratio):
    j2 = F(0) if ratio=="nn" or ratio.startswith("b") else F(ratio)
    if lat=="pyro":
        return {"A":F(1),"B":F(ratio[1:]) if ratio.startswith("b") else F(1),"J2":j2}
    return {"J1":F(1),"J2":j2} if lat=="sc" else {"J1":F(1)}


def reject(value):
    raise Invalid("noninteger JSON number")


def unique(items):
    check(len(dict(items))==len(items),"duplicate key")
    return dict(items)


def parse(data):
    try:
        obj = json.loads(data.decode("ascii"),object_pairs_hook=unique,parse_float=reject,
                         parse_constant=reject)
    except Invalid:
        raise
    except (UnicodeError,ValueError,RecursionError):
        # JSONDecodeError, int-digit limit (sys.get_int_max_str_digits) and deep nesting
        # all fail closed with the same documented gate instead of escaping parse().
        raise Invalid("malformed JSON") from None
    check(packed(obj)+b"\n"==data,"canonical JSON")
    return obj


def get_trial(key,obj):
    lat,ratio,*names = CASES[key]
    js = model(lat,ratio)
    check_keys(obj,"id couplings lattice spins supercell proofs trial")
    check((obj["id"],obj["lattice"],obj["spins"])==(key,lat,"S=1/2"),"model")
    check(as_tuple(obj["supercell"],3)==(TORUS[lat],)*3,"supercell")
    check(obj["couplings"]=={k:str(q) for k,q in js.items()},"couplings")
    check(type(obj["proofs"]) is list and len(obj["proofs"])==len(names),"motif count")
    a = obj["trial"]
    if lat=="pyro":
        check_keys(a,"pattern amplitudes upper")
        check(a["pattern"]=="hexagons","pattern")
        u = ring_upper(tuple(sorted(js.items())),as_tuple(a["amplitudes"],20))
        check(rational(a["upper"])==u,"upper")
        return u
    check_keys(a,"pattern t upper")
    check(type(a["pattern"]) is str,"pattern")
    u = trial(lat,tuple(sorted(js.items())),a["pattern"],rational(a["t"]))
    check(rational(a["upper"])==u,"upper")
    return u


def inputs(lat,js,name,part):
    check_keys(part,"motif points terms lower proof cover permutations split")
    check(part["motif"]==name,"motif")
    n = SIZES[name]
    check(type(part["points"]) is list and len(part["points"])==n,"size")
    pts = [as_tuple(x,3) for x in part["points"]]
    check(type(part["terms"]) is list,"terms")
    terms = {}
    for t in part["terms"]:
        check(type(t) is list and len(t)==3,"edge format")
        i,j = as_tuple(t[:2],2)
        w = rational(t[2])
        check(0<=i<j<n and w and (i,j) not in terms,"pair")
        terms[i,j] = w
    check(set(it.chain.from_iterable(terms))==set(range(n)),"unused spin")
    comp = {0}
    for _ in range(n):
        for i,j in terms:
            if i in comp or j in comp:
                comp.update((i,j))
    check(len(comp)==n,"disconnected")
    check(packed(cover(lat,js,pts,terms))==packed(part["cover"]),"cover metadata")
    perms = []
    for field in ("permutations","split"):
        ps = part[field]
        check(type(ps) is list and len(ps)<=6,"generator list")
        g = [as_tuple(x,n) for x in ps]
        check(all(sorted(p)==list(range(n)) for p in g),"permutation")
        perms.append(g)
    return n,terms,rational(part["lower"]),*perms


def proof_match(expected,claimed):
    check_keys(claimed,"denominator blocks")
    check(type(claimed["blocks"]) is list and len(claimed["blocks"])==len(expected["blocks"]),"blocks")
    for a,b in zip(expected["blocks"],claimed["blocks"]):
        check_keys(b,"char dim basis_sha256 ldl_sha256 D L null")
        for k in ("char","dim","basis_sha256","null","D","L","ldl_sha256"):
            check(packed(a[k])==packed(b[k]),"proof "+k)
    check(packed(expected)==packed(claimed),"denominator")


def verify(key,obj):
    top = get_trial(key,obj)
    lat,ratio,*names = CASES[key]
    out = []
    for name,part in zip(names,obj["proofs"],strict=True):
        args = inputs(lat,model(lat,ratio),name,part)
        check(args[2]<=top,"sandwich")
        computed = spectrum(*args)
        proof_match(computed,part["proof"])
        blocks = computed["blocks"]
        out.append(dict(motif=name,sites=args[0],lower=str(args[2]),blocks=len(blocks),
                        max_block=max(b["dim"] for b in blocks),
                        pivots=sum(b["dim"] for b in blocks),zeros=sum(b["null"] for b in blocks)))
    return {"upper":str(top),"verified":out}


FILES = {"verify_3d_magnets.py","mutate_3d_magnets.py","generate_3d_magnets.py","recipes.json",
         "README.md","REPORT.md","PRIOR_ART_3D_MAGNETS.md","R4.json","replay_3d_magnets.py",
         "report_3d_magnets.py"}
CERTS = {"certificates/"+key+".json" for key in CASES}


def integrity(manifest,read):
    seen = set()
    for line in manifest.splitlines():
        h,sep,name = line.partition("  ")
        check(sep and len(h)==64 and name in FILES|CERTS and name not in seen,"manifest")
        check(digest(read(name))==h,"hash")
        seen.add(name)
    check(seen==FILES|CERTS,"incomplete manifest")


def load():
    check({str(p.relative_to(ROOT)) for p in (ROOT/"certificates").iterdir()}==CERTS,"inventory")
    data = {name:(ROOT/name).read_bytes() for name in FILES|CERTS}
    check(sum(len(data[name]) for name in CERTS)<4*1024**2,"payload")
    integrity((ROOT/"SHA256SUMS").read_text(encoding="ascii"),data.__getitem__)
    return {k:parse(data["certificates/"+k+".json"]) for k in CASES}


def main():
    results = {k:verify(k,d) for k,d in load().items()}
    proofs = [p for d in results.values() for p in d["verified"]]
    return dict(status="ok",certificates=len(results),proofs=len(proofs),
                pivots=sum(p["pivots"] for p in proofs),zeros=sum(p["zeros"] for p in proofs),
                largest=max(p["max_block"] for p in proofs),results=results)


if __name__=="__main__":
    try:
        print(packed(main()).decode("ascii"))
    except (ValueError,TypeError,OSError,KeyError,IndexError,OverflowError,RecursionError) as exc:
        print(packed({"status":"invalid","error":str(exc)}).decode("ascii"))
        sys.exit(1)
