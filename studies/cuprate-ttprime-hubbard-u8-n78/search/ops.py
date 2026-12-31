"""Spin-adapted, D4-reduced operator families (floating/search side, not trusted by the checkers)."""
import itertools as it
G4=[(1,0,0,1),(0,-1,1,0),(-1,0,0,-1),(0,1,-1,0),(-1,0,0,1),(1,0,0,-1),(0,1,1,0),(0,-1,-1,0)]
CH={'A1':[1]*8,'A2':[1,1,1,1,-1,-1,-1,-1],'B1':[1,-1,1,-1,1,1,-1,-1],'B2':[1,-1,1,-1,-1,-1,1,1],'E':[g[0] for g in G4]}
def srt(t):
    a=list(t);s=1
    for i in range(1,len(a)):
        j=i
        while j and a[j-1]>a[j]: a[j-1],a[j]=a[j],a[j-1];s=-s;j-=1
        if j and a[j-1]==a[j]: return None,0
    return tuple(a),s
def mono(cr,an):
    """c+_{cr0} c+_{cr1}.. c_{an0} c_{an1}.. -> sorted monomial, sign"""
    a,s=srt(cr)
    if not s: return None,0
    b,t=srt(an)
    if not t: return None,0
    return (a,b),s*t
def adj(P): # polynomial adjoint
    out={}
    for (a,b),v in P.items():
        m,s=mono(b[::-1],a[::-1]);out[m]=out.get(m,0)+s*v
    return out
def act(g,P):
    out={}
    for (a,b),v in P.items():
        m,s=mono([(g[0]*x+g[1]*y,g[2]*x+g[3]*y,q) for x,y,q in a],[(g[0]*x+g[1]*y,g[2]*x+g[3]*y,q) for x,y,q in b]);out[m]=out.get(m,0)+s*v
    return out
def lin(ts):
    out={}
    for cr,an,v in ts:
        m,s=mono(cr,an)
        if s: out[m]=out.get(m,0)+s*v
    return {k:v for k,v in out.items() if v}
# spin-adapted seeds; sites are (x,y)
def L(r,s): return (r[0],r[1],s)
def half(ss,ts,r):   # sum_{sig} c+_{s1 sig1}..c+_{sp sigp} c_{tp sigp}..c_{t1 sig1} c_{r up}
    p=len(ss);o=[]
    for sg in it.product((0,1),repeat=p): o.append(([L(a,q) for a,q in zip(ss,sg)],[L(a,q) for a,q in zip(ts[::-1],sg[::-1])]+[L(r,0)],1))
    return lin(o)
def threehalf(ss,ts,s,t,r): # singlet pairs (ss,ts) times c+_{s dn} c_{t up} c_{r up}
    p=len(ss);o=[]
    for sg in it.product((0,1),repeat=p): o.append(([L(a,q) for a,q in zip(ss,sg)]+[L(s,1)],[L(t,0),L(r,0)]+[L(a,q) for a,q in zip(ts[::-1],sg[::-1])],1))
    return lin(o)
def sing(ss,ts):
    p=len(ss);return lin([([L(a,q) for a,q in zip(ss,sg)],[L(a,q) for a,q in zip(ts[::-1],sg[::-1])],1) for sg in it.product((0,1),repeat=p)])
def trip(ss,ts,s,t): # singlets times c+_{s up} c_{t dn}
    p=len(ss);return lin([([L(a,q) for a,q in zip(ss,sg)]+[L(s,0)],[L(t,1)]+[L(a,q) for a,q in zip(ts[::-1],sg[::-1])],1) for sg in it.product((0,1),repeat=p)])
def pair0(a,b): return lin([([],[L(a,1),L(b,0)],1),([],[L(b,1),L(a,0)],1)])
def pair1(a,b): return lin([([],[L(a,0),L(b,0)],1)])
P=(1<<61)-1
def columns(seeds):
    """seeds: list of polynomials whose span is D4 stable -> {irrep: [(seed, full)]} independent"""
    out={};uniq={}
    for s in seeds:
        if s:
            k=tuple(sorted(s.items()));uniq.setdefault(k,s)
    seeds=list(uniq.values())
    imgs=[[act(g,s) for g in G4] for s in seeds]
    # orbit representatives for 1D irreps: skip seeds whose monomial-key set is an image of an earlier one
    seen=set();rep=[]
    for i,s in enumerate(seeds):
        ks=[tuple(sorted(im.items())) for im in imgs[i]];ks+= [tuple((m,-v) for m,v in k) for k in ks]
        rep.append(ks[0] not in seen);seen.update(ks)
    for ir,ch in CH.items():
        piv={};cols=[]
        for i,s in enumerate(seeds):
            if ir!='E' and not rep[i]: continue
            full={}
            for c,im in zip(ch,imgs[i]):
                if c:
                    for m,v in im.items(): full[m]=full.get(m,0)+c*v
            full={m:v for m,v in full.items() if v}
            if not full: continue
            w=dict(full)            # independence mod P
            while w:
                k=min(w)
                if k in piv:
                    x=w[k]
                    for m,v in piv[k].items():
                        z=(w.get(m,0)-x*v)%P
                        if z: w[m]=z
                        else: w.pop(m,None)
                else:
                    iv=pow(w[k]%P,-1,P);piv[k]={m:v*iv%P for m,v in w.items()};break
            if w: cols.append((s,full))
        if cols: out[ir]=cols
    return out
def disk(r2): return [(x,y) for x in range(-10,11) for y in range(-10,11) if x*x+y*y<=r2]
