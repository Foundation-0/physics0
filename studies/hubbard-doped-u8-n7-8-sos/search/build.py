"""Floating search side: build the translation-invariant moment SDP (not trusted)."""
import sys, itertools as it, pickle, time
import numpy as np, scipy.sparse as sp
from multiprocessing import Pool
# monomial: (creators, annihilators) each a sorted tuple of modes; mode=(x,y,s) packed
OFF=16
def md(x,y,s): return (((x+OFF)<<6)|(y+OFF))<<1|s
def un(m): return (m>>7)-OFF,((m>>1)&63)-OFF,m&1
def sort_sign(t):
    t=list(t);s=1
    for i in range(1,len(t)):
        j=i
        while j and t[j-1]>t[j]:
            t[j-1],t[j]=t[j],t[j-1];s=-s;j-=1
        if j and t[j-1]==t[j]: return None,0
    return tuple(t),s
def mul(a,b):
    """c+_A c_B * c+_C c_D -> dict of normal ordered monomials"""
    (A,B),(C,D)=a,b
    com=[m for m in B if m in C]
    out={}
    for r in range(len(com)+1):
        for S in it.combinations(com,r):
            B1=list(B);C1=list(C);sg=1
            for m in S:              # contract c_m (from B) with c+_m (from C)
                i=B1.index(m);j=C1.index(m)
                if (len(B1)-1-i+j)&1: sg=-sg
                B1.pop(i);C1.pop(j)
            if (len(B1)*len(C1))&1: sg=-sg
            cr,s1=sort_sign(A+tuple(C1))
            if not s1: continue
            an,s2=sort_sign(tuple(B1)+D)
            if not s2: continue
            k=(cr,an);out[k]=out.get(k,0)+sg*s1*s2
    return out
def dag(a):
    # (c+_A c_B)^+ = c+_{B rev} c_{A rev}
    (A,B)=a
    s=(-1)**((len(A)*(len(A)-1)//2+len(B)*(len(B)-1)//2)&1)
    return (B,A),s
G4=[(a,b,c,d) for a,b,c,d in [(1,0,0,1),(0,-1,1,0),(-1,0,0,-1),(0,1,-1,0),(-1,0,0,1),(1,0,0,-1),(0,1,1,0),(0,-1,-1,0)]]
_cache={}
def canon(a):
    r=_cache.get(a)
    if r is not None: return r
    A=[un(m) for m in a[0]];B=[un(m) for m in a[1]]
    best=None;signs=set()
    d,sd=dag(a);
    for (P,Q,s0) in ((A,B,1),([un(m) for m in d[0]],[un(m) for m in d[1]],sd)):
        for g in G4:
            p=[(g[0]*x+g[1]*y,g[2]*x+g[3]*y,s) for x,y,s in P]
            q=[(g[0]*x+g[1]*y,g[2]*x+g[3]*y,s) for x,y,s in Q]
            mx=min(x for x,_,_ in p+q);my=min(y for _,y,_ in p+q)
            for f in (0,1):
                c,s1=sort_sign([md(x-mx,y-my,s^f) for x,y,s in p])
                e,s2=sort_sign([md(x-mx,y-my,s^f) for x,y,s in q])
                k=(c,e);sg=s0*s1*s2
                if best is None or k<best: best=k;signs={sg}
                elif k==best: signs.add(sg)
    r=(best,signs.pop()) if len(signs)==1 else (best,0)
    _cache[a]=r
    return r
ID=((),())
def reduce_(d):
    out={}
    for k,v in d.items():
        if k==ID: c,s=ID,1
        else: c,s=canon(k)
        if s: out[c]=out.get(c,0)+s*v
    return {k:v for k,v in out.items() if v}
def disk(r2): return [(x,y) for x in range(-6,7) for y in range(-6,7) if x*x+y*y<=r2]
def basis(name,R1,P3,P2,extra=()):
    """list of monomials; sector operators O (rows)"""
    up,dn=0,1;L=[]
    if name in('m1','p1'):
        L+=[((),(md(*r,up),)) for r in R1]
        for s in P3:
            for t in P3:
                for r in P3:
                    L.append(((md(*s,dn),),tuple(sorted((md(*t,dn),md(*r,up))))))
            for t,r in it.combinations(P3,2):
                L.append(((md(*s,up),),tuple(sorted((md(*t,up),md(*r,up))))))
        L+=[e for e in extra]
    elif name=='z0':
        L=[ID]+[((md(*s,q),),(md(*t,q),)) for q in (0,1) for s in P2 for t in P2]+list(extra)
    elif name in('m2','p2'):
        L=[((),tuple(sorted((md(*s,up),md(*t,dn))))) for s in P2 for t in P2]+list(extra)
    elif name in('m3','p3'):
        L=[((),tuple(sorted((md(*a,up),md(*b,up),md(*c,dn))))) for a,b in it.combinations(P3,2) for c in P3]
    if name[0]=='p':
        L=[dag(o)[0] for o in L]
    if len(set(L))!=len(L): raise ValueError('dup')
    return L
def act(g,a):
    c,s1=sort_sign([md(g[0]*x+g[1]*y,g[2]*x+g[3]*y,s) for x,y,s in map(un,a[0])])
    d,s2=sort_sign([md(g[0]*x+g[1]*y,g[2]*x+g[3]*y,s) for x,y,s in map(un,a[1])])
    return (c,d),s1*s2
CH={'A1':[1]*8,'A2':[1,1,1,1,-1,-1,-1,-1],'B1':[1,-1,1,-1,1,1,-1,-1],'B2':[1,-1,1,-1,-1,-1,1,1],'E':[g[0] for g in G4]}
def symm(L):
    """integer symmetry adapted columns per irrep"""
    ix={o:i for i,o in enumerate(L)};n=len(L)
    im=[[ (ix[k],s) for k,s in (act(g,o) for g in G4)] for o in L]
    seen=set();cols={k:[] for k in CH}
    for i in range(n):
        if i in seen: continue
        orb=sorted({j for j,_ in im[i]});seen|=set(orb)
        for ir,ch in CH.items():
            got=[]
            for j in (orb if ir=='E' else orb[:1]):
                v={}
                for c,(k,s) in zip(ch,im[j]):
                    if c*s: v[k]=v.get(k,0)+c*s
                v={k:x for k,x in v.items() if x}
                if not v: continue
                g=0
                for x in v.values(): g=np.gcd(g,abs(x))
                v={k:int(x//g) for k,x in v.items()}
                M=np.zeros((len(got)+1,len(orb)))
                for a,w in enumerate(got+[v]):
                    for k,x in w.items(): M[a,orb.index(k)]=x
                if np.linalg.matrix_rank(M)==len(got)+1: got.append(v)
            cols[ir]+=got
    out={}
    for ir,c in cols.items():
        if not c: continue
        r=[k for v in c for k in v];q=[j for j,v in enumerate(c) for k in v];x=[a for v in c for a in v.values()]
        out[ir]=sp.csc_matrix((np.array(x,float),(r,q)),shape=(n,len(c)))
    return out
_L=None
def _row(i):
    di,s=dag(_L[i]);out=[]
    for j in range(i,len(_L)):
        for k,v in reduce_(mul(di,_L[j])).items(): out.append((i,j,k,s*v))
    return out
def pairs(L,np_=8):
    global _L;_L=L
    with Pool(np_) as p: res=p.map(_row,range(len(L)),chunksize=8)
    return [r for rr in res for r in rr]
def comm(X,U=8):
    """[H,X], H=-sum hop+U D, normal ordered, un-canonicalised"""
    out={}
    sites={un(m)[:2] for m in X[0]+X[1]}
    terms=[]
    bonds=set()
    for (x,y) in sites:
        terms.append((((md(x,y,0),md(x,y,1))),(md(x,y,0),md(x,y,1)),-U))
        for dx,dy in((1,0),(-1,0),(0,1),(0,-1)): bonds.add(tuple(sorted(((x,y),(x+dx,y+dy)))))
    for a,b in bonds:
        for s in (0,1):
            terms.append(((md(*a,s),),(md(*b,s),),-1));terms.append(((md(*b,s),),(md(*a,s),),-1))
    for c,d,v in terms:
        for k,w in mul((c,d),X).items(): out[k]=out.get(k,0)+v*w
        for k,w in mul(X,(c,d)).items(): out[k]=out.get(k,0)-v*w
    return {k:v for k,v in out.items() if v}
def raise_(X):
    """[S+,X]"""
    out={}
    for i,m in enumerate(X[0]):
        if m&1:
            c,s=sort_sign(X[0][:i]+(m^1,)+X[0][i+1:])
            if s: k=(c,X[1]);out[k]=out.get(k,0)+s
    for i,m in enumerate(X[1]):
        if not m&1:
            c,s=sort_sign(X[1][:i]+(m^1,)+X[1][i+1:])
            if s: k=(X[0],c);out[k]=out.get(k,0)-s
    return out
def lower_preimages(k):
    """X with one down<-up flip so that [S+,X] contains k"""
    for i,m in enumerate(k[0]):
        if not m&1:
            c,s=sort_sign(k[0][:i]+(m^1,)+k[0][i+1:])
            if s: yield (c,k[1])
    for i,m in enumerate(k[1]):
        if m&1:
            c,s=sort_sign(k[1][:i]+(m^1,)+k[1][i+1:])
            if s: yield (k[0],c)
def lower_(X):
    out={}
    for i,m in enumerate(X[0]):
        if not m&1:
            c,s=sort_sign(X[0][:i]+(m^1,)+X[0][i+1:])
            if s: k=(c,X[1]);out[k]=out.get(k,0)+s
    for i,m in enumerate(X[1]):
        if m&1:
            c,s=sort_sign(X[1][:i]+(m^1,)+X[1][i+1:])
            if s: k=(X[0],c);out[k]=out.get(k,0)-s
    return out
def spin_split(L,T):
    """split D4 columns by total spin: C=S-S+ acts on the span; its eigenvalues are 0 (lowest S) and s1"""
    ix={o:i for i,o in enumerate(L)};r=[];c=[];v=[]
    for j,o in enumerate(L):
        for k,a in raise_(o).items():
            for q,b in lower_(k).items(): r.append(ix[q]);c.append(j);v.append(a*b)
    n=len(L);C=sp.csc_matrix((np.array(v,float),(r,c)),shape=(n,n));C.eliminate_zeros()
    ev=[x for x in (2.,3.,6.,8.)]
    # eigenvalues of S-S+ : S(S+1)-m(m+1)
    q=(sum(1-2*(m&1) for m in L[-1][0])-sum(1-2*(m&1) for m in L[-1][1]))  # 2m
    lam=[ (S*(S+2)-q*(q+2))/4 for S in range(abs(q),abs(q)+8,2)]
    # drop lam not present
    present=[];probe=np.random.default_rng(0).normal(size=n)
    out={}
    use=[]
    for a in lam:
        z=probe.copy()
        for b in lam:
            if b!=a: z=C@z-b*z
        if np.abs(z).max()>1e-6*np.prod([abs(a-b) for b in lam if b!=a]): use.append(a)
    for ir,t in T.items():
        for a in use:
            P=t.copy()
            for b in use:
                if b!=a: P=(C@P-b*P)
            P=sp.csc_matrix(P);P.data=np.rint(P.data);P.eliminate_zeros()
            G=(P.T@P).tocsr();nc,lab=sp.csgraph.connected_components(G,directed=False)
            sel=[]
            order_=np.argsort(lab,kind='stable');b0=np.searchsorted(lab[order_],np.arange(nc+1))
            for q0 in range(nc):
                J=order_[b0[q0]:b0[q0+1]];g=G[J][:,J].toarray()
                if g.max()<=0: continue
                got=[]
                for z in range(len(J)):   # greedy independent subset
                    h=g[np.ix_(got+[z],got+[z])];d=np.sqrt(np.maximum(np.diag(h),1e-30))
                    if h[-1,-1]>0 and np.linalg.eigvalsh(h/np.outer(d,d))[0]>1e-6: got.append(z)
                sel+=[J[z] for z in got]
            if not sel: continue
            Q=P[:,sorted(sel)].tocsc()
            for j in range(Q.shape[1]):
                w=Q.data[Q.indptr[j]:Q.indptr[j+1]];g=np.gcd.reduce(np.abs(w).astype(int));w/=g
            out[ir+'/%g'%a]=Q
    if sum(t.shape[1] for t in out.values())!=sum(t.shape[1] for t in T.values()): raise ValueError('spin split count')
    return out
def build(spec,U=8,verbose=True,front=0,fmiss=99):
    t0=time.time()
    ix={ID:0};blocks=[]
    for name,L in spec:
        T=spin_split(L,symm(L));P=pairs(L);n=len(L)
        r=[];c=[];v=[]
        for i,j,k,x in P:
            a=ix.setdefault(k,len(ix))
            r.append(i*n+j);c.append(a);v.append(x)
            if i!=j: r.append(j*n+i);c.append(a);v.append(x)
        blocks.append((name,L,T,(np.array(r),np.array(c),np.array(v,float))))
        if verbose: print(name,n,{k:t.shape[1] for k,t in T.items()},'classes',len(ix),round(time.time()-t0,1),flush=True)
    m=len(ix);out=[]
    for name,L,T,(r,c,v) in blocks:
        n=len(L);B=sp.csr_matrix((v,(r,c)),shape=(n*n,m))
        for ir,t in T.items():
            nn=np.sqrt(np.asarray(t.multiply(t).sum(0)).ravel());tn=t@sp.diags(1/nn)
            out.append((name,ir,tn.shape[1],(sp.kron(tn,tn).T@B).tocsr()))
    rows=[];seenX=set()
    for k in list(ix):
        if k==ID: continue
        for X in lower_preimages(k):
            q=reduce_(raise_(X))
            if not q or any(z not in ix for z in q): continue
            key=tuple(sorted(q.items()))
            if key in seenX: continue
            seenX.add(key);rows.append(('S',X,q))
    nS=len(rows);ix0=dict(ix)
    for k in list(ix):
        if k==ID: continue
        q=reduce_(comm(k,U))
        if not q: continue
        if len(k[0])>front and any(z not in ix0 for z in q): continue
        if sum(z not in ix0 for z in q)>fmiss: continue
        key=tuple(sorted(q.items()))
        if key in seenX: continue
        seenX.add(key);rows.append(('H',k,q))
    for t,k,q in rows:
        for z in q: ix.setdefault(z,len(ix))
    if front:
        new=[k for k in ix if k not in ix0]
        for k in new:
            for X in lower_preimages(k):
                q=reduce_(raise_(X))
                if not q or any(z not in ix for z in q): continue
                key=tuple(sorted(q.items()))
                if key in seenX: continue
                seenX.add(key);rows.append(('S',X,q))
        out=[(a,b,c,sp.csr_matrix((d.data,d.indices,d.indptr),shape=(d.shape[0],len(ix)))) for a,b,c,d in out];print('free',len(new))
    if verbose: print('classes',m,'SU2 rows',nS,'EOM rows',len(rows)-nS,round(time.time()-t0,1),flush=True)
    return ix,out,rows,[(b[0],b[1],b[2]) for b in blocks]
def objective(ix,U=8):
    c=np.zeros(len(ix));o=(0,0)
    k,s=canon(((md(0,0,0),),(md(1,0,0),)));c[ix[k]]+=-8*s   # 2 bonds *2 spins *2 (h.c.)
    k,s=canon(((md(0,0,0),md(0,0,1)),(md(0,0,0),md(0,0,1))));c[ix[k]]+=-U*s
    kn,s=canon(((md(0,0,0),),(md(0,0,0),)))
    return c,ix[kn]
