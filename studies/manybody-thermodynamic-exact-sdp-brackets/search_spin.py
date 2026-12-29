"""Floating discovery for overlapping, spin-adapted local pencils."""
import numpy as np
from scipy.linalg import qr,eigh
from scipy.optimize import minimize
from scipy.sparse import coo_matrix
import itertools as it, math, json, sys
from fractions import Fraction as F
from collections import defaultdict

def geometry(name):
    ring=[(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
    tips=[(x+z,y+w) for (x,y),(z,w) in zip(ring,ring[1:]+ring[:1])]
    if name=='sq':
        return [(i,j) for i in [-3,-1,1,3] for j in [-3,-1,1,3] if abs(i)+abs(j)<6],4
    if name=='diamond':
        return [(i,j) for i in range(-2,3) for j in range(-2,3) if abs(i)+abs(j)<=2],4
    return (ring+tips if name=='kg' else [(0,0)]+ring+tips),6

def symmetry(X,m):
    G=[]
    for t in range(2):
        Y=X if not t else [(y,x) for x,y in X]
        for r in range(m):
            G.append([X.index(p) for p in Y])
            Y=[(-y,x+y if m==6 else x) for x,y in Y]
    return G

def operators(name,X,m,G):
    def remap(p,g):
        return tuple(sorted(tuple(sorted(g[i] for i in pair)) for pair in p))
    def equivalence(p):
        allps=[]
        unit=2 if name=='kg' else 1
        for g in G:
            v=remap(p,g)
            x,y=min(X[i] for pair in v for i in pair)
            allps.append(tuple(sorted(tuple(sorted((X[i][0]-unit*(x//unit),X[i][1]-unit*(y//unit)) for i in e)) for e in v)))
        return min(allps)
    def dist(p):
        (x,y),(u,v)=map(X.__getitem__,p)
        a,b=x-u,y-v
        return (a*a+b*b+a*b if m==6 else (a*a+b*b)//(4 if name=='sq' else 1))
    orbs=defaultdict(list)
    pairs=list(it.combinations(range(len(X)),2))
    for p in [(q,) for q in pairs]+[p for p in it.combinations(pairs,2) if len(set(sum(p,())))==4 and max(map(dist,p))<=3]:
        orb=sorted(set(remap(p,g) for g in G))
        if p!=orb[0]:continue
        orbs[equivalence(p)].append(orb)
    fixed={}
    diff=[]
    for q in orbs.values():
        if len(q[0][0])==1:
            d=dist(q[0][0][0])
            if d==1 or (d==2 and m==4):fixed[d]=sum(q,[])
        for r in q[1:]:diff.append((q[0],r))
    return fixed,diff

def blocks(n,m,G,k,states):
    words=[]
    for R in it.combinations(range(n),k):
        stack=[]
        v={0:1}
        for j in range(n):
            if j not in R: stack.append(j)
            elif not stack:break
            else:
                i=stack.pop()
                v={x+(1<<y):s*c for x,c in v.items() for y,s in [(j,1),(i,-1)]}
        else: words.append(v)
    B=np.zeros((len(states),len(words)),dtype=np.int16)
    for a,v in enumerate(words):
        for b,c in v.items():B[states[b],a]=c
    P=np.array([[states[sum(1<<j for i,j in enumerate(g) if b>>i&1)] for b in states] for g in G])
    result=[]
    for ell in range(m//2+1):
        c=np.rint(2*np.cos(2*np.pi*ell*np.arange(m)/m)).astype(np.int16)
        for s in [1,-1]:
            deg=1 if ell in [0,m//2] else 2
            if deg==2 and s<0:continue
            V=np.zeros_like(B)
            for p,t in zip(P,np.r_[c,s*c]):V[p]+=B*t
            A=V.astype(float)
            gram=A.T@A
            _,R,perm=qr(gram,pivoting=True,check_finite=False)
            rank=np.count_nonzero(abs(np.diag(R))>1e-6)
            if rank:
                pick=perm[:rank]
                Q=qr(A[:,pick],mode='economic')[0]
                result.append(([k,ell,s,pick.tolist()],Q,deg))
    if sum(x.shape[1]*d for _,x,d in result)!=len(words):raise ArithmeticError
    return result

def pencil(name):
    X,m=geometry(name)
    n=len(X)
    G=symmetry(X,m)
    fixed,diff=operators(name,X,m,G)
    print(name,n,len(diff),flush=True)
    data=[]
    for k in range(n//2+1):
        states={b:i for i,b in enumerate(b for b in range(1<<n) if b.bit_count()==k)}
        w=np.array(list(states))
        allid=np.zeros(1<<n,dtype=int)
        allid[w]=np.arange(len(w))
        bases=blocks(n,m,G,k,states)
        print(k,[Q.shape[1] for _,Q,_ in bases],flush=True)
        def matrix(orb):
            def pair(p,w):
                r,s=p
                d=((w>>r)^(w>>s))&1
                return (w,1-2*d),(w^(d*((1<<r)+(1<<s))),2*d)
            rows=[];cols=[];vals=[]
            for op in orb:
                terms=[(w,1)]
                for p in op:terms=[(v,g*h) for u,g in terms for v,h in pair(p,u)]
                for v,h in terms:
                    ids=h!=0
                    rows.extend(allid[v[ids]])
                    cols.extend(allid[w[ids]])
                    vals.extend(h[ids])
            return coo_matrix((vals,(rows,cols)),shape=(len(w),)*2).tocsr()/(len(orb)*4**len(orb[0]))
        base=matrix(fixed[1])*(3 if name=='tri' else 2)
        J=matrix(fixed[2])*2 if m==4 else base*0
        mats=[base,J]+[matrix(a)-matrix(b) for a,b in diff]
        for idx,Q,d in bases:
            H=np.array([Q.T@(h@Q) for h in mats])
            data.append((idx,H))
    return fixed,diff,data

def solve(name):
    fixed,diff,data=pencil(name)
    template=dict(bases=[idx for idx,_ in data],fixed={d:sorted(v) for d,v in fixed.items()},differences=diff)
    mats=np.concatenate([a.reshape(len(a),-1) for idx,a in data],axis=1)
    sizes=[a.shape[1] for _,a in data]
    del data
    def valgrad(x,temp,report=False):
        z=np.r_[1.,j,x]@mats
        i=0
        ev=[]
        for r in sizes:
            b=z[i:i+r*r].reshape((r,r))
            w,Q=eigh(b,driver='evr',check_finite=False)
            ev.append((w,Q))
            i+=r*r
        e=min(w[0] for w,_ in ev)
        rho=[];tot=0
        for w,Q in ev:
            a=np.exp((e-w)/temp)
            tot+=a.sum()
            stop=np.count_nonzero(a>1e-18)
            rho.append(((Q[:,:stop]*a[:stop])@Q[:,:stop].T).ravel() if stop else np.zeros(Q.size))
        g=mats[2:]@np.concatenate(rho)/tot
        if report:return e
        return -e+temp*np.log(tot),-g
    out={}
    for jf in ([F(1),F(3,5),F(11,20)] if name=='diamond' else [F(0),F(1,4),F(9,20),F(1,2),F(11,20),F(3,5),F(1)] if name in ['sq','diamond'] else [F(0)]):
        j=float(jf)
        x=np.zeros(len(diff))
        en=valgrad(x,.001,True)
        print('start',j,en,flush=True)
        for t in [2e-3,1e-4,3e-6,1e-7]:
            opt=minimize(valgrad,x,args=(t,),jac=True,method='BFGS',options=dict(gtol=3e-7,maxiter=120))
            x=opt.x
            print(t,opt.nit,valgrad(x,t,True),flush=True)
        den=10**8
        coeff=[round(a*den) for a in x]
        E=valgrad(np.array(coeff)/den,1e-7,True)
        out[str(jf)]=dict(den=den,coeff=coeff,lb=math.floor(E*den)-1,bare=math.floor(en*den)-1)
        with open(name+'.json','w') as f:json.dump(dict(template=template,results=out),f,separators=(',',':'))
if __name__=='__main__':
    for name in sys.argv[1:]:solve(name)
