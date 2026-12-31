"""Floating trial search with integer output, including open tile boundary fields."""
import json
from itertools import product
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import eigsh
from fractions import Fraction as F

rng=np.random.default_rng(13)
def ground(H,start=None):
    if start is None:start=rng.normal(size=H.shape[0])
    return eigsh(H,k=1,which='SA',v0=start,tol=2e-8)[1][:,0]

def rounded(v):
    return np.rint(10**6*v/np.max(abs(v))).astype(int).tolist()

def trial(name,j):
    if name=='kg':
        X=[(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1),(1,1),(1,2),(2,1),(3,1),
           (2,-1),(3,-1),(3,0),(4,-1),(3,2),(4,1),(-1,-2),(-1,-1)]
        w,h=6,4
    else:
        w,h=4,4
        X=list(product(range(w),range(h)))
    n=len(X)
    words=np.array([b for b in range(1<<n) if b.bit_count()==n//2])
    ids=np.zeros(1<<n,dtype=int)
    ids[words]=np.arange(len(words))
    Z=np.array([((words>>i)&1)-.5 for i in range(n)])
    bdy=np.zeros((n,n))
    diag=np.zeros(len(words))
    hopping=[]
    for i,(x,y) in enumerate(X):
        steps=[(1,0,1),(0,1,1)]+([(1,-1,j),(1,1,j)] if name=='sq' else [(1,-1,1)])
        for dx,dy,J in steps:
            p=x+dx,y+dy
            if p in X:
                k=X.index(p)
                diag+=J*Z[i]*Z[k]
                off=np.where(Z[i]!=Z[k])[0]
                hopping.append((off,ids[words[off]^(1<<i)^(1<<k)],np.full(len(off),J/2)))
            else:
                for k,(s,t) in enumerate(X):
                    if (p[0]-s)%w==0 and (p[1]-t)%h==0:
                        bdy[i,k]+=J/2
                        bdy[k,i]+=J/2
    r,c,v=[np.concatenate(a) for a in zip(*hopping)]
    H=diags(diag)+coo_matrix((v,(r,c)),shape=(len(words),)*2).tocsr()
    psi=ground(H)
    def energy(v):
        m=Z@(v*v)
        return (v@(H@v)+m@bdy@m)/n
    E=energy(psi)
    for spec in ([(1,1),(1,0)] if name=='sq' else []):
        m=np.array([(-1)**(spec[0]*x+spec[1]*y)*.45 for x,y in X])
        v=None
        for _ in range(13):
            v=ground(H+diags((2*bdy@m)@Z),v)
            m=Z@(v*v)
            if energy(v)<E:psi=v;E=energy(v)
    print(name,j,E,flush=True)
    return dict(sites=X,period=[w,h],v=rounded(psi))

def hub(d):
    n=8
    loc=[i for i in range(256) if i.bit_count()==4]
    states=np.array([i+256*j for j in range(256) if j.bit_count()==d-4 for i in loc])
    m=len(states)
    ids=np.zeros(65536,dtype=int)
    ids[states]=np.arange(m)
    D=np.bitwise_count((states>>8)&states)
    rows=[]
    for i in range(n):
        for a in [1,4]:
            if (a==1 and i%4==3) or i+a>=n:continue
            for k in [i,i+8]:
                off=np.where(((states>>k)^(states>>(k+a)))&1)[0]
                b=states[off]
                sign=2*(np.bitwise_count(b&((1<<(k+a))-(2<<k))).astype(int)%2)-1
                rows.append((off,ids[b^(1<<k)^(1<<(k+a))],sign))
    r,c,v=[np.concatenate(a) for a in zip(*rows)]
    H=coo_matrix((v,(r,c)),shape=(m,m)).tocsr()
    out={}
    for U in [0,2,4,8,12]:
        h=H+diags(U*D.astype(float))
        psi=ground(h)
        out[str(U)]=rounded(psi)
        print('hub',d,U,psi@(h@psi)/8,flush=True)
    return out

if __name__=='__main__':
    obj={'sq':{k:trial('sq',float(F(k))) for k in ['0','1/4','9/20','1/2','11/20','3/5','1']},
         'tri':trial('tri',0),'kg':trial('kg',0),'hub':{str(d):hub(d) for d in [7,8]}}
    with open('trials.json','w') as f:json.dump(obj,f,separators=(',',':'))
