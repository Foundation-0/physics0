"""Floating search for sign-definite local square-lattice certificates."""
import json, math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize

def solve(w,h,cut=False,uniform=False):
    sites=[(i,j) for i in range(w) for j in range(h)
           if not (cut and i in (0,w-1) and j in (0,h-1))]
    n=len(sites)
    group=[]
    for a in range(2):
        for b in range(2):
            for t in range(1+(w==h)):
                g=[]
                for x,y in sites:
                    if t: x,y=y,x
                    g.append(sites.index((w-1-x if a else x,h-1-y if b else y)))
                group.append(g)
    bonds=sorted({tuple(sorted({tuple(sorted((g[i],g[j]))) for g in group}))
            for i,(x,y) in enumerate(sites) for j,(z,v) in enumerate(sites)
            if abs(x-z)+abs(y-v)==1})
    states=np.arange(1<<n,dtype=np.int32)
    states=states[np.bitwise_count(states)==n//2]
    reps=states.copy()
    for g in group:
        p=sum(((states>>i)&1)<<j for i,j in enumerate(g))
        reps=np.minimum(reps,p)
        if n%2==0: reps=np.minimum(reps,(1<<n)-1-p)
    base,ids,num=np.unique(reps,return_inverse=True,return_counts=True)
    ix=np.zeros(1<<n,dtype=np.int32)
    ix[states]=ids
    dim=len(base)
    mats=[]
    for bonds1 in bonds:
        a=np.zeros(dim,dtype=int)+len(bonds1)
        row=[np.arange(dim)]
        col=[row[0]]
        val=[]
        for i,j in bonds1:
            off=np.where(((base>>i)^(base>>j))&1)[0]
            a[off]-=2
            row.append(off)
            col.append(ix[base[off]^(1<<i)^(1<<j)])
            val.append(-2*np.sqrt(num[off]/num[col[-1]]))
        mats.append(coo_matrix((np.concatenate([a]+val),(np.concatenate(row),np.concatenate(col))),shape=(dim,dim)).tocsr()/(2*len(bonds1)))
    print(n,dim,[len(bs) for bs in bonds],flush=True)
    v=np.sqrt(num)*np.random.default_rng(5).uniform(.5,1.5,size=dim)
    def fun(z):
        nonlocal v
        p=np.exp(z)/np.exp(z).sum()
        C=sum(a*m for a,m in zip(p,mats))
        e,r=eigsh(C,k=1,which='SA',v0=v,tol=3e-14)
        v=r[:,0]
        grad=np.array([v@(m@v) for m in mats])
        print('%.10f'%e[0],flush=True)
        return -e[0],-p*(grad-e[0])
    z=np.log([len(b) for b in bonds])
    if not uniform:
        z=minimize(fun,z,method='L-BFGS-B',jac=True,options=dict(gtol=2e-9,ftol=1e-13,maxiter=70)).x
    p=np.exp(z)/np.exp(z).sum()
    weights=[round(a*10**9/len(b)) for a,b in zip(p,bonds)] if not uniform else [1]*len(bonds)
    z=np.log([a*len(b) for a,b in zip(weights,bonds)])
    en=-fun(z)[0]
    u=np.abs(v)/np.sqrt(num)
    print('ratio',u.max()/u.min(),flush=True)
    # Refine small components by positive iteration
    V=sum(a*m for a,m in zip(np.exp(z)/np.exp(z).sum(),mats))
    u=np.abs(v)
    for k in range(300):
        u=(.6*u-V@u)/(.6-en)
    print('Collatz',np.min((V@u)/u),flush=True)
    u=u/np.sqrt(num)
    witness=[max(1,round(t*10**23/u.max())) for t in u]
    return dict(w=w,h=h,cut=cut,uniform=uniform,weights=weights,vector=witness)

if __name__=='__main__':
    out=[]
    for x in [(3,2,False,True),(3,2),(3,3,False,True),(3,3),(4,4,False,True),(4,4),(5,5,True)]:
        out.append(solve(*x))
        with open('square.json','w') as f: json.dump(out,f,separators=(',',':'))
