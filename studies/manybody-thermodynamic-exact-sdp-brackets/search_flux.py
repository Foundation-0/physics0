"""Upper tests on the twisted eight-site comparison system only."""
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import eigsh
import json

def trial(p):
    w=np.array([b for b in range(1<<16) if (b&255).bit_count()==4 and (b>>8).bit_count()==p-4])
    idx=np.zeros(65536,dtype=int)
    idx[w]=np.arange(len(w))
    edges=[]
    for x in range(4):
        for y in range(2):
            i=x+4*y
            edges.append((i,(x+1)%4+4*y,1))
            edges.append((i,x+4 if y==0 else (x+2)%4,1-2*y))
    terms=[]
    for i,j,s in edges:
        for m in (0,8):
            a,b=sorted((i+m,j+m))
            mask=(1<<b)-(2<<a)
            row=np.where(((w>>a)^(w>>b))&1)[0]
            col=idx[w[row]^(1<<a)^(1<<b)]
            amp=s*(2*(np.bitwise_count(w[row]&mask).astype(int)%2)-1)
            terms.append((row,col,amp))
    r,c,v=[np.concatenate(a) for a in zip(*terms)]
    T=coo_matrix((v,(r,c)),shape=(len(w),)*2).tocsr()
    D=diags(np.bitwise_count((w>>8)&w).astype(float))
    obj={}
    for u in (0,2,4,8,12):
        e,B=eigsh(T+u*D,k=1,which='SA',v0=np.random.default_rng(73).normal(size=len(w)),tol=1e-11)
        print(p,u,e[0]/8,flush=True)
        obj[str(u)]=np.rint(B[:,0]*(10**8/np.max(abs(B)))).astype(int).tolist()
    return obj

if __name__=='__main__':
    with open('flux.json','w') as f:json.dump({str(p):trial(p) for p in (7,8)},f,separators=(',',':'))
