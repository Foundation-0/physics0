"""Floating Perron witness on the rectangular torus used in the transfer comparison."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
import json

def solve():
    idx=np.zeros(1<<24,dtype=np.uint16)
    reps=[]
    sizes=[]
    G=[]
    for sy in (1,-1):
        for dy in range(6):
            for sx in (1,-1):
                for dx in range(4):
                    perm=[(sx*(i%4)+dx)%4+4*((sy*(i//4)+dy)%6) for i in range(24)]
                    G.append([[sum(1<<perm[j+i] for j in range(8) if k>>j&1) for k in range(256)] for i in (0,8,16)])
    for x in range(1<<23):
        if x.bit_count()!=12 or idx[x]:continue
        reps.append(x)
        a,b,c=x&255,(x>>8)&255,x>>16
        orbit=set(A[a]+B[b]+C[c] for A,B,C in G)
        orbit.update([0xffffff-y for y in orbit])
        idx[list(orbit)]=len(reps)
        sizes.append(len(orbit))
    print(len(reps),sum(sizes),flush=True)
    reps=np.array(reps)
    sizes=np.array(sizes)
    data=[]
    diag=np.zeros(len(reps))+48
    for i in range(24):
        for j in [(i+4)%24,i+1 if i%4!=3 else i-3]:
            r=np.where(((reps>>i)^(reps>>j))&1)[0]
            diag[r]-=2
            c=idx[reps[r]^(1<<i)^(1<<j)].astype(int)-1
            data.append((r,c,-2*np.sqrt(sizes[r]/sizes[c])))
    data.append((np.arange(len(reps)),np.arange(len(reps)),diag))
    r,c,v=[np.concatenate(x) for x in zip(*data)]
    M=coo_matrix((v,(r,c))).tocsr()/96
    e,V=eigsh(M,k=1,which='SA',tol=1e-14,v0=np.sqrt(sizes))
    z=abs(V[:,0])
    for _ in range(160):z=(.6*z-M@z)/(.6-e[0])
    print(e[0],np.min((M@z)/z),flush=True)
    v=z/np.sqrt(sizes)
    with open('periodic.json','w') as f:json.dump([round(a*10**22/v.max()) for a in v],f)
if __name__=='__main__':solve()
