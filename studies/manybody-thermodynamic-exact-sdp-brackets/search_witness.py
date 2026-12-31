"""Search for rational upper witnesses for the finite local spectral minima.
These upper tests do not enter the infinite-volume lower proof."""
from verify_manybody_sdp_exact import *
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

def ground(H):
    w=sorted(H)
    ids={b:i for i,b in enumerate(w)}
    triples=[(i,ids[c],x) for i,b in enumerate(w) for c,x in H[b].items()]
    r,c,v=zip(*triples)
    M=coo_matrix((np.array(v,dtype=float),(r,c)),shape=(len(w),)*2).tocsr()
    if len(w)<=5:
        E,Q=np.linalg.eigh(M.toarray())
    else:
        E,Q=eigsh(M,k=1,which='SA',tol=1e-10,v0=np.random.default_rng(132).normal(size=len(w)))
    psi=Q[:,0]
    return E[0],np.rint((10**9/np.max(abs(psi)))*psi).astype(int).tolist()

def start():
    data={}
    for name in ['sq','kg','tri','diamond']:
        h=read(name)
        n=len(geometry(name)[0])
        for j,res in h['results'].items():
            pair=[]
            for bare in (True,False):
                r=dict(res,coeff=[0]*len(res['coeff'])) if bare else res
                terms,_=spin_terms(name,j,h['template'],r)
                H,_,D=integers(terms,F(0))
                E,v=ground({b:spin_row(b,H,0) for b in range(1<<n) if b.bit_count()==n//2})
                print(name,j,bare,E/D,flush=True)
                pair.append(v)
            data[name+j]=pair
    h=read('hubbard')
    for key,item in h['results'].items():
        kernels,mu=hub_terms(h,int(key.split('@')[0]),item)
        data[key]=[]
        for n in (5,6):
            D=lcm(*(c.denominator for c in kernels[n].values()))
            A={op:int(c*D) for op,c in kernels[n].items() if c}
            e,w=min((lambda p,E,V:(E,[p,V]))(p,*ground({b:fermion_row(b,n,A,0) for b in fock_sector(n,p)[0]}))
                    for p in range(2*n+1))
            print(key,n,e/D,flush=True)
            data[key].append(w)
    with open('witness.json','w') as f:json.dump(data,f,separators=(',',':'))

if __name__=='__main__':start()
