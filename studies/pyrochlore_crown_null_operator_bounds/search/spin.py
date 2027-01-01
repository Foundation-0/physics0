import numpy as np, itertools
def basis(n,k=None):
  k=n//2 if k is None else k
  a=np.arange(1<<n,dtype=np.int64); pc=np.zeros(1<<n,dtype=np.int8)
  for b in range(n): pc+=((a>>b)&1).astype(np.int8)
  B=a[pc==k]; ix=-np.ones(1<<n,dtype=np.int32); ix[B]=np.arange(len(B)); return B,ix
def permstate(B,p):
  r=np.zeros_like(B)
  for i,pi in enumerate(p): r|=((B>>i)&1)<<pi
  return r
def swaps(n,B,ix):
  out=[];prs=list(itertools.combinations(range(n),2))
  for i,j in prs:
    d=((B>>i)^(B>>j))&1
    out.append(ix[B^(d<<i)^(d<<j)])
  return prs,np.array(out)
