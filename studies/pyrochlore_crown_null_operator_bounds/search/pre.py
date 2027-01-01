import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import sys; pk,out=sys.argv[1],sys.argv[2]
import numpy as np, scipy.sparse as sp, pickle, multiprocessing as mp, time
from collections import defaultdict
from spin import *; from sectors import *; from geom import d2
c,G,o2,o4,l2,l4=pickle.load(open(pk,'rb')); n=len(c); B,ix=basis(n); N=len(B); prs,SW=swaps(n,B,ix); pid={p:i for i,p in enumerate(prs)}
cnt=defaultdict(int)
for l in l4: cnt[l]+=1
c2=defaultdict(int)
for l in l2: c2[l]+=1
var=[(2,o,l) for o,l in zip(o2,l2) if d2(*l[0])==2 or c2[l]>1]+[(4,o,l) for o,l in zip(o4,l4) if cnt[l]>1]
secs,_,_=sector_bases(G,B,ix,permstate,n); secs=[s for s in secs if not(s[0][1]==1 and s[0][0][1]==-1)]
def job(s):
  b=secs[s][1].tocsr(); bt=b.T.tocsr(); d=b.shape[1]; R=[];V=[];I=[]
  for a,(t,o,l) in enumerate(var):
    M=0
    for p in o:
      x=b[SW[pid[p]]] if t==2 else b[SW[pid[p[0]]]][SW[pid[p[1]]]]
      M=M+x
    M=(bt@M)
    if t==2: M=.5*M-.25*len(o)*sp.identity(d)
    M=((M+M.T)*.5).tocoo(); k=abs(M.data)>1e-12
    R.append(M.row[k].astype(np.int64)*d+M.col[k]); V.append(M.data[k]); I.append(np.full(k.sum(),a))
  r=np.concatenate(R); D=(r,np.concatenate(I).astype(np.int16),np.concatenate(V))
  np.savez('%s_%d.npz'%(out,s),r=D[0],a=D[1],v=D[2],d=d); return s,d,len(r)
if __name__=='__main__':
  t=time.time(); print(len(var),[x[1].shape[1] for x in secs],flush=True)
  pickle.dump((var,[x[0] for x in secs]),open(out+'.pkl','wb'))
  with mp.Pool(4) as P:
    for r in P.imap_unordered(job,range(len(secs)),chunksize=1): print(r,round(time.time()-t),flush=True)
