import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, scipy.sparse as sp, scipy.linalg as la, scipy.sparse.linalg as sl, sys, time, pickle, multiprocessing as mp
import sdp2; from geom import d2
pre,mode,TL,out=sys.argv[1],sys.argv[2],float(sys.argv[3]),sys.argv[4]; init=sys.argv[5] if len(sys.argv)>5 else None
RM=int(os.environ.get('RM','14')); K0=int(os.environ.get('K0','4'))
var0,names=pickle.load(open(pre+'.pkl','rb')); S=len(names)
isnn=lambda l:d2(*l[0])==2
sel=[a for a,(t,o,l) in enumerate(var0) if mode=='four' or (t==2 and (mode=='two' or isnn(l)))]
var=[var0[a] for a in sel]; m=len(var); inv=-np.ones(len(var0),int); inv[sel]=range(m)
cl=sorted({(t,l) for t,o,l in var}); ci={x:i for i,x in enumerate(cl)}
C=np.zeros((len(cl),m)); rhs=np.zeros(len(cl))
for a,(t,o,l) in enumerate(var):
  C[ci[t,l],a]=len(o)
  if t==2 and isnn(l): rhs[ci[t,l]]=3
D=[]
for s in range(S):
  z=np.load('%s_%d.npz'%(pre,s)); a=inv[z['a']]; k=a>=0; d=int(z['d']); r=z['r'][k]; D.append((d,sp.csr_matrix((z['v'][k],(a[k]*d+r//d,r%d)),shape=(m*d,d)),r,a[k],z['v'][k]))
def eig(x):
  s,w,v0,k=x; d,_,r,a,v=D[s]; K=np.bincount(r,weights=w[a]*v,minlength=d*d).reshape(d,d)
  e,V=sl.eigsh(K,k=k,which='SA',ncv=max(24,3*k),v0=v0 if v0 is not None and np.linalg.norm(v0)>.5 else None,tol=1e-9); i=np.argsort(e); return e[i],V[:,i]
def red(x):
  s,P=x; d,T,*_=D[s]; r=P.shape[1]; Y=(T@P).reshape(m,d,r); return np.einsum('di,mdj->mij',P,Y,optimize=True)
if __name__=='__main__':
  base={(0,1):.13467571,(0,6):.0817957,(0,12):.0817957,(6,12):.0381414}
  w=np.array([base.get(o[0],0) if t==2 else 0. for t,o,l in var])
  if init: dd=pickle.load(open(init,'rb')); w=np.array([dd.get((t,o[0]),0.) for t,o,l in var])
  w=w+np.linalg.lstsq(C,rhs-C@w,rcond=None)[0]
  print('m',m,'null',m-len(cl),[x[0] for x in D],flush=True)
  cen=w;best=-9;dl=float(os.environ.get('DL','.01')); P,v0,dl=pickle.load(open(out+'.st','rb')) if os.path.exists(out+'.st') and init==out else ([None]*S,[None]*S,dl); T0=time.time(); it=0
  with mp.Pool(4) as pool:
    while time.time()-T0<TL:
      R=pool.map(eig,[(s,w,v0[s],K0) for s in range(S)],chunksize=1); f=[r[0][0] for r in R]; mn=min(f)
      if mn>best:
        rat=(mn-best)/max(1e-12,(t-best)) if it else 1
        best,cen=mn,w; fb=f; pickle.dump({(tt,o[0]):x for (tt,o,l),x in zip(var,w)},open(out,'wb')); dl*=2 if rat>.5 else 1
      else: dl/=2
      for s,(e,V) in enumerate(R):
        v0[s]=V[:,0]; V=V[:,e<mn+.02]
        if V.shape[1]==0: continue
        Q=V if P[s] is None else np.hstack([P[s],V]); q,S_,_=la.svd(Q,full_matrices=False); P[s]=q[:,S_>1e-3]
      if it==0: t=0
      act=[s for s in range(S) if P[s] is not None]
      A=pool.map(red,[(s,P[s]) for s in act],chunksize=1)
      w,t,st=sdp2.solve(A,C,cen,best,dl)
      sz=[a.shape[1] for a in A]
      for s,a in zip(act,A):
        M=np.tensordot(w,a,1)-t*np.eye(a.shape[1]); e,u=la.eigh((M+M.T)/2); k=min(RM,max(1,(e<.03).sum())); P[s]=P[s]@u[:,:k]
      print(it,'%.8f best %.8f model %.8f dl %.5f'%(mn,best,t,dl),st,sz,round(time.time()-T0,1),flush=True); it+=1
      if 'Solved' not in st: w=cen; dl/=2; P=[None if p is None else p[:,:8] for p in P]
      if (t-best<1e-7 and 'Solved' in st) or dl<1e-8: break
  pickle.dump((P,v0,dl),open(out+'.st','wb'))
  print([(names[s],round(float(x),6)) for s,x in enumerate(fb)])
  for (tt,o,l),x in zip(var,cen):
    if tt==2: print(o[0],len(o),d2(*l[0]),'%.7f'%x)
