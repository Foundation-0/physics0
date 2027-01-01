import numpy as np, scipy.sparse as sp
def compose(a,b): return tuple(a[x] for x in b)
def sector_bases(G,B,ix,permstate,n,flip=True):
  """projectors onto symmetry sectors. Uses class-function-free approach: pick C3 element c and maximal abelian subgroup."""
  N=len(B); e=tuple(range(n))
  def order(g):
    k=1;h=g
    while h!=e: h=compose(h,g);k+=1
    return k
  inv=[g for g in G if order(g)==2]
  cen=[g for g in inv if all(compose(g,h)==compose(h,g) for h in G)]
  c3=[g for g in G if order(g)==3]
  inve=lambda g:tuple(np.argsort(g))
  ref=[g for g in inv if g not in cen and (not c3 or compose(compose(g,c3[0]),g)==inve(c3[0]))][:1]
  gens=cen[:1]+ref
  def mat(g):
    im=ix[permstate(B,g)]; return sp.csr_matrix((np.ones(N),(im,np.arange(N))),shape=(N,N))
  I=sp.identity(N,format='csr')
  Gs=[mat(g) for g in gens]
  if flip: Gs.append(sp.csr_matrix((np.ones(N),(ix[((1<<n)-1)^B],np.arange(N))),shape=(N,N)))
  cm=mat(c3[0]) if c3 else None
  out=[]
  import itertools
  for sg in itertools.product((1,-1),repeat=len(Gs)):
    Pm=I
    for s,g in zip(sg,Gs): Pm=Pm@(I+s*g)*0.5
    for typ in ((0,1) if c3 else (None,)):
      Q=Pm
      if typ==0: Q=Pm@(I+cm+cm.T)/3
      if typ==1: Q=(Pm@(2*I-cm-cm.T)/3)@Pm
      Q=Q.tocsr(); Q.data[abs(Q.data)<1e-12]=0; Q.eliminate_zeros()
      # orthonormal basis via connected components
      nc,lab=sp.csgraph.connected_components(Q,directed=False)
      order_=np.argsort(lab,kind='stable'); cuts=np.flatnonzero(np.diff(lab[order_]))+1
      R=[];C=[];V=[];k=0
      for comp in np.split(order_,cuts):
        if len(comp)==1 and abs(Q[comp[0],comp[0]])<1e-9: continue
        q=Q[comp][:,comp].toarray(); w,U=np.linalg.eigh((q+q.T)/2)
        for a in np.flatnonzero(w>.5):
          R+=list(comp);C+=[k]*len(comp);V+=list(U[:,a]);k+=1
      if k: out.append(((sg,typ),sp.csr_matrix((V,(R,C)),shape=(N,k))))
  return out,gens,c3[:1]
