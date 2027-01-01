import numpy as np, scipy.sparse as sp, scipy.linalg as la, clarabel
def solve(blocks,C,cen,best,dl):
  """max t, w=cen+dl*x, |x|<=1, C x=0, t=best+dl*s. block-wise whitening."""
  m=len(cen); q_,r_,pv=la.qr(C.T,mode='economic',pivoting=True); rk=(abs(np.diag(r_))>1e-9).sum(); Cq=q_[:,:rk].T
  cols=abs(C).sum(0)>0
  ra=[sp.hstack([sp.csc_matrix(np.where(abs(Cq)>1e-14,Cq,0)),sp.csc_matrix((rk,1))])]; b=[np.zeros(rk)]; co=[clarabel.ZeroConeT(int(rk))]
  I=sp.identity(m); z=sp.csc_matrix((m,1)); ra+=[sp.hstack([I,z]),sp.hstack([-I,z])]; b+=[np.ones(2*m)]; co.append(clarabel.NonnegativeConeT(2*m))
  for A in blocks:
    r=A.shape[1]; M0=np.tensordot(cen,A,1); M0=(M0+M0.T)/2-best*np.eye(r); e,U=la.eigh(M0); g=1/np.sqrt(np.maximum(e,0)+3*dl); W=U*g
    A1=np.einsum('ai,mab,bj->mij',W,A,W,optimize=True)*dl; A1=(A1+A1.transpose(0,2,1))/2; B0=np.diag(e*g*g); T=np.diag(g*g)*dl
    J,I0=np.tril_indices(r); # upper tri column-stacked: col J,row I0<=J
    sc=np.where(I0==J,1,np.sqrt(2)); X=A1[:,I0,J]*sc
    ra.append(sp.hstack([sp.csc_matrix(-X.T),sp.csc_matrix((T[I0,J]*sc)[:,None])])); b.append(B0[I0,J]*sc); co.append(clarabel.PSDTriangleConeT(r))
  q=np.zeros(m+1); q[-1]=-1; s=clarabel.DefaultSettings(); s.verbose=False; s.max_iter=60; s.tol_gap_abs=s.tol_gap_rel=1e-6; s.tol_feas=1e-8
  sol=clarabel.DefaultSolver(sp.csc_matrix((m+1,m+1)),q,sp.csc_matrix(sp.vstack(ra)),np.concatenate(b),co,s).solve(); x=np.array(sol.x)
  st=str(sol.status)
  if 'Solved' not in st and not (np.all(abs(x[:-1])<1.01) and abs(Cq@x[:-1]).max()<1e-6): x=x*0
  w=cen+dl*np.clip(x[:-1],-1,1); w=w-Cq.T@(Cq@(w-cen)); return w,best+dl*x[-1],st
