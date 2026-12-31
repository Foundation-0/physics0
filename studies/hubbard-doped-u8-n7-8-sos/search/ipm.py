"""HKM primal-dual interior point with equality rows (floating point, not trusted)."""
import threading;from concurrent.futures import ThreadPoolExecutor
import numpy as np, scipy.linalg as sl, scipy.sparse as sp, time
FREE=1e-4
import os
TOL=float(os.environ.get('TOL','6e-6'));CK=os.environ.get('CK','')
import pickle
NT=int(os.environ.get('NT','3'))
def solve(blocks,c,E,f,iters=60,tol=1e-8,verbose=True,scale=1.0):
    """min c.y over y (y[0]=1 is an equality in E) with M_b(y)=mat(B_b y)>=0"""
    m=len(c);K=[b[2] for b in blocks];B=[b[3].tocsr() for b in blocks];Bt=[b.T.tocsr() for b in B]
    X=[np.eye(k)*10. for k in K];Z=[np.eye(k)*10. for k in K];y=np.zeros(m);w=np.zeros(E.shape[0])
    N=sum(K);Ed=E.toarray();t0=time.time();best=None
    stk=[];used=np.zeros(m,bool)
    for b in B: used[np.unique(b.indices)]=True
    for k,b in zip(K,B):   # F_a stacked as (k*m) x k sparse
        co=b.tocoo();p=co.row//k;q=co.row%k
        stk.append(sp.csr_matrix((co.data,(co.col*k+p,q)),shape=(k*m,k)))
    for itn in range(iters):
        Zi=[];
        for z in Z:
            L=sl.cho_factor(z,lower=True);Zi.append(sl.cho_solve(L,np.eye(len(z))))
        mu=sum(np.vdot(x,z) for x,z in zip(X,Z))/N
        AX=sum(bt@x.ravel() for bt,x in zip(Bt,X))
        rp=c-AX-E.T@w
        Rd=[(b@y).reshape(k,k)-z for b,k,z in zip(B,K,Z)]
        re=f-E@y
        pobj=c@y;dobj=f@w
        ep=abs(rp).max();ed=max(abs(r).max() for r in Rd);ee=abs(re).max()
        if verbose: print(f'{itn:3d} P {pobj:.8f} D {dobj:.8f} mu {mu:.1e} rp {ep:.1e} rd {ed:.1e} re {ee:.1e} t {time.time()-t0:.0f}',flush=True)
        if mu<tol and ep<tol*10 and ed<tol*10: break
        S=np.zeros((m,m))
        for k,b,bt,s,x,zi in zip(K,B,Bt,stk,X,Zi):
            ch=max(1,int(6e7//(k*k)))
            act=np.unique(b.indices)
            for a0 in range(0,len(act),ch):
                a=act[a0:a0+ch]
                rowsel=(a[:,None]*k+np.arange(k)).ravel()
                W=(s[rowsel]@zi)                       # (len(a)*k) x k : F_a Zi
                W=W.reshape(len(a),k,k)
                W=np.matmul(x,W)                      # X F_a Zi
                S[:,a]+=bt@W.reshape(len(a),k*k).T
        S=(S+S.T)/2
        S[np.diag_indices(m)]+=1e-13*max(1,S.diagonal().max()*1e-3)+1e-14*S.diagonal()
        S[np.where(~used)[0],np.where(~used)[0]]+=FREE
        try: LS=sl.cho_factor(S,lower=True,overwrite_a=True,check_finite=False)
        except Exception as e: print('chol fail',e);break
        V=sl.solve_triangular(LS[0],Ed.T,lower=True,check_finite=False)
        T=V.T@V;T[np.diag_indices(len(T))]+=1e-11*T.diagonal().max()*0+1e-12*T.diagonal()+1e-13
        try: LT=sl.cho_factor(T,lower=True,overwrite_a=True,check_finite=False)
        except Exception as e: print('schur fail',e);break
        def step(muv,corr=None):
            R=[]
            for i,(x,zi,rd,z) in enumerate(zip(X,Zi,Rd,Z)):
                q=muv*zi-x-x@rd@zi
                if corr is not None: q-=corr[i]@zi
                R.append((q+q.T)/2)
            g=sum(bt@q.ravel() for bt,q in zip(Bt,R))-rp
            # S dy - E' dw = g ; E dy = re
            u=sl.cho_solve(LS,g);dw=sl.cho_solve(LT,re-E@u)
            dy=u+sl.cho_solve(LS,E.T@dw)
            dZ=[(b@dy).reshape(k,k)+rd for b,k,rd in zip(B,K,Rd)]
            dX=[]
            for i,(x,zi,dz) in enumerate(zip(X,Zi,dZ)):
                q=muv*zi-x-x@dz@zi
                if corr is not None: q-=corr[i]@zi
                dX.append((q+q.T)/2)
            return dX,dy,dZ,dw
        def mx(A,dA):
            a=1.
            for p,d in zip(A,dA):
                L=np.linalg.cholesky(p);q=sl.solve_triangular(L,d,lower=True);q=sl.solve_triangular(L,q.T,lower=True)
                e=np.linalg.eigvalsh((q+q.T)/2)[0]
                if e<0: a=min(a,-1/e)
            return a
        dX,dy,dZ,dw=step(0.)
        ap=mx(X,dX);ad=mx(Z,dZ)
        mua=sum(np.vdot(x+ap*a,z+ad*b) for x,a,z,b in zip(X,dX,Z,dZ))/N
        sg=min(1,max(1e-3,(mua/mu)**2)) if min(ap,ad)>.1 else .5
        dX,dy,dZ,dw=step(sg*mu,[a@b for a,b in zip(dX,dZ)])
        ap=min(1,.95*mx(X,dX));ad=min(1,.95*mx(Z,dZ))
        X=[x+ap*a for x,a in zip(X,dX)];w=w+ap*dw
        Z=[z+ad*a for z,a in zip(Z,dZ)];y=y+ad*dy
        X=[(x+x.T)/2 for x in X];Z=[(z+z.T)/2 for z in Z]
    return X,y,Z,w

def solve2(blocks,c,c0,iters=40,tol=2e-8,verbose=True):
    """min c0+c.z, M_b=G_b+mat(B_b z)>=0 ; dual max c0-sum<G,X>, B'X=c"""
    m=len(c);K=[b[2] for b in blocks];B=[b[3].tocsr() for b in blocks];Bt=[b.T.tocsr() for b in B];G=[b[4] for b in blocks]
    X=[np.eye(k)*10. for k in K];Z=[np.eye(k)*10. for k in K];y=np.zeros(m);N=sum(K);t0=time.time()
    pool=ThreadPoolExecutor(NT)
    act=[np.unique(b.indices) for b in B];act=[np.arange(m) if len(a)>.3*m else a for a in act];stk=[]
    for k,b,a in zip(K,B,act):
        co=b.tocoo();inv=np.zeros(m,int);inv[a]=np.arange(len(a));p=co.row//k;q=co.row%k
        stk.append(sp.csr_matrix((co.data,(inv[co.col]*k+p,q)),shape=(k*len(a),k)))
    Bs=[b[:,a].T.tocsr() for b,a in zip(B,act)]
    for itn in range(iters):
        Zi=[sl.cho_solve(sl.cho_factor(z,lower=True),np.eye(len(z))) for z in Z];Zi=[(z+z.T)/2 for z in Zi]
        mu=sum(np.vdot(x,z) for x,z in zip(X,Z))/N
        rp=c-sum(bt@x.ravel() for bt,x in zip(Bt,X))
        Rd=[g+(b@y).reshape(k,k)-z for g,b,k,z in zip(G,B,K,Z)]
        ep=abs(rp).max();ed=max(abs(r).max() for r in Rd);P=c0+c@y;D=c0-sum(np.vdot(g,x) for g,x in zip(G,X))
        if verbose: print(f'{itn:3d} P {P:.8f} D {D:.8f} mu {mu:.1e} rp {ep:.1e} rd {ed:.1e} t {time.time()-t0:.0f}',flush=True)
        if ed<1e-7 and ep<1e-5 and abs(P-D)<TOL: break
        if itn>=11 and CK: pickle.dump(X,open(CK+'.tmp','wb'));os.replace(CK+'.tmp',CK)
        S=np.zeros((m,m));lock=threading.Lock()
        def asm(q):
            k,b,s_,x,zi,a=K[q],Bs[q],stk[q],X[q],Zi[q],act[q]
            ch=max(1,int(3e7//(k*k)))
            for a0 in range(0,len(a),ch):
                a1=min(len(a),a0+ch)
                W=np.asarray(s_[a0*k:a1*k]@zi).reshape(a1-a0,k,k)
                W=np.matmul(x,W).reshape(a1-a0,k*k)
                R=b[a0:]@np.ascontiguousarray(W.T)
                with lock:
                    if len(a)==m: S[a0:,a0:a1]+=R
                    else: S[np.ix_(a[a0:],a[a0:a1])]+=R
        list(pool.map(asm,sorted(range(len(K)),key=lambda q:-K[q])))
        S=np.asfortranarray(S.T) if False else S
        S[np.diag_indices(m)]*=1+1e-13
        S[np.diag_indices(m)]+=1e-14*S.diagonal().max()
        try: LS=sl.cho_factor(S.T,lower=False,overwrite_a=True,check_finite=False)
        except Exception as e: print('chol fail',e);break
        def step(muv,corr=None):
            R=[muv*zi-x-x@rd@zi-(corr[i]@zi if corr is not None else 0) for i,(x,zi,rd) in enumerate(zip(X,Zi,Rd))]
            g=sum(bt@((q+q.T)/2).ravel() for bt,q in zip(Bt,R))-rp
            dy=sl.cho_solve(LS,g)
            dZ=[(b@dy).reshape(k,k)+rd for b,k,rd in zip(B,K,Rd)]
            dX=[muv*zi-x-x@dz@zi-(corr[i]@zi if corr is not None else 0) for i,(x,zi,dz) in enumerate(zip(X,Zi,dZ))]
            return [(q+q.T)/2 for q in dX],dy,dZ
        def mx(A,dA):
            a=1e9
            for p,d in zip(A,dA):
                L=np.linalg.cholesky(p);q=sl.solve_triangular(L,d,lower=True);q=sl.solve_triangular(L,q.T,lower=True)
                e=np.linalg.eigvalsh((q+q.T)/2)[0]
                if e<0: a=min(a,-1/e)
            return a
        dX,dy,dZ=step(0.);ap=min(1,mx(X,dX));ad=min(1,mx(Z,dZ))
        mua=sum(np.vdot(x+ap*a,z+ad*b) for x,a,z,b in zip(X,dX,Z,dZ))/N
        sg=min(1,max(1e-3,(mua/mu)**2)) if min(ap,ad)>.1 else .5
        dX,dy,dZ=step(sg*mu,[a@b for a,b in zip(dX,dZ)])
        ap=min(1,.95*mx(X,dX));ad=min(1,.95*mx(Z,dZ))
        X=[x+ap*a for x,a in zip(X,dX)];Z=[z+ad*a for z,a in zip(Z,dZ)];y=y+ad*dy
    return X,y
