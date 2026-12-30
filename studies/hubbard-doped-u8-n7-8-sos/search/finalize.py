"""float solution -> integer certificate (not trusted)."""
import sys,pickle,json,gzip,time
sys.path.insert(0,'search')
from build import *
from run import rows_to_E
import scipy.linalg as sl
from fractions import Fraction as F
def main(tag,out,bits=36):
    t0=time.time()
    import os
    pf=f'search/{tag}.pkl'
    if not os.path.exists(pf) or len(sys.argv)>3: d=pickle.load(open(pf+'.pre','rb'));d['X']=pickle.load(open(f'search/{tag}.x','rb'))
    else: d=pickle.load(open(pf,'rb'))
    spec=[(a,b) for a,b,_ in d['raw']]
    if 'blocks' in d: ix,blocks,rows=d['ix'],d['blocks'],d['rows']
    else:
        ix,blocks,rows,_=build(spec,d['U'],False)
        if ix!=d['ix']: raise SystemExit('index mismatch')
    c,nd=objective(ix,d['U']);E,f=rows_to_E(ix,rows,nd,d['dens']);E=E[d['keep']];f=f[d['keep']]
    X=d['X'];w=np.zeros(E.shape[0]) if d['w'] is None else d['w'];B=[b[3].tocsr() for b in blocks]
    r_=c-sum(b.T@x.ravel() for b,x in zip(B,X));G_=(E@E.T).toarray();G_[np.diag_indices(len(G_))]+=1e-13;w=sl.solve(G_,E@r_,assume_a='pos')
    K=sum((b.T@b) for b in B)+E.T@E
    K=K.toarray();K[np.diag_indices(len(K))]+=1e-12
    LK=sl.cho_factor(K,overwrite_a=True)
    def proj(X,w):
        for _ in range(3):
            rp=c-sum(b.T@x.ravel() for b,x in zip(B,X))-E.T@w
            v=sl.cho_solve(LK,rp);X=[x+(b@v).reshape(x.shape) for x,b in zip(X,B)];w=w+E@v
        X=[(x+x.T)/2 for x in X];rp=c-sum(b.T@x.ravel() for b,x in zip(B,X))-E.T@w
        return X,w,min(np.linalg.eigvalsh(x)[0] for x in X),abs(rp).sum()
    X,w,lm,r1=proj(X,w);print('final: min eig %.2e resid %.1e dual %.9f'%(lm,r1,f@w),round(time.time()-t0,1),flush=True)
    if len(sys.argv)>4:
        Xe=pickle.load(open(sys.argv[4],'rb'));re_=c-sum(b.T@x.ravel() for b,x in zip(B,Xe));we=sl.solve(G_,E@re_,assume_a='pos')
        Xe,we,le,r2=proj(Xe,we);print('inner: min eig %.2e resid %.1e dual %.9f'%(le,r2,f@we),flush=True)
        th=max(0.,-lm)/(le+max(0.,-lm))*1.2+3e-4*0+2e-10/le
        X=[(1-th)*x+th*y for x,y in zip(X,Xe)];w=(1-th)*w+th*we;X,w,lm,r1=proj(X,w)
        print('blend %.2e: min eig %.2e resid %.1e dual %.9f'%(th,lm,r1,f@w),flush=True)
    if lm<=0: X=[x+(1.5*abs(lm)+1e-12)*np.eye(len(x)) for x in X]
    T={(a,ir):t for a,_,tt in d['raw'] for ir,t in tt.items()}
    cb={}
    for (name,ir,k),x in zip(d['names'],X):
        t=T[name,ir].tocsc();nn=np.sqrt(np.asarray(t.multiply(t).sum(0)).ravel())
        C=np.linalg.cholesky(x/np.outer(nn,nn))
        L=[[int(round(z*2**bits)) for z in C[i,:i+1]] for i in range(k)]
        for i in range(k): L[i][i]=max(1,L[i][i])
        V=[[[int(i),int(z)] for i,z in zip(t.indices[t.indptr[j]:t.indptr[j+1]],t.data[t.indptr[j]:t.indptr[j+1]])] for j in range(k)]
        cb.setdefault(name,[]).append(dict(irrep=ir,vectors=V,L=L,D=[1]*k))
    js=lambda o:[[list(un(m)) for m in o[0]],[list(un(m)) for m in o[1]]]
    ward=[];ws=2**(2*bits)
    for i,z in zip(d['keep'],w):
        if i<2: continue
        ty,Xm,q=rows[i-2];s=max(abs(a) for a in q.values());n=int(round(float(z)/s*ws))
        if n: ward.append([ty,js(Xm),n])
    im=d['keep'].index(1);mu=F(int(round(w[im]*2**bits)),2**bits)
    cert=dict(model='square Hubbard t=1',U=d['U'],density=[7,8],mu=[mu.numerator,mu.denominator],ward_scale=ws,ward=ward,
      blocks=[dict(sector=a,ops=[js(o) for o in L],scale=ws,factors=cb[a]) for a,L,_ in d['raw']])
    gzip.GzipFile(out,'wb',mtime=0).write(json.dumps(cert,separators=(',',':')).encode())
    print('wrote',out,round(time.time()-t0,1))
main(sys.argv[1],sys.argv[2])
