import sys,pickle,time,numpy as np,scipy.sparse as sp
sys.path.insert(0,'search')
from build import *; import ipm
def rows_to_E(ix,rows,nd,dens):
    r=[0,1];c=[0,nd];v=[1.,1.];f=[1.,dens/2]
    for i,(t,X,q) in enumerate(rows):
        s=max(abs(x) for x in q.values())
        for k,x in q.items(): r.append(i+2);c.append(ix[k]);v.append(x/s)
        f.append(0.)
    return sp.csr_matrix((v,(r,c)),shape=(len(f),len(ix))),np.array(f)
def prune(E,f):
    """drop dependent rows by sparse float elimination"""
    piv={};keep=[]
    for i in range(E.shape[0]):
        d=dict(zip(E.indices[E.indptr[i]:E.indptr[i+1]],E.data[E.indptr[i]:E.indptr[i+1]]))
        while True:
            h=[k for k in d if k in piv]
            if not h: break
            for k in h:
                if k not in d: continue
                x=d[k]
                for q,z in piv[k].items():
                    t=d.get(q,0)-x*z
                    if abs(t)<1e-11: d.pop(q,None)
                    else: d[q]=t
        if not d: continue
        k=max(d,key=lambda q:(abs(d[q])>.3,-q if False else q));s=d[k];piv[k]={q:z/s for q,z in d.items()}
        keep.append(i)
    return keep
def eliminate(E,f):
    """y = y0 + N z from sparse reduced row echelon form"""
    m=E.shape[1];piv={};keep=[]
    for i in range(E.shape[0]):
        d=dict(zip(E.indices[E.indptr[i]:E.indptr[i+1]].tolist(),E.data[E.indptr[i]:E.indptr[i+1]].tolist()));b=f[i]
        for k in [k for k in d if k in piv]:
            x=d.get(k,0)
            if not x: continue
            row,r0=piv[k];b-=x*r0
            for q,z in row.items():
                t=d.get(q,0)-x*z
                if abs(t)<1e-10: d.pop(q,None)
                else: d[q]=t
        d={k:x for k,x in d.items() if k not in piv}
        if not d: continue
        mx=max(abs(x) for x in d.values());k=min((k for k in d if abs(d[k])>.4*mx),key=lambda k:cnt[k]) if (cnt:=np.bincount(E.indices,minlength=m)) is not None else 0
        s=d[k];row={q:z/s for q,z in d.items()};r0=b/s
        for p,(rw,rb) in piv.items():
            x=rw.get(k)
            if x:
                for q,z in row.items():
                    t=rw.get(q,0)-x*z
                    if abs(t)<1e-10: rw.pop(q,None)
                    else: rw[q]=t
                piv[p]=(rw,rb-x*r0)
        piv[k]=(row,r0);keep.append(i)
    free=[k for k in range(m) if k not in piv];pos={k:i for i,k in enumerate(free)}
    r=list(free);c=list(range(len(free)));v=[1.]*len(free);y0=np.zeros(m)
    for p,(rw,rb) in piv.items():
        y0[p]=rb
        for q,z in rw.items():
            if q!=p: r.append(p);c.append(pos[q]);v.append(-z)
    return keep,y0,sp.csr_matrix((v,(r,c)),shape=(m,len(free)))
def go(spec,dens=7/8,U=8,save=None,front=0,fmiss=99,**kw):
    ix,blocks,rows,raw=build(spec,U,True,front,fmiss)
    c,nd=objective(ix,U);E,f=rows_to_E(ix,rows,nd,dens)
    t=time.time();keep,y0,N=eliminate(E,f)
    print('rows',len(keep),'of',E.shape[0],'reduced vars',N.shape[1],'nnz N',N.nnz,'resid',abs(E@y0-f).max(),abs((E@N)).max(),'t',round(time.time()-t,1),flush=True)
    rb=[(a,b,k,(B@N).tocsr(),(B@y0).reshape(k,k)) for a,b,k,B in blocks]
    if save: pickle.dump(dict(ix=ix,rows=rows,keep=keep,raw=raw,X=None,w=None,names=[(b[0],b[1],b[2]) for b in blocks],U=U,dens=dens,blocks=blocks),open(save+'.pre','wb'))
    X,z=ipm.solve2(rb,N.T@c,c@y0,**kw)
    y=y0+N@z
    if save: pickle.dump(dict(ix=ix,rows=rows,keep=keep,raw=raw,X=X,y=y,w=None,names=[(b[0],b[1],b[2]) for b in blocks],U=U,dens=dens,blocks=blocks),open(save,'wb'))
    return c@y,y,ix
