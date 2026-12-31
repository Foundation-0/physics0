"""Build + load a moment problem; interior point and ADMM solvers (floating point, not trusted)."""
import sys,os,subprocess,time,pickle
import numpy as np,scipy.sparse as sp,scipy.linalg as sl
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ops import *
HERE=os.path.dirname(os.path.abspath(__file__));TMP=os.path.join(HERE,'tmp');os.makedirs(TMP,exist_ok=True)
def prepare(tag,spec,U=8,T=8,maxeom=99,verbose=True):
    """spec: list of (label, kind 'P'/'G', seeds)"""
    t0=time.time();mid={};blocks=[]
    def ref(p): return [(mid.setdefault(m,len(mid)),v) for m,v in p.items()]
    for lab,kind,seeds in spec:
        for ir,cols in columns(seeds).items():
            blocks.append((lab,kind,ir,[(ref(s),ref(f)) for s,f in cols]))
    o=[str(len(mid))]
    for (a,b) in mid: o.append('%d %d '%(len(a),len(b))+' '.join('%d %d %d'%l for l in a+b))
    o.append(str(len(blocks)))
    for lab,kind,ir,c in blocks:
        o.append('%d %d %d'%(kind=='G',4 if ir=='E' else 8,len(c)))
        for s,f in c:
            for w in (s,f): o.append(str(len(w))+' '+' '.join('%d %d'%q for q in w))
    pre=os.path.join(TMP,tag)
    r=subprocess.run([HERE+'/mom',pre,str(U),str(T),str(maxeom)],input='\n'.join(o)+'\n',text=True,capture_output=True)
    if r.returncode: raise SystemExit(r.stderr)
    ncl=sum(1 for _ in open(pre+'.cls'))
    r2=subprocess.run([HERE+'/elim',pre,str(ncl)],text=True,capture_output=True)
    if r2.returncode: raise SystemExit(r2.stderr)
    info=[(lab,kind,ir,len(c)) for lab,kind,ir,c in blocks]
    pickle.dump(dict(info=info,mid=list(mid),blocks=blocks,ncl=ncl,U=U),open(pre+'.pk','wb'))
    if verbose:
        print(tag,r.stderr.strip(),'|',r2.stderr.strip(),'| dims',sum(i[3] for i in info),'max',max(i[3] for i in info),'gram dof',sum(i[3]*(i[3]+1)//2 for i in info),'t %.1f'%(time.time()-t0),flush=True)
def cls_index(pre):
    d={}
    for i,l in enumerate(open(pre+'.cls')):
        v=list(map(int,l.split()));c,a=v[0],v[1];q=[tuple(v[2+3*j:5+3*j]) for j in range(c+a)];d[(tuple(q[:c]),tuple(q[c:]))]=i
    return d
class Prob: pass
def load(tag,mu):
    pre=os.path.join(TMP,tag);d=pickle.load(open(pre+'.pk','rb'));p=Prob();p.d=d;p.mu=mu;n=d['ncl'];p.n=n
    red=np.fromfile(pre+'.red',dtype=np.dtype([('p','i4'),('q','i4'),('v','f8')]))
    pv=np.loadtxt(pre+'.piv',dtype=int,ndmin=2);p.piv=pv
    free=np.ones(n,bool);free[pv[:,0]]=False;free[0]=False;fi=np.flatnonzero(free);pos=np.full(n,-1);pos[fi]=np.arange(len(fi))+1;pos[0]=0
    p.free=fi;R=sp.csr_matrix((np.r_[red['v'],np.ones(len(fi)+1)],(np.r_[red['p'],fi,0],np.r_[pos[red['q']],pos[fi],0])),shape=(n,len(fi)+1));p.R=R
    ent=np.fromfile(pre+'.ent',dtype=np.dtype([('b','i4'),('i','i4'),('j','i4'),('c','i4'),('v0','f8'),('v1','f8')]))
    order=np.argsort(ent['b'],kind='stable');ent=ent[order];st=np.searchsorted(ent['b'],np.arange(len(d['info'])+1))
    p.B=[];p.K=[];p.nn=[]
    for q,(lab,kind,ir,k) in enumerate(d['info']):
        e=ent[st[q]:st[q+1]];nn=np.array([np.sqrt(sum(v*v for _,v in f)) for _,f in d['blocks'][q][3]]);h=4 if ir=='E' else 8
        v=(e['v0']+mu*e['v1'])/(nn[e['i']]*nn[e['j']]);off=e['i']!=e['j']
        # for G blocks (i,j) and (j,i) contributions were both emitted under i<=j with weight 1/2; diagonal weight 1
        r=np.r_[e['i']*k+e['j'],(e['j']*k+e['i'])[off]];c=np.r_[e['c'],e['c'][off]];v=np.r_[v,v[off]]
        p.B.append(sp.csr_matrix((v,(r,c)),shape=(k*k,n)));p.K.append(k);p.nn.append(nn)
    ix=cls_index(pre);p.ix=ix
    from_=lambda *m:ix[m]
    k1=ix[canon((((0,0,0),),((1,0,0),)))];kn=ix[canon((((0,0,0),),((0,0,0),)))];kd=ix[canon((((0,0,0),(0,0,1)),((0,0,0),(0,0,1))))]
    c=np.zeros(n);c[k1]=-8;c[kd]=-d['U'];c[kn]=-2*mu;p.c=c;p.kn=kn;p.k1=k1;p.kd=kd
    return p
def canon(m):
    best=None
    for P in (m,(m[1],m[0])):
        for g in G4:
            u=[(g[0]*x+g[1]*y,g[2]*x+g[3]*y,s) for x,y,s in P[0]];v=[(g[0]*x+g[1]*y,g[2]*x+g[3]*y,s) for x,y,s in P[1]]
            mx=min(q[0] for q in u+v);my=min(q[1] for q in u+v)
            for f in (0,1):
                k=(tuple(sorted((x-mx,y-my,s^f) for x,y,s in u)),tuple(sorted((x-mx,y-my,s^f) for x,y,s in v)))
                if best is None or key(k)<key(best): best=k
    return best
def key(k): return tuple(tuple(x) for x in k[0])+tuple(tuple(x) for x in k[1])
def reduced(p,fixn=None):
    """matrices in free variables; if fixn, density is fixed and mu term dropped from the objective"""
    R=p.R;c=p.c.copy();c0=0.
    if fixn is not None: c[p.kn]=0
    cr=R.T@c;Br=[(b@R).tocsr() for b in p.B]
    if fixn is not None:
        # n_up class = fixn/2 : one more equality; eliminate it
        row=np.asarray(R[p.kn].todense()).ravel();rest=np.flatnonzero(np.abs(row[1:])>1e-12)+1
        if len(rest)!=1 or abs(row[rest[0]]-1)>1e-12 or row[0]: raise SystemExit('density row')
        j=rest[0];m=R.shape[1];T=sp.eye(m,format='lil');T[j,j]=0;T[j,0]=fixn/2;keep=np.r_[0:j,j+1:m];T=T.tocsr()[:,keep]
        cr=T.T@cr;Br=[(b@T).tocsr() for b in Br];p.T=T
    c0=cr[0];G=[np.asarray(b[:,0].todense()).reshape(k,k) for b,k in zip(Br,p.K)];Br=[b[:,1:].tocsr() for b in Br]
    used=np.zeros(Br[0].shape[1],bool)
    for b in Br: used[np.unique(b.indices)]=True
    if (~used).any():
        if np.abs(cr[1:][~used]).max()>1e-12: raise SystemExit('unbounded')
        Br=[b[:,used].tocsr() for b in Br]
    return Br,G,cr[1:][used],c0,used
def ipm_solve(p,fixn=None,**kw):
    sys.path.insert(0,HERE+'/prior');import ipm
    Br,G,c,c0,used=reduced(p,fixn);p.used=used
    off=0. if fixn is not None else p.mu*7/8
    X,z=ipm.solve2([(None,None,k,b,g) for b,k,g in zip(Br,p.K,G)],c,c0,**kw)
    return c0+c@z+off,X,z,(Br,G,c,c0)
import ctypes
def ipm_c(p,fixn=None,tol=3e-5,iters=60,tlim=1e9,nth=5,x0=10.,z0=10.):
    lib=ctypes.CDLL(HERE+'/libipm.so');Br,G,c,c0,used=reduced(p,fixn);p.used=used;off=0. if fixn is not None else p.mu*7/8
    K=np.array(p.K,np.int64);co=[b.tocoo() for b in Br];nz=np.array([len(b.data) for b in co],np.int64)
    rp=np.concatenate([b.row//k for b,k in zip(co,p.K)]).astype(np.int32);rq=np.concatenate([b.row%k for b,k in zip(co,p.K)]).astype(np.int32)
    cl=np.concatenate([b.col for b in co]).astype(np.int32);v=np.concatenate([b.data for b in co]);Gs=np.concatenate([g.ravel() for g in G]);m=len(c)
    z=np.zeros(m);X=np.zeros(int((K**2).sum()));info=np.zeros(2);P=lambda a:a.ctypes.data_as(ctypes.c_void_p);c=np.ascontiguousarray(c,float)
    print('ipm m',m,'nnz',int(nz.sum()),'blocks',len(K),flush=True)
    rc=lib.ipm(ctypes.c_int(len(K)),P(K),P(nz),P(rp),P(rq),P(cl),P(v),P(Gs),ctypes.c_longlong(m),P(c),ctypes.c_double(c0),ctypes.c_double(tol),ctypes.c_int(iters),ctypes.c_double(tlim),ctypes.c_int(nth),ctypes.c_double(x0),ctypes.c_double(z0),P(z),P(X),P(info))
    Xs=[];o=0
    for k in p.K: Xs.append(X[o:o+k*k].reshape(k,k));o+=k*k
    y=np.zeros(p.n)
    zz=np.zeros(len(used));zz[used]=z;full=np.r_[1.,zz]
    if fixn is not None: full=p.T@full
    y=p.R@full
    return info[0]+off,info[1]+off,rc,Xs,y
