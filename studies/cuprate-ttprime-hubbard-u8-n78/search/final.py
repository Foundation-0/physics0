"""float solve -> exact integer certificate (search side, not trusted).  TP_EXACT=p/q final.py tag 'seed expression' bits
The common scale of the certificate is S = 4^bits for even denominators of t' and 5*4^(bits-1) for t' = p/5, so that 4 t' S is an integer."""
import sys,json,gzip,hashlib;from sfprob import *
import scipy.sparse.linalg as sla
from fractions import Fraction as Fr
TPX=Fr(os.environ.get('TP_EXACT','0'));os.environ['TP']=repr(float(TPX))
S_=lambda t:pickle.load(open(TMP+'/'+t+'.seeds','rb'))
f=lambda g,a:(g[0]*a[0]+g[1]*a[1],g[2]*a[0]+g[3]*a[1])
def actS(g,s): return (tuple((f(g,a),f(g,b)) for a,b in s[0]),f(g,s[1]))
def orbits(seeds):
    seen=set();reps=[]
    for s in seeds:
        p=poly(s)
        if not p: continue
        ks=[tuple(sorted(poly(actS(g,s)).items())) for g in G4]
        if ks[0] in seen: continue
        seen.update(ks);reps.append(min((actS(g,s) for g in G4),key=lambda q:(sum(x*x+y*y for ab in q[0] for x,y in ab),q)) if 0 else s)
    return reps
def orbit_cols(reps):
    """columns (a, g): projection of g.rep_a with phi; independent modulo a prime"""
    PR=(1<<61)-1;im=[[poly(actS(g,s)) for g in G4] for s in reps];mulg={}
    M=lambda g,h:(g[0]*h[0]+g[1]*h[2],g[0]*h[1]+g[1]*h[3],g[2]*h[0]+g[3]*h[2],g[2]*h[1]+g[3]*h[3])
    T=[[G4.index(M(g,h)) for h in G4] for g in G4];out={}
    for ir,ph in PHI.items():
        piv={};cols=[]
        for a in range(len(reps)):
            for g in (range(8) if ir=='E' else (0,)):
                full={}
                for g0 in range(8):
                    if ph[g0]:
                        for m,v in im[a][T[g0][g]].items(): full[m]=full.get(m,0)+ph[g0]*v
                w={m:v for m,v in full.items() if v};nn=np.sqrt(sum(v*v for v in w.values())*2/(4 if ir=='E' else 8))
                while w:
                    k=min(w)
                    if k in piv:
                        x=w[k]
                        for m,v in piv[k].items():
                            z=(w.get(m,0)-x*v)%PR
                            if z: w[m]=z
                            else: w.pop(m,None)
                    else:
                        iv=pow(w[k]%PR,-1,PR);piv[k]={m:v*iv%PR for m,v in w.items()};cols.append((a,g,nn));break
        out[ir]=cols
    return out
def main(tag,expr,bits):
    t0=time.time();reps=orbits(eval(expr));C=orbit_cols(reps);print('orbits',len(reps),{k:len(v) for k,v in C.items()},flush=True)
    cols={s:{ir:[(actS(G4[g],reps[a]),nn) for a,g,nn in c] for ir,c in C.items()} for s in (0,1)}
    sf_prepare(tag,None,cols=cols);p=sf_load(tag)
    P_,D_,rc,X,y=sf_solve(p,tol=float(os.environ.get('TOL','3e-6')),tlim=float(os.environ.get('CAP','300')),nth=int(os.environ.get('TH','6')))
    pickle.dump(dict(X=X,y=y,P=P_,D=D_,reps=reps,C=C),open(TMP+'/'+tag+'.fsol','wb'));print('solved P %.8f D %.8f rc %d t %.0f'%(P_,D_,rc,time.time()-t0),flush=True)
    rnd(tag,bits)
def rnd(tag,bits,n=Fr(7,8)):
    t0=time.time();s=pickle.load(open(TMP+'/'+tag+'.fsol','rb'));p=sf_load(tag);X=s['X'];R=p.R;N=p.n
    # dual constraints in free variables except class 0 and the density class
    j0=np.asarray(R[p.kn].todense()).ravel().nonzero()[0][0];keep=np.array([j for j in range(1,R.shape[1]) if j!=j0])
    Rk=R[:,keep];Br=[(b@Rk).tocsr() for b in p.B];used=np.zeros(len(keep),bool)
    for b in Br: used[np.unique(b.indices)]=True
    Br=[b[:,used].tocsr() for b in Br];Rk=Rk[:,used];cr=Rk.T@p.c
    K=np.zeros((Rk.shape[1],)*2)
    for b in Br: K+=(b.T@b).toarray()
    K[np.diag_indices(len(K))]+=1e-13*K.diagonal().max();LK=sl.cho_factor(K,overwrite_a=True)
    eps=0.
    for it_ in range(40):
        for _ in range(3):
            rp=cr-sum(b.T@x.ravel() for b,x in zip(Br,X));v=sl.cho_solve(LK,rp);X=[x+(b@v).reshape(x.shape) for x,b in zip(X,Br)]
        X=[(x+x.T)/2 for x in X];lm=min(np.linalg.eigvalsh(x)[0] for x in X);rp=cr-sum(b.T@x.ravel() for b,x in zip(Br,X))
        print('  projection resid l1 %.1e min eig %.2e'%(np.abs(rp).sum(),lm),flush=True)
        if lm>2e-11: break
        # lift only the eigenvectors below the threshold, block by block
        Y=[]
        for x in X:
            w_,V=np.linalg.eigh(x);q=np.where(w_<2e-10,2e-10-1.9*np.minimum(w_,0),0.);Y.append(x+(V*q)@V.T)
        X=Y
    # integer factors: G_unscaled = X/(nn nn^T) ; phi weight absorbed: identity uses G * sum_k phi(k) Y
    S=5<<(2*bits-2) if TPX.denominator==5 else 1<<(2*bits);rS=float(S)**.5;Ls=[];resid=[Fr(0)]*N;G_int=[]
    for x,nn in zip(X,p.nn):
        C=np.linalg.cholesky(x/np.outer(nn,nn));k=len(C);L=[[int(round(float(C[i,j])*rS)) for j in range(i+1)] for i in range(k)]
        for i in range(k): L[i][i]=max(1,L[i][i])
        Ls.append(L)
    # exact gradient in classes (integers / S)
    ent=np.fromfile(os.path.join(TMP,tag)+'.ent',dtype=np.dtype([('b','i4'),('i','i4'),('j','i4'),('c','i4'),('v0','f8'),('v1','f8')]))
    grad=[0]*N;cache=[{} for _ in Ls]
    pack=[]
    for L in Ls:
        k=len(L);G=np.zeros((k,k),object);A=np.zeros((k,k),object)
        for i in range(k):
            for j in range(i+1): A[i,j]=L[i][j]
        G=A.dot(A.T);pack.append(G)
    for b,i,j,c,v,_ in ent.tolist(): grad[c]+=int(round(v))*pack[b][i,j]*(1 if i==j else 2)
    obj=[0]*N;obj[p.k1]=-4*S;obj[p.kd]=4*S;ox=-4*TPX*S
    if ox.denominator!=1: raise SystemExit('scale')
    obj[p.kx]=int(ox);r=[o-g for o,g in zip(obj,grad)]
    # Ward multipliers on pivot rows
    rows=[];srcs=[]
    for l in open(os.path.join(TMP,tag)+'.row'):
        t=l.split();k=int(t[1]);rows.append({int(t[2+2*i]):int(float(t[3+2*i])) for i in range(k)});srcs.append(tuple(map(int,t[2+2*k:])))
    pv=p.piv;pr=[rows[k] for k in pv[:,1]];pc={c:i for i,c in enumerate(pv[:,0])}
    ri=[];ci=[];vv=[]
    for i,q in enumerate(pr):
        for c,v in q.items():
            if c in pc: ri.append(pc[c]);ci.append(i);vv.append(float(v))
    lu=sla.splu(sp.csc_matrix((vv,(ri,ci)),shape=(len(pr),)*2));w=[0]*len(pr)
    for _ in range(4):
        rhs=np.array([float(Fr(r[c],S)) for c in pv[:,0]]);dw=lu.solve(rhs);sh=1<<60
        for i,z in enumerate(dw):
            q=int(round(z*2**52));q=q*S>>52
            if q:
                w[i]+=q
                for c,v in pr[i].items(): r[c]-=q*v
    mu=r[p.kn];r[p.kn]=0;lam=r[0];np_=[0]+[int(c[0]) for c in p.cls[1:]]
    sl1=sum(abs(z)*(1<<p.cls[c][0]) for c,z in enumerate(r) if c)
    val=Fr(lam,S)+Fr(mu,S)*n-Fr(sl1,S);print('exact bound (own arithmetic) %.12f  slack charge %.2e  mu %.6f  wards %d  t %.1f'%(float(val),float(Fr(sl1,S)),float(Fr(mu,S)),sum(1 for z in w if z),time.time()-t0),flush=True)
    names=list(s['C']);cert=dict(model='2D square t-tprime-U Hubbard, t=1',tprime=[TPX.numerator,TPX.denominator],U=8,density=[7,8],scale=str(S),mu=str(mu),orbits=[[[[*a,*b] for a,b in D],list(r_)] for D,r_ in s['reps']],
      sectors=[[dict(irrep=ir,cols=[[a,g] for a,g,_ in s['C'][ir]],L=[[format(z,'x') for z in q] for q in Ls[5*sec+names.index(ir)]]) for ir in names] for sec in (0,1)],
      ward=[[list(p.cls[srcs[k][0]][1:]),list(srcs[k][1:]),str(z)] for k,z in zip(pv[:,1],w) if z])
    pickle.dump(dict(r=r,w=w,G=pack,Ls=Ls,mu=mu,lam=lam,S=S),open(TMP+'/'+tag+'.int','wb'))
    raw=json.dumps(cert,separators=(',',':')).encode();gzip.GzipFile(HERE+'/../cert_'+tag+'.json.gz','wb',mtime=0).write(raw);print('certificate bytes',len(raw),'gz',os.path.getsize(HERE+'/../cert_'+tag+'.json.gz'),'t %.1f'%(time.time()-t0))
if __name__=='__main__':
    if sys.argv[2]=='round': rnd(sys.argv[1],int(sys.argv[3]))
    else: main(sys.argv[1],sys.argv[2],int(sys.argv[3]))
