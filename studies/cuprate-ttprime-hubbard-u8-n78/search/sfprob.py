"""spin-free problem set-up: seeds are (D, r) with D a tuple of (s,t) site pairs, operator E_D c_r"""
import sys,os,subprocess,time,pickle
from prob import *
from fam import O,d1,e2,mst,bonds
PHI=dict(A1=[1]*8,A2=[1,1,1,1,-1,-1,-1,-1],B1=[1,-1,1,-1,1,1,-1,-1],B2=[1,-1,1,-1,-1,-1,1,1],E=[g[0] for g in G4])
def poly(sd): return half([s for s,t in sd[0]],[t for s,t in sd[0]],sd[1])
def s1(R2): return [((),r) for r in disk(R2)]
def son(R2): return [(((x,x),),x) for x in disk(R2)]
def s3(W,f): return [(((s,t),),r) for s in W for t in W for r in W if f(s,t,r)]
def three_in(R2,f): return s3(disk(R2),lambda a,b,c:len({a,b,c})==3 and f(a,b,c))
def dbonds(P): return [(a,b) for a,b in it.combinations(P,2) if e2(a,b)==2]
def two(dd,R2): # two-site strings, both sites in the window
    W=disk(R2);return s3(W,lambda a,b,c:len({a,b,c})==2 and all(e2(x,y) in (0,dd) for x in (a,b,c) for y in (a,b,c)))
def three(R2): return s3(disk(R2),lambda a,b,c:len({a,b,c})==3 and mst(a,b,c)<=2)
def s5(prs_): return [(tuple(zip(ss,ts)),r) for b in prs_ for ss in it.combinations_with_replacement(b,2) for ts in it.product(b,repeat=2) for r in b]
def orbit_columns(seeds):
    """independent symmetry-adapted columns: {irrep: [(seed, norm)]}"""
    lab={}
    for s in seeds:
        p=poly(s)
        if p: lab.setdefault(tuple(sorted(p.items())),s)
    out={}
    for ir,c in columns([dict(k) for k in lab]).items(): out[ir]=[(lab[tuple(sorted(s.items()))],np.sqrt(sum(v*v for v in f.values())*2/(4 if ir=='E' else 8))) for s,f in c]
    return out
def sf_prepare(tag,seeds_m,seeds_p=None,T=6,cols=None,verbose=True):
    t0=time.time();cols=cols or {0:orbit_columns(seeds_m),1:orbit_columns(seeds_p or seeds_m)};sid={};blocks=[]
    for sec in (0,1):
        for ir,c in cols[sec].items(): blocks.append((sec,ir,[sid.setdefault(s,len(sid)) for s,_ in c],np.array([n for _,n in c])))
    o=[str(len(sid))]
    for D,r in sid: o.append('%d '%len(D)+' '.join('%d %d %d %d'%(*s,*t) for s,t in D)+' %d %d'%r)
    o.append(str(len(blocks)))
    for sec,ir,c,_ in blocks: o.append('%d '%sec+' '.join(map(str,PHI[ir]))+' %d '%len(c)+' '.join(map(str,c)))
    pre=os.path.join(TMP,tag);r=subprocess.run([HERE+'/sf',pre,str(T)],input='\n'.join(o)+'\n',text=True,capture_output=True)
    if r.returncode: raise SystemExit('sf '+r.stderr)
    ncl=sum(1 for _ in open(pre+'.cls'));r2=subprocess.run([HERE+'/elim',pre,str(ncl)],text=True,capture_output=True)
    if r2.returncode: raise SystemExit(r2.stderr)
    info=[('mp'[s],'P',ir,len(c)) for s,ir,c,_ in blocks];pickle.dump(dict(info=info,seeds=list(sid),blocks=blocks,ncl=ncl,U=8),open(pre+'.pk','wb'))
    if verbose: print(tag,r.stderr.strip(),'|',r2.stderr.strip(),'| dims',sum(i[3] for i in info),[i[3] for i in info],'t %.1f'%(time.time()-t0),flush=True)
def sf_load(tag,n=7/8,U=8,tp=None):
    tp=float(os.environ.get('TP','0')) if tp is None else tp;U=float(os.environ.get('UU',U))
    pre=os.path.join(TMP,tag);d=pickle.load(open(pre+'.pk','rb'));p=Prob();p.d=d;p.mu=0.;N=d['ncl'];p.n=N
    red=np.fromfile(pre+'.red',dtype=np.dtype([('p','i4'),('q','i4'),('v','f8')]));pv=np.loadtxt(pre+'.piv',dtype=int,ndmin=2);p.piv=pv
    free=np.ones(N,bool);free[pv[:,0]]=False;free[0]=False;fi=np.flatnonzero(free);pos=np.full(N,-1);pos[fi]=np.arange(len(fi))+1;pos[0]=0
    p.R=sp.csr_matrix((np.r_[red['v'],np.ones(len(fi)+1)],(np.r_[red['p'],fi,0],np.r_[pos[red['q']],pos[fi],0])),shape=(N,len(fi)+1))
    ent=np.fromfile(pre+'.ent',dtype=np.dtype([('b','i4'),('i','i4'),('j','i4'),('c','i4'),('v0','f8'),('v1','f8')]));ent=ent[np.argsort(ent['b'],kind='stable')];st=np.searchsorted(ent['b'],np.arange(len(d['info'])+1))
    p.B=[];p.K=[];p.nn=[]
    for q,(sec,ir,c,nn) in enumerate(d['blocks']):
        e=ent[st[q]:st[q+1]];k=len(c);v=e['v0']/(nn[e['i']]*nn[e['j']]);off=e['i']!=e['j']
        p.B.append(sp.csr_matrix((np.r_[v,v[off]],(np.r_[e['i']*k+e['j'],(e['j']*k+e['i'])[off]],np.r_[e['c'],e['c'][off]])),shape=(k*k,N)));p.K.append(k);p.nn.append(nn)
    cl=[tuple(map(int,l.split())) for l in open(pre+'.cls')];p.cls=cl;ix={c:i for i,c in enumerate(cl)};p.ix=ix
    p.k1=next(i for i,c in enumerate(cl) if c[0]==1 and abs(c[1]-c[3])+abs(c[2]-c[4])==1);p.kn=ix[(1,0,0,0,0)];p.kd=ix[(2,0,0,0,0,0,0,0,0)]
    p.kx=next(i for i,c in enumerate(cl) if c[0]==1 and abs(c[1]-c[3])==1 and abs(c[2]-c[4])==1)
    c=np.zeros(N);c[p.k1]=-4;c[p.kd]=U/2;c[p.kx]=-4*tp;p.c=c;p.tp=tp;return p
def sf_solve(p,n=float(os.environ.get('NN','0.875')),**kw): return ipm_c(p,2*n,**kw)   # reduced() fixes class kn at fixn/2 = n
