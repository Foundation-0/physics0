"""Sign convention of t' (floating point, independent of the certificates).
H = -t sum_<ij> (c+c + h.c.) - t' sum_<<ij>> (c+c + h.c.) + U sum n n ,  eps(k) = -2t(cos kx+cos ky) - 4t' cos kx cos ky.
1 real-space bond list on L x L tori against eps(k);  2 many-body Fock-space ED against filled one-body levels (U = 0);
3 particle-hole map (c -> (-1)^(x+y) c+) with U = 8;  4 infinite-lattice U = 0 energies at n = 7/8."""
import itertools,sys
import numpy as np
bad=0
def ck(name,ok,info=''):
    global bad;bad+=not ok;print(('ok   ' if ok else 'FAIL ')+name,info)
eps=lambda kx,ky,tp:-2*(np.cos(kx)+np.cos(ky))-4*tp*np.cos(kx)*np.cos(ky)
def bonds(sites,wrap,tp):
    """directed list from the definition: nn -> amplitude -1, diagonal -> -t'"""
    ix={s:i for i,s in enumerate(sites)};h=np.zeros((len(sites),)*2)
    for (x,y),i in ix.items():
        for d,a in [((1,0),-1.),((0,1),-1.),((1,1),-tp),((1,-1),-tp)]:
            j=ix.get(wrap(x+d[0],y+d[1]))
            if j is not None: h[i,j]+=a;h[j,i]+=a
    return h
def fock(h,nu,nd,U):
    """many-body matrix with explicit fermion signs"""
    n=len(h);B=lambda k:[sum(1<<i for i in t) for t in itertools.combinations(range(n),k)]
    def one(b):
        p={m:i for i,m in enumerate(b)};M=np.zeros((len(b),)*2)
        for m in b:
            for i in range(n):
                for j in range(n):
                    if i!=j and h[i,j] and m>>j&1 and not m>>i&1:
                        a=m^1<<j;s=bin(m&(1<<j)-1).count('1')+bin(a&(1<<i)-1).count('1');M[p[a|1<<i],p[m]]+=h[i,j]*(-1)**s
        return M
    u,d=B(nu),B(nd);H=np.kron(one(u),np.eye(len(d)))+np.kron(np.eye(len(u)),one(d))
    return H+np.diag([U*bin(a&b).count('1') for a in u for b in d])
E0=lambda H:np.linalg.eigvalsh(H)[0]
for L in (3,4,5,6):
    for tp in (-.2,-.25,.2):
        s=[(x,y) for x in range(L) for y in range(L)];e=np.sort(np.linalg.eigvalsh(bonds(s,lambda x,y:(x%L,y%L),tp)))
        k=2*np.pi*np.arange(L)/L;f=np.sort(eps(*np.meshgrid(k,k),tp).ravel());g=np.sort(eps(*np.meshgrid(k,k),-tp).ravel())
        ck('torus %dx%d t\'=%+.2f real space = eps(k)'%(L,L,tp),abs(e-f).max()<1e-12,'max diff %.0e ; with flipped t\' it would be %.3f'%(abs(e-f).max(),abs(e-g).max()))
T8=sorted({((x+y)%4,(x-y)%4) for x in range(4) for y in range(4)})
open_=lambda w,h:([(x,y) for y in range(h) for x in range(w)],lambda x,y:(x,y))
# sqrt8 torus: identify by u=x+y, v=x-y mod 4
reps={}
for x in range(4):
    for y in range(4): reps.setdefault(((x+y)%4,(x-y)%4),(x,y))
clusters={'open 2x2':open_(2,2),'open 4x2':open_(4,2),'torus sqrt8':(list(reps.values()),lambda x,y:reps[(x+y)%4,(x-y)%4])}
for nm,(s,w) in clusters.items():
    n=len(s);fl=[(2,1),(2,2)] if n==4 else [(2,1),(2,2)]
    for tp in (-.2,.2):
        h=bonds(s,w,tp);l=np.linalg.eigvalsh(h)
        for nu,nd in fl:
            e=E0(fock(h,nu,nd,0.));ck('%s t\'=%+.2f N=(%d,%d) U=0: many-body ED = filled levels'%(nm,tp,nu,nd),abs(e-l[:nu].sum()-l[:nd].sum())<1e-10,'%.10f'%e)
s,w=clusters['open 2x2']
for tp in (-.2,-.25,.2):
    a=E0(fock(bonds(s,w,tp),2,1,8.));b=E0(fock(bonds(s,w,-tp),2,3,8.));c=E0(fock(bonds(s,w,-tp),2,1,8.))
    ck('2x2 U=8 t\'=%+.2f: E(t\',N=3) = E(-t\',N=5) + U(3-4)'%tp,abs(a-(b-8))<1e-10,'%.8f ; E(-t\',N=3) = %.8f'%(a,c))
def e_free(tp,n=7/8,M=4000):
    k=(np.arange(M)+.5)*np.pi/M;e=np.sort(eps(*np.meshgrid(k,k),tp).ravel());m=int(round(n/2*M*M));return 2*e[:m].sum()/M/M
for tp in (-.25,-.2,0.,.2,.25): print('free fermions, infinite lattice, n=7/8  t\'=%+.2f : e(U=0) = %.7f'%(tp,e_free(tp)))
sys.exit(bad and 1)
