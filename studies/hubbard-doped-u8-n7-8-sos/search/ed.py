"""Floating-point Lanczos ground energies of small tori at U=8 (sanity comparison only)."""
import sys,time,itertools as it,numpy as np,scipy.sparse as sp
def hop(ns,bonds,k):
    st=[s for s in range(1<<ns) if bin(s).count('1')==k];ix={s:i for i,s in enumerate(st)};r=[];c=[];v=[]
    for s in st:
        for a,b,amp in bonds:
            for p,q in((a,b),(b,a)):
                if s>>q&1 and not s>>p&1:
                    lo,hi=min(p,q),max(p,q);m=(s>>(lo+1))&((1<<(hi-lo-1))-1)
                    r.append(ix[s^(1<<p)^(1<<q)]);c.append(ix[s]);v.append(-amp*(-1)**bin(m).count('1'))
    return st,sp.csr_matrix((np.array(v,np.float32),(r,c)),shape=(len(st),)*2)
def ground(ns,bonds,nu,nd,U=8,its=45):
    su,Hu=hop(ns,bonds,nu);sd,Hd=(su,Hu) if nd==nu else hop(ns,bonds,nd)
    A=np.array([[s>>i&1 for i in range(ns)] for s in su],np.float32);B=np.array([[s>>i&1 for i in range(ns)] for s in sd],np.float32)
    D=(U*(A@B.T)).astype(np.float32);rng=np.random.default_rng(1)
    v=rng.normal(size=D.shape).astype(np.float32);v/=np.linalg.norm(v);w0=np.zeros_like(v);al=[];be=[];t=time.time();last=0
    for i in range(its):
        w=D*v;w+=Hu@v;w+=(Hd@v.T).T
        a=float(np.vdot(v,w));al.append(a);w-=a*v
        if be: w-=be[-1]*w0
        b=float(np.linalg.norm(w));w0=v;v=w/b;be.append(b)
        e=np.linalg.eigvalsh(np.diag(al)+np.diag(be[:-1],1)+np.diag(be[:-1],-1))[0]
        if i%5==4: print(f'  it {i+1} E/N {e/ns:.6f} t {time.time()-t:.0f}',flush=True)
        if abs(e-last)<2e-5*ns/16: break
        last=e
    return e/ns
def torus(L1,L2,shift=0):
    ix=lambda x,y:((x+shift*(y//L2))%L1)+L1*(y%L2)
    return L1*L2,[(ix(x,y),ix(x+1,y),1.) for x in range(L1) for y in range(L2)]+[(ix(x,y),ix(x,y+1),1.) for x in range(L1) for y in range(L2)]
if __name__=='__main__':
    if sys.argv[1]=='8': ns,b=torus(4,2,2);print('8-site sqrt8 torus, periodic, N=7: E/N = %.6f'%ground(ns,b,4,3,its=120))
    if sys.argv[1]=='16': ns,b=torus(4,4);print('4x4 torus, periodic, N=14: E/N = %.5f'%ground(ns,b,7,7))
    if sys.argv[1]=='10':
        b=[(i,(i+d)%10,1.) for i in range(10) for d in (1,7)];e8=ground(10,b,4,4,its=120);e9=ground(10,b,5,4,its=120)
        print('10-site sqrt10 torus, periodic: N=8 E/N = %.6f, N=9 E/N = %.6f, chord at n=7/8: %.6f'%(e8,e9,.25*e8+.75*e9))
