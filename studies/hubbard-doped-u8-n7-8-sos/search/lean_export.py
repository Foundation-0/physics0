"""float solution -> small integer certificate as Lean literals. usage: tag out.lean bits num den"""
import sys,pickle;sys.path.insert(0,'search')
from build import *
from run import rows_to_E
import scipy.linalg as sl
tag,out,bits=sys.argv[1],sys.argv[2],int(sys.argv[3])
d=pickle.load(open(f'search/{tag}.pkl','rb'));ix,blocks,rows=d['ix'],d['blocks'],d['rows']
c,nd=objective(ix,d['U']);E,f=rows_to_E(ix,rows,nd,d['dens']);E=E[d['keep']];f=f[d['keep']];m=len(ix)
B=[b[3].tocsr() for b in blocks];X=d['X'];r_=c-sum(b.T@x.ravel() for b,x in zip(B,X));G_=(E@E.T).toarray();G_[np.diag_indices(len(G_))]+=1e-13;w=sl.solve(G_,E@r_,assume_a='pos')
K=(sum((b.T@b) for b in B)+E.T@E).toarray();K[np.diag_indices(m)]+=1e-12;LK=sl.cho_factor(K)
for it_ in range(8):
    for _ in range(3):
        rp=c-sum(b.T@x.ravel() for b,x in zip(B,X))-E.T@w;v=sl.cho_solve(LK,rp);X=[x+(b@v).reshape(x.shape) for x,b in zip(X,B)];w=w+E@v
    lm=min(np.linalg.eigvalsh((x+x.T)/2)[0] for x in X)
    if lm>1e-11: break
    X=[(x+x.T)/2+(2*max(0,-lm)+3e-11)*np.eye(len(x)) for x in X]
T={(a,ir):t for a,_,tt in d['raw'] for ir,t in tt.items()}
S=1<<(2*bits);grad=np.zeros(m,object);txt=[];off=1<<(bits+13);wd=bits+14
muls=0
names=[]
for q,((name,ir,k),x,b) in enumerate(zip(d['names'],X,B)):
    t=T[name,ir].tocsc();nn=np.sqrt(np.asarray(t.multiply(t).sum(0)).ravel())
    C=np.linalg.cholesky((x+x.T)/2/np.outer(nn,nn));L=[[int(round(C[i,j]*2**bits)) if j<=i else 0 for j in range(k)] for i in range(k)]
    for i in range(k): L[i][i]=max(1,L[i][i])
    if max(abs(v) for r in L for v in r)>=off: raise SystemExit('width')
    pk=0
    for i in range(k):
        for j in range(k): pk|=(L[i][j]+off)<<(wd*(i*k+j))
    co=b.tocoo();ent=[[] for _ in range(m)]
    for r,a,v in zip(co.row,co.col,co.data):
        i,j=divmod(int(r),k)
        if i>j: continue
        z=v*nn[i]*nn[j];zi=int(round(z))
        if abs(z-zi)>1e-6: raise SystemExit('nonint')
        if zi:
            zi*=(1 if i==j else 2);ent[a].append((j,i,zi))
            Qij=sum(L[i][c_]*L[j][c_] for c_ in range(i+1));grad[a]+=zi*Qij;muls+=k
    while ent and not ent[-1]: ent.pop()
    names.append(f'b{q}')
    fl=[]
    for e in ent:
        for i,j,z in e:
            if not(0<=i<64 and 0<=j<64 and -2048<z<2048): raise SystemExit('field')
            fl.append(1+i+64*j+4096*(z+2048))
        fl.append(0)
    N=0
    for x_ in reversed(fl): N=(N<<24)|x_
    txt.append(f'/-- sector {name}, irrep/spin label {ir}, size {k} -/\ndef b{q} : Block := blk {k} {pk:#x}\n  {len(fl)} {N:#x}')
rs=[];resid=np.array([int(round(z))*S for z in c],object)-grad
for i,z in zip(d['keep'],w):
    if i==0: continue
    if i==1: q=[(nd,16),(0,-7)];mult=int(round(z/16*S))
    else:
        q0=rows[i-2][2];s=max(abs(a) for a in q0.values());q=[(ix[k],int(a)) for k,a in q0.items()];mult=int(round(z/s*S))
    if mult==0: continue
    rs.append(f'({-mult}, ['+', '.join(f'({a}, {b})' for a,b in q)+'])')
    for a,b_ in q: resid[a]-=mult*b_
lb=resid[0]-sum(abs(z) for z in resid[1:])
import fractions
print('m',m,'blocks',len(B),'rows',len(rs),'mults',muls,'bound',float(fractions.Fraction(int(lb),S)),'dual',f@w)
obj='['+', '.join(str(int(round(z))) for z in c)+']'
open(out,'w').write('\n\n'.join(txt)+'\n\ndef cert : Cert where\n  blocks := ['+', '.join(names)+']\n  scale := %d\n  obj := %s\n  rows := [\n   '%(S,obj)+',\n   '.join(rs)+']\n')
