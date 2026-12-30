"""Exact checker for a lower bound on the kagome Heisenberg ground-state energy per site. Standard library, integers and fractions only.
Statement checked: for the stored cluster C = B + {c}, inverse temperature b, K = sum_w w S.S + (translation/point-group differences), and L on B,
   Tr_c exp(L - b (K - e)) <= exp(L)     (operator inequality on B)
which with S(C) >= S(B) gives e0 >= e.  All rounding is one-sided and charged.  See the report for the proof."""
import sys,json,gzip,hashlib,os
from fractions import Fraction as F
from math import isqrt
from multiprocessing import get_context
P=89;W=192;WB=W//8;ONE=1<<P;HB=1<<(W-1)
class Bad(Exception):pass
def need(ok,msg):
    if not ok:raise Bad(msg)
# ---------- packed signed integer rows: entry j sits at bit W*j ----------
_bias={}
def bias(n):
    if n not in _bias:_bias[n]=int.from_bytes((b'\0'*(WB-1)+b'\x80')*n,'little')
    return _bias[n]
def pack(r):return int.from_bytes(b''.join([(x+HB).to_bytes(WB,'little') for x in r]),'little')-bias(len(r))
def unpack(x,n):
    b=(x+bias(n)).to_bytes(WB*n,'little');f=int.from_bytes
    return [f(b[i:i+WB],'little')-HB for i in range(0,WB*n,WB)]
def unpack_shift(x,n): # floor(entry / 2^P)
    b=(x+bias(n)).to_bytes(WB*n,'little');f=int.from_bytes
    return [(f(b[i:i+WB],'little')-HB)>>P for i in range(0,WB*n,WB)]
_mask={}
def pshift(x,n): # floor(entry / 2^P) without unpacking
    if n not in _mask:_mask[n]=(int.from_bytes(((1<<(W-P))-1).to_bytes(WB,'little')*n,'little'),int.from_bytes((1<<(W-1-P)).to_bytes(WB,'little')*n,'little'))
    m,h=_mask[n];return (((x+bias(n))>>P)&m)-h
CH=96
NP=1;_job=None
def mul_rows(t): # rows t, t+step, ... of the lower triangle of the current product
    A,parts,n,step=_job;out=[]
    for i in range(t,n,step):
        a=A[i];r=[]
        for s,e,R in parts:
            if s>i:break
            t=0
            for x,y in zip(a,R):t+=x*y
            r+=unpack_shift(t,e-s)
        out.append((i,r[:i+1]))
    return out
def mul(A,B): # mirror of the lower triangle of floor(A B / 2^P); A, B lists of rows, B symmetric
    global _job
    n=len(A);parts=[]
    for s in range(0,n,CH):
        e=min(n,s+CH);parts.append((s,e,[pack(r[s:e]) for r in B]))
    if NP>1 and n>=300:
        _job=(A,parts,n,4*NP)
        with get_context('fork').Pool(NP) as pool:got=pool.map(mul_rows,range(4*NP),chunksize=1)
    else:_job=(A,parts,n,1);got=[mul_rows(0)]
    out=[None]*n
    for g in got:
        for i,r in g:need(out[i] is None and len(r)==i+1,'product rows');out[i]=r+[0]*(n-i-1)
    need(all(r is not None for r in out),'product rows')
    for i in range(n):
        for j in range(i):out[j][i]=out[i][j]
    return out
def cholesky(A,shift,name): # A integer symmetric with scale 2^(2P); proves A - shift*I = L L^T + E, E row sums <= shift' ; returns pivots
    n=len(A);R=[pack([(A[i][j]-(shift if i==j else 0)) for j in range(i,n)]) for i in range(n)];E=[0]*n;mn=None
    for j in range(n):
        r=unpack(R[j],n-j);p=r[0];need(p>0,'nonpositive pivot '+name);l=isqrt(p);need(l>0,'zero pivot '+name);mn=l if mn is None or l<mn else mn
        c=[x//l for x in r];c[0]=l;E[j]+=p-l*l
        for k in range(1,n-j):
            t=r[k]-l*c[k];E[j]+=t;E[j+k]+=t
        pc=pack(c)
        for k in range(1,n-j):
            if c[k]:R[j+k]-=c[k]*(pc>>(W*k)) if not (pc>>(W*k-1))&1 else c[k]*((pc>>(W*k))+1)
    need(max(E)<=shift,'residual exceeds shift '+name)
    return n,mn
# ---------- lattice ----------
NNB={(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)}
def d6(p,k):
    u,v=p
    if k>=6:u,v=u+v,-v
    for _ in range(k%6):u,v=-v,u+v
    return u,v
def image_ok(p,q):
    for k in range(12):
        g=[d6(x,k) for x in p];t=(q[0][0]-g[0][0],q[0][1]-g[0][1])
        if t[0]%2==0 and t[1]%2==0 and all((a[0]+t[0],a[1]+t[1])==b for a,b in zip(g,q)):return True
    return False
# ---------- spin coupling paths (Young orthogonal form) ----------
def paths(n):
    cur=[(0,)]
    for _ in range(n):cur=[p+(p[-1]+d,) for p in cur for d in (1,-1) if p[-1]+d>=0]
    out={}
    for p in cur:out.setdefault(p[-1],[]).append(p)
    return {s:sorted(v) for s,v in out.items()}
def swaps(ps,n): # per adjacent swap: list of (row, a, partner, o)   scale 2^P, |errors| < 2
    ix={p:i for i,p in enumerate(ps)};out=[]
    for i in range(n-1):
        t=[]
        for k,p in enumerate(ps):
            j,x,y=p[i],p[i+1],p[i+2]
            if x-j!=y-x:
                a=(-ONE if x>j else ONE)//(j+1)
                if 2*j-x>=0:t.append((k,a,ix[p[:i+1]+(2*j-x,)+p[i+2:]],isqrt((j*(j+2))<<(2*P))//(j+1)))
                else:t.append((k,-ONE,k,0))
        out.append(t)
    return out
def rowop(R,sw,n):
    new={k:pshift(a*R[k]+o*R[q],n) for k,a,q,o in sw}
    for k,v in new.items():R[k]=v
def transpose(R,n):
    M=[unpack(r,n) for r in R];return [pack(c) for c in zip(*M)]
def order_seq(first,n):
    o=first+[i for i in range(n) if i not in first];cur=list(range(n));seq=[]
    for t in range(n):
        k=cur.index(o[t])
        while k>t:cur[k-1],cur[k]=cur[k],cur[k-1];seq.append(k-1);k-=1
    return seq
def norm_inf(M):return max(sum(map(abs,r)) for r in M)
def embed(ps,k,X,sub): # operator on the first k spins; X[r] rows
    n=len(ps);si={r:{p:i for i,p in enumerate(v)} for r,v in sub.items()};g={}
    for i,p in enumerate(ps):g.setdefault((p[k],p[k:]),[]).append((si[p[k]][p[:k+1]],i))
    M=[[0]*n for _ in range(n)]
    for (r,_),v in g.items():
        for a,i in v:
            xr=X[r][a];m=M[i]
            for b,j in v:m[j]=xr[b]
    return M
def expm(M,name): # M integer symmetric scale 2^P, certified M <= 0.  returns matrix and Frobenius error in ulps
    n=len(M);nr=norm_inf(M);k=0
    while nr>>k>=ONE>>3:k+=1
    X=[[x>>k for x in r] for r in M]
    chol=cholesky([[-x<<P for x in r] for r in X],n<<P,name+' sign')  # 2^k X = M - (error) and X <= 0
    X2=mul(X,X);X3=mul(X,X2);X4=mul(X2,X2)
    f=[1]
    for i in range(1,17):f.append(f[-1]*i)
    def comb(i):
        a,b,c,d=(f[i+j] for j in range(4))
        R=[[p//b+q//c+r//d for p,q,r in zip(u,v,w)] for u,v,w in zip(X,X2,X3)]
        for j in range(n):R[j][j]+=ONE//a
        return R
    H=comb(12)
    for i in (8,4,0):
        T=mul(X4,H);C=comb(i);H=[[p+q for p,q in zip(u,v)] for u,v in zip(T,C)]
    # Frobenius errors in ulps with |X|<=1/8: X2: n ; X3: 3/2*(n/8)+n<=2n ; X4: 2n ; comb<= n/2+2n/6+4n<=5n ;
    # Horner step: 3/2*(err_H/4096+ 2*2n)+n+5n <= 12n+err_H/1000 ; truncation x^16/16! < 2^-92 per direction <= n ulps
    err=20*n
    for _ in range(k):
        H=mul(H,H);err=2*err+(err*err>>P)+1+n
    return H,err,k,chol
def load(path):
    with gzip.open(path,'rt') as f:return json.load(f)
def sym(flat,n):
    M=[[0]*n for _ in range(n)];it=iter(flat)
    for i in range(n):
        for j in range(i+1):M[i][j]=M[j][i]=next(it)
    return M
def geometry(c):
    C=[tuple(x) for x in c['sites']];n=len(C);need(len(set(C))==n and all(u%2 or v%2 for u,v in C),'sites')
    z=C[-1];B=C[:-1];need(all((2*z[0]-u,2*z[1]-v) not in C for u,v in B),'half-turn image of B meets C')
    w={}
    for (i,j),x in zip(c['bonds'],c['weights']):
        need((C[j][0]-C[i][0],C[j][1]-C[i][1]) in NNB and x[1]>0,'bond');w[(i,j)]=F(*x)
    need(len(w)==len(c['bonds'])==len(c['weights']) and sum(w.values())==2,'bond weights')
    for o in c['overlaps']:
        p,q=[C[i] for i in o['p']],[C[i] for i in o['q']];need(len(set(p))==len(p)==len(q)==len(set(q)) and image_ok(p,q),'overlap is not a lattice symmetry')
    return C,w
def block_C(arg):
    path,S,mut=arg;c=mutate(load(path),mut);C,w=geometry(c);n=len(C);ps=paths(n)[S];d=len(ps);sw=swaps(ps,n);b=F(*c['b']);e=F(*c['e']);err=F(0);sh=P-c['scale']
    G=[[0]*d for _ in range(d)]
    def add(M,s):
        for r,m in zip(G,M):
            for j,x in enumerate(m):r[j]+=s*x
    sub=paths(n-1);add(embed(ps,n-1,{r:[[x<<sh for x in y] for y in sym(c['L'][str(r)],len(v))] for r,v in sub.items() if abs(r-S)==1},sub),1)
    # bonds: S.S = P/2 - 1/4
    T=[0]*d;den=1
    for (i,j),x in w.items():den=den*x.denominator//__import__('math').gcd(den,x.denominator)
    for (i,j),x in w.items():
        i,j=min(i,j),max(i,j);R=[ONE<<(W*k) for k in range(d)]
        seq=list(range(i,j-1))+[j-1]+list(range(j-2,i-1,-1))
        for k in seq:rowop(R,sw[k],d)
        m=int(x*den);T=[t+m*r for t,r in zip(T,R)];err+=abs(x)*b/2*len(seq)*d*8
    bn,bd=b.numerator,b.denominator
    for r,t in zip(G,T):
        for j,x in enumerate(unpack(t,d)):r[j]-=x*bn//(2*bd*den)
    err+=d
    for i in range(d):G[i][i]+=int((b*(F(1,2)+e))*ONE)
    err+=1
    for o in c['overlaps']:
        k=len(o['p']);sb=paths(k);Z={r:[[x<<sh for x in y] for y in sym(o['Z'][str(r)],len(v))] for r,v in sb.items()}
        M=embed(ps,k,Z,sb);nu=norm_inf(M)>>P;R0=[pack(r) for r in M]
        for side,s in ((o['p'],1),(o['q'],-1)):
            seq=order_seq(side,n)[::-1];R=list(R0)
            if seq:
                for q in seq:rowop(R,sw[q],d)
                R=transpose(R,d)
                for q in seq:rowop(R,sw[q],d)
            add([unpack(r,d) for r in R],s);err+=2*len(seq)*d*(3*(nu+2)+1)
    for i in range(d):
        for j in range(i):x=(G[i][j]+G[j][i])>>1;G[i][j]=G[j][i]=x
    err+=d
    U,eu,k,ch=expm(G,'C%d'%S);err+=(d<<k)
    out={}
    for r in (S-1,S+1):
        ix=[i for i,p in enumerate(ps) if p[n-1]==r]
        if ix:out[r]=[[U[i][j] for j in ix] for i in ix]
    return S,d,out,eu,err,k,ch
def block_B(arg):
    path,r,mut=arg;c=mutate(load(path),mut);n=len(c['sites']);d=len(paths(n-1)[r]);sh=P-c['scale']
    M=[[x<<sh for x in y] for y in sym(c['L'][str(r)],d)];V,ev,k,ch=expm(M,'B%d'%r);return r,d,V,ev,(d<<k),k,ch
def mutate(c,m):
    if m=='e+':c['e']=[c['e'][0]*10**4+c['e'][1],c['e'][1]*10**4]
    elif m=='weight':c['weights'][0]=[-c['weights'][0][0],c['weights'][0][1]]
    elif m=='site':c['sites'][0][0]+=1
    elif m=='image':c['overlaps'][0]['q'][0],c['overlaps'][0]['q'][1]=c['overlaps'][0]['q'][1],c['overlaps'][0]['q'][0]
    elif m=='L':c['L']['1'][0]+=1<<c['scale']
    elif m=='Z':
        for o in c['overlaps']:o['Z']={k:[-x for x in v] for k,v in o['Z'].items()}
    elif m=='b':c['b']=[c['b'][0]*2,c['b'][1]]
    elif m=='Lsign':c['L']={k:[-x for x in v] for k,v in c['L'].items()}
    return c
def algebra_selftest():
    # characters: sum_S (S+1) Tr_S(word) = 2^(cycles) for words of adjacent swaps, plus dimension count
    need(all(sum((s+1)*len(v) for s,v in paths(n).items())==2**n for n in range(1,17)),'dimension')
    n=6
    for word in ([0],[0,1],[0,2],[1,2,3],[0,1,0,3],[4,3,2,1,0],[2,3,2,0,4]):
        cur=list(range(n));
        for k in word:cur[k],cur[k+1]=cur[k+1],cur[k]
        seen=set();cyc=0
        for i in range(n):
            if i not in seen:
                cyc+=1
                while i not in seen:seen.add(i);i=cur[i]
        t=0
        for S,ps in paths(n).items():
            d=len(ps);sw=swaps(ps,n);R=[ONE<<(W*k) for k in range(d)]
            for k in word:rowop(R,sw[k],d)
            t+=(S+1)*sum(unpack(r,d)[i] for i,r in enumerate(R))
        need(abs(t-(ONE<<cyc))<ONE>>60,'character')
def small_block(t):return t[0](t[1])
def big_block(f,a,tx,k):
    global NP
    NP=k
    try:x=f(a)
    except Bad as y:x='rejected: '+str(y)
    tx.send(x);tx.close()
def run(path,procs,mut=None):
    c=mutate(load(path),mut);C,w=geometry(c);n=len(C);need(F(*c['b'])>0 and 0<=c['scale']<=P,'parameters')
    Ss=sorted(paths(n),key=lambda s:-len(paths(n)[s]));rs=sorted(paths(n-1),key=lambda s:-len(paths(n-1)[s]))
    if procs>1: # large blocks: one process each, products split over NP workers; the rest: plain pool
        cx=get_context('fork');jobs=[(block_C,(path,S,mut),len(paths(n)[S])) for S in Ss]+[(block_B,(path,r,mut),len(paths(n-1)[r])) for r in rs]
        big=[(f,a) for f,a,d in jobs if d>=500];small=[(f,a) for f,a,d in jobs if d<500];links=[]
        for f,a in big:
            rx,tx=cx.Pipe(False);q=cx.Process(target=big_block,args=(f,a,tx,max(2,procs//2)));q.start();tx.close();links.append((f,rx,q))
        A=[];BB=[]
        with cx.Pool(max(2,procs//2)) as pool:
            for (f,_),x in zip(small,pool.map(small_block,small,chunksize=1)):(A if f is block_C else BB).append(x)
        for f,rx,q in links:
            x=rx.recv();q.join();need(not isinstance(x,str),x);(A if f is block_C else BB).append(x)
        need(len(A)==len(Ss) and len(BB)==len(rs),'blocks')
    else:A=[block_C((path,S,mut)) for S in Ss];BB=[block_B((path,r,mut)) for r in rs]
    M={};eM={};err=0;piv=0
    for S,d,out,eu,er,k,ch in A:
        err=max(err,er);piv+=ch[0]
        for r,X in out.items():
            Y=M.setdefault(r,[[0]*len(X) for _ in X]);eM[r]=eM.get(r,0)+(S+1)*eu
            for u,v in zip(Y,X):
                for j,x in enumerate(v):u[j]+=(S+1)*x
    errB=0;rows=[]
    for r,d,V,ev,er,k,ch in sorted(BB):
        errB=max(errB,er);piv+=ch[0];tot=(r+1)*ev+eM[r]
        D=[[((r+1)*x-y)<<P for x,y in zip(u,v)] for u,v in zip(V,M[r])]
        for i in range(d):D[i][i]-=tot<<P
        m=cholesky(D,(d*(r+2))<<P,'gap %d'%r);piv+=m[0];rows.append((r,d,m[1]))
    need(len(rows)==len(rs) and {r for r,_,_ in rows}==set(M),'sectors')
    e=F(*c['e'])-F(err+errB+1)/ONE/F(*c['b'])
    return c,C,e,piv,[(S,d,k) for S,d,_,_,_,k,_ in sorted(A,key=lambda t:t[0])],rows,F(err+errB+1)/ONE
def dec(x,n=9): # floor to n decimals
    y=x.numerator*10**n//x.denominator;s='-' if y<0 else '';y=abs(y);return s+str(y//10**n)+'.'+str(y%10**n).zfill(n)
MUT=['e+','weight','site','image','L','Z','b','Lsign']
def one_mutation(a):
    path,m=a
    try:run(path,1,m)
    except Bad as x:return m,str(x)
    return m,None
def main():
    here=os.path.dirname(os.path.abspath(__file__));args=sys.argv[1:];part={'--main':['cert_main14.json.gz'],'--star':['cert_star12.json.gz']}.get(args[0] if args else '');muts=not args or args[0]=='--star';args=part or args;procs=max(1,min(8,(os.cpu_count() or 1)//2))
    names=args or ['cert_star12.json.gz','cert_main14.json.gz']
    algebra_selftest();print('algebra self-test: dimension counts n=1..16 and swap characters OK')
    for nm in names:
        p=os.path.join(here,nm)
        with open(p,'rb') as f:h=hashlib.sha256(f.read()).hexdigest()
        c,C,e,piv,Cs,Bs,er=run(p,procs)
        print(nm,'sha256',h);print('  spins',len(C),'bonds',len(c['bonds']),'overlap identities',len(c['overlaps']),'sizes',[len(o['p']) for o in c['overlaps']],'beta',F(*c['b']))
        print('  cluster blocks (2S, size, squarings)',Cs);print('  gap blocks (2S, size, least integer pivot root)',Bs);print('  strictly positive pivots',piv)
        lo=F(e.numerator*10**9//e.denominator,10**9);need(lo<=e<F(-4386,10000),'range')
        print('  CERTIFIED e0 >=',lo,'=',dec(lo),' (exponent error charge < 2^-%d)'%((1/er).__floor__().bit_length()-1),flush=True)
    if muts:
        with get_context('fork').Pool(procs) as pool:R=pool.map(one_mutation,[(os.path.join(here,'cert_star12.json.gz'),m) for m in MUT],chunksize=1)
        for m,x in R:print('  mutation',m,'rejected:' if x else 'ACCEPTED',x or '')
        need(all(x for _,x in R),'a mutation was accepted');print('mutations rejected',len(R),'of',len(R))
    print('PASS')
if __name__=='__main__':
    try:main()
    except Bad as x:print('FAIL',x);sys.exit(1)
