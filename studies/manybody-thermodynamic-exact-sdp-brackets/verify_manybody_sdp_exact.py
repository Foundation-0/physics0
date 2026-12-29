"""Integer and rational checker. Only certificate data, never optimizer code, are inputs."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations, product
from functools import lru_cache
from math import comb, gcd, isqrt, lcm
from pathlib import Path
from hashlib import sha256
import json
import sys

ROOT=Path(__file__).resolve().parent
JS=('0','1/4','9/20','1/2','11/20','3/5','1')
US=(0,2,4,8,12)
NS=(F(1),F(7,8))

def require(ok,reason):
    if not ok: raise ValueError(reason)

def reject(x):
    raise ValueError('noninteger JSON number '+x)

def distinct(pairs):
    obj=dict(pairs)
    require(len(pairs)==len(obj),'duplicate property')
    return obj

def read(name):
    return json.loads((ROOT/(name+'.json')).read_bytes(),parse_float=reject,parse_constant=reject,object_pairs_hook=distinct)

def schema(obj,keys):
    require(type(obj) is dict and set(obj)==set(keys.split()),'schema '+keys)

def integer(x):
    require(type(x) is int,'expected integer')
    return x

def val(x):
    if type(x) is int:return F(x)
    require(type(x) is str and str(F(x))==x,'noncanonical rational')
    return F(x)

def emit(*a):
    print(*a,flush=True)

class Receipt:
    """Hash all fraction-free columns. The certificates specify these uniquely."""
    def __init__(self):
        self.h=sha256()
        self.size=self.count=self.rank=0

    def ldl(self,M):
        n=len(M)
        require(n>0 and all(len(row)==n for row in M),'square matrix')
        require(all(M[i][j]==M[j][i] for i in range(n) for j in range(i)),'symmetric')
        G=gcd(*(x for row in M for x in row))
        require(G>0,'zero Gram matrix')
        A=[[v//G for v in row] for row in M]
        self.h.update(f'{n}/{G}:'.encode())
        prev=1
        for k,row in enumerate(A):
            p=row[k]
            require(p>0,'nonpositive LDL pivot '+str(k))
            # prev*A_next + col*col^t = p*A. The LDL contribution is
            # G * col*col^t / (prev*p), col zero-padded above k.
            for v in row[k:]:
                b=v.to_bytes(1+v.bit_length()//8,'little',signed=True)
                self.h.update(len(b).to_bytes(4,'little')+b)
            for i in range(k+1,n):
                a=A[i]
                r=row[i]
                for j in range(i,n):
                    a[j],rem=divmod(p*a[j]-r*row[j],prev)
                    if rem: raise ValueError('LDL reconstruction')
            prev=p
        self.rank+=n
        self.count+=1
        self.size=max(self.size,n)

    def result(self):
        return [self.count,self.rank,self.size,self.h.hexdigest()]

def geometry(name):
    hexagon=[(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
    tips=[(1,1),(-1,2),(-2,1),(-1,-1),(1,-2),(2,-1)]
    if name=='sq':
        return [(x,y) for x,y in product(range(-3,4,2),repeat=2) if abs(x)+abs(y)<=4],4
    if name=='diamond':
        return [(x,y) for x,y in product(range(-2,3),repeat=2) if abs(x)+abs(y)<=2],4
    require(name in ('kg','tri'),'lattice')
    return ([(0,0)] if name=='tri' else [])+hexagon+tips,6

def spatial(X,m):
    R=[X.index((-y,x if m==4 else x+y)) for x,y in X]
    T=[X.index((y,x)) for x,y in X]
    G=[]
    for g in [list(range(len(X))),T]:
        for _ in range(m):
            G.append(tuple(g))
            g=[R[i] for i in g]
    require(len(set(G))==2*m,'point group')
    return G

def translate(op,X,cell):
    v=[X[i] for edge in op for i in edge]
    a,b=[(min(z)//cell)*cell for z in zip(*v)]
    return tuple(sorted(tuple(sorted((X[i][0]-a,X[i][1]-b) for i in e)) for e in op))

def spin_terms(name,j,T,res):
    X,m=geometry(name)
    group=spatial(X,m)
    cell=2 if name=='kg' else 1
    schema(T,'bases fixed differences')
    schema(res,'den lb coeff bare')
    require(integer(res['den'])==10**8,'spin denominator')
    den=res['den']
    require(len(T['differences'])==len(res['coeff']),'coefficient count')
    terms=defaultdict(F)
    def add(orbit,q):
        require(len(orbit)>0,'empty orbit')
        for raw in orbit:
            op=tuple(tuple(integer(i) for i in edge) for edge in raw)
            require(len(op) in (1,2) and all(len(e)==2 and 0<=e[0]<e[1]<len(X) for e in op)
                    and len(set(sum(op,())))==2*len(op) and tuple(sorted(op))==op,'spin support')
            terms[op]+=q/len(orbit)
    schema(T['fixed'],'1 2' if m==4 else '1')
    add(T['fixed']['1'],F(3 if name=='tri' else 2))
    if m==4:add(T['fixed']['2'],2*F(j))
    for (a,b),z in zip(T['differences'],res['coeff']):
        add(a,F(integer(z),den))
        add(b,F(-z,den))
    for op,q in list(terms.items()):
        for g in group:
            v=tuple(sorted(tuple(sorted(g[i] for i in e)) for e in op))
            require(terms.get(v,0)==q,'point-group coefficients')
    rem=defaultdict(F)
    for op,q in terms.items():rem[translate(op,X,cell)]+=q*(3 if name=='kg' else 1)
    step=2 if name=='sq' else 1
    for x,y in product(range(cell),repeat=2):
        if name=='kg' and x==y==0:continue
        for dx,dy in ([(1,0),(0,1),(1,-1)] if m==6 else [(1,0),(0,1),(1,-1),(1,1)]):
            u,v=x+dx*step,y+dy*step
            if name=='kg' and u%2==v%2==0:continue
            q=F(j) if m==4 and dx and dy else F(1)
            rem[translate(((0,1),),[(x,y),(u,v)],cell)]-=q
    require(not any(rem.values()),'nonzero translation sum')
    return {op:q for op,q in terms.items() if q},F(integer(res['lb']),den)

def integers(terms,e):
    coeff={p:x/(4**len(p)) for p,x in terms.items()}
    d=lcm(e.denominator,*(q.denominator for q in coeff.values()))
    return {p:int(q*d) for p,q in coeff.items()},-int(e*d),d

def spin_row(b,h,shift):
    # S.S = swap/2 - I/4. In Pauli units XX+YY flips unlike bits.
    ans=defaultdict(int)
    ans[b]=shift
    for op,x in h.items():
        i,j=op[0]
        a=((b>>i)^(b>>j))&1
        c=x*(1-2*a)
        if len(op)==1:
            ans[b]+=c
            if a:ans[b^(1<<i)^(1<<j)]+=2*x
        else:
            k,l=op[1]
            t=((b>>k)^(b>>l))&1
            ans[b]+=c*(1-2*t)
            if t:ans[b^(1<<k)^(1<<l)]+=2*c
            if a:
                z=b^(1<<i)^(1<<j)
                ans[z]+=2*x*(1-2*t)
                if t:ans[z^(1<<k)^(1<<l)]+=4*x
    return ans

def seeds(n,k):
    words=[]
    for closing in combinations(range(n),k):
        stack=[]
        w={0:1}
        for i in range(n):
            if i not in closing:stack.append(i)
            elif not stack:break
            else:
                j=stack.pop()
                w={b|1<<p:z*sign for b,z in w.items() for p,sign in [(i,1),(j,-1)]}
        else:words.append(w)
    return words

@lru_cache(None)
def symmetry_basis(name,k,data):
    X,m=geometry(name)
    G=spatial(X,m)
    words=seeds(len(X),k)
    # 2*cos(2*pi*r/m), integer for m = 4,6
    phi=[2,0,-2,0] if m==4 else [2,1,-1,-2,-1,1]
    maps=[[sum(1<<p for i,p in enumerate(g) if (b>>i)&1) for b in range(1<<len(X))] for g in G]
    blocks=[]
    total=0
    seen=set()
    for r,s,ids in data:
        require(0<=integer(r)<=m//2 and integer(s) in (1,-1) and (r,s) not in seen,'dihedral index')
        seen.add((r,s))
        dim=1 if r in (0,m//2) else 2
        require(s==1 or dim==1,'duplicate equivalent component')
        total+=dim*len(ids)
        B=[]
        for t in ids:
            require(0<=integer(t)<len(words),'seed index')
            w=words[t]
            v=defaultdict(int)
            for j,g in enumerate(maps):
                coef=phi[(r*j)%m]*(1 if j<m else s)
                if coef:
                    for b,z in w.items():v[g[b]]+=z*coef
            d=gcd(*v.values())
            require(d>0,'null column')
            B.append({b:q//d for b,q in v.items() if q})
        blocks.append(B)
    require(total==comb(len(X),k)-(comb(len(X),k-1) if k else 0),'missing multiplicity')
    return blocks

def packed_gram(B,H):
    # Encode the columns in balanced base 2^w. Triangle inequality bounds
    # every signed digit of B^t H B, so extraction is exact, without carries.
    bound=max(sum(map(abs,row.values())) for row in H.values())
    amp=max(sum(map(abs,v.values())) for v in B)
    bits=2+(bound*amp*amp).bit_length()
    mask=(1<<bits)-1
    half=1<<(bits-1)
    z=defaultdict(int)
    for i,v in enumerate(B):
        for x,a in v.items():z[x]+=a<<(bits*i)
    y={x:sum(a*z.get(j,0) for j,a in H[x].items()) for x in z}
    M=[]
    for v in B:
        q=sum(a*y[j] for j,a in v.items())
        row=[]
        for _ in B:
            a=((q+half)&mask)-half
            row.append(a)
            q=(q-a)>>bits
        require(q==0,'packing overflow')
        M.append(row)
    return M

def spin_check(name,j,T,res):
    h,e=spin_terms(name,j,T,res)
    n=len(geometry(name)[0])
    H,shift,_=integers(h,e)
    rec=Receipt()
    for a in T['bases']:
        require(0<=integer(a[0])<=n//2,'spin sector')
    for k in range(n//2+1):
        data=tuple((r,s,tuple(ids)) for u,r,s,ids in T['bases'] if u==k)
        blocks=symmetry_basis(name,k,data)
        rows={b:spin_row(b,H,shift) for b in range(1<<n) if b.bit_count()==k}
        for B in blocks:rec.ldl(packed_gram(B,rows))
    return e,rec.result()

def hopping(b,i,j,n):
    # Apply c^dagger_r c_s right-to-left. Orbitals ordered by spin then site.
    for offset in (0,n):
        for r,s in ((offset+i,offset+j),(offset+j,offset+i)):
            if b&(1<<s) and not b&(1<<r):
                a=b^(1<<s)
                swaps=(b&((1<<s)-1)).bit_count()+(a&((1<<r)-1)).bit_count()
                yield a|(1<<r),1-2*(swaps%2)

def sites(n):
    return ([(0,0),(1,0),(0,1),(-1,0),(0,-1)] if n==5 else [(i%3,i//3) for i in range(n)])

def hub_terms(h,u,item):
    schema(h,'keys den results')
    schema(item,'mu coeff lower')
    den=integer(h['den'])
    require(den==10**7 and len(h['keys'])==len(item['coeff']) and len(item['lower'])==2,'Hubbard size')
    mu=F(integer(item['mu']),den)
    terms={5:defaultdict(F),6:defaultdict(F)}
    cover=defaultdict(F)
    for (tag,n,edges),a in zip(h['keys'],item['coeff']):
        require(integer(n) in terms and len(edges)>0,'kernel')
        require(tag in ('D0','N0') or (len(tag)==2 and tag[0] in 'TQVBC' and tag[1] in '124'),'operator')
        t=tag[0]
        for raw in edges:
            edge=tuple(integer(i) for i in raw)
            require(len(edge)==(1 if t in 'DN' else 2) and 0<=min(edge)<=max(edge)<n,'edge')
            X=sites(n)
            x,y=X[edge[0]]
            l,r=X[edge[-1]]
            d=tuple(sorted((abs(l-x),abs(r-y))))
            require(d[0]**2+d[1]**2==int(tag[1]),'distance')
            q=F(integer(a),den*len(edges))
            terms[n][t,edge]+=q
            # D4 averaging takes each displacement to a uniform orbit.
            cover[t,d]+=q
    cover['T',(0,1)]+=2
    cover['D',(0,0)]-=u
    cover['N',(0,0)]+=mu
    require(not any(cover.values()),'Hubbard translation sum')
    return terms,mu

@lru_cache(None)
def fock_sector(n,p):
    words=[b for b in range(1<<(2*n)) if (b>>n).bit_count()==p//2 and
           (b%(1<<n)).bit_count()==(p+1)//2]
    X=sites(n)
    generators=[]
    for a in range(3 if p%2==0 else 2):
        g=[]
        for spin in (0,1):
            for x,y in X:
                if a==0:x=(0 if n==5 else 2)-x
                if a==1:y=(0 if n==5 else 1)-y
                g.append(X.index((x,y))+n*(spin^(a==2)))
        generators.append(g)
    def signed(b,g):
        v=0
        sign=1
        for i,j in enumerate(g):
            if b>>i&1:
                sign*=(-1)**((v>>j).bit_count())
                v|=1<<j
        return v,sign
    blocks=[]
    for signs in product((-1,1),repeat=len(generators)):
        B=[]
        for b in words:
            v={b:1}
            for s,g in zip(signs,generators):
                for x,c in list(v.items()):
                    z,h=signed(x,g)
                    v[z]=v.get(z,0)+c*s*h
            if v[b] and min(v)==b:B.append({x:y//v[b] for x,y in v.items()})
        if B:blocks.append(B)
    require(sum(map(len,blocks))==len(words),'Fock completeness')
    return words,blocks,generators,signed

def fermion_row(b,n,terms,shift):
    out=defaultdict(int)
    out[b]=shift
    N=[((b>>i)&1)+((b>>(i+n))&1) for i in range(n)]
    for (t,edge),a in terms.items():
        i,j=edge[0],edge[-1]
        if t=='D':out[b]+=a*(N[i]==2)
        elif t=='N':out[b]+=a*N[i]
        elif t=='V':out[b]+=a*(N[i]-1)*(N[j]-1)
        elif t=='Q':
            for k,s in hopping(b,i,j,n):
                for l,r in hopping(k,i,j,n):out[l]+=s*r*a
        else:
            f=a*(N[i]+N[j]-2)**{'T':0,'C':1,'B':2}[t]
            for k,s in hopping(b,i,j,n):out[k]+=s*f
    return {k:c for k,c in out.items() if c}

def hub_check(h,u,item):
    kernels,mu=hub_terms(h,u,item)
    rec=Receipt()
    for n in (5,6):
        shift=F(-integer(item['lower'][n-5]),h['den'])
        D=lcm(shift.denominator,*(c.denominator for c in kernels[n].values()))
        terms={op:int(c*D) for op,c in kernels[n].items() if c}
        for p in range(2*n+1):
            words,blocks,generators,signed=fock_sector(n,p)
            H={b:fermion_row(b,n,terms,int(D*shift)) for b in words}
            for g in generators:
                perm={b:signed(b,g) for b in words}
                for b,row in H.items():
                    z,s=perm[b]
                    for k,c in row.items():
                        v,r=perm[k]
                        require(H[z].get(v)==c*s*r,'Fock covariance')
            for B in blocks:rec.ldl(packed_gram(B,H))
    return mu,F(sum(item['lower']),h['den']),rec.result()

def trial_vector(words,v):
    require(len(words)==len(v),'trial length')
    psi={w:integer(a) for w,a in zip(words,v)}
    norm=sum(a*a for a in v)
    require(norm>0,'zero trial')
    return psi,norm

def spin_trial(name,j,t):
    schema(t,'sites period v')
    w,h=map(integer,t['period'])
    require(w>=3 and h>=3 and (w%2==h%2==0 or name!='kg'),'period')
    X=[tuple(map(integer,p)) for p in t['sites']]
    n=len(X)
    index={(x%w,y%h):i for i,(x,y) in enumerate(X)}
    require(len(index)==n and set(index)=={(x,y) for x in range(w) for y in range(h)
            if name!='kg' or x%2 or y%2},'trial tiling')
    psi,Z=trial_vector([b for b in range(1<<n) if b.bit_count()*2==n],t['v'])
    moments=[sum((1-2*((b>>i)&1))*a*a for b,a in psi.items()) for i in range(n)]
    E=F(0)
    directions=[(1,0,1),(0,1,1)]+([(1,-1,F(j)),(1,1,F(j))] if name=='sq' else [(1,-1,1)])
    for i,(x,y) in enumerate(X):
        for dx,dy,c in directions:
            p=(x+dx,y+dy)
            k=index.get((p[0]%w,p[1]%h))
            if k is None or not c:continue
            if p==X[k]:
                v=sum(a*(2*psi[b^(1<<i)^(1<<k)]-a if ((b>>i)^(b>>k))&1 else a)
                      for b,a in psi.items())
                E+=F(c)*v/(4*Z)
            else:
                E+=F(c)*moments[i]*moments[k]/(4*Z*Z)
    return E/n

def hub_trial(u,p,v):
    psi,Z=trial_vector([b for b in range(1<<16) if (b>>8).bit_count()==p-4 and
                        (b&255).bit_count()==4],v)
    edges=[(i,j) for i,j in combinations(range(8),2) if abs(i%4-j%4)+abs(i//4-j//4)==1]
    E=0
    for b,a in psi.items():
        E+=u*a*a*((b>>8)&b).bit_count()
        for i,j in edges:
            for c,s in hopping(b,i,j,8):E-=a*psi[c]*s
    return F(E,8*Z)

def free_band(level=16):
    # Outward intervals for cos(2 pi i/K), via the positive half-angle.
    from bisect import bisect_left
    from itertools import accumulate
    Q=10**19
    C=[(Q,Q),(-Q,-Q)]
    for _ in range(level):
        old=C
        n=len(old)
        C=[]
        for i in range(n//2+1):
            l,r=old[i]
            C.append((isqrt(Q*(Q+l)//2),min(Q,isqrt(Q*(Q+r)//2)+1)))
        C+=[(-r,-l) for l,r in C[-2::-1]]
        C+=C[-2:0:-1]
    # The last level also gives cos(pi/K).
    K=1<<level
    require(len(C)==2*K and 0<C[1][0]<Q,'angle enclosure')
    c=F(C[1][0],Q)
    e=sorted(-2*r for l,r in C[::2])
    error=max(4*(r-l) for l,r in C[::2])
    sums=list(accumulate(e,initial=0))
    out={}
    for density in NS:
        count=int(density*K*K/2)
        lo,hi=2*e[0]-1,2*e[-1]
        while hi-lo>1:
            mid=(hi+lo)//2
            j=K
            num=0
            for a in e:
                while j and a+e[j-1]>mid:j-=1
                num+=j
            if num<count:lo=mid
            else:hi=mid
        total=count*hi
        for a in e:
            m=bisect_left(e,hi-a)
            total+=sums[m]+m*(a-hi)
        grid=F(2*total,Q*K*K)
        # Each occupied cell has grid energy at most the lower endpoint + error.
        upper=c*(grid+density*F(error,Q))
        require(upper<0,'free energy sign')
        mu=F(hi,Q)/c
        out[density]=(mu,grid/c-mu*density,upper)
    return out

def square_data(spec):
    if spec is None:
        w,h=4,6
        cut=False
    else:
        schema(spec,'w h cut uniform weights vector')
        w,h,cut=integer(spec['w']),integer(spec['h']),spec['cut']
    X=[(i,j) for i,j in product(range(w),range(h))
       if not (cut and i in (0,w-1) and j in (0,h-1))]
    if spec is None:X.sort(key=lambda p:p[::-1])
    G=set()
    for f,r,s in product(range(1+(w==h)),(-1,1),(-1,1)):
        for dx,dy in (product(range(w),range(h)) if spec is None else
                      [(w-1 if r<0 else 0,h-1 if s<0 else 0)]):
            g=tuple(X.index(((r*(j if f else i)+dx)%w,(s*(i if f else j)+dy)%h)) for i,j in X)
            G.add(g)
    orbits=set()
    for i,(x,y) in enumerate(X):
        for z,t in [(x+1,y),(x,y+1)]:
            q=(z,t) if spec is not None else (z%w,t%h)
            if q not in X:continue
            j=X.index(q)
            orbits.add(tuple(sorted({tuple(sorted([g[i],g[j]])) for g in G})))
    # The periodic weights are uniform even when the axes form two orbits.
    weights=spec['weights'] if spec is not None else [1]*len(orbits)
    require(len(weights)==len(orbits) and all(integer(a)>0 for a in weights),'orbit weights')
    if spec is not None and spec['uniform']:require(set(weights)=={1},'uniform comparison')
    edges=[]
    for orb,a in zip(sorted(orbits),weights):
        for i,j in orb:
            require((sum(X[i])-sum(X[j]))%2==1,'Marshall coloring')
            edges.append((i,j,a))
    return len(X),G,edges

def square_check(spec,vector):
    from array import array
    n,G,edges=square_data(spec)
    full=(1<<n)-1
    maps=[]
    for g in G:
        maps.append([[sum(1<<p for l,p in enumerate(g[k:k+8]) if x>>l&1)
                      for x in range(256)] for k in (0,8,16)])
    index=array('i',[-1])*(1<<n)
    base=[]
    total=0
    x=(1<<(n//2))-1
    while x<=full:
        if index[x]<0:
            a,b,c=x&255,(x>>8)&255,x>>16
            orb={p[a]|q[b]|r[c] for p,q,r in maps}
            if not n%2:orb|={full^t for t in orb}
            for z in orb:index[z]=len(base)
            total+=len(orb)
            base.append(x)
        bit=x&-x
        y=x+bit
        x=y|(((x^y)>>2)//bit)
    require(total==comb(n,n//2) and len(base)==len(vector),'central orbit coverage')
    require(all(integer(v)>0 for v in vector),'positive amplitudes')
    W=sum(a for i,j,a in edges)
    lo,hi=F(1),F(-2)
    for b,u in zip(base,vector):
        z=W*u
        for i,j,a in edges:
            if ((b>>i)^(b>>j))&1:
                k=index[b^(1<<i)^(1<<j)]
                require(k>=0,'missing swap')
                z-=2*a*(u+vector[k])
        q=F(z,2*W*u)
        lo,hi=min(q,lo),max(q,hi)
    # For each unlike edge i,j between configurations x,y, the rank-one
    # column v_y e_x - v_x e_y has weight a/(W*v_x*v_y).
    # Its off-diagonal is -a/W. The positive residual is diagonal.
    den=10**11
    L=F((lo*den-1).__floor__(),den)
    U=F(-(-hi*den).__floor__(),den)
    require(L<lo<=hi<=U and U-L<=F(4,den),'square residual')
    return L,U,len(base)

def upper_test(rows,v):
    psi,Z=trial_vector(sorted(rows),v)
    return F(sum(psi[x]*sum(c*psi[y] for y,c in row.items()) for x,row in rows.items()),Z)

def small_graphs():
    H=geometry('kg')[0]
    graphs={}
    for tag,X in [('triangle',[H[0],H[1],H[6]]),
                  ('bowtie',[H[i] for i in [0,1,6,5,11]]),
                  ('ring',H[:6]),('nine',H[:6]+H[6::2]),
                  ('lozenge',[(0,0),(1,0),(0,1),(1,1)]),('seven',[(0,0)]+H[:6])]:
        terms={}
        for i,(x,y) in enumerate(X):
            for j,(u,v) in enumerate(X[:i]):
                a,b=x-u,y-v
                if a*a+a*b+b*b==1:terms[((j,i),)]=1
        graphs[tag]=len(X),terms
        if tag=='seven':graphs['weighted']=7,{p:(763932 if p[0][0]==0 else 236068) for p in terms}
    return graphs

def small_check():
    graphs=small_graphs()
    d=read('small')
    require(set(graphs)==set(d),'motifs')
    rec=Receipt()
    out={}
    for key,(n,h) in graphs.items():
        x,v=d[key]
        words=[b for b in range(1<<n) if b.bit_count()==n//2]
        H={b:spin_row(b,h,0) for b in words}
        l=F(integer(x),10**6)
        e=upper_test(H,v)
        require(l<=e<=l+F(3,10**6),'motif obstruction')
        rec.ldl([[10**6*H[b].get(c,0)-x*(b==c) for c in words] for b in words])
        for z in ([2,3] if key in ('triangle','ring') else [3] if key in ('seven','lozenge','weighted') else [2]):
            out[key+str(z)]=[l*z/(4*sum(h.values())),e*z/(4*sum(h.values()))]
    return out,rec.result()

def local_witness(name,j,T,r,pair):
    # Direct upper tests on the bare and deformed local minimum. These are
    # ceilings on cluster performance, not infinite-volume variational bounds.
    n=len(geometry(name)[0])
    require(len(pair)==2,'witness count')
    out=[]
    for a,psi in enumerate(pair):
        item=r if a else dict(r,coeff=[0]*len(r['coeff']))
        h,_=spin_terms(name,j,T,item)
        M,_,D=integers(h,F(0))
        H={b:spin_row(b,M,0) for b in range(1<<n) if b.bit_count()==n//2}
        upper=upper_test(H,psi)/D
        estimate=F(integer(r['lb' if a else 'bare']),r['den'])
        require(estimate<=upper<=estimate+F(3,10**8),'spin finite witness')
        out.append(upper)
    return out

def hub_obstruction(h,u,item,wit):
    terms,_=hub_terms(h,u,item)
    require(len(wit)==2,'Hubbard witnesses')
    out=[]
    for n,(p,v) in zip((5,6),wit):
        require(0<=integer(p)<=2*n,'witness sector')
        D=lcm(*(x.denominator for x in terms[n].values()))
        Z={op:int(x*D) for op,x in terms[n].items()}
        E=upper_test({b:fermion_row(b,n,Z,0) for b in fock_sector(n,p)[0]},v)/D
        e=F(item['lower'][n-5],h['den'])
        require(e<=E<=e+F(3,10**7),'Hubbard finite witness')
        out.append(E)
    return sum(out)

def quotient_check(name,j,q):
    w,s,h,v=q
    require(0<=integer(s)<integer(w) and integer(h)>0 and w*h<=20,'quotient dimensions')
    X,m=geometry(name)
    if name=='sq':X=[(x//2,y//2) for x,y in X]
    c=2 if name=='kg' else 1
    def fold(x,y):
        return ((x-y//(c*h)*c*s)%(c*w),y%(c*h))
    require(len(set(fold(*p) for p in X))==len(X),'quotient collision')
    Y=[(x,y) for x,y in product(range(w*c),range(h*c)) if c==1 or x%2 or y%2]
    n=len(Y)
    require(n<=20,'quotient size')
    edges=defaultdict(int)
    for i,(x,y) in enumerate(Y):
        for a,b in ([(1,0),(0,1),(1,-1)] if m==6 else [(1,0),(0,1),(1,-1),(1,1)]):
            p=fold(x+a,y+b)
            if p in Y:
                k=Y.index(p)
                require(i!=k,'self bond')
                edges[((i,k),)]+=int(20*F(j)) if m==4 and a and b else 20
    H={b:spin_row(b,edges,0) for b in range(1<<n) if b.bit_count()==n//2}
    return upper_test(H,v)/(80*n)

def canonical(x):
    return json.dumps(x,sort_keys=True,separators=(',',':'),default=str)

def envelope(u,d,raw):
    # H(u) = (1-u/U') H(0) + (u/U') H(U') for U' >= u.
    choices=[]
    for v in US:
        if v>=u and (u or not v):
            t=F(u,v) if v else F(0)
            m,g=[(1-t)*a+t*b for a,b in zip(raw[0,d],raw[v,d])]
            choices.append((g+m*d,m,g,v))
    return max(choices)

def assemble():
    records={}
    def record(key,*data):
        records[key]=data
        emit(key,canonical(data))
    small,A=small_check()
    record('motifs',small,A)
    items=read('square')
    forms=[(3,2,False),(3,3,False),(4,4,False)]
    require(len(items)==7,'square suite')
    for i,item in enumerate(items):
        w,h,cut=(forms[i//2] if i<6 else (5,5,True))
        require(item['w']==w and item['h']==h and item['cut'] is cut and
                item['uniform'] is (i<6 and i%2==0),'square case')
        record('square'+str(i),*square_check(item,item['vector']))
    periodic=square_check(None,read('periodic'))
    record('periodic',*periodic)
    trials=read('trials')
    schema(trials,'sq tri kg hub')
    schema(trials['sq'],' '.join(JS))
    schema(trials['hub'],'7 8')
    wit=read('witness')
    quot=read('quotient')
    points={'sq':JS,'tri':('0',),'kg':('0',),'diamond':JS[4:]}
    spins={name+j for name,group in points.items() for j in group}
    hubkeys={str(u)+'@'+str(d) for u in US for d in NS}
    require(set(wit)==spins|hubkeys and set(quot)==spins,'witness cases')
    best={'sq0':periodic[0]}
    for name,group in points.items():
        h=read(name)
        schema(h,'results template')
        require(set(h['results'])==set(group),'spin cases')
        for j in group:
            key=name+j
            res=h['results'][j]
            T=h['template']
            l,a=spin_check(name,j,T,res)
            naive,local=local_witness(name,j,T,res,wit[key])
            Q=quotient_check(name,j,quot[key])
            require(l<=local and l<=Q and l>naive,'spin enclosure')
            record(key,l,naive,local,Q,a)
            target=('sq' if name=='diamond' else name)+j
            best[target]=max(l,best.get(target,F(-10)))
        symmetry_basis.cache_clear()
    for key,l in best.items():
        name=key[:2] if key.startswith('sq') else key[:-1]
        j=key[len(name):]
        t=trials[name][j] if name=='sq' else trials[name]
        e=spin_trial(name,j,t)
        require(l<=e<0,'variational spin bracket')
        record('energy'+key,l,e)
    free=free_band()
    raw={}
    for d,(mu,g,e) in free.items():
        raw[0,d]=mu,g
        record('band'+str(d),mu,g,e)
    h=read('hubbard')
    require(set(h['results'])==hubkeys,'Hubbard cases')
    for u in US:
        for d in NS:
            key=str(u)+'@'+str(d)
            item=h['results'][key]
            m,g,a=hub_check(h,u,item)
            ceiling=hub_obstruction(h,u,item,wit[key])
            record('kernel'+key,m,g,g+m*d,ceiling+m*d,a)
            if u:raw[u,d]=m,g
    for u in US:
        for d in NS:
            key=str(u)+'@'+str(d)
            l,m,g,v=envelope(u,d,raw)
            p=int(8*d)
            schema(trials['hub'][str(p)],'0 2 4 8 12')
            product_trial=hub_trial(u,p,trials['hub'][str(p)][str(u)])
            sea=free[d][2]+u*d*d/4
            e=min(product_trial,sea)
            require(g+m*d==l and l<=e<0,'Hubbard bracket')
            record('energy'+key,l,e,m,g,v,product_trial,sea)
    return canonical(records)


def mutation_tests():
    # All cases call the checker logic directly, before file fingerprints.
    from copy import deepcopy
    counts=defaultdict(int)
    def bad(tag,op,*args):
        try:op(*args)
        except ValueError:
            counts[tag]+=1
            return
        raise ValueError('accepted mutation '+tag)
    for txt in ('1.2','NaN','Infinity','-Infinity','{"a":1,"a":0}'):
        bad('syntax',lambda s:json.loads(s,parse_float=reject,parse_constant=reject,
                                       object_pairs_hook=distinct),txt)
    for a in [True,None,'1',[],{}]:bad('syntax',integer,a)
    for A in ([[0]],[[1,2],[2,1]],[[1,2],[1,5]],[[1,1],[1,1]],[[1],[0]],[],[[-1]]):
        bad('LDL',Receipt().ldl,A)
    bad('LDL',Receipt().ldl,[[1,2,1],[2,6,3],[1,3,1]])
    for name in ('sq','diamond','tri','kg'):
        obj=read(name)
        T=obj['template']
        j=next(iter(obj['results']))
        r=obj['results'][j]
        for a,b in [('den',-1),('coeff',r['coeff'][1:]),('lb',False)]:
            bad('spinSchema',spin_terms,name,j,T,{**r,a:b})
        for edge in ([0,0],[0,21],[0,-1]):
            tmp=deepcopy(T)
            tmp['fixed']['1'][0][0]=edge
            bad('spinSupport',spin_terms,name,j,tmp,r)
        for key in T['fixed']:
            tmp=deepcopy(T)
            tmp['fixed'][key][0]=tmp['fixed'][key][1]
            # An omitted coefficient at zero coupling would be immaterial.
            bad('spinCover',spin_terms,name,'1' if key=='2' else j,tmp,r)
        for i in range(len(T['differences'])):
            tmp=deepcopy(T)
            a=tmp['differences'][i][0]
            a[0]=a[1] if len(a)>1 else [[0,1]]
            vals=list(r['coeff'])
            vals[i]=987654321
            bad('spinCover',spin_terms,name,j,tmp,dict(r,coeff=vals))
        bad('spinShift',spin_check,name,j,T,dict(r,lb=10**10))
        bad('spinBasis',spin_check,name,j,dict(T,bases=T['bases'][1:]),r)
        tmp=deepcopy(T)
        tmp['bases'][0][-1][0]=-1
        bad('spinBasis',spin_check,name,j,tmp,r)
        bad('spinBasis',spin_check,name,j,dict(T,bases=T['bases']+[T['bases'][0]]),r)
        bad('quotient',quotient_check,name,j,[1,0,1,[1]])
    a=read('square')[0]
    for x in ([1],[-1]*5,[1,1,1,1,1]):
        bad('Marshall',square_check,a,x)
    bad('Marshall',square_check,dict(a,weights=[1,1,0]),a['vector'])
    bad('Marshall',square_check,dict(a,weights=[1,1,2]),a['vector'])
    h=read('hubbard')
    for key,r in h['results'].items():
        u=int(key.split('@')[0])
        for i in range(len(h['keys'])):
            v=list(r['coeff'])
            v[i]+=1 if i%2 else -1
            bad('CARcover',hub_terms,h,u,dict(r,coeff=v))
        for m in (-1,1):
            bad('charge',hub_terms,h,u,dict(r,mu=r['mu']+m))
        bad('charge',hub_terms,h,u+1,r)
        bad('CARshift',hub_check,h,u,dict(r,lower=[10**9,0]))
    for k in [['T1',6,[[1,1]]],['T2',5,[[0,1]]],['D0',5,[[8]]],['X1',5,[[0,1]]]]:
        tmp=deepcopy(h)
        tmp['keys'][0]=k
        bad('CARsupport',hub_terms,tmp,0,h['results']['0@1'])
    for p in (7,8):bad('trials',hub_trial,4,p,[1])
    for name in ('sq','kg','tri'):
        t=read('trials')[name]
        if name=='sq':t=t['0']
        bad('trials',spin_trial,name,'0',dict(t,sites=t['sites'][:-1]))
        bad('trials',spin_trial,name,'0',dict(t,v=[0]*len(t['v'])))
        bad('trials',spin_trial,name,'0',dict(t,v=t['v'][1:]))
    bad('trials',trial_vector,[1,2],[1,True])
    return dict(counts)

def verify():
    result=assemble()
    require(result==canonical(read('receipts')),'exact energy or factor record mismatch')
    counts=mutation_tests()
    emit('REJECTED',sum(counts.values()),canonical(counts))
    emit('PASS',sha256(result.encode()).hexdigest())

if __name__=='__main__':verify()
