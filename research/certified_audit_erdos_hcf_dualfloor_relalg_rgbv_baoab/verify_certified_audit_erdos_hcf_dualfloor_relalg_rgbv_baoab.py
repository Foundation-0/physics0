"""Independent finite certificates for the mathematical audit."""


from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import gcd, isqrt, comb, lcm, prod, factorial
from collections import Counter
from functools import reduce

def check(condition, label):
    if not condition:
        raise ValueError(label)


# Rank colorings


def verify_words():
    from itertools import groupby

    def longest(a,step=0):
        best = 0
        for d in ([step] if step else range(1,len(a))):
            if 1+(len(a)-1)//d<=best:
                break
            best = max(best,max(len(list(g)) for j in range(d) for _,g in groupby(a[j::d])))
        return best

    def digit_word(a,b,n):
        out = [0]
        while len(out)<n:
            out = [bit for c in out for bit in (a,b)[c]]
        return out[:n]

    mw = digit_word((0,0,1),(1,1,0),81)
    check(len(set(mw[::10]))==len(set(mw[4:77:8]))==1 and longest(mw)==10,'two progressions')
    check(Q(6321,1000)-Q(512,81)==Q(1,81000) and Q(63209,10000)<Q(512,81),'rounding')
    counts = Counter()
    for b in range(2,6):
        for tail in product((0,1),repeat=b-1):
            a = (0,)+tail
            for c in product((0,1),repeat=b):
                comp = all(i!=j for i,j in zip(a,c))
                if not comp and b==5:
                    continue
                counts[comp,0] += 1
                if not any(a) or all(c):
                    continue
                counts[comp,1] += 1
                word = digit_word(a,c,b**2)
                if comp:
                    check(len(set(word[::b+1]))==1,'complementary')
                else:
                    j = next(i for i in range(b) if a[i]==c[i])
                    check(len(set(word[j::b]))==1,'synchronizing digit')
                    k = (15-j)//b
                    check(k+1==len(range(j,16,b)),'offset floor')
                    if b==3 and j>0:
                        check((1<<k,1<<(15//b))==(16,32),'strict offset cost')
    check(tuple(counts[i,j] for i in (True,False) for j in (0,1))==(30,26,154,118),'census')

    def cm(a,b):
        return tuple(b[i] for i in a)

    def monoid(digits):
        one = tuple(range(len(digits[0])))
        M = {one}
        pending = [one]
        while pending:
            a = pending.pop()
            for d in digits:
                b = cm(a,d)
                if b not in M:
                    pending.append(b)
                    M.add(b)
        r = min(len(set(f)) for f in M)
        e = next(f for f in sorted(M) if len(set(f))==r and cm(f,f)==f)
        G = {cm(cm(e,a),e) for a in M}
        orders = []
        for a in G:
            f = e
            for i in range(1,len(G)+1):
                f = cm(f,a)
                if f==e:
                    orders.append(i)
                    break
        check(len(orders)==len(G),'minimal group')
        return lcm(*orders)

    machines = [
        [(1,0),(0,0)], [(0,0,2,2),(1,3,1,3)], [(1,0,2),(0,2,2)],
        [(0,1),(1,0)], [(0,1),(0,1),(1,0)], [(0,0,2,2),(1,3,3,1)],
        [(0,1,2),(1,2,0)], [(1,0,2),(1,2,0)]]
    for digits,want in zip(machines,(1,1,1,2,2,2,3,6)):
        g = monoid(digits)
        check(g==want,'group power')
        if g>=3:
            m = 6 if g==3 else 5
            T = []
            for j in range(1<<m):
                a = tuple(range(3))
                for h in reversed(range(m)):
                    a = cm(a,digits[j>>h&1])
                T.append(a)
            for h in ([g,2,3] if g==6 else [g]):
                powers = []
                for a in T:
                    f = tuple(range(3))
                    for _ in range(h):
                        f = cm(f,a)
                    powers.append(f)
                check((len(set(powers))==1)==(h==g),'copy count')

    def parity(n,s):
        w = bin(n)[2:]
        return sum(w.startswith(s,i) for i in range(len(w)))%2
    for pat in ('10','01'):
        check(parity(0,pat)!=parity(5,pat),'unguarded boundary')
    # Guards separate the sentinel and the two equal, padded blocks.
    for width in range(1,7):
        s = width-1
        for i in range(1,1<<width):
            pat = bin(i)[2:].zfill(width)
            a = 1<<(10+3*s)
            d = (1<<s)*((1<<(5+s))+1)
            check(len({parity(a+j*d,pat) for j in range(32)})==1,'guards')

    # The denominators in the two finite rotation witnesses.
    f0,f1 = 0,1
    for _ in range(9):
        f0,f1 = f1,f0+f1
    check(f0==34 and 41*41-2*29*29==-1,'rotation denominators')
    fib = lambda i:(isqrt(5*i*i)-i)//2
    pell = lambda i:isqrt(2*i*i)
    for fn,n,d,L,short in ((fib,1973,34,47,31),(pell,1392,29,49,36)):
        w = [fn(i+1)-fn(i) for i in range(n+1)]
        check(longest(w,d)==L and longest(w[:1025])==short,'rotation')
        if d==34:
            check(longest(w,10)==4,'step ten')
    for p,want in ((1031,9),(1033,8),(1039,8)):
        check(all(p%j for j in range(2,isqrt(p)+1)),'prime')
        w = [int(pow(i,(p-1)//2,p)==1) for i in range(p)]
        check(longest(w[:1025])==longest(w[:1025],1)==longest(w[1:])==longest(w[1:],1)==want,'quadratic signs')
        # The alleged escape itself extends to a periodic binary automaton.
        for n in range(2*p):
            state = 0
            for bit in bin(n)[2:]:
                state = (2*state+int(bit))%p
            check(w[state]==int(pow(n,(p-1)//2,p)==1),'automatic Legendre')
        check(all(w[(i*d)%p]==(w[i]^w[d]^1) for d in range(1,p) for i in range(1,p)),'dilation')
    a = []
    for i in range(1025):
        size = [1,1]
        for d in range(1,i+1):
            c = a[i-d]
            k = 2
            while i>=k*d and a[i-k*d]==c:
                k += 1
            size[c] = max(size[c],k)
        a.append(int(size[1]<size[0]))
    li = [0,0]
    for i in range(2,1026):
        p = next(j for j in range(2,i+1) if i%j==0)
        li.append(1-li[i//p])
    vals = [longest(a),longest(li[1:])]
    for fn in (lambda n:n.bit_count()%2,lambda n:(n&(n>>1)).bit_count()%2,
               lambda n:((n+1)&-(n+1)).bit_length()%2):
        vals.append(longest([fn(i) for i in range(1025)]))
    check(vals==[9,15,32,21,513],'comparison window')
    bounds = []
    for n in (128,256,512,1024,2048,4096):
        def succeeds(k):
            return 3*k*k*(n//(k-1))<=1<<(k-1)
        bounds.append(next(k for k in range(2,32) if succeeds(k)))
    check(bounds==list(range(14,20)),'local lemma sufficient lengths')
    print('Words: primitive 26 118, rotations 47 49, greedy Liouville TM RS PD',vals,'LLL',bounds)


# Finite planes and incidence spectra


class geo_plane:
    # The digit x represents the residue class of the indeterminate.
    def __init__(self,q):
        p=next(i for i in range(2,q+1) if q%i==0)
        self.q=q
        self.p=p
        rem=q
        while rem%p==0:
            rem//=p
        check(rem==1,'prime power')
        self.n=q*q+q+1
        if q==p:
            self.plus=[[ (a+b)%q for a in range(q)] for b in range(q)]
            self.mul=[[ (a*b)%q for a in range(q)] for b in range(q)]
        else:
            def add(a,b):
                if a==0:return b
                if b==0:return a
                return (a+b)%p+p*add(a//p,b//p)
            self.plus=[[add(a,b) for a in range(q)] for b in range(q)]
            for f in range(p,q):
                shift=[p*i%q for i in range(q)]
                for i in range(q):
                    for _ in range(i*p//q):shift[i]=add(shift[i],f)
                def prod(a,b):
                    if not a or not b:return 0
                    if a%p:return self.plus[b][prod(a-1,b)]
                    return prod(a//p,shift[b])
                self.mul=[[prod(a,b) for a in range(q)] for b in range(q)]
                if all(1 in row for row in self.mul[1:]):break
            check(all(1 in row for row in self.mul[1:]),'field units')
        plus,mul=self.plus,self.mul
        self.neg=[r.index(0) for r in plus]
        self.inv=[0]+[r.index(1) for r in mul[1:]]
        self.minus=[plus[n] for n in self.neg]
        self.coords=[(x,y,1) for y in range(q) for x in range(q)]+[(1,m,0) for m in range(q)]+[(0,1,0)]
        if q>=150:
            class Lines:
                def __getitem__(obj,l):
                    a,b=divmod(l,q)
                    if a==q:return tuple(range(b,q*q,q))+(q*q+q,)
                    if a>q:return tuple(range(q*q,q*q+q+1))
                    return tuple(((a*x+b)%q)*q+x for x in range(q))+(q*q+a,)
            self.lines=Lines()
            class Masks:
                def __init__(obj):
                    obj.U=(1<<(q*q))-1
                    obj.M=[sum(1<<((x*a%q)*q+x) for x in range(q)) for a in range(q)]
                def __getitem__(obj,l):
                    a,b=divmod(l,q)
                    if a>=q:return sum(1<<i for i in self.lines[l])
                    return ((obj.M[a]<<(b*q))&obj.U)|(obj.M[a]>>(q*q-b*q))|(1<<(q*q+a))
            self.masks=Masks()
            return
        self.lines=[tuple(plus[mul[a][x]][b]*q+x for x in range(q))+(q*q+a,) for a in range(q) for b in range(q)]
        self.lines.extend(tuple(range(b,q*q,q))+(q*q+q,) for b in range(q))
        self.lines.append(tuple(range(q*q,q*q+q+1)))
        self.masks=[sum(1<<i for i in line) for line in self.lines]
    def line(self,i,j):
        q=self.q
        x,y,z=self.coords[i]
        u,v,w=self.coords[j]
        if not w and not z:return self.n-1
        if not z:x,y,z,u,v,w=u,v,w,x,y,z
        if not w:
            if not u:return q*q+x
            a=v
        else:
            if u==x:return q*q+x
            a=self.mul[self.inv[self.minus[x][u]]][self.minus[y][v]]
        return a*q+self.minus[self.mul[a][x]][y]


def geo_bound(G):
    from itertools import combinations
    q=G.q
    V=range(G.n)
    F=(q*q,G.n-1,0,q+1)
    lines=[[G.masks[G.line(i,j)] if i!=j else 0 for j in V] for i in V]
    U=(1<<G.n)-1
    def live(s):
        b=U
        for i,j in combinations(s,2):b&=~lines[i][j]
        return b
    def ids(b):
        while b:
            i=b&-b
            yield i.bit_length()-1
            b^=i
    mul,plus,neg,inv=G.mul,G.plus,G.neg,G.inv
    def cr(a,b):
        return tuple(plus[mul[a[j]][b[k]]][neg[mul[a[k]][b[j]]]] for j,k in ((1,2),(2,0),(0,1)))
    def dot(a,b):
        return plus[plus[mul[a[0]][b[0]]][mul[a[1]][b[1]]]][mul[a[2]][b[2]]]
    def frame(s,points):
        a,b,c,d=[G.coords[i] for i in s]
        def scale(v):
            return [mul[inv[dot(v,d)]][i] for i in v]
        x,y,z=map(scale,(cr(b,c),cr(c,a),cr(a,b)))
        w=[0]*G.n
        for i in points:
            p=G.coords[i]
            l=inv[dot(z,p)]
            w[i]=mul[dot(x,p)][l]+q*mul[dot(y,p)][l]
        return w
    P=list(ids(live(F)))
    gen=[]
    for j in range(3):
        f=list(F)
        f[j],f[j+1]=f[j+1],f[j]
        gen.append(frame(f,P))
    def frob(v):
        w=mul[v][v]
        return mul[v][mul[w][w]]
    gen.append([frob(i%q)+q*frob(i//q) for i in range(q*q)])
    actions={tuple(P)}
    todo=list(actions)
    while todo:
        v=todo.pop()
        for g in gen:
            y=tuple(g[j] for j in v)
            if y not in actions:
                actions.add(y)
                todo.append(y)
    check(len(actions)==48,'frame group')
    maps={i:frame(F[:3]+(i,),P+[F[-1]]) for i in P}
    # Adjacent swaps of an ordered six-arc, renormalized, plus Frobenius.
    classes=[[-1]*G.n for _ in V]
    roots=[]
    seen=set()
    count5=0
    for i in P:
        if i not in seen:
            count5+=1
            todo=[i]
            while todo:
                j=todo.pop()
                if j not in seen:
                    seen.add(j)
                    todo.extend(g[j] for g in gen)
        for j in ids(live(F+(i,))):
            if classes[i][j]!=-1:continue
            s=len(roots)
            roots.append((i,j))
            todo=[(i,j)]
            while todo:
                a,b=todo.pop()
                if classes[a][b]!=-1:continue
                classes[a][b]=s
                todo.append((b,a))
                todo.append((maps[a][F[-1]],maps[a][b]))
                for g in gen:todo.append((g[a],g[b]))
    print('orbits',count5,len(roots))
    check((count5,len(roots))==(17,205),'arc orbits')
    counts=[0]*len(roots)
    for row in classes:
        for j in row:
            if j>=0:counts[j]+=1
    order=sorted(range(len(roots)),key=counts.__getitem__,reverse=True)
    rank={v:j for j,v in enumerate(order)}
    rank[-1]=-1
    C=[[rank[v] for v in row] for row in classes]
    d7=d8=searches=0
    for rank0,s in enumerate(order):
        root=F+roots[s]
        b=live(root)
        pts=list(ids(b))
        d7+=len(pts)
        masks=[0]*G.n
        for i in pts:
            for j in root:masks[i]|=lines[i][j]
            d8+=(b&~masks[i]).bit_count()
        # Choose the least orbit among all six-subsets of a putative completion.
        allowed=pts
        for f in combinations(root,4):
            a1,a2=(i for i in root if i not in f)
            w=frame(f,allowed+[a1,a2])
            c1,c2=C[w[a1]],C[w[a2]]
            allowed=[i for i in allowed if min(c1[w[i]],c2[w[i]])>=rank0]
            if not allowed:break
        def search(pool,free,n):
            nonlocal searches
            searches+=1
            check(free,'short complete arc')
            h=free.bit_count()
            # Every new-new secant accounts for at most 15+n free points.
            cutoff=(h-n*(n-1)//2*(15+n)+n-1)//n
            if n==2:
                for i,m in pool:
                    left=free&~m
                    if h-left.bit_count()>=cutoff:
                        check(left,'complete nine arc')
                        for j,v in pool:
                            if left>>j&1:
                                check(left&~(v|lines[i][j]),'complete ten arc')
                return
            scores=sorted(((free&m).bit_count(),i,m) for i,m in pool)
            while scores:
                gain,i,m=scores.pop()
                if gain<cutoff:break
                left=free&~m
                check(left,'short complete arc')
                search([(j,v|lines[i][j]) for _,j,v in scores if left>>j&1],left,n-1)
        search([(i,masks[i]) for i in allowed],b,4)
    check((d7,d8//2)==(67401,8076521),'arc counts')
    print('arc levels',d7,d8//2,searches)



def geo_spectrum(G,S):
    from math import lcm
    sec=[G.line(i,j) for d,i in enumerate(S) for j in S[:d]]
    m=len(sec)
    e=[[] for _ in range(G.n)]
    for a,s in enumerate(sec):
        for i in G.lines[s]:e[i].append(a)
    for i in S:e[i]=[]
    c=lcm(*(len(x) for x in e if x))
    W=[[0]*m for _ in range(m)]
    for x in e:
        for i in x:
            for j in x:W[i][j]+=c//len(x)
    check(all(sum(row)==(G.q-1)*c for row in W),'secant degree')
    return W,c,e

def geo_fl(q,k,r):
    m=k*(k-1)//2
    u=Q(m*(q-1),q*q+q+1-k)
    b=u*r-(q-2)-(u-1)
    return u>1 and (b<0 or b*b<4*(q-2)*(u-1))

def geo_bareiss(W,c,r):
    # In the sum-zero basis e_i - e_last, no rank-one denominator is needed.
    n=len(W)-1
    a=r.numerator*c
    b=r.denominator
    A=[[a*(1+(i==j))-b*(W[i][j]-W[i][n]-W[n][j]+W[n][n])
        for j in range(n)] for i in range(n)]
    d=1
    for i,row in enumerate(A):
        p=row[i]
        check(p>0,'positive principal minor')
        for j in range(i+1,n):
            v=row[j]
            y=A[j]
            for k in range(j,n):
                y[k],t=divmod(p*y[k]-v*row[k],d)
                if t:
                    raise ArithmeticError('nonintegral Bareiss quotient')
        d=p
    return d.bit_length()


def geo_pd(q,W,c,r,upper=False):
    m=len(W)
    s=1<<30
    u=r.denominator
    t=s*u*c*(q-1)
    A=[[t-s*m*u*v for v in row] for row in W]
    for i in range(m):A[i][i]+=s*m*c*r.numerator
    prev=1
    for i in range(m):
        p=A[i][i]
        if p<0:return False
        check(p>0,'singular pivot')
        row=A[i]
        # The signed diagonal correction encloses the exact Schur complement.
        if m-i>22:
            for j in range(i+1,m):
                a=A[j]
                v=row[j]
                for b in range(j,m):
                    a[b]-=v*row[b]//p
                a[j]+=m if upper else -m
        else:
            for j in range(i+1,m):
                a=A[j]
                v=row[j]
                for b in range(j,m):
                    num=p*a[b]-v*row[b]
                    check(num%prev==0,'Bareiss division')
                    a[b]=num//prev
            prev=p
    return True



def geo_covers(G,S,partial=False):
    if len(set(S))!=len(S) or any(x<0 or x>=G.n for x in S):
        return False
    b=(1<<G.n)-1
    for d,i in enumerate(S):
        if b>>i&1==0:
            return False
        for j in S[:d]:
            b &= ~G.masks[G.line(i,j)]
    return partial or not b


def geo_trace(W,c):
    m=len(W)
    a=sum(W[i][i] for i in range(m))
    b=d=e=0
    for i,v in enumerate(W):
        for j in range(i+1):
            z=sum(x*y for x,y in zip(v,W[j]))
            w=1 if i==j else 2
            if j==i:
                b+=z
            d+=w*z*v[j]
            e+=w*z*z
    return [Q(a,c),Q(b,c*c),Q(d,c**3),Q(e,c**4)]


def geo_swaps(G,S,W,c):
    pairs={
        23:[(0,v) for v in (4,5,7,9,15,21,72,85)],
        29:[(0,v) for v in (76,120,149,162,174,251,275,324)],
        31:[(0,v) for v in (73,169,666,775,924)]+[(1,v) for v in (42,284,289)]+[(0,62)]}
    T=geo_trace(W,c)
    for i,v in pairs[G.q]:
        s=S[:i]+[v]+S[i+1:]
        check(geo_covers(G,s,True) and not geo_covers(G,s),'swap trial')
        M,b,_=geo_spectrum(G,s)
        t=geo_trace(M,b)
        check(all(x>y for x,y in zip(T,t)),'raw trace')
        order=[T[j]*t[0]**(j+1)<t[j]*T[0]**(j+1) for j in (1,2,3)]
        bad=G.q==31 and v==62
        check(order==[not bad,True,True],'normalized trace')
        if bad:
            gap=Q(t[1],t[0]**2)-Q(T[1],T[0]**2)
            check(gap==Q(-4080894161,956673874406250),'swap gap')
            print('swap exception',G.q,'normalized gap',gap)


def geo_mds(G,S):
    q=G.q
    cols=[G.coords[i] for i in S]
    syndromes={(0,0,0)}
    for i,(a,b,c) in enumerate(cols):
        for u in range(1,q):
            syndromes.add((a*u%q,b*u%q,c*u%q))
            for x,y,z in cols[:i]:
                for v in range(1,q):
                    syndromes.add(((a*u+x*v)%q,(b*u+y*v)%q,(c*u+z*v)%q))
    check(len(syndromes)==q**3 and len(cols)==16,'syndrome coverage')
    for i in range(16):
        check(not geo_covers(G,S[:i]+S[i+1:]),'deletion radius')
    print('MDS',q,len(syndromes)-1)


def geo_symmetry(G,S,t,r,h):
    q=G.q
    a=next(x for x in range(2,q) if pow(x,t,q)==1 and all(pow(x,i,q)!=1 for i in range(1,t)))
    b=pow(a,r,q)
    moves=[(a*(i%q))%q+q*((b*(i//q))%q) if i<q*q else i for i in S]
    check(all(i<q*q or i in (q*q,q*q+q) for i in S),'axis test')
    check(set(moves)==set(S) and sum(x==y for x,y in zip(S,moves))==h,'orbit action')


def geo_fop(G):
    q=G.q
    order=[0,q*q+q]+[q*x for x in G.inv[1:]]
    for a in range(q):
        order.append(q*q+a)
        order.extend(x+q*(a*x%q) for x in G.inv[1:])
    check(len(set(order))==G.n,'ordered points')
    b=(1<<G.n)-1
    S=[]
    for i in order:
        if not b>>i&1:
            continue
        for j in S:
            b &= ~G.masks[G.line(i,j)]
        S.append(i)
        if not b:
            return len(S)
    raise ValueError('greedy arc')


def geo_early(G):
    # Four exact matrix powers give a small integral Rayleigh certificate.
    S=[0,1892,44,692,1779,494,213,938,1516,60,713,1777,486,181,939,1520]
    check(geo_covers(G,S),'early obstruction arc')
    geo_symmetry(G,S,7,2,2)
    W,c,_=geo_spectrum(G,S)
    def apply(v):
        return [sum(x*y for x,y in zip(row,v)) for row in W]
    m=len(W)
    v=[1-m]+[1]*(m-1)
    for _ in range(4):
        v=apply(v)
    r=max(map(abs,v))
    u=[53*x//r for x in v]
    z=[m*x-sum(u) for x in u]
    check(sum(z)==0,'centered vector')
    ray=Q(sum(x*y for x,y in zip(apply(z),z)),c*sum(x*x for x in z))
    check(ray==Q(1911076,86471)>Q(221,10),'early obstruction quotient')
    check(not geo_fl(43,16,Q(221,10)),'early obstruction benchmark')
    print('earlier failure',43,ray)


def geo_translated(G,S):
    q=G.q
    t,h,o={25:(3,0,250),49:(8,2,1036),64:(9,0,128)}[q]
    M,P=G.mul,G.plus
    def order(a):
        v=a
        for i in range(1,q):
            if v==1:
                return i
            v=M[v][a]
        raise ValueError('field order')
    a=next(x for x in range(2,q) if order(x)==t)
    x,y=o%q,o//q
    steps=[]
    for i in S:
        if i>=q*q:
            check(i==q*q+q,'vertical direction')
            steps.append(i)
        else:
            b=M[a][G.minus[x][i%q]]
            d=M[M[a][a]][G.minus[y][i//q]]
            steps.append(P[x][b]+q*P[y][d])
    check(set(steps)==set(S) and sum(u==v for u,v in zip(S,steps))==h,'cyclic subgroup')


def verify_geometry():
    from math import isqrt
    # Affine x + q*y, then the q slope directions and the vertical point.
    arcs={
        11: [12, 21, 1, 5, 40, 79, 46, 131],
        13: [14, 25, 29, 66, 28, 90, 78, 94, 2],
        17: [18, 33, 0, 70, 47, 11, 172, 212, 215, 285],
        19: [20, 37, 104, 124, 54, 378, 249, 288, 123, 352, 208],
        23: [0, 529, 552, 24, 282, 111, 405, 151, 333, 388],
        25: [276, 86, 543, 377, 497, 31, 343, 226, 461, 297, 81, 527],
        27: [28, 29, 0, 756, 7, 248, 266, 273, 647, 399, 600, 311, 529],
        29: [0, 841, 870, 30, 293, 516, 403, 749, 688, 578, 796, 446, 596],
        31: [0, 961, 992, 32, 436, 598, 282, 411, 267, 368, 889, 154, 531, 737],
        32: [0, 1024, 1056, 33, 212, 646, 187, 573, 437, 1022, 261, 455, 732, 944],
        37: [38, 73, 368, 777, 19, 112, 761, 1151, 515, 1102, 146, 676, 1339, 495, 1380, 84, 352],
        41: [0, 42, 748, 1535, 426, 693, 83, 1486, 1371, 836, 1349, 64, 763, 1521, 450, 687],
        43: [44, 692, 1779, 494, 213, 938, 1516, 0, 1766, 485, 177, 923, 1542, 62, 721, 1892],
        47: [48, 93, 0, 2256, 368, 19, 2232, 206, 598, 1032, 1589, 662, 106, 546, 784, 1559, 836, 600, 2009],
        49: [1036, 2450, 1086, 2171, 1353, 264, 1091, 2162, 1363, 247, 1439, 1622, 1012, 812, 1424, 1633, 1018, 819],
        53: [54, 105, 607, 48, 592, 181, 983, 706, 2782, 38, 2100, 915, 411, 397, 742, 2494, 1568, 2028, 1674, 920, 1400],
        59: [60, 0, 3540, 3481, 435, 633, 311, 2424, 1996, 2573, 656, 2086, 834, 1846, 2491, 3064, 245, 1495, 160, 795, 1000, 759],
        61: [62, 1229, 2094, 607, 3572, 733, 3486, 2582, 2925, 1559, 815, 991, 928, 3472, 1358, 109, 1225, 2119, 588, 3584],
        64: [193, 1414, 1940, 3643, 1884, 267, 3706, 602, 1567, 250, 1434, 1951, 3585, 1862, 276, 3707, 604, 1547],
        67: [68, 947, 4168, 4347, 1737, 1027, 667, 3993, 1499, 2704, 1623, 126, 1000, 4176, 4352, 1715, 1030, 627, 3968, 1475, 2689, 1622],
        71: [0, 5041, 5112, 72, 3428, 2317, 3243, 2167, 1450, 2659, 932, 4014, 4381, 1213, 2534, 3394, 3909, 208, 1817, 4603, 1393, 4288, 2903, 266],
        81: [1057, 6364, 1203, 2257, 1058, 6389, 1179, 2234, 497, 144, 1490, 2143, 511, 132, 1516, 2186, 3365, 646, 5503, 1626, 3394, 605, 5468, 1620, 6642, 975],
        121: [7997, 14762, 8119, 1482, 14598, 8606, 4663, 6087, 8365, 3098, 10389, 8490, 11248, 856, 9089, 7790, 12312, 8136, 1522, 14589, 8652, 4713, 6161, 8417, 3078, 10333, 8588, 11157, 874, 9129, 7800, 12285],
        125: [126, 0, 15750, 15625, 286, 1151, 5893, 13783, 5525, 7344, 1889, 4868, 11569, 10663, 14050, 14234, 9596, 5035, 634, 8239, 1508, 1438, 13566, 6746, 4427, 7106, 15305, 11170, 1757, 10921, 4742, 9838, 14274, 12130, 2998],
        211: [0, 44732, 212, 21345, 15504, 42047, 11467, 37930, 30583, 41370, 36557, 36229, 38159, 7352, 12382, 34014, 3150, 31351, 37731, 9258, 26124, 39152, 24867, 236, 21317, 15607, 42173, 11531, 37785, 30506, 41495, 36587, 36194, 38024, 7193, 12251, 33991, 3001, 31349, 37663, 9267, 26008, 39217, 24756],
        223: [0, 1, 223, 224, 7735, 1912, 20638, 10996, 23850, 20495, 48981, 25593, 14056, 37943, 15417, 6938, 19119, 10168, 10089, 14894, 14712, 34692, 14340, 24983, 4294, 39115, 33280, 15449, 822, 38638, 47889, 3078, 43033, 28374, 47385, 24070, 20647, 4358, 34277, 22413, 21032, 48396, 36825, 28807, 6550, 9730, 42188, 19681, 32246, 3439, 33468, 7212, 20950, 13651],
        227: [0, 1, 227, 228, 21237, 43109, 4939, 41657, 46753, 47176, 41570, 49320, 18843, 7305, 27242, 37113, 34297, 8457, 46206, 40157, 29257, 49984, 2897, 30635, 26221, 6623, 3437, 18719, 26898, 31783, 41904, 37499, 42375, 24975, 15844, 31420, 26866, 39269, 8257, 16841, 45598, 47987, 2244, 23832, 48718, 9677, 31240, 26442, 32627, 42114, 26624, 31087, 14114, 12026, 4214, 17695, 47301],
        229: [1, 684, 49710, 16160, 11569, 20224, 25097, 39874, 50763, 23780, 17695, 28060, 24625, 34870, 29047, 1986, 12623, 27616, 32361, 41110, 36541, 2765, 52209, 97, 44593, 48136, 34136, 9482, 14541, 9070, 37066, 32113, 33148, 32349, 35650, 17101, 20212, 19637, 20434, 15769, 43649, 38128, 43145, 18335, 4397, 8182],
        233: [1, 792, 21491, 23418, 23757, 10790, 15731, 15724, 10879, 23542, 23415, 21614, 839, 232, 53730, 33031, 31104, 30765, 43732, 38791, 38798, 43643, 30980, 31107, 32908, 53683, 16153, 28193, 16234, 30600, 15330, 17790, 21358, 17331, 37136, 33241, 36663, 39329, 23843, 38369, 26096, 38288, 23922, 39192, 36732, 33164, 37191, 17386, 21281, 17859, 15193, 30679],
        239: [0, 1, 239, 240, 1217, 870, 30519, 17675, 53494, 26123, 49500, 51621, 52766, 42684, 15836, 16423, 51425, 49904, 32164, 34522, 47622, 47796, 17727, 15980, 16552, 39121, 35198, 12582, 18698, 40548, 49187, 40708, 8051, 26369, 48165, 29365, 38147, 8156, 26305, 1236, 9943, 34562, 45367, 50302, 49297, 6148, 38025, 5688, 14954, 33399, 15088, 54070, 51898, 28857, 12239, 12697, 43960],
        241: [0, 58322, 242, 966, 3860, 15432, 3631, 14492, 57904, 57245, 54240, 42687, 54526, 43741, 481, 1203, 4093, 15657, 3840, 14669, 58017, 57230, 54451, 42868, 54647, 43742, 494, 1952, 7760, 30944, 7422, 29063, 57644, 56243, 50549, 27352, 51089, 29396, 711, 2145, 7905, 30993, 7279, 29018, 57795, 56304, 50430, 27355, 50854, 29167],
        251: [252, 4020, 1271, 20144, 6280, 37419, 31455, 61062, 30898, 53061, 28512, 12895, 15938, 1253, 16307, 5239, 17442, 25341, 23805, 62590, 55082, 60692, 22892, 50655, 51267, 331, 4085, 1280, 20180, 6424, 37493, 31500, 61242, 31116, 53180, 28486, 13042, 16024, 1095, 16177, 5221, 17370, 25304, 23657, 62500, 54973, 60507, 22905, 50456, 51224],
        257: [258, 1030, 4116, 16456, 65808, 65053, 62001, 49729, 513, 1283, 4365, 16697, 66033, 65246, 62130, 49730, 0, 30159, 54407, 18864, 9201, 36135, 11875, 47394, 57266, 30236, 54304, 18915, 9046, 36082, 12026, 47439, 57099, 53069, 13875, 54735, 20034, 13340, 52637, 11726, 46325, 53072, 13624, 54490, 19801, 13131, 52476, 11661, 46452, 58082, 49568, 49895, 14514, 21427, 23386, 1000, 39803],
        263: [1, 8900, 31931, 15955, 26220, 10753, 58882, 43315, 53564, 37454, 60711, 58213, 73, 11136, 40759, 45387, 33347, 7278, 62245, 36240, 24084, 28924, 17762, 68779, 26570, 51876, 48185, 55721, 63374, 37611, 28771, 44651, 42198, 5004, 58597, 1731, 16656, 59341, 62239, 53324, 40531, 3415, 40283, 6302, 31672, 61647, 55766, 27722, 45706, 24059, 19454, 23427, 20683, 52060, 54396],
        269: [1, 4666, 54688, 21967, 18501, 52146, 14409, 67317, 48356, 60928, 43818, 12764, 65037, 33725, 38836, 7740, 59839, 29023, 11701, 24415, 5178, 58256, 20673, 54278, 50750, 17835, 67881, 7620, 17744, 60998, 1908, 142, 70503, 11771, 55135, 64917, 63991, 70811, 70308, 35566, 21987, 37577, 58877, 16086, 71497, 1288, 56705, 13954, 35156, 50770, 36911, 2251, 1678, 8846],
        271: [0, 73712, 272, 6780, 22518, 48363, 30977, 38084, 67386, 64575, 70303, 65610, 23988, 8830, 70166, 58963, 1593, 33981, 39283, 21078, 7830, 42944, 42364, 28895, 57213, 34306, 46057, 43566, 56043, 273, 6785, 22543, 48488, 31060, 37957, 67293, 64652, 70417, 65638, 23857, 8717, 70143, 58848, 1560, 34087, 39271, 21018, 7801, 43070, 42452, 28793, 57245, 34195, 46044, 43501, 55989],
        277: [278, 70928, 23287, 48502, 19143, 58499, 14473, 36371, 73259, 56386, 75778, 7643, 8479, 43110, 65573, 59204, 55888, 60599, 43707, 5499, 45684, 47077, 4705, 0, 77006, 23270, 48507, 36325, 5317, 70972, 75725, 59139, 55845, 4694, 42968, 60423, 14455, 7540, 350, 43614, 45557, 73273, 8459, 46972, 58642, 56466, 19364, 65641, 2402, 9209, 46708, 66225, 69091, 38595, 44178, 15218, 61960],
        281: [0, 79242, 282, 28110, 46465, 56919, 70134, 48577, 16781, 78733, 51110, 32838, 22371, 9026, 30688, 62410, 561, 28371, 46546, 56886, 70085, 48368, 16658, 78908, 50893, 32635, 22308, 9239, 30851, 62635, 2812, 44137, 69045, 14926, 68051, 9763, 7991, 76257, 35061, 10319, 64131, 11027, 69525, 71149, 3089, 44378, 68926, 15141, 68234, 9626, 8026, 76326, 34908, 10194, 64286, 11172, 69570, 71318],
        283: [0, 1, 283, 284, 8989, 14756, 34789, 63568, 68851, 60812, 71027, 6286, 74872, 49909, 41523, 51763, 27938, 76287, 41279, 12339, 36777, 7911, 77024, 18261, 62444, 36949, 55435, 70998, 2245, 23478, 40839, 66703, 74143, 20753, 29768, 36145, 75516, 17935, 21268, 36095, 45023, 18039, 8588, 72518, 5688, 67899, 56324, 41026, 58793, 74239, 47181, 16093, 27048, 36680, 65580, 15275, 72041, 1952, 2873, 23556, 3704, 29794, 41835, 1492, 46381, 46817],
        'seven': [0, 5041, 5112, 72, 3215, 2672, 2320, 1457, 3438, 2162, 713, 1764, 1129, 2558, 4158, 3853, 1161, 146, 1358, 251, 4594, 2846, 1824, 4317],
        'ten': [0, 5112, 72, 3848, 409, 4093, 1780, 141, 3891, 372, 4072, 1841, 998, 3322, 4973, 1249, 4706, 1061, 3281, 5038, 1236, 4737],
    }
    primes=[211,223,227,229,233,239,241,251,257,263,269,271,277,281,283]
    sizes=[44,54,57,46,52,57,50,50,57,55,54,56,57,58,66]
    check([len(arcs[q]) for q in primes]==sizes,'prime sizes')
    powers={25:12,27:13,32:14,49:18,64:18,81:26,121:32,125:35}
    baer={25:0,49:2,64:0,81:2,121:2}
    tower={11:7,13:8,17:10,19:10,23:16,29:16,31:16,37:15,41:20,43:22,47:19,53:20,
           59:18,61:25,67:24,71:21}
    bounds={59:111,61:136,67:137,71:131}
    differences=[]
    minor_sizes=[]
    for name,S in arcs.items():
        q=71 if name in ('seven','ten') else name
        G=geo_plane(q)
        check(geo_covers(G,S),'arc '+str(name))
        line=G.lines[G.line(S[0],S[1])]
        x=next(i for i in line if i not in S)
        check(not geo_covers(G,S[:2]+[x]+S[3:],True),'collinear tamper')
        check(not geo_covers(G,S[:-1]+[S[0]]) and not geo_covers(G,S[:-1]+[G.n])
              and not geo_covers(G,S[:-1]+[-1]) and not geo_covers(G,S[:-1]),'arc mutations')
        if q in powers:
            check(len(S)==powers[q],'extension field size')
            if q in baer:
                fixed=set()
                for i in range(q):
                    v=1
                    for _ in range(isqrt(q)):
                        v=G.mul[v][i]
                    if v==i:
                        fixed.add(i)
                check(len(fixed)==isqrt(q),'subfield')
                check(sum(set(G.coords[i])<=fixed for i in S)==baer[q],'Baer intersection')
            if q in (25,49,64):
                geo_translated(G,S)
            if q in (25,64):
                drops=[]
                for i in range(len(S)):
                    cut=S[:i]+S[i+1:]
                    b=(1<<G.n)-1
                    for d,u in enumerate(cut):
                        for v in cut[:d]:
                            b &= ~G.masks[G.line(u,v)]
                    drops.append(b.bit_count())
                target=(12,24) if q==25 else (118,118)
                check((min(drops),max(drops))==target,'extension count')
            if q==25:
                geo_bound(G)
        elif q in primes:
            differences.append(geo_fop(G)-len(S))
        else:
            if q==43:
                geo_early(G)
            if q in (41,43):
                geo_mds(G,S)
            W,c,e=geo_spectrum(G,S)
            if q in (23,29,31):
                geo_swaps(G,S,W,c)
            if q==71:
                t,r,h,d={71:(7,3,3,9),'seven':(7,2,3,11),'ten':(10,2,2,10)}[name]
                geo_symmetry(G,S,t,r,h)
                check(max(map(len,e))==d,'maximum incidence')
            if name=='seven':
                check(not geo_pd(q,W,c,27,True) and not geo_fl(q,24,27),'matched benchmark')
                check(not geo_pd(q,W,c,Q(131,5),True),'matched obstruction')
            elif name=='ten':
                check(sum(len(x)==10 for x in e)==11,'incidence peak')
                check(not geo_pd(q,W,c,32,True) and geo_pd(q,W,c,35),'smaller obstruction')
                check(geo_fl(q,len(S),30) and not geo_fl(q,len(S),32),'benchmark bracket')
            else:
                r=tower[q]
                v=Q(bounds[q],5) if q in bounds else Q(r)
                check(r<=v and geo_fl(q,len(S),v),'mean benchmark')
                minor_sizes.append(geo_bareiss(W,c,r))
                if q in bounds:
                    check(r<v and not geo_pd(q,W,c,r-1,True),'tight lower '+str(q))
    check(differences==[14,5,0,12,6,4,12,13,6,10,10,10,11,9,4],'lexicographic comparisons')
    check(minor_sizes==[139,190,344,418,353,641,1007,1489,1012,1361,2096,2602,2552,2582,3271,3424],'tower minors')
    print('Bareiss final minor bit lengths',minor_sizes)
    print('complete arcs',len(powers),len(primes),'FOP savings',sum(differences))
    print('secant spectra',len(tower),'matched 71 failure and smaller failure')


# Modular symbols and Hecke fields


def hk_reduce(rows, n):
    basis = {}
    order = {}
    for row in rows:
        row = {j:x for j,x in row.items() if x}
        while row:
            h = gcd(*row.values())
            row = {j:x//h for j,x in row.items() if x}
            if not row:
                break
            used = [j for j in row if j in basis]
            if used:
                j = min(used,key=order.get)
                v = basis[j]
                row = {k:row.get(k,0)*v[j]-v.get(k,0)*row[j] for k in row.keys() | v.keys()}
            else:
                j = min(row,key=lambda j:abs(row[j]))
                order[j] = len(order)
                basis[j] = row
                break
    free = [j for j in range(n) if j not in basis]
    ans = [[int(i==j) for i in free] for j in range(n)]
    for j,v in reversed(list(basis.items())):
        r = ans[j]
        for i,t in v.items():
            if i!=j:
                for k,x in enumerate(ans[i]):
                    r[k] -= x*t
        if v[j]!=1:
            ans[j] = [x//v[j] if x%v[j]==0 else Q(x,v[j]) for x in r]
    return free,[[int(x) if x.denominator==1 else x for x in row] for row in ans]

def hk_manin(p,sign):
    inv = [0]+[pow(t,-1,p) for t in range(1,p)]
    def index(a,b):
        return a*inv[b%p]%p if b%p else p
    def relations():
        for i in range(p+1):
            a,b = (i,1) if i<p else (1,0)
            for terms in [(i,index(-a,b)),(i,index(b,-a)),
                          (i,index(b,-a-b),index(-a-b,a))]:
                yield {j:terms.count(j) for j in terms}
    def fricke():
        for i in range(1,p):
            row = {i:-sign}
            a,b,u,v,h = -i,p,1,0,-1
            while b:
                k,r = divmod(a,b)
                a,b = b,r
                u,v = v,u+k*v
                # Adjacent convergents with denominators u,v from infinity.
                j = index(h*v,u)
                h = -h
                row[j] = row.get(j,0)+1
            yield row
    orig,base = hk_reduce(relations(),p+1)
    def restricted():
        for i,row in enumerate(fricke(),1):
            if i in orig:
                yield {k:sum(base[j][k]*t for j,t in row.items()) for k in range(len(orig))}
    ix,proj = hk_reduce(restricted(),len(orig))
    free = [orig[i] for i in ix]
    red = [[0]*len(free) for _ in base]
    for row,vec in zip(red,base):
        for j,t in enumerate(vec):
            if t:
                for k,w in enumerate(proj[j]):
                    row[k]+=t*w
    def operator(ell):
        result = [[0]*len(free) for _ in free]
        def path(a,b,row,w):
            u,v,h=1,0,-1
            while b:
                k,r=divmod(a,b)
                a,b=b,r
                u,v=v,u+k*v
                z=red[index(h*v,u)]
                h=-h
                for j,x in enumerate(z):
                    row[j]+=w*x
        for row,t in zip(result,free):
            path(ell,t,row,1)
            for b in range(ell):
                path(1+b*t,ell*t,row,1)
                path(b,ell,row,-1)
        check(all(x.denominator==1 for row in result for x in row),'integral operators')
        return [[int(x) for x in row] for row in result]
    return operator

def hk_mul(a,b):
    cols = list(zip(*b))
    return [[sum(x*y for x,y in zip(r,c)) for c in cols] for r in a]

def hk_eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]

def hk_shift(a,z):
    return [[x+z*(i==j) for j,x in enumerate(row)] for i,row in enumerate(a)]

def hk_char(a):
    n = len(a)
    b = hk_eye(n)
    f = [1]
    for i in range(1,n+1):
        b = hk_mul(a,b)
        x = Q(-sum(b[j][j] for j in range(n)),i)
        check(x.denominator==1,'Hecke integral characteristic polynomial')
        f.append(int(x))
        b = hk_shift(b,int(x))
    check(not any(map(any,b)),'Cayley Hamilton')
    return f[::-1]

def hk_primes(n):
    return [p for p in range(2,n+1) if all(p%k for k in range(2,isqrt(p)+1))]

def hk_classes(p):
    m = isqrt(p)
    def cycle(a,b):
        seen = []
        while (a,b) not in seen:
            seen.append((a,b))
            d = (b+m+int(a<0))//(2*a)
            b = 2*a*d-b
            check(a!=0 and (p-b*b)%(4*a)==0,'quadratic irrational step')
            a = (p-b*b)//(4*a)
        return min(seen[seen.index((a,b)):])
    cycles = {cycle(a,b) for a in range(1,m+1) for b in range(1,m+1)
              if b+m>=2*a and m-b<2*a and (p-b*b)%(4*a)==0}
    def roots(ell):
        return [b for b in range(1,2*ell,2) if (p-b*b)%(4*ell)==0]
    def powers(ell):
        a,b = 1,1
        ans = []
        if not roots(ell):
            return []
        while True:
            c = cycle(a,b)
            if c in ans:
                check(c==ans[0],'class cycle')
                return ans
            ans.append(c)
            b = next(b+2*a*t for t in range(ell) if (p-(b+2*a*t)**2)%(4*ell*a)==0)
            a *= ell
    return cycles, roots, powers, cycle

def hk_det(a):
    b = [row[:] for row in a]
    d = s = 1
    for j in range(len(b)-1):
        if not b[j][j]:
            k = next((k for k in range(j+1,len(b)) if b[k][j]),None)
            if k is None:
                return 0
            b[j],b[k] = b[k],b[j]
            s = -s
        t = b[j][j]
        for i in range(j+1,len(b)):
            for k in range(j+1,len(b)):
                b[i][k],r = divmod(b[i][k]*t-b[i][j]*b[j][k],d)
                check(not r,'Bareiss divisibility')
        d = t
    return s*b[-1][-1]

def hk_bits(a):
    return [sum((x%2)<<j for j,x in enumerate(r)) for r in a]

def hk_vmul(v,a):
    y = 0
    while v:
        k = v.bit_length()-1
        v ^= 1<<k
        y ^= a[k]
    return y

def hk_bmul(a,b):
    return [hk_vmul(v,b) for v in a]

def hk_badd(a,b):
    return [x^y for x,y in zip(a,b)]

def hk_null(rows):
    basis = {}
    ker = []
    for i,v in enumerate(rows):
        x = 1<<i
        while v:
            j = v.bit_length()-1
            if j not in basis:
                basis[j] = (v,x)
                break
            y,z = basis[j]
            v ^= y
            x ^= z
        else:
            ker.append(x)
    return ker

def hk_inter(n,mats):
    v = [1<<i for i in range(n)]
    for a in mats:
        v = hk_bmul(hk_null(hk_bmul(v,a)),v)
    return v

def hk_power2(a,n):
    while n>1:
        a = hk_bmul(a,a)
        n = (n+1)//2
    return a

def hk_val(n):
    check(n!=0,'nonzero norm')
    return (n&-n).bit_length()-1

def hk_trim(f):
    while f and f[-1]==0:
        f.pop()
    return f

def hk_polyrem(f,g,p=0):
    f = hk_trim([x%p for x in f] if p else f[:])
    while len(f)>=len(g):
        m = len(f)-len(g)
        if p:
            t = f[-1]*pow(g[-1],-1,p)%p
        else:
            t = f[-1]*(1 if g[-1]>0 else -1)
            f = [x*abs(g[-1]) for x in f]
        for i,x in enumerate(g):
            f[m+i] -= t*x
        if p:
            f = [x%p for x in f]
        else:
            d = gcd(*f) or 1
            f = [x//d for x in f]
        hk_trim(f)
    return f

def hk_factors(f,p):
    def gdeg(a,b):
        while b:
            a,b = b,hk_polyrem(a,b,p)
        return len(a)-1
    f = [x%p for x in f]
    def mul(a,b):
        c = [0]*(len(a)+len(b))
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                c[i+j] += x*y
        return hk_polyrem(c,f,p)
    check(gdeg(f,hk_trim([i*f[i]%p for i in range(1,len(f))]))==0,'unramified factor test')
    x = [0,1]
    parts = []
    for d in range(1,len(f)):
        k,b,x = p,x,[1]
        while k:
            if k%2:
                x = mul(x,b)
            b = mul(b,b)
            k //= 2
        v = x+[0,0]
        v[1] -= 1
        n = gdeg(f,hk_trim([y%p for y in v]))-sum(t for t in parts if d%t==0)
        check(n>=0 and n%d==0,'factor count')
        parts.extend([d]*(n//d))
        if sum(parts)==len(f)-1:
            return parts
    raise ValueError('factor list incomplete')

def hk_sturm_disc(f,op):
    n = len(f)-1
    g = [i*f[i] for i in range(1,n+1)]
    mat = [[0]*i+v[::-1]+[0]*(2*n-1-i-len(v)) for v in (f,g) for i in range(2*n-len(v))]
    disc = hk_det(mat)*(-1)**(n*(n-1)//2)
    seq = [f,g]
    while len(seq[-1])>1:
        seq.append([-x for x in hk_polyrem(seq[-2],seq[-1])])
        check(bool(seq[-1]),'squarefree Sturm')
    def shifts(x):
        signs = []
        for v in seq:
            z = sum(a*x**i*400**(len(v)-1-i) for i,a in enumerate(v))
            if z:
                signs.append(z>0)
            else:
                check(v is not f,'Sturm endpoint')
        return sum(a!=b for a,b in zip(signs,signs[1:]))
    check(shifts(-1131)-shifts(1131)==n and disc>0,'real roots')
    e = [0]*(2*n+1)
    for i,c in enumerate(f):
        for j in range(i+1):
            e[n-i+2*j] += c*comb(i,j)*2**j
    check(e[0]==1 and all(e[n+j]==2**j*e[n-j] for j in range(n+1)),'reciprocal Euler factor')
    for t in range(-n,n+1):
        matrix = hk_shift([[-t*x for x in row] for row in op],1+2*t*t)
        check(hk_det(matrix)==sum(x*t**i for i,x in enumerate(e)),'Euler polynomial')
    return disc

def hk_local(diffs,rank):
    # Separate the Eisenstein component by integral polynomials in T2 and T3.
    n = len(diffs[2])
    I = hk_eye(n)
    mod = 1<<24
    def mul(a,b):
        return [[x%mod for x in row] for row in hk_mul(a,b)]
    e = I
    for ell in (2,3):
        a = diffs[ell]
        f = hk_char(a)
        m = next(i for i,x in enumerate(f) if x%2)
        b = I
        for x in reversed(f[m:-1]):
            b = hk_shift(mul(b,a),x%2)
        for _ in range(n.bit_length()):
            b = mul(b,b)
        e = mul(e,b)
    for _ in range(5):
        e = mul(mul(e,e),hk_shift([[-2*x for x in row] for row in e],3))
    check(mul(e,e)==e and sum(e[i][i] for i in range(n))%mod==rank,'local projector')
    def valuation(a):
        b = mul(e,a)
        z = hk_det(hk_shift([[x-y for x,y in zip(r,s)] for r,s in zip(b,e)],1))
        check(z%mod!=0,'local norm precision')
        return hk_val(z)
    return valuation

def hk_cusp_bound(p):
    h = p-1
    for d in range(1,p):
        a = pow(d,-1,p)
        t = (a+d)*p*(p-1)+3*sum((2*r-p)*(2*(d*r%p)-p) for r in range(1,p))
        check(t%(p*p)==0,'integral winding')
        h = gcd(h,t//(p*p))
        if h==gcd(p-1,12):
            return (p-1)//h
    raise ValueError('cuspidal divisor bound')

def hk_hcf(p,r,m,rank,goal,pair):
    check(hk_cusp_bound(p)==m,'cuspidal denominator')
    C,roots,powers,cycle = hk_classes(p)
    classes = powers(3 if p==229 else 2)
    check(len(C)==r and set(classes)==C,'ordinary class group')
    bound = (p+1)//6
    primes = hk_primes(max(bound,73))
    op = hk_manin(p,-1)
    a = {k:op(k) for k in primes}
    n = len(a[2])
    u = hk_bits(hk_eye(n))
    b = {k:hk_bits(a[k]) for k in primes}
    diffs = {k:hk_shift(a[k],-k-1) for k in primes}
    bits = [hk_bits(d) for d in diffs.values()]
    gen = [hk_power2(t,n) for t in bits]
    check(len(hk_inter(n,bits))==int(rank>0) and len(hk_inter(n,gen))==rank,'socle and rank')
    # Certify cyclicity of the modular symbol lattice over the completed order.
    t = {1:u}
    for k in range(2,bound+1):
        ell = next(j for j in primes if k%j==0)
        v = hk_bmul(t[k//ell],b[ell])
        if ell%2 and k%(ell*ell)==0:
            v = hk_badd(v,t[k//(ell*ell)])
        t[k] = v
    check(any(len(t)-len(hk_null([hk_vmul(v,w) for w in t.values()]))==n for v in u),'cyclic lattice')
    powers2 = [u]
    for _ in range(r):
        powers2.append(hk_bmul(powers2[-1],b[2]))
    if p==229:
        generators = [bits[0]]+[b[k] for k in (7,13,37,53)]
        h = hk_inter(n,generators)
        rows = sum(generators,[])
        check(len(rows)-len(hk_null(rows))==n-1,'residue quotient dimension')
        check(len(h)==1 and hk_bmul(h,b[2])==h,'inert dyadic control')
    else:
        phi = u
        for j in range(1,r):
            phi = hk_badd(phi,powers2[j])
        h = hk_null(phi)
        check(len(h)==len(hk_null(hk_bmul(phi,phi)))==r-1,'semisimple summand')
        if p==577:
            for j in (1,2):
                check(len(hk_null(hk_badd(hk_badd(u,powers2[j]),powers2[3])))==3,'cubic fields')
    vals = {}
    norms = {}
    split = []
    for k in primes:
        norms[k] = hk_det(diffs[k])
        vals[k] = hk_val(norms[k])
        rs = roots(k)
        j = classes.index(cycle(k,rs[0])) if rs else 0
        if rs:
            check(len(rs)==2 and cycle(k,rs[1])==classes[-j],'conjugate ideals')
        if k!=2:
            pred = (u if j else [0]*n) if p==229 else hk_badd(powers2[j],powers2[r-j])
            check(hk_bmul(h,b[k])==hk_bmul(h,pred),'dihedral trace')
        if j:
            split.append(k)
            if p!=229:
                check(not hk_null(hk_bmul(h,hk_bits(diffs[k]))),'HCF unit')
        elif p!=229:
            check(vals[k]>=hk_val(m)+r-1,'inert or principal lower bound')
    check(gcd(*(norms[k] for k in primes[:21]))==gcd(*norms.values())==goal,'finite gcd')
    if rank:
        loc = hk_local(diffs,rank)
        local = {k:loc(diffs[k]) for k in primes}
        check(all(hk_val(m)<=local[k]<=vals[k] for k in primes),'local bounds')
        if p==257:
            check(min(local[k] for k in split)==11,'sample split minimum')
        if p==401:
            check(all((vals[k],local[k])==(6,2) for k in (3,19,23)),'inert witnesses')
            check(41 in split and (vals[41],local[41])==(4,4),'split witness')
            check(7 in split and (vals[7],local[7])==(11,3) and (vals[2],local[2])==(6,2),'split exceptions')
        if p==577:
            check((vals[7],vals[2],local[7],local[2])==(10,6,4,6),'crossover')
        x,y = pair
        gamma = [[t+v for t,v in zip(row,col)] for row,col in zip(diffs[x],diffs[y])]
        check(hk_val(hk_det(gamma))==loc(gamma)==hk_val(m),'two-prime repair')
        print('Split local minima',p,min(local[k] for k in split),min(local[k] for k in split if k!=2))
    print('HCF level, class number, sample size, gcd, local rank',p,r,len(primes),goal,rank)

def hk_lower_tower():
    # Level, full cycle, cycle fixing just one point, and isolated even pair.
    # All signs are minus except at level 379.
    rows = [(11,2,0,0),(23,2,0,0),(41,3,5,5),(47,41,37,43),(59,11,7,13),
            (83,23,11,41),(101,29,7,13),(193,17,31,13),(149,47,71,61),
            (131,17,19,11),(229,53,71,17),(167,5,11,13),(379,17,2,53),
            (191,29,31,19),(317,127,43,59)]
    primes = set(hk_primes(379))
    for n,(p,a,b,c) in enumerate(rows,1):
        check(p in primes and a in primes,'lower tower primes')
        f = hk_char(hk_manin(p,1 if p==379 else -1)(2))
        check(hk_factors(f,a)==[n],'transitive lower stage')
        if n>2:
            check(b in primes and c in primes and hk_factors(f,b)==[1,n-1],'double transitivity')
            v = hk_factors(f,c)
            check(v.count(2)==1 and all(j==2 or j%2 for j in v),'isolated transposition')


def verify_hecke():
    hk_lower_tower()
    towers = [
        (463,35,{5:[2,7,7],23:[1,15],103:[16]}),
        (349,50,{7:[1,1,4,11],13:[1,2,7,7],23:[17]}),
        (373,46,{7:[2,15],19:[17],71:[1,16]}),
        (401,76,{3:[21],7:[1,3,17],31:[2,19]})]
    for p,d,tests in towers:
        op = hk_manin(p,1 if p==463 else -1)(2)
        f = hk_char(op)
        disc = hk_sturm_disc(f,op)
        check(len(str(disc))==d and isqrt(disc)**2!=disc,'nonsquare discriminant')
        check(all(hk_factors(f,q)==v for q,v in tests.items()),'Frobenius cycles')
        print('Hecke level, degree, discriminant',p,len(f)-1,disc)
    for case in [(229,3,19,0,19,None),(257,3,64,7,256,(7,2)),
                 (401,5,100,1,400,(19,5)),(577,7,48,3,192,(7,3))]:
        hk_hcf(*case)
    p = 1129
    C,roots,powers,cycle = hk_classes(p)
    c = powers(2)
    check(p in hk_primes(p) and p%8==1 and len(c)==9 and set(c)==C,'class number nine')
    check(c.index(cycle(3,roots(3)[0]))==6,'nontrivial class in character kernel')
    op = hk_manin(p,-1)
    a,b = op(2),op(3)
    u,x,y = map(hk_bits,[hk_eye(len(a)),a,b])
    h = hk_null(hk_badd(hk_badd(u,x),hk_bmul(x,x)))
    check(len(a)==50 and len(h)==2 and hk_bmul(h,y)==[0,0],'nonprincipal split nonunit')
    print('HCF nonunit counterexample',p,'at prime 3')
    p = 2089
    C,roots,powers,cycle = hk_classes(p)
    check(p in hk_primes(p) and p%8==1 and (p-1)//gcd(p-1,12)==174,'counterlevel')
    check(len(C)==3 and len(powers(2))==1 and len(powers(3))==3,'counterlevel classes')
    op = hk_manin(p,-1)
    a,b = op(2),op(3)
    check(len(a)==97 and hk_mul(a,b)==hk_mul(b,a),'counterlevel operators')
    u,x,y = map(hk_bits,[hk_eye(len(a)),a,b])
    phi = hk_badd(hk_badd(u,x),hk_bmul(x,x))
    check(len(hk_null(phi))==8 and not hk_inter(97,[phi,hk_badd(u,y)]),'excluded dihedral module')
    print('HCF universal counterexample',p,'joint kernel zero')


# Binary codes, distances and automorphisms


def verify_css():
    def bits(a):
        while a:
            i=a&-a
            yield i.bit_length()-1
            a^=i

    def mat(x,y,m,n):
        def col(i,S):
            def add(j):
                return (i+j%12)%m + m*((i//m+j//12)%n)
            a=0
            for j in S:a^=1<<add(j)
            return a
        return [col(i,S) for S in (x,y) for i in range(m*n)]

    def embed_mask(w,m,n,M,N):
        return sum(1<<((i%m)+(i//m%n)*M+(i//(m*n))*M*N) for i in bits(w))

    def orbit(w,m,n):
        return {sum(1<<((i%m+a)%m+(i//m+b)%n*m+i//(m*n)*m*n) for i in bits(w)) for a in range(m) for b in range(n)}

    def xor_sum(A,w):
        a=0
        for i in bits(w):a^=A[i]
        return a

    def reduce_by(V,a,w):
        while a and (p:=a.bit_length()) in V:
            b,z=V[p]
            a^=b
            w^=z
        return a,w

    def span(A):
        V={}
        K=[]
        for i,a in enumerate(A):
            b,w=reduce_by(V,a,1<<i)
            if b:V[b.bit_length()]=(b,w)
            else:K.append(w)
        return V,K

    def linear(K):
        yield 0
        w=0
        for i in range(1,1<<len(K)):
            w^=K[(i&-i).bit_length()-1]
            yield w

    def fast(V,a,w):
        b=0
        while a:
            p=a.bit_length()
            if p in V:
                r,t=V[p]
                a^=r
                w^=t
            else:
                a^=1<<(p-1)
                b|=1<<(p-1)
        return b,w

    def small(X,k):
        yield 0,0
        if k>=1:yield from X
        if k>=2:
            for (a,w),(b,z) in combinations(X,2):yield a^b,w^z
        if k>=3:
            for (a,w),(b,z),(c,u) in combinations(X,3):yield a^b^c,w^z^u

    def lifts(A,B,w,m,n,M,N,d):
        # Lift a projected word, isolating the unknown swaps inside its support.
        W=embed_mask(w,m,n,M,N)
        r=xor_sum(B,W)
        if M==m:
            if (r&((1<<(m*n))-1))!=(r>>(m*n)):raise ValueError
            r&=(1<<(m*n))-1
        else:
            r=sum(((r>>(i*M))&((1<<m)-1))<<(i*m) for i in range(n))
        t=w.bit_count()
        lim=(d-t)//2
        check(0<=lim<=6,"split range")
        J=list(bits(w))
        V,K=span([A[i] for i in J])
        r,u=fast(V,r,0)
        if not lim and r:return
        X=[]
        if lim:
            for i,a in enumerate(A):
                if w>>i&1:continue
                b,z=fast(V,a,0)
                X.append((b,z|(1<<(t+i))))
        # Up to six doubled positions, split into subsets of size at most three.
        L={}
        for a,z in small(X,lim//2):L.setdefault(a,[]).append(z)
        seen=set()
        for b,v in small(X,lim-lim//2):
            if r^b not in L:continue
            for z in L[r^b]:
                U=u^v^z
                if U in seen:continue
                seen.add(U)
                for f in linear(K):
                    F=U^f
                    mask=F>>t
                    f0=F&((1<<t)-1)
                    for i in bits(f0):mask|=1<<J[i]
                    a=embed_mask(mask,m,n,M,N)
                    yield W^a^(a<<(m if M!=m else m*n))

    # Every small kernel word projects to a small word under both doublings.
    def quotient_check(x,y,d):
        A=mat(x,y,6,3)
        B=mat(x,y,6,6)
        C=mat(x,y,12,6)
        L=[a for a in linear(span(A)[1]) if a.bit_count()<=d]
        totals=[len(L)]
        for a,b,m,n,M,N in [(A,B,6,3,6,6),(B,C,6,6,12,6)]:
            rem=set(L)
            out=set()
            count=0
            while rem:
                w=rem.pop()
                rem.difference_update(orbit(w,m,n))
                count+=1
                for z in lifts(a,b,w,m,n,M,N,d):
                    if xor_sum(b,z) or z.bit_count()>d:raise ValueError
                    out.add(z)
            L=out
            totals.append(count)
        return L,totals


    def family(n,x,y):
        def op(i,j):
            a,b=i%(3*n),j%(3*n)
            s=-1 if i>=3*n else 1
            z=(a+(1 if n==20 else s)*b)%3
            if n==24:
                t=(a//3+b//3)%12+12*((a//36+b//36)%2)
            else:
                t=(a//3+(11 if n==20 and s<0 else 1)*(b//3))%n
            return z+3*t+3*n*((i//(3*n))^(j//(3*n)))
        g=range(6*n)
        A=[sum(1<<op(j,i) for j in x) for i in g]
        B=[sum(1<<op(i,j) for j in y) for i in g]
        H=transpose(A+B,6*n)
        Z=[b|(a<<(6*n)) for a,b in zip(A,B)]
        return A+B,transpose(Z,12*n),H,Z,op


    def transpose(L,n):
        return [sum(((a>>i)&1)<<j for j,a in enumerate(L)) for i in range(n)]


    def permute(w,f):
        return sum(1<<f[i] for i in bits(w))


    def compose(f,g):
        return tuple(f[i] for i in g)


    def autom(A,H,Z,op,n):
        m=3*n
        tran=[tuple(op(i,j) for j in range(2*m)) for i in range(m)]
        group=tran[:]
        p=refine(A,H,[0])
        if n==15:
            check(len(set(p))==2*m and Counter(cycles(A,H,i) for i in range(2*m))=={3:45,6:45},'two orbits')
        elif n==20:
            q=refine(A,H,[m])
            check(len(set(p))==len(set(q))==2*m,'trivial point stabilizer')
            f=tuple(q.index(c) for c in p)
            group.extend(compose(i,f) for i in tran)
        else:
            i=next(i for i in range(2*m) if p.count(p[i])==2)
            a=refine(A,H,[0,i])
            check(len(set(a))==2*m,'two pins')
            for j in (0,m):
                q=refine(A,H,[j])
                for k,c in enumerate(q):
                    if c!=p[i] or (not j and k==i):continue
                    b=refine(A,H,[j,k])
                    if len(set(b))!=2*m:continue
                    f=tuple(b.index(c) for c in a)
                    if {permute(v,f) for v in A}==set(A):
                        group.extend(compose(t,f) for t in tran)
        size={15:45,20:120,24:288}[n]
        check(len(set(group))==len(group)==size and len(set(A))==4*m,'group order')
        check(all({permute(v,f) for v in A}==set(A) for f in group),'incidence action')
        check(len({f[0] for f in group})==(45 if n==15 else 2*m),'row orbit')
        if n==15:return
        central={f:frozenset(g for g in group if compose(f,g)==compose(g,f)) for f in group}
        center=[f for f,C in central.items() if len(C)==size]

        if n==20:
            check(len(center)==30,'noncommutative')
            return
        check(len(center)==24,'noncentral regular element')
        regular=set()
        for C in set(central.values()):
            if len(C)==144 and len({f[0] for f in C})==144 and all(C<=central[g] for g in C):
                regular.add(C)
        check(len(regular)==1,'unique regular abelian subgroup')
        C=regular.pop()
        L=sorted(C,key=lambda f:f[0])
        col={v:i for i,v in enumerate(A)}
        orbit0=[col[permute(A[0],f)] for f in L]
        orbit1=[col[permute(A[2*m],f)] for f in L]
        check(len(set(orbit0+orbit1))==4*m,'column orbits')
        Z0=[sum(1<<orbit0[i] for i in bits(A[b]))+sum(1<<orbit1[i] for i in bits(A[a])) for a,b in zip(orbit0,orbit1)]
        check(set(Z0)==set(Z),'both matrices in abelian form')

    def refine(C,H,pins):
        n=len(H)
        R=[0]*n
        for i,j in enumerate(pins):R[j]=i+1
        cols=[tuple(bits(x)) for x in C]
        rows=[tuple(bits(x)) for x in H]
        while True:
            L=[tuple(sorted(R[i] for i in X)) for X in cols]
            K=[(R[i],tuple(sorted(L[j] for j in X))) for i,X in enumerate(rows)]
            V={x:i for i,x in enumerate(sorted(set(K)))}
            S=[V[x] for x in K]
            if S==R:return R
            R=S

    def cycles(A,H,i):
        r=list(bits(H[i]))
        D=[A[j]^(1<<i) for j in r]
        check(sum(D).bit_count()==12,'disjoint external neighbors')
        Y=[(H[b]^H[c]) for b,c in (list(bits(a)) for a in D)]
        return sum((s&t).bit_count() for s,t in combinations(Y,2))

    # Anchor a minimum logical word and branch on an unsatisfied check.
    def code(A,H,Z):
        V,_=span(Z)
        N=len(H)
        def visit(a,w,left,used):
            nonlocal count
            count+=1
            if not a:
                if reduce_by(V,w,0)[0]:raise ValueError((w,w.bit_count()))
                return
            if a.bit_count()>3*left:return
            X=H[(a&-a).bit_length()-1]&~used
            while X:
                b=X&-X
                X^=b
                used|=b
                visit(a^A[b.bit_length()-1],w|b,left-1,used)
        count=0
        for i in (0,N//2,N,N+N//2):
            visit(A[i],1<<i,9,1<<i)
        return count


    def css(A,B,H,Z,k,w):
        g=len(H)
        check(transpose(A,g)==H and transpose(B,g)==Z,'both check matrices')
        rx,rz=len(span(H)[0]),len(span(Z)[0])
        check(rx+rz==2*g-k and rx==rz,'both ranks and logical dimension')
        check(all(not xor_sum(A,z) for z in Z),'commutation')
        for C,R in ((A,H),(B,Z)):
            check(all(v.bit_count()*2==w for v in C),'column weights')
            check(all(v.bit_count()==w for v in R),'row weights')
            check(all((v&t).bit_count()<=1 for v,t in combinations(R,2)),'no squares')
            check(any((a&b) and (a&c) and (b&c) and not a&b&c
                      for a,b,c in combinations(R,3)),'hexagon')


    def upper(A,Z,w,d):
        check(w.bit_count()==d and not xor_sum(A,w) and reduce_by(span(Z)[0],w,0)[0],'logical word')

    for x,y,k,d,w in (
            ((0,2,17,33),(0,14,32,57),14,14,707797962211825045463900284520650428916224),
            ((0,4,15,34),(0,5,53,63),16,12,3491297251086856565427448596353005660536832)):
        A=mat(x,y,12,6)
        H=transpose(A,72)
        Z=[b|(a<<72) for a,b in zip(A,A[72:])]
        B=transpose(Z,144)
        css(A,B,H,Z,k,8)
        inv=[(-i)%12+12*((-(i//12))%6) for i in range(72)]
        f=[j+72 for j in inv]+inv
        check(all(permute(r,f)==Z[i] for i,r in zip(inv,H)),'exact X-Z isometry')
        upper(A,Z,w,d)
        upper(B,H,permute(w,f),d)
        L,counts=quotient_check(x,y,d-1)
        for C,R,F in ((A,Z,list(range(144))),(B,H,f)):
            V=span(R)[0]
            for z in L:
                v=permute(z,F)
                check(not xor_sum(C,v) and not reduce_by(V,v,0)[0],'lower distance')
        print('CSS',144,k,d,'projection counts',counts,'score',Q(k*d*d,144))
    for n,x,y,w,v in (
            (15,(0,13,6),(0,4,79),790193014686308750241370321225041482320855069687283712,
             3180250402453844054503245488366588664068269221642241),
            (20,(0,6,19),(0,4,66),229159546884201898006105613220404283348528257755551738043714188083200,
             6079858234940407006875889320235194206057653659238400),
            (24,(0,65,28),(0,15,95),1045351418890522844574294952082778955448320,
             39646526667835558417806216274523841540321530259204815979083202560)):
        A,B,H,Z,op=family(n,x,y)
        k=12 if n==15 else 16
        css(A,B,H,Z,k,6)
        autom(A,H,Z,op,n)
        upper(A,Z,w,12)
        upper(B,H,v,12)
        for i in range(3*n):
            t=[op(i,j) for j in range(6*n)]
            for C in (A,B):
                check(all(permute(c,t)==C[t[j%(6*n)]+(j//(6*n))*6*n] for j,c in enumerate(C)),'translation')
        print('CSS',12*n,k,'distance 12',code(A,H,Z),code(B,Z,H),'Aut',
              {15:45,20:120,24:288}[n],'score',Q(k*144,12*n))

    gains=[100*(Q(343,18)*Q(1,t)-1) for t in (12,Q(27,2))]
    check(gains==[Q(3175,54),Q(10000,243)] and gains[1]>Q(4115,100),'relative gains')

    # Separate cyclic-by-three upper bound.

    def cyclic(S):
        return [sum(1<<((i+j%24)%24+24*((i//24+j//24)%3)) for j in S) for i in range(72)]
    A=cyclic((0,5,58,69))+cyclic((0,8,52,54))
    H=transpose(A,72)
    Z=[b|(a<<72) for a,b in zip(A,A[72:])]
    css(A,transpose(Z,144),H,Z,16,8)
    upper(A,Z,1415920245670008086136392353399978999152640,12)


# Relations and graph lifts


def verify_relalg():
    from itertools import combinations, permutations, product
    from collections import Counter

    def matrix(n, f):
        return tuple(sum(1 << j for j in range(n) if f(i, j)) for i in range(n))

    def transpose(a):
        return matrix(len(a), lambda i, j: (a[j] >> i) & 1)

    def compose(a, b):
        def row(mask):
            result = 0
            while mask:
                bit = mask & -mask
                mask -= bit
                result |= b[bit.bit_length() - 1]
            return result
        return tuple(map(row, a))

    def cap(a, b):
        return tuple(x & y for x, y in zip(a, b))

    def cup(a, b):
        return tuple(x | y for x, y in zip(a, b))

    def neg(a):
        return tuple(((1 << len(a)) - 1) ^ x for x in a)

    def diagonal(n):
        return tuple(1 << j for j in range(n))

    def twins(a):
        return matrix(len(a), lambda i, j: a[i] == a[j])

    def refinement(inputs, counting=False):
        # Synchronous coloring across disjoint tables, with no cross-table paths.
        tables = []
        n = len(inputs[0][0])
        for seeds in inputs:
            tables.append([[sum(((rowset[i] >> j) & 1) << t
                               for t, rowset in enumerate(seeds))
                            for j in range(n)] for i in range(n)])
        size = 1 << len(inputs[0])
        while True:
            numbers = {}
            updated = []
            for tbl in tables:
                columns = list(zip(*tbl))
                fresh = []
                for row in tbl:
                    cells = []
                    for old, col in zip(row, columns):
                        if counting:
                            data = tuple(sorted(x * size + y for x, y in zip(row, col)))
                        else:
                            data = 0
                            for x, y in zip(row, col):
                                data |= 1 << (x * size + y)
                        key = (old, data)
                        cells.append(numbers.setdefault(key, len(numbers)))
                    fresh.append(cells)
                updated.append(fresh)
            tables = updated
            old_classes = len({o for o, d in numbers})
            size = len(numbers)
            if size == old_classes:
                break
        hist = [Counter(c for row in t for c in row) for t in tables]
        ranks = tuple(map(len, hist))
        same = len(hist) == 1 or (hist[0] == hist[1] if counting
                                 else hist[0].keys() == hist[1].keys())
        return ranks, same, tables

    def definable(colors, a):
        values = {}
        for i, row in enumerate(colors):
            for j, c in enumerate(row):
                b = (a[i] >> j) & 1
                if values.setdefault(c, b) != b:
                    return False
        return True

    def cfi(n, edges):
        edges = sorted(tuple(sorted(pair)) for pair in edges)
        incident = [[] for i in range(n)]
        for k, (i, j) in enumerate(edges):
            incident[i].append(k)
            incident[j].append(k)
        labels = []
        for i, local in enumerate(incident):
            for w in range(1 << len(local)):
                if not (w.bit_count() & 1):
                    labels.append((i, sum(1 << k for b, k in enumerate(local)
                                          if w & (1 << b))))
        # Any projected identity lift must satisfy these binary equations.
        def consistent(twist):
            eqs = [sum(2 << (2 * k + int(edges[k][1] == i)) for k in local)
                   for i, local in enumerate(incident)]
            eqs.extend((6 << (2 * k)) | ((twist >> k) & 1) for k in range(len(edges)))
            pivots = {}
            for w in eqs:
                while w:
                    if w == 1:
                        return False
                    idx = w.bit_length()
                    if idx not in pivots:
                        pivots[idx] = w
                        break
                    w ^= pivots[idx]
            return True
        check(consistent(0) and not consistent(1), "parity obstruction")
        lifts = []
        for twist in (0, 1):
            masks = {e: 1 << k for k, e in enumerate(edges)}
            def linked(i, j):
                u, r = labels[i]
                v, s = labels[j]
                edge = masks.get((min(u, v), max(u, v)))
                return edge and not ((r ^ s ^ twist) & edge)
            lifts.append(matrix(len(labels), linked))
        return lifts

    def automorphisms(a):
        n = len(a)
        for p in permutations(range(n)):
            if all(sum((1 << p[j]) for j in range(n) if row & (1 << j)) == a[p[i]]
                   for i, row in enumerate(a)):
                yield p

    def graph_checks():
        def complete(k):
            return list(combinations(range(k), 2))

        def bip(k):
            return list(product(range(k), range(k, 2 * k)))

        # Petersen realized on the two-subsets of a five-set.
        pairs = list(map(set, complete(5)))
        cases = (
            ("K3", 3, complete(3)),
            ("C4", 4, bip(2)),
            ("K4", 4, complete(4)),
            ("K33", 6, bip(3)),
            ("cube", 8, [(i, j) for i, j in complete(8) if (i ^ j).bit_count() == 1]),
            ("Petersen", 10, [(i, j) for i, j in complete(10) if not pairs[i] & pairs[j]]),
            ("K44", 8, bip(4)),
        )
        counts = (
            ((3, 4), (3, 4), (11, 20), (11, 20)),
            ((3, 5), (4, 5), (17, 34), (19, 34)),
            ((3, 3), (3, 3), (15, 31), (15, 31)),
            ((4, 4), (5, 5), (42, 42), (43, 43)),
            ((4, 4), (4, 4), (24, 24), (24, 24)),
            ((5, 5), (5, 5), (53, 53), (53, 53)),
            ((5, 5), (5, 5), (35, 35), (35, 35)),
        )
        for k, (name, order, edges) in enumerate(cases):
            lifts = cfi(order, edges)
            n = len(lifts[0])
            if n == 6:
                check([len(list(automorphisms(a))) for a in lifts] == [72, 12],
                      "small lift actors")
            for pin in (False, True):
                seeds = [(a,) + ((matrix(n, lambda i, j: i == j == 0),) if pin else ())
                         for a in lifts]
                ranks, blind, tbl = refinement(seeds)
                sizes, wl, _ = refinement([s + (diagonal(n),) for s in seeds], True)
                check((ranks, sizes) == counts[k][2 * pin:2 * pin + 2] and
                      blind == wl == (k >= 2 + 2 * pin), "CFI joint refinement")
                if name == "C4" and not pin:
                    check(len(set(lifts[0])) == 4, "duplicate neighborhoods")
                if not pin:
                    check([definable(t, diagonal(n)) for t in tbl] ==
                          [name != "C4", True], "diagonal in bare algebra")
    def converse_checks():
        for n in (3, 4):
            considered = set()
            count = rigid = 0
            positions = [(i, j) for i in range(n) for j in range(n) if n == 3 or i != j]
            for flags in range(1 << len(positions)):
                rows = [0] * n
                for b, (i, j) in enumerate(positions):
                    if flags & (1 << b):
                        rows[i] |= 1 << j
                a = tuple(rows)
                if n == 4:
                    if a in considered:
                        continue
                    for p in permutations(range(n)):
                        considered.add(matrix(n, lambda i, j: (a[p[i]] >> p[j]) & 1))
                cols = transpose(a)
                count += 1
                rigid += int(len(set(cols)) == n)
                # A total relation of row-column equality forces each row
                # of the transpose candidate to be a column of the given image.
                winners = []
                choices = {c: sum(1 << j for j, d in enumerate(cols) if c == d)
                           for c in set(cols)}
                for t in product(choices, repeat=n):
                    if set(t) != set(cols):
                        continue
                    image = tuple(choices[c] for c in t)
                    if compose(image, image) == image:
                        winners.append(t)
                check(winners == [cols], "unique transpose")
            check((count, rigid) == ((512, 336) if n == 3 else (218, 137)),
                  "directed graph enumeration")
        print("Converse: 512 directed graphs and 218 loopless classes")

    def map_check(pairs, positive=False):
        maps = dict(pairs)
        check(len(maps) == len(set(maps.values())), "injective")
        for a, u in maps.items():
            if not positive:
                check(maps[neg(a)] == neg(u), "complement")
            for b, v in maps.items():
                for op in (cap, cup, compose):
                    check(maps[op(a, b)] == op(u, v), "operation preservation")
        return maps

    def finite_checks():
        def pull(a, indices):
            return matrix(len(indices), lambda i, j: (a[indices[i]] >> indices[j]) & 1)

        # Full rectangle algebra on two sorts, with the second leaf deleted
        # from rows in the positive target.
        two = list(product(range(4), repeat=2))
        positive = map_check([(u, u[:2] + (0,)) for u in
                              (pull(a, (0, 1, 1)) for a in two)], True)
        check(positive[(6, 0, 0)] == (6, 0, 0) and
              positive[(0, 1, 1)] == (0, 1, 0), "positive counterexample")

        # A nontransitive set leaves only the empty set visible as an element.
        visible = (0, 1, 0, 1)
        nt = (10, 0, 0, 0)
        quotient = map_check([(a, pull(a, visible)) for a in two])
        q = twins(transpose(nt))
        check(quotient[diagonal(2)] == q != diagonal(4) and
              quotient[(2, 0)] == (10, 0, 10, 0) != nt and
              nt not in quotient.values(), "failed membership pullback")
        check(quotient[(1, 0)] == (5, 0, 5, 0) and quotient[(0, 2)] ==
              (0, 10, 0, 10), "rectangle pullback")
        for i in range(1, 8):
            idx = (0,) + tuple((i >> b) & 1 for b in range(3))
            if sum(idx) == 2:
                check(nt not in {pull(a, idx) for a in two}, "no balanced quotient")

        # Source extensionality by itself cannot control a larger target.
        check(len(set(transpose(diagonal(2)))) == 2 and
              len(set(transpose(quotient[diagonal(2)]))) < 4, "image twins")
        off = cap(compose(transpose(nt), nt), neg(diagonal(4)))
        check(any(off) and not any(cap(compose(transpose(nt), nt), neg(q))),
              "collapsing the proposed block kills a nonempty term")

        # A four-element in-twin class with no repeated row-column pair.
        a = (0, 15, 16, 31, 0)
        check(transpose(a).count(10) == 4 and cap(twins(a), twins(transpose(a))) ==
              diagonal(5), "two-sided twin obstruction")
        for n in (4, 5):
            e = ((0,) * n if n == 4 else (30, 0, 0, 0, 0))
            d = diagonal(n)
            merged = twins((0, 0, 1, 2) if n == 4 else (0, 1, 1, 2, 3))
            ranks, same, tables = refinement([(e, transpose(e), f) for f in (d, merged)])
            size = ranks[0]
            check(same and size == (2 if n == 4 else 5), "split twin atoms")
            def decode(t, m):
                return matrix(n, lambda i, j: (m >> t[i][j]) & 1)
            maps = map_check([(decode(tables[0], m), decode(tables[1], m))
                              for m in range(1 << size)])
            check(maps[e] == e and maps[transpose(e)] == transpose(e)
                  and maps[d] == merged != d, "movement of identity")
        # Four doubletons and three singletons. Coalescing one doubleton
        # leaves at least three quotient classes of both sizes.
        e = neg(twins((0, 1, 2, 3, 3, 4, 4, 5, 5, 6, 6)))
        d = diagonal(11)
        i = twins(tuple(range(10)) + (9,))
        ranks, same, _ = refinement([(e, f) for f in (d, i)])
        check(ranks == (7, 7), "coalescing atom count")
        check(same and d != i, "small classes can suffice")

        membership = (10, 12, 0, 0)
        small, _, tables = refinement([(membership,)])
        larger, _, _ = refinement([(membership, transpose(membership))])
        check(small == (12,) and larger == (16,) and
              not definable(tables[0], transpose(membership)) and
              not definable(tables[0], diagonal(4)), "single generator")
        check(len(list(automorphisms(membership))) == 1, "four-set rigidity")
        v4 = matrix(16, lambda i, j: (j >> i) & 1)
        identified = set()
        while True:
            visible = sum(1 << i for i in identified)
            # Identify by membership of previously fixed vertices, together
            # with the absence of any further members.
            forced = {i for i, members in enumerate(transpose(v4)) if not members & ~visible}
            if forced == identified:
                break
            check(len({transpose(v4)[i] for i in forced}) == len(forced), "extensional")
            identified = forced
        check(len(identified) == 16, "rank induction")
    def tag_checks():
        # Store a term and its reversed companion using just the two seeds.
        n = 128
        codes = (0, 1, 3, 2, 6, 12, 8)
        f = [frozenset()]
        for c in codes[1:]:
            check(c < 1 << len(f), "transitive coding")
            f.append(frozenset(x for i, x in enumerate(f) if (c >> i) & 1))
        def as_set(u):
            return frozenset(x for j, x in enumerate(f) if (u >> j) & 1)
        def pair(x, y):
            return frozenset((frozenset((x,)), frozenset((x, y))))
        sets = list(map(as_set, range(n)))
        check(len(set(sets)) == n and all(x in sets for x in f), "toy domain")
        relation = matrix(n, lambda i, j: sets[i] in sets[j])
        e = (relation, transpose(relation))

        def nor(a, b):
            return tuple(neg(cup(x, y)) for x, y in zip(a, b))

        def no(a):
            return nor(a, a)

        def both(a, b):
            return nor(no(a), no(b))

        def seq(a, b, *more):
            t = (compose(a[0], b[0]), compose(b[1], a[1]))
            return seq(t, *more) if more else t

        def rev(a):
            return (a[1], a[0])

        def matches(a, predicate):
            goal = matrix(n, lambda i, j: predicate(sets[i], sets[j]))
            check(a == (goal, transpose(goal)), "tag term")

        def equal_columns(a, b):
            return nor(seq(rev(a), no(b)), seq(no(rev(a)), b))

        d = equal_columns(e, e)
        top = no(nor(e, no(e)))
        zero = both(d, no(seq(top, e)))
        single = both(e, no(seq(no(d), e)))
        def lift(c):
            return seq(rev(single), c, single)
        one = lift(zero)
        two = lift(one)
        matches(d, lambda x, y: x == y)
        matches(single, lambda x, y: y == {x})
        for v, point in ((0, zero), (1, one), (2, two)):
            matches(point, lambda x, y: x == y == sets[v])

        def union_with(c):
            other = both(d, no(c))
            return both(both(e, seq(top, c, e)), no(seq(no(d), other, e)))

        for idx, (point, next_point) in enumerate(((zero, one), (one, two))):
            tag = f[idx]
            add = union_with(point)
            k = seq(add, union_with(next_point))
            inside = seq(k, e)
            pi = equal_columns(inside, e)
            matches(add, lambda x, y: y == {tag, x})
            matches(k, lambda x, y: y == pair(tag, x))
            matches(rev(inside), lambda y, x: pair(tag, x) in y)
            matches(pi, lambda y, z: z == {x for x in f if pair(tag, x) in y})
            for a, b in product(range(4), repeat=2):
                disjoint = frozenset(pair(f[t], x) for t, h in enumerate((a, b))
                                     for x in sets[h])
                check(pi[0][sets.index(disjoint)] == 1 << (a, b)[idx],
                      "disjoint union projection")
        # The one-node non-well-founded membership graph is transitive
        # and its singleton and unordered self-pair equal its sole vertex.
        loop = (1,)
        check(compose(loop, loop) == loop and len(set(loop)) == 1, "one-node model")

    graph_checks()
    converse_checks()
    finite_checks()
    tag_checks()
    print("Relations: 7 parity lifts, two pin counts, 128-set projections and identity repairs")


# Spinors, crossings and gravitational models


class Gauss:
    """Gaussian rationals."""
    __slots__ = ('a','b')

    def __init__(self,a=0,b=0):
        self.a,self.b = (a.a,a.b) if isinstance(a,Gauss) else (Q(a),Q(b))

    def __add__(self,z):
        z = Gauss(z)
        return Gauss(self.a+z.a,self.b+z.b)
    __radd__ = __add__

    def __neg__(self):
        return Gauss(-self.a,-self.b)

    def __sub__(self,z):
        return self+(-z)

    def __rsub__(self,z):
        return (-self)+z

    def __mul__(self,z):
        z = Gauss(z)
        return Gauss(self.a*z.a-self.b*z.b,self.b*z.a+self.a*z.b)
    __rmul__ = __mul__

    def bar(self):
        return Gauss(self.a,-self.b)

    def __eq__(self,z):
        z = Gauss(z)
        return self.a==z.a and self.b==z.b

    def real(self):
        check(not self.b,'real invariant')
        return self.a

def verify_spin():
    I = Gauss(0,1)
    def array(n,f):
        return [[f(i,j) for j in range(n)] for i in range(n)]
    def eye(n):
        return array(n,lambda i,j:int(i==j))
    def mm(A,B):
        return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
    def mv(A,w):
        return [sum(x*y for x,y in zip(r,w)) for r in A]
    def plus(A,B):
        return array(len(A),lambda i,j:A[i][j]+B[i][j])
    def scale(x,A):
        return array(len(A),lambda i,j:x*A[i][j])
    def dag(A):
        return array(len(A),lambda i,j:Gauss(A[j][i]).bar())
    def tr(A):
        return sum(r[i] for i,r in enumerate(A))
    def sign(p):
        return (-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
    def det(A):
        return sum(sign(p)*prod(A[i][j] for i,j in enumerate(p)) for p in permutations(range(len(A))))
    def inner(u,v):
        return sum(Gauss(x).bar()*y for x,y in zip(u,v))
    def real(x):
        return Gauss(x).real()

    pauli = [eye(2),[[0,1],[1,0]],[[0,-I],[I,0]],[[1,0],[0,-1]]]
    eta = [1,-1,-1,-1]
    metric = array(4,lambda i,j:eta[i]*int(i==j))
    def moment(v):
        return [real(inner(v,mv(P,v))) for P in pauli]
    def lorentz(M):
        return array(4,lambda i,j:Q(1,2)*real(tr(mm(pauli[i],mm(mm(M,pauli[j]),dag(M))))))
    U = [[Q(3,5),Q(4,5)*I],[Q(4,5)*I,Q(3,5)]]
    D = [[2,0],[0,Q(1,2)]]
    N = [[1,Gauss(1,2)],[0,1]]
    for M in (U,D,N,mm(U,D)):
        L = lorentz(M)
        check(det(M)==det(L)==1 and mm(dag(L),mm(metric,L))==metric and L[0][0]>=1,'Lorentz')
        check(lorentz(scale(-1,M))==L and lorentz(mm(M,N))==mm(L,lorentz(N)),'cover')
        check((L[0]==[1,0,0,0])==(mm(M,dag(M))==eye(2)),'unitary criterion')
    bad = lorentz([[2,0],[0,1]])
    check(mm(dag(bad),mm(metric,bad))==scale(4,metric),'determinant multiplier')

    def hm(x,y):
        a,b,c,d = x
        e,f,g,h = y
        return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
    def hc(x):
        a,b,c,d = x
        return a,-b,-c,-d
    def norm(x):
        return sum(i*i for i in x)
    for q in product(range(-1,2),repeat=4):
        a,b,c,d = q
        v = [Gauss(a,b),Gauss(c,d)]
        G,R,V,B = moment(v)
        rho = array(2,lambda i,j:v[i]*v[j].bar())
        check(G*G==R*R+V*V+B*B and det(rho)==0 and mm(rho,rho)==scale(G,rho),'null')
        check(hm(hm(hc(q),(0,1,0,0)),q)==(0,B,-V,R),'Hamilton')
        for phase in (I,Gauss(Q(3,5),Q(4,5))):
            check(moment([phase*z for z in v])==[G,R,V,B],'fiber')
        check(moment(mv(N,v))==mv(lorentz(N),moment(v)),'equivariance')
    for z,ratio in ((I,1),(Gauss(26,14),Q(14,27))):
        u,v,w = [1,0],[1,1],[1,z]
        delta = inner(u,v)*inner(v,w)*inner(w,u)
        vectors = [moment(t) for t in (u,v,w)]
        a,b,c = [[Q(1,g)*x for x in xyz] for g,*xyz in vectors]
        den = 1+inner(a,b)+inner(b,c)+inner(c,a)
        check(delta.a and den!=0 and delta.b==ratio*delta.a and det([a,b,c])==ratio*den,'Bargmann')

    gamma = [array(4,lambda i,j:0 if i//2==j//2 else
                   P[i%2][j%2]*(1 if not m or i<2 else -1)) for m,P in enumerate(pauli)]
    ind = range(4)
    for a,b in product(ind,repeat=2):
        check(plus(mm(gamma[a],gamma[b]),mm(gamma[b],gamma[a]))==scale(2*metric[a][b],eye(4)),'Clifford')
    g5 = scale(I,reduce(mm,gamma))
    def bilinear(v):
        def ev(A):
            return real(inner(v,mv(gamma[0],mv(A,v))))
        S,P = ev(eye(4)),ev(scale(I,g5))
        J = [ev(g) for g in gamma]
        K = [ev(mm(g,g5)) for g in gamma]
        M = array(4,lambda i,j:ev(scale(I,mm(gamma[i],gamma[j]))) if i!=j else 0)
        def dot(u,w):
            return sum(a*b*s for a,b,s in zip(u,w,eta))
        check(dot(J,J)==-dot(K,K)==S*S+P*P and not dot(J,K),'currents')
        check(sum(eta[i]*eta[j]*M[i][j]**2 for i,j in combinations(ind,2))==S*S-P*P,'tensor')
        eps = sum(sign(t)*M[t[0]][t[1]]*M[t[2]][t[3]] for t in permutations(ind))
        check(eps==8*S*P and [dot(r,J) for r in M]==[-P*x for x in K],'dual tensor')
        return (S,P),J,K,M
    check(moment([1,0])==moment([I,0]),'chiral null vector')
    for z in (Gauss(-1,8),Gauss(2,3),Gauss(0,0)):
        p,j,k,m = bilinear([1,0,z,0])
        check(p==(2*z.a,-2*z.b) and m[0][3]==p[1] and m[1][2]==p[0],'Weyl frame')
    a = bilinear([1,0,Gauss(-1,8),1])
    b = bilinear([I,0,Gauss(-1,8),1])
    check(a[0]==(-2,-16) and b[0]==(16,-2) and a[1:3]==b[1:3] and a[3]!=b[3],'axial rotation')

    # The eighth generator is stored multiplied by sqrt(3).
    def off(i,j,z):
        A = scale(0,eye(3))
        A[i][j],A[j][i] = z,Gauss(z).bar()
        return A
    generators = [off(0,1,1),off(0,1,-I),[[1,0,0],[0,-1,0],[0,0,0]],
                  off(0,2,1),off(0,2,-I),off(1,2,1),off(1,2,-I),[[1,0,0],[0,1,0],[0,0,-2]]]
    for i,A in enumerate(generators):
        check(A==dag(A) and tr(A)==0,'Hermitian traceless')
        for j,B in enumerate(generators):
            check(tr(mm(A,B))==(6 if i==7 else 2)*int(i==j),'orthogonality')

    def cubic(rho):
        G = real(tr(rho))
        H = plus(rho,scale(-Q(G,3),eye(3)))
        return 4*real(tr(mm(H,mm(H,H))))
    for n,c,d in (((2,0,2,2,0,0,0,0),12,-1),((2,2,2,0,0,0,0,0),0,-2)):
        rho = reduce(plus,[scale(Q(x,2),A) for x,A in zip(n,generators)],eye(3))
        check(tr(rho)==3 and tr(mm(rho,rho))==9 and cubic(rho)==c and det(rho)==d,'cubic obstruction')
    for v in ([1,I,1],[Gauss(2,1),3,I]):
        rho = array(3,lambda i,j:v[i]*Gauss(v[j]).bar())
        G = real(tr(rho))
        check(mm(rho,rho)==scale(G,rho) and cubic(rho)==Q(8,9)*G**3,'pure state')

    def hp(a,b):
        return norm(a)+norm(b),norm(a)-norm(b),tuple(2*z for z in hm(a,hc(b)))
    a,b = (2,3,1,-2),(-1,5,2,0)
    g,u,w = hp(a,b)
    check(g**4==u*u*g*g+g*g*norm(w),'quaternion crossing')
    units = [tuple(Q(x,2) for x in t) for t in product((-1,1),repeat=4)]
    units += [tuple(s*x for x in row) for s in (-1,1) for row in eye(4)]
    check(all(hp(hm(a,t),hm(b,t))==(g,u,w) for t in units),'Hurwitz units')
    for x,y in product(range(-4,5),repeat=2):
        G,B,R = x*x+y*y,x*x-y*y,2*x*y
        check(G*B==x**4-y**4 and G*G+B*B==2*(x**4+y**4),'quartic')
        check(G**4==B*B*G*G+(G*R)**2,'crossing')
    print('Spin: Weyl (-2,-16) to (16,-2), cubic exceptions (12,-1) (0,-2), units',len(units))

def verify_crossings():
    def mul(a,b,d):
        x,y = a
        u,v = b
        return x*u+y*v*d,x*v+y*u
    # For z=G squared and t=s squared the crossing is z squared=t(z+1).
    for t in (Q(1,2),Q(1),Q(4),Q(9)):
        D = t*t+4*t
        z = (t*Q(1,2),Q(1,2))
        check(mul(z,z,D)==(t*(z[0]+1),t*z[1]),'quadratic extension')
        if t==Q(1,2):
            check(D==Q(9,4) and z[0]+z[1]*Q(3,2)==1,'diagonal')
    h=mul((-1,1),(-1,1),2)
    check(h==(3,-2) and (1-h[0],-h[1])==(-2,2),'half-angle')
    squarefree = []
    primes = []
    for m in range(1,25):
        D = m*m+1
        check(mul((m,1),(m,-1),D)==(-1,0),'unit norm')
        check(mul((m,1),(m,1),D)==(1+2*m*m,2*m),'metallic equation')
        if all(D%(i*i) for i in range(2,isqrt(D)+1)):
            squarefree.append(D)
        if all(D%i for i in range(2,isqrt(D)+1)):
            primes.append(D)
    check(len(squarefree)==22 and primes==[2,5,17,37,101,197,257,401,577],'radicands')
    r = Q(3,4)
    check((1-2*r)*Q(1,3)==Q(-1,6) and r*r*Q(1,3)==Q(3,16)!=Q(81,112),'simplex scale')
    check(3*Q(81,112)>1 and 3*Q(1,12)==Q(1,4),'inconsistent common normalization')
    print('Quadratic units',len(squarefree),primes)

def verify_gravity():
    # Truncated power series in positive potential through degree four.
    def times(a,b):
        return [sum(a[i]*b[j] for i in range(len(a)) for j in range(len(b)) if i+j==k) for k in range(5)]
    def power(a,n):
        return reduce(times,[a]*n,[1])
    def inv(a):
        check(a[0]==1,'unit constant')
        b = [1]
        for i in range(1,5):
            b.append(-sum(a[j]*b[i-j] for j in range(1,min(len(a),i+1))))
        check(times(a,b)==[1,0,0,0,0],'series inverse')
        return b
    half = Q(1,2)
    sch = times(power([1,-half],2),inv(power([1,half],2)))
    space = power([1,half],4)
    ex = [Q((-2)**i,factorial(i)) for i in range(5)]
    cov = power([1,1],2)
    ham = inv(cov)
    check(sch==[1,-2,2,-Q(3,2),1] and ex[3]-sch[3]==Q(1,6),'lapse squared series')
    check(ham==[1,-2,3,-4,5] and times(ham,cov)==[1,0,0,0,0],'metric')
    def ppn(a,b):
        check(a[1]==-2,'Newtonian limit')
        beta,gamma = half*a[2],half*b[1]
        return gamma,beta,(2+2*gamma-beta)*Q(1,3),(1+gamma)*half
    check(ppn(sch,space)==ppn(ex,inv(ex))==(1,1,1,1),'isotropic')
    check(ppn(ham,cov)==(1,Q(3,2),Q(5,6),1),'Hamiltonian')
    beta,gamma = half,half*(ham[1]-1)
    check((gamma,beta,(1+gamma)*half)==(-Q(3,2),half,-Q(1,4)),'formal fit')
    check(1-2*half==0 and Q(1,(1+half)**2)==Q(4,9),'zero of linear law')
    def inertial(m,a):
        return Q(m*a**3,(1+a)**2)
    check(inertial(9,2)==inertial(32,1)==8 and 9*2-32==-14,'mechanical momentum')
    a,b = (2+Q(8,m) for m in (9,32))
    check(9*(a-2)==32*(b-2)==8 and 9*a-32*b==-46,'linear momentum')
    x,v = Q(1,3),Q(2,5)
    f,df = Q(1,(1+x)**2),-Q(2,(1+x)**3)
    accel = (1-half*df*v*v)*Q(1,f)
    check(f*v*accel+half*df*v**3-v==0,'energy derivative')
    for p in (1,2):
        # Doubling radius multiplies v to the power 2(p+1) by 2 to the power p-1.
        def speed_power(r):
            return Q(r**(p+1),r*r)
        check(speed_power(2)==(1 if p==1 else 2)*speed_power(1),'radial scaling')
    # Linear acceleration terms can be total time derivatives.
    for acceleration,jerk in product(range(-2,3),repeat=2):
        check(-(acceleration+jerk)+jerk==-acceleration,'degenerate higher derivative')
    print('PPN: metric beta 3 over 2, kinetic formal only, momentum -14 -46')


# Sphere dynamics, capacity and design


def verify_router():
    from itertools import combinations, product
    from math import comb, prod

    def dot(x, y):
        return sum(a * b for a, b in zip(x, y))

    def scale(a, x):
        return tuple(a * z for z in x)

    def add(*vectors):
        return tuple(map(sum, zip(*vectors)))

    def unit(n, i):
        return tuple(int(i == j) for j in range(n))

    def tr(a):
        return tuple(zip(*a))

    def mm(a, b):
        return tuple(tuple(dot(x, y) for y in tr(b)) for x in a)

    def eye(n):
        return tuple(unit(n, i) for i in range(n))

    def det(a):
        if not a:
            return 1
        return sum((1 - 2 * (i & 1)) * x *
                   det(tuple(r[:i] + r[i + 1:] for r in a[1:]))
                   for i, x in enumerate(a[0]) if x)

    def rank(rows):
        pivots = {}
        for row in rows:
            v = tuple(row)
            for i in sorted(pivots):
                if v[i]:
                    v = add(v, scale(-v[i], pivots[i]))
            if any(v):
                idx = next(i for i, x in enumerate(v) if x)
                pivots[idx] = scale(Q(1, v[idx]), v)
        return len(pivots)

    def cross(a, b):
        return tuple(a[i] * b[j] - a[j] * b[i] for i, j in ((1, 2), (2, 0), (0, 1)))

    def sphere():
        def quaternion(a, b):
            s, x = a[0], a[1:]
            t, y = b[0], b[1:]
            return (s * t - dot(x, y),) + add(scale(s, y), scale(t, x), cross(x, y))

        def rotor(v):
            m = dot(v, v)
            return scale(Q(1, 1 + m), (1 - m,) + scale(2, v))

        def cayley(w, h, fault=0):
            u = scale(Q(h, 2), w)
            c = dot(u, u)
            def rotate(x):
                return scale(Q(1, 1 + c + fault), add(scale(1 - c, x),
                             scale(2, cross(u, x)), scale(2 * dot(u, x), u)))
            return tr(tuple(map(rotate, eye(3))))

        axis = (1, 2, -3)
        h = Q(2, 5)
        r = cayley(axis, h)
        bad = cayley(axis, h, 1)
        check(det(r) == 1 and tr(r) == cayley(axis, -h) and
              mm(tr(r), r) == eye(3) and mm(tr(bad), bad) != eye(3),
              "Rodrigues rotation and fault")

        def a_flow(q, v, step):
            t = Q(step, 2)
            s = dot(v, v)
            f = Q(1, 1 + s * t * t)
            c, d = 2 * f - 1, 2 * t * f
            return add(scale(c, q), scale(d, v)), add(scale(c, v), scale(-s * d, q))

        def valid(q, v):
            check(dot(q, q) == 1 and not dot(q, v), "sphere tangent constraint")

        ex, ey, ez = eye(3)
        q, v = ex, (0, 1, 2)
        # Differential in a tangent frame, including speed dependence.
        def deriv(dq, dv):
            t = Q(h, 2)
            s, ds = dot(v, v), 2 * dot(v, dv)
            f = Q(1, 1 + s * t * t)
            df = -f * f * ds * t * t
            c, d, dc, dd = 2 * f - 1, 2 * t * f, 2 * df, 2 * t * df
            return (add(scale(c, dq), scale(d, dv), scale(dc, q), scale(dd, v)),
                    add(scale(c, dv), scale(-s * d, dq), scale(dc, v),
                        scale(-ds * d - s * dd, q)))

        def form(frame):
            return tuple(tuple(dot(x, b) - dot(a, y) for a, b in frame)
                         for x, y in frame)

        z = (0, 0, 0)
        frame = ((ey, scale(-1, q)), (ez, scale(-2, q)), (z, ey), (z, ez))
        image = tuple(deriv(*pair) for pair in frame)
        check(form(frame) == form(image) and det(form(frame)) == 1, "symplectic A")
        for iteration in range(20):
            old = q, v
            q, v = a_flow(q, v, h)
            valid(q, v)
            check(dot(v, v) == 5 and a_flow(q, v, -h) == old, "reversible A")

        q, v = ex, ey
        for iteration in range(4):
            for stage in "BAOAB":
                if stage == "B":
                    accel = add(axis, scale(-dot(axis, q), q))
                    v = add(v, scale(Q(1, 2), accel))
                elif stage == "A":
                    q, v = a_flow(q, v, Q(1, 2))
                else:
                    old = dot(v, v)
                    v = scale(Q(7, 9), v)
                    check(dot(v, v) == Q(49, 81) * old, "fiber contraction")
                valid(q, v)

        u = (1, 0, 0, 0)
        b = rotor(scale(Q(1, 5), axis))
        for iteration in range(20):
            u = quaternion(b, u)
            check(dot(u, u) == 1, "unit spinor")

        q, v = ex, ey
        for iteration in range(10):
            q, v = add(q, v), add(v, scale(-1, q))
            check(dot(q, q) == 2 ** (iteration + 1), "Euler growth")

    def shells():
        for q in range(6, 9):
            # Vertex type counts parents on the preceding ring.
            ring = [1] * q
            sizes = [0, q]
            f, g = 0, 1
            for step in range(1, 10):
                f, g = f + g, f + 2 * g
                if q == 6:
                    check(len(ring) == 6 * step, "flat shell")
                if q == 7:
                    check(len(ring) == 7 * f, "Fibonacci shell")
                nxt = []
                for k in ring:
                    nxt.extend([1] * (q - 4 - k))
                    nxt.append(2)
                check(len(nxt) == (q - 4) * sizes[-1] - sizes[-2], "ring recurrence")
                sizes.append(len(nxt))
                ring = nxt
        x = Q(0)
        gaps = []
        for k in range(19):
            check(1 - x == Q(2, 3 ** k + 1), "radial gap")
            gaps.append(1 - x)
            x = Q(1 + 2 * x, 2 + x)

        def crossing(bits):
            return next(i for i, gap in enumerate(gaps) if gap < Q(1, 1 << bits))

        check(gaps[6] == Q(1, 365) and
              [crossing(b) for b in (7, 8, 9, 23, 24, 25)] == [6, 6, 7, 16, 16, 17],
              "near-one gaps and rounding thresholds")
        for p in (8, 24):
            r = Q(0)
            grid = 1 << p
            hit = None
            for k in range(1, 19):
                y = Q((1 + 2 * r) * grid, 2 + r)
                j, rem = divmod(y.numerator, y.denominator)
                j += int(2 * rem > y.denominator or
                         (2 * rem == y.denominator and j % 2))
                r = Q(j, grid)
                if r == 1:
                    hit = k
                    break
            check(hit == (7 if p == 8 else 17), "one rounding per step")
        crt = (29, 31, 37, 41, 43, 47, 53, 59)
        torus = (251, 257, 263)
        for moduli in (crt, torus):
            m = prod(moduli)
            basis = [next(x * (m // p) for x in range(1, p) if (x * (m // p)) % p == 1)
                     for p in moduli]
            check(tuple(tuple(x % p for p in moduli) for x in basis) == eye(len(basis)),
                  "residue basis")
        m, t = prod(crt), prod(torus)
        check((m, t, m // t) == (8618654420261, 16965341, 508015), "capacity")
        pairs = comb(1000, 2)
        upper = Q(pairs, m)
        lower = upper - Q(comb(pairs, 2), m * m)
        check(0 < lower < upper < Q(6, 10 ** 8) and
              tuple(420 % p for p in (28, 30)) == (0, 0), "collision estimates")
    def fano():
        lines = tuple(tuple(int(c) - 1 for c in digits)
                      for digits in ("123", "145", "176", "246", "257", "347", "365"))
        basis = eye(7)
        tests = basis + tuple(add(v, w) for v, w in combinations(basis, 2))
        for flip in (False, True):
            def cp(x, y):
                out = [0] * 7
                for t, (i, j, k) in enumerate(lines):
                    if flip and t == 0:
                        j, k = k, j
                    out[k] += x[i] * y[j] - x[j] * y[i]
                    out[i] += x[j] * y[k] - x[k] * y[j]
                    out[j] += x[k] * y[i] - x[i] * y[k]
                return tuple(out)
            passes = all(dot(cp(x, y), cp(x, y)) == dot(x, x) * dot(y, y) - dot(x, y) ** 2
                         for x, y in product(tests, repeat=2))
            check(passes != flip, "polarized Lagrange test")
            columns = []
            for i, j in combinations(range(7), 2):
                def act(x):
                    return add(scale(x[j], basis[i]), scale(-x[i], basis[j]))
                col = []
                for x, y in combinations(basis, 2):
                    col.extend(add(act(cp(x, y)), cp(y, act(x)), cp(act(y), x)))
                col.extend(act(basis[0]))
                columns.append(col)
            r = rank([v[:-7] for v in columns])
            if not flip:
                check((r, rank(columns)) == (7, 13), "derivations and isotropy")
                x = (-2, 1, -2, -1, -3, 1, -1)
                y = (-1, 3, 1, 0, 2, -2, 1)
                z = (-1, -2, 1, -3, 0, -2, 2)
                jac = add(cp(cp(x, y), z), cp(cp(y, z), x), cp(cp(z, x), y))
                check(jac == (-132, -36, 105, 105, -30, 72, 75), "Jacobi defect")
            else:
                check(r == 15 and cp(add(basis[0], basis[3]), add(basis[1], basis[6])) ==
                      (0,) * 7, "sign defect")

    def spin():
        # Gaussian integer arithmetic, with real and imaginary coordinates.
        def mul(a, b):
            x, y = a
            u, v = b
            return x * u - y * v, x * v + y * u

        def cmm(a, b):
            return tuple(tuple(add(*(mul(x, y) for x, y in zip(r, c))) for c in tr(b))
                         for r in a)

        def cbracket(a, b):
            return tuple(tuple(add(x, scale(-1, y)) for x, y in zip(r, s))
                         for r, s in zip(cmm(a, b), cmm(b, a)))

        pairs = list(combinations(range(4), 2))
        generators = []
        def cmap(data):
            return tuple(tuple(data.get((i, j), (0, 0)) for j in range(4))
                         for i in range(4))

        for i, j in pairs:
            generators.append(cmap({(i, j): (1, 0), (j, i): (-1, 0)}))
            generators.append(cmap({(i, j): (0, 1), (j, i): (0, 1)}))
        for i in range(1, 4):
            generators.append(cmap({(0, 0): (0, 1), (i, i): (0, -1)}))

        def real_slice(v):
            z = tuple(zip(v[:3], v[3:]))
            return z + tuple((s * x, -s * y) for s, (x, y) in
                             zip((1, -1, 1), reversed(z)))

        def exterior(a):
            def action(v):
                coords = real_slice(v)
                def entry(i, j):
                    if i == j:
                        return (0, 0)
                    if i < j:
                        return coords[pairs.index((i, j))]
                    return scale(-1, coords[pairs.index((j, i))])
                z = tuple(add(*(add(mul(a[i][k], entry(k, j)),
                                   mul(a[j][k], entry(i, k)))
                                for k in range(4))) for i, j in pairs)
                w = tuple(x for c in (0, 1) for x in (u[c] for u in z[:3]))
                check(real_slice(w) == z, "Hodge reality")
                return w
            return tr(tuple(map(action, eye(6))))

        images = list(map(exterior, generators))
        for m in images:
            check(m == tuple(scale(-1, r) for r in tr(m)), "orthogonal infinitesimal")
        check(rank([tuple(x for r in m for x in r) for m in images]) == 15, "spin rank")
        count = 0
        for i, j in combinations(range(15), 2):
            a, b = images[i], images[j]
            target = tuple(add(x, scale(-1, y)) for x, y in zip(mm(a, b), mm(b, a)))
            check(exterior(cbracket(generators[i], generators[j])) == target,
                  "spin bracket")
            count += 1
        check(count == 105, "all brackets")
    def design():
        stem = 256 * 2 + 2 * (7 + 6)
        heads = 8 * 14 + 9 * 7
        aux = 4 * 15
        budget = (312 * 1024) // 400
        p = stem + heads + aux
        check((stem, heads, aux, p, 4 * p, budget) == (538, 175, 60, 773, 3092, 798)
              and 256 ** 2 > 82 * budget, "storage arithmetic")
        check((256 ** 129) == 256 * (1 << 1024) and
              Q(256 ** 129 - (1 << 1024), 256 ** 129) == Q(255, 256),
              "whole history lower bound")
        # An uneven encoding reserves all but one state for singleton histories.
        check((256 ** 129 - ((1 << 1024) - 1)) > 256, "uneven fibers")
        check(8 * 7 + 121 * 8 == 1024 and Q(1, 2) < Q(255, 256), "single query repair")

        def outer(x, y):
            return tuple(scale(a, y) for a in x)

        def combine(a, b, k=1):
            return tuple(add(x, scale(k, y)) for x, y in zip(a, b))

        def mv(a, x):
            return tuple(dot(v, x) for v in a)

        def update(a, b, x):
            u = mv(b, x)
            ap = combine(a, outer(x, x))
            bp = combine(b, outer(u, u), Q(-1, 1 + dot(x, u)))
            check(mm(ap, bp) == eye(len(a)), "inverse update")
            return ap, bp

        def evaluate(pool, order):
            n = len(pool[0])
            a = b = eye(n)
            for i in order:
                a, b = update(a, b, pool[i])
            return det(a), sum(row[i] for i, row in enumerate(b))

        def greedy(pool, length):
            a = b = eye(len(pool[0]))
            selection = []
            for step in range(length):
                i = max((i for i in range(len(pool)) if i not in selection),
                        key=lambda i: dot(pool[i], mv(b, pool[i])))
                a, b = update(a, b, pool[i])
                selection.append(i)
            return evaluate(pool, selection)

        w, x, y, z = eye(4)
        pool = (w, x, w, y, w, z, w, w)
        check(greedy(pool, 4) == (16, 2) and
              evaluate(pool, (0, 2, 4, 6)) == (5, Q(16, 5)), "regular subsampling")
        check(Q(16, 5) > 3 and 1 - Q(2, Q(16, 5)) == Q(3, 8), "sample gains")
        stats = [evaluate(pool, choice) for choice in combinations(range(8), 4)]
        means = tuple(Q(sum(a), len(stats)) for a in zip(*stats))
        check(means == (Q(141, 14), Q(51, 20)), "uniform subset averages")
        bad = ((3, 0), (2, 2), (2, -2))
        check(greedy(bad, 2)[0] == 54 < evaluate(bad, (1, 2))[0] == 81,
              "greedy is local")

        def drift(b, w, k, x, target):
            u = mv(b, x)
            return Q(dot(k, u) * (target - dot(w, x)), 1 + dot(x, u))

        e, f = eye(2)
        a, b = update(eye(2), eye(2), e)
        old = scale(Q(1, 2), e)
        check(drift(b, old, e, f, 1) == 0 and
              drift(b, old, e, add(e, f), 0) == Q(-1, 10), "key drift")
        a, b = update(eye(2), eye(2), add(e, f))
        check(drift(b, (0, 0), e, f, 1) == Q(-1, 5), "metric dependence")
    sphere()
    shells()
    fano()
    spin()
    design()
    print("Dynamics: Cayley, shell growth, CRT, cross products, 105 brackets and design bounds")


def main():
    verify_words()
    verify_geometry()
    verify_hecke()
    verify_css()
    verify_relalg()
    verify_spin()
    verify_crossings()
    verify_gravity()
    verify_router()
    print("PASS: independent finite certificates and refutations")

if __name__ == "__main__":
    main()
