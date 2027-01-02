"""Independent exact arithmetic checks. No input files or third-party dependencies."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
from math import isqrt, prod

def check(condition, label):
    if not condition:
        raise ValueError(label)

def qmul(a,b):
    # 1,i,j,k with the sign in bit 2
    x,y=a%4,b%4
    return a^b^(4 if x*y and (x==y or (x-y)%3==1) else 0)

def qinv(a):
    return a^4 if a%4 else a

def fibers(charge):
    triples=[]
    for f,t in enumerate(charge):
        for a,b in product(range(8),repeat=2):
            c=qmul(qinv(qmul(a,b)),t)
            triples.append((a,b,c))
    adj=[]
    for i,r in enumerate(triples):
        f=i//64
        adj.append(sum(1<<j for j,s in enumerate(triples) if (g:=j//64)!=f and
                       r[g-(g>f)]==qinv(s[f-(f>g)])))
    return adj

def bitids(b):
    while b:
        t=b&-b
        yield t.bit_length()-1
        b-=t


# The successor of a directed edge follows the rotation at its head.
nbr=[[j for j in range(4) if j!=i] for i in range(4)]
def nxt(i,j):
    return nbr[i][(nbr[i].index(j)+1)%3]
faces={}
for i,js in enumerate(nbr):
    for j in js:
        if (i,j) not in faces:
            t=len(set(faces.values()))
            a,b=i,j
            while (a,b) not in faces:
                faces[a,b]=t
                a,b=b,nxt(b,a)

def generators(charge,adj):
    parents=list(range(256))
    def find(i):
        while parents[i]!=i:
            i=parents[i]
        return i
    for h,k,r,p in [(1,0,0,0),(2,0,0,0),(0,1,0,0),(0,2,0,0),
                    (0,0,1,0),(0,0,0,1),(0,0,0,3)]:
        perm=[]
        for i in range(256):
            a,b=i//8%8,i%8
            u=i//64
            v=(u+r)%4
            out={}
            for j,x in zip(nbr[u],(a,b,qmul(qinv(qmul(a,b)),charge[u]))):
                y=qmul(qmul((h,k)[faces[u,j]],x),qinv((h,k)[faces[j,u]]))
                if p==3 and u!=3 and j!=3:
                    y^=4
                if p==1 and y%4:
                    y=(y&4)|((y%4-1+p)%3+1)
                if r and {u,j}=={2,3}:
                    y^=charge[3]
                out[(j+r)%4]=y
            a,b,c=(out[z] for z in nbr[v])
            check(qmul(qmul(a,b),c)==charge[v],"charge")
            perm.append(v*64+a*8+b)
        check(len(set(perm))==256,"permutation")
        for i,row in enumerate(adj):
            check(sum(1<<perm[j] for j in bitids(row))==adj[perm[i]],"automorphism")
            parents[find(i)]=find(perm[i])
    return Counter(find(i) for i in range(256))


def refine(adj,pin=None):
    n=len(adj)
    def partition(signatures):
        index={}
        return [[index.setdefault(s,len(index)) for s in row] for row in signatures]
    colors=partition([[(i==j,(a>>j)&1,i==pin,j==pin) for j in range(n)] for i,a in enumerate(adj)])
    steps=[]
    while True:
        rows=[]
        for row in colors:
            m={}
            for j,x in enumerate(row):
                m[x]=m.get(x,0)|(1<<j)
            rows.append(sorted(m.items()))
        reverse={c:d for row,col in zip(colors,zip(*colors)) for c,d in zip(row,col)}
        check(all(reverse[c]==d for row,col in zip(colors,zip(*colors)) for c,d in zip(row,col)),"transpose partition")
        cols=[[(reverse[c],b) for c,b in row] for row in rows]
        index={}
        out=[]
        for i,r in enumerate(rows):
            line=[]
            for j,c in enumerate(cols):
                key=(colors[i][j],tuple((x,y,(b&d).bit_count()) for x,b in r for y,d in c if b&d))
                line.append(index.setdefault(key,len(index)))
            out.append(line)
        steps.append(len(index))
        if pin is not None and len(steps)==2:
            return tuple(steps)
        if out==colors:
            return out,index
        colors=out

def graph_rank(adj,p):
    pivots={}
    check(len(adj)*(p-1)**2+1<65536,"packed elimination bounds")
    for a in adj:
        n=len(adj)
        v=sum(1<<(16*i) for i in bitids(a))
        for i in range(n):
            t=((v>>(16*i))&65535)%p
            if not t:
                continue
            if i not in pivots:
                u=pow(t,-1,p)
                pivots[i]=sum((u*((v>>(16*j))&65535)%p)<<(16*j) for j in range(i,n))
                break
            v+=(p-t)*pivots[i]
    return len(pivots)

def audit_cfi():
    check(qmul(qmul(1,2),qinv(qmul(2,1)))==4,"commutator")
    check(all(qmul(x,qmul(y,z))==qmul(qmul(x,y),z)
              for x,y,z in product(range(8),repeat=3)),"associativity")
    data=[]
    for t in [0,4]:
        ch=[0,0,0,t]
        a=fibers(ch)
        check(all(x.bit_count()==24 and not (x>>i)&1 for i,x in enumerate(a)),"degree")
        check(all((a[j]>>i)&1 for i,x in enumerate(a) for j in bitids(x)),"symmetry")
        ranks=[graph_rank(a,p) for p in (2,3,5,7)]
        check(ranks==[64,87,88,88],"CFI ranks")
        orbits=generators(ch,a)
        check(sorted(orbits.values())==[64,192],"orbits")
        pins={refine(a,x):size for x,size in orbits.items()}
        check(pins=={(26,76):192,(26,73 if t else 65):64},"pin signatures")
        c,index=refine(a)
        check(len(index)==5 and all(c[i][j]==c[j][i] and
              (c[i][j]==3)==bool(a[i]>>j&1) for i in range(256) for j in range(256)),"relations")
        tensor=[[[0]*5 for _ in range(5)] for _ in range(5)]
        for (z,pairs),value in index.items():
            check(z==value,"stable")
            for x,y,w in pairs:
                tensor[z][x][y]=w
        data.append(tensor)
        vec=[1,0,0,0,0]
        traces=[]
        for _ in range(8):
            vec=[sum(row[3][x]*vec[x] for x in range(5)) for row in tensor]
            traces.append(256*vec[0])
        check(traces==[0,6144,12288,688128,7864320,213909504,4580179968,111534931968],"moments")
        print("Quaternion twist",t,"ranks",ranks,"pin populations",sorted(pins.items()))
    check(data[0]==data[1],"intersection numbers")
    print("Common traces",traces)


def audit_isotopies():
    # Fix the four fibers. On each fiber solve the Latin square equation
    # C((xy)^-1)=(A(x)B(y))^-1 times the central target.
    Q=range(8)
    def rev(a):
        return tuple(qinv(a[qinv(x)]) for x in Q)
    def third(a,b,t=0):
        c=tuple(qinv(qmul(a[qinv(z)],b[0]))^t for z in Q)
        if all(c[qinv(qmul(x,y))]==qinv(qmul(a[x],b[y]))^t for x in Q for y in Q):
            return c
        return None
    autos=[]
    for i,j in product(Q,repeat=2):
        f=(0,i,j,qmul(i,j))
        f+=tuple(x^4 for x in f)
        if len(set(f))==8 and all(f[qmul(x,y)]==qmul(f[x],f[y]) for x in Q for y in Q):
            autos.append(f)
    check(len(autos)==24,"quaternion automorphisms")
    N=Counter()
    for phi,h,k in product(autos,Q,Q):
        a=tuple(qmul(h,phi[x]) for x in Q)
        b=tuple(qmul(phi[y],k) for y in Q)
        c=third(a,b)
        check(c is not None,"first fiber")
        aa=rev(a)
        for l in Q:
            d=tuple(qmul(qmul(qinv(aa[0]),aa[y]),l) for y in Q)
            e=third(aa,d)
            check(e is not None,"second fiber")
            N["pairs"]+=1
            f=third(rev(b),rev(d))
            if f is None:
                continue
            N["triples"]+=1
            for t in (0,4):
                if third(rev(c),rev(e),t)==rev(f):
                    N[t]+=1
    check((N["pairs"],N["triples"],N[0],N[4])==(12288,3072,768,0),"simultaneous isotopy")
    print("Fixed fibers: first two, first three, untwisted, twisted",N["pairs"],N["triples"],N[0],N[4])


def cover_parts():
    sp=list(permutations(range(3)))
    def smul(x,y):
        return sp.index(tuple(sp[x][i] for i in sp[y]))
    def build(n,mult,k4,volt):
        edges=[(i,j) for i in range(3) for j in range(3,6)] if not k4 else list(combinations(range(4),2))
        g=[0]*((4 if k4 else 6)*n)
        a=iter(volt)
        for i,j in edges:
            v=next(a) if i and (k4 or j>3) else 0
            for t in range(n):
                x,y=i*n+t,j*n+mult(t,v)
                g[x]|=1<<y
                g[y]|=1<<x
        return g
    def connected(g):
        w=1
        while True:
            u=w
            for i in bitids(w):
                u|=g[i]
            if u==w:
                return w.bit_count()==len(g)
            w=u
    def signature(g):
        return tuple(graph_rank(g,p) for p in [2,3,5])
    def hist(g):
        return tuple(sorted(Counter(((r>>j)&1,(r&s).bit_count()) for i,r in enumerate(g) for j,s in enumerate(g) if i!=j).items()))
    def equivalents(v):
        # Permute base vertices, gauge-normalize and relabel the group.
        g=build(6,smul,True,v)
        def edge(i,j):
            return next(z%6 for z in bitids(g[6*i]) if z//6==j)
        for i,j,k,l in permutations(range(4)):
            for h in range(6):
                def hol(a,b):
                    return smul(smul(smul(smul(h,edge(i,a)),edge(a,b)),edge(b,i)),sinv[h])
                yield hol(j,k),hol(j,l),hol(k,l)
    sinv=[next(y for y in range(6) if smul(x,y)==0) for x in range(6)]
    seen=set()
    counts={}
    for v in product(range(6),repeat=3):
        g=build(6,smul,True,v)
        if connected(g):
            if v in seen:
                continue
            orbit=set(equivalents(v))
            ranks=signature(g)
            check(ranks not in counts and not seen.intersection(orbit),"separate ranks")
            counts[ranks]=len(orbit)
            for w in orbit:
                z=build(6,smul,True,w)
                check(connected(z) and signature(z)==ranks,"gauge equivalence")
            seen.update(orbit)
    check(len(seen)==168 and sorted(counts.values())==[6,18,36,36,72],"connected triple census")
    print("Symmetric group degree three, complete base",sorted(counts.items()))
    check(parity(sp[3])==parity(sp[4])==1,"even twist")
    for pair,n,rank in [([(1,2,3),(1,2,7)],8,(32,27,29)),
                        ([(0,1,3,3),(0,1,3,4)],6,(26,26,26))]:
        graphs=[build(n,qmul if n==8 else smul,n==8,v) for v in pair]
        check(all(connected(g) and signature(g)==rank for g in graphs),"cover rank collision")
        check(hist(graphs[0])!=hist(graphs[1]),"first-round separation")
        print("Regular covers",len(graphs[0]),"ranks",rank,"distinct common-neighbor counts")


def audit_atoms():
    # A concrete, full-square family closed under existential projection.
    from math import perm
    st=[1]
    sizes=[]
    for k in range(1,7):
        st=[0]+[r*x+y for r,(x,y) in enumerate(zip(st+[0],[0]+st)) if r]
        size=2+sum(perm(k,r)*st[r]*(1<<(k-r)) for r in range(1,k+1))
        sizes.append(size)
        if k<2 or k>5:
            continue
        colorings=list(product(range(k),repeat=k))
        check(sum(1<<(k-len(set(v))) for v in colorings)+2==size,"Stirling count")
        def atom(x):
            names=tuple(t//2 for t in x)
            bits=tuple((t^x[names.index(t//2)])&1 for t in x)
            split=names in chosen
            return names,bits,(sum(x)&1 if split else 0)
        chosen={tuple(range(k)),(1,0)+tuple(range(2,k))}
        D=range(2*k)
        labels={}
        cells=[]
        for x in product(D,repeat=k):
            cells.append(labels.setdefault(atom(x),len(labels)))
        check(len(labels)==size,"concrete atoms")
        # A coordinate line depends only on the atom of its base point.
        for i in range(k):
            stride=(2*k)**i
            seen={}
            for j in range(0,len(cells),stride*2*k):
                for u in range(j,j+stride):
                    row=frozenset(cells[u:u+stride*2*k:stride])
                    for a in row:
                        check(seen.setdefault(a,row)==row,"cylindrification well defined")
        compatible=sum({tuple(p[i] for i in x) for x in chosen}==chosen
                       for p in permutations(range(k)))
        check(compatible==2,"split colors")
    check(sizes==[3,8,56,682,11002,217394],"atom counts")
    print("Atom formula",sizes,"split full-square examples verified for dimensions two to five")


# Gaussian rationals, represented by two real rational coordinates.
class Gauss:
    __slots__=("r","s")
    def __init__(self,r=0,s=0):
        self.r,self.s=r,s
    def __add__(self,o):
        if isinstance(o,Gauss):
            return Gauss(self.r+o.r,self.s+o.s)
        return Gauss(self.r+o,self.s)
    __radd__=__add__
    def __neg__(self):
        return Gauss(-self.r,-self.s)
    def __sub__(self,o):
        return self+-o
    def __rsub__(self,o):
        return o+-self
    def __mul__(self,o):
        if isinstance(o,Gauss):
            return Gauss(self.r*o.r-self.s*o.s,self.r*o.s+self.s*o.r)
        return Gauss(self.r*o,self.s*o)
    __rmul__=__mul__
    def __eq__(self,o):
        v=self-o
        return v.r==v.s==0
    def conj(self):
        return Gauss(self.r,-self.s)

def table(n,fun):
    return tuple(tuple(fun(i,j) for j in range(n)) for i in range(n))

def eye(n):
    return table(n,lambda i,j:int(i==j))

def trp(a):
    return tuple(zip(*a))

def times(a,b):
    bt=trp(b)
    return tuple(tuple(sum(x*y for x,y in zip(r,c)) for c in bt) for r in a)

def scale(a,z):
    return tuple(tuple(t*z for t in r) for r in a)

def plus(*args):
    return table(len(args[0]),lambda i,j:sum(a[i][j] for a in args))

def bracket(a,b):
    return plus(times(a,b),scale(times(b,a),-1))

def trace4(a):
    return sum(r[i] for i,r in enumerate(a))

def pairing(a,b):
    return sum(x*y for r,c in zip(a,trp(b)) for x,y in zip(r,c))

def conjugate(a):
    return tuple(tuple(z.conj() if isinstance(z,Gauss) else z for z in r) for r in a)

def dag(a):
    return conjugate(trp(a))

def parity(p):
    return (-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])

def det4(a):
    return sum(parity(p)*prod(a[i][j] for i,j in enumerate(p)) for p in permutations(range(4)))

def realvec(a):
    return [t for row in a for z in row for t in ((z.r,z.s) if isinstance(z,Gauss) else (z,0))]

def echelon_add(piv,v):
    for i in range(len(v)):
        t=v[i]
        if t:
            if i not in piv:
                piv[i]=v
                return True
            row=piv[i]
            v=[row[i]*x-t*y for x,y in zip(v,row)]
    return False

def linrank(vs):
    piv={}
    for a in vs:
        echelon_add(piv,realvec(a))
    return len(piv)

def closure_dim(vs):
    piv={}
    basis=[]
    def push(a):
        if echelon_add(piv,realvec(a)):
            basis.append(a)
    for a in vs:
        push(a)
    for i,a in enumerate(basis):
        for b in basis[:i]:
            push(bracket(a,b))
            if len(basis)==15:
                return 15
    return len(basis)

def square_action(a,group=False):
    pairs=list(combinations(range(4),2))
    def entry(i,j):
        r,s=pairs[i]
        u,v=pairs[j]
        if group:
            return a[r][u]*a[s][v]-a[r][v]*a[s][u]
        return (a[r][u]*(s==v)+a[s][v]*(r==u)-a[r][v]*(s==u)-a[s][u]*(r==v))
    return table(6,entry)

def check_wedge(su,h,sp):
    ij=list(combinations(range(4),2))
    def exterior(i,j):
        seq=ij[i]+ij[j]
        return parity(seq) if len(set(seq))==4 else 0
    g=table(6,exterior)
    star=times(g,conjugate(square_action(h,True)))
    check(times(star,conjugate(star))==eye(6),"real structure")
    actions=[square_action(a) for a in su]
    check(linrank(actions)==15,"exterior rank")
    for b in actions:
        check(times(b,star)==times(star,conjugate(b)),"real action")
        check(times(g,b)==scale(times(trp(b),g),-1),"wedge metric")
    for a,b in combinations(su,2):
        check(square_action(bracket(a,b))==bracket(square_action(a),square_action(b)),"exterior bracket")
    omega=[0,1,0,0,1,0]
    for a in sp:
        check(all(sum(x*y for x,y in zip(r,omega))==0 for r in square_action(a)),"fixed vector")
    def klein(z):
        return z[0]*z[5]-z[1]*z[4]+z[2]*z[3]
    check(klein(omega)==-1,"Klein negative control")
    for v,w in combinations(product((-1,0,1),repeat=4),2):
        check(klein([v[i]*w[j]-v[j]*w[i] for i,j in ij])==0,"Klein")

def cayley_num(x):
    e=eye(4)
    x2=times(x,x)
    x3=times(x2,x)
    c2=trace4(x2)*F(-1,2)
    c4=det4(x)
    num=plus(scale(e,1+c2-c4),scale(x,2*(1+c2)),scale(x2,2),scale(x3,2))
    return num,1+c2+c4,trace4(x3)

def lie_cayley(sp,h,j,compact):
    one=eye(4)
    u=one
    for t in range(1,11):
        x=scale(plus(*(scale(a,(i*i+3*t*i+t*t)%13-6) for i,a in enumerate(sp))),F(1,17))
        num,d,c3=cayley_num(x)
        check(c3==0 and d!=0 and d==det4(plus(one,scale(x,-1))),"denominator")
        if compact:
            check((d.r if isinstance(d,Gauss) else d)>=1,"compact lower bound")
        check(times(plus(one,scale(x,-1)),num)==scale(plus(one,x),d),"resolvent")
        step=scale(num,F(1,d.r if isinstance(d,Gauss) else d))
        u=times(step,u)
        check(times(times(dag(u),h),u)==h and times(times(trp(u),j),u)==j and det4(u)==1,"Cayley trajectory")

def audit_lie():
    im=Gauss(0,1)
    e=eye(4)
    paulis=(eye(2),((0,1),(1,0)),((0,-im),(im,0)),((1,0),(0,-1)))
    def tensor(i,j):
        return table(4,lambda x,y:paulis[i][x//2][y//2]*paulis[j][x%2][y%2])
    j=scale(tensor(2,0),im)
    for compact in [True,False]:
        h=e if compact else tensor(2,0)
        su=[]
        for a,b in list(product(range(4),repeat=2))[1:]:
            x=tensor(a,b)
            if times(x,h)==times(h,x):
                x=scale(x,im)
            check(trace4(x)==0 and times(dag(x),h)==scale(times(h,x),-1),"special unitary algebra")
            su.append(x)
        def symp(x):
            return times(trp(x),j)==scale(times(j,x),-1)
        sp=[x for x in su if symp(x)]
        other=[x for x in su if not symp(x)]
        check(linrank(su)==15 and linrank(sp)==len(sp)==10,"Lie dimensions")
        check(compact or all(not any(realvec(a)[1::2]) for a in sp),"real split matrices")
        check_wedge(su,h,sp)
        check(all(symp(bracket(a,b)) for a,b in combinations(sp,2)),"symplectic brackets")
        def defects(vs):
            return sum(pairing(a,plus(times(b,c),times(c,b)))!=0
                       for a,b,c in combinations_with_replacement(vs,3))
        check(defects(sp)==0,"symmetric cubic tensor")
        dims=[closure_dim(sp+[x]) for x in other]
        check(dims==[15]*5,"extension dimensions")
        if compact:
            so=[a for a in su if not any(realvec(a)[1::2])]
            check(len(so)==6 and defects(so)==0,"orthogonal subalgebra")
            for m in [1,2]:
                bd=[table(4,lambda i,k:im*((i==k==r)-(i==k==3))) for r in range(3)]
                for r,s in combinations(range(4),2):
                    if (r<m)==(s<m):
                        bd.extend([table(4,lambda i,k:(i==r and k==s)-(i==s and k==r)),
                                   table(4,lambda i,k:im*int({i,k}=={r,s}))])
                check(linrank(bd)==m*m+(4-m)**2-1 and defects(bd)>0,"block controls")
        lie_cayley(sp,h,j,compact)
        print("Compact" if compact else "Split","exterior brackets",105,"symplectic",45,
              "zero cubic entries",220,"extension",dims,"steps",10)
    boost=tensor(3,0)
    check(cayley_num(boost)[1]==0,"real pole")
    bad=table(4,lambda i,k:im*([1,1,1,-3][i] if i==k else 0))
    num,d,c3=cayley_num(bad)
    check(c3!=0 and times(plus(e,scale(bad,-1)),num)!=scale(plus(e,bad),d),"cubic obstruction")
    check(det4(plus(e,bad))!=det4(plus(e,scale(bad,-1))),"special determinant obstruction")
    x=table(4,lambda i,k:[2,2,2,F(-14,13)][i] if i==k else 0)
    check(det4(plus(e,x))==det4(plus(e,scale(x,-1)))!=0 and trace4(x)!=0,"unrestricted converse")

def audit_determinant():
    # For arbitrary 4 by 4 inputs the condition is e1+e3=0.
    im=Gauss(0,1)
    e=eye(4)
    h=table(4,lambda i,j:(1 if i<2 else -1)*int(i==j))
    u=e
    failures=0
    for t in range(1,11):
        raw=table(4,lambda i,j:Gauss((i*3+j+t*t)%11-5,(j*j+t*i+2*t)%7-3))
        y=plus(raw,scale(dag(raw),-1))
        x=times(h,y)
        x=scale(plus(scale(x,4),scale(e,-trace4(x))),F(1,53))
        check(trace4(x)==0 and times(dag(x),h)==scale(times(h,x),-1),"twistor algebra")
        left=plus(e,scale(x,-1))
        right=plus(e,x)
        den=det4(left)
        c3=trace4(times(times(x,x),x))
        check(den!=0 and det4(right)-den==c3*F(2,3),"trace criterion")
        failures+=int(det4(right)!=den)
        # Cofactor inverse for this separate check of the general transform.
        def cofactor(i,j):
            b=[[x for k,x in enumerate(row) if k!=i] for l,row in enumerate(left) if l!=j]
            return (-1)**(i+j)*sum(parity(p)*prod(b[a][k] for a,k in enumerate(p))
                                    for p in permutations(range(3)))
        inv=scale(table(4,cofactor),den.conj()*F(1,den.r**2+den.s**2))
        step=times(inv,right)
        check(times(left,step)==right and (det4(step)==1)==(c3==0),"ordinary transform")
        u=times(step,u)
        check(times(times(dag(u),h),u)==h,"indefinite norm")
    check(failures>0,"determinant drift")
    print("General traceless indefinite steps",10,"determinants different from one",failures)


def audit_physics():
    # Conditional tensor symbols in explicitly chosen units.
    def speed(time,space,metric):
        check(time>0 and space>0 and metric>0,"positive tensor coefficients")
        return F(space,time)/metric**2
    check(speed(1,1,F(1))==1 and speed(1,1,F(101,100))==F(10000,10201),"tensor ratios")
    check(speed(2,1,F(1))!=1 and speed(1,1,F(1))!=F(10000,10201),"parameter dependence")
    cells=list(product(range(5),repeat=3))
    def shift(x,i,t):
        return tuple(a+t*(i==j) for j,a in enumerate(x))
    def potential(x,E):
        return (3+E)*x[0]+2*(-1 if sum(x)%2 else 1)
    def flux(x,i,E):
        y=shift(x,i,1)
        grad=[]
        for j in range(3):
            if i==j:
                grad.append(potential(y,E)-potential(x,E))
            else:
                grad.append(sum(potential(shift(z,j,1),E)-potential(shift(z,j,-1),E)
                                for z in (x,y))*F(1,4))
        sq=F(sum(a*a for a in grad))
        s=F(isqrt(sq.numerator),isqrt(sq.denominator))
        check(s*s==sq,"exact face norm")
        return grad[i]*s/(1+s)
    def divergence(E):
        out={}
        for x in cells:
            out[x]=sum(flux(x,i,E)-flux(shift(x,i,-1),i,E) for i in range(3))
        boundary=sum(flux(x,i,E) for x in cells for i in range(3) if x[i]==4)
        boundary-=sum(flux(shift(x,i,-1),i,E) for x in cells for i in range(3) if x[i]==0)
        check(sum(out.values())==boundary!=0,"boundary flux")
        return out
    a,b=divergence(F(0)),divergence(F(9,2))
    residual=Counter(b[x]-a[x] for x in cells)
    check(residual=={F(-75761,34200):63,F(75761,34200):62},"external field response")
    print("Manufactured flux",sum(a.values()),sum(b.values()),"residual",sorted(residual.items()))


def audit_distance():
    """Binary CSS distances by complete, symmetry-reduced enumeration."""
    from collections import Counter
    from fractions import Fraction
    from functools import reduce
    from itertools import combinations
    from operator import xor

    def bits(x):
        while x:
            b = x & -x
            yield b.bit_length() - 1
            x ^= b

    def remainder(x, basis):
        while x and x.bit_length() in basis:
            x ^= basis[x.bit_length()]
        return x

    def echelon(rows):
        basis = {}
        for row in rows:
            x = remainder(row, basis)
            if x:
                basis[x.bit_length()] = x
        return basis

    def transpose(rows, n):
        return [sum(((r >> j) & 1) << i for i, r in enumerate(rows)) for j in range(n)]

    def multiply(i, j, n, m, dihedral):
        a, t = divmod(i, m)
        b, u = divmod(j, m)
        if dihedral:
            h = n // 2
            e, r = divmod(a, h)
            f, s = divmod(b, h)
            c = (e ^ f) * h + (r + (-s if e else s)) % h
        else:
            c = (a + b) % n
        return c * m + (t + u) % m

    def project(i, n, m, N, M, dihedral):
        a, t = divmod(i, M)
        if dihedral:
            e, r = divmod(a, N // 2)
            b = e * (n // 2) + r % (n // 2)
        else:
            b = a % n
        return b * m + t % m

    def matrices(n, m, dihedral, a, b):
        order = n * m
        check(len(set(a)) == len(set(b)) == 4, 'distinct support')
        left = [sum(1 << multiply(i, j, n, m, dihedral) for i in a)
                for j in range(order)]
        right = [sum(1 << multiply(j, i, n, m, dihedral) for i in b)
                 for j in range(order)]
        hx = [x | (y << order) for x, y in zip(left, right)]
        hz = transpose(right + left, order)
        check(all(not ((x & y).bit_count() & 1) for x in hx for y in hz), 'CSS')
        return hx, hz

    def small_kernel(rows, n, m, dihedral):
        # Only use translations with central lifts to the full group.
        order = n * m
        permutations = [[1 << (multiply(t, j % order, n, m, dihedral)
                                + (j // order) * order) for j in range(2 * order)]
                        for t in range(m if dihedral else order)]
        basis = echelon(rows)
        free = []
        for i in range(1, 2 * order + 1):
            if i in basis:
                continue
            w = 1 << (i - 1)
            for j in sorted(basis):
                if (w & basis[j]).bit_count() & 1:
                    w |= 1 << (j - 1)
            free.append(w)
        check(all(not ((x & y).bit_count() & 1) for x in free for y in rows),
              'base kernel')
        x = 0
        words = [0]
        seen = set()
        for i in range(1, 1 << len(free)):
            x ^= free[(i & -i).bit_length() - 1]
            if x.bit_count() <= 14 and x not in seen:
                words.append(x)
                support = list(bits(x))
                for p in permutations:
                    seen.add(sum(p[j] for j in support))
        return words

    def solve(z, paired, s, support, w):
        # High bits are an exact syndrome. Low s bits record a pair toggle mask.
        # Exchange of the sheets fixes the first supported bit to the first copy.
        basis = {}
        kernel = [0]
        for j in support[1:]:
            v = paired[j]
            while v >> s:
                b = v.bit_length()
                if b not in basis:
                    basis[b] = v
                    break
                v ^= basis[b]
            else:
                kernel += [u ^ v for u in kernel]
        budget = (14 - len(support)) // 2
        if budget <= 1:
            candidates = [z]
            if budget:
                candidates.extend(z ^ paired[i] for i in bits(((1 << s) - 1) ^ w))
            for col in candidates:
                while col >> s:
                    v = basis.get(col.bit_length())
                    if not v:
                        break
                    col ^= v
                else:
                    for u in kernel:
                        yield col ^ u
            return
        # Eliminate the unconstrained toggles before matching disjoint subsets.
        pivots = [(1 << (b - 1), basis[b]) for b in sorted(basis, reverse=True)]
        def canonical(col):
            for mask, v in pivots:
                if col & mask:
                    col ^= v
            return col

        target = canonical(z)
        rest = [canonical(paired[i]) for i in bits(((1 << s) - 1) ^ w)]
        indices = range(len(rest))
        table = {}
        for size in range(budget // 2 + 1):
            for first in combinations(indices, size):
                x = reduce(xor, (rest[j] for j in first), 0)
                table.setdefault(x >> s, []).append((first[-1] if size else -1, size, x))
        for size in range((budget + 1) // 2 + 1):
            for last in combinations(indices, size):
                y = reduce(xor, (rest[j] for j in last), target)
                for end, length, x in table.get(y >> s, ()):
                    if (end < (last[0] if size else s) and size - 1 <= length <= size
                            and size + length <= budget):
                        for u in kernel:
                            yield x ^ y ^ u

    def lift(words, rows, n, m, N, M, dihedral):
        s = 2 * n * m
        pairs = [[] for _ in range(s)]
        for i in range(2 * s):
            j = project(i % s, n, m, N, M, dihedral) + (i // s) * (s // 2)
            pairs[j].append(i)
        syn = transpose(rows, 2 * s)
        single = [syn[i] << s for i, j in pairs]
        paired = [((syn[i] ^ syn[j]) << s) | (1 << k) for k, (i, j) in enumerate(pairs)]
        one = [1 << i for i, j in pairs]
        both = [(1 << i) | (1 << j) for i, j in pairs]
        # Zero projection consists of duplicated kernel vectors.
        for y in words:
            if y.bit_count() <= 7:
                yield sum(both[i] for i in bits(y))
        for w in words:
            if w:
                support = list(bits(w))
                z = x = 0
                for j in support:
                    z ^= single[j]
                    x |= one[j]
                for y in solve(z, paired, s, support, w):
                    yield x ^ sum(both[i] for i in bits(y))

    def graph(rows, dihedral):
        check(all(x.bit_count() == 8 for x in rows), 'check weight')
        cols = transpose(rows, 192)
        check(all(x.bit_count() == 4 for x in cols), 'bit degree')
        check(all((x & y).bit_count() <= 1 for x, y in combinations(rows, 2)), 'no four-cycle')
        nbr = [sum(1 << j for j, y in enumerate(rows) if x & y and i != j)
               for i, x in enumerate(rows)]
        tri = [tuple(sorted((a & nbr[j]).bit_count() for j in bits(a))) for a in nbr]
        check(max(max(t) for t in tri) > 2, 'six-cycle')
        if dihedral:
            def incident(i, k):
                return tuple(sorted((nbr[i] & nbr[j]).bit_count()
                                    for j in bits(cols[k]) if i != j))

            refined = [tuple(sorted(incident(i, k) for k in bits(r)))
                       for i, r in enumerate(rows)]
            qubits = [tuple(sorted((refined[i], incident(i, k)) for i in bits(c)))
                      for k, c in enumerate(cols)]
            check(all(sum(t) == 156 for t in tri), 'simple triangle count')
            check(sorted(Counter(tri).values()) == [24, 24, 48], 'triangle profiles')
            check(sorted(Counter(refined).values()) == [24] * 4, 'refined checks')
            check(sorted(Counter(qubits).values()) == [24] * 8, 'qubit orbits')

    def run(dihedral, side, witness, expected):
        if dihedral:
            chain = [(4, 3), (8, 3), (8, 6), (8, 12)]
            supports = ((0, 12, 29, 69), (0, 39, 46, 53))
        else:
            chain = [(6, 2), (12, 2), (24, 2), (24, 4)]
            supports = ((0, 1, 4, 91), (0, 5, 25, 42))
        N, M = chain[-1]
        counts = []
        for stage, (n, m) in enumerate(chain):
            a, b = [[project(i, n, m, N, M, dihedral) for i in h] for h in supports]
            pair = matrices(n, m, dihedral, a, b)
            rows, dual = pair[side], pair[1 - side]
            check(not remainder((1 << (2 * n * m)) - 1, echelon(rows)), 'even kernel')
            if stage == 0:
                words = small_kernel(rows, n, m, dihedral)
            else:
                words = list(lift(words, rows, *chain[stage - 1], n, m, dihedral))
            counts.append(len(words))
        check(counts == expected, 'lift counts')
        for h in pair:
            graph(h, dihedral)
        rank, stabilizers = len(echelon(rows)), echelon(dual)
        k = 192 - rank - len(stabilizers)
        check(rank == len(stabilizers) and k == (16 if dihedral else 20), 'CSS dimension')
        check(all(not remainder(w, stabilizers) for w in words), 'lower bound')
        word = sum(1 << i for i in witness)
        check(word.bit_count() == 16 and word.bit_length() <= 192
              and all(not ((word & r).bit_count() & 1) for r in rows)
              and remainder(word, stabilizers), 'weight sixteen logical')
        if not dihedral:
            def swap(x):
                return sum(1 << ((1 - i // 96) * 96 + (-((i % 96) // M)) % N * M
                                 + (-i) % M) for i in bits(x))
            check(set(map(swap, rows)) == set(dual) and set(map(swap, dual)) == set(rows),
                  'abelian inversion and block swap')
        print('CSS', k, 'kernel', 'XZ'[side], 'ranks', rank, len(stabilizers),
              'lift counts', counts, 'final weights', sorted(Counter(w.bit_count() for w in words).items()),
              'distance', 16, 'BPT', Fraction(k * 16 * 16, 192))

    run(False, 0, (12, 14, 36, 38, 60, 62, 84, 86, 109, 111, 133, 135, 157, 159, 181, 183),
        [19670, 186049, 1360, 26])
    run(True, 0, (1, 7, 14, 20, 37, 43, 76, 82, 121, 122, 127, 128, 137, 143, 180, 186),
        [4896, 44669, 1305, 53])
    run(True, 1, (1, 7, 16, 17, 22, 23, 48, 54, 101, 107, 124, 130, 137, 143, 158, 164),
        [4896, 44669, 1305, 53])
    for mode, dim in enumerate((10, 8, 14)):
        def recode(i, right):
            if mode == 0:
                return ((i // 12) % 2 * 4 + i // 24) * 12 + i % 12
            if mode == 1:
                return i % 8 * 12 + i // 8
            if not right:
                return i
            return next(j for j in range(96) if multiply(i, j, 8, 12, True) == 0)

        pair = matrices(8, 12, True, [recode(i, False) for i in (0, 12, 29, 69)],
                        [recode(i, True) for i in (0, 39, 46, 53)])
        check(192 - sum(len(echelon(r)) for r in pair) == dim, 'indexing sensitivity')
        check(any((x & y).bit_count() >= 2 for r in pair for x, y in combinations(r, 2))
              == (mode < 2), 'indexing girth sensitivity')
    print('Dihedral checks: triangle profiles 24 24 48, refined orbits 4 x 24, qubits 8 x 24')


def audit_eis():
    """Integral modular symbols, Fricke quotients, local factors and class groups."""
    from functools import lru_cache
    from math import gcd, isqrt

    def primes(n):
        return [i for i in range(2, n + 1)
                if all(i % d for d in range(2, isqrt(i) + 1))]

    @lru_cache(None)
    def heil(ell):
        # Euclidean chains of determinant ell with a>b>=0 and d>c>=0.
        H = [(1, 0, 0, ell)]
        for j in range(ell):
            a, b, c, d = ell, j, 0, 1
            while True:
                check(a*d - b*c == ell and a > b >= 0 and d > c >= 0, "Hecke chain")
                H.append((a, b, c, d))
                if not b:
                    break
                q = (a + b - 1) // b
                a, b, c, d = b, q*b - a, d, q*d - c
        return H

    def acc(row, other, scale=1):
        for j, y in other.items():
            x = row.get(j, 0) + scale*y
            if x:
                row[j] = x
            else:
                row.pop(j, None)

    def resolve(base, pivots, mod):
        B = {i: {j: 1} for j, i in enumerate(base)}
        for j, d in reversed(pivots.items()):
            y = {}
            for k, v in d.items():
                acc(y, B[k], v)
            B[j] = {k: v % mod for k, v in y.items() if v % mod} if mod else y
        return B

    def symbols(p, q, precision, full=False):
        """Right action on symbols, hence left action on column functionals."""
        inv = [0] + [pow(i, -1, p) for i in range(1, p)]

        def rep(i):
            j = min(i, p-i)
            k = min(inv[i], p-inv[i])
            if j == k:
                return {}
            return {min(j, k): 1 if j < k else -1}

        # Boundary symbols are removed. Star identifies the signs of i.
        T = [rep(i) for i in range(p)]
        pivots = {}
        for i in range(1, p - 1):
            j = inv[i]
            # Two opposite orientations of the same triangle give one relation.
            if i > min(p-1-j, p-inv[i+1], j, p-1-i, p-inv[j+1]):
                continue
            d = T[i].copy()
            acc(d, T[p-1-j])
            acc(d, T[p-inv[i+1]])
            while True:
                j = next((k for k in d if k in pivots), None)
                if j is None:
                    break
                acc(d, pivots[j], d.pop(j))
            if d:
                h = gcd(*d.values())
                d = {j: v // h for j, v in d.items()}
                j = min(d, key=lambda k: abs(d[k]))
                c = d.pop(j)
                check(abs(c) == 1, "primitive Manin pivot")
                pivots[j] = {k: -c*v for k, v in d.items()}
        basis = sorted({k for d in T for k in d if k not in pivots})
        genus = (p+1-6*(p % 4 == 1)-8*(p % 3 == 1)) // 12
        check(len(basis) == genus, "prime level genus")
        B = resolve(basis, pivots, None)
        T = [{j: c*v for k, c in t.items() for j, v in B[k].items()} for t in T]

        def minus_fricke(i):
            # Continued fraction path from infinity to i/p.
            a, b, x, y = i, p, 0, 1
            row = {}
            while b:
                t, a, b = a // b, b, a % b
                n = t*x + y
                acc(row, T[x*inv[n % p] % p])
                x, y = n, x
            return row

        mod = q**precision
        pivots = {}
        if not full:
            W = [minus_fricke(i) for i in basis]
            trace = sum(row.get(i, 0) for i, row in enumerate(W))
            for i, row in enumerate(W):
                acc(row, {i: 1}, -1)
            # Odd primes split the involution. At two its nonzero Smith
            # invariants divide two, so saturate the even rows once modulo four.
            even = []
            for turn in range(2 if q == 2 else 1):
                if turn:
                    mod = 2
                    W = [{j: x // 2 for j, x in v.items()} for v in even]
                for v in W:
                    for j, P in pivots.items():
                        if j in v:
                            acc(v, P, v.pop(j) % mod)
                    v = {j: x % mod for j, x in v.items() if x % mod}
                    if v:
                        j = next((j for j, x in v.items() if x % q), None)
                        if j is None:
                            check(q == 2 and not turn, "Fricke pivot")
                            even.append(v)
                        else:
                            x = -pow(v.pop(j), -1, mod)
                            pivots[j] = {k: x*y % mod for k, y in v.items()}
            check(2*len(pivots) == genus-trace, "saturated Fricke dimension")
        base = [i for i in range(genus) if i not in pivots]
        L = len(base)
        B = resolve(base, pivots, mod)
        size = max(sum(map(abs, t.values())) for t in T)

        @lru_cache(None)
        def packed(w):
            BB = [sum(v << (8*w*k) for k, v in B[j].items()) for j in range(genus)]
            return [sum(c*BB[k] for k, c in d.items()) for d in T]

        @lru_cache(None)
        def op(ell):
            check(ell != p, "unramified Hecke operator")
            H = heil(ell)
            # A multiple of mod offsets each signed coefficient. Each digit
            # lies between zero and twice head, preventing any interdigit carry.
            head = mod*size*len(H)
            w = ((2*head).bit_length() + 7) // 8
            pad = sum(head << (8*w*i) for i in range(L))
            T1 = packed(w)
            A = []
            for j in base:
                i = basis[j]
                r = pad + sum(T1[(b+i*d)*inv[(a+i*c) % p] % p] for a, b, c, d in H)
                R = r.to_bytes(L*w, "little")
                A.append([int.from_bytes(R[k:k+w], "little") % mod for k in range(0, L*w, w)])
            return A
        return op

    def val(x, q, h=20):
        s = 0
        while s < h and x % q == 0:
            s += 1
            x //= q
        return s

    def detval(rows, q, h):
        A = [r[:] for r in rows]
        mod = q**h
        s = 0
        for i in range(len(A)):
            j = min(range(i, len(A)), key=lambda j: val(A[j][i], q, h))
            A[i], A[j] = A[j], A[i]
            d = val(A[i][i], q, h)
            s += d
            if s >= h:
                return h
            m = q**d
            mod //= m
            b = pow(A[i][i] // m, -1, mod)
            w = A[i][i+1:]
            for a in A[i+1:]:
                c = a[i] // m*b % mod
                if c:
                    a[i+1:] = [(x-c*y) % mod for x, y in zip(a[i+1:], w)]
        return s

    def sub(A, t):
        return [[x - t*(i == j) for j, x in enumerate(a)] for i, a in enumerate(A)]

    def shifted(op, ell):
        return sub(op(ell), ell+1)

    def combo(op):
        return [[x+y for x, y in zip(a, b)]
                for a, b in zip(shifted(op, 2), shifted(op, 5))]

    def mul(A, v, m):
        return [sum(x*y for x, y in zip(row, v)) % m for row in A]

    def kernel(A, q):
        piv = {}
        for row in A:
            a = list(row)
            for j, old in piv.items():
                x = a[j] % q
                if x:
                    a = [(z-x*y) % q for z, y in zip(a, old)]
            i = next((j for j, x in enumerate(a) if x % q), None)
            if i is not None:
                r = pow(a[i], -1, q)
                piv[i] = [x*r % q for x in a]
        Y = []
        for i in range(len(A[0])):
            if i not in piv:
                z = [0]*len(A[0])
                z[i] = 1
                for j, a in reversed(piv.items()):
                    z[j] = -sum(x*y for x, y in zip(a, z)) % q
                Y.append(z)
        return Y

    def lift(A):
        v, = kernel(A, 3)
        w, = kernel(list(zip(*A)), 3)
        check(sum(x*y for x, y in zip(v, w)) % 3 != 0, "simple residual root")
        i = v.index(1)
        n = len(A)
        # Replace the column of the fixed coordinate by the eigenvalue derivative.
        G = [[(-v[k] if j == i else x) % 3 for j, x in enumerate(a)] +
             [int(k == j) for j in range(n)] for k, a in enumerate(A)]
        for j in range(n):
            r = next(r for r in range(j, n) if G[r][j])
            G[j], G[r] = G[r], G[j]
            G[j] = [x*G[j][j] % 3 for x in G[j]]
            for k in range(n):
                if j != k and G[k][j]:
                    G[k] = [(x-G[k][j]*y) % 3 for x, y in zip(G[k], G[j])]
        C = [r[n:] for r in G]
        lam = 0
        for m in range(1, 6):
            M = 3**m
            b = [(lam*x-y) % (M*3) // M for x, y in zip(v, mul(A, v, M*3))]
            d = mul(C, b, 3)
            lam += M*d[i]
            d[i] = 0
            v = [x+M*y for x, y in zip(v, d)]
            check(mul(A, v, M*3) == [lam*x % (M*3) for x in v], "Hensel correction")
        check(lam == 48, "mixed eigenvalue")
        return v

    def good(p, q, ell):
        return ell != p and ell % q != 1 and pow(ell, (p-1)//q, p) != 1

    def census():
        for q, upto, step, total in [(3, 2600, 9, 64), (5, 2200, 5, 79)]:
            levels = [p for p in primes(upto) if p % step == 1]
            check(len(levels) == total, "prime census")
            overs = {}
            for p in levels:
                e = val((p-1) // gcd(12, p-1), q)
                h = 6 if p in (307, 2089) and q == 3 else e + 1
                op = symbols(p, q, h)
                if q == 3 and p in (307, 2089):
                    exceptions(p, op)
                    overs[p] = 3 if p == 307 else 9
                    continue
                for ell in primes(83):
                    if good(p, q, ell):
                        d = detval(shifted(op, ell), q, h)
                        check(d >= e, "Eisenstein divisibility")
                        if d == e:
                            break
                else:
                    raise ValueError(("no sharp witness", p, q))
            check(overs == ({307: 3, 2089: 9} if q == 3 else {}), "exception list")
            print("Fricke minus, good primes", q, total-len(overs), "of", total, "sharp", overs)

    def cubic_bound(p):
        # Minkowski generators of Cl(Q(cuberoot(p)))/2, with 3 handled separately.
        P = [ell for ell in primes(p//2 + 1) if ell != 3]
        roots = {ell: [x for x in range(ell) if pow(x, 3, ell) == p % ell] for ell in P}
        pairs = [(ell, x) for ell, X in roots.items() for x in X]
        cols = {pair: 1 << j for j, pair in enumerate(pairs)}
        piv = {}

        def add(z):
            while z:
                i = z.bit_length()-1
                if i in piv:
                    z ^= piv[i]
                else:
                    piv[i] = z
                    break

        for ell, X in roots.items():
            if len(X) == 3:
                add(sum(cols[ell, x] for x in X))

        def relation(a, b, c):
            n = abs(a**3 + p*b**3 + p*p*c**3 - 3*p*a*b*c)
            if not n:
                return
            z = 0
            if n % 3 == 0:
                if (b+2*c) % 3 == 0:
                    return
                z ^= 1 << len(cols)
            while n % 3 == 0:
                n //= 3
            for ell in P:
                if n == 1:
                    break
                if n % ell:
                    continue
                if c % ell == b % ell == a % ell == 0:
                    n //= ell**3
                    if n % ell == 0:
                        return
                    continue
                v = 0
                while n % ell == 0:
                    n //= ell
                    v += 1
                X = [x for x in roots[ell] if (a+b*x+c*x*x) % ell == 0]
                if len(X) == 1:
                    if v % 2:
                        z ^= cols[ell, X[0]]
                elif not X:
                    # Degree two prime, inverse of the linear prime.
                    check(len(roots[ell]) == 1 and v % 2 == 0, "cubic splitting")
                    if v % 4:
                        z ^= cols[ell, roots[ell][0]]
                elif len(X) == v:
                    for x in X:
                        z ^= cols[ell, x]
                else:
                    return
            if n == 1:
                add(z)

        for c in range(2):
            for b in range(-24, 25):
                for a in range(-72, 73):
                    relation(a, b, c)
        check((len(cols)+1, len(piv)) == ((29, 28) if p == 307 else (160, 158)),
              "pure cubic ideal relations")

    def residual(p, op):
        cubic_bound(p)
        u = 7 if p == 307 else 163
        check(u in primes(163) and u % 3 == 1 and
              pow(p, (u-1)//3, u) == 1 != pow(3, (u-1)//3, u), "cubic resolvent")
        # Common lines, distinguished by their first three traces.
        keys = ([(2, 2, 0), (0, 0, 1), (2, 0, 2)] if p == 307 else
                [(1, 0, 1), (2, 0, 0), (1, 1, 0), (0, 0, 2), (0, 1, 1)])
        test = [2, 5] if p == 307 else [2, 5, 11]
        signs = []
        for key in keys:
            basis = None
            for ell, t in zip((2, 3, 5), key):
                A = sub(op(ell), t)
                if basis is None:
                    basis = kernel(A, 3)
                else:
                    R = list(zip(*(mul(A, v, 3) for v in basis)))
                    basis = [mul(list(zip(*basis)), v, 3) for v in kernel(R, 3)]
            v, = basis
            check(not any(mul(op(u), v, 3)), "trace at resolvent prime")
            bits = 0
            for j, ell in enumerate(test):
                w = mul(op(ell), v, 3)
                t = w[v.index(1)]
                check(w == [x*t % 3 for x in v], "common residual line")
                bits |= int(bool(t)) << j
            signs.append(bits)
        check(signs == ([1, 2, 3] if p == 307 else [7, 5, 1, 6, 2]), "block characters")

    def elliptic_pair():
        traces = []
        for b, c in [(-214, -1153), (-43, 120)]:
            # y^2 + xy = x^3 - x^2 + b*x + c
            c4 = 9-48*b
            c6 = 27-216*b-864*c
            check(c4**3-c6**2 == 1728*2089 and c4 % 2089 != 0 and
                  pow(-c6, 1044, 2089) == 1, "split multiplicative reduction")
            row = []
            for ell in (2, 3, 5, 59):
                row.append(ell - sum((y*y+x*y-x**3+x*x-b*x-c) % ell == 0
                                     for x in range(ell) for y in range(ell)))
            traces.append(row)
        check(traces == [[1, 3, 1, -6], [1, 0, -2, -6]], "rational pair")

    def exceptions(p, op):
        residual(p, op)
        target = 2 if p == 307 else 3
        ell0 = 53 if p == 307 else 59
        check(good(p, 3, ell0), "exceptional witness")
        check(detval(combo(op), 3, 6) == 1, "two-prime combination")
        v = None
        if p == 2089:
            elliptic_pair()
            v = lift(combo(op))
            check(len(v) == 97, "Fricke minus dimension")
            full = symbols(p, 3, 11, True)
            check(detval(combo(full), 3, 11) == 10 and
                  detval(shifted(full, 59), 3, 11) == 8, "full cusp valuation")
        for ell in primes(59) + ([163] if v else []):
            A = shifted(op, ell)
            d = detval(A, 3, 6)
            check(d >= target if ell != 163 else d == 2, "single-prime valuation")
            if ell == ell0:
                check(d == target, "sharp single-prime valuation")
            if v:
                y = mul(A, v, 729)
                x = y[v.index(1)]
                check(y == [x*t % 729 for t in v], "simultaneous lift")
                check((val(x, 3, 6) == 1) == good(p, 3, ell), "local criterion")
                if ell in (59, 163):
                    check(x == (39 if ell == 59 else 414), "local shift")
        print("Eisenstein", p, "good minimum", target, "at", ell0,
              "mixed valuation 1", "unrestricted minimum 2")

    def classes(D):
        def cycle(a, b):
            S = []
            while (a, b) not in S:
                S.append((a, b))
                k = (isqrt(D)+b+(a < 0)) // (2*a)
                b = 2*a*k - b
                a, r = divmod(D-b*b, 4*a)
                check(not r, "quadratic complete quotient")
            return tuple(sorted(S[S.index((a, b)):]))

        C = {cycle(a, b) for a in range(1, isqrt(D)+1)
             for b in range(1, isqrt(D)+1, 2) if (D-b*b) % (4*a) == 0}
        k = 1
        powers = [cycle(1, 1)]
        for j in range(1, len(C)+1):
            a = 2**j
            if (D-k*k) % (4*a):
                k += a
            powers.append(cycle(a, k))
        order = powers[1:].index(powers[0]) + 1
        check((len(C), order) == {1297: (11, 11), 1129: (9, 9), 2089: (3, 1)}[D],
              "real quadratic classes")
        if D == 1297:
            check(D == 36**2+1 and powers[0] == ((1, 35), (18, 1), (18, 35)),
                  "unsigned principal cycle")
        if D == 1129:
            check(cycle(3, 1) == powers[6], "prime above three")
        if D == 2089:
            check(cycle(3, 1) != powers[0], "nonprincipal prime above three")
        return [next((powers.index(cycle(ell, b)) if cycle(ell, b) in powers else 1
                      for b in range(1, 2*ell, 2) if (D-b*b) % (4*ell) == 0), 0)
                for ell in primes(29)[1:]]

    def dihedral():
        for p in (1297, 1129, 2089):
            logs = classes(p)
            op = symbols(p, 2, 2)
            T = op(2)
            n = len(T)

            def phi(terms):
                A = [[int(i == j) for j in range(n)] for i in range(n)]
                for k in range(max(terms)-1, -1, -1):
                    A = [mul(T, v, 2) for v in A]
                    if k in terms:
                        for i in range(n):
                            A[i][i] ^= 1
                return list(zip(*A))

            if p == 1297:
                check({pow(2, j, 11) for j in range(10)} == set(range(1, 11)),
                      "irreducible cyclotomic polynomial")
                F = phi(range(11))
                K = kernel(F, 2)
                whole = symbols(p, 2, 2, True)
                T = whole(2)
                n = len(T)
                check(len(kernel(phi(range(11)), 2)) == 20, "unsplit dimension")
                T = op(2)
                check(len(K) == 10, "cyclotomic kernel")
                for v in K:
                    B = [v]
                    for _ in range(10):
                        B.append(mul(T, B[-1], 2))
                    for ell, j in zip(primes(29)[1:], logs):
                        check(mul(op(ell), v, 2) == [x ^ y for x, y in zip(B[j], B[-j])],
                              "class trace")
                print("Class module", p, "binary dimension", len(K), "class exponents", logs)
            elif p == 1129:
                for terms, dim, t in [([0, 1, 2], 2, 0), ([0, 3, 6], 6, 1)]:
                    K = kernel(phi(terms), 2)
                    check(len(K) == dim and all(mul(op(3), v, 2) == [t*x for x in v] for v in K),
                          "lower and upper conductors")
            else:
                check(not kernel(phi([0, 1, 2])+sub(op(3), 1), 2), "wrong cyclotomic test")
                K = kernel(sub(T, 1)+sub(op(3), 1), 2)
                check(len(K) == 3, "principal prime eigenspace")
                for ell, t in zip(primes(29)[1:], logs):
                    check(all(mul(op(ell), v, 2) == [t*x for x in v] for v in K),
                          "principal prime trace")
                print("Class module", p, "principal two, trace-compatible dimension", len(K))

    census()
    dihedral()


# Rational even modular symbols, projective bottom rows and Fricke paths.
def field_manin(p):
    def idx(c,d):
        return (c*pow(d,-1,p))%p if d%p else p
    def cd(x):
        return (x,1) if x<p else (1,0)
    red={}
    def reduce(x):
        x={i:n for i,n in x.items() if n}
        while x.keys() & red.keys():
            i=max(x.keys() & red.keys())
            n=x.pop(i)
            for j,v in red[i].items():
                x[j]=x.get(j,0)+n*v
                if not x[j]: x.pop(j)
        return x
    def add(terms):
        x={}
        for i,n in terms:
            x[i]=x.get(i,0)+n
        x=reduce(x)
        if x:
            i=min(x,key=lambda k:abs(x[k]))
            n=x.pop(i)
            check(all(v%n==0 for v in x.values()),(p,'relation',x,n))
            red[i]={j:-v//n for j,v in x.items()}
    for i in range(p+1):
        c,d=cd(i)
        add([(i,1),(idx(-c,d),-1)])
        add([(i,1),(idx(d,-c),1)])
    for i in range(p+1):
        c,d=cd(i)
        add([(i,1),(idx(d,-c-d),1),(idx(-c-d,c),1)])
    bas=sorted(set(range(p+1))-red.keys())
    vals=[reduce({i:1}) for i in range(p+1)]
    mat=[]
    for i in range(p+1):
        c,d=cd(i)
        terms=[idx(2*c,d),idx(c,2*d),idx(2*c,c+d),idx(c+d,2*d)]
        mat.append([sum(vals[j].get(k,0) for j in terms) for k in bas])
    for i in range(p+1):
        row=[sum(n*mat[j][k] for j,n in vals[i].items()) for k in range(len(bas))]
        check(row==mat[i],(i,row,mat[i]))
    W=[]
    for i in range(p+1):
        a,b=(0,1) if i==p else (-i,p)
        d,e=0,1
        s=[0]*len(bas)
        while b:
            q,r=divmod(a,b)
            d,e=q*d+e,d
            # path from previous (denominator e) to current (denominator d)
            # determinant of [[current,prev],[d,e]] alternates
            v=vals[idx(d,e)]
            s=[n+v.get(k,0) for n,k in zip(s,bas)]
            a,b=b,r
        W.append(s)
    # i=p gives {infty,0}, W gives {0,infty}
    W[p]=[-x for x in W[p]]
    for i in range(p+1):
        row=[sum(n*W[j][k] for j,n in vals[i].items()) for k in range(len(bas))]
        check(row==W[i],(i,row,W[i]))
    T=[mat[i] for i in bas]
    W=[W[i] for i in bas]
    check(field_mul(W,W)==field_eye(len(W)) and field_mul(W,T)==field_mul(T,W),p)
    return T,W

def field_eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]

def field_mul(A,B):
    out=[]
    for row in A:
        r=[0]*len(B[0])
        for n,b in zip(row,B):
            if n:
                r=[x+n*y for x,y in zip(r,b)]
        out.append(r)
    return out

def field_char(p):
    T,W=field_manin(p)
    n=len(T)
    I=field_eye(n)
    tr=lambda A:sum(A[i][i] for i in range(n))
    check(tr(W)%2==n%2, "Fricke trace")
    a=(n+tr(W))//2
    b=n-a-1
    R=I
    seq={1:[a],-1:[b]}
    for k in range(1,max(a,b)+1):
        R=field_mul(T,R)
        u=tr(R)
        v=sum(x*R[j][i] for i,w in enumerate(W) for j,x in enumerate(w) if x)
        check((u+v)%2==0, "projector trace")
        seq[1].append((u+v)//2)
        seq[-1].append((u-v)//2-3**k)
    def pol(s):
        c=[1]
        for h in range(1,s[0]+1):
            t=-sum(c[i]*s[h-i] for i in range(h))
            check(t%h==0,p)
            c.append(t//h)
        return c[::-1]
    return {j:pol(s) for j,s in seq.items()}

def field_trim(x):
    while x and not x[-1]:
        x.pop()
    return x

def field_sub(a,b,m=0):
    t=[u-v for u,v in zip(a+[0]*len(b),b+[0]*len(a))]
    return field_trim([z%m for z in t] if m else t)

def field_product(a,b,m=0):
    t=[0]*(len(a)+len(b))
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            t[i+j]+=x*y
    return field_trim([z%m for z in t] if m else t)

def field_div(a,b,m=0):
    check(b and (m or b[-1]==1),"valid divisor")
    t=[0]*(len(a)-len(b)+1)
    r=a[:]
    while len(r)>=len(b):
        i=len(r)-len(b)
        c=r[-1]*pow(b[-1],-1,m)%m if m else r[-1]//b[-1]
        t[i]=c
        r=field_sub(r, [0]*i+[c*j for j in b], m)
    return field_trim(t),r

def field_gcd(a,b,m):
    while b:
        a,b=b,field_div(a,b,m)[1]
    return field_product(a,[pow(a[-1],-1,m)],m)

def field_power(a,e,b,m):
    r=[1]
    while e:
        if e&1:
            r=field_div(field_product(r,a,m),b,m)[1]
        e//=2
        a=field_div(field_product(a,a,m),b,m)[1]
    return r

def field_disc(f):
    n=len(f)-1
    df=[i*f[i] for i in range(1,n+1)]
    M=[[0]*i+f+[0]*(n-2-i) for i in range(n-1)]
    M+=[[0]*i+df+[0]*(n-1-i) for i in range(n)]
    prev=1
    while len(M)>1:
        row=M.pop(0)
        for i,w in enumerate(M):
            u=[row[0]*a-w[0]*b for a,b in zip(w[1:],row[1:])]
            check(prev and all(x%prev==0 for x in u),"Bareiss divisibility")
            M[i]=[x//prev for x in u]
        prev=row[0]
    return (-1)**(n*(n-1)//2) * M[0][0]

def field_spl(f,m):
    a=[0,1]
    h=a
    c=[]
    f=[x%m for x in f]
    for i in range(1,len(f)):
        h=field_power(h,m,f,m)
        g=field_gcd(f,field_sub(h,a,m),m)
        if len(g)>1:
            check((len(g)-1)%i==0,"distinct degrees")
            c+=[i]*((len(g)-1)//i)
            f=field_div(f,g,m)[0]
        if len(f)==1: return c
    return []


# Remove the radical seen by differentiation before taking p-th roots.
def field_rad(f,p):
    derivative=field_trim([i*x%p for i,x in enumerate(f)][1:])
    g=field_gcd(f,derivative,p)
    u=field_div(f,g,p)[0]
    if len(g)==1:return u
    while True:
        t=field_gcd(g,u,p)
        if len(t)==1:break
        g=field_div(g,t,p)[0]
    check(all(not v for i,v in enumerate(g) if i%p),'radical')
    return field_product(u,field_rad(g[::p],p),p) if len(g)>1 else u

def field_index(f,p):
    h=[i%p for i in f]
    b=field_rad(h,p)
    c=field_div(h,b,p)[0]
    t=field_sub(f,field_product(b,c))
    check(all(v%p==0 for v in t),'lifting')
    return field_gcd(field_gcd(b,c,p),field_trim([v//p%p for v in t]),p)

def field_pock(n):
    from math import gcd, isqrt, prod
    divisors={
        1089951135204631559833: (13275882666589,),
        13275882666589: (5051,177929),
        449531828286229614392569: (2389166917664123,),
        2389166917664123: (1223716477,),
        520293513207723644846291941973988137: (151889273083,23123601989281),
        23123601989281: (1235235149,),
        151889273083: (88741,95089),
        215080688866081: (661,1025551),
        135630553079599471: (1507006145328883,),
        1507006145328883: (4069404107,),
    }
    if n not in divisors:
        return n>=2 and all(n%i for i in range(2,isqrt(n)+1))
    factors=divisors[n]
    F=prod(factors)
    return ((n-1)%F==0 and F*F>n and pow(2,n-1,n)==1
            and all(field_pock(q) and gcd(pow(2,(n-1)//q,n)-1,n)==1 for q in factors))

def field_cycles(f, expected):
    for q,c in expected.items():
        check(field_pock(q) and field_disc(f)%q and field_spl(f,q)==c, ('Frobenius',q,c))

def audit_fields():
    from math import factorial, prod, isqrt
    # n-cycle, (n-1)-cycle and sole even part 2.
    data={
        509: (83,53,37,(2,2,2,2,3,3,3,13,1277,3691783,42330311),1),
        521: (23,3,131,(1089951135204631559833,),1),
        569: (11,103,29,(73,449531828286229614392569),1),
        631: (2,7,43,(6827,215080688866081,135630553079599471,182645809,182645809),182645809),
        701: (17,47,107,(53,520293513207723644846291941973988137,103597411,103597411),103597411)
    }
    for level in [97,127,137,173,293,491,*data]:
        check(field_pock(level),'prime level')
        f=field_char(level)[1]
        if level==491:
            f,r=field_div(f,[-1,-1,1])
            check(not r,'quadratic cofactor')
        n=len(f)-1
        disc=field_disc(f)
        index=None
        if level in data:
            a,b,c,d,index=data[level]
            check(all(field_pock(q) for q in set(d)) and prod(d)==disc,'discriminant factors')
            field_cycles(f,{a:[n],b:[1,n-1]})
            h=field_spl(f,c)
            check(field_pock(c) and disc%c and sum(h)==n and [i for i in h if i%2==0]==[2],'transposition')
            for q in sorted(set(d)):
                if d.count(q)>1:
                    witness=field_index(f,q)
                    check((witness!=[1])==(q==index),'index criterion')
                    if q==index:
                        check(d.count(q)==2 and len(witness)==2,'index exponent')
            if index>1:
                check(all(field_index(f,q)==[1] for q in range(2,500) if field_pock(q)),'small prime test')
            group='S'+str(n)
        elif n==3:
            field_cycles(f,{2:[3]})
            check(isqrt(disc)**2==disc,'cyclic cubic')
            group='C3'
        elif n==4:
            field_cycles(f,{2:[4],11:[1,1,2]})
            d,c,b,a,_=f
            z=-1 if level==137 else -2
            check(z**3-b*z*z+(a*c-4*d)*z+4*b*d-a*a*d-c*c==0,'pair partition')
            group='D4'
        elif level==293:
            field_cycles(f,{2:[8],17:[1,1,6]})
            g=[-1,-8,-4,3,1]
            y=[2,-1,-4,1,1]
            r=[]
            for t in reversed(g):
                r=field_sub(field_div(field_product(r,y),f)[1],[-t])
            check(not r,'quartic subfield')
            field_cycles(g,{2:[4],7:[1,3],13:[1,1,2]})
            order=2**4*factorial(4)
            check((order,order*105)==(384,factorial(8)),'wreath order')
            group='C2 wr S4'
        else:
            field_cycles(f,{3:[10],11:[1,4,5],61:[2,3,5]})
            A=[-1,6,-8,-8,3,2]
            B=[1,-4,-2,2,1]
            check(field_sub(field_product(A,A),field_product([5],field_product(B,B)))==[4*x for x in f],'quadratic norm')
            order=2*factorial(5)**2
            check((order,order*126)==(28800,factorial(10)),'wreath order')
            group='S5 wr C2'
        print('Hecke',level,group,'disc',disc,'index',index,'coefficients',f)


def longest(a):
    # Each residue class modulo the step breaks into constant runs.
    best=(1,0,1)
    for h in range(1,len(a)):
        if h*best[0]>=len(a):
            break
        for i in range(h):
            s=i
            for j in range(i+h,len(a),h):
                if a[j]!=a[s]:
                    s=j
                best=max(best,((j-s)//h+1,s,h))
    return best

def audit_words():
    def res(i,p):
        return int(pow(i,(p-1)//2,p)==1)
    w=[res(i,113)^(i&1) for i in range(1131)]
    check(all(x+y==1 for x,y in zip(w,w[113:])),"antiperiod")
    check(longest(w[:1025])[0]==longest(w[:1130])[0]==5,"five terms")
    check(longest(w)[0]==6 and w[::226]==[0]*6,"period threshold")
    check(longest([res(i,1033) for i in range(1025)])[0]==8,"residue comparison")
    for p,period,mask,bits,n,k in [(11,4,3,4228,177,5),(113,2,1,33,1131,6)]:
        seq=[res(i,p)^((mask>>(i%period))&1) if i%p else (bits>>(i//p))&1 for i in range(n)]
        check(longest(seq)[0]==k-1,"progression lower witness")
    check(min(longest([(m>>j)&1 for j in range(8)])[0] for m in range(256))==2 and
          min(longest([(m>>j)&1 for j in range(9)])[0] for m in range(512))==3,"three terms")
    def omega(n):
        count=0
        while n>1:
            p=next((p for p in range(2,isqrt(n)+1) if n%p==0),n)
            count+=1
            n//=p
        return count
    def ternary(n):
        t=0
        while n:
            t+=n%3
            n//=3
        return t
    def holes(n):
        return (n&1)^next(i&1 for i,p in enumerate([3,5,7,11,13]) if (n+1)%p)
    seqs=[omega,lambda n:isqrt(2*n**6),lambda n:n.bit_count()^ternary(n),
          lambda n:isqrt(3*n**4),lambda n:isqrt(2*n**4),holes,lambda n:int(omega(n)==1)]
    runs=[longest([f(i)&1 for i in range(1025)]) for f in seqs]
    check([x[0] for x in runs]==[15,17,19,25,43,171,511],"progressions")
    check(all((n-ternary(n))%2==0 for n in range(1025)),"binary automatic control")
    check(2*13**4-239**2==1 and runs[4]==(43,443,13),"Pell")
    print("Progressions (length,start,step)",runs,"anti-period prefix",1130)


def audit_five():
    # One bit per five-term progression, two bitplanes per color.
    n=178
    ap=[sum(1<<(i+d*j) for j in range(5)) for d in range(1,(n-1)//4+1) for i in range(n-4*d)]
    masks=[0]*n
    for j,a in enumerate(ap):
        for i in bitids(a):
            masks[i]|=1<<j
    allbits=(1<<n)-1
    m=n//2
    mid=1<<m
    low=mid-1
    # Normalize the central right bit to one. Reflection followed by
    # renormalization is also a solution. Compare four symmetric pairs.
    def canonical(t):
        a=t if t&16 else t^255
        b=int(format(t,'08b')[::-1],2)
        return a<=(b if b&16 else b^255)
    keep=[canonical(i) for i in range(256)]
    def search(r,s,a,b,c,d,u,v):
        while u or v:
            if u&v or r&v or s&u:
                return 1
            if not u:
                r,s,a,b,c,d,u,v=s,r,c,d,a,b,v,u
            x=u&-u
            u-=x
            r|=x
            t=masks[x.bit_length()-1]
            near=a&b&t
            a,b=a^t,b^(a&t)
            while near:
                z=near&-near
                outside=ap[z.bit_length()-1]&~r
                if outside&u or not outside:
                    return 1
                v|=outside&~s
                near-=z
        f=allbits^(r|s)
        if not ((f>>(m-4))&255) and not keep[(r>>(m-4))&255]:
            return 1
        check(f!=0,"five-term countercoloring")
        hi=f>>m
        left=(f&low).bit_length()-1
        right=m+(hi&-hi).bit_length()-1 if hi else n+1
        x=1<<(left if m-left<=right-m else right)
        return 1+search(r,s,a,b,c,d,x,0)+search(r,s,a,b,c,d,0,x)
    nodes=search(0,0,0,0,0,0,mid,0)
    check(nodes==802127,"search tree size")
    print("Five-term forcing length",n,"search nodes",nodes)


def audit_erdos():
    """Size colorings and their largest monochromatic Boolean sublattices."""
    from math import isqrt

    def maximum(levels, stop):
        if not levels:
            return 0
        best = len(levels)
        allowed = set(levels)

        def extend(ideals, bit):
            nonlocal best
            best = max(best, len(ideals))
            top = ideals[-1][1]
            for value in levels:
                if value <= top:
                    continue
                weight = value - top
                for down, height in ideals:
                    if height + weight not in allowed:
                        continue
                    # New ideals containing the added maximal block are
                    # precisely the old ideals containing all its predecessors.
                    extra = [(i | bit, h + weight) for i, h in ideals if i & down == down]
                    if all(h in allowed for _, h in extra):
                        extend(ideals + extra, bit << 1)
                        if best >= stop:
                            return

        extend([(0, levels[0])], 1)
        return best

    def classes(word):
        return [[i for i, c in enumerate(word) if c == color] for color in '01']

    def equality(word):
        return all(maximum(c, len(c) + 1) == len(c) for c in classes(word))

    counts, progression_free = [], []
    for n in range(1, 12):
        tight = free = 0
        for mask in range(1 << n):
            word = '0' + format(mask, '0' + str(n) + 'b')
            tight += equality(word)
            free += not any(word[a] == word[a + d] == word[a + 2*d]
                            for d in range(1, n // 2 + 1) for a in range(n + 1 - 2*d))
        counts.append(tight)
        progression_free.append(free)
    check(counts == [2, 3, 5, 7, 10, 12, 13, 12, 6, 2, 0], 'chain equality census')
    check(progression_free[6] > 0 and progression_free[7] == 0, 'first forced triple')
    witnesses = ('000101100110', '0010001101001', '00100011010011',
                 '001001110010110', '0010011100101100', '00100111010011001')
    scores = []
    for n, word in enumerate(witnesses, 11):
        pair = tuple(maximum(c, len(c) + 2) for c in classes(word))
        check(len(word) == n + 1 and sum(pair) == n + 2, 'sublattice witness')
        scores.append(pair)
    print('Size colorings tight up to complement', counts, 'witness scores', scores)
    print('Sublattice sum minima', list(range(2, 12)) + list(range(13, 19)))

    p = 1033
    check(all(p % i for i in range(2, isqrt(p) + 1)), 'Legendre modulus')
    for zero in (0, 1):
        signs = [zero] + [int(pow(i, (p - 1) // 2, p) == p - 1) for i in range(1, 1025)]
        best = 1
        for d in range(1, len(signs)):
            runs = [1] * d
            for i in range(d, len(signs)):
                runs.append(1 if signs[i] != signs[i - d] else runs[i - d] + 1)
            best = max(best, max(runs))
        check(best == 8, 'Legendre progression maximum')
    # A short progression and four period blocks give six incomparable blocks.
    for mask in range(512):
        def color(i):
            return (mask >> (i % 226)) & 1
        a, d = next((a, d) for d in range(1, 5) for a in range(9 - 2*d)
                    if color(a) == color(a + d) == color(a + 2*d))
        levels = [a + (j & 3).bit_count() * d + (j >> 2).bit_count() * 226 for j in range(64)]
        check(max(levels) <= 1024 and len(set(map(color, levels))) == 1, 'mixed antichain')
    print('Equal-block sizes 128 and 16. Periodic mixed-block witness at least 64.')


# Two specified secant conventions for an underdetermined spectral statement.
def pg_incidence(q):
    from itertools import combinations
    from collections import Counter
    def norm(P):
        u=pow(next(x for x in P if x%q),-1,q)
        return tuple(x*u%q for x in P)
    def cross(X,Y):
        a,b,c=X
        d,e,f=Y
        return norm((b*f-c*e,c*d-a*f,a*e-b*d))
    if q==43:
        K=[(1,pow(4,j,q),a*pow(-2,j,q)%q) for a in (1,17) for j in range(7)]
        K.extend([(1,0,0),(0,1,0)])
    else:
        sq=sorted({i*i%q for i in range(q)})
        beta=next(i for i in range(2,q) if i not in sq)
        K=[(1,i,i*i%q) for i in sq]+[(1,0,(-beta)%q)]
    k=len(K)
    lines=[cross(A,B) for A,B in combinations(K,2)]
    n=len(lines)
    check(k==(16 if q==43 else (q+3)//2) and len(set(lines))==n,'arc')
    pencils={}
    for i,s in enumerate(lines):
        for j,t in enumerate(lines[:i]):
            P=cross(s,t)
            pencils.setdefault(P,set()).update((i,j))
    for x in K:
        check(len(pencils.pop(x))==k-1,'point pencil')
    hist=Counter(map(len,pencils.values()))
    hist[1]=n*(q-1)-sum(m*v for m,v in hist.items())
    check(k+sum(hist.values())==q*q+q+1,'complete arc')
    def build(only_three):
        W=[[0]*n for _ in lines]
        for s in pencils.values():
            if only_three and len(s)!=3:
                continue
            for i,j in combinations(s,2):
                W[i][j]=W[j][i]=len(s)-2
        return W
    return sorted(hist.items()),build(False),build(True)

def pg_signs(W,b,h=1):
    # Inertia of bI-W on the zero-sum subspace, basis e_i-e_last.
    n=len(W)-1
    M=[[b*(1+int(i==j))-h*(W[i][j]-W[i][-1]-W[-1][j]) for j in range(i+1)] for i in range(n)]
    neg=0
    prev=1
    for k,row in enumerate(M):
        x=row[k]
        check(x,'nonzero principal minor')
        neg+=int(x*prev<0)
        for i in range(k+1,n):
            u=M[i]
            for j in range(k+1,i+1):
                v=x*u[j]-u[k]*M[j][k]
                u[j],rem=divmod(v,prev)
                check(rem==0,'exact condensation')
        prev=x
    return neg

def pg_witness(W,b):
    n=len(W)
    def mult(v):
        return [sum(a*c for a,c in zip(row,v)) for row in W]
    u=[(j+7)**3%137-68 for j in range(n)]
    for _ in range(96):
        t=[x+20*y for x,y in zip(mult(u),u)]
        s=sum(t)
        v=[n*x-s for x in t]
        m=max(map(abs,v))
        u=[10**5*x//m for x in v]
    v=[n*x-sum(u) for x in u]
    y=mult(v)
    a=sum(map(sum,W))-n*b
    d=sum(x*(z-b*x) for x,z in zip(v,y))
    check(a>0 and a*d>sum(y)**2,'positive two-dimensional restriction')

def audit_pg():
    from fractions import Fraction as F
    for q in (19,23,29,31,37,41,43):
        hist,W,T=pg_incidence(q)
        n=len(W)
        mu=F(sum(map(sum,W)),2*n)
        nu=F(sum(map(sum,T)),2*n)
        print('Plane',q,'external multiplicities',hist,'mean degrees',mu,nu)
        if q in (19,23):
            lo=11 if q==19 else 15
            hi=lo+1
            check(pg_signs(W,lo)>0 and pg_signs(W,hi)==0,'centered all triples')
            check(pg_signs(T,7)==0,'centered exact triples')
            check((hi-1)**2<8*(mu-1) and 36<8*(nu-1),'Feng-Li comparison')
        if q in (29,31,37):
            b,h={29:(31,1),31:(35,1),37:(95,2)}[q]
            check(pg_signs(W,b,h)==0 and (b-h)**2<8*h*h*(mu-1),"centered upper bound")
        if q in (41,43):
            b=57 if q==41 else 27
            check((b-1)**2>8*(mu-1),'strict upper benchmark')
            pg_witness(W,b)
    check(F(20625919,1617856)>F(431,40)>F(43,4),'rational ordering')


def main():
    cover_parts()
    audit_atoms()
    audit_determinant()
    audit_lie()
    audit_physics()
    audit_distance()
    audit_eis()
    audit_fields()
    audit_words()
    audit_five()
    audit_erdos()
    audit_pg()
    audit_cfi()
    audit_isotopies()
    print("All implemented exact checks passed. Scope and counterexamples are in the report.")

if __name__ == "__main__":
    main()


