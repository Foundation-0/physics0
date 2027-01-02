#!/usr/bin/env python3
"""Finite certificates over Z, Q and finite fields.
Run with python3 -I -B. No input files, randomness or reference modules.
Polynomials are in ascending order unless stated otherwise.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, gcd, isqrt, lcm
from operator import or_


def check(condition, detail):
    if not condition:
        raise ArithmeticError(str(detail))


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def transpose(a):
    return [list(c) for c in zip(*a)]


def mul(a, b):
    cols = transpose(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def det(a):
    if not a:
        return 1
    return sum((-1)**i * c * det([r[:i]+r[i+1:] for r in a[1:]])
               for i, c in enumerate(a[0]) if c)


# Maximal and Eichler orders, with explicit level structures


def order_two(p):
    """B=(-2,-p), numerators in the basis 1,i,j,ij, denominator 4."""
    basis = [(4,0,0,0), (0,4,0,0), (2,2,2,0), (2,1,0,1)]
    norm = (1,2,p,2*p)

    def member(v):
        a,b,c,d = v
        return c%2 == (a-c-2*d)%4 == (b-c-d)%4 == 0

    def times(v,w):
        a,b,c,d = v
        e,f,g,h = w
        return (a*e-2*b*f-p*c*g-2*p*d*h, b*e+a*f+p*(c*h-d*g),
                a*g+c*e+2*(d*f-b*h), a*h+d*e+b*g-c*f)

    for v,w in product(basis,repeat=2):
        x = times(v,w)
        check(all(t%4==0 for t in x) and member([t//4 for t in x]), 'order')
    check(Fraction(det(basis),4**4) == Fraction(1,8), 'index')
    gram = [[Fraction(sum(k*x*y for k,x,y in zip(norm,v,w)),8)
             for v in basis] for w in basis]
    check(det(gram)==p*p and p%8==5, 'trace form')
    return basis,gram,norm,member,times


def eichler():
    basis,gram,norm,member,times = order_two(13)
    elements = {n:[] for n in (1,2,3,5,7,13)}
    box = [isqrt(16*13//k) for k in norm]
    for v in product(*(range(-r,r+1) for r in box)):
        if not member(v) or v <= (0,0,0,0):
            continue
        n,r = divmod(sum(k*t*t for k,t in zip(norm,v)),16)
        check(r==0, 'integrality')
        if n in elements:
            elements[n].append(v)
    check([len(v) for v in elements.values()]==[1,3,4,6,8,1], 'norm counts')
    print('B13 order Gram',gram,'norm representatives',elements)
    for q in (3,5,7):
        r,s = next((r,s) for r,s in product(range(q),repeat=2)
                   if (r*r+2*s*s+13)%q==0)
        def split(v):
            a,b,c,d = v
            return tuple(t*pow(4,q-2,q)%q for t in
                         (a+c*r-2*d*s,-2*b+2*c*s+2*d*r,b+c*s+d*r,a-c*r+2*d*s))
        images = list(map(split,basis))
        check(det(images)%q, 'full matrix algebra')
        def multiply(v,w):
            return tuple(t//4 for t in times(v,w))
        for v,w in product(basis,repeat=2):
            a,b,c,d = split(v)
            e,f,g,h = split(w)
            check(split(multiply(v,w))==tuple(t%q for t in
                  (a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h)), "algebra map")
        # Preimage of the stabilizer of the first coordinate line.
        pre = [list(row) for row in basis]
        for i in (0,2,3):
            pre[i] = [x-images[i][2]*y for x,y in zip(basis[i],basis[1])]
        pre[1] = [q*x for x in basis[1]]
        check(det(pre)==q*det(basis) and all(split(v)[2]==0 for v in pre),
              'Eichler index')
        for v,w in product(pre,repeat=2):
            check(member(multiply(v,w)) and split(multiply(v,w))[2]==0,'Eichler order')
        print('O(13,q) basis times four',q,pre)
        lines = [(1,i) for i in range(q)]+[(0,1)]
        def line(x,y):
            if x%q:
                return y*pow(x,q-2,q)%q
            return q if y%q else None
        def action(v):
            a,b,c,d = split(v)
            return [line(a*x+b*y,c*x+d*y) for x,y in lines]
        def perm(n):
            if n==13:
                return tuple(action(elements[13][0]))
            dual = {}
            for v in elements[q]:
                points = action(v)
                check(points.count(None)==1 and len(set(points))==2, 'rank one')
                dual[points.index(None)] = next(t for t in points if t is not None)
            return tuple(dual[i] for i in range(q+1))
        F,D = perm(13),perm(q)
        FD = tuple(F[i] for i in D)
        B = [[sum(action(v)[i]==j for v in elements[2]) for j in range(q+1)]
             for i in range(q+1)]
        check(B==transpose(B) and all(sum(row)==3 for row in B), 'regular')
        for P in (F,D,FD):
            check(all(P[P[i]]==i and all(B[P[i]][P[j]]==B[i][j] for j in P)
                      for i in range(q+1)), 'involution or commutation')
        fixed = tuple(sum(x==i for i,x in enumerate(P)) for P in (F,D,FD))
        check(fixed[:2]=={3:(0,0),5:(0,2),7:(2,2)}[q], 'AL traces')
        if q==5:
            advertised = ((2,3,0,1,5,4),(0,3,2,1,5,4))
            label = next(L for L in permutations(range(6))
                         if all(P[L[i]]==L[R[i]] for P,R in zip((F,D),advertised)
                                for i in range(6)))
            print('level 65 simultaneous conjugacy',label)
            check(len({F,D,FD,tuple(range(6))})==4 and fixed[2]==4
                  and all(B[i][i]==0 for i in F), 'Klein four')
        if q==3:
            check(F==D and FD==tuple(range(4)), "level 39 action")
            lab = next(L for L in permutations(range(4)) if B[L[0]][L[3]]==2
                       and B[L[0]][L[2]]==1 and tuple(F[t] for t in L)==L[::-1])
            A = [[B[i][j] for j in lab] for i in lab]
            W = tuple(lab.index(F[i]) for i in lab)
            check(A==[[0,0,1,2],[0,1,1,1],[1,1,1,0],[2,1,0,0]], 'labelling')
            print('lift labelling',lab,'A',A,'W',W)
        print('level',13*q,'split',r,s,'B2',B,'F,D,FD',F,D,FD,'traces',fixed)
    return A,W


# Independent supersingular Hecke matrices and discriminant counts


def class_numbers(bound):
    """All negative discriminants up to bound. Primitive reduced forms."""
    counts = [0]*(bound+1)
    for a in range(1,isqrt(bound//3)+1):
        for b in range(a+1):
            for c in range(a,(bound+b*b)//(4*a)+1):
                if gcd(a,b,c)==1:
                    counts[4*a*c-b*b] += 1 if b in (0,a) or a==c else 2
    return counts


def characteristic(M):
    n = len(M)
    v, tr, c = eye(n), [n], [1]
    for j in range(1,n+1):
        v = mul(v,M)
        tr.append(sum(v[i][i] for i in range(n)))
        q,r = divmod(-sum(c[i]*tr[j-i] for i in range(j)), j)
        check(r==0,'non-integral coefficient')
        c.append(q)
    return tuple(c[::-1])


def unit_quotient(M,perm,sign):
    """Restriction to functions F(x^p)=sign*F(x)."""
    S = [i for i,j in enumerate(perm) if i<j or (i==j and sign==1)]
    return [[M[i][j]+(sign*M[i][perm[j]] if j!=perm[j] else 0)
             for j in S] for i in S]


def deuring(p,ells):
    d = next(t for t in range(2,p) if pow(t,(p-1)//2,p)==p-1)

    def times(z,w):
        a,b = z
        c,e = w
        return ((a*c+d*b*e)%p,(b*c+a*e)%p)

    def inverse(z):
        a,b = z
        n = (a*a-d*b*b)%p
        check(n,'pole')
        r = pow(n,p-2,p)
        return a*r%p,-b*r%p

    def shift(z,k):
        return ((z[0]+k)%p,z[1])

    def value(t,f):
        a,b = 0,0
        x,y = t
        for c in reversed(f):
            a,b = (x*a+d*y*b+c)%p,(y*a+x*b)%p
        return a,b

    # Omit the common monomial in the Hasse coefficient of (x^3+3t x+2t)^m.
    m = (p-1)//2
    terms = []
    for i in range((m+1)//2,(2*m)//3+1):
        a,b = 2*m-3*i,2*i-m
        terms.append(comb(m,i)*comb(m-i,a)*3**a*2**b%p)
    terms.reverse()
    J = []
    if p%3==2:
        J.append((0,0))
    if p%4==3:
        J.append((1728%p,0))
    for z in product(range(p),repeat=2):
        if value(z,terms)==(0,0):
            J.append(times(times((1728,0),z),inverse(shift(z,1))))
    J.sort()
    check(len(J)==len(set(J))==p//12+{1:0,5:1,7:1,11:2}[p%12],'Deuring count')
    F = [J.index((a,-b%p)) for a,b in J]
    u = [6 if z==(0,0) else 4 if z==(1728%p,0) else 2 for z in J]
    check(sum(Fraction(1,t) for t in u)==Fraction(p-1,24),'mass')
    tables = {}
    for ell in ells:
        # X_0(ell) rational parameter. Cubic or quartic cover.
        B = [[0]*len(J) for _ in J]
        for t in product(range(p),repeat=2):
            if t==(0,0):
                continue
            v = inverse(t)
            if ell==2:
                j = times(value(t,(4096,768,48,1)),v)
            elif ell==3:
                j = times(value(t,(729,756,270,36,1)),v)
            else:
                check(ell==5 and p==101, "X0(5) scope")
                a = value(t,(5,10,1))
                j = times(times(a,a),times(a,v))
            if j not in J:
                continue
            if ell==2:
                k = times(times(v,v),value(t,(256**3,3*256**2,768,1)))
                e = 3 if t==(-16%p,0) else 2 if t==(8%p,0) else 1
            elif ell==3:
                k = times(times(times(v,v),v),times(shift(t,27),
                          value(t,(243**3,3*243**2,729,1))))
                e = 3 if t==(-3%p,0) else 2 if j==(1728%p,0) else 1
            else:
                a = value(t,(3125,250,1))
                t2 = times(v,v)
                k = times(times(times(a,a),a),times(times(t2,t2),v))
                e = 3 if j==(0,0) else 1
            B[J.index(j)][J.index(k)] += e
        check(all(sum(row)==ell+1 for row in B),'Hecke degrees')
        check(all(B[i][j]*u[j]==B[j][i]*u[i] and B[F[i]][F[j]]==B[i][j]
                  for i in F for j in F),'detailed balance or Frobenius')
        tables[ell] = B
    return d,J,F,u,tables


def audit_atlas(h):
    data,cm = {},{}
    ogg = [2,3]
    valuations = []
    for p in range(5,194):
        if not prime(p):
            continue
        d,J,F,u,T = deuring(p,(2,3,5) if p==101 else (2,3))
        n = len(J)
        check(all(F[F[i]]==i for i in F),'involution')
        fixed = sum(i==j for i,j in enumerate(F))
        check(2*fixed == (h[4*p] if p%4==1 else h[p]*(4 if p%8==3 else 2))
              and fixed>=1,'trace formula')
        if n==fixed:
            ogg.append(p)
        W = [lcm(*u)//e for e in u]
        check((W==[1]*n)==(p%12==1 or p in (5,7))
              and (max(u)==2)==(p%12==1),'unit weights')
        for A,B in combinations(list(T.values())+[[eye(n)[i] for i in F]],2):
            check(mul(A,B)==mul(B,A),'commutation')
        if p%4==1:
            m = (p-1)//gcd(12,p-1)
            check(4*(m & -m)==((p-1)&(1-p)),'valuation')
            valuations.append((p,m))
        for ell,B in T.items():
            a = characteristic(unit_quotient(B,F,-1))
            b = remove_root(characteristic(unit_quotient(B,F,1)),ell+1)
            check(characteristic(B)==convolution(convolution(a,b),(-ell-1,1)),
                  'factorization by signs')
            data[p,ell] = a,b
        a,b = data[p,2]
        if p<101:
            check(max(len(a),len(b))<=7, 'earlier heptic?')
        print('prime',p,'h',n,'trace',fixed,'Wwt',W,'T2 Fricke +/-',a,b)
        if p in (17,73,83,97,101,109,113):
            cm[p] = F,u,T[2],cm_tables(p,F,u,T[3],h)
        if p in (101,109):
            order_two(p)
        if p==101:
            check(data[p,5][0]==(1,1) and fixed==7 and sorted(u)==[2]*8+[6], '101 T5')
        if p==37:
            L = sorted(F,key=lambda i:F[i]!=i)
            check([[T[2][i][j] for i in L] for j in L]==[[1,1,1],[1,0,2],[1,2,0]], "B37 graph")
        if p in (101,109):
            print('d,J,F,u,Hecke',d,J,F,u,T)
    check(ogg==[2,3,5,7,11,13,17,19,23,29,31,41,47,59,71], 'Ogg primes through 193')
    check(len(data)==85, "prime and Hecke coverage")
    check(len(valuations)==20,'valuation count')
    print('p and m',valuations)
    return data,cm


# Frobenius, integral lattices and real-root certificates


def convolution(f,g):
    c = [0]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        for j,y in enumerate(g):
            c[i+j] += x*y
    return tuple(c)


def remove_root(f,a):
    u = list(f)
    for k in range(len(u)-1,0,-1):
        u[k-1] += a*u[k]
    check(u[0]==0,'root')
    return tuple(u[1:])


def field_remainder(f,g,p):
    u = list(f)
    inv = pow(g[-1],p-2,p) if p else Fraction(1,g[-1])
    while len(u)>=len(g):
        t = inv*u[-1]
        for k,y in enumerate(reversed(g)):
            u[-1-k] -= t*y
            if p:
                u[-1-k] %= p
        u.pop()
    while u and not u[-1]:
        u.pop()
    return tuple(u)


def splitting(f,p):
    """Degrees via fixed points of Frobenius powers. Empty if inseparable."""
    check(prime(p),'prime')
    h = tuple(c%p for c in f)
    x = (0,1)
    z,degs = x,[]
    for k in range(1,len(h)):
        v = (1,)
        for b in bin(p)[2:]:
            v = field_remainder(convolution(v,v),h,p)
            if b=='1':
                v = field_remainder(convolution(v,z),h,p)
        z = v
        u = list(v)+[0,0]
        u[1] = (u[1]-1)%p
        a,b = h,field_remainder(u,h,p)
        while b:
            a,b = b,field_remainder(a,b,p)
        count,r = divmod(len(a)-1-sum(j for j in degs if k%j==0),k)
        check(count>=0 and r==0,'fixed points')
        degs.extend([k]*count)
        if sum(degs)==len(h)-1:
            return tuple(degs)
    return ()


def sturm(f,L,H):
    deriv = tuple(i*f[i] for i in range(1,len(f)))
    seq = [f,deriv]
    while len(seq[-1])>1:
        r = field_remainder(seq[-2],seq[-1],0)
        check(r,'multiple root')
        seq.append(tuple(-x for x in r))
    def changes(t):
        values = [sum(c*t**i for i,c in enumerate(g)) for g in seq]
        check(values[0], 'endpoint')
        signs = [v>0 for v in values if v]
        return sum(a!=b for a,b in zip(signs,signs[1:]))
    return changes(L)-changes(H)


def newton_traces(f):
    n = len(f)-1
    tr = [n]
    for j in range(1,2*n):
        tr.append(-sum(f[n-i]*tr[j-i] for i in range(1,min(j-1,n)+1))
                  -(j*f[n-j] if j<=n else 0))
    return tr


def order_data(f):
    n = len(f)-1
    tr = newton_traces(f)
    delta = det([tr[j:j+n] for j in range(n)])
    check(delta>0,"trace discriminant")
    odd,remaining = delta,delta
    while odd%2==0:
        odd //= 2
    for l in range(3,isqrt(odd)+1,2):
        check(odd%(l*l),'possible odd index')
    def integral(a):
        # a is a rational power-basis vector. Clear its denominators once.
        den = lcm(*(x.denominator for x in a))
        z = tuple(int(x*den) for x in a)
        c,v,t = [1],(1,),[n]
        for j in range(1,n+1):
            v = list(convolution(v,z))
            while len(v)>n:
                lead = v.pop()
                for k in range(1,n+1):
                    v[-k] -= lead*f[n-k]
            t.append(sum(x*y for x,y in zip(tr,v)))
            b,r = divmod(-sum(c[i]*t[j-i] for i in range(j)),j)
            check(r==0,'Newton divisibility')
            if b%den**j:
                return False
            c.append(b)
        return True
    basis,steps = eye(n),[]
    while True:
        # Any strict 2-primary integral enlargement contains such a half-vector.
        for mask in range(1,1<<n):
            y = [Fraction(sum(x for i,x in enumerate(col) if (mask>>i)&1),2)
                 for col in zip(*basis)]
            if integral(y):
                basis[mask.bit_length()-1] = y
                steps.append(mask)
                check(remaining%4==0,'index bound')
                remaining //= 4
                break
        else:
            break
    check(abs(det(basis))*(1<<len(steps))==1,'covolume')
    print('order',f,'disc power',delta,'half steps',steps,
          'terminal masks',(1<<n)-1,'field disc',remaining)
    return delta,1<<len(steps),remaining


def rh_check(f,ell):
    # Compose t^n f(1/t+ell*t) and eliminate sqrt(x) from f(sqrt(x)).
    n = len(f)-1
    R = [0]*(2*n+1)
    Q = [0]*(n+1)
    for j,x in enumerate(f):
        for k in range(j+1):
            R[n-j+2*k] += x*comb(j,k)*ell**k
        for k,y in enumerate(f):
            if (j+k)%2==0:
                Q[(j+k)//2] += x*y*(-1)**(n+k)
    check(all(R[n+i]==ell**i*R[n-i] for i in range(n+1)), 'reciprocity')
    check(sturm(f,-4,4)==sturm(Q,0,4*ell)==n and Q[-1]==R[0]==1, 'RH')
    print('101b',ell,'squared roots',Q,'Bass',R)


def audit_fields(data):
    a,f = data[101,2]
    b,g = data[101,3]
    check((a,b)==((0,1),(2,1)) and f==(14,-43,-16,47,2,-13,0,1)
          and g==(68,13,-96,4,38,-7,-4,1), '101 split')
    rh_check(f,2)
    rh_check(g,3)
    types = {}
    for q in range(2,600):
        if prime(q):
            kind = splitting(f,q)
            if kind:
                types.setdefault(kind,q)
    print('101b types below 600',types)
    check(len(types)==12 and types[(7,)]==29 and types[(1,6)]==5
          and types[(1,1,5)]==17 and types[(1,1,1,1,3)]==109
          and splitting(f,3)==(3,4) and splitting(f,883)==(1,1,1,1,1,2),'S7')
    check(prime(17568767) and order_data(f)==(2**18*17568767,64,1124401088),
          '101 field')
    check(data[11,2][1]==(2,1) and splitting(data[23,2][1],2)==(2,), '11/23')
    for p,ir,cy,tr in ((41,3,5,5),(47,2,3,43),(59,3,7,61),(83,3,5,313),
                       (97,3,2,23),(109,5,2,19)):
        h = data[p,2][1]
        if p==109:
            h = remove_root(h,1)
        n = len(h)-1
        check(splitting(h,ir)==(n,) and splitting(h,cy)==(1,n-1)
              and splitting(h,tr)==(1,)*(n-2)+(2,), ('symmetric',p))
        print('symmetric group',p,n,'cycle primes',ir,cy,tr)
        if p in (83,97,109):
            check(order_data(h)[2]=={83:9059636,97:2777,109:7537}[p],'field disc')
    for p in (97,109):
        h = data[p,2][0]
        check(h=={97:(-1,3,4,1),109:(-1,-1,2,1)}[p]
              and splitting(h,2)==(3,),'cyclic cubic')
        for x in range(4):
            t = x+1 if p==97 else -x-1
            check(sum(c*x**k for k,c in enumerate(h))==
                  (1 if p==97 else -1)*(t**3+t*t-2*t-1),'real cyclotomic')
    lo,hi = data[157,2]
    for h,q,k in ((lo,2,3),(hi,3,5)):
        n = len(h)-1
        B = Fraction(2828,1000)
        check(splitting(h,q)==(n,) and sturm(h,-B,B)==n and B*B<8
              and sturm(h,-2,2)==k,'157 Sturm')
    check(splitting((-9,-5,2,1),2)==(3,), '113 cubic')
    print('157 Sturm 2828/1000',len(lo)-1,len(hi)-1)


# Trace-zero lattices, theta recurrences and Gross vectors


def cm_tables(p, F, units, B3,counts):
    """Derive all order types by local changes at one auxiliary prime."""
    a = {17:3,73:7,83:1,97:7,101:2,109:2,113:3}[p]
    # Columns are numerators in i,j,k. The common denominator is 'scale'.
    if a==1:
        scale,C = 1,[[2,0,1],[0,1,0],[0,0,1]]
    elif a==2:
        scale,C = 2,[[4,2,1],[0,2,0],[0,0,1]]
    else:
        w = next(k for k in range(0,2*a,2) if (k*k+p)%a==0)
        scale,C = a,[[a,0,w],[0,2*a,a],[0,0,1]]
    def coords(v):
        return tuple(sum(t*y for t,y in zip(row,v)) for row in C)
    def dot(x,y):
        u,v,w = coords(x)
        r,s,t = coords(y)
        val,rem = divmod(a*u*r+p*v*s+a*p*w*t,scale*scale)
        check(rem==0,'Gross pairing')
        return val
    def gram(q, point):
        modulus = q*q
        A,B = next((r,s) for r,s in product(range(modulus),repeat=2)
                   if (r*r+a*s*s+p)%modulus==0)
        r, s, t, u = (1, 0, point, 1) if point < q else (0, -1, 1, 0)

        def constraints(v):
            x,y,z = coords(v)
            h = A*y-a*B*z
            j = a*(B*y+A*z-x)
            k = B*y+A*z+x
            f, g = h*r + j*t, k*r - h*t
            return r*g-t*f, u*f-s*g

        basis = [[1,0,0], [0,1,0], [0,0,1]]
        for step, divisor in enumerate((modulus, q)):
            row = [constraints(v)[step] for v in basis]
            pivot = next(i for i, x in enumerate(row) if x % q)
            inv = next(z for z in range(divisor) if (row[pivot]*z-1) % divisor == 0)
            for i in range(3):
                if i != pivot:
                    multiple = -row[i]*inv % divisor
                    basis[i] = [x+multiple*y for x, y in zip(basis[i], basis[pivot])]
            basis[pivot] = [divisor*y for y in basis[pivot]]
        check(all(constraints(v)[0] % modulus == constraints(v)[1] % q == 0
                  for v in basis), 'local lattice')
        # Reduce by unimodular shears for small enumeration boxes.
        while True:
            basis.sort(key=lambda v: dot(v, v))
            pairs = [(x, y) for i, x in enumerate(basis) for y in basis[i+1:]
                     if 2*abs(dot(x, y)) > dot(x, x)]
            if not pairs:
                break
            x, y = pairs[0]
            n = dot(x, x)
            k = (2*dot(x, y)+n) // (2*n)
            y[:] = [v-k*w for v, w in zip(y, x)]
        check(all(dot(x,y) % modulus == 0 for x in basis for y in basis), 'integral ternary')
        g = [[dot(x, y) // modulus for x in basis] for y in basis]
        check(det(g) == 4*p*p, 'Gross determinant')
        return g

    def theta(g, maximum):
        (a, b, c), (_, d, e), (_, _, f) = g
        disc = 4*p*p
        ylim, zlim = [isqrt(maximum*m // disc) for m in (a*f-c*c, a*d-b*b)]
        reps = [0]*(maximum+1)
        for z in range(-zlim, zlim+1):
            for y in range(-ylim, ylim+1):
                mid = b*y + c*z
                base = d*y*y + 2*e*y*z + f*z*z
                delta = mid*mid + a*(maximum-base)
                if delta < 0:
                    continue
                root = isqrt(delta)
                for x in range(-((root+mid)//a), (root-mid)//a+1):
                    n = a*x*x + 2*mid*x + base
                    reps[n] += 1
        return reps

    take = [i for i,j in enumerate(F) if i<=j]
    types = {}
    lim = 100000 if p==83 else 4000
    for q in (3,5,7,11,13,17,19,23,29):
        if q in (a,p):
            continue
        for point in range(q+1):
            g = gram(q, point)
            key = tuple(theta(g,4*p))
            if key not in types:
                types[key] = (q, point, g)
        if len(types) == len(take):
            break
    check(len(types) == len(take), (p,'order types'))
    vectors, classes = [], []
    for short, (q, point, g) in types.items():
        r = theta(g,lim)
        u = 2 + 2*r[3] + r[4]
        mult = 1 if r[4*p] else 2
        check(tuple(r[:4*p+1]) == short and u in (2,4,6), 'theta and units')
        print('Gross', p, 'q/point/Gram/units/multiplicity', q, point, g, u, mult)
        classes.append((u,mult,r))
        vectors.extend([(u,r)]*mult)

    check(len(vectors)==len(F) and sum(Fraction(1,u) for u,r in vectors)==Fraction(p-1,24),
          'type mass')
    if p==83:
        sieve83(vectors,counts)

    # Identify types with Frobenius orbits via the T(9) theta recurrence.
    M = unit_quotient(B3,F,1)
    indices = [n for n in range(1,lim//9+1) if any(r[n] for u,m,r in classes)]
    def compatible(order):
        for n in indices:
            for i,(_,_,r) in enumerate(order):
                if sum(c*row[n] for c,(_,_,row) in zip(M[i],order))!=(
                    r[9*n]+(0,-1,1)[n%3]*r[n]+(3*r[n//9] if n%9==0 else 0)):
                    return False
        return True
    need = [(units[i],1 if F[i]==i else 2) for i in take]
    matches = [seq for seq in permutations(classes)
               if all(v[:2]==w for v,w in zip(seq,need)) and compatible(seq)]
    print('CM alignments',p,len(matches))
    check(len(matches)==1,(p,'CM alignment'))
    return [matches[0][take.index(min(i,j))][2] for i,j in enumerate(F)]


def sieve83(vectors,counts):
    free = bytearray([1])*100001
    for f in range(2,317):
        for n in range(f*f,100001,f*f):
            free[n] = 0
    def fundamental(n):
        if n % 4:
            return n % 4 == 3 and free[n]
        return (n//4) % 4 in (1,2) and free[n//4]

    best = []
    inert = 0
    for n in range(3,100000):
        if not fundamental(n) or pow(-n,41,83) != 82:
            continue
        inert += 1
        rs = [r[n] for u,r in vectors]
        h = counts[n]
        roots = 3 if n == 3 else 2 if n == 4 else 1
        check(roots*sum((12//u)*r[n] for u, r in vectors) == 12*h, ('embedding sum', n))
        if h%41:
            continue
        target = 12*(h//41)
        best.append((sum(abs(x-target) for x in rs),n,h,rs))
    check(inert==15013 and len(best) == 199, '83 inert candidate count')
    nearest = [v for v in best if v[0] == min(best)[0]]
    check(nearest == [(8,25959,164,[50,44,48,48,48,48,48,50]),
                      (8,38023,82,[24,24,28,24,24,22,22,24])], '83 global minimum')
    print('Gross 83 inert, eligible, closest (L1, absD, h, r)', inert, len(best), nearest)

def cm_check(p,n,cm,factors,h,nz):
    F,u,T,r = cm
    w = {3:3,4:2}.get(n,1)
    raw = [row[n] for row in r]
    degree = []
    for x,y in zip(raw,u):
        t,rem = divmod(w*x,y)
        check(rem==0, 'nonintegral CM coefficient')
        degree.append(t)
    check(sum(degree)==h and all(degree[j]==degree[i] for i,j in enumerate(F)),
          ('CM degree or Frobenius',p,n))
    m = (p-1)//gcd(p-1,12)
    check(len(set(raw))>1 or h%m==0,'full obstruction')
    fs = list(dict.fromkeys(factors))
    # Acting on functions, first remove the common degree line.
    def apply(g,v):
        result = list(v)
        for c in reversed(g[:-1]):
            result = [sum(z*x for z,x in zip(row,result))+c*y for row,y in zip(T,v)]
        return result
    cusp = apply((-3,1),raw)
    bits = []
    for target in fs:
        v = list(cusp)
        for g in fs:
            if target!=g:
                v = apply(g,v)
        bits.append(int(any(v)))
    check(tuple(bits)==nz[-len(fs):] and any(bits)==(len(set(raw))!=1),
          ('Gross vs Manin',p,n,raw,bits,nz))
    if (p,n) in {(113,71),(113,431),(113,1163),(113,2239),(73,31),
                 (97,2739),(109,199),(109,367),(109,419),(109,1423),(109,1687)}:
        print('CM',p,-n,'h',h,'e',degree,'Fricke- nonzero',bits)


# Manin homology and exact twists, independent of the theta tests


def ms_mul(a, b):
    """Composition of rational linear operators."""
    cols = list(zip(*b))
    return [tuple(sum(u * v for u, v in zip(row, col)) for col in cols)
            for row in a]


def ms_lin(terms):
    return tuple(map(sum, zip(*(tuple(k * v for v in row) for k, row in terms))))


def ms_trace(a):
    return sum(row[i] for i, row in enumerate(a))


def ms_id(n):
    return [tuple(int(i == j) for i in range(n)) for j in range(n)]


def ms_span(p, eta):
    """Dual Farey symbols, on P^1 modulo S, triangle and reflection."""
    inv = [0] + [pow(a, p-2, p) for a in range(1, p)]

    def line(c, d):
        return c * inv[d % p] % p if d % p else p

    basis = {}
    for j in range(p+1):
        c, d = (j, 1) if j < p else (1, 0)
        rels = ([(j, 1), (line(d, -c), 1)],
                [(j, 1), (line(d, -d-c), 1), (line(-c-d, c), 1)],
                [(j, 1), (line(-c, d), -eta)])
        for terms in rels:
            row = {}
            for a, b in terms:
                row[a] = row.get(a, 0) + b
            while row:
                k = max(row)
                lead = row.pop(k)
                if not lead:
                    continue
                if k not in basis:
                    basis[k] = {i: Fraction(-v, lead) for i, v in row.items() if v}
                    break
                for i, v in basis[k].items():
                    row[i] = row.get(i, 0) + lead*v
    free = [j for j in range(p+1) if j not in basis]
    n = len(free)
    eye = ms_id(n)
    sym = []
    for j in range(p+1):
        if j in basis:
            terms = [(1, (0,)*n)] + [(v, sym[i]) for i, v in basis[j].items()]
            sym.append(ms_lin(terms))
        else:
            sym.append(eye[free.index(j)])
    sym = [tuple(int(x) if x == int(x) else x for x in s) for s in sym]

    def path(a, b):
        # Continued-fraction edges oriented away from infinity.
        terms = [(1, (0,)*n)]
        u, v, sign = 1, 0, eta
        while b:
            k, r = divmod(a, b)
            a, b = b, r
            u, v = v, u+k*v
            terms.append((sign, sym[line(v, u)]))
            sign *= eta
        return ms_lin(terms)

    origin = path(0, 1)
    for c in range(p):
        check(ms_lin([(1, path(1, c)), (-1, origin)]) == sym[c], ("edge", p, c))

    def hecke(l):
        images = []
        for c in range(p):
            terms = [(1, path(l, c)), (-1, origin)]
            for i in range(l):
                terms.extend([(1, path(1+i*c, l*c)), (-1, path(i, l))])
            images.append(ms_lin(terms))
        return images

    def descend(images):
        mat = [images[j] for j in free]
        check(ms_mul(sym[:p], mat) == images, (p, eta, "descent"))
        return mat

    w = descend([path(-c, p) for c in range(p)])
    t = descend(hecke(2))
    check(ms_mul(w, w) == eye and ms_mul(w, t) == ms_mul(t, w), (p, "Fricke"))
    s = descend(hecke(3)) if p in (101,113) else None
    if s is not None:
        check(ms_mul(w, s) == ms_mul(s, w) and ms_mul(t, s) == ms_mul(s, t), "T3")
    if p == 101:
        u = descend(hecke(5))
        check(ms_mul(w, u) == ms_mul(u, w) and ms_mul(t, u) == ms_mul(u, t), "T5")
        check(ms_poly(u, w, 1) == (1,1), "101a T5")
    return sym, inv, w, t, s


def ms_poly(t, w, sign):
    n, r = divmod(len(w) + sign * ms_trace(w), 2)
    check(not r, "Fricke dimension")
    sums, coeff, power = [0], [1], ms_id(len(t))
    for k in range(1, n+1):
        power = ms_mul(power, t)
        trace2 = ms_trace(power) + sign * ms_trace(ms_mul(power, w))
        check(trace2 % 2 == 0, "projection")
        sums.append(trace2 // 2)
        c = -sum(sums[k-j]*coeff[j] for j in range(k))
        check(c % k == 0, "Newton")
        coeff.append(c // k)
    return tuple(reversed(coeff))


def ms_compound(polys):
    coeff = [1]
    for f in polys:
        out = [0]*(len(coeff)+len(f)-1)
        for i, u in enumerate(coeff):
            for j, v in enumerate(f):
                out[i+j] += u*v
        coeff = out
    return tuple(coeff)


def ms_projections(p, eta, factors):
    sym, inv, w, t, s = ms_span(p, eta)
    n = len(w)
    by_sign = {e: list(fs) for e, fs in factors.items()}
    if eta == 1:
        by_sign[-1].append((-3, 1))
    for sign, fs in by_sign.items():
        check(ms_poly(t, w, sign) == ms_compound(fs), (p, eta, sign, "T2"))
    check(n == sum(len(f)-1 for fs in by_sign.values() for f in fs), "complete")
    if p == 101:
        cp3 = (68,13,-96,4,38,-7,-4,1)
        if eta == 1:
            cp3 = ms_compound([cp3, (-4, 1)])
        check(ms_poly(s, w, -1) == cp3, "101 T3")
        check(ms_poly(s, w, 1) == (2,1), "101a T3")

    def evalpoly(poly):
        m = ms_id(n)
        for v in reversed(poly[:-1]):
            m = [tuple(a + v*int(i == j) for j, a in enumerate(row))
                 for i, row in enumerate(ms_mul(m,t))]
        return m

    all_factors = tuple(dict.fromkeys(f for fs in by_sign.values() for f in fs))
    check(not any(map(any, evalpoly(ms_compound(all_factors)))), (p, "annihilator"))
    comps = []
    for sign, fs in by_sign.items():
        for f in dict.fromkeys(fs):
            h = evalpoly(ms_compound(g for g in all_factors if g != f))
            check(any(map(any, h)) and ms_mul(w, h) == [tuple(sign*x for x in row)
                                                       for row in h], (p, f, "eigenspace"))
            if p == 113 and f == (-1,1):
                # The repeated T2 factor is a single quadratic T3 orbit.
                sh = ms_mul(s,h)
                check(ms_mul(s,sh) == [tuple(2*(u+v) for u,v in zip(a,b))
                                        for a,b in zip(sh,h)], "113 T3")
            if f != (-3, 1):
                comps.append((sign, h))

    def nonzero(row):
        return tuple(int(any(ms_mul([row], h)[0])) for _, h in comps)

    winding = nonzero(sym[0])
    if eta == 1:
        check(winding == tuple(int(e == -1) for e,_ in comps), (p, "winding"))
        print("Manin", p, "central nonzero by block", winding, "trace W", ms_trace(w)+1)
    else:
        check(not any(winding), "reflection of the winding path")
        print("Manin", p, "T2 by W (+,-)", ms_poly(t,w,1), ms_poly(t,w,-1))

    def test(D, chars, local):
        q = abs(D)
        counts = [0]*(p+1)
        for a in range(1, (q+1)//2):
            chi = chars[a]
            if not chi:
                continue
            counts[p] += eta*chi
            x, y, u, v = q, a, 0, 1
            while y:
                k, r = divmod(x, y)
                x, y = y, r
                u, v = v, (u+k*v)%p
                counts[v*inv[u]%p if u else p] += chi
                chi *= eta
        row = ms_lin((k, z) for k, z in zip(counts, sym))
        check(ms_mul([row], w)[0] == tuple(-eta*local*x for x in row), ("root", p, D))
        return nonzero(row)
    return test


def ms_parts(D):
    """Return prime discriminants or the empty tuple for a nonfundamental D."""
    d = D
    if D % 4 == 0 and D//4 % 4 in (2,3):
        d = D//4
    elif D % 4 != 1:
        return ()
    rest = abs(d)
    if rest % 2 == 0:
        rest //= 2
    parts = []
    for q in range(3, isqrt(rest)+1, 2):
        if rest % q == 0:
            rest //= q
            if rest % q == 0:
                return ()
            parts.append(q if q%4 == 1 else -q)
    if rest > 1:
        parts.append(rest if rest%4 == 1 else -rest)
    for u in parts:
        D //= u
    if D != 1:
        check(D in (-4,-8,8), ("prime discriminants", D))
        parts.append(D)
    return tuple(parts)


def ms_chars(D, parts):
    # Quadratic reciprocity converts each odd prime discriminant into a Legendre table.
    size = (abs(D)+1)//2
    chars = [1]*size
    for u in parts:
        q = abs(u)
        if q % 2:
            block = [-1]*q
            block[0] = 0
            for a in range(1, (q+1)//2):
                block[a*a%q] = 1
        else:
            block = {-4: (0,1,0,-1), 8: (0,1,0,-1,0,-1,0,1),
                     -8: (0,1,0,1,0,-1,0,-1)}[u]
        chars = [c*block[i%q] for i, c in enumerate(chars)]
    return chars


def ms_class(D):
    # Positive reduced primitive forms (fundamental discriminants).
    h = 0
    for a in range(1, isqrt(-D//3)+1):
        for b in range(D%2, a+1, 2):
            c, r = divmod(b*b-D, 4*a)
            if not r and c >= a:
                h += 1 if b == 0 or a == b or a == c else 2
    return h


def ms_residue(d, q):
    if q == 2:
        return int(d%8 in (1,7))*2-1
    a = pow(d, (q-1)//2, q)
    return -1 if a == q-1 else a


def ms_elliptic(test):
    b2,b4,b6,b8 = 4,-2,-3,-4
    check(-b2*b2*b8 - 8*b4**3 - 27*b6*b6 + 9*b2*b4*b6 == 101, "101 discriminant")
    coeff = [r - sum((y*y+y-x**3-x*x+x+1)%r == 0
                     for x in range(r) for y in range(r)) for r in (2,3,5)]
    check(coeff == [0,-2,-1], ("101 elliptic", coeff))
    chi = ms_chars(-24, ms_parts(-24))
    check(ms_residue(-24,101) == 1 and test(-24,chi,1) == (0,0), "101a split -24")

    def cubic(x):
        return x**3-24*x*x-576*x+10368

    check(all(cubic(x)%5 != 0 for x in range(5)), "no rational 2-torsion")
    roots = [x for x in range(43) if not cubic(x)%43]
    pts = [(4,88),(9,63)]
    check(roots == [14,20,33] and all(cubic(x)==y*y for x,y in pts), "twist points")
    signs = [[ms_residue(x-r,43) for r in roots] for x,_ in pts]
    check(signs == [[-1,-1,1],[1,-1,-1]], "independent reductions")
    # The third nonzero F2 combination has the same obstruction.
    check((63-88) == -5*(9-4) and 25+24-4-9 == 36 and
          [ms_residue(36-r,43) for r in roots] == [-1,1,-1], "P+Q")
    print("101a twist -24, analytic and algebraic rank >=2", pts, signs)

    # Verify the two rational conductor-73 models and their quotient by (0,0).
    for b, c, delta in ((-1,0,73),(4,-3,-5329)):
        check(-9*(-3*c-b*b)-8*(2*b)**3-27*(4*c)**2-27*(2*b)*(4*c) == delta,
              "73 discriminant")
        check(2-sum((y*y+x*y-x**3+x*x-b*x-c)%2 == 0
                    for x in range(2) for y in range(2)) == 1, "73 T2")
    a = Fraction(-3,4)
    for x in range(4):  # a polynomial identity of degree at most three
        z = x+a
        check(z**3-2*a*z*z+(a*a+4)*z == x**3+a*x*x+4*x-3, "73 quotient")


def audit_manin(data,cm,counts):
    polys = {
        17: ([], [(1,1)]),
        73: ([(1,3,1)], [(-1,1), (-3,-1,1)]),
        83: ([(1,1)], [(-8,-12,20,7,-9,-1,1)]),
        97: ([(-1,3,4,1)], [(-1,6,-1,-3,1)]),
        101: ([(0,1)], [(14,-43,-16,47,2,-13,0,1)]),
        109: ([(-1,-1,2,1)], [(-1,1), (3,-4,-5,1,1)]),
        113: ([(-1,-1,2,1)], [(-1,1), (-1,1), (1,1), (-9,-5,2,1)]),
        157: ([(1,-7,-6,5,5,1)], [(-1,27,-21,-22,21,2,-5,1)])
    }
    tests = {}
    for p, (plus, minus) in polys.items():
        check((ms_compound(plus),ms_compound(minus))==data[p,2], ("Manin vs Brandt",p))
        for eta in (-1,1):
            tests[p,eta] = ms_projections(p, eta, {1:plus, -1:minus})

    ms_elliptic(tests[101,-1])
    zeros = {}
    count = {}
    for D in range(2,400):
        if ms_residue(D,83) != 1:
            continue
        parts = ms_parts(D)
        if parts:
            nz = tests[83,1](D, ms_chars(D,parts), 1)
            check(nz == (0,1), ("positive",D))
            count[83,1] = count.get((83,1),0)+1
    cliff = [[0,0] for _ in range(4)]
    joint = []
    pure109 = []
    prime113 = []
    for q in range(3,4000):
        D = -q
        parts = ms_parts(D)
        if not parts:
            continue
        chars = ms_chars(D, parts)
        prime = len(parts) == 1 and q%2 == 1
        for p in (109,97,17,73,83,101,113):
            e = ms_residue(D,p)
            if not e:
                continue
            if p == 109:
                if e < 0 and q >= 2000:
                    continue
            elif p == 97:
                if e > 0 and (not prime or ms_residue(D,109) != 1):
                    continue
            elif p == 113:
                if e > 0 or not prime:
                    continue
            elif e > 0 or q >= 1500:
                continue
            nz = tests[p,-1](D,chars,e)
            if e==-1:
                cm_check(p,q,cm[p],polys[p][1],counts[q],nz)
            count[p,e] = count.get((p,e),0)+1
            for j,v in enumerate(nz):
                if (j == 0 and p != 17) == (e > 0) and not v:
                    zeros.setdefault((p,j,e),[]).append(D)
            if e == -1 and not any(nz):
                m = (p-1)//gcd(p-1,12)
                check(ms_class(D)%m == 0, ("full vanishing", D, p))
            if p == 97 and e == 1:
                joint.append(D)
            if p == 113:
                prime113.append(D)
                check(any(nz), ("full prime 113",D))
            if p == 109 and e < 0 and prime:
                pure109.append(D)
            if p == 17:
                h = ms_class(D)
                if len(parts) == 1:
                    b = 0
                    check(h % 2 == 1, "genus")
                elif len(parts) == 2:
                    a1, a2 = parts
                    both = all(ms_residue(a,abs(b) if b%2 else 2) == 1
                               for a,b in ((a1,a2),(a2,a1)))
                    check((h%4 == 0) == both and h%2 == 0, ("Redei",D))
                    b = 1+int(both)
                else:
                    b = 3
                    check(h%4 == 0, ("genus",D))
                cliff[b][0] += int(not nz[0])
                cliff[b][1] += 1
                check(nz[0] or h%4 == 0, (p,D))
    check(count == {(83,1):54, (109,1):605, (97,1):63, (17,-1):212, (83,-1):222,
                    (101,-1):221, (113,-1):142, (97,-1):598, (73,-1):221,
                    (109,-1):304}, "window census")
    check(cliff == [[0,64],[0,57],[24,46],[17,45]], "17 inclusive cliff")
    check(-3 not in zeros[17,0,-1] and ms_residue(-3,17) == -1, "extra -3")
    check(not zeros.get((83,1,-1)) and not zeros.get((101,1,-1)), "no inert 83b or 101b")
    check(zeros[97,1,-1] == [-2739] and ms_class(-2739) == 16, "97b")
    check(zeros[109,0,1] == [-1844,-1959,-2099,-2207], "109b")
    only97 = [d for d in joint if d in zeros[97,0,1]]
    only109 = [d for d in joint if d in zeros[109,0,1]]
    check(only97 == [-727] and only109 == [-2099,-2207], "common split primes")
    ac, cc = zeros[109,1,-1], zeros[109,2,-1]
    check([d for d in ac if d > -100] == [-8,-51,-52,-59,-67], "109a")
    check(len(pure109)==82,"109 inert prime count")
    hits = [d for d in pure109 if d in cc]
    check(hits == [-199,-367,-419,-1423] and cc == hits + [-1687], "109c")
    check(-1487 in pure109 and -1487 not in cc and set(ac) & set(cc) == {-1687},
          "109c controls")
    ex113 = zeros[113,3,-1]
    check(sum(d>-1500 for d in prime113)==64 and -3 in prime113, "113 including -3")
    print("113 prime cutoff 1500",sum(d>-1500 for d in prime113))
    check(ex113 == [-71,-431,-1163,-2239] and
          [ms_class(d) for d in ex113] == [7,21,7,35], "113 cubic")
    check(not zeros.get((113,1,-1)) and not zeros.get((113,2,-1)), "113 complements")
    check(-31 in zeros[73,2,-1] and -31 not in zeros[73,1,-1] and ms_class(-31)==3,
          "73 counterexample")
    print("Exact twist census", sorted(count.items()))
    print("17 zeros and totals including -3", cliff, "zeros", zeros[17,0,-1])
    print("97b", zeros[97,1,-1], "109b", zeros[109,0,1],
          "joint split primes", only97, only109)
    print("109c prime hits", hits, "of", len(pure109), "full inert", cc)
    print("113 cubic", ex113, "of", len(prime113), "73 quadratic", -31)


# CSS codes, incidence invariants and minimal support enumeration


def css_bits(n):
    while n:
        b = n & -n
        yield b.bit_length() - 1
        n ^= b


def css_transpose(rows):
    cols = [0] * len(rows)
    for j, row in enumerate(rows):
        for i in css_bits(row):
            cols[i] |= 1 << j
    return cols


def css_pair(a, b):
    h = len(a)
    return ([l | (r << h) for l, r in zip(a,b)],
            [l | (r << h) for l, r in zip(css_transpose(b),css_transpose(a))])


def css_lift(dims, table):
    # (target fibre, voltage) entries in each row
    nodes = list(product(range(len(table)), *(range(k) for k in dims)))
    coord = {a: i for i,a in enumerate(nodes)}
    rows = []
    for u, *x in nodes:
        row = 0
        for v,g in table[u]:
            y = tuple((a+b) % m for a,b,m in zip(x,g,dims))
            row ^= 1 << coord[(v,) + y]
        rows.append(row)
    return rows


def css_eichler(A,W,m, scalar=False, broken=False):
    if m == 5:
        x,y,z,t,u,v = (1,0),(0,2),(0,4),(0,2),(2,0),(0,1)
        r,s = (2,1),(2,4)
    else:
        x,y,z,t,u,v = (1,2),(0,4),(1,5),(1,2),(2,0),(0,5)
        r,s = (2,2),(2,1)
    row = [[(2,x),(3,y),(3,z)], [(1,t),(2,u),(3,v)]]
    row += [[(W[j],g) for j,g in a] for a in reversed(row)]
    check([[sum(v==j for v,_ in r) for j in range(4)] for r in row] ==
          [list(r) for r in A], "Eichler edge multiplicities")
    if broken:
        row[3][0] = (1,(2,0))
    centralizer = [[(i,(0,0)), (i,r), (i if scalar else W[i],s)] for i in range(4)]
    return css_pair(css_lift((3,m),row),css_lift((3,m),centralizer))


def css_abelian(dims, l, r):
    def matrix(shifts):
        return css_lift(dims, [[(0,x) for x in shifts]])
    return css_pair(matrix(l), matrix(r))


def css_basis(rows):
    basis = {}
    for r in rows:
        while r:
            p = r.bit_length()
            if p not in basis:
                basis[p] = r
                break
            r ^= basis[p]
    return basis


def css_residue(word, basis):
    while word:
        pivot = basis.get(word.bit_length())
        if not pivot:
            break
        word ^= pivot
    return word


def css_search(chk, stab, bound, stride=1, collect=False):
    # Branch on the least unsatisfied check. First zero syndrome ends a path.
    m = len(chk)
    cols = [0]*(2*m)
    for j,row in enumerate(chk):
        for i in css_bits(row):
            cols[i] |= 1 << j
    pivots = css_basis(stab)
    count = [0]*(bound+1)
    found = set()
    def walk(word, synd, forbidden, left):
        count[left] += 1
        if not synd:
            if collect:
                found.add(word)
            elif css_residue(word,pivots):
                return word
            return 0
        if synd.bit_count() > 3*left:
            return 0
        choices = chk[(synd & -synd).bit_length()-1] & ~forbidden
        while choices:
            bit = choices & -choices
            forbidden |= bit
            hit = walk(word | bit, synd ^ cols[bit.bit_length()-1], forbidden, left-1)
            if hit:
                return hit
            choices ^= bit
        return 0
    forbidden = 0
    for i in range(0,2*m,stride):
        ans = walk(1 << i, cols[i], forbidden | (1 << i), bound-1)
        if ans:
            return ans,sum(count)
        forbidden |= ((1 << stride)-1) << i
    return (found if collect else 0),sum(count)


def css_37(dims, a,b,c,d,i,j,k):
    left = [[(0,a),(1,b),(2,b)],[(0,b),(2,c),(2,d)],[(0,b),(1,c),(1,d)]]
    right = [[(t,i),(u,j),(u,k)] for t,u in enumerate([0,2,1])]
    return css_pair(css_lift(dims,left),css_lift(dims,right))


def css_regular(name, l, r):
    # Lexicographically indexed left and right regular representations
    def sign(p):
        return sum(v > w for i,v in enumerate(p) for w in p[i+1:]) % 2
    def compose(p,q):
        return tuple(p[i] for i in q)
    if name == 'A4.C5':
        elements = list(product([p for p in permutations(range(4)) if sign(p)==0],range(5)))
        def mul(x,y):
            return compose(x[0],y[0]), (x[1]+y[1]) % 5
    elif name == 'S3.S3.C2':
        s = list(permutations(range(3)))
        elements = list(product(s,s,range(2)))
        def mul(x,y):
            return compose(x[0],y[0]), compose(x[1],y[1]), x[2]^y[2]
    else:
        elements = list(product(range(3),range(3),range(3),range(2)))
        def mul(x,y):
            return ((x[0]+y[0])%3, (x[1]+y[1])%3,
                    (x[2]+y[2]+x[0]*y[1])%3, x[3]^y[3])
    index = {x:i for i,x in enumerate(elements)}
    lt = [sum(1 << index[mul(elements[i],x)] for i in l) for x in elements]
    rt = [sum(1 << index[mul(x,elements[i])] for i in r) for x in elements]
    return css_pair(css_transpose(lt), css_transpose(rt))


def css_cases(A,W):
    yield 'O39', css_eichler(A,W,5), 8, 12
    yield 'C3', css_abelian((3,3,5),[(0,0,2),(1,0,4),(2,0,2)],[(0,2,3),(1,1,4),(2,0,4)]), 8,10
    yield 'C3', css_abelian((3,4,6),[(0,0,0),(1,1,1),(2,0,5)],[(0,2,4),(1,3,0),(2,1,5)]),12,12
    yield 'O39', css_eichler(A,W,6), 8,12
    a = (0,0)
    b = (0,1)
    left = [[(0,a),(1,b),(2,b)],[(0,b),(2,a),(2,(1,1))],[(0,b),(1,a),(1,(1,1))]]
    right = [[(i,u) for u in (a,b,(1,0))] for i in range(3)]
    yield 'central', css_pair(css_lift((3,3),left),css_lift((3,3),right)),4,6
    yield 'B37', css_37((3,4),(1,1),(0,2),(0,0),(0,3),(1,2),(2,1),(0,2)),8,8
    yield 'B37', css_37((3,6),(1,2),(2,3),(1,2),(1,3),(2,5),(0,2),(1,1)), 8,8
    yield 'B37', css_37((4,6),(1,3),(3,4),(3,2),(0,2),(0,3),(3,1),(3,5)),12,8
    yield 'B37', css_37((3,8),(0,7),(2,1),(0,4),(0,3),(1,2),(0,7),(2,2)),8,12
    yield 'C10.C6', css_abelian((10,6),[(0,0),(0,-1),(-1,-2)],[(0,0),(-1,-4),(-3,-5)]),8,10
    for g,l,r,k in [('A4.C5',[0,6,17],[0,7,19],8),('Heis.C2',[0,6,15],[0,24,49],8),
                    ('S3.S3.C2',[0,18,33],[0,38,52],12)]:
        yield g, css_regular(g,l,r),k,8
    yield 'IBM', css_abelian((15,3),[(9,0),(0,1),(0,2)],[(0,0),(2,0),(7,0)]),8,10
    for a,k,d in [(6,12,6),(9,8,10),(12,12,12)]:
        yield 'IBM', css_abelian((a,6),[(3,0),(0,1),(0,2)],[(0,3),(1,0),(2,0)]),k,d


def css_girth(rows):
    n = 2*len(rows)
    check(all(r.bit_count()==6 for r in rows), "check weight")
    check(all(sum((r>>i)&1 for r in rows)==3 for i in range(n)), "column weight")
    reach = 1
    while True:
        prev = reach
        for r in rows:
            if reach & r:
                reach |= r
        if prev == reach:
            break
    check(reach==(1<<n)-1, "disconnected checks")
    check(all((a&b).bit_count()<=1 for a,b in combinations(rows,2)), "square")
    counts = [0]*n
    witness = None
    for i,j,k in combinations(range(len(rows)),3):
        u,v,w = rows[i]&rows[j], rows[j]&rows[k], rows[k]&rows[i]
        if u and v and w and u!=v:
            check(len({u,v,w})==3, "cycle incidence")
            a,b,c = (x.bit_length()-1 for x in (u,v,w))
            for q in (a,b,c):
                counts[q] += 1
            if witness is None:
                witness = i,a,j,b,k,c
    check(witness is not None, "no 6-cycle")
    return witness, counts


def css_permute(h, perm):
    return {sum(1<<perm[j] for j in css_bits(r)) for r in h}


def css_equivalence(c3, ibm, n):
    h = n//2
    perm = []
    if n==90:
        for l in (0,1):
            for a,b,c in product(range(3),range(3),range(5)):
                u,v,w = ((0,2,1),(1,1,4))[l]
                t = next(i for i in range(15) if i%3==(b+u)%3 and i%5==(2*c+w)%5)
                perm.append(l*h+3*t+(a+b+v)%3)
    else:
        for l in (0,1):
            for a,b,c in product(range(3),range(4),range(6)):
                u,v,w = ((0,0,2),(2,3,4))[l]
                t = next(i for i in range(12) if i%3==(a+2*c+u)%3 and i%4==(3*b+v)%4)
                perm.append(l*h+6*t+(2*a+3*b+5*c+w)%6)
    check(sorted(perm)==list(range(n)), "CRT permutation")
    for source, target in zip(c3,ibm):
        check(css_permute(source,perm)==set(target), "C3 versus IBM")
    print("C3 and IBM affine permutation verified",n)


def css_threshold():
    for dims,expected in [((8,),0), ((4,2),0), ((2,2,2),0), ((9,),36), ((3,3),48)]:
        el = list(product(*(range(m) for m in dims)))
        def diff(x,y):
            return tuple((a-b)%m for a,b,m in zip(x,y,dims))
        total = 0
        for x,y in combinations(el[1:],2):
            ds = {diff(i,j) for i,j in permutations([el[0],x,y],2)}
            total += sum(len(ds | {t,diff(el[0],t)})==8 for t in el[1:])
        check(total==expected, ("central triples",dims,total))
        print("Central repeated edge",dims,total)
    # In F16, a generator has relation t^4 = t+1.
    powers = [1]
    for _ in range(14):
        x = powers[-1]<<1
        powers.append(x^19 if x>=16 else x)
    check(sorted(powers)==list(range(1,16)), "F16 generator")
    maximum = 0
    for i,j in combinations(range(1,15),2):
        for d in range(1,15):
            zeros = [k for k in range(15) if (k*d)%15==0
                     and (1 ^ powers[k*i%15] ^ powers[k*j%15])==0]
            check(set(zeros)<={5,10}, "B37 character support")
            maximum = max(maximum,2*len(zeros))
    check(maximum==4, "B37 characteristic-two limit")
    # Survival of a longer word alone is insufficient for the general bound.
    x,z = css_abelian((6,),[(0,),(1,)],[(0,),(1,),(3,),(4,)])
    orth = lambda v: all((v&r).bit_count()%2==0 for r in z)
    check(min(i.bit_count() for i in range(1,64) if orth(i))==2, "classical")
    check(orth(7) and css_residue(7,css_basis(x)), "longer survivor")
    check(not any(orth(i) and css_residue(i,css_basis(x)) for i in range(1,1<<12)
                  if i.bit_count()<3), "central ceiling counterexample")


def audit_css(A,W):
    check(tuple(W)==(3,2,1,0), "Eichler labelling")
    css_threshold()
    cases = {}
    for name,(x,z),k,d in css_cases(A,W):
        n = 2*len(x)
        check(all((a&b).bit_count()%2==0 for a in x for b in z), "CSS")
        rk = len(css_basis(x)),len(css_basis(z))
        check(n-sum(rk)==k and rk[0]==rk[1], "logical dimension")
        if name=='O39' and n==120:
            check(tuple(60-len(css_basis([(v>>i)&((1<<60)-1) for v in x]))
                        for i in (0,60))==(4,8), "block nullities")
        stride = 1
        if d==12:
            stride = 5 if n==120 else (8 if name=='B37' and k==8 else 6)
            perm = [j-j%stride+(j+1)%stride for j in range(n)]
            check(all(css_permute(h,perm)==set(h) for h in (x,z)), "fibre automorphism")
        print(name,n,"ranks",rk,"k",k,"d",d,"BPT",Fraction(k*d*d,n))
        for label,chk,stab in [('Z',x,z),('X',z,x)]:
            cycle,counts = css_girth(chk)
            # Column degree three forces even weight. Minimal logicals have
            # no proper nonempty zero-syndrome subset.
            low,nodes = css_search(chk,stab,d-2,stride)
            check(low==0, ("short logical",name,n,label))
            word,_ = css_search(chk,stab,d)
            check(word.bit_count()==d and all((r&word).bit_count()%2==0 for r in chk)
                  and len(css_basis(stab+[word]))==len(css_basis(stab))+1, "witness")
            print("  logical",label,list(css_bits(word)),"nodes",nodes,"opposite cycle",cycle)
            if name=='O39' and n==120:
                short,_ = css_search(chk,stab,6,collect=True)
                check(short==set(stab) and len(short)==60,"all short stabilizers")
                check(Counter(counts)=={1:30,3:30,4:30,7:30}, "qubit cycle invariant")
                check(css_residue(word^stab[0],css_basis(stab)) and
                      not css_residue(stab[0],css_basis(stab)), "stabilizer trap")
        if name in ('IBM','C3'):
            cases[name,n] = x,z
    check(len(cases)==6, "IBM and C3 coverage")
    for n in (90,144):
        css_equivalence(cases['C3',n],cases['IBM',n],n)
    x,z = css_eichler(A,W,5,broken=True)
    check(any((a&b).bit_count()%2 for a in x for b in z),"broken equivariance")
    x,z = css_eichler(A,W,5,scalar=True)
    check(all((a&b).bit_count()%2==0 for a in x for b in z),"scalar CSS")
    check(all(sum((v>>i)&1 for v in h)==3 for h in (x,z) for i in range(120)), "scalar columns")
    check(120-len(css_basis(x))-len(css_basis(z))==8, "scalar k")
    for r,s in [(x,z),(z,x)]:
        check(any((a&b).bit_count()>1 for a,b in combinations(r,2)), "scalar square")
        check(css_search(r,s,6)[0]==0 and css_search(r,s,8)[0].bit_count()==8,"scalar d")


# Compact CFI and simultaneous Boolean refinement


def audit_cfi():
    """Boolean relation algebras on compact, uncolored CFI pairs."""

    def bits(mask):
        while mask:
            low = mask & -mask
            yield low.bit_length() - 1
            mask ^= low

    def compact(base, twist):
        # Global neighbor labels describe coordinates, independent of edge order.
        nodes = [(v, mask) for v, row in enumerate(base)
                 for mask in range(1 << len(base)) if mask & ~row == 0 and not mask.bit_count() % 2]
        rows = []
        for v, s in nodes:
            row = 0
            for j, (w, t) in enumerate(nodes):
                if (base[v] >> w) & 1 and ((s >> w) ^ (t >> v)) & 1 == ({v, w} == twist):
                    row |= 1 << j
            rows.append(row)
        return nodes, rows

    def twin_count(base, nodes, rows):
        # Compare the full predicted equivalence relation, including hidden leaves.
        leaves = sum(1 << v for v, a in enumerate(base) if a.bit_count() == 1)
        count = 0
        for i, (u, s) in enumerate(nodes):
            for j in range(i):
                v, t = nodes[j]
                common = base[u] & base[v]
                same = (u != v and not (base[u] >> v) & 1
                        and base[u] & ~leaves == base[v] & ~leaves
                        and (base[u] & leaves & ~s) == (base[v] & leaves & ~t) == 0
                        and not (s ^ t) & common
                        and all(base[w].bit_count() == 2 for w in bits(common)))
                check(same == (rows[i] == rows[j]), ('CFI twin test', base, i, j))
                count += same
        return count

    def graph(n, edges):
        return [sum(1 << (u ^ v ^ i) for u, v in edges if i in (u, v)) for i in range(n)]

    # A missing minimum-degree hypothesis is visible even on P5.
    path = graph(5, {(i, i + 1) for i in range(4)})
    labels, adj = compact(path, set())
    check(len(set(path)) == 5 and
          adj[labels.index((1, 5))] == adj[labels.index((3, 20))] == 1 << labels.index((2, 10)),
          'P5 hidden leaves')
    checked = 0
    for order in range(1, 6):
        pairs = list(combinations(range(order), 2))
        for mask in range(1 << len(pairs)):
            g = graph(order, [pairs[i] for i in bits(mask)])
            twin_count(g, *compact(g, set()))
            checked += 1
    check(checked == 1099, 'CFI small graph coverage')
    print('CFI corrected twin criterion on', checked, 'labeled bases. P5 refutes unrestricted IFF.')

    def widths(base):
        # Dynamic program over live vertex subsets. Each removed vertex fills a clique.
        n = len(base)
        full = (1 << n) - 1

        def width(live, rows, cache):
            if live in cache:
                return cache[live]
            best = n
            for v in bits(live):
                other = live ^ (1 << v)
                nbrs = rows[v] & other
                filled = list(rows)
                for w in bits(nbrs):
                    filled[w] |= nbrs ^ (1 << w)
                best = min(best, max(nbrs.bit_count(), width(other, filled, cache)))
            cache[live] = best
            return best

        sizes = [width(m, base, {0: 0}) for m in range(full + 1)]

        def deletion(target):
            return n - max(m.bit_count() for m, val in enumerate(sizes) if val <= target)

        def connected(m):
            seen = m & -m
            for _ in range(n):
                for v in bits(seen):
                    seen |= base[v] & m
            return seen == m

        two_connected = connected(full) and all(connected(full ^ (1 << v)) for v in range(n))
        return sizes[-1], deletion(2), deletion(1), int(two_connected)

    def closure(left, right, pins, replies, identity):
        # Simultaneous Boolean products. Each bit names an ordered pair of atoms.
        n = len(left)
        alphabet = {}

        def initial(rows, pinned):
            names = {v: 3 + j for j, v in enumerate(pinned)}
            return [[names.get(i, 2 if identity else 0) if i == j else (row >> j) & 1
                     for j in range(n)] for i, row in enumerate(rows)]

        def normalize(matrix, products):
            result, seen = [], set()
            for row, marks in zip(matrix, products):
                labels = [alphabet.setdefault((a, mask), len(alphabet)) for a, mask in zip(row, marks)]
                seen.update(labels)
                result.append(labels)
            return result, seen

        def expand(matrix):
            masks = [[0] * n for _ in range(n)]
            for z, outgoing in enumerate(matrix):
                cache = {}
                for i, incoming in enumerate(matrix):
                    a = incoming[z]
                    if a not in cache:
                        cache[a] = [prod_bit[a][b] for b in outgoing]
                    masks[i] = list(map(or_, masks[i], cache[a]))
            return normalize(matrix, masks)

        zero = [[0] * n] * n
        a, na = normalize(initial(left, pins), zero)
        b, nb = normalize(initial(right, replies), zero)
        previous = 0
        while na == nb and len(na) > previous:
            previous = len(na)
            alphabet.clear()
            # Only allocate bits for composable pairs, preserving the graph boundary.
            prod_bit = [{} for _ in range(previous)]
            count = 0
            for matrix in (a, b):
                for z, outgoing in enumerate(matrix):
                    targets = sorted(set(outgoing))
                    for label in sorted({r[z] for r in matrix}):
                        table = prod_bit[label]
                        for target in targets:
                            if target not in table:
                                table[target] = 1 << count
                                count += 1
            a, na = expand(a)
            b, nb = expand(b)
        return na != nb, len(na), len(nb)

    def pin_classes(base, nodes, rows, edge, k):
        # Explicit automorphisms only. Any number of missed symmetries is harmless.
        if not k:
            return [()]
        n = len(base)
        idx = {z: i for i, z in enumerate(nodes)}
        gens = []
        for length in (3, 4):
            for cycle in permutations(range(n), length):
                if min(cycle) != cycle[0] or cycle[1] >= cycle[-1]:
                    continue
                if all(base[v] & (1 << cycle[j - 1]) for j, v in enumerate(cycle)):
                    flip = [0] * n
                    for j, v in enumerate(cycle):
                        flip[v] = (1 << cycle[j - 1]) | (1 << cycle[(j + 1) % length])
                    gens.append([idx[v, s ^ flip[v]] for v, s in nodes])
        for u, v in combinations(range(n), 2):
            if (u in edge) != (v in edge) or (base[u] ^ base[v]) & ~((1 << u) | (1 << v)):
                continue
            perm = list(range(n))
            perm[u], perm[v] = v, u
            gens.append([idx[perm[w], sum(1 << perm[x] for x in bits(s))] for w, s in nodes])
        for perm in gens:
            check(sorted(perm) == list(range(len(rows))) and all(
                rows[perm[i]] == sum(1 << perm[j] for j in bits(row))
                for i, row in enumerate(rows)), 'invalid CFI symmetry')
        covered, reps = set(), []
        for pin in permutations(range(len(rows)), k):
            if pin in covered:
                continue
            reps.append(pin)
            stack = [pin]
            covered.add(pin)
            while stack:
                current = stack.pop()
                for perm in gens:
                    nxt = tuple(perm[v] for v in current)
                    if nxt not in covered:
                        covered.add(nxt)
                        stack.append(nxt)
        check(len(covered) == len(rows) * (len(rows) - 1 if k == 2 else 1), 'pin coverage')
        return reps

    def bip(a, b):
        return set(product(range(a), range(a, a + b)))

    def clique(*vertices):
        return set(combinations(vertices, 2))

    triangles = clique(0, 1, 2) | clique(3, 4, 5)
    separate = clique(0, 1, 2, 3) | clique(4, 5, 6, 7)
    # Graph, bare k, k with equality, pin witness (side, base vertices)
    tests = [
        ('C4', bip(2, 2), 0, 0, (0,)),
        ('K23', bip(2, 3), 0, 0, (0,)),
        ('K24', bip(2, 4), 1, 0, (0, 0)),
        ('K24+01', bip(2, 4) | {(0, 1)}, 0, 0, (0,)),
        ('K25', bip(2, 5), 0, 0, (0,)),
        ('K26', bip(2, 6), 1, 0, (0, 0)),
        ('Prism', triangles | {(i, i + 3) for i in range(3)}, 1, 1, (0, 0)),
        ('K34', bip(3, 4), 1, 1, (0, 0)),
        ('wedge', clique(0, 1, 2, 3) | clique(0, 4, 5, 6), 1, 1, (0, 0)),
        ('bridge', separate | {(0, 4)}, 2, 2, (0, 0, 4)),
        ('oct', {e for e in clique(*range(6)) if sum(e) != 5}, 2, 2, (0, 0, 1)),
        ('disjoint', separate, 1, 1, (1, 0)),
        ('Triforce', clique(0, 1, 2) | {(j, i + 3) for i in range(3)
                                        for j in (i, (i + 1) % 3)}, 0, 0, (0,)),
        ('Dumbbell', triangles | {(0, 3)}, 0, 0, (0,)),
        ('Dumbbell+', triangles | {(0, 3), (1, 4)}, 0, 0, (0,)),
    ]
    # Treewidth, deletion number to width two, FVS, biconnectivity.
    expected = {
        'Prism': (3, 1, 2, 1), 'K34': (3, 1, 2, 1), 'wedge': (3, 1, 3, 0),
        'bridge': (3, 2, 4, 0), 'oct': (4, 2, 3, 1), 'disjoint': (3, 2, 4, 0),
        'Triforce': (2, 0, 2, 1), 'Dumbbell': (2, 0, 2, 0), 'Dumbbell+': (2, 0, 2, 1)
    }
    for name, edges, kb, ki, witness in tests:
        n = 1 + max(max(e) for e in edges)
        base = graph(n, edges)
        twist = set(min(edges))
        nodes, left = compact(base, set())
        right = compact(base, twist)[1]
        twins = twin_count(base, nodes, left)
        w = widths(base)
        a = closure(left, right, (), (), False)
        b = closure(left, right, (), (), True)
        check(w == expected.get(name, (2, 0, 1, 1)), ('widths', name, w))
        check(twins == {'C4': 4, 'K23': 4, 'K24': 8, 'K25': 16, 'K26': 32}.get(name, 0),
              ('untwisted twin count', name))
        if name in ('K24', 'K26'):
            check(a == (False, 5, 5), 'bare even parity tie')
        if name == 'K24+01':
            check(a == (True, 5, 4), 'edge perturbation')
        if name == 'disjoint':
            check(a == b == (False, 4, 4), 'disjoint unpinned')
        if name in ('K34', 'wedge'):
            u, v = (3, 3) if name == 'K34' else (1, 4)
            check(any(not closure(left, right, (nodes.index((u, 0)),), (i,), True)[0]
                      for i, (base_v, _) in enumerate(nodes) if base_v == v), ('losing pin', name))
        check((a[0], b[0]) == (kb == 0, ki == 0), ('empty pins', name, a, b))
        if kb == 2:
            reps = [pin_classes(base, nodes, rows, e, 1) for rows, e in ((left, set()), (right, twist))]
            # Every one-pin class on both sides has a response even with equality.
            pending = [set(r) for r in reps]
            for side in range(2):
                for pin in sorted(pending[side]):
                    for reply in reps[1 - side]:
                        x, y = (pin, reply) if side == 0 else (reply, pin)
                        if not closure(left, right, x, y, True)[0]:
                            pending[0].discard(x)
                            pending[1].discard(y)
                            break
            check(not any(pending), ('one pin', name, pending))
        tested = 0
        if kb:
            side, *vertices = witness
            x, y = (right, left) if side else (left, right)
            pins = tuple(nodes.index((v, 0)) for v in vertices)
            replies = pin_classes(base, nodes, y, set() if side else twist, kb)
            for resp in replies:
                if kb == 2 and (x[pins[0]] >> pins[1]) & 1 != (y[resp[0]] >> resp[1]) & 1:
                    continue  # Delta1 ; A ; Delta2 detects this immediately.
                check(closure(x, y, pins, resp, False)[0], ('pin witness', name, pins, resp))
                tested += 1
            check(tested > 0 and len(pins) == kb and ki <= kb, 'pin budget')
        print('CFI', name, 'twins', twins, 'tw/mod/fvs/biconn', w, 'empty', a, b,
              'pin tests', tested, 'k bare/I', kb, ki)
        if name == 'oct':
            pins = (nodes.index((0, 0)), nodes.index((5, 0)))
            reply = (nodes.index((0, 0)), nodes.index((0, 6)))
            for identity in (False, True):
                tie = closure(left, right, pins, reply, identity)
                check(tie == (False, 209, 209), 'antipodal tie')
            print('CFI octahedron antipodal mimicry in both signatures', tie)

def main():
    counts = class_numbers(100000)
    data,cm = audit_atlas(counts)
    audit_fields(data)
    audit_manin(data,cm,counts)
    audit_css(*eichler())
    audit_cfi()
    print('ALL EXACT CHECKS PASSED')


if __name__ == '__main__':
    main()
