from fractions import Fraction as Q
from itertools import product
from math import factorial

def check(b):
    if not b:
        raise ValueError

def conv(a,b):
    d={}
    for (i,j),u in a.items():
        for (k,l),v in b.items():
            p=i+k,j+l
            d[p]=d.get(p,0)+u*v
    return d

def orbit(p):
    i,j=p
    return set(product((i,-i),(j,-j)))

C=[(2,0),(0,2),(1,2),(2,1)]
def expand(a):
    return {k:v for p,v in a.items() for k in orbit(p) if v}

def n(k):
    return sum(x*x for x in k)

def B(k):
    return 1122-129*n(k)

def L(k):
    return (n(k)-4)*(n(k)-5)

def norm(a):
    return sum(abs(v)*Q(11,10)**(abs(i)+abs(j)) for (i,j),v in a.items())

def matrix0(c):
    d=conv(c,c)
    return [[B(i)*(i==j)-3*conv(d,expand({j:1})).get(i,0)
             for j in C] for i in C]

R=[[Q(x,15840) for x in row] for row in
   [[105,0,-240,24],[0,330,0,0],[-120,0,400,-128],[12,0,-128,48]]]

def head(a):
    return expand({i:sum(r*a.get(k,0) for r,k in zip(row,C))
                   for i,row in zip(C,R)})

T=Q(1,1800**2)
Y,U,V=Q(1,300),Q(1,5),16
def pattern(co,r=Q(1,200),ell=Q(1,6),bnd=144):
    c=expand(dict(zip(C,co)))
    d=conv(c,c)
    b=conv(d,c)
    check(all(b.get(i,0)==B(i)*c.get(i,0) for i in C))
    M=matrix0(c)
    for i,row in enumerate(R):
        for j,col0 in enumerate(zip(*M)):
            check(sum(x*y for x,y in zip(row,col0))==(i==j))
    m=Q(1,20)
    for i in C:
        e=expand({i:1})
        check(norm(head(e))<=m*norm(e))
    f={i:Q(v,L(i)) for i,v in b.items() if L(i)}
    h=head(conv(d,f))
    D=norm(f)+3*norm(h)
    a=norm(c)
    K=1+3*m*a*a
    for k in product(range(3),repeat=2):
        if L(k):
            check(ell*L(k)>=1 and bnd*L(k)>=abs(B(k)))
    check(ell*12>=1 and bnd*12>=90 and bnd*7>=129)
    check(T*D<=Y and T*K*(bnd+3*ell*a*a)<=U)
    check((m+T*K*ell)*(6*a+3*r)<=V)
    check(r>0 and Y+U*r+V*r*r<r)
    q=U+V*r
    check(q<1 and D*q/(1-q)<2*Q(11,10)**2*3*h[0,2])
    return D,h[0,2]

def sos(c=3):
    def W(x):
        return (x*x-9)**2*(1+x*x/36)
    for i in range(1,10):
        t=Q(i,10)
        a=1/t-4*t
        b=a+c*t**3
        z=-1/t**2-4
        l=16*(t-Q(3,8))**2+Q(11,4)+9*t*t*(1-t*t)
        l+=(6-t)**2*(3-t)**2/36
        h=(6+t)**2*(3+t)**2/36+20+12*t+t*t
        check(W(3-t)-12-b*b-z-3*c*t*t==t*t*l)
        check(W(3+t)-12-a*a-z==t*t*h)
    check(1-4+c==0 and 25>=12)

def col(n):
    a={n:Q(1)}
    b={n:36*n+99}
    for c in [Q(-1359,4),Q(1,2),Q(1,36)]:
        for _ in range(2):
            d={}
            for k,v in a.items():
                d[k+1]=d.get(k+1,0)+v/6
                if k:
                    d[k-1]=d.get(k-1,0)+k*v/6
            a=d
        for k,v in a.items():
            b[k]=b.get(k,0)+c*v
    return b

def scale(i):
    return 2**i*factorial(i)

def matrix(N,p):
    return [{k//2:v*scale(k//2)/scale(j) for k,v in col(2*j+p).items()}
            for j in range(N)]

def trim(x):
    return Q(x*10**150//1,10**150)

def trial(H,x):
    N=len(H)
    a=[{j:H[j][i] for j in range(max(0,i-3),min(i+4,N))}
       for i in range(N)]
    for i in range(N):
        a[i][i]-=x
    v=[Q(0)]*N
    v[30]=Q(1)
    for i in range(N):
        check(a[i][i]>0)
        for j in range(i+1,min(i+4,N)):
            w=a[j][i]/a[i][i]
            v[j]=trim(v[j]-w*v[i])
            for k in range(i+1,min(N,i+4)):
                a[j][k]=trim(a[j].get(k,0)-w*a[i][k])
    for i in reversed(range(N)):
        v[i]=trim((v[i]-sum(a[i].get(j,0)*v[j] for j in range(i+1,min(i+4,N))))/a[i][i])
    return [a*10**120//v[30] for a in v]

def moments(H,v,p):
    N=len(v)
    w=[Q(0)]*(N+3)
    for a,b in zip(H,v):
        for i,z in a.items():
            w[i]+=z*b
    def dot(a,b):
        return sum(x*y*Q(factorial(2*i+p),scale(i)**2) for i,(x,y) in enumerate(zip(a,b)))
    d=dot(v,v)
    m=dot(w,v)/d
    return m,dot(w,w)/d-m*m

D=10**200
E=662808119231542064333630054965402163568930987286109241428446979947207279804774007855111763917804751450451274553583224174202748637654259863997264781315233924759759283687406346487774374544553298814894400
O=662808119231544784267107103080012489414126281135839460656811746523362680742584721454873480766210373997474496686495036911739709354054312706078273177483339688780678534358871316638490941361539530634449770

def certify(m,e,k):
    l,u=Q(k,D),Q(k+1,D)
    check(l+Q(1,100*D)<=m<u<7)
    check(0<=e<Q(1,100*D)<(m-l)*(12-m))
    check(l<m-e/(12-m))

def reject(fn,*args):
    try:
        fn(*args)
    except ValueError:
        return 1
    raise RuntimeError("mutation survived")

co=[4,0,3,5]
r=Q(1,200)
print("D0,h",*pattern(co))
print("image,rate",Y+U*r+V*r*r,U+V*r)
sos()
bad=0
for i in range(4):
    for j in range(1,17):
        a=co.copy()
        a[i]+=Q((-1)**j*j,10**9)
        bad+=reject(pattern,a)
for i in (0,2,3):
    a=co.copy()
    a[i]*=-1
    bad+=reject(pattern,a)
for j in range(1,17):
    bad+=reject(pattern,co,Q(64+j,1000))
    bad+=reject(pattern,co,r,Q(1,6)-Q(j,10000))
    bad+=reject(pattern,co,r,Q(1,6),144-j)
    bad+=reject(sos,3-j)
print("pattern/SOS rejected",bad)
means=[]
for p,k in enumerate((E,O)):
    H=matrix(560,p)
    v=trial(H,Q(k//10**90,10**110))
    m,e=moments(H,v,p)
    certify(m,e,k)
    means.append(m)
    print("parity,offset,variance",p,int(1000*(m*D-k)),int(e*10**225))
    for j in range(1,17):
        bad+=reject(certify,m,e,k+(-1)**j*j)
    for j in range(26,34):
        a=v.copy()
        a[j]*=-1
        bad+=reject(certify,*moments(H,a,p),k)
u=Q(O+1,D)
check(E+1<O and u>means[0] and (u-means[0])*(u-means[1])>0)
print("gap numerator center",O-E)
check(bad==179)
print("rejected",bad,"of 179")
