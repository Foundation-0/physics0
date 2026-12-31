"""Kolmogorov flow. Fourier indices (a,b) mean the wave vector (a,2b)."""
from fractions import Fraction as Q
from math import lcm, isqrt
from pathlib import Path
import json

PATH = Path(__file__).resolve().parent / 'certificates/pde/ns.json'
X, B = 11, 7
T = Q(17,4)
WEIGHT = Q(101,100)
SCALE = 10**32
U, V = 26, 16

def sq(k):
    a,b = k
    return a*a + 4*b*b

def degree(k):
    a,b = k
    return abs(a)+2*abs(b)

def modes(x,b):
    return [(i,j) for i in range(x+1) for j in range(b+1)
            if (i and j) or (i+j)%2]

def orbit(k):
    a,b = k
    u = 1 if (a+b)%2 else -1
    return {(a,b):1, (-a,-b):1, (a,-b):u, (-a,b):u}

CORE = modes(X,B)
BOX = modes(U,V)
INDEX = {k:i for i,k in enumerate(CORE)}

def expand(c, box=CORE):
    return {p:sg*v for k,v in zip(box,c,strict=True) if v for p,sg in orbit(k).items()}

def jacobian(c, cols, full=True):
    """Exact sparse derivative with the tail identity already cancelled."""
    fields = expand(c)
    D = lcm(*(sq(k) for k in modes(3*X,3*B)))
    den = D*D*SCALE
    inv = {k:D//sq(k) for k in modes(3*X,3*B)}
    data = [(x,y,v,inv[abs(x),abs(y)]) for (x,y),v in fields.items()]
    columns = []
    for j in cols:
        z = {}
        if j in INDEX:
            z[j] = den
        qinv = inv[j]
        for (a,b),sign in orbit(j).items():
            for x,y,v,pinv in data:
                i,h = x+a, y+b
                if i<0 or h<0 or (not full and (i>X or h>B)):
                    continue
                cross = 2*(y*a-x*b)
                if not cross or pinv == qinv:
                    continue
                k = i,h
                if k in inv:
                    z[k] = z.get(k,0) + sign*cross*(pinv-qinv)*v*inv[k]
        columns.append(z)
    return columns, den

def residual(c, box=CORE):
    """Full value, using ordered pairs independently of the derivative code."""
    fields = expand(c,box)
    rx,ry = (U,V) if box is BOX else (X,B)
    inv = {k:sq(k) for k in modes(2*rx,2*ry)}
    D = lcm(*inv.values())
    inv = {k:D//q for k,q in inv.items()}
    den = D*D*SCALE*SCALE
    z = {j:w*D*D*SCALE for j,w in zip(box,c,strict=True)}
    z[0,1] -= int(T*den)
    nonlin = dict.fromkeys(inv,0)
    for (x,y),v in fields.items():
        t = 2*v*inv[abs(x),abs(y)]
        for (a,b),u in fields.items():
            k = x+a,y+b
            if k not in inv:
                continue
            nonlin[k] += (y*a-x*b)*u*t
    for k,t in nonlin.items():
        z[k] = z.get(k,0)+t*inv[k]
    return z,den

def ceil_q(x,d=10**15):
    return Q(-((-x*d)//1),d)

def bounds(c,A):
    # Integer numerators of the orbit weights with a common denominator.
    max_d=2*(U+2*V)
    w={k:len(orbit(k))*101**degree(k)*100**(max_d-degree(k))
       for k in modes(2*U,2*V)}
    wd=100**max_d
    # Multiply by the finite inverse, retaining integer denominators throughout.
    def apply(z):
        v=[z.get(k,0) for k in CORE]
        return [sum(x*y for x,y in zip(row,v)) for row in A]
    def weighted(a):
        return sum(abs(v)*w[k] for k,v in zip(CORE,a,strict=True))
    def tail(z):
        return sum(abs(v)*w[k] for k,v in z.items() if v and k not in INDEX)
    z,d=residual(c,BOX)
    y=Q(weighted(apply(z))+SCALE*tail(z),wd*SCALE*d)
    anorm=max(Q(1),*(Q(weighted(col),w[k]*SCALE)
                      for k,col in zip(CORE,zip(*A),strict=True)))
    cols=modes(2*X,2*B)
    cc=dict(zip(BOX,c,strict=True))
    jac,den=jacobian([cc[k] for k in CORE],cols)
    z0,near=Q(0),Q(0)
    for k,z in zip(cols,jac,strict=True):
        v=apply(z)
        t=tail(z)*SCALE
        denom=w[k]*den*SCALE
        if k in INDEX:
            v[INDEX[k]]-=den*SCALE
            z0=max(z0,Q(weighted(v),denom))
        else:
            t+=weighted(v)
        near=max(near,Q(t,denom))
    # q beyond twice the box implies k=p+q outside the box for all center p.
    qmin=min(2*X+1, 2*(2*B+1))
    kmin=min(X+1, 2*(B+1))
    far=sum(Q(w[k]*abs(v),wd*SCALE*kmin)*(Q(1,isqrt(sq(k)))+Q(1,qmin))
            for k,v in cc.items() if k in INDEX)
    shift = 2*anorm*Q(tail(cc),wd*SCALE)
    return [ceil_q(y,10**34),ceil_q(z0,10**34),ceil_q(near),ceil_q(far),
            ceil_q(shift,10**18),ceil_q(anorm,10**6)]

def require(ok, reason):
    if not ok:
        raise ValueError('NS: '+reason)

def instability():
    """Endpoint signs and uniform contraction of the positive continued fraction."""
    c0,c1,c2=-3*T/2,T/10,2*T*(Q(1,4)-Q(1,17))
    tail_lip = (T/2)**2 / 17**2
    s0_upper = 1+2*c0*c1/(5+c1*c2/17)
    s1_lower = 2+2*c0*c1/6
    require(0<T<17 and tail_lip<1 and s0_upper<0<s1_lower,'unstable eigenvalue')
    return dict(S0_upper=str(s0_upper),S1_lower=str(s1_lower),tail_lip=str(tail_lip))

def radii(y,z0,z1,z2,r):
    p = y+(z0+z1-1)*r+z2*r*r
    kappa = z0+z1+2*z2*r
    require(min(y,z0,z1,z2)>=0 and r>0 and p<0 and kappa<1,'radii test')
    return {k:str(v) for k,v in zip(('Y0','Z0','Z1','Z2','r','p','kappa'),
                                      (y,z0,z1,z2,r,p,kappa),strict=True)}

def build(c,A):
    m=len(CORE)
    require(type(c) is list and len(c)==len(BOX) and all(type(v) is int for v in c),'center')
    require(type(A) is list and len(A)==m and all(
        type(row) is list and len(row)==m and all(type(v) is int for v in row)
        for row in A),'inverse')
    y,z0,near,far,shift,anorm=bounds(c,A)
    r=Q(17,10**28)
    proof=radii(y,z0,max(near,far)+shift,anorm,r)
    for k in ((1,0),(0,1),(1,1)):
        require(Q(c[BOX.index(k)],SCALE)>Q(2,5)+r,'non-shear witness')
    return dict(model='Kolmogorov', viscosity='1', forcing_cos2y=str(-8*T),
                weight=str(WEIGHT), core=[X,B], box=[U,V], scale=SCALE,
                center=c, inverse=A, near=str(near), far=str(far), shift=str(shift),
                instability=instability(), **proof)

def encode(obj):
    return (json.dumps(obj,indent=1)+'\n').encode('ascii')

# Pin witness identity as well as checking all the mathematics below.
DIGEST='e52d5b21744d754a43f926622a1ed5c5e478e99a7b8ca3050ea939e4bccf33c7'

def identity(data):
    from hashlib import sha256
    require(sha256(data).hexdigest()==DIGEST,'unexpected certificate bytes')

def verify(mutations=False):
    data=PATH.read_bytes()
    identity(data)
    obj=json.loads(data)
    require(encode(build(obj['center'],obj['inverse']))==data,'changed bound or metadata')
    if mutations:
        count=0
        def reject(func,*args):
            nonlocal count
            try:
                func(*args)
            except ValueError:
                count+=1
            else:
                raise RuntimeError('NS mutation accepted')
        # Every scalar value, with its actual context and the same identity gate.
        import re
        for m in re.finditer(rb'(?m)^\s*(?:"\w+": )?(-?\d+|"[^"]*")(?=,?$)',data):
            i,j=m.span(1)
            old=m[1]
            if old.startswith(b'"'):
                changed=b'"1"' if old==b'"0"' else b'"0"'
            else:
                changed=str(int(old)+1).encode('ascii')
            reject(identity,data[:i]+changed+data[j:])
        for k in ('r','Y0','Z0','Z1','Z2','p','kappa','near','far','shift'):
            reject(identity,encode({**obj,k:str(Q(obj[k])+1)}))
        reject(identity,encode({**obj,'center':[0]*len(BOX)}))
        A=[row.copy() for row in obj['inverse']]
        A[0][0]+=1
        reject(identity,encode({**obj,'inverse':A}))
        # Bypass the seal to check mathematical failure modes too.
        for args in [(0,0,0,0,0),(-1,0,0,0,1),(0,1,0,0,1),
                     (0,0,0,Q(3,4),1),(1,0,0,0,1)]:
            reject(radii,*args)
        reject(build,obj['center'][:-1],obj['inverse'])
        reject(build,obj['center'],A[:-1])
        reject(build,[0]*len(BOX),obj['inverse'])
        reject(build,obj['center'],[[0]*len(CORE) for _ in CORE])
        print('NS rejected',count,'mutations')
    return [dict(kind='PDE',case='NS-Kolmogorov',quantity=k,value=obj[k])
            for k in ('Y0','Z0','Z1','Z2','r','p','kappa','near','far','shift')]
