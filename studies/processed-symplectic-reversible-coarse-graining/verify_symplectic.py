"""Independent word, bracket, convergence and adversarial checks. Reads no C or CSV."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from sys import flags, version
import mpmath as mp

mp.mp.dps = 76
R = mp.mpf
S = 10**88


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


class Box:
    """Closed intervals on a decimal lattice. All arithmetic rounds outwards."""
    __slots__ = ("l", "u")

    def __init__(self, l, u):
        self.l, self.u = l, u

    def __add__(self, x):
        return Box(self.l+x.l, self.u+x.u)

    def __neg__(self):
        return Box(-self.u, -self.l)

    def __sub__(self, x):
        return self + -x

    def __mul__(self, x):
        a = (self.l*x.l, self.l*x.u, self.u*x.l, self.u*x.u)
        return Box(min(a)//S, -(-max(a)//S))

    def __truediv__(self, x):
        check(x.l > 0, "nonpositive divisor")
        return self * Box(S*S//x.u, -(-S*S//x.l))

    def bound(self):
        return max(abs(self.l), abs(self.u))


def rat(x, y=1):
    return Box(x*S//y, -(-x*S//y))


def root(n, k):
    lo, hi = 0, (n+1)*S
    target = n*S**k
    while hi-lo > 1:
        mid = (hi+lo)//2
        if mid**k <= target:
            lo = mid
        else:
            hi = mid
    check(lo**k <= target < hi**k, "root enclosure")
    r = Box(lo, hi)
    v = rat(1)
    for _ in range(k):
        v = v*r
    check((v-rat(n)).bound() < 10**8, "root residual")
    print(f"root {n}^(1/{k}) in [{lo},{hi}]/10^88")
    return r


def scalar(kind, a, b=1):
    return kind(a)/kind(b)


def radical(kind, a, k):
    if kind is rat:
        return roots[a, k]
    return mp.root(a, k)


def inverse(stages):
    return [(x, -c, -g) for x, c, g in reversed(stages)]


def base(kind, gradient, p):
    z, one = kind(0), kind(1)
    if p == 2:
        return [('A', scalar(kind, 1, 2), z), ('B', one, z), ('A', scalar(kind, 1, 2), z)]
    if p == 4 and gradient:
        e, d = ('B', scalar(kind, 1, 6), z), ('A', scalar(kind, 1, 2), z)
        return [e, d, ('B', scalar(kind, 2, 3), scalar(kind, 1, 72)), d, e]
    v = radical(kind, 2, p-1)
    old = base(kind, gradient, p-2)
    return [(x, c*a, g*a*a*a) for t in (one, -v, one)
            for a in [t/(kind(2)-v)] for x, c, g in old]


def scheme(kind, gradient, p):
    z = kind(0)
    if gradient and p == 4:
        t = kind(1)/radical(kind, 48, 2)
        pre = [(x, v, z) for a in (t, -t) for x, v in zip("ABAB", (-a, a, a, -a))]
        k = base(kind, False, 2)
        k[1] = ("B", kind(1), scalar(kind, 1, 24))
        return pre, k
    low = base(kind, False, p-2)
    pre = [(x, a*c, z) for i in [1, 2, -1, -2] for a in [scalar(kind, i, 4)]
           for x, c, _ in low]
    return pre, base(kind, gradient, p)


def words(n):
    return [''.join(w) for w in product("AB", repeat=n)]


def lyndon(w):
    return all(w < w[i:] for i in range(1, len(w)))


def mul(u, v, limit, zero):
    out = {}
    for s, a in u.items():
        for t, b in v.items():
            if len(s)+len(t) <= limit:
                w = s+t
                out[w] = out.get(w, zero)+a*b
    return out


def expansion(stages, limit, kind):
    zero, one = kind(0), kind(1)
    state = {"": one}
    for x, c, g in stages:
        gen = {x: c}
        if (g.bound() if kind is rat else g):
            gen.update(BAB=g+g, BBA=-g, ABB=-g)
        part = {"": one}
        for j in range(limit, 0, -1):
            part = {w: a/kind(j) for w, a in mul(part, gen, limit, zero).items()}
            part[""] = one
        state = mul(state, part, limit, zero)
    return state


def algebra():
    counts = [sum(lyndon(w) for w in words(i)) for i in range(1, 9)]
    check(counts == [2, 1, 2, 3, 6, 9, 18, 30], "Witt counts")
    print("Lyndon counts", counts)
    for p in (4, 6, 8):
        for fg in (True, False):
            label = ("FG" if fg else "P")+str(p)
            pre, k = scheme(rat, fg, p)
            series = expansion(pre+k+inverse(pre), p+1, rat)
            mx = witness = 0
            for d in range(1, p+2):
                for w in words(d):
                    b = series.get(w, rat(0))-rat(1, factorial(d))
                    if d <= p:
                        check(b.l <= 0 <= b.u, label+" misses "+w)
                        mx = max(mx, b.bound())
                    elif b.l*b.u > 0 and lyndon(w):
                        witness = max(witness, min(abs(b.l), abs(b.u)))
            check(mx < S//10**60 and witness > S//10**18, label+" inadequate enclosure")
            print(f"{label} words={2**(p+1)-2} max_bound={mx}/10^88 next_Lyndon>={witness}/10^88")
    for grad, p in ((False, 2), (True, 4)):
        a = expansion(base(F, grad, p), p+1, F)
        defect = [max(abs(a.get(w, 0)-F(1, factorial(i))) for w in words(i))
                  for i in range(1, p+2)]
        check(not any(defect[:-1]) and defect[-1] > 0, "exact rational base")
        print("Fraction", p, *defect)
roots = {(n,k): root(n,k) for n,k in ((48,2),(2,3),(2,5),(2,7))}


def gravity(masses):
    def flow(z, op, t, u):
        n = len(z)//2
        q, v = z[:n], z[n:]
        if op == 'A':
            return [x+t*y for x, y in zip(q, v)]+v
        if n == 1:
            r = abs(q[0])
            return q+[v[0]-q[0]*(t/r**3 + 4*u/r**6)]
        force, grad = [0]*n, [0]*n
        pairs = [(i, j, b-a, masses[j]/abs(b-a)**3)
                 for i, a in enumerate(q) for j, b in enumerate(q) if i != j]
        for i, j, d, a in pairs:
            force[i] += a*d
        if u:
            for i, j, d, a in pairs:
                w = force[j]-force[i]
                grad[i] += a*(w-3*d*mp.re(w/d))
        return q+[v[i]+t*force[i]+2*u*grad[i] for i in range(n)]
    return flow


def cross(a, b):
    return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]


def spin(z, op, t, u):
    r = z[:]
    for j in range(3*(op == 'B'), 12, 6):
        k = (j+3) % 12
        a, b = z[j:j+3], z[k:k+3]
        m = [x+y for x, y in zip(a, b)]
        axis = [x/mp.norm(m) for x in m]
        c, s = mp.cos_sin(mp.norm(m)*t)
        h = [c*(x-y)/2+s*v for x, y, v in zip(a, b, cross(axis, a))]
        r[j:j+3] = [x/2+y for x, y in zip(m, h)]
        r[k:k+3] = [x/2-y for x, y in zip(m, h)]
    return r


def dft(z, sign):
    return [sum(v*1j**((sign*j*k) % 4) for j, v in enumerate(z))/2 for k in range(4)]


def nls(z, op, t, u):
    if op == 'A':
        return dft([v*mp.exp(-1j*t*k*k/2) for k, v in zip([0, 1, -2, -1], dft(z, -1))], 1)
    return [v*mp.exp(1j*t*abs(v)**2) for v in z]


def magnetic(z, op, t, u):
    x, y, px, py = z
    if op == "A":
        return [x+t*(px+y), y, px, py-t*(px+y)]
    return [x, y+t*py, px-t*x, py]


def integrate(flow, state, stages, time, n):
    pre, kernel = stages
    h = time/n
    for seq, dt in [(pre, abs(h)), (kernel*n, h), (inverse(pre), abs(h))]:
        for op, coeff, grad in seq:
            state = flow(state, op, coeff*dt, grad*dt**3)
    return state


def distance(a, b):
    return max(abs(x-y) for x, y in zip(a, b))


def casimir(z):
    return max(abs(sum(x*x for x in z[i:i+3])-1) for i in range(0, len(z), 3))


def dynamics():
    s = []
    for a in [[3, 1, 2], [1, -1, 1], [0, 2, 1], [1, 2, -2]]:
        s.extend(v/mp.norm(a) for v in a)
    cases = [
        ('Kepler', True, gravity(None), [R('.75'), 1j*mp.sqrt(R(5)/3)]),
        ('N-body', True, gravity([R(1), R('.15'), R('.1')]),
         [R(0), R(1), mp.mpc(-1, 1), mp.mpc(.1, -.1), 1j*R(1), mp.mpc(-.5, -.5)]),
        ('Spin', False, spin, s),
        ('NLS', False, nls, [mp.mpc(1), mp.mpc(.25, .5), mp.mpc(-.5), mp.mpc(.125, .375)]),
        ('Magnetic', False, magnetic, list(map(R, [1, 2, -1, 1])))]
    print("case p slope diff_last one_step_echo max_invariant")
    for label, fg, flow, z in cases:
        for p in [4, 6, 8]:
            method = scheme(R, fg, p)
            t = R('0.35')
            a, b, c = [integrate(flow, z, method, t, n) for n in (8, 16, 32)]
            slope = mp.log(distance(a, b)/distance(b, c), 2)
            x = integrate(flow, z, method, t/4, 1)
            echo = distance(z, integrate(flow, x, method, -t/4, 1))
            inv = R(0)
            if flow is spin:
                inv = max(casimir(w) for w in [a,b,c,x])
            elif flow is nls:
                inv = max(abs(mp.norm(w)**2-mp.norm(z)**2) for w in [a,b,c,x])
            print(label, p, *(mp.nstr(y, 9) for y in (slope, distance(b, c), echo, inv)))
            check(abs(slope-p) < R('.085'), label+" slope")
            check(max(echo, inv) < R('1e-60'), label+" geometry")


def brackets():
    # Sparse multivariate polynomials. Monomials are sorted tuples of indices.
    def deriv(poly, i):
        return {tuple(k[:k.index(i)]+k[k.index(i)+1:]): c*k.count(i)
                for k, c in poly.items() if i in k}

    def bracket(a, b, tensor):
        out = {}
        for i, j, coord in tensor:
            for x, y, sign in [(i,j,1),(j,i,-1)]:
                for u, c in deriv(a,x).items():
                    for v, d in deriv(b,y).items():
                        k = tuple(sorted(u+v+coord))
                        out[k] = out.get(k,F(0))+sign*c*d
        return {k:v for k,v in out.items() if v}

    canonical = [(0,2,()), (1,3,())]
    T = {(2,2):F(1,4),(3,3):F(1,6)}
    V = {(0,0,1):F(1),(1,1):F(1,2)}
    W = bracket(V,bracket(T,V,canonical),canonical)
    check(W == {(0,0,1,1):F(-2), (0,0,0,0):F(-1,3), (0,0,1):F(-2,3), (1,1):F(-1,3)},
          "canonical double bracket")
    check(not bracket(V,W,canonical), "RKN commutation")
    tensor = [(s+i,s+(i+1)%3,(s+(i+2)%3,)) for i in range(3) for s in (0,3,6,9)]
    def bonds(i):
        return {tuple(sorted((j,(j+3)%12))):F(1)
                for b in [3*i, 6+3*i] for j in range(b,b+3)}
    A, B = bonds(0), bonds(1)
    W = bracket(B,bracket(A,B,tensor),tensor)
    spins = [(1,0,0),(0,1,0),(0,0,1),(0,-1,0)]
    def test(poly):
        values = sum(spins, ())
        from math import prod
        return sum(c*prod(values[j] for j in w) for w,c in poly.items())
    chain = [A]
    for i in range(3):
        chain.append(bracket(chain[-1],B,tensor))
    check(W == {k:-v for k,v in chain[2].items()}, "spin W")
    check(list(map(test,chain))==[0,-2,-2,16], "nonzero third adjoint")
    for site in range(4):
        C = {(j,j): F(1) for j in range(3*site,3*site+3)}
        check(all(not bracket(C,P,tensor) for P in [A,B,W]), "Casimir")
    print("Fraction brackets canonical W=-gradV.M^-1.gradV, spin W terms",len(W),
          "spin derivatives",*[test(v) for v in chain])


def oscillator(stages, n):
    # Exact unit-frequency reference. Power one-step matrices by squaring.
    pre,k = stages
    def mat(seq):
        a,b,c,d = R(1),R(0),R(0),R(1)
        for op,s,g in seq:
            if op == 'A':
                a,b = a+s*c/n,b+s*d/n
            else:
                y = 2*g/n**3-s/n
                c,d = c+y*a,d+y*b
        return mp.matrix([[a,b],[c,d]])
    w = mat(inverse(pre))*(mat(k)**n)*mat(pre)
    return mp.norm(w[:,0]-mp.matrix([mp.cos(1),-mp.sin(1)]))


def mutations():
    # Unmerged independent occurrences, including pre and post taken separately.
    for p in (4,6,8):
        for grad in (True,False):
            pre,k = scheme(rat,grad,p)
            seq = pre+k+inverse(pre)
            eps = rat(1,1000000)
            # Only degree one is needed to disprove consistency at every c slot.
            for i,(letter,_,_) in enumerate(seq):
                total = rat(0)
                for j,(x,c,_) in enumerate(seq):
                    if x == letter:
                        total = total+c+(eps if i==j else rat(0))
                check((total-rat(1)).l > S//2000000,"missed c mutation")
            slots = []
            for i,(letter,c,g) in enumerate(k):
                if g.bound():
                    mutant = k[:]
                    mutant[i] = (letter,c,g+eps)
                    v = expansion(pre+mutant+inverse(pre),3,rat)
                    check((v["BAB"]-rat(1,6)).l > S//1000000,"missed g mutation")
                    slots.append(i)
            pre,k = scheme(R,grad,p)
            results = []
            for i in [-1]+slots:
                j = max(0,i)
                x,c,g = k[j]
                bad = k[:]
                delta = R("1e-6")
                bad[j] = (x,c+delta*(i<0),g+delta*(i>=0))
                e = [oscillator((pre,bad),n) for n in (4096,8192)]
                slope = mp.log(e[0]/e[1],2)
                check(abs(slope-(0 if i<0 else 2))<R(".01"), "mutation slope")
                results.append(mp.nstr(slope,7))
            print(("FG" if grad else "P")+str(p), "mutated c slots",len(seq),
                  "g slots",len(slots),"slope first c, then every g",*results)


def lift_checks():
    # The two eigenspaces of the decoded position Jacobian are radial/tangential.
    def run(z, time, n):
        h = time/n
        d = h*h/24
        r0 = abs(z[0])
        r = mp.findroot(lambda y: y+d/y**2-r0, r0)
        axis = z[0]/r0
        t = d/r**3
        v = z[1]/axis
        internal = [axis*r, axis*(mp.re(v)*(1-2*t)+1j*mp.im(v)*(1+t))]
        q, v = integrate(gravity(None), internal, ([],scheme(R,True,4)[1]),time,n)
        t = d/abs(q)**3
        axis = q/abs(q)
        v /= axis
        return [q*(1+t),axis*(mp.re(v)/(1-2*t)+1j*mp.im(v)/(1+t))]
    z = [mp.mpc(.75), 1j*mp.sqrt(R(5)/3)]
    t = R('.35')
    a,b,c = [run(z,t,n) for n in (8,16,32)]
    slope = mp.log(distance(a,b)/distance(b,c),2)
    err = distance(z,run(run(z,t/4,1),-t/4,1))
    check(abs(slope-4)<R('.04') and err<R('1e-60'),"lift")
    print("Lift4 Kepler order",mp.nstr(slope,9),"echo",mp.nstr(err,9))


def controls():
    # One harmonic mode, m=beta=1. Exact stationary covariance of the BAOAB chain.
    # Evolve covariance (Var q, Cov(q,p), Var p) through B A O A B.
    a, w2 = F(1,8), F(9,4)
    for rho in (F(1), F(7,8), F(1,2)):
        target = (1/w2, F(0), 1-w2*a*a)
        x,y,z = target
        for op in "BAOAB":
            if op == 'A':
                x,y = x+2*a*y+a*a*z, y+a*z
            elif op == 'B':
                y,z = y-a*w2*x, z-2*a*w2*y+a*a*w2*w2*x
            else:
                y,z = rho*y, rho*rho*z+1-rho*rho
        check((x,y,z)==target, "BAOAB covariance")
    # Closed-form uniaxial damping with H=-z, alpha=.2, time=1.5
    def llg(s,t):
        x,y,z = s
        u = mp.atanh(z)+t/5
        v = (x+1j*y)*mp.exp(-1j*t)*mp.cosh(mp.atanh(z))/mp.cosh(u)
        return [mp.re(v),mp.im(v),mp.tanh(u)]
    start=[R('.8'),R(0),R('.6')]
    end=llg(start,R('1.5'))
    check(end[2]>start[2] and abs(mp.norm(end)-1)<R('1e-70')
          and distance(llg(end,R('-1.5')),start)<R('1e-70'),"damped field")
    print("BAOAB exact covariance",*target,"LLG H_end",mp.nstr(-end[2],12))
    # Distinct projected closure errors with the same projection.
    def coarse(x, size):
        return [sum(x[j:j+size])/size for j in range(0,8,size) for _ in range(size)]
    def marginal(x):
        y = x[-2:]+x[:-2]
        return [sum(y[:4]),sum(y[4:])]
    for b,expected in [(F(1),1),(F(1,2),0)]:
        x = [b,F(0),1-b]+[F(0)]*5
        full = marginal(x)
        check(marginal(coarse(x,2))==full, "refinement")
        check(sum(abs(i-j) for i,j in zip(full,marginal(coarse(x,4))))==expected,"closure")
    print("8-state closure L1: 1, 0")


if __name__ == '__main__':
    print("Python",version.split()[0],"mpmath",mp.__version__,"dps",mp.mp.dps,
          "isolated",flags.isolated,"optimize",flags.optimize,"no_pyc",flags.dont_write_bytecode)
    algebra()
    brackets()
    dynamics()
    lift_checks()
    mutations()
    controls()
    print("PASS independent algebra, geometry, observed order and mutation classification")
