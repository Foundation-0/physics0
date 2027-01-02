#!/usr/bin/env python3
"""LPI-523 B2 spectral tests. Standard library only. Optional input RAR.mrt. No network dependencies."""
import math
from decimal import Decimal as D, getcontext, localcontext
from functools import lru_cache
from math import factorial, isqrt

getcontext().prec = 80
ZERO, ONE = D(0), D(1)
PI = D("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651328230664709384460955058223")
EULER = D("0.57721566490153286060651209008240243104215933593992359880576723488486772677766467093694706329174674951463144724980708248096050401448654")
# Apery's alternating central binomial series
Z3 = D(5)/2 * sum(D((-1)**(k-1)*factorial(k)**2)/(k**3*factorial(2*k))
                  for k in range(1, 140))
I = (ONE, PI**2/3, 4*PI*Z3, 4*PI**5/15)
SURF = 90*Z3/PI**2
C = 2*PI**3/45
A = D(299792458)*D("2.3e-18")/2
checks, mutants = set(), set()


def check(label, ok):
    if label in checks or not ok:
        raise ArithmeticError(label)
    checks.add(label)


def near(label, x, y, tol="1e-34"):
    if not abs(x-y) <= D(tol)*max(ONE, abs(y)):
        raise ArithmeticError(f"{label}: {x} vs {y}, error {abs(x-y)}")
    check(label, True)


def reject(label, altered, reference, gap="1e-12"):
    """A wrong prediction must visibly miss the independent observation."""
    if label in mutants or abs(altered-reference) <= D(gap)*max(ONE, abs(reference)):
        raise ArithmeticError("surviving mutation: " + label)
    mutants.add(label)


def f(x, fd=False):
    return x/(x.exp() + (1 if fd else -1)) if x else D(not fd)


@lru_cache(None)
def shells(d, limit):
    """Coefficients of theta_3^d, through squared radius limit."""
    a = [1] + [0]*limit
    for _ in range(d):
        b = a.copy()
        for n in range(1, isqrt(limit)+1):
            n2 = n*n
            for k in range(limit+1-n2):
                b[k+n2] += 2*a[k]
        a = b
    return a


@lru_cache(None)
def octants(limit):
    """Count nonnegative triples directly, independently of theta products."""
    a = [[0, 0, 0, 0] for _ in range(limit+1)]
    for i in range(isqrt(limit)+1):
        for j in range(isqrt(limit-i*i)+1):
            ij = i*i+j*j
            for k in range(isqrt(limit-ij)+1):
                if not (i or j or k):
                    continue
                row = a[ij+k*k]
                zeros = (i == 0)+(j == 0)+(k == 0)
                row[0] += 2**(3-zeros)
                row[1] += int(zeros == 0)
                row[2] += 1
                row[3] += 2-zeros
    return a


def epstein(d):
    """Ewald integral split at t=1, s=(d+1)/2, including both Mellin tails."""
    s = D(d+1)/2
    rt = PI.sqrt()
    total = 2-1/s
    for n, count in enumerate(shells(d, 47)):
        if not n or not count:
            continue
        x = PI*n
        r = x.sqrt()
        em = (-x).exp()
        term = acc = D(2)
        for j in range(1, 700):
            term *= 2*x/(2*j+1)
            acc += term
            if term < acc*D("1e-76"):
                break
        half = rt-r*em*acc
        minus = 2*(em-r*half)
        pos = (em/x, half/(2*x*r)+em/x, (1+x)*em/x**2)[d-1]
        total += count*(pos+minus)
    return PI**s*total/(rt/2 if d == 2 else ONE)


Z = (ZERO, epstein(1), epstein(2), epstein(3))


@lru_cache(None)
def k0(z):
    """Logarithmic I_0 series and large-argument expansion for K_0."""
    if z > 60:
        term = s = ONE
        for j in range(1, 61):
            term *= -D((2*j-1)**2)/(8*j*z)
            s += term
        return (PI/(2*z)).sqrt()*(-z).exp()*s
    with localcontext() as ctx:
        ctx.prec = 132
        term = ONE
        h = total = -(z/2).ln()-EULER
        for j in range(1, 240):
            term *= z*z/(4*j*j)
            h += ONE/j
            total += term*h
            if term < D("1e-106"):
                break
        return total


def algebraic(d, h):
    return (0, ONE, PI, 4*PI)[d]*Z[d]*(h/(2*PI))**(d+1)/I[d]


@lru_cache(None)
def waves(d, h, first=False):
    """Nonzero reciprocal lattice vectors, Bose Matsubara poles."""
    nmax = 1 if first else int(148/(4*PI**2/h))
    mult = shells(d, nmax*nmax)
    total = ZERO
    for n, count in enumerate(mult):
        if not n or not count:
            continue
        k = 2*PI*D(n).sqrt()/h
        for m in range(1, isqrt(nmax*nmax//n)+1):
            a = 2*PI*m
            z = k*a
            if d == 1:
                kernel = PI/a*(-z).exp()
            elif d == 2:
                kernel = 2*PI*k0(z)
            else:
                kernel = 2*PI**2/k*(-z).exp()
            total -= count*2*a*a*kernel
    return total/I[d]


def stats(bose, doubled, d):
    return (2**d*bose-doubled)/(2**d-1)


def flat_tests():
    near("Ewald/d1", Z[1], I[1])
    near("Apery", Z3, D("1.2020569031595942853997381615114499907649862923405"))
    near("K0", k0(D(1)), D("0.42102443824070833333562737921260903613621974822666"))
    check("A002102", [r[2] for r in octants(12)[1:]] == [3,3,1,3,6,3,0,3,6,6,3,1])
    for trial, h in enumerate((D("2.4"), D("3.1"))):
        alpha = h/(2*PI**2)
        e = (-4*PI**2/h).exp()
        lim = int(144/h)**2
        octs = octants(lim)
        torus = shells(3, lim)
        check(f"shells/{trial}", all(octs[n][0] == torus[n] for n in range(1,lim+1)))
        for step in (h, 2*h):
            q = (-4*PI**2/step).exp()
            near(f"dual1/{step}", waves(1,step,True)/q, -24)
            near(f"dual2/{step}", waves(2,step,True)/k0(4*PI**2/step), -16*PI**2/Z3)
            near(f"dual3/{step}", waves(3,step,True)/q, -180*step/PI**2)
        for fd in (False, True):
            key = f"{trial}/{'F' if fd else 'B'}/"

            def evaluate(fun, d=3):
                return stats(fun(h),fun(2*h),d) if fd else fun(h)

            def bulk(d):
                return I[d]/h**d*(1-ONE/2**d if fd else 1)

            g = [f(h*D(n).sqrt(),fd) for n in range(lim+1)]
            odd = [g[n*n] for n in range(1,isqrt(lim)+1)]
            interval = 2*sum(odd)/bulk(1)
            circle = 2*sum(odd[1::2])/(bulk(1)/2)
            for name, obs, spacing, lin, quad in (
                ("D", interval, h,-6,PI**2),
                ("Nprime",interval,h,-6,PI**2),
                ("Nfull",interval+2*g[0]/bulk(1),h,6,PI**2),
                ("Sprime",circle,2*h,-12,4*PI**2),
                ("Sfull",circle+2*g[0]/bulk(1),2*h,0,4*PI**2)):
                dual = evaluate(lambda b: waves(1, b*spacing/h), 1)
                pred = 1+(0 if fd else lin)*alpha+(-2 if fd else 1)*quad*alpha**2
                near(key+name,obs-dual,pred)
                q = (-2*PI**2/spacing).exp()
                near(key+name+"/leading",evaluate(lambda b: waves(1,b*spacing/h,True),1)
                     / (q if fd else q*q), 24-48*q if fd else -24)
            lambert = 15*h**3/PI**4*sum((i+1)**2*y for i,y in enumerate(odd))

            def e4(b):
                return 240*sum(D(m**3)/((4*PI**2*m/b).exp()-1) for m in range(1,46))

            lambert /= (D(7)/8 if fd else 1)
            predicted = 1+evaluate(lambda b:e4(b)-b**4/(16*PI**4))
            near(key+"E4",lambert,predicted)
            near(key+"E4-leading",evaluate(e4)/(e.sqrt() if fd else e),
                 sum((8*e**(D(m)-D("0.5"))/(1-e**m)-e.sqrt()**(m-1)/(1-e.sqrt()**m))
                     *240*m**3/7 if fd else 240*m**3*e**(m-1)/(1-e**m) for m in range(1,46)))
            if fd:
                near(key+"FD-identity", f(h,True),f(h)-f(2*h))
                reject("FD-double-"+key,f(h)-2*f(2*h),g[1])
            else:
                reject("E2-anomaly-"+key,1+PI**2*alpha**2+waves(1,h),interval)
            for d in (1,2,3):
                direct = sum(w*y for w,y in zip(shells(d,lim),g))/bulk(d)
                dual = evaluate(lambda b: algebraic(d,b)+waves(d,b), d)
                near(key+f"Poisson{d}",direct,1+dual)

            def remainder(b, sign):
                def term(d):
                    return algebraic(d,b)+waves(d,b)
                return (term(3)+3*sign*b*I[2]/I[3]*term(2)
                        +(3 if sign else -3)*b*b*I[1]/I[3]*term(1))

            per, dirichlet, neumann, pec = [sum(w*y for w,y in zip(row,g))/bulk(3)
                                             for row in zip(*octs)]
            tor = per
            for mult in ((2,4) if fd else (1,2)):
                measured = sum(mult*w*y for w,y in zip(torus[1:],g[1:]))/(mult*bulk(3))
                near(key+f"T3/{mult}",measured,
                     1+evaluate(lambda b:algebraic(3,b)+waves(3,b))-(0 if fd else 240*PI*(alpha/2)**3))
            near(key+"T3-full",tor+g[0]/bulk(3),1+evaluate(lambda b:algebraic(3,b)+waves(3,b)))
            near(key+"T3-quartic",evaluate(lambda b:algebraic(3,b)),
                 240*Z[3]*(alpha/2)**4*(-D(8)/7 if fd else 1))
            reject("torus-E4-"+key,lambert,tor)
            if not fd:
                reject("torus-origin-"+key,tor+1/bulk(3),tor)
                reject("PEC-two-each-"+key,8*neumann,4*pec)
                reject("PEC-TM-only-"+key,8*dirichlet,4*pec)
                reject("torus-240-"+key,240*e,waves(3,h,True))
            for name,obs,s,c3 in (
                ("cube-D",8*dirichlet,-1,-30*PI),
                ("cube-N",8*neumann,1,-210*PI),
                ("cube-Nfull",8*(neumann+g[0]/bulk(3)),1,30*PI),
                ("cube-PEC",4*pec,0,60*PI)):
                a1 = s*SURF*(D(6)/7 if fd else 1)
                a2 = (1 if s else -1)*15*PI*(D(4)/7 if fd else 1)
                poly = 1+a1*alpha+a2*alpha**2+(0 if fd else c3)*alpha**3
                near(key+name,obs-evaluate(lambda b:remainder(b,s)),poly)
                if not fd:
                    reject("corner-"+key+name,poly-c3*alpha**3,obs-remainder(h,s))
            near(key+"3D-leading",evaluate(lambda b:waves(3,b,True))/(e.sqrt() if fd else e),
                 720*alpha/7*(1-4*e.sqrt()) if fd else -360*alpha)
            if fd:
                reject("FD-period-"+key, waves(3,h,True), evaluate(lambda b:waves(3,b,True)))


def ball_resolvent_fit():
    """D, N (with zero), PEC. Fit 12*z*Tr(H+z²)^−2 in 1/z through degree 4."""
    with localcontext() as ctx:
        ctx.prec = 140
        k = 96
        # Extrapolate angular partial sums through l=N-1 to 1/N=0.
        # Nodes N = d*(k+1-i). For these nodes the weights are independent of d.
        weights = [D((-1)**i * (k+1-i)**k) / (factorial(i)*factorial(k-i))
                   for i in range(k+1)]

        def traces(z):
            x = D(z*z)
            d = (z+6)//7
            limit = (k+1)*d
            p = q = r = D(0)
            sums = [D(0)]*3
            tails = []
            for ell in range(limit+80, -1, -1):
                # p = I_{ell+3/2}(z)/(z*I_{ell+1/2}(z)), q,r its x-derivatives.
                h = 1 / (2*ell+3+x*p)
                j = -(p+x*q)*h*h
                r = 2*j*j/h - (2*q+x*r)*h*h
                p, q = h, j
                if ell >= limit:
                    continue
                if (ell+1) % d == 0:
                    tails.append(tuple(sums))
                # Negative second log derivatives of the radial products.
                f, g, b = ell+x*p, p+x*q, 2*q+x*r
                a = -q/2
                sums[0] += (2*ell+1)*a
                sums[1] += (2*ell+1)*(a+(g/f)**2-b/f)
                if ell:
                    sums[2] += (2*ell+1)*(2*a+(g/(f+1))**2-b/(f+1))
            return [12*z*sum(w*(s-t) for w, t in zip(weights, col))
                    for s, col in zip(sums, zip(*tails))]

        # Lagrange fit at 1/z with equally spaced z, independent of predictions.
        m, start, step = 36, 38, 4
        nodes = [start+i*step for i in range(m+1)]
        coeffs = [[D(0)]*5 for _ in range(3)]
        for i, z in enumerate(nodes):
            basis = [D((-1)**(m-i)*z**m)/(step**m*factorial(i)*factorial(m-i))]
            for y in nodes:
                if y != z:
                    basis = [a-b*y for a,b in zip(basis+[0], [0]+basis)][:5]
            for row, v in zip(coeffs, traces(z)):
                for j, w in enumerate(basis):
                    row[j] += v*w
        return coeffs


def diameter_fit():
    """Two-reflection stationary-phase integral from spherical Hankel functions."""
    with localcontext() as ctx:
        ctx.prec = 116
        scale = 10**100
        # At k = -i*scale, after removing (-/+i)^(l+1)*exp(+/-ik)/k,
        # the two spherical Hankel functions are alternating/positive polynomials.
        def hankel(y):
            ell = math.isqrt(int(y*scale))
            ll = ell*(ell+1)
            a = p = q = D(1)
            dp = dq = D(0)
            for m in range(1, 201):
                a = a*(ll-m*(m-1))/(2*m*scale)
                b = -a if m % 2 else a
                p += b
                q += a
                dp -= m*b
                dq -= m*a
            # dp and dq are k*d/dk. For Robin(u) the extra factor acts on r^−1.
            return ((p/q)**2,
                    (((scale-1)*p+dp)/((-scale-1)*q+dq))**2,
                    ((scale*p+dp)/(-scale*q+dq))**2)

        # Gauss-Legendre on [0,52], using floats only for Newton seeds.
        n = 64
        values = [D(0)]*3
        for j in range(1, n//2+1):
            x = D(str(math.cos(math.pi*(j-.25)/(n+.5))))
            for _ in range(9):
                p, q = D(1), x
                for m in range(2, n+1):
                    p, q = q, ((2*m-1)*x*q-(m-1)*p)/m
                slope = n*(p-x*q)/(1-x*x)
                delta = q/slope
                x -= delta
                if abs(delta) < D('1e-75'):
                    break
            weight = 52/((1-x*x)*slope*slope)
            for y in (26*(1-x), 26*(1+x)):
                for i, v in enumerate(hankel(y)):
                    values[i] += v*weight
        return values


def sincos(x):
    n = int((2*x/PI).to_integral_value())
    y = x-n*PI/2
    w = -y*y
    s = ds = y
    c = dc = ONE
    for j in range(2, 78, 2):
        ds *= w/(j*(j+1))
        dc *= w/(j*(j-1))
        s += ds
        c += dc
        if abs(dc) < D("1e-74"):
            break
    return ((s,c),(c,-s),(-s,-c),(-c,s))[n%4]


def radial(ell, x, high):
    s,c = sincos(x) if high else (math.sin(x),math.cos(x))
    # Riccati-Bessel w=x*j_l. w''=(l(l+1)/x^2-1)w.
    a,b = c,s
    for m in range(ell):
        a,b = b,(2*m+1)*b/x-a
    d = a-ell*b/x
    dd = (ell*(ell+1)/(x*x)-1)*b
    return ((b,d),(d-b/x,dd-d/x+b/(x*x)),(d,dd))


def root_tests():
    # Independent reference traces at b=11/4 from J_(l+1/2) roots to x=65.
    reference = [
        ("0.001529953363278305870417347247011348591057428598405822761",
         "0.000170456567059747368113488644701672531221067630317945506"),
        ("0.000053148451094183927008729992630120234284246146750227081",
         "0.061333589503507412096601765550076591851374115293550727870"),
        ("0.058274595349735500172705075348162932592803153118298880911",
         "0.013364386382968646882861941070073368671289933238606174250")]
    first = ("4.4934094579090641753078809272803220822155838722900408",
             "2.08157597781810061053764960156859949761791503237044376",
             "2.74370726999226938256112208112030713720427967555828931")
    totals = [[ZERO,ZERO] for _ in range(3)]
    counts = [0]*3
    b = D("2.75")
    for ell in range(52):
        lo = max(1,ell)
        v = radial(ell,lo,False)
        found = [False]*3
        for i in range(4*lo+1,209):
            w = radial(ell,i/4,False)
            for j in range(3):
                if v[j][0]*w[j][0] >= 0:
                    continue
                # Floats only seed a bracket. All refinements and tests use Decimal.
                x = D(2*i-1)/8
                for _ in range(10):
                    value, slope = radial(ell,x,True)[j]
                    x -= value/slope
                    if abs(value) < D("1e-49"):
                        break
                check(f"root/{ell}/{j}/{i}", i-1 < 4*x < i and
                      abs(radial(ell,x,True)[j][0]) < D("1e-55"))
                if ell == 1 and not found[j]:
                    near(f"l=1/{j}",x,D(first[j]),"1e-50")
                found[j] = True
                counts[j] += 1
                totals[j][int(ell>0)] += (2*ell+1)*f(b*x)
            v = w
    check("root census", counts == [326,349,350])
    for j, row in enumerate(totals):
        for k,val in enumerate(row):
            near(f"Bessel sum/{j}/{k}",val/D(reference[j][k]),ONE,"1e-48")
    near("l=0 union",totals[0][0]+totals[2][0],sum(f(b*PI*n/2) for n in range(1,60)),"1e-52")
    pec = totals[0][1]+totals[2][1]
    near("PEC spectrum",pec,sum(totals[0]+totals[2])-sum(f(b*PI*n/2) for n in range(1,60)))
    reject("PEC monopoles",sum(totals[0]+totals[2]),pec)
    reject("PEC scalar N",totals[0][1]+totals[1][1],pec)
    return sum(counts), pec*b**3/(2*C)


def ball_tests():
    fits = ball_resolvent_fit()
    r = PI.sqrt()
    gamma = (r,ONE,r/2,ONE,3*r/4)
    refs = ((1/(6*r),-ONE/4,1/(3*r),-ONE/48,-2/(315*r)),
            (1/(6*r),ONE/4,1/(3*r),D(7)/48,2/(9*r)),
            (1/(3*r),ZERO,-4/(3*r),D(5)/8,-16/(315*r)))
    rows = ((-SURF,40,-30),(SURF,40,210),(0,-80,450))
    worst = ZERO
    for j,fit in enumerate(fits):
        heat = [a/(12*g) for a,g in zip(fit,gamma)]
        for k,(a,target) in enumerate(zip(heat,refs[j])):
            near(f"heat/{j}/{k}", a,target,"1e-37")
            worst = max(worst, abs(a-target))
        pol = (1,1,2)[j]
        # 2/Gamma(p/2) * Gamma(p+1)*zeta(p+1), p=3,2,1. p=0 residue = 1.
        factors = (4*PI**4/(15*r),4*Z3,PI**2/(3*r),ONE)
        for primed in ((False,True) if j==1 else (False,)):
            for fd in (False,True):
                denom = pol*C*(D(7)/8 if fd else 1)
                for k in range(4):
                    coef = (heat[k]-int(primed and k==3))*factors[k]*(4*PI)**k/denom
                    if fd:
                        coef *= 1-ONE/2**(3-k)
                    expected = (1,*rows[j])[k] - int(primed and k==3)*1440
                    if fd:
                        expected *= (ONE,D(6)/7,D(4)/7,ZERO)[k]
                    near(f"ball/{j}/{primed}/{fd}/{k}",coef,expected,"1e-33")
        if j==2:
            reject("wrong PEC curvature", 2/(3*r),heat[2])
            reject("heat monopole left in",ONE/8,heat[3])
            reject("unpaired surface",ONE/4,heat[1])
    # Recreate the PEC heat trace from scalar D + Robin(1) and the l=0 union.
    robin = (1/(6*r), ONE/4, -2/(3*r),D(7)/48)
    removed = (0,0,1/r,-ONE/2)
    for k in range(4):
        near(f"TE+TM/{k}",refs[0][k]+robin[k]-removed[k],fits[2][k]/(12*gamma[k]))
    amplitudes = diameter_fit()
    for mode, value in zip(("D","N","R1"),amplitudes):
        near("diameter/"+mode,value,ONE/2,"1e-40")
    for mode, amp in enumerate((amplitudes[0],amplitudes[1],(amplitudes[0]+amplitudes[2])/2)):
        # Derivative of csch^2 at the diameter. Isolate pole m=1.
        for fd in (False, True):
            alpha = D("0.019")
            b = 4*PI*alpha
            def lead(t):
                return amp*8*PI**2/t**2*(-8*PI/t).exp()*t**3/C
            obs = stats(lead(b),lead(2*b),3) if fd else lead(b)
            q = (-ONE/alpha).exp()
            near(f"ball exp/{mode}/{fd}",obs/(alpha*(q if fd else q*q)),
                 (2880*q-720)/7 if fd else 360)
    return worst,max(abs(v-ONE/2) for v in amplitudes)


def kernel_tests():
    """Transform the oscillatory diameter density directly by summing Planck harmonics."""
    # 2b Im sum_{n>=1} (nb-4i)^(-3). Euler-Maclaurin tail after 80 terms.
    from fractions import Fraction
    bern = [Fraction(1)]
    for n in range(1,41):
        bern.append(-sum(math.comb(n+1,k)*bern[k] for k in range(n))/(n+1))

    def transform(b):
        def imag(n, power):
            a = b*n
            real, v = ONE, ZERO
            for _ in range(power):
                real,v = real*a-4*v, 4*real+a*v
            return v/(a*a+16)**power
        s = sum(imag(n,3) for n in range(1,80))
        s += imag(80,3)/2+imag(80,2)/(2*b)
        for j in range(2,41,2):
            beta = D(bern[j].numerator)/bern[j].denominator
            s += beta*(j+1)/2*b**(j-1)*imag(80,j+2)
        return 2*b*s

    def exponential(b):
        q = (-8*PI/b).exp()
        return 4*PI**2/b**2*q*(1+q)/(1-q)**3

    for b in (ONE,D(2)):
        v = (b/64-transform(b))/PI
        near(f"diameter Fourier/{b}",v/exponential(b),ONE,"1e-42")
        fd = (-b/64-transform(b)+transform(2*b))/PI
        near(f"diameter Fourier F/{b}",fd/(exponential(b)-exponential(2*b)),ONE,"1e-42")
        reject(f"diameter sign/{b}",-v,exponential(b))


def physical_tests():
    def renda(u):
        s = deriv = second = ZERO
        for n, row in enumerate(octants(2116)):
            if not row[2]:
                continue
            x = u*D(n).sqrt()
            t = 1/(x.exp()-1)
            a = row[2]*x*t
            y = x*(1+t)
            s += a
            deriv += a*(4-y)
            second += a*(12-8*y+y*y*(1+2*t)/(1+t))
        scale = 30*u**3/PI**5
        return s*scale, deriv*scale/u, second*scale/u**2

    u = D("2.7897073292843517927200824397819014728059173199359")
    peak,slope,curvature = renda(u)
    near("Renda stationary", slope, ZERO,"1e-43")
    check("Renda curvature",curvature < D("-0.1"))
    near("Renda peak",peak,D("2.1671992734931620691994033798929164340755971060444"),"1e-43")
    near("Renda acceleration",2*PI**2*A/u*10**9,D("2.4394371922854112652720196140045865707437890486799"))
    at_reported = renda(2*PI**2*A/D("1.20e-9"))[0]
    near("Renda at published location", at_reported,D("1.21467531004320282012333977942156758145943652756"))
    reject("Renda figure",peak,at_reported)
    check("Brodie vs alpha", 1-(2*A/(2*A))**2 == 0)
    reject("Brodie scale",1-(ONE/2)**2,0)
    near("LPI half", (1+ONE/2)**(-2),D(4)/9)
    # Implicit g mu(A/g)=g_N. Solve the positive cubic by iteration.
    sat = D("6.46e-5")
    g = sat
    for _ in range(15):
        g = sat*(1+A/g)**2
    near("LPI implicit", g**3/(g+A)**2/sat,ONE)
    check("Saturn leading scales", 4*A*A/sat < 15*PI*A*A/sat < 80*A*A/sat
          < D("5e-13") < 2*A < SURF*A)
    check("LPI sunward", D("1379") < (g-sat)/D("5e-13") < 1380)
    near("BTFR residual",((sat**2+2*A*sat).sqrt())**2/sat,sat+2*A)
    near("Hamiltonian decade", (D(10)**(ONE/6))**6,10)
    gbar = D("1e-12")
    gstar = gbar/(1-(-(gbar/D("1.2e-10")).sqrt()).exp())
    amin = D(299792458)**2/D("8.8e26")
    check("SPARC diameters", 2*PI**2*A/gstar > 2*PI**2*amin/gstar > 170)
    check("SPARC fitted ratio",D("0.0872") < gbar/gstar < D("0.0873"))
    for h,bound in ((D(56),D("0.000184")),(D(170),D("3e-27"))):
        y = (-h/2).exp()
        majorant = 27*h**4*y*(1+11*y+11*y*y+y**3)/(1-y)**5
        near(f"fourth moment/{h}",sum(j**4*y**(j-1) for j in range(1,12)),
             majorant/(27*h**4*y))
        check(f"SPARC bound/{h}",majorant < bound and 3*gstar*bound < gbar)
    return peak,at_reported


def vacuum_tests():
    """Compute Z_d(-1/2) with a theta split at t=2, independently of Z_d((d+1)/2)."""
    s = -ONE/2
    r = PI.sqrt()

    def gamma_upper(a, y):
        if a in (1,2):
            return (-y).exp()*(y+1 if a==2 else ONE)
        # Entire series for the lower incomplete gamma at a=1/2.
        with localcontext() as ctx:
            ctx.prec = 128
            term = ONE
            v = ONE
            for i in range(1,700):
                term *= -y/i
                v += term/(2*i+1)
                if abs(term) < D("1e-92"):
                    break
            half = PI.sqrt()-2*y.sqrt()*v
            return (2*((-y).exp()/y.sqrt()-half) if a<0
                    else half/2+y.sqrt()*(-y).exp())

    for d in range(1,4):
        t = D(d)/2-s
        v = -(D(2)**(-t))/t-D(2)**s/s
        for n,count in enumerate(shells(d,86)):
            if not n or not count:
                continue
            x = PI*n
            if n <= 21:
                v += count*x**(-s)*gamma_upper(s,2*x)
            v += count*x**(-t)*gamma_upper(t,x/2)
        zneg = v*PI**s/(-2*r)
        for h in (D("1.25"), D(3)):
            vacuum = h**(d+1)*zneg/(2*I[d])
            near(f"vacuum/{d}/{h}",vacuum,-algebraic(d,h))
            near(f"vacuum F/{d}/{h}",stats(algebraic(d,h),algebraic(d,2*h),d),
                 vacuum/(1-ONE/2**d))


def sparc_tests():
    """The optional RAR.mrt argument recomputes all counts from primary data."""
    import sys
    from hashlib import sha256
    from pathlib import Path
    cuts = [D("-10.15"),D("-10.45"),D("-10.75"),D("-11.05")]
    counts = [(1354,1160),(710,474),(170,79),(12,5)]
    amin = D(299792458)**2/D("8.8e26")
    edge = D("7.19e-11")
    check("gap threshold",2*PI**2*amin/edge > 28)
    y = D(-28).exp()
    upper = 250*28**4*y*(1+11*y+11*y*y+y**3)/(1-y)**5
    check("positive bound",upper < D("0.000107") and edge*upper < D("7.7e-15") < D(10)**D("-12.13"))
    check("mode bulk divisor",min(I[3]/8, C*(PI/2)**3)*7/8 > 1 and 28**2*I[1]/4 > 1)
    check("origin bound",min(12*amin,2*PI**2*amin*28**2/(I[3]/8)) > D(10)**D("-9.79"))
    for k,cut in enumerate(cuts):
        check(f"threshold/{k}",2**k*D(10)**cut < edge)
    if len(sys.argv)==1:
        return
    if len(sys.argv)!=2:
        raise ValueError("optional argument: path to SPARC RAR.mrt")
    raw = Path(sys.argv[1]).read_bytes()
    check("RAR checksum",sha256(raw).hexdigest()=="24aa7059dab7fa44787f7c11191052489899819370f6508621674769f3b72833")
    data = [tuple(map(D,row.split())) for row in raw.decode().splitlines()[13:]]
    check("RAR count",len(data)==2693)
    check("RAR minimum",min(a-da for a,da,b,db in data)==D("-12.13"))
    check("RAR maximum low",max(a+da for a,da,b,db in data if b<=cuts[0])==D("-9.79"))
    for i,cut in enumerate(cuts):
        check(f"RAR census/{i}",(sum(b<=cut for a,da,b,db in data),
                                 sum(b+db<=cut for a,da,b,db in data))==counts[i])


def main():
    vacuum_tests()
    sparc_tests()
    flat_tests()
    heat, wave = ball_tests()
    roots, pec = root_tests()
    kernel_tests()
    peak, reported = physical_tests()
    check("mutation minimum",len(mutants)>=8)
    print("LPI-523 B2 | WEIGHTS=0 | Decimal precision 80+ | tolerance <=1e-33")
    print(f"scalar surface magnitude {SURF:.38f} | PEC surface 0, cube -15*pi, ball -80")
    print(f"T3 Bose positive modes c3=-240*pi | Epstein Z3(2)={Z[3]:.38f}")
    print(f"ball roots {roots} | PEC ratio at b=2.75 {pec:.38f}")
    print(f"max absolute errors | ball heat {heat:.3E} | diameter saddle {wave:.3E}")
    print(f"Renda Eq.28 stationary {peak:.36f} | at 1.20e-9 {reported:.36f}")
    print("SPARC finite bound for positive modes passed | Cassini gamma is independent")
    print(f"PASS checks={len(checks)} rejected_mutations={len(mutants)}")


if __name__ == "__main__":
    main()
