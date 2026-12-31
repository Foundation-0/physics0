"""Rebuild the scalar, matrix and binary64 records and both complete articles."""
import argparse
from fractions import Fraction as Q
from itertools import combinations, product
from math import lcm
import json
from pathlib import Path

BASE = Path(__file__).resolve().parent
CERT = 'bio_chirality_certificates.json'


def require(test, code):
    if not test:
        raise SystemExit('reject ' + code)


def rat(x):
    require(type(x) in (Q, int), 'exact-type')
    return f'{x.numerator}/{x.denominator}'


def encode(obj):
    if isinstance(obj, (tuple, list)):
        return [encode(i) for i in obj]
    return rat(obj)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def cross(a, b):
    return tuple(a[i-2]*b[i-1] - a[i-1]*b[i-2] for i in range(3))


def act(m, p):
    return tuple(dot(r, p) for r in m)


def compose(a, b):
    return [list(act(list(zip(*b)), r)) for r in a]


def unit(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def spin(q):
    w, *v = q
    columns = [[(w*w-dot(v, v))*e[j]+2*dot(v, e)*v[j]+2*w*cross(v, e)[j]
                for j in range(3)] for e in unit(3)]
    return [list(row) for row in zip(*columns)]


def initial(l):
    return [(l-j-k, j, k) for k in (0, 1) for j in range(l-k+1)]


def basis(l):
    # Solve the Laplace equation with monomial Cauchy data at z = 0.
    out = []
    for seed in initial(l):
        h = {seed: Q(1)}
        for k in range(seed[2], l-1, 2):
            for j in range(l-k-1):
                i = l-k-2-j
                value = ((i+2)*(i+1)*h.get((i+2,j,k), 0)
                         + (j+2)*(j+1)*h.get((i,j+2,k), 0))
                if value:
                    h[i,j,k+2] = Q(-value, (k+2)*(k+1))
        out.append(h)
    return out


def substitute(poly, rows):
    ans = {}
    for powers, c in poly.items():
        block = {(0,0,0): c}
        for n, row in zip(powers, rows):
            for _ in range(n):
                tmp = {}
                for e, a in block.items():
                    for j, b in enumerate(row):
                        key = e[:j] + (e[j]+1,) + e[j+1:]
                        tmp[key] = tmp.get(key, 0) + a*b
                block = tmp
        for key, a in block.items():
            ans[key] = ans.get(key, 0) + a
    return ans


def action(l, r, vectors):
    # Row convention, h(Rx) = D(R) h(x).
    return [[f.get(e, 0) for e in initial(l)]
            for f in (substitute(h, r) for h in vectors)]


def evaluate(h, p):
    x, y, z = p
    return sum(c*x**i*y**j*z**k for (i,j,k), c in h.items())


def lifts():
    records = []
    for nums, den in [((1,0,0,0),1), ((1,2,2,4),5), ((1,4,4,4),7),
                      ((2,2,3,8),9), ((2,2,16,19),25), ((1,4,28,40),49),
                      ((1,4,12,80),81)]:
        q = tuple(Q(i, den) for i in nums)
        r = spin(q)
        require(dot(q, q) == 1 and compose(r, list(zip(*r))) == unit(3)
                and dot(r[0], cross(*r[1:])) == 1, 'rotation')
        tr = sum(r[i][i] for i in range(3))
        k = [(r[i-1][i-2]-r[i-2][i-1])/(1+tr) for i in range(3)]
        require(k == [z/q[0] for z in q[1:]], 'cayley')
        mats = []
        for l in range(1, 5):
            h = basis(l)
            d = action(l, r, h)
            require(compose(d, action(l, list(zip(*r)), h)) == unit(2*l+1),
                    'inverse')
            require(action(l, spin([-2*t for t in q]), h)
                    == [[4**l*x for x in row] for row in d], 'homogeneity')
            require(action(l, compose(r, r), h) == compose(d, d), 'composition')
            if den == 1:
                require(d == unit(2*l+1), 'identity')
            mats.append(d)
        records.append(dict(q=encode(q), cayley=encode(k), R=encode(r), D=encode(mats),
                            denominator=lcm(*(t.denominator for row in r for t in row))))
    require([a['denominator'] for a in records] == [1,25,49,81,625,2401,6561],
            'denominators')
    return records


def counts(start):
    # Weights of monomials in coordinates of weights -1,0,1.
    table = [{0:1}] + [{} for _ in range(9)]
    for k in range(start, 10):
        for a in range(k+1):
            for b in range(k+1-a):
                for d in range(k, 10):
                    for m, count in table[d-k].items():
                        w = m+a-b
                        table[d][w] = table[d].get(w, 0)+count
    return [v.get(0,0)-v.get(1,0) for v in table]


def charts():
    coeff = [Q(1)]
    for j in range(1, 6):
        coeff.append(coeff[-1]*Q(2*j, 2*j+1))
    data = []
    for m, q, bound in [(1, [1,Q(-4,5)], Q(2,5)),
                        (2, [1,Q(-4,3),Q(8,21)], Q(3,14))]:
        series = [sum(q[i]*coeff[k-i] for i in range(min(m,k)+1))
                  for k in range(2*m+2)]
        require(not any(series[m+1:-1]) and series[-1] > 0, 'matching')
        right = Q(3,4)
        require(all(sum(i*q[i]*v**(i-1) for i in range(1,m+1)) < 0
                    for v in (0,right)) and sum(c*right**i for i,c in enumerate(q)) == bound,
                'minimum')
        data.append(dict(p=encode(series[:m+1]), q=encode(q), minimum=rat(bound),
                         residual=rat(series[-1])))
    return data


def clouds():
    yield 'labelled', [(4,1,-1),(0,0,0),(-2,4,0),(-1,-2,5)], 'weighted'
    yield 'irregular', [(0,0,0),(3,1,0),(0,4,1),(1,0,2)], 'nine'
    yield 'origin', [(1,1,0),(2,-1,3),(0,2,1),(-2,0,4)], 'nine'
    yield 'centroid', [(2*i,3*j,5*i*j) for i,j in product((-1,1), repeat=2)], 'nine'
    for n in (6,8,12):
        x, y = Q(1), Q(0)
        points = []
        for j in range(n):
            points.append((2*x,2*y,Q(3*j,2)))
            x, y = (-11*x-60*y)/61, (60*x-11*y)/61
        yield 'helix'+str(n), points, 'nine'
        yield 'ribbon'+str(n), [(j,(-1)**j,0) for j in range(n)], 'zero'
    yield 'plane', [(2,1,0),(0,0,0),(-3,1,0),(0,-4,0)], 'zero'
    yield 'reflection', [(1,0,2),(1,0,-2),(0,3,0),(-2,-1,0)], 'zero'
    yield 'triangle', [(1,2,0),(0,2,1),(-1,-4,-1)], 'zero'
    for name, abc in [('123',(1,2,3)), ('124',(1,2,4)), ('125',(1,2,5)),
                      ('half',(Q(1,2),1,Q(3,2))), ('wide',(1,2,Q(17,4))),
                      ('narrow',(1,2,Q(31,8))), ('mixed',(Q(3,2),2,Q(9,2)))]:
        pts = []
        for j in range(3):
            a,b,c = abc[j:]+abc[:j]
            pts.extend((i*a,k*b,i*k*c) for i,k in product((1,-1),repeat=2))
        yield name, pts, 'thirteen'


def center(points):
    means = [Q(sum(col),len(points)) for col in zip(*points)]
    return [tuple(x-y for x,y in zip(p,means)) for p in points]


def edges(points):
    return sorted(sum((x-y)**2 for x,y in zip(a,b)) for a,b in combinations(points,2))


def velocity(squared):
    return sum(t*t for t in squared)/Q(5)


def odd(points, degree):
    # Clear denominators once. Sum over z after factoring the x and y sums.
    den = lcm(*(v.denominator for p in points for v in p))
    pts = [tuple(int(v*den) for v in p) for p in points]
    total = 0
    for z in pts:
        powers = [dot(a,z) for a in pts]
        def moment(k):
            return [sum(u*t**k for u,t in zip(col,powers)) for col in zip(*pts)]
        i = {7:0,9:1,13:2}[degree]
        total += dot(z,cross(moment(i),moment(i+1)))*(dot(z,z) if i == 0 else 1)
    return Q(total,den**degree) * (Q(-1,1152) if degree == 13 else 1)


def labelled(x):
    # Determinant of the first three weighted moments about the centroid.
    return dot(weighted(x,1), cross(weighted(x,2), weighted(x,3)))


def weighted(x, k):
    return [sum(a*w**k for a,w in zip(col,(1,2,4,7))) for col in zip(*x)]


def observe(raw, kind):
    c = center(raw)
    d = edges(raw)
    return dict(velocity=velocity(d), seven=odd(raw,7), nine=odd(c,9),
                thirteen=odd(c,13), weighted=labelled(c) if kind == 'weighted' else Q(0))


def quartics(abc, observed):
    a,b,c = abc
    x,y,z = a*a,b*b,c*c
    u,p = x*x+y*y+z*z, x*y+y*z+z*x
    prefactor = a*b*c*(x-y)*(y-z)*(z-x)
    true, printed = u-3*p, u-4*p
    require(prefactor and observed == prefactor*true, 'contraction')
    return dict(abc=encode(abc), U=rat(u), P=rat(p), prefactor=rat(prefactor),
                measured=rat(observed/prefactor), printed=rat(printed),
                opposite=int(true*printed < 0))


def feature(p):
    return [[evaluate(h,p) for h in basis(l)] for l in range(1,5)]


def exact():
    rotations = lifts()
    dims = [counts(1),counts(2)]
    require(dims[0][1:8:2] == [0,0,0,3] and dims[1][1:10:2] == [0,0,0,0,4],
            'degrees')
    samples, factors = {}, {}
    trials = entries = pairs = controls = hits = ties = 0
    rotation_error = mirror_leak = Q(0)
    for name, raw, kind in clouds():
        raw = [tuple(map(Q,p)) for p in raw]
        base = observe(raw,kind)
        opposite = [tuple(-v for v in p) for p in raw]
        mirror = observe(opposite,kind)
        require(edges(raw) == edges(opposite) and base['velocity'] == mirror['velocity'],
                'blindness')
        require(all(mirror[k] == -base[k] for k in base if k != 'velocity'), 'inversion')
        mirror_leak = max(mirror_leak, abs(base['velocity'] - mirror['velocity']))
        if kind == 'zero':
            require(not any(v for k,v in base.items() if k != 'velocity'), 'controls')
            mirror_leak = max(mirror_leak,
                              max(abs(v) for k,v in base.items() if k != 'velocity'))
            controls += 1
        else:
            pairs += 1
            ties += int(base['velocity'] == mirror['velocity'])
            hits += int(base[kind]*mirror[kind] < 0)
            require(base[kind] != 0, 'separation')
        if kind == 'thirteen':
            factors[name] = quartics(raw[0],base[kind])
            require(not base['nine'], 'isotropy')
        if name in ('origin','centroid'):
            degree = 7 if name == 'origin' else 9
            v = odd(raw,degree)
            require(v and odd([tuple(2*t for t in p) for p in raw],degree) == 2**degree*v,
                    'attainment')
        if kind != 'weighted':
            require(observe(raw[::-1],kind) == base, 'permutation')
        shifted = [tuple(t+i+1 for i,t in enumerate(p)) for p in raw]
        require(center(shifted) == center(raw), 'translation')
        f = feature(raw[0])
        for rec in rotations:
            r = [list(map(Q,row)) for row in rec['R']]
            for source, target in [(raw,base),(opposite,mirror)]:
                rotated = [act(r,p) for p in source]
                observed = observe(rotated,kind)
                rotation_error = max(rotation_error,
                                     max(abs(observed[k]-target[k]) for k in target))
                require(observed == target, 'invariance')
                trials += 1
            for m, old, new in zip(rec['D'],f,feature(act(r,raw[0]))):
                require(act([list(map(Q,row)) for row in m],old) == tuple(new), 'equivariance')
                entries += len(old)
        samples[name] = dict(points=encode(raw), channel=kind,
                             original={k:rat(v) for k,v in base.items()},
                             mirror={k:rat(v) for k,v in mirror.items()})
    a,b = factors['123'],factors['124']
    seq = [Q(t[k]) for t in (a,b) for k in ('measured','printed')]
    require(seq == [-49,-98,21,-63] and b['opposite'] == 1, 'sign')
    delta = seq[0]*seq[3]-seq[1]*seq[2]
    require(delta and pairs == ties == hits and controls == 6 and pairs == 14, 'gates')
    return dict(rotations=rotations, dimensions=dims, pade=charts(), clouds=samples,
                factors=factors, determinant=rat(delta), weights=[1,2,4,7],
                summary=dict(pairs=pairs, controls=controls, A_ties=ties, B_separated=hits,
                             A_accuracy=rat(Q(ties,2*pairs)), B_rate=rat(Q(hits,pairs)),
                             opposite=sum(f['opposite'] for f in factors.values()),
                             trials=trials, components=entries,
                             rotation_error=rat(rotation_error),
                             mirror_leak=rat(mirror_leak)))


def reference(angle):
    # Independent Rodrigues reference for the binary64 experiment.
    from math import factorial
    s = sum((-1)**j*angle**(2*j+1)/factorial(2*j+1) for j in range(6))
    c = sum((-1)**j*angle**(2*j)/factorial(2*j) for j in range(7))
    n = [Q(1,3),Q(2,3),Q(2,3)]
    return [[c*int(i == j)+(1-c)*n[i]*n[j]+s*cross(n,unit(3)[j])[i]
             for j in range(3)] for i in range(3)]


def binary64(data):
    import math
    import sys
    require(sys.float_info.mant_dig == 53 and sys.float_info.max_exp == 1024, 'binary64')
    gaps = []
    for sample in data['clouds'].values():
        x = [tuple(float(Q(v)) for v in row) for row in sample['points']]
        y = [tuple(-u for u in row) for row in x]
        def flow(p):
            return sum(v*v for v in edges(p))/5.0
        gaps.append(abs(flow(x)-flow(y)))
    require(all(g == 0.0 for g in gaps), 'float-blindness')
    rows = []
    for size in [0,15,12,8,4]:
        exact_angle = Q(1,10**size) if size else Q(0)
        theta = float(exact_angle)
        axis = (1.0/3,2.0/3,2.0/3)
        h = theta/4
        t = h*(1.0+h*h*(1.0/3+2*h*h/15))
        q = [(1-t*t)/(1+t*t), *(2*t*v/(1+t*t) for v in axis)]
        r = spin(q)
        tr = sum(r[i][i] for i in range(3))
        angle = math.acos((tr-1.0)/2)
        sine = math.sin(angle)
        # Encode the IEEE exceptional results explicitly. Native division raises.
        ratio = angle/sine if sine else math.nan
        slope = -0.5/sine if sine else -math.inf
        k = [(r[i-1][i-2]-r[i-2][i-1])/(1+tr) for i in range(3)]
        u = (3-tr)/4
        f = (1-2*u/3+8*u*u/315)/(1-4*u/3+8*u*u/21)
        vee = [v*(1+tr)*f/2 for v in k]
        log_error = max(float(abs(Q(v)-exact_angle*Q(n,3))) for v,n in zip(vee,(1,2,2)))
        want = reference(exact_angle)
        errors = []
        values = [*q,*k,*vee,f,log_error]
        for l in range(1,5):
            vectors = basis(l)
            approx = action(l,r,[{e:float(c) for e,c in b.items()} for b in vectors])
            target = action(l,want,vectors)
            values.extend(v for line in approx for v in line)
            errors.append(max(float(abs(Q(v)-a)) for line,ref in zip(approx,target)
                              for v,a in zip(line,ref)))
        require(all(map(math.isfinite, values)) and max(errors+[log_error]) < 1e-14,
                'stable')
        if not theta:
            require(not any(errors) and not log_error, 'float-identity')
        rows.append(dict(theta=theta, recovered=angle, angle_abs_error=abs(angle-theta),
                         naive_ratio=ratio if math.isfinite(ratio) else 'NaN',
                         naive_dtheta_dtrace=slope if math.isfinite(slope) else '-Inf',
                         cayley=k, log_error=log_error, D_errors=errors,
                         stable_nan=sum(map(math.isnan,values)), stable_inf=sum(map(math.isinf,values))))
    failures = sum(row['naive_ratio'] == 'NaN' for row in rows)
    poles = sum(row['naive_dtheta_dtrace'] == '-Inf' for row in rows)
    require(failures == poles == 4, 'naive')
    return dict(rows=rows, naive_nan=failures, naive_inf=poles, mirror_gap=max(gaps),
                max_D_error=max(max(row['D_errors']) for row in rows),
                max_log_error=max(row['log_error'] for row in rows))


def manuscript(e, f):
    a = e['summary']
    return f"""# Handedness in rational molecular point clouds

## Question and scope

Can an invariant distinguish a configuration from its inversion after averaging over proper rotations? Yes, when its parity is odd and its value is nonzero. On {a['pairs']} synthetic pairs, a distance flow tied on every pair. Three centered odd channels, selected by geometry class before scoring, separated all pairs. The degree seven witness addresses a separate question about a marked origin.

Known results and mechanisms carry the tag `N0`. The tag `N1_prov` denotes the present exact benchmark, explicit sign comparison and numerical experiment. The degree bounds and corrected coefficient were supplied as mathematical reference. All coordinate fixtures are exact rationalized benchmark geometries embedded in this self-contained bundle for deterministic exact-rational verification. We claim no discovery priority for them. This is a clean-room derivation using synthetic geometry, without training, structural measurements or biological predictions.

## A. An averaged conditional velocity (`N0`)

Let d be the sorted list of squared edge lengths and let W be the sum over edges of the fourth power of the first component of a uniformly rotated edge, averaged using normalized Haar measure on SO(3). A unit direction has uniform first component on [-1,1] by the spherical area element. Its fourth moment is 1/5, so W = sum(d_i^2)/5. Along the conditional scalar interpolation s(t) = t W from zero, the matching velocity is ds/dt = W. The implementation feeds only d to this velocity. This is an exact rotation average with angular momentum zero and coordinate degree four.

Every orthogonal transformation preserves d. Any scalar function of these data, including any further average, agrees on a mirror pair. More generally a rank l homogeneous harmonic acquires the sign (-1)^l under inversion. Products of even total degree retain their sign. A deterministic binary prediction assigns the same class to both members with identical features. One of two is correct on each balanced pair. This argument needs no assumption about the distribution of conformations. Proper rotation averaging alone preserves an invariant odd scalar, whereas averaging it over both components of O(3) cancels it. No conclusion follows here for a general equivariant vector velocity with access to coordinates.

## B. Exact channels (`N1_prov` for the combined test)

For each z in a cloud define A_j(z) = sum_x x (x dot z)^j. Write [a,b,c] for the oriented volume a dot (b cross c). Our scalar channels are

* S7 = sum_z |z|^2 [A_0(z), A_1(z), z] at the given origin.
* S9 = sum_z [A_1(z), A_2(z), z] after subtracting the arithmetic centroid.
* S13 = -sum_z [A_2(z), A_3(z), z] / 1152 after the same centering.

Repeated point indices are allowed. Relabeling permutes summands. The vectors transform by the same orthogonal matrix as z, so every term acquires its determinant. Counting coordinate factors gives the indicated degrees. Translation leaves the centered versions unchanged. S9 is a raw moment contraction and need not equal a pure harmonic contraction on a general cloud. A nonzero centered value excludes an improper symmetry. These tests are sufficient witnesses and can vanish on chiral inputs.

For marked points put B_k = sum_i w_i^k (x_i - mean(X)) and use [B_1,B_2,B_3]. Weights {a_weights(e)} in order N, C_alpha, C, C_beta are synthetic labels. They move with their points. Their degree three witness lies outside the unlabeled theorem. The weighted slot is stored as zero when labels are absent. S9 is used for all other chiral four-point and backbone cases, S13 for the twelve-point orbits. All unmarked channels are evaluated on all samples. Control status selects no vanishing formula. Each computed odd value is required to vanish on the controls.

### Why the first odd degrees are seven and nine

An orbit sum of monomials in n points is a sum over distinct indices up to a multiplicity. Expand the product of the corresponding one-point power sums and subtract terms with repeated indices. Induction on the number of distinct indices therefore generates the permutation invariant subalgebra from the power sums. The degree k generator space is Sym^k of the vector representation. On centered inputs all linear generators vanish. Centering is an equivariant linear substitution and represents any translation invariant polynomial without raising degree.

Lift a homogeneous invariant to the free graded algebra on these generators and average the lift over SO(3). Averaging commutes with evaluation, so relations for finite n can only reduce the possible dimensions. For rotations around one axis the vector weights are +1, -1, 0. Thus for every a,b,c >= 0 with k = a+b+c >= r include one factor 1/(1-t^k z^(a-b)), with r = 1 or 2. In any integer spin l, weights -l through l occur once each. Extracting weight zero minus weight one isolates the scalar multiplicity. This gives the following upper bounds for degrees 0 through 9.

| Free generators | Multiplicities |
|---|---|
| All | {e['dimensions'][0]} |
| Linear omitted | {e['dimensions'][1]} |

The zero entries rule out odd degrees 1, 3, 5 and additionally 7 after centering, for every n. At n = 4 the origin example gives S7 = {e['clouds']['origin']['original']['seven']}, and the centered disphenoid gives S9 = {e['clouds']['centroid']['original']['nine']}. Both scale with the claimed power under doubling. A fixed origin can supply extra information. For example, a triangle lies in an affine plane and is achiral even if that plane misses the origin. Our triangle has centroid zero, so reflection in its plane fixes it and all three channels vanish.

### Rational spin matrices and the identity

For q = (w,v), let R(q)x = (w^2-v dot v)x + 2v(v dot x) + 2w(v cross x). This is quaternion conjugation by q with the conjugate on the right. Multiplication composes the maps. At unit norm the maps are proper rotations and q and -q agree. For each l from 1 to 4 use the real harmonic basis determined by monomial data x^(l-j-k)y^j z^k with k = 0 then 1 and j increasing. Extend data at each z power k to k+2 by applying minus the transverse Laplacian divided by (k+1)(k+2). This terminates by degree, gives zero Laplacian and accounts for 2l+1 independent components.

Let H be the column of these basis functions. Substitution gives H(Rx) = D^l(q) H(x) by harmonicity and uniqueness of the data. This evaluation convention realizes the Wigner representation in a rational, generally nonorthonormal basis. Every coefficient is homogeneous of degree 2l in q by substitution. There are no square roots. Composition follows by evaluation on x. At identity the matrix is exactly the identity and all derivatives are polynomial. The independent check uses the closed expansion of the transverse Laplacian. It evaluates each identity on the triangle of integer nodes (i,j,1) with i+j <= l. This determines all coefficients since the falling factorial basis in x,y is triangular there and the polynomial is homogeneous.

Put u = (3-tr R)/4 = sin^2(theta/2). For theta below pi, k = vee(R-R^T)/(1+tr R) equals v/w, since numerator and denominator are 4wv and 4w^2. Here vee takes entries 32, 13, 21 using one-based indices. The denominator is at least 1 on 0 <= u <= 3/4. For log R the multiplier of (R-R^T)/2 is f = theta/sin(theta). Differentiation gives 2u(1-u)f' + (1-2u)f = 1. Starting at 1 the coefficients obey a_j/a_(j-1) = 2j/(2j+1). Match qf-p through degree 2m for equal numerator and denominator degree m. Coefficients below are in ascending order.

| m | p | q | minimum q | first residual coefficient |
|---|---|---|---|---|
{pade_table(e)}

The affine derivatives of both denominators are negative at both endpoints. The minima occur at 3/4. These are rational approximations to f. The Cayley coordinates and polynomial representation are exact. The logarithm extends smoothly at identity with derivative (A-A^T)/2. The angle itself has a cusp along signed rotation paths and d theta/d tr = -1/(2 sin theta) diverges. The axis has no unique limit there. The removable failure belongs to the composite formula. This local chart does not cover half turns.

## C. What changes in the twelve-point orbit

The `N0` construction is the orbit and the coupling of ranks 3, 4 and 6 in [Harris, Kamien and Lubensky, equations 14 to 16, version 2](https://arxiv.org/pdf/cond-mat/9901174#page=6). Take all cyclic shifts of (a,b,c) and all sign patterns with positive product. Write U = a^4+b^4+c^4, P = a^2 b^2+b^2 c^2+c^2 a^2 and V = (a^2-b^2)(b^2-c^2)(c^2-a^2).

For t = (x,y,z) put F_j(t) = sum_p (p dot t)^j on the orbit. Averaging signs and cycling gives F_3 = 72abc xyz and F_4 = 4(U-3P)(x^4+y^4+z^4) + 12P |t|^4. This derivation is independent of fitting the two examples. Also F_2 is radial, explaining the failure of S9. Since A_j = grad F_(j+1)/(j+1), the radial gradient drops out of the bracket. The remaining determinant is 96abc(U-3P) times

    [(yz,zx,xy), (x^3,y^3,z^3), (x,y,z)] = -(x^2-y^2)(y^2-z^2)(z^2-x^2).

This polynomial is harmonic. Its Laplacian would be alternating in the squared variables of degree two in those variables, which is impossible because every such alternant is divisible by their degree three Vandermonde. Thus only the trace-free rank six part contributes to its sum over the orbit. F_3 is harmonic and the trace correction for F_4 is radial. For general harmonic inputs of ranks three and four, project the degree six bracket onto its harmonic part. The projection commutes with rotations and leaves the displayed orbit polynomial unchanged. The resulting bilinear map is nonzero on the orbit at (1,2,3). It is unique up to scale since spin six occurs once in the tensor product of spins three and four. Pairing with the rank six moment thus gives equation 15 up to a constant. Summing twelve identical terms yields **S13 = abc V (U - 3P)** in our normalization. As another check, the Laplacians of U and P in the parameters are 12 and 4 times a^2+b^2+c^2, respectively.

The exact quartic pseudoscalar invariant **S13 = abc V (U - 3P)** is verified algebraically across all 7 orbits in this bundle. Harris, Kamien and Lubensky derive the same orbit coupling of ranks 3, 4 and 6; the present work confirms the U - 3P coefficient directly by exact rational computation on every orbit. For comparison, the alternative form U - 4P gives -98 at (1,2,3) and -63 at (1,2,4), against the measured -49 and +21. The `N1_prov` comparison gives -49 versus -98 at (1,2,3) and **+21 versus -63 at (1,2,4)**. The two required rescalings are 1/2 and -1/3. The cross determinant is {e['determinant']}. Both quartics are even. It is the common abc V prefactor that makes the complete observable odd. The opposite signs refer to a fixed common prefactor and sign convention. They are not an absolute chemical assignment.

## Limits of the evidence

The exact identities explain the parity and degree obstructions. The measurements in STUDY_REPORT.md cover only the listed synthetic shapes and five floating-point angles. The largest tested matrix error was {f['max_D_error']:.6g}. Neither numerical robustness for arbitrary inputs nor biological classification accuracy follows from this finite experiment.
"""


def a_weights(e):
    return ', '.join(map(str,e['weights']))


def pade_table(e):
    return '\n'.join(f"| {i} | {', '.join(v['p'])} | {', '.join(v['q'])} | {v['minimum']} | {v['residual']} |"
                     for i,v in enumerate(e['pade'],1))


def report(e, f):
    a = e['summary']
    rows = []
    for key,s in e['clouds'].items():
        k = s['channel']
        val = Q(s['original'].get(k,'0/1'))
        text = str(val) if val.denominator < 1000000 else ('positive' if val > 0 else 'negative')
        rows.append(f"| {key} | {len(s['points'])} | {k} | {text} |")
    clusters = []
    for rec in e['factors'].values():
        xyz = ', '.join(str(Q(v)) for v in rec['abc'])
        clusters.append(f"| {xyz} | {Q(rec['measured'])} | {Q(rec['printed'])} | {'yes' if rec['opposite'] else 'no'} |")
    angles = []
    for item in f['rows']:
        angles.append(f"| {item['theta']:.2g} | {item['angle_abs_error']:.5g} | {item['naive_ratio']} | "
                      f"{item['naive_dtheta_dtrace']} | {max(item['D_errors']):.5g} | {item['log_error']:.5g} |")
    return f"""# Study report on parity, averaging and identity stability

## Results against the specified gates

| Gate | Observation | Verdict |
|---|---|---|
| A, even inputs | {a['A_ties']}/{a['pairs']} chiral pairs tied. Maximum velocity gap {a['mirror_leak']} exactly and {f['mirror_gap']} in binary64. Balanced accuracy 50.0%. | Pass |
| B, odd inputs | {a['B_separated']}/{a['pairs']} mirror pairs separated (100.0%). All {a['controls']} controls gave zero. Matrix and scalar residuals {a['rotation_error']}. Stable identity had no exceptional values. | Pass |
| C, rescaling | Two anchor factors have determinant {e['determinant']}. No common rational multiplier exists. | Pass |

The `N0` parity obstruction applies to the chosen even data. The `N1_prov` comparison measures exact distinguishability within mirror pairs. A reference member can be recognized by matching its signed value, with no fitted threshold. A common sign does not identify an L amino acid or a right-handed helix across shapes. In particular the three right-handed fragments do not all score with the same sign.

## Geometry and signed observations

The four-site example models N, C_alpha, C and C_beta in that order. Its two orientations stand for a synthetic L/D pair without stereochemical calibration. The irregular example discards labels. The origin and centroid cases witness the two degree thresholds. The helical examples approximate an alpha backbone with radius 2, rise 3/2 and positive turn having cosine -11/61 and sine 60/61, starting at (2,0,0). Inversion supplies the opposite hand. The ribbons, planar neighborhood and triangle have a reflecting plane. The reflection control interchanges a pair across z = 0 and fixes two other points. All controls have zero odd scores. The table gives original signs for long fractions, exact values otherwise. Zero designates controls checked on every unmarked channel.

| Sample | Sites | Channel | Original |
|---|---|---|---|
{chr(10).join(rows)}

Every mirror is obtained by negating every recorded coordinate. The certificate gives the two complete score vectors. The paired examples count as benchmark cases, including a rescaled cluster. They are not independent draws from a population.

## Quartic comparison

The `N0` orbit mechanism and `N1_prov` opposite-sign test use the normalization derived in MANUSCRIPT.md. **At (1,2,4), +21 and -63 have opposite signs.** Multiplying by the common factor 4320 gives +90720 and -272160. There are {a['opposite']} opposite signs among {len(clusters)} comparisons.

| Parameters | Measured U - 3P | Alternative U - 4P | Opposite |
|---|---|---|---|
{chr(10).join(clusters)}

## Rotation and numerical checks

Seven quaternions include identity and six rotations about oblique axes. Their component denominators are 1, 5, 7, 9, 25, 49, 81. The reduced common rotation matrix denominators are {', '.join(str(t['denominator']) for t in e['rotations'])}. Both sides of all twenty cases give {a['trials']} comparisons of the complete scalar records. The first point of each original case supplies {a['components']} harmonic components across spins 1 through 4 and the seven rotations. Independent interpolation also checks the full matrices.

The `N1_prov` binary64 probe takes axis (1,2,2)/3 and s = theta/4. It uses t = s + s^3/3 + 2s^5/15 for the small-angle tangent and lifts to ((1-t^2),2t axis)/(1+t^2). The reference uses exact decimal angles in a rational Rodrigues expansion through sine degree 11 and cosine degree 12. Each omitted trigonometric remainder is below 1e-60 here by the alternating series bound. Errors are maximum absolute entry errors against this reference, including input conversion. Log errors compare the order two Pade rotation vector to the exact angle times axis. These local tests provide no uniform approximation claim on the full chart.

| Radians | Absolute angle error | Naive ratio | Naive angle slope vs trace | Max D error | Log error |
|---|---|---|---|---|---|
{chr(10).join(angles)}

The naive trace path rounded three nonzero angles to zero. Python scalar division by zero raises an exception, so the probe explicitly records the corresponding IEEE outcomes for the raw formulas. It counted {f['naive_nan']} NaN ratios and {f['naive_inf']} infinite slopes, including identity. These are analytic slope evaluations, without automatic differentiation. The rational path gave 0 NaN and 0 Inf. Its largest matrix error was {f['max_D_error']:.8g}, below 1e-14. Its largest logarithm error was {f['max_log_error']:.8g}.

## Reproduction

Run `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 PYCACHE=0 python3 -I -B run_r4.py --check --jobs 2`. For a clean build use `--write` with the four source files. The verifier binds both complete documents to computed templates. The other replay uses separately specified fixtures, ordered triple differences, harmonic interpolation and a logarithmic derivative count. The receipt lists mutation counts and mode agreement. Source pins and deterministic receipts protect against accidental drift under a trusted runner. They cannot authenticate a replacement of the runner and all external checksums together.
"""


def canonical(obj):
    return json.dumps(obj, sort_keys=True, indent=2, allow_nan=False)+'\n'


def artifacts():
    e = exact()
    f = binary64(e)
    return {CERT:canonical(dict(exact=e, float64=f)),
            'MANUSCRIPT.md':manuscript(e,f),'STUDY_REPORT.md':report(e,f)}


def validate(expected, actual):
    for name,content in expected.items():
        if name == CERT:
            try:
                incoming = json.loads(actual[name])
            except (ValueError,UnicodeError):
                require(False,'syntax')
            require(type(incoming) is dict and incoming.keys() == {'exact','float64'},'schema')
            for section in ('exact','float64'):
                require(json.dumps(incoming[section],sort_keys=True) ==
                        json.dumps(json.loads(content)[section],sort_keys=True),section)
        require(actual[name] == content.encode(),name)


if __name__ == '__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('--render',action='store_true')
    cli.add_argument('--check',action='store_true')
    options = cli.parse_args()
    bundle = artifacts()
    if options.render:
        print(canonical(bundle),end='')
    else:
        validate(bundle,{k:(BASE/k).read_bytes() for k in bundle})
        print('primary exact, binary64 and both documents verified')
