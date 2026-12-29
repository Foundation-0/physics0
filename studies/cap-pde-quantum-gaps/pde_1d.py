"""Rational odd KS, even SH, and absorbing-ellipsoid certificates."""
from fractions import Fraction as Q
import json
from hashlib import sha256
from pathlib import Path

S = 10**56


def nearest(a, b=S):
    """Nearest integer, ties rounded up. Requires a nonzero denominator."""
    return (2 * a + b) // (2 * b)


def solve(rows, size):
    """Rounded fixed-point Gauss-Jordan. Only the checked defect is trusted."""
    for i in range(size):
        p = max(range(i, size), key=lambda j: abs(rows[j][i]))
        rows[p], rows[i] = rows[i], rows[p]
        d = rows[i][i]
        if not d:
            raise ValueError("zero pivot")
        v = [nearest(x * S, d) for x in rows[i][i+1:]]
        for j, row in enumerate(rows):
            if j == i:
                rows[i] = [0] * i + [S] + v
            elif row[i]:
                factor = row[i]
                row[i+1:] = [x - nearest(factor * y) for x, y in zip(row[i+1:], v)]
                row[i] = 0
    return [row[size:] for row in rows]


def conv(a, b):
    out = {}
    for i, x in a.items():
        if x:
            for j, y in b.items():
                if y:
                    out[i+j] = out.get(i+j, 0) + x*y
    return out


def integral(x):
    if int(x) != x:
        raise ValueError("inexact scaling")
    return int(x)


def terms(ks, param, quadratic, center, wave=Q(1)):
    """Integer-scaled G at center, P' convolution kernel and diagonal D."""
    offset = int(ks)
    a = {i: x for i, x in enumerate(center, offset)}
    a.update({-i: -x if ks else x for i, x in enumerate(center, offset)})
    aa = conv(a, a)
    if ks:
        nonlinear = aa
        kernel = {i: 2*x for i, x in a.items()}
        return nonlinear, kernel, lambda k: 2 * (param*k**3-k), S
    h = integral(S * quadratic)
    nonlinear = {i: -x for i, x in conv(a, aa).items()}
    kernel = {i: 2*h*x for i, x in a.items()}
    for i, x in aa.items():
        nonlinear[i] = nonlinear.get(i, 0) + h*x
        kernel[i] = kernel.get(i, 0) - 3*x
    return nonlinear, kernel, lambda k: param-(1-(wave*k)**2)**2, S*S


def jac(ks, kernel, diag, scale, k, j):
    s = kernel.get(k-j, 0)
    if j:
        s += (-1 if ks else 1) * kernel.get(k+j, 0)
    if k == j:
        s += integral(diag(k) * scale)
    return s


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def up(x):
    """Round a nonnegative rational upwards to three significant digits."""
    if not x:
        return Q(0)
    require(x > 0, "negative bound")
    unit = Q(1)
    while x > 999 * unit:
        unit *= 10
    while x <= 99 * unit:
        unit /= 10
    return (-(-x // unit)) * unit


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


WEIGHT = Q(33, 32)


def check_radii(y, z0, z1, z2, r):
    require(min(y,z0,z1,z2) >= 0 and r > 0, "sign condition")
    poly = y + (z0+z1-1)*r + z2*r*r
    contraction = z0+z1+2*z2*r
    require(poly < 0, "self-map inequality")
    require(contraction < 1, "contraction inequality")
    return poly, contraction


def enclose(ks, param, b, center, wave=Q(1)):
    first = int(ks)
    n = len(center) - 1 + first
    modes = range(first, n+1)
    last = (2 if ks else 3) * n
    require(wave > 0 and (not ks or wave == 1), "invalid wave number")
    p, h, d, s = terms(ks, param, b, center, wave=wave)
    # At k>n the diagonal has fixed sign and increasing modulus.
    require(n >= 2 and ((ks and param * n*n > 1) or
                        (not ks and wave*n >= 1 and ((wave*n)**2-1)**2 > param)), "tail monotonicity")
    tail = 1 / abs(d(n+1))
    require(isinstance(tail, Q), "inexact tail")
    # Unnormalised weights permit all column sums to run over integers.
    W = [(2 if k else 1) * 33**k * 32**(last-k) for k in range(last+1)]
    den = 32**last
    a_norm = Q(sum(W[k]*abs(x) for k, x in zip(modes, center)), den*S)
    require(a_norm > 0, "empty center")
    cols = [[jac(ks,h,d,s,k,j) for k in modes] for j in range(first,last+1)]
    lhs = [[nearest(x*S,s) for x in row] for row in zip(*cols[:len(center)])]
    B = solve([row + [S*int(i==j) for j in modes] for i,row in zip(modes,lhs)],len(center))
    # B/S preconditions the finite block. cols/s are exact, unrounded.
    finite_norm = max(Q(sum(W[k]*abs(v) for k,v in zip(modes,col)), W[j]*S)
                      for j,col in zip(modes,zip(*B)))
    a_inv = max(finite_norm, tail)
    z0 = Q(0)
    spill = Q(0)
    for j,col in enumerate(cols,first):
        num = sum(W[k] * abs(dot(row,col) - (S*s if k==j else 0))
                  for k,row in zip(modes,B))
        err = Q(num,W[j]*S*s)
        if j <= n:
            z0 = max(z0,err)
        else:
            spill = max(spill,err)
    hnorm = Q(sum(W[k]*abs(h.get(k,0)) for k in range(last+1)),den*s)
    z1 = spill + tail*hnorm
    residual = [p.get(k,0) + integral(s*d(k))*x for k,x in zip(modes,center)]
    y = Q(sum(W[k]*abs(dot(row,residual)) for k,row in zip(modes,B)),den*S*S*s)
    y += tail*Q(sum(W[k]*abs(p.get(k,0)) for k in range(n+1,last+1)),den*S*s)
    y, z0, z1 = map(up, (y,z0,z1))
    require(0 < y and z0 + z1 < 1, "linear defect too large")
    r = up(Q(1001,1000)*y/(1-z0-z1))
    z2 = up(a_inv * (1 if ks else abs(b)+3*a_norm+3*r))
    poly, contraction = check_radii(y, z0, z1, z2, r)
    separated = [k for k,x in zip(modes,center) if k and W[k]*abs(x) > den*S*r]
    require(len(separated) >= 2, "two harmonics required")
    return {
        "model": "KS" if ks else "SH",
        **({"wave":str(wave)} if wave != 1 else {}),
        "parameters": {"viscosity": str(param)} if ks else {"mu": str(param), "nu2": str(b)},
        "weight": str(WEIGHT), "cutoff": n,
        "center_numerators": center, "center_denominator": S,
        "tail_inverse": str(tail), "spill_upper": str(up(spill)),
        "inverse_upper": str(up(a_inv)), "kernel_upper": str(up(hnorm)),
        "Y0": str(y), "Z0": str(z0), "Z1": str(z1), "Z2": str(z2),
        "r": str(r), "p": str(poly), "kappa": str(contraction),
        "separated_harmonics": separated,
        **(ks_comparison(B,center,r,z0,z1,tail) if ks and param==Q(3,4) else {})
    }


# The seed specifies a canonical center for change detection. Existence follows
# from enclose(), independently of all convergence heuristics used here.
SEEDS = {
    "ks_3of4":   (True, Q(4,3), None, (2,), 30),
    "ks_04":      (True, 4, None, (1,), 40),
    "ks_08a":     (True, 8, None, (1,1), 48),
    "ks_08b":     (True, 8, None, (0,4), 48),
    "ks_16a":     (True, 16, None, (1,), 60),
    "ks_16b":     (True, 16, None, (0,0,4), 60),
    "ks_32a":     (True, 32, None, (2,), 80),
    "ks_32b":     (True, 32, None, (4,), 80),
    "ks_64a":     (True, 64, None, (2,), 104),
    "ks_64b":     (True, 64, None, (3,3), 104),
    "ks_80":      (True, 80, None, (2,), 120),
    "ks_100":     (True, 100, None, (2,-4), 120),
    "sh_cubic":   (False, 4, Q(0), (0,Q(1,4)), 32),
    "sh_mixed":   (False, 4, Q(1,2), (0,Q(1,4)), 32),
}


def regenerate(name):
    ks, denom, b, seed, n = SEEDS[name]
    p = Q(1,denom)
    c = [int(x*S) for x in seed]
    for size in (16, (n+16)//2, n+1-int(ks)):
        c += [0]*(size-len(c))
        modes = range(int(ks), size+int(ks))
        for _ in range(20):
            f,h,d,s = terms(ks,p,b,c)
            rows = [[nearest(jac(ks,h,d,s,k,j)*S,s) for j in modes]
                    + [-nearest(f.get(k,0)+integral(s*d(k))*x,s)] for k,x in zip(modes,c)]
            dx = solve(rows,size)
            c = [x+y for x,(y,) in zip(c,dx)]
            if max(abs(y) for (y,) in dx) < 10**10:
                break
        else:
            raise ValueError("center generation did not converge")
    return enclose(ks,p,b,c)


# Sparse polynomials indexed by sorted tuples of indeterminate numbers.
def add(*ps):
    out = {}
    for p in ps:
        for monomial,x in p.items():
            out[monomial] = out.get(monomial,0)+x
    return {m:x for m,x in out.items() if x}


def mul(*args):
    out = {(): Q(1)}
    for p in args:
        out = add(*({tuple(sorted(m+n)): x*y} for m,x in out.items()
                    for n,y in (p.items() if isinstance(p,dict) else [((), Q(p))])))
    return out


def along(poly, field):
    return add(*(mul(a, {m[:j]+m[j+1:]:1}, field[i])
                 for m,a in poly.items() for j,i in enumerate(m)))


def factor(gram):
    """Unpivoted exact LDLᵀ with strict pivots, followed by reconstruction."""
    n = len(gram)
    L = [[Q(i==j) for j in range(n)] for i in range(n)]
    D = []
    for i in range(n):
        pivot = gram[i][i] - sum(L[i][k]**2 * D[k] for k in range(i))
        require(pivot > 0, "nonpositive SOS pivot")
        D.append(pivot)
        for j in range(i+1,n):
            L[j][i] = (gram[j][i] - sum(L[i][k]*D[k]*L[j][k] for k in range(i)))/pivot
    for i in range(n):
        for j in range(n):
            require(gram[i][j] == sum(L[i][k]*D[k]*L[j][k] for k in range(n)),
                    "LDL reconstruction")
    return {
        "Q": [list(map(str,row)) for row in gram],
        "L": [list(map(str,row)) for row in L],
        "D": list(map(str,D)),
    }


def sos(p, variables, adapted=None):
    """Check the polynomial identity in the indicated basis as well as PSD."""
    n = len(variables)
    if adapted is None:
        forms = variables + [{(): Q(1)}]
        def entry(i,j):
            m = tuple(sorted(k for k in (i,j) if k<n))
            return p.get(m,Q(0)) / (1 if i==j else 2)
        gram = [[entry(i,j) for j in range(n+1)] for i in range(n+1)]
    else:
        forms,diag = adapted
        gram = [[a if i==j else Q(0) for j in range(len(forms))] for i,a in enumerate(diag)]
    identity = add(*(mul(gram[i][j],x,y) for i,x in enumerate(forms)
                     for j,y in enumerate(forms)))
    require(identity == p, "SOS polynomial mismatch")
    encoded = [{("x"+str(m[0]) if m else "1"): str(a) for m,a in f.items()} for f in forms]
    return {"basis": encoded, **factor(gram)}


def lorenz63():
    sig, rho, beta = Q(10), Q(28), Q(8,3)
    v = [{(i,): Q(1)} for i in range(3)]
    x,y,z = v
    field = [
        add(mul(sig,y), mul(-sig,x)),
        add(mul(rho,x),mul(-1,y),mul(-1,x,z)),
        add(mul(x,y),mul(-beta,z))
    ]
    norm = add(*(mul(t,t) for t in v))
    dissip = add(mul(sig,x,x),mul(y,y),mul(beta,z,z))

    def shifted(a,c):
        u = add(z,{():-c})
        return add(mul(a,x,x),mul(y,y),mul(u,u))

    a,c = Q(9,20), Q(3093,100)
    V = shifted(a,c)
    lam,B,eta,R2 = Q(17,10), Q(1102), Q(223,100), Q(4193)
    neg = mul(-1,along(V,field))
    decay = sos(add(neg,mul(-lam,V),{():lam*B}),v)
    contain = sos(add(mul(eta,V),mul(-1,norm),{():R2-eta*B}),v)
    radial = sos(add(neg,mul(-1,norm),{():R2}),v)
    U = shifted(Q(1,10),Q(29))
    eps,E = Q(1), Q(13456,15)
    mean = sos(add(mul(Q(-1,2),along(U,field)),mul(-eps,norm),{():eps*E}),v,
               ([add(z,{():Q(-116,5)})],[Q(5,3)]))
    # A sharp dissipation bound. The nonconstant basis vanishes at both
    # nonzero equilibria. An augmented monomial Gram cannot be strict here.
    b = Q(65,54)
    W = mul(b,shifted(Q(77,135)/b, Q(38)/b))
    gap = add(mul(-1,along(W,field)),mul(-1,dissip),{():Q(2736)})
    forms = [add(x,mul(-1,y)), add(z,{():Q(-27)})]
    sharp = sos(gap,v,(forms,[2*b-1,beta*(2*b-1)]))
    return {
        "model":"Lorenz-63", "sigma":str(sig), "rho":str(rho), "beta":str(beta),
        "V_a":str(a), "V_shift":str(c), "V_decay":str(lam), "V_level":str(B),
        "eta":str(eta), "R2":str(R2), "radial_epsilon":"1",
        "U_a":"1/10", "U_shift":"29", "U_multiplier":"1/2", "mean_epsilon":str(eps),
        "mean_norm2":str(E), "W_x":"77/135", "W_y":str(b), "W_shift":str(Q(38)/b),
        "mean_dissipation":"2736",
        "SOS":{"decay":decay, "containment":contain, "radial":radial,
               "mean_norm2":mean, "mean_dissipation":sharp}
    }


def lorenz96():
    v = [{(i,): Q(1)} for i in range(8)]
    F = Q(8)
    field = [add(mul(v[(i+1)%8],v[i-1]),mul(-1,v[i-2],v[i-1]),
                 mul(-1,v[i]),{():F}) for i in range(8)]
    V = add(*(mul(x,x) for x in v))
    threshold = 8*F*F
    R2 = threshold + Q(1,10**12)
    common = add(mul(-1,along(V,field)),mul(-1,V))
    strict = sos(add(common,{():R2}),v)
    forms = [add(x,{():-F}) for x in v]
    sharp = sos(add(common,{():threshold}),v,(forms,[Q(1)]*8))
    return {
        "model":"Lorenz-96", "dimension":8, "forcing":str(F), "radial_epsilon":"1",
        "R2":str(R2), "attractor_R2":str(threshold), "mean_norm2":str(threshold),
        "mean_dissipation":str(threshold), "SOS":{"radial":strict, "sharp":sharp}
    }


DIRECTORY = Path(__file__).resolve().parent / "certificates" / "pde"


# Pin just the centers, including the last ulp. All claims, Jacobians and
# radii are re-derived from the supplied coefficients even for pinned cases.
CENTERS = {
    "ks_3of4": "8ca211cf9478b83b0352f9599c612207ce51c221f41749af78fc2886be6fc10d",
    "ks_04": "48c292c24a228a173fee806daa20e194d340a3dc36e195bda70fc68ca8ace36e",
    "ks_08a": "7f29aa2181b99746a7a13e06af887fdfeec31a3909d8dde0c078b25df37d7613",
    "ks_08b": "15b1d347b81db0ee7d32f63f034981cb54e1b5ac5db582e3881a1dfca7ff71b7",
    "ks_16a": "6e5d32076af88db5d9ca2e87d59f99cc13b46f9b80aa820a3954a03788ab75be",
    "ks_16b": "13c07542dafdf2d33211ab46ed34fdbe1d76780b15075d3cdbd4067ace5b6b16",
    "ks_32a": "1b6fb31a8618a688664008266641766d48442959a7993d9683ecf515623bb72d",
    "ks_32b": "2f12345809c19eaf830bd1151d83838027ee0b1e4ba5e31edaacdf8d7c5b5a81",
    "ks_64a": "90a7727393b08764404bda0b092ec107d289867f2ef95674828b61a7db2aa7aa",
    "ks_64b": "394a4b9e611f5bb3c584beaa8b6162e1c93d2ee754d2cba25b4afb6442f799c9",
    "ks_80": "b39905de12df9973a6d38e42a610bff728b98b3a29d5ff81e0a13bb9ae54a380",
    "ks_100": "95ac99d144ce33efc0522f639cc7b9a4b808c3364f4e72c409e8839e2288670e",
    "sh_cubic": "92d615e214e398262cf58efdf2c9567e4c0b7a4a4307cb7a6c015cb82ec4cf2d",
    "sh_mixed": "15dfdcfda2790a5c898e33c1a22e2930b32f10d429dc4b68f6b42b1f3076d680"
}


def replay(name):
    ks,denom,b,_,n = SEEDS[name]
    obj = decode((DIRECTORY / (name+".json")).read_text(encoding="utf-8"))
    c = obj["center_numerators"]
    require(type(c) is list and len(c)==n+1-int(ks) and
            all(type(x) is int for x in c), "center shape")
    digest = sha256(json.dumps(c).encode("ascii")).hexdigest()
    require(digest==CENTERS[name], "center changed")
    return enclose(ks,Q(1,denom),b,c)


def cases(source=regenerate):
    seen = {}
    for name,(ks,d,b,_,_) in SEEDS.items():
        cert = source(name)
        if (ks,d,b) in seen:
            # The amplitude of one harmonic separates the two full balls,
            # even after allowing translations of either solution.
            other = seen[(ks,d,b)]
            x,y = cert["center_numerators"],other["center_numerators"]
            gap = max(WEIGHT**i*abs(abs(a)-abs(b0))/S for i,(a,b0) in enumerate(zip(x,y),int(ks)))
            require(gap > Q(cert["r"])+Q(other["r"]), "branches not separated")
        seen[(ks,d,b)] = cert
        yield name,cert
    yield "lorenz63",lorenz63()
    yield "lorenz96",lorenz96()


def reject_number(token):
    raise ValueError("non-integer JSON number "+token)


def unique(pairs):
    obj = dict(pairs)
    require(len(obj)==len(pairs), "duplicate JSON key")
    return obj


def decode(data):
    return json.loads(data, object_pairs_hook=unique, parse_float=reject_number,
                      parse_constant=reject_number)


def match(obj, expected):
    # Type-sensitive canonical JSON comparison to the independently replayed
    # proof object rejects e.g. true for 1, unknown keys, alternate rationals.
    require(json.dumps(obj,sort_keys=True) == json.dumps(expected,sort_keys=True),
            "certificate differs from exact replay")


def must_fail(fn,*args):
    try:
        fn(*args)
    except ValueError:
        return 1
    raise RuntimeError("negative test accepted")


def perturb(node):
    """Mutate every leaf including all rational LDL entries and radii."""
    for key in (node.keys() if isinstance(node,dict) else range(len(node))):
        old = node[key]
        if isinstance(old,(dict,list)):
            yield from perturb(old)
        else:
            if isinstance(old,int):
                node[key] = old+1
            else:
                try:
                    node[key] = str(Q(old)+1)
                except ValueError:
                    node[key] = "changed"
            yield None
            node[key] = old


def verify(mutations=False):
    rows = []
    rejected = 0
    for name,expected in cases(replay):
        data = decode((DIRECTORY / (name+".json")).read_text(encoding="utf-8"))
        match(data,expected)
        fields = (("Y0","Z0","Z1","Z2","r","p","kappa","tail_inverse")
                  if name in SEEDS else ("R2","attractor_R2","mean_norm2","mean_dissipation"))
        if name=="ks_3of4":
            fields += ("old_center_C0","old_center_L2","old_center_dx_L2","new_center_C0","L2_contraction")
        for key in fields:
            if key in expected:
                rows.append(dict(kind=expected["model"],case=name,quantity=key,value=expected[key]))
        if mutations:
            for _ in perturb(data):
                rejected += must_fail(match,data,expected)
            match(data,expected)
            rejected += must_fail(match,{**data,"extra":1},expected)
            del data["model"]
            rejected += must_fail(match,data,expected)
    if mutations:
        for malformed in ('{"x":0,"x":1}', '1.0', 'NaN', 'Infinity'):
            rejected += must_fail(decode,malformed)
        rejected += must_fail(match,{"n":True},{"n":1})
        rejected += must_fail(check_radii,Q(0),Q(0),Q(0),Q(3,4),Q(1))
        rejected += must_fail(check_radii,Q(1),Q(0),Q(0),Q(0),Q(1))
        rejected += must_fail(check_radii,Q(-1),Q(0),Q(0),Q(0),Q(1))
        rejected += must_fail(factor,[[Q(1),Q(1)],[Q(1),Q(1)]])
        rejected += must_fail(factor,[[Q(-1)]])
        rejected += must_fail(sos,{(0,0,0):Q(1)},[{(0,):Q(1)}])
        print(f"KS/SH/Lorenz negative tests rejected {rejected} mutations")
    return rows


def ks_comparison(B,center,r,z0,z1,tail):
    """Include the full new enclosure inside all three published balls.

    Zgliczyński (2002), Theorem 4.1, uses v = -u/2 and natural L2 on a
    period. Use sqrt(2*pi) < 3 and k <= 32*(33/32)^k. Also prove uniqueness
    among odd equilibria in the entire published C0 ball using Parseval.
    """
    require(len(center)==30 and WEIGHT==Q(33,32), "comparison scales")
    ref = [Q("0.711691"),Q("-0.123059"),Q("0.01011")] + [Q(0)]*27
    diff = [abs(Q(x,S)-2*y) for x,y in zip(center,ref,strict=True)]
    c0 = up(sum(diff)+r/2)
    c1 = up(sum(j*t for j,t in enumerate(diff,1))+16*r)
    pub = Q("0.084")
    require(c0 < pub and 3*c0 < Q("0.104") and 3*c1 < Q("0.132"), "published ball")
    require(r/2 < Q("9.57396e-16") and 3*r/2 < Q("1.26281e-15"), "30-term bound")
    # The finite-output defect uses at most 60 columns. Each column's
    # Euclidean norm is bounded by its unweighted absolute column sum.
    finite = 8*WEIGHT**60*(z0+z1)
    frob2 = Q(sum(x*x for row in B for x in row),S*S)
    require(frob2 < 4 and tail < 2, "L2 preconditioner")
    # Both deviations from our center in u are bounded by 2*(pub+c0).
    contraction = up(finite + z1 + 2*4*(pub+c0))
    require(contraction < 1, "uniqueness in the published C0 ball")
    return {"old_center_C0":str(c0), "old_center_L2":str(3*c0),
            "old_center_dx_L2":str(3*c1), "new_center_C0":str(r/2),
            "B_frobenius_squared_upper":str(up(frob2)),
            "L2_contraction":str(contraction)}
