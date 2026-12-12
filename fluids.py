"""Independent rational checks of the thermodynamic tables."""

from fractions import Fraction as Q
from struct import pack, unpack


def _partition(n):
    """Check (L-n) Z'_n = n Z_n as a polynomial in L, in rod-length units."""
    coeff = [Q(1)]
    for j in range(1, n + 1):
        # Multiply by (L-n)/j.
        coeff = [(a - n*b) / j for a, b in zip([0] + coeff, coeff + [0])]
    for k, (a, b) in enumerate(zip(coeff, coeff[1:] + [0])):
        if k*a - n*(k+1)*b != n*a:
            raise ValueError(f"partition derivative discrepancy at N={n}")


def _revert():
    """Solve t(1+p)p' = p, then recursively revert x(t) = t p'(t)."""
    rows, beta = [], {}
    b, u = {1: Q(1)}, {}
    for n in range(1, 21):
        _partition(n)
        if n > 1:
            b[n] = -sum(j * b[j] * b[n-j] for j in range(1, n)) / (n - 1)
        # u[n,k] = [x^n] t(x)^k. Powers k >= 2 need only prior degrees.
        for k in range(2, n + 1):
            u[n, k] = sum(u[i, 1] * u[n-i, k-1] for i in range(1, n-k+2))
        u[n, 1] = Q(n == 1) - sum(k * b[k] * u[n, k] for k in range(2, n+1))
        pressure = sum(b[k] * u[n, k] for k in range(1, n+1))
        if pressure != 1:
            raise ValueError(f"Tonks virial discrepancy at {n}")
        row = {"n": n, "t": str(u[n, 1]), "density": str(int(n == 1)),
               "B": str(pressure), "b": str(b[n])}
        if n > 1:
            # g=t/x, g' = -g (log(x/t))'. Recover each beta from g.
            m = n - 1
            beta[m] = -u[n, 1] - sum(j * beta[j] * u[n-j, 1]
                                      for j in range(1, m)) / Q(m)
            if -m * beta[m] != n * pressure:
                raise ValueError(f"Tonks star discrepancy at {n}")
            row["beta"] = str(beta[m])
        rows.append(row)
    return rows, b, u


def _cos_sign(x, target):
    """Compare cos(x) to target by bracketing with two Taylor polynomials."""
    if not 0 < x < 2:
        raise ValueError("outside cosine test interval")
    total = term = Q(1)
    for k in range(1, 13):
        term *= -x*x / (2*k * (2*k - 1))
        total += term
    # Terms decrease in magnitude from degree two onward.
    if total < target:
        return -1
    if total - term > target:
        return 1
    raise ValueError("cosine bound too wide")


def _b4_check(cs):
    """Enclose the known B4 expression separately by monotonicity of cosine."""
    step = Q(1, 10**12)
    p, a, s = 3141592653589*step, 1230959417340*step, 1414213562373*step
    if not (s*s < 2 < (s + step)**2 and
            _cos_sign(p/2, 0) > 0 > _cos_sign((p + step)/2, 0) and
            _cos_sign(a, Q(1, 3)) > 0 > _cos_sign(a + step, Q(1, 3))):
        raise ValueError("failed to bracket the B4 constants")

    lower = (2707*p + 438*s - 4131*(a + step)) / (70 * (p + step))
    upper = (2707*(p + step) + 438*(s + step) - 4131*a) / (70*p)
    lo, hi = Q("18.364768"), Q("18.364769")
    if not cs < lo < lower < upper < hi or 50 * (hi - cs) >= hi:
        raise ValueError("B4 relative error exceeds tolerance")

    fcc = Q(242, 441)
    if not (p + step < Q(22, 7) and (p + step)**2 / 18 < fcc < Q(3, 5) < 1):
        raise ValueError("FCC gap missing")
    return str(lo), str(hi), str(fcc)


def _eos_check():
    # After clearing denominators all identities have degree <= 3.
    # Four distinct arguments suffice to prove polynomial equality.
    for h in (-1, 0, 1, 2):
        c, v, cs = 1 + h + h*h, 1 + 2*h + 3*h*h, 1 + h + h*h - h**3
        # Z_v = 1 + 4 h g_contact, g_contact = (1 + h/2)/(1-h)^2.
        if v != (1-h)**2 + 4*h*(1 + Q(h, 2)):
            raise ValueError("PY contact identity failed")
        # d(h Z_c)/dh = (1 + 2h)^2/(1-h)^4, with Z_c(0) = 1.
        if (c + h*(1 + 2*h))*(1-h) + 3*h*c != (1 + 2*h)**2:
            raise ValueError("PY compressibility identity failed")
        if 2*c + (1-h)*v != 3*cs or (h == 1 and (c, v, cs) != (3, 6, 2)):
            raise ValueError("incorrect PY/CS identity or pole")

    rows = [{"n": 1, "py_c": 1, "py_v": 1, "cs": 1}]
    for n in range(2, 31):
        c = 1 + 3*n*(n-1)//2
        v = 6*n - 8
        cs = n*n + n - 2
        if 2*c + v != 3*cs:
            raise ValueError(f"series mixture discrepancy at {n}")
        rows.append({"n": n, "py_c": c, "py_v": v, "cs": cs})
    return rows


def _geometry_check(eos):
    # Excluded ball radius is twice the particle radius. For B3, integrate
    # the two caps in the opposite order: 0 <= r <= min(2z, 1), 0 <= z <= 1.
    b2 = Q(2**3, 2)
    h = Q(1, 2)
    low = 8 * (h**4 / 4 - h**6 / 6)
    high = Q(2, 3) - h + h**3 / 3
    b3 = 32 * (low + high)
    if (b2, b3, b3 / b2**2) != (4, 10, Q(5, 8)):
        raise ValueError("hard-sphere ratios incorrect")
    for name in ("py_c", "py_v", "cs"):
        if (eos[1][name], eos[2][name]) != (b2, b3):
            raise ValueError(f"hard-sphere discrepancy in {name}")
    lo, hi, fcc = _b4_check(eos[3]["cs"])
    return [{"B2": str(b2), "B3": str(b3), "B3_over_B2_squared": str(b3/b2**2),
             "B4_lo": lo, "B4_hi": hi, "fcc_squared_upper": fcc}]


def _packed(q):
    """Check an actual binary32 conversion against both neighboring values."""
    if not q:
        return Q(0)
    bits, = unpack(">I", pack(">f", float(abs(q))))

    def value(code):
        return Q(unpack(">f", pack(">I", code))[0])

    result = value(bits)
    for other in (value(bits - 1), value(bits + 1)):
        # Exclude double-rounding artifacts, including ties.
        distance = abs(result - abs(q)) - abs(other - abs(q))
        if distance > 0 or (distance == 0 and bits & 1):
            raise ValueError("binary32 conversion is not nearest-even")
    return -result if q < 0 else result


def _sum_check(items, expected):
    value = Q(0)
    for i, q in enumerate(items):
        if (-1)**i * q <= 0:
            raise ValueError("nonalternating term")
        value = _packed(_packed(q) + value)
    if sum(items) != expected or abs(value - expected) * 100 <= expected:
        raise ValueError("incorrect exact identity or weak cancellation")
    return str(value)


def _witness_check(b, u):
    rows = []
    for x, m in [(Q("3/4"), 16), (Q("15/16"), 20)]:
        terms = []
        for k in range(1, m + 1):
            # Evaluate the degree-m truncation of t(x)^k by Horner's rule.
            tail = Q(0)
            for j in range(m, k - 1, -1):
                tail = tail*x + u[j, k]
            terms.append(b[k] * tail * x**k)
        exact = x * (1 - x**m) / (1 - x)
        result = _sum_check(terms, exact)
        rows.append({"m": m, "kind": "reversion", "x": str(x),
                     "exact": str(exact), "binary32": result})

    for d in (1024, 8192, 67108864):
        h = Q(d-1, d)
        exact = Q(1, d**3)
        result = _sum_check([1, -3*h, 3*h*h, -h**3], exact)
        # A representable dyadic gap cubes exactly in all these cases.
        gap = 1 - _packed(h)
        rows.append({"kind": "cube", "eta": str(h), "exact": str(exact),
                     "binary32": result, "factored": str(gap**3)})
    return rows


def reference():
    """Recompute every certificate with independent algorithms."""
    rods, b, u = _revert()
    eos = _eos_check()
    return {"tonks": rods, "sphere": _geometry_check(eos), "eos": eos,
            "binary32": _witness_check(b, u)}
