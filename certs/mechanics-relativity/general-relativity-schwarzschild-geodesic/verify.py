"""Check exact orbit, geodesic and observable records without the generator."""
import json
from fractions import Fraction as Q
from functools import lru_cache
from inspect import signature
from math import prod
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sign(q):
    return (q > 0) - (q < 0)


def derivative(order, m, r, k, j):
    """Differentiate each inverse power of r, keeping J = L² fixed."""
    return sum(coef * prod(-i-t for t in range(order)) / r**(i+order)
               for i, coef in enumerate((k, -2*m*k, j, -2*m*j)))


def orbit(m, r, l2, e2, omega2, vpp, stability, binding):
    require(r > 2*m, "Schwarzschild exterior required")
    intercept = derivative(1, m, r, 1, 0)
    slope = derivative(1, m, r, 0, 1)
    require(intercept > 0 and slope*r**4 == -2*(r-3*m), "affine stationarity")
    if slope >= 0:
        # V' = intercept + slope*J is positive for every J >= 0.
        if slope:
            require(l2 == -intercept/slope < 0, "negative candidate")
        else:
            require(l2 is None and r == 3*m, "inconsistent linear equation")
        require(all(z is None for z in (e2, omega2, vpp, stability, binding)),
                "spurious timelike orbit")
        return
    require(l2 == -intercept/slope > 0, "unique angular momentum squared")
    require(derivative(1, m, r, 1, l2) == 0, "circular force")
    require(e2 == derivative(0, m, r, 1, l2) > 0, "circular energy")
    time_rate2 = e2/(1-2*m/r)**2
    require(omega2 == (l2/r**4)/time_rate2 == m/r**3, "coordinate Kepler law")
    require(vpp == derivative(2, m, r, 1, l2), "fixed-L second derivative")
    require(stability == sign(vpp) == sign(r-6*m), "stability boundary")
    require(binding == sign(1-e2) == sign(r-4*m), "binding boundary")
    if r == 4*m:
        require(l2 == 16*m**2 and e2 == 1, "marginal binding")
    if r == 6*m:
        require(l2 == 12*m**2 and e2 == Q(8, 9) < 1, "ISCO invariants")
        require(derivative(3, m, r, 1, l2)*m**3 == Q(1, 324), "strict inflection")
        # (1-E)(1+E), with E the positive square root of e2.
        require(1-e2 == Q(1, 9), "binding product")
        require((1-Q(5720, 100000))**2 < e2 < (1-Q(5719, 100000))**2,
                "efficiency bracket")
    if m == 1 and r == 8:
        require(vpp == Q(1, 640) and vpp != 2*m*(r-6*m)/(r**4*(r-3*m)),
                "extra inverse radius in circular curvature")
    if r < 4*m:
        for trial in (2*m, (2*m+r)/2, r, r+Q(1, 10**8), 10**6*r):
            gap = e2 - derivative(0, m, trial, 1, l2)
            positive = (e2-1)*trial + 2*m*l2/r**2
            require(positive > 0 and gap*trial**3 == (trial-r)**2 * positive,
                    "radial kick obstruction")


def ray(m, r, e2, l2, b2, critical, peak, vpp, capture):
    require(r == 3*m and e2 > 0 and l2 >= 0 and b2*e2 == l2, "null input")
    require(derivative(1, m, r, 0, l2) == 0, "photon force")
    require(peak == derivative(0, m, r, 0, l2), "null potential")
    require(vpp == derivative(2, m, r, 0, l2) == -2*l2/(81*m**4),
            "photon curvature")
    require((vpp < 0 if l2 else vpp == 0), "nonradial maximum")
    require(critical * derivative(0, m, r, 0, 1) == 1 and critical == 27*m*m,
            "critical impact")
    require(sign(e2-peak) == capture == sign(critical-b2), "capture equivalence")


def track(m, r, k, dv, dr, dp, energy, ell, av, ar, ap):
    require(k in (0, 1) and dv >= 0 and (dv or dr < 0), "future orientation")
    if not dv:
        require(dr == -1, "ingoing affine scale")
    f = 1-2*m/r
    g = ((-f, 1, 0), (1, 0, 0), (0, 0, r*r))
    inverse = ((0, 1, 0), (1, f, 0), (0, 0, r**-2))
    # Differentiate the induced equatorial metric with respect to (v,r,φ).
    zero = ((0,)*3,)*3
    dg = (zero, ((-2*m/r**2, 0, 0), (0, 0, 0), (0, 0, 2*r)), zero)
    velocity = (dv, dr, dp)
    idx = range(3)
    lower = [sum((dg[b][a][c] + dg[c][a][b] - dg[a][b][c])*velocity[b]*velocity[c]
                 for b in idx for c in idx)/2 for a in idx]
    acc = tuple(-sum(inverse[i][a]*lower[a] for a in idx) for i in idx)
    require(acc == (av, ar, ap), "geodesic equation")
    cov = [sum(row[j]*velocity[j] for j in idx) for row in g]
    require(energy == -cov[0] and ell == cov[2], "Killing momenta")
    for i in (0, 2):
        require(sum(dg[1][i][j]*dr*velocity[j]+g[i][j]*acc[j] for j in idx) == 0,
                "Killing derivative")
    require(sum(cov[i]*velocity[i] for i in idx) == -k, "geodesic norm")
    require(energy**2 == dr**2 + derivative(0, m, r, k, ell**2), "first integral")
    require(2*ar == -derivative(1, m, r, k, ell**2), "radial acceleration")
    if f:
        dt = dv-dr/f
        require(energy == f*dt and -f*dt**2+dr**2/f+r**2*dp**2 == -k,
                "Schwarzschild velocities")
    if f <= 0:
        require(dr < 0 or (f == 0 and dr == k == dp == 0), "radial cone")


def observable(m, em, obs, redshift2, a, ecc, advance, b, newton, bending,
               x, y, ra, rb, delay_coeff, delay_arg):
    require(min(em, obs) > 2*m and min(a, b, x, y, ra, rb) > 0 and 0 < ecc < 1,
            "static endpoints and elliptic elements")
    # Fix the three independent length scales and endpoint geometry of the grid.
    n = {Q(1, 10): 2, Q(1, 2): 3, Q(7, 8): 4}.get(ecc)
    require(n and a*n == 10000*m and b == 1000*n*m, "orbital scales")
    # Unit Killing frequency, as measured by the two static observers.
    freq_em2, freq_obs2 = em/(em-2*m), obs/(obs-2*m)
    require(redshift2*freq_obs2 == freq_em2, "redshift")
    # The resonant cos(phi) forcing in u''+u = M/L² + 3M u²
    # equals twice the secular coefficient of phi*sin(phi).
    p = a*(1-ecc)*(1+ecc)
    amplitude = ecc/p
    resonant = 3*m*2*amplitude/p
    require(2*advance*amplitude == resonant, "perihelion resonance")
    # Null Binet equation about u0=sin(phi)/b. Solve for A+B cos(2 phi).
    constant = 3*m/(2*b*b)
    harmonic = -constant/(1-2**2)
    endpoint_shift = b*(constant+harmonic)
    require(newton*b == 2*m and bending == 2*endpoint_shift == 2*newton,
            "weak-field bending")
    # Along a straight ray the integral of 1/r gives a log. Rationalise
    # both endpoints and test the ratio without evaluating the logarithm.
    require(ra**2 == b*b+x*x and rb**2 == b*b+y*y, "impact geometry")
    require(delay_arg == (ra+x)*(rb+y)/b**2 > 1, "one-way logarithm")
    require(ra+x == b*n and rb+y == b*(n+3), "endpoint scales")
    # Index of refraction squared is 1+4M/r at first order in isotropic radius.
    require(2*delay_coeff == 4*m, "one-way Shapiro coefficient")


@lru_cache(maxsize=None)
def schema(check):
    return signature(check).parameters.keys()


def decode(row, check):
    require(type(row) is dict and row.keys() == schema(check),
            "record schema")
    values = {}
    for name, raw in row.items():
        if raw is None:
            require(check is orbit and name not in ("m", "r"), "unexpected null")
            values[name] = None
        else:
            require(type(raw) is str and raw.count("/") <= 1 and len(raw) <= 128,
                    "expected rational string")
            num, sep, den = raw.partition("/")
            require(num.removeprefix("-").isdigit() and (not sep or den.isdigit()),
                    "expected a fraction")
            require(not den or int(den) > 0, "invalid denominator")
            value = Q(raw)
            require(str(value) == raw, "noncanonical rational")
            values[name] = value
    require(values["m"] > 0 and values.get("r", 1) > 0, "positive mass and radius")
    if check is orbit:
        r, m = values["r"], values["m"]
        require((values["l2"] is None) == (r == 3*m), "angular momentum domain")
        for field in ("e2", "omega2", "vpp", "stability", "binding"):
            require((values[field] is None) == (r <= 3*m), "orbit domain")
    return values


def grid(check):
    for m in map(Q, ("1/7", "1", "3/2", "11/3", "37")):
        if check is orbit:
            delta = Q(1, 100000)
            for u in (2+delta, Q(5, 2), 3-delta, 3, 3+delta, Q(7, 2), 4-delta,
                      4, 4+delta, 5, 6*(1-delta), 6, 6*(1+delta), 7, 8, Q(25, 3), 10**6):
                yield m, m*u
        elif check is ray:
            delta = Q(1, 10**6)
            for energy in (Q(1, 9), 1, Q(7, 3)):
                for b in (0, Q(1, 4), 25, 27-delta, 27, 27+delta, 36, Q(121, 4)):
                    yield m, energy, b*m*m
        elif check is track:
            for u in (Q(1, 2), 2, Q(5, 2), 3, Q(7, 2), 6, 11):
                for k in (0, 1):
                    for dv, ell in ((Q(1, 3), -m), (1, 0), (5, 3*m)):
                        yield m, u*m, k, dv, ell
                yield m, u*m, 0, 0, 0
        elif check is observable:
            for em, obs in ((Q(2001, 1000), 8), (4, 10), (10, 4), (6, 6)):
                for ecc in (Q(1, 10), Q(1, 2), Q(7, 8)):
                    yield m, m*em, m*obs, ecc


def run(name, check, axes):
    # Require an exact cover of the independently specified input grid.
    missing = set(grid(check))
    count = len(missing)
    rejected = 0
    path = DATA / f"{name}.jsonl"
    with path.open(encoding="ascii", newline="") as stream:
        for line in stream:
            row = json.loads(line)
            require(json.dumps(row, sort_keys=True, separators=(",", ":"))+"\n" == line,
                    "noncanonical JSON")
            values = decode(row, check)
            key = tuple(values[field] for field in axes)
            require(key in missing, f"unexpected or repeated {name} input")
            missing.remove(key)
            check(**values)
            # Keep the input point fixed. Alter each field independently,
            # first numerically and then by violating its representation.
            for field, value in values.items():
                changed = "0" if value is None else str(value+1)
                for mutation in (changed, False, "1/0"):
                    try:
                        altered = decode({**row, field: mutation}, check)
                        require(tuple(altered[f] for f in axes) == key, "input changed")
                        check(**altered)
                    except ValueError:
                        rejected += 1
                    else:
                        raise RuntimeError(f"undetected {name} mutation: {field}")
    require(not missing, f"incomplete {name} grid")
    print(f"{name} PASS rows={count} mutations_rejected={rejected}")


def main():
    run("orbits", orbit, ("m", "r"))
    run("rays", ray, ("m", "e2", "b2"))
    run("tracks", track, ("m", "r", "k", "dv", "ell"))
    run("observables", observable, ("m", "em", "obs", "ecc"))


if __name__ == "__main__":
    main()
