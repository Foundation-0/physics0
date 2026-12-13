"""Emit deterministic, closed-form certificates. No verifier imports this file."""
import argparse
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"
MASSES = (Q(1, 7), Q(1), Q(3, 2), Q(11, 3), Q(37))


def sign(x):
    return (x > 0) - (x < 0)


def record(**values):
    return {k: None if x is None else str(x) for k, x in values.items()}


def geometry():
    for m in MASSES:
        for u in ("1/1000", "1/3", "1", "199999/100000", "2", "200001/100000",
                  "5/2", "3", "4", "6", "10", "100"):
            r = m * Q(u)
            f = 1 - 2*m/r
            yield record(m=m, r=r, f=f, gtt=-f, grr=1/f if f else None,
                         det_tr=-1 if f else None, det_vr=-1, det_full=-r**4,
                         k=48*m*m/r**6, norm_sign=sign(-f))


def orbits():
    for m in MASSES:
        for u in ("200001/100000", "5/2", "299999/100000", "3", "300001/100000",
                  "7/2", "399999/100000", "4", "400001/100000", "5", "299997/50000",
                  "6", "300003/50000", "7", "8", "25/3", "1000000"):
            r = m * Q(u)
            d = r - 3*m
            j = m*r*r/d if d else None
            if d > 0:
                e2 = (r - 2*m)**2 / (r*d)
                yield record(m=m, r=r, l2=j, e2=e2, omega2=m/r**3,
                             vpp=2*m*(r-6*m)/(r**3*d), stability=sign(r-6*m),
                             binding=sign(r-4*m))
            else:
                yield record(m=m, r=r, l2=j, e2=None, omega2=None,
                             vpp=None, stability=None, binding=None)


def rays():
    for m in MASSES:
        for e2 in (Q(1, 9), Q(1), Q(7, 3)):
            for beta in ("0", "1/4", "25", "26999999/1000000", "27",
                         "27000001/1000000", "36", "121/4"):
                b2 = m*m*Q(beta)
                j = b2*e2
                yield record(m=m, r=3*m, e2=e2, l2=j, b2=b2, critical=27*m*m,
                             peak=j/(27*m*m), vpp=-2*j/(81*m**4),
                             capture=sign(27*m*m-b2))


def tracks():
    # Ingoing coordinates allow horizon samples without a singular time rate.
    for m in MASSES:
        for u in ("1/2", "2", "5/2", "3", "7/2", "6", "11"):
            r = m*Q(u)
            f = 1-2*m/r
            for k in (0, 1):
                for dv, ell in ((Q(1, 3), -m), (Q(1), Q(0)), (Q(5), 3*m)):
                    dr = (f*dv - (k + ell**2/r**2)/dv)/2
                    yield record(m=m, r=r, k=k, dv=dv, dr=dr, dp=ell/r**2,
                                 energy=f*dv-dr, ell=ell,
                                 av=ell**2/r**3-m*dv**2/r**2,
                                 ar=(r-3*m)*ell**2/r**4-k*m/r**2,
                                 ap=-2*ell*dr/r**3)
            yield record(m=m, r=r, k=0, dv=0, dr=-1, dp=0, energy=1, ell=0,
                         av=0, ar=0, ap=0)


def observables():
    for m in MASSES:
        for em, obs in ((Q(2001, 1000), 8), (4, 10), (10, 4), (6, 6)):
            em, obs = em*m, obs*m
            for n, ecc in enumerate((Q(1, 10), Q(1, 2), Q(7, 8)), start=2):
                b = 1000*n*m
                a = 10000*m/n
                # Rational parametrisation of two right triangles, opposite sides
                # of the point of closest approach to the undeflected ray.
                p, q = Q(n), Q(n+3)
                x, y = b*(p-1/p)/2, b*(q-1/q)/2
                ra, rb = b*(p+1/p)/2, b*(q+1/q)/2
                yield record(m=m, em=em, obs=obs, redshift2=(1-2*m/obs)/(1-2*m/em),
                             a=a, ecc=ecc, advance=3*m/(a*(1-ecc**2)),
                             b=b, newton=2*m/b, bending=4*m/b, x=x, y=y, ra=ra, rb=rb,
                             delay_coeff=2*m, delay_arg=(ra+rb+x+y)/(ra+rb-x-y))


def native():
    """Independent Fraction oracle for integer lanes, including false claims."""
    for i in range(4099):
        m = 1 + i % 32
        block = i // 32
        r = (1, 2*m-1, 2*m, 2*m+1, 3*m-1, 3*m, 3*m+1, 4*m,
             5*m, 6*m-1, 6*m, 6*m+1, 7*m, 256, 1+(i*97+block)%256)[block % 15]
        k = (i + block//15) % 2
        # Each candidate is tested independently, even for non-circular probes.
        j = Q(m*r*r, r-3*m) if r > 3*m else Q(2*m*m, 3)
        en = Q((r-2*m)**2, r*(r-3*m)) if r > 3*m else Q(1)
        if (i+block) % 5 == 0:
            j += 1
        if (i+block) % 7 == 0:
            en += 1
        b2 = 27*m*m + Q(i % 3 - 1, 5)
        em, obs = 2*m+1+(i*13)%191, 256-(i*31)%191
        z = Q(obs-2*m, obs)/Q(em-2*m, em)
        if i % 11 == 1:
            z += 1
        h, cross = int(i % 13 == 0), 1 + int(i % 17 == 0)
        if i == 4098:
            m, r, k, em, obs, h, cross = 32, 256, 1, 256, 255, -8, 8
            j = en = b2 = z = Q(2999999, 100000)
        f, df, ddf = Q(r-2*m, r), Q(2*m, r*r), Q(-4*m, r**3)
        g, dg, ddg = k + j/r**2, -2*j/r**3, 6*j/r**4
        l_ok = r > 3*m and df*(1+j/r**2)+f*dg == 0
        e_ok = r > 3*m and en == f*(1+Q(m, r-3*m))
        yield [m, r, k, j.numerator, j.denominator, en.numerator, en.denominator,
               b2.numerator, b2.denominator, em, obs, z.numerator, z.denominator, h, cross,
               sign(df*g+f*dg), sign(ddf*g+2*df*dg+f*ddg), int(l_ok), int(e_ok),
               sign(1-(1-Q(2, 3))*b2/(3*m)**2), sign(-f),
               int(-f*h-cross**2 == -1), int(z*Q(em-2*m, em) == Q(obs-2*m, obs))]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--write", action="store_true", help="replace generated files")
    action.add_argument("--check", action="store_true", help="compare bytes in memory")
    args = parser.parse_args()
    outputs = {}
    for emit in (geometry, native, observables, orbits, rays, tracks):
        name = emit.__name__ + ".jsonl"
        outputs[name] = "".join(json.dumps(row, sort_keys=True, separators=(",", ":"))+"\n"
                                for row in emit()).encode("ascii")
    if {p.name for p in DATA.glob("*.jsonl")} - outputs.keys():
        raise SystemExit("unregistered data file")
    outputs["SHA256SUMS"] = "".join(
        f"{hashlib.sha256(content).hexdigest()}  {name}\n"
        for name, content in outputs.items()).encode("ascii")
    for name, content in outputs.items():
        if args.write:
            (DATA/name).write_bytes(content)
        elif (DATA/name).read_bytes() != content:
            raise SystemExit(f"non-reproducible file: {name}")
    print(f"datasets={len(outputs)-1} {'written' if args.write else 'reproduced'}")


if __name__ == "__main__":
    main()
