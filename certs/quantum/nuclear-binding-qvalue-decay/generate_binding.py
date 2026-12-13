"""Produce exact mass parabolas and a connected set of synthetic channels."""
import argparse
import json
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"
# All energies, including masses, in MeV with c = 1.
NEUTRON, HYDROGEN, ELECTRON, UNIT = map(F, ("939.565", "938.783", "0.511", "931.494"))
PROFILES = {
    "I": tuple(map(F, ("15.7", "17.8", "0.71", "23.7", "12"))),
    "II": tuple(map(F, ("15.6", "18.1", "0.64", "24", "12.5"))),
}
ROOTS = (3, 4, 5, 7, 9, 11, 16)


def terms(profile, k, z):
    a = k**3
    v, s, c, asym, pair = PROFILES[profile]
    if a % 2:
        pairing = F()
    else:
        root = isqrt(a)
        if root * root != a:
            raise ValueError("irrational pairing")
        pairing = (-1)**z * pair / root
    return (v*a, -s*k*k, -c*z*z/k, -asym*(a-2*z)**2/a, pairing)


def species(a, z, binding):
    atom = z*HYDROGEN + (a-z)*NEUTRON - binding
    return dict(A=a, Z=z, B=binding, atom=atom, excess=atom-a*UNIT,
                nucleus=atom-z*ELECTRON)


def family(profile, k):
    a = k**3
    v, s, c, asym, pair = PROFILES[profile]
    curvature = c/k + 4*asym/a
    center = (4*asym + NEUTRON-HYDROGEN) / (2*curvature)
    floor = int(center)
    nuclear_center = center + ELECTRON/(2*curvature)
    intercept = a*(NEUTRON-v+asym) + s*k*k
    minimum = intercept - curvature*center**2
    nuclear_minimum = intercept - curvature*nuclear_center**2
    gap = 2*pair/isqrt(a) if a % 2 == 0 else F()
    masses = []
    samples = []
    for z in range(a+1):
        contributions = terms(profile, k, z)
        ion = species(a, z, sum(contributions))
        masses.append(ion["atom"])
        if z in (0, a) or abs(z-floor) <= 5:
            samples.append(dict(ion, terms=contributions))
    stable = []
    for z in range(1, a):
        left, here, right = masses[z-1:z+2]
        if here < min(left, right):
            stable.append(dict(Z=z, beta_minus=here-right, ec=here-left,
                               beta_plus=here-left-2*ELECTRON))
    pairs = []
    for x, y in zip(stable, stable[1:]):
        z = x["Z"]
        if y["Z"] == z+2 and z % 2 == 0 and a % 2 == 0:
            q = masses[z]-masses[z+2]
            pairs.append(dict(low_Z=z, double_minus=q, double_ec=-q))
    return dict(profile=profile, parameters=PROFILES[profile], k=k, A=a,
                curvature=curvature, center=center, minimum=minimum,
                nuclear_center=nuclear_center, nuclear_minimum=nuclear_minimum,
                gap=gap, samples=samples, stable=stable, pairs=pairs)


def channels(profile):
    # Non-cube fragments have independent, rational input bindings.
    def ion(k, z):
        return species(k**3, z, sum(terms(profile, k, z)))

    neutron = species(1, 0, F())
    alpha = species(4, 2, F("28.3"))
    light = ion(3, 13)
    for z in (28, 30):
        core = ion(4, z)
        heavy = species(68, z+2, F("580.3") + F(z, 4))
        target = species(63, z, F("540.7") + F(z, 3))
        fragment = species(36, z-13, F("300.1") + F(z, 5))
        captured = species(37, z-13, F("308.3") + F(z, 6))
        yield "alpha", [heavy], [core, alpha]
        yield "capture", [target, neutron], [core, "gamma"]
        yield "fusion", [light, captured], [core, "gamma"]
        yield "fission", [core], [light, fragment, neutron]
        yield "capture", [fragment, neutron], [captured, "gamma"]
    for z in range(27, 32):
        parent = ion(4, z)
        yield "beta_minus", [parent], [ion(4, z+1), "e-", "anti_nu"]
        yield "beta_plus", [parent], [ion(4, z-1), "e+", "nu"]
        yield "ec", [parent, "e-"], [ion(4, z-1), "nu"]


def reaction(profile, kind, inputs, outputs):
    def mass(x):
        if isinstance(x, dict):
            return x["nucleus"]
        return ELECTRON if x in ("e+", "e-") else F()

    def total(items, key):
        return sum(x[key] for x in items if isinstance(x, dict))

    q = sum(map(mass, inputs)) - sum(map(mass, outputs))
    gain = total(outputs, "B") - total(inputs, "B")
    delta = total(inputs, "excess") - total(outputs, "excess")
    return dict(profile=profile, kind=kind, inputs=inputs, outputs=outputs,
                Q=q, delta_excess=delta, binding_gain=gain, conversion=q-gain)


def emit(name, rows, check):
    path = DATA / (name + ".jsonl")
    raw = "".join(json.dumps(r, sort_keys=True, separators=(",", ":"), default=str)
                  + "\n" for r in rows).encode("ascii")
    if check:
        if path.read_bytes() != raw:
            raise SystemExit(f"{name} regeneration mismatch")
    else:
        path.write_bytes(raw)
    print(f"{name} rows={len(raw.splitlines())}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    emit("semf", (family(p, k) for p in PROFILES for k in ROOTS), args.check)
    emit("reactions", (reaction(p, *row) for p in PROFILES for row in channels(p)),
         args.check)
