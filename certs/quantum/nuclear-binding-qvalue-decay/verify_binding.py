"""Check binding certificates using finite differences and conserved charges."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import json
from math import isqrt, lcm
from pathlib import Path
import re


class Invalid(ValueError):
    """A decoding or physics check failed."""


def require(ok, what):
    if not ok:
        raise Invalid(what)


def fields(row, names):
    require(type(row) is dict and row.keys() == set(names.split()), "schema")


def rational(text):
    require(type(text) is str and 0 < len(text) < 80, "fraction type")
    return parse(text)


@lru_cache(maxsize=4096)
def parse(text):
    require(re.fullmatch(r"-?[0-9]+(?:/[1-9][0-9]*)?", text), "fraction syntax")
    x = F(text)
    require(str(x) == text, "fraction representation")
    return x


# Fixed input specifications in keV. No dependence on the generator.
N, P, E, U = (F(x, 1000) for x in (939565, 938272, 511, 931494))
INPUTS = {"I": (15700, 17800, 710, 23700, 12000),
          "II": (15600, 18100, 640, 24000, 12500)}
ISOBARS = {27, 64, 125, 343, 729, 1331, 4096}
ION = "A Z B atom excess nucleus"


def check_ion(row, sampled=False):
    fields(row, ION + (" terms" if sampled else ""))
    a, z = row["A"], row["Z"]
    require(type(a) is int and type(z) is int and a > 0 and 0 <= z <= a, "A/Z")
    mass, b = rational(row["nucleus"]), rational(row["B"])
    atom, excess = rational(row["atom"]), rational(row["excess"])
    require(mass > 0 and mass+b == a*N - z*(N-P), "mass defect")
    require(atom == mass+z*E and excess+a*U == atom, "atomic mass or excess")
    return a, z, b, atom


@lru_cache(maxsize=14)
def parabola(a, k, coefficients):
    """Recover the unpaired quadratic from three independent unpaired masses."""
    v, s, c, asym, pair = coefficients

    def bare(z):
        return (N-v)*a + (P+E-N)*z + (a*s+c*z*z)/k + asym*(a-2*z)**2/a

    m0, m1, m2 = map(bare, range(3))
    h = (m2-2*m1+m0)/2
    linear = m1-m0-h
    require(h > 0 and h == c/k + 4*asym/a, "strict convexity")
    require(linear == P+E-N-4*asym, "linear coefficient")
    shift = F(0)
    if a % 2 == 0:
        root = isqrt(a)
        require(root**2 == a, "irrational pairing")
        shift = pair/root
    # An integer scan checks the entire discrete physical domain, including
    # both endpoints. Work in units 1/den to avoid repeated normalization.
    den = lcm(*(x.denominator for x in (h, linear, m0, shift)))
    h0, b0, d0, step = (int(den*x) for x in (h, linear, m0, shift))
    spectrum = [(h0*z+b0)*z+d0+(step if z % 2 else -step) for z in range(a+1)]
    minima = tuple(z for z in range(1, a)
                   if spectrum[z-1] > spectrum[z] < spectrum[z+1])
    require(min(spectrum) == min(spectrum[z] for z in minima), "discrete minimum")
    if a % 2 == 0:
        require(len(minima) >= 2 and all(z % 2 == 0 for z in minima), "pair split")
    return h, linear, m0, shift, den, spectrum, minima


def check_family(row):
    fields(row, "A k profile parameters center minimum curvature gap samples stable pairs "
                "nuclear_center nuclear_minimum")
    a, k, profile = row["A"], row["k"], row["profile"]
    require(type(a) is int and a in ISOBARS, "A grid")
    require(type(k) is int and k**3 == a, "cube root")
    require(type(profile) is str and profile in INPUTS, "profile")
    for key in ("parameters", "samples", "stable", "pairs"):
        require(type(row[key]) is list, "array expected")
    pars = tuple(map(rational, row["parameters"]))
    require(tuple(x*1000 for x in pars) == INPUTS[profile] and min(pars) > 0, "parameters")
    v, s, c, asym, _ = pars
    h, linear, m0, shift, den, spectrum, minima = parabola(a, k, pars)
    center, minimum = rational(row["center"]), rational(row["minimum"])
    require(rational(row["curvature"]) == h and 0 < center < a, "curvature or domain")
    require(2*h*center == -linear and minimum+h*center**2 == m0, "square completion")
    z0, mstar = rational(row["nuclear_center"]), rational(row["nuclear_minimum"])
    require(2*h*z0 == 4*asym + N-P and mstar+h*z0**2 == m0, "nuclear vertex")
    require(rational(row["gap"]) == 2*shift, "pairing gap")
    anchors = {0, a} | set(range(center//1-5, center//1+6))
    require(len(row["samples"]) == len(anchors), "anchor count")
    for expected, sample in zip(sorted(anchors), row["samples"]):
        mass_no, z, binding, atom = check_ion(sample, True)
        require(mass_no == a and z == expected, "anchor")
        require(type(sample["terms"]) is list and len(sample["terms"]) == 5, "terms")
        volume, surface, coulomb, symmetry, pairing = map(rational, sample["terms"])
        require(volume == v*a and k*surface == -a*s, "volume or surface")
        require(k*coulomb == -z*z*c and a*symmetry == -(a-2*z)**2*asym, "losses")
        require(pairing == (shift if z % 2 == 0 else -shift), "pairing parity")
        require(binding == volume+surface+coulomb+symmetry+pairing, "binding sum")
        require(atom+pairing == minimum+h*(z-center)**2, "vertex identity")
        require(atom-z*E+pairing == mstar+h*(z-z0)**2, "bare nucleus identity")
        require(atom*den == spectrum[z], "spectrum")
    require(len(row["stable"]) == len(minima), "missing or extra stable isobar")
    for data, z in zip(row["stable"], minima):
        fields(data, "Z beta_minus beta_plus ec")
        require(type(data["Z"]) is int and data["Z"] == z, "stable charge")
        qm, qp, ec = (rational(data[key]) for key in ("beta_minus", "beta_plus", "ec"))
        require(qm*den == spectrum[z]-spectrum[z+1], "single minus")
        require(ec*den == spectrum[z]-spectrum[z-1], "single capture")
        require(qp == ec-2*E and max(qm, qp, ec) < 0, "single decay allowed")
    double = [z for z in minima if z+2 in minima and z % 2 == a % 2 == 0]
    require(len(row["pairs"]) == len(double), "double transitions")
    for data, z in zip(row["pairs"], double):
        fields(data, "low_Z double_minus double_ec")
        require(type(data["low_Z"]) is int and data["low_Z"] == z, "double charge")
        q = rational(data["double_minus"])
        require(q*den == spectrum[z]-spectrum[z+2] and q != 0, "double beta energy")
        require(q == -rational(data["double_ec"]), "double capture")
    return profile, a


# Entries are signed charge, lepton number, rest energy. Nuclei in the
# channel ledger are bare. Electron binding and neutrino masses are zero.
PARTICLES = {"e-": (-1, 1, E), "e+": (1, -1, E), "nu": (0, 1, 0),
             "anti_nu": (0, -1, 0), "gamma": (0, 0, 0)}
TOPOLOGY = {
    "alpha": ((68,), (64, 4)),
    "capture": ((63, 1), (64, "gamma")),
    "light_capture": ((36, 1), (37, "gamma")),
    "fusion": ((27, 37), (64, "gamma")),
    "fission": ((64,), (27, 36, 1)),
    "beta_minus": ((64,), (64, "e-", "anti_nu")),
    "beta_plus": ((64,), (64, "e+", "nu")),
    "ec": ((64, "e-"), (64, "nu")),
}


def ledger(items, profile, known):
    require(type(items) is list and 1 <= len(items) <= 3, "arity")
    baryons = charge = leptons = 0
    rest = bound = excess = defect = F()
    labels = []
    for part in items:
        if type(part) is str:
            require(part in PARTICLES, "unknown particle")
            z, lepton, mass = PARTICLES[part]
            labels.append(part)
            leptons += lepton
            a = 0
        else:
            a, z, b, atom = check_ion(part)
            require(known.get((profile, a, z)) == b, "unregistered mass")
            labels.append(a)
            mass = atom-z*E
            bound += b
            excess += rational(part["excess"])
        charge += z
        baryons += a
        rest += mass
        defect += (a-z)*N + z*P - mass
    return tuple(labels), (baryons, charge, leptons), rest, bound, excess, defect


def check_channel(row, known):
    fields(row, "profile kind inputs outputs Q delta_excess binding_gain conversion")
    p, name = row["profile"], row["kind"]
    require(type(p) is str and type(name) is str, "labels")
    require(p in INPUTS and name in TOPOLOGY and name != "light_capture", "channel")
    left, initial, mi, bi, xi, di = ledger(row["inputs"], p, known)
    right, final, mf, bf, xf, df = ledger(row["outputs"], p, known)
    require(initial == final, "baryon, charge or lepton number")
    if name == "capture" and initial[0] == 37:
        name = "light_capture"
    require((left, right) == TOPOLOGY[name], "particle content")
    q = rational(row["Q"])
    require(q == mi-mf == df-di, "mass and total defect")
    gain, cost = rational(row["binding_gain"]), rational(row["conversion"])
    require(gain == bf-bi and q == gain+cost, "nuclear binding and conversion")
    weak = {"ec": P+E-N, "beta_minus": N-P-E, "beta_plus": P-N-E}
    require(cost == weak.get(name, 0), "weak correction")
    require(rational(row["delta_excess"]) == xi-xf, "excess difference")
    require(q == xi-xf-(2*E if name == "beta_plus" else 0), "atomic Q")
    return p, name, row["inputs"][0]["Z"]


def catalog(families):
    table = {}
    for row in families:
        p = row["profile"]
        for ion in row["samples"]:
            table[p, row["A"], ion["Z"]] = rational(ion["B"])
        table[p, 1, 0], table[p, 4, 2] = F(), F(283, 10)
        for z in (28, 30):
            table[p, 68, z+2] = F(11606+5*z, 20)
            table[p, 63, z] = F(16221+10*z, 30)
            table[p, 36, z-13] = F(3001+2*z, 10)
            table[p, 37, z-13] = F(9249+5*z, 30)
    return table


def network(families, channels):
    all_keys = Counter((p, a) for p in INPUTS for a in ISOBARS)
    require(Counter(map(check_family, families)) == all_keys, "isobar coverage")
    known = catalog(families)
    energies = {}
    for row in channels:
        key = check_channel(row, known)
        if key[1] == "fusion":
            key = key[:2] + (row["outputs"][0]["Z"],)
        require(key not in energies, "duplicate channel")
        energies[key] = rational(row["Q"])
    required = set()
    for p in INPUTS:
        for z in (28, 30):
            required.update({(p, "alpha", z+2), (p, "light_capture", z-13),
                             (p, "capture", z), (p, "fusion", z), (p, "fission", z)})
        for op in ("ec", "beta_minus", "beta_plus"):
            required.update((p, op, z) for z in range(27, 32))
    require(energies.keys() == required, "network coverage")
    for p in INPUTS:
        for z in (28, 30):
            require(energies[p, "fission", z] + energies[p, "light_capture", z-13]
                    + energies[p, "fusion", z] == 0, "closed mass cycle")
        for z in range(27, 31):
            require(energies[p, "ec", z+1] + energies[p, "beta_minus", z] == 0,
                    "weak inverse")
        row = next(f for f in families if (f["profile"], f["A"]) == (p, 64))
        require(energies[p, "beta_minus", 28] + energies[p, "beta_minus", 29]
                == rational(row["pairs"][0]["double_minus"]), "two-step energy")
    return known


def read(name):
    raw = Path(__file__).with_name("data").joinpath(name+".jsonl").read_bytes()
    rows = [json.loads(line) for line in raw.splitlines()]
    lines = (json.dumps(r, sort_keys=True, separators=(",", ":")) for r in rows)
    require(raw == ("\n".join(lines)+"\n").encode("ascii"), "noncanonical JSONL")
    return rows


def mutations(obj):
    """Change one leaf at a time, keeping every rational in canonical form."""
    if type(obj) in (list, dict):
        for key in range(len(obj)) if type(obj) is list else obj:
            for replacement in mutations(obj[key]):
                result = obj.copy()
                result[key] = replacement
                yield result
    elif type(obj) is int:
        yield obj+1
    elif obj[:1] in "-0123456789":
        yield str(rational(obj)+F(1, 31))
    else:
        yield obj+"?"


def kill(check, *args):
    try:
        check(*args)
    except Invalid:
        return 1
    raise RuntimeError("binding corruption survived")


def correlated_faults(channels, known):
    # These preserve a subtotal, omit a physical correction, or violate
    # lepton number while leaving the entire rest-energy calculation intact.
    weak = next(r for r in channels if r["kind"] == "beta_minus")
    wrong_neutrino = weak["outputs"][:-1] + ["nu"]
    count = kill(check_channel, {**weak, "outputs": wrong_neutrino}, known)
    count += kill(check_channel, {**weak, "Q": weak["binding_gain"], "conversion": "0"}, known)
    parent = weak["inputs"][0]
    shifted = {**parent, "B": str(rational(parent["B"])-1)}
    for key in ("atom", "nucleus", "excess"):
        shifted[key] = str(rational(parent[key])+1)
    altered = {**weak, "inputs": [shifted]}
    for key in ("binding_gain", "Q", "delta_excess"):
        altered[key] = str(rational(weak[key])+1)
    return count + kill(check_channel, altered, known)


def main():
    rows, channels = read("semf"), read("reactions")
    known = network(rows, channels)
    killed = sum(kill(check_family, mutant) for row in rows for mutant in mutations(row))
    killed += sum(kill(check_channel, mutant, known) for row in channels
                  for mutant in mutations(row))
    killed += correlated_faults(channels, known)
    killed += kill(network, rows[:-1], channels)
    killed += kill(network, rows, channels+channels[:1])
    killed += kill(network, rows, channels[1:])
    for fault in ({"A": True}, {"gap": "0/2"}, {"center": "1/0"}, {"extra": 1},
                  {"pairs": {}}, {"minimum": []}, {"gap": "1e900000"}):
        killed += kill(check_family, {**rows[0], **fault})
    print(f"binding PASS families={len(rows)} charges={sum(r['A']+1 for r in rows)} "
          f"samples={sum(len(r['samples']) for r in rows)} "
          f"pairs={sum(len(r['pairs']) for r in rows)} reactions={len(channels)} "
          f"mutations={killed}")


if __name__ == "__main__":
    main()
