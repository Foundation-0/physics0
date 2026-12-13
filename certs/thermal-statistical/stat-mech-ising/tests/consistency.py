"""Compare independent representations of the same zero-field spin sums."""
from fractions import Fraction
from math import comb
from pathlib import Path


def coeffs(field):
    return list(map(int, field.split(",")))


def recover_cuts(fk):
    # C(u) = u^m FK(2, (1-u)/u). Expand before substituting u=0.
    m = len(fk) - 1
    cuts = [0] * (m + 1)
    for k, a in enumerate(fk):
        for j in range(k + 1):
            cuts[m-k+j] += a * comb(k, j) * (-1)**j
    return cuts


def main():
    cuts = {"K2": [2, 2]}
    walls, fugacities = {}, []
    for line in Path("corpus/certificates.txt").read_text().splitlines():
        row = line.split()
        tag, name = row[:2]
        if tag == "RING":
            cuts["C" + name] = coeffs(row[2])
        elif tag == "TORUS":
            cuts[f"T{name}x{row[2]}"] = coeffs(row[3])
        elif tag == "KW" and name != "fixed":
            cuts[name] = coeffs(row[6])
            walls[name] = coeffs(row[7])
        elif tag == "FK":
            cuts[name] = recover_cuts(coeffs(row[4]))
        elif tag == "LY" and Fraction(row[2]) < 1:
            fugacities.append((name, Fraction(row[2]), sum(coeffs(row[4]))))

    overlaps = (("cube", "prism4"), ("tetrahedron", "k4"), ("torus2", "T2x2"),
                ("torus3", "T3x3"), ("c4", "C4"), ("c5", "C5"))
    for src, dst in overlaps:
        if cuts[src] != cuts[dst]:
            raise ValueError(f"cut polynomial mismatch for {src} and {dst}")
    cuts.update(K3=cuts["C3"], K4=cuts["tetrahedron"], K23=cuts["k23"])
    for name, untwisted in walls.items():
        dual = {"cube": "octahedron", "octahedron": "cube"}.get(name, name)
        if untwisted != cuts[dual]:
            raise ValueError(f"untwisted dual spin mismatch for {name}")
    for name, t, total in fugacities:
        z = cuts[name]
        if t.denominator ** (len(z) - 1) * sum(a * t**k for k, a in enumerate(z)) != total:
            raise ValueError(f"field-free specialization failed for {name} at {t}")
    counts = len(overlaps), len(walls), len(fugacities)
    if counts != (6, 6, 40):
        raise ValueError(f"incomplete cross-checks {counts}")
    print("52 consistency checks passed | cut polynomials 6 | untwisted duals 6 | fugacities 40")


if __name__ == "__main__":
    main()
