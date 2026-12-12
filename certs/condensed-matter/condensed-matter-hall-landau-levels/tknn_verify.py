"""Exhaust the centered window and reconstruct gaps by summing band charges."""

import json
from fractions import Fraction
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def read(name, fields):
    table = []
    for line in (DATA / (name + ".jsonl")).read_bytes().splitlines(keepends=True):
        row = json.loads(line)
        require(type(row) is dict and list(row) == fields.split(), f"{name} schema")
        require(json.dumps(row, separators=(",", ":")).encode() + b"\n" == line,
                f"{name} encoding or duplicate key")
        for key, value in row.items():
            if key == "C":
                require(type(value) is list and all(type(z) is int for z in value), "C type")
            else:
                require(type(value) is int, f"{name} integer field {key}")
        table.append(tuple(row.values()))
    return table


def gap(record, index, solutions):
    p, q, r, s, t = record
    require((p, q, r) == index, "gap order or coverage")
    require(r == q * s + p * t, "Diophantine residual")
    require(abs(t) * 2 < q and solutions == [t], "centered solution")
    density = Fraction(r, q)
    require(density == s + t * Fraction(p, q), "Streda density")
    return t


def center(record, index, solutions):
    p, q, r, s_neg, s_pos = record
    require((p, q, r) == index and 2 * r == q, "center index")
    require(not solutions, "strict center solution")
    for t, s in ((-r, s_neg), (r, s_pos)):
        require(2 * abs(t) == q and q * s + p * t == r, "endpoint label")
        require(s + t * Fraction(p, q) == Fraction(1, 2), "endpoint density")


def bands(record, flux, labels):
    p, q, charges = record
    require((p, q) == flux, "band order")
    require(len(charges) == len(labels) - 1, "band grouping")
    require(sum(charges) == 0 and charges == charges[::-1], "sum or reflection")
    occupied = 0
    for charge, r in zip(charges, sorted(labels)[1:]):
        occupied += charge
        require(occupied == labels[r], "partial Chern sum")
    # Either boundary convention has q formal increments and the same central sum.
    if q % 2 == 0:
        half = q // 2
        for end in (-half, half):
            path = dict(labels)
            path[half] = end
            steps = [path[k] - path[k - 1] for k in range(1, q + 1)]
            require(sum(steps) == 0, "formal extension sum")
            steps[half-1:half+1] = [steps[half-1] + steps[half]]
            require(steps == charges, "ambiguous merger")


def reject(check, *args):
    try:
        check(*args)
    except ValueError:
        return 1
    raise ValueError(f"accepted corrupted {check.__name__} record {args[0]}")


def corrupt_fields(check, record, *args):
    count = 0
    for i, value in enumerate(record):
        if type(value) is list:
            for j in range(len(value)):
                damaged = value.copy()
                damaged[j] += 1
                count += reject(check, record[:i] + (damaged,), *args)
        else:
            fault = record[:i] + (value + 1,) + record[i+1:]
            count += reject(check, fault, *args)
    return count


def main():
    gaps = read("gaps", "p q r s t")
    centers = read("centers", "p q r s_neg s_pos")
    groups = read("bands", "p q C")
    i = j = k = mirrors = mutations = projectors = 0
    for q in range(2, 30):
        for p in range(1, q):
            # A unit permutes all residues. This test uses no modular inverse.
            if len({z * p % q for z in range(q)}) != q:
                continue
            labels = {0: 0, q: 0}
            for r in range(1, q):
                index = p, q, r
                solutions = [z for z in range(-q, q + 1)
                             if 2 * abs(z) < q and (r - p * z) % q == 0]
                if 2 * r == q:
                    center(centers[j], index, solutions)
                    mutations += corrupt_fields(center, centers[j], index, solutions)
                    j += 1
                    continue
                t = gap(gaps[i], index, solutions)
                labels[r] = t
                mutations += corrupt_fields(gap, gaps[i], index, solutions)
                # Preserve the equation exactly but break the strict window.
                shifted = (*index, gaps[i][3] - p, t + q)
                mutations += reject(gap, shifted, index, solutions)
                i += 1

            for r, t in labels.items():
                if 0 < r < q:
                    require(t + labels[q - r] == 0, "particle-hole violation")
                    mirrors += 1
            bands(groups[k], (p, q), labels)
            mutations += corrupt_fields(bands, groups[k], (p, q), labels)
            projectors += len(groups[k][2])
            charges = groups[k][2].copy()
            if len(charges) > 1:
                # Defeat both the total and reflection checks.
                charges[0] += 1
                charges[-1] += 1
                charges[len(charges) // 2] -= 2
                mutations += reject(bands, (p, q, charges), (p, q), labels)
            k += 1
    require((i, j, k) == (len(gaps), len(centers), len(groups)), "extra records")
    require((i, j, k, mirrors, projectors) == (5004, 87, 269, 5004, 5273), "coverage")
    print(f"TKNN fluxes={k} gaps={i} centers={j} mirror_checks={mirrors} "
          f"violations=0 band_groups={projectors} mutations_rejected={mutations}")


if __name__ == "__main__":
    main()
