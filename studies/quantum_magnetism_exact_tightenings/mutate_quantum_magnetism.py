#!/usr/bin/env python3
"""Exercise mathematical rejection, certificate refusal, and crash classification."""

from collections import Counter
import json
from multiprocessing import get_context
import os
from pathlib import Path
import stat
import sys
import types


ENGINES = ("verify_quantum_magnetism.py", "independent_oracle.py")

# Each row edits the same mathematical assumption in the two implementations.
SEMANTIC = (
    ("omit vertical square bonds", "witnesses",
     ("yield (x, y), (x, y + 1), 0", "yield (x, y), (x, y + 1), 1"),
     ("if abs(dx) + abs(dy) == 1:", "if abs(dx) == 1 and dy == 0:")),
    ("drop one dimer orientation", "witnesses",
     ("if x % 2 == y % 2:", "if x % 2 == y % 2 == 0:"),
     ("and (col - row) % 2 == 0", "and col % 2 == row % 2 == 0")),
    ("reverse the odd diagonal", "witnesses",
     ("parity = x % 2", "parity = 0"),
     ("dx * dy == integer_power(-1, col % 2)", "dx * dy == 1")),
    ("add diagonals on unfilled squares", "witnesses",
     ("if x % 2 == y % 2:", "if True:"),
     ("and (col - row) % 2 == 0", "")),
    ("remove the spin exchange offset", "witnesses",
     ("totals[shell] += 2 * overlap - norm", "totals[shell] += 2 * overlap"),
     ("terms[tag].append(norm - 2 * loss)", "terms[tag].append(2 * norm - 2 * loss)")),
    ("halve the spin exchange magnitude", "witnesses",
     ("4 * norm * len(sites)", "8 * norm * len(sites)"),
     ("4 * n * norm", "8 * n * norm")),
    ("reverse the crossing quotient", "witnesses",
     ("Q(DIMER - b, a)", "Q(b - DIMER, a)"),
     ("F(offset - DIMER_ENERGY, -slope)", "F(offset - DIMER_ENERGY, slope)")),
    ("select the last crossing", "witnesses",
     ('crossings["3/4"] == CROSSING', 'max(crossings.values()) == CROSSING'),
     ("crossings.sort()", "crossings.sort(reverse=True)")),
    ("change the dimer energy", "witnesses",
     ("DIMER = Q(-3, 8)", "DIMER = Q(-1, 4)"),
     ("DIMER_ENERGY = F(-3, 8)", "DIMER_ENERGY = F(-1, 4)")),
    ("perturb the exact threshold", "witnesses",
     ("CROSSING = Q(11223529618243007", "CROSSING = Q(11223529618243008"),
     ("TARGET = F(11223529618243007", "TARGET = F(11223529618243008")),
    ("omit the patch orientation", "patch",
     ("for group in range(8):", "for group in range(1):"),
     ("    yield y, x", "    yield x, y")),
    ("change the physical square weight", "patch",
     (": 7500000,", ": 7000000,"),
     ("(1, 0, 7500000)", "(1, 0, 7000000)")),
    ("change the physical dimer weight", "patch",
     (": 2500000}", ": 2000000}"),
     ("(y % 2), 1, 10000000)", "(y % 2), 1, 8000000)")),
    ("drop a patch floor from the energy", "patch",
     ('sum(p["floor"] for p in patches)', 'patches[0]["floor"]'),
     ('sum(row["floor"] for row in rows)', 'rows[0]["floor"]')),
    ("omit a spatial reflection", "patch",
     ("(y, x), (3 - y, 3 - x)", "(x, y), (3 - y, 3 - x)"),
     ("lambda p: (p[1], p[0])", "lambda p: p")),
    ("accept an indefinite local matrix", "patch",
     ("pivot = scale * row[i] - sum(map(mul, current, current)) - reserve",
      "pivot = scale * row[i] - 0 * sum(map(mul, current, current)) - reserve"),
     ("v - ((ratio * c + half) >> bits)", "v")),
    ("delete the rounding error charge", "patch",
     ("            slack[j] -= error", "            slack[j] -= 0"),
     ("            tail[-1] -= len(column)", "            tail[-1] -= 0")),
    ("drop the character sign", "patch",
     ("1 - 2 * ((g & char).bit_count() % 2)", "1"),
     ("integer_power(-1, (g & char).bit_count() % 2)", "1")),
    ("omit the cubic face diagonals", "magnets",
     ("not fcc and distance in (1, 2)", "not fcc and distance == 1"),
     ("not fcc and d2 in (1, 2)", "not fcc and d2 == 1")),
    ("use an incorrect FCC shell", "magnets",
     ("fcc and distance == 2", "fcc and distance == 1"),
     ("if (fcc and d2 == 2)", "if (fcc and d2 == 1)")),
    ("match the wrong FCC sites", "magnets",
     ("x[1] ^ int(fcc)", "x[1] ^ 0"),
     ("a[1] ^ int(fcc)", "a[1] ^ 0")),
    ("drop the ordering signs", "magnets",
     ("signed += (1 - 2 * parity) * weight", "signed += weight"),
     ("c * signs[a] * signs[b] for (a, b), c in edges.items()",
      "c for (a, b), c in edges.items()")),
    ("include dimers in the signed sum", "magnets",
     ("if step != delta:", "if step in dict(steps):"),
     ("if (a, b) not in matching), F(0))", "if (a, b) in edges), F(0))")),
    ("halve the off-dimer count", "magnets",
     ("Q(signed, Q(2 * len(basis)))", "Q(signed, 4 * len(basis))"),
     ("F(0)), len(points))", "F(0)), 2 * len(points))")),
    ("omit a transverse spin product", "magnets",
     ("Q(xx + yy + zz, 4 * norm)", "Q(xx + zz, 4 * norm)"),
     ("2 * vector[s] - a", "vector[s] - a")),
    ("reverse the off-dimer magnetization term", "magnets",
     ("+ Q(signed * (1 - x * x), Q(4))", "- Q(signed * (1 - x * x), Q(4))"),
     ("else signs[a] * signs[b] * m2", "else -signs[a] * signs[b] * m2")),
    ("reverse the stationary point sign", "magnets",
     ("optimum_x = Q(-1, 2 * signed)", "optimum_x = Q(1, 2 * signed)"),
     ("x = F(F(-1, 2), signed)", "x = F(F(1, 2), signed)")),
    ("change the exact radicand", "magnets",
     ("radicand = 1 - optimum_x * optimum_x", "radicand = 1 + optimum_x * optimum_x"),
     ("y2 = 1 - x**2", "y2 = 1 + x**2")),
    ("use the wrong completed square constant", "magnets",
     ("4 * signed * signed - 2 * signed + 1", "(1 - 2 * signed)**2"),
     ("- F(1, 8) - F(x, F(8))", "- F(1, 4) - F(x, F(8))")),
    ("report a reversed improvement", "magnets",
     ("margin = old - new", "margin = new - old"),
     ("gap = previous - best", "gap = best - previous")),
    ("substitute nearest rounding", "kitaev",
     ("upward = ceil_div(sample.numerator, sample.denominator)",
      "upward = (sample + Q(1, 2)) // 1"),
     ("above = bucket + int(rem != 0)", "above = bucket + int(2 * rem >= q)")),
    ("use the opposite arctangent sign", "kitaev",
     ("16 * a - 4 * d, 16 * b - 4 * c", "16 * a + 4 * d, 16 * b + 4 * c"),
     ("4 * (a + c), 4 * (b + d)", "4 * (a - c), 4 * (b - d)")),
    ("use an insufficient truncation", "kitaev",
     ("10**36, 400000", "10**36, 1000"),
     ("terms = 400000", "terms = 1000")),
    ("discard the first positive moment", "kitaev",
     ("total = root", "total = 0"),
     ("total = r", "total = 0")),
    ("change the binomial-coefficient recurrence", "kitaev",
     ("coefficient * (2 * j - 3)**2", "coefficient * (2 * j - 1)**2"),
     ("c * (2 * j - 3)**2", "c * (2 * j - 1)**2")),
    ("use a coarser upper tail allowance", "kitaev",
     ("divide(scale, 4 * limit**3)", "divide(scale, 4 * limit**2)"),
     ("24 * m**3, True", "24 * m**2, True")),
    ("delete the upper tail allowance", "kitaev",
     ("        tail = divide(remaining, 2 * limit) + divide(scale, 4 * limit**3)",
      "        tail = 0"),
     ("        tail = endpoint_division(5 * scale, 24 * m**3, True)",
      "        tail = 0")),
    ("drop the negative vacuum sign", "kitaev",
     ("Q(-hi, 4 * pi_lo), Q(-lo, 4 * pi_hi)", "Q(hi, 4 * pi_lo), Q(lo, 4 * pi_hi)"),
     ("F(-ui, 4 * pi_left), F(-li, 4 * pi_right)", "F(ui, 4 * pi_left), F(li, 4 * pi_right)")),
)

# Expected verdict (status, reason) for each engine, pinned per semantic mutant.
EXPECTED = {
    "omit vertical square bonds": (("mathematics", "tile physical bond counts"),
                                   ("mathematics", "square and diagonal internal bonds")),
    "drop one dimer orientation": (("mathematics", "tile physical bond counts"),
                                   ("mathematics", "square and diagonal internal bonds")),
    "reverse the odd diagonal": (("mathematics", "tile physical bond counts"),
                                 ("mathematics", "source affine coefficients")),
    "add diagonals on unfilled squares": (("mathematics", "tile physical bond counts"),
                                          ("mathematics", "square and diagonal internal bonds")),
    "remove the spin exchange offset": (("mathematics", "source anchor energy"),
                                        ("mathematics", "source affine coefficients")),
    "halve the spin exchange magnitude": (("mathematics", "source anchor energy"),
                                          ("mathematics", "source affine coefficients")),
    "reverse the crossing quotient": (("mathematics", "exact crossing"),
                                      ("mathematics", "unique first crossing")),
    "select the last crossing": (("mathematics", "exact crossing"),
                                 ("mathematics", "unique first crossing")),
    "change the dimer energy": (("mathematics", "constant dimer witness"),
                                ("mathematics", "singlet energy at all couplings")),
    "perturb the exact threshold": (("mathematics", "exact crossing"),
                                    ("mathematics", "unique first crossing")),
    "omit the patch orientation": (("mathematics", "plane cover and gauge cancellation"),
                                   ("mathematics", "periodic swap coefficient identity")),
    "change the physical square weight": (("mathematics", "plane cover and gauge cancellation"),
                                          ("mathematics", "periodic swap coefficient identity")),
    "change the physical dimer weight": (("mathematics", "plane cover and gauge cancellation"),
                                         ("mathematics", "periodic swap coefficient identity")),
    "drop a patch floor from the energy": (("mathematics", "local lower energy"),
                                           ("mathematics", "periodic lower density")),
    "omit a spatial reflection": (("mathematics", "spatial character group"),
                                  ("mathematics", "patch symmetry group law")),
    "accept an indefinite local matrix": (("mathematics", "indefinite control accepted"),
                                          ("mathematics", "oracle indefinite control accepted")),
    "delete the rounding error charge": (("mathematics", "residual error charge"),
                                         ("mathematics", "oracle schur error shift")),
    "drop the character sign": (("commitment", "source Gram commitment"),
                                ("commitment", "recovered exact local matrix")),
    "omit the cubic face diagonals": (("mathematics", "3D coordination"),
                                      ("mathematics", "literal torus coordination")),
    "use an incorrect FCC shell": (("mathematics", "3D coordination"),
                                   ("mathematics", "literal torus coordination")),
    "match the wrong FCC sites": (("mathematics", "3D matched nearest neighbor with opposite signs"),
                                  ("mathematics", "torus admits a perfect dimer matching")),
    "drop the ordering signs": (("mathematics", "off-dimer signed coupling"),
                                ("mathematics", "independent signed torus count")),
    "include dimers in the signed sum": (("mathematics", "off-dimer signed coupling"),
                                         ("mathematics", "independent signed torus count")),
    "halve the off-dimer count": (("mathematics", "off-dimer signed coupling"),
                                  ("mathematics", "independent signed torus count")),
    "omit a transverse spin product": (("mathematics", "exact four-spin Pauli expectation"),
                                       ("mathematics", "independent four-spin swap expectation")),
    "reverse the off-dimer magnetization term": (("mathematics", "old variational energy"),
                                                 ("mathematics", "old exact torus Rayleigh quotient")),
    "reverse the stationary point sign": (("mathematics", "realizing amplitude radicand"),
                                          ("mathematics", "exact amplitude domain")),
    "change the exact radicand": (("mathematics", "realizing amplitude radicand"),
                                  ("mathematics", "exact amplitude domain")),
    "use the wrong completed square constant": (("mathematics", "optimized exact energy"),
                                                 ("mathematics", "optimal Rayleigh quotient and stationary energy")),
    "report a reversed improvement": (("mathematics", "strict file improvement or attained control"),
                                      ("mathematics", "old to new strict gap or equality control")),
    "substitute nearest rounding": (("mathematics", "upward and nearest differ"),
                                    ("mathematics", "signed display rounding")),
    "use the opposite arctangent sign": (("mathematics", "conditional 18-digit enclosure"),
                                         ("mathematics", "independent angle addition bracket")),
    "use an insufficient truncation": (("mathematics", "upper tail allowance"),
                                       ("mathematics", "oracle upper tail allowance")),
    "discard the first positive moment": (("mathematics", "conditional 18-digit enclosure"),
                                          ("mathematics", "independent conditional signed interval")),
    "change the binomial-coefficient recurrence": (("mathematics", "upper tail allowance"),
                                                   ("mathematics", "independent conditional signed interval")),
    "use a coarser upper tail allowance": (("mathematics", "upper tail allowance"),
                                           ("mathematics", "oracle upper tail allowance")),
    "delete the upper tail allowance": (("mathematics", "upper tail allowance"),
                                        ("mathematics", "oracle upper tail allowance")),
    "drop the negative vacuum sign": (("mathematics", "conditional 18-digit enclosure"),
                                      ("mathematics", "independent conditional signed interval")),
}

EXCEPTIONS = ("ValueError", "TypeError", "KeyError", "RuntimeError",
              "ZeroDivisionError", "OSError")

# Crash injection sites: (label, section, primary anchor, oracle anchor).
CRASH_SITES = (
    ("kitaev entry", "kitaev",
     "    rounding_check(check)", "    rounding_proof(prove)"),
    ("witness entry", "witnesses",
     "    cases = inputs[\"witnesses\"]", "    tiles = data[\"witnesses\"]"),
    ("patch entry", "patch",
     "    proof = inputs[\"patch_proof\"]", "    proof = data[\"patch_proof\"]"),
    ("magnet entry", "magnets",
     "    plaquette_check(check)", "    cluster_proof(prove)"),
    ("indefinite control", "patch",
     "        dominant_factor([[1, 2], [2, 1]], Checks())",
     "        rounded_schur([[1, 2], [2, 1]], Ledger())"),
    ("json decoder", "witnesses",
     "        data = json.loads(raw, object_pairs_hook=unique_fields,",
     "        obj = json.loads(raw, object_pairs_hook=unique,"),
)


def edit(source, before, after):
    if source.count(before) != 1:
        raise RuntimeError(f"source replacement must be unique: {before!r}")
    return source.replace(before, after, 1)


def load(source, path, index):
    # Register the trial as a module so fork pools can pickle its functions.
    name = f"verification_trial_{index}"
    namespace = {"__name__": name, "__file__": str(path)}
    exec(compile(source, str(path), "exec", dont_inherit=True), namespace)
    module = types.ModuleType(name)
    for key, value in namespace.items():
        setattr(module, key, value)
    sys.modules[name] = module
    return namespace


def classify(engine, raw, section, compare, parallel=False):
    try:
        engine["verify_document"](raw, (section,), parallel=parallel, compare=compare)
    except Exception as error:
        if type(error) is engine["MathematicalRejection"]:
            return "mathematics", str(error)
        if type(error) is engine["CommitmentMismatch"]:
            return "commitment", str(error)
        if type(error) is engine["CertificateRefusal"]:
            return "certificate", str(error)
        return "crash", f"{type(error).__name__}: {error}"
    return "accepted", ""


def serialized(obj):
    return (json.dumps(obj, sort_keys=True, separators=(",", ":")) + "\n").encode("ascii")


def damaged_certificates(raw):
    published = (("certificate", "published mathematical result"),
                 ("certificate", "claims differ from independent proof"))
    result = []
    changes = (
        ("witness threshold", "witnesses", ("first_crossing",), "5/7"),
        ("witness line slope", "witnesses", ("lines", "3/4", "slope"), "0"),
        ("constant witness intercept", "witnesses", ("lines", "1/2", "intercept"), "-1/4"),
        ("3D optimized endpoint", "magnets", ("sc 0 star", "new"), "-1"),
        ("3D improvement sign", "magnets", ("sc 0 star", "margin"), "-1/408040"),
        ("3D amplitude rationality", "magnets", ("sc 0 star", "rational_t"), 0),
        ("3D radicand", "magnets", ("sc 0 star", "radicand"), "1"),
        ("missing interval claim", "kitaev", (), {}),
        ("patch lower endpoint", "patch", ("lower_at_three_quarters",), "-1"),
    )
    for name, section, path, replacement in changes:
        doc = json.loads(raw)
        parent = doc["results"]
        for key in (section,) + path[:-1] if path else ():
            parent = parent[key]
        parent[path[-1] if path else section] = replacement
        result.append((name, section, serialized(doc), published))
    result.extend((
        ("duplicate field", "witnesses", raw.replace(b'{"inputs":', b'{"results":{},"inputs":', 1),
         (("certificate", "duplicate JSON field"), ("certificate", "repeated property"))),
        ("line ending change", "witnesses", raw.replace(b"\n", b"\r\n"),
         (("certificate", "certificate format"), ("certificate", "noncanonical document"))),
        ("extra top-level claim", "witnesses", b'{"extra":0,' + raw[1:],
         (("certificate", "certificate format"), ("certificate", "noncanonical document"))),
        ("noninteger schema value", "witnesses", raw.replace(b'{"inputs":', b'{"extra":1.0,"inputs":', 1),
         (("certificate", "noninteger JSON number"),
          ("certificate", "invalid JSON number '1.0'"))),
        ("boolean local coordinate", "witnesses", raw.replace(b'[[0,0]', b'[[false,0]', 1),
         (("certificate", "invalid input value type"),
          ("certificate", "invalid input value type"))),
    ))
    return result


def damaged_inputs(raw):
    result = []
    doc = json.loads(raw)
    doc["inputs"]["witnesses"]["3/4"]["amplitudes"][0] += 1
    result.append(("witness amplitude", "witnesses", serialized(doc),
                   (("mathematics", "source anchor energy"),
                    ("mathematics", "source affine coefficients"))))
    doc = json.loads(raw)
    doc["inputs"]["patch_proof"]["patches"][0]["floor"] += 1
    result.append(("patch floor", "patch", serialized(doc),
                   (("mathematics", "local lower energy"),
                    ("mathematics", "periodic lower density"))))
    doc = json.loads(raw)
    doc["inputs"]["magnet_rows"][0]["t"] = "1/7"
    result.append(("magnet trial amplitude", "magnets", serialized(doc),
                   (("mathematics", "original 3D file endpoint and trial"),
                    ("mathematics", "independent published endpoint binding"))))
    return result


def injection(anchor, name):
    indent = anchor[:len(anchor) - len(anchor.lstrip())]
    return anchor, f"{indent}raise {name}(\"active proof scope\")\n{anchor}"


def crash_expected(site, name):
    if site == "json decoder" and name == "ValueError":
        return (("certificate", "invalid JSON"), ("certificate", "unreadable JSON"))
    if name == "KeyError":
        detail = f"{name}: 'active proof scope'"
    else:
        detail = f"{name}: active proof scope"
    return (("crash", detail), ("crash", detail))


def run_case(job):
    kind, name, section, changes, paths, sources, raw, expected = job
    verdicts = []
    for i, (path, source) in enumerate(zip(paths, sources, strict=True)):
        if changes:
            source = edit(source, *changes[i])
        engine = load(source, path, i)
        verdicts.append(classify(engine, raw, section, compare=kind in ("certificate", "input")))
    return kind, name, verdicts, expected


def bundle_root():
    target = Path(__file__).absolute()
    node = Path(target.anchor)
    for part in target.parts[1:]:
        node = node.joinpath(part)
        if stat.S_ISLNK(os.lstat(node).st_mode):
            raise SystemExit("refused: symlink in program path")
    return target.parent


def main():
    root = bundle_root()
    paths = [root.joinpath(filename) for filename in ENGINES]
    sources = [path.read_text(encoding="utf-8") for path in paths]
    raw = root.joinpath("CERTIFICATES.json").read_bytes()
    jobs = [("semantic", name, section, (a, b), paths, sources, raw, EXPECTED[name])
            for name, section, a, b in SEMANTIC]
    jobs.extend(("certificate", name, section, (), paths, sources, edited, expected)
                for name, section, edited, expected in damaged_certificates(raw))
    jobs.extend(("input", name, section, (), paths, sources, edited, expected)
                for name, section, edited, expected in damaged_inputs(raw))
    for site, section, anchor_a, anchor_b in CRASH_SITES:
        for name in EXCEPTIONS:
            changes = (injection(anchor_a, name), injection(anchor_b, name))
            jobs.append(("crash", f"{site} {name}", section, changes, paths, sources, raw,
                         crash_expected(site, name)))
    for index, (source, path) in enumerate(zip(sources, paths, strict=True)):
        engine = load(source, path, index)
        for part in ("witnesses", "patch", "magnets", "kitaev"):
            verdict = classify(engine, raw, part, compare=True, parallel=part == "patch")
            if verdict[0] != "accepted":
                raise SystemExit(f"unmodified {part} control failed: {verdict}")
    with get_context("fork").Pool(4) as pool:
        records = pool.map(run_case, jobs, chunksize=1)
    counts = Counter()
    faults = []
    for kind, name, verdicts, expected in records:
        passed = [tuple(v) for v in verdicts] == [tuple(e) for e in expected]
        if kind == "crash":
            counts["crash_as_kill"] += sum(status in ("mathematics", "commitment")
                                           for status, _ in verdicts)
        counts[kind] += int(passed)
        if not passed:
            faults.append((kind, name, verdicts))
    print(json.dumps({"semantic_mutants": counts["semantic"],
                      "certificate_mutants": counts["certificate"],
                      "input_mutants": counts["input"],
                      "crash_controls": counts["crash"],
                      "crash_as_kill": counts["crash_as_kill"],
                      "cases": records, "failures": faults}, sort_keys=True))
    return int(bool(faults or counts["crash_as_kill"]))


if __name__ == "__main__":
    raise SystemExit(main())
