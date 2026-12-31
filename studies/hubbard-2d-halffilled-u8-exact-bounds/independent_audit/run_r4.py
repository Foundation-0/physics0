#!/usr/bin/env python3
"""Reproduce the complete offline audit and write R4.json in this directory."""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""
import sys
import gzip
import hashlib
import json
import subprocess
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import independent_exact_verifier as v

FLAGS = (("-I", "-B"), ("-I", "-O", "-B"), ("-I", "-B", "-W", "error"))


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def set_at(doc, path, value):
    curr = doc
    for k in path[:-1]:
        curr = curr[k]
    v.check(type(curr[path[-1]]) is not type(value) or curr[path[-1]] != value, "ineffective mutation")
    curr[path[-1]] = value


def attacks(d):
    # Each entry is (name, key sequence, replacement), applied separately.
    for s, blocks in enumerate(d["sectors"]):
        for b, block in enumerate(blocks):
            # A single low bit of one *valid*, strictly positive diagonal.
            yield (f"sector{s}/{block['irrep']}/diagonal", ("sectors", s, b, "L", 0, 0),
                   format(int(block["L"][0][0], 16) ^ 1, "x"))
        a = int(blocks[4]["L"][1][0], 16)
        yield f"sector{s}/E/offdiag_sign", ("sectors", s, 4, "L", 1, 0), format(-a, "x")
    yield "change_U", ("U",), 4
    yield "wrong_t", ("model",), "2D square Hubbard, t=2, half filling"
    yield "change_density", ("density",), [7, 8]
    yield "boolean_as_density", ("density", 0), True
    yield "double_scale", ("scale",), str(2*int(d["scale"]))
    yield "negative_scale", ("scale",), "-1"
    yield "flip_mu", ("mu",), str(-int(d["mu"]))
    yield "mu_plus_one", ("mu",), str(1+int(d["mu"]))
    yield "swap_charges", ("sectors",), [d["sectors"][1], d["sectors"][0], d["sectors"][2]]
    yield "drop_triplet_sector", ("sectors",), d["sectors"][:2]
    yield "move_charged_site", ("orbits", 0, 1), [-5, -2]
    yield "alter_dressing", ("orbits", -1, 0, 0), [1, 1, 0, -1]
    yield "move_triplet_site", ("triplets", 0, 0), [-4, -2, -4, -1]
    yield "swap_mark_and_dressing", ("triplets", 16), d["triplets"][16][::-1]
    yield "bad_label", ("sectors", 0, 0, "irrep"), "E"
    yield "invalid_phase", ("sectors", 1, 4, "cols", 0, 1), 2
    yield "negative_index", ("sectors", 2, 4, "cols", 0, 0), -1
    yield "repeat_row", ("sectors", 2, 0, "cols", 1), [0, 0]
    yield "zero_diagonal", ("sectors", 0, 3, "L", 0, 0), "0"
    yield "short_row", ("sectors", 1, 2, "L", 1), ["1"]
    yield "bad_hex", ("sectors", 2, 0, "L", 0, 0), "1g"
    yield "drop_ward", ("ward",), d["ward"][1:]
    yield "ward_sign", ("ward", 0, 2), str(-int(d["ward"][0][2]))
    yield "ward_plus_one", ("ward", 1, 2), str(1+int(d["ward"][1][2]))
    yield "ward_site", ("ward", 0, 0, 0), 7
    yield "ward_repeated_position", ("ward", 0, 1, 2), 1
    yield "ward_out_of_range", ("ward", 0, 1, 2), 3
    yield "ward_incomplete", ("ward", 0, 0), d["ward"][0][0][:-1]


def wrong_order(doc):
    # If the dressing is placed literally at the far left, CAR adds
    # delta_{v,i} c_u^* sigma c_j for D=[(u,v)]. Expand the extra terms
    # on each side of every affected Gram pair, keeping mu fixed.
    scale, mu, sectors, ward = v.decode(doc)
    seeds, blocks = sectors[2]
    def correction(x):
        if len(x) == 2 and x[0][0] == x[1][1]:
            return ((x[1][0], x[0][1]),)
        return None
    extra = [correction(x) for x in seeds]
    diff = defaultdict(int)
    for i, row in enumerate(v.weights(blocks, len(seeds))):
        for j, weights in enumerate(row, i):
            for x, y in ((extra[i], seeds[j]), (seeds[i], extra[j]), (extra[i], extra[j])):
                if x and y:
                    for coeff, terms in zip(weights, v.kernels(2, x, y)):
                        for s, d in terms:
                            diff[d] += s*coeff
    v.check(diff[v.RHO] != 0, "left-dressing challenge failed")
    return dict(affected_seeds=sum(x is not None for x in extra), density_change=diff[v.RHO])


def mutation_suite():
    results = {}
    for path, target in zip(v.FILES, v.TARGETS):
        raw = gzip.decompress(path.read_bytes())
        doc = v.parse(raw)
        base = v.verify(doc, target)
        v.check(Fraction(base["physical_gain"]) > 0, "no strict gap")
        killed = {}
        def test(name, get, claim=target):
            try:
                v.verify(get(), claim)
            except v.Rejected as error:
                killed[name] = str(error).split(":")[0]
            else:
                raise RuntimeError(f"survived: {path.name} {name}")
        for name, address, change in attacks(doc):
            copy = v.parse(raw)
            set_at(copy, address, change)
            test(name, lambda: copy)
        test("duplicate_key", lambda: v.parse(b'{"U":8,'+raw[1:]))
        test("floating_U", lambda: v.parse(raw.replace(b'"U":8,', b'"U":8.0,', 1)))
        test("invent_claim", lambda: v.parse(b'{"claim":"0",'+raw[1:]))
        test("other_external_bound", lambda: doc, v.TARGETS[1-v.TARGETS.index(target)])
        test("improve_one_unit", lambda: doc, target+Fraction(1, target.denominator))
        v.check(len(killed) >= 30 and v.verify(doc, target) == base, "test coverage or contamination")
        results[path.name] = dict(killed=len(killed), survived=0, reasons=killed,
                                  by_reason=dict(Counter(killed.values())), left_dress=wrong_order(doc))
    return results


def run(program):
    # Separate interpreters, no site-local imports in the standalone verifier.
    outputs = []
    hashes = {}
    for flags in FLAGS:
        cmd = [sys.executable, *flags, *program]
        p = subprocess.run(cmd, cwd=HERE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if p.returncode or p.stderr:
            raise RuntimeError(f"{cmd!r} exited {p.returncode} {p.stderr.decode()}")
        outputs.append(p.stdout)
        hashes[" ".join(flags)] = digest(p.stdout)
    if not outputs[0] or len(set(outputs)) != 1:
        raise RuntimeError(f"stdout mismatch for {program}")
    return dict(stdout_sha256=hashes, byte_identical=True, stdout_bytes=len(outputs[0]),
                output=json.loads(outputs[0]))


def main():
    if sys.argv[1:] == ["--mutations"]:
        print(json.dumps(mutation_suite(), sort_keys=True, indent=2))
        return
    if sys.argv[1:]:
        sys.exit("Usage: python3 -I -B run_r4.py")
    record = {"python": sys.version.split()[0], "CUDA_VISIBLE_DEVICES": os.environ["CUDA_VISIBLE_DEVICES"],
              "inputs_sha256": {f.name: digest(f.read_bytes()) for f in v.FILES}}
    for name, args in (("verifier", ["independent_exact_verifier.py"]),
                       ("ED", ["independent_ed_check.py"]), ("static", ["static_lean_audit.py"]),
                       ("mutations", ["run_r4.py", "--mutations"])):
        record[name] = run(args)
        print(name, next(iter(record[name]["stdout_sha256"].values())), flush=True)
    if record["static"]["output"]["final"] != record["verifier"]["output"][0]["standard"]:
        sys.exit("Lean text replay and JSON disagree")
    (HERE/"R4.json").write_text(json.dumps(record, indent=2, sort_keys=True)+"\n", encoding="utf8")


if __name__ == "__main__":
    main()
