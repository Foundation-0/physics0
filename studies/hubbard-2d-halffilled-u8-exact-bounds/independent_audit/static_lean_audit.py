#!/usr/bin/env python3
"""Read staged Lean source as text. Recompute the encoded witness in Python.
Does not elaborate proof scripts or execute any Lean code or macros.
"""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""
import hashlib
import json
import re
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path
from functools import cache
sys.path.insert(0, str(Path(__file__).resolve().parent))
import independent_exact_verifier as v

check = v.check
ROOT = v.ROOT / "lean"
NS = "HalfFilledHubbardU8"
DEN = v.TARGETS[0].denominator
NUM = -v.TARGETS[0].numerator


def scan():
    h = hashlib.sha256()
    lines, calls, declarations = 0, 0, 0
    files = sorted(ROOT.rglob("*.lean"))
    modules = {".".join(p.relative_to(ROOT).with_suffix("").parts) for p in files}
    forbidden = re.compile(r"\b(sorry|admit|sorryAx|axiom|axioms|native_decide|partial|unsafe|extern|implemented_by|run_tac|opaque|elab)\b")
    for file in files:
        h.update(file.relative_to(ROOT).as_posix().encode()+b"\0")
        with file.open("rb") as stream:
            for raw in stream:
                h.update(raw)
                line = raw.decode("utf-8")
                lines += 1
                check(not forbidden.search(line), f"blocked keyword {file.name}")
                calls += line.count("decide +kernel")
                declarations += int(line.startswith("theorem "))
                if line.startswith("import "):
                    check(line.strip()[7:] in modules | {"Init"}, "external import")
    check(len(files) == 102, "source inventory")
    return dict(files=len(files), lines=lines, kernel_decide_occurrences=calls,
                theorem_lines=declarations, source_sha256=h.hexdigest())


# Parse the literal subset in Data files, with full consumption. No eval.
TOKEN = re.compile(r"n%(?:0x[\da-f]+|\d+)|[\w.]+|[^\s]")
CLOSE = {"(": ")", "[": "]", "⟨": "⟩"}


def fields(src, env):
    tokens = iter(TOKEN.findall(src))

    def read(t):
        if t in CLOSE:
            out = []
            x = next(tokens)
            while x != CLOSE[t]:
                out.append(read(x))
                x = next(tokens)
                if x == ",":
                    x = next(tokens)
                else:
                    check(x == CLOSE[t], "data separator")
            return tuple(out)
        if t.startswith("n%"):
            return int(t[2:], 0)
        if t in ("Int.ofNat", "Int.negSucc"):
            k = read(next(tokens))
            return k if t == "Int.ofNat" else -1-k
        if t == "cat":
            chunks = read(next(tokens))
            return b"".join(n.to_bytes(1024, "little") for n in chunks)
        if t in ("true", "false"):
            return t == "true"
        return env[t]

    result = read(next(tokens))
    check(next(tokens, None) is None, "unconsumed literal")
    return result


def data(name):
    env = {}
    file = ROOT / NS / "Data" / (name+".lean")
    with file.open(encoding="utf8") as stream:
        for raw in stream:
            s = raw.strip()
            if not s or s in ("import Hubbard.Check", "set_option maxRecDepth 1000000",
                              "namespace "+NS+".Data", "open Hubbard", "noncomputable section",
                              'local macro:max "n%" n:num : term => `(nat_lit $n)',
                              "end", "end "+NS+".Data"):
                continue
            if s.startswith("/-!") and s.endswith("-/"):
                continue
            match = re.fullmatch(r"def (\w+) : [\w ()]+ := (.+)", s)
            check(match is not None, "unknown syntax in "+name)
            key, expr = match.groups()
            check(key not in env, "duplicate definition")
            env[key] = fields(expr, env)
    return env


def lanes(raw, n):
    check(not any(raw[16*n:]), "overflow above last class")
    padded = raw.ljust(16*n, b"\0")
    return [int.from_bytes(padded[i:i+16], "little") for i in range(0, 16*n, 16)]


def decode_class(t):
    enc, n = divmod(t, 8)
    check(enc >> (24*n) == 1 and all((enc >> (6*j)) & 32 == 0 for j in range(4*n)),
          "class mask or sentinel")
    return tuple((enc >> (24*i)) & 0xffffff for i in range(n))


def pack(p, offset=8):
    (x, y), (u, w) = p
    return x+offset+64*(y+offset)+4096*(u+offset+64*(w+offset))


@cache
def unpack(i):
    check(0 <= i < 1 << 24, "pair out of range")
    a, b, c, d = ((i >> j & 63)-8 for j in (0, 6, 12, 18))
    return (a, b), (c, d)


def sorted_codes(d):
    return tuple(sorted(map(pack, d)))


def table_checks(cert, sectors, scale):
    nc, table, orbs, b0, b1, triplets, b2, lam = cert
    check(nc == 17260 and lam == 32*scale, "table dimensions or scale")
    codes = tuple(map(decode_class, reversed(lanes(table, nc))))
    check(codes[:4] == ((), (0,), (1,), (0, 0)), "head")
    check(len({v.canon(tuple(map(unpack, d))) for d in codes}) == 14742, "class orbits")
    bits = int("99ba740b9ee2c2d3d650f7497e443de521ab370d1fac688", 16)
    check(all((bits >> (3*(8*g+h)) & 7) == v.COMPOSE[g][h]
              for g, h in product(v.G, repeat=2)), "composition table")
    check(all(v.COMPOSE[g][0o76541230 >> (3*g) & 7] == 0 for g in v.G), "inverses")
    entries = 0
    for (seeds, blocks), obs, bs in zip(sectors, (orbs, orbs, triplets), (b0, b1, b2), strict=True):
        for (seed, (images, indices)), i in zip(zip(seeds, obs, strict=True), range(len(seeds)), strict=True):
            check(all(abs(c) <= 8 for p in seed for a in p for c in a), "seed coordinates")
            check(images == tuple((sorted_codes(v.act(g, seed[1:])), pack(v.act(g, seed)[0]))
                                  for g in v.G), "orbit image")
            expected = tuple(tuple((k, a) for k, (j, a) in enumerate(keys) if j == i)
                             for label, keys, rows in blocks)
            check(indices == expected and all(len(z) <= 2 for z in indices), "orbit rows")
        for (label, keys, rows), (n, phi, wt, packed, sg) in zip(blocks, bs, strict=True):
            check(n == len(keys) == len(packed) <= 512 and (wt, phi) == v.BLOCKS[label], "block")
            for j, col in enumerate(packed):
                check(col >> (112*n) == 0, "column length")
                for i in range(n):
                    k = ((col >> (112*i)) & ((1 << 112)-1))-(1 << 46)
                    check(abs(k) <= 1 << 46 and k == (rows[i][j] if j <= i else 0), "factor digit")
                    entries += 1
            for a, b in product(range(2), repeat=2):
                coeff = v.projection(label, a, b)
                check(all(abs(x) <= 8*wt for x in coeff) and
                      wt*sg[a][b] == sum(x << (128*k) for k, x in enumerate(coeff)), "projection")
    return codes, entries


def link(name, claims):
    src = (ROOT / NS / "Run" / (name+".lean")).read_text().splitlines()
    actual = [s for s in src if s.startswith("theorem ")]
    check(actual == ["theorem "+s+" := by decide +kernel" for s in claims], "Run."+name)


def state_label(r):
    return " ".join("Data."+c+str(r) for c in "PNS")


# Enumerate partial injective matchings in the order required by the
# source hint streams. Verify each resulting signed multiset independently
# against the adjacent-swap CAR engine, including the uncontracted choices.
def matchings(left, right):
    choices = [(-1,)+tuple(j for j, (p, q) in enumerate(right) if b == p) for a, b in left]
    for choiceset in product(*choices):
        used = [k for k in choiceset if k >= 0]
        if len(used) != len(set(used)):
            continue
        terms = [(a, b if k < 0 else right[k][1]) for (a, b), k in zip(left, choiceset)]
        terms.extend(p for j, p in enumerate(right) if j not in used)
        yield tuple(sorted(terms, key=pack))


def stream(sec, x, y):
    (i, j), (u, w) = x[0], y[0]
    a, b = x[1:], y[1:]
    ar, br = tuple(sorted(v.adj(a), key=pack)), tuple(sorted(v.adj(b), key=pack))
    if sec == 0:
        for d in matchings(ar, b):
            yield 1, ((i, u),)+d
    elif sec == 1:
        if i == u:
            for d in matchings(a, br):
                yield 2, d
        for z in matchings(a, ((u, i),)):
            for d in matchings(z, br):
                yield -1, d
    else:
        for d in matchings(((j, i),)+ar, tuple(sorted(y, key=pack))):
            yield -1, d
        for z in matchings(ar, ((u, i),)):
            for d in matchings(z, b):
                yield -2, ((j, w),)+d
        if i == u:
            for d in matchings(ar, b):
                yield 4, ((j, w),)+d


def as_image(image):
    dressing, mark = image
    return (unpack(mark),)+tuple(map(unpack, dressing))


class Replay:
    def __init__(self, codes, states):
        self.codes = codes
        self.states = states
        self.p = [0]*len(codes)
        self.n = self.p.copy()
        self.total = self.steps = 0

    def saved(self, r):
        return (lanes(self.states[f"P{r}"], len(self.codes)), lanes(self.states[f"N{r}"], len(self.codes)),
                self.states[f"S{r}"])

    def checkpoint(self, r):
        check(self.total == sum(self.p)+sum(self.n) < 2**128 and
              (self.p, self.n, self.total) == self.saved(r), f"checkpoint {r}")

    def step(self, hint, w, codes):
        k = hint & 32767
        offset = (hint >> 15) & 975
        check(k < len(self.codes) and codes == tuple(q+4097*offset for q in self.codes[k]),
              "translation hint")
        (self.n if w < 0 else self.p)[k] += abs(w)
        self.steps += 1
        self.total += abs(w)
        return hint >> 25

    def pair(self, sec, left, right, factors, hint):
        for k, wt in enumerate(factors):
            check(abs(wt) < 2**127, "packed weight overflow")
            g = hint & 7
            x, y = as_image(left[g]), as_image(right[v.COMPOSE[g][k]])
            if hint & 8:
                x, y = y, x
            hint >>= 4
            terms = [(s, sorted_codes(d)) for s, d in stream(sec, x, y)]
            check(sorted(terms) == sorted((s, sorted_codes(d)) for s, d in v.ordered(sec, x, y)),
                  "product disagreement")
            for s, d in terms:
                hint = self.step(hint, s*wt, d)
        check(hint == 0, "unused high bits")


def marked_class(d, positions):
    """Apply one common rigid motion and optional adjoint to all pairs.
    Keep the three selected positions distinguished from spectator pairs."""
    def marked(t):
        x = min(a for edge in t for a, b in edge)
        y = min(b for edge in t for a, b in edge)
        return tuple(sorted((j in positions, (a-x, b-y), (p-x, q-y))
                            for j, ((a, b), (p, q)) in enumerate(t)))
    return min(marked(v.act(g, z)) for g in v.G for z in (d, v.adj(d)))


def final_value(codes, lam, p, n, total):
    check(total < 2**128, "128-bit bound")
    c = [a-b for a, b in zip(p, n)]
    c[2] += lam
    c[3] -= lam
    spend = sum(abs(a) << len(d) for d, a in zip(codes[2:], c[2:]))
    return Fraction(-8*(c[0]+c[1]+spend), 2*lam)


def main():
    report = scan()
    doc = v.load(v.FILES[0])
    scale, mu, sectors, ward = v.decode(doc)
    base, states = data("Base"), data("States")
    cert = base["cert"]
    codes, entries = table_checks(cert, sectors, scale)
    lam = cert[-1]
    check(len(states) == 3*44, "accumulator data")
    check(set(states) == {c+str(i) for c in "PNS" for i in range(44)}, "state names")
    replay = Replay(codes, states)
    replay.checkpoint(0)
    top = (ROOT / (NS+".lean")).read_text().splitlines()
    check("  have h0 : Reach Data.cert 0 0 0 "+state_label(0)+" := Reach.zero Data.cert" in top, "start")
    offsets = [0, 0, 0]
    counts = []
    wts = [v.weights(bs, len(xs)) for xs, bs in sectors]
    for r in range(40):
        sec = 0 if r < 18 else (1 if r < 36 else 2)
        obs = cert[2 if sec < 2 else 5]
        hs = data(f"Pairs{r}")[f"hs{r}"]
        a = offsets[sec]
        link(f"Pairs{r}", [f"pairs{r} : Data.cert.xsh .{'mpt'[sec]} {a} Data.hs{r} "
                           +state_label(r)+" "+state_label(r+1)+" = true"])
        for i, row in enumerate(hs, a):
            check(len(row) == len(obs)-i, "triangular hints")
            for j, hint in enumerate(row, i):
                replay.pair(sec, obs[i][0], obs[j][0], wts[sec][i][j-i], hint)
        offsets[sec] += len(hs)
        reach = " ".join(map(str, offsets))
        check(f"  have h{r+1} : Reach Data.cert {reach} "+state_label(r+1)+
              f" := h{r}.pairs{sec} Run.okT Run.okB{sec} {len(hs)} (hs := Data.hs{r}) rfl Run.pairs{r}" in top,
              "pair chain")
        replay.checkpoint(r+1)
        counts.append(replay.steps)
    check(offsets == [130, 130, 37], "sector coverage")
    ward_count = moved = 0
    sym_stats = [0]*8
    for r, kind in enumerate(("Ward0", "Ward1", "Sym"), 40):
        name = kind.lower()
        tag = name.rstrip("01")
        link(kind, [f"{name} : {tag[0]}loop Data.cert.tab Data.cert.nc Data.{name} (stop "+
                    state_label(r+1)+") "+state_label(r)+" = true"])
        check(f"  have h{r+1} : Reach Data.cert 130 130 37 "+state_label(r+1)+
              f" := h{r}.{tag} Run.okT Data.{name} Run.{name}" in top, "identity chain")
        for item in data(kind)[name]:
            if tag == "ward":
                w, q1, q2, q3, tail, h = item
                d, idx, mult = ward[ward_count]
                selected = tuple(pack(d[k], 0) for k in idx)
                unused = tuple(sorted(pack(p, 0) for k, p in enumerate(d) if k not in idx))
                moved += int((q1, q2, q3) != selected or tail != unused)
                encoded = tuple(map(unpack, (q1, q2, q3)+tail))
                check(w == 8*mult and marked_class(encoded, (0, 1, 2)) == marked_class(d, idx),
                      "Ward encoding")
                v.ward_zero(v.generic(encoded)[0], (0, 1, 2))
                for z in v.ward_terms(encoded, (0, 1, 2)):
                    h = replay.step(h, w, sorted_codes(z))
                ward_count += 1
            else:
                w, g, reverse, raw, h = item
                d = tuple(map(unpack, raw))
                check(g in v.G and type(reverse) is bool and
                      all(abs(c) <= 8 for p in d for a in p for c in a), "symmetry data")
                z = v.act(g, v.adj(d) if reverse else d)
                check(v.canon(z) == v.canon(d), "symmetry identity")
                sym_stats[g] += 1
                h = replay.step(h, w, sorted_codes(d))
                h = replay.step(h, -w, sorted_codes(z))
            check(h == 0, "extra identity hint")
        replay.checkpoint(r+1)
        counts.append(replay.steps)
    check(ward_count == len(ward), "Ward coverage")
    link("Static", ["okT : Data.cert.okT = true"]+
         [f"okB{i} : Data.cert.okB .{c} = true" for i, c in enumerate("mpt")]+
         [f"last : final Data.cert.tab Data.cert.nc Data.cert.lam {NUM} {DEN} "+state_label(43)+" = true"])
    check("  exact @Reach.bound _ _ _ _ _ _ hf Run.okT Run.okB0 Run.okB1 Run.okB2 Run.last" in top,
          "bound bridge")
    def value(r, factor=1, swap=False):
        p, n, t = replay.saved(r)
        if swap:
            p, n = n, p
        return final_value(codes, lam*factor, p, n, t)
    floor = value(43)
    check(floor == v.TARGETS[0], "final")
    check(replay.n[1]-replay.p[1] == 8*mu, "density lane")
    controls = (ROOT / "Controls.lean").read_text()
    micro = int(re.search(r"neg_claim_micro : final .*?lam (\d+)", controls)[1])
    tests = dict(neg_claim_unit=floor >= Fraction(1-NUM, DEN),
                 neg_claim_micro=floor >= Fraction(-micro, DEN),
                 neg_sign=value(43, swap=True) >= floor,
                 neg_scale=value(43, factor=2) >= floor,
                 neg_no_sym=value(42) >= floor,
                 neg_segment=replay.saved(1) == replay.saved(2),
                 neg_ward=replay.saved(40) == replay.saved(41))
    # Reinterpret the first segment as adjoints. A failed class lookup
    # suffices to invalidate it even if the new weights were zero.
    wrong = Replay(codes, states)
    try:
        for i, row in enumerate(data("Pairs0")["hs0"]):
            for j, hint in enumerate(row, i):
                wrong.pair(1, cert[2][i][0], cert[2][j][0], wts[1][i][j-i], hint)
        tests["neg_sector"] = (wrong.p, wrong.n, wrong.total) == wrong.saved(1)
    except v.Rejected as exc:
        check(str(exc) == "translation hint", "unexpected control failure")
        tests["neg_sector"] = False
    check(set(tests) == set(re.findall(r"^theorem (\w+) :", controls, re.M))
          and not any(tests.values()), "negative controls")
    report.update(factor_digits=entries, checkpoints=44, table_classes=len(codes),
                  ward_reoriented=moved, steps=replay.steps, pair_steps=counts[39], ward_steps=counts[41]-counts[39],
                  sym_by_g=sym_stats, total_weight=replay.total, final=str(floor),
                  controls=tests, prior_to_sym=str(value(42)), wrong_sector_steps=wrong.steps)
    print(json.dumps(report, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
