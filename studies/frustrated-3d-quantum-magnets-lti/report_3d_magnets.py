#!/usr/bin/env python3
"""Generate report tables using rational arithmetic. Run verifier separately."""
from fractions import Fraction as F
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parent
v = type("Verifier",(),runpy.run_path(str(ROOT/"verify_3d_magnets.py")))
cases = {k:v.parse((ROOT/"certificates"/(k+".json")).read_bytes()) for k in v.CASES}
controls = {"P04","P07","H03","S00","S04","F04","F06"}


def fmt(q):
    a = round(abs(q)*1000000)
    sign = "-" if q<0 else ""
    return f"{q} ({sign}{a//1000000}.{a%1000000:06d})"


def qlower(key):
    return F(cases[key]["proofs"][0]["lower"])


def baseline(k):
    lat,ratio,*_ = v.CASES[k]
    j = v.model(lat,ratio)
    if lat=="pyro":
        return -F(3,8)*(1+j["B"])+6*min(j["J2"]/4,-3*j["J2"]/4)
    if lat=="sc":
        x = j["J2"]
        return min(-F(3,2)+3*x/2,-9*x/2) if x else F(-1)
    return F(-1,2) if lat=="hyper" else F(-3,2)


def table(header,rows):
    lines = ["| "+" | ".join(header)+" |","|"+"---|"*len(header)]
    for row in rows:
        lines.append("| "+" | ".join(map(str,row))+" |")
    return "\n".join(lines)+"\n"


def benchmarks(key):
    if key.startswith("P"):
        return [("Schäfer variational","-0.489472"),("Hagymási DMRG","-0.490"),
                ("Pohle extrapolated mVMC","-0.4921"),("Astrakhantsev mVMC fit","-0.477"),
                ("Cheng-Li generalized RVB","-0.4846")]
    if key.startswith("H"):
        return [("Lawler VMC","-0.424"),("Bergholtz series","-0.430115"),
                ("Hutak lower end","-0.441"),("Hutak upper end","-0.435")]
    if key.startswith("S"):
        return [("Farnell CCM" if key=="S00" else "Farnell CCM, plot",
                 {"nn":"-0.9024","1/5":"-0.668","1/4":"-0.622","3/10":"-0.583","1/2":"-0.655"}
                 [v.CASES[key][1]])]
    if key.startswith("F"):
        return [("Schick AF1 CCM","-0.7267")]
    return []


def tables():
    main,other,compare = [],[],[]
    for k,d in cases.items():
        lat,r,name,*_ = v.CASES[k]
        low,top,base = qlower(k),F(d["trial"]["upper"]),baseline(k)
        v.check(base<=low<=top,"report range")
        tag = "N0" if k in controls else "N1"
        param = {"nn":"uniform"}.get(r,r.replace("b","B = ") if r.startswith("b") else "j = "+r)
        main.append([f"[{k}](certificates/{k}.json)",tag,param,name,fmt(low),fmt(top),fmt(low-base)])
        for p in d["proofs"][1:]:
            q = F(p["lower"])
            v.check(q<=low,"secondary stronger")
            other.append([k,p["motif"],fmt(q),fmt(low-q)])
        for label,value in benchmarks(k):
            compare.append([k,label,value,fmt(F(value)-low)])
    return (table(["ID","Tag","Model","Motif","Lower L","Upper U","L − Anderson"],main),
            table(["ID","Also verified","Other lower R","L − R"],other),
            table(["ID","Reference","Printed or read center C","C − L"],compare))


def run():
    primary,secondary,comparison = tables()
    proofs = [p for d in cases.values() for p in d["proofs"]]
    blocks = [b for p in proofs for b in p["proof"]["blocks"]]
    nbytes = sum((ROOT/name).stat().st_size for name in v.CERTS)
    summary = table(["Problem","Best ID","Certified interval per spin","U − L"],[
        [label,k,fmt(qlower(k))+" to "+fmt(F(cases[k]["trial"]["upper"])),
         fmt(F(cases[k]["trial"]["upper"])-qlower(k))]
        for label,k in [("Uniform pyrochlore","P12"),("Hyperkagome","H13"),
                        ("Simple cubic j = 1/4","S25"),("FCC","F13")]])
    deltas = table(["New","Reference","Gain per spin"],[
        [a,b,fmt(qlower(a)-qlower(b))] for a,b in
        [("P10","P07"),("P12","P10"),("P12","P07"),("H13","H09"),("S25","S08"),("F13","F10")]])
    text = f"""# Exact-rational cluster bounds for four three-dimensional quantum magnets

## Findings

The uniform pyrochlore lower bound reaches **{fmt(qlower("P12"))} per spin**. This improves the analytic seven-site result by {fmt(qlower("P12")-qlower("P07"))}. The published 18-site crown remains stronger. The largest absolute gain over the corresponding elementary control among the highlighted examples is on FCC, where the centered 13-site cluster improves the tetrahedron value by {fmt(qlower("F13")-baseline("F13"))}.

{summary}
All {len(cases)} certificate files together contain **{len(proofs)} independent lower-bound proofs**. They cover {len(blocks)} blocks, {sum(b['dim'] for b in blocks)} pivots including {sum(b['null'] for b in blocks)} zeros, and a maximum block dimension of {max(b['dim'] for b in blocks)}. The combined JSON payload is **{nbytes:,} bytes**.

All endpoints and all differences between proved endpoints use exact rational arithmetic. Parentheses in the tables here give decimals rounded to six places. For use as an inequality always use the fraction, since rounding can move either endpoint inward.

**Priority is unresolved.** The suite has {len(controls)} N0 controls and {len(cases)-len(controls)} provisional N1 results. No N2 or first-ever claim is made. The [source ledger](PRIOR_ART_3D_MAGNETS.md) gives the numerical and analytic context. Energy bounds alone cannot decide whether any of these ground states is a spin liquid, a crystal or magnetically ordered.

## Per-certificate ledger

All rows use spin 1/2 and count an unordered bond once. P denotes uniform pyrochlore, B breathing pyrochlore with J_A = 1, J pyrochlore with second neighbors, H hyperkagome, S simple cubic with face diagonals and F FCC.

Here j = J₂/J₁ and J₁ = 1. Uniform P also covers B = 1 and j = 0. S00 is j = 0. Numeric suffixes in the P, H and F series give site counts. S04 and S08 are the four- and eight-site controls at j = 1/4. Other S suffixes give 100j.

{primary}
N0 includes the known analytic hourglass even though it is stronger than the tetrahedron. N1 indicates an exact rational replay that improves the elementary reference, without a verified prior rational package for that case in the search. For J rows the reference combines a tetrahedron with independent second-neighbor bonds.

This elementary J reference is deliberately weak, so the large L − Anderson entries for J10 and J25 overstate the progress; the informative comparison for all B and J rows is the same-suite hourglass replay in the "Also verified" table below (gains between 0.000105 and 0.077501 per spin).

Kránitz and Penc print optimized further-neighbor values only on the J₂ = J₃b line, which is a different Hamiltonian. For S rows it is the six-arm star at zero and the weighted face at positive j. Stronger Anderson constructions can exist. The [ledger](PRIOR_ART_3D_MAGNETS.md) derives each one.

In spin units both the pyrochlore tetrahedron and hyperkagome triangle have energy **−1/4 per bond**. Dividing their local minima by the number of sites in the isolated motif would instead give a different normalization.

### Motif key

- Pyrochlore uses one tetrahedron (`tet`), two sharing a vertex (`hour`), or a central tetrahedron with two neighbors on distinct corners (`tree`). The 12-site loop is `hex012`.

- Hyperkagome uses a triangle (`tri`), one triangle with three neighbors (`wind`), or two sharing a vertex with four further triangles (`branch`). The decagon is `loop`. Adding one triangle on each of two opposite edges gives `loop05`.

- Simple cubic uses a square, star, cube, 3 × 2 × 2 double cube (`box`), and the union of two six-arm stars at adjacent centers (`twins`).

- FCC uses a tetrahedron, octahedron (`oct`), subdivided tetrahedron (`pyr`), the even-parity sites of a 4 × 3 × 2 box (`prism`) and a center with its full cuboctahedral neighbor shell (`shell`).

### Gains over smaller or competing clusters

{deltas}
Each row below is another complete proof of the same physical problem in the indicated file. Each competes independently with the primary result. Their energies are never added. In particular, the two hyperkagome rings are **weaker than the triangle**. Their extra sites do not compensate for the loss of shared triangles. At j = 0 a simple-cubic star beats the cube and double cube.

{secondary}
The uniform 12-site pyrochlore ring is short of the published 16-site cactus center by {fmt(F("-0.560048")-qlower("P12"))} and the 18-site crown center by {fmt(F("-0.549832")-qlower("P12"))}. These differences use the reported decimal centers of [Kránitz and Penc, Eqs. (64), (68)](https://arxiv.org/pdf/2601.07800).

The 12-site construction fills three successive edges of an actual hexagon with tetrahedra. The other three edges close the ring. It does not contain all six tetrahedra of the 18-site motif.

## Numerical comparisons

Each difference C − L subtracts the certified lower bound from a reported central decimal or rounded graph reading in the same units. Their physical precision is limited by the underlying methods. None enters a certificate.

[Source locations, uncertainties and plot extraction](PRIOR_ART_3D_MAGNETS.md) distinguish measured variational energies from fits, linked-cluster series, entropy estimates and coupled cluster (CCM). C is not a certified upper endpoint.

No comparable bulk point value was verified for B02, B05, B08, Jm25, J10 or J25. For those six the first table gives independently proved trial energies.

{comparison}
## Why the bounds apply to the infinite model

### Geometry and weights

Use integer Cartesian coordinates and translations by the side of a conventional cubic cell. Write T for the four triples 000, 011, 101 and 110. FCC uses T modulo 2, pyrochlore uses 2T + T modulo 4 (all 16 sums), simple cubic uses the origin modulo 1, and hyperkagome uses the twelve sites in the [coordinate reference](https://arxiv.org/pdf/2507.20662).

Squared NN distances are 2 except on simple cubic, where the value is 1. Squared J₂ distances are 6 on pyrochlore and 2 on simple cubic. A pyrochlore A edge stays inside the same even-origin box of side 2. The other NN edges are B. Coordination is checked from distances at every basis site, including the zero-coupling shell.

| Lattice | Conventional cells | Spins | Bonds tested including inactive shells | Images per cell |
|---|---|---|---|---|
| Pyrochlore | 4³ | 1024 | 1536 A, 1536 B, 6144 J₂ | 192, or 96 for breathing |
| Hyperkagome | 4³ | 768 | 1536 | 24 |
| Simple cubic | 6³ | 216 | 648 NN, 1296 J₂ | 48 |
| FCC | 6³ | 864 | 5184 | 192 |

For each motif K the verifier enumerates signed axis permutations and basis shifts preserving the crystal, with exchange type preserved for breathing. If the cell has b spins and g such maps, each image has positive multiplier b/g.

For every unordered infinite bond, the verifier accumulates the coefficients in these images modulo cell translations while retaining the **full displacement**. This equals the independently enumerated target coupling. It also expands these sums at every periodic translation and compares every pair with an independent minimum-image distance scan.

Consequently the translation sum of (b/g)K over all images is H, with exactly one effective K per spin. Signed edge coefficients inside K are permitted. A local inequality K ≥ L I gives H/N ≥ L on compatible large tori and in the bulk limit, because open boundaries change only a vanishing fraction of finite-range terms.

### Search and PSD proof

The optimization is a restricted dual of a local consistency relaxation. Maximize L over edge weights subject to the covering equations and K − L I positive semidefinite. Equivalent edges can exchange weight because one may average over lattice symmetries as well as translations.

Only pair terms are varied. No full hierarchy of locally consistent many-site reduced density matrices is solved. The optional CPU search uses spectra of linear combinations of basis operators and adds the linear constraints from low-energy eigenvectors to a SciPy linear program.

Orbit weights are rounded and the covering equalities repaired exactly. Search tolerances and approximate eigenvectors supply no part of the proof. No proof of optimality of the weight choices is intended.

The verifier rebuilds 4 Sᵢ·Sⱼ with diagonal +1 on equal bits, −1 on opposite bits and exchange amplitude 2 on opposite bits. This is 2 Swap − I and commutes with global SU(2). Each spin multiplet contains the minimal absolute magnetization, so checking all states with floor(n/2) up spins suffices even for signed couplings.

The seven-spin matrix represents a 128-state system through a 35-state sector. Commuting site involutions and, for even n, bit complement yield integer character columns. Disjoint supports across configuration orbits and explicit local Gram checks give positive diagonal PᵀP.

Additional involutions can split a block when they permute its columns with signs. Each replacement pair has disjoint support and equal norms before taking the sum and difference. Full dimensions, symmetry, and the residual of every transformed column are checked.

Each proof regenerates every LDLᵀ entry. With positive common denominator m, the current integer matrix A represents the active Schur complement A/(m d), starting at d = 1. A positive pivot p gives the true diagonal p/(m d) and lower multipliers Aᵢₖ/p. Every trailing entry is reconstructed by exact division of (p Aᵢⱼ − Aᵢₖ Aₖⱼ) by d, then d becomes p.

This entrywise identity is the rank-one LDLᵀ update in reverse as well. At a zero pivot the remaining row must vanish and the unit column is used. A negative pivot, remainder or off-block residual fails. Thus the tested factorization is for Pᵀ(K − L I)P including the column norms.

Instead of storing large dense fractions, a block records explicit sample L and D entries when present, dimensions, nullity, a digest of the integer columns and a digest of every integer pivot row in order. PSD follows from the replayed arithmetic even without digest security.

### Independent upper endpoints

- Pyrochlore uses a periodic 8 × 8 × 12 coordinate box containing 32 disjoint hexagons. Exact set coverage is checked modulo these periods. The trial has 20 integer amplitudes per ring in increasing order of six-bit masks of weight three.

- Spin reversal changes their sign. Fixed magnetization and this reversal give zero one-point functions. The verifier computes every intra-ring exchange, including J₂ chords when present. Inter-ring expectations vanish. The construction follows the bare-hexagon strategy of [Schäfer et al.](https://arxiv.org/pdf/2210.07235) with our own integer states. It omits their dressing.

- Hyperkagome uses a periodic nearest-neighbor singlet matching. Simple cubic and FCC use periodically matched dimers with amplitudes 1 and −t in the two antiparallel configurations, oriented by Néel, stripe or type-I order.

- The internal expectation is −1/4 − t/(1+t²), and the moment has magnitude (1−t²)/(2(1+t²)). The checker confirms the involution, geometry and periodic signs and sums all inter-dimer terms by factorization. These are trial states of the infinite crystal.

- Every lower endpoint is compared to its trial endpoint exactly. This is a useful independent consistency test. The covering and PSD proofs are essential because a sandwich alone cannot rule out every systematic error.

## Reproduction and limits

Run from this directory with system Python 3.10 or newer. The recorded runs used system Python 3.14.8 with GPU visibility disabled. Neither checker imports a third-party package.

The manifest covers the README, this report, the prior-art ledger, all JSON certificates, the builder, the rational recipes, both checkers, the report generator, the replay program and the receipt. A local checksum list detects changes against the supplied manifest and does not authenticate its publisher.

```sh
export CUDA_VISIBLE_DEVICES=""
sha256sum -c SHA256SUMS
python3 -I -B verify_3d_magnets.py
python3 -I -B mutate_3d_magnets.py
python3 -I -B replay_3d_magnets.py
```

[R4.json](R4.json) records exit codes, stderr lengths, stdout hashes and the parsed canonical output. The replay program compares raw stdout bytes separately for each program under isolated, optimized and warnings-as-errors modes.

The mutation suite targets parser and integrity boundaries separately from semantic verification. In particular, it changes actual basis columns at the Gram gate and raises 17 shifts by 1/1000000, including exactly saturated controls. The 688 distinct tests must all fail at the specified gates. Successful mutations cannot be excused as rounding.

For a deterministic rebuild, run `python3 -I -B generate_3d_magnets.py` using the included [rational weights](recipes.json). To repeat the optional floating search in a separate working copy, run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B generate_3d_magnets.py --search` with NumPy and SciPy installed.

This overwrites the recipes and numerical results may vary. Regenerate certificates, regenerate this report with `python3 -I -B report_3d_magnets.py` and use `python3 -I -B replay_3d_magnets.py --seal` only when intentionally replacing the evidence. The default replay is read-only.
"""
    (ROOT/"REPORT.md").write_text(text,encoding="utf-8")


if __name__=="__main__":
    run()
