# Certified Eichler 120, Heptic S_7 Field 101b, Redei-Eichler Divisibility, and Repaired Compact CFI

This directory contains a standalone, self-contained exact verifier and its full
independent audit report for four certified mathematical pillars. The verifier
uses exact integer, rational (`Fraction`), and finite-field arithmetic only:
zero floats, zero bare `assert` statements, no input files, no randomness, and
no imports beyond the Python standard library. Every check raises
`ArithmeticError` on failure, including under `python3 -O`.

## Contents

- `verify_o13_3_120_b101_s7_redei_irreducible_cfi_twins_certified.py` -- the
  standalone certified verifier (single file, no arguments).
- `AUDIT_REPORT.md` -- the full independent audit report, including all
  derivations, exact tables, qualifications, and the replay record.

## The four certified pillars

### Pillar 1: Composite Eichler orders and the non-abelian [[120,8,12,12]] qLDPC

- Proves the prime-level `Tr(U_p) >= 1` obstruction via Deuring class counts.
- Certifies loop-free composite Eichler orders `O(13,3)` (`N=39, h=4, Tr=0`),
  `O(13,5)` (`N=65`), and `O(13,7)` (`N=91`).
- Certifies exact `[[120,8,12,12]]` CSS parameters: `d_X = d_Z = 12`,
  per-matrix column weight 3, per-matrix girth 6.
- Proves that NO abelian bivariate-bicycle / generalized-bicycle presentation
  exists under full permutation equivalence, plus a sharp central-idempotent
  threshold.
- Notes that the two `C_3` matches (`n=90, 144`) are permutations of the
  specified abelian codes.

### Pillar 2: Heptic S_7 Hecke field 101b and quadratic twists

- Certifies from scratch the `B_{101,inf}` heptic Hecke field `101b`:
  `Gal = S_7` on the normal closure, index `64`, discriminant
  `D_K = 1,124,401,088 = 2^6 * 17,568,767`.
- Certifies Bass factors, exact signs, quadratic twist lists
  (`97a`/`109b`/`109c`, algebraic rank `>= 2` at `101a1` twisted by `-24`),
  and level `157` (`5D+7D`).

### Pillar 3: Irreducible Fricke-minus Redei-Eichler divisibility

- Certifies that a single Galois orbit in the Fricke-minus space suffices:
  `m_f` divisors `8`, `41`, `25` at levels `97`, `83`, `101`.
- Exhibits explicit orbitwise failure on both reducible controls (`p=113`,
  `p=73`).
- Certifies the full level-17 window (`0/64`, including `-3`) and both
  level-83 nearest-deviation minimizers.

### Pillar 4: Repaired compact-CFI twin collapse and pin bounds

- Certifies the repaired leaf-aware false-twin collapse characterization
  (the short iff requires minimum degree `>= 2`).
- Certifies the exact `K_{2,m}` parity law (`m >= 2`).
- Certifies the repaired 2-connected Dumbbell (a second link removes the cut
  vertices).
- Certifies exact pin costs and the 209-atom tie.

## Reproduce the 3-mode verification

Run from the repository root:

```sh
v=research/certified_eichler_120_heptic_s7_redei_cfi/verify_o13_3_120_b101_s7_redei_irreducible_cfi_twins_certified.py
python3 -I -B "$v" > /tmp/p124_m1.out
python3 -I -O -B "$v" > /tmp/p124_m2.out
python3 -I -B -W error "$v" > /tmp/p124_m3.out
sha256sum /tmp/p124_m1.out /tmp/p124_m2.out /tmp/p124_m3.out
```

All three modes exit 0 and produce byte-identical stdout (21,651 bytes) with
SHA-256:

```
6876d23e3654d34d8e58c807f458da81e4ed3081cec162d414090580f0430c96
```

## Qualifications and repairs found during independent audit

- Pillar 1: column weight is three per matrix and girth six is per matrix;
  both `C_3` matches are permutations of the specified abelian codes, so they
  give no independent new permutation classes.
- Pillar 2: `S_7` acts on the normal closure (the degree-seven field itself has
  trivial automorphism group); the higher-dimensional rank bounds are analytic
  lower bounds; at `101a` the twist by `-24` also has algebraic rank at least
  two.
- Pillar 3: Frobenius invariance alone does not imply divisibility; the full
  level-17 window includes `-3`; the level-83 nearest deviation has two
  minimizers.
- Pillar 4: the short iff needs a hypothesis such as minimum degree two; the
  specified Dumbbell has cut vertices and is repaired by adding a second link.

WEIGHTS=0: this directory contains no model weight files; it is pure exact
mathematical certification code and prose.
