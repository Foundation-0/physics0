# Independent Exact-Arithmetic Audit 17

Executive summary of certified results and decisive repairs. All checks are
self-contained, exact-arithmetic (integer and rational only, no floats), and
reproduce byte-identically across three interpreter modes.

## Certified results

- **Exact distance `d_X = d_Z = 16`** for both `Z_24 x Z_4 [[192,20,16]]`
  (`BPT = 80/3 = 26.67`) and `D_4 x Z_12 [[192,16,16]]` (`BPT = 64/3 = 21.33`).
- **Dihedral check orbits refined to `[24,24,24,24]`** (four orbits of 24,
  replacing the coarse `[24,24,48]` partition).
- **Exact `p = 2089` prime-set dichotomy**: `v_3 >= 3` proved unconditionally
  for all `ell == 2 mod 3` via two explicit mod-3 congruent elliptic curves
  `(b,c) = (-214,-1153)` and `(-43,120)` plus the ray class group mod 3 of
  `Q(2089^{1/3})`. Meanwhile `ell = 163 == 1 mod 3` hits `v_3 = 2`,
  falsifying the unrestricted `9x` claim.
- **Recovery of a 3D mod-2 dihedral module** at `p = 2089` via
  `ker(T_2 - 1) cap ker(T_3 - 1)`.
- **Monogenic `S_16`/`S_14`**, wreaths `S_5 wr C_2` / `C_2 wr S_4`, and
  9-digit indices `103597411` / `182645809` certified.
- **`s_2(n) ^ s_3(n) mod 2` is 2-automatic** because `s_3(n) == n mod 2`
  identically (`3^i == 1 mod 2`), falsifying the universal non-automatic
  label on all seven sequences.
- **Mixed-block `64`-union antichain counterexample** on 226-periodic
  colorings, scoping the `128 -> 16` reduction to equal-size blocks only.
- **`N = 256` `Q_8`-CFI `125/125`** `p_{ab}^c` intersection counts, moments,
  ranks, and pinned split certified.
- **Compact `10D Sp(2)` Cayley formula** certified with traceless/invertible
  scope (dimension ten is maximal, unique up to conjugacy in the compact
  case).

## Decisive repairs (errata)

1. The Cayley determinant converse requires a **traceless domain** and
   **invertible `I - X`**; without the trace hypothesis the criterion fails.
2. The `128 -> 16` antichain reduction holds **only for equal-size blocks**;
   mixed-size blocks admit a 64-union monochromatic counterexample.
3. The unrestricted `9x` valuation claim at `p = 2089` is **false**:
   `ell = 163` achieves `v_3 = 2`.
4. `s_2(n) ^ s_3(n) mod 2` is **2-automatic**, not non-automatic.

## Reproduction

Run the verifier with any of these three flag sets; all produce byte-identical
stdout (4764 bytes, empty stderr, exit 0):

```
python3 -I -B       verify_certified_audit_bpt26_q8cfi256_sp2_pg2q23_wreath.py
python3 -I -O -B    verify_certified_audit_bpt26_q8cfi256_sp2_pg2q23_wreath.py
python3 -I -B -W error verify_certified_audit_bpt26_q8cfi256_sp2_pg2q23_wreath.py
```

Common stdout SHA256 across all three modes:

```
7e527a71eda865da3f80728e5e0a098f3477853420ff1416c29d2500123a9ae4
```

See `AUDIT_REPORT.md` for the full claim-by-claim verdict table and proofs.
See `SHA256SUMS.txt` for file integrity digests.
