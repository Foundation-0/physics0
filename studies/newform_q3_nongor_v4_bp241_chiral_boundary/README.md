# Pure-newform q = 3 non-Gorenstein Hecke algebras, V_4 Fricke parity on B_193..B_241, and exact chiral CFI boundaries

This study ships one self-contained, CPU-only verifier and its certified output. The verifier uses only Python standard library integer and `Fraction` arithmetic, runs three interpreter modes to a byte-identical `results.json`, and passes `10/10` checks plus `11/11` adversarial traps.

| File | Purpose |
|---|---|
| `verify_newform_oddq_nongor_p9mod16_dvr_b193_proof_chiral_45reg.py` | Exact verifier (10 checks, 11 adversarial traps) |
| `results.json` | Certified output, sha256 `e5aea65ffaddc6b206902a01f343213d5019a724c74a9d1e9a73b73736af5a57` |
| `DISCOVERY_MAP.md` | Claim-by-claim map of the certified results |
| `README.md` | This summary and reproduction instructions |

## Pillar 1: pure-newform q = 3 non-Gorenstein rings, the Raynaud barrier, and the p = 9 mod 16 DVR dichotomy

- Saturated newform Hecke algebras mod 3 are certified non-Gorenstein (double centralizer closed) at `N = 1267 = 7*181` (`d_new = 91`, `dim = 5`, `cot = 3`, `socle = 3`) and at `N = 1387 = 19*73` (`d_new = 109`, `dim = 7`, `cot = 2`, `socle = 2`).
- Contrasts: the oldform levels `133`, `247`, `182` collapse on the new subspace (socle 1 or 0); `N = 1339 = 13*103` is Gorenstein (`dim = 7`, `cot = 2`, `socle = 1`); and 12 smaller levels all have socle 1.
- Prime-level rigidity at `q = 3`: `0/92` non-Eisenstein weight-2 Hecke rings over `F_3` for `11 <= p <= 503`, and `0` hits over `F_9` for `p <= 199`. This matches the Mazur-Ribet-Raynaud condition `e = 1 < q - 1` for odd `q >= 3`. At `q = 2`, where `e = 1 = q - 1`, the prime `p = 431` gives a 4-dimensional `m^2 = 0` ring (`cot = 3`, `socle = 3`), so the barrier is sharp in `q`.
- DVR dichotomy at `q = 2` for Eisenstein ideals of prime level `p = 1 mod 8` with `8 | h(-4p)`: all `15` tested `p = 9 mod 16` primes (`41, 137, 313, 409, 457, 521, 569, 761, 809, 857, 953, 1129, 1321, 1657, 2137`) are true DVRs, `15/15`. The `p = 2137` trap refines from `fR = [4, 3]` at `ell <= 13` to a rank-7 DVR at `ell <= 29`, so shallow ell-adic probes misclassify it. Every tested `p = 1 mod 16` prime (`113, 257, 593, 1201`) fails DVR by the `Z/4Z` quotient obstruction.

## Pillar 2: universal V_4 Fricke parity theorem and zero-hit quaternion algebras

- Theorem (proved algebraically in the verifier): on every Fricke-fixed maximal order `O_i` of `B_p` with `p = 1 mod 4`, the Klein four-group `V_4 = <-1, conj(pi)>` with `N(pi) = 4p` splits Gross lattice points into 4-orbits off `Z*pi union L_perp`, 2-orbits inside `L_perp`, and exactly 2 fixed points at `n = 4p s^2`. Hence `r_i(n) == R_{L_perp,i}(n) + 2 * 1_{n = 4p s^2} (mod 4)` for all `n`.
- Certified with `0` mod-4 mismatches across all `13` Fricke-fixed maximal orders of the definite quaternion algebras `B_193` (2 orders), `B_229` (5 orders), and `B_241` (6 orders).
- Zero-hit census for `|D| <= 60000`: on `B_193`, `825/868` exact `16 || h` candidates are `L_perp`-blocked; the `43` unblocked discriminants are flat mod 8 (`{0: 21, 4: 22}`) with `0` global hits (closest near miss `d = 10963`). On `B_229`, `91/91` candidates are `L_perp`-blocked with `0` hits. On `B_241`, of `1598` candidates, `424` are parity-blocked and `543/543` remainder are `L_perp`-blocked, with `0` hits.

## Pillar 3: chiral CFI separation, K_{4,4} uniqueness, and the exact (d, |H|) mixing boundary

- `MixCubic_{4m}` oscillates by parity for `m = 3..8`: zero cross-class minimal modulators at odd `m = 5, 7`, nonzero at even `m = 4, 6, 8`.
- Live `MixCubic_20` (80-vertex CFI) under the bare `(NOR, ;)` semantics certifies Aut-mixing with `k*_{0->1} = 4` versus `k*_{1->0} = 3`, so `Delta = 1`, with `10/10` twin-pair matching closures.
- Zero cross-class minimal modulators do not force `Delta > 0`: a 16-vertex cubic graph of four `K_{2,2}` squares has `0/8` twin-pair matching closures, fails `phi_WL2`, and gives `Delta = 0`.
- On 4-regular graphs, `K_{4,4}-2e+v` (9 vertices) and `A_10v_closedC4` (10 vertices) pass `phi_WL2` yet fail `phi_Aut`, giving `Delta = 0`. Among `C_m[E_2]` for `m = 3..12`, `K_{4,4}` is the unique graph with gap `> 0`.
- Regular base-gadget mixing obeys the exact boundary `(d - 2) * |H| <= d`, which restricts regular chiral CFI to `(d, |H|)` in `{(3, 2), (3, 3), (4, 2)}`. Verified directly on 5-regular `Z_2`-CFI (including the `k = 4, s = 2` trap `G_5_s2`) and on `K_{3,3}` H-CFI across `Z_3`, `Z_4`, `S_3`, and `Q_8`.

## Reproduction

Run from this directory with Python 3.10 or later. The verifier rewrites `results.json` next to itself, so run it in a writable copy when comparing digests.

```sh
python3 -I -B verify_newform_oddq_nongor_p9mod16_dvr_b193_proof_chiral_45reg.py
python3 -I -O -B verify_newform_oddq_nongor_p9mod16_dvr_b193_proof_chiral_45reg.py
python3 -I -B -W error verify_newform_oddq_nongor_p9mod16_dvr_b193_proof_chiral_45reg.py
```

All three modes print `CHECKS: 10/10 PASS | TRAPS: 11/11 PASS | ALL_PASS=True` and produce a byte-identical `results.json` with sha256 `e5aea65ffaddc6b206902a01f343213d5019a724c74a9d1e9a73b73736af5a57`. Exit code is `0` on full pass and `1` otherwise.

## Scope notes

- All arithmetic is exact (`int` and `Fraction` only, no floats), CPU-only, and standard-library only; there are no external dependencies, random seeds, or network access.
- The non-Gorenstein, DVR, parity, and CFI certifications are exhaustive computations inside the stated bounds (levels and primes listed above, `|D| <= 60000` for the quaternion census, `m` and `p` ranges as stated). They are certificates for those finite domains, not proofs for all inputs; the `V_4` parity identity itself is proved algebraically for every Fricke-fixed order and then certified computationally on the 13 orders listed.
- The `11/11` adversarial trap suite re-derives key quantities under deliberately wrong hypotheses (for example the `p = 2137` shallow-ell trap and the 16-vertex zero-cross cubic) and confirms the verifier rejects each one.
