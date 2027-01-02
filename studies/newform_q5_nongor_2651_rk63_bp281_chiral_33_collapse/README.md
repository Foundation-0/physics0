# Pure-newform q = 5 non-Gorenstein Hecke ring at N = 2651, with companion exact audits

All claims in this README are machine-checked by `verify_newform_q5_nongor_rk63_bp281_chiral_33_family.py` and recorded in `results.json` (`10/10` checks, `12/12` adversarial traps, `all_checks_passed = true`). `DISCOVERY_MAP.md` is the full discovery map. The verifier uses pure Python stdlib exact arithmetic (`int`/`Fraction` only, zero floats, zero external libraries).

## Files

- `verify_newform_q5_nongor_rk63_bp281_chiral_33_family.py`: standalone exact-arithmetic verifier (sha256 `3ad249da0a3fbe4181c54c1a0383aa61d331d5fb0f78c6e29941eaa88b528075`).
- `results.json`: machine-generated check output (sha256 `291b9a955c8a8e6a98c77cb373ae8421d8b8bb299907a6b143ce32858a062505`).
- `DISCOVERY_MAP.md`: discovery map with per-pillar status.
- `README.md`: this summary.

## Verified results

### 1. First pure-newform q = 5 non-Gorenstein Hecke ring

At `N = 2651 = 11 * 241` (mutual 5th-power reciprocity: `11^48 = 1 mod 241`, `241^2 = 1 mod 11`), the saturated newform Hecke ring mod 5 (`d_new = 201`) is certified non-Gorenstein: `fR = fL = [2, 2]`, `dim = 4`, `m^2 = 0`, cotangent dimension `3`, socle dimension `3` (basis `1, E_2, E_3, E_7`), verified across all `94` Sturm primes `<= 491` (bound `484`). Full level `2651` has `rk = 8` (`fR = [4, 3, 1]`). Contrasts: multiplicity-one failures at `N = 779` (`dim_W = 2`, `dim_ring = 1` across all `34` Sturm primes `<= 139`), `682`, and `1023` (`fR = [2, 1]`, `dim_ring = 2`), versus Gorenstein newforms at `341`, `451`, and `979`.

### 2. Prime-level weight-2 q = 3 non-Eisenstein rigidity

Scans give `0/101` hits over `F_3` on `509 <= p <= 1201`, plus `0` hits at both `Cl_3(-p)` 3-rank-2 primes `p = 3299` (`g = 275`, `h = 27`, `|Cl[3]| = 9`) and `p = 4027` (`g = 335`, `h = 9`, `|Cl[3]| = 9`), confirming Mazur-Ribet-Raynaud rigidity (`e = 1 < q - 1`).

### 3. q = 2 Eisenstein frontier

`p = 6329` (`9 mod 16`, `h(-4p) = 64`, `g = 527`) is a certified rank-31 DVR (generator `E_3`), while `p = 9521` (`1 mod 16`, `h(-4p) = 128`, `g = 793`) has a monogenic rank-63 chain (generator `E_11`; `E_2..E_7` stop at lengths `2, 3, 8, 1`) that fails DVR mod `4` (cross-checked on `593`, `1201`, `2137`).

### 4. B_193 unblocked audit, Eichler mass threshold, and V_4 parity

Across all `43` unblocked `16 || h` cases of `B_193` (`|D| <= 60000`), error-vector affine nullspaces match linear nullspaces mod `2` (dim `2` from `V_4`) and mod `3, 5, 7` (dim `1` from the mass sum), showing zero congruence obstruction; `d = 10963` achieves the minimal nonzero symmetric `L^2 = 16` (`12/16` orders exact; `d = 7051` gives `L^2 = 24`, `13/16` exact). Exact Eichler mass (`sum r_i/w_i = h`) and inert sign `(-d/p) = -1` certify global hits at `B_41` (`78`), `B_43` (`127`), `B_139` (`1447`, `g_- = 8`), and `B_157` (`31651`, `47987`), versus `0` hits `<= 60000` on `B_163`, `B_181`, `B_257`, `B_269`, `B_277`, `B_281`, and `B_313`. The `V_4 = <-1, conj(pi)>` mod-4 parity theorem is certified across all `32` Fricke-fixed orders (including `w = 6`) of `B_257` (`8`), `B_269` (`11`), `B_277` (`3`), and `B_281` (`10`).

### 5. (3, 3) cubic Z_3-CFI collapse and chiral gap necessity

Under simple regular bases with full ordered product-word H-CFI gadgets, the `(d, |H|) = (3, 3)` cubic `Z_3`-CFI regime collapses to `Delta = 0`: `Z_3-CFI(K_{3,3})` (`54v`) has `phi_Aut = True` yet mod `1` gives 1-pin separation, `Z_3-CFI(2 x K_{2,3})` (`90v`, mod `2`) passes `phi_WL2` yet fails `phi_Aut` and separates in 2 pins both ways (`0/15` matches), on (3, 4)-biregular `2 x K_{3,3}` (`9` min mods) and `K_{3,5}` (`3` min mods) zero min modulators hit degree-3 size `>= 3` open twin classes, and `Z_3-CFI(K_{4,4})` has strict gap `cn_same = [0, 9, 18]` vs `cn_diff = [12]`. Live bare `(NOR, ;)` on `MixCubic_12` (`48v`, mod `2`) and `MixCubic_16` (`64v`, mod `3`) proves `phi_Aut` alone fails without zero cross-class minimum modulators (`Delta = 0`). `MixCubic_36` (`m = 9`) extends parity oscillation with mod `5` and `0/1152` cross-class `5`-modulators.

## Reproduction

Run from this directory, on POSIX with Python 3:

```sh
python3 -I -B verify_newform_q5_nongor_rk63_bp281_chiral_33_family.py
python3 -I -O -B verify_newform_q5_nongor_rk63_bp281_chiral_33_family.py
python3 -I -B -W error verify_newform_q5_nongor_rk63_bp281_chiral_33_family.py
```

Per `DISCOVERY_MAP.md`, all three modes print `CHECKS: 10/10 PASS | TRAPS: 12/12 PASS | ALL_PASS=True`, rewrite `results.json` byte-identically (sha256 `291b9a95...` above), and emit `0 B` on stderr.
