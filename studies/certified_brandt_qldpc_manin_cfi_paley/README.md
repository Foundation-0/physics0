# Certified four-pillar proof: Brandt-Hecke orders, quantum CSS codes, Manin symbols, CFI thresholds, and Ramanujan barbells

This study packages an independently certified mathematical proof report and a standalone zero-shared-code exact stdlib verifier covering four pillars of results in arithmetic geometry, quantum error correction, finite model theory, and spectral graph theory.

The standalone verifier, `verify_qldpc_manin_s5_s4_cfi_modtw2_km_certified.py`, uses only the Python standard library (`collections`, `fractions`, `functools`, `itertools`, `math`) with exact rational and integer arithmetic throughout. It reads no files, takes no arguments, and makes no network calls. The full proof report is in [CERTIFIED_PROOF_AND_AUDIT.md](CERTIFIED_PROOF_AND_AUDIT.md).

## The four certified pillars

### Pillar 1: Brandt-Hecke orders, quantum CSS codes, and exact girth-6 theorem (CERTIFIED_WITH_REPAIRS)

Independent derivation of definite quaternion Brandt orders through `p = 97`, decomposition of `B_73` (the `73a2` curve, 2-isogenous to `73a1`) and `B_97` (`C_3` from `Q(zeta_7)^+` plus `S_4` with discriminant 2777), exact three-matrix distinction (`W = diag(L/u_i)` vs Atkin-Lehner `U = B_p(p)` vs modular-symbol conjugation), exact distances of all five CSS codes including `B_73` `[[72,8,8,8]]`, `B_37` `w=6, girth=6` `[[72,4,8,8]]`, IBM `[[72,12,6,6]]`, `Paley(5)` `[[60,8,6,6]]`, and `Barbell` `[[60,12,4,4]]`, a sharp three-clause girth-6 criterion (noting `|G| >= 9` for genuine repeated edges), and the central-lift counterexample (`d = 106` while the scalar kernel has `d = 84`, proving the scalar ceiling requires a non-stabilizer surviving word).

Key repairs: the displayed 73a model is 73a2 (2-isogenous to 73a1); `B_71(71) = I` although `W != I`; a genuine repeated edge needs group order at least 9; the scalar ceiling needs a surviving non-stabilizer word.

### Pillar 2: Manin modular symbols and Gross-Waldspurger (CERTIFIED)

Independent exact-Q Manin modular-symbols certification of analytic rank `>= 10` at `(59, -2231)`, analytic rank `>= 8` at pure-prime `(47, -15199)`, and selective twin vanishing at `(71, -119)` and `(71, -287)` with polynomial labels fixed cleanly. The two twin cubic polynomials at level 71 have discriminant 257 and `S_3` closure; the earlier construction had swapped the generator labels.

### Pillar 3: Zero-counting CFI(G) threshold law (CERTIFIED_WITH_REPAIRS)

Certification of all cliques `CFI(K_m)` and all seven fixed-pin examples, the connected lower bound, named-fiber and uncolored proved classes, a disconnected cubic counterexample (`k* = 1` vs `mod_{tw<=2} = 3`), and the `K_{2,3}` `fvs = 1` correction.

Key repairs: unrestricted equality is false (disconnected counterexamples exist); `K_{2,3}` has feedback vertex number 1 (not 2); rebinding variables changes the answer even on connected cubic bases; the earlier two-pin orbit list for `K_6` was incomplete.

### Pillar 4: Symbolic Robin-Kalman commutation and infinite Paley / 15 Paulus Ramanujan barbells (CERTIFIED)

Symbolic identity for all `N >= 2` (with consistent `N = 1` extension), all Paley primes `p == 1 (mod 4)`, and independent from-scratch exhaustive classification and certification of all 15 Paulus `SRG(25, 12, 5, 6)` Ramanujan barbells. The precision theorem `(M + sI)K = (q - q^{-1})I` and commutation `[M, K] = [M, G] = 0` hold over `Q(q)`; removing the scalar shift breaks precision but never commutation.

## Verification

Run from this directory with Python 3.10 or later. All three modes must exit 0 with empty stderr and byte-identical stdout:

```sh
python3 -I -B verify_qldpc_manin_s5_s4_cfi_modtw2_km_certified.py
python3 -I -O -B verify_qldpc_manin_s5_s4_cfi_modtw2_km_certified.py
python3 -I -B -W error verify_qldpc_manin_s5_s4_cfi_modtw2_km_certified.py
```

Each run prints 147 lines ending with `PASS: exact finite certificates for the qualified statements`. The verifier uses only exact integer and rational arithmetic: no floats, no true division of integer literals, no `assert` statements (all guards remain active under `-O`).

| File | Purpose |
|---|---|
| `README.md` | This overview |
| `CERTIFIED_PROOF_AND_AUDIT.md` | Full four-pillar proof report with repairs and limits |
| `verify_qldpc_manin_s5_s4_cfi_modtw2_km_certified.py` | Standalone exact stdlib verifier (zero shared code) |
