# Exact-rational operators: conformal cosmology, S^2 director Pfaffian, Koide circulant, and MCTS/LUT efficiency

A single pure-stdlib Python program verifies, in exact rational arithmetic (`Fraction` and `int` only, zero float literals, zero bare `assert`s, zero third-party imports), a set of exact-operator claims drawn from four published sources: John Henry Watt's conformal-cyclic cosmology papers (Zenodo 20673868 and 21303757), Carlos Stein Brito's *The Singlet Universe*, the OpenWave Labs classical-field model collection, and Wenhao Chai's *GO Up and Down* study of small-network Go. Eight checks (`C01`..`C08`) and eight adversarial traps (`T01`..`T08`) all pass.

## Reproduce

From this directory, with Python 3.10 or later:

```sh
python3 -I -B verify_ccc_director_koide_lut.py
python3 -I -O -B verify_ccc_director_koide_lut.py
python3 -I -B -W error verify_ccc_director_koide_lut.py
```

Each run regenerates `results.json` in place, exits 0, and writes nothing to stderr. The three invocation modes produce byte-identical stdout.

Verification receipts (SHA-256):

| Artifact | SHA-256 |
| :--- | :--- |
| stdout, all 3 modes (byte-identical) | `be0d8c6e11e1cf62524c3cb99403aca357fd5760583e181cf6953d7f840c6597` |
| `results.json` | `fae1815e4899791374aa17388e5559c9d663e5b9f0daafbbdc6f799d3b69bad3` |
| canonical payload (printed as `PAYLOAD_SHA256_12`) | `6ed4fa126b69` (first 12 hex) |

Result: `8/8 PASS`, `8/8 TRAPS FIRED`, exit 0, 0 bytes stderr in all three modes.

## Results

### Conformal cosmology involution and Taub-NUT-dS unity no-go (`C01`, `C02`, `T01`, `T02`)

Under the reciprocal crossover `a_check = lam^2 / a_hat` on the conformal-time Friedmann equation `(a')^2 = A + 4 B_2 a + 4 K_2 a^2 + H_L^2 a^4`, the transport maps exactly onto a Friedmann equation with mapped coefficients, the charge `I = A * H_L^2` is invariant for every `lam`, and Lambda-inheritance fixes `lam^4 = A / H_L^2` into an exact fixed point: iterating the map 20 times returns the initial state (no-odometer theorem). Any barotropic fluid with equation of state `w` (conformal power `p = 1 - 3w`) maps to power `4 - p`, giving the exact universal involution `w + w_check = -2/3`: radiation `1/3` <-> cosmological constant `-1`, curvature `-1/3` self-dual, matter `0 -> -2/3` (a no-carry necessity, `T01`), stiff `+1 -> -5/3` phantom.

For Taub-NUT-dS at nut regularity `m = N + 4N^3` (Lambda = 3), the metric numerator factors exactly as `-(r - N)^2 (r^2 + 2Nr - 1 - 3N^2)` in `Q[r]` for all tested rational `N`. Misner regularity would require `16N^2(1 - k) = k^2`, impossible for all `k >= 1`; at `k = 1` the exact identity `(1 + 8N^2)^2 - 16N^2(1 + 4N^2) == 1` holds (`T02`), and for `k = 1..10` the gap equals `k^2 + 16N^2(k - 1) > 0`. In Planck units the Gibbons-Hawking erasure work satisfies the exact ratio `W / (rho_L * V_H) == 1` for all tested `H`, and the hollow-fossil threshold `r_s = 144 Mpc` separates focused (`127`) from hollow (`200`, `273`) injection fossils, so `r_G > 144 Mpc`.

### Swap circle, N = 4 SYM beta function, sextic Derrick stability, and the S^2 director Pfaffian no-go (`C03`, `C04`, `C07`, `C08`, `T03`..`T05`, `T08`)

The double-exponential scale tower `R_{k+1}/R_k = u^{2^k}` with `u = 4 sqrt(pi)/3` gives `n_2 = 128 pi^2 / 27`, certified in `[46.7891, 46.7894]` via a Machin rational enclosure of pi. The `9x9` swap operator `V(a) = I_9 - a (I_9 - P)` is unitary exactly on the Gaussian-rational circle `|a|^2 = Re(a)` (verified by direct `9x9` matrix products over `Q(i)` at four Pythagorean points); the real value `a = 3/10` breaks unitarity with defect `a^2 - a = -21/100` (`T03`). Spin weights certify the exact `N = 4` SYM one-loop sum `beta_0 = -11/3 + 8/3 + 1 = 0`, the `1024`-state charge-selection census yields exactly `168` allowed states (full tuple `(1024, 168, 856, 384, 48, 336, 640, 120, 520)`), and the Heisenberg exchange `P_12 = (1/2) I + 2 S_1 . S_2` is verified matrix-exact with singlet eigenvalue `-1` and triplet `+1`.

For 3D generalized Derrick scaling `E(lam) = I_0 lam^-3 + I_2 lam^-1 + I_4 lam + I_6 lam^3` with `I_0 = 2`, `I_2 = 5`: the pure scalar collapses (`E'(1) = -11 < 0`, `T04`), the Skyrme quartic equilibrates with curvature `E''(1) = 34`, and the covariant sextic `(dq . dq)^3` equilibrates with `E''(1) = 56 > 34`.

The topological core: for any `S^2` director field `n`, the emergent electromagnetic 2-form is the pullback `F = n*(omega_S2)`, which has rank at most 2 because `dim S^2 = 2 < 4`. Hence `Pf(F) = E . B == 0` and `det(F) == 0` identically, verified exactly on three non-axis rational Pythagorean-quadruple unit vectors with generic tangent vectors (all with non-null `E` and `B` individually). This proves why single-sector `S^2` director models fail `g ~= 2` (`T04`). A two-sector lift (as in `Sp(2)` with its three quaternionic structures) adds a second independent director: the summed field strength has `Pf = E . B = -5962/21 != 0` and `det = Pf^2 > 0` (`C08`), unlocking a nonzero magnetic moment. The Tri-Bimaximal PMNS matrix is exactly doubly stochastic with `sin^2(theta_12) = 1/3`, `sin^2(theta_23) = 1/2`, `sin^2(theta_13) = 0`, `J_CP = 0` (`T05`).

Both the Singlet (ch. 13) and OpenWave M5 anchoring use the same `3x3` `Z_3`-circulant Koide form `x_k = a + b cos(theta + 2 pi k / 3)`: the `sqrt(3)` terms cancel identically in both sums, giving `Q = 1/3 + b^2/(6a^2)`, so `Q = 2/3` if and only if `b^2 = 2 a^2` (verified at 12 exact rational phase/ratio combinations; off-cone values `b = 0` and `b^2 = a^2` give `Q = 1/3` and `1/2`, `T08`). Sensitivity exponents differ sharply across sources: a `+1%` shift in `u` moves `1/R_5` (exponent 31) by `-26.55%` and `M_W` (exponent 23) by `+25.72%`, while the Watt conserved charge `I` (exponent 1) moves by exactly `+1%`.

### MCTS efficiency decomposition and LUT parameter dominance (`C05`, `C06`, `T06`, `T07`)

The reported 9x9 compute reduction factorizes exactly as `105,645x = (2000/3 pass reduction) * (158.46x forward-pass reduction)`, with search reduction `200/3`. The compounding threshold is sharp: `(11/10)^120 < 10^5 < (11/10)^121` in exact rational arithmetic. MCTS tree reuse has exact geometric fixed point `rho = 5/8` (`6` new searches standing on `16` effective visits, amplification `8/3`, residual after 12 rounds exactly `16 * (5/8)^12`). At 6 searches, visit-count targets rank move A (`1/2`) above move B (`1/3`) although `Q_B = 70/100 > 56/100 = Q_A`; Q-value reweighting flips the ranking to B with expected-value gain `+31/950` (`T07`). On 19x19 the pass-compute efficiency decays (`23x -> 3x`, ratio `23/3`; total multiplier `1000x -> 140x`, ratio `50/7`, `T06`) while the search multiplier grows (`225/6 = 37.5x -> 330/6 = 55x`). The hidden lookup-table accounting is dominant: `3.55M` LUT parameters are `84.82%` (`710/837`) of the `4.185M` total, a `837/127 = 6.59x` multiplier over the `635K` core. The 9x9 to 19x19 extrapolation partitions `361 = 240` border `+ 121` interior tokens, and exactly `67,320 / 130,321 = 51.65%` of ordered 19x19 pairs exceed Chebyshev distance `8`, beyond the 9x9 horizon.

## Files

- `verify_ccc_director_koide_lut.py` - the verifier (pure stdlib: `fractions`, `hashlib`, `itertools`, `json`, `os`, `sys`).
- `results.json` - generated in place by any of the three commands above; byte-identical across modes.
- `README.md` - this summary.
