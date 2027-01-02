# Exact Arithmetic Study: Extremal Erdos-Ulam 1183(i), Minimal Non-Ramanujan PG(2,q), 2-WL-Blind Non-Abelian Q_8-CFI, and Maximal 10D Sp(2)/Sp(4,R) Zero-Inversion Cayley

All claims in this directory are certified by `verify_erdos1183_pg2q_min_2wl_nonabelian_sp2.py`, a pure-stdlib exact-arithmetic verifier (Python `int` and `fractions.Fraction` only: zero floats, zero float calls, zero int true division, zero bare asserts). Running it in three modes:

```
python3 -I -B       verify_erdos1183_pg2q_min_2wl_nonabelian_sp2.py
python3 -I -O -B    verify_erdos1183_pg2q_min_2wl_nonabelian_sp2.py
python3 -I -B -W error verify_erdos1183_pg2q_min_2wl_nonabelian_sp2.py
```

produces byte-identical `results.json` (SHA256 `7a4c1cbe44ba96544a4856d65223184f028c65bdf87a60e9fca5c7a5b485f0fa`) with 10/10 checks PASS and 11/11 adversarial traps PASS. See `SHA256SUMS.txt` for file hashes.

## Discovery 1: Extremal Erdos-Ulam 1183(i) witness and exact small-n phase transition

- An explicit 113-bit anti-periodic 2-coloring `c(x+113) = 1 - c(x)` (full period 226) achieves the exact Van der Waerden optimum `max_mono_AP = 5` (zero monochromatic 6-APs) on `[0,1024]` (1025 elements) and all the way to `[0,1129]` (1130 = 5 * 226 elements), matching the optimum since `W(2,5) = 178 < 1025 < W(2,6) = 1132`, and improving the Legendre-symbol construction (max_mono_AP 8) by an antichain factor of 8x (128 vs 16). At n = 1130 the periodic boundary triggers the 6-AP `(0, 226, 0, 6)`, proving sharpness.
- Seven genuinely non-automatic, non-periodic infinite sequences on `[0,1024]` with exact integer `max_mono_AP`: Liouville parity 15, cubic Beatty `floor(n^3 sqrt(2)) mod 2` 17, Cobham mixed base-2/3 19, quadratic Beatty `sqrt(3)` 25, quadratic Beatty `sqrt(2)` 43 (driven by the exact Pell resonance `2*13^4 - 239^2 = 1`), odd-prime Toeplitz 171, prime indicator 511.
- Exact exhaustive small-n evaluation proves `g(1..10) = [2,3,4,5,6,7,8,9,10,11]` and the first strict excess `g(11) = 13 > 12` (0/2048 colorings achieve 12), plus exact `P_w(n) = n + 2` witnesses for n = 12..16.

## Discovery 2: Minimal non-Ramanujan complete arc prime lowered to q = 23

- Segre half-conic complete `(q+3)/2`-arcs violate the mean-degree Feng-Li benchmark `R_FL(mu)` via exact integer centered Rayleigh quotients at `q = 23` (`k = 13`, quotient `20625919/1617856`, +1.20 margin), `q = 29` (`k = 16`), `q = 31` (`k = 17`), `q = 37` (`k = 20`), `q = 41` (`k = 22`), and `q = 43` (`k = 16` witness `1911076/86471`), lowering the first non-Ramanujan prime obstruction from 43 down to 23.
- At `q = 19` (`k = 11`), exact-Z Bareiss Sylvester certification (54/54 positive pivots) proves `43/4 < lambda_2(W_K) < 431/40 < R_FL(mu)`, i.e. PG(2,19) stays strictly below the benchmark; the tight lower bound `43/4` is rejected at pivot 53.

## Discovery 3: First 0-pin 2-WL-blind, cospectral, rank-blind non-abelian Q_8-CFI pair on K_4

- The untwisted `(+1,+1,+1,+1)` and central-commutator-twisted `(+1,+1,+1,-1)` compact `Q_8`-CFI graphs on `K_4` (`N = 256`, 24-regular, `-1 = [i,j]` in `Z(Q_8) = [Q_8,Q_8]`) share: identical 0-pin 2-WL (5-class coherent configuration with the full `5x5x5` Bose-Mesner intersection tensor `p_{ab}^c` equal), identical `Tr(A^1..8) = [0, 6144, 12288, 688128, 7864320, 213909504, 4580179968, 111534931968]`, and identical `GF(2,3,5,7)` adjacency ranks `[64, 87, 88, 88]`.
- Seven explicitly verified automorphisms collapse all 256 vertices of each graph into 2 orbits (`64 + 192`), and exact 1-pin 2-WL (3-WL) separates the pair across those orbits: `{(26,65): 64, (26,76): 192}` vs `{(26,73): 64, (26,76): 192}`. Traps certify 0/131072 Albert isotopies cannot undo the twist, and the plain `N = 32` voltage cover fails 0-pin 2-WL in round 1.

## Discovery 4: Maximal 10D cubic-free Cayley theorem for sp(2) and sp(4,R)

- Both `sp(2) ~= so(5) subset su(4)` and `sp(4,R) ~= so(2,3) subset su(2,2)` have `10/10` rank, `45/45` Lie brackets, and `220/220` zero symmetric cubic traces `Tr(T_a {T_b, T_c}) = 0`, with strict maximality (`[15]*5`) in `su(4)` and `su(2,2)`. This uniquely maximizes the cubic-free dimension in `su(4)`: `so(4)` (dim 6, 56/56 zero) is also cubic-free but smaller, while `s(u(3)+u(1))` (dim 9) and `s(u(2)+u(2))` (dim 7) fail.
- The cubic-free property yields the exact zero-inversion rational Cayley map (zero matrix inversions):

  `U(X) = ((1 + c_2 - c_4) I + 2(1 + c_2) X + 2 X^2 + 2 X^3) / (1 + c_2 + c_4)`

  with `c_2 = -Tr(X^2)/2 >= 0` and `c_4 = det(X) >= 0`, so the denominator satisfies `denom >= 1` unconditionally on compact `Sp(2)`: the map is pole-free, unitary (`U^dag U = I`), J-symplectic (`U^T J U = J`), determinant 1, and preserves spinor norms exactly over 10 steps. Traps show the non-compact `sp(4,R)` boost hits the exact pole `1 + c_2 + c_4 = 0` (compactness is essential) and that the formula fails whenever `Tr(X^3) != 0` (the cubic term is required).

## Files

- `verify_erdos1183_pg2q_min_2wl_nonabelian_sp2.py`: the exact-arithmetic verifier (10 checks C01-C10, 11 adversarial traps T01-T11).
- `results.json`: canonical output, byte-identical across the three run modes above.
- `SHA256SUMS.txt`: SHA256 hashes of the files in this directory.
