# Vacuum collapse and Newtonian operators: exact bare-operator study

This study extracts finite exact algebraic facts from eleven manuscripts on vacuum gravitational collapse and Newtonian N-body computation. Every claim is checked by integer and fraction arithmetic in a single Python verifier. No floats appear in any exact check.

The manuscripts make global claims about cosmic censorship failure and algorithmic randomness survival. Those claims are unverified. This study certifies only what can be proved finitely: polynomial identities, rational basin boundaries, 2-adic valuations, matrix fixed points, determinant factorisations, and combinatorial decoder tables.

## What is certified

The zero-jet restorer `h(t) = (4t^4 - t^16)/3` fixes 0 and 1 with vanishing derivative at both. Its real immediate basin of 1 is narrower than the Navier-Stokes restorer `f(t) = 3t^2 - 2t^3` by a factor exceeding 12.2, certified by the exact squared rational comparison `(61*177/12500)^2 = 116495609/156250000 < 3/4`. Over the 2-adics the ordering inverts: `v_2(h(1-2^k)-1) = 2k+5` against `v_2(f(1-2^k)-1) = 2k`, a gain of five bits per step.

An exact Sturm-theorem module counts roots over the rationals. The basin boundary polynomial `g(t) = 4t^3 - t^15 - 3` is squarefree with exactly two roots in `(0,1]`, and the fixed-point polynomial `h(t) - t` has exactly three roots in `[0,1]`. The immediate-basin chain is machine-certified end to end.

The skew projector `P_s = [[1,s],[0,0]]` is idempotent and fixed by both `f` and `h` for arbitrarily large `s`. Zero-jet scalar restorers cannot see cross-block projector tilt.

On the Newtonian side, clean-scratch XOR `(x,b,0) -> (x,b^f(x),0)` is a bijection on clean inputs but a strictly weaker certificate than dirty-word catalytic restoration. The extension `U(x,b,s1,s2) = (x,b^x,s1,s2^s1)` satisfies the clean contract yet corrupts dirty scratch: `U(0,0,1,0) = (0,0,1,1)`.

The Prony-Hankel determinant factors exactly as `det H = (prod w_i b_i^2) prod_{i<j} (b_j-b_i)^2`. At identical determinant valuation `v_p(det) = 2k`, the Smith profile splits by weights: `(0,2k)` against `(k,k)`, a difference of `k` guaranteed digits.

## Boundaries

Every suite prints an explicit `NO_FORCED_LINK` line. The finite checks certify scalar and matrix algebra extracted from the manuscripts. They do not certify any PDE, general-relativistic, global-analytic, or computability-theoretic headline claim. Horizon formation and singularity concealment are distinct thresholds `B < C`; proving one says nothing about the other. Pointwise domination `P_m >= c M_m` does not imply remaining-mass domination; the counterexample ratio `(P-P_m)/(M-M_m) = 3*2^{-m} -> 0` is exact.

## Files

| File | Purpose |
|---|---|
| `VACUUM_COLLAPSE_AND_NEWTONIAN_OPERATORS.md` | Full study with paper:line citations |
| `RECURSIVE_WHY_PEEL_DEC31_OPERATORS.md` | False-bedrock sieve: nine chains where the obvious claim fails |
| `verify_vacuum_collapse_and_newtonian_operators.py` | Exact verifier, 170 checks across 9 suites |
| `SHA256SUMS.txt` | File hashes |

## Replay

Run from this directory with Python 3.10 or later.

```sh
python3 -I -B verify_vacuum_collapse_and_newtonian_operators.py
python3 -I -O -B verify_vacuum_collapse_and_newtonian_operators.py
python3 -I -B -W error verify_vacuum_collapse_and_newtonian_operators.py
sha256sum -c SHA256SUMS.txt
```

All three interpreter modes produce byte-identical stdout with zero stderr and exit code 0. The verifier uses only the Python standard library.
