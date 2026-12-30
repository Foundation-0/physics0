# Half-filled 2D Hubbard model: exact rational bounds across the Mott crossover, U in [0, 12]

This study certifies exact rational lower bounds on the energy per site of the
repulsive Hubbard model on the infinite square lattice (nearest-neighbour
hopping t = 1, one electron per site) at U = 2, 4, 6, 8 and 12. It also gives
a continuous piecewise-linear lower curve for every U in [0, 12] and brackets
on the double occupancy at the five positive couplings.

Fourteen certificate files ship here. A short verifier re-checks each one from
the anticommutation relations upwards, using exact integer and rational
arithmetic only. No floating-point number is trusted anywhere. No proof
assistant was used for this study; it extends the U = 8 study of PR #38, which
carries the proof-assistant verification for its own certificates.

## Results

Energy per site e_std(U). Each row is an exact rational lower bound; the
decimal column is a strict downward rounding of the fraction, so the inequality
with the decimal also holds.

| U | exact lower bound on e_std(U) | decimal (rounded down) | Han K = 7 | AFQMC center |
|---|---|---|---|---|
| 2 | -1456482737212002632486617/1208925819614629174706176 | -1.204774282739935 | -1.221 | -1.1763 |
| 4 | -1087595618222593003201429/1208925819614629174706176 | -0.899638009691354 | -0.913 | -0.8603 |
| 6 | -209318196282376467112217/302231454903657293676544 | -0.692575815277405 | -0.705 | -0.6568 |
| 8 | -669497305724815777794505/1208925819614629174706176 | -0.553795191452055 | -0.565 | -0.5247 |
| 12 | -467218082995978437538481/1208925819614629174706176 | -0.386473740088465 | none | -0.3693 |

At U = 0 the free-fermion value e_std(0) = -16/pi^2 is bounded below by the
exact rational -16000000000000000000000000000000/9869604401089357120529513782849
(decimal rounded down: -1.621138938277405), proved from pi > 3141592653589793/10^15
via Machin's formula.

Because e_std(U) is an infimum of functions affine in U it is concave, so the
chords between certified points lower-bound every U in between. The full
piecewise-linear curve on [0, 12], its exact rational form, and the rounding
caveats at the knots are in REPORT.md.

Double occupancy D = <n_up n_dn> at a coupling U is bracketed from the energy
bounds at two other couplings. Both the unconditional brackets (antiferromagnetic
Slater upper bounds) and the brackets conditional on the published AFQMC
energies plus two standard errors are tabulated in REPORT.md, for translation-invariant
half-filled ground-state energy minimizers on the infinite lattice.

## Scope, stated precisely

- The five positive-U energy bounds hold for every half-filled
  translation-invariant CAR state on the infinite lattice Z^2, and for the
  spatial average on any periodic L x L torus with L at least 21, 13, 11, 9, 9
  at U = 2, 4, 6, 8, 12 respectively. Each positive-to-positive concavity chord
  uses the side cutoffs of both of its endpoints.

- The continuous lower curve on [0, 12] is stated on the infinite lattice Z^2
  only, because its U = 0 anchor -16/pi^2 is an infinite-lattice value. It does
  not hold on arbitrary finite tori: on the odd 21 x 21 periodic torus the free
  energy per site satisfies e_21(0) < -1.6228 < -16/pi^2, and the same trial
  state sits below the first chord at U = 1/100.

- Continuity holds for the exact rational piecewise-linear interpolant. The
  printed downward-rounded decimals have tiny rounding steps at the knots (at
  U = 2 the left piece prints -1.204774285 and the right piece -1.204774283);
  both printed values are strictly valid lower bounds.

- The double-occupancy brackets hold for translation-invariant half-filled
  ground-state energy minimizers on Z^2, not for arbitrary translation-invariant
  half-filled states (the fully polarized product state has D = 0 and an
  empty/doubly-occupied checkerboard mixture has D = 1/2). The AFQMC-conditional
  brackets assume e_std(U) <= E_AFQMC(U) + 2 sigma.

- Ground-state stationarity is proved directly for CAR systems (a periodic
  array of disjoint-support number-conserving exp(i t X) automorphisms,
  averaged over one period; see Araki and Moriya, arXiv:math-ph/0211016 for the
  CAR equilibrium framework). Zero stationarity rows enter the five energy
  certificates; they appear only in the nine offset certificates.

## Files

- `cert_u{2,4,6,8,12}.json.gz`: the five energy certificates.

- `cert_docc_u{2,4,6,8,12}_v*.json.gz`: the nine offset (stationarity) certificates.

- `verify_mott_curve.py`: the primary exact rational verifier (standard library only).

- `ed_sanity.py`: exact small-cluster check of the particle-hole U/4 shift.

- `REPORT.md`: full statements, exact fraction tables, comparisons, receipts.

- `SHA256SUMS`: SHA-256 of every file in this directory.

## Verification

Run from this directory, on CPU only:

```bash
export CUDA_VISIBLE_DEVICES=""
python3 -I -B verify_mott_curve.py
python3 -I -B ed_sanity.py
```

Both scripts were run under `python3 -I -B`, `python3 -I -O -B` and
`python3 -I -B -W error`; all three modes produced byte-identical stdout
(digests in REPORT.md).

The primary verifier rejects 1196 of 1196 deliberate mutations. An independent
verifier that shares no code with it re-derived all 14 rational bounds, all 210
positive-semidefinite Gram blocks and all 20173 positive pivots, and rejected
209 of 209 of its own adversarial mutations.

## References

- Xizhi Han, Quantum Many-body Bootstrap, arXiv:2006.06002v2, Tables 2 and 3.
- LeBlanc et al., Phys. Rev. X 5, 041041 (2015), AFQMC energies and double occupancies.
- Qin, Shi and Zhang, arXiv:1605.09421 (2016).
- Araki and Moriya, arXiv:math-ph/0211016 (CAR equilibrium framework).
