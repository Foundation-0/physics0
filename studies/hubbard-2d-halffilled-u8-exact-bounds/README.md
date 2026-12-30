# Exact lower bounds for the half-filled 2D Hubbard model at U = 8

This study certifies exact rational lower bounds on the energy per site of the
Hubbard model on the infinite square lattice with nearest-neighbour hopping
t = 1, no diagonal hopping, on-site repulsion U = 8 and one electron per site
(n = 1). Every translation-invariant state obeys the bounds below.

Each bound comes with a certificate file that short verifiers re-check from
the anticommutation relations upwards, using exact integer and rational
arithmetic only. No floating-point number is trusted anywhere.

## Results

| witness | certificate | orbits (fermion + triplet) | e_std lower bound | decimal |
|---|---|---|---|---|
| A | `cert_halffilled_u8.json.gz` | 130 + 37 | -41933872420224234341557 / 75557863725914323419136 | -0.554990180404505525... |
| B | `cert_fF150.json.gz` | 150 + 39 | -669497305724815777794505 / 1208925819614629174706176 | -0.553795191452054757... |

The denominators are 2^76 and 2^80. With the particle-hole symmetric form of
the interaction, U (n_up - 1/2)(n_down - 1/2), the same certificates give
e_PH >= -193049599872052881179829 / 75557863725914323419136 = -2.554990180404505525...
(witness A) and e_PH >= -3087348944954074127206857 / 1208925819614629174706176
= -2.553795191452054757... (witness B). The two forms differ by exactly 2 per
site at n = 1.

For comparison, the numerical bootstrap of Xizhi Han, "Quantum Many-body
Bootstrap", arXiv:2006.06002 (2020), Table 2, reports -0.565 at level K = 7
for U = 8, n = 1, and AFQMC gives -0.5247(2) (LeBlanc et al., Phys. Rev. X 5,
041041). Witness A sits 0.010009819595 above the K = 7 value; witness B sits
0.011204808548 above it. Both remain below the AFQMC estimate, as a rigorous
lower bound must.

## Verification status

- Witness A is verified three ways. First, by a proof inside the Lean 4.37.1
  kernel (`lean/HalfFilledHubbardU8.lean` with the negative controls in
  `lean/Controls.lean`, checked with `lake build` and
  `lake env leanchecker --fresh`, exit code 0, axioms limited to
  `propext`, `Classical.choice` and `Quot.sound`).

- Second, by the primary exact rational verifier
  `verify_halffilled_hubbard.py`. Third, by an independent verifier that
  shares no code with it (`independent_audit/`).

- Witness B is verified by the independent exact rational verifier only
  (exact SOS plus a rigorous remainder allowance). It does not yet have a
  generated Lean proof.

Both verifiers were run three times under `python3 -I -B`,
`python3 -I -O -B` and `python3 -I -B -W error`; all three runs produced
byte-identical stdout.

The primary verifier rejects 80 of 80 deliberate mutations of witness A.
The independent verifier rejects 102 of 102 mutations across both
certificates.

## The certificate

For a list of site pairs D = {(i1,j1),...,(ip,jp)} define
E(D) = sum over spins of c+_{i1 s1} ... c+_{ip sp} c_{jp sp} ... c_{j1 s1}.
The operator basis uses orbits of the charged operators O = E(D) c_r and of
spin-triplet operators.

The triplet ordering matters: with the first pair marked (i,j) and the
remaining pairs forming D, the triplet is the sandwiched operator
T_ab = c+_{i a} E(D) c_{j b}, traceless in the spin indices a, b.
A literal left product E(D) c+_i sigma^a c_j is a different operator;
substituting it changes the density coefficient and breaks the recorded
cancellation.

A certificate stores integer lower-triangular matrices L with positive pivots
for the three sectors O+ O, O O+ and T+ T, split into the five irreducible
representations of the point group D4, together with multipliers of linear
(Pauli) identities, a scale and a density multiplier.

The verifier checks, from the anticommutation relations upwards, that the
Hamiltonian equals a sum of squares plus multiplier times identity plus a
remainder, after averaging over translations, D4 and the adjoint.

Because |<E(D)>| <= 2^p for an operator with p pairs, the remainder
contributes a rigorous allowance, and the bound follows in every
translation-invariant state with one electron per site.
Neither particle-hole symmetry nor spin rotation symmetry of the state
is assumed.

Every identity fits in a window of side 9, so the bounds hold verbatim on
every periodic L x L torus with L >= 9 and on the infinite lattice.

## Reproducing the checks

From this directory:

```
python3 -I -B verify_halffilled_hubbard.py
python3 -I -B independent_audit/run_r4.py
sha256sum -c SHA256SUMS
```

The first command verifies witness A and prints the exact bound, the window
size and the mutation results. The second runs the independent verifier, an
independent exact-diagonalisation check, a static replay of the Lean sources
and the mutation suite, each three times with byte-identical output, and
writes `independent_audit/R4.json`.

To check both certificates with the independent verifier alone:

```
python3 -I -B independent_audit/independent_exact_verifier.py \
    cert_halffilled_u8.json.gz cert_fF150.json.gz
```

The Lean sources in `lean/` build with Lean 4.37.1 (`lake build`) and import
only `Init`. `lean/Controls.lean` contains eight negative controls: each
corrupted statement evaluates to `false` in the kernel.

## Files

| path | contents |
|---|---|
| `cert_halffilled_u8.json.gz`, `cert_fF150.json.gz` | the two certificates |
| `verify_halffilled_hubbard.py` | primary exact verifier (witness A) |
| `ed_sanity.py` | exact-diagonalisation sanity checks on small clusters |
| `independent_audit/` | zero-shared-code verifier, ED check, static Lean replay and the R4 runner |
| `lean/` | Lean 4.37.1 sources for the kernel proof of witness A |
| `SHA256SUMS` | checksums of every file above |
