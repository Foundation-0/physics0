# Numerical provenance

These scripts are optional. The shipped witness replays offline with
`python3 -I -B verify_kagome_exact.py` at the top level. No numerical dependencies,
upstream files or proposal logs are needed to verify it.

The proposal uses the 16-spin geometry, original compressed overlap data and starting
log proposal of jjoshua2 and collaborators as archived in
[open-math-agents commit d976b0a](https://github.com/lefttosolve2/open-math-agents/commit/d976b0a231cf08ae7b95e62f0f55e8519d516ae0).

The upstream source identifies earlier work with an AI coding assistant and a corrected
numerical checker. Credit for the initial solution belongs to that collaboration.

`LICENSE.seed` reproduces the
[upstream Apache 2.0 license](https://github.com/lefttosolve2/open-math-agents/blob/d976b0a231cf08ae7b95e62f0f55e8519d516ae0/LICENSE).
The data here have been decoded, the marginal log reoptimized, the normalization changed,
and the integer arrays and spectral proposals exported in a different format.

The code for the exact proof is independent of the upstream solver. The starting proof
structure and the spin-path and packed-arithmetic examples were developed for this
package. The optional star search uses a separate swap design.

## Reproducing a proposal

Run from the project root, with CPython 3.12 and NumPy, SciPy and threadpoolctl
available. The original versions were 3.12.16, 2.6.0, 1.18.1 and 3.8.0 respectively.

Put [this exact archived run.py](https://github.com/lefttosolve2/open-math-agents/blob/d976b0a231cf08ae7b95e62f0f55e8519d516ae0/evidence/physics/kagome-heisenberg-ground-state-energy/jjoshua2-2/run.py)
at `.work/seed.py`. The SHA-256 checked before the initial import is
`0d26434ae1b8b5004dc328e19223e6eb4e8802bdbb725f3b2bf0e70b2c07b5fd`.

The scratch directory must contain only trusted local proposal code and the pickles made
in this run. The exact verifier never unpickles anything.

```sh
export CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B search/prepare.py
python3 -B search/polish.py
python3 -B search/export.py .work/candidate final -0.44594225
python3 -I -B verify_kagome_exact.py .work/candidate
```

`prepare.py` uses up to four CPU BLAS threads. It decodes two overlap matrices, calls
the upstream exponent builder and uses its 23 single and four double precision steps.
The initial estimate for the direct, uncontracted trace test was −0.44600860506837386.

`polish.py` holds the two overlaps and inverse temperature fixed. Let
\(D=[L\otimes I+J]\), \(z=\log\operatorname{Tr}e^D\), \(M=\operatorname{Tr}_c e^{D-z}\).
Compute \(L'=\log M\) with eigenvalues clipped below \(10^{-6}\) times the largest
marginal eigenvalue.

Update \(L\leftarrow L+a(L'-L)+b(L-L_{\rm previous})\). Momentum is absent on the first
step. The 68 evaluations use step and momentum \((3.35,0.78)\) for 36, \((2.95,0.56)\)
for 12, then \((1,0)\) for 20. The final export uses the last evaluated input.

The diagnostic for an unshifted proposal is
\[
 -\big(z+\log\lambda_{\max}(e^{-L/2}M e^{-L/2})\big)/\beta.
\]
This follows by solving the partial-trace domination inequality for the scalar shift.
Avoid interpreting \(-z/\beta\) alone as a valid lower bound. The final diagnostic was
−0.44594104746978924.

Exponent clipping, the numerical eigensolver and its cutoffs only select candidates.
Signs, degenerate basis choices and last bits can change across installations. Keep any
regenerated proposal separate until its full integer check succeeds.

For the optional 12-spin handoff, `python3 -B search/star.py` writes `.work/star.json`.
It optimizes a smooth approximation of the lowest eigenvalue on the half-filled sector
in point-group bases.

To regenerate the JSON in a scratch copy, run
`python3 -I -B verify_handoff.py --generate`. This mode replaces the handoff. The default
mode only reads the supplied handoff. Its check covers the full computational basis with
bit-complement symmetry.
