# Kagome spin-1/2 Heisenberg antiferromagnet: 16-site exact lower bound

This study certifies an exact-arithmetic lower bound on the ground-state energy per site
e0 of the two-dimensional kagome spin-1/2 Heisenberg antiferromagnet with coupling
J = 1, where H is the sum of S_i . S_j over nearest-neighbour bonds:

**e0 >= -445942291/1000000000 = -0.445942291**

The bound holds for the infinite plane and for every periodic L x L rhombic torus with
L >= 6. The unrounded certified value is the exact rational
-2923371010466575/6555491752645368, floored outward to nine decimal places. It improves
on the 14-site exact certificate in [#32](https://github.com/Foundation-0/physics0/pull/32)
by +0.001923310.

The certificate binaries (about 170 MB) are not committed to git. They live in the
companion dataset
[ahrazzle/kagome-heisenberg-16site-exact-cert](https://huggingface.co/datasets/ahrazzle/kagome-heisenberg-16site-exact-cert)
on Hugging Face.

This directory holds the verifiers, the certificate metadata, the integer-only Lean
handoff and the recorded verification runs. `fetch_and_verify.sh` downloads the
binaries, checks their SHA-256 digests against `CERTIFICATE_SHA256SUMS` and runs the
exact verifier.

## Comparisons

| Reference | Bound on e0 | Kind | This bound minus reference |
| --- | ---: | --- | ---: |
| 14-site exact certificate (previous study) | -0.447865601 | exact arithmetic | +0.001923310 |
| Numerical SDP boundary ([open-math-agents PR 382474](https://github.com/lefttosolve2/open-math-agents/pull/382474)) | -0.446080 | controlled floating point | +0.000137709 |
| 16-site numerical proposal ([commit d976b0a](https://github.com/lefttosolve2/open-math-agents/commit/d976b0a231cf08ae7b95e62f0f55e8519d516ae0), [PR 359114](https://github.com/lefttosolve2/open-math-agents/pull/359114)) | -0.445996 | numerical, unreviewed | +0.000053709 |
| **16-site exact certificate here** | **-0.445942291** | exact arithmetic | this bound |
| DMRG estimate ([arXiv:1205.4858](https://arxiv.org/abs/1205.4858)) | -0.4386(5) | estimate, not a bound | consistent |
| Variational upper bound ([arXiv:1011.6114](https://arxiv.org/abs/1011.6114)) | -0.4332 | upper bound | consistent |

The certified lower bound sits below the published DMRG estimate and the variational
upper bound, as a valid lower bound must.

## Source and credit

The 16-site cluster geometry, the compressed overlap data and the starting coefficients
come from `jjoshua2` and collaborators, archived in `lefttosolve2/open-math-agents` at
commit `d976b0a231cf08ae7b95e62f0f55e8519d516ae0`.

This package refines those coefficients with 68 double-precision iterations while holding
the overlap operators fixed, and adds an independent zero-float integer and rational
Cholesky verification of the result. The exact verifier shares no code with the upstream
numerical solver. The upstream Apache 2.0 license is reproduced in `search/LICENSE.seed`.

## What is proved, and what is not

- The verifier checks a finite-dimensional matrix inequality and the lattice geometry in
  exact arithmetic. The step from that inequality to an energy bound uses published
  theorems: weak monotonicity of entropy, monotonicity of relative entropy under partial
  trace, and operator monotonicity of the logarithm, applied to a symmetry-averaged
  ground state.

- The certificate is a matrix inequality combined with an entropy inequality, not an
  operator sum-of-squares identity. The residual is an exactly computed matrix shown
  positive definite by an integer Cholesky factorisation with strictly positive pivots:
  19305 pivots across 25 symmetry and spectral blocks.

- The bound is not formalised in a proof assistant. A companion integer-only
  sum-of-squares handoff for a 12-site star cluster (`lean_handoff_kagome.json` with
  `verify_handoff.py`) certifies e0 >= -1161131/2500000 = -0.4644524 and is prepared for
  formalisation.

- Matrix exponentials are computed in fixed point with a bound on every truncation. All
  rounding is one-sided and charged against the bound before it is printed.

## How to verify

```sh
./fetch_and_verify.sh          # downloads certificate/*.bin, checks digests, verifies
sha256sum -c SHA256SUMS        # checks every tracked file in this directory
python3 -I -B mutations.py     # 24 adversarial mutations, all rejected
python3 -I -B verify_handoff.py
```

One full verification run takes about 3 to 4 minutes on CPU and needs only the Python
standard library.

`run_r4.py` replays the verifier under three isolated CPython modes: `-I -B` (isolated
mode, no bytecode caches), `-I -O -B` (the same with optimisations) and `-I -B -W error`
(the same with warnings treated as errors). The recorded run in `R4.txt` shows all three
returning 0 with empty stderr and byte-identical stdout.

`MUTATIONS.txt` records 24 of 24 corrupted certificates rejected with empty stderr, and
`HANDOFF_R4.txt` records the same three-mode replay for `verify_handoff.py`.

## Files

| File | Role |
| --- | --- |
| `verify_kagome_exact.py` | exact checker; standard library, integers and fractions only |
| `certificate/meta.json` | certificate metadata: geometry, claims, block digests (the 40 binary blocks are fetched by `fetch_and_verify.sh`) |
| `mutations.py`, `MUTATIONS.txt` | 24 adversarial mutations, all rejected, and the record |
| `run_r4.py`, `R4.txt` | three-mode replay runner and the recorded run |
| `verify_handoff.py`, `lean_handoff_kagome.json`, `HANDOFF_R4.txt` | integer-only 12-site star sum-of-squares handoff, its data and the recorded replay |
| `test_packed.py`, `check_estimates.py` | packed-arithmetic unit tests and the rational ledger of analytic constants |
| `search/` | optional numerical proposal scripts that produced the starting coefficients |
| `fetch_and_verify.sh` | downloads the certificate binaries from the companion dataset and verifies them |
| `CERTIFICATE_SHA256SUMS` | SHA-256 of all 41 files in `certificate/`, matching the companion dataset byte for byte |
| `SHA256SUMS` | SHA-256 over every other tracked file in this directory |
| `LICENSE` | Apache License 2.0, matching the repository root license |
