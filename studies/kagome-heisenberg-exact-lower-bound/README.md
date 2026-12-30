# Kagome spin-1/2 Heisenberg antiferromagnet: exact lower bounds on the ground-state energy per site

This study certifies exact lower bounds on the ground-state energy per site e0 of the
two-dimensional kagome spin-1/2 Heisenberg antiferromagnet, with H the sum of S_i . S_j
over nearest-neighbour bonds:

**e0 >= -447865601/1000000000 = -0.447865601** from a 14-site cluster certificate, and
**e0 >= -451638801/1000000000 = -0.451638801** from a 12-site star certificate.

Every number in the verification path is an integer or a reduced fraction; no
floating-point arithmetic enters the check. A separate Lean 4.37.1 development,
importing only Init, proves E0 >= -0.4781 per site on every L x L torus with L >= 3.

## Result and honest comparisons

| Reference | Bound on e0 | Kind | Main bound minus reference |
| --- | ---: | --- | ---: |
| Anderson, single triangle | -1/2 | exact | +0.052134 |
| Lean theorem here, 7-spin cluster in every cell | -0.4781 | Lean kernel | +0.030234 |
| Raikos-Capponi-Alet, 29 sites ([arXiv:2602.12998](https://arxiv.org/abs/2602.12998)) | -0.475194 | published numerics | +0.027328 |
| Misguich-Bernu, 24 sites ([cond-mat/0407277](https://arxiv.org/abs/cond-mat/0407277)) | -0.454976 | numerics | +0.007110 |
| 19-site public certificate (avonlabs) | -0.452310 | exact rational -7588503/16777216 | +0.004444 |
| 12-site star certificate here | -0.451638801 | exact arithmetic plus entropy inequality | +0.003773 |
| [open-math-agents PR #344906](https://github.com/lefttosolve2/open-math-agents/pull/344906) | -0.449032265 | exact integer, unreviewed | +0.001167 |
| **14-site cluster certificate here (main)** | **-0.447865601** | exact arithmetic plus entropy inequality | this bound |
| [open-math-agents PR #382474](https://github.com/lefttosolve2/open-math-agents/pull/382474) | -0.446080 | controlled floating point, unreviewed | -0.001786 |
| DMRG estimate ([arXiv:1205.4858](https://arxiv.org/abs/1205.4858)) | -0.4386(5) | estimate, not a bound | -0.009266 |
| Yan-Huse-White ([arXiv:1011.6114](https://arxiv.org/abs/1011.6114)) | < -0.4332 | variational upper bound | consistent |

Among exact-arithmetic certificates, the strongest prior value found is -0.449032265
(exact integer, unreviewed pull request linked above); this bound is higher by +0.001167.
The controlled floating-point enclosure -0.446080 (unreviewed pull request linked above)
remains stronger in floating point than this exact-arithmetic bound.

Values quoted for this model in a 2022 PRX paper could not be traced in that paper's
full text, which does not mention the kagome lattice, so they are not used as a
benchmark. Stronger targets such as -0.445 were not reached. Other projects' values are
as stated by their authors; their checkers were not rerun.

## What is proved, and what is not

- `verify_opus11_exact.py` re-checks both certificates in exact arithmetic and prints the
  certified bounds. It recomputes all spin algebra itself, contains zero float literals
  and zero bare `assert` statements (syntax-tree scan), and rejects 8 of 8 mutated
  certificates.

- The verifier checks the finite-dimensional matrix inequality and the lattice geometry
  in exact arithmetic. The step from that inequality to an energy bound uses published
  theorems: weak monotonicity of entropy (Lieb-Ruskai), monotonicity of relative entropy
  under partial trace, and operator monotonicity of the logarithm, applied to a
  symmetry-averaged ground state.

- The Lean development proves only the -0.4781 bound, from a 7-spin cluster placed in
  every cell of the torus. The main bound -0.447865601 is not formalised in Lean; it
  rests on the Python checker plus the published entropy step summarised below.

- The main certificate is a matrix inequality combined with an entropy inequality, not
  an operator sum-of-squares identity. There is no zero-remainder line: the residual is
  an exactly computed matrix shown positive definite by an integer Cholesky factorisation
  with strictly positive pivots (6864 pivots for the main certificate, 1848 for the star).

- The 8 of 8 adversarial mutations were run on the 12-site certificate only. One
  verification run on the 14-site certificate takes about 7 minutes, so mutations were
  not run on it.

- An independent floating-point exact diagonalisation of the 12-site torus gives
  E0/N = -0.453740. The main bound is higher than that number, which is not a
  contradiction: the 14-site cluster and its half-turn image do not fit on that torus,
  so the certificate says nothing about it. The verifier enforces that the certified
  value stays below -0.4386.

## Method in brief

Take a ground state of a large torus and average it over lattice translations, the point
group D6 and spin rotations; the averaged state has the same energy and all these
symmetries. Let C = B + {c} be the cluster and R the half-turn about c; the verifier
checks that R(B) does not meet C and that every overlap image is a lattice symmetry.

Weak monotonicity gives S(Bc) + S(R(B)c) >= S(B) + S(R(B)); by symmetry both sides are
doubled copies, so S(C) >= S(B) for the averaged state.

The certificate stores a symmetric matrix L on B, an inverse temperature beta and a
rational e. With K the cluster energy operator (bond terms with weights summing to 2 per
site, plus symmetry images subtracted), the verifier checks the operator inequality
Tr_c exp(L - beta(K - e)) <= exp(L) on B.

Relative entropy decreases under partial trace and the logarithm is operator monotone,
so D(rho_C || exp(G)) >= D(rho_B || exp(L)) with G = L - beta(K - e). Expanding gives
beta(E - e) >= S(C) - S(B) >= 0, hence E >= e on every torus large enough to hold C and
R(B), and e0 >= e in the infinite-volume limit.

Matrix exponentials are computed in 89-bit fixed point (degree-15 Taylor, then repeated
squaring) with a bound on every truncation. All rounding is one-sided and charged: the
total exponent error charge (below 2^-64 for the main certificate, below 2^-68 for the
star) is subtracted from e before the bound is printed, and the error charges are
subtracted from the gap matrix before it is factorised.

The entropy method goes back to Poulin-Hastings ([arXiv:1012.2050](https://arxiv.org/abs/1012.2050))
and Fawzi-Fawzi-Scalet and was learned from earlier pull requests in
lefttosolve2/open-math-agents, including the floating-point bound linked in the table;
the clusters, code and certificates here were made independently.

## How to verify

```sh
sha256sum -c SHA256SUMS
python3 -I -B verify_opus11_exact.py --star
python3 -I -B verify_opus11_exact.py --main
cd lean && lake build
cd lean && lake env leanchecker --fresh KagomeHeisenberg
```

`--star` checks the 12-site certificate and rejects all 8 mutations in about a minute;
`--main` checks the 14-site certificate in about 7 minutes.

`run_r4.py` runs each part under three interpreter modes (`-I -B`, `-I -O -B`,
`-I -B -W error`). The recorded run in `R4.txt` shows every mode returning 0 with empty
stderr and byte-identical stdout, with SHA-256
`30ddfa609d896d79d3d05c471f12bcb95279d991a166fe39efbd0e10b14a8f4c` for `--main` and
`3d905c9de2492694404d6addb3ef0a587900fda0fd5cb5fad507a9bcc2a60cd7` for `--star`.

The Lean build and `leanchecker --fresh` both returned 0, and `#print axioms` reports
only the standard axioms (propext, Classical.choice, Quot.sound); see `lean_receipt.txt`.

## Files

| File | Role |
| --- | --- |
| `verify_opus11_exact.py` | exact checker (verification path); standard library, integers and fractions only |
| `run_r4.py`, `R4.txt` | three-mode parity runner and the recorded run |
| `claim.json` | claimed values, compared against but never used in the computation |
| `cert_main14.json.gz` | main certificate, 14-site cluster (6864 strictly positive pivots) |
| `cert_star12.json.gz` | 12-site star certificate (1848 pivots, 8 of 8 mutations rejected) |
| `lean/KagomeHeisenberg.lean`, `lean/lakefile.toml`, `lean/lake-manifest.json`, `lean/lean-toolchain` | Lean proof of the -0.4781 torus bound; Init only, 80 theorems, 782 lines |
| `lean/run.sh`, `lean_receipt.txt` | guarded build script and its record |
| `SHA256SUMS` | SHA-256 over every other file in this directory |
