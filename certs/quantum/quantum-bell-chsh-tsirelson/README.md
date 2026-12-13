# Exact Bell, CHSH and Tsirelson certificates

In a CHSH experiment, two observers choose between two settings each and record outcomes of $-1$ or $+1$.
Their four mean products $E_{xy}$ give the score

$$
S=E_{00}+E_{01}+E_{10}-E_{11}.
$$

How large can $S$ be? The answer depends on what the observers share.

| Physical assumptions | Largest $S$ | Certificate |
| --- | --- | --- |
| Shared local randomness | $2$ | All 16 deterministic assignments and an explicit convex decomposition procedure |
| Quantum state and binary measurements | $2\sqrt 2$ | Operator sums of squares, a singlet attaining the bound and a sequence of rational experiments |
| Non-signalling alone | $4$ | A Popescu–Rohrlich box with uniform marginals and no positive semidefinite moment completion |

Every proof uses integers and rational numbers. Even the binary32 counterexample is checked by comparing exact distances to adjacent representable numbers.

## Reproduce the results

The default `check` target in the [build file](Makefile) regenerates the certificates in memory, verifies the saved bytes and their [digests](SHA256SUMS), exercises the native kernels with and without sanitisation, tests deliberate faults and times each implementation. The [reproduction guide](CHECKS.md) gives the commands, prerequisites and data layout. No network access or external data is needed.

The full run requires AVX2 and AVX-512F. The mathematical proofs can be checked separately on a machine without either instruction set. `WEIGHTS=0`.

## What to inspect

* [Bell polytope and parity](data/local.json). Eight vertices give $S=-2$ and eight give $S=2$. For any normalised non-signalling table, the construction in Fine’s theorem returns either a joint distribution over the vertices or a violated CHSH facet. Across all 3,105 tables with probabilities in quarters, 2,809 admit a joint distribution and 296 violate a facet.
* [Quantum experiments](data/quantum.json). Each of eight rational directions gives two strict violations, one with a rank-two Gram matrix and one with a positive definite Gram matrix. All 256 outcome probabilities are exact. For two-qubit Werner states, entanglement begins above visibility $1/3$ and a CHSH violation is possible precisely when the squared visibility exceeds $1/2$.
* [Rounding counterexample](data/boundary.json). Two tables on opposite sides of both boundaries have identical rounded correlators. The outside table has $S^2-8=297200369/10^{16}$ and a negative Gram determinant. The rounded calculation gives $S^2=8-2^{-21}$ and determinant $2^{-48}$ for both tables.

For three observers the contradiction is a sign. All 64 classical assignments give product $+1$ for the four contexts $XYY,YXY,YYX,XXX$. The GHZ state gives eigenvalues $(-1,-1,-1,+1)$ with product $-1$. The Mermin score rises from a classical maximum of 2 to 4.

## Native verification

Each pass computes both scores, checks normalisation and non-signalling, then evaluates all 15 principal minors of a supplied four-observable Gram matrix from level one of the NPA hierarchy. Strictly positive leading minors certify positive definiteness. Semidefiniteness requires a separate test that also covers singular matrices.

The scalar, AVX2 and AVX-512F kernels must agree bit for bit with an independent integer calculation on 8,195 rows. The benchmark reports the median of seven single-threaded CPU times for the combined calculation. Timing plays no part in the proof.

[Mathematical derivations](PROOFS.md) · [Reproduction guide](CHECKS.md) · [Apache-2.0 licence](LICENSE)
