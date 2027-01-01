# Lower bounds for the pyrochlore antiferromagnet from lattice-null operators

## Model and units

$H=\sum_{\langle ij\rangle}\mathbf S_i\cdot\mathbf S_j$ with $\mathbf S=\boldsymbol\sigma/2$. Each nearest-neighbour bond counts once, there are three bonds per spin, and energies are per spin. This is the uniform pyrochlore row of physics0#44. Sites are the integer points $2u+v$ with $u,v\in\{000,011,101,110\}$ modulo 4, and neighbours are at squared distance 2.

## Why this case

physics0#47 gives no pyrochlore bound. Its lower certificates concern Shastry-Sutherland, and its three-dimensional results are upper bounds. physics0#44 does treat this lattice, and states that its best exact bound, $-14059891/25000000=-0.562396$ from 12 spins, is weaker than the numerical 16-spin cactus ($-0.560048$) and 18-spin crown ($-0.549832$) of Kránitz and Penc. The crown has a 48,620-dimensional zero-magnetisation space, small enough for an exact proof once symmetry is used.

The crown is one hexagon of the lattice with all six tetrahedra that contain its edges: six ring spins and two outer spins per tetrahedron.

## The certificate

Let $K$ act on the crown $C$:

$$K=\sum_{i<j}w_{ij}\,\mathbf S_i\cdot\mathbf S_j+\sum_{\{ij\},\{kl\}}u_{ij,kl}\,P_{ij}P_{kl},\qquad P_{ij}=2\,\mathbf S_i\cdot\mathbf S_j+\tfrac12 ,$$

with the four indices of each second-sum term distinct. Let $g$ run over the 48 point operations of the crystal and $t$ over its translations.

**Cover condition.** For each translation class of bonds or of pairs of bonds, add the coefficients over all 48 images. Require $48/4$ for the 12 nearest-neighbour bond classes and $0$ for every other class. Then, formally on the infinite lattice,

$$\frac{4}{48}\sum_{g,t} (gt)K(gt)^{-1}=H .$$

The factor 4 is the number of spins per primitive cell. Each spin therefore carries total weight one of $K$.

**Bound.** If $K\ge L$, every image satisfies the same inequality, so $H/N\ge L$. This holds on any periodic cluster whose quotient map keeps the 18 crown sites distinct. It also holds in the thermodynamic limit, because open boundaries change only a vanishing fraction of finite-range terms.

Terms whose lattice sum is zero are the *null operators*. They leave $H$ unchanged but change the spectrum of $K$, so $L$ can rise. With bonds only, $K$ has three free parameters. Two-spin null terms add nine. The crown has 824 symmetry orbits of disjoint bond pairs falling into 681 lattice classes, which adds another 143. This is a restricted dual of the local-consistency relaxation for reduced density matrices.

## Symmetry reduction

$K$ commutes with global spin rotations. Every multiplet of 18 spins contains a state with $S^z=0$, so that space of dimension $\binom{18}{9}=48620$ is enough. $K$ also commutes with the 12-element site group $D_{3d}$ and with spin flip.

In the two-dimensional representations, $c-c^2$ ($c$ the threefold rotation) commutes with $K$ and maps the reflection-even vectors one-to-one onto the reflection-odd vectors. One of the two is enough. This leaves eight blocks of dimension 1953 to 2102 and four of dimension 4008 to 4092. Counting the last four twice gives 48,620.

The basis vectors have integer entries. Both checkers confirm their symmetry type, their independence (each group orbit gives a Gram block of order at most two with positive determinant) and the total dimension.

## Two exact checks

Weights and $L$ are integers over $D=10^9$, so each block of $4D(K-L)$ is an integer matrix $M$.

| | `verify_crown.py` | `independent_check.c` |
|---|---|---|
| Cover condition | Translation classes on the infinite lattice | Explicit expansion on a periodic 432-spin box, every image |
| Two-dimensional blocks | Reflection-even vectors | Reflection-odd vectors |
| Positivity | Integer factor and exact residual | Rounded integer Schur complements in 128-bit arithmetic |
| Floating point | Proposes the factor; stores integers below $2^{53}$ | None |

In the first checker, a floating-point Cholesky factor of $M-2048I$ is scaled and rounded to an integer matrix $C$. The checker then computes $R=4^jM-CC^{\mathsf T}$ exactly. $C$ is split into high and low halves, so every partial sum is an integer below $2^{53}$. The residual is assembled modulo $2^{64}$, and a magnitude estimate shows that it does not wrap. If $R_{ii}>\sum_{j\ne i}|R_{ij}|$ in every row then $R$, and hence $M$, is positive definite. An inaccurate proposal can only cause a rejection.

In the second checker, each elimination step rounds every entry by less than three units. Lowering each remaining diagonal entry by $3(r+1)$, with $r$ the remaining order, makes the stored matrix a lower bound for the true Schur complement. Positive pivots to the end prove $M>0$.

## Results

| Ansatz | Free parameters | Certified $L$ | Published value for this cluster |
|---|---:|---:|---:|
| Bonds only | 3 | $-0.5501583$ | $-0.550158(2)$ |
| Plus two-spin null terms | 12 | $-0.5496075$ | $-0.549832(8)$ |
| Plus four-spin null terms | 155 | $-0.5387135$ | see [PRIOR_ART.md](PRIOR_ART.md) |

**The finite-cluster discrepancy.** The bonds-only row reproduces the published constrained crown to every printed digit, so the geometry, Hamiltonian and normalisation agree. The gap between #44 and the literature is therefore real: it comes from the larger cluster with a closed hexagon, not from a difference in convention. The two-spin row exceeds the published unrestricted value by $0.0002245$, about 28 times its printed uncertainty. A search excerpt of that paper says its general crown Hamiltonian has 19 inequivalent bond orbits. The crown here also has 19 pair orbits, so the two ansätze appear to be the same and the published optimum appears to stop slightly short. The paper itself could not be opened in this session, so an extra constraint in it has not been ruled out.

**Gain over #44.** The improvement on the exact bound P12 is $-\frac{1077427}{2000000}+\frac{14059891}{25000000}=\frac{2368214}{10^8}$, that is $0.02368214$ per spin.

## Finite controls

These use floating point and are not part of the proof.

- **Crown in another Hilbert space.** When a ring spin couples equally to both outer spins of a tetrahedron, each outer pair has conserved total spin 0 or 1. The 18 spins become a ring of six spins 1/2 coupled to up to six spins 1. Solving the 14 inequivalent cases gives a minimum of $-0.550158277$ (`control/pair_spin_crown.py`). The certified value is $-0.5501583$.

- **32-spin periodic cluster.** All 18 crown sites stay distinct on the $2\times2\times2$ cluster, so every bound here must hold on it. A separate Lanczos code (`control/ed32.c`) finds $-0.5168587898$ per spin among fully symmetric spin-flip-even states (dimension 789,438) and $-0.4901969672$ among flip-odd states (783,364). Both lie above $-0.5387135$. Other symmetry sectors were not searched, so these are upper bounds on the cluster's ground energy. An earlier diagonalisation reports about $-0.517$.

- **Smaller trees.** The same search code with bonds only gives $-0.562416$ for the 10-spin tree and $-0.5600488$ for the 16-spin cactus. #44 certifies $-0.562417$ for the first. Kránitz and Penc print $-0.560048(7)$ for the second.

- **Corrupted certificates.** Both checkers reject all 51 altered certificates: 49 edits to weights, sites, format or symmetry, and two raised values of $L$. The closer one sets $L=-0.5387129$, about $2\times10^{-7}$ above the numerical minimum of $K$. A first version of this control used $L=-0.538714$ and both checkers accepted it. That value was in fact a true bound, because the search had improved after the figure used to set the control was read. The certificate was then tightened to $-0.5387135$ and the control moved.

## What did not work

- **Two-spin null terms are nearly exhausted.** The search gives about $-0.549606$ as the numerical optimum for that ansatz on the crown. Longer-range two-spin terms cannot explain the large gain.

- **Trees gain little.** Four-spin terms move the 10-spin tree from $-0.562416$ to about $-0.56189$. On the 16-spin cactus the search stalled near $-0.560035$, a gain of about $10^{-5}$, and did not converge. The 7-spin hourglass has no null term of this kind beyond its bond weights, so it stays at $-9/16$. The cactus has 10 null parameters and the crown has 152.

- **The optimum was not proved.** The four-spin search stopped with a cluster minimum of $-0.5387131$ and was still improving by a few $10^{-6}$ per step. A slightly better value is likely with the same ansatz.

- **Not tried.** Six-spin terms, larger clusters with more than one hexagon, and several clusters combined.

## Limits

The bounds are one-sided. The best variational energy we located, $-0.489472(8)$, and the exact trial state in #44, $-370581/793316=-0.467129$, both lie well above them. Agreement with a finite cluster is a consistency check and says nothing about equality in the thermodynamic limit. The argument above is written mathematics checked by programs. It has not been formalised in a proof assistant or reviewed by a person.
