# Independent zero-shared-code certified audit: Erdos rank colorings, HCF dihedral floors, relation algebra, RGBV spheres and BAOAB dynamics

This directory contains a standalone, independently written verifier that
re-derives and stress-tests the claims of four mathematical claim sheets
covering rank colorings of automatic and Sturmian words, projective-plane
arcs and secant spectra, Hecke operators and a proposed universal dihedral
module/floor formula, binary CSS quantum codes and Tanner automorphisms,
relation algebra with identity preservation, parity lifts and rank
embeddings, spinors and exceptional groups, post-Newtonian gravity models,
Cayley dynamics, shell growth, precision crossings, and memory/design
bounds.

The audit was performed with zero shared code: the verifier reads no files,
uses no original verifier, result file, outside table or external data, and
rebuilds every construction, finite witness search and calculation
independently with exact integer and rational arithmetic (Python `Fraction`
and integers only; no floats).

## Reproduction

From the repository root:

```text
python3 -I -B research/certified_audit_erdos_hcf_dualfloor_relalg_rgbv_baoab/verify_certified_audit_erdos_hcf_dualfloor_relalg_rgbv_baoab.py
```

Expected result: exit code 0, empty stderr, and the single final line
`PASS: independent finite certificates and refutations`.

Three interpreter modes were checked and produce byte-identical stdout
(2093 bytes, SHA-256
`766bef67541a56939db679ab407e2cf4f014bb0d16a36357e9e8f62859366e45`):

| Interpreter flags | Exit | stderr bytes | stdout SHA-256 |
|---|---:|---:|---|
| `-I -B` | 0 | 0 | `766bef67541a56939db679ab407e2cf4f014bb0d16a36357e9e8f62859366e45` |
| `-I -O -B` | 0 | 0 | `766bef67541a56939db679ab407e2cf4f014bb0d16a36357e9e8f62859366e45` |
| `-I -B -W error` | 0 | 0 | `766bef67541a56939db679ab407e2cf4f014bb0d16a36357e9e8f62859366e45` |

Verifier file SHA-256:
`8b25c51c2715e53fd9bce9e398e7fc8e0856c50d9c133da1c0f9ca85e3c207c1`.

## Disposition summary: Certified vs Falsified vs Repaired

| Pillar | Disposition | Decisive evidence |
|---|---|---|
| Automatic and Sturmian lower bounds | Certified | Minimal-rank group proof, guarded copies and rotation argument |
| Legendre sequence-class escape | Falsified as a class claim | Fixed-modulus coloring is periodic and automatic; only the finite maxima survive |
| Finite planes and MDS witnesses | Certified (new witnesses) | 8 extension fields, 15 prime sizes, 205 six-arc classes, `11 <= t_2(2,25) <= 12`, 148426 nonzero syndromes |
| Secant spectra and trace orderings | Repaired | Full Bareiss upper tests on 16 planes; a complete 16-arc at `q = 43` and a one-point swap at `q = 31` defeat universal readings |
| Universal dihedral HCF module/floor | Falsified | Local exceptions at `p = 401`, split nonunit at `p = 1129`, missing dihedral module at `p = 2089`; finite gcds 19, 256, 400, 192 survive |
| Hecke Galois groups | Certified | `S_16`, `S_17`, `S_17`, `S_21` with four exact discriminants, reciprocity and 71 Sturm roots |
| Quantum CSS distances | Certified (new matrices) | Both distances at all five sizes, including `[[144,14,14]]` |
| Tanner automorphism taxonomy | Repaired | Orders 45, 120 and 288; a left/right group-algebra matrix itself realizes the nontransitive example |
| Relation algebra converse and identity | Converse certified, identity repaired | Full complement defines top; four equal columns alone are insufficient; proposed finite membership pullback fails |
| Projection terms, parity lifts, rank embeddings | Finite checks certified, infinite statements conditional | 128-element construction, seven bases, explicit signature and coding hypotheses |
| Spinors and crossings | Algebra certified with conventions | Chiral and cubic witnesses; normalization caveat on the simplex |
| Gravity and conservation | Repaired | Metric advance `5/6`; the velocity-dependent action does not determine light bending |
| Cayley dynamics, shells and CRT | Repaired | Contraction belongs to the middle stage; grid crossings at 6 and 16 differ from rounding-to-one at 7 and 17 |
| Exceptional group, spin and storage | Certified | Stabilizer dimensions 14 and 8, 105 brackets, 773 scalar parameters |
| Memory, design and Woodbury | Repaired | Full-history limit, indexed-query counterexample, conditional design comparison, inverse-precision orthogonality |

## Certified results

### Rank colorings and progressions

- Minimal-rank idempotent group proof for automatic words: for each
  most-significant-digit automaton, a least-image transformation `e` makes
  `eMe` a group of some exponent `g`, and guarded concatenations of `g`
  copies yield monochromatic arithmetic progressions with an explicit
  constant. Verified on period doubling, paperfolding, Baum-Sweet, binary
  digit parity, ternary digit-2 parity, adjacent-ones parity and two
  permutation machines, with exponents 1, 1, 1, 2, 2, 2, 3, 6.
- Sturmian/mechanical-word square-root lower bound for all intercepts via a
  pigeonhole rotation argument, with no bounded-partial-quotient assumption.
- Finite comparisons: first differences of floors reproduce 47 at step 34
  and 49 at step 29; at `n = 1024` the maxima include 31, 36, 32, 21 and
  513 (period doubling), so a uniform bound of 21 through 36 on all
  automatic examples is false. Greedy construction gives 9; Liouville parity
  gives 15.
- Symmetric local lemma sufficient forbidden lengths for doubling `n` from
  128 to 4096 are 14 through 19 (sufficiency only, no sharpness claim).

### Projective planes, covering radius and secant spectra

- All 23 advertised arc sizes are independently attainable with fresh
  coordinates: 8 prime-power planes (`q = 25, 27, 32, 49, 64, 81, 121, 125`,
  arc sizes 12, 13, 14, 18, 18, 26, 32, 35) and 15 prime planes
  (`q = 211 ... 283`, sizes 44 through 66), with first-open-point savings of
  126 points in aggregate.
- Order 25: 205 equivalence classes of six-arcs under frame symmetries and
  semilinear relabelling; an exhaustive gain-pruned search over 477429
  visited states across all classes finds no completion through ten points.
  Together with the 12-arc this proves `11 <= t_2(2,25) <= 12`.
- MDS syndrome checks: at `q = 41` and `q = 43` the 16 normalized points
  give a `[16, 13, 4]` null code; unions of nonzero multiples and two-column
  combinations cover 68920 and 79506 nonzero syndromes (148426 total), so
  the covering radius is 2, and radius 3 after any single deletion.
- Spectral upper bounds: full symmetric Bareiss elimination with
  Sylvester's criterion certifies strict upper bounds below benchmark on all
  16 tested planes (`q = 11 ... 71`); final minor bit lengths are 139, 190,
  344, 418, 353, 641, 1007, 1489, 1012, 1361, 2096, 2602, 2552, 2582, 3271,
  3424. Additional sign tests use bounded integer Schur complements with a
  certified error norm below `m`, so no roundoff assumption enters.

### Hecke operators and Galois groups

- Hecke towers at levels 463 (plus), 349, 373, 401 (minus): characteristic
  polynomials of `T_2` via the trace recurrence, Cayley-Hamilton checks, and
  exact polynomial discriminants by fraction-free Sylvester elimination:
  - 463: degree 16, discriminant 81867032923488116506408646084656973
  - 349: degree 17, discriminant 46116156835094842272340963829765732791422763925504
  - 373: degree 17, discriminant 6507124981631186402986632817958243917868843008
  - 401: degree 21, discriminant 5395856559259585832693412798929961079391170934135818750158130577761160396800
- Cycle types at reduction primes prove irreducibility, primitivity and the
  presence of a transposition, so the Galois groups are the full symmetric
  groups `S_16`, `S_17`, `S_17`, `S_21`. A signed rational Sturm chain
  counts all 71 roots strictly between `+-1131/400`, and the local Euler
  reciprocal identity is verified by evaluation at `2n+1` integer points.
- Independent lower-stage `T_2` examples realize every degree 1 through 15
  with full-cycle, one-fixed-point and isolated-pair reduction patterns.

### Binary CSS quantum codes

Fresh, fully specified witnesses matching the numerical claims, with
commuting check matrices `H_X = [A B]`, `H_Z = [B^t A^t]` verified entrywise:

| n | k | d_X, d_Z | kd^2/n |
|---|---|---|---|
| 144 | 14 | 14, 14 | 343/18 |
| 144 | 16 | 12, 12 | 16 |
| 180 | 12 | 12, 12 | 48/5 |
| 240 | 16 | 12, 12 | 48/5 |
| 288 | 16 | 12, 12 | 8 |

All lower bounds are exhaustive and deterministic (projection lifting with
Gray-code enumeration at length 36, then exact lift coverage; branch-and-bound
syndrome search through weight ten for the semidirect-product examples). No
decoding heuristic enters any lower bound.

### Relation algebra, parity lifts and embeddings

- Unconditional converse preservation: with complement taken in the full
  ambient square, negation is self-NOR, so the map preserves joins, meets
  and constants; the proposed column-equality construction forces
  `T_y = S^z = T_x = S^y`, proving the theorem without surjectivity or prior
  diagonal preservation. Exhaustive checks: 336 extensional and 176 other
  digraphs on three points; 137 plus 81 loopless classes on four points.
- A 128-element two-tag construction with literal finite-set comparison of
  every entry of each 128x128 matrix and all 16 two-tag unions.
- Seven parity-lift bases (K3, C4, K4, K3,3, cube, Petersen, K4,4) with bare
  and counting rank tables, pinned variants and first-separation tests;
  homomorphism counts prove genuine nonisomorphism in all seven cases.

### Spinors, exceptional groups and storage

- Two-component spinor map `2*rho = G*I + R*sigma_1 + V*sigma_2 + B*sigma_3`
  with `det rho = 0`, rank-one away from zero, phase uniqueness on complex
  lines, the quaternion conjugation identity, and the `SL(2,C)` double cover
  of the proper orthochronous Lorentz group.
- Four-component Weyl identities: `J^2 = -K^2 = S^2 + P^2`, `J.K = 0`,
  `M J = -P K`, `M:M/2 = S^2 - P^2`, `eps MM/4 = 2SP`, with a concrete
  relative-phase loss example (scalar pair `(-2,-16)` to `(16,-2)`).
- Three-component cubic obstruction: pure-state cubic `8G^3/9`, with
  Hermitian counterexamples outside the state space at `(12,-1)` and
  `(0,-2)`; all 24 Hurwitz units checked for the norm identity.
- Cross products: the seven positive triples with total antisymmetry, an
  explicit cyclic-sum counterexample, defect-column ranks 7/21 and 13, the
  `SU(3)` stabilizer argument giving `G_2/SU(3) = S^6`, the Clifford action
  giving `Spin(7)/G_2 = S^7` with stabilizer dimension `21 - 7 = 14`, and the
  `SU(4) -> Spin(6)` cover with all 105 brackets checked (stabilizer
  dimension 8).
- Parameter budget: a compatible stem plus derivations plus readout plus
  skew actions totals 773 scalars (3092 bytes in 32-bit storage), under the
  798-scalar KiB cap; a dense square map takes 65536.

## Refutations and repairs (counterexample-certified)

### Legendre coloring is not a sequence-class escape

For fixed modulus the Legendre coloring is periodic and automatic in every
base (residue automaton), and the periodic continuation of any greedy prefix
is automatic. The value 8 at `n = 1024` is therefore a finite-maxima
witness, not a non-automatic sequence-class escape; no fixed finite window
distinguishes nonautomaticity.

### A non-Ramanujan complete arc already exists at q = 43 (and a swap at 31)

The complete 16-arc at `q = 43`
`0 1892 44 692 1779 494 213 938 1516 60 713 1777 486 181 939 1520` has
centered Rayleigh quotient `1911076/86471`, exceeding the benchmark `221/10`
by `669/864710` by direct integer arithmetic. This refutes `q = 71` as the
global first spectral obstruction; "first" is valid only within a specified
list of tested examples. At `q = 31`, replacing point 0 by 62 in the complete
arc lowers all four raw trace moments yet changes the normalized second
moment by `-4080894161/956673874406250`, so swaps that lower every raw moment
need not raise every normalized one.

### The universal dihedral HCF module/floor formula is falsified

The determinant gcds on the first 21 primes (19, 256, 400, 192 at levels 229,
257, 401, 577) and the three two-prime repairs survive, but the proposed
universal module/floor fails:

- `p = 401`: the nonprincipal split prime 7 has total valuation 11 and local
  valuation 3, below the proposed local floor 4; at 2 the values are 6 and 2,
  so `D_2` actually generates the local Eisenstein ideal.
- `p = 1129`: `h = 9`, `r = 3`, `m = 94`; the class above 3 has exponent 6,
  is nonprincipal and killed by every order-three character, and the actual
  50-dimensional minus computation gives a two-dimensional `Phi_3` kernel on
  which `T_3 - 4` vanishes modulo 2 (split nonunit).
- `p = 2089`: `h = 3`, `m = 174`; the class above 2 is principal and 3 splits
  nonprincipally, but in dimension 97 the first kernel has dimension 8 while
  its intersection with `ker(T_3 + 1)` is zero, so the claimed dihedral module
  does not exist (missing module). A hypothesis on the class of 2 is
  indispensable.

A valid bound for a tested prime must add the local Eisenstein index
valuation to the dimension of any disjoint residual summand annihilated by
the operator; the finite gcds are upper bounds under divisibility for an
all-primes gcd.

### Nontransitivity of check orbits does not imply non-2BGA

The length-180 X matrix has Tanner automorphism group of order 45 with
nontransitive check orbits, yet that very matrix is constructed as
`[L(x), R(y)]` over the group algebra of `S_3 x C_15`. What is excluded is a
presentation requiring a transitive row action (including abelian bivariate
bicycle form under row and column permutations), not the usual left/right
two-block group-algebra definition. Orders 120 (length 240) and 288 (length
288, center of size 24) are also certified, with the abelian-regular and
swapped-transpose CSS tests carried out explicitly.

### Relation-algebra identity repairs

- The full complement defines top: `U = R or not R`, so constants are
  preserved unconditionally.
- Four equal columns alone are insufficient to force identity: row bitmasks
  `(0, 15, 16, 31, 0)` have four identical columns and distinct row-column
  pairs. A two-sided twin class of size at least four is sufficient, but even
  that bound is unnecessary: merging the final pair of the complete
  multipartite graph with part sizes `1,1,1,2,2,2,2` moves identity while all
  two-sided classes have size at most two.
- The proposed finite membership pullback fails: for `D = {0, {1}}` ordered
  by bitmask, the claimed pullback along `(0,1,0,1)` gives rows `(10,0,10,0)`
  while genuine membership has rows `(10,0,0,0)`; no balanced pullback fixes
  this membership. An infinite replacement works in ZFC.

### Simplex normalization caveat

With `p_j = (1 + 2r cos(theta + 2*pi*j/3))/3`, all angles are allowed
precisely for `0 <= r <= 1/2`. At the metallic levels `r^2 = s/delta_s` is
increasing and already equals `1/2` at `s^2 = 1/2`, so all three anti-vertex
rays fail there and above. The quoted cap is consistent with
`sigma^2 = r^2/3`, but `r = 3/4` gives `p_0 = -1/6` and `sigma^2 = 3/16`,
which would imply `r^2 > 1`. Only the geometric cap and negativity are
unconditional in these coordinates.

### The velocity-dependent action does not determine light bending

The post-Newtonian table gives relative advance 1, 1 and `5/6` for the three
metric ansatze (the third with `gamma = 1`, `beta = 3/2`). The standalone
kinetic law `f v^2/2 + u` with `f = (1+u)^{-2}` has mixed coefficient -1 and
no pure quadratic potential; fitting only those coefficients gives
`gamma = -3/2`, `beta = 1/2` and formal bending `-1/4`, but its missing
`v^4/8` term rules out the identification as a complete metric expansion. A
separate light-coupling assumption would be required. The bending ratio for a
minimally coupled metric is `(1 + gamma)/2`.

### BAOAB contraction belongs to the middle stage; rounding-to-one at k = 7 and 17

In the four-step sphere update, the kicks are gradients of a linear potential
and preserve volume, while the middle stage scales velocity by `7/9` and
contracts each two-dimensional velocity fiber by `49/81` in area, so the full
deterministic update is dissipative. For the radial map
`r -> (1+2r)/(2+r)`, the analytic gap first slips below the lower spacing at
steps 6 and 16 for `p = 8, 24`, but rounding to nearest one requires crossing
a half-spacing and first happens at steps 7 (bf16) and 17 (fp32), both for
exact iterates rounded once at output and with one rounding per entire
rational step. Calling the earlier crossings boundary hits or underflow would
be incorrect. Shell growth obeys `S_{r+1} = (q-4) S_r - S_{r-1}` with
`S_0 = 0`, `S_1 = q` (faces of the regular tiling counted by adjacency
distance).

### Memory, design and Woodbury repairs

- Full-history limit: there are `256^129` possible histories, so some state
  of a deterministic encoder has at least 256 preimages, and under uniform
  histories even randomized whole-history decoding succeeds with probability
  at most `2^1024 / 256^129`, giving worst-case error at least `255/256`.
- Indexed-query counterexample: saving seven bits of each of the first eight
  bytes and all remaining 121 bytes, then guessing the missing bit with a
  fair coin, achieves worst-case error `1/2` for one indexed byte, so the
  counting bound does not extend to indexed queries.
- Conditional design comparison: in the linear Gaussian model with identity
  prior and candidates `(e_1,e_2,e_1,e_3,e_1,e_4,e_1,e_1)`, greedy selects
  all four directions while uniform random four-subsets average
  `(141/14, 51/20)` over all 70 choices; with budget two and candidates
  `(3,0),(2,2),(2,-2)` greedy obtains 54 versus 81. Greedy can miss the
  global optimum, and any comparison is conditional on the pool and sampling
  rule.
- Inverse-precision orthogonality: the relevant orthogonality for parameter
  updates is in the inverse-precision metric, not the Euclidean one. After
  fitting `e_1 + e_2` with target zero and then `e_2` with target one, the
  prediction at `e_1` changes by `-1/5` despite zero ordinary dot product.

## Scope and limitations

- A new witness proves existence with those parameters. The original sheets
  omit coordinates for the arcs, check matrices for the codes, and many
  numerical starting states, so matching output statistics cannot identify
  the original instances; this verifier supplies its own replacement data.
- A sample gcd need not equal a gcd over all primes, and a comparison with
  selected swaps need not optimize over all arcs. The finite computations
  end exactly where stated.
- The verifier checks finite calculations and specific counterexamples.
  Infinite assertions are mathematical arguments with their assumptions
  stated (for example the modular-symbol presentation, Eichler-Shimura,
  Sturm's congruence theorem, and the correspondence between squarefree
  reductions and cycle types are used as mathematical inputs). The executable
  is not a formal proof assistant; a successful exit means the listed finite
  claims and refutations passed.
- Trial numbers, past runtimes and hashes, external record comparisons and
  unspecified search censuses have no independent certification here.
