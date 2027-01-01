# Adversarial audit of inference, scores and physical interpretation

## Finding

The strongest conclusion is a conditional uniqueness theorem. Once the admissible questions, score tests, dimension comparisons, field tests and assembly relation are fixed, a consistent inference suffices for the prescribed construction. The evidence for that theorem and the evidence needed to identify its outputs with measurements have different scopes.

## What the witness buys

A consistent context and an entailed sentence give a pair at which one can realise any Boolean word. The test predicates can change with the word. Taking the conjunction of the desired bit with consistency of the queried pair proves this directly (`Physics/Inference/Context.lean:13-29`, `Physics/Inference/Context.lean:42-49`).

The relabelling map even has a pointwise inverse at the marked inference (`Determination.lean:489-508`). This bijection supplies no probability measure. A separate invariance condition compares weights at two different consistent inferences. With at most one inference it is vacuous.

Duplicating contexts with readable marks supplies the second inference (`Derivations/Weights.lean:58-75`, `Derivations/Weights.lean:89-112`).

The six tests and the assembly requirement appear together in `Determination.lean:513-537`. The score and index tests are equivalent to their explicit counterparts on dependency-closed prefixes (`Determination.lean:539-577`). The completed table and law are characterised in `Determination.lean:620-644`.

The factorisation in `Determination.lean:140-150` separates score matching from uniqueness of a realised vacuum set. The number of labels alone cannot select the dimension.

## Score rigidity and two independent failures

In `Physics/Cascade/Opening.lean:18-40`, the weights sum to one and are invariant under every bit mask. A symmetric pairing, real homogeneity, the unit equation and a **complete** matrix companion are required. Completeness describes the entire fibre, allowing the two answers to coincide (`Physics/Inference/Scores.lean:10-11`).

1. Every word can be carried to every other word by one mask. Summing fixes the common weight. Complementing all bits pairs opposite arguments of the loss. On a coordinate axis, homogeneity gives twice the diagonal pairing times the square of the argument. The unit makes that diagonal one. This fixes precisely the even part. Adding $7t^3-2t$ leaves every uniform score unchanged.

2. Single-bit flips annihilate the off-diagonal sign moments. The cost therefore becomes squared Euclidean length. Put $n=d+3$. At the origin, adding $2(1/n-c)$ in every coordinate leaves the profile unchanged. A linear companion takes zero to zero, forcing $nc=1$. At this centre the companion reverses the mean component.

   The proof in `Physics/Cascade/Opening.lean:42-74` and `Physics/Cascade/Opening.lean:76-151` includes the converse. The standalone presentation starts with a uniform average of squared errors and the specified shift (`Formulation.lean:67-78`).

3. At the smallest permitted width, three, assign weight $(2+s_1s_2)/16$ to each sign row. Four rows weigh $3/16$ and four weigh $1/16$. A first-bit reversal exchanges them. With square loss, the Gram diagonal is one and the only nonzero off-diagonal pair is $G_{12}=G_{21}=1/2$. The vector solving $Gv=\mathbf1$ is $(2/3,2/3,1)$, of sum $7/3$.

   The complete linear companion below still exists at $c=1/3$. Uniformity and the Euclidean pairing fail.

4. Retain uniform weights and use $2t^2$. The unit sum becomes four. The matrix doubles and every score doubles, preserving all fibres and the shift. Thus this drop releases the scale.

## Independent matrix proof

Let $G$ be a real symmetric matrix of positive size $n$, including a signed weighted sum of outer products of finite-alphabet rows. Write $q_i(x)=(x+c\mathbf1-e_i)^\mathsf{T}G(x+c\mathbf1-e_i)$. Form the matrix of row differences $D_i=G_i-G_n$ for $i<n$. For $u=y-x$, subtracting two score differences forces $Du=0$.

Let $w_j$ be the signed last-row cofactor of the matrix formed by appending a row to $D$. Expansion by that row gives $Gw=(\det G)\mathbf1$. In the nonsingular case $D$ has rank $n-1$ and $w$ spans its kernel. Put $v=w/\det G$ and $\sigma=\sum v_i$.

Equal profiles now require and suffice for $u=tv$ and

$$
 t\bigl(2\textstyle\sum x_i+2nc-2+t\sigma\bigr)=0 .
$$

* A nonzero kernel vector of a singular $G$ gives a whole line through zero in one fibre.

* For invertible $G$ with $\sigma=0$, choose $\sum x_i=1-nc$. Again a whole line occurs. The diagonal $(1,1,-1/2)$ has this defect.

* Otherwise, the second root at zero rules out every shift except $1/n$ for a linear companion. At that shift the unique companion is $x-2(\sum x_i)v/\sigma$. On a singleton fibre completeness forces the companion to fix the point too.

The shifted problem still has an affine companion in the last case. Linearity is essential to the conclusion about the centre. A second test is the determinant of the matrix bordered by ones with bottom-right entry zero. It equals $-\sum w_i$, so an invertible matrix can fail the second test. This criterion works for indefinite forms.

## Counting and the third failure

A realised set is the entire zero set of an admissible response (`Physics/Cascade/Equations.lean:327-328`). The comparison changes with dimension (`Formulation.lean:599-649`). In dimension three, skew pairs and pair exchange leave a symmetric array on bivectors ordered 01, 02, 12.

The map to the six independent Lorentz traces has determinant $-2$ in lexicographic upper-triangle order. Hence only the zero tensor survives. Both constant predicates are permitted and give distinct sets.

| Index | Source of the count | Counts for endpoint choices 00, 01, 10, 11 |
|---|---|---|
| 0 | Calibration precludes detection | 0, 0, 0, 0 |
| 1 | Empty and full on a singleton | 0, 1, 1, 2 |
| 2 | One proper nonempty vacuum set | 1, 1, 1, 1 |
| At least 3, zero scale | No admissible response | 0, 0, 0, 0 |
| At least 3, nonzero scale | Two Boolean responses with distinguishable informative sets | 2, 2, 2, 2 |

The order is empty then full. All proper nonempty sets must count. See `Physics/Cascade/Equations.lean:352-376`, `Physics/Cascade/Equations.lean:392-432` and `Physics/Cascade/Equations.lean:470-556`. Choosing just nonempty sets, or just non-full sets, admits index one for that filter.

Neither choice makes index one stable under **all** filters (`Determination.lean:519-521`, `Determination.lean:560-566`, `Determination.lean:670-679`). The executable reconstructs the dimension-three trace map. It uses finite representatives of the other proved incidence patterns.

## What is transported and what is proved

| Source | Input and mathematical consequence |
|---|---|
| `Bridge/Systems.lean:18-40`, `Bridge/Carriers.lean:123-153` | The same context predicates are repackaged. The field map has a genuine uniqueness proof subject to its prescribed graph on modes. |
| `Formulation.lean:451-466`, `Bridge/Equations.lean:124-158` | The response class includes covariance, detection and calibration at curvature $H^2$. Transport preserves admissibility, the pointwise vacuum predicate, realised sets and uniqueness. |
| `Bridge/Equations.lean:460-472`, `Bridge/Laws.lean:82-104`, `Bridge/Laws.lean:117-137` | The relation requires the start, scalar test, measured bracket and plane test. Matching velocity, thermal extension and a specified field observation are carried into the model relation. The equivalence preserves the order of the law and system quantifiers. |
| `Formulation.lean:816-833`, `Physics/Cascade/Equations.lean:1241-1264` | The positive-scale statement requires attainment and equality of configuration sets. The all-real assembly specifies the report and thermal extension. The unique solution uses those tests. |

For four dimensions, `Physics/Cascade/Equations.lean:363-390` proves the Einstein equivalence for matched responses on regular patches. An arbitrary cover includes that equivalence as its representation field (`Determination.lean:154-177`). The native theorem survives removal of the translation between presentations.

**Fourth failure.** Keep the native solution and introduce an external cosmological term $L$. Remove only the identification $L=3H^2$ from this expanded interpretation. The native Ricci and scalar readings are $3H^2g$ and $12H^2$ (`Physics/Cascade/Geometry.lean:22-34`). The residual is $(L-3H^2)g$.

The identity frame and zero connection at $H=0$ give a genuine flat patch (`Physics/Cascade/Equations.lean:440-458`). The choices zero and one for $L$ give time-time residuals zero and minus one (`Physics/Frame/Planes.lean:143-145`). This separates two external interpretations of one reduct. The changed reading violates the original identification.

It supplies no second solution to the native equations. In particular, `Derivations/Gravity.lean:26-41` already excludes a nonzero source on the vacuum patch at nonzero coupling.

Three other boundaries matter.

* The five-mode energies and integer charges are explicit (`Physics/Cascade/Gauge.lean:367-387`). The commutant splits into blocks of sizes three and two, and the relative trace is $3/8$ (`Physics/Cascade/Gauge.lean:613-652`, `Physics/Cascade/Gauge.lean:670-684`). Restricting to determinant-one unitary matrices gives the named group.

* Connectivity, an operator triple, conservation, cyclicity and equal positive squared row norms enter the occupation comparison (`Physics/Cascade/Occupation.lean:420-443`). It forces three moving and five fixed slots. The existence result includes skewness (`Physics/Cascade/Occupation.lean:691-719`). Its 48 words differ from the 51 free kernel coordinates in `Determination.lean:745-750`.

* Strip holomorphy, edge continuity, balance and a specified kernel reading enter the temperature test. For $H>0$ it selects $H/(2\pi)$ (`Physics/Cascade/FreeFall.lean:217-229`, `Physics/Cascade/FreeFall.lean:291-298`). This is a uniqueness statement for a specified experiment in the theory.

## The companion results and the receipt

* In the first-principle development, removing the singleton map retains both predicates and hence the existence of a consistent inference (`emad_tfp/proof/Foundation/Existence.lean:11-38`). A universal claim that this bare witness implies a fixed proposition already entails the proposition by the unit example (`emad_tfp/proof/Foundation/SingleProposition.lean:11-26`).

  The finite learning theorem uses its marked apparatus, a supported truth, separation and product likelihoods (`emad_tfp/proof/Edition/FiniteRecords/MarkedLearningFull.lean:21-80`). All 197 source digests in `emad_tfp/proof/receipt.json:8-206` matched the files.

* The dot-product reading law prescribes finite characteristic data (`emad_dot_product/lean/A_Dot_Product_Is_All_You_Need_Final.lean:41943-41957`). Convergence, uniqueness and reconstruction require separate arguments (`emad_dot_product/lean/A_Dot_Product_Is_All_You_Need_Final.lean:42053-42074`, `emad_dot_product/lean/A_Dot_Product_Is_All_You_Need_Final.lean:42163-42193`).

  All three digests in `emad_dot_product/release.json:17-21` matched.

* The compact-pair classification is a biconditional with properness, effectiveness and commutant conditions (`emad_chirality/CubicAnomaly/Fixed/GlobalClassification.lean:27-65`). The selected embedding supports an equivariant splitting with a self-dual remainder (`emad_chirality/CubicAnomaly/Fixed/E8Matter.lean:34-69`).

  The choice of subgroup and questions of global integration need their own justification (`emad_chirality/README.md:60-67`).

The two saved responses to the public receipt request agree byte for byte. They report one accepted main theorem. Its displayed statement agrees in quantifier order with `Solution.lean:13-18`. The receipt's revision differs from the local checkout. Its reported 46 modules and 2,549 declarations cannot certify the local 227-file tree.

Following local imports from the entry point reaches 79 project files including that entry point. The source of the separate checks requires exactly the standard three foundations for the collected determination theorem and allows subsets for the listed results (`Checks.lean:583-604`). This audit did not replay the upstream libraries.

## Independent checks of the operator comparison

The uniform table is available at the zero inverse-temperature endpoint (`Physics/Thermal/Equilibrium.lean:71-85`). The profile itself uses positive parameters (`Physics/Thermal/Boundary.lean:412-426`). Lowering and adjoint frequencies cancel in a number operator (`Physics/Thermal/Spectrum.lean:234-238`, `Physics/Thermal/Spectrum.lean:650-677`).

Products of number projections and their complements are therefore fixed. The blocks are nonzero and orthogonal (`Physics/Thermal/Equilibrium.lean:339-347`, `Physics/Thermal/Equilibrium.lean:391-399`). An evolution fixing every such block cannot implement a nontrivial permutation on them.

With four fair bits and the first bit observed, the identity gives two distinct windows at every length. Rotating the first three bits gives 2, 4, 8, 8 at successive lengths. The conditional residual has total squared norm over indicator columns of $1/2,1/2,0$ at lengths one through three.

Orthogonality of prediction and residual and preservation of their combined inner product hold for every pair of columns. Thus the guarded recovery formula works even before the successor label is determined. Saving the predecessor and residual, choosing prices and adding a terminal are extra choices.

Reversing one coordinate preserves the Euclidean norm but separates the equal profiles of the two constant sign vectors. There is no forced update or sensor in the score theorem.

## Review of the new Lean module

The source is distributed as `uncompiled_source`. The following ranges cover the entire file, including its declarations, comments and closing lines.

| Lines | Check |
|---|---|
| 1-17 | Mathlib import, scope, real coordinate space, sum, dot product, constant and axis definitions. |
| 18-41 | Finite sum identities and evaluation at an axis or constant vector. |
| 42-78 | The weighted map is linear. Exchanging finite sums gives its exact bilinear form and symmetry for arbitrary real row weights. |
| 79-100 | The two-point predicate includes both directions. Symmetry cancels the mixed terms in the secant expansion. Each label contributes twice its coordinate with a minus sign. |
| 101-128 | Taking half the common inner product gives the constant image of the displacement. The scalar equation gives the reverse implication without dividing by its parameter. |
| 129-149 | Reflection is linear in the input. A displacement along the specified preimage maps to a constant vector. |
| 150-178 | Injectivity identifies the displacement. Both roots are covered and division occurs under the nonzero sum condition in the proof. |
| 179-199 | Linearity makes the origin fibre a singleton. This forces injectivity. Finite dimensionality yields surjectivity, and the supplied index excludes the empty coordinate space. |
| 200-217 | At zero direction sum the displacements by one and two would both have to give the sole companion, contradicting the nonzero preimage. |
| 218-230 | Applying the origin test to the explicit second root forces the centre. |
| 231-250 | Arbitrary coded finite rows give a symmetric Gram map. Width $d+3$ makes the denominator positive. Necessity and sufficiency give the stated equivalence. |

The formal result characterises existence of a linear companion for the weighted quadratic score. It allows repeated symbols and signed weights. It does not classify all non-quadratic losses. The uniqueness of the companion also follows directly from equality of its two-point fibres.

The first in-memory check found an unused simplification rule at line 190. Removing it preserved the proof. Lean 4.34.1 with the matching local Mathlib cache then accepted the complete source through standard input with warnings treated as errors. Queries appended in memory for `weighted_iff` and `gram_form` each reported only `propext`, `Classical.choice` and `Quot.sound`.

No object file was requested. The independent verifier pins the exact checked bytes.

## Reproduction and limits

The independent program uses only the standard library. Its inputs are the mathematical definitions and explicit examples. It takes no code or run output from the primary verifier. Its determinant expansion, direct row evaluation, polarisation and trace calculation provide separate routes to the conclusions.

```sh
python3 -I -B verify_emad_physics_tomography_independent.py
python3 -I -O -B verify_emad_physics_tomography_independent.py
python3 -I -B -W error verify_emad_physics_tomography_independent.py
python3 -I -B verify_emad_physics_tomography_independent.py --lean InferenceScoreRigidityGeneralization.lean
```

I ran all three modes in clean directories, first with just the script and then with the optional source check. Within each group, standard output agreed byte for byte, standard error was empty and no bytecode cache appeared. Nine altered source files were rejected. The optional check verifies static exclusions and the digest. It does not invoke Lean.

| Independent test | Outcome |
|---|---|
| Boolean widths three through five | Full mask orbits, uniform Gram matrices, unchanged profiles with the odd perturbation |
| Three-coordinate symmetric matrices with entries in $\{-1,0,1\}$ | 729 in total, comprising 213 singular, 24 invertible with zero direction sum and 492 regular |
| Non-binary rows | Polarisation and direct weighted profiles agree on a determining set for quadratic polynomials |
| Vacuum filter and flat readout | Boundary counts 0, 1, 1, 2 at index one and a changed time-time residual of minus one |
| Occupation and trace | 48 words, squared totals 72, 120, 48 and mixed trace zero |
| Window and guard tests | First stable lengths one and three, exact recovery identity and failure of a sign change to descend |

The finite census is a regression test. The determinant argument and the formal theorem cover arbitrary sizes in their stated domains.

## Source register

I checked relative paths and inclusive line ranges against the supplied files. A separate scan after removing comments found 42 named theorems in the determination file and 1,517 in the 118 derivation files. The register also gives the four theorems in the index.

All 1,563 rows matched the declaration line, name, private status and displayed result text after whitespace and table escaping were accounted for. There were 512 private declarations. The role labels distinguish the mathematical step from its use in a chosen physical interpretation. Short excerpts omit hypotheses, so the source statements govern their scope.
