# What does one consistent inference determine?

## An adversarial study of The Law of Physics

**The sharp result is uniformity across inference systems.** One consistent inference suffices for every Boolean answer pattern. From there, the same six tests and the same assembly rule select the same table and law for every such system. Removing the witness precludes a solution. The theorems quantify over the inference system while holding the tests, admissible objects and meanings of the readings fixed.

This distinction can be tested. Keep the witness fixed and change just one symmetry of the score. The pairing and its companion can both change. Keep the score fixed and vary the counting rule. A second dimension can pass an individual filter. Keep the finite measurements fixed and change their update. The first sufficient history can triple. In each case a precise equation tells us what survived.

The strongest positive extension below is a classification of **all finite weighted quadratic probe tables** with a linear two-point completion. It includes anisotropic and indefinite forms. A second obstruction survives even after the Gram matrix has full rank.

### Reading guide

* The next two sections trace the formal argument and its interface to the physical interpretations. The theorem register at the end gives a separate line and classification for each named proof.

* The weighted theorem and four counterexamples isolate the independent assumptions. The operator comparison tests a proposed transfer by commuting equations. The companion studies and public receipt delimit what each development certifies.

* Paths without a collection prefix are relative to `emad_physics`. Other prefixes identify sibling collections under `refs`. Line numbers start at one. The local tree has 227 Lean files and specifies Lean 4.35.0 (`lean-toolchain:1`). The public receipt refers to a different revision. All proof descriptions below are readings of source unless a separate check is identified.

## The dependency graph

The headline in `CASCADE.md:3-11` has a precise expansion in `CASCADE.md:50-78`. Write $m(S)$ for the existence of one consistent inference. Write $X_*$ for the table of six entries at every real scale, and $Z_*$ for the assembled law. At the heart of the argument is

$$
\operatorname{run}_S(X,Z)\iff m(S)\ \land\ (X,Z)=(X_*,Z_*).
$$

The left side contains all the equations. This is a characterisation with a converse. In particular, the word *entails* in the headline should be read against that left side. The positive-scale theorem has a second important feature, the order $\exists!\,Z\ \forall L,G,S,z$. Even the carriers of contexts and sentences can vary. The witness cannot tune any numerical parameter of the answer.

### From one pair to every word

`Physics/Inference/Context.lean:13-29` gives `Consequence L G` two arbitrary predicates. There is no deduction calculus required. Choose a consistent pair $(g,\ell)$ with a valid conclusion. For a prescribed word $f$ take the $i$th test at $(a,b)$ to mean $f_i=1$ and $CI(a,b)$. This test is sound, and at the chosen pair its truth is exactly the bit.

Both the tests and the pair are existentially quantified in `Physics/Inference/Context.lean:42-49`. One fixed list need not realise every word.

At a fixed witness, rewriting just its entries in any sound list gives inverse maps between the fibres of any two words (`Determination.lean:487-508`, `Determination.lean:620-644`). This works for infinite fibres. Equinumerosity alone supplies no law of random sampling.

The alternative weight condition in `Derivations/Weights.lean:58-75` and `Derivations/Weights.lean:161-191` specifies when comparing evaluations, adding marks or quantifying over systems recovers the same conclusion.

For the converse, if there is no witness then any sound test must be false everywhere. With an empty carrier there may be no word at all. Either way the profiles of three distinct basis vectors coincide. A point and its companion cannot contain all three (`Physics/Inference/Scores.lean:478-512`).

The translations of contexts to pairs preserve the predicates and finite pattern sets (`Physics/Inference/Context.lean:69-94`). Thus `Determination.lean:112-136` gives, at **every** width $n=d+3$,

$$
\operatorname{matchesScores}(\operatorname{patterns}_S(n),p)
\iff m(S)\land p=(I,\theta).
$$

### Which parts of the score are forced?

There are two presentations. The explicit score in `Physics/Inference/Scores.lean:465-476` and `Formulation.lean:67-78` already averages squares and uses $1/n$. The stronger reconstruction in `Physics/Cascade/Opening.lean:18-40` starts with unknown real weights $w$, loss $\ell$ and shift $c$. For sign rows $s$ it uses
$$
C(x)=\sum_s w_s\ell(s^\mathsf T x),\qquad
q_i(x)=C(x+c\mathbf1-e_i).

$$

It requires mass one, invariance under every mask, $\ell(1)+\ell(-1)=2$, a symmetric pairing additive and real homogeneous in the first slot with diagonal $C$, and a matrix $T$ with the complete fibre property
$$
q(y)=q(x)\iff y=x\ \lor\ y=Tx.

$$

This simplifies the existential equality in `Physics/Inference/Scores.lean:10-18`. A singleton fibre is allowed. Merely preserving the score would let the identity work for every shift.

1. The mask between two words sends one to the other. Mass one forces $w_s=2^{-n}$, even without assuming positivity. Pairing opposite rows cancels every odd component (`Physics/Cascade/Opening.lean:42-74`).

2. On $te_1$, twice the diagonal is $\ell(t)+\ell(-t)$. Symmetry and homogeneity scale the diagonal by $t^2$ and the unit condition fixes its value at one. Thus $\ell(t)=t^2+g(t)$ for any **odd function** $g$. For example $t^2+t^3$ gives identical costs (`Physics/Cascade/Opening.lean:104-132`).

3. A single sign flip cancels each mixed second moment. Every diagonal moment is one (`Physics/Frame/Configuration.lean:251-282`). Consequently $C(x)=\|x\|^2$ and polarisation fixes the entire pairing. In coordinates,

   $q_i(x)-q_j(x)=2(x_j-x_i)$. Equal profiles force $y=x+t\mathbf1$. Substitution gives $t(2\sum x_i+2nc-2+nt)=0$.

4. At zero the second root is $2(1/n-c)$. A matrix fixes zero, forcing $c=1/n$. At this centre $T=\theta$ sends $x$ to $x-2\operatorname{mean}(x)\mathbf1$. The record of contrasts and power gives the same fibre, and even an arbitrary completing map is unique (`Physics/Inference/Scores.lean:38-94`, `Physics/Inference/Scores.lean:355-366`).

   The reverse direction recovers the required pairing, homogeneity and costs in `Physics/Cascade/Opening.lean:133-151`.

The support clause in `Determination.lean:510-514` now requires every word of every tested width. The change from unknown scores to explicit ones uses the words step in the reverse direction (`Determination.lean:539-558`). This explains the dependency-closed prefix qualification.

### Why the dimension argument needs a second input

The proof factorises explicitly. Given a comparison $C$, the unique joint pair of a score solution and a realised vacuum set exists exactly when $m(S)$ holds and $C$ has a unique realised set (`Determination.lean:138-150`). Scores alone work at every index. The index equation brings a separate comparison and carries forward the matrix pair at that index.

A realised set is the **whole** zero set of an admissible response. Equal sets count once even for different responses (`Physics/Cascade/Equations.lean:325-328`). The four branches of `Formulation.lean:590-649` and `Physics/Cascade/Equations.lean:356-376` use different carriers. The following is a finite census of distinct outcomes. Some field spaces are infinite.

The four columns give the counts when $(Q(\varnothing),Q(\mathrm{univ}))$ is as indicated, with every proper nonempty set retained.

| Index and dimension | 00 | 01 | 10 | 11 | Reason |
|---|---:|---:|---:|---:|---|
| $d=0$, $D=2$ | 0 | 0 | 0 | 0 | Calibration kills the response required to be nonzero. |
| $d=1$, $D=3$ | 0 | 1 | 1 | 2 | Only the zero Weyl tensor survives. Both constant predicates are permitted. |
| $d=2$, $D=4$ | 1 | 1 | 1 | 1 | There is an admissible response and all such responses give the same proper nonempty set. |
| $d\ge3$, $H=0$ | 0 | 0 | 0 | 0 | Both Boolean responses vanish on the entire test family and fail detection. |
| $d\ge3$, $H\ne0$ | 2 | 2 | 2 | 2 | Two admissible Boolean responses disagree, and both distinguish fields. |

The exclusions and existence use `Physics/Cascade/Equations.lean:339-354` and `Physics/Cascade/Equations.lean:378-432`. In higher dimension the separating test is at $1/\sqrt2$, with a further detection test at $1/2$. In four dimensions a flat or curved patch gives inclusion, and an alternating change of connection on the same frame gives exclusion.

The singleton proof in dimension three uses the vanishing trace-free tensor theorem (`Physics/Cascade/Equations.lean:440-505`). For higher dimensions the shared good field is at parameter one (`Physics/Cascade/Equations.lean:538-556`).

For one filter, `Physics/Cascade/Equations.lean:507-562` proves uniqueness precisely for $d=2$ or $d=1$ with asymmetric endpoints. The actual `stable` test quantifies over **all** such filters, asymmetric ones included (`Determination.lean:516-532`). Taking the always-true filter and using the robustness result gives the equivalence at `Determination.lean:560-566`.

The related `Pass` criterion adds a curvature witness (`Physics/Cascade/Equations.lean:724-756`). A further uniform comparison proves its own dimension selection under its admissibility conditions (`Derivations/FourDimensions.lean:607-615`, `Derivations/FourDimensions.lean:854-904`). These are real exclusions within specified classes. Changing the class needs a new argument.

### How the six entries become a law

`Physics/Cascade/Equations.lean:270-300` types the entries and gives their direct dependencies. The relation is a fork and a join. The definitions of `step` and `run` in `Determination.lean:523-537` are the authoritative test.

| Entry | Direct inputs | Result and proof route |
|---|---|---|
| Words | Source | The entire cube at each width by the witness construction. |
| Scores | Words | All pairs $(I,\theta)$ via `Physics/Cascade/Equations.lean:981-988`. |
| Index | Scores | `choose` combines unique realisation with equality across types. The output is $(2,P(2))$ for **any** family $P$ (`Physics/Cascade/Equations.lean:877-885`, `Physics/Cascade/Equations.lean:990-1002`). Thus $D=d+2=4$ and $n=d+3=5$. |
| Fields | Index | Transport the native field, retain complete membership and apply `fourEquation`. The entry is the set of all qualifying patches (`Physics/Cascade/Equations.lean:1004-1017`). |
| Operators | Index | The reflection and scalar test select the full massive resolvent family on five labels, with positive amplitude and shift parameters left free (`Formulation.lean:670-711`, `Physics/Cascade/Equations.lean:1019-1030`). |
| Planes | Fields and operators | The lift specifies a column, vanishing spatial block and a compatibility test. Each sample requires $\mathrm{Ric}_{00}=-3k^2$, a measured bracket and realised commutators. Existence prevents vacuity. The sample forces $k^2=h^2$, coefficient $-h^2$ and the standard ordered planes (`Physics/Cascade/Equations.lean:901-943`, `Physics/Cascade/Equations.lean:1032-1076`). |

The explicit table is `Physics/Cascade/Equations.lean:962-971`. Local uniqueness propagates along the dependency order, including the first failure of a wrong table (`Physics/Cascade/Equations.lean:1080-1156`). The equivalence of presentations on prefixes and the all-scale proof are `Determination.lean:568-604`.

A patch can be spliced from another row at the same scale (`Determination.lean:607-618`). A unique law can therefore contain many geometries.

The assembly test is additional. It copies the selected sets and matrices, reads the velocity from the planes, demands a thermal extension and evaluates the state on field products (`Physics/Cascade/Equations.lean:1241-1253`).

The explicit generator and phase readout in `Physics/Cascade/PlaneRead.lean:139-166` and the fitted velocity and state theorems then give `builds_iff` (`Physics/Cascade/Equations.lean:1255-1268`). The law has the explicit entries listed at `CASCADE.md:148-171`. The independent necessity tests are unusually informative here. For joint uniqueness all six steps are necessary.

For the law alone the last five suffice even without the witness, because the words have lost their tie to the system. Seven bits of low-width membership remain free, giving 128 choices per scale (`Derivations/Entries.lean:133-158`, `Derivations/Entries.lean:220-226`, `Derivations/Entries.lean:327-343`, `CASCADE.md:107-124`).

### Dynamics, equilibrium and two domains of scale

The positive-scale presentation in `Dynamics.OneStructure` tests the native pair, covariance and field before transport. `readings_iff` identifies the pair, `selected` permits the transport to index two, and `cascade_iff` proves equivalence with the joint test.

Attainment lets one recover a form from its admitted configurations (`Physics/Frame/Configuration.lean:75-100`, `Physics/Frame/Configuration.lean:132-166`, `Physics/Frame/Configuration.lean:187-231`). `Compatibility.same_start` and `same_question` connect the record and kinematic formulations (`Physics/Inference/Scores.lean:116-125`, `Physics/Inference/Scores.lean:142-172`).

The solution predicate is a spinor equation on curves. Reaching each initial datum makes a fitted velocity unique, $-i$ times the Dirac operator (`Physics/Frame/Configuration.lean:407-427`, `Physics/Frame/Configuration.lean:448-493`). In `Equilibrium.Heat` a profile is a flow and a family indexed by positive inverse temperature.

`Extends` requires the eigenmode action, the KMS strip condition at every positive parameter and pointwise convergence to the cold state. The analytic and spectral descriptions agree and determine the profile `resolved` (`Physics/Thermal/Boundary.lean:229-235`, `Physics/Thermal/Boundary.lean:360-390`, `Physics/Thermal/Boundary.lean:412-469`).

Full mode readings plus the product evaluation determine the report (`Physics/Frame/Configuration.lean:554-574`). Stationarity and finite occupation tables alone admit a rival failing KMS (`Checks.lean:621-643`).

For contextual systems the positive comparison reduces to the witness, covered configurations and `resolved` (`Physics/Inference/Context.lean:96-122`). Over real scales `nearby` uses punctured continuation.

The equation taken at zero itself fits no velocity, although the continued law includes a flat patch (`Physics/Cascade/Equations.lean:766-800`, `Physics/Cascade/Equations.lean:825-841`, `Limits.lean:17-35`). Consequently `geometric` holds exactly on nonzero rows.

A further separation condition selects the positive representative (`Determination.lean:346-387`, `Determination.lean:832-853`). Exact row coverage and attainment define model membership (`Physics/Cascade/Equations.lean:1161-1175`, `Physics/Cascade/Equations.lean:1187-1228`).

The one-element system with both predicates true establishes uniqueness of the common law even under the outermost unique quantifier (`Determination.lean:933-943`, `Determination.lean:1024-1039`).

## Where the physical content enters

### The two formulations

The four files in `Bridge` prove that two presentations agree. They sit between formal languages. The physical choices can be located more precisely by looking on **both** sides of each equivalence.

| Interface | What is transported or proved | Choice already present |
|---|---|---|
| `Bridge/Systems.lean:18-41` | Equivalence of systems preserves the witness, patterns and score matching. | The standalone problem uses the squared table on Boolean questions. |
| `Bridge/Carriers.lean:21-61`, `Bridge/Carriers.lean:66-106` | A derivative graph determines an operator. The first-order, spin and ladder constructions agree. | The spin carrier, rotations and Cauchy form have been selected. |
| `Bridge/Carriers.lean:123-169`, `Bridge/Carriers.lean:177-189` | Mode readings fix the field map. Pairing it with its algebra allows a dependent rewrite. Geometry and patch records correspond. | Frame, connection and region are the coordinates of a patch. |
| `Bridge/Equations.lean:20-91`, `Bridge/Equations.lean:102-179` | Response conditions, vacuum membership, image sets and uniqueness transport. The cast of a field reduces using `onlyFour`. | Native comparisons and regularity in `Formulation.lean:599-649` select the class. |
| `Bridge/Equations.lean:190-228`, `Bridge/Equations.lean:237-277` | Reflection, positivity, smooth graphs and resolution are compared. | Inversion of a closed polynomial Laplacian graph on the sphere and the indicated positivity tests are required. |
| `Bridge/Equations.lean:291-366`, `Bridge/Equations.lean:393-438`, `Bridge/Equations.lean:450-472` | Lifts, commutators, quotient tests and the measured bracket give the same joint relation. | The marked axis, signed form, Wick factors and probes appear in `Formulation.lean:722-804`. |
| `Bridge/Laws.lean:14-49`, `Bridge/Laws.lean:62-104`, `Bridge/Laws.lean:109-137` | Transport of profiles and candidates preserves fits, KMS, all configurations and attainment, hence the common-law statement in both directions. | `Formulation.lean:816-833` fixes field evaluation and the meaning of model membership. |

`Solution.lean:13-18` uses the reverse implication of `oneLaw_iff` applied to `commonLaw`. The equivalence was proved pointwise, independently of the resulting uniqueness. In particular, the reference theorem is stronger evidence than a restatement of the standalone conclusion.

### The collected result and its branches

`Determination.lean:657-679` puts direct determination, entailment, score recovery and counting side by side. The succeeding fields include a scalar vacuum identity, root rotations and representation, gauge lift, connections, calibration and finite mixtures (`Determination.lean:680-722`). The proof at `Determination.lean:948-975` supplies these by different theorems.

For instance the weight $w_j=1/(2(j+1))$ satisfies $4w_jw_{j+1}=1/(j(j+3)+2)$. The separate mixture test requires **three** spectral values at $0,4,10$ within a positive finite mixture class. The full selected covariance family and the distinguished vacuum reading are different objects.

`Physics/Cascade/Consequences.lean:86-121` states dimension, geometry, meeting, scale and finite-score readings. The constructor `physical` imports results including the gauge and family facts (`Physics/Cascade/Consequences.lean:374-414`). `Determination.lean:77-105` uses equality to transport them to every model.

`Derivations.lean:224-265` rewrites a run to the determined answer, combines those consequences with further inputs and then proves existence and uniqueness with `Derived`. The implication practice on propositions supplies the witness $(\mathrm{True},\mathrm{True})$. The further comparisons at `Derivations.lean:267-273` state extra hypotheses explicitly.

One example of substantive inversion is `Determination.lean:911-931`. The kernel description and pulse decomposition give injectivity of the combined linear recording. Equal finite ranks give surjectivity. The target consists of one charge, 54 field coordinates and nine further readings, accounting for all 64 complex matrix coordinates (`Determination.lean:793-813`).

The statement concerns the designated current and pulse operators.

### Gravity, sources and temperature

The native four-dimensional comparison tests vanishing of original volumes for matched bivector and vector responses. `fourEquation` uses regularity, matching and `common_einstein` to identify this with the Einstein set (`Physics/Cascade/Equations.lean:363-390`). This step has mathematical content.

The metric identification, Levi-Civita equality and Ricci normalisation are explicit in `Physics/Frame/Geometry.lean:16-29` and `Physics/Frame/Geometry.lean:31-66`. With $a=-H^2$, the coefficient $-3a$ is $3H^2$. In contrast, `Cover.represented` **requires** the field equivalence for a general cover.

Its reference instance supplies a proof, while the general uniqueness transfer uses the equivalence as data (`Determination.lean:154-177`).

| Question | Exact conclusion and its boundary |
|---|---|
| Does a vacuum patch already provide a source? | `Derivations/Gravity.lean:26-45` requires $T=0$ for a sourced equation on such a patch with nonzero coupling. In the separate sourced problem a prescribed volume right side, divided by a proved nonzero gain, gives the same tensor equation for admissible responses (`Derivations/Gravity.lean:302-307`, `Derivations/Gravity.lean:334-354`). |
| Does a cosmology follow? | For the specified radial curvature, tracing forces $a=d$, $b=c$ and $2c+d=3H^2$. With the FLRW shape and positive scale factor one obtains $w=H^2a$ and $u^2+k=H^2a^2$ (`Derivations/Gravity.lean:51-102`). The shape is a hypothesis in `Derivations.lean:209-215`. |
| Which static profile? | On the given open preconnected interval with chart, positivity, differentiability and static curvature, integration yields $f=1-2M/r-H^2r^2$ and constant lapse offset. The charged problem adds $q^2/r^2$ under further data (`Derivations/Gravity.lean:104-168`, `Derivations/Gravity.lean:425-464`, `Limits.lean:501-503`). |
| What fixes temperature? | `Derivations/Gravity.lean:218-245` defines a signed horizon expression and relates its negative at $r=1/H$ to the fall temperature. The derivative form of the area law uses a simple horizon and $G>0$ (`Derivations/Gravity.lean:254-293`). Independently, `Physics/Cascade/FreeFall.lean:217-229` tests the specified circle kernel by holomorphy, edge continuity and balance. The admissible continuation selects $T=H/(2\pi)$ for $H>0$ (`Physics/Cascade/FreeFall.lean:267-303`, `Physics/Cascade/FreeFall.lean:466-473`). A temperature measurement would additionally require a detector model. |

### What the limiting arguments keep fixed

* The geodesic equations in `Limits.lean:291-306` give a drift correction. For twice differentiable motion, a nonzero clock derivative, vanishing speed fraction and bounded squared gradient, the squared acceleration error tends to zero (`Limits.lean:343-388`).

* The static source equation and the smallness and boundedness assumptions of `Limits.lean:138-146` and `Limits.lean:213-219` enter the weighted Poisson test. The score reading recovers the cosmological term. The stated residual tends to zero **iff** the remaining source term $w$ tends to zero (`Limits.lean:398-406`).

* The chosen particle Hamiltonian and canonical equations are specified in `Limits.lean:577-604`. With positive mass and smoothness along the trajectory, the mechanical and Hamiltonian descriptions correspond (`Limits.lean:683-735`). This is an equivalence with a supplied coupling prescription.

* `Limits.lean:769-815` controls the kinetic defect. After removal of rest phase, the mass from the scalar reading gives the strong Schrödinger limit with energies $\omega^2/(2m)$ for each square-summable vector, uniformly in bounded time (`Limits.lean:930-944`, `Limits.lean:1030-1063`). Uniformity over all unit vectors would be a different statement.

### Gauge group, charges and three families

There are several independent appearances of three. Keeping their carriers separate prevents a numerical coincidence from doing the work of an equivalence.

1. **Commutant.** The five-mode data in `Physics/Cascade/Gauge.lean:368-385` specify the energy diagonal $(5,5,5,3,3)/2$ and integer vectors $6Y=(-2,-2,-2,3,3)$, $3Q=(-1,-1,-1,3,0)$. For a matrix $U$, commutation imposes $(E_i-E_j)U_{ij}=0$. This selects precisely the $3+2$ block algebra.

   Its intersection with the special unitaries is $S(U(3)\times U(2))$ by the block determinant formula. The headline in `CASCADE.md:22` uses this reading. `Physics/Cascade/Gauge.lean:642-684` proves the block test on matrices and the charge counts. The determinant-one restriction must be specified when passing to the group.

   The trace condition for a lifted generator is separately recorded at `Determination.lean:702-705`.

2. **Normalisation.** Five times the mean energy minus five times the energy matrix is the stated hypercharge diagonal. Summing on the sixteen even patterns with $y=6Y$, $q=3Q$, $t=2q-y$ gives $\sum t^2=72$, $\sum y^2=120$, $\sum q^2=48$ and $\sum ty=0$. The trace ratio is $(72/36)/(48/9)=3/8$ (`Physics/Cascade/Gauge.lean:613-640`).

   This is an algebraic ratio at that normalisation. Running couplings would require additional dynamics.

3. **Selection of the packet count.** `Physics/Cascade/Occupation.lean:420-443` defines allowed hole counts modulo three, the two-position step, operator weights and the coupling test. Weight conservation, cyclicity and positive equal squared row norms make the total weight vanish.

   Connectivity and a nonzero operator triple restrict moving slots to $r=2,3$ (`Physics/Cascade/Occupation.lean:447-517`). At two the moment cannot vanish. At three it reduces to $4l=2^l$ for $l=m-1$. Testing zero through four and bounding larger $l$ gives $m=5$ (`Physics/Cascade/Occupation.lean:519-559`). Conversely an antisymmetric witness exists.

   The packet bijection gives $3\cdot16=48$ words, plus 33 operators (`Physics/Cascade/Occupation.lean:561-566`, `Physics/Cascade/Occupation.lean:691-719`). The theorem genuinely forces these numbers inside this coupling problem.

4. **Signed representation.** A different calculation uses the 240 roots, two clocks, matchings and signed contraction. The resulting 51 free coordinates carry three copies of $10\oplus\overline5\oplus1\oplus1$. Traces and cubic traces concern the specified directions (`Physics/Cascade/Consequences.lean:180-203`, `Determination.lean:727-758`, `Determination.lean:875-891`).

   These dimensions count a kernel, distinct from the 48 occupation words. Identifying them with observed generations, masses and mixings requires an empirical correspondence.

### What the local checks would check

`Checks.lean:16-52` exercises entailment and subsets. `Checks.lean:262-321` exposes the formulations, domain, counting and score statements. `Checks.lean:523-553` already gives a full-support correlated law invariant under permutations and global negation. `Checks.lean:562-578` checks current and pulse conclusions.

The command at `Checks.lean:582-604` demands exactly `propext`, `Classical.choice` and `Quot.sound` for `determination`, and subsets for a named list including limits. This is a specification of a check, distinct from a fresh run. The public receipt has its own narrower scope.

## A weighted finite-alphabet theorem

Consider $m$ rows encoded from any $k$ symbols by a real code. Repeated rows, zero weights and signed weights are allowed. Let $A$ be the resulting $m\times n$ matrix, $n=d+3$, $w$ its row weights, $G=A^\mathsf T\operatorname{diag}(w)A$, $u=\mathbf1$ and $s(x)=u^\mathsf T x$. Use
$$
q_i(x)=\sum_r w_r\big(A_r(x+cu-e_i)\big)^2.

$$

This extends the quadratic score problem after the loss reduction. It makes no assertion that general non-binary symmetries force a quadratic loss.

**Theorem.** There exists a linear map $T$ satisfying $\{y:q(y)=q(x)\}=\{x,Tx\}$ for every $x$ exactly when
$$
\det G\ne0,\qquad \sigma=s(G^{-1}u)\ne0,\qquad c=1/n.
$$
The companion is unique. With $v=G^{-1}u$ it is $Tx=x-2s(x)v/\sigma$. For arbitrary shifts the corresponding affine map replaces $s(x)$ by $s(x)+nc-1$.

**Proof.** Put $b=y-x$. By symmetry,
$$
q_i(y)-q_i(x)=(y+x+2cu)^\mathsf T Gb-2(Gb)_i.

$$

Thus all differences vanish exactly when $Gb=tu$ and $t(s(y)+s(x)+2(nc-1))=0$. A nonzero kernel vector would give a whole line in the fibre of zero. Hence $G$ must be injective, so it is invertible. Substituting $b=tv$ leaves
$$
t\{2(s(x)+nc-1)+t\sigma\}=0.

$$

If $\sigma=0$, choose $x=e_1-cu$. Every $t$ works, impossible since $v\ne0$. Otherwise the two roots give the stated affine formula. At zero a linear companion must give zero, forcing $nc=1$. At that shift the formula is linear and the equations give both implications. On a singleton fibre the map fixes the point, and on a doubleton it must select the other point. This proves uniqueness.

The formal proof in `InferenceScoreRigidityGeneralization.lean:42-78` exchanges the two finite sums and proves symmetry. The secant and collision lemmas at `InferenceScoreRigidityGeneralization.lean:79-128` work even at singular matrices.

Lines `InferenceScoreRigidityGeneralization.lean:129-178` construct the linear reflection, `InferenceScoreRigidityGeneralization.lean:179-230` exclude the two degeneracies and force centring, and `InferenceScoreRigidityGeneralization.lean:231-250` specialise to $k$ symbols. `weighted_iff` formalises existence. The uniqueness observation above is a separate elementary consequence.

**Sharpness and scope.** For nonnegative weights, $G$ is invertible precisely when the positive-weight rows span, by the sum of weighted squares. Then $\sigma=v^\mathsf T Gv>0$. For signed weights, even invertibility can leave $v$ isotropic.

Equivalently, for invertible $G$ the determinant bordered with $u,u^\mathsf T,0$ is $-\det(G)\sigma$ by subtracting $v$ times the first columns from the last. This gives a second test independent of solving the scalar equation.

| Rows and weights | Direction and verdict |
|---|---|
| Three coordinate rows weighted $(1,2,3)$, optionally normalised | $v=(1,1/2,1/3)$ before normalisation. The centre is $1/3$ and the mirror is oblique in Euclidean coordinates. |
| The same rows weighted $(1,1,0)$ | $e_3$ is invisible for every shift. |
| The same rows weighted $(1,1,-1/2)$ | $v=(1,1,-2)$ has zero sum. Normalising by the total preserves the obstruction. |
| The 27 ternary rows in $\{-1,0,1\}^3$, uniform | $G=(2/3)I$ by sign cancellation and counting. The ordinary mean reflection survives. |

This strictly extends the constant-correlation calculation of `Derivations/Alike.lean:20-44` and `Derivations/Alike.lean:58-103`. There $G=(1-r)I+ruu^\mathsf T$, so the exceptional eigenvalues vanish at $r=1$ or $r=-1/(n-1)$. Else $v$ is parallel to $u$ and the companion is unchanged. In general $T=\theta$ precisely when $Gu$ is parallel to $u$ in the regular class.

The first example above and the correlated counterexample below fall outside the constant-correlation family. The extension is relative to this source, with no claim of historical priority.

## Four single-premise perturbations

Minimality here means changing one indicated condition while exhibiting the retained equations. The first two use the smallest allowed width. The third uses the smallest carrier with distinct endpoints. The fourth uses one component at one point to disprove a universal reading.

### 1. Release independent answer reversals

On all eight signs of width three set $w_s=(2+s_1s_2)/16$. Four rows have weight $3/16$, four have $1/16$. Mass, strict positivity, global negation, unit square loss and symmetric bilinearity survive. Flipping only the first sign exchanges the weights. Direct summation gives
$$
G=\begin{pmatrix}1&1/2&0\\1/2&1&0\\0&0&1\end{pmatrix},\qquad
v=(2/3,2/3,1),\qquad \sigma=7/3.

$$

The determinant is $3/4$. At $c=1/3$ the theorem supplies the complete linear partner $x-(4,4,6)s(x)/7$. Both uniformity and the canonical pair fail. This example deliberately separates two correlations. The permutation-invariant example at `Checks.lean:523-537` instead retains the original reflection. For all-width compatibility one can use uniform weights at every other width.

### 2. Release the unit of loss

Keep the same signs, uniform weights and $c=1/3$. Take $\ell(t)=2t^2$. Then $\ell(1)+\ell(-1)=4$, the symmetric pairing is $2I$ and every profile doubles. All fibres and $\theta$ survive. More generally every nonzero common multiple works, with negative multiples allowed by the algebraic clauses. The zero multiple loses completeness. The missing equation calibrates the scale.

### 3. Allow unequal treatment of the two endpoints

For $d=1$ the field space is $\{0\}$, and the false and true responses realise $\varnothing$ and $\{0\}$. Choose $Q(V)$ to mean $V$ is nonempty. It retains every informative set, vacuously here, and selects exactly the full set. The dual choice $V\ne\mathrm{univ}$ selects the empty set. Equal endpoint decisions give either zero or two.

Thus this refutes a fixed-filter dimension claim with symmetry removed. `Result.counting` already states the escape (`Determination.lean:670-679`). To change the six-step result one would also have to replace the universal `stable` test by the chosen individual test.

### 4. Release the identification with the field equation

There is no single empirical axiom in `Bridge` to delete. The relevant formal test is to keep a reduct and ask whether its expansions agree on a proposed field reading. In the covered comparison retain the field bijection, admissibility, vacuum predicate and liveness. Remove only `Cover.represented` (`Determination.lean:157-161`).

Take the native reference at $H=0$ with the identity bijection. Keep every mathematical datum, including the score and the uniquely realised set. In one reading the coefficient in $\mathrm{Ric}_{ij}=(-3a)g_{ij}$ is $a=0$. In a second decoder change just its output to $a=-1/3$ there.

The flat frame, zero connection and full domain are a proved member (`Physics/Cascade/Equations.lean:440-458`). The time-time equation now reads $0=-1$ instead of $0=0$. The right side minus the left side is $-1$. This is an exact rational witness on the jet, with zero derivatives of the constant frame. No discretisation of the differential equation is needed.

For a strictly positive scale the same discrepancy can be tested at $H=1$ on a retained patch, whose existence and Ricci equation follow from `Physics/Frame/Geometry.lean:68-79`. The native coefficient $-1$ gives $-3$ in the time-time slot. A decoder adding one to $\Lambda$ gives $-4$. The altered decoder fails the original identification.

This is underdetermination of a **new external reading** once the identification is omitted. The native `fourEquation` theorem remains true. Deleting a translation lemma from a proof library cannot falsify it.


## What survives when the names are removed?

**Stage A.** Retain the carriers, maps and quantifiers. **Stage B.** Require a commuting equation and specify which extra choices make it true. The distinction between a distribution, a channel preserving it and the time evolution of an observable decides this comparison.

### From predicates to a finite probability space

The two predicates in `Physics/Inference/Context.lean:13-29` supply no endomorphism on the context set. Even the relation on pairs in `Physics/Inference/Context.lean:51-53` can relate every pair to every other. A single witness makes every Boolean word attainable by choosing the questions to match that word (`Physics/Inference/Context.lean:42-49`).

Hence all inhabited cases with a consistent inference have the same word sets. The common solution in `Determination.lean:620-644` cannot recover distinctions erased there. The prefix closure concerns dependencies between tests (`Determination.lean:568-577`). Iterating a state update would require another map.

There is an exact finite identification. Take $n=d+3$, $X=\{0,1\}^n$ and choose an injection of the $n$ coordinates into the mode set. The normalised weights invariant under reversals in `Physics/Cascade/Opening.lean:18-52` and the table of the tracial state in `Physics/Thermal/Equilibrium.lean:71-85` both give $\mu(\omega)=2^{-n}$. This is the endpoint $b=0$.

The parameter type in `Physics/Thermal/Boundary.lean:412-426` has $b>0$.

Write $s_i(\omega)=2\omega_i-1$ and $Jx=\sum_i x_i s_i$. Flipping one bit cancels each off-diagonal average involving it (`Physics/Frame/Configuration.lean:249-266`), so $J^*J=I$ with the uniform probability inner product on functions. Thus $J$ embeds the score pairing isometrically. For a coordinate permutation $U$, let $T$ permute the bits so that $s(T\omega)=U s(\omega)$. Pullback $W_T f=f\circ T$ satisfies

$$
W_T J=J U^{\mathsf T}.
$$

This is an intertwiner, including the reversal of composition under pullback. On row laws, the channel $K_T(x,y)=[y=Tx]$ composes in time order and preserves $\mu$. The source channel criterion applies even at zero by `Physics/Thermal/Spectrum.lean:60-68`, `Physics/Thermal/Spectrum.lean:125-126` and `Physics/Thermal/Spectrum.lean:188-196`.

The permutation is a choice within that criterion. At $b>0$, a permutation preserves the table precisely when it preserves the level of every configuration. Cancel the common partition function and use injectivity of the exponential in `Physics/Thermal/Statistics.lean:97-99` and `Physics/Thermal/Statistics.lean:133` with the Gibbs formula above.

For bit permutations it suffices to check configurations having a single bit set, since levels add.

### What the specified flow actually does

For fitted velocity the flow is `fieldEvolution` (`Physics/Thermal/Boundary.lean:428-439`). A lowering operator has frequency $g_i$, its adjoint has frequency $-g_i$, and products add frequencies. Consequently their product $N_i$ has frequency zero and is fixed at every time.

See `Physics/Thermal/Spectrum.lean:234-238`, `Physics/Thermal/Spectrum.lean:650-677` and `Physics/Spinor/Weyl.lean:441`. Each block is a product of choices between $N_i$ and $1-N_i$ (`Physics/Thermal/Statistics.lean:23-24`, `Physics/Thermal/Statistics.lean:60-64`, `Physics/Thermal/Statistics.lean:95-99`). The automorphism therefore fixes each block individually.

The blocks are nonzero, orthogonal and exhaustive by `Physics/Thermal/Equilibrium.lean:339-347` and `Physics/Thermal/Equilibrium.lean:391-399`.

It follows that $A(f)=\sum_\omega f(\omega)\,\mathrm{block}_\omega$ is injective, by multiplying by one block at a time. If any sampled time $t$ were to implement $T$ on this algebra, we would have
$$
A W_T=\alpha_t A=A.

$$

Injectivity forces $T=I$. This concerns the specified number measurements only. More generally a homomorphism from **all** additive real times into permutations of $m$ labels is trivial, since $\rho(t)=\rho(t/m!)^{m!}=I$. The time composition law is in `Physics/Quantum/Field.lean:404-415` and `Physics/Quantum/Field.lean:427-432`.

The latter obstruction alone would leave discrete sampling open. The block calculation covers discrete sampling for these observables as well.

### A horizon test and a guarded realisation

Now take any finite permutation $T$ on $X$ preserving a strictly positive rational law $\mu$. Choose an onto observation $\Pi$ from $X$ to $Y$. Set $p=\Pi_*\mu$, $Lf=f\circ\Pi$, $E=LL^*$, $P=L^*W_TL$ and $B=(I-E)W_TL$. Use probability adjoints throughout. Orthogonal decomposition gives
$$
W_TL=LP+B,\qquad P^*P+B^*B=I.

$$

Here $B=0$ exactly when $\Pi T=\bar T\Pi$ for a label permutation $\bar T$. Test all indicator functions and use surjectivity. At that point compression respects all powers. See `our_continuum_orda/CONTINUUM_EQUILIBRIUM_RESOLUTION_SYNTHESIS.md:27-51` and `our_continuum_orda/CONTINUUM_EQUILIBRIUM_RESOLUTION_SYNTHESIS.md:61-86`.

Keep the four-bit trace table and first-bit sensor fixed. Compare two channels by the number of distinct length-$R$ windows and the impurity $\sum_j\|B e_j\|^2_\mu$.

| Update on $(a,b,c,d)$ | Window counts for $R=1,2,3,4$ | Impurities for $R=1,2,3$ | First stable length $R^*$ |
|---|---|---|---|
| Identity on the measured blocks | $2,2,2,2$ | $0,0,0$ | $1$ |
| Chosen rotation $(b,c,a,d)$ | $2,4,8,8$ | $1/2,1/2,0$ | $3$ |

For the rotation, the first two windows append an independent fair bit under the uniform law. The third window determines the fourth symbol. Already at length one $P$ has two identical fair rows, so $P^3=P\ne I=L^*W_T^3L$. This separates conditioning at every step from observing after three steps.

The fourth **window** repeats the first bit, whereas the fourth **prefix** in `our_continuum_orda/CONTINUUM_EQUILIBRIUM_RESOLUTION_SYNTHESIS.md:88-105` reveals the hidden bit.

An exact construction connects this test to all four laws of `our_keystone/THE_2026_KEYSTONE_MAGNUM_OPUS.md:13-30`. Use controls $X$ and a separate terminal $t$ with a fresh label. Start anywhere in $X$. From $x$ allow a tick to $Tx$ transporting $f\in\mathbb{Q}^Y$ by $P$, or a finish to $t$ transporting it by $I$. Disable both at $t$. Guard every live edge.

| Law | Supplied data and test |
|---|---|
| A1 | Accounts and increments vanish. |
| A2 | Reference and storage forms are $G=\operatorname{diag}(p)$, with cap one. Tick loss is $G-P^{\mathsf T}GP=B^{\mathsf T}\operatorname{diag}(\mu)B$. Finish loss vanishes. |
| A3 | Save the predecessor tag and, on ticks, $Bf$. Recover $f=P^*(Pf)+B^*(Bf)$. On finish retain the output vector. All entries of the observable tuple already agree within each fibre except possibly the tick successor label. Hence A3 holds exactly when $B=0$. |
| A4 | Ticks cost zero and finishes cost one. Potential zero on $X$ and one at $t$ makes every live edge tight. Immediate finish attains the bound. |

Thus the first stable window is exactly the first one passing all four tests **in this construction**. Even a split passes the energy inequality and permits guarded recovery. The journal, prices and goal are additional data.

### A separate obstruction on score fibres

Let $q$ be the centred score and $\theta x=x-2\operatorname{mean}(x)\mathbf{1}$. Its fibres are $\{x,\theta x\}$ by `Physics/Frame/Pairing.lean:275-276`, `Physics/Inference/Scores.lean:38-42` and `Physics/Inference/Scores.lean:355-366`. A rational linear map $F$ on the coordinate space induces a function on score records exactly when
$$
F\theta=F\quad\text{or}\quad F\theta=\theta F.

$$

Indeed descent says every vector lies in the union of the two difference kernels. Two proper subspaces cannot cover the space. If neither contains the other, adding one vector from each outside their intersection misses both. The converse follows on each fibre.

Coordinate permutations pass. The isometry $D=\operatorname{diag}(-1,1,1)$ fails. The vectors $\mathbf{1}$ and $-\mathbf{1}$ have the same record, while their images have opposite nonzero first-to-second contrasts. Thus even a mask preserving the probability law and the quadratic norm need not preserve the score quotient.

**NO_FORCED_LINK.** There is an exact common finite pairing and a conditional guarded construction. Neither the predicates nor the score select a sensor or transition. The specified flow fixes the measured blocks, excluding the rotating channel on them. A nontrivial horizon would require an independently justified update and observation, and a guarded control claim would also require the extra control data.


## What transfers between the four developments?

The physics introduction links to *The First Principle* (`README.md:6`). The local physics package declares Mathlib as its external dependency (`lakefile.lean:5-22`). Following the local import headers from `Solution` reaches 79 project files including the entry point. None imports the companion proofs. A matching definition can support a mathematical comparison.

Reusing a theorem requires checking its hypotheses afresh.

### The First Principle and the information retained by a witness

There is an exact forgetful map. Drop `singleton` from the companion's `Consequence` and retain the two predicates. The resulting physics system has exactly the same consistent pairs and therefore the same `MU` truth value.

In the opposite direction a witness `(g,c)` supplies a constant singleton map with value `g`, but gives no reason for every sentence to follow from its singleton. For instance take a single consistent context and two sentences with only the first valid. The witness exists and singleton reflexivity fails for the second sentence.

See `emad_tfp/proof/Foundation/Existence.lean:11-38` and `Physics/Inference/Context.lean:13-29`.

The source itself demonstrates the limit. Two reflexive, transitive practices pass the witness test and disagree on a sequent. A denial argument separately needs assertion soundness (`emad_tfp/proof/Foundation/Existence.lean:46-53`, `emad_tfp/proof/Foundation/Existence.lean:62-85`, `emad_tfp/proof/Foundation/Existence.lean:95-105`).

In the one-premise version, a universal implication from bare `MU` to a fixed proposition independent of the practice is equivalent to that proposition, by instantiating the unit identity practice (`emad_tfp/proof/Foundation/SingleProposition.lean:11-26`). This argument leaves room for conditional theorems about objects that depend on the system, including `physicalModels S`.

The ten results in the companion separate into the following steps. The exact handovers matter because several use different additional data (`emad_tfp/manuscript/CLAIMS.md:5-16`).

| Results | Data and conclusion | Evidence |
|---|---|---|
| 1 | A consistent singleton and singleton reflexivity suffice for a witness. | `emad_tfp/proof/Foundation/Existence.lean:32-38` |
| 2, 3 | Invariance along fibres is equivalent to a single-valued transported graph. Surjectivity gives existence everywhere. The saturated report is unique pointwise even with several answer classes. One class requires a witness and pairwise equivalent admissible outputs. | `emad_tfp/proof/Edition/RelationalMethod.lean:11-61`, `emad_tfp/proof/Edition/RelationalMethod.lean:67-84` |
| 4 | Disjoint additivity reconstructs sums of atom counts on lists without duplicates. Positive denominators give the conditional product. Equal calibration increments give the event proportion by cross multiplication. | `emad_tfp/proof/Edition/Cascade.lean:14-29`, `emad_tfp/proof/Edition/Cascade.lean:64-73`, `emad_tfp/proof/Edition/Cascade.lean:90-97` |
| 5 | On supported finite laws, aligned logarithmic data, faithful accounting and the stated algebraic rules fix relative entropy up to one positive scale per cost. The explicit formula uses a correct support mask. | `emad_tfp/proof/Edition/ScopedKL.lean:23-44`, `emad_tfp/proof/Edition/ScopedKL.lean:61-80` |
| 6 | Disintegrating a positive-total count table gives a marginal and a channel. Their joint recovers the table up to common scale. A row of zero marginal mass is immaterial. | `emad_tfp/proof/Edition/MeasuredJointLaw.lean:32-58`, `emad_tfp/proof/Edition/MeasuredJointLaw.lean:68-80` |
| 7, 8 | A live mark and partitions identify the reached chart with the Bayes cells and the relative entropy optimum. A uniform reference gives counting maximum entropy. On the supported signal face the signed rational cuts of the cell sum match those of the event surprise exactly for reached charts. | `emad_tfp/proof/Edition/FiniteRecords/MarkedLearningFull.lean:21-35`, `emad_tfp/proof/Edition/FiniteRecords/MarkedLearningFull.lean:57-63`, `emad_tfp/proof/Edition/HistoryKLDetermination.lean:18-46` |
| 9 | The same posterior enters a finite window bound under product sampling. The true state must have positive posterior mass and its channel row must differ from each supported rival's row. The proof combines three update results with a separate learning theorem. | `emad_tfp/proof/Edition/FiniteRecords/MarkedLearningFull.lean:37-80` |
| 10 | For positive terminal mass and a positive test denominator, intermediate posterior averaging agrees with averaging under the composite channel's posterior. | `emad_tfp/proof/Edition/PosteriorComposition.lean:142-152` |

Two independent checks sharpen the comparison.

* **What does a calibration determine?** With live triples at each step, relative odds multiply, hence a unit bit gives `f(n)=2^n`. The rival `2^(n^3)` agrees at zero and one but gives 256 instead of 4 at two.

  Separately, for a supported nonempty mark consisting of permutations of one count list, the before and after readings cancel a common multiplicity, yielding the finite cost code. These are different inputs from answer reversal and quadratic score normalisation.

  See `emad_tfp/proof/Edition/OddsSoftmax.lean:41-57`, `emad_tfp/proof/Edition/OddsSoftmax.lean:80-103` and `emad_tfp/proof/Edition/MarkedTypeReading.lean:103-119`.

* **What does a record determine?** Apply the graph test to the physics observation of contrasts and power. Its fibre is exactly the set consisting of `x` and `theta x` (`Physics/Inference/Scores.lean:31-70`). Thus a scalar answer descends to attained observations precisely when it agrees at these two points for every `x`.

  The mean itself fails on a nonzero constant vector, since negation preserves zero contrasts and power. This is a direct use of the companion's method. No probability table is required.

I checked all 197 source digests against the companion's manifest. Its own Lean 4.34.1 record reports a combined kernel count of 6,926 and zero axioms, unsafe or partial declarations (`emad_tfp/proof/receipt.json:3`, `emad_tfp/proof/receipt.json:8-206`, `emad_tfp/proof/receipt.json:97103-97116`). Digest agreement establishes source identity relative to that manifest. The kernel figures are reported results.

### A dot product and the choice of field law

I consulted the author's review note (`emad_dot_product/COMMON-ANALYSIS-ERRORS.md:14-23`) and checked the scope against the frozen paper, section 1 and Theorem 1, and the declarations. The PDF, TeX and Lean file match the three release digests (`emad_dot_product/release.json:9-21`).

The setting is a real affine space of dimension at least two with real scalar readings. The paper fixes sum, product and symmetry rules and prescribes lattice moments for maximum entropy. For each positive pair of scales the target is a free centred Gaussian field with covariance `ℏ(-Δ_g + m²)⁻¹` (`emad_dot_product/paper/A_Dot_Product_Is_All_You_Need_Final.tex:75-94`). Three different uniqueness questions arise.

1. Rotations mixing two independent copies preserve the product law by hypothesis. Gaussianity in one dimension follows. Independent fair signs fail the symmetry since a rotation through 45 degrees creates a zero first coordinate with probability one half (`emad_dot_product/lean/A_Dot_Product_Is_All_You_Need_Final.lean:350-352`, `emad_dot_product/lean/A_Dot_Product_Is_All_You_Need_Final.lean:428-435`).

2. The two traces select the lattice precision in the entropy argument. Positive stiffness requires `tr(LC)/tr(C) < tr(L)/N` for the nonconstant spectrum with positive inverse weights. The box limit holds both scales fixed.

   Separately a positive radial polynomial precision of degree at least two admits a negative reflected test with an actual real smear (`emad_dot_product/paper/A_Dot_Product_Is_All_You_Need_Final.tex:253-261`, `emad_dot_product/lean/A_Dot_Product_Is_All_You_Need_Final.lean:658-678`, `emad_dot_product/lean/A_Dot_Product_Is_All_You_Need_Final.lean:38610-38619`).

3. The predicate `MassiveReadingLaw` already specifies finite characteristic functions. Its equivalence to equality with the constructed measure is uniqueness given those data.

   The stronger package separately proves convergence, uniqueness of box limits, reconstruction on the plane, evolution and the twelve Table 1 statements (`emad_dot_product/lean/A_Dot_Product_Is_All_You_Need_Final.lean:41943-41967`, `emad_dot_product/lean/A_Dot_Product_Is_All_You_Need_Final.lean:42053-42074`,

   `emad_dot_product/lean/A_Dot_Product_Is_All_You_Need_Final.lean:42163-42193`). The more general evolution result still requires conditional independence, reflection, stationary shifts and continuity on a total family (`emad_dot_product/lean/A_Dot_Product_Is_All_You_Need_Final.lean:43884-43897`).

The scalar theorem therefore leaves the numerical scales and the choice of matter content open.

### Chirality and the meaning of three copies

The companion proves an all-rank classification within a demanding domain. Start with a finite-dimensional compact real Lie algebra, an effective proper subalgebra and a complex commutant equivalence on the entire orthogonal complement. A nonzero full mixed cubic radical of the canonical half is equivalent to identification with the fixed compact exceptional pair.

A single ambient isomorphism carries the isotropy, radical and both oriented eigenspaces. The proof reduces to the fixed case or an orthogonal alternative, transports the latter's hypotheses and excludes it using the zero radical theorem (`emad_chirality/CubicAnomaly/Fixed/GlobalClassification.lean:27-65`).

The identified pair is E₈ over E₆ and the family algebra su(3), with a 27 times 3 half up to duality (`emad_chirality/README.md:28-48`, `emad_chirality/formal/README.md:71-85`).

The split between construction and proof is visible in the types. `Matter81` is defined as three copies of `Matter27`, each with a family of dimension 15, a vector-like pair and two singlets (`emad_chirality/CubicAnomaly/Fixed/MatterSpectrum.lean:78-128`). The crucial step is an equivariant equivalence to the actual exceptional matter space under the selected embedding.

That space splits into the 45 family dimensions and a self-dual 36-dimensional remainder (`emad_chirality/CubicAnomaly/Fixed/E8Matter.lean:34-69`). Counting an index alone would miss this theorem.

Likewise the determinant-one block group and the cover with phase powers −2 and 3 are specified. Surjectivity, the quotient isomorphism, central cyclic kernel of order six and charge condition `6 ∣ q + 2t + 3s` are proved (`emad_chirality/CubicAnomaly/Fixed/StandardModelGroup.lean:31-42`, `emad_chirality/CubicAnomaly/Fixed/StandardModelGroup.lean:78-80`,

`emad_chirality/CubicAnomaly/Fixed/StandardModelGroup.lean:121-152`, `emad_chirality/CubicAnomaly/Fixed/StandardModelGroup.lean:230-253`, `emad_chirality/CubicAnomaly/Fixed/StandardModelGroup.lean:280-292`).

The release explicitly leaves uniqueness of the selected Standard Model subalgebra, exceptional group integration and global anomaly cancellation outside that claim (`emad_chirality/README.md:60-67`). The bare witness supplies none of the compact-pair hypotheses.

### What the public receipt certifies

The two saved responses for `a0d6d58a42c7` are byte-identical HTML, including the copy labelled as a JSON request. They supply one record. It reports acceptance for **one main theorem**, `Physics.oneLaw`, built through `Solution` with Lean 4.35.0. The page lists 2,549 declarations and 46 modules in its build summary, and 227 files in a separate source check.

It reports no proof holes in the main theorem's dependencies, no native decision shortcut and only the allowed foundations `propext`, `Classical.choice` and `Quot.sound` (`isitsolved_html/receipt_a0d6d58a42c7.html:38-41`, `isitsolved_html/receipt_a0d6d58a42c7.html:51`, `isitsolved_html/receipt_a0d6d58a42c7.html:172-175`).

The printed quantifier order agrees with `Solution.lean:13-18` (`isitsolved_html/receipt_a0d6d58a42c7.html:47`). One candidate works across all systems. For each system membership means the witness exists and the candidate equals that common law.

The local definition demands existence at every positive calibration and exact agreement with `geometricFor` on every configuration (`Formulation.lean:814-833`). The physical interpretation rests on that specification.

The public checkout pin (`isitsolved_html/receipt_a0d6d58a42c7.html:166-169`) differs from the supplied checkout, which also contains 227 Lean files. The pinned commit object was absent locally. The reported build counts and the local source import count measure different things. Neither establishes a replay of the supplied tree.

The local verification script separately names derivations, limits, reflection, checks and replay (`lakefile.lean:54-64`). The page's submission templates are drafts (`isitsolved_html/receipt_a0d6d58a42c7.html:50-54`). Acceptance supplies evidence for the pinned formal statement, leaving empirical adequacy and the other targets to separate tests.



## Declaration register

The register counts named proof commands in the supplied source. Each row gives the declaration line, source name (qualified where a file changes namespace), role and the opening of the result type. Backticks preserve the source spelling. The mark **p** denotes a private theorem. Whitespace is condensed and **…** marks a cut.

The type excerpts omit the preceding parameters and hypotheses. In particular a displayed equality can be conditional on several premises. Read the cited declaration before reusing it.

**A** marks mathematical constraints, including rigidity, classification, sharp counterexamples and the auxiliary identities needed to establish them. A support calculation such as a derivative carries no separate uniqueness claim. **B** marks the use of a specific representation, physical reading, field equation or assembled law.

A B row can itself prove a difficult uniqueness theorem within that choice. The letters classify roles in the argument. They carry no judgement about proof difficulty. When both roles occur, the use of a physical identification in the principal conclusion takes priority. A classification of abstract admissible sets, for instance, concerns a mathematical class.

Identifying one of those sets with a specified physical equation adds a bridge.

The source distinguishes fields of propositions from named proofs. In particular `Result.score` and `Result.counting` are A claims inside a mixed B package. Their types are at `Determination.lean:666-675` and their witnesses at `Determination.lean:951-952`. The register does not count structure projections, definitions, local proof terms or compiler-generated declarations as additional theorems.

Three examples explain the boundary. The moment condition and the two singular parameters in `Derivations/Alike.lean:61-63` give an A test for completion. The assignment of the signed temperature in `Derivations/Gravity.lean:218-220` is a definition. Its consistency with the chosen horizon derivative at `Derivations/Gravity.lean:229-231` is a B result.

The area differential at `Derivations/Gravity.lean:254-257` further requires a simple horizon.

| Scope | A | B | Theorems | Private subset |
| --- | ---: | ---: | ---: | ---: |
| Determination.lean | 18 | 24 | 42 | 40 |
| Derivations/ (118 files) | 847 | 670 | 1517 | 472 |
| Requested scope | 865 | 694 | 1559 | 512 |
| Derivations.lean (additional index) | 0 | 4 | 4 | 0 |
| Total shown | 865 | 698 | 1563 | 512 |

### Determination

The score and counting arguments separate at `Determination.lean:140-150` and `Determination.lean:659-675`. A cover already carries the Einstein equivalence at `Determination.lean:157-161`. The geometric rows and their exact coverage at `Determination.lean:348-357` fix the candidate class. The large package assembles independent inputs at `Determination.lean:948-1040`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Determination.lean:77` | `Physics.closed` **p** | B | `Determination allWords raw` |
| `Determination.lean:118` | `Physics.cube_eq` **p** | A | `Equilibrium.Context.patterns S = cube` |
| `Determination.lean:125` | `Physics.scored` **p** | A | `InferenceOpening.matchesScores (Equilibrium.Context.patterns S (d+3)) p ↔ S.MU ∧ p = pair d` |
| `Determination.lean:143` | `Physics.factor` **p** | A | `(∃! z, joint S d C z) ↔ S.MU ∧ ∃! V, realized C V` |
| `Determination.lean:166` | `Physics.surviving` **p** | B | `realized C V ↔ V = {f \| einstein ground (-(h^2)) (c.patch f).val}` |
| `Determination.lean:194` | `Physics.continuation` **p** | B | `Continuation S h` |
| `Determination.lean:213` | `Physics.live` **p** | A | `S.MU` |
| `Determination.lean:217` | `Physics.original` **p** | B | `rows S h.val n p C g r a ↔ Equilibrium.Context.comparison S h n p C g r a` |
| `Determination.lean:225` | `Physics.source_eq` **p** | A | `source S = allWords` |
| `Determination.lean:229` | `Physics.rows_answer` **p** | B | `z ∈ models (rows S) ↔ z = determinedLaw` |
| `Determination.lean:234` | `Physics.contextual` **p** | B | `Determination (source S) (rows S) ↔ S.MU` |
| `Determination.lean:246` | `Physics.separates_positive` **p** | A | `separates H p → 0 < H` |
| `Determination.lean:256` | `Physics.pair_separates` **p** | A | `separates H (pair d) ↔ 0 < H` |
| `Determination.lean:269` | `Physics.oriented` **p** | A | `preserves H t w ↔ 0 < H ∧ \|w\| = conformal H t ^ (-3/2 : ℝ)` |
| `Determination.lean:313` | `Physics.intrinsic` **p** | B | `Intrinsic h` |
| `Determination.lean:359` | `Physics.physical_iff` **p** | B | `geometric S H n p C g r a ↔ H ≠ 0 ∧ rows S H n p C g r a` |
| `Determination.lean:368` | `Physics.admissible` **p** | B | `(∃ n p C g r a, geometric S H n p C g r a) ↔ S.MU ∧ H ≠ 0` |
| `Determination.lean:378` | `Physics.exact_answer` **p** | B | `z ∈ physicalModels S ↔ S.MU ∧ z = fixedLaw` |
| `Determination.lean:400` | `Physics.readings_iff` **p** | B | `readings S T x y (H,C) ↔ S.MU ∧ 0 < H ∧ 2*(1+H^2)^2+1/3 = T ∧ ∃ p, Equilibrium.Round.presents C p ∧ Equilibrium.Round.line p 0 = x ∧ …` |
| `Determination.lean:438` | `Physics.three_readings` **p** | B | `(∃! u : ℝ × Cov, readings S T x y u) ↔ S.MU ∧ 7/3 < T ∧ 0 < x ∧ x < y` |
| `Determination.lean:501` | `Physics.Entailment.undo` **p** | A | `relabel S a ha f (relabel S a ha g T) = T` |
| `Determination.lean:539` | `Physics.Entailment.compare` **p** | A | `compatible A P ↔ scoring A P` |
| `Determination.lean:560` | `Physics.Entailment.invariant` **p** | A | `stable (formulation h d) ↔ ∃! V, realized (formulation h d) V` |
| `Determination.lean:568` | `Physics.Entailment.equations` **p** | A | `(∀ i ∈ J, step (source S) h i x) ↔ Passes (source S) h J x` |
| `Determination.lean:579` | `Physics.Entailment.chain` **p** | B | `run S y ↔ S.MU ∧ y = (values, determinedLaw)` |
| `Determination.lean:613` | `Physics.Entailment.splice` **p** | B | `Independent (rows S)` |
| `Determination.lean:638` | `Physics.Entailment.facts` **p** | B | `Facts S` |
| `Determination.lean:875` | `Physics.clockTable` **p** | A | `TwoClocks.Statement` |
| `Determination.lean:878` | `Physics.signedGraph` **p** | A | `Pairing.GraphFacts` |
| `Determination.lean:881` | `Physics.visibleLift` **p** | B | `Closure.GaugeLift 3` |
| `Determination.lean:884` | `Physics.rotationData` **p** | A | `Rotation.Facts` |
| `Determination.lean:887` | `Physics.orderedMatchings` **p** | A | `Rotation.Matchings` |
| `Determination.lean:890` | `Physics.cartanSigns` **p** | A | `Pairing.SignedContraction` |
| `Determination.lean:893` | `Physics.currentData` **p** | B | `MaxCurrent.Facts` |
| `Determination.lean:896` | `Physics.radiationData` **p** | B | `Radiation.Facts` |
| `Determination.lean:899` | `Physics.inverseData` **p** | B | `Radiation.Inverse.Facts` |
| `Determination.lean:902` | `Physics.eightData` **p** | B | `EightCurrent.Facts` |
| `Determination.lean:905` | `Physics.transportData` **p** | B | `EightMaxwell.Transport` |
| `Determination.lean:908` | `Physics.pulseData` **p** | B | `EightPulse.Facts` |
| `Determination.lean:913` | `Physics.reconstruction` **p** | A | `∃! M, EightMaxwell.records M (EightMaxwell.decode a Z) ∧ EightPulse.read M = Y` |
| `Determination.lean:936` | `Physics.commonLaw` | B | `∃! law : Candidate, ∀ (L : Type u) (G : Type v) (S : Consequence L G) (z : Candidate), z ∈ physicalModels S ↔ S.MU ∧ z = law` |
| `Determination.lean:948` | `Physics.determination` | B | `Result.{u,v}` |

### AdvectedFlow

The band calculation uses the ladder in `Derivations/AdvectedFlow.lean:91-107` and the wave, velocity and pressure in `Derivations/AdvectedFlow.lean:230-242`. The limiting vortex depends on this choice of field.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/AdvectedFlow.lean:27` | `base` **p** | B | `Consequences y.2` |
| `Derivations/AdvectedFlow.lean:37` | `trace_pair` **p** | A | `2 * τ (star (lower i) * (P * lower i)) = τ P` |
| `Derivations/AdvectedFlow.lean:48` | `spectral` **p** | B | `(y.2.2 h).flow s (lower i) = phase (gap i) s • lower i` |
| `Derivations/AdvectedFlow.lean:53` | `carrier` | B | `corr y.2 h τ (lower i) s = phase (gap i) s` |
| `Derivations/AdvectedFlow.lean:61` | `autocorrelation` | B | `corr y.2 h τ (field e k) s = ∑ σ, phase (gap (k σ)) s * (1/(2:ℂ)^n)` |
| `Derivations/AdvectedFlow.lean:95` | `inj` | A | `Function.Injective f` |
| `Derivations/AdvectedFlow.lean:109` | `add` **p** | A | `phase (a+b) s = phase a s * phase b s` |
| `Derivations/AdvectedFlow.lean:116` | `half` **p** | A | `(1 + phase (2*a) s)/2 = phase a s * Real.cos (a*s)` |
| `Derivations/AdvectedFlow.lean:128` | `branch` **p** | A | `phase (gap (line f d σ)) s = phase (n+3/2) s * ∏ j, phase (if σ j then 2*(d:ℝ) else 0) s` |
| `Derivations/AdvectedFlow.lean:139` | `band_corr` | B | `corr y.2 h τ (band p d n) s = phase (n+3/2) s * (phase d s * Real.cos (d*s))^n` |
| `Derivations/AdvectedFlow.lean:167` | `envelope_eq` | B | `envelope y.2 h τ p d t n = signal y.2 h t i j n` |
| `Derivations/AdvectedFlow.lean:180` | `multiplier_eq` | B | `multiplier y.2 h τ p m t n = ratio y.2 h t i j l n` |
| `Derivations/AdvectedFlow.lean:190` | `diffusion` | B | `Tendsto (multiplier y.2 h τ p m t) atTop (𝓝 (decay (eigenvalue m) t))` |
| `Derivations/AdvectedFlow.lean:198` | `all_modes` | B | `(∀ᶠ n in atTop, Summable (fun m => ‖(multiplier y.2 h τ p m t n : ℂ) * coeff g m - coeff (heat t g) m‖^2)) ∧ Tendsto (fun n => ∑' m, ‖(multiplier y.2 h …` |
| `Derivations/AdvectedFlow.lean:214` | `drift_eq` | B | `drift y.2 h τ i j t = phase (gap i - gap j) t` |
| `Derivations/AdvectedFlow.lean:218` | `speed_eq` | B | `speed y.2 h τ i j = gap i - gap j` |
| `Derivations/AdvectedFlow.lean:244` | `wave_eq` **p** | B | `wave y.2 h τ i j t x = Real.cos (x-(gap i-gap j)*t) + Real.sin (x-(gap i-gap j)*t) * Complex.I` |
| `Derivations/AdvectedFlow.lean:257` | `moving_vortex` | B | `let V := speed y.2 h τ i j let a := eigenvalue m (∀ t, 0 ≤ t → ∀ x : Space, Tendsto (velocity y.2 h τ p m i j t x) atTop (𝓝 (FluidProjection.flow a V t …` |
| `Derivations/AdvectedFlow.lean:289` | `fromRun` | B | `∃ τ : St, TraceLaw τ ∧ ∃ f : ℕ → Mode, ∃ p : Ladder f, speed y.2 h τ (f 1) (f 0) = 1 ∧ ∀ m : ScalarMode, (∀ t, 0 ≤ t → ∀ x : Space, Tendsto (velocity …` |

### Alike

Common off-diagonal sign moments define the class at `Derivations/Alike.lean:21-22`. The exact two singular parameters in the completion test at `Derivations/Alike.lean:61-63` matter even for signed weights. Only the return to later steps needs the table interpretation.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Alike.lean:25` | `symmetric` | A | `∃ r, Average w r` |
| `Derivations/Alike.lean:36` | `gram_iff` | A | `gram d r = (pair d).1 ↔ r = 0` |
| `Derivations/Alike.lean:43` | `cost_eq` | A | `Score.cost w (fun t => t^2) x = form r x x` |
| `Derivations/Alike.lean:61` | `mirror_iff` | A | `AtTheRecord.Complete (Score.shifted w (fun t => t^2) c) (fun x => T *ᵥ x) ↔ (r ≠ 1 ∧ 1 + (d+2)*r ≠ 0) ∧ c = 1/((d+3:ℕ):ℝ) ∧ T = (pair d).2` |
| `Derivations/Alike.lean:115` | `matches_iff` | A | `Score.Matches p w (fun t => t^2) c ↔ Score.Balanced w ∧ Reads p w c` |
| `Derivations/Alike.lean:122` | `reads_iff` | A | `Reads p w c ↔ (r ≠ 1 ∧ 1 + (d+2)*r ≠ 0) ∧ c = 1/((d+3:ℕ):ℝ) ∧ p = (gram d r,(pair d).2)` |
| `Derivations/Alike.lean:148` | `rest` | B | `(∀ i, 3 ≤ number i → Entailment.step s k i x) ↔ x .index = (2,x .scores 2) ∧ ∀ i, 4 ≤ number i → x i = values k i` |
| `Derivations/Alike.lean:161` | `mixed_average` | A | `Average (mixed d r) r` |
| `Derivations/Alike.lean:174` | `half` | A | `(∀ f, 0 < mixed d (1/2) f) ∧ (∃ f g, mixed d (1/2) f ≠ mixed d (1/2) g) ∧ Reads (gram d (1/2),(pair d).2) (mixed d (1/2)) (1/((d+3:ℕ):ℝ)) ∧ gram d (1/2) …` |

### AmbientOrbit

Normalisation and the magnetic line use `Derivations/AmbientOrbit.lean:29-31` and `Derivations/AmbientOrbit.lean:110`, followed by the selected force and primitive at `Derivations/AmbientOrbit.lean:132-137`. The matrix classification has separate content.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/AmbientOrbit.lean:18` | `extension` | A | `observe (K D) 1 z = (1-(Higgs.size z:ℂ)) • Moments.temporal (K D)` |
| `Derivations/AmbientOrbit.lean:32` | `temporal` | B | `Normalized M ↔ Moments.temporal M = -1` |
| `Derivations/AmbientOrbit.lean:42` | `low_iff` | A | `low D = -1 ↔ D.trace = 1 ∧ ∀ i j, D i j = D j i` |
| `Derivations/AmbientOrbit.lean:66` | `classify` | A | `Normalized (K D) ↔ D.trace = 1 ∧ ∀ i j, D i j = D j i` |
| `Derivations/AmbientOrbit.lean:70` | `rest` | B | `Normalized (K D) ↔ Moments.energy (K D) = -2 ∧ ∀ i, Moments.momentum (K D) i = 0` |
| `Derivations/AmbientOrbit.lean:88` | `weight` | A | `HasDerivAt (fun t : ℝ => observe (K D) 1 (z + t • z) *ᵥ (z + t • z)) (-Moments.energy (K D) • z) 0 ∧ (-Moments.energy (K D) = 2 ↔ D.trace = 1)` |
| `Derivations/AmbientOrbit.lean:112` | `entry` | B | `magneticLine B i j = (B i:ℂ)*B j` |
| `Derivations/AmbientOrbit.lean:117` | `norm` | A | `SpinProjection.magnetic z ⬝ᵥ SpinProjection.magnetic z = 1` |
| `Derivations/AmbientOrbit.lean:123` | `magnetic` | B | `Normalized (K (magneticLine B))` |
| `Derivations/AmbientOrbit.lean:138` | `response` | B | `(∀ V, Primitive M V ↔ V = BeforeProjection.energy) ∧ (∀ z, unitPoint z → HasDerivAt (fun t : ℝ => force M (z + t • z)) ((2:ℝ) • z) 0)` |

### Backreaction

First moments play the role of a curvature source by choice at `Derivations/Backreaction.lean:11-16`. A concrete matrix and pressure enter at `Derivations/Backreaction.lean:166-169`. The algebra of rescaling and range can be considered separately.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Backreaction.lean:29` | `facts` **p** | B | `EightCurrent.Facts` |
| `Derivations/Backreaction.lean:31` | `scaled` **p** | A | `TraceResponse.Stress fun i j => k * T i j` |
| `Derivations/Backreaction.lean:38` | `same` **p** | A | `recover R = (k:ℂ) • M ↔ remove (curvatureRicci R) = fun i j => k * T i j` |
| `Derivations/Backreaction.lean:55` | `vacuum` | B | `(∀ i j, curvatureRicci R i j = 3*H^2*lorentzMetric i j) ↔ recover R = 0 ∧ tr (curvatureRicci R) = 12*H^2` |
| `Derivations/Backreaction.lean:71` | `tenth` | B | `response H R = T ↔ remove (curvatureRicci R) = remove T ∧ tr (curvatureRicci R) = 12*H^2 - tr T` |
| `Derivations/Backreaction.lean:86` | `sourced` | B | `response H R = (fun i j => k * T i j) ↔ recover R = (k:ℂ) • M ∧ tr (curvatureRicci R) = 12*H^2` |
| `Derivations/Backreaction.lean:96` | `onto` | A | `∃ R : Curvature, Algebraic R ∧ recover R = M ∧ tr (curvatureRicci R) = c` |
| `Derivations/Backreaction.lean:108` | `coupled` | B | `let source := fun x i j => sign i * (k * T x i j) (∃ c : ℝ, Sourced v (fun _ => c) source) ↔ (∀ x ∈ v.U, recover (curvature v.E v.Γ x) = (k:ℂ) • M x) ∧ …` |
| `Derivations/Backreaction.lean:154` | `table` | B | `p ∈ (y.2.1 H).patches ↔ Single.regular p ∧ Set.EqOn p.Γ (levi p.E) p.U ∧ ∀ x ∈ p.U, recover (curvature p.E p.Γ x) = 0 ∧ scalarCurvature p x = 12*H^2` |
| `Derivations/Backreaction.lean:172` | `reads_slow` | B | `Physics.Stress.Reads slow pressure` |
| `Derivations/Backreaction.lean:184` | `closed` | B | `response H (curvature StaticCylinder.patch.E StaticCylinder.patch.Γ x) = (fun i j => k * T i j) ↔ H^2 = 1/2 ∧ (k:ℂ) • M = slow` |
| `Derivations/Backreaction.lean:206` | `self` | B | `slowᴴ = slow ∧ (∀ t x, EventMoments.ReadsAt slow t x pressure) ∧ ∀ p, response (Real.sqrt (1/2)) (curvature StaticCylinder.patch.E …` |

### BeatMass

The energy difference is a reference in the signal at `Derivations/BeatMass.lean:22-30`. Its limiting profile enters the integral test at `Derivations/BeatMass.lean:72-77`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/BeatMass.lean:23` | `visible_eq` | A | `visible = 1` |
| `Derivations/BeatMass.lean:32` | `rate` | B | `Tendsto (ratio y.2 h t i j l) atTop (𝓝 (decay (eigenvalue m + (9-delta i l^2)/4) t))` |
| `Derivations/BeatMass.lean:56` | `reference` | B | `read y.2 h i j l 1 = decay (eigenvalue m - (Moments.energy (EightCurrent.K D)).re) 1 ↔ delta i l = visible` |
| `Derivations/BeatMass.lean:78` | `model` **p** | B | `y.2 ∈ models raw` |
| `Derivations/BeatMass.lean:82` | `integral` | B | `IntegrableOn (read y.2 h i j l) (Set.Ioi 0) ∧ (∫ t in Set.Ioi (0:ℝ), read y.2 h i j l t) = 4 * Zonal.weight m.1 * Zonal.weight (m.1+1)` |
| `Derivations/BeatMass.lean:104` | `adjacent` | B | `Records y.2 h C ↔ VacuumScalar.adjacent C` |
| `Derivations/BeatMass.lean:125` | `fromRun` | B | `∃! C : Single.Cov, C ∈ (y.2.1 h).scalars ∧ Records y.2 h C ∧ ∀ k m, SignedMass.Match C k m ↔ m^2 = 2` |

### BeatSpectrum

A ratio of measured contrasts is compared with scalar heat using the shell test at `Derivations/BeatSpectrum.lean:29-48`. See also `Derivations/BeatSpectrum.lean:112-116` for the comparison. Its convergence and coverage require proof.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/BeatSpectrum.lean:25` | `facts` **p** | B | `Consequences y.2` |
| `Derivations/BeatSpectrum.lean:35` | `signal_limit` | B | `Tendsto (signal y.2 h t i j) atTop (𝓝 (decay (delta i j ^ 2) (t/4)))` |
| `Derivations/BeatSpectrum.lean:49` | `ratio_limit` | B | `(∀ᶠ n in atTop, 0 < signal y.2 h t i l n) ∧ Tendsto (ratio y.2 h t i j l) atTop (𝓝 (decay (eigenvalue m) t))` |
| `Derivations/BeatSpectrum.lean:81` | `spectrum` | B | `∃ i j l k : Mode, matchesShell m i j l ∧ gap i = 3/2 ∧ gap k = (m.1:ℝ)+3/2 ∧ delta i j = 2 * gap k ∧ delta i l = 2 * gap i ∧ (∀ t : ℝ, 0 ≤ t → Tendsto …` |
| `Derivations/BeatSpectrum.lean:112` | `heat_iff` | B | `g = heat t f ↔ ∀ m : ScalarMode, ∃ i j l : Mode, matchesShell m i j l ∧ Tendsto (fun n => (ratio y.2 h t i j l n : ℂ) * coeff f m) atTop (𝓝 (coeff g m))` |
| `Derivations/BeatSpectrum.lean:132` | `signal_bound` **p** | B | `‖signal y.2 h t i j n‖ ≤ 1` |
| `Derivations/BeatSpectrum.lean:144` | `all_modes` | B | `∃ i l : Mode, ∃ j : ScalarMode → Mode, (∀ m, matchesShell m i (j m) l) ∧ ∀ (t : ℝ), 0 ≤ t → ∀ f : Single.Field, (∀ᶠ n in atTop, Summable (fun m => …` |

### BeforeProjection

Three hidden axis matrices at `Derivations/BeforeProjection.lean:19-20` are tested through a cubic response and a normalised primitive at `Derivations/BeforeProjection.lean:81-106`. The energy is unique under that test.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/BeforeProjection.lean:22` | `distinct` | A | `Function.Injective axis` |
| `Derivations/BeforeProjection.lean:31` | `loss` | B | `(∀ k, (hidden k).trace = 0 ∧ silent (hidden k) ∧ history (hidden k) = 0 ∧ EightPulse.decode (EightPulse.read (hidden k)) = axis k) ∧ Function.Injective …` |
| `Derivations/BeforeProjection.lean:48` | `compression` | A | `observe (hidden k) 1 z = ((Higgs.size z:ℂ)-1) • (1:Two)` |
| `Derivations/BeforeProjection.lean:61` | `unit_iff` | A | `unitPoint z ↔ Higgs.size z = 1` |
| `Derivations/BeforeProjection.lean:68` | `event` | B | `EightEvent.Null (EightEvent.graph (EightEvent.chart 1 z)) ↔ observe (hidden k) 1 z = 0` |
| `Derivations/BeforeProjection.lean:83` | `cubic` | B | `response k z = (Higgs.size z - 1) • z` |
| `Derivations/BeforeProjection.lean:90` | `differential` | A | `HasDerivAt (fun t : ℝ => energy (z + t • w)) (pairing (response k z) w) 0` |
| `Derivations/BeforeProjection.lean:107` | `unique` | A | `Primitive k V ↔ V = energy` |
| `Derivations/BeforeProjection.lean:131` | `stiffness` | B | `HasDerivAt (fun t : ℝ => response k (z + t • w)) ((2*pairing z w) • z) 0` |
| `Derivations/BeforeProjection.lean:144` | `radial` | B | `HasDerivAt (fun t : ℝ => response k (z + t • z)) ((2:ℝ) • z) 0` |
| `Derivations/BeforeProjection.lean:152` | `spin_test` | B | `Higgs.balance energy z acc ↔ acc = -((3/4:ℝ) • z)` |

### BeforeReading

The joint predicate at `Derivations/BeforeReading.lean:72-87` collates quantities with a specified calibration. The identities compare selected clock profiles.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/BeforeReading.lean:30` | `frame_speed` | B | `let q := probability y.2 h i j calibration (-deriv q t) = calibration/2 * (Real.cosh (calibration*t))⁻¹ ^ 2` |
| `Derivations/BeforeReading.lean:52` | `profiles` | B | `let q := probability y.2 h i j calibration GaugePulse.φ t ^ 2 = -4/calibration * deriv q (2*t) ∧ DoubletFlow.radial t ^ 2 = -1/calibration * deriv q …` |
| `Derivations/BeforeReading.lean:88` | `fromRun` | B | `Together y.2 h` |

### BianchiEvolution

The cyclic identity is differential geometry. Restricting to the vacuum derivative conditions at `Derivations/BianchiEvolution.lean:40-44` and a retained patch gives the evolution conclusions.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/BianchiEvolution.lean:19` | `bianchi` | A | `defect (jet v.E v.Γ x) i j k a b = 0` |
| `Derivations/BianchiEvolution.lean:45` | `fromRun` | B | `Vacuum (jet v.E v.Γ x)` |
| `Derivations/BianchiEvolution.lean:51` | `no_source` | B | `∑ e, sign e * jet v.E v.Γ x e a b e j = 0` |
| `Derivations/BianchiEvolution.lean:58` | `rates` | B | `let N := jet v.E v.Γ x (∀ a b, N 0 a b i j = curl N a b i j) ∧ N 0 0 i 0 j = ∑ s : Fin 3, curl N s.succ i s.succ j` |
| `Derivations/BianchiEvolution.lean:66` | `determined` | B | `jet v.E v.Γ x 0 = jet w.E w.Γ y 0` |

### ChargeLink

Prescribed inner products, commutation and retention at `Derivations/ChargeLink.lean:19-38` permit finite elimination of candidate roots. The charge reading adds a representation.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ChargeLink.lean:48` | `reads_iff` **p** | A | `reads s = true ↔ Keeps s` |
| `Derivations/ChargeLink.lean:56` | `only` | A | `∀ i j : Fin 3, i ≠ j → ∀ s, (s ∈ shell ∧ Joins s ∧ Commutes i j s ∧ Keeps s) ↔ s = transported i j (simple 2)` |
| `Derivations/ChargeLink.lean:68` | `base` | A | `∀ k ∈ [(0 : Fin 4), 1, 3], Keeps (simple k) ∧ ∀ i j : Fin 3, i ≠ j → Commutes i j (simple k)` |
| `Derivations/ChargeLink.lean:76` | `charge` | B | `∀ i j : Fin 3, i ≠ j → (∀ k ∈ [(0 : Fin 4), 1, 3], transported i j (simple k) = simple k ∧ y6 (simple k) = 0) ∧ y6 (transported i j (transported i j …` |
| `Derivations/ChargeLink.lean:83` | `before` | B | `∀ i j : Fin 3, i ≠ j → Joins (simple 2) ∧ Commutes i j (simple 2) ∧ ¬Keeps (simple 2) ∧ ((rest i j).map fun x => y6 x ^ 3).sum = -1296 ∧ ((rest i j).map …` |

### ChargedFlow

Decoding the prepared vector at `Derivations/ChargedFlow.lean:22-41` and diagonalising its generator are algebraic. The coupled spinor statement uses the projection at `Derivations/ChargedFlow.lean:57-76`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ChargedFlow.lean:25` | `decode` | A | `let v := prepare Y m a b x upper l v = a * x l ∧ lower Y m l v = b * x l` |
| `Derivations/ChargedFlow.lean:37` | `eigen` | A | `let v := prepare Y m a b x generator Y v = (e:ℂ) • v` |
| `Derivations/ChargedFlow.lean:77` | `coupled_iff` | B | `Coupled p (paired l k 2) w m ↔ m^2 = 2` |

### Chiral

The doubled equation at `Derivations/Chiral.lean:20-33` and the three readings at `Derivations/Chiral.lean:81-84` fix the meaning of the profiles. Phase and amplitude calculations can be separated.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Chiral.lean:35` | `derivative` **p** | B | `HasDerivAt (fun u => atPoint x ((a:ℂ) • wave f ω u)) ((-I) • ((e:ℂ) • atPoint x (wave f ω t))) t ↔ ω*a = e` |
| `Derivations/Chiral.lean:55` | `equations` | B | `DiracAt m q A x t (ψ f a b ω) ↔ ω*a = a+m*b ∧ ω*b = m*a-b` |
| `Derivations/Chiral.lean:86` | `phase_unit` **p** | A | `phase ω t * star (phase ω t) = 1` |
| `Derivations/Chiral.lean:90` | `cross` **p** | A | `atPoint x ((a:ℂ) • wave f ω t) i * star (atPoint x ((b:ℂ) • wave f ω t) j) = (a:ℂ)*b*line (atPoint x f) i j` |
| `Derivations/Chiral.lean:97` | `observables` | B | `spatial x (ψ f a b ω t) = ((a^2-b^2:ℝ):ℂ) • line (atPoint x f) ∧ density x (ψ f a b ω t) = ((a^2+b^2:ℝ):ℂ) ∧ scalar x (ψ f a b ω t) = ((2*a*b:ℝ):ℂ)` |
| `Derivations/Chiral.lean:118` | `amplitudes` | A | `a^2-b^2 = 1 ∧ ω*a = a+m*b ∧ ω*b = m*a-b ↔ a^2-b^2 = 1 ∧ 2*a*b = m ∧ a^2+b^2 = ω` |
| `Derivations/Chiral.lean:129` | `available` | A | `∃ a b : ℝ, a^2-b^2 = 1 ∧ 2*a*b = m ∧ a^2+b^2 = Real.sqrt (1+m^2)` |

### ClockProjection

The affine family and cubic residual at `Derivations/ClockProjection.lean:34-41` and `Derivations/ClockProjection.lean:90-93` support a genuine classification. Identification with the observed gauge and doublet profiles is a further comparison.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ClockProjection.lean:20` | `quadratures` | A | `HasDerivAt (X H) (-H * X H t * Y H t) t ∧ HasDerivAt (Y H) (H * X H t ^ 2) t ∧ X H t ^ 2 + Y H t ^ 2 = 1` |
| `Derivations/ClockProjection.lean:42` | `jets` | A | `HasDerivAt (reading (phase 1) H c a b) (speed H a b t) t ∧ HasDerivAt (speed H a b) (second H a b (X H t) (Y H t)) t` |
| `Derivations/ClockProjection.lean:59` | `interpolation` **p** | A | `e₁ = 0 ∧ e₂ = 0 ∧ e₃ = 0 ∧ o₂ = 0` |
| `Derivations/ClockProjection.lean:72` | `realize` **p** | A | `∃ t, X H t = x ∧ Y H t = y` |
| `Derivations/ClockProjection.lean:94` | `classify` | A | `(∀ t, Residual H L B c a b (X H t) (Y H t) = 0) ↔ c = 0 ∧ b = 0 ∧ H^2 = L ∧ B*a^2 = 2*L` |
| `Derivations/ClockProjection.lean:136` | `identify` | A | `p = phase 1` |
| `Derivations/ClockProjection.lean:141` | `observed` | B | `reading p H c a b t = c+a*X H t+b*Y H t ∧ HasDerivAt (reading p H c a b) (speed H a b t) t ∧ HasDerivAt (speed H a b) (second H a b (X H t) (Y H t)) t` |
| `Derivations/ClockProjection.lean:157` | `yangMills` | B | `(∀ t, vacuum (frame ((1+(reading p H c a b t : ℂ))/2)) (frame ((speed H a b t:ℂ)/2)) (frame ((second H a b (X H t) (Y H t):ℂ)/2))) ↔ c = 0 ∧ b = 0 ∧ H^2 …` |
| `Derivations/ClockProjection.lean:177` | `higgs` | B | `(∀ t, Higgs.balance BeforeProjection.energy (reading p H c a b t • z) (second H a b (X H t) (Y H t) • z)) ↔ c = 0 ∧ b = 0 ∧ H^2 = 1/4 ∧ a^2 = 1/2` |

### Coherence

The reading at `Derivations/Coherence.lean:24-26` and rotation at `Derivations/Coherence.lean:48` select the quadrature. The balance test uses a prescribed potential and the columns a prescribed insertion.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Coherence.lean:27` | `unique` | B | `Reads y.2 h i j p ↔ p = Evolution.phase (delta i j)` |
| `Derivations/Coherence.lean:41` | `available` | B | `∃ i j : Mode, delta i j = 1 ∧ ∃! p, Reads y.2 h i j p` |
| `Derivations/Coherence.lean:50` | `rate` | A | `HasDerivAt (Evolution.phase d) ((-(d:ℂ)*I)*Evolution.phase d t) t` |
| `Derivations/Coherence.lean:54` | `jets` | A | `let f := rotate (Evolution.phase d) w HasDerivAt f ((-(d:ℂ)*I) • f t) t ∧ HasDerivAt (fun s => (-(d:ℂ)*I) • f s) ((-(d:ℂ)^2) • f t) t` |
| `Derivations/Coherence.lean:66` | `size` | A | `Higgs.size (rotate (Evolution.phase d) w t) = Higgs.size w` |
| `Derivations/Coherence.lean:72` | `balance` | B | `let d := delta i j let f := rotate p w HasDerivAt f ((-(d:ℂ)*I) • f t) t ∧ HasDerivAt (fun s => (-(d:ℂ)*I) • f s) ((-(d:ℂ)^2) • f t) t ∧ (Higgs.balance …` |
| `Derivations/Coherence.lean:93` | `columns` | B | `let A := paired l k 2 let Y := fun s => insert A (rotate p w s) Y t = insert A w * ((1:F) ⊗ₖ Matrix.diagonal ![p t,star (p t)]) ∧ (Y t)ᴴ * Y t = …` |

### CollisionOrbit

The quartic pulse and the observed change are fixed at `Derivations/CollisionOrbit.lean:113-116` and `Derivations/CollisionOrbit.lean:242-245`. Population and entropy conclusions concern this intervention. See `Derivations/CollisionOrbit.lean:277-289`. The initial partial isometry and its orbit are algebraic.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/CollisionOrbit.lean:32` | `other'` **p** | A | `Commute (star (lower i)) (click j b)` |
| `Derivations/CollisionOrbit.lean:37` | `link` **p** | A | `star (x*y) * (x*y) = star y*y*p` |
| `Derivations/CollisionOrbit.lean:41` | `initial` **p** | A | `star (transition i j k l) * transition i j k l = (1-N k)*(1-N l)*N i*N j` |
| `Derivations/CollisionOrbit.lean:62` | `inverse` **p** | A | `star (transition i j k l) = transition k l i j` |
| `Derivations/CollisionOrbit.lean:69` | `left` **p** | A | `N i * transition i j k l = 0 ∧ transition i j k l * N i = transition i j k l` |
| `Derivations/CollisionOrbit.lean:81` | `right` **p** | A | `N k * transition i j k l = transition i j k l ∧ transition i j k l * N k = 0` |
| `Derivations/CollisionOrbit.lean:89` | `swap` **p** | A | `transition j i k l = -transition i j k l` |
| `Derivations/CollisionOrbit.lean:92` | `swap'` **p** | A | `transition i j l k = -transition i j k l` |
| `Derivations/CollisionOrbit.lean:95` | `partialIso` **p** | A | `transition i j k l * transition i j k l = 0 ∧ transition i j k l * (star (transition i j k l) * transition i j k l) = transition i j k l` |
| `Derivations/CollisionOrbit.lean:118` | `drive_star` | A | `star (drive X) = drive X` |
| `Derivations/CollisionOrbit.lean:121` | `brackets` **p** | A | `G X * Y - Y * G X = -C X ∧ G X * C X - C X * G X = -(2:ℝ) • D X ∧ G X * D X - D X * G X = (2:ℝ) • C X` |
| `Derivations/CollisionOrbit.lean:145` | `orbit_derivative` **p** | A | `HasDerivAt (orbit X Y) (G X * orbit X Y s - orbit X Y s * G X) s` |
| `Derivations/CollisionOrbit.lean:165` | `pulse_eq` | A | `pulse (drive X) Y s = orbit X Y s` |
| `Derivations/CollisionOrbit.lean:190` | `factor` **p** | A | `φ (Y * N i) = (population q i:ℂ) * φ Y` |
| `Derivations/CollisionOrbit.lean:202` | `single` **p** | A | `φ (N i) = (population q i:ℂ)` |
| `Derivations/CollisionOrbit.lean:206` | `pair` **p** | A | `φ (N i * N j) = (population q i:ℂ) * (population q j:ℂ)` |
| `Derivations/CollisionOrbit.lean:210` | `weight` **p** | A | `φ (star (transition i j k l) * transition i j k l) = ((population q i * population q j * (1-population q k) * (1-population q l):ℝ):ℂ)` |
| `Derivations/CollisionOrbit.lean:222` | `diagonal` **p** | A | `φ (C (transition i j k l)) = 0` |
| `Derivations/CollisionOrbit.lean:235` | `gain` **p** | A | `φ (D (transition i j k l)) = (pauli (population q) i j k l : ℂ)` |
| `Derivations/CollisionOrbit.lean:247` | `reading` **p** | B | `observed φ (transition i j k l) Y s = (φ Y).re + changeOf q i j k l s` |
| `Derivations/CollisionOrbit.lean:257` | `arriving` **p** | B | `observed φ (transition i j k l) (N m) s = population q m - changeOf q i j k l s` |
| `Derivations/CollisionOrbit.lean:286` | `finite_pulse` | B | `Measurements φ q i j k l s` |
| `Derivations/CollisionOrbit.lean:309` | `kinetic` | B | `Tendsto (fun t : ℝ => (observed φ (transition i j k l) (N i) (Real.sqrt t) - population q i)/t) (𝓝[>] 0) (𝓝 (pauli (population q) i j k l))` |
| `Derivations/CollisionOrbit.lean:325` | `even_readout` **p** | B | `φ (pulse (drive X) Y s) = φ (pulse (drive X) Y (-s))` |
| `Derivations/CollisionOrbit.lean:363` | `one_body` | B | `let X := transition i j k l let Y := star (lower u) * lower v φ (pulse (drive X) Y s) = φ (pulse (drive X) Y (-s))` |
| `Derivations/CollisionOrbit.lean:385` | `velocity` | B | `HasDerivAt (observed φ (transition i j k l) (N i)) (Real.sin (2*s) * pauli (population q) i j k l) s` |
| `Derivations/CollisionOrbit.lean:399` | `base` **p** | B | `Consequences y.2` |
| `Derivations/CollisionOrbit.lean:404` | `resonant` | B | `∃ i j k l : Mode, Four i j k l ∧ defect i j k l = 0` |
| `Derivations/CollisionOrbit.lean:422` | `fromRun` | B | `∃ i j k l : Mode, Four i j k l ∧ defect i j k l = 0 ∧ (∀ t, (y.2.2 H).flow t (drive (transition i j k l)) = drive (transition i j k l)) ∧ pauli …` |
| `Derivations/CollisionOrbit.lean:450` | `loss` | B | `∃ i j k l : Mode, Four i j k l ∧ defect i j k l = 0 ∧ ∃ φ : St, φ 1 = 1 ∧ let X := transition i j k l let t := Real.pi / 4 matrix φ X t = matrix φ X …` |
| `Derivations/CollisionOrbit.lean:492` | `slope` **p** | A | `HasDerivAt binaryEntropy (-a) (Real.exp a / (1 + Real.exp a))` |
| `Derivations/CollisionOrbit.lean:514` | `entropy_rate` | B | `let f := population (oddsOf u) let B := pauli f i j k l let R := (u k + u l - (u i + u j))*B HasDerivAt (reduced u i j k l) R 0 ∧ 0 ≤ R ∧ (0 < R ↔ B ≠ 0)` |

### ConnectionIdentity

The cyclic identity and the passage to derivatives use the local coefficient calculus at `Derivations/ConnectionIdentity.lean:22-40` and the second derivative hypothesis at `Derivations/ConnectionIdentity.lean:78-83`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ConnectionIdentity.lean:41` | `regroup` **p** | A | `extD A (form A D c) (dform A D DD c dc) c i j k = DD i j k - DD i k j + (lie (D i j) (A k) + lie (A j) (D i k)) + lie (A i) (D j k - D k j + lie (A j) …` |
| `Derivations/ConnectionIdentity.lean:55` | `cyclic` **p** | A | `let B := extD A (form A D c) (dform A D DD c dc) c B i j k + B j k i + B k i j = 0` |
| `Derivations/ConnectionIdentity.lean:84` | `ofLimit` | A | `Twice v.Γ x` |
| `Derivations/ConnectionIdentity.lean:111` | `sign_twice` **p** | A | `sign a * (sign a * v) = v` |
| `Derivations/ConnectionIdentity.lean:115` | `along_const` **p** | A | `along E i (fun y => sign a * f y) x = sign a * along E i f x` |
| `Derivations/ConnectionIdentity.lean:120` | `computed` **p** | A | `strength E Γ x = form (potential Γ x) (grad E Γ x) (coeff E x)` |
| `Derivations/ConnectionIdentity.lean:136` | `potential_limit` **p** | A | `DifferentiableAt ℝ (fderiv ℝ (fun y => potential Γ y k a b)) x` |
| `Derivations/ConnectionIdentity.lean:150` | `commutes` **p** | A | `grad2 E Γ x i j k - grad2 E Γ x j i k = ∑ m, coeff E x i j m • grad E Γ x m k` |
| `Derivations/ConnectionIdentity.lean:172` | `grad_diff` **p** | A | `DifferentiableAt ℝ (fun y => grad E Γ y j k a b) x` |
| `Derivations/ConnectionIdentity.lean:178` | `da` **p** | A | `along E i (fun y => f y + g y) x = along E i f x + along E i g x` |
| `Derivations/ConnectionIdentity.lean:182` | `ds` **p** | A | `along E i (fun y => f y - g y) x = along E i f x - along E i g x` |
| `Derivations/ConnectionIdentity.lean:186` | `dm` **p** | A | `along E i (fun y => f y * g y) x = along E i f x * g x + f x * along E i g x` |
| `Derivations/ConnectionIdentity.lean:193` | `dsum` **p** | A | `along E i (fun y => ∑ m, f m y) x = ∑ m, along E i (f m) x` |
| `Derivations/ConnectionIdentity.lean:199` | `differentiates` **p** | A | `DifferentiableAt ℝ (fun y => strength E Γ y j k a b) x ∧ rate E Γ x i j k a b = dform (potential Γ x) (grad E Γ x) (grad2 E Γ x) (coeff E x) (dcoeff E …` |
| `Derivations/ConnectionIdentity.lean:231` | `exterior` | A | `row v.E v.Γ x i j k + row v.E v.Γ x j k i + row v.E v.Γ x k i j = 0` |
| `Derivations/ConnectionIdentity.lean:245` | `curvature_diff` | A | `DifferentiableAt ℝ (fun y => curvature v.E v.Γ y a b i j) x` |
| `Derivations/ConnectionIdentity.lean:254` | `lowered` | A | `let R := curvature v.E v.Γ x sign a * row v.E v.Γ x i j k a b = along v.E i (fun y => curvature v.E v.Γ y a b j k) x - ∑ m, sign m * (v.Γ x i a m * R m …` |

### Corollaries

The fits predicate at `Derivations/Corollaries.lean:33-34` separates score uniqueness from the formulation test. Geometry, covariance and planes use three different predicates at `Derivations/Corollaries.lean:107-129`. Prefix results that include those steps inherit their meanings.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Corollaries.lean:26` | `everyPattern` | A | `S.MU ↔ ∀ n (f : Fin n → Bool), Attainable S f` |
| `Derivations/Corollaries.lean:38` | `onePairing` | A | `Fits S d p ↔ S.MU ∧ p = pair d` |
| `Derivations/Corollaries.lean:50` | `scores` | A | `Entailment.step (source S) h .scores x ↔ ∀ d, Fits S d (x .scores d)` |
| `Derivations/Corollaries.lean:57` | `index` | A | `Entailment.step s h .index x ↔ x .index = (2, x .scores 2)` |
| `Derivations/Corollaries.lean:65` | `fourDimensions` | A | `(∃! z : (M d × M d) × Set (formulation h d).Field, Fits S d z.1 ∧ realized (formulation h d) z.2) ↔ S.MU ∧ d + 2 = 4` |
| `Derivations/Corollaries.lean:73` | `twoDimensions` | A | `¬(formulation h 0).admissible r` |
| `Derivations/Corollaries.lean:79` | `threeDimensions` | A | `(∃! f : (formulation h 1).Field, f.W = 0) ∧ (∀ f : (formulation h 1).Field, f.W = 0) ∧ (∀ V, realized (formulation h 1) V) ∧ ¬∃! V, realized …` |
| `Derivations/Corollaries.lean:90` | `higherDimensions` | A | `let C := formulation h (m+3) let f : ℝ := (Real.sqrt 2)⁻¹ C.admissible true ∧ C.admissible false ∧ C.vacuum true f ∧ ¬C.vacuum false f` |
| `Derivations/Corollaries.lean:102` | `higherFlat` | A | `¬(formulation 0 (m+3)).admissible r` |
| `Derivations/Corollaries.lean:107` | `geometries` | B | `accepted h 2 v ↔ regular v ∧ Set.EqOn v.Γ (FieldVacuum.levi v.E) v.U ∧ ∀ x ∈ v.U, ∀ i j, curvatureRicci (FieldVacuum.curvature v.E v.Γ x) i j = 3*h^2 * …` |
| `Derivations/Corollaries.lean:118` | `correlations` | B | `ScalarTest p C ↔ ∃ (b s : ℝ) (_ : 0 < b) (hs : 0 < s), ∀ f, C f = ((b⁻¹ : ℝ) : ℂ) • FieldTheory.Scalar.RoundClosed.massiveResolvent s hs f` |
| `Derivations/Corollaries.lean:127` | `planes` | B | `Meeting.samples {v \| accepted h 2 v} {C \| ScalarTest p C} q ↔ q = (-(h^2),rotations p)` |
| `Derivations/Corollaries.lean:138` | `first` | A | `Entailment.step (source S) h .words x ↔ x .words = patterns S` |
| `Derivations/Corollaries.lean:147` | `chain` | A | `(∀ i ∈ J, Entailment.step (source S) h i x) ↔ S.MU ∧ ∀ i ∈ J, x i = values h i` |
| `Derivations/Corollaries.lean:159` | `unique` | A | `S.MU ↔ ∃! y : (i : J) → Value i, ∃ x : Trial, (∀ i : J, x i = y i) ∧ ∀ i ∈ J, Entailment.step (source S) h i x` |
| `Derivations/Corollaries.lean:167` | `upto` | A | `Prefix {j \| number j ≤ number i}` |
| `Derivations/Corollaries.lean:174` | `entry` | A | `(∃ x : Trial, x i = v ∧ ∀ j, number j ≤ number i → Entailment.step (source S) h j x) ↔ S.MU ∧ v = values h i` |
| `Derivations/Corollaries.lean:185` | `answer` | A | `(∃ x : Trial, x i = v ∧ ∀ j, number j ≤ number i → Entailment.step (source S) h j x) ↔ S.MU ∧ v = values h i` |
| `Derivations/Corollaries.lean:192` | `reflection` | B | `(∃ C, ScalarTest p C) ↔ p.2 = ground.2` |
| `Derivations/Corollaries.lean:205` | `rest` | B | `(∀ i, 3 ≤ number i → Entailment.step s h i x) ↔ (x .scores 2).2 = ground.2 ∧ x .index = (2, x .scores 2) ∧ ∀ i, 4 ≤ number i → x i = values h i` |
| `Derivations/Corollaries.lean:253` | `completion` | B | `(x .scores 2).2 = ground.2 ↔ ∃! y : Trial, y .words = x .words ∧ y .scores = x .scores ∧ ∀ i, 3 ≤ number i → Entailment.step s h i y` |
| `Derivations/Corollaries.lean:284` | `uniformIndex` | A | `Entailment.step s h .index x ↔ Pass (Uniform.uniform ((x .index).1 + 1) h) ∧ HEq (x .index).2 (x .scores (x .index).1)` |
| `Derivations/Corollaries.lean:309` | `uniformStep_iff` | A | `uniformStep s h i x ↔ Entailment.step s h i x` |
| `Derivations/Corollaries.lean:316` | `uniform_complete` | B | `(∀ h i, uniformStep (source S) h i (y.1 h)) ∧ Assembles y.1 y.2 ↔ S.MU ∧ y = (values,determinedLaw)` |
| `Derivations/Corollaries.lean:329` | `unconditional` | B | `Entailment.run implication y ↔ y = (values,determinedLaw)` |

### CrossChecks

The joint predicate at `Derivations/CrossChecks.lean:73-81` compares several profiles of a single solution, with separate time variables as in `Derivations/CrossChecks.lean:10-11` and `Derivations/CrossChecks.lean:30-39`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/CrossChecks.lean:24` | `base` **p** | B | `Consequences y.2` |
| `Derivations/CrossChecks.lean:30` | `clock` | B | `∃ i j : Mode, delta i j = BeatMass.visible ∧ contrast i j ≠ 0 ∧ (∀ H η, η 0 = 0 → (∀ t, HasDerivAt η (H * Real.cos (η t)) t) → ∀ t, step y.2 h (η t) i j …` |
| `Derivations/CrossChecks.lean:57` | `term` | B | `let z := RotatedPair.point v x (fun i => (2:ℂ)⁻¹ • (PlaneConnection.plane z * (PlaneConnection.turn z i)ᴴ)) = RoundGauge.spin ∧ Chiral.op v x = (1/2:ℂ) …` |
| `Derivations/CrossChecks.lean:82` | `fromRun` | B | `Joint y.2 H` |

### CurvatureDynamics

The contraction and scan are local identities. The solution package at `Derivations/CurvatureDynamics.lean:126-160` also uses vacuum geometry.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/CurvatureDynamics.lean:35` | `trace` **p** | A | `along v.E e (scalarCurvature v) x = tr (curvatureRicci (jet v.E v.Γ x e))` |
| `Derivations/CurvatureDynamics.lean:73` | `before` | A | `Equations v x` |
| `Derivations/CurvatureDynamics.lean:90` | `after` | B | `BianchiEvolution.Vacuum (jet v.E v.Γ x) ∧ (∀ e, HiddenConnection.covariant v.E v.Γ x e = 0) ∧ total (jet v.E v.Γ x) = 0` |
| `Derivations/CurvatureDynamics.lean:108` | `spatial_scan` | A | `(∀ i : Idx, i ≠ 0 → TidalObservers.finite (N i) s = TidalObservers.finite (M i) s) ↔ N = M` |
| `Derivations/CurvatureDynamics.lean:161` | `together` | B | `Facts y.2` |

### CurvatureJet

The jet and adjustment at `Derivations/CurvatureJet.lean:19-29` admit direct contraction identities. Application to a solution additionally uses patch membership.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/CurvatureJet.lean:30` | `algebraic_adjust` **p** | A | `Algebraic (adjust R G)` |
| `Derivations/CurvatureJet.lean:63` | `algebraic_sub` **p** | A | `Algebraic (R - S)` |
| `Derivations/CurvatureJet.lean:86` | `algebraic_raw` **p** | A | `Algebraic (raw R x v)` |
| `Derivations/CurvatureJet.lean:116` | `ricci_raw` **p** | A | `curvatureRicci (raw R x v) a b = fderiv ℝ (fun y => curvatureRicci (R y) a b) x v` |
| `Derivations/CurvatureJet.lean:127` | `ricci_adjust` **p** | A | `curvatureRicci (adjust R G) a b = ∑ m, sign m * (G a m * curvatureRicci R m b + G b m * curvatureRicci R a m)` |
| `Derivations/CurvatureJet.lean:156` | `lorentz` **p** | A | `sign m * lorentzMetric m i = if m = i then 1 else 0` |
| `Derivations/CurvatureJet.lean:161` | `stationary` **p** | A | `(∑ m, sign m * (G a m * (k * lorentzMetric m b) + G b m * (k * lorentzMetric a m))) = 0` |
| `Derivations/CurvatureJet.lean:176` | `fromRun` | B | `Algebraic (jet v.E v.Γ x e) ∧ ∀ a b, curvatureRicci (jet v.E v.Γ x e) a b = 0` |

### CurvatureTransport

The differential defect, symbol and screen at `Derivations/CurvatureTransport.lean:21-27`, `Derivations/CurvatureTransport.lean:92-96` and `Derivations/CurvatureTransport.lean:148-151` define a local linear problem. Its modes do not assert global solvability.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/CurvatureTransport.lean:28` | `spatial` | A | `N 0 a b i j = curl N a b i j + defect N 0 i j a b` |
| `Derivations/CurvatureTransport.lean:35` | `electric` | A | `N 0 0 i 0 j = (∑ s : Fin 3, (curl N s.succ i s.succ j + defect N 0 s.succ j s.succ i)) - curvatureRicci (N 0) i j` |
| `Derivations/CurvatureTransport.lean:43` | `vacuum` | A | `(∀ a b, N 0 a b i j = curl N a b i j) ∧ N 0 0 i 0 j = ∑ s : Fin 3, curl N s.succ i s.succ j` |
| `Derivations/CurvatureTransport.lean:55` | `unique` | A | `N 0 = M 0` |
| `Derivations/CurvatureTransport.lean:98` | `transverse` | A | `∑ e, sign e * (w e * K a b e j) = 0` |
| `Derivations/CurvatureTransport.lean:112` | `cone` | A | `normSq w = 0` |
| `Derivations/CurvatureTransport.lean:136` | `recover` | A | `(w 0)^2 * K a b i j = polar w (fun i j => K 0 i 0 j) a b i j` |
| `Derivations/CurvatureTransport.lean:152` | `screen` | A | `Screen w (fun i j => K 0 i 0 j)` |
| `Derivations/CurvatureTransport.lean:167` | `polarRicci` | A | `curvatureRicci (polar w A) a b = normSq w * A a b` |
| `Derivations/CurvatureTransport.lean:182` | `realize` | A | `Mode w (polar w A)` |
| `Derivations/CurvatureTransport.lean:206` | `inverse` | A | `polar w A 0 i 0 j = A i j` |
| `Derivations/CurvatureTransport.lean:211` | `classify` | A | `Mode w K ↔ ∃ A, Screen w A ∧ K = polar w A` |
| `Derivations/CurvatureTransport.lean:226` | `axisScreen` **p** | A | `Screen (axis v) (amplitudes p q)` |
| `Derivations/CurvatureTransport.lean:236` | `two` | A | `Mode (axis v) K ↔ K = polar (axis v) (amplitudes (K 0 1 0 1) (K 0 1 0 2))` |
| `Derivations/CurvatureTransport.lean:262` | `free` | A | `let K := polar (axis v) (amplitudes p q) Mode (axis v) K ∧ K 0 1 0 1 = p ∧ K 0 1 0 2 = q` |

### Cylinder

The chosen Gram form leads to the density and stress at `Derivations/Cylinder.lean:16-33`. The Einstein comparison fixes parameters for that family.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Cylinder.lean:18` | `spin_gram` | A | `gram i j = if i = j then 1/4 else 0` |
| `Derivations/Cylinder.lean:35` | `components` | B | `stress r i j = if i = j then (if i = 0 then -3 else 1)/(8*r^4) else 0` |
| `Derivations/Cylinder.lean:41` | `traceless` | B | `∑ i, stress r i i = 0` |
| `Derivations/Cylinder.lean:47` | `cylinder` | B | `(∀ i j, einsteinTensor v H x i j = κ * stress r i j) ↔ H^2*r^2 = 1/2 ∧ κ = 4*r^2` |

### Dirac

The evolved components and dynamics at `Derivations/Dirac.lean:25-29` and `Derivations/Dirac.lean:87-98` specify the comparison. Skewness, conservation and uniqueness are mathematical constraints on solutions. Existence in the specified domain uses `Derivations/Dirac.lean:157-179`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Dirac.lean:31` | `split` **p** | A | `component B e x + component B (-e) x = x` |
| `Derivations/Dirac.lean:36` | `eigen` **p** | A | `B (component B e x) = (e : ℂ) • component B e x` |
| `Derivations/Dirac.lean:45` | `phase_deriv` **p** | A | `HasDerivAt (phase e) ((-(e:ℂ) * Complex.I) * phase e t) t` |
| `Derivations/Dirac.lean:51` | `evolution` | B | `evolve B e 0 x = x ∧ (∀ t, HasDerivAt (fun u => evolve B e u x) ((-Complex.I) • B (evolve B e t x)) t) ∧ ∀ t s, evolve B e t (evolve B e s x) = evolve B …` |
| `Derivations/Dirac.lean:99` | `free` | B | `Dynamics m` |
| `Derivations/Dirac.lean:111` | `skew` **p** | A | `let v := (-Complex.I) • Mass.block m x inner ℂ x.1 v.1 + inner ℂ v.1 x.1 + (inner ℂ x.2 v.2 + inner ℂ v.2 x.2) = 0` |
| `Derivations/Dirac.lean:127` | `conserved` | A | `‖(u t).1‖^2 + ‖(u t).2‖^2 = ‖(u 0).1‖^2 + ‖(u 0).2‖^2` |
| `Derivations/Dirac.lean:141` | `uniqueness` | A | `u = v` |
| `Derivations/Dirac.lean:176` | `wellPosed` | A | `∃! u, u 0 = x ∧ Solves m u` |
| `Derivations/Dirac.lean:205` | `fromRun` | B | `∃! p : Cal × Cal, Equilibrium.Round.readsPair C p ∧ Pairing.Statement p.2.val ∧ Dynamics (Real.sqrt p.2.val) ∧ ∀ x : Spinor × Spinor, ∃! u, u 0 = x ∧ …` |

### DoubletFlow

The cubic force and homogeneous field at `Derivations/DoubletFlow.lean:38-51` and `Derivations/DoubletFlow.lean:69-72` fix the sector. Radial rescaling supplies an algebraic step.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/DoubletFlow.lean:19` | `balance` | B | `Higgs.balance energy z a ↔ a + (Higgs.size z - 1/4) • z = 0` |
| `Derivations/DoubletFlow.lean:27` | `stationary` | B | `Higgs.balance energy z 0 ↔ Higgs.size z = 1/4 ∨ z = 0` |
| `Derivations/DoubletFlow.lean:31` | `size` | A | `Higgs.size (u • z) = u^2` |
| `Derivations/DoubletFlow.lean:40` | `stiffness` | B | `HasDerivAt force (3*r^2-1/4) r ∧ (r^2=1/4 → HasDerivAt force (1/2) r)` |
| `Derivations/DoubletFlow.lean:52` | `rescale` | A | `radial t = GaugePulse.φ (t/(2*Real.sqrt 2)) / 2` |
| `Derivations/DoubletFlow.lean:57` | `motion` | B | `HasDerivAt radial (speed t) t ∧ HasDerivAt speed (-force (radial t)) t` |
| `Derivations/DoubletFlow.lean:73` | `solves` | B | `HasDerivAt (field z) (velocity z t) t ∧ HasDerivAt (velocity z) (acceleration z t) t ∧ Higgs.balance energy (field z t) (acceleration z t)` |
| `Derivations/DoubletFlow.lean:85` | `channel` | B | `Gauge.total Gauge.hypercharge x + Gauge.total Gauge.hypercharge (Yukawa.partner x) + weight k = 0 ↔ k = column x` |
| `Derivations/DoubletFlow.lean:92` | `diagonal` | B | `(insert A (field z t))ᴴ * insert A (field z t) = (2*(radial t:ℂ)^2) • (1:Square) ∧ (insert A z)ᴴ * insert A z = (2:ℂ) • (1:Square) ∧ ∀ w, Higgs.balance …` |

### DoubletMap

The Kronecker insertion and extension at `Derivations/DoubletMap.lean:19-23` and `Derivations/DoubletMap.lean:57-62` give a purely matrix inverse problem until the final specialisation.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/DoubletMap.lean:25` | `composition` | A | `Q (SpinOrbit.rotate z w) = Q z * Q w` |
| `Derivations/DoubletMap.lean:30` | `origin` | A | `Q EightPulse.origin = 1` |
| `Derivations/DoubletMap.lean:34` | `real` | A | `Q (c • z) = (c:ℂ) • Q z` |
| `Derivations/DoubletMap.lean:38` | `phase` | A | `insert A (c • z) = insert A z * ((1:F) ⊗ₖ Matrix.diagonal ![c,star c])` |
| `Derivations/DoubletMap.lean:46` | `gram` | A | `(Q z)ᴴ * Q z = (Higgs.size z:ℂ) • (1:Two)` |
| `Derivations/DoubletMap.lean:63` | `polar` **p** | A | `∃ r : ℝ, ∃ w, unitPoint w ∧ z = r • w` |
| `Derivations/DoubletMap.lean:84` | `unique` | A | `Extends A Y ↔ Y = insert A` |
| `Derivations/DoubletMap.lean:104` | `product` | A | `(insert A z)ᴴ * insert A w = (2:ℂ) • ((1:F) ⊗ₖ ((Q z)ᴴ * Q w))` |
| `Derivations/DoubletMap.lean:109` | `diagonal` | A | `(insert A z)ᴴ * insert A z = (2*(Higgs.size z:ℂ)) • (1:Square)` |
| `Derivations/DoubletMap.lean:113` | `recover` | A | `((insert A EightPulse.origin)ᴴ * insert A z) (a,i) (a,0) / 2 = z i` |
| `Derivations/DoubletMap.lean:118` | `forget` | A | `(insert A z)ᴴ * insert A z = (insert A w)ᴴ * insert A w ↔ Higgs.size z = Higgs.size w` |
| `Derivations/DoubletMap.lean:123` | `quartic` | A | `((insert A z)ᴴ * insert A z - (2:ℂ) • (1:Square))^2 = (16*(BeforeProjection.energy z:ℂ)) • (1:Square)` |
| `Derivations/DoubletMap.lean:133` | `actual` | B | `(paired i j 2)ᴴ * paired i j 2 = (2:ℂ) • (1:F)` |

### Entries

Holding a subset of tests still keeps the assembly conditions at `Derivations/Entries.lean:48-51`. This distinction underlies the separate counts of laws and tables. Widths zero, one and two contribute seven independent bits at `Derivations/Entries.lean:269-301` and `Derivations/Entries.lean:327-343`. The count is per scale.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Entries.lean:28` | `Physics.Entries.six` | B | `run S y ↔ S.MU ∧ y = found` |
| `Derivations/Entries.lean:33` | `Physics.Entries.seventh` | A | `(∀ y, run S y ∧ P y ↔ run S y) ∨ ∀ y, ¬(run S y ∧ P y)` |
| `Derivations/Entries.lean:38` | `Physics.Entries.withPredicate` | A | `(∃! y, run S y ∧ P y) ↔ S.MU ∧ P found` |
| `Derivations/Entries.lean:78` | `Physics.Entries.base` **p** | B | `step (source always) h j (values h)` |
| `Derivations/Entries.lean:80` | `Physics.Entries.two` **p** | A | `unit ∈ massiveCovariances 5 ∧ (2:ℂ) • unit ∈ massiveCovariances 5 ∧ (2:ℂ) • unit ≠ unit` |
| `Derivations/Entries.lean:91` | `Physics.Entries.free` | B | `Holds S J (other S i c)` |
| `Derivations/Entries.lean:114` | `Physics.Entries.differ` | A | `∃ c, other S i c ≠ z ∧ ((other S i c).2 = z.2 → i = .words)` |
| `Derivations/Entries.lean:136` | `Physics.Entries.needed` | B | `∃ y, Holds S {i}ᶜ y ∧ (¬∀ h, step (source S) h i (y.1 h)) ∧ (y.2 = determinedLaw ↔ i = .words)` |
| `Derivations/Entries.lean:145` | `Physics.Entries.solvable` | A | `(∃ y, Holds S J y) ↔ S.MU ∨ .words ∉ J ∨ .scores ∉ J` |
| `Derivations/Entries.lean:157` | `Physics.Entries.whole` | A | `(∃! y, Holds S J y) ↔ S.MU ∧ J = Set.univ` |
| `Derivations/Entries.lean:167` | `Physics.Entries.five` | B | `y.2 = determinedLaw ∧ (∀ h i, i ≠ .words → y.1 h i = values h i) ∧ ∀ h d, (y.1 h .words : Words) (d+3) = Finset.univ` |
| `Derivations/Entries.lean:189` | `Physics.Entries.lastThree` | B | `∃ B : ℝ → Mat, y.2 = (fun h => {atScale h with pair := (B h,ground.2)},determinedLaw.2)` |
| `Derivations/Entries.lean:216` | `Physics.Entries.lawFree` | B | `∃! z : AllScales, ∃ x, Holds S {.words}ᶜ (x,z)` |
| `Derivations/Entries.lean:224` | `Physics.Entries.law_iff` | A | `(∃! z : AllScales, ∃ x, Holds S J (x,z)) ↔ J = {.words}ᶜ ∨ (S.MU ∧ J = Set.univ)` |
| `Derivations/Entries.lean:289` | `Physics.Entries.LowWidths.assign` | B | `Holds S {Node.words}ᶜ (put f, determinedLaw)` |
| `Derivations/Entries.lean:329` | `Physics.Entries.LowWidths.count` | A | `(Set.range (fun y : Reduced S => (y.val.1 h .words : Words))).ncard = 128` |
| `Derivations/Entries.lean:349` | `Physics.Entries.LowWidths.restored_iff` | A | `run S (put f, determinedLaw) ↔ S.MU ∧ f = fun _ => fullLow` |
| `Derivations/Entries.lean:373` | `Physics.Entries.LowWidths.fill` **p** | A | `A n = Finset.univ` |
| `Derivations/Entries.lean:386` | `Physics.Entries.LowWidths.triple_iff` | A | `Attainable S (fun _ : Fin 3 => true) ↔ S.MU` |
| `Derivations/Entries.lean:393` | `Physics.Entries.LowWidths.first_iff` | A | `run S y.val ↔ Attainable S (fun _ : Fin 3 => true) ∧ ∀ h, Restricts (y.val.1 h .words)` |

### EventMoments

Rotation identities feed the fixed time and space moments at `Derivations/EventMoments.lean:159-185`. The global reconstruction and a varying field test the scope of those moments.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/EventMoments.lean:44` | `turn_unit` **p** | A | `turn z * (turn z)ᴴ = 1` |
| `Derivations/EventMoments.lean:52` | `phase_unit` **p** | A | `phases t * (phases t)ᴴ = 1` |
| `Derivations/EventMoments.lean:61` | `commute` **p** | A | `turn z * K D = K D * turn z` |
| `Derivations/EventMoments.lean:67` | `phase_commute` **p** | A | `phases t * K D = K D * phases t` |
| `Derivations/EventMoments.lean:73` | `omega_commute` **p** | A | `turn z * omega = omega * turn z` |
| `Derivations/EventMoments.lean:81` | `fix` **p** | A | `path x t * K D * (path x t)ᴴ = K D` |
| `Derivations/EventMoments.lean:89` | `rotate_value` **p** | A | `value * turn z = T 1 z` |
| `Derivations/EventMoments.lean:96` | `rotate_frame` **p** | A | `frame i * turn z = T 1 (-(clifford i *ᵥ z)) - T 0 z` |
| `Derivations/EventMoments.lean:110` | `time_derivative` | A | `HasDerivAt (fun s => waves s x a j) (-I * timeJet t x a j) t` |
| `Derivations/EventMoments.lean:117` | `rotate_waves` **p** | A | `waves t x = value * path x t` |
| `Derivations/EventMoments.lean:126` | `rotate_time` **p** | A | `timeJet t x = weighted * path x t` |
| `Derivations/EventMoments.lean:139` | `rotate_space` **p** | A | `spatialJet t x i = frame i * path x t` |
| `Derivations/EventMoments.lean:165` | `constant` | B | `timeMatrix M t x = temporal M ∧ ∀ i, spaceMatrix M t x i = moment M i` |
| `Derivations/EventMoments.lean:186` | `reads_iff` | B | `ReadsAt M t x U ↔ Stress.Reads M U` |
| `Derivations/EventMoments.lean:208` | `global_iff` | B | `(∃! M : Eight, Mᴴ = M ∧ Matches M U) ↔ ∃ B, TraceResponse.Stress B ∧ ∀ t x, U t x = B` |
| `Derivations/EventMoments.lean:232` | `varies` | B | `∃ x y : FrameBoost.S, field x ≠ field y` |
| `Derivations/EventMoments.lean:252` | `hopf` | B | `(∀ t x, ∃! M : Eight, Mᴴ = M ∧ ReadsAt M t x (field x)) ∧ ¬ ∃ M, Matches M (fun _ x => field x)` |

### ExpandingCylinder

The frame at `Derivations/ExpandingCylinder.lean:67-95` is explicit. The stress, density and matching equation at `Derivations/ExpandingCylinder.lean:226-254` and `Derivations/ExpandingCylinder.lean:296-298` restrict any inference about the expansion rate.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ExpandingCylinder.lean:28` | `pos` | A | `0 < radius m t` |
| `Derivations/ExpandingCylinder.lean:29` | `radius_sq` | A | `radius m t^2 = 1+Real.exp (m*t)` |
| `Derivations/ExpandingCylinder.lean:30` | `upos` | A | `0 < u m t` |
| `Derivations/ExpandingCylinder.lean:32` | `gap` | A | `0 < 1-u m t^2` |
| `Derivations/ExpandingCylinder.lean:37` | `dr` | A | `HasDerivAt (radius m) (h m t * radius m t) t` |
| `Derivations/ExpandingCylinder.lean:48` | `du` | A | `HasDerivAt (u m) (-h m t * u m t) t` |
| `Derivations/ExpandingCylinder.lean:55` | `dh` | A | `HasDerivAt (h m) (rate m t) t` |
| `Derivations/ExpandingCylinder.lean:61` | `expanding` | A | `StrictMono (radius m)` |
| `Derivations/ExpandingCylinder.lean:71` | `wpos` **p** | A | `0 < w m p` |
| `Derivations/ExpandingCylinder.lean:77` | `inverses` | A | `coframe m p (moving m p v) = v ∧ moving m p (coframe m p v) = v` |
| `Derivations/ExpandingCylinder.lean:97` | `axis_eq` **p** | A | `axis (E m) i = fun p => scale m i p • (Pi.single i 1 : Point)` |
| `Derivations/ExpandingCylinder.lean:103` | `smooth` **p** | A | `ContDiff ℝ 2 (w m)` |
| `Derivations/ExpandingCylinder.lean:110` | `regular` | A | `Single.regular (patch m)` |
| `Derivations/ExpandingCylinder.lean:132` | `warp` **p** | A | `fderiv ℝ (w m) p (axis (E m) i p) = w m p * q m p i` |
| `Derivations/ExpandingCylinder.lean:141` | `daxis` **p** | A | `fderiv ℝ (axis (E m) j) p (axis (E m) i p) = (if j = 0 then 0 else w m p * q m p i) • (Pi.single j 1 : Point)` |
| `Derivations/ExpandingCylinder.lean:152` | `frame_bracket` **p** | A | `bracket (E m) p = comm m p` |
| `Derivations/ExpandingCylinder.lean:161` | `connection` **p** | A | `levi (E m) = Γ m` |
| `Derivations/ExpandingCylinder.lean:176` | `dq` **p** | A | `DifferentiableAt ℝ (fun x => q m x j) p ∧ along (E m) i (fun x => q m x j) p = Dq m p i j` |
| `Derivations/ExpandingCylinder.lean:194` | `gamma_derivative` **p** | A | `along (E m) i (fun x => Γ m x j b a) p = δ j b * Dq m p i a - δ j a * Dq m p i b` |
| `Derivations/ExpandingCylinder.lean:210` | `ricci` | B | `mixedRicci (curvature (E m) (levi (E m)) p) a b = if a = b then (if a = 0 then 3*acceleration m (p 0) else acceleration m (p 0) + 2*sectional m (p 0)) …` |
| `Derivations/ExpandingCylinder.lean:220` | `scalar` | B | `scalarCurvature (patch m) p = 6 * (acceleration m (p 0) + sectional m (p 0))` |
| `Derivations/ExpandingCylinder.lean:232` | `dilate` | A | `SpinOrbit.stress (c • b) i j = c^2 * SpinOrbit.stress b i j` |
| `Derivations/ExpandingCylinder.lean:242` | `scale_stress` | B | `total m p i j = u m (p 0)^4 * StaticCylinder.total p i j` |
| `Derivations/ExpandingCylinder.lean:248` | `components` | B | `total m p i j = u m (p 0)^4 * weight i j` |
| `Derivations/ExpandingCylinder.lean:256` | `redshift` | B | `density m t * radius m t^4 = 3/2 ∧ HasDerivAt (density m) (-4*h m t*density m t) t` |
| `Derivations/ExpandingCylinder.lean:273` | `transported` **p** | B | `along (E m) i (fun x => total m x i j) p = if i = 0 then -4*h m (p 0)*u m (p 0)^4 * weight i j else 0` |
| `Derivations/ExpandingCylinder.lean:287` | `conserved` | B | `divergence (patch m) (total m) p j = 0` |
| `Derivations/ExpandingCylinder.lean:299` | `constraint` | B | `Gravity.einsteinTensor (patch m) (Real.sqrt (1/2)) p 0 0 - total m p 0 0 = 3/4 * (2-m^2) * (1-u m (p 0)^2)^2` |
| `Derivations/ExpandingCylinder.lean:306` | `rate_iff` | B | `matchesGeometry m p ↔ m^2 = 2` |
| `Derivations/ExpandingCylinder.lean:324` | `realized` | B | `matchesGeometry (Real.sqrt 2) p ∧ StrictMono (radius (Real.sqrt 2))` |
| `Derivations/ExpandingCylinder.lean:330` | `rigidity` | B | `(∀ p i j, Gravity.einsteinTensor (patch m) H p i j = κ * total m p i j) ↔ m^2 = 2 ∧ H^2 = 1/2 ∧ κ = 1` |
| `Derivations/ExpandingCylinder.lean:367` | `volumes` | B | `Gravity.gain V ≠ 0 ∧ ((∀ x, originalVolumes B V (torsion (E m) (levi (E m)) x) (curvature (E m) (levi (E m)) x) = (0,fun i j => Gravity.gain V * total m …` |
| `Derivations/ExpandingCylinder.lean:384` | `fromRun` | B | `∃! C : Cov, C ∈ (y.2.1 H).scalars ∧ VacuumScalar.adjacent C ∧ ∀ k m p, SignedMass.Match C k m ↔ matchesGeometry m p` |

### Feedback

The two homogeneous columns and potential at `Derivations/Feedback.lean:19-24` and `Derivations/Feedback.lean:41-47` enter two separate equations, including the Weyl test at `Derivations/Feedback.lean:69-72`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Feedback.lean:26` | `current` | B | `(density g ω t).trace = 0 ∧ flux g ω t = ![-2*(g:ℂ),0,0]` |
| `Derivations/Feedback.lean:48` | `maxwell_iff` | B | `maxwell g a ω t x ↔ a = -g/2` |
| `Derivations/Feedback.lean:73` | `weyl_iff` | B | `weyl g a (plus ω) t ∧ weyl (-g) a (minus ω) t ↔ ω = -3/2 + g*a` |
| `Derivations/Feedback.lean:96` | `coupled` | B | `maxwell g a ω t x ∧ weyl g a (plus ω) t ∧ weyl (-g) a (minus ω) t ↔ a = -g/2 ∧ ω = -(3+g^2)/2` |

### FibreDynamics

The comparison at `Derivations/FibreDynamics.lean:45-52` and target at `Derivations/FibreDynamics.lean:68-80` put an operator, a thermal reading and a curvature in correspondence.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/FibreDynamics.lean:23` | `base` **p** | B | `Consequences y.2` |
| `Derivations/FibreDynamics.lean:29` | `jet` | B | `let G := SecondTrace.spatial M s x K (SecondTrace.inverse G) = M ∧ SecondTrace.scalar M s x = 0 ∧ G.trace.re = -4 * ThermalTrace.reading y.2 h t b M` |
| `Derivations/FibreDynamics.lean:53` | `projected` | B | `Comparison y.2 h t k b C M` |
| `Derivations/FibreDynamics.lean:81` | `fromRun` | B | `Determined y.2` |

### FixedLambda

Smoothness and the sourced equation are given at `Derivations/FixedLambda.lean:33-43`. The equivalence between conservation and constancy uses the hypotheses at `Derivations/FixedLambda.lean:185-187` and `Derivations/FixedLambda.lean:217-221`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/FixedLambda.lean:44` | `contracted` **p** | A | `2 * ∑ e, sign e * curvatureRicci (N e) e b = ∑ a, sign a * curvatureRicci (N b) a a` |
| `Derivations/FixedLambda.lean:68` | `flat` **p** | A | `fderiv ℝ f x = 0` |
| `Derivations/FixedLambda.lean:77` | `ricci_diff` **p** | A | `DifferentiableAt ℝ (fun y => curvatureRicci (curvature v.E v.Γ y) a b) x` |
| `Derivations/FixedLambda.lean:82` | `scalar_diff` **p** | A | `DifferentiableAt ℝ (fun y => (-1/2) * scalarCurvature v y) x` |
| `Derivations/FixedLambda.lean:88` | `split` **p** | A | `(fun y => einsteinTensor v 0 y i k) = fun y => (if i = k then (-1/2) * scalarCurvature v y else 0) + sign i * curvatureRicci (curvature v.E v.Γ y) i k` |
| `Derivations/FixedLambda.lean:95` | `einstein_diff` **p** | A | `DifferentiableAt ℝ (fun y => einsteinTensor v 0 y i k) x` |
| `Derivations/FixedLambda.lean:105` | `conserved` | B | `divergence v (einsteinTensor v 0) x j = 0` |
| `Derivations/FixedLambda.lean:159` | `exchange` | B | `DifferentiableAt ℝ l x ∧ divergence v T x j = along v.E j l x` |
| `Derivations/FixedLambda.lean:185` | `matter` | B | `(∃ c, ∀ x ∈ v.U, l x = c) ↔ ∀ x ∈ v.U, ∀ j, divergence v T x j = 0` |
| `Derivations/FixedLambda.lean:199` | `vacuum` | B | `∃ c, ∀ x ∈ v.U, l x = c` |
| `Derivations/FixedLambda.lean:227` | `fromRun` | B | `Facts y.2` |

### FlowSymmetry

The symmetry class at `Derivations/FlowSymmetry.lean:179-182` permits reconstruction from moments. The pair table and clock criteria at `Derivations/FlowSymmetry.lean:289-291` and `Derivations/FlowSymmetry.lean:326-335` select the state. The last test assumes a time rule and a unique answer.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/FlowSymmetry.lean:35` | `fixed` | A | `fieldEvolution t (resonant a b c d) = resonant a b c d` |
| `Derivations/FlowSymmetry.lean:42` | `inner` **p** | A | `star (x*y)*(x*y)=star y*y*p` |
| `Derivations/FlowSymmetry.lean:46` | `outer` **p** | A | `x*y*star (x*y)=p*(x*star x)` |
| `Derivations/FlowSymmetry.lean:51` | `entry` **p** | A | `star (resonant a b c d) * resonant a b c d = N c * (N b * (N a * (1-N d)))` |
| `Derivations/FlowSymmetry.lean:61` | `exitBlock` **p** | A | `resonant a b c d * star (resonant a b c d) = ((1-N c)*(1-N b)*(1-N a))*N d` |
| `Derivations/FlowSymmetry.lean:82` | `commNN` **p** | A | `Commute (N i) (N j)` |
| `Derivations/FlowSymmetry.lean:87` | `perm` **p** | A | `event (Function.Embedding.refl Mode) (fun _ => true) l = event (Function.Embedding.refl Mode) (fun _ => true) k` |
| `Derivations/FlowSymmetry.lean:98` | `ones_insert` | A | `ones (insert i s) = ones s * N i` |
| `Derivations/FlowSymmetry.lean:102` | `ones_free` **p** | A | `Commute (lower i) (ones s)` |
| `Derivations/FlowSymmetry.lean:106` | `ones_proj` **p** | A | `IsStarProjection (ones s)` |
| `Derivations/FlowSymmetry.lean:109` | `commuteD` **p** | A | `Commute (star (lower i)) (ones s)` |
| `Derivations/FlowSymmetry.lean:116` | `resonance_swap` | A | `φ (ones s * (N c * (N b * (N a * (1-N d))))) = φ (ones s * (((1-N c)*(1-N b)*(1-N a))*N d))` |
| `Derivations/FlowSymmetry.lean:132` | `monotone_moment` **p** | A | `0 ≤ moment φ s ∧ moment φ s ≤ moment φ {i}` |
| `Derivations/FlowSymmetry.lean:150` | `rule` **p** | A | `swapRule (scaled β) (moment φ)` |
| `Derivations/FlowSymmetry.lean:170` | `allMoments` | A | `moment φ = joint β` |
| `Derivations/FlowSymmetry.lean:183` | `centralSA` **p** | A | `φ (B * X) = φ (X * B)` |
| `Derivations/FlowSymmetry.lean:211` | `central_of_symmetry` | A | `CentralOnFixed φ` |
| `Derivations/FlowSymmetry.lean:226` | `tables_of_moments` | A | `table φ e = table ψ e` |
| `Derivations/FlowSymmetry.lean:254` | `productMoment` **p** | A | `moment (state β) = joint β` |
| `Derivations/FlowSymmetry.lean:264` | `canonicalSymmetric` | B | `Symmetric (state β)` |
| `Derivations/FlowSymmetry.lean:281` | `preservesGround` | B | `Symmetric completedWeylState` |
| `Derivations/FlowSymmetry.lean:292` | `centralAtN` **p** | A | `OccupationSymmetry.Centers φ` |
| `Derivations/FlowSymmetry.lean:300` | `atMostOne` | A | `φ = ψ` |
| `Derivations/FlowSymmetry.lean:310` | `state_iff` | A | `Symmetric φ ∧ PairTable β φ ↔ φ = state β` |
| `Derivations/FlowSymmetry.lean:321` | `clock_and_pairs` | B | `Symmetric φ ∧ PairTable β φ ↔ KMS fieldEvolution β φ` |
| `Derivations/FlowSymmetry.lean:333` | `universalClock` | B | `∀ φ, R φ ↔ φ = state β` |

### FluidProjection

The chosen velocity, pressure and subtraction at `Derivations/FluidProjection.lean:18-25` yield a viscosity test and a genuine obstruction to closure after projection.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/FluidProjection.lean:27` | `ds` **p** | A | `deriv (fun s => decay a s * Real.sin (x - V*s)) t = -a * decay a t * Real.sin (x - V*t) + decay a t * (Real.cos (x - V*t) * (-V))` |
| `Derivations/FluidProjection.lean:34` | `dc` **p** | A | `deriv (fun s => decay a s * Real.cos (x - V*s)) t = -a * decay a t * Real.cos (x - V*t) + decay a t * (-Real.sin (x - V*t) * (-V))` |
| `Derivations/FluidProjection.lean:41` | `solution` | B | `NavierStokes (a/2) (flow a V) (pressure a V)` |
| `Derivations/FluidProjection.lean:57` | `viscosity` | B | `NavierStokes ν (flow a V) (pressure a V) ↔ ν = a/2` |
| `Derivations/FluidProjection.lean:70` | `same` | B | `relative (flow a V 0) = ResolvedTransport.vortex a 0` |
| `Derivations/FluidProjection.lean:75` | `speed` | B | `HasDerivAt (fun t => probe (flow a V t)) (2*V) 0` |
| `Derivations/FluidProjection.lean:87` | `drift_iff` | A | `HasDerivAt (fun t => probe (flow a V t)) w 0 ↔ V = w/2` |
| `Derivations/FluidProjection.lean:95` | `no_closure` | B | `¬ ∃ F : (Space → Space) → (Space → ℝ) → ℝ, ∀ u p, NavierStokes (a/2) u p → HasDerivAt (fun t => probe (u t)) (F (relative (u 0)) (p 0)) 0` |
| `Derivations/FluidProjection.lean:118` | `fromRun` | B | `∃ i j l : Mode, matchesShell m i j l ∧ (∀ t : ℝ, 0 ≤ t → Tendsto (ratio y.2 h t i j l) atTop (𝓝 (decay (eigenvalue m) t))) ∧ (∀ V ν : ℝ, NavierStokes ν …` |

### FourDimensions

The same admissibility and comparison rules at `Derivations/FourDimensions.lean:54-68` and `Derivations/FourDimensions.lean:91-103` are used across dimensions. The explicit subclass is fixed at `Derivations/FourDimensions.lean:293-298`. Distinguish the pass test from counting all realised sets.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/FourDimensions.lean:108` | `read` | A | `∃ A : (Carrier (Fin n)) [⋀^(Fin n)]→ₗ[ℝ] ℝ, ∀ e, F (datum T R e) = A fun k => Naturality.axis (finSuccEquiv n (e k))` |
| `Derivations/FourDimensions.lean:127` | `volumes` | A | `(∀ s, (1/6) * ∑ i, ∑ j, ∑ k, epsilon i j k s * f ![i,j,k] = 0) ↔ ∀ e, f e = 0` |
| `Derivations/FourDimensions.lean:157` | `atFour` | A | `Admissible H B V ↔ FourDimensions.Admissible H B V` |
| `Derivations/FourDimensions.lean:205` | `bracket_skew` | A | `bracket E x i j a = -bracket E x j i a` |
| `Derivations/FourDimensions.lean:207` | `torsion_skew` | A | `∀ a i j, torsion v x a i j = -torsion v x a j i` |
| `Derivations/FourDimensions.lean:209` | `curvature_right` | A | `∀ a b i j, curvature v x a b i j = -curvature v x a b j i` |
| `Derivations/FourDimensions.lean:218` | `vacuumFour` | B | `(compare 3 C).vacuum r v ↔ Single.einstein Single.ground (-(H^2)) (patchEquiv v.val)` |
| `Derivations/FourDimensions.lean:242` | `four_pass` | A | `Pass (compare 3 C)` |
| `Derivations/FourDimensions.lean:253` | `uniform_four` | A | `((uniform 3 H).admissible r ↔ (fourDimensional H).admissible r) ∧ ((uniform 3 H).admissible r → ((uniform 3 H).vacuum r v ↔ (fourDimensional H).vacuum r …` |
| `Derivations/FourDimensions.lean:299` | `raise` | A | `sg b * gm b i = (Pi.single i 1 : Pt n) b` |
| `Derivations/FourDimensions.lean:305` | `shifted_const` | A | `shifted H a (datum T (const c) e) = shiftedForm (rows a (datum T (const c) e)) (c - H^2)` |
| `Derivations/FourDimensions.lean:316` | `lin_const` | A | `lin H i j a (datum T (const c) e) = (c - H^2) * (rows a (datum T (const c) e)).det` |
| `Derivations/FourDimensions.lean:320` | `quad_const` | A | `quad H i j k l a (datum T (const c) e) = (c - H^2)^2 * (rows a (datum T (const c) e)).det` |
| `Derivations/FourDimensions.lean:325` | `rows_one` | A | `rows 0 (datum T R Fin.succ) = 1` |
| `Derivations/FourDimensions.lean:337` | `tors_zero` | A | `tors i j a b (datum 0 R e) = 0` |
| `Derivations/FourDimensions.lean:350` | `curved_open` | A | `IsOpen (curved n k).U` |
| `Derivations/FourDimensions.lean:353` | `curved_axis` | A | `ax (cE k) i =ᶠ[nhds x] fun y => speed k y • (Pi.single i 1 : Pt n)` |
| `Derivations/FourDimensions.lean:359` | `curved_fd` | A | `fderiv ℝ (fun y : Pt n => speed k y • (Pi.single i 1 : Pt n)) x w = (k * w 0) • (Pi.single i 1 : Pt n)` |
| `Derivations/FourDimensions.lean:366` | `curved_symm` | A | `(cE k x).symm w = (speed k x)⁻¹ • w` |
| `Derivations/FourDimensions.lean:374` | `curved_bracket` | A | `bracket (cE k) x i j a = k * ((Pi.single i 1 : Pt n) 0 * gm j a - (Pi.single j 1 : Pt n) 0 * gm i a)` |
| `Derivations/FourDimensions.lean:387` | `curved_regular` | A | `regular (curved n k)` |
| `Derivations/FourDimensions.lean:402` | `gm_symm` | A | `gm a b = gm b a` |
| `Derivations/FourDimensions.lean:407` | `origin` | A | `(Pi.single i 1 : Pt n) 0 = (Pi.single 0 1 : Pt n) i` |
| `Derivations/FourDimensions.lean:410` | `curved_torsion` | A | `torsion (curved n k) x = 0` |
| `Derivations/FourDimensions.lean:418` | `lower` | A | `∑ k, sg k * (gm j k * F k) = F j` |
| `Derivations/FourDimensions.lean:425` | `curved_curvature` | A | `curvature (curved n k) x = const (k^2)` |
| `Derivations/FourDimensions.lean:457` | `curvature_left` | A | `∀ a b i j, curvature v x a b i j = -curvature v x b a i j` |
| `Derivations/FourDimensions.lean:472` | `small_const` | A | `∃ c, R = const c` |
| `Derivations/FourDimensions.lean:487` | `first_two` | A | `firstChannel X K i j = X none none * K 0 1 (some 0) (some 1) + X none (some 0) * K 0 1 (some 1) none + X none (some 1) * K 0 1 none (some 0)` |
| `Derivations/FourDimensions.lean:510` | `lin_two` | A | `R = const (H^2)` |
| `Derivations/FourDimensions.lean:561` | `below` | A | `¬ Pass (compare n C)` |
| `Derivations/FourDimensions.lean:574` | `disagree` | A | `∃ v, (compare n C).vacuum (tors i j, lin H i j - quad H i j k l) v ∧ ¬ (compare n C).vacuum (tors i j, lin H i j) v` |
| `Derivations/FourDimensions.lean:595` | `slots` | A | `∃ i j k l : Fin n, i ≠ j ∧ i ≠ k ∧ i ≠ l ∧ j ≠ k ∧ j ≠ l ∧ k ≠ l` |
| `Derivations/FourDimensions.lean:598` | `above` | A | `¬ Common (compare n C)` |
| `Derivations/FourDimensions.lean:607` | `only_four` | A | `Pass (compare n C) ↔ n + 1 = 4` |
| `Derivations/FourDimensions.lean:628` | `bil_apply` | A | `bil w x y = ∑ a, ∑ b, (x a * y b) • w a b` |
| `Derivations/FourDimensions.lean:637` | `rows_pull` | A | `rows a (pullback d x) = rowData (frameL d) (unitRow (lab n a)) x` |
| `Derivations/FourDimensions.lean:644` | `shifted_pull` | A | `shifted H a (pullback d x) = fun p q => curL d H (x p) (x q)` |
| `Derivations/FourDimensions.lean:652` | `natural_lin` | A | `Natural (lin H i j a)` |
| `Derivations/FourDimensions.lean:656` | `natural_quad` | A | `Natural (quad H i j k l a)` |
| `Derivations/FourDimensions.lean:661` | `natural_tors` | A | `Natural (tors i j a b)` |
| `Derivations/FourDimensions.lean:676` | `act_det` | A | `(act M).det = Matrix.det (Matrix.of M)` |
| `Derivations/FourDimensions.lean:678` | `act_int` | A | `int (fun a => ∑ i, M a i * u i) = int u ᵥ* act M` |
| `Derivations/FourDimensions.lean:684` | `act_two` | A | `skewL n ((move M d).two i j) = pushBiv (act M) (skewL n (d.two i j))` |
| `Derivations/FourDimensions.lean:700` | `act_row` | A | `unitRow (lab n a) ᵥ* act M = fun q => M ((lab n).symm q) a` |
| `Derivations/FourDimensions.lean:705` | `act_rows` | A | `(rows a (move M d)).updateRow none (fun q => M ((lab n).symm q) a) = rows a d * act M` |
| `Derivations/FourDimensions.lean:712` | `act_shifted` | A | `shifted H a (move M d) = fun p q => pushBiv (act M) (shifted H a d p q)` |
| `Derivations/FourDimensions.lean:724` | `shifted_skew` | A | `shifted H a d i j p q = -shifted H a d i j q p` |
| `Derivations/FourDimensions.lean:732` | `detL_apply` | A | `detL Y u = (Y.updateRow none u).det` |
| `Derivations/FourDimensions.lean:733` | `probe_up` | A | `HigherDimensionWitness.relabel (X.updateRow none u) σ = (HigherDimensionWitness.relabel X σ).updateRow none u` |
| `Derivations/FourDimensions.lean:737` | `first_probe` | A | `∃ L : IntVec (Fin n) →ₗ[ℝ] ℝ, ∀ u, firstChannel (X.updateRow none u) K i j = L u` |
| `Derivations/FourDimensions.lean:745` | `second_probe` | A | `∃ L : IntVec (Fin n) →ₗ[ℝ] ℝ, ∀ u, secondChannel (X.updateRow none u) K i j k l = L u` |
| `Derivations/FourDimensions.lean:755` | `probe_sum` | A | `∑ b, c b * L (unitRow (lab n b)) = L (fun q => c ((lab n).symm q))` |
| `Derivations/FourDimensions.lean:763` | `rows_probe` | A | `rows b d = (rows a d).updateRow none (unitRow (lab n b))` |
| `Derivations/FourDimensions.lean:768` | `shifted_probe` | A | `shifted H b d = shifted H a d` |
| `Derivations/FourDimensions.lean:770` | `proper_lin` | A | `∑ b, M b a * lin H i j b (move M d) = lin H i j a d` |
| `Derivations/FourDimensions.lean:779` | `proper_quad` | A | `∑ b, M b a * quad H i j k l b (move M d) = quad H i j k l a d` |
| `Derivations/FourDimensions.lean:790` | `proper_tors` | A | `∑ x, ∑ y, (M x a * M y b) * tors i j x y (move M d) = tors i j a b d` |
| `Derivations/FourDimensions.lean:817` | `detects_tors` | A | `T = 0` |
| `Derivations/FourDimensions.lean:841` | `const_facts` | A | `(∀ a b i j, const (n:=n) c a b i j = -const c b a i j) ∧ (∀ a b i j, const (n:=n) c a b i j = -const c a b j i) ∧ ∀ a i j k, const (n:=n) c a i j k + …` |
| `Derivations/FourDimensions.lean:851` | `const_nil` | A | `const (n:=n) 0 = 0` |
| `Derivations/FourDimensions.lean:854` | `explicit_admissible` | A | `Admissible H r.1 r.2` |
| `Derivations/FourDimensions.lean:899` | `uniform_only_four` | A | `Pass (uniform n H) ↔ n + 1 = 4` |
| `Derivations/FourDimensions.lean:903` | `explicit_only_four` | A | `Pass (compare n (Explicit H)) ↔ n + 1 = 4` |

### FourteenEvents

The sample map at `Derivations/FourteenEvents.lean:25-34` uses the points and phases at `Derivations/FourteenEvents.lean:135-143`. Fourteen events are minimal for silence. Reconstruction also uses nine pulse readings at `Derivations/FourteenEvents.lean:183-205`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/FourteenEvents.lean:36` | `columns` **p** | A | `T r (point s) = J + r • ∑ a, (s a : ℂ) • W a` |
| `Derivations/FourteenEvents.lean:43` | `reading` **p** | A | `observe M r (point s) = J * M * Jᴴ + r • ∑ a, (s a : ℂ) • P M a + star r • ∑ a, (s a : ℂ) • Q M a + ∑ b, ∑ a, (s a * s b : ℂ) • S M a b` |
| `Derivations/FourteenEvents.lean:56` | `fold` **p** | A | `e 1 * clifford k * e 1 + e 2 * clifford k * e 2 + e 3 * clifford k * e 3 = clifford k` |
| `Derivations/FourteenEvents.lean:60` | `skew` **p** | A | `(e 0)ᴴ = 1 ∧ (e 1)ᴴ = -e 1 ∧ (e 2)ᴴ = -e 2 ∧ (e 3)ᴴ = -e 3 ∧ ∀ k, (clifford k)ᴴ = -clifford k` |
| `Derivations/FourteenEvents.lean:66` | `first` **p** | A | `P M 0 = e 1 * P M 1 + e 2 * P M 2 + e 3 * P M 3 ∧ Q M 0 = -(Q M 1 * e 1 + Q M 2 * e 2 + Q M 3 * e 3)` |
| `Derivations/FourteenEvents.lean:81` | `turn` **p** | A | `e 0 * X * (e 0)ᴴ + e a * X * (e a)ᴴ - e b * X * (e b)ᴴ - e c * X * (e c)ᴴ = (-2 * (e a * X).trace) • e a ∧ e a * X * (e b)ᴴ + e b * X * (e a)ᴴ - e 0 * X …` |
| `Derivations/FourteenEvents.lean:92` | `second` **p** | A | `br (e b) U + br (e c) V = 0` |
| `Derivations/FourteenEvents.lean:123` | `core` **p** | A | `∀ a, P a = 0` |
| `Derivations/FourteenEvents.lean:143` | `unit` **p** | A | `phase j * star (phase j) = 1 ∧ unitPoint (point (quad j))` |
| `Derivations/FourteenEvents.lean:148` | `visible` **p** | A | `Invisible M` |
| `Derivations/FourteenEvents.lean:185` | `fourteen` | A | `silent M ↔ ∀ j, observe M (phase j) (point (quad j)) = 0` |
| `Derivations/FourteenEvents.lean:191` | `complete` | A | `M = N` |
| `Derivations/FourteenEvents.lean:204` | `least` | A | `IsLeast {n \| ∃ e : Fin n → Event, ∀ M, (∀ j, history M (e j).1 (e j).2 = 0) → silent M} 14` |

### FrameMeeting

The moving-frame test at `Derivations/FrameMeeting.lean:28-31` is compared with the retained table. The non-vacuum case limits what a successful sample entails.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/FrameMeeting.lean:24` | `base` **p** | B | `Consequences y.2` |
| `Derivations/FrameMeeting.lean:32` | `pointwise` | B | `testAt y.2 i j H k p ↔ k^2 = H^2*(1-probability y.2 h i j H (p 0)^2)` |
| `Derivations/FrameMeeting.lean:62` | `global` | B | `(∀ p, testAt y.2 i j H k p) ↔ H = 0 ∧ k = 0` |
| `Derivations/FrameMeeting.lean:87` | `nonvacuum` | B | `let v := ExpandingCylinder.patch (rate i j 0) let R := curvature v.E v.Γ p testAt y.2 i j 0 0 p ∧ scalarCurvature v p = 3 ∧ TraceResponse.tr …` |
| `Derivations/FrameMeeting.lean:107` | `light` **p** | B | `let v := ExpandingCylinder.patch m MatterDuality.data (curvature v.E v.Γ p) a = ((2*(ExpandingCylinder.sectional m (p 0)-ExpandingCylinder.acceleration …` |
| `Derivations/FrameMeeting.lean:129` | `coefficient` | B | `let v := ExpandingCylinder.patch (rate i j H) let z := probability y.2 h i j H (p 0) MatterDuality.recover (curvature v.E v.Γ p) = K ((-(W H k z : ℂ)/4) …` |
| `Derivations/FrameMeeting.lean:147` | `amplitude` | B | `let q := probability y.2 h i j H HasDerivAt (fun u => W H k (q u)) ((1-2*H^2+4*H^2*q t)*(-rate i j H * q t * (1-q t))) t` |
| `Derivations/FrameMeeting.lean:166` | `fromRun` | B | `Result y.2 h` |

### FrameSigns

Frame flips at `Derivations/FrameSigns.lean:19-39` preserve the metric. Their retention in the table additionally uses the geometric step. The final count concerns silent variations at `Derivations/FrameSigns.lean:117-125`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/FrameSigns.lean:25` | `val_sq` **p** | A | `val s i * val s i = 1` |
| `Derivations/FrameSigns.lean:37` | `metric_same` | A | `metric (turned s E) = metric E` |
| `Derivations/FrameSigns.lean:44` | `axis_eq` **p** | A | `axis (turned s E) i = val s i • axis E i` |
| `Derivations/FrameSigns.lean:54` | `bracket_eq` **p** | A | `bracket (turned s E) x i j k = val s i * val s j * val s k * bracket E x i j k` |
| `Derivations/FrameSigns.lean:61` | `levi_eq` **p** | A | `levi (turned s E) = fun x i j k => val s i * val s j * val s k * levi E x i j k` |
| `Derivations/FrameSigns.lean:67` | `curvature_eq` **p** | A | `curvature (turned s E) (levi (turned s E)) x a b i j = val s a * val s b * val s i * val s j * curvature E (levi E) x a b i j` |
| `Derivations/FrameSigns.lean:90` | `table` | B | `move s w ∈ (y.2.1 h).patches ∧ (move s w).U = w.U ∧ metric (move s w).E = metric w.E ∧ ∀ i, axis (move s w).E i = val s i • axis w.E i` |
| `Derivations/FrameSigns.lean:140` | `count` | A | `Module.finrank ℝ (Matrix Idx Idx ℝ) = 16 ∧ Module.finrank ℝ (LinearMap.ker variation) = 6 ∧ Module.finrank ℝ (LinearMap.range variation) = 10` |

### FrameTrace

The tensor and scalar trace at `Derivations/FrameTrace.lean:25-31` convert a transition probability to curvature data. Flow, clock and cosmological parameters remain distinct.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/FrameTrace.lean:35` | `evolution` | B | `let q := probability y.2 h i j H let b := ExpandingCylinder.h (rate i j H) t HasDerivAt (fun s => τ H Λ (q s)) (-2*b*(τ H Λ (q t) - 12*(Λ^2-H^2))) t ∧ …` |
| `Derivations/FrameTrace.lean:62` | `projected` | B | `let q := probability y.2 h i j H let v := ExpandingCylinder.patch (rate i j H) Projects q v ∧ ∀ p : Point, Gravity.einsteinTensor v Λ p = tensor H Λ (q …` |
| `Derivations/FrameTrace.lean:87` | `along_time` **p** | B | `along (ExpandingCylinder.E m) a (fun x => f (x 0)) p = if a = 0 then deriv f (p 0) else 0` |
| `Derivations/FrameTrace.lean:99` | `conserved` | B | `let v := ExpandingCylinder.patch (rate i j H) ExpandingCylinder.divergence v (Gravity.einsteinTensor v Λ) p k = 0` |

### GaugeFeedback

Hypercharge, Hopf direction, projection and Weyl equation are selected at `Derivations/GaugeFeedback.lean:22-31`, `Derivations/GaugeFeedback.lean:97-101` and `Derivations/GaugeFeedback.lean:151-161`. Their comparison retains some information and loses other data.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/GaugeFeedback.lean:33` | `source` | B | `Y = Matrix.diagonal (fun i => (hypercharge i : ℂ)) ∧ Radiation.source Y = (0,(2:ℂ) • hopf)` |
| `Derivations/GaugeFeedback.lean:46` | `helicity` | B | `Radiation.curl A = hopf ∧ Radiation.curl hopf = (2:ℂ) • hopf ∧ Radiation.div hopf = 0 ∧ Radiation.dot hopf = 0` |
| `Derivations/GaugeFeedback.lean:61` | `field` | B | `Radiation.solves (Radiation.source Y) F ↔ F = (0,hopf)` |
| `Derivations/GaugeFeedback.lean:76` | `compressed` | B | `MaxCurrent.lifted Y z = signed z` |
| `Derivations/GaugeFeedback.lean:102` | `projection` | B | `potential z = project z RoundGauge.spin ∧ n z = (-2:ℂ) • project z (RoundGauge.magnetic RoundGauge.spin) ∧ n z = (2:ℂ) • potential z` |
| `Derivations/GaugeFeedback.lean:120` | `spin_matrix` | A | `I • Affine.triplet (potential z) = (1/2:ℂ) • signed z` |
| `Derivations/GaugeFeedback.lean:128` | `eigenspaces` | A | `signed z *ᵥ z = z ∧ signed z *ᵥ Affine.mate z = -Affine.mate z` |
| `Derivations/GaugeFeedback.lean:138` | `unit_field` | A | `n z ⬝ᵥ n z = 1 ∧ ∀ i, star (n z i) = n z i` |
| `Derivations/GaugeFeedback.lean:162` | `branches` | B | `dirac up = (3/2:ℂ) • up ∧ dirac down = (3/2:ℂ) • down ∧ atPoint x up = chart x.val ∧ atPoint x down = mate (chart x.val)` |
| `Derivations/GaugeFeedback.lean:172` | `never_zero` **p** | A | `z ≠ 0` |
| `Derivations/GaugeFeedback.lean:176` | `frequency` **p** | B | `weyl q (wave f ω) t x ↔ ω = 1` |
| `Derivations/GaugeFeedback.lean:199` | `frequencies` | B | `(weyl 1 (wave up ω) t x ↔ ω = 1) ∧ (weyl (-1) (wave down ω) t x ↔ ω = 1)` |
| `Derivations/GaugeFeedback.lean:222` | `same_current` | A | `current x ω t = MaxCurrent.lifted Y (chart x.val)` |
| `Derivations/GaugeFeedback.lean:237` | `coefficient` | B | `q • current x ω t = MaxCurrent.lifted Y (chart x.val) ↔ q = 1` |
| `Derivations/GaugeFeedback.lean:250` | `energy_fixed` | B | `Maxwell.energy 0 (magnetic z) = 1/2` |
| `Derivations/GaugeFeedback.lean:263` | `energy_forgets` | B | `n (mate z) = -n z ∧ n (mate z) ≠ n z ∧ Maxwell.energy 0 (magnetic (mate z)) = Maxwell.energy 0 (magnetic z)` |
| `Derivations/GaugeFeedback.lean:293` | `obstruction` | B | `curvatureRicci (curvature p.E p.Γ x) 0 0 - scalarCurvature p x / 2 * lorentzMetric 0 0 + 3*H^2 * lorentzMetric 0 0 = κ * Maxwell.energy 0 (magnetic z) ↔ …` |
| `Derivations/GaugeFeedback.lean:315` | `fromRun` | B | `let z := chart x.val Y = Matrix.diagonal (fun i => (hypercharge i : ℂ)) ∧ Radiation.source Y = (0,(2:ℂ) • hopf) ∧ potential z = project z …` |

### GaugePulse

The explicit gauge trajectory at `Derivations/GaugePulse.lean:56-61` and `Derivations/GaugePulse.lean:99-101` is compared through the stress at `Derivations/GaugePulse.lean:180-186`. The time change at `Derivations/GaugePulse.lean:195` introduces a second clock.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/GaugePulse.lean:22` | `dsech` | A | `HasDerivAt (sech A k) (velocity A k t) t` |
| `Derivations/GaugePulse.lean:33` | `dvelocity` | A | `HasDerivAt (velocity A k) (k^2 * sech A k t * (1 - 2 / Real.cosh (k*t)^2)) t` |
| `Derivations/GaugePulse.lean:48` | `kinetic` | A | `velocity A k t ^ 2 = k^2 * sech A k t ^ 2 * (1 - 1 / Real.cosh (k*t)^2)` |
| `Derivations/GaugePulse.lean:63` | `dφ` | A | `HasDerivAt φ (v t) t` |
| `Derivations/GaugePulse.lean:65` | `dv` | A | `HasDerivAt v (-2 * φ t * (φ t^2 - 1)) t` |
| `Derivations/GaugePulse.lean:74` | `energy` | A | `v t^2 + (φ t^2 - 1)^2 = 1` |
| `Derivations/GaugePulse.lean:80` | `magnetic_energy` | B | `b t ^ 2 = BeforeProjection.energy (Higgs.neutral (φ t))` |
| `Derivations/GaugePulse.lean:85` | `da` | A | `HasDerivAt a (e t) t` |
| `Derivations/GaugePulse.lean:87` | `de` | A | `HasDerivAt e (w t) t` |
| `Derivations/GaugePulse.lean:93` | `db` | A | `HasDerivAt b (2*φ t*e t) t` |
| `Derivations/GaugePulse.lean:103` | `lift` **p** | A | `HasDerivAt (fun s => frame (f s)) (frame x) t` |
| `Derivations/GaugePulse.lean:111` | `dA` | A | `HasDerivAt A (V t) t` |
| `Derivations/GaugePulse.lean:112` | `dV` | A | `HasDerivAt V (W t) t` |
| `Derivations/GaugePulse.lean:114` | `solves` | B | `vacuum (A t) (V t) (W t)` |
| `Derivations/GaugePulse.lean:120` | `spatial` | B | `magnetic (A t) = frame (b t)` |
| `Derivations/GaugePulse.lean:129` | `distinct` | A | `magnetic (A 0) ≠ magnetic spin` |
| `Derivations/GaugePulse.lean:140` | `moving` | B | `V t ≠ 0` |
| `Derivations/GaugePulse.lean:155` | `pair` | A | `inner (frame x i) (frame y j) = 4*x*y * Cylinder.gram i j` |
| `Derivations/GaugePulse.lean:168` | `same_gram` | B | `gram t i j = Cylinder.gram i j` |
| `Derivations/GaugePulse.lean:173` | `no_flux` | B | `poynting t i = 0` |
| `Derivations/GaugePulse.lean:187` | `same_stress` | B | `stress r t = Cylinder.stress r` |
| `Derivations/GaugePulse.lean:197` | `dclock` | A | `HasDerivAt (clock m) (u m t) t` |
| `Derivations/GaugePulse.lean:213` | `changing` | B | `speed m t ≠ 0` |
| `Derivations/GaugePulse.lean:220` | `properTime` | B | `HasDerivAt (potential m) (speed m t) t ∧ gauss (potential m t) (speed m t) = 0 ∧ HasDerivAt (speed m) (-(h m t • speed m t) - u m t ^ 2 • covCurl …` |
| `Derivations/GaugePulse.lean:247` | `scale` **p** | A | `inner (x • X) (x • Y) = x ^ 2 * inner X Y` |
| `Derivations/GaugePulse.lean:253` | `measured` | B | `inner (electric m t i) (electric m t j) + inner (spatialField m t i) (spatialField m t j) = Cylinder.gram i j / radius m t^4 ∧ inner (electric m t i) …` |
| `Derivations/GaugePulse.lean:269` | `source` | B | `ExpandingCylinder.total m p i j = 4 * stress (radius m (p 0)) s i j` |
| `Derivations/GaugePulse.lean:278` | `coupled` | B | `(∀ i j, Gravity.einsteinTensor (ExpandingCylinder.patch m) (Real.sqrt (1/2)) p i j = 4 * stress (radius m (p 0)) (clock m (p 0)) i j) ↔ m^2 = 2` |

### Gravity

Vacuum and radial form are specified at `Derivations/Gravity.lean:26-27` and `Derivations/Gravity.lean:51-54`, jets at `Derivations/Gravity.lean:175-185` with harmonic gauge at `Derivations/Gravity.lean:201-206`, mass, area and signed temperature at `Derivations/Gravity.lean:218-220`, and the sourced tensor at `Derivations/Gravity.lean:302-307`.

These choices leave non-trivial equivalences to prove, including the response independence at `Derivations/Gravity.lean:337-343`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Gravity.lean:32` | `source_iff` | B | `(∀ i j, curvatureRicci (curvature v.E v.Γ x) i j - scalarCurvature v x / 2 * lorentzMetric i j + 3*H^2 * lorentzMetric i j = κ * T i j) ↔ T = 0` |
| `Derivations/Gravity.lean:56` | `trace_radial` | A | `curvatureRicci (radial a b c d) i j = (if i = 0 then a + 2*b else if i = 1 then a + 2*c else b+c+d) * lorentzMetric i j` |
| `Derivations/Gravity.lean:64` | `radial_iff` | B | `Vacuum H (radial a b c d) ↔ a = d ∧ b = c ∧ 2*c+d = 3*H^2` |
| `Derivations/Gravity.lean:83` | `friedmann_iff` | B | `Vacuum H (flrw a u w k) ↔ w = H^2*a ∧ u^2+k = H^2*a^2` |
| `Derivations/Gravity.lean:93` | `friedmann` | B | `w = H^2*a ∧ u^2+k = H^2*a^2` |
| `Derivations/Gravity.lean:107` | `static_iff` | B | `Vacuum H (staticShape A r f u b) ↔ A = (1-f)/r^2 ∧ b = 0 ∧ 1-f-r*u = 3*H^2*r^2` |
| `Derivations/Gravity.lean:121` | `integrate_static` **p** | A | `∃ M c : ℝ, ∀ r ∈ I, f r = Limits.Spherical.f H M r + q^2/r^2 ∧ δ r = c` |
| `Derivations/Gravity.lean:150` | `kottler` | B | `∃ M c : ℝ, ∀ r ∈ I, f r = Limits.Spherical.f H M r ∧ δ r = c` |
| `Derivations/Gravity.lean:187` | `linearized_ricci` | A | `2 * curvatureRicci (linearCurvature J) a b = gaugeJet J a b + gaugeJet J b a - box J a b` |
| `Derivations/Gravity.lean:202` | `linearized_wave_iff` | B | `Vacuum 0 (linearCurvature J) ↔ ∀ a b, box J a b = 0` |
| `Derivations/Gravity.lean:222` | `horizon_iff` | B | `Limits.Spherical.f H M r = 0 ↔ M = horizonMass H r` |
| `Derivations/Gravity.lean:229` | `surface_gravity` | B | `HasDerivAt (Limits.Spherical.f H (horizonMass H r)) (4*π*signedTemperature H r) r` |
| `Derivations/Gravity.lean:242` | `deSitter_normalization` | B | `horizonMass H H⁻¹ = 0 ∧ FreeFall.Temperature H (-signedTemperature H H⁻¹)` |
| `Derivations/Gravity.lean:254` | `first_law_iff` | B | `deriv (fun u => horizonMass H u / G) r = signedTemperature H r * s ↔ s = deriv (fun u => area u / (4*G)) r` |
| `Derivations/Gravity.lean:277` | `area_law` | B | `∃ C, ∀ r ∈ I, S r = area r / (4*G) + C` |
| `Derivations/Gravity.lean:309` | `shifted_q` **p** | B | `qVolume (FieldVacuum.shifted v.E v.Γ x H) s a = 2 * einsteinTensor v H x s a` |
| `Derivations/Gravity.lean:337` | `sourced_iff` | B | `gain V ≠ 0 ∧ ((∀ x ∈ v.U, originalVolumes B V (FieldVacuum.torsion v.E v.Γ x) (curvature v.E v.Γ x) = (0,fun s a => gain V * T x s a)) ↔ Set.EqOn v.Γ …` |
| `Derivations/Gravity.lean:396` | `radial_source` | B | `b = 0 ∧ 1-f-r*u = 3*H^2*r^2 + q^2/r^2` |
| `Derivations/Gravity.lean:425` | `reissner_nordstrom` | B | `∃ M c : ℝ, ∀ r ∈ I, f r = Limits.Spherical.f H M r + q^2/r^2 ∧ δ r = c` |
| `Derivations/Gravity.lean:443` | `electrovac` | B | `∃ q M c : ℝ, ∀ r ∈ I, E r = q/r^2 ∧ f r = Limits.Spherical.f H M r + q^2/r^2 ∧ δ r = c` |

### GravityFlow

The probe at `Derivations/GravityFlow.lean:34-38` is read at `Derivations/GravityFlow.lean:152-153` and `Derivations/GravityFlow.lean:185-186`. The axes scale by √q at `Derivations/GravityFlow.lean:245-249`. The predicates for transport, response and lift at `Derivations/GravityFlow.lean:393-398`, `Derivations/GravityFlow.lean:518-528` and `Derivations/GravityFlow.lean:642-649` restrict the classification.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/GravityFlow.lean:40` | `nil` **p** | A | `hop i j * hop i j = 0` |
| `Derivations/GravityFlow.lean:44` | `triple` **p** | A | `hop i j * hop j i * hop i j = hop i j` |
| `Derivations/GravityFlow.lean:58` | `left` **p** | A | `support i j * hop i j = hop i j` |
| `Derivations/GravityFlow.lean:62` | `reverse` **p** | A | `support j i = support i j` |
| `Derivations/GravityFlow.lean:65` | `squares` **p** | A | `turn i j * turn i j = support i j` |
| `Derivations/GravityFlow.lean:70` | `anti` **p** | A | `turn i j * contrast i j = -(contrast i j * turn i j)` |
| `Derivations/GravityFlow.lean:76` | `acts` **p** | A | `support i j * contrast i j = contrast i j ∧ support i j * turn i j = turn i j` |
| `Derivations/GravityFlow.lean:82` | `proj` **p** | A | `IsStarProjection (positive x)` |
| `Derivations/GravityFlow.lean:91` | `projections` | A | `IsStarProjection (signal i j) ∧ IsStarProjection (probe i j) ∧ IsStarProjection (support i j)` |
| `Derivations/GravityFlow.lean:105` | `detected` | A | `probe i j ≠ 0` |
| `Derivations/GravityFlow.lean:116` | `compress` **p** | A | `probe i j * contrast i j * probe i j = 0 ∧ probe i j * turn i j * probe i j = probe i j ∧ probe i j * support i j * probe i j = probe i j` |
| `Derivations/GravityFlow.lean:131` | `orbit` | B | `(y.2.2 h).flow t (contrast i j) = (Real.cos (delta i j*t):ℂ) • contrast i j - (Real.sin (delta i j*t):ℂ) • turn i j` |
| `Derivations/GravityFlow.lean:140` | `fixed` | B | `(y.2.2 h).flow t (support i j) = support i j` |
| `Derivations/GravityFlow.lean:155` | `sandwich` | B | `probe i j * (y.2.2 h).flow θ (signal i j) * probe i j = (((1 - Real.sin (delta i j*θ))/2:ℝ):ℂ) • probe i j` |
| `Derivations/GravityFlow.lean:165` | `weight` | B | `read y.2 h i j (signal i j) θ = (1 - Real.sin (delta i j*θ))/2` |
| `Derivations/GravityFlow.lean:171` | `static` | B | `read y.2 h i j (support i j) θ = 1` |
| `Derivations/GravityFlow.lean:176` | `velocity` | B | `HasDerivAt (fun t => (y.2.2 h).flow t (contrast i j)) ((-delta i j) • turn i j) 0` |
| `Derivations/GravityFlow.lean:188` | `Adjacent.ne` | A | `i ≠ j` |
| `Derivations/GravityFlow.lean:192` | `calibrate` | A | `rate i j H ^ 2 = 2 ↔ H^2 = 1/2` |
| `Derivations/GravityFlow.lean:195` | `odds` **p** | A | `(1-Real.sinh x * (Real.cosh x)⁻¹)/2 = (1+Real.exp (2*x))⁻¹` |
| `Derivations/GravityFlow.lean:202` | `measured` | B | `probability y.2 h i j H t = ExpandingCylinder.u (rate i j H) t ^ 2` |
| `Derivations/GravityFlow.lean:208` | `logistic` | B | `let q := probability y.2 h i j H 0 < q t ∧ q t < 1 ∧ HasDerivAt q (-rate i j H * q t * (1-q t)) t` |
| `Derivations/GravityFlow.lean:221` | `opposite` | B | `probability y.2 h i j H t + probability y.2 h j i H t = 1` |
| `Derivations/GravityFlow.lean:229` | `conditional` | B | `f (probe i j * (y.2.2 h).flow θ (signal i j) * probe i j) / f (probe i j) = read y.2 h i j (signal i j) θ` |
| `Derivations/GravityFlow.lean:235` | `intrinsic` | B | `probe i j = positive ((-delta i j) • deriv (fun t => (y.2.2 h).flow t (contrast i j)) 0)` |
| `Derivations/GravityFlow.lean:250` | `unique` | B | `v = w` |
| `Derivations/GravityFlow.lean:267` | `frame` | B | `Projects (probability y.2 h i j H) (ExpandingCylinder.patch (rate i j H))` |
| `Derivations/GravityFlow.lean:278` | `source` | B | `stress (probability y.2 h i j H) = ExpandingCylinder.total (rate i j H)` |
| `Derivations/GravityFlow.lean:285` | `compatible` | B | `(∀ p a b, Gravity.einsteinTensor v Λ p a b = κ * stress (probability y.2 h i j H) p a b) ↔ H^2 = 1/2 ∧ Λ^2 = 1/2 ∧ κ = 1` |
| `Derivations/GravityFlow.lean:293` | `settled` | B | `let q := fun t => read y.2 h i j (support i j) (Settling.angle H t) Projects q StaticCylinder.patch ∧ ((∀ p a b, Gravity.einsteinTensor …` |
| `Derivations/GravityFlow.lean:306` | `base` **p** | B | `Consequences y.2` |
| `Derivations/GravityFlow.lean:315` | `generators` | B | `hidden q p = ((q (p 0):ℂ)^2/8) • (SpinOrbit.generator v + SpinOrbit.generator (Affine.mate v))` |
| `Derivations/GravityFlow.lean:326` | `invisible` | B | `EventMoments.ReadsAt (hidden q p) θ x (covariant (stress q p))` |
| `Derivations/GravityFlow.lean:362` | `recover` | A | `0 < F.det ∧ F.adjugate * triad p = q • triad p ↔ F = Real.sqrt q • (1:Spatial)` |
| `Derivations/GravityFlow.lean:399` | `carries_iff` | B | `Carries q v ↔ Projects q v` |
| `Derivations/GravityFlow.lean:415` | `large` **p** | A | `1 < \|delta i j\|` |
| `Derivations/GravityFlow.lean:442` | `selects` | B | `(∀ t, 0 < probability y.2 h i j H t) ↔ Adjacent i j` |
| `Derivations/GravityFlow.lean:466` | `reading` | B | `probe i j * (y.2.2 h).flow (Settling.angle H (p 0)) ((triad p k a : ℂ) • signal i j) * probe i j = (field (probability y.2 h i j H) p a k : ℂ) • probe i j` |
| `Derivations/GravityFlow.lean:474` | `total` | B | `∑ k, SpinOrbit.stress (field q p k) a b = stress q p a b` |
| `Derivations/GravityFlow.lean:478` | `Carries.positive` | B | `0 < probability z h i j H t` |
| `Derivations/GravityFlow.lean:497` | `lifts_iff` | B | `(∃! v, Carries (probability y.2 h i j H) v) ↔ Adjacent i j` |
| `Derivations/GravityFlow.lean:514` | `calibrated` | A | `calibration ^ 2 = 1/2` |
| `Derivations/GravityFlow.lean:529` | `response` | B | `Response q` |
| `Derivations/GravityFlow.lean:548` | `response_iff` | B | `Response (probability y.2 h i j H) ↔ Adjacent i j ∧ H^2 = 1/2` |
| `Derivations/GravityFlow.lean:564` | `stationary` | B | `Response (fun t => read y.2 h i j (support i j) (Settling.angle H t))` |
| `Derivations/GravityFlow.lean:570` | `half` **p** | B | `¬ Response (fun _ => 1/2)` |
| `Derivations/GravityFlow.lean:589` | `classification` | B | `Response (probability y.2 h i j H) ↔ Adjacent i j ∧ H^2 = 1/2` |
| `Derivations/GravityFlow.lean:604` | `fromRun` | B | `∃ C : Single.Cov, C ∈ (y.2.1 h).scalars ∧ VacuumScalar.adjacent C ∧ ∃ i j : Mode, delta i j = BeatMass.visible ∧ IsStarProjection (signal i j) ∧ …` |
| `Derivations/GravityFlow.lean:650` | `lift_iff` | B | `Lift y.2 h i j (Settling.angle H) v ↔ Carries (probability y.2 h i j H) v` |
| `Derivations/GravityFlow.lean:663` | `operators` | B | `((∃! v, Lift y.2 h i j η v) ∧ ∀ v, Lift y.2 h i j η v → Single.regular v ∧ ∀ p a b, Gravity.einsteinTensor v calibration p a b = ∑ k, SpinOrbit.stress …` |

### HiddenAlgebra

A quadratic operator at `Derivations/HiddenAlgebra.lean:30-32` represents the hidden coordinates. Faithfulness and the limit argument can be separated from the selected dynamics.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/HiddenAlgebra.lean:33` | `move` **p** | A | `allModes i * star (allModes j) * allModes k - allModes k * (allModes i * star (allModes j)) = if k = j then allModes i else 0` |
| `Derivations/HiddenAlgebra.lean:41` | `column` | A | `quadratic M * allModes k - allModes k * quadratic M = ∑ i, M i k • allModes i` |
| `Derivations/HiddenAlgebra.lean:48` | `coefficient` | A | `let c := quadratic M * allModes k - allModes k * quadratic M c * star (allModes l) + star (allModes l) * c = M l k • (1:𝒜)` |
| `Derivations/HiddenAlgebra.lean:56` | `faithful` | A | `Function.Injective quadratic` |
| `Derivations/HiddenAlgebra.lean:65` | `letter` | B | `(y.2.2 h).flow t (allModes i) = Evolution.phase (frequency i) t • allModes i` |
| `Derivations/HiddenAlgebra.lean:77` | `evolution` | B | `(y.2.2 h).flow t (quadratic M) = quadratic (phases t * M * (phases t)ᴴ)` |
| `Derivations/HiddenAlgebra.lean:88` | `stationary` | B | `(y.2.2 h).flow t (quadratic (K D)) = quadratic (K D)` |
| `Derivations/HiddenAlgebra.lean:92` | `full` | B | `silent M ↔ ∃! D, (y.2.2 h).flow t (quadratic M) = quadratic (K D)` |
| `Derivations/HiddenAlgebra.lean:100` | `limit_constant` | A | `∀ t s, f t = f s` |
| `Derivations/HiddenAlgebra.lean:108` | `scalar_square` | A | `K 1 * K 1 + (2:ℂ) • K 1 = (3:ℂ) • (1:Eight)` |
| `Derivations/HiddenAlgebra.lean:113` | `generator` | A | `(4:ℂ) • omega + K 1 = (-9:ℂ) • (1:Eight)` |

### HiddenConnection

The action at `Derivations/HiddenConnection.lean:24-29` gives representation identities. The final derivative combines the connection with the observed rate at `Derivations/HiddenConnection.lean:102-110`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/HiddenConnection.lean:30` | `action` **p** | A | `Stress.encode (act G T) = W G * Stress.encode T + Stress.encode T * (W G)ᴴ` |
| `Derivations/HiddenConnection.lean:43` | `trace_act` **p** | A | `tr (act G T) = 0` |
| `Derivations/HiddenConnection.lean:49` | `rotation` | A | `block (Physics.CurvatureJet.adjust R G) = W G * block R + block R * (W G)ᴴ` |
| `Derivations/HiddenConnection.lean:71` | `faithful` **p** | A | `Function.Injective readMap` |
| `Derivations/HiddenConnection.lean:73` | `back` **p** | A | `readMap (block R) = MatterDuality.data R` |
| `Derivations/HiddenConnection.lean:111` | `derivative` | B | `covariant v.E v.Γ x e = block (CurvatureJet.jet v.E v.Γ x e)` |

### HiddenResponse

The two-time product at `Derivations/HiddenResponse.lean:28-30` and predicted tensor at `Derivations/HiddenResponse.lean:51-58` define the comparison. Recovery of the coefficient itself is an inverse problem.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/HiddenResponse.lean:31` | `transport` | B | `product y.2 h s t M = quadratic (RelativeFlow.transport M s t)` |
| `Derivations/HiddenResponse.lean:43` | `unique` | A | `(∀ s t, product y.2 h s t M = quadratic (F s t)) ↔ F 0 0 = M ∧ ∀ s t i j, HasDerivAt (fun u => F u t i j) ((-(frequency i : ℂ) * Complex.I) * F s t i j) …` |
| `Derivations/HiddenResponse.lean:59` | `section_of` | B | `let R := representative k T Algebraic R ∧ recover R = M ∧ curvatureRicci R 0 0 = -3*k^2 ∧ response k R = fun i j => T i j - T 0 0 * lorentzMetric i j` |
| `Derivations/HiddenResponse.lean:89` | `classify` | B | `tr (predicted y.2 h t b M T) = -4 * ThermalTrace.reading y.2 h t b M ∧ ∀ R, Algebraic R → (response k R = predicted y.2 h t b M T ↔ recover R = M ∧ …` |
| `Derivations/HiddenResponse.lean:115` | `fromRun` | B | `∃! T : Tensor, Physics.Stress.Reads M T ∧ tr (predicted y.2 h t b M T) = -4 * ThermalTrace.reading y.2 h t b M ∧ ∀ R, Algebraic R → (response k R = …` |
| `Derivations/HiddenResponse.lean:130` | `calibrated` | B | `probe y.2 h b (quadratic M) = M` |
| `Derivations/HiddenResponse.lean:140` | `observed` | B | `probe y.2 h b (product y.2 h s t M) = RelativeFlow.transport M s t` |

### HiddenTransport

The chosen derivative blocks at `Derivations/HiddenTransport.lean:23-28` are contracted before comparing with the temporal data at `Derivations/HiddenTransport.lean:135-136`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/HiddenTransport.lean:30` | `encoded` | A | `block R = Stress.encode (NullData.remove (curvatureRicci R))` |
| `Derivations/HiddenTransport.lean:39` | `doubleTrace` **p** | A | `(∑ i : Fin 3, ∑ s : Fin 3, R s.succ i.succ s.succ i.succ) = tr (curvatureRicci R) + 2*curvatureRicci R 0 0` |
| `Derivations/HiddenTransport.lean:52` | `contractions` | A | `total N = tr (curvatureRicci (N 0)) + 2 * curvatureRicci (N 0) 0 0 ∧ ∀ i, mixed N i = curvatureRicci (N 0) 0 i.succ` |
| `Derivations/HiddenTransport.lean:64` | `components` | A | `4*(block (N 0) i j).re = curvatureRicci (N 0) i.succ j.succ - (if i = j then total N/2 else 0) ∧ 4*(block (N 0) i j).im = Stress.cross (mixed N) i j` |
| `Derivations/HiddenTransport.lean:85` | `tides` | B | `N 0 0 i.succ 0 j.succ = spatial N i j - (if i = j then total N/2 else 0) - 4*(block (N 0) i j).re` |
| `Derivations/HiddenTransport.lean:95` | `scalar` | B | `tr (curvatureRicci (N 0)) = 2*total N + 8*(block (N 0)).trace.re ∧ curvatureRicci (N 0) 0 0 = -(total N/2) - 4*(block (N 0)).trace.re` |
| `Derivations/HiddenTransport.lean:104` | `six` | B | `(∀ i j, (block (N 0) i j).re = (block (M 0) i j).re) ↔ N 0 = M 0` |
| `Derivations/HiddenTransport.lean:126` | `silent` | B | `block (N e) = 0` |
| `Derivations/HiddenTransport.lean:137` | `plus` **p** | A | `Algebraic (R + polar time A)` |
| `Derivations/HiddenTransport.lean:161` | `free` | B | `∃ M : Jet, (∀ e, Algebraic (M e)) ∧ (∀ e i j a b, defect M e i j a b = 0) ∧ (∀ e, e ≠ 0 → M e = N e) ∧ ∀ i j, (block (M 0) i j).re = (block (N 0) i …` |

### Higgs

The symmetry and degree hypotheses at `Derivations/Higgs.lean:20-27` force the potential form at `Derivations/Higgs.lean:52`. The motion equation also needs the balance prescription at `Derivations/Higgs.lean:101-104`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Higgs.lean:28` | `radial` | A | `V z = V (neutral (Real.sqrt (size z)))` |
| `Derivations/Higgs.lean:54` | `line` **p** | A | `size (neutral r) = r^2` |
| `Derivations/Higgs.lean:57` | `classify` | A | `∃! p : ℝ × ℝ × ℝ, V = potential p.1 p.2.1 p.2.2` |
| `Derivations/Higgs.lean:84` | `variation` | A | `HasDerivAt (fun t : ℝ => potential a μ b (z + t • w)) ((μ+b*size z)*pairing z w) 0` |
| `Derivations/Higgs.lean:105` | `separates` **p** | A | `v = 0` |
| `Derivations/Higgs.lean:113` | `equation` | B | `balance (potential a μ b) z acc ↔ acc + (3/4+μ+b*size z) • z = 0` |
| `Derivations/Higgs.lean:133` | `doublet` | B | `∃! p : ℝ × ℝ × ℝ, V = potential p.1 p.2.1 p.2.2 ∧ ∀ z acc, balance V z acc ↔ acc + (3/4+p.2.1+p.2.2*size z) • z = 0` |

### HorizonFlow

The return criterion at `Derivations/HorizonFlow.lean:32-43` is mathematical. The selected reading, mass and work at `Derivations/HorizonFlow.lean:184-190` and `Derivations/HorizonFlow.lean:250-260` supply the horizon interpretation. The pair return at `Derivations/HorizonFlow.lean:555-564` tests another clock.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/HorizonFlow.lean:48` | `unit_kms` | A | `KMS (scaled α b) 1 φ` |
| `Derivations/HorizonFlow.lean:80` | `clock_frequency` **p** | A | `v = b*u` |
| `Derivations/HorizonFlow.lean:94` | `unique_clock` | A | `UnitClock φ σ ↔ σ = scaled α b` |
| `Derivations/HorizonFlow.lean:114` | `scaled_return` | A | `FirstReturn (scaled α b) (P/b)` |
| `Derivations/HorizonFlow.lean:122` | `first_unique` | A | `P = Q` |
| `Derivations/HorizonFlow.lean:127` | `local_generator` | B | `let σ := scaled (z.2 h).flow b.val HasDerivAt (fun u => σ u x) (b.val • (Complex.I • (localH s * σ t x - σ t x * localH s))) t` |
| `Derivations/HorizonFlow.lean:140` | `facts` **p** | B | `Consequences y.2` |
| `Derivations/HorizonFlow.lean:144` | `lower_eigen` **p** | B | `Eigen (y.2.2 h).flow (lower i) (gap i)` |
| `Derivations/HorizonFlow.lean:149` | `actual_return` **p** | B | `FirstReturn (y.2.2 h).flow (4*π)` |
| `Derivations/HorizonFlow.lean:155` | `clock_from_state` | B | `UnitClock ((y.2.2 h).family b) σ ↔ σ = scaled (y.2.2 h).flow b.val` |
| `Derivations/HorizonFlow.lean:161` | `returns` | B | `let p := y.2.2 r⁻¹ let b := Horizons.beta r hr FirstReturn p.flow (4*π) ∧ (∃! σ, UnitClock (p.family b) σ) ∧ (∀ σ, UnitClock (p.family b) σ → …` |
| `Derivations/HorizonFlow.lean:192` | `reading_eq` **p** | B | `reading z e r = gibbs (2*π*r) (levels e)` |
| `Derivations/HorizonFlow.lean:200` | `variance_pos` **p** | A | `0 < variance E p` |
| `Derivations/HorizonFlow.lean:211` | `nonconstant` **p** | A | `levels e (fun _ => true) ≠ levels e (fun _ => false)` |
| `Derivations/HorizonFlow.lean:216` | `slope` | B | `deriv (fun s => energy (levels e) (reading z e s)) r < 0 ∧ entropySlope z e r = 2*π*r` |
| `Derivations/HorizonFlow.lean:252` | `mass_eq` | B | `massAt r (vacuumLambda H) = horizonMass H r` |
| `Derivations/HorizonFlow.lean:261` | `vacuum_work` | B | `massAt r (vacuumLambda r⁻¹) = 0 ∧ vacuumWork r = 1` |
| `Derivations/HorizonFlow.lean:281` | `integrated` | B | `(∫ s in l..r, entropySlope z e s * vacuumWork s) = area r/4 - area l/4` |
| `Derivations/HorizonFlow.lean:301` | `fromRun` | B | `let p := y.2.2 r⁻¹ let b := Horizons.beta r hr FreeFall.Temperature r⁻¹ b.val⁻¹ ∧ (∃! σ, UnitClock (p.family b) σ) ∧ (∫ s in (0:ℝ)..r, entropySlope y.2 …` |
| `Derivations/HorizonFlow.lean:342` | `diagonal_block` **p** | A | `diagonal s f * block (labels s) m = f m • block (labels s) m` |
| `Derivations/HorizonFlow.lean:349` | `block_diagonal` **p** | A | `block (labels s) m * diagonal s f = f m • block (labels s) m` |
| `Derivations/HorizonFlow.lean:356` | `blocks_ext` **p** | A | `x = y` |
| `Derivations/HorizonFlow.lean:361` | `local_block` **p** | A | `block (labels s) n * localH s = (levels (labels s) n : ℂ) • block (labels s) n` |
| `Derivations/HorizonFlow.lean:373` | `block_local` **p** | A | `localH s * block (labels s) n = (levels (labels s) n : ℂ) • block (labels s) n` |
| `Derivations/HorizonFlow.lean:380` | `surprise_eq` | B | `surprise ((z.2 h).family b) s = (b.val:ℂ) • localH s + (Real.log (Z b.val (levels (labels s))) : ℂ) • (1:A)` |
| `Derivations/HorizonFlow.lean:391` | `phase_neg` **p** | A | `Evolution.phase a (-t) = star (Evolution.phase a t)` |
| `Derivations/HorizonFlow.lean:396` | `adjoint` | A | `star (unitary φ s t) = unitary φ s (-t)` |
| `Derivations/HorizonFlow.lean:403` | `group` | A | `unitary φ s t * unitary φ s u = unitary φ s (t+u)` |
| `Derivations/HorizonFlow.lean:411` | `is_unitary` | A | `unitary φ s t * star (unitary φ s t) = 1 ∧ star (unitary φ s t) * unitary φ s t = 1` |
| `Derivations/HorizonFlow.lean:417` | `transition` **p** | A | `levels (labels s) n - levels (labels s) m = ν` |
| `Derivations/HorizonFlow.lean:428` | `blocks_ext'` **p** | A | `x = y` |
| `Derivations/HorizonFlow.lean:433` | `phase_pair` **p** | A | `Evolution.phase a t * Evolution.phase b (-t) = Evolution.phase (a-b) t` |
| `Derivations/HorizonFlow.lean:440` | `on_eigen` **p** | B | `let U := unitary ((z.2 h).family b) s t U * x * star U = fieldEvolution (b.val*t) x` |
| `Derivations/HorizonFlow.lean:463` | `implementation` | B | `let U := unitary ((y.2.2 h).family b) s t U * x * star U = (y.2.2 h).flow (b.val*t) x` |
| `Derivations/HorizonFlow.lean:487` | `unique_extension` | B | `FromTables ((y.2.2 h).family b) σ ↔ σ = scaled (y.2.2 h).flow b.val` |
| `Derivations/HorizonFlow.lean:504` | `finite_support` **p** | A | `∀ᶠ s : Finset Mode in atTop, x ∈ observables s` |
| `Derivations/HorizonFlow.lean:522` | `unit_dist` **p** | A | `let U := unitary φ s t dist (U*x*star U) (U*y*star U) = dist x y` |
| `Derivations/HorizonFlow.lean:537` | `uniform_limit` | B | `let p := y.2.2 h TendstoUniformly (fun s t => unitary (p.family b) s t * x * star (unitary (p.family b) s t)) (fun t => p.flow (b.val*t) x) atTop` |
| `Derivations/HorizonFlow.lean:563` | `coherence_ne` **p** | A | `coherence i j ≠ 0` |
| `Derivations/HorizonFlow.lean:576` | `unit_beat` **p** | B | `∃ i j : Mode, Eigen fieldEvolution (coherence i j) 1` |
| `Derivations/HorizonFlow.lean:583` | `pair_period` | B | `FirstPairReturn (y.2.2 h).flow (2*π)` |
| `Derivations/HorizonFlow.lean:613` | `scaled_pair` **p** | A | `FirstPairReturn (scaled α b) (P/b)` |
| `Derivations/HorizonFlow.lean:630` | `projection` | B | `let p := y.2.2 r⁻¹ let b := Horizons.beta r hr (∃! σ, FromTables (p.family b) σ) ∧ ∀ σ, FromTables (p.family b) σ → KMS σ 1 (p.family b) ∧ ∃ P Q, …` |

### HorizonModes

Mode counts and bounds are analytic. Applying them to selected likelihoods and the deficit at `Derivations/HorizonModes.lean:284-285` and `Derivations/HorizonModes.lean:537-545` tests the proposed area dependence.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/HorizonModes.lean:28` | `monomials` **p** | A | `finrank ℂ (MvPolynomial.restrictTotalDegree (Fin 4) ℂ n) ≤ (n+1)^4` |
| `Derivations/HorizonModes.lean:43` | `scalar_count` **p** | A | `finrank ℂ (roundCorePiece μ n) ≤ (n+1)^4` |
| `Derivations/HorizonModes.lean:56` | `multiplicity` | A | `finrank ℂ (layer piece n) ≤ 2*(n+1)^4` |
| `Derivations/HorizonModes.lean:81` | `count` **p** | A | `(univ.filter (fun i => (e i).1 = n)).card ≤ 2*(n+1)^4` |
| `Derivations/HorizonModes.lean:104` | `decay` **p** | A | `Real.exp (-b/2) ≤ 1/32` |
| `Derivations/HorizonModes.lean:112` | `lower` **p** | A | `(k.1:ℝ)+1/2 ≤ gap k` |
| `Derivations/HorizonModes.lean:121` | `tail` **p** | A | `(∑ i ∈ univ.filter (fun i => (e i).1 = n), odds (b/2) (e i)) ≤ (2*Real.exp (-b/4))*(1/2:ℝ)^n` |
| `Derivations/HorizonModes.lean:147` | `log_partition` | A | `Real.log (Z (b/2) (levels e)) ≤ 4*Real.exp (-b/4)` |
| `Derivations/HorizonModes.lean:162` | `nonnegative` **p** | A | `0 ≤ entropy p` |
| `Derivations/HorizonModes.lean:171` | `half` **p** | B | `entropy (table ((z.2 h).family b) e) ≤ 2*Real.log (Z (b.val/2) (levels e))` |
| `Derivations/HorizonModes.lean:190` | `bounded` | B | `∃ C : ℝ, ∀ h {J : Type} [Fintype J] [DecidableEq J] (e : J ↪ Mode), entropy (table ((z.2 h).family b) e) ≤ C` |
| `Derivations/HorizonModes.lean:226` | `fixed_clock` | B | `∀ᶠ r : ℝ in atTop, ∀ {J : Type} [Fintype J] [DecidableEq J] (e : J ↪ Mode), entropy (table ((z.2 r⁻¹).family b) e) < a*Gravity.area r + u` |
| `Derivations/HorizonModes.lean:241` | `entropy_bound` | B | `let p := table ((z.2 h).family b) e 0 ≤ entropy p ∧ entropy p ≤ 8*Real.exp (-b.val/4)` |
| `Derivations/HorizonModes.lean:249` | `large` **p** | A | `Tendsto (fun r : ℝ => 2*π*r) atTop atTop` |
| `Derivations/HorizonModes.lean:254` | `uniform` | B | `∀ᶠ r : ℝ in atTop, ∀ (hr : 0 < r) {J : Type} [Fintype J] [DecidableEq J] (e : J ↪ Mode), let p := table ((z.2 r⁻¹).family (Horizons.beta r hr)) e 0 ≤ …` |
| `Derivations/HorizonModes.lean:269` | `no_count` | B | `∀ᶠ r : ℝ in atTop, ∀ (hr : 0 < r) {J : Type} [Fintype J] [DecidableEq J] (e : J ↪ Mode), entropy (table ((z.2 r⁻¹).family (Horizons.beta r hr)) e) < …` |
| `Derivations/HorizonModes.lean:286` | `contrast` **p** | A | `variance (logRatio (gibbs b E) (gibbs 0 E)) (gibbs 0 E) = b^2*variance E (gibbs 0 E)` |
| `Derivations/HorizonModes.lean:306` | `hot_gap` **p** | A | `0 < variance (levels e) (gibbs 0 (levels e))` |
| `Derivations/HorizonModes.lean:326` | `information` | B | `let p := table ((z.2 r⁻¹).family (Horizons.beta r hr)) e let q := table (state 0) e 0 < variance (levels e) q ∧ variance (logRatio p q) q / variance …` |
| `Derivations/HorizonModes.lean:339` | `symmetric` **p** | A | `KL (gibbs b E) (gibbs 0 E) + KL (gibbs 0 E) (gibbs b E) = b*(energy E (gibbs 0 E) - energy E (gibbs b E))` |
| `Derivations/HorizonModes.lean:348` | `relative_limit` | B | `let p := fun r : ℝ => if hr : 0 < r then table ((z.2 r⁻¹).family (Horizons.beta r hr)) e else table (state 0) e let q := table (state 0) e Tendsto (fun …` |
| `Derivations/HorizonModes.lean:376` | `odds_deriv` **p** | A | `HasDerivAt (fun t => odds t i) (-gap i * odds b i) b` |
| `Derivations/HorizonModes.lean:383` | `pressure_deriv` **p** | A | `HasDerivAt (fun t => Real.log (Z t (levels e))) (∑ i, -gap (e i) * odds b (e i) / (1 + odds b (e i))) b` |
| `Derivations/HorizonModes.lean:391` | `hot_variance` | A | `variance (levels e) (gibbs 0 (levels e)) = (∑ i, (gap (e i))^2)/4` |
| `Derivations/HorizonModes.lean:405` | `variance_cont` **p** | A | `ContinuousAt (fun b => variance E (gibbs b E)) 0` |
| `Derivations/HorizonModes.lean:412` | `deficit_deriv` **p** | A | `HasDerivAt (fun t => entropy (gibbs 0 E) - entropy (gibbs t E)) (b * variance E (gibbs b E)) b` |
| `Derivations/HorizonModes.lean:421` | `deficit_eq` **p** | A | `∃ t ∈ Set.Ioo 0 b, entropy (gibbs 0 E) - entropy (gibbs b E) = b^2 * variance E (gibbs t E) / 2` |
| `Derivations/HorizonModes.lean:436` | `hot_entropy` | B | `entropy (table (state 0) e) = Fintype.card ι * Real.log 2` |
| `Derivations/HorizonModes.lean:443` | `deficit_limit` | B | `let p := fun r : ℝ => if hr : 0 < r then table ((z.2 r⁻¹).family (Horizons.beta r hr)) e else table (state 0) e Tendsto (fun r => (Fintype.card ι * …` |
| `Derivations/HorizonModes.lean:473` | `above_quarter` | A | `1/4 < π/8 * ∑ i, (gap (e i))^2` |
| `Derivations/HorizonModes.lean:489` | `unbounded` | A | `∃ e : Unit ↪ Mode, a < π/8 * ∑ i, (gap (e i))^2` |
| `Derivations/HorizonModes.lean:506` | `fromRun` | B | `let p := table ((y.2.2 r⁻¹).family (Horizons.beta r hr)) e let q := table (state 0) e let I := variance (logRatio p q) q / variance (levels e) q …` |
| `Derivations/HorizonModes.lean:533` | `area_large` **p** | B | `Tendsto area atTop atTop` |
| `Derivations/HorizonModes.lean:546` | `deficit_iff` | B | `Tendsto (fun r => deficit z e r / area r) atTop (𝓝 a) ↔ Tendsto (fun r => (N r:ℝ) * Real.log 2 / area r) atTop (𝓝 a)` |
| `Derivations/HorizonModes.lean:566` | `all_coefficients` | B | `∃ (N : ℝ → ℕ) (e : ∀ r, Fin (N r) ↪ Mode), Tendsto (fun r => deficit z e r / area r) atTop (𝓝 a)` |

### Horizons

The tidal, mass and inverse-temperature readings at `Derivations/Horizons.lean:27-31` and `Derivations/Horizons.lean:170-182` support conditional identities. Occupation entropy bounds also rule out some area identifications.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Horizons.lean:32` | `recover` | B | `readMass r (tidal H r M) = M ∧ tidal H r M 2 3 2 3 = Limits.Spherical.angular H M r` |
| `Derivations/Horizons.lean:40` | `fibre` | B | `Vacuum H (radial a b c d) ↔ ∃! M, radial a b c d = tidal H r M` |
| `Derivations/Horizons.lean:57` | `contraction` | A | `curvatureRicci (tidal H r M) = curvatureRicci (tidal H r N) ∧ (tidal H r M = tidal H r N ↔ M = N)` |
| `Derivations/Horizons.lean:71` | `horizon_reading` | B | `let R := tidal H r (horizonMass H r) 4*π / R 2 3 2 3 = area r ∧ readMass (Real.sqrt (R 2 3 2 3))⁻¹ R = horizonMass H r` |
| `Derivations/Horizons.lean:84` | `calibration` | B | `FreeFall.Temperature H (-c * deriv (Limits.Spherical.f H 0) H⁻¹) ↔ c = 1/(4*π)` |
| `Derivations/Horizons.lean:95` | `differential` | B | `HasDerivAt (fun s => horizonMass (H s) (r s)) (signedTemperature (H t) (r t) * deriv (fun s => area (r s)/4) t - (r t)^3/6 * deriv (fun s => …` |
| `Derivations/Horizons.lean:117` | `smarr` | B | `horizonMass H r = 2*signedTemperature H r*s + FieldTheory.Projections.vacuumLambda H * r^3/3 ↔ 1-3*H^2*r^2 = 0 ∨ s = area r/4` |
| `Derivations/Horizons.lean:131` | `entropy_gap` | B | `let p := table ((z.2 h).family b) e let q := table ((z.2 k).family d) e (d.val-b.val)*(entropy p-entropy q) = b.val*KL p q + d.val*KL q p` |
| `Derivations/Horizons.lean:146` | `entropy_strict` | B | `entropy (table ((z.2 k).family d) e) < entropy (table ((z.2 h).family b) e)` |
| `Derivations/Horizons.lean:172` | `clock` | B | `FreeFall.Temperature r⁻¹ b.val⁻¹ ↔ b = beta r hr` |
| `Derivations/Horizons.lean:183` | `onFlow` | B | `∃ m : (0:ℝ) ∈ FrameBoost.Transport.strip, (beta r hr).val / conformal r⁻¹ ⟨0,m⟩ = turn.val` |
| `Derivations/Horizons.lean:191` | `entropy_le` | A | `entropy p ≤ Real.log (Fintype.card κ)` |
| `Derivations/Horizons.lean:207` | `unbounded` **p** | B | `¬ ∀ r, 0 < r → entropy (p r) = k*area r + c` |
| `Derivations/Horizons.lean:227` | `no_area` | B | `¬ ∀ r, 0 < r → entropy (table (φ r) e) = k*area r + c` |
| `Derivations/Horizons.lean:234` | `family_no_area` | B | `¬ ∀ r, 0 < r → entropy (table ((z.2 r⁻¹).family (b r)) e) = k*area r + c` |
| `Derivations/Horizons.lean:245` | `comparison` | B | `tangentMetric (y.2.1 r⁻¹).pair = tangentMetric (y.2.1 R⁻¹).pair ∧ (y.2.1 r⁻¹).coefficient ≠ (y.2.1 R⁻¹).coefficient ∧ FreeFall.Temperature r⁻¹ (beta r …` |

### InverseSource

The inverse assumes the closed Ricci form at `Derivations/InverseSource.lean:27-36` and a specified mixture of source terms.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/InverseSource.lean:37` | `cylinder` | B | `ClosedRicci (ExpandingCylinder.patch m) (ExpandingCylinder.radius m) (fun t => ExpandingCylinder.h m t * ExpandingCylinder.radius m t) (fun t => …` |
| `Derivations/InverseSource.lean:51` | `equations` **p** | B | `SourceEvolution.Closed (fun t => u t / a t) (fun t => (a t)⁻¹^2) (probability y.2 h i j H) (Λ^2) α β` |
| `Derivations/InverseSource.lean:66` | `covered` **p** | B | `∃ t, probability y.2 h i j H t = x` |
| `Derivations/InverseSource.lean:77` | `recoverScale` | B | `let m := rate i j H let q := probability y.2 h i j H α = 0 ∧ β = m^2/2 ∧ Λ^2 = m^2/4 ∧ ∀ t, u t / a t = m/2*(1-q t) ∧ (a t)⁻¹^2 = m^2/2*q t` |
| `Derivations/InverseSource.lean:92` | `unitScale` | B | `H^2 = 1/2 ∧ Λ^2 = 1/2 ∧ ∀ t, (a t)⁻¹^2 = probability y.2 h i j H t` |
| `Derivations/InverseSource.lean:103` | `fromRun` | B | `∃ i j : Mode, Adjacent i j ∧ ∃ (v : Single.Patch) (a u w : ℝ → ℝ), Single.regular v ∧ ClosedRicci v a u w ∧ ∀ (b : Temp) (p : Point), fits v calibration …` |

### Joint

The difference at `Derivations/Joint.lean:21-22` and alignment at `Derivations/Joint.lean:82-98` specify which currents are compared.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Joint.lean:23` | `off_event` | B | `difference z = (3:ℂ) • (((Higgs.size z:ℂ)-1) • (1 : Two))` |
| `Derivations/Joint.lean:36` | `mismatch` | B | `difference z = observe (K 1) 1 z ∧ (MaxCurrent.lifted Y z = signed z ↔ unitPoint z) ∧ ∀ k, difference z *ᵥ z = (3:ℂ) • response k z` |
| `Derivations/Joint.lean:61` | `total` | B | `Moments.energy (K 1) = -6 ∧ HasDerivAt (fun t : ℝ => difference (z + t • z) *ᵥ (z + t • z)) ((6:ℝ) • z) 0` |
| `Derivations/Joint.lean:99` | `alignment` | B | `Alignment y.2 H` |

### KineticFlow

Response and projection at `Derivations/KineticFlow.lean:32-37` and `Derivations/KineticFlow.lean:55-59` select a resonant signal. The abstract invariants at `Derivations/KineticFlow.lean:92-97` support the balance argument.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/KineticFlow.lean:28` | `base` **p** | B | `Consequences y.2` |
| `Derivations/KineticFlow.lean:40` | `orbit` | B | `response y.2 h φ i j k l t = Evolution.phase (-defect i j k l) t * φ (D (transition i j k l))` |
| `Derivations/KineticFlow.lean:48` | `motion` | B | `HasDerivAt (response y.2 h φ i j k l) ((defect i j k l : ℂ)*Complex.I * response y.2 h φ i j k l t) t` |
| `Derivations/KineticFlow.lean:57` | `selection` | B | `projected y.2 h φ i j k l = if defect i j k l = 0 then (φ (D (transition i j k l))).re else 0` |
| `Derivations/KineticFlow.lean:86` | `on_shell` | B | `projected y.2 h φ i j k l = if defect i j k l = 0 then pauli (population q) i j k l else 0` |
| `Derivations/KineticFlow.lean:98` | `invariants` | A | `Invariant u ↔ ∃ a b : ℝ, ∀ i, u i = a + b * gap i` |
| `Derivations/KineticFlow.lean:143` | `balanced` **p** | B | `pauli (population (oddsOf u)) i j k l = 0 ↔ u i + u j = u k + u l` |
| `Derivations/KineticFlow.lean:156` | `equilibrium` | B | `∃! φ : St, Fits (oddsOf u) φ ∧ ((∀ i j k l, Four i j k l → projected y.2 h φ i j k l = 0) ↔ ∃ a b : ℝ, ∀ i, u i = a + b * gap i)` |
| `Derivations/KineticFlow.lean:177` | `entropy_sign` | B | `let B := projected y.2 h φ i j k l let R := (u k + u l - (u i + u j))*B 0 ≤ R ∧ (0 < R ↔ B ≠ 0)` |

### LawReturn

The last three steps at `Derivations/LawReturn.lean:20-22` need the plane and metric tests at `Derivations/LawReturn.lean:36-38` to recover the pairing.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/LawReturn.lean:23` | `found` **p** | B | `Last S determinedLaw` |
| `Derivations/LawReturn.lean:36` | `law` | B | `z = determinedLaw ↔ Last S z ∧ (∀ h, ∀ C ∈ (z.1 h).scalars, readPlanes (z.1 h).pair C (z.1 h).planes) ∧ ∀ h, tangentMetric (z.1 h).pair 0 0 = -1` |

### MassReading

The dispersion frequency at `Derivations/MassReading.lean:30` and tidal datum at `Derivations/MassReading.lean:152` participate in distinct tests. The mass of the doubled equation, scalar gap and static mass have separate mathematical roles.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/MassReading.lean:22` | `rate` | B | `HasDerivAt (fun t => (u t).2) ((-Complex.I * (m:ℂ)) • x) 0` |
| `Derivations/MassReading.lean:32` | `freq_sq` **p** | A | `freq m n ^ 2 = (n+3/2)^2+m^2` |
| `Derivations/MassReading.lean:36` | `rigid` **p** | A | `m = 0` |
| `Derivations/MassReading.lean:65` | `back` **p** | A | `w (4*Real.pi) = w 0` |
| `Derivations/MassReading.lean:93` | `returns` | B | `(∃ T > 0, ∃ c : ℂ, ∀ u, Solves m u → u T = c • u 0) ↔ m = 0` |
| `Derivations/MassReading.lean:133` | `vacuum_gap` | B | `VacuumScalar.adjacent C ↔ p.1.val = 1 ∧ p.2.val * H^2 = scalarCurvature v x / 6` |
| `Derivations/MassReading.lean:156` | `split` | B | `tidal H r M = constantCurvature (H^2) + (M/r^3) • tide ∧ (∀ i j, curvatureRicci tide i j = 0) ∧ tide ≠ 0` |
| `Derivations/MassReading.lean:172` | `static` | B | `∃! M : ℝ, ∀ r ∈ I, curvature v.E v.Γ (p r) = constantCurvature (H^2) + (M/r^3) • tide ∧ M = r^3 * (curvature v.E v.Γ (p r) 2 3 2 3 - H^2) / 2 ∧ f r = 1 …` |
| `Derivations/MassReading.lean:204` | `rest_energy` | B | `Limits.Slow.energy m c P = m*c^2 ↔ P = 0` |
| `Derivations/MassReading.lean:218` | `mode_energy` | B | `m*c^2 < Limits.Slow.energy m c (omega k ^ 2)` |

### MassivePair

The equation and orbit at `Derivations/MassivePair.lean:19-29` and `Derivations/MassivePair.lean:110-112` prescribe the coupled family. The dispersion test selects its allowed frequency.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/MassivePair.lean:30` | `nonzero` **p** | A | `z ≠ 0` |
| `Derivations/MassivePair.lean:34` | `mate_unit` **p** | A | `unitPoint (mate z)` |
| `Derivations/MassivePair.lean:44` | `context` **p** | B | `Consequences y.2` |
| `Derivations/MassivePair.lean:51` | `exact_iff` | B | `Solves v x u a b ω t m ↔ a^2-b^2 = 1 ∧ 2*a*b = m ∧ a^2+b^2 = ω` |
| `Derivations/MassivePair.lean:98` | `read_mass` | B | `scalar x (ψ (mode v) a b ω t) = m ∧ density x (ψ (mode v) a b ω t) = ω ∧ ω = Real.sqrt (1+m^2)` |
| `Derivations/MassivePair.lean:113` | `dispersion` | B | `Orbit m ω ↔ ω = Real.sqrt (1+m^2)` |
| `Derivations/MassivePair.lean:125` | `fromRun` | B | `∃! C : Single.Cov, C ∈ (y.2.1 H).scalars ∧ BeatMass.Records y.2 H C ∧ ∀ k m, SignedMass.Match C k m ↔ Orbit m (Real.sqrt 3)` |

### MatterDuality

The duality defect and data at `Derivations/MatterDuality.lean:23-27` give equivalent information on algebraic curvatures under the hypotheses in `Derivations/MatterDuality.lean:51-55`. The source and retained-geometry statements use the Einstein comparison.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/MatterDuality.lean:28` | `sub` **p** | A | `Algebraic (R-K)` |
| `Derivations/MatterDuality.lean:46` | `symm` **p** | A | `curvatureRicci R a b = curvatureRicci R b a` |
| `Derivations/MatterDuality.lean:51` | `equivalent` | A | `defect R = defect K ↔ data R = data K` |
| `Derivations/MatterDuality.lean:72` | `source` | B | `defect R = defect (lift T) ↔ data R = NullData.read M` |
| `Derivations/MatterDuality.lean:84` | `einstein` | B | `response H R = T ↔ tr (curvatureRicci R) = 12*H^2 ∧ defect R = defect (lift T)` |
| `Derivations/MatterDuality.lean:94` | `inverse` | A | `(recover R)ᴴ = recover R ∧ Physics.Stress.Reads (recover R) (NullData.remove (curvatureRicci R)) ∧ NullData.read (recover R) = data R ∧ ∀ M : Eight, …` |
| `Derivations/MatterDuality.lean:120` | `same_source` | B | `defect R = defect K ↔ recover R = recover K` |
| `Derivations/MatterDuality.lean:132` | `retained` | B | `p ∈ (y.2.1 H).patches ↔ regular p ∧ Set.EqOn p.Γ (levi p.E) p.U ∧ ∀ x ∈ p.U, data (curvature p.E p.Γ x) = 0 ∧ scalarCurvature p x = 12*H^2` |

### MetricTime

The metric at `Derivations/MetricTime.lean:26-29` and centred entry at `Derivations/MetricTime.lean:98-100` delimit the history test. The energy and residual at `Derivations/MetricTime.lean:238-243` and `Derivations/MetricTime.lean:309-311` delimit the later balance test.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/MetricTime.lean:32` | `component` | A | `StaticCylinder.f p ^ 2 * g (E m) p e e = 1 + Real.exp (m * p 0)` |
| `Derivations/MetricTime.lean:49` | `metric_read` | B | `probability y.2 h i j H (p 0) * (StaticCylinder.f p ^ 2 * g (E (rate i j H)) p e e) = 1` |
| `Derivations/MetricTime.lean:55` | `metric_iff` | A | `g (E m) p = g (E n) p ↔ m = n ∨ p 0 = 0` |
| `Derivations/MetricTime.lean:74` | `response_zero` **p** | B | `Gravity.einsteinTensor (patch m) Λ p a b = if a = b then (if a = 0 then 3*(Λ^2-1/2-m^2/16) else 3*Λ^2-1/2-7*m^2/16) else 0` |
| `Derivations/MetricTime.lean:85` | `response_iff` | B | `Gravity.einsteinTensor (patch m) Λ p = Gravity.einsteinTensor (patch n) Λ p ↔ m = n ∨ m = -n` |
| `Derivations/MetricTime.lean:101` | `entry_eq` | A | `entry m t = 4*(1+Real.exp (m*t))` |
| `Derivations/MetricTime.lean:107` | `speed` | A | `HasDerivAt (entry m) (4*m*Real.exp (m*t)) t` |
| `Derivations/MetricTime.lean:113` | `signed_rate` | A | `deriv (entry m) t / (entry m t - 4) = m` |
| `Derivations/MetricTime.lean:120` | `advance` | A | `entry m (t+u) = 4 + (entry m t - 4) * Real.exp ((deriv (entry m) t / (entry m t - 4))*u)` |
| `Derivations/MetricTime.lean:126` | `closed` | A | `(entry m t - 4) * deriv (deriv (entry m)) t = (deriv (entry m) t)^2` |
| `Derivations/MetricTime.lean:133` | `history_iff` | B | `(∀ u, entry m (s+u) = entry n (t+u)) ↔ entry m s = entry n t ∧ deriv (entry m) s = deriv (entry n) t` |
| `Derivations/MetricTime.lean:149` | `time_arrow` | B | `(∀ p : Point, p 0 = 0 → g (E m) p = g (E (-m)) p ∧ Gravity.einsteinTensor (patch m) Λ p = Gravity.einsteinTensor (patch (-m)) Λ p) ∧ deriv (entry m) 0 = …` |
| `Derivations/MetricTime.lean:165` | `measured_jet` | B | `let q := probability y.2 h i j H let m := -deriv q t / (q t * (1 - q t)) m = rate i j H ∧ ∀ s, (q (t+s))⁻¹ - 1 = ((q t)⁻¹ - 1) * Real.exp (m*s)` |
| `Derivations/MetricTime.lean:182` | `fromRun` | B | `∃ i j, Adjacent i j ∧ Adjacent j i ∧ ∀ H, Projects (probability y.2 h i j H) (patch (2*H)) ∧ Projects (probability y.2 h j i H) (patch (-(2*H))) ∧ (∀ p …` |
| `Derivations/MetricTime.lean:212` | `shift` | B | `ExpandingCylinder.divergence v (fun x i k => (if i = k then f x else 0) + T x i k) p j = along v.E j f p + ExpandingCylinder.divergence v T p j` |
| `Derivations/MetricTime.lean:244` | `thermal` | B | `let v := patch (rate i j H) let M := MatterDuality.recover (curvature v.E v.Γ p) ThermalTrace.reading y.2 h t b M = energy H Λ (probability y.2 h i j H) p` |
| `Derivations/MetricTime.lean:255` | `spatially_constant` **p** | A | `DifferentiableAt ℝ (fun x : Point => f (x 0)) p` |
| `Derivations/MetricTime.lean:264` | `balance` | B | `let q := probability y.2 h i j H let v := patch (rate i j H) ExpandingCylinder.divergence v (freePart H Λ q) p k = -along v.E k (fun x => τ H Λ (q (x …` |
| `Derivations/MetricTime.lean:287` | `defect` | B | `let q := probability y.2 h i j H let m := rate i j H let v := patch m ExpandingCylinder.divergence v (freePart H Λ q) p k - along v.E k (energy H Λ q) p …` |
| `Derivations/MetricTime.lean:312` | `residual_eq` | B | `let q := probability y.2 h i j H residual (rate i j H) Λ p = 3*(Λ^2-H^2*(1-q (p 0)^2)) ∧ residual (rate i j H) Λ p = energy H Λ q p + τ H Λ (q (p 0))/4` |
| `Derivations/MetricTime.lean:329` | `comparison_iff` | B | `FrameMeeting.testAt y.2 i j H Λ p ↔ residual (rate i j H) Λ p = 0` |
| `Derivations/MetricTime.lean:338` | `residual_gradient` | B | `let q := probability y.2 h i j H let m := rate i j H let v := patch m ExpandingCylinder.divergence v (freePart H Λ q) p k - along v.E k (energy H Λ q) p …` |
| `Derivations/MetricTime.lean:357` | `balance_iff` | B | `let q := probability y.2 h i j H let v := patch (rate i j H) (ExpandingCylinder.divergence v (freePart H Λ q) p 0 = along v.E 0 (energy H Λ q) p) ↔ H = 0` |

### ModeReading

The electric block and code at `Derivations/ModeReading.lean:30-32` allow an injectivity proof. The event and time comparisons attach specific readings to that code.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ModeReading.lean:25` | `event` | B | `(∃ K, Mode w K ∧ K ≠ 0) ↔ (EightEvent.tangent (w 0) (w 1) (w 2) (w 3)).det = 0` |
| `Derivations/ModeReading.lean:35` | `balance` **p** | B | `electric R 1 1 + electric R 2 2 + electric R 3 3 = electric R 0 0` |
| `Derivations/ModeReading.lean:41` | `reads` | B | `Stress.Reads (K (code R)) (electric R)` |
| `Derivations/ModeReading.lean:44` | `shear` | B | `code R i j = (R 0 i.succ 0 j.succ : ℂ) / 4` |
| `Derivations/ModeReading.lean:54` | `gain` | A | `RelativeFlow.signal (code R) u = RelativeFlow.upper u • code R` |
| `Derivations/ModeReading.lean:71` | `faithful` | A | `code R = code S ↔ R = S` |
| `Derivations/ModeReading.lean:100` | `weight` | B | `let wave := fun x y => polar WaveSymbol.cov (amplitudes x y) let a := (c^2-s^2)*p+2*c*s*q let b := (c^2-s^2)*q-2*c*s*p (turn c s)ᴴ * code (wave p q) * …` |

### Moments

At the pole the first-argument moments at `Derivations/Moments.lean:58-61` and `Derivations/Moments.lean:85-88` record more than the current. The inverse and distinctness tests concern precisely this measurement map.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Moments.lean:37` | `event` | B | `∃ x : FrameBoost.S, value = waves 0 x ∧ ∀ i a j, frame i a j = Affine.atPoint x (ConcreteWeyl.deriv i (Affine.eight j)) a` |
| `Derivations/Moments.lean:63` | `lost_energy` | B | `energy (K D) = -2*D.trace` |
| `Derivations/Moments.lean:67` | `lost_momentum` | B | `momentum (K D) i = 2*(D (i+1) (i+2) - D (i+2) (i+1))` |
| `Derivations/Moments.lean:75` | `lost_stress` | B | `stress (K D) i j = 2*(D i j + D j i - if i = j then D.trace else 0)` |
| `Derivations/Moments.lean:89` | `jets` | B | `∃ x : FrameBoost.S, value = waves 0 x ∧ (∀ i a j, frame i a j = Affine.atPoint x (ConcreteWeyl.deriv i (Affine.eight j)) a) ∧ ∀ a j, HasDerivAt (fun t …` |
| `Derivations/Moments.lean:104` | `lost_temporal` | B | `temporal (K D) = low D` |
| `Derivations/Moments.lean:114` | `balance` | B | `(temporal M).trace = energy M ∧ (stress M).trace = energy M ∧ (∀ i j, stress M i j = stress M j i) ∧ ∀ i, I * (clifford i * temporal M).trace = -I * …` |
| `Derivations/Moments.lean:135` | `kill` **p** | A | `D = 0` |
| `Derivations/Moments.lean:163` | `complete` | A | `silent (M - N) ∧ momentum M = momentum N ∧ stress M = stress N ↔ M = N` |
| `Derivations/Moments.lean:185` | `distinct` | A | `∃ A B : Eight, Aᴴ = A ∧ A*A = A ∧ A.trace = 2 ∧ Bᴴ = B ∧ B*B = B ∧ B.trace = 2 ∧ silent (A - B) ∧ energy A = -5 ∧ energy B = -3` |

### NullData

The sample and ray at `Derivations/NullData.lean:18-24` and `Derivations/NullData.lean:78-80` associate a polynomial with null measurements.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/NullData.lean:25` | `geometry` | B | `let V := turn n Null (graph 1) ∧ Null (graph V) ∧ V ≠ 1 ∧ (∃ v : Gauge.Pair, v ≠ 0 ∧ visible 1 v = visible V v) ∧ Module.finrank ℂ (LinearMap.ker …` |
| `Derivations/NullData.lean:66` | `polynomial` | A | `sample (K D) n = Moments.energy (K D) + 2 * (∑ i, (n i:ℂ)*p D i) + ∑ i, ∑ j, (n i:ℂ)*n j*s D i j` |
| `Derivations/NullData.lean:81` | `light` | B | `sample M n = (flux T n:ℂ)` |

### NullEinstein

The linear null tests isolate the invisible direction. The correction at `Derivations/NullEinstein.lean:49` and the scalar trace give the specified equation.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/NullEinstein.lean:19` | `separate` | A | `(∀ a, flux T (direction a) = flux U (direction a)) ↔ T = U` |
| `Derivations/NullEinstein.lean:43` | `blind` | A | `flux (fun i j => T i j - k * lorentzMetric i j) n = flux T n` |
| `Derivations/NullEinstein.lean:51` | `residual` | B | `(∀ a, flux T (direction a) = flux U (direction a)) ↔ ∀ i j, T i j - U i j = (tr T - tr U)/4 * lorentzMetric i j` |
| `Derivations/NullEinstein.lean:79` | `einstein` | B | `response H R = T ↔ tr (curvatureRicci R) = 12*H^2 ∧ ∀ a, (flux (curvatureRicci R) (direction a):ℂ) = read M a` |

### NullInverse

The nine selected directions, readout and decoder at `Derivations/NullInverse.lean:14-48` define a finite inverse problem.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/NullInverse.lean:18` | `unit` | A | `direction a ⬝ᵥ direction a = 1` |
| `Derivations/NullInverse.lean:49` | `inverse` | A | `decode (read (K D)) = D` |
| `Derivations/NullInverse.lean:59` | `bijective` | A | `Function.Bijective (read.comp invisibleMap)` |
| `Derivations/NullInverse.lean:65` | `restore` | A | `M = N + K (decode (read M - read N))` |
| `Derivations/NullInverse.lean:71` | `complete` | A | `silent (M-N) ∧ read M = read N ↔ M = N` |
| `Derivations/NullInverse.lean:84` | `characterization` | A | `(∀ a, Module.finrank ℂ (LinearMap.ker (1-turn (direction a)).mulVecLin) = 1) ∧ (∀ M N, silent (M-N) ∧ read M = read N ↔ M = N) ∧ (∀ n : ℕ, n < 9 → ∀ L : …` |

### ObserverData

The contraction and odd and even parts at `Derivations/ObserverData.lean:18-33` admit algebraic identities. The slope, bend and samples at `Derivations/ObserverData.lean:72-74` and `Derivations/ObserverData.lean:87-89` give observer readings.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ObserverData.lean:23` | `observer_change` | B | `metric E = metric (reframe E n hn s) ∧ contract T ((E p).symm (axis (reframe E n hn s) 0 p)) = read T n s` |
| `Derivations/ObserverData.lean:35` | `shape` | A | `read T n s = T 0 0 + sinh s*cosh s*oddPart T n + sinh s^2*evenPart T n` |
| `Derivations/ObserverData.lean:41` | `rest` | A | `read T n 0 = T 0 0` |
| `Derivations/ObserverData.lean:43` | `first` | A | `HasDerivAt (read T n) ((cosh s^2+sinh s^2)*oddPart T n + 2*sinh s*cosh s*evenPart T n) s` |
| `Derivations/ObserverData.lean:52` | `second` | A | `HasDerivAt (deriv (read T n)) (4*sinh s*cosh s*oddPart T n + 2*(cosh s^2+sinh s^2)*evenPart T n) s` |
| `Derivations/ObserverData.lean:62` | `equation` | A | `HasDerivAt (deriv (deriv (read T n))) (4 * deriv (read T n) s) s` |
| `Derivations/ObserverData.lean:75` | `derivatives` | A | `slope T n = oddPart T n ∧ bend T n = 2*evenPart T n` |
| `Derivations/ObserverData.lean:81` | `light` | B | `slope T n + bend T n/2 = flux T n` |
| `Derivations/ObserverData.lean:90` | `measured` | B | `samples (curvatureRicci R) = data R` |
| `Derivations/ObserverData.lean:98` | `hessian` | A | `traceHessian T = 2*(tr T + 4*T 0 0)` |
| `Derivations/ObserverData.lean:103` | `energy` | B | `traceHessian (curvatureRicci R) = 8 * (Moments.energy (recover R)).re` |

### ObserverInverse

The finite changes and inverse at `Derivations/ObserverInverse.lean:27-36` recover relative data. The matching predicate at `Derivations/ObserverInverse.lean:105-107` and retention test add the geometric interpretation.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ObserverInverse.lean:37` | `odd_eq` | A | `odd s (changes T s) n = oddPart T n` |
| `Derivations/ObserverInverse.lean:46` | `inverse` | A | `invert s (changes T s) = samples T` |
| `Derivations/ObserverInverse.lean:54` | `recover_nine` | A | `EightCurrent.K (NullData.decode (invert s (changes (curvatureRicci R) s))) = recover R` |
| `Derivations/ObserverInverse.lean:59` | `shift` | A | `read (fun i j => T i j + k*lorentzMetric i j) n s = read T n s - k` |
| `Derivations/ObserverInverse.lean:68` | `fibre` | A | `changes T s = changes U s ↔ ∀ i j, T i j - U i j = (tr T - tr U)/4 * lorentzMetric i j` |
| `Derivations/ObserverInverse.lean:91` | `anchor` | A | `T 0 0 = U 0 0 ∧ changes T s = changes U s ↔ T = U` |
| `Derivations/ObserverInverse.lean:108` | `all_iff` | B | `allMatch k s T ↔ T = fun i j => 3*k^2 * lorentzMetric i j` |
| `Derivations/ObserverInverse.lean:133` | `retained` | B | `p ∈ (y.2.1 H).patches ↔ Single.regular p ∧ Set.EqOn p.Γ (levi p.E) p.U ∧ ∀ x ∈ p.U, allMatch H s (curvatureRicci (curvature p.E p.Γ x))` |

### ObserverMetric

The frame metric and boost at `Derivations/ObserverMetric.lean:19-24` and `Derivations/ObserverMetric.lean:42-47` admit a fibre calculation. The time axis and generator at `Derivations/ObserverMetric.lean:106-120` connect these data to the seed.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ObserverMetric.lean:26` | `fibre` | A | `metric E p = metric F p ↔ IsLorentz ((F p).trans (E p).symm)` |
| `Derivations/ObserverMetric.lean:39` | `split` | A | `η x y = -x 0*y 0 + spatial x ⬝ᵥ spatial y` |
| `Derivations/ObserverMetric.lean:48` | `preserves` | A | `η (boost n s x) (boost n s y) = η x y` |
| `Derivations/ObserverMetric.lean:57` | `undo` | A | `boost n (-s) (boost n s x) = x` |
| `Derivations/ObserverMetric.lean:98` | `same_metric` | A | `metric E = metric (reframe E n hn s)` |
| `Derivations/ObserverMetric.lean:108` | `time_axis` | B | `axis (reframe E n hn s) 0 p = E p (observer n s)` |
| `Derivations/ObserverMetric.lean:121` | `generator_eq` | B | `generator Single.ground n x = Fin.cases (n ⬝ᵥ spatial x) (x 0 • n)` |
| `Derivations/ObserverMetric.lean:130` | `generated` | B | `HasDerivAt (fun t => boost n t x i) (generator Single.ground n (boost n s x) i) s` |
| `Derivations/ObserverMetric.lean:151` | `axes` | B | `metric E p (axis E i p) (axis E j p) = Single.tangentMetric (y.2.1 H).pair i j` |
| `Derivations/ObserverMetric.lean:162` | `fromRun` | B | `metric E = metric (reframe E n hn s) ∧ ∀ x i, HasDerivAt (fun t => boost n t x i) (generator (y.2.1 H).pair n (boost n s x) i) s` |

### ObserverResponse

Tensor inversion is separate from the field and curvature comparison via the offset at `Derivations/ObserverResponse.lean:61-62` and moving reading at `Derivations/ObserverResponse.lean:108-117`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ObserverResponse.lean:26` | `field_inverse` | A | `invert s (changes T s) = NullData.read M ∧ K (NullData.decode (invert s (changes T s))) = M` |
| `Derivations/ObserverResponse.lean:42` | `agreement` | B | `changes (curvatureRicci R) s = changes T s ↔ recover R = M` |
| `Derivations/ObserverResponse.lean:63` | `completion` | B | `let E := ThermalTrace.reading y.2 h t b M response k R = (fun i j => T i j + (offset k R - E)*lorentzMetric i j) ∧ tr (response k R) = 4*(offset k R-E) …` |
| `Derivations/ObserverResponse.lean:92` | `fromRun` | B | `∃! T : Tensor, Physics.Stress.Reads M T ∧ K (NullData.decode (invert s (changes T s))) = M ∧ ∀ R, Algebraic R → (response k R = HiddenResponse.predicted …` |
| `Derivations/ObserverResponse.lean:113` | `moving` | B | `let q := probability y.2 h i j H (p 0) ObserverData.read (raw (rate i j H) p) n s + 3*k^2 = 3*(k^2-H^2*(1-q^2)) + 2*W H k q*sinh s^2` |
| `Derivations/ObserverResponse.lean:145` | `calibrated_gap` | B | `-3*calibration^2 < ObserverData.read (raw (rate i j calibration) p) n s` |
| `Derivations/ObserverResponse.lean:157` | `static_gap` | B | `ObserverData.read (raw (rate i j 0) p) n s = sinh s^2` |
| `Derivations/ObserverResponse.lean:187` | `together` | B | `Facts y.2` |

### OccupationRecords

Recorded bits and evaluation at `Derivations/OccupationRecords.lean:130-132` and `Derivations/OccupationRecords.lean:166-178` constrain a state and positive readout by algebraic and continuity arguments.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/OccupationRecords.lean:34` | `corner_eq` | A | `corner φ P X = φ (P * X * P)` |
| `Derivations/OccupationRecords.lean:41` | `write_aux` **p** | A | `click i b + star (writeBit i b) * writeBit i b = 1 ∧ click i b * writeBit i b = writeBit i b` |
| `Derivations/OccupationRecords.lean:58` | `apply_bit` **p** | A | `setBit φ i b X = φ (click i b * X * click i b) + φ (star (writeBit i b) * X * writeBit i b)` |
| `Derivations/OccupationRecords.lean:63` | `setBit_other` **p** | A | `setBit φ i b X = φ X` |
| `Derivations/OccupationRecords.lean:69` | `setBit_here` **p** | A | `setBit φ i b (click i b) = φ 1` |
| `Derivations/OccupationRecords.lean:78` | `finite_prepare` **p** | A | `∃ φ : St, φ 1 = 1 ∧ ∀ i ∈ s, φ (click i (p i)) = 1` |
| `Derivations/OccupationRecords.lean:99` | `prepare` **p** | A | `∃ φ : St, φ 1 = 1 ∧ ∀ i, φ (click i (p i)) = 1` |
| `Derivations/OccupationRecords.lean:133` | `has_record` **p** | A | `∃ φ : St, Records φ p` |
| `Derivations/OccupationRecords.lean:146` | `underlying` **p** | A | `φ (algebraMode i * star (algebraMode i)) = if (if p i then !(plus i) else plus i) then 1 else 0` |
| `Derivations/OccupationRecords.lean:161` | `record_unique` **p** | A | `φ = ψ` |
| `Derivations/OccupationRecords.lean:183` | `readout_unique` | A | `∃! E : A →ₚ[ℂ] Out, E 1 = 1 ∧ ∀ i p, E (number i) p = if p i then 1 else 0` |
| `Derivations/OccupationRecords.lean:198` | `productContinuous` **p** | A | `Continuous (fun p => w p (word algebraMode l))` |
| `Derivations/OccupationRecords.lean:231` | `allContinuous` **p** | A | `Continuous (fun p => w p X)` |
| `Derivations/OccupationRecords.lean:253` | `annihilated` | A | `φ (P * X) = 0 ∧ φ (X * P) = 0` |
| `Derivations/OccupationRecords.lean:263` | `determinate` **p** | A | `w p (number i * X) = (if p i then w p X else 0) ∧ w p (X * number i) = (if p i then w p X else 0)` |
| `Derivations/OccupationRecords.lean:277` | `eventRead` **p** | A | `w p (event e n js) = 1 ↔ ∀ i ∈ js, n i = p (e i)` |
| `Derivations/OccupationRecords.lean:287` | `eventReadZero` **p** | A | `w p (event e n js) = 0 ∨ w p (event e n js) = 1` |
| `Derivations/OccupationRecords.lean:297` | `eventExact` **p** | A | `w p (block e n) = if n = p ∘ e then 1 else 0` |
| `Derivations/OccupationRecords.lean:310` | `definite` | A | `∃! φ : St, Records φ p` |
| `Derivations/OccupationRecords.lean:315` | `readout_properties` | A | `(∀ X, Continuous (E X)) ∧ (∀ {ι : Type} [Fintype ι] [DecidableEq ι] (e : ι ↪ Mode) (n : ι → Bool) (p : Answers), E (block e n) p = if n = p ∘ e then 1 …` |

### OccupationSymmetry

The reflection and rule tests at `Derivations/OccupationSymmetry.lean:235-261` constrain invariant states. Applying them to the selected thermal tables and vacuum gives the specialised readings.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/OccupationSymmetry.lean:34` | `copied` | A | `ψ (number i * X) = ψ (X * number i)` |
| `Derivations/OccupationSymmetry.lean:48` | `record_iff` | A | `CanRecord φ ↔ Centers φ` |
| `Derivations/OccupationSymmetry.lean:69` | `measured` **p** | A | `(φ P).im = 0` |
| `Derivations/OccupationSymmetry.lean:79` | `equalMass` **p** | A | `φ (word a ls) = χ (word a ls)` |
| `Derivations/OccupationSymmetry.lean:110` | `exchangeE` **p** | A | `FermionExchange (modes e)` |
| `Derivations/OccupationSymmetry.lean:118` | `kill_eq` **p** | A | `kill e n j = if n j then star (lower (e j)) else lower (e j)` |
| `Derivations/OccupationSymmetry.lean:123` | `killed` **p** | A | `corner φ (block e n) (star (kill e n j) * kill e n j) = 0` |
| `Derivations/OccupationSymmetry.lean:135` | `sameCorners` | A | `corner φ (block e n) (word (modes e) ls) = corner χ (block e n) (word (modes e) ls)` |
| `Derivations/OccupationSymmetry.lean:155` | `centralEvent` **p** | A | `∀ X, φ (event e n l * X) = φ (X * event e n l)` |
| `Derivations/OccupationSymmetry.lean:168` | `sumCorners` **p** | A | `∑ n : ι → Bool, corner φ (block e n) X = φ X` |
| `Derivations/OccupationSymmetry.lean:179` | `finiteUnique` | A | `φ (word (modes e) l) = χ (word (modes e) l)` |
| `Derivations/OccupationSymmetry.lean:189` | `completeUnique` | A | `φ = χ` |
| `Derivations/OccupationSymmetry.lean:223` | `thermal` | B | `CanRecord φ ∧ GivenTables b φ ↔ φ = state b` |
| `Derivations/OccupationSymmetry.lean:250` | `reflect_star` **p** | A | `star (reflection i) = reflection i` |
| `Derivations/OccupationSymmetry.lean:259` | `flip_apply` | A | `flip i X = reflection i * X * reflection i` |
| `Derivations/OccupationSymmetry.lean:263` | `flipNumber` **p** | A | `flip i (number j) = number j` |
| `Derivations/OccupationSymmetry.lean:272` | `flipTime` **p** | A | `fieldEvolution t (flip i X) = flip i (fieldEvolution t X)` |
| `Derivations/OccupationSymmetry.lean:278` | `flipVacuum` **p** | B | `completedWeylState (flip i X) = completedWeylState X` |
| `Derivations/OccupationSymmetry.lean:302` | `keeps` | A | `Keeps (flip i)` |
| `Derivations/OccupationSymmetry.lean:304` | `centralOfFixed` **p** | A | `Centers φ` |
| `Derivations/OccupationSymmetry.lean:312` | `rule_centers` **p** | A | `Centers φ` |
| `Derivations/OccupationSymmetry.lean:318` | `all_rules` | A | `φ = ψ` |
| `Derivations/OccupationSymmetry.lean:328` | `thermal_rules` | B | `∀ φ, R φ ↔ φ = state b` |
| `Derivations/OccupationSymmetry.lean:339` | `dichotomy` | A | `φ = state b ∨ ∃ i, R (act (flip i) φ) ∧ act (flip i) φ ≠ φ` |
| `Derivations/OccupationSymmetry.lean:360` | `commuteFlips` **p** | A | `flip i (flip j X) = flip j (flip i X)` |
| `Derivations/OccupationSymmetry.lean:366` | `twiceFlip` **p** | A | `flip i (flip i X) = X` |
| `Derivations/OccupationSymmetry.lean:369` | `localSigns` **p** | A | `∃ φ, R φ ∧ ∀ j ∈ s, ∀ X, φ (flip j X) = φ X` |
| `Derivations/OccupationSymmetry.lean:389` | `some_symmetric` **p** | A | `∃ φ, R φ ∧ Centers φ` |
| `Derivations/OccupationSymmetry.lean:413` | `all_records` **p** | A | `table (act g φ) e = table φ e` |
| `Derivations/OccupationSymmetry.lean:431` | `invariant_iff` | A | `Invariant φ ↔ Centers φ` |
| `Derivations/OccupationSymmetry.lean:441` | `invariantThermal` **p** | B | `GivenTables b φ ∧ Invariant φ ↔ φ = state b` |
| `Derivations/OccupationSymmetry.lean:446` | `invariantKMS` | B | `GivenTables b φ ∧ Invariant φ ↔ KMS fieldEvolution b φ` |
| `Derivations/OccupationSymmetry.lean:452` | `uniqueInvariant` | A | `∃! φ, R φ ∧ Invariant φ` |

### OneVacuum

The additional responses at `Derivations/OneVacuum.lean:22-30` change the three-dimensional test. Compare the full class at `Derivations/OneVacuum.lean:266-269` with the smaller one at `Derivations/OneVacuum.lean:319-323`. The final step uses the modified table at `Derivations/OneVacuum.lean:345-348`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/OneVacuum.lean:32` | `Physics.Uniform.tors_two` **p** | A | `tors 0 1 a b d = -∑ c, eps a b c * d.two 0 1 (.inl c)` |
| `Derivations/OneVacuum.lean:46` | `Physics.Uniform.natural_area` **p** | A | `Natural (area a b)` |
| `Derivations/OneVacuum.lean:60` | `Physics.Uniform.natural_twist` **p** | A | `Natural (twist a)` |
| `Derivations/OneVacuum.lean:75` | `Physics.Uniform.lowered` **p** | A | `∑ b, M b c * (sg b * ∑ i, M b i * u i) = sg c * u c` |
| `Derivations/OneVacuum.lean:83` | `Physics.Uniform.proper_area` **p** | A | `(∑ b : Fin 2 → Fin 3, (∏ i, M (b i) (a i)) * area (b 0) (b 1) (move M d)) = area (a 0) (a 1) d` |
| `Derivations/OneVacuum.lean:101` | `Physics.Uniform.admissible_area` | A | `Admissible H (B + area) V` |
| `Derivations/OneVacuum.lean:113` | `Physics.Uniform.admissible_twist` | A | `Admissible H B (V + c • twist)` |
| `Derivations/OneVacuum.lean:133` | `Physics.Uniform.turned_regular` **p** | A | `regular turned` |
| `Derivations/OneVacuum.lean:140` | `Physics.Uniform.turned_bracket` **p** | A | `bracket turned.E x i j a = 0` |
| `Derivations/OneVacuum.lean:145` | `Physics.Uniform.turned_torsion` **p** | A | `torsion turned x = fun a i j => -(sg a * eps i j a)` |
| `Derivations/OneVacuum.lean:153` | `Physics.Uniform.sg_sig` **p** | A | `sg a = sig a` |
| `Derivations/OneVacuum.lean:156` | `Physics.Uniform.turned_curvature` **p** | A | `curvature turned x = const (1/4)` |
| `Derivations/OneVacuum.lean:173` | `Physics.Uniform.rows_det` **p** | A | `(rows a (datum T R e)).det = eps a (e 0) (e 1)` |
| `Derivations/OneVacuum.lean:194` | `Physics.Uniform.none_low` | A | `False` |
| `Derivations/OneVacuum.lean:205` | `Physics.Uniform.on_curved` **p** | A | `(uniform n H).vacuum (tors i j,V) ⟨curved n k,curved_regular n k⟩ ↔ f = 0` |
| `Derivations/OneVacuum.lean:224` | `Physics.Uniform.three_disagree` | A | `∃ r s v w, (uniform 2 H).admissible r ∧ (uniform 2 H).admissible s ∧ ((uniform 2 H).vacuum r v ∧ ¬(uniform 2 H).vacuum s v) ∧ (uniform 2 H).vacuum s w ∧ …` |
| `Derivations/OneVacuum.lean:266` | `Physics.Uniform.uniform_counted` | A | `(∃! V, realized (uniform n H) V ∧ Q V) ↔ n + 1 = 4` |
| `Derivations/OneVacuum.lean:307` | `Physics.Uniform.uniform_uniqueVacuum` | A | `(∃! V, realized (uniform n H) V) ↔ n + 1 = 4` |
| `Derivations/OneVacuum.lean:313` | `Physics.Uniform.uniform_stable` | A | `Entailment.stable (uniform n H) ↔ n + 1 = 4` |
| `Derivations/OneVacuum.lean:319` | `Physics.Uniform.explicit_three` | A | `∃! V, realized (compare 2 (Explicit H)) V` |
| `Derivations/OneVacuum.lean:350` | `Physics.Corollaries.countStep_iff` **p** | A | `countStep s h i x ↔ Entailment.step s h i x` |
| `Derivations/OneVacuum.lean:362` | `Physics.Corollaries.stable_complete` | B | `(∀ h i, countStep (source S) h i (y.1 h)) ∧ Assembles y.1 y.2 ↔ S.MU ∧ y = (values,determinedLaw)` |

### Operators

The spread at `Derivations/Operators.lean:29-34` is algebraic. The evolution and trace identities apply the selected Hamiltonian and field flow.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Operators.lean:36` | `robertson` | A | `‖φ (X * Y - Y * X)‖ ≤ 2 * spread φ X * spread φ Y` |
| `Derivations/Operators.lean:56` | `consequences` **p** | B | `Consequences y.2` |
| `Derivations/Operators.lean:63` | `ehrenfest` | B | `HasDerivAt (fun u => φ ((y.2.2 h).flow u X)) (Complex.I * φ (localH s * (y.2.2 h).flow t X - (y.2.2 h).flow t X * localH s)) t` |
| `Derivations/Operators.lean:78` | `ehrenfestMoving` | B | `let α := (y.2.2 h).flow HasDerivAt (fun u => φ (α u (X u))) (φ (α t V) + Complex.I * φ (localH s * α t (X t) - α t (X t) * localH s)) t` |
| `Derivations/Operators.lean:110` | `vonNeumann` | B | `HasDerivAt (fun u : ℝ => (y.2.2 h).flow (-u) ρ) ((-Complex.I) • (localH s * (y.2.2 h).flow (-t) ρ - (y.2.2 h).flow (-t) ρ * localH s)) t` |
| `Derivations/Operators.lean:120` | `traceDual` | B | `τ ((y.2.2 h).flow (-t) ρ * X) = τ (ρ * (y.2.2 h).flow t X)` |

### Opposite

The question and reversal operations at `Derivations/Opposite.lean:18-39` permit an exact translation of neutrality into weight symmetry given `S.MU`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Opposite.lean:38` | `balanced_iff` | A | `Neutral S w ↔ Score.Balanced w` |
| `Derivations/Opposite.lean:68` | `matches_iff` | A | `Score.Matches p w loss c ↔ Neutral S w ∧ loss 1 + loss (-1) = 2 ∧ (∃ B : (Fin (d+3) → ℝ) → (Fin (d+3) → ℝ) → ℝ, (∀ x y, B x y = B y x) ∧ (∀ x y z, B …` |

### PairReturn

Boost and plane tests at `Derivations/PairReturn.lean:51-55` and `Derivations/PairReturn.lean:108-125` recover a pairing up to normalisation. Later trace and thermal readings test different data.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/PairReturn.lean:22` | `sg0` **p** | A | `sg 0 = -1` |
| `Derivations/PairReturn.lean:23` | `sg1` **p** | A | `sg i.succ = 1` |
| `Derivations/PairReturn.lean:24` | `scaled` **p** | A | `polarized (c • 1,ground.2) x y = c * q x y` |
| `Derivations/PairReturn.lean:29` | `unread` **p** | A | `A = c • 1` |
| `Derivations/PairReturn.lean:51` | `planes_iff` | B | `readPlanes p C R ↔ ∃ c : ℝ, p.1 = c • 1 ∧ R = c^2 • standard` |
| `Derivations/PairReturn.lean:108` | `boosts` | B | `(∃ C R, ScalarTest p C ∧ readPlanes p C R) ↔ ∃ c : ℝ, p = (c • 1,ground.2)` |
| `Derivations/PairReturn.lean:121` | `pairing` | B | `((∃ C R, ScalarTest p C ∧ readPlanes p C R) ∧ tangentMetric p 0 0 = -1) ↔ p = ground` |
| `Derivations/PairReturn.lean:133` | `signs` | B | `(∃ C, ScalarTest p C ∧ readPlanes p C standard) ↔ (p.1 = 1 ∨ p.1 = -1) ∧ p.2 = ground.2` |
| `Derivations/PairReturn.lean:150` | `trace_weights` **p** | B | `Score.Balanced w ↔ ∃ φ, TraceLaw φ ∧ w = table φ e` |
| `Derivations/PairReturn.lean:163` | `hot_weights` | B | `Score.Balanced w ↔ ∀ f, Tendsto (fun b => table ((determinedLaw.2 h).family b) e f) atBot (𝓝 (w f))` |

### Pairing

The mask at `Derivations/Pairing.lean:21` and reversal test at `Derivations/Pairing.lean:27-29` give finite uniqueness among single translations. The channel and allowed matrix at `Derivations/Pairing.lean:43-46` and `Derivations/Pairing.lean:70-72` use assigned charges and a family index already of size three.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Pairing.lean:23` | `preserves` | A | `∀ x : EvenFive, even (flip mask x.val)` |
| `Derivations/Pairing.lean:32` | `unique_mask` | A | `∀ m, reverses m ↔ m = mask` |
| `Derivations/Pairing.lean:36` | `pairing` | B | `∀ x : EvenFive, partner (partner x) = x ∧ partner x ≠ x ∧ total charge x + total charge (partner x) = 0 ∧ total hypercharge x + total hypercharge …` |
| `Derivations/Pairing.lean:51` | `channels` | B | `([(-4,1),(1,2),(-3,6),(-3,0)] : List (ℤ × ℤ)).map (fun c => (Finset.univ.filter (fun x => channel x = c)).card) = [6,6,2,2]` |
| `Derivations/Pairing.lean:58` | `insertion` | B | `total hypercharge x + total hypercharge (partner x) + y = 0 ↔ y = if x.val i then -hypercharge i else hypercharge i` |
| `Derivations/Pairing.lean:74` | `family_freedom` | B | `allowed Y x y ↔ Y = 0 ∨ y = if x.val 4 then -3 else 3` |

### PatchConnection

The two plane operations and trace part at `Derivations/PatchConnection.lean:28-37` give a pointwise algebraic equivalence. Its promotion to a patch and its membership in the table require more.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/PatchConnection.lean:39` | `pairs` **p** | A | `K = L` |
| `Derivations/PatchConnection.lean:58` | `skew` **p** | A | `epsilon a b c d = -epsilon b a c d` |
| `Derivations/PatchConnection.lean:62` | `rows` **p** | A | `internal K 0 1 i j = K 2 3 i j ∧ internal K 0 2 i j = -K 1 3 i j ∧ internal K 0 3 i j = K 1 2 i j ∧ internal K 1 2 i j = -K 0 3 i j ∧ internal K 1 3 i j …` |
| `Derivations/PatchConnection.lean:70` | `columns` **p** | A | `dual K a b 0 1 = K a b 2 3 ∧ dual K a b 0 2 = -K a b 1 3 ∧ dual K a b 0 3 = K a b 1 2 ∧ dual K a b 1 2 = -K a b 0 3 ∧ dual K a b 1 3 = K a b 0 2 ∧ dual …` |
| `Derivations/PatchConnection.lean:79` | `dual_iff` | A | `internal K = dual K ↔ tracePart K` |
| `Derivations/PatchConnection.lean:135` | `ofPatch` **p** | B | `Algebraic (curvature v.E v.Γ x)` |
| `Derivations/PatchConnection.lean:149` | `fromRun` | B | `internal (curvature v.E v.Γ x) = dual (curvature v.E v.Γ x)` |
| `Derivations/PatchConnection.lean:161` | `retained_iff` | B | `v ∈ (y.2.1 H).patches ↔ regular v ∧ Set.EqOn v.Γ (levi v.E) v.U ∧ ∀ x ∈ v.U, internal (curvature v.E v.Γ x) = dual (curvature v.E v.Γ x) ∧ …` |
| `Derivations/PatchConnection.lean:184` | `no_source` | B | `∑ e, sign e * N e a b e j = 0` |

### PlaneConnection

The projector calculation is algebraic. The event plane at `Derivations/PlaneConnection.lean:71-75` and intrinsic curl at `Derivations/PlaneConnection.lean:173-176` give the selected spin and gauge comparison.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/PlaneConnection.lean:29` | `transport` | A | `let P := c⁻¹ • (Eᴴ * E) let X := c⁻¹ • (Dᴴ * E + Eᴴ * D) P * P = P ∧ Pᴴ = P ∧ P * X + X * P = X ∧ Dᴴ + (P * X - X * P) * Eᴴ = Eᴴ * (c⁻¹ • (E * Dᴴ))` |
| `Derivations/PlaneConnection.lean:77` | `derivative` | A | `HasDerivAt (fun t : ℝ => plane (z + (t:ℂ) • step z i) a b) (turn z i a b) 0` |
| `Derivations/PlaneConnection.lean:88` | `half` **p** | B | `chart 1 z * (chart 1 z)ᴴ = 1 ∧ chart 1 z * (chart 1 (step z i))ᴴ = clifford i ∧ chart 1 (step z i) * (chart 1 z)ᴴ = -clifford i` |
| `Derivations/PlaneConnection.lean:103` | `product` **p** | A | `(Matrix.of fun a => Sum.elim (X a) (B a)) * (Matrix.of fun a => Sum.elim (Y a) (D a))ᴴ = X*Yᴴ + B*Dᴴ` |
| `Derivations/PlaneConnection.lean:112` | `balanced` | B | `plane z * (plane z)ᴴ = (2:ℂ) • 1 ∧ (∀ i, turn z i * (plane z)ᴴ + plane z * (turn z i)ᴴ = 0) ∧ (fun i => (2:ℂ)⁻¹ • (plane z * (turn z i)ᴴ)) = spin ∧ (fun …` |
| `Derivations/PlaneConnection.lean:137` | `lift` | B | `let P := (2:ℂ)⁻¹ • ((plane z)ᴴ * plane z) let X := (2:ℂ)⁻¹ • ((turn z i)ᴴ * plane z + (plane z)ᴴ * turn z i) P * P = P ∧ P * X + X * P = X ∧ (turn z i)ᴴ …` |
| `Derivations/PlaneConnection.lean:150` | `eight` | B | `(fun i => (4:ℂ)⁻¹ • (EightCurrent.T 1 z * (EightCurrent.T 1 (step z i) - EightCurrent.T 1 0)ᴴ)) = frame (-1/4) ∧ ¬ vacuum (frame (-1/4)) 0 0` |
| `Derivations/PlaneConnection.lean:177` | `split` | B | `vacuum A 0 0 ↔ ∀ i, curl (curl A) i = own A i` |
| `Derivations/PlaneConnection.lean:186` | `shadow` | B | `own spin = (fun i => (4:ℂ) • spin i) ∧ project z (own spin) = fun i => Radiation.read z ((Radiation.source Y).2 i)` |
| `Derivations/PlaneConnection.lean:209` | `coupling` | B | `I • Affine.triplet (potential z) = (1/2:ℂ) • MaxCurrent.lifted Y z` |

### Polarization

The reflection, screen data and synthesis at `Derivations/Polarization.lean:16-23`, `Derivations/Polarization.lean:169-179` and `Derivations/Polarization.lean:220-229` solve a linear symbol problem for a nonzero null covector. See `Derivations/Polarization.lean:180`, `Derivations/Polarization.lean:206` and `Derivations/Polarization.lean:250`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Polarization.lean:25` | `data` **p** | A | `w 0 ≠ 0 ∧ pole w ≠ 0 ∧ d w ≠ 0 ∧ (∑ i, u w i * u w i) = 2 * d w` |
| `Derivations/Polarization.lean:48` | `symmetric` **p** | A | `(reflect w)ᵀ = reflect w` |
| `Derivations/Polarization.lean:52` | `square` **p** | A | `reflect w * reflect w = 1` |
| `Derivations/Polarization.lean:70` | `involution` **p** | A | `turn w (turn w A) = A` |
| `Derivations/Polarization.lean:76` | `temporal` **p** | A | `(reflect w * A) 0 j = A 0 j` |
| `Derivations/Polarization.lean:80` | `normal` **p** | A | `pole w * (reflect w * A) 3 j = ∑ i, sign i * (w i * A i j)` |
| `Derivations/Polarization.lean:89` | `row` **p** | A | `(∀ j, (A * reflect w) i j = 0) ↔ ∀ j, A i j = 0` |
| `Derivations/Polarization.lean:99` | `tr` **p** | A | `TraceResponse.tr A = A.trace` |
| `Derivations/Polarization.lean:102` | `moved` **p** | A | `Screen w A ↔ planar (turn w A)` |
| `Derivations/Polarization.lean:127` | `flat` **p** | A | `planar A ↔ A = amplitudes (A 1 1) (A 1 2)` |
| `Derivations/Polarization.lean:146` | `scale` **p** | A | `Mode w (c • K)` |
| `Derivations/Polarization.lean:180` | `free` | A | `Mode w (encode w z) ∧ read w (encode w z) = z` |
| `Derivations/Polarization.lean:206` | `complete` | A | `Mode w K ↔ encode w (read w K) = K` |
| `Derivations/Polarization.lean:250` | `dimension` | A | `(∀ K, Mode w K ↔ K ∈ LinearMap.range (synthesis w)) ∧ Module.finrank ℝ (LinearMap.range (synthesis w)) = 2` |
| `Derivations/Polarization.lean:264` | `characteristic` | A | `(∃ K, Mode w K ∧ K ≠ 0) ↔ normSq w = 0` |

### Precession

The coordinate motion at `Derivations/Precession.lean:19-31` is read through the flux, mass, quadrature and density at `Derivations/Precession.lean:55-58`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Precession.lean:32` | `compress` | A | `Moves m ((upper l) ∘ evolution Y v) ((lower Y m l) ∘ evolution Y v)` |
| `Derivations/Precession.lean:60` | `motion` | B | `HasDerivAt (fun s => flux (a s) (b s)) (2*m*quadrature (a t) (b t)) t ∧ HasDerivAt (fun s => mass (a s) (b s)) (-2*quadrature (a t) (b t)) t ∧ …` |
| `Derivations/Precession.lean:82` | `sphere` | B | `(density a b:ℂ)^2 = flux a b ^ 2 + mass a b ^ 2 + quadrature a b ^ 2` |
| `Derivations/Precession.lean:89` | `locked` | B | `quadrature (a t) (b t) = 0 ∧ mass (a t) (b t) = m ∧ density (a t) (b t) = Real.sqrt 3 ∧ ↑(Real.sqrt 3) * a t = a t + m * b t ∧ ↑(Real.sqrt 3) * b t = m …` |
| `Derivations/Precession.lean:125` | `fixed_iff` | B | `(∀ t, flux (a t) (b t) = 1) ↔ flux (a 0) (b 0) = 1 ∧ ∀ t, a t = phase (Real.sqrt 3) t * a 0 ∧ b t = phase (Real.sqrt 3) t * b 0` |

### QuantumSource

Different operator orderings produce a variance. The mixture, magnetic source and fit test at `Derivations/QuantumSource.lean:54-61`, `Derivations/QuantumSource.lean:113-116` and `Derivations/QuantumSource.lean:154-159` are extra choices.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/QuantumSource.lean:31` | `orders` | A | `let P := probe i j let A := evolved y.2 h i j H t let q : ℂ := probability y.2 h i j H t P * (A*A) * P = q • P ∧ (P*A*P) * (P*A*P) = q^2 • P ∧ …` |
| `Derivations/QuantumSource.lean:62` | `measuredIntensity` | B | `intensity y.2 h b i j H α β t = mix α β (probability y.2 h i j H t)` |
| `Derivations/QuantumSource.lean:74` | `variance` | A | `let q := probability y.2 h i j H t intensity y.2 h b i j H 1 0 t - intensity y.2 h b i j H 0 1 t = q*(1-q) ∧ 0 < q*(1-q)` |
| `Derivations/QuantumSource.lean:89` | `noOneTime` | B | `¬ ∀ t, intensity y.2 h b i j H 0 1 t = ((y.2.2 h).family b ((y.2.2 h).flow (θ t) X)).re` |
| `Derivations/QuantumSource.lean:117` | `magnetic` | B | `source y.2 h b i j H 0 1 p a c = ∑ k, SpinOrbit.stress (field (probability y.2 h i j H) p k) a c` |
| `Derivations/QuantumSource.lean:124` | `conserved` | B | `ExpandingCylinder.divergence (ExpandingCylinder.patch (rate i j H)) (source y.2 h b i j H 0 1) p a = 0` |
| `Derivations/QuantumSource.lean:136` | `continuity` | B | `let q := probability y.2 h i j H t let I := intensity y.2 h b i j H α β deriv I t + 4 * ExpandingCylinder.h (rate i j H) t * I t = rate i j H * α * q * …` |
| `Derivations/QuantumSource.lean:160` | `atPoint` **p** | B | `fits v Λ (source y.2 h b i j H α β) p ↔ test H Λ α β (probability y.2 h i j H (p 0))` |
| `Derivations/QuantumSource.lean:181` | `two` **p** | B | `test H Λ α β x ∧ test H Λ α β z ↔ H^2 = 1/2 ∧ Λ^2 = 1/2 ∧ α = 0 ∧ β = 1` |
| `Derivations/QuantumSource.lean:206` | `twoEvents` | B | `let T := source y.2 h b i j H α β fits v Λ T p ∧ fits v Λ T s ↔ H^2 = 1/2 ∧ Λ^2 = 1/2 ∧ α = 0 ∧ β = 1` |
| `Derivations/QuantumSource.lean:216` | `moving` | B | `(∀ p, fits v Λ (source y.2 h b i j H α β) p) ↔ H^2 = 1/2 ∧ Λ^2 = 1/2 ∧ α = 0 ∧ β = 1` |
| `Derivations/QuantumSource.lean:239` | `stopped` | B | `fits v Λ (source y.2 h b i j 0 α β) p ↔ Λ^2 = 1/4 ∧ 2*α + β = 2` |

### RelativeFlow

The two time arguments at `Derivations/RelativeFlow.lean:27` and the signal at `Derivations/RelativeFlow.lean:135-137` define the transport comparison. Finite recovery uses the selected samples at `Derivations/RelativeFlow.lean:289-301`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/RelativeFlow.lean:29` | `factor` **p** | A | `waves u p = waves 0 p * phases u` |
| `Derivations/RelativeFlow.lean:35` | `events` | A | `waves s x * M * (waves t y)ᴴ = waves 0 x * transport M s t * (waves 0 y)ᴴ` |
| `Derivations/RelativeFlow.lean:41` | `entry` **p** | A | `transport M s t i j = phase (frequency i) s * (phase (-frequency j) t * M i j)` |
| `Derivations/RelativeFlow.lean:52` | `solve` **p** | A | `f s = phase ω s * f 0` |
| `Derivations/RelativeFlow.lean:69` | `transport_iff` | B | `F = transport M ↔ F 0 0 = M ∧ ∀ s t i j, HasDerivAt (fun u => F u t i j) ((-(frequency i : ℂ) * I) * F s t i j) s ∧ HasDerivAt (fun u => F s u i j) …` |
| `Derivations/RelativeFlow.lean:92` | `relative` | B | `transport (K D) s t = phases (s-t) * K D` |
| `Derivations/RelativeFlow.lean:109` | `split` | A | `transport (K D) s t = upper (s-t) • (K D - pairBlock D) + lower (s-t) • pairBlock D` |
| `Derivations/RelativeFlow.lean:120` | `pair_read` **p** | B | `NullData.read (pairBlock D) = NullData.read (K (pairPart D))` |
| `Derivations/RelativeFlow.lean:138` | `decoded` | B | `NullData.decode (NullData.read (transport (K D) s t)) = upper (s-t) • (D - pairPart D) + lower (s-t) • pairPart D` |
| `Derivations/RelativeFlow.lean:148` | `formula` | B | `signal D u = upper u • (D - pairPart D) + lower u • pairPart D` |
| `Derivations/RelativeFlow.lean:155` | `highD` **p** | A | `HasDerivAt (fun t => upper t * a) (5/2 * I * (upper u * a)) u` |
| `Derivations/RelativeFlow.lean:159` | `lowD` **p** | A | `HasDerivAt (fun t => lower t * a) (3/2 * I * (lower u * a)) u` |
| `Derivations/RelativeFlow.lean:163` | `velocity_eq` | B | `velocity D u i j = 5/2 * I * (upper u * (D - pairPart D) i j) + 3/2 * I * (lower u * pairPart D i j)` |
| `Derivations/RelativeFlow.lean:172` | `dynamics` | B | `HasDerivAt (fun t => signal D t i j) (velocity D u i j) u ∧ HasDerivAt (fun t => velocity D t i j) (4 * I * velocity D u i j + 15/4 * signal D u i j) u` |
| `Derivations/RelativeFlow.lean:185` | `initial` | A | `signal D 0 = D ∧ velocity D 0 = I • ((5/2 : ℂ) • D - pairPart D)` |
| `Derivations/RelativeFlow.lean:199` | `undo` **p** | A | `phase ω (-u) * phase ω u = 1` |
| `Derivations/RelativeFlow.lean:202` | `recovery` | A | `recover u (signal D u) (velocity D u) = D` |
| `Derivations/RelativeFlow.lean:221` | `gains` | A | `(signal D u).trace = (upper u + 3 * lower u)/4 * D.trace ∧ signal D u - (signal D u)ᵀ = ((upper u + lower u)/2) • (D - Dᵀ) ∧ signal D u + (signal D u)ᵀ …` |
| `Derivations/RelativeFlow.lean:237` | `trace_gain_ne` | A | `(upper u + 3 * lower u)/4 ≠ 0` |
| `Derivations/RelativeFlow.lean:246` | `blind_iff` | B | `signal D u = 0 ↔ D = 0 ∨ (upper u + lower u = 0 ∧ Dᵀ = -D)` |
| `Derivations/RelativeFlow.lean:277` | `ratio` **p** | B | `upper u = Complex.exp (u * I) * lower u` |
| `Derivations/RelativeFlow.lean:283` | `half_turn` | B | `signal D Real.pi = 0 ↔ Dᵀ = -D` |
| `Derivations/RelativeFlow.lean:296` | `chart_point` **p** | A | `chart I (point n) = NullData.turn n` |
| `Derivations/RelativeFlow.lean:302` | `point_unit` **p** | A | `Gauge.unitPoint (point (NullData.direction a))` |
| `Derivations/RelativeFlow.lean:311` | `realization` | A | `∃ (x : FrameBoost.S) (y : Fin 9 → FrameBoost.S), x ∉ Set.range y ∧ ∀ M u, samples x y M u = NullData.read (transport M u 0)` |
| `Derivations/RelativeFlow.lean:349` | `equal_time` | B | `signal D (Real.pi/2) = 0 ↔ D = 0` |
| `Derivations/RelativeFlow.lean:360` | `generators` | B | `let rate := (-(frequency i : ℂ) * I) * transport (K D) s t i j HasDerivAt (fun u => transport (K D) u t i j) rate s ∧ HasDerivAt (fun u => transport (K …` |
| `Derivations/RelativeFlow.lean:379` | `fromRun` | B | `∃ (x : FrameBoost.S) (p : Fin 9 → FrameBoost.S), x ∉ Set.range p ∧ ∀ M, silent M → ∃! D, M = K D ∧ let Y := fun a => NullData.decode (samples x p M a) Y …` |

### ResolvedTransport

The four-mode imbalance at `Derivations/ResolvedTransport.lean:78-87` and the vortex and pressure at `Derivations/ResolvedTransport.lean:166-172` are separate tests. Flow time and heat time are distinguished.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ResolvedTransport.lean:27` | `base` **p** | B | `Consequences y.2` |
| `Derivations/ResolvedTransport.lean:31` | `fixed_number_free` **p** | B | `fieldEvolution t (Equilibrium.Heat.number i) = Equilibrium.Heat.number i` |
| `Derivations/ResolvedTransport.lean:38` | `fixed_block` | B | `(y.2.2 h).flow t (block e n) = block e n` |
| `Derivations/ResolvedTransport.lean:52` | `limit_constant` | A | `∀ t s, f t = f s` |
| `Derivations/ResolvedTransport.lean:63` | `monotone_constant` | A | `∀ t : ℝ, 0 ≤ t → F ((y.2.2 h).flow t) = F ((y.2.2 h).flow 0)` |
| `Derivations/ResolvedTransport.lean:90` | `binary` | B | `Eigen (y.2.2 h).flow (transition i j k l) (defect i j k l) ∧ (pauli (occupation y.2 h b) i j k l = 0 ↔ defect i j k l = 0)` |
| `Derivations/ResolvedTransport.lean:122` | `still` **p** | B | `population y.2 h φ t i = (φ (Equilibrium.Heat.number i)).re` |
| `Derivations/ResolvedTransport.lean:131` | `collision_test` | B | `∃ φ : St, φ 1 = 1 ∧ ∀ {ι : Type} [Fintype ι] (j k l : ι → Mode) (w : ι → ℝ) (_ : ∀ m, 0 ≤ w m) (t : ℝ), (HasDerivAt (fun s => population y.2 h φ s i) (∑ …` |
| `Derivations/ResolvedTransport.lean:173` | `ddecay` **p** | A | `deriv (decay a) t = -a * decay a t` |
| `Derivations/ResolvedTransport.lean:178` | `taylor_green` | B | `NavierStokes (a/2) (vortex a) (pressure a)` |
| `Derivations/ResolvedTransport.lean:195` | `viscosity_iff` | B | `NavierStokes ν (vortex a) (pressure a) ↔ ν = a/2` |
| `Derivations/ResolvedTransport.lean:208` | `any_viscosity` | B | `NavierStokes ν (vortex (2*ν)) (pressure (2*ν))` |
| `Derivations/ResolvedTransport.lean:214` | `measured` **p** | B | `measuredOdds y.2 h b k = Real.exp (-(b.val * gap k))` |
| `Derivations/ResolvedTransport.lean:231` | `thermal_vortex` | B | `∃ j : Mode, ∃ i : FieldTheory.Scalar.RoundBasis.Mode 5, gap j = 3/2 ∧ eigenvalue i = exponent k ∧ (∀ b : Temp, measuredOdds y.2 h b k / measuredOdds y.2 …` |

### ResonantMoments

The abstract resonance and decay hypotheses at `Derivations/ResonantMoments.lean:113-123` and `Derivations/ResonantMoments.lean:148-159` propagate moment constraints. Realised levels and occupation weights then specialise the argument.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ResonantMoments.lean:16` | `weighted` **p** | A | `let d := a+b+c d * (a*b*c * (x+y+z)) = a * (d*b*c*x) + b*(a*d*c*y) + c*(a*b*d*z)` |
| `Derivations/ResonantMoments.lean:23` | `climb` **p** | A | `let d := a+b+c let m := \|a*b*c * (x+y+z)\| m ≤ \|d*b*c*x\| ∨ m ≤ \|a*d*c*y\| ∨ m ≤ \|a*b*d*z\|` |
| `Derivations/ResonantMoments.lean:44` | `escape` **p** | A | `D i = 0` |
| `Derivations/ResonantMoments.lean:65` | `rise` **p** | A | `radius a b c + r ≤ a+b+c` |
| `Derivations/ResonantMoments.lean:72` | `rigidity` | A | `D a b c = 0` |
| `Derivations/ResonantMoments.lean:123` | `split_three` **p** | A | `∃ (S : Finset I) (a b c : I), top g S a b c ∧ s = add3 S a b c ∧ s.card = S.card + 3` |
| `Derivations/ResonantMoments.lean:160` | `decay_three` **p** | A | `0 ≤ p (add3 S a b c) ∧ p (add3 S a b c) ≤ Real.exp (-(radius (g a) (g b) (g c)))` |
| `Derivations/ResonantMoments.lean:172` | `grow` **p** | A | `d ∉ add3 S a b c ∧ top g S d b c ∧ top g S a d c ∧ top g S a b d` |
| `Derivations/ResonantMoments.lean:193` | `sameMoments` | A | `p = q` |
| `Derivations/ResonantMoments.lean:241` | `scaledLower` | A | `β ≤ scaled β i` |
| `Derivations/ResonantMoments.lean:247` | `realized` | B | `∃ d, scaled β d = scaled β a + scaled β b + scaled β c` |
| `Derivations/ResonantMoments.lean:259` | `fermi_bound` | B | `fermi β i ≤ Real.exp (-scaled β i)` |
| `Derivations/ResonantMoments.lean:264` | `product_decay` **p** | B | `decay (scaled β) (joint β)` |
| `Derivations/ResonantMoments.lean:274` | `attachment` **p** | B | `fermi β a * fermi β b * fermi β c * (1-fermi β d) = fermi β d * (1-fermi β a) * (1-fermi β b) * (1-fermi β c)` |
| `Derivations/ResonantMoments.lean:290` | `product_swap` **p** | B | `swapRule (scaled β) (joint β)` |
| `Derivations/ResonantMoments.lean:300` | `pair_to_all` | B | `p = joint β` |

### RotatedPair

The transported point, Weyl expression and current at `Derivations/RotatedPair.lean:23-44` define the charged comparison. The last claim tests a specified gravitational source.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/RotatedPair.lean:26` | `evaluated` | A | `dirac (mode v) = (3/2:ℂ) • mode v ∧ atPoint x (mode v) = point v x` |
| `Derivations/RotatedPair.lean:48` | `move` **p** | B | `weylAt v q (wave f ω) t x ↔ weyl q (wave g ω) t p` |
| `Derivations/RotatedPair.lean:59` | `fromRun` | B | `Solves v x u q ω t ↔ q = 1 ∧ ω = BeatMass.visible` |
| `Derivations/RotatedPair.lean:92` | `source` | B | `let M := (1/8:ℂ) • (generator v + generator (Affine.mate v)) let G := Gravity.einsteinTensor StaticCylinder.patch (Real.sqrt (1/2)) p …` |

### RotatedTransport

Coherent transfer and repeated projection use different protocols. Erasure and the intervening step at `Derivations/RotatedTransport.lean:95-116` determine which diffusion limit is tested.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/RotatedTransport.lean:31` | `rotated` | A | `P i j + Q i j = Equilibrium.Heat.number i + Equilibrium.Heat.number j ∧ P i j - Q i j = contrast i j` |
| `Derivations/RotatedTransport.lean:36` | `sq` **p** | A | `sumMode i j * sumMode i j = 0` |
| `Derivations/RotatedTransport.lean:40` | `part` **p** | A | `lower i * star (sumMode i j) + star (sumMode i j) * lower i = 1` |
| `Derivations/RotatedTransport.lean:45` | `car` **p** | A | `sumMode i j * star (sumMode i j) + star (sumMode i j) * sumMode i j = 1+1` |
| `Derivations/RotatedTransport.lean:54` | `product` **p** | A | `sumMode i j * (star (sumMode i j) * sumMode i j) = sumMode i j + sumMode i j` |
| `Derivations/RotatedTransport.lean:58` | `projection` | A | `IsStarProjection (P i j)` |
| `Derivations/RotatedTransport.lean:65` | `swap` **p** | A | `R i j * lower i = -(lower j * R i j)` |
| `Derivations/RotatedTransport.lean:78` | `inv` **p** | A | `R i j * R i j = 1` |
| `Derivations/RotatedTransport.lean:82` | `rev` **p** | A | `R i j * hop i j * R i j = hop j i` |
| `Derivations/RotatedTransport.lean:97` | `erase_eq` **p** | A | `erase i j X = (1/2:ℂ) • (X + R i j * X * R i j)` |
| `Derivations/RotatedTransport.lean:104` | `coherent` | B | `(y.2.2 h).flow t (contrast i j) = Evolution.phase (delta i j) t • hop i j + Evolution.phase (-delta i j) t • hop j i` |
| `Derivations/RotatedTransport.lean:117` | `projected` | B | `step y.2 h t i j (contrast i j) = (Real.cos (delta i j*t):ℂ) • contrast i j` |
| `Derivations/RotatedTransport.lean:130` | `repeated` | B | `(step y.2 h t i j)^[n] (contrast i j) = ((Real.cos (delta i j*t)^n : ℝ):ℂ) • contrast i j` |
| `Derivations/RotatedTransport.lean:142` | `sinc_identity` **p** | A | `Real.cos x - 1 = -(x^2/2)*Real.sinc (x/2)^2` |
| `Derivations/RotatedTransport.lean:155` | `diffusion` | B | `Tendsto (fun n => (step y.2 h (s n) i j)^[n] (contrast i j)) atTop (𝓝 ((Equilibrium.Round.decay (delta i j ^ 2) t : ℂ) • contrast i j))` |
| `Derivations/RotatedTransport.lean:175` | `frozen` | B | `Tendsto (fun n : ℕ => (step y.2 h (T/n) i j)^[n] (contrast i j)) atTop (𝓝 (contrast i j))` |
| `Derivations/RotatedTransport.lean:189` | `diffusive_steps` | B | `Tendsto (fun n : ℕ => (step y.2 h (Real.sqrt (2*t/n)) i j)^[n] (contrast i j)) atTop (𝓝 ((Equilibrium.Round.decay (delta i j^2) t : ℂ) • contrast i j))` |
| `Derivations/RotatedTransport.lean:204` | `distinct` | A | `contrast i j ≠ 0` |
| `Derivations/RotatedTransport.lean:221` | `half_beat` | B | `(y.2.2 h).flow (Real.pi / delta i j) (P i j) = Q i j ∧ (y.2.2 h).flow (Real.pi / delta i j) (Q i j) = P i j` |
| `Derivations/RotatedTransport.lean:259` | `matched_limit` | B | `∃ i j k : Mode, ∃ m : FieldTheory.Scalar.RoundBasis.Mode 5, gap i = 3/2 ∧ gap j = 7/2 ∧ gap k = 5/2 ∧ contrast i j ≠ 0 ∧ IsStarProjection (P i j) ∧ …` |
| `Derivations/RotatedTransport.lean:296` | `expand_detector` **p** | A | `detector i j a b = ((a:ℂ)^2) • Equilibrium.Heat.number i + ((b:ℂ)^2) • Equilibrium.Heat.number j + ((a:ℂ)*b) • contrast i j` |
| `Derivations/RotatedTransport.lean:305` | `swap_iff` | B | `(∃ t, (y.2.2 h).flow t (detector i j a b) = detector i j b (-a)) ↔ a^2 = b^2` |

### Rotation

The rotated basis and sum at `Derivations/Rotation.lean:20-21` and `Derivations/Rotation.lean:40-41` give matrix identities. The joint comparison across frames is specified at `Derivations/Rotation.lean:96-110`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Rotation.lean:22` | `orthogonal` | A | `basis z * (basis z)ᴴ = 1` |
| `Derivations/Rotation.lean:31` | `transported` | B | `(basis z)ᴴ * SlotOrbit.gramLine i j * basis z = magneticLine (B z (EightBridge.slot i j 1))` |
| `Derivations/Rotation.lean:42` | `sum` | A | `sumBlocks z = (-1/4:ℂ) • (1:Three)` |
| `Derivations/Rotation.lean:55` | `coefficient` | A | `(∀ w, observe (K (c • sumBlocks z)) 1 w = Joint.difference w) ↔ c = -4` |
| `Derivations/Rotation.lean:67` | `opposite_sum` | A | `generator v + generator (Affine.mate v) = K ((8:ℂ) • sumBlocks z)` |
| `Derivations/Rotation.lean:75` | `total` | B | `EventMoments.ReadsAt (K ((-1/4:ℂ) • 1)) t x (fun i j => ∑ k, Stress.magneticForm (B z k) i j)` |
| `Derivations/Rotation.lean:111` | `fromRun` | B | `AllFrames y.2 H` |

### ScaleRigidity

Local derivative constraints feed an integration argument. The triad at `Derivations/ScaleRigidity.lean:18-21` is input. The profile family at `Derivations/ScaleRigidity.lean:85-98` describes the conclusion of `Derivations/ScaleRigidity.lean:99`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ScaleRigidity.lean:22` | `jets` | A | `(∀ i j, einsteinTensor v H p i j = triad a p i j) ↔ (2*a*u)^2 = 2*(a^2-1)^2 ∧ 2*u^2 + 2*a*w = 2*(a^2-1)` |
| `Derivations/ScaleRigidity.lean:53` | `constant` **p** | A | `f t = f 0` |
| `Derivations/ScaleRigidity.lean:56` | `integrate` | A | `∃ m : ℝ, m^2 = 2 ∧ ∀ t, x t = x 0 * Real.exp (m*t)` |
| `Derivations/ScaleRigidity.lean:88` | `nonnegative` **p** | A | `0 ≤ C` |
| `Derivations/ScaleRigidity.lean:99` | `classify` | B | `(∀ t i j, einsteinTensor v H (p t) i j = triad (a t) (p t) i j) ↔ Profile a` |
| `Derivations/ScaleRigidity.lean:141` | `volumes` | B | `gain V ≠ 0 ∧ ((∀ p ∈ v.U, originalVolumes B V (torsion v.E v.Γ p) (curvature v.E v.Γ p) = (0,fun i j => gain V * triad (a (time p)) p i j)) ↔ Set.EqOn …` |
| `Derivations/ScaleRigidity.lean:168` | `normal_form` | B | `Profile a ↔ (∀ t, a t = 1) ∨ ∃ m s : ℝ, m^2 = 2 ∧ ∀ t, a t = ExpandingCylinder.radius m (t+s)` |
| `Derivations/ScaleRigidity.lean:193` | `fromRun` | B | `∃ C : Cov, C ∈ (y.2.1 H).scalars ∧ VacuumScalar.adjacent C ∧ ∀ k (a : ℝ → ℝ), (∀ t, 0 < a t) → (Profile a ↔ (∀ t, a t = 1) ∨ ∃ m s : ℝ, SignedMass.Match …` |

### SecondTrace

Differentiation and contraction use `Derivations/SecondTrace.lean:26-43`. The inverse at `Derivations/SecondTrace.lean:210-212` and time split at `Derivations/SecondTrace.lean:348-361` distinguish the information in each choice of trace.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/SecondTrace.lean:55` | `principal_sum` **p** | A | `J 0 + J 1 + J 2 = base - value` |
| `Derivations/SecondTrace.lean:63` | `signed` **p** | A | `weighted = base - (5/2:ℂ) • value` |
| `Derivations/SecondTrace.lean:67` | `square` **p** | A | `gram (B i) = gram (frame i) + (1/4:ℂ) • gram value - (1/2:ℂ) • ((J i)ᴴ * value + valueᴴ * J i)` |
| `Derivations/SecondTrace.lean:90` | `rule` **p** | A | `(2:ℂ) • ((∑ i, gram (B i)) - gram weighted) = (∑ i, (gram (base + frame i) + gram (base - frame i))) - (7:ℂ) • gram value - (2:ℂ) • gram ((2:ℂ) • base - …` |
| `Derivations/SecondTrace.lean:107` | `rotate` **p** | A | `gradient t x i = B i * path x t` |
| `Derivations/SecondTrace.lean:112` | `constant` **p** | A | `base * turn z = T 0 z` |
| `Derivations/SecondTrace.lean:117` | `reflected` **p** | B | `T 1 (-z) = (2:ℂ) • T 0 z - T 1 z` |
| `Derivations/SecondTrace.lean:125` | `chart_neg` **p** | A | `Affine.chart (opposite x).val = -Affine.chart x.val` |
| `Derivations/SecondTrace.lean:130` | `other` **p** | A | `waves t (opposite x) = ((2:ℂ) • base - value) * path x t` |
| `Derivations/SecondTrace.lean:138` | `sides` **p** | A | `waves t (quarter x i) = (base + frame i) * path x t ∧ waves t (opposite (quarter x i)) = (base - frame i) * path x t` |
| `Derivations/SecondTrace.lean:152` | `pull` **p** | B | `(A * P * M * (A * P)ᴴ).trace = (gram A * (P * M * Pᴴ)).trace` |
| `Derivations/SecondTrace.lean:158` | `eight_samples` | B | `2 * scalar M t x = (∑ i, (density M t (quarter x i) + density M t (opposite (quarter x i)))) - 7 * density M t x - 2 * density M t (opposite x)` |
| `Derivations/SecondTrace.lean:174` | `determined` | A | `scalar M t x = scalar N t x` |
| `Derivations/SecondTrace.lean:180` | `vanishes` | A | `scalar M t x = 0` |
| `Derivations/SecondTrace.lean:186` | `spatial_pole` **p** | B | `(B i * K D * (B j)ᴴ).trace = 4 * ((if i = j then D.trace else 0) - D j i)` |
| `Derivations/SecondTrace.lean:196` | `spatial_formula` | B | `spatial (K D) t x i j = 4 * ((if i = j then D.trace else 0) - D j i)` |
| `Derivations/SecondTrace.lean:203` | `spatial_trace` | B | `(spatial (K D) t x).trace = 8 * D.trace` |
| `Derivations/SecondTrace.lean:213` | `recover` | A | `inverse (spatial (K D) t x) = D` |
| `Derivations/SecondTrace.lean:224` | `complete` | A | `spatial M t x = spatial N t x ↔ M = N` |
| `Derivations/SecondTrace.lean:246` | `resolution` **p** | A | `gram (value - base) + (∑ i, gram (frame i)) + (4:ℂ) • gram base = (4:ℂ) • (1:Eight)` |
| `Derivations/SecondTrace.lean:256` | `octet` **p** | A | `(∑ i, (gram (base + frame i) + gram (base - frame i))) + gram value + gram ((2:ℂ) • base - value) = (8:ℂ) • (1:Eight)` |
| `Derivations/SecondTrace.lean:267` | `total` | A | `(∑ i, (density M t (quarter x i) + density M t (opposite (quarter x i)))) + density M t x + density M t (opposite x) = 8 * M.trace` |
| `Derivations/SecondTrace.lean:287` | `antipodal` | B | `2 * scalar M t x = 8 * M.trace - 8 * density M t x - 3 * density M t (opposite x)` |
| `Derivations/SecondTrace.lean:293` | `twice` **p** | A | `opposite (opposite x) = x` |
| `Derivations/SecondTrace.lean:301` | `scalar_total` | B | `sumScalar M t x = -12 * M.trace` |
| `Derivations/SecondTrace.lean:312` | `density_from_scalar` | B | `165 * density M t x = -48 * scalar M t x + 18 * scalar M t (opposite x) - 10 * sumScalar M t x` |
| `Derivations/SecondTrace.lean:321` | `equivalent` | B | `scalar M t = scalar N t ↔ density M t = density N t` |
| `Derivations/SecondTrace.lean:332` | `identity` | A | `scalar 1 t x = -12` |
| `Derivations/SecondTrace.lean:362` | `decompose` **p** | A | `density M t x = even M x + beat M t x` |
| `Derivations/SecondTrace.lean:380` | `opposite_upper` **p** | A | `upper (opposite x) = -upper x` |
| `Derivations/SecondTrace.lean:389` | `evolution` | B | `2 * scalar M t x = 8 * M.trace - 11 * even M x - 5 * beat M t x` |
| `Derivations/SecondTrace.lean:401` | `dynamics` | B | `HasDerivAt (fun s => scalar M s x) (velocity M t x) t ∧ HasDerivAt (fun s => velocity M s x) ((scalar M t (opposite x) - scalar M t x) / 2) t` |

### Settling

Periodicity forces a convergent reading to be constant. The angle at `Derivations/Settling.lean:40-41` gives a different clock for the subsequent comparisons.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Settling.lean:19` | `settles` | A | `F ((y.2.2 h).flow t) = l` |
| `Derivations/Settling.lean:42` | `clock` | B | `Real.cos (angle H τ) = (Real.cosh (H*τ))⁻¹ ∧ Real.sin (angle H τ) = Real.sinh (H*τ) * (Real.cosh (H*τ))⁻¹` |
| `Derivations/Settling.lean:53` | `scale` | B | `∃ m : angle H τ ∈ FrameBoost.Transport.strip, conformal H ⟨angle H τ,m⟩ = Real.cosh (H*τ) / H` |
| `Derivations/Settling.lean:61` | `proper` | B | `(η 0 = 0 ∧ ∀ τ, HasDerivAt η (H*Real.cos (η τ)) τ) ↔ η = angle H` |
| `Derivations/Settling.lean:121` | `interval` | B | `Real.sin ((angle H a-angle H b)/2)^2 / (Real.cos (angle H a)*Real.cos (angle H b)) = Real.sinh (H*(a-b)/2)^2` |

### SignedEvolution

The packet and finite observation at `Derivations/SignedEvolution.lean:22-27` and `Derivations/SignedEvolution.lean:73-77` determine the limiting evolution and the obstruction to direct measurement.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/SignedEvolution.lean:29` | `bands` | A | `generator Y (generator Y (packet Y v)) = ((Real.sqrt 3:ℝ):ℂ)^2 • packet Y v ∧ generator Y (v - packet Y v) = ((-1:ℝ):ℂ) • (v - packet Y v)` |
| `Derivations/SignedEvolution.lean:41` | `packet_limit` | B | `evolution Y v 0 = v ∧ (∀ t, HasDerivAt (evolution Y v) ((-Complex.I) • generator Y (evolution Y v t)) t) ∧ ∀ t, Tendsto (fun n : ℕ => (transfer …` |
| `Derivations/SignedEvolution.lean:78` | `finite_eq` | A | `finite A w p t v n = (transfer (generator (insert A w)) (p (t/n)))^[n] v` |
| `Derivations/SignedEvolution.lean:82` | `gram` | A | `let Y := insert (paired l k 2) w Yᴴ * Y = (2:ℂ) • (1:Square)` |
| `Derivations/SignedEvolution.lean:87` | `fromRun` | B | `let A := paired l k 2 let Y := insert A w evolution Y v 0 = v ∧ (∀ t, HasDerivAt (evolution Y v) ((-Complex.I) • generator Y (evolution Y v t)) t) ∧ ∀ …` |
| `Derivations/SignedEvolution.lean:103` | `no_direct` | B | `¬ ∃ F : (FieldTheory.Vacuum.WeylOccupation.FieldAlgebra ≃⋆ₐ[ℂ] FieldTheory.Vacuum.WeylOccupation.FieldAlgebra) → ℂ, ∀ t, F ((y.2.2 h).flow t) = phase …` |

### SignedLimit

The even and odd weights and transfer at `Derivations/SignedLimit.lean:19-24` and `Derivations/SignedLimit.lean:54-56` give a product limit. The signed comparison uses the selected space and generator at `Derivations/SignedLimit.lean:92-99` and `Derivations/SignedLimit.lean:116-123`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/SignedLimit.lean:25` | `scalar_limit` **p** | A | `Tendsto (fun n : ℕ => (g (t/n))^n) atTop (𝓝 (Complex.exp ((t:ℂ)*d)))` |
| `Derivations/SignedLimit.lean:37` | `weight_limit` | A | `Tendsto (fun n : ℕ => weight e (t/n)^n) atTop (𝓝 (phase e t))` |
| `Derivations/SignedLimit.lean:57` | `eigen_limit` | A | `Tendsto (fun n : ℕ => (transfer K (phase 1 (t/n)))^[n] w) atTop (𝓝 (phase e t • w))` |
| `Derivations/SignedLimit.lean:70` | `limit` | A | `Tendsto (fun n : ℕ => (transfer K (phase 1 (t/n)))^[n] w) atTop (𝓝 (Dirac.evolve K e t w))` |
| `Derivations/SignedLimit.lean:102` | `odd_map` | A | `oriented A w p = odd p • insert A w` |
| `Derivations/SignedLimit.lean:124` | `signed` | B | `transfer (generator (insert A w)) p v = (p • v.1 - (oriented A w p)ᴴ *ᵥ v.2, oriented A w p *ᵥ v.1 + star p • v.2)` |

### SignedMass

The paired block at `Derivations/SignedMass.lean:71-75` gives matrix constraints. The scalar match at `Derivations/SignedMass.lean:101-107` assigns a mass reading to a covariance.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/SignedMass.lean:32` | `line` | A | `excess i j = Pairing.P ∧ (∀ f g, excess i j f g = axis (slot i j 1) (slot i j f) (slot i j g)) ∧ (coupling i j)ᴴ * coupling i j - (1:F) = excess i j ⊗ₖ I₅` |
| `Derivations/SignedMass.lean:51` | `calibration` | B | `X.PosSemidef ∧ (coupling i j * X)ᴴ * (coupling i j * X) = (s:ℂ) • (1:F) ↔ X = normal s ⊗ₖ I₅` |
| `Derivations/SignedMass.lean:77` | `polynomial` | A | `(block A)ᴴ = block A ∧ block A ^ 3 = (s:ℂ) • block A` |
| `Derivations/SignedMass.lean:87` | `spectrum` | A | `(block A ^ 2).charpoly = X^51 * (X - C (s:ℂ))^30` |
| `Derivations/SignedMass.lean:108` | `match_iff` | B | `Match C k m ↔ m^2 = p.2.val` |
| `Derivations/SignedMass.lean:127` | `model` **p** | B | `y.2 ∈ models raw` |
| `Derivations/SignedMass.lean:136` | `fibre` | B | `∃ v ∈ (y.2.1 H).patches, ∀ s : Cal, ∃! C : Cov, C ∈ (y.2.1 H).scalars ∧ readsPair C (⟨1,one_pos⟩,s) ∧ generator C = closure coreGraph ∧ (∀ k m, Match C …` |
| `Derivations/SignedMass.lean:162` | `fromRun` | B | `∃! C : Cov, C ∈ (y.2.1 H).scalars ∧ VacuumScalar.adjacent C ∧ (∀ k m, Match C k m ↔ m^2 = 2) ∧ (∀ x : Spinor × Spinor, ∃! u, u 0 = x ∧ Dirac.Solves …` |

### SlotOrbit

Preservation of the six lines and orders at `Derivations/SlotOrbit.lean:16-20` and `Derivations/SlotOrbit.lean:39-44` cuts a commutant down to scalars.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/SlotOrbit.lean:21` | `transported` | A | `gramLine i j = axis (slot i j 1)` |
| `Derivations/SlotOrbit.lean:29` | `total` | A | `gramLine 0 1 + gramLine 0 2 + gramLine 1 0 + gramLine 1 2 + gramLine 2 0 + gramLine 2 1 = (2:ℂ) • (1:Three)` |
| `Derivations/SlotOrbit.lean:45` | `diagonal` | A | `KeepsLines X ↔ X = Matrix.diagonal X.diag` |
| `Derivations/SlotOrbit.lean:69` | `units` | A | `∃ i j k l m n, i ≠ j ∧ k ≠ l ∧ m ≠ n ∧ gramLine i j * order k l * gramLine m n = Matrix.single f g 1` |
| `Derivations/SlotOrbit.lean:87` | `scalar` | A | `KeepsLines X ∧ KeepsOrders X ↔ ∃! c : ℂ, X = c • (1:Three)` |

### SourceEvolution

The closed geometry at `Derivations/SourceEvolution.lean:23-32` is imposed. Interpolation and coefficient comparison then constrain the inverse scale problem.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/SourceEvolution.lean:33` | `constraint` | B | `4*(A+B*q t)*b t = m*(1-q t)*(A+2*B*q t)` |
| `Derivations/SourceEvolution.lean:46` | `interpolate` **p** | A | `c₀ = 0 ∧ c₁ = 0 ∧ c₂ = 0 ∧ c₄ = 0` |
| `Derivations/SourceEvolution.lean:61` | `coefficients` **p** | A | `-A^2*(16*L-m^2) = 0 ∧ 2*A*(4*A^2 + A*m^2 - 16*B*L) = 0 ∧ 24*A^2*B - 3*A^2*m^2 + 12*A*B*m^2 - 16*B^2*L + 4*B^2*m^2 = 0 ∧ 4*B^2*(2*B-m^2) = 0` |
| `Derivations/SourceEvolution.lean:84` | `parameters` **p** | B | `A = 0 ∧ B = m^2/2 ∧ L = m^2/4` |
| `Derivations/SourceEvolution.lean:126` | `recover` | B | `A = 0 ∧ B = m^2/2 ∧ L = m^2/4 ∧ ∀ t, b t = m/2*(1-q t) ∧ z t = m^2/2*q t` |
| `Derivations/SourceEvolution.lean:146` | `of_radius` | B | `Closed (fun t => u t / a t) (fun t => (a t)⁻¹^2) q L A B` |

### SpinOrbit

The Hopf triad, stress, field and equation at `Derivations/SpinOrbit.lean:74-75`, `Derivations/SpinOrbit.lean:99-102`, `Derivations/SpinOrbit.lean:119-123` and `Derivations/SpinOrbit.lean:217-221` give a particular representation of the source.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/SpinOrbit.lean:20` | `chart` | A | `rotate z v = EightEvent.chart 1 z *ᵥ v` |
| `Derivations/SpinOrbit.lean:25` | `partner` | A | `rotate z (Affine.mate v) = Affine.mate (rotate z v)` |
| `Derivations/SpinOrbit.lean:32` | `preserve` **p** | A | `overlap (rotate z v) (rotate z w) = overlap v w` |
| `Derivations/SpinOrbit.lean:38` | `unit` | A | `unitPoint (rotate z v)` |
| `Derivations/SpinOrbit.lean:42` | `dot` **p** | A | `n v ⬝ᵥ n w = 2*overlap v w*overlap w v-overlap v v*overlap w w` |
| `Derivations/SpinOrbit.lean:49` | `rotation` | A | `n (rotate z v) ⬝ᵥ n (rotate z w) = n v ⬝ᵥ n w` |
| `Derivations/SpinOrbit.lean:57` | `conj_r` **p** | A | `(starRingEnd ℂ) r = r` |
| `Derivations/SpinOrbit.lean:61` | `sq` **p** | A | `r^2 = 1/2` |
| `Derivations/SpinOrbit.lean:65` | `axis_unit` | A | `unitPoint (axis a)` |
| `Derivations/SpinOrbit.lean:70` | `reading` **p** | B | `n (axis a) i = if a=i then -1 else 0` |
| `Derivations/SpinOrbit.lean:76` | `orthonormal` | A | `B z a ⬝ᵥ B z b = if a=b then 1 else 0` |
| `Derivations/SpinOrbit.lean:87` | `complete` | A | `∑ a, B z a i * B z a j = if i=j then 1 else 0` |
| `Derivations/SpinOrbit.lean:103` | `isotropic` | B | `∑ a, stress (B z a) i j = 4 * Cylinder.stress 1 i j` |
| `Derivations/SpinOrbit.lean:112` | `equivariant` | B | `rotate (move i z s) v = move i (rotate z v) s` |
| `Derivations/SpinOrbit.lean:124` | `derivative` | B | `HasDerivAt (fun s => field v (move i z s) j) (Radiation.read (rotate z v) (Radiation.dx i (hopf j))) 0` |
| `Derivations/SpinOrbit.lean:140` | `curl` | B | `Maxwell.div (jet v z) = 0 ∧ Maxwell.curl (field v z) (jet v z) = (2:ℂ) • field v z` |
| `Derivations/SpinOrbit.lean:160` | `restriction` | B | `EightCurrent.T u z * embedding v = Gauge.T (u • rotate z v)` |
| `Derivations/SpinOrbit.lean:173` | `lifted` | B | `EightCurrent.observe (generator v) u z = signed (rotate z v)` |
| `Derivations/SpinOrbit.lean:189` | `form` | B | `generator v = EightCircle.blocks ((-2:ℂ) • line v) 3` |
| `Derivations/SpinOrbit.lean:198` | `central` | A | `∀ D, Commute (generator v) (EightCurrent.K D)` |
| `Derivations/SpinOrbit.lean:202` | `opposite` | B | `generator v + generator (Affine.mate v) = EightCurrent.K ((-2:ℂ) • 1)` |
| `Derivations/SpinOrbit.lean:222` | `maxwell` | B | `Equation v z u` |
| `Derivations/SpinOrbit.lean:253` | `fromRun` | B | `let z := Affine.chart x.val (∀ v : Pair, unitPoint v → (∀ D, Commute (generator v) (EightCurrent.K D)) ∧ EightCurrent.Invisible (generator v + generator …` |

### SplitMoments

The midpoint and kernel at `Derivations/SplitMoments.lean:26-27` and `Derivations/SplitMoments.lean:58-64` construct signed moments. Pointwise agreement is weaker than a dynamical equation for the kernel.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/SplitMoments.lean:28` | `same` | A | `midpoint M M = M` |
| `Derivations/SplitMoments.lean:32` | `vanish` **p** | A | `HasDerivAt (fun s => (f s - f t) * g s) (u*g t) t` |
| `Derivations/SplitMoments.lean:42` | `derivative` | A | `HasDerivAt (fun s => (A s * B s * (A t)ᴴ) a b) ((U * B t * (A t)ᴴ) a b) t` |
| `Derivations/SplitMoments.lean:65` | `hermitian` | A | `(kernel F s y t x)ᴴ = kernel F t x s y` |
| `Derivations/SplitMoments.lean:71` | `hidden` **p** | B | `waves t x * M * (waves t x)ᴴ = 0` |
| `Derivations/SplitMoments.lean:81` | `zero` | A | `kernel F t x t x = 0` |
| `Derivations/SplitMoments.lean:86` | `temporal` | B | `HasDerivAt (fun s => kernel F s x t x i j) (-I * timeMatrix (coeff F x) t x i j) t` |
| `Derivations/SplitMoments.lean:97` | `orbit_zero` **p** | A | `Maxwell.orbit x i 0 = x` |
| `Derivations/SplitMoments.lean:102` | `orbit_continuous` **p** | A | `Continuous (Maxwell.orbit x i)` |
| `Derivations/SplitMoments.lean:110` | `chart` **p** | A | `Affine.chart (Maxwell.orbit x i s).val = (Real.cos s:ℂ) • Affine.chart x.val + (Real.sin s:ℂ) • -(clifford i *ᵥ Affine.chart x.val)` |
| `Derivations/SplitMoments.lean:120` | `along` **p** | A | `HasDerivAt (fun s => waves t (Maxwell.orbit x i s) a j) (spatialJet t x i a j) 0` |
| `Derivations/SplitMoments.lean:146` | `spatial` | B | `HasDerivAt (fun s => kernel F t (Maxwell.orbit x i s) t x u v) (spaceMatrix (coeff F x) t x i u v) 0` |
| `Derivations/SplitMoments.lean:165` | `hopf_continuous` | A | `Continuous (fun x => coeff field x i j)` |
| `Derivations/SplitMoments.lean:181` | `hopf` | B | `(∀ s y t x, (kernel field s y t x)ᴴ = kernel field t x s y) ∧ ∀ t x, kernel field t x t x = 0 ∧ ReadsAt (coeff field x) t x (field x) ∧ ∀ i j, …` |
| `Derivations/SplitMoments.lean:199` | `signed` | B | `¬ ∀ s i, ‖kernel field s x t x i i‖^2 ≤ (kernel field s x s x i i).re * (kernel field t x t x i i).re` |

### StaticCylinder

The chart at `Derivations/StaticCylinder.lean:17-46` leads to explicit geometric formulae. A chosen spinor and total stress at `Derivations/StaticCylinder.lean:144-146` and `Derivations/StaticCylinder.lean:159-161` enter the compatibility test.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/StaticCylinder.lean:19` | `positive` | A | `0 < f p` |
| `Derivations/StaticCylinder.lean:28` | `inverses` | A | `coframe p (moving p v) = v ∧ moving p (coframe p v) = v` |
| `Derivations/StaticCylinder.lean:48` | `axis_eq` **p** | A | `axis E i = fun p => scale i p • (Pi.single i 1 : Point)` |
| `Derivations/StaticCylinder.lean:54` | `regular` | A | `Single.regular patch` |
| `Derivations/StaticCylinder.lean:65` | `df` **p** | A | `fderiv ℝ f p v = p 1*v 1+p 2*v 2+p 3*v 3` |
| `Derivations/StaticCylinder.lean:77` | `ds` **p** | A | `fderiv ℝ (scale i) p v = if i = 0 then 0 else p 1*v 1+p 2*v 2+p 3*v 3` |
| `Derivations/StaticCylinder.lean:85` | `daxis` **p** | A | `fderiv ℝ (axis E i) p v = (if i = 0 then 0 else p 1*v 1+p 2*v 2+p 3*v 3) • (Pi.single i 1 : Point)` |
| `Derivations/StaticCylinder.lean:102` | `frame_bracket` **p** | A | `bracket E p = comm p` |
| `Derivations/StaticCylinder.lean:113` | `connection` **p** | B | `levi E = fun p i j a => Γ i j a p` |
| `Derivations/StaticCylinder.lean:125` | `gamma_derivative` **p** | A | `along E i (fun q => Γ j b a q) p = Γ j b a (scale i p • (Pi.single i 1 : Point))` |
| `Derivations/StaticCylinder.lean:132` | `shape` | B | `curvature patch.E patch.Γ p = Gravity.flrw 1 0 0 1` |
| `Derivations/StaticCylinder.lean:147` | `unit` | B | `Gauge.unitPoint (spinor p)` |
| `Derivations/StaticCylinder.lean:162` | `compatible` | B | `(∀ i j, Gravity.einsteinTensor patch H p i j = κ * total p i j) ↔ H^2 = 1/2 ∧ κ = 1` |
| `Derivations/StaticCylinder.lean:171` | `realized` | B | `Gravity.einsteinTensor patch (Real.sqrt (1/2)) p i j = total p i j` |
| `Derivations/StaticCylinder.lean:181` | `volumes` | B | `Gravity.gain V ≠ 0 ∧ ∀ x, originalVolumes B V (torsion E (levi E) x) (curvature E (levi E) x) = (0,fun i j => Gravity.gain V * total x i j)` |

### StationaryCoherence

The transition and alternative state at `Derivations/StationaryCoherence.lean:24-36` and `Derivations/StationaryCoherence.lean:209-225` give a family separating stationarity and thermal occupation agreement from complete state identification.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/StationaryCoherence.lean:37` | `spectrum` **p** | A | `Eigen fieldEvolution (transfer e n l) (difference e n l)` |
| `Derivations/StationaryCoherence.lean:49` | `bit` **p** | A | `star (switchBit e n j) * switchBit e n j = click (e j) (n j) ∧ click (e j) (n j) * switchBit e n j = 0 ∧ switchBit e n j * click (e j) (n j) = switchBit …` |
| `Derivations/StationaryCoherence.lean:68` | `commuteBit` **p** | A | `Commute (switchBit e n j) (click (e i) (n i))` |
| `Derivations/StationaryCoherence.lean:77` | `commuteAway` **p** | A | `Commute (transfer e n l) (click (e i) (n i))` |
| `Derivations/StationaryCoherence.lean:87` | `sides` **p** | A | `click (e i) (n i) * transfer e n l = 0 ∧ transfer e n l * click (e i) (n i) = transfer e n l` |
| `Derivations/StationaryCoherence.lean:104` | `initial` **p** | A | `star (transfer e n l) * transfer e n l = event e n l` |
| `Derivations/StationaryCoherence.lean:113` | `partialIso` **p** | A | `transfer e n l * (star (transfer e n l) * transfer e n l) = transfer e n l` |
| `Derivations/StationaryCoherence.lean:123` | `positive` **p** | A | `state β (star (transfer e n l) * transfer e n l) ≠ 0` |
| `Derivations/StationaryCoherence.lean:134` | `fixed` **p** | A | `fieldEvolution t (transfer e n l) = transfer e n l` |
| `Derivations/StationaryCoherence.lean:138` | `squareZero` **p** | A | `transfer e n l * transfer e n l = 0` |
| `Derivations/StationaryCoherence.lean:149` | `prepare_mul` **p** | A | `prepare V * star (prepare V) = 1 + V + star V` |
| `Derivations/StationaryCoherence.lean:162` | `central` **p** | A | `state β (click i b * X) = state β (X * click i b)` |
| `Derivations/StationaryCoherence.lean:169` | `vanish` **p** | A | `φ (V*X) = 0` |
| `Derivations/StationaryCoherence.lean:175` | `zero_cross` **p** | A | `state β (transfer e n l * X) = 0 ∧ state β (star (transfer e n l) * X) = 0` |
| `Derivations/StationaryCoherence.lean:195` | `prepared` **p** | A | `OccupationRecords.corner (state β) (prepare (transfer e n l)) X = state β X + state β (transfer e n l * X) + state β (star (transfer e n l) * X)` |
| `Derivations/StationaryCoherence.lean:211` | `weight_bounds` **p** | A | `0 ≤ weight β ∧ weight β ≤ 1` |
| `Derivations/StationaryCoherence.lean:217` | `weight_pos` **p** | A | `0 < weight β` |
| `Derivations/StationaryCoherence.lean:238` | `value` **p** | B | `alternative V β X = ((1-weight β : ℝ) : ℂ) * state β X + (weight β : ℂ) * state β (star (prepare V) * X * prepare V)` |
| `Derivations/StationaryCoherence.lean:243` | `endpoints` | B | `Continuous (fun β => alternative V β X) ∧ Tendsto (fun β => alternative V β X) (𝓝[>] 0) (𝓝 (state 0 X)) ∧ Tendsto (fun β => alternative V β X) atTop (𝓝 …` |
| `Derivations/StationaryCoherence.lean:270` | `changed` **p** | B | `alternative (transfer e n l) β X = state β X + (weight β : ℂ) * (state β (transfer e n l * X) + state β (star (transfer e n l) * X))` |
| `Derivations/StationaryCoherence.lean:280` | `same` **p** | B | `alternative (transfer e n l) β X = state β X` |
| `Derivations/StationaryCoherence.lean:286` | `different` **p** | B | `alternative (transfer e n l) β (transfer e n l) ≠ state β (transfer e n l)` |
| `Derivations/StationaryCoherence.lean:293` | `commutes` **p** | A | `Commute (event g m s) (N i)` |
| `Derivations/StationaryCoherence.lean:322` | `contrast` | B | `Contrast e n l β (alternative (transfer e n l) β)` |
| `Derivations/StationaryCoherence.lean:354` | `eight` | B | `∃ g : ℕ ↪ Mode, (∀ i, gap (g i) = (i:ℝ) + 3/2) ∧ let p := fun i : ℕ => decide (i ∈ [2,5,7,8]) let s : List ℕ := [2,3,4,5,6,7,8,9] ∀ β, 0 < β → Contrast …` |
| `Derivations/StationaryCoherence.lean:378` | `stationaryFamily` | B | `∃ f : ℝ → St, (∀ X, Continuous (fun β => f β X) ∧ Tendsto (fun β => f β X) (𝓝[>] 0) (𝓝 (state 0 X)) ∧ Tendsto (fun β => f β X) atTop (𝓝 …` |

### StepSixAlgebra

The gap and comparison at `Derivations/StepSixAlgebra.lean:22-34` form an abstract functional equation. Its smallness condition at `Derivations/StepSixAlgebra.lean:191-197` has mathematical consequences independent of any interpretation.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/StepSixAlgebra.lean:35` | `collision` | A | `density (1/2) * (1 + 4/3*0) = 3/8 ∧ density (1/4) * (1 + 4/3*(9/4)) = 3/8 ∧ gap H k (1/4) (9/4) - gap H k (1/2) 0 = 9/8*(1-2*H^2)` |
| `Derivations/StepSixAlgebra.lean:47` | `ray` **p** | A | `∃ a c : ℝ, (∀ x, D z ≤ x → f x = a*x+c) ∧ a*D z+c = 3*(k^2-H^2*(1-z^2)) ∧ a*D z*b = 2*(z^2+(1-2*H^2)*z*(1-z))` |
| `Derivations/StepSixAlgebra.lean:68` | `overlap` **p** | A | `a = a' ∧ c = c'` |
| `Derivations/StepSixAlgebra.lean:81` | `small` **p** | A | `∃ z : ℝ, 0 < z ∧ z < 1 ∧ density z ≤ y` |
| `Derivations/StepSixAlgebra.lean:94` | `classify` | A | `Fits H k b D f ↔ H^2 = 1/2 ∧ b = 4/3 ∧ ∃ a : ℝ, 0 < a ∧ (∀ z, 0 < z → z < 1 → a*D z = density z) ∧ ∀ x, 0 < x → f x = a*x + 3*(k^2-H^2)` |
| `Derivations/StepSixAlgebra.lean:144` | `measured` | A | `Fits H k (4/3) density f ↔ H^2 = 1/2 ∧ ∀ x, 0 < x → f x = x + 3*(k^2-H^2)` |
| `Derivations/StepSixAlgebra.lean:158` | `discontinuous_choice` | A | `∃ f : ℝ → ℝ, f 0 = 0 ∧ Fits H k (4/3) density f` |
| `Derivations/StepSixAlgebra.lean:164` | `vacuum` | A | `Fits H k (4/3) density f ↔ H^2 = 1/2 ∧ k^2 = H^2 ∧ ∀ x, 0 ≤ x → f x = x` |
| `Derivations/StepSixAlgebra.lean:198` | `fixed_boost` | A | `Tendsto (fun z => gap H H z u) (𝓝[>] (0 : ℝ)) (𝓝 0)` |
| `Derivations/StepSixAlgebra.lean:207` | `path` **p** | A | `3*(k^2-H^2) + 2*(1-2*H^2)*a = 0` |
| `Derivations/StepSixAlgebra.lean:241` | `small_iff` | A | `Small H k ↔ H^2 = 1/2 ∧ k^2 = H^2` |

### StepSixMatter

The sample and reports at `Derivations/StepSixMatter.lean:41-48` and `Derivations/StepSixMatter.lean:118-124` select the energy correction. The stability condition at `Derivations/StepSixMatter.lean:249-257` drives the stronger conclusions.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/StepSixMatter.lean:49` | `sample_iff` | B | `Sample y.2 k x c ↔ c = x + 3*k^2` |
| `Derivations/StepSixMatter.lean:81` | `arbitrary` | B | `∃ R : Curvature, Algebraic R ∧ MatterDuality.recover R = M ∧ (∀ s : ℝ, s ≠ 0 → ObserverInverse.changes (curvatureRicci R) s = ObserverInverse.changes T …` |
| `Derivations/StepSixMatter.lean:101` | `exact_cost` | B | `Sample y.2 k (curvatureRicci R 0 0) (T 0 0) ↔ response k R = T` |
| `Derivations/StepSixMatter.lean:125` | `magnetic` | B | `ObserverData.read (GravityFlow.covariant (GravityFlow.stress q p)) n s = density (q (p 0)) * (1 + 4/3 * Real.sinh s ^ 2)` |
| `Derivations/StepSixMatter.lean:148` | `range` **p** | B | `∃ t, probability y.2 h i j H t = x` |
| `Derivations/StepSixMatter.lean:158` | `patch_eq` **p** | B | `v = ExpandingCylinder.patch (rate i j H)` |
| `Derivations/StepSixMatter.lean:169` | `reports_iff` | B | `Reports y.2 v (probability y.2 h i j H) k b D f ↔ Fits H k b D f` |
| `Derivations/StepSixMatter.lean:200` | `unknown_fluid` | B | `Reports y.2 v (probability y.2 h i j H) k b D f ↔ H^2 = 1/2 ∧ b = 4/3 ∧ ∃ a : ℝ, 0 < a ∧ (∀ z, 0 < z → z < 1 → a*D z = density z) ∧ ∀ x, 0 < x → f x = …` |
| `Derivations/StepSixMatter.lean:216` | `observed_iff` | B | `Observed y.2 v (probability y.2 h i j H) k f ↔ Fits H k (4/3) density f` |
| `Derivations/StepSixMatter.lean:230` | `affine` | B | `Observed y.2 v (probability y.2 h i j H) k f ↔ H^2 = 1/2 ∧ ∀ x, 0 < x → f x = x + 3*(k^2-H^2)` |
| `Derivations/StepSixMatter.lean:239` | `unique` | B | `Observed y.2 v (probability y.2 h i j H) k f ↔ H^2 = 1/2 ∧ k^2 = H^2 ∧ ∀ x, 0 ≤ x → f x = x` |
| `Derivations/StepSixMatter.lean:258` | `stable_iff` | B | `Stable y.2 v (probability y.2 h i j H) k ↔ H^2 = 1/2 ∧ k^2 = H^2` |
| `Derivations/StepSixMatter.lean:298` | `stability_forces_energy` | B | `Stable y.2 v (probability y.2 h i j H) k ↔ Observed y.2 v (probability y.2 h i j H) k id` |
| `Derivations/StepSixMatter.lean:308` | `sourced_iff` | B | `Stable y.2 v (probability y.2 h i j H) k ↔ ∀ p a b, Gravity.einsteinTensor v k p a b = GravityFlow.stress (probability y.2 h i j H) p a b` |
| `Derivations/StepSixMatter.lean:322` | `consequence` | B | `∀ p a b, Gravity.einsteinTensor v k p a b = GravityFlow.stress (probability y.2 h i j H) p a b` |
| `Derivations/StepSixMatter.lean:332` | `unstable` | B | `∃ v : Single.Patch, Single.regular v ∧ GravityFlow.Lift y.2 h i j (Settling.angle H) v ∧ ¬ Stable y.2 v (probability y.2 h i j H) H` |
| `Derivations/StepSixMatter.lean:347` | `fromRun` | B | `∃ (C : Single.Cov) (i j : Mode) (v : Single.Patch), C ∈ (y.2.1 h).scalars ∧ BeatMass.Records y.2 h C ∧ Adjacent i j ∧ (∀ l, SignedMass.Match C l (rate i …` |
| `Derivations/StepSixMatter.lean:373` | `rest` | B | `Sample y.2 H (ObserverResponse.raw (rate i j H) p 0 0) c ↔ c = 3*H^2 * probability y.2 h i j H (p 0)^2` |
| `Derivations/StepSixMatter.lean:388` | `spectrum` | B | `∃ C : Single.Cov, C ∈ (y.2.1 h).scalars ∧ BeatMass.Records y.2 h C ∧ ∀ i j : Mode, Adjacent i j → ∀ (H : ℝ) (p : Point) (l : Mode), Sample y.2 H …` |
| `Derivations/StepSixMatter.lean:408` | `no_rest_rule` | B | `¬ ∃ F : ℝ → ℝ, ∀ H : ℝ, H ≠ 0 → ∀ p : Point, Sample y.2 H (ObserverResponse.raw (rate i j H) p 0 0) (F (probability y.2 h i j H (p 0)))` |
| `Derivations/StepSixMatter.lean:426` | `rest_rate` | B | `let q := probability y.2 h i j H Sample y.2 H (ObserverResponse.raw (rate i j H) p 0 0) c ↔ c = 3*(deriv q (p 0))^2/(4*(1-q (p 0))^2)` |

### Stress

The linear encoding and reading at `Derivations/Stress.lean:21-36` admit a genuine inverse on the appropriate slice. The magnetic form at `Derivations/Stress.lean:158-164` and table application give the physical comparison.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Stress.lean:37` | `hidden` | A | `silent (K D)` |
| `Derivations/Stress.lean:41` | `hermitian` **p** | A | `(K (encode T))ᴴ = K (encode T)` |
| `Derivations/Stress.lean:54` | `decode` | A | `Reads (K (encode T)) T` |
| `Derivations/Stress.lean:73` | `unique` | A | `∃! M, Mᴴ = M ∧ Reads M T` |
| `Derivations/Stress.lean:88` | `necessary` | A | `(∀ i j, T i j = T j i) ∧ T 1 1 + T 2 2 + T 3 3 = T 0 0` |
| `Derivations/Stress.lean:115` | `real_slice` | A | `∃! T : Form, Reads M T` |
| `Derivations/Stress.lean:165` | `magnetic` | B | `(∀ i j, magneticForm B i j = magneticForm B j i) ∧ magneticForm B 1 1 + magneticForm B 2 2 + magneticForm B 3 3 = magneticForm B 0 0 ∧ encode …` |
| `Derivations/Stress.lean:188` | `pole_axis` | B | `encode (magneticForm (SpinProjection.magnetic Moments.pole)) = (-1/4:ℂ) • BeforeProjection.axis 0` |
| `Derivations/Stress.lean:202` | `characterization` | A | `(∃! M : Eight, Mᴴ = M ∧ Reads M T) ↔ TraceResponse.Stress T` |
| `Derivations/Stress.lean:218` | `fromRun` | B | `let z := Affine.chart p.val let T := magneticForm (SpinProjection.magnetic z) let R := curvature v.E v.Γ x SpinProjection.Solution p t 1 1 …` |

### ThermalGeometry

The spatial scale at `Derivations/ThermalGeometry.lean:31-33` and relative source at `Derivations/ThermalGeometry.lean:80-84` prescribe how geometry and temperature enter the match.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ThermalGeometry.lean:34` | `geometry` | B | `let w := Scale.move c v Single.regular w ∧ w.U = Set.univ ∧ w.Γ = levi w.E ∧ ∀ p k, axis w.E k p = (if k = 0 then (c:ℝ) else Real.sqrt (spatial c q (p …` |
| `Derivations/ThermalGeometry.lean:64` | `transport` **p** | B | `Gravity.einsteinTensor (Scale.move c v) Λ p a b = (c:ℝ)^2 * Gravity.einsteinTensor v calibration p a b + if a = b then 3*(Λ^2 - (c:ℝ)^2/2) else 0` |
| `Derivations/ThermalGeometry.lean:85` | `matchAt` | B | `let q := probability y.2 h i j calibration (∀ a k, Gravity.einsteinTensor (Scale.move c v) Λ p a k = κ * relative y.2 h b (spatial c q) p a k) ↔ Λ^2 = …` |
| `Derivations/ThermalGeometry.lean:123` | `fromRun` | B | `∃ (c : ℝˣ) (h : ℝ) (i j : Mode) (w : Single.Patch), 0 < (c:ℝ) ∧ contrast b.val * (c:ℝ)^2 = 1 ∧ h = (c:ℝ)*calibration ∧ Adjacent i j ∧ Single.regular w ∧ …` |

### ThermalProbe

The transfer and square identities justify conditioning. The state expectation at `Derivations/ThermalProbe.lean:53-58` tests the selected probe.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ThermalProbe.lean:21` | `offDiagonal` **p** | A | `state b (hop i j) = 0` |
| `Derivations/ThermalProbe.lean:31` | `transfer` **p** | A | `state b (hop i j * hop j i) = ((fermi b i * (1 - fermi b j) : ℝ) : ℂ)` |
| `Derivations/ThermalProbe.lean:43` | `squareTurn` **p** | A | `turn i j * turn i j = hop i j * hop j i + hop j i * hop i j` |
| `Derivations/ThermalProbe.lean:53` | `expectation` | B | `(y.2.2 h).family b (probe i j) = (((odds b.val i + odds b.val j) / (2 * (1 + odds b.val i) * (1 + odds b.val j)) : ℝ) : ℂ)` |
| `Derivations/ThermalProbe.lean:75` | `nonzero` | B | `(y.2.2 h).family b (GravityFlow.probe i j) ≠ 0` |

### ThermalReconstruction

One-mode and pair conditions at `Derivations/ThermalReconstruction.lean:89-101` and `Derivations/ThermalReconstruction.lean:162-170` constrain moments. The fluctuation and family tests at `Derivations/ThermalReconstruction.lean:232-240` and `Derivations/ThermalReconstruction.lean:299-302` give conditional reconstruction in that thermal class.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ThermalReconstruction.lean:30` | `average` **p** | A | `(∑ n, table φ e n * v n) = (φ X).re` |
| `Derivations/ThermalReconstruction.lean:40` | `numEq` **p** | A | `block e n * N (e i) = ((bit n i : ℝ):ℂ) • block e n` |
| `Derivations/ThermalReconstruction.lean:47` | `first` **p** | A | `(∑ n, table φ e n * bit n i) = (φ (N (e i))).re` |
| `Derivations/ThermalReconstruction.lean:51` | `second` **p** | A | `(∑ n, table φ e n * (bit n i * bit n j)) = (φ (N (e i) * N (e j))).re` |
| `Derivations/ThermalReconstruction.lean:57` | `mass` **p** | A | `∑ n, table φ e n = 1` |
| `Derivations/ThermalReconstruction.lean:61` | `mean` **p** | A | `energy (levels e) (table φ e) = (φ (N (e true))).re * gap (e true) + (φ (N (e false))).re * gap (e false)` |
| `Derivations/ThermalReconstruction.lean:72` | `secondEnergy` **p** | A | `(∑ n, table φ e n * (levels e n - μ)^2) = (φ (N (e true))).re * (gap (e true)^2 - 2*μ*gap (e true)) + (φ (N (e false))).re * (gap (e false)^2 - 2*μ*gap …` |
| `Derivations/ThermalReconstruction.lean:102` | `solve_occupation` **p** | A | `p t = 1 / (1 + Real.exp (t⁻¹ * a))` |
| `Derivations/ThermalReconstruction.lean:143` | `bernoulli` **p** | A | `energy (levels (singleton i)) (table φ (singleton i)) = occupationMean φ i * gap i ∧ variance (levels (singleton i)) (table φ (singleton i)) = (gap i)^2 …` |
| `Derivations/ThermalReconstruction.lean:171` | `singletonMeans` | A | `OneMode F` |
| `Derivations/ThermalReconstruction.lean:194` | `traceHot` | B | `Hot F` |
| `Derivations/ThermalReconstruction.lean:207` | `independent` **p** | A | `(F t (N (e true) * N (e false))).re = occupationMean (F t) (e true) * occupationMean (F t) (e false)` |
| `Derivations/ThermalReconstruction.lean:241` | `pairReadings` | B | `FlowSymmetry.PairTable t⁻¹ (F t)` |
| `Derivations/ThermalReconstruction.lean:260` | `rigidity` | A | `F t = G t` |
| `Derivations/ThermalReconstruction.lean:267` | `characterization` | A | `Fluctuations F ↔ ∀ t, 0 < t → F t = state t⁻¹` |
| `Derivations/ThermalReconstruction.lean:292` | `kms` | B | `Fluctuations F ↔ ∀ t : ℝ, 0 < t → KMS fieldEvolution t⁻¹ (F t)` |
| `Derivations/ThermalReconstruction.lean:302` | `family_iff` | A | `Fluctuations (atTemperature f) ↔ ∀ b, f b = state b.val` |
| `Derivations/ThermalReconstruction.lean:313` | `uniqueFamily` | A | `∃! f : Temp → St, Fluctuations (atTemperature f)` |
| `Derivations/ThermalReconstruction.lean:323` | `run_pairs` | B | `ThermalReturn.runBy S (fun _ b φ => FlowSymmetry.Symmetric φ ∧ PairTable b φ) y ↔ Entailment.run S y` |
| `Derivations/ThermalReconstruction.lean:336` | `run_iff` | B | `byFluctuations S y ↔ Entailment.run S y` |

### ThermalReturn

Local matrix identities support the free-energy and balance criteria. The alternative extension and run at `Derivations/ThermalReturn.lean:158-173` keep the other tests in place.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ThermalReturn.lean:29` | `swap` **p** | A | `letter lower l * letter lower k = -(letter lower k * letter lower l) + if k = (!l.1,l.2) then 1 else 0` |
| `Derivations/ThermalReturn.lean:39` | `ends` **p** | A | `letter lower l * (word lower u * letter lower l) = 0` |
| `Derivations/ThermalReturn.lean:54` | `vanish` **p** | A | `δ (word lower w) = 0` |
| `Derivations/ThermalReturn.lean:97` | `free_energy` | B | `φ = state b ↔ (∀ s : Finset Mode, Minimizes b (levels (.subtype (· ∈ s))) (table φ (.subtype (· ∈ s)))) ∧ ∀ i x, φ (occ i * x) = φ (x * occ i)` |
| `Derivations/ThermalReturn.lean:130` | `balanced` **p** | B | `(∃ r, Balanced fieldEvolution r φ) ↔ ∃ c : Temp, φ = state c` |
| `Derivations/ThermalReturn.lean:143` | `unit` | B | `c = b ↔ Slope i b (state c)` |
| `Derivations/ThermalReturn.lean:174` | `same` **p** | B | `ExtendsBy P F φ p ↔ Extends F φ p` |
| `Derivations/ThermalReturn.lean:183` | `run_of` | B | `runBy S P y ↔ run S y` |
| `Derivations/ThermalReturn.lean:199` | `returns` | B | `(runBy S SpectralBalance y ↔ run S y) ∧ (runBy S (fun _ b φ => (∀ s : Finset Mode, Minimizes b (levels (.subtype (· ∈ s))) (table φ (.subtype (· ∈ s)))) …` |

### ThermalSource

The central subtraction is fixed by the zero-current test. Redshift and normalisation at `Derivations/ThermalSource.lean:74-81` then give the selected geometric source.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ThermalSource.lean:37` | `mean` | B | `(covariance y.2 h b).trace / 8 = (3 * (occupation (5/2) b.val : ℂ) + (occupation (3/2) b.val : ℂ)) / 4` |
| `Derivations/ThermalSource.lean:45` | `centered_eq` | A | `centered y.2 h b = (-(contrast b.val : ℂ)/4) • K 1` |
| `Derivations/ThermalSource.lean:54` | `silent_iff` | A | `silent (covariance y.2 h b - c • (1 : Eight)) ↔ c = (covariance y.2 h b).trace / 8` |
| `Derivations/ThermalSource.lean:82` | `normalized_eq` | B | `normalized y.2 h b q p = GravityFlow.hidden q p` |
| `Derivations/ThermalSource.lean:96` | `projected` | B | `let q := probability y.2 h i j calibration (∃! v, GravityFlow.Carries q v) ∧ ∀ v, GravityFlow.Carries q v → Single.regular v ∧ ∀ (b : Temp) p θ x, …` |
| `Derivations/ThermalSource.lean:108` | `moments_of_reads` **p** | B | `Stress.moments M = T` |
| `Derivations/ThermalSource.lean:131` | `base` **p** | B | `Consequences y.2` |
| `Derivations/ThermalSource.lean:137` | `raw` | B | `Stress.moments (redshift y.2 h b q p) a c = contrast b.val * GravityFlow.covariant (GravityFlow.stress q p) a c` |
| `Derivations/ThermalSource.lean:160` | `compatible` | B | `(∀ p a c, Gravity.einsteinTensor v Λ p a c = κ * GravityFlow.covariant (Stress.moments (redshift y.2 h b (probability y.2 h i j H) p)) a c) ↔ H^2 = 1/2 …` |
| `Derivations/ThermalSource.lean:176` | `no_common_coupling` | B | `¬ ∀ b : Temp, κ * contrast b.val = 1` |
| `Derivations/ThermalSource.lean:191` | `retained` | B | `(∀ a c, TraceResponse.response H (curvature v.E v.Γ p) a c = κ * Stress.moments (redshift y.2 h b q p) a c + offset * lorentzMetric a c) ↔ κ = 0 ∧ …` |
| `Derivations/ThermalSource.lean:215` | `fromRun` | B | `∃ i j : Mode, Adjacent i j ∧ let q := probability y.2 h i j calibration ∃ v : Single.Patch, GravityFlow.Carries q v ∧ Single.regular v ∧ (∀ (b : Temp) p …` |

### ThermalTrace

The occupations, contrast and energy reading at `Derivations/ThermalTrace.lean:32-35` and `Derivations/ThermalTrace.lean:73-75` specify the thermal probe. Curvature extraction additionally uses the geometric comparison.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/ThermalTrace.lean:28` | `base` **p** | B | `Consequences y.2` |
| `Derivations/ThermalTrace.lean:36` | `positive` | A | `0 < contrast b.val` |
| `Derivations/ThermalTrace.lean:44` | `pair` | B | `(y.2.2 h).family b (allModes i * star (allModes j)) = if i = j then (occupation (-frequency i) b.val : ℂ) else 0` |
| `Derivations/ThermalTrace.lean:61` | `diagonal` | B | `(y.2.2 h).family b (quadratic M) = ∑ i, M i i * (occupation (-frequency i) b.val : ℂ)` |
| `Derivations/ThermalTrace.lean:66` | `expectation` | B | `(y.2.2 h).family b ((y.2.2 h).flow t (quadratic (K D))) = (contrast b.val:ℂ) * Moments.energy (K D)` |
| `Derivations/ThermalTrace.lean:76` | `read` | B | `reading y.2 h t b (K D) = (Moments.energy (K D)).re` |
| `Derivations/ThermalTrace.lean:83` | `reconstruction` | B | `let e := reading y.2 h t b (recover R) tr (curvatureRicci R) = 4*(e - curvatureRicci R 0 0) ∧ tr (response H R) = 12*H^2 - 4*(e - curvatureRicci R 0 0)` |
| `Derivations/ThermalTrace.lean:93` | `sample` | B | `let R := curvature p.E p.Γ x let e := reading y.2 h t b (recover R) scalarCurvature p x = 4*e - 12*q.1 ∧ tr (response k R) = -4*e` |
| `Derivations/ThermalTrace.lean:106` | `fermiSlope` **p** | A | `HasDerivAt (occupation g) (-g/4) 0` |
| `Derivations/ThermalTrace.lean:114` | `hot` | B | `Tendsto (fun n => ((y.2.2 (h n)).family (b n) ((y.2.2 (h n)).flow (t n) (quadratic (K D)))).re / (b n).val) atTop (𝓝 ((Moments.energy (K D)).re / 4))` |

### TidalObservers

The scan and boost at `Derivations/TidalObservers.lean:27-41` and `Derivations/TidalObservers.lean:67-70` support finite recovery. Applying it to a retained patch uses a vacuum constraint.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/TidalObservers.lean:42` | `derivatives` | A | `infinitesimal R = sample R` |
| `Derivations/TidalObservers.lean:53` | `central` | A | `differences R s = sample R` |
| `Derivations/TidalObservers.lean:69` | `expansion` **p** | A | `finite R s = ![R 1 0 1 0, R 1 0 2 0, R 1 0 3 0, R 2 0 2 0, R 2 0 3 0, boost s (R 2 0 2 0) (TidalSample.slope R 1 2 2) (R 2 1 2 1), boost s (R 2 0 3 0) …` |
| `Derivations/TidalObservers.lean:84` | `single` | A | `finite R s = finite S s ↔ R = S` |
| `Derivations/TidalObservers.lean:113` | `complete` | A | `curvatureRicci R 0 0 = curvatureRicci S 0 0 ∧ ObserverInverse.changes (curvatureRicci R) s = ObserverInverse.changes (curvatureRicci S) s ∧ finite R s = …` |
| `Derivations/TidalObservers.lean:125` | `retained` | B | `finite (curvature v.E v.Γ x) s = finite (curvature w.E w.Γ y) s ↔ curvature v.E v.Γ x = curvature w.E w.Γ y` |

### TidalOrbit

The invariants at `Derivations/TidalOrbit.lean:17-26` are algebraic. Reading a mass or horizon from them uses a chosen tidal family.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/TidalOrbit.lean:28` | `invariant` | A | `mean (rotate U A) = mean A ∧ ∀ n : ℕ, (shear (rotate U A) ^ n).trace = (shear A ^ n).trace` |
| `Derivations/TidalOrbit.lean:48` | `radial` | A | `electric (tidal H r M) = (H^2-M/r^3) • (1:Spatial) + (3*(M/r^3)) • Matrix.single 0 0 1` |
| `Derivations/TidalOrbit.lean:57` | `moments` | B | `let A := rotate U (electric (tidal H r M)) mean A = H^2 ∧ (shear A ^ 2).trace = 6*(M/r^3)^2 ∧ (shear A ^ 3).trace = 6*(M/r^3)^3` |
| `Derivations/TidalOrbit.lean:80` | `recover` | B | `let A := rotate U (electric (tidal H r M)) density A = M/r^3 ∧ density A * r^3 = M ∧ angular A = H^2 + 2*M/r^3` |
| `Derivations/TidalOrbit.lean:93` | `horizon` | B | `let A := rotate U (electric (tidal H r (horizonMass H r))) let radius := (Real.sqrt (angular A))⁻¹ radius = r ∧ density A * radius^3 = horizonMass H r ∧ …` |
| `Derivations/TidalOrbit.lean:109` | `orthogonal` | A | `frame z * (frame z)ᵀ = 1` |
| `Derivations/TidalOrbit.lean:115` | `spin` | B | `rotate (frame z) (electric (tidal H r M)) i j = (if i = j then H^2-M/r^3 else 0) + 3*(M/r^3)*(SpinOrbit.B z 0 i * SpinOrbit.B z 0 j)` |

### TidalSample

The sample and decoder at `Derivations/TidalSample.lean:25-32` and `Derivations/TidalSample.lean:136-139` reconstruct algebraic curvature at one point given the ten readings and the Ricci tensor C.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/TidalSample.lean:33` | `kernel` **p** | A | `R = 0` |
| `Derivations/TidalSample.lean:88` | `complete` | A | `curvatureRicci R = curvatureRicci S ∧ sample R = sample S ↔ R = S` |
| `Derivations/TidalSample.lean:140` | `cyclic` **p** | A | `bianchiRow R a b c d = 0` |
| `Derivations/TidalSample.lean:178` | `valid` **p** | A | `Algebraic (decode C v)` |
| `Derivations/TidalSample.lean:201` | `realize` | A | `Algebraic (decode C v) ∧ curvatureRicci (decode C v) = C ∧ sample (decode C v) = v` |
| `Derivations/TidalSample.lean:211` | `recover` | A | `decode (curvatureRicci R) (sample R) = R` |

### TidalScan

The scan, symmetrisation and record at `Derivations/TidalScan.lean:21-24`, `Derivations/TidalScan.lean:56-58` and `Derivations/TidalScan.lean:83-85` give an explicit inverse. The patch statement adds geometry.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/TidalScan.lean:25` | `trace` | A | `tr (scan R n s) = read (curvatureRicci R) n s` |
| `Derivations/TidalScan.lean:39` | `radial` | A | `∑ j, ObserverMetric.observer n s j * scan R n s i j = 0` |
| `Derivations/TidalScan.lean:59` | `symmetric` **p** | A | `symSlot R i j a b = symSlot R i j b a` |
| `Derivations/TidalScan.lean:62` | `polarized` | A | `read (symSlot R i j) n s = scan R n s i j` |
| `Derivations/TidalScan.lean:76` | `correction` | A | `2*(symSlot R i j a b - symSlot R i b a j) = 3*R i a j b - bianchiRow R i a j b` |
| `Derivations/TidalScan.lean:86` | `pack` **p** | A | `record R s i j = (symSlot R i j 0 0,changes (symSlot R i j) s)` |
| `Derivations/TidalScan.lean:96` | `inverse` | A | `(∀ i j, i ≠ 0 → j ≠ 0 → record R s i j = record S s i j) ↔ R = S` |
| `Derivations/TidalScan.lean:139` | `patch` | B | `(∀ i j, i ≠ 0 → j ≠ 0 → record (curvature v.E v.Γ x) s i j = record S s i j) ↔ curvature v.E v.Γ x = S` |

### TraceReading

Block and trace identities precede the timelike sample at `Derivations/TraceReading.lean:118-123`. The narrow range at `Derivations/TraceReading.lean:206-212` tests the selected geometry.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/TraceReading.lean:30` | `block` | A | `(Moments.energy (recover R)).re = energy (data R)` |
| `Derivations/TraceReading.lean:38` | `scalar` | A | `tr (curvatureRicci R) = 4 * (energy (data R) - curvatureRicci R 0 0)` |
| `Derivations/TraceReading.lean:46` | `response_trace` | A | `tr (response H R) = 12 * H^2 - tr (curvatureRicci R)` |
| `Derivations/TraceReading.lean:58` | `volume` | A | `(∑ a, qVolume R a a) = -2 * tr (curvatureRicci R)` |
| `Derivations/TraceReading.lean:66` | `complete` | A | `response H R = response H K ↔ recover R = recover K ∧ curvatureRicci R 0 0 = curvatureRicci K 0 0` |
| `Derivations/TraceReading.lean:87` | `arbitrary` | B | `∃ K : Curvature, Algebraic K ∧ recover K = recover R ∧ tr (response H K) = τ` |
| `Derivations/TraceReading.lean:118` | `sample` | B | `let R := curvature p.E p.Γ x scalarCurvature p x = 4 * (Moments.energy (recover R)).re - 12*q.1 ∧ tr (response k R) = -4 * (Moments.energy (recover R)).re` |
| `Derivations/TraceReading.lean:132` | `base` **p** | B | `Consequences y.2` |
| `Derivations/TraceReading.lean:138` | `fromRun` | B | `let R := curvature p.E p.Γ x ∃! a : ℝ, measuredBracket H C a ∧ scalarCurvature p x = -12*a ∧ tr (response H R) = 0` |
| `Derivations/TraceReading.lean:165` | `retained` | B | `p ∈ (y.2.1 H).patches ↔ regular p ∧ Set.EqOn p.Γ (FieldVacuum.levi p.E) p.U ∧ ∃ C ∈ (y.2.1 H).scalars, ∀ x ∈ p.U, data (curvature p.E p.Γ x) = 0 ∧ …` |
| `Derivations/TraceReading.lean:192` | `original` | B | `let R := curvature p.E p.Γ x let Q := (originalVolumes B V (FieldVacuum.torsion p.E p.Γ x) R).2 Gravity.gain V ≠ 0 ∧ (∑ i, Q i i) / Gravity.gain V = tr …` |
| `Derivations/TraceReading.lean:213` | `range` | B | `0 ≤ s ↔ ∃ H : ℝ, ∃ p ∈ (y.2.1 H).patches, ∃ x ∈ p.U, narrow y.2 H (curvature p.E p.Γ x) = narrow y.2 0 0 ∧ scalarCurvature p x = s` |

### TraceResponse

Trace reversal and lift at `Derivations/TraceResponse.lean:20-39` give a pointwise section. The vacuum, patch and adjusted response at `Derivations/TraceResponse.lean:107-118` and `Derivations/TraceResponse.lean:143-148` require a choice of source or geometry.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/TraceResponse.lean:40` | `sym` **p** | A | `lorentzMetric i j = lorentzMetric j i` |
| `Derivations/TraceResponse.lean:45` | `algebraic` | A | `Algebraic (lift S)` |
| `Derivations/TraceResponse.lean:62` | `ricci` | A | `curvatureRicci (lift S) a b = S a b + tr S / 2 * lorentzMetric a b` |
| `Derivations/TraceResponse.lean:68` | `rightInverse` | A | `curvatureRicci (lift S) = S` |
| `Derivations/TraceResponse.lean:72` | `shift` **p** | A | `tr (fun i j => S i j - k * lorentzMetric i j) = tr S - 4*k` |
| `Derivations/TraceResponse.lean:77` | `involution` | A | `Function.Involutive reverseTrace` |
| `Derivations/TraceResponse.lean:84` | `same` | A | `response H K = response H L ↔ curvatureRicci (K-L) = 0` |
| `Derivations/TraceResponse.lean:93` | `plus` **p** | A | `curvatureRicci (K+L) = curvatureRicci K + curvatureRicci L` |
| `Derivations/TraceResponse.lean:99` | `increment` | A | `response H (R+K) = response H R + reverseTrace (curvatureRicci K)` |
| `Derivations/TraceResponse.lean:107` | `vacuum` | B | `response H (curvature v.E v.Γ x) = 0` |
| `Derivations/TraceResponse.lean:116` | `onPatch` | B | `Algebraic (lift S) ∧ curvatureRicci (lift S) = S ∧ response H (curvature v.E v.Γ x + lift S) = S ∧ ∀ K : Curvature, response H (curvature v.E v.Γ x + K) …` |
| `Derivations/TraceResponse.lean:133` | `coframe` | B | `qVolume (lift S) i j = 2 * sign i * S i j` |
| `Derivations/TraceResponse.lean:146` | `general` | B | `Algebraic (lift (adjust T)) ∧ response H (R + lift (adjust T)) = response H R + T` |
| `Derivations/TraceResponse.lean:158` | `exchange` **p** | A | `Algebraic K` |
| `Derivations/TraceResponse.lean:176` | `nonzero_kernel` | B | `∃ v ∈ (z.1 H).patches, ∃ x ∈ v.U, let W := FieldVacuum.shifted v.E v.Γ x H Algebraic W ∧ W ≠ 0 ∧ curvatureRicci W = 0` |

### Transport

The rate in the exchange at `Derivations/Transport.lean:24-27` is free until a clock is fixed. Streaming and the fluid comparison are additional definitions at `Derivations/Transport.lean:148-154` and `Derivations/Transport.lean:252-267`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Transport.lean:28` | `fraction_valid` | A | `0 ≤ fraction r t ∧ fraction r t ≤ 1` |
| `Derivations/Transport.lean:36` | `exchange_flow` | B | `let K := swapMix (fraction r t) J (∀ i, left K i = evolve r t (left J i) (right J i)) ∧ (∀ i, right K i = evolve r t (right J i) (left J i)) ∧ energy E …` |
| `Derivations/Transport.lean:53` | `semigroup` | A | `evolve r 0 a b = a ∧ evolve r t (evolve r s a b) (evolve r s b a) = evolve r (s+t) a b` |
| `Derivations/Transport.lean:60` | `generator` | A | `HasDerivAt (fun s => evolve r s a b) (collision r (evolve r t a b) (evolve r t b a)) t` |
| `Derivations/Transport.lean:70` | `collision_equation` | B | `let a := fun s => left (swapMix (fraction r s) J) i let b := fun s => right (swapMix (fraction r s) J) i HasDerivAt a (collision r (a t) (b t)) t ∧ …` |
| `Derivations/Transport.lean:88` | `clock_unique` | A | `∃! r : ℝ, 0 < r ∧ s = fraction r` |
| `Derivations/Transport.lean:118` | `relaxation` | A | `HasDerivAt (fun s => relax r s p g i) (collision r (relax r t p g i) (g i)) t` |
| `Derivations/Transport.lean:128` | `gibbs_relaxation` | B | `let g := table ((z.2 H).family b) e g = gibbs b.val (levels e) ∧ Prob (relax r t p g) ∧ KL (relax r t p g) g ≤ decay r t * KL p g ∧ (p ≠ g → cost b.val …` |
| `Derivations/Transport.lean:155` | `time` **p** | A | `deriv (fun s => packet γ d k s y) t = -γ * decay γ t * (Real.cos (y*k) + d*Real.sin (y*k)) / 2` |
| `Derivations/Transport.lean:160` | `space` **p** | A | `deriv (packet γ d k t) y = decay γ t * (-Real.sin (y*k)*k + d*(Real.cos (y*k)*k)) / 2` |
| `Derivations/Transport.lean:167` | `solution` **p** | B | `stream r c ε (packet γ d k) (packet γ (-d) k)` |
| `Derivations/Transport.lean:182` | `slow_branch` | B | `let γ := rate r c k ε let d := contrast r c k ε stream r c ε (packet γ d k) (packet γ (-d) k) ∧ stream r (-c) ε (packet γ (-d) k) (packet γ d k)` |
| `Derivations/Transport.lean:208` | `shear_limit` | B | `Tendsto (fun ε => packet (rate r c k ε) (contrast r c k ε) k t y + packet (rate r c k ε) (-contrast r c k ε) k t y) (𝓝 0) (𝓝 (shear (viscosity r c) k t y))` |
| `Derivations/Transport.lean:236` | `shear_equation` | B | `deriv (fun s => shear ν k s y) t = ν * deriv (deriv (shear ν k t)) y` |
| `Derivations/Transport.lean:269` | `shear_solution` | B | `NavierStokes ν (velocity ν k) (fun _ _ => 0)` |
| `Derivations/Transport.lean:283` | `kinetic_limit` | B | `∃! r : ℝ, 0 < r ∧ s = fraction r ∧ (∀ {ι : Type} [Fintype ι] (J : ι × ι → ℝ) (i : ι) (t : ℝ), let a := fun u => left (swapMix (s u) J) i let b := fun u …` |
| `Derivations/Transport.lean:310` | `viscosity_range` | B | `∃ r : ℝ, 0 < r ∧ viscosity r c = ν` |

### VacuumWave

The shear, frame and patch at `Derivations/VacuumWave.lean:39-64` give an explicit family. Curvature and retention are proved for this family, including the contrasting profiles at `Derivations/VacuumWave.lean:326-327`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/VacuumWave.lean:35` | `phase_ray` **p** | A | `phase ray = 0` |
| `Derivations/VacuumWave.lean:36` | `lower` **p** | A | `sign i * ray i = -l i` |
| `Derivations/VacuumWave.lean:40` | `cancel` **p** | A | `shear (-f) (shear f v) = v` |
| `Derivations/VacuumWave.lean:66` | `axes` **p** | A | `axis (frame w) i = fun p => unit i + (height w p * l i) • ray` |
| `Derivations/VacuumWave.lean:69` | `coframe` **p** | A | `(frame w p).symm.toContinuousLinearMap = ContinuousLinearMap.id ℝ Point + (-height w p) • phase.smulRight ray` |
| `Derivations/VacuumWave.lean:76` | `smooth` **p** | A | `ContDiff ℝ 2 (height w)` |
| `Derivations/VacuumWave.lean:82` | `valid` **p** | A | `regular (patch w)` |
| `Derivations/VacuumWave.lean:95` | `phase_axis` **p** | A | `phase (axis (frame w) i p) = l i` |
| `Derivations/VacuumWave.lean:98` | `x_axis` **p** | A | `axis (frame w) i p 1 = X i` |
| `Derivations/VacuumWave.lean:101` | `y_axis` **p** | A | `axis (frame w) i p 2 = Y i` |
| `Derivations/VacuumWave.lean:104` | `dA` **p** | A | `HasFDerivAt (fun q => w.A (phase q)) (deriv w.A (phase p) • phase) p` |
| `Derivations/VacuumWave.lean:108` | `dB` **p** | A | `HasFDerivAt (fun q => w.B (phase q)) (deriv w.B (phase p) • phase) p` |
| `Derivations/VacuumWave.lean:119` | `height_d` **p** | A | `fderiv ℝ (height w) p (axis (frame w) i p) = grad w p i + l i * rate w p` |
| `Derivations/VacuumWave.lean:133` | `axis_d` **p** | A | `fderiv ℝ (axis (frame w) j) p (axis (frame w) i p) = (l j * (grad w p i + l i * rate w p)) • ray` |
| `Derivations/VacuumWave.lean:140` | `bracket_eq` **p** | A | `bracket (frame w) p i j a = (l i * grad w p j - l j * grad w p i) * l a` |
| `Derivations/VacuumWave.lean:149` | `connection` **p** | A | `levi (frame w) = Γ w` |
| `Derivations/VacuumWave.lean:161` | `grad_d` **p** | A | `DifferentiableAt ℝ (fun q => grad w q j) p ∧ fderiv ℝ (fun q => grad w q j) p (axis (frame w) i p) = hessian w p i j + l i * changeGrad w p j` |
| `Derivations/VacuumWave.lean:176` | `along_Γ` **p** | A | `along (frame w) i (fun q => Γ w q j b a) p = l j * (l a * (hessian w p i b + l i * changeGrad w p b) - l b * (hessian w p i a + l i * changeGrad w p a))` |
| `Derivations/VacuumWave.lean:185` | `quadratic` **p** | A | `∑ k, sign k * (Γ w p j b k * Γ w p i k a - Γ w p i b k * Γ w p j k a - bracket (frame w) p i j k * Γ w p k b a) = 0` |
| `Derivations/VacuumWave.lean:199` | `tidal` | B | `curvature (patch w).E (patch w).Γ p a b i j = -w.A (phase p) * (blade X a b * blade X i j - blade Y a b * blade Y i j) - w.B (phase p) * (blade X a b * …` |
| `Derivations/VacuumWave.lean:209` | `ricci` | B | `curvatureRicci (curvature (patch w).E (patch w).Γ p) a b = 0` |
| `Derivations/VacuumWave.lean:219` | `metric` | B | `ObserverMetric.metric (patch w).E p v z = ObserverMetric.η v z + 2 * height w p * phase v * phase z` |
| `Derivations/VacuumWave.lean:227` | `propagation` | B | `ObserverMetric.metric (patch w).E p ray ray = 0 ∧ (patch w).E (p + s • ray) = (patch w).E p ∧ (patch w).Γ (p + s • ray) = (patch w).Γ p ∧ curvature …` |
| `Derivations/VacuumWave.lean:249` | `retained` | B | `patch w ∈ (y.2.1 0).patches` |
| `Derivations/VacuumWave.lean:258` | `phase_line` **p** | A | `phase (line t) = t` |
| `Derivations/VacuumWave.lean:263` | `clock` | B | `(patch w).E (line t) = ContinuousLinearEquiv.refl ℝ Point ∧ (patch w).Γ (line t) = 0 ∧ HasDerivAt line (axis (patch w).E 0 (line t)) t ∧ …` |
| `Derivations/VacuumWave.lean:283` | `read` | B | `curvature (patch w).E (patch w).Γ (line t) 0 1 0 1 = -w.A t ∧ curvature (patch w).E (patch w).Γ (line t) 0 1 0 2 = -w.B t` |
| `Derivations/VacuumWave.lean:292` | `zero_event` **p** | A | `(patch w).E p = ContinuousLinearEquiv.refl ℝ Point ∧ (patch w).Γ p = 0 ∧ curvature (patch w).E (patch w).Γ p = 0` |
| `Derivations/VacuumWave.lean:311` | `slopes` | B | `∃ v ∈ (y.2.1 0).patches, v.U = Set.univ ∧ v.E 0 = ContinuousLinearEquiv.refl ℝ Point ∧ v.Γ 0 = 0 ∧ curvature v.E v.Γ 0 = 0 ∧ HasDerivAt (fun t => …` |
| `Derivations/VacuumWave.lean:331` | `branching` | B | `∃ v ∈ (y.2.1 0).patches, ∃ q ∈ (y.2.1 0).patches, v.U = Set.univ ∧ q.U = Set.univ ∧ (∀ p, phase p ≤ 0 → v.E p = q.E p ∧ v.Γ p = q.Γ p ∧ curvature v.E …` |

### WaveSymbol

The selected axis at `Derivations/WaveSymbol.lean:26` and profiles at `Derivations/WaveSymbol.lean:136-139` realise the abstract symbol and its derivative in the vacuum wave family.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/WaveSymbol.lean:28` | `components` **p** | A | `l = cov` |
| `Derivations/WaveSymbol.lean:32` | `amp` **p** | A | `amplitudes r s i j = r * (X i * X j - Y i * Y j) + s * (X i * Y j + Y i * X j)` |
| `Derivations/WaveSymbol.lean:36` | `expand` **p** | A | `polar cov (amplitudes r s) a b i j = r * (blade X a b * blade X i j - blade Y a b * blade Y i j) + s * (blade X a b * blade Y i j + blade Y a b * blade …` |
| `Derivations/WaveSymbol.lean:42` | `mode_free` **p** | A | `Mode cov (polar cov (amplitudes r s))` |
| `Derivations/WaveSymbol.lean:48` | `value` | B | `curvature (patch w).E (patch w).Γ p = polar cov (amplitudes (-w.A (phase p)) (-w.B (phase p)))` |
| `Derivations/WaveSymbol.lean:55` | `mode` | B | `Mode cov (curvature (patch w).E (patch w).Γ p)` |
| `Derivations/WaveSymbol.lean:59` | `dvalue` **p** | A | `along (patch w).E e (fun q => curvature (patch w).E (patch w).Γ q a b i j) p = cov e * polar cov (amplitudes (-deriv w.A (phase p)) (-deriv w.B (phase …` |
| `Derivations/WaveSymbol.lean:76` | `fixed` **p** | A | `spin w p e U a b = 0` |
| `Derivations/WaveSymbol.lean:85` | `correction` **p** | A | `∑ m, sign m * ((patch w).Γ p e a m * curvature (patch w).E (patch w).Γ p m b i j + (patch w).Γ p e b m * curvature (patch w).E (patch w).Γ p a m i j + …` |
| `Derivations/WaveSymbol.lean:112` | `smooth` | A | `DifferentiableAt ℝ (fun q => curvature (patch w).E (patch w).Γ q a b i j) p` |
| `Derivations/WaveSymbol.lean:120` | `derivative` | B | `Mode cov (rate w p) ∧ ∀ e, CurvatureJet.jet (patch w).E (patch w).Γ p e = cov e • rate w p` |
| `Derivations/WaveSymbol.lean:128` | `bianchi` | B | `CurvatureTransport.defect (CurvatureJet.jet (patch w).E (patch w).Γ p) e i j a b = 0` |
| `Derivations/WaveSymbol.lean:140` | `coeff` **p** | A | `K = polar cov (amplitudes (K 0 1 0 1) (K 0 1 0 2))` |
| `Derivations/WaveSymbol.lean:146` | `realize` | B | `∃ f : Pulse, patch f ∈ (y.2.1 0).patches ∧ ∀ p, curvature (patch f).E (patch f).Γ p = K + phase p • N ∧ ∀ e, CurvatureJet.jet (patch f).E (patch f).Γ p …` |
| `Derivations/WaveSymbol.lean:170` | `range` | B | `Mode cov K ∧ Mode cov N ↔ ∃ f : Pulse, patch f ∈ (y.2.1 0).patches ∧ (patch f).E 0 = ContinuousLinearEquiv.refl ℝ Point ∧ (patch f).Γ 0 = 0 ∧ curvature …` |

### Waves

Commutation of the finite operators is algebraic. The wave operator at `Derivations/Waves.lean:58` and pure current at `Derivations/Waves.lean:92` are definitions. The wave theorem assumes the Maxwell condition at `Derivations/Waves.lean:60`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Waves.lean:21` | `delta_sub` **p** | A | `dt (f-g) = dt f - dt g` |
| `Derivations/Waves.lean:27` | `delta_smul` **p** | A | `dt (a • f) = a • dt f` |
| `Derivations/Waves.lean:33` | `time_space` | A | `dt (dx k f) = dx k (dt f)` |
| `Derivations/Waves.lean:40` | `time_curl` | A | `dot (curl V) = curl (dot V)` |
| `Derivations/Waves.lean:44` | `time_sub` **p** | A | `dot (V-W) = dot V - dot W` |
| `Derivations/Waves.lean:47` | `curl_sub` **p** | A | `curl (V-W) = curl V - curl W` |
| `Derivations/Waves.lean:60` | `waves` | B | `waveOp E = -dot q.2 ∧ waveOp B = curl q.2` |
| `Derivations/Waves.lean:77` | `radiation` | B | `∃! y : Source × Vector × Vector, records M y.1 ∧ maxwell y.1 y.2 ∧ waveOp y.2.1 = -dot y.1.2 ∧ waveOp y.2.2 = curl y.1.2` |
| `Derivations/Waves.lean:94` | `pure_iff` | B | `(∃ q Z, records (pureCurrent u) q ∧ solves q Z) ↔ u = 0` |
| `Derivations/Waves.lean:110` | `feedback` | A | `V * T r z = 0 ↔ V = 0` |

### Weights

Pattern weights at `Derivations/Weights.lean:23-26` and duplicated contexts at `Derivations/Weights.lean:66-68` separate neutrality from bare existence. Substituting the alternative test in the run uses `Derivations/Weights.lean:118-141`.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/Weights.lean:27` | `given_iff` | A | `Given S w ↔ ∀ a b, S.CI a → S.CI b → ∀ T : Fin n → Question S, w (answers a T) = w (answers b T)` |
| `Derivations/Weights.lean:34` | `carried` | A | `∃ W : {a // S.CI a} → (Fin n → Question S) → ℝ, ∀ a (ha : S.CI a) T, W ⟨a,ha⟩ T = w (answers a T)` |
| `Derivations/Weights.lean:41` | `both` | A | `∃ T : Fin n → Question S, answers a T = f ∧ answers b T = g` |
| `Derivations/Weights.lean:51` | `constant` | A | `p f = q g` |
| `Derivations/Weights.lean:61` | `alone` | A | `Given S w` |
| `Derivations/Weights.lean:69` | `twice_run` | B | `run (twice S) y ↔ run S y` |
| `Derivations/Weights.lean:83` | `unmarked` | A | `w (answers x fun i => plain S (T i)) = w (answers y fun i => plain S (T i))` |
| `Derivations/Weights.lean:90` | `two_iff` | A | `Given S w ↔ ∀ f g, w f = w g` |
| `Derivations/Weights.lean:96` | `twice_iff` | A | `Given (twice S) w ↔ ∀ f g, w f = w g` |
| `Derivations/Weights.lean:102` | `every_iff` | A | `(∀ (L : Type u) (G : Type v) (S : Consequence L G), Given S w) ↔ ∀ f g, w f = w g` |
| `Derivations/Weights.lean:109` | `balanced_iff` | A | `(∑ f, w f) = 1 ∧ (∀ f g, w f = w g) ↔ Score.Balanced w` |
| `Derivations/Weights.lean:142` | `live` | A | `S.MU` |
| `Derivations/Weights.lean:163` | `complete` | B | `runWith S Q y ↔ S.MU ∧ y = (values, determinedLaw)` |
| `Derivations/Weights.lean:177` | `twice_complete` | B | `runWith S (fun _ => Given (twice S)) y ↔ S.MU ∧ y = (values, determinedLaw)` |
| `Derivations/Weights.lean:182` | `own_complete` | B | `runWith S (fun _ => Given S) y ↔ S.MU ∧ y = (values, determinedLaw)` |
| `Derivations/Weights.lean:188` | `every_complete` | B | `runWith S (fun _ w => ∀ (L : Type u) (G : Type v) (S : Consequence L G), Given S w) y ↔ S.MU ∧ y = (values, determinedLaw)` |

### YangMills

The homogeneous frame, bracket, magnetic field and vacuum test at `Derivations/YangMills.lean:21-37` fix the sector. The resulting cubic has a genuine static classification.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations/YangMills.lean:38` | `actual` | B | `spin = frame (1/2)` |
| `Derivations/YangMills.lean:45` | `special` | A | `(spin i)ᴴ = -spin i ∧ (spin i).trace = 0` |
| `Derivations/YangMills.lean:53` | `cyclic` **p** | A | `bracket (clifford (i+1)) (clifford (i+2)) = (2:ℂ) • clifford i` |
| `Derivations/YangMills.lean:60` | `cross_frame` | A | `cross (frame a) (frame b) i = (2*a*b) • clifford i` |
| `Derivations/YangMills.lean:68` | `curvature` | B | `magnetic (frame a) = frame (2*a*(a-1))` |
| `Derivations/YangMills.lean:74` | `curl_frame` | B | `covCurl (frame a) (frame b) = frame ((4*a-2)*b)` |
| `Derivations/YangMills.lean:80` | `frame_zero` **p** | A | `frame a = 0 ↔ a = 0` |
| `Derivations/YangMills.lean:87` | `constraint` | B | `gauss (frame a) (frame v) = 0` |
| `Derivations/YangMills.lean:93` | `reduction` | B | `vacuum (frame a) (frame v) (frame w) ↔ w + 4*a*(a-1)*(2*a-1) = 0` |
| `Derivations/YangMills.lean:100` | `static` | B | `vacuum (frame a) 0 0 ↔ a = 0 ∨ a = 1 ∨ a = 1/2` |
| `Derivations/YangMills.lean:109` | `distinguished` | B | `vacuum (frame a) 0 0 ∧ magnetic (frame a) ≠ 0 ↔ frame a = spin` |
| `Derivations/YangMills.lean:127` | `lap_frame` | A | `lap (frame a) = (-3*a^2) • (1:M)` |
| `Derivations/YangMills.lean:134` | `unit_probe` | B | `-lap spin + (μ+quartic) • (1:M) = 0 ↔ μ+quartic = -3/4` |

### Derivations (index)

The index collects consequences from `Derivations.lean:58-220`. The five comparisons in `Derivations.lean:271-296` explicitly select extra data.

| Declaration | Name | Role | Result excerpt |
| --- | --- | --- | --- |
| `Derivations.lean:224` | `derivedFromRun` | B | `Derived y.2` |
| `Derivations.lean:253` | `equationsFromInference` | B | `S.MU ↔ ∃! y, Entailment.run S y ∧ Derived y.2` |
| `Derivations.lean:264` | `fromTrue` | B | `∃! y, Entailment.run Corollaries.implication y ∧ Derived y.2` |
| `Derivations.lean:299` | `conditional` | B | `Conditional` |
