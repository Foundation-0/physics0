# Exact-rational thermodynamic-limit energy enclosures for two frustrated spin-1/2 systems

30 December 2026

**Result.** Fourteen pairs of rational numbers enclose the ground energy per spin of the specified infinite systems. The triangular lower bounds improve the publicly posted seven-site analytical curve at all five positive couplings, including after allowing for a stronger interpolation from the unfrustrated point.

On Shastry-Sutherland (SS) the new direct certificates beat the strongest comparison line located at $g=0.80, 0.85, 1$. The margin at $0.80$ is only $0.00006324$ per spin and is fragile (see the F3 disclosure below). The search does not establish worldwide priority. The tally is five N2, three N1 and six N0, all search-relative labels.

**Continuous windows.** The same certificates bound every coupling in two intervals. With the interpolation rule below, the enclosure width is less than **0.0511831** throughout $0.76\le g\le 0.82$, and less than **0.0872447** throughout $0.06\le q\le 0.16$. These are energy statements. They do not determine the presence of a spin liquid, its symmetry, excitation gap, or phase boundaries.

## 1. Theorem and comparison

Use $\mathbf S=\boldsymbol\sigma/2$. Count each undirected bond once. Divide the total ground energy by the number of spins. Write $X,D$ for the SS square and orthogonal-dimer exchange sums and $Y,Z$ for the triangular first and second shells. The Hamiltonians are $gX+D$ and $Y+qZ$, respectively.

The thermodynamic limit (TL) is taken through boxes with boundary-to-volume ratio tending to zero, with compatible periods when using periodic boundary conditions.

**Theorem 1.** At each parameter below, $L\le e_0\le U$, with exact endpoints in the linked JSON and the [fraction transcript](verification.txt). The lower decimals in the tables are exact. Upper decimals are rounded **toward positive infinity** to nine places. Comparators and widths are rounded to nearest for orientation, with exact ties (the width at $27/40$) rounded half up.

The integer pair in a JSON fraction is numerator then positive denominator.

The [search ledger](PRIOR_ART.md) gives the sources, units, scopes and comparison calculations.

The labels refer only to lower endpoints. **N0** covers the exact control and equal or stronger prior results, including conservative implied bounds. **N1** marks a first direct exact-rational TL number located at that coupling, with a weaker prior implication. **N2** marks strict improvement over an explicit earlier result for the same Hamiltonian. These are search-relative labels.

No priority is claimed for the variational endpoints or for the method.

### Shastry-Sutherland, dimer exchange one

| $g$ and certificate | $L$ | $U$ rounded up | Width | Prior implication | Tag |
|---:|---:|---:|---:|---:|:---:|
| [1/2](certificates/ss_1_2.json) | -0.3750000 | -0.375000000 | 0 | -0.3750000 | N0 |
| [27/40](certificates/ss_27_40.json) | -0.3987845 | -0.375000000 | 0.023785 | -0.3870747 | N0 |
| [7/10](certificates/ss_7_10.json) | -0.4117097 | -0.375000000 | 0.036710 | -0.4039129 | N0 |
| [3/4](certificates/ss_3_4.json) | -0.4403443 | -0.394385278 | 0.045959 | -0.4375894 | N0 |
| [39/50](certificates/ss_39_50.json) | -0.4583348 | -0.410865369 | 0.047469 | -0.4577953 | N0 |
| [4/5](certificates/ss_4_5.json) | -0.4712026 | -0.421906014 | 0.049297 | -0.4712658 | N1 |
| [17/20](certificates/ss_17_20.json) | -0.5035684 | -0.449658846 | 0.053910 | -0.5049423 | N1 |
| [1](certificates/ss_1_1.json) | -0.6048534 | -0.533781524 | 0.071072 | -0.6059716 | N1 |

The comparison line is $-3/8-0.6735290\max(0,g-0.657072465)$. It combines a conditional TL dimer result with a posted square-lattice certificate by splitting off the excess square exchange; both sources are listed in [PRIOR_ART.md](PRIOR_ART.md). Neither input is needed for Theorem 1. The classification at $0.78$ is sensitive to the dimer threshold. The less aggressive $0.655062$ anchor gives $-0.459149366$ there.

Our stand-alone answer beats that line and falls short of the conditional one.

The N1 tag at $g=4/5$ ($0.80$) is fragile. The margin over the stronger comparison line is $+6.324\times10^{-5}$ per spin, and the line rests on unrefereed inputs. The tag reverts to N0 if a rigorous dimer-phase anchor exceeds $0.6571664$, or if a rigorous square-lattice TL lower bound exceeds $-0.6730865$ per spin. Both thresholds are physically attainable.

The SS improvement from $0.80$ to $1$ extends between the sampled points because the comparison is affine there.

### Triangular lattice, first-shell exchange one

| $q$ and certificate | $L$ | $U$ rounded up | Width | Prior with interpolation | Tag |
|---:|---:|---:|---:|---:|:---:|
| [0](certificates/tri_0_1.json) | -0.5862295 | -0.481852706 | 0.104377 | -0.5684400 | N0 |
| [3/50](certificates/tri_3_50.json) | -0.5623426 | -0.475097955 | 0.087245 | -0.5749163 | N2 |
| [1/10](certificates/tri_1_10.json) | -0.5517897 | -0.471342850 | 0.080447 | -0.5792339 | N2 |
| [1/8](certificates/tri_1_8.json) | -0.5474462 | -0.469301376 | 0.078145 | -0.5819324 | N2 |
| [3/20](certificates/tri_3_20.json) | -0.5441961 | -0.467495167 | 0.076701 | -0.5846987 | N2 |
| [1/5](certificates/tri_1_5.json) | -0.5435389 | -0.464587580 | 0.078951 | -0.6000000 | N2 |

The prior column joins the posted NN result to the tangent of Su's exact curve, then follows that curve; sources are in [PRIOR_ART.md](PRIOR_ART.md). At $1/8$ the direct analytical number is $-(39+3\sqrt{141})/128$. The improvement over the stronger interpolated comparator ranges from $+0.0126$ to $+0.0565$ per spin across the five positive couplings.

Even the largest value of the entire comparison, $-0.568440$, is strictly below the lowest endpoint we obtain on $[0.06,0.20]$ by adjacent chords, which proves strict improvement there without any rounded radical comparisons.

The N2 tags are search-relative. The comparator is a seven-site analytical cluster curve posted as a preprint and data deposit, not a peer-reviewed numerical cluster record. At $q=0$, where competing numerical bounds exist, the same pipeline is N0: it sits $0.0178$ per spin below the posted anchor $-0.568440$.

The N2 tags therefore mainly reflect the absence of competing larger-cluster numerical bounds at $q>0$, and they survive any future improvement of the $q=0$ lower bound propagated through concavity. Any located TL lower bound at least $L$ at a given $q>0$ demotes that point to N0. At zero even the earlier 18-site rational enclosure is tighter on both sides.

### Numerical context

| System | Reported energy per spin | Interpretation |
|---|---|---|
| SS $g=0.5$ | -0.375 | Exact singlet reference. Dimer-basis QMC covers thermodynamics in this regime; its auxiliary sign-modified system must be distinguished. |
| SS $g=0.80$ | -0.44837(30) and -0.4481(3) | Cylinder DMRG and combined variational extrapolation, Table V of arXiv:2501.00096. The $6\times6$ torus ED value is -0.4517531. |
| Triangular $q=0$ | -0.551(2), -0.5458(1), -0.55168(2) | DMRG and historical Green-function QMC comparison (arXiv:1601.06018), then a recent variance and size extrapolation (arXiv:2602.02665). |
| Triangular $q=1/8$ | -0.51235(20) and -0.5126(5) | VMC with Lanczos steps and variance extrapolation, and DMRG, Table IV of PRB 93, 144411. The $6\times6$ torus ED value is -0.515564. |

These estimates lie inside the corresponding windows. Missing grid points were left unfilled where a comparable published energy was unavailable. Frustration makes sign-free QMC difficult. The finite-product upper bounds lose intertile correlations and are substantially above the best estimates.

## 2. Local operators and the plane identity

Let $P_{ij}$ exchange two spins. The triplet and singlet have swap eigenvalues $+1,-1$ and exchange eigenvalues $1/4,-3/4$, hence

$$\mathbf S_i\cdot\mathbf S_j=P_{ij}/2-I/4.$$

For a matching $t$ of one or two disjoint pairs set $P_t=\prod_{ij\in t}P_{ij}$. These operators are real symmetric and commute with all common spin rotations and with bit complementation. The only counterterms used are single swaps and products of two disjoint swaps. No oriented chiral or three-site terms are assumed to cancel.

Each file specifies $d=10^7$, a scalar integer $c$, and one or two patches. On patch $a$ put

$$A_a=\sum_t w_{a,t}P_t,\qquad A_a\succeq f_a I,\qquad L=(c+\sum_a f_a)/d.$$

The fields are *denominator*, *identity*, *terms*, *floor* and *e_lb*. Each term gives a coefficient and a representative matching. Expand under the entire listed spatial group, with each distinct image taken **once** at that coefficient. Patches have independent floor tests. Cancellation can take place between the patches.

### Geometry and symmetries

- SS coordinates are integral, with translations $2\mathbb Z^2$, four sites per cell. For each lower-left corner $(x,y)$, include the positive horizontal and vertical edges. If both coordinates are even add $(x,y)(x+1,y+1)$. If both are odd add $(x+1,y)(x,y+1)$. Every site of equal coordinate parity belongs to exactly one first-type dimer, every site of opposite parity to exactly one second-type dimer.

- There are eight edges and two dimers per cell.

- SS patch A has the 14 sites of $\{0,1,2,3\}^2$ except $(0,3),(3,0)$. Its commuting reflections are $(y,x)$ and $(3-y,3-x)$. Patch B has the 12 sites of $\{1,2,3,4\}\times\{0,1,2,3\}$ with the four corners deleted. Its reduction uses the half turn $(5-x,3-y)$. Only A is needed at the control.

- The triangular basis vectors have unit length and angle $60^\circ$. The squared length is $x^2+xy+y^2$. One copy of each first-shell bond starts at every site in directions $(1,0),(0,1),(1,-1)$. Second-shell directions are $(1,1),(2,-1),(1,-2)$. There is one site per cell. The 14-site support has rows $y=-2,-1,0,1,2$, with inclusive $x$-ranges $[1,2],[0,2],[-1,2],[-1,1],[-1,0]$.

- The commuting reflections are $(x+y,-y)$ and $(1-x-y,y)$.

The triangular support and the use of commuting reflections follow an earlier local NN calculation. The present exchange weights and the operator matrices were generated afresh for this grid. The full plane averaging group is larger than the group used to reduce a patch. In both cases take the swap of coordinates $F$ and all powers of a rotation $R$, with and without $F$ on the right.

For SS use $R(x,y)=(2-y,1+x)$, a quarter turn about an empty square center. It sends an even-even filled square to an odd-odd one with the other diagonal, and conversely. Reflection $F$ preserves both types. These transformations normalize the translations. Modulo even translations there are eight elements, including the glide actions.

The horizontal edge starting at the origin has eight distinct images modulo translation, four horizontal and four vertical. The diagonal has two. Thus each family is transitive. For the triangle use $R(x,y)=(-y,x+y)$. The twelve actions preserve the length form and cycle through the three undirected directions in each shell.

### Equal weights and zero gauges

Let $m$ be the number of sites per translation cell, $G$ the above list of actions modulo translations and $N_c=N/m$. On a compatible square torus large enough for injective embeddings, write

$${\cal A}(A)=\frac1{N_c|G|}\sum_{r\in T}\sum_{u\in G} U_{r,u}(A).$$

Here $T$ runs over cell shifts modulo the torus, and $U_{r,u}$ embeds an operator at the indicated sites, acting as identity elsewhere. Each plane orbit of matchings has a canonical key. For each orientation subtract the coordinate minima rounded down to translation periods, sort endpoints within pairs and then pairs within the matching, and take the least such result.

Adding any allowed translation leaves the list unchanged, and composing with a space-group action permutes the list up to translations. Conversely, equal keys exhibit explicit congruent placements. Crucially the key retains which endpoints are paired.

Consequently the average of $P_t$ is identical throughout any key. This follows by reindexing the finite group sum, including when a matching has a stabilizer. For a physical family having $\rho N$ bonds that common average is $\sum_{\rm family}P_{ij}/(\rho N)$. Each bond occurs equally often by transitivity and the coefficients of this average sum to one.

The verifier totals the **expanded** integer coefficients by key. In units of $d$ the exact required totals are:

| Lattice | First family | Second family | $c/d$ | Every other key |
|---|---:|---:|---:|---:|
| SS | $g$ | $1/4$ | $-g/2-1/8$ | 0 |
| Triangular | $3/2$ | $3q/2$ | $-3(1+q)/4$ | 0 |

Indeed the target swap weight is $\rho J/2$ and the scalar is $-\rho J/4$ per family. All redistributions of a fixed total are sums of differences with one reference placement. The extra long-range single swaps and every double-swap class have sum zero. Their averaged operators vanish as whole operators, including any identity or lower-body parts. Thus, with the **per-site** convention used in the files,

$$\frac{H_N}{N}-LI=\frac1d\sum_a {\cal A}(A_a-f_aI)\succeq0.$$

No additional cell-size factor belongs in $L$. For example at $g=4/5$, $c=-5250000$ and $f_A=226204$, $f_B=311770$, giving $-4712026/10^7$. At $q=1/8$ the corresponding integers are $-8437500, 2963038$, giving $-5474462/10^7$.

The periodic replay independently works modulo 6 and 8. It checks injectivity for every orientation, accumulates actual labeled matchings under every shift, multiplies each by $m$, and compares with $d|G|J/2$ on each physical bond and zero elsewhere. It checks the scalar separately.

The physical enumeration uses different directed representatives, including diagonals from every even $x$ in direction $((-1)^y,1)$ for SS. It does not use the plane canonical keys. The general proof above is what extends these finite checks to the TL.

For completeness, all exchange terms have norm at most $3|J|/4$ and bounded range. Removing seams between boxes of linear size $s$ costs $O(N/s)$ in norm, plus an outer boundary and any leftover strips. The decoupled boxes have additive ground energy. Tiling much larger boxes by fixed compatible $s$-boxes and taking first the large-box limit and then $s\to\infty$ squeezes the limsup and liminf together.

Closing the exterior changes only $O(\text{perimeter})$ terms. The same argument applies to vanishing boundary fractions by discarding incomplete cells. This proves existence and boundary independence of the density and transfers the inequalities.

## 3. Why the finite matrix tests suffice

### Spin and spatial reduction

Each swap commutes with the total spin generators. Every eigenspace of any $A_a-f_aI$ therefore carries a representation of $SU(2)$. Choose an irreducible component in that eigenspace and a highest-weight vector of spin $s$. Acting with $S^-$ on a normalized weight $z$ gives squared norm $(s+z)(s-z+1)>0$ while $z>-s$, by $S^+S^-=S^2-(S^z)^2+S^z$. Each step preserves the eigenvalue.

The weights are integral for even site count and half integral for odd count. Hence every eigenvalue occurs at $z=0$ for even count and at both $z=\pm1/2$ for odd count. Restriction is necessary by taking vectors in the sector and sufficient by this ladder argument. Spin flip alone would not prove sufficiency.

All patches here are even. In the middle sector label basis states by masks with half the bits set. The commuting spatial involutions listed above and the full bit complement generate an elementary abelian group. The verifier reconstructs its site actions, checks their XOR multiplication law, and expands every term into a complete orbit. Complementation commutes with permutations.

All character spaces consequently reduce the operator.

For a sign character $\chi$, an orbit with representative $z$ contributes one unnormalized vector $v_z=\sum_{y=hz}\chi(h)|y\rangle$, counting each distinct $y$ once, if its stabilizer has only sign $+1$. Otherwise it contributes none, since a negative stabilizer forces the coefficient at $z$ to vanish. The group action fixes every other coefficient from the representative's coefficient.

Characters are orthogonal by averaging a nontrivial sign. Together they span by the character projections $|H|^{-1}\sum_h\chi(h)U_h$, which sum to identity. The verifier checks the dimension sum too.

To compute row $i$ of a Gram block, apply every matching to representative $z_i$ and look up the signed destination orbit $j$. Multiply the signed sum, with the floor subtracted on the diagonal, by the size of orbit $i$. Equivariance makes this exactly $\langle v_i,(A_a-f_aI)v_j\rangle$. The row multiplier matters because these vectors have different norms. Congruence in this basis preserves positivity.

| Patch | Middle dimension | Block dimensions in verifier order |
|---|---:|---|
| SS A and triangular | 3432 | 460, 408, 418, 430, 428, 440, 450, 398 |
| SS B | 924 | 252, 210, 220, 242 |

### Integer Cholesky and exact LDL^T certificates

The deterministic checking algorithm reconstructs each full integer Gram matrix $M$ and compares its size and digest against the corresponding record. The digest commits to comma-separated base-ten entries, with a newline after each row. **Positivity is recomputed from the entries**. A forged digest cannot certify a matrix.

For a nonsingular test of order $n$, let $b$ be the largest bit length of a diagonal entry, $\ell$ the bit length of $n$, and $K=2^{b+2\ell+12}$. Construct a lower triangular integer matrix $C$ in row order. At $i>j$, round

$$\frac{KM_{ij}-\sum_{k<j}C_{ik}C_{jk}}{C_{jj}}$$

to the nearest integer, breaking ties upward by integer division. At the diagonal take the integer square root rounded down of

$$KM_{ii}-\sum_{k<i}C_{ik}^2-K/4,$$

requiring a strictly positive argument. The square root uses integer Newton iteration. While constructing $C$, compute every exact residual entry $R_{ij}=(KM-CC^\top)_{ij}$. Each off-diagonal absolute value is charged to **both** incident rows. Require $R_{ii}>\sum_{j\ne i}|R_{ij}|$ for every row. Then

$$x^\top R x\ge \sum_i (R_{ii}-\sum_{j\ne i}|R_{ij}|)x_i^2$$

by $2|x_ix_j|\le x_i^2+x_j^2$. This proves $KM=CC^\top+R\succ0$. All rounding choices affect only the chance the witness succeeds. There is no numerical error assumption. All operations use unbounded integers, with no packed arithmetic.

At $g=1/2$ the block can be singular. Use exact rational $LDL^\top$ elimination. For a positive pivot $p$ complete the square and replace the remaining block $B$ by $B-uu^\top/p$. A zero pivot requires an identically zero remaining row by the two-by-two principal minors. Delete that row and column. A negative pivot fails. These steps are equivalences for positive semidefiniteness.

An analytical cross-check uses one triangle per dimer side, with half the dimer coupling. At the control each of its three bonds has weight $1/2$, giving $(S_{\rm triangle}^2-9/4)/4$ and minimum $-3/8$. Each edge belongs to exactly one such triangle, each dimer to two, and there are $N$ triangles. Dimer singlets annihilate the sum of the two edge terms on each triangle and attain the bound.

Interpolating the Hamiltonian with the isolated dimers proves the same energy for $0\le g\le1/2$. The control file embeds the average of two central triangles in A, with spectator sites. In particular its effective support is four spins.

## 4. Variational upper bounds on periodic products

For tile periods $(l_x,l_y)$, the listed sites form a transversal of $\mathbb Z/l_x\times\mathbb Z/l_y$, one actual plane position per residue. They need not form a rectangle. The verifier checks positive integer periods, the area, full residue coverage and even periods for SS. Translate the tile by independent multiples of its periods. These translates partition the plane.

Repeat a single tile vector as a tensor product on sufficiently large compatible tori. A wrap within an isolated small periodic cluster would in general give an incorrect TL energy.

In increasing middle-mask order the first half of the amplitudes is stored. The second half is the reverse of the first because complement maps mask $z$ to $2^n-1-z$. For this nonzero integer vector $\psi$, fixed $S^z$ sets transverse one-site means to zero and complementation sets every longitudinal mean to zero. Thus all intertile exchange expectations factor to zero.

This is exact even if rationalization changes the total spin of the vector.

Write $B=\sum_z\psi_z^2$ and let $z^{ij}$ exchange bits $i,j$. Each bond within one copy contributes its exchange coefficient times

$$\frac{\sum_{z_i=z_j}\psi_z^2+\sum_{z_i\ne z_j}\psi_z(2\psi_{z^{ij}}-\psi_z)}{4B}.$$

This follows immediately from the spin-exchange identity. Each oriented bond is anchored at its first site, with the odd-square diagonal anchored at its lower right. Sum internal bonds and divide by the tile area. This is the rational Rayleigh quotient per spin of the repeated state, valid for every sufficiently large multiple of the periods. The variational principle and boundary independence give $e_0\le U$.

For the first three SS points the tile is the product of singlets on $(0,0)(1,1)$ and $(2,1)(1,2)$ with period two. The other SS files use a $4\times4$ block offset by $(1,0)$. The triangular files use period four in both directions. The [periodic product audit](check_periodic_tiles.py) uses a different bond enumeration and evaluates the swap identity directly on a $12\times12$ periodic product.

It verifies 288 edge and 72 dimer bonds for SS, and 432 bonds in each triangular shell. For example 135 first-shell and 243 second-shell triangular bonds cross tiles. Their zero contributions are included. The exact results match all 14 upper endpoints.

### Corollary for the entire intervals

For either one-parameter Hamiltonian denote adjacent certified parameters by $x_i<x_{i+1}$. If $x=(1-t)x_i+tx_{i+1}$, $0\le t\le1$, use

$$(1-t)L_i+tL_{i+1}\le e_0(x)\le\min_k(\alpha_k+\beta_k x).$$

The left side follows from taking the infimum of affine energies, or by positively combining the two local decompositions. The right side evaluates each **fixed** witness at the desired exchange. Interpolating upper endpoints as a chord would have no such justification. The [trial-line transcript](tile_lines.txt) lists exact rational intercepts and slopes.

Endpoints, grid knots and all line intersections suffice to maximize the width since the width is affine between these breakpoints. The auxiliary audit checks them with fractions using the lower values proved by the main verifier.

| Interval | Maximum width, rounded up | Where attained |
|---|---:|---:|
| SS $[19/25,41/50]$ | 0.0511831 | $41/50$ |
| Triangular $[3/50,4/25]$ | 0.0872447 | $3/50$ |

The exact maxima are $347584614276476837327/6791005779221225000000$ and $1558330156672052411591/17861613819730410000000$ respectively, both confirmed by the independent recheck.

## 5. Independent recheck, boundary suite and mutation suite

A second verifier, [independent_spin_liquids_recheck.py](independent_spin_liquids_recheck.py), shares no code with the main verifier.

It rebuilds both lattices from metric geometry, derives the space group modulo translations by brute force over metric-preserving integer affine maps, checks the plane identity by exact translation-class coefficients, certifies each symmetry block by exact rational $LDL^\top$ pivots with zero-column handling, and recomputes each upper endpoint from the tile amplitudes by literal matrix-vector products.

It uses only the standard library, with no floating point and no bare assertions. It reproduces all 14 $(L,U)$ pairs exactly and confirms both interval width claims. Its transcript is [independent_recheck.txt](independent_recheck.txt).

The [boundary suite](check_boundaries.py) runs 107 adversarial cases against both verifiers: duplicate keys, real and nonfinite tokens, invalid UTF-8, trailing data, excessive nesting, booleans in every integer position, unreduced fractions, wrong couplings, out-of-range and overlapping indices, broken symmetry sets, forged floors and block digests, indefinite matrices up to integer scales of $2^{4096}$, malformed

tiles and a torus imbalance.

All 107 behave as expected, and every rejection raises `ValueError`; no case escapes the error contract. Its transcript is [boundary_audit.txt](boundary_audit.txt).

The [mutation suite](mutate_spin_liquids_lti.py) rejected **896 of 896** cases including duplicate keys, boolean indices, missing and unknown exchanges, zero and negative periods, bad block commitments and a coordinated floor change with a newly computed first-block digest. Direct matrix tests include indefinite inputs with integer scales up to $2^{4096}$, and valid controls.

Some cases test individual routines, others the full certificate path. These are test invocations, not a count of distinct vulnerabilities. They do not prove software infallibility. Its transcript is [mutation_audit.txt](mutation_audit.txt).

## 6. Discovery, soundness and replay

The [optional numerical search](generate_spin_liquids.py) enumerates all pairs and selected four-site matchings of squared diameter at most 10 for SS or 7 for the triangular geometry. Group averages within each plane orbit and independent zero-total differences parameterize the allowed weights. For SS the two supports share these constraints.

The search used 814 SS or 380 triangular variables and sparse maps to the normalized symmetry blocks. It optimized a truncated smooth minimum of low eigenvalues with limited-memory BFGS, reducing the smoothing scale and using neighboring solutions as starting points. A truncated objective and approximate eigenvalues supply no certified endpoint or optimality guarantee.

Group totals were rounded to multiples of four on the $10^7$ grid. Rounding discrepancies were repaired inside each plane orbit before dividing by the local orbit size. For each patch we stepped one integer unit below the floor of the numerical minimum in scaled units. The exact tests alone decide feasibility.

The upper search used a sparse eigensolver in the complement-even middle sector for several open tile shapes and rounded rescaled amplitudes to integers. The archived JSON is the input for reproducibility. Rerunning discovery may change proposals with numerical libraries or hardware. The generator writes a separate `generated/` directory.

For optional rediscovery, run `python3 -B generate_spin_liquids.py` with NumPy and SciPy installed. Only the archived files in `certificates/` are inputs to the main replay.

### Checks against malformed input

- Every JSON object passes through a duplicate-key detector. Real-number tokens and nonfinite constants fail during parsing. Excessive nesting is converted from `RecursionError` to `ValueError`. Exact field sets are enforced at all dictionary levels, including exchange dictionaries and block records.

- All input integers use a strict type check that excludes booleans. Fractions must be reduced with positive denominators. The roster fixes each model and parameter independently of its contents. Site coordinates, permutation actions, matching indices, disjointness, orbit uniqueness, floors and dimensions are checked.

- The main path has no floating-point operations, numerical libraries, packed matrix fields or removable assertion checks. Every failed mathematical condition raises `ValueError`. The auxiliary tile audit consumes the verified files and cross-checks the upper calculation.

### Reproduction

Run from this directory with Python 3.10 or later on Linux; older interpreters fail closed. The code relies on zero-count `Counter` equality, `zip(strict=True)` and `int.bit_count`, all added in Python 3.10. The tested interpreter was 3.14.8. The verifier defaults to four single-threaded worker processes. Use `--jobs 1` for serial replay. Only optional discovery uses numerical packages.

The search was CPU-only with device visibility disabled, one numerical thread per worker and at most four concurrent workers. Observed search worker resident sizes during optimization were about 190 to 225 MiB each. These samples are not a continuous peak trace. The replay sets took about five and a half minutes in total here.

```bash
export CUDA_VISIBLE_DEVICES=""
python3 -I -B verify_spin_liquids_lti.py
python3 -I -B verify_spin_liquids_lti.py --torus-check
python3 -I -B independent_spin_liquids_recheck.py
python3 -I -B mutate_spin_liquids_lti.py
python3 -I -B check_boundaries.py
python3 -I -B check_periodic_tiles.py
sha256sum -c SHA256SUMS
```

Each command using Python was run with `-I -B`, `-I -O -B` and `-I -B -W error`. For each task separately all three exit statuses were zero, stdout compared byte for byte and all three stderr files were empty.

| Retained stdout | Result | SHA-256 |
|---|---|---|
| [verification.txt](verification.txt) | 14 enclosures, 140 blocks | `6dc91d8eb495e4454e7f29c11ff173d746b94c761ca3f24f3cd56ec28482265f` |
| [torus_verification.txt](torus_verification.txt) | Same plus both periodic sizes | `fccb63b9d2a6aab070e54efa22e5c5ccd62723398615a4ecfd814968dbd70f2c` |
| [independent_recheck.txt](independent_recheck.txt) | 14/14 exact match, both windows confirmed | see file |
| [mutation_audit.txt](mutation_audit.txt) | 896 killed, zero survivors | `1e966a08970b8ae3273bc00053cf8aee61e6e8b8bcf60a24ba13bef7d406f750` |
| [tile_lines.txt](tile_lines.txt) | 14 repeated tile energies and two interval maxima | `f234608bdb048036cdea0dfb055c8ee3fa70ad67f2a9557c49d41b3f4f1b9099` |
| [boundary_audit.txt](boundary_audit.txt) | 107 cases, all as expected | see file |

The [manifest](SHA256SUMS) covers the reports, the scripts, the complete certificate roster and the retained outputs. Search records and novelty labels are independent of the energy proof.

### Scope caveats

What is proved: at each of the 14 sampled couplings, $L\le e_0\le U$ for the thermodynamic-limit ground-state energy per spin, and between samples only within the two stated windows, by concavity chords and affine trial lines. No statement is made about phase boundaries, order parameters or gaps. The enclosures are wide, 0.024 to 0.104 per spin; the lower endpoints sit well below numerical estimates of $e_0$.

These are coarse rigorous bounds, not precision estimates. The novelty labels are search-relative, the $g=0.80$ N1 tag is fragile as disclosed above, and several comparators are preprint-server records, data deposits or public repository proposals rather than refereed publications.

Soundness rests on two independently written exact-arithmetic verifiers that agree on all 14 $(L,U)$ pairs; there is no formal proof-assistant check, and the mutation and boundary suites do not prove software infallibility. The optional discovery code is outside the trust base and was not audited for correctness.
