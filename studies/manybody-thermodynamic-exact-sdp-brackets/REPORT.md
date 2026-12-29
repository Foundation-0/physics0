# Rational energy bounds for frustrated magnets and the square Hubbard model

**Computational certificate and comparison with the literature · 29 December 2026**

## Results

The strongest square-lattice lower bound in this calculation is **−0.68968807476 per site**. It uses a positive-vector certificate on a periodic rectangle and a reflection inequality. A separate local proof gives **−0.69509908245** on all sufficiently large square tori. At the frustrated point \(J_2/J_1=1/2\), the local proof gives **−0.53273969**. The kagome and triangular bounds are **−0.46647072** and **−0.59564451**. For the interacting Hubbard model the widest remaining uncertainty is due to the small spatial supports and the variational family. Both free-band brackets have width below \(4\times10^{-9}\).

**Novelty assessment.** All 19 brackets are **N0** in this report. This label covers exact implementations, improvements over basic cluster comparisons and results for which priority is undetermined. There is no claim of an **N1** improvement over the strongest applicable literature comparator or an **N2** methodological discovery. **OBSTRUCTION** below denotes an actual finite-dimensional ceiling, with its scope specified separately for each construction. A gap to an empirical estimate alone does not establish an obstruction.

Every displayed endpoint in the results tables is an **exact terminating rational**. The digits in the reference columns have the different status indicated by their sources. The [fraction table](brackets.tsv) gives the same brackets with integer numerators and denominators, along with the unrounded certified values. The [machine records](receipts.json) retain the local Rayleigh quotients, dual objectives and factor digests. No energy from the literature is an input to the proof. The figure is also available [as a PNG](brackets.png).

![Certified energy intervals with the literature estimates used in the next two tables](brackets.svg)

### Spin systems

Write \(g=J_2/J_1\). All couplings use \(\mathbf S=\boldsymbol\sigma/2\) and \(J_1=1\). Here \(L\) and \(B\) are our lower and upper bounds. For comparison \(r\) is the reference energy as printed, so \(r-L\) and \(L/r\) are exact arithmetic on that particular reference. A ratio above one means the lower endpoint is more negative.

| System | L | B | B − L | Literature lower | r | r − L | L/r | Reference type |
|:---|---:|---:|---:|---:|---:|---:|---:|:---|
| Square | −0.68968807476 | −0.624399842993 | 0.065288231767 | −0.678874405 | −0.669437 | 0.02025107476 | 17242201869/16735925000 | QMC 1997 |
| Square, g = 0.25 | −0.60367716 | −0.531513327385 | 0.072163832615 | n/a | −0.573076 | 0.03060116 | 15091929/14326900 | iPEPS |
| Square, g = 0.45 | −0.54064637 | −0.47833972006 | 0.06230664994 | −0.521091* | −0.508976 | 0.03167037 | 54064637/50897600 | iPEPS |
| Square, g = 0.50 | −0.53273969 | −0.469097309363 | 0.063642380637 | −0.510813* | −0.4968 | 0.03593969 | 53273969/49680000 | DMRG cylinder |
| Square, g = 0.55 | −0.52281282 | −0.460313810739 | 0.062499009261 | −0.504854* | −0.4863 | 0.03651282 | 8713547/8105000 | DMRG cylinder |
| Square, g = 0.60 | −0.5291981 | −0.452088339239 | 0.077109760761 | −0.505984* | −0.47604 | 0.0531581 | 5291981/4760400 | neural, 10×10 |
| Square, g = 1 | −0.76457046 | −0.616046778645 | 0.148523681355 | −0.717637* | −0.69636 | 0.06821046 | 12742841/11606000 | neural, 10×10 |
| Kagome | −0.46647072 | −0.41772246119 | 0.04874825881 | −0.454976 | −0.4386 | 0.02787072 | 485907/456875 | DMRG |
| Triangular | −0.59564451 | −0.481852706824 | 0.113791803176 | −0.68634 | −0.5503 | 0.04534451 | 59564451/55030000 | DMRG |

The starred lower entries are numerical SDP results on **10×10 tori**. They are shown for scale. In particular, no bulk inference from them is made above \(g=1/2\). At \(1/4\) no exactly matching infinite-lattice SDP table entry was identified. The square comparison uses a December preprint. For kagome and triangular the table uses refereed results. More recent preprints report stronger lower bounds of \(-7588503/16777216\) and \(-584281/10^6\), respectively. The exact shortfalls of the present bounds to these two figures and to the square preprint are \(46647072/10^8-7588503/16777216\), \(0.01136351\) and \(0.01081366976\). The source notes below give the table locations and the distinction between finite and infinite lattices.

The results at the six requested frustrated couplings also give a rigorous interpolation. On any interval with endpoints \(g_i,g_{i+1}\) in the table, set \(t=(g-g_i)/(g_{i+1}-g_i)\). The infimum of affine expectation values is concave, so \((1-t)L_i+tL_{i+1}\) is a lower bound throughout. One may also evaluate each fixed variational tile at intermediate \(g\) and take the smallest expectation. This says nothing by itself about phase boundaries or the existence of a spin liquid.

### Hubbard model

The convention is \(t=1\), two spin species, no next-neighbor hopping and **unshifted** interaction \(U n_{\uparrow}n_{\downarrow}\). The table reports the canonical energy. The published lower column is Han's thermodynamic bootstrap at \(K=7\). The free rows use the rounded band integrals as reference. Those printed numbers have less precision than the enclosures here. In particular a negative \(r-L\) of order \(10^{-7}\) is a rounding effect.

| U | n | L | B | B − L | Published lower | r | r − L | L/r | Trial |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| 0 | 1 | −1.62113893952 | −1.621138935793 | 0.000000003727 | n/a | −1.621139 | −0.00000006048 | 5066059186/5066059375 | sea |
| 0 | 7/8 | −1.607770096322 | −1.607770092626 | 0.000000003696 | n/a | −1.607770 | 0.000000096322 | 803885048161/803885000000 | sea |
| 2 | 1 | −1.40808482964 | −1.121138935793 | 0.286945893847 | −1.221 | −1.1763 | 0.23178482964 | 3911346749/3267500000 | sea |
| 2 | 7/8 | −1.473949687868 | −1.224957592626 | 0.248992095242 | −1.316 | −1.2721 | 0.201849687868 | 368487421967/318025000000 | sea |
| 4 | 1 | −1.19503071976 | −0.626562894037 | 0.568467825723 | −0.913 | −0.8603 | 0.33473071976 | 14937883997/10753750000 | tile |
| 4 | 7/8 | −1.340129279415 | −0.842145092626 | 0.497984186789 | −1.103 | −1.026 | 0.314129279415 | 89341951961/68400000000 | sea |
| 8 | 1 | −0.7689225 | −0.378240350597 | 0.390682149403 | −0.565 | −0.5247 | 0.2442225 | 102523/69960 | tile |
| 8 | 7/8 | −1.0724884625 | −0.550794529233 | 0.521693933267 | −0.867 | −0.766 | 0.3064884625 | 85799077/61280000 | tile |
| 12 | 1 | −0.5209198 | −0.266961420347 | 0.253958379653 | n/a | −0.3693 | 0.1516198 | 2604599/1846500 | tile |
| 12 | 7/8 | −0.9010458875 | −0.466733585865 | 0.434312301635 | n/a | −0.6438 | 0.2572458875 | 72083671/51504000 | tile |

The literature section identifies the reference methods and uncertainties, including the finite-width reference at \(U=12,n=7/8\). “Sea” denotes the momentum-cell trial below. “Tile” denotes an eight-site wave function with fixed particle number.

### Grand potentials and Legendre bounds

Let \(G_U(\nu)\) denote the infinite-volume ground energy per site of \(H_U-\nu\hat N\). The table gives exact grand-canonical brackets at two chemical potentials per interaction, then the resulting canonical lower bounds. The density labels name the target of the optimization. They do not assume that a ground state at that chemical potential has the target density.

| U | Target n | Kernel coupling V | ν | Grand lower A | Grand upper | A + νn |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | −1.62113893952 | −1.621138935793 | −1.62113893952 |
| 0 | 7/8 | 0 | −0.236559634472 | −1.400780416159 | −1.400780412463 | −1.607770096322 |
| 2 | 1 | 8 | 1 | −2.40808482964 | −2.121138935793 | −1.40808482964 |
| 2 | 7/8 | 8 | 0.282704799144 | −1.721316387119 | −1.472324291877 | −1.473949687868 |
| 4 | 1 | 8 | 2 | −3.19503071976 | −2.626562894037 | −1.19503071976 |
| 4 | 7/8 | 8 | 0.80196923276 | −2.04185235808 | −1.543868171291 | −1.340129279415 |
| 8 | 1 | 8 | 4 | −4.7689225 | −4.378240350597 | −0.7689225 |
| 8 | 7/8 | 8 | 1.8404981 | −2.6829243 | −2.161230366733 | −1.0724884625 |
| 12 | 1 | 12 | 6 | −6.5209198 | −6.266961420347 | −0.5209198 |
| 12 | 7/8 | 12 | 2.0955847 | −2.7346825 | −2.300370198365 | −0.9010458875 |

These rows also certify a bracket for **any** chemical potential \(x\). For the given \(U\), take the maximum of \(A-2\max(0,x-\nu)\) over its two rows for a lower bound. Take the minimum of \(B-xn\), 0 and \(U-2x\) over the available trials, vacuum and full lattice for an upper bound. This follows from \(0\le \hat N\le 2\,|\Lambda|\). Each canonical sector obeys \(e_U(n)\ge G_U(x)+xn\), hence also the supremum over \(x\).

For \(V\ge U>0\) the hopping and onsite terms give the exact identity
\[
 H_U=(1-U/V)H_0+(U/V)H_V.
\]
The same identity holds with chemical potentials combined linearly. We maximize the resulting lower bound over the available \(V\). At half filling particle-hole symmetry on the bipartite lattice maps \(G_U(m)\) to \(G_U(U-m)+U-2m\). Concavity gives \(G_U(U/2)\ge G_U(m)+m-U/2\). For the doped rows we round the selected chemical potential **down** to a multiple of \(8/10^{12}\) and retain the old lower bound by monotonicity. Grand lower figures are rounded down on a \(10^{-12}\) grid. Upper figures use the canonical trial at the stated density. These operations explain the small differences from the unrounded records.

## Proof and certificate design

### Local positivity and the limit

On a periodic sample with \(M\) physical sites, suppose the translates and orientations of local kernels obey
\[
 H-\mu\hat N-MlI=\sum_{\alpha,x} w_\alpha\,\tau_x K_\alpha,\qquad
 K_\alpha\succeq0,\quad w_\alpha\ge0.
\]
In the spin problem omit the number operator. A positive matrix remains positive upon embedding into a larger tensor product. For fermions one can reorder the modes by a signed permutation and embed an even local operator first in that order. This also preserves positivity. Thus every state, including a symmetry-breaking state, obeys the lower bound. No invariance hypothesis on the state is needed.

For each oriented term the checker translates one support to a canonical origin and sums the rational coefficients at that origin. A zero coefficient is an exact telescope. In fact a list \(\{c_i\}\) with sum zero yields
\(\sum_i c_i \tau_{x_i}O=\sum_{i>1} c_i(\tau_{x_i}O-\tau_{x_1}O)\).
On a torus each difference vanishes after the sum over origins. On a finite open sample translating a fixed support leaves only boundary terms. The number of missed or added terms is bounded by a constant times the boundary length, and the norm of every term is bounded independently of area. This argument applies to tori large enough that the patch embeds without identifications. It does not assert the same inequality for an arbitrary small open cluster.

For completeness, cut a large box into boxes of side \(b\) plus a residual strip. Cutting the couplings changes the extreme energies by at most \(O(M/b)+O(b|\partial\Lambda|)\). For spin and grand-canonical problems the disconnected boxes have additive minima, so the limsup and liminf differ by at most \(O(1/b)\). For rational canonical filling choose boxes compatible with that filling. The disconnected minimum allows mixtures of particle sectors across boxes. Relative frequencies of the finitely many sectors converge to their optimal convex combination at the prescribed mean, since rational mixtures can be tiled and the particle count corrected on a bounded number of boxes at fixed \(b\). The same boundary estimate applies. Sending \(b\) to infinity shows why compatible subsequences suffice, also for the periodic variational states and the transfer argument. Here the limit is taken in two expanding directions.

### Spin duals

The isotropic exchange is \(S_i\cdot S_j=P_{ij}/2-I/4\), with \(P\) the swap. In units of four times the exchange a parallel pair gets \(+1\), an antiparallel pair gets \(-1\) and flipping the latter contributes 2. The verifier applies these integer rules directly, including products on disjoint bonds.

The square support is a \(4\times4\) patch without its corners, or the 13 sites with \(|x|+|y|\le2\). For the former, stored coordinates are twice the coordinates measured from the center of a plaquette. In triangular coordinates use squared length \(x^2+xy+y^2\). Let \(r_i\) run around the six nearest neighbors of the origin and \(p_i=r_i+r_{i+1}\). The kagome support is the six \(r_i\) and six \(p_i\) on the triangular lattice with the even-even sites removed. The triangular support adds the center. Translations on kagome are by two axial steps, with three spins per cell. Hence the check multiplies the per-site kernel by three before comparing with the Hamiltonian of a cell.

For an orbit \(A\) write \(\overline O_A=|A|^{-1}\sum_{a\in A}O_a\). With \(O_a\) an exchange or the product of two disjoint exchanges, the dual used here is
\[
 h_{\rm eff}=h_{\rm uniform}+
       \sum_{A,B}\lambda_{AB}(\overline O_A-\overline O_B).
\]
The uniform part splits two bonds per site over all nearest neighbors on the square and kagome patches, three on the triangular patch, and \(2g\) over square diagonals. The two averages have equivalent translated supports after point-group averaging. The checker independently compares the **whole** translated polynomial, including every two-bond product, with the target. These terms test agreement of observables on overlapping reduced states. The ansatz samples marginal compatibility and does not span the entire marginal dual. The kagome solution uses four differences, with multipliers \(2104942,-16902723,-2495942,38843126\) divided by \(10^8\), in the order of [the star certificate](kg.json).

For the search, a smooth minimum of block eigenvalues replaces the smallest eigenvalue. A quasi-Newton iteration decreases the smoothing scale. After rounding the multipliers we recompute a candidate shift and subtract an additional unit in the last stored place. The results of the search have no authority in the verification. The verifier checks both the exact residual and every positive pivot. This strategy does not require a claim of optimality or a reliable condition number for the optimization.

### Why the reduced spin blocks suffice

* With \(n_s\) spins, at weight \(k\) down spins the highest weights of spin \(n_s/2-k\) have dimension \(\binom{n_s}k-\binom{n_s}{k-1}\). This follows from the weight strings of the spin irreducibles. Pair a closing position with the latest available opening position, place a singlet on the pair and put every remaining site up. These integer vectors are highest weights. Only the selected independent projections are needed.
* For rotations \(R\) of order \(m=4,6\) and reflection \(T\), project by \(\sum_j 2\cos(2\pi rj/m)R^j(I+sT)\). The coefficients belong to \(\{0,\pm1,\pm2\}\). Distinct frequencies \(0\le r\le m/2\) and distinct reflection parities are orthogonal. At the endpoints both parities are considered. For interior frequencies \(R-R^{-1}\) interchanges the parities, commutes with the kernel and is a scalar multiple of an isometry there. One copy suffices and counts twice.
* The checker verifies point-group invariance and the dimension sum for **every** \(k\). A positive definite projected Gram matrix proves independence of its columns. Together with the multiplicities this proves completeness without trusting numerical rank selection. Isotropic exchange commutes with total spin, so positivity extends along every weight string. A real symmetric matrix positive on real vectors is positive on complex vectors by separation into real and imaginary parts.

For large bipartite supports the checker instead works on the central magnetization sector. It contains a weight from every spin multiplet. Multiplying configurations by the Marshall sign makes the off-diagonal entries nonpositive. It is enough to check a positive vector on spatial and spin-inversion orbit representatives because the resulting identity is equivariant on the **entire** sector, including nonsymmetric vectors.

### Exact factorizations

For dense blocks the input is an integer matrix \(M\) obtained by clearing denominators of a positive multiple of the projected residual. Let \(G\) be its positive entry gcd. Start at \(A_0=M/G,\ p_{-1}=1\). For each successive trailing matrix, write its first column as \(c_i\), first entry as \(p_i\), remaining part of its column as \(u_i\), and trailing submatrix as \(B_i\). Check
\[
 p_i>0,\qquad p_i B_i-u_i u_i^{\mathsf T}=p_{i-1}A_{i+1}
\]
entry by entry with exact quotient and zero remainder. The explicit factor data are
\[
 L_{:i}=(0,\ldots,0,c_i)^{\mathsf T}/p_i,\qquad
 D_{ii}=G p_i/p_{i-1}.
\]
Substitution gives \(M=LDL^{\mathsf T}\) by induction. The pivot test is also the reconstruction test, since there is no trailing remainder after the last column. The positive clearing factor is divided out to recover the physical residual. The certificates store the inputs that determine these columns uniquely. The checker regenerates every column and hashes the complete signed integer stream. This avoids dependence on a large stored dense factor file.

The packed product in the verifier is an integer matrix multiplication. It spaces successive columns by a power of two larger than twice the maximum absolute row sum of the operator times the square of the largest column one-norm of the basis. Balanced extraction is therefore exact. Symmetry is checked before elimination. Across the spin, motif and fermion calculations there are **1566** ordinary factorizations with **32541** strictly positive pivots, largest dimension **143**. The counts are for explicitly factored copies.

The large square cases use a different, **rectangular** \(LDL^{\mathsf T}\) identity. With positive bond weights \(a\) summing to \(W\), assign exchange coefficient \(2a/W\) and average the two orientations for a nonsquare open rectangle. The signed matrix \(C\) has off-diagonal \(-a/W\) between configurations \(x,y\) joined by an unlike-spin flip. For positive integer amplitudes \(v\), set \(q_x=(Cv)_x/v_x\). Then
\[
 C-lI=\sum_{x\sim y}\frac{a}{W v_xv_y}
 (v_y e_x-v_x e_y)(v_y e_x-v_x e_y)^{\mathsf T}
 +\sum_x(q_x-l)e_xe_x^{\mathsf T}.
\]
Each edge is taken once with its bond multiplicity. The diagonal follows by adding \(a v_y/(Wv_x)\) to \(q_x-l\). All weights are strictly positive for our slightly lowered \(l\). This is an explicit edge SOS with diagonal slack. We do not claim a dense triangular elimination of millions of rows. The same \(v\) gives an upper test \(\lambda_{\min}(C)\le\max q_x\) by its Rayleigh quotient.


## Cluster performance and obstructions

### Square comparisons

The open cases are normalized per lattice site after covering, including rotation averaging for \(2\times3\). The upper column encloses the **local minimum** from above. It does not bound the bulk energy from above.

| Support | Positive amplitudes | Local lower | Local upper | Width |
|:---|---:|---:|---:|---:|
| 2×3 uniform | 5 | −0.89411006904 | −0.89411006902 | 0.00000000002 |
| 2×3 weighted | 5 | −0.83333333335 | −0.83333333333 | 0.00000000002 |
| 3×3 uniform | 23 | −0.79155454311 | −0.79155454309 | 0.00000000002 |
| 3×3 weighted | 23 | −0.74549165857 | −0.74549165855 | 0.00000000002 |
| 4×4 uniform | 887 | −0.76576725545 | −0.76576725543 | 0.00000000002 |
| 4×4 weighted | 887 | −0.71277008312 | −0.7127700831 | 0.00000000002 |
| 21 sites, weighted | 44506 | −0.69509908245 | −0.69509908243 | 0.00000000002 |
| 4×6 periodic | 15578 | −0.68968807476 | −0.68968807474 | 0.00000000002 |

The 21-site patch is the \(5\times5\) square without the four corners. The periodic row uses the actual 48 bonds of a \(4\times6\) torus. Its bulk use depends on the reflection proof in the source discussion below. Apply the width comparison at width four and then the height comparison at height six, and take multiples of both. A general finite periodic energy does not have this implication. In particular we use the open patch for the direct all-large-tori local statement. These are two independent proofs with different scopes.

The two-site and four-site normalizations are important. An isolated singlet gives \(-3/4\) per bond, hence \(-3/2\) per site. An isolated open plaquette has energy \(-2\), giving \(-1\) per site. The usual \(-3/4\) per-site figure comes from the **five-site** star. For the \(J_1\)–\(J_2\) plaquette with half-weighted edges and full diagonals, combine the two spins on each diagonal to spin 0 or 1. Its lowest energy for \(g\ge0\) is \(\min(-1+g/2,-3g/2)\). At \(g=1/2\) the 12-site certificate gains exactly \(0.21726031\) per site over this plaquette.

### Kagome and triangular motifs

A point-group and translation average gives every nearest-neighbor bond the same aggregate coefficient. For the isotropic models the local energy is therefore scaled by \(z/(2\sum a)\), where \(z=4\) or 6. The ring is a hexagon without its center. The nine-site shape adds alternating exterior tips. The bowtie contains two triangles sharing a site. The weighted seven-site kernel has integer spoke and rim weights 763932 and 236068. The intervals below enclose the spectral minimum of each normalized kernel.

| Lattice | Motif | Lower | Local upper |
|:---|:---|---:|---:|
| Kagome | bowtie | −0.500000166667 | −0.5 |
| Triangular | diamond | −1.05000015 | −1.05 |
| Kagome | hexagon + three tips | −0.593661333334 | −0.593661260121 |
| Kagome | hexagon | −0.934258666667 | −0.93425854591 |
| Triangular | hexagon | −1.401388 | −1.401387818865 |
| Triangular | centered hexagon | −0.7795085625 | −0.779508497187 |
| Kagome | triangle | −0.500000333334 | −0.5 |
| Triangular | triangle | −0.7500005 | −0.75 |
| Triangular | weighted centered hexagon | −0.631966023829 | −0.631966023828 |

For a triangle \(\sum S_i\cdot S_j=(S_{\rm tot}^2-9/4)/2\). Thus the analytic triangle lower bounds are exactly \(-1/2\) and \(-3/4\) on the two lattices. The bowtie achieves \(-1/2\) by singlets on the two outer edges. The small extra downward shifts in the table allow nonsingular elimination. In particular, simply enlarging the cluster with uniform weights can weaken a bound. The optimized star on kagome gains \(0.03352928\) over the exact triangle result. It also clears the reported \(-0.47519361\) comparison but falls \(0.01149472\) short of \(-0.454976\). The 13-site triangular calculation gains \(0.09069549\) over the historical \(-0.68634\) result.

### OBSTRUCTION on individual kernels and translated supports

In the following table, “sq” denotes the corner-cut 12-site square, “diamond” the 13-site square-lattice diamond, “kg” the kagome star and “tri” the triangular patch. The suffix is \(g\), with 0 used for the unfrustrated and single-coupling rows.

A rational vector on the bare normalized Hamiltonian gives a ceiling \(C_b\) on what that particular uniform decomposition can certify. The gain \(l-C_b\) is therefore a **guaranteed minimum** improvement. A second vector tests the *chosen* dual operator. Its local minimum lies in \([l,l+\delta]\). We compute both Rayleigh quotients independently from the Pauli representation. The stored floating-search field named “bare” only locates the first vector's Rayleigh quotient to a narrow interval. No lower bound on a bare spectrum is inferred from it.

| Kernel | Bare ceiling \(C_b\) | Certified \(l\) | Gain ≥ | \(\delta\) | Quotient | Support ceiling \(C_q\) | \(C_q-l\) |
|:---|---:|---:|---:|---:|:---|---:|---:|
| sq0 | −0.80301433 | −0.70704387 | 0.09597046 | 0.00000002 | (4,0,4) | −0.7017802 | 0.00526367 |
| sq1/4 | −0.7146552 | −0.60367716 | 0.11097804 | 0.00000002 | (4,0,4) | −0.6009545 | 0.00272266 |
| sq9/20 | −0.66185983 | −0.54064637 | 0.12121346 | 0.00000002 | (4,0,4) | −0.5382998 | 0.00234657 |
| sq1/2 | −0.65306698 | −0.53273969 | 0.12032729 | 0.00000002 | (4,0,4) | −0.5286202 | 0.00411949 |
| sq11/20 | −0.64721812 | −0.52894324 | 0.11827488 | 0.00000002 | (4,0,4) | −0.52359456 | 0.00534868 |
| sq3/5 | −0.64587494 | −0.53330371 | 0.11257123 | 0.00000002 | (4,0,4) | −0.52589582 | 0.00740789 |
| sq1 | −0.91739793 | −0.83478949 | 0.08260844 | 0.00000002 | (4,0,4) | −0.76846813 | 0.06632136 |
| tri0 | −0.72694658 | −0.59564451 | 0.13130207 | 0.00000002 | (4,0,4) | −0.53471968 | 0.06092483 |
| kg0 | −0.5 | −0.46647072 | 0.03352928 | 0.00000002 | (2,0,2) | −0.4537396 | 0.01273112 |
| diamond11/20 | −0.60363671 | −0.52281282 | 0.08082389 | 0.00000002 | (14,4,1) | −0.50043186 | 0.02238096 |
| diamond3/5 | −0.61829384 | −0.5291981 | 0.08909574 | 0.00000002 | (7,4,2) | −0.50868298 | 0.02051512 |
| diamond1 | −0.87976678 | −0.76457046 | 0.11519632 | 0.00000002 | (7,3,2) | −0.74851484 | 0.01605562 |

Two cases illustrate what the ceiling rules out. At \(g=1/2\), reweighting the 12-site square alone can gain at most **0.00411949**. Even its ceiling lies **0.0318202** below the cylinder reference. For the kagome star, the ceiling of −0.45373960 is itself below the reported 19-site result. Thus this support cannot reach that preprint's lower bound through exact translated local positivity, regardless of how the four multipliers are retuned.

For the support test, given a triple \((w,s,h)\), take periods \((w,0),(s,h)\), doubled on kagome. The verifier checks that the support injects into this quotient. Thus **any** positive local kernel on that support with exact translation cancellation is positive there as well. The same translation identity holds after reduction, counting bond multiplicities. A rational finite-system vector then gives \(l_{\rm any}\le E_{\rm quotient}/N\le C_q\). The final column bounds the room for improvement within that class. This argument requires all terms to embed on the chosen quotient, including every orientation needed by the decomposition. Each spin support in the table is point-group invariant. The conclusion does not extend automatically to a joint hierarchy with additional supports. When \(C_q\) exceeds a benchmark the obstruction alone cannot explain the gap to that benchmark.

## Fermionic certificates

### Combined five- and six-site kernels

For each case there are two kernels, a center with its four neighbors and a \(3\times2\) rectangle consisting of adjacent plaquettes. The summed translates of their point-group averages reproduce \(H_U-m\hat N\). In the certificate let \(N_i=n_{i\uparrow}+n_{i\downarrow}\), \(D_i=n_{i\uparrow}n_{i\downarrow}\), \(T_{ij}=\sum_\sigma(c^\dagger_{i\sigma}c_{j\sigma}+\mathrm{h.c.})\), and \(Z=N_i+N_j-2\). Channels D and N use the onsite operators. The edge channels T, Q, V, C and B stand for
\[
 T_{ij},\qquad T_{ij}^2,\qquad (N_i-1)(N_j-1),\qquad T_{ij} Z,\qquad T_{ij} Z^2.
\]
The digit after a channel gives squared distance. Each coefficient multiplies an average over the listed edges or sites. The checker groups terms by operator and the ordered absolute displacement up to axis exchange. It verifies onsite totals \(U,-m\), the unit-distance hopping total \(-2\), and zero for all other channels. This is exact translation cancellation after orientation averaging. It holds for fermions because a permutation of modes preserves the canonical anticommutation relations and the polynomials are even. This construction is a local operator SOS. It includes higher-order operators and is not restricted to a two-particle density matrix.

All spin-up modes precede all down modes. Removing or adding a particle at mode \(r\) supplies \((-1)^{\#\{\text{occupied modes below }r\}}\), evaluated on the current bit string. Q applies hopping twice with the intermediate occupation. All listed operators are spin scalars. Hence at particle number \(p\) the sector \((\lceil p/2\rceil,\lfloor p/2\rfloor)\) contains a weight of each spin multiplet. The verification runs from vacuum to full filling in both kernels. Coordinate reflections and, for equal populations, species interchange act by signed permutations. The verifier constructs every joint parity basis, checks the total dimension and checks matrix covariance with all generators. No spin-balanced assumption about the infinite ground state is made.

The table gives the uncombined local results. \(D\) is the direct canonical bound. A rational vector on each separate kernel gives a ceiling \(C\) for **those fixed coefficients and chemical potential** after the Legendre shift. The residual \(C-D\) tests the two spectral shifts. It is not an estimate of the remaining hierarchy error.

| U | n | m | Grand lower | D | C | C − D |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | −0.0054799 | −1.9945211 | −2.000001 | −2.000000766219 | 0.000000233781 |
| 0 | 7/8 | −0.5796139 | −1.425569 | −1.9327311625 | −1.932730857807 | 0.000000304693 |
| 2 | 1 | 1 | −2.561554 | −1.561554 | −1.561553680827 | 0.000000319173 |
| 2 | 7/8 | 0.2036945 | −1.7919429 | −1.6137102125 | −1.613709847817 | 0.000000364683 |
| 4 | 1 | 2.0604227 | −3.2850912 | −1.2246685 | −1.224668159264 | 0.000000340736 |
| 4 | 7/8 | 0.9236118 | −2.1852477 | −1.377087375 | −1.377087104997 | 0.000000270003 |
| 8 | 1 | 3.9960117 | −4.7649342 | −0.7689225 | −0.768922157202 | 0.000000342798 |
| 8 | 7/8 | 1.8404981 | −2.6829243 | −1.0724884625 | −1.072488133275 | 0.000000329225 |
| 12 | 1 | 5.966174 | −6.4870938 | −0.5209198 | −0.520919505332 | 0.000000294668 |
| 12 | 7/8 | 2.0955847 | −2.7346825 | −0.9010458875 | −0.901045588514 | 0.000000298986 |

### OBSTRUCTION from an eight-site twisted torus

This additional check bounds the best possible result of a restricted local method even if one reoptimizes the coefficients and the chemical potential. Use the quotient of the square lattice by periods \((4,0),(2,2)\), with fermion signs \(+1,-1\) on those generators, respectively. In coordinates \(y=2q+r\) with \(r=0,1\) send a creation or annihilation operator to site \(((x-2q)\bmod4,r)\) with factor \((-1)^q\). Both the five-site and six-site supports embed injectively in every orientation. Each map on a local algebra therefore preserves the anticommutation relations and positivity. On even operators changing a whole patch by a period does not change the image. The sum over origins of a translate difference is still zero. These observations apply to all translation telescopes on the indicated supports. The separate [quotient verifier](verify_flux.py) additionally compares each delivered sum with the finite Hamiltonian, resolving the sign for every image of each edge.

At either filling, the finite tile has exactly \(8n\) particles. A local proof of the kind above would also lower-bound its energy per site in that sector, even after a Legendre shift. The rational finite Rayleigh quotients therefore give the following ceilings on **direct local** bounds. The free-band integration uses a separate property of the infinite square lattice and need not obey this ceiling.

| U | n | Direct lower D | Support ceiling | Ceiling − D |
|---:|---:|---:|---:|---:|
| 0 | 1 | −2.000001 | −2 | 0.000001 |
| 2 | 1 | −1.561554 | −1.53933004 | 0.02222396 |
| 4 | 1 | −1.2246685 | −1.16017735 | 0.06449115 |
| 8 | 1 | −0.7689225 | −0.66162595 | 0.10729655 |
| 12 | 1 | −0.5209198 | −0.43115411 | 0.08976569 |
| 0 | 7/8 | −1.9327311625 | −1.74999999 | 0.1827311725 |
| 2 | 7/8 | −1.6137102125 | −1.41579559 | 0.1979146225 |
| 4 | 7/8 | −1.377087375 | −1.16063584 | 0.216451535 |
| 8 | 7/8 | −1.0724884625 | −0.84950807 | 0.2229803925 |
| 12 | 7/8 | −0.9010458875 | −0.70159889 | 0.1994469975 |

At half filling with U = 8, the direct local bound can rise by at most 0.10729655 on these supports. Its ceiling −0.66162595 falls 0.09662595 below the numerical bootstrap value −0.565. At zero interaction and half filling the same obstruction is −2, explaining why the independent band argument can make such a large improvement.

The [exact quotients](flux_receipt.txt) were checked in all three interpreter modes with identical stdout, recorded in the [separate parity log](flux_parity.txt). The [input vectors](flux.json) are finite spectral tests only. Using them as variational upper bounds for the infinite Hubbard model would be unjustified.

### Free-band certificate

The dispersion is \(\epsilon(k)=-2(\cos k_x+\cos k_y)\). On a grid of \(K=65536\) points per direction the verifier encloses the cosines with integers scaled by \(10^{19}\). It starts with \(1,-1\), applies the positive half-angle formula on the first quadrant with outward integer square roots, then reflection. One extra bisection supplies a positive rational \(c\le\cos(\pi/K)\). Let \(a_i\) be the lower endpoints for \(-2\cos(2\pi i/K)\). Choose the order statistic \(h\) at rank \(nK^2/2\) among \(a_i+a_j\), using the unscaled notation. Ties are filled arbitrarily to exactly this count. The grid lower energy is
\[
 b=nh+\frac{2}{K^2}\sum_{ij}\min(0,a_i+a_j-h).
\]
The checker uses sorted one-dimensional arrays and prefix sums, without building the two-dimensional array.

For any mesh shift \(\theta\), \(c e^{i\theta}\) belongs to the regular polygon spanned by the \(K\)-th roots of unity. The same convex weights therefore express every scaled, shifted cosine as a convex average of cyclic permutations of grid cosines. Apply this separately to the two axes. Concavity of \(\min(0,x-h)\) gives the shifted-grid lower bound after summation. Integrating the shift over one mesh cell and using monotonicity in the energy endpoints proves
\[
 G_0(h/c)\ \ge\ (b-nh)/c,\qquad e_0(n)\ \ge\ b/c.
\]
This refinement uses an analytic free-band inequality in addition to the independent local SOS at \(U=0\).

Fill the corresponding square cells for each spin. Averaging the cosine over a centered cell multiplies it by \(\sin(\pi/K)/(\pi/K)\ge c\). If \(\eta\) is the maximum two-axis energy interval width, the filled grid energy is at most \(b+n\eta<0\). The kinetic expectation is thus at most \(c(b+n\eta)\). The two spin species are independent with constant density \(n/2\), giving exactly \(Un^2/4\) in interaction energy per site. 
An explicit finite product construction also attains the reported rational expectation. Set \(R=8K+1\) and \(M=RK\). On an \(M\times M\) torus fill all \(R^2\) momenta centered on each chosen coarse-grid point, for each species. Ties can be broken lexicographically. This is an exact fixed-number Slater determinant. With \(x=\pi/K\), the kinetic factor is \(\sin x/(R\sin(x/R))\ge\sin x/x\). Moreover
\[
 \frac{\sin x}{x}-c \ge \frac{1}{x}\int_0^x t\sin t\,dt
 \ge \frac{2x^2}{3\pi}>\frac{2}{K^2}.
\]
Here \(\sin t\ge 2t/\pi\) on the interval. Both grid upper energies are below \(-1\). The strictly better factor therefore saves more than \(2/K^2\) per site. Cut the torus at the seams and repeat this finite state in independent tiles. Each of the \(2M\) removed bonds costs at most 2 for the two species, hence at most \(4/M<2/K^2\) per site. New crossing hops have zero expectation. This proves the stated bound on the finite product as well. It is an existence construction with specified occupations. No array of that size needs to be allocated.

### Finite variational states

The integer vectors in [trials.json](trials.json) define unnormalized pure states. Spin bits are ordered by increasing integer mask at zero magnetization. A tile is repeated independently. Within it the checker uses the full exchange action. Between tiles the transverse expectation vanishes at fixed magnetization, leaving \(\langle S^z_i\rangle\langle S^z_j\rangle\), which need not vanish. The square and triangular tiles have 16 sites. The kagome tile has 18, with periods \((6,0),(0,4)\). The checker tests that exactly one representative of every physical site occurs. The product of Hubbard tiles uses \(4\times2\) rectangles with four up particles and three or four down particles. Fixed local number makes the expectation of each crossing hop zero. All finite-tile expectations are exact ratios of integer quadratic forms, with the appropriate product denominator at spin boundaries. They are also available at all free-band rows. The reported upper endpoint takes the smaller applicable bound and rounds upward by less than \(10^{-12}\). For an exact trial expectation equal to the displayed rational endpoint \(B\), one may independently mix each Hubbard tile of energy density \(e\le B<0\) with a basis state of the same particle number and no doubles. Use probability \(B/e\) for the original tile. Both states have fixed number, so the seams still give zero. This also applies to the explicitly specified large Slater tile, where the probability can be algebraic. For spin tiles the same adjustment works by taking a global mixture of the product state and the maximally mixed state of zero energy. The original integer trial quotients themselves require no such mixing. The enclosed ground energy need not be rational.


## Formal scope and reproduction

### Lean theorem index

[ManyBodyRdmCert.lean](lean/ManyBodyRdmCert.lean) imports only Init. In namespace ManyBody the energy is represented by its rational lower tests. Thus the results allow irrational spectral extrema. Supremum and limit cuts use all strictly smaller rational tests. A quadratic inequality on rational coordinates extends to real coordinates by density and continuity, then to complex coordinates for real symmetric kernels by taking real and imaginary parts.

| Theorem | Statement proved |
|:---|:---|
| ldl_positive, hermitian_positive | Entrywise real \(LDL^{\mathsf T}\) with nonnegative diagonal implies a nonnegative quadratic form, also on a complex vector split into two parts |
| Hermitian.ldl_positive | Over Gaussian rationals the full conjugate-transpose factorization gives a real, nonnegative expectation |
| telescope, divergence_zero | Each difference sums to zero on any list of translations permuted by its shift, and so does a sum over channels |
| cluster_lower, torus_ground | From exact covering, local residual identities and positive factors, \(H(v)\ge lN\|v\|^2\) and the ground energy per site is at least \(l\) |
| all_large_tori, thermodynamic_lower | The claim for all sample indices past the embedding threshold and the liminf inequality |
| grand_to_canonical, legendre, thermodynamic_legendre | Charge restriction, supremum over rational chemical potentials and the liminf version |
| rayleigh_ritz, cluster_bracket | A nonzero admissible finite trial satisfying the energy inequality gives the upper bracket |
| thermodynamic_bracket, thermodynamic_bracket_vanishing, thermodynamic_bracket_errors | Liminf and limsup bracketing with exact trials or vanishing finite-size errors |

The formalization proves **general soundness**. It assumes the cover and factorizations, the admissible states, and where needed the trial inequalities. It does not parse the numerical files, construct the spin or fermionic representations, formalize the reflection kernel or band integration, or prove existence of the lattice limits inside Lean. Those steps are respectively checked by exact computation or justified in the mathematical argument. The source declares no extra axioms. The dependency audit below distinguishes this from independence of Lean's standard logical foundations.

~~~text
2026-12-29T21:40:23Z
Lean (version 4.37.1, x86_64-unknown-linux-gnu, commit 6be762c4573d467cf3159beda61a8e74cc269a36, Release)
9dba6ab036bb9dd599ac6d46d8f87c4aae89b15463ef536f7383aff610d2f896  ManyBodyRdmCert.lean
lean -j1 -M 1500 -DwarningAsError=true lean/ManyBodyRdmCert.lean
compile return code 0
peak resident memory (KiB) 356440
Pure Init import and source audit
import Init
Disallowed keyword occurrences 0
Theorem dependency audit using the same source via standard input
'ManyBody.ldl_positive' depends on axioms: [propext, Classical.choice, Quot.sound]
'ManyBody.Hermitian.ldl_positive' depends on axioms: [propext, Classical.choice, Quot.sound]
'ManyBody.telescope' depends on axioms: [propext, Classical.choice, Quot.sound]
'ManyBody.divergence_zero' depends on axioms: [propext, Classical.choice, Quot.sound]
'ManyBody.cluster_lower' depends on axioms: [propext, Classical.choice, Quot.sound]
'ManyBody.torus_ground' depends on axioms: [propext, Classical.choice, Quot.sound]
'ManyBody.all_large_tori' depends on axioms: [propext, Classical.choice, Quot.sound]
'ManyBody.thermodynamic_lower' depends on axioms: [propext, Classical.choice, Quot.sound]
'ManyBody.thermodynamic_bracket' depends on axioms: [propext, Classical.choice, Quot.sound]
'ManyBody.thermodynamic_bracket_vanishing' depends on axioms: [propext, Classical.choice, Quot.sound]
'ManyBody.thermodynamic_bracket_errors' depends on axioms: [propext, Classical.choice, Quot.sound]
'ManyBody.legendre' depends on axioms: [propext, Classical.choice, Quot.sound]
'ManyBody.thermodynamic_legendre' depends on axioms: [propext, Classical.choice, Quot.sound]
'ManyBody.rayleigh_ritz' depends on axioms: [propext, Classical.choice, Quot.sound]
'ManyBody.cluster_bracket' depends on axioms: [propext, Classical.choice, Quot.sound]
RC=0
~~~

### Replay

Run from this directory. The checked path uses only the Python standard library, the specified Lean release and the checksum utility. The three interpreters rerun every arithmetic check. The first runs alone, then the other two run concurrently. No accelerator or numerical solver is used by the checker. Numerical search processes were limited to one thread each and 1,150,000 KiB of virtual address space per process, with at most two concurrent computations. The Lean memory cap was separate. Peak resident memory for Lean and per verification child appears in the receipts.

~~~sh
export CUDA_VISIBLE_DEVICES=""
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 TMPDIR="$PWD"
sha256sum -c SHA256SUMS
lean -j1 -M 1500 -DwarningAsError=true lean/ManyBodyRdmCert.lean
python -I -B verify_manybody_sdp_exact.py
python -I -B run_r4_all.py
python -I -B run_flux.py
~~~

The [checksum receipt](checksum_check.txt) records the successful distribution check with return code 0. The exact stdout for each run is retained. The time, memory and interpreter information in the parity receipt describe this run. On another machine, check the distribution manifest before regenerating host-dependent receipts. The transcript hashes cover deterministic stdout alone.

~~~text
Python 3.14.8
-I -B RC=0 bytes=11692 sha256=fe6d074e728e7606f1bf58ff3c9c574f9895061d5c3391b070b3df27ceb0b829
-I -O -B RC=0 bytes=11692 sha256=fe6d074e728e7606f1bf58ff3c9c574f9895061d5c3391b070b3df27ceb0b829
-I -B -W error RC=0 bytes=11692 sha256=fe6d074e728e7606f1bf58ff3c9c574f9895061d5c3391b070b3df27ceb0b829
REJECTED 613 {"CARcover":400,"CARshift":10,"CARsupport":4,"LDL":8,"Marshall":5,"charge":30,"quotient":4,"spinBasis":12,"spinCover":90,"spinSchema":12,"spinShift":4,"spinSupport":12,"syntax":10,"trials":12}
PASS c48ba68cecdee827a1621b660a0557794760c79a1701293b9766f470b0a69246
Maximum child RSS (KiB) 92180
Byte parity PASS
~~~

The mutation suite calls the mathematical checks directly. It exercises nonintegral and duplicate data, bad supports and point-group orbits, spin sectors, projectors, missing multiplicities, quotient collisions, Marshall signs and residuals, every Hubbard coefficient at every point, charge and shift errors, zero norms, wrong tile coverage and negative, singular or nonsymmetric matrices. A rejection counts only when the intended call raises an explicit ValueError. The count concerns this finite suite. A different valid certificate can satisfy the mathematics. Comparison with the reference records and distribution hashes also detects changes to the delivered instance.

### Files and optional regeneration

* [Independent checker](verify_manybody_sdp_exact.py), [parity runner](run_r4_all.py), [receipt builder](build_receipts.py) and [receipt data](receipts.json).
* Local spin inputs [square](sq.json), [diamond](diamond.json), [star](kg.json), [triangular](tri.json), [small motifs](small.json). The [larger squares](square.json) and [periodic rectangle](periodic.json) use positive amplitudes.
* [Hubbard kernels](hubbard.json), [variational states](trials.json), [fixed-kernel upper tests](witness.json) and [quotient tests](quotient.json).
* [Factor exporter](export_factors.py) and [expanded kagome example](factors_kg0.jsonl.gz). Each line of the decompressed file gives the integer matrix, its gcd and the successive unpadded columns \(c_i\). Their first entries are the pivots. The exporter reconstructs the starting matrix in reverse order, and checks the same factor digest. For instance, run the following to expand selected dense cases.

~~~sh
python -B export_factors.py kg0
python -B export_factors.py sq1/2
python -B export_factors.py kernel8@7/8
~~~

For a new search, work on a separate copy because the scripts replace their corresponding data. The search here used NumPy 2.5.5 and SciPy 1.18.1, with one numerical thread. A fresh optimization may select different rational coefficients or equivalent bases. The original proof replays directly from the included data.

~~~sh
export CUDA_VISIBLE_DEVICES=""
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 TMPDIR="$PWD"
ulimit -v 1150000
python -B search_square.py
python -B search_periodic.py
python -B search_spin.py kg sq tri diamond
python -B search_hubbard.py
python -B search_trials.py
python -B search_flux.py
python -B search_small.py
python -B search_witness.py
python -B search_quotient.py
python -B build_receipts.py
python -I -B run_r4_all.py
python -I -B run_flux.py
python -B export_factors.py kg0
python -I -B render_report.py
~~~

The report template contains interpretation of the delivered instance. For a different search the prose comparisons must be reviewed as well as the generated tables.

## Spin benchmarks and normalization

All energies below use one copy of each undirected bond, \(S=\sigma/2\), unit nearest-neighbor coupling and division by the number of sites. Retrieval times in this section are **UTC on 2026-12-29**. Decimals in the literature tables retain the sources' precision. Values read from plots carry an approximation sign. Published numerical diagonalizations and optimizations provide useful comparisons, but their last printed digit need not be an outward rounding. None of the external certificates or estimates enters the exact verifier.

### Thermodynamic comparisons

| System | Lower bounds and method | Independent upper bounds and estimates |
|---|---|---|
| Square | R. Patel, [square-lattice preprint, Thms. 1.1 and 2.1](https://avonlabs.com/papers/square-lattice-heisenberg-energy-bound/square-lattice-heisenberg-energy-bound.pdf), 21:39:43, gives \(-135774881/200000000=-0.678874405\) using a \(6\times6\) periodic square and a transfer inequality. | N. Chadha et al., [Eq. (25)](https://arxiv.org/pdf/2611.03241#page=6), 21:39:43, report the strip-state upper bound \(-0.668047\). A. W. Sandvik's QMC extrapolations are \(-0.669437(5)\) in [Phys. Rev. B **56**, 11678 (1997), abstract](https://arxiv.org/abs/cond-mat/9707123) and \(-0.669441857(7)\) in the [2026 update, abstract](https://arxiv.org/pdf/2601.20189#page=1), both 21:36:30. |
| Kagome | G. Misguich and B. Bernu, [Eq. (1), Fig. 2 and note 29](https://arxiv.org/pdf/cond-mat/0407277#page=6), 21:36:30 and 21:41:50, report \(-0.909952\) with exchange 2, giving **\(-0.454976\)** here for 24 sites. A. Raikos, S. Capponi and F. Alet, [Phys. Rev. B **114**, 074410 (2026), Eqs. (D7)–(D8)](https://arxiv.org/pdf/2602.12998#page=14), 21:42:04, give \(-0.47519361\) for 29 sites. R. Patel, [kagome preprint, Thm. 1.1](https://avonlabs.com/papers/kagome-heisenberg-energy-bound/kagome-heisenberg-energy-bound.pdf), 21:37:45, reports \(-7588503/16777216\) with a 19-site operator. | S. Yan, D. A. Huse and S. R. White, [Science **332**, 1173 (2011), p. 4 of the preprint](https://arxiv.org/pdf/1011.6114#page=4), 21:40:41, report \(e_0<-0.4332\) from a 576-site tile. S. Depenbrock, I. P. McCulloch and U. Schollwöck, [Phys. Rev. Lett. **109**, 067201 (2012), Fig. 1 and text](https://arxiv.org/pdf/1205.4858#page=2), 21:36:12, give the DMRG estimate \(-0.4386(5)\). |
| Triangular | C. K. Majumdar and B. S. Shastry, [Philos. Mag. **33**, 685 (1976), Eq. (9)](https://physics-legacy.pbsci.ucsc.edu/~sriram/papers/paper_4.pdf#page=2), 21:40:16, give \(-0.68634\) for a centered hexagon. M. Su, [weighted seven-site preprint, abstract and Thm. 5](https://aixiv.online/pdf/2612.07486), 21:37:16, gives \(-(7-2\sqrt5)/4\). R. Patel, [triangular-lattice preprint, Thm. 1](https://avonlabs.com/papers/triangular-lattice-heisenberg-ground-state-energy/triangular-lattice-heisenberg-ground-state-energy.pdf), 21:37:45, reports \(e_0>-584281/1000000\) for an 18-site calculation. | Patel's same theorem gives \(e_0<-5350541/10000000\). J. Huang, X. Qian and M. Qin, [Fig. 5, Sec. III B](https://arxiv.org/pdf/2310.11774#page=4), 21:40:16, estimate \(-0.5503(8)\) by DMRG. |

The December 2026 preprints above are external claims, included to avoid overstating novelty. Their verification archives were not replayed here.

### Which square-lattice numbers are comparable?

In the cluster construction of P. W. Anderson, [Phys. Rev. **83**, 1260 (1951)](https://journals.aps.org/pr/abstract/10.1103/PhysRev.83.1260), 21:43:58, bond multiplicities matter. The two-site singlet has energy \(-3/4\) **per bond**. A direct independent-bond lower bound on a square lattice is therefore \(-3/2\) per site. A four-site open square has minimum \(-2\), since it couples two pairs of opposite spins through the dot product of their total spins. Each lattice bond belongs to two such squares, giving \(-1\) per site. The familiar \(-3/4\) comes from a five-site star with four bonds, minimum \(-3/2\) and bond multiplicity two.

* R. Tarrach and R. Valentí, [Phys. Rev. B **41**, 9611 (1990), p. 9612, Eqs. (12), (17) and note added in proof](https://diposit.ub.edu/server/api/core/bitstreams/974ca354-f189-4031-af46-ed6c6f54934b/content#page=2), 21:38:14, give \(-0.75\), \(-0.7421\), \(-0.7391\) and \(-0.7224\) for 5, 9, 8 and 13 sites. The scan prints \(+0.7158J\) for 18 sites. A positive lower bound contradicts the Néel trial state, so that line is excluded from comparisons.
* M. Qin, [Fig. 2](https://arxiv.org/pdf/2006.15608#page=2), 21:41:50, reports the open \(4\times4\) energy \(-9.189207\). Each horizontal or vertical bond is present in 12 translates. Uniform weighting thus gives approximately \(-0.76576725\) per site. This is the open-cluster comparison, distinct from a periodic \(4\times4\) calculation.
* T. Baumgratz and M. B. Plenio, [New J. Phys. **14**, 023027 (2012), Eqs. (33)–(34) and Table II](https://arxiv.org/pdf/1106.5275#page=10), 21:36:30, study a **chain**. Their \(-17.5021\) for 20 modes at \(J=1/2\) is a finite total energy.
* T. Barthel and R. Hübener, [Phys. Rev. Lett. **108**, 200404 (2012), Fig. 2](https://arxiv.org/pdf/1106.4966#page=4), 21:38:14, plot the infinite square-lattice SDP improvement over the \(5\times5\) Anderson bound. At \(J_z=1\) the red series gains roughly \(0.032\) per site, about \(0.022\) below the plotted \(16\times16\) QMC reference. This corresponds to roughly \(-0.692\).
* I. Kull, N. Schuch, B. Dive and M. Navascués, [Phys. Rev. X **14**, 021008 (2024), Appendix B, Figs. 8–9](https://arxiv.org/pdf/2212.03014#page=32), 21:38:14, plot \(E_{\rm QMC}-E_{\rm relax}\) relative to Sandvik (1997). Approximate errors read from the logarithmic axis are \(0.066\) for the nine-site locally translation-invariant square and \(0.033\) for the compressed 15-site triangular patch at \(D=3\), or energies near \(-0.736\) and \(-0.702\). Both patches belong to the square lattice. The two figure-only comparisons do not support an exact improvement test.

### Finite-periodic SDP, DMRG and VMC data

J. Wang et al., [Phys. Rev. X **14**, 031006 (2024), Eqs. (13)–(14), Tables IX, XI–XIII](https://arxiv.org/pdf/2310.05844#page=21), 21:34:48, 21:41:50 and 21:42:04, and J. Wang et al., [SciPost Phys. **21**, 074 (2026), Tables 10 and 12](https://arxiv.org/pdf/2604.01555v3#page=32), 21:35:34 and 21:35:48, present numerical bounds on **finite tori**. Here \(L\) is the side length. Dashes denote absent rows or columns. For the unfrustrated case the published lower values are

| \(L\) | 2024 | 2026 |
|---:|---:|---:|
| 4 | −0.70305078 | −0.701783 |
| 6 | −0.68317181 | −0.680886 |
| 8 | −0.67967080 | −0.676370 |
| 10 | −0.68003093 | −0.674768 |
| 12 | n/a | −0.674200 |
| 14 | n/a | −0.674548 |
| 16 | n/a | −0.674580 |

For \(g=J_2/J_1\), the two SDP columns and the last column use \(L=10\). The \(L=8\) VMC column and the DMRG and neural-state entries are from the 2024 tables.

| \(g\) | 2024 SDP | 2026 SDP | \(L=8\) VMC | \(L=10\) variational reference |
|---:|---:|---:|---:|---|
| 0.25 | n/a | n/a | n/a | n/a |
| 0.45 | −0.52464206 | −0.521091 | −0.51140 | −0.5110 DMRG |
| 0.50 | −0.51462802 | −0.510813 | −0.49906 | −0.4988 DMRG |
| 0.55 | −0.50930924 | −0.504854 | −0.48894 | −0.4880 DMRG |
| 0.60 | −0.51136063 | −0.505984 | n/a | −0.47604 neural state |
| 1.00 | −0.72475248 | −0.717637 | n/a | −0.69636 neural state |

J. Hasik, D. Poilblanc and F. Becca, [SciPost Phys. **10**, 012 (2021), Table II](https://arxiv.org/pdf/2009.02313#page=8), retrieved at 21:52:47, give infinite-lattice tensor-network estimates at bond dimension seven. Their extrapolation in environment dimension gives −0.573076 at 0.25, −0.508976 at 0.45 and −0.496289 at 0.50. The first two supply the reference column above.

For an independent finite-size comparison at \(g=1/4\), J. Richter and J. Schulenburg, [Eur. Phys. J. B **73**, 117 (2010), Table 1](https://arxiv.org/pdf/0909.3723#page=4), 21:36:18, give 40-site totals \(-25.46460260,-23.90046918,-22.42728643\) at \(g=0.1,0.2,0.3\). The minimum over states of an affine energy is concave. The chord from 0.2 to 0.3 and the continuation of the secant from 0.1 to 0.2 therefore place the 40-site energy per spin approximately in \([-0.579097,-0.577960]\) at \(1/4\), subject to rounding of the input data. This is derived from nearby finite points. No matching thermodynamic DMRG value was identified.

For bulk estimates, R. Haghshenas and D. N. Sheng, [text accompanying Fig. 7](https://arxiv.org/pdf/1711.07584#page=6), 21:40:16, report infinite PEPS energies \(-0.5088\) and \(-0.4964\) at 0.45 and 0.50. W.-Y. Liu et al., [Phys. Rev. B **103**, 235155 (2021), Fig. 6 and text](https://arxiv.org/pdf/1908.09359#page=6), 21:40:41, give \(-0.49635(5)\) at 0.50, comparing to DMRG \(-0.4968\) and variational Monte Carlo with one Lanczos step \(-0.4961\). The latter two are finite-size proxies. At 0.55, W.-Y. Liu et al., [Fig. 2(a)–(c)](https://arxiv.org/pdf/2009.01821#page=2), 21:40:16, report PEPS extrapolations around \(-0.4857\), with \(-0.4863\) on a circumference-12 DMRG cylinder.

### When a finite lower bound transfers

For \(0\le g\le1/2\) there is a useful comparison independent of the cluster calculation. Combine the transfer argument of Patel's square-lattice Thm. 2.1 with the crossing decomposition in Y. Zhang and N. Paul, [Eq. (3)](https://arxiv.org/pdf/2612.29534#page=2), 21:39:38. Between adjacent columns, the interaction is a sum over rows of

\[
(1-2g)\,\mathbf S_y\cdot\mathbf S'_y+
g(\mathbf S_y+\mathbf S_{y+1})\cdot(\mathbf S'_y+\mathbf S'_{y+1}).
\]

Rotate every odd column by \(\pi\) about the spin \(y\)-axis. Each crossing term in \(-H\) becomes \(A\otimes\overline A\) up to the order of the columns, after absorbing the square root of its nonnegative coefficient. The within-column Hamiltonian stays real and unchanged. In the ordered expansion of the thermal trace in crossing terms, label each interface by its list of times and operator indices. The single-column trace kernel \(W(s,t)\) is symmetric in its two lists because the insertions on both sides coincide. Odd columns give its conjugate. For fixed height and inverse temperature, bounded insertions and the simplex factorial make the kernel square integrable. Thus the width-\(m\) partition function for even \(m\ge4\) is \(\operatorname{Tr}[(WW^\dagger)^{m/2}]\). Nonnegative eigenvalues give \(Z_{km,h}\le Z_{m,h}^{\,k}\). Repeat vertically, take the zero-temperature limit, then \(k\to\infty\). The result is \(e_\infty(g)\ge E_0(L,L;g)/L^2\) for even \(L\ge4\).

Consequently a **verified** finite lower bound at these couplings would transfer. For example, the 2026 numerical SDP entries would suggest \(-0.674200,-0.521091,-0.510813\) for \(g=0,0.45,0.50\). The 2024 Table XI numerical diagonalizations at \(g=0.2,0.4,0.5\) give \(-0.599046,-0.529745,-0.503810\) on a \(6\times6\) torus. Using those rounded values and concavity gives further comparison levels \(-0.58172075,-0.5167775,-0.503810\) at \(g=0.25,0.45,0.50\). These are conditional numerical comparisons derived here. The cited tables do not establish exact rational enclosures for the printed decimals. The displayed crossing argument stops working above \(1/2\), where \(1-2g<0\).

## Square-lattice Hubbard benchmarks

All energies here are per site in units of \(t\), with \(t'=0\), interaction \(U n_\uparrow n_\downarrow\), and the chemical-potential contribution removed. The finite-\(K\) column transcribes X. Han, [*Quantum Many-body Bootstrap*, Eqs. (3), (5), (8), Table 2 and §3.2](https://arxiv.org/pdf/2006.06002v2#page=5). The relaxation gives a thermodynamic lower bound in exact arithmetic. Its printed decimals are numerical results. The author explicitly warns that the \(K\to\infty\) fits have uncontrolled errors. For example, at \(U=8\) the fits give −0.54(2) and −0.77(3) for \(n=1\) and \(7/8\). Neither is a certified bound.

| \(U/t\) | \(n\) | Han \(K=7\) | Independent energy reference | Method and scope |
|---:|---:|---:|---:|:---|
| 0 | 1 | n/a | −1.621139 | Free band, infinite lattice |
| 0 | 7/8 | n/a | −1.607770 | Free band, infinite lattice |
| 2 | 1 | −1.221 | −1.1763(2) | AFQMC |
| 2 | 7/8 | −1.316 | −1.2721(6) | DMET |
| 4 | 1 | −0.913 | −0.8603(2) | AFQMC |
| 4 | 7/8 | −1.103 | −1.026(1) | Constrained-path AFQMC |
| 8 | 1 | −0.565 | −0.5247(2) | AFQMC |
| 8 | 7/8 | −0.867 | −0.766(1) | Constrained-path AFQMC |
| 12 | 1 | n/a | −0.3693(2) | AFQMC |
| 12 | 7/8 | n/a | −0.6438(19) | DMRG, infinite length and width six |

The dashes indicate parameters absent from Han's Table 2. At fixed density the positive double-occupancy operator makes the ground energy nondecreasing in \(U\). Thus a valid \(U=8\) lower bound also applies at \(U=12\). This inference does not supply independently optimized \(U=12\) literature values or certify the rounding of Han's output.

The free energies come from the thermodynamic row of C. L. Cortes et al., [*Multi-Texture Hamiltonian Quantum Simulation*, Table 17](https://arxiv.org/pdf/2612.19634v1#page=65). They serve as kinetic lower bounds for \(U\ge0\) before numerical rounding. The half-filled value is exactly \(-16/\pi^2\), by integrating the dispersion \(-2(\cos k_x+\cos k_y)\) over \(|k_x|+|k_y|\le\pi\) with measure \(2\,d^2 k/(2\pi)^2\). At \(U=8\), Table 17 also reports the following direct comparisons. The Anderson entries there are attributed to R. Valentí, J. Stolze and P. J. Hirschfeld, [*Phys. Rev. B* **43**, 13743(R) (1991)](https://doi.org/10.1103/PhysRevB.43.13743), whose abstract describes the grand-canonical construction. The numerical entries below come from Cortes et al.

| \(U=8\) lower-bound construction | \(n=1\) | \(n=7/8\) |
|:---|---:|---:|
| Uniform \(2\times2\) SOS | −1.051374 | −1.551374 |
| Five-site star | −0.828427 | −1.328427 |
| Uniform \(3\times3\) Anderson, canonical | −0.796690 | −1.031007 |
| Four-plaquette \(3\times3\) Anderson, grand canonical | −0.725695 | −0.972189 |
| Nonuniform \(3\times3\) SOS, separately optimized | −0.678731 | −0.966536 |

The exact star result at half filling is \(2-2\sqrt2\) [Cortes et al., Eq. (40) and Table 19](https://arxiv.org/pdf/2612.19634v1#page=66). At \(7/8\), reusing the nonuniform half-filled kernel gives −1.178731. The substantial gain from reoptimization illustrates the importance of the chemical potential and of how onsite weights are distributed.

The interacting reference column through \(U=8\) and at \(U=12,n=1\) uses J. P. F. LeBlanc et al., [*Phys. Rev. X* **5**, 041041 (2015), Tables II and V](https://arxiv.org/pdf/1505.02290#page=23). Their half-filled DMRG values at \(U=2,4,8,12\) are −1.176(1), −0.8605(5), −0.5241(1) and −0.3689(1). At \(U=8,n=7/8\) they give DMRG −0.759(4) and caution against interpreting their DMET extrapolation at this point. A later comparison by B.-X. Zheng et al., [*Science* **358**, 1155–1160 (2017), Fig. 1 and preceding text](https://arxiv.org/pdf/1701.00054#page=7), places the four methods within −0.767 ± 0.004. Off half filling, the constrained path can introduce systematic bias.

At \(U=12,n=7/8\), the [same paper's Fig. 6B](https://arxiv.org/pdf/1701.00054#page=17) gives relative stripe energies. For absolute values see B.-X. Zheng, [*Density Matrix Embedding Theory and Strongly Correlated Lattice Systems*, Table 5.4, p. 126](https://arxiv.org/pdf/1803.10259#page=147). The wavelength-eight stripe gives the DMRG value above and −0.6458(6) by twist-averaged AFQMC on \(16\times8\). These are finite-width comparisons. A further finite-system check is −0.6255 by variational Monte Carlo for wavelength six on \(48\times6\) [V. Marino, F. Becca and L. F. Tocchio, *SciPost Phys.* **12**, 180 (2022), Table 2, \(t'=0\)](https://doi.org/10.21468/SciPostPhys.12.6.180). All simulation values are estimates with method-specific uncertainties.

Two scope distinctions matter. [Anderson et al., arXiv:1207.4847, p. 10](https://arxiv.org/pdf/1207.4847#page=10) test the two-particle RDM approximation on a periodic \(4\times4\) lattice. Barthel and Hübener, arXiv:1106.4966, Fig. 3 and Eq. (14) treat a spinless \(t\)–\(V\) model. Neither numerical experiment gives an infinite-lattice lower bound for the spinful onsite model in the table.

**Retrieval log.** All times are UTC on 2026-12-29. Han and Cortes Table 17 were retrieved at 21:34:50, LeBlanc Tables V and II at 21:34:50 and 21:34:57, Zheng et al. at 21:35:14–21:35:18, [Marino et al., full text](https://iris.polito.it/retrieve/handle/11583/2970183/65f020d0-cab4-44d2-80c7-0b7500e53802/SciPostPhys_12_6_180.pdf#page=10) at 21:35:18, Cortes Eq. (40) and Table 19 at 21:35:27, Zheng Table 5.4 at 21:35:50, the Valentí et al. abstract at 21:36:23, and Anderson et al. and Barthel–Hübener at 21:36:30.

