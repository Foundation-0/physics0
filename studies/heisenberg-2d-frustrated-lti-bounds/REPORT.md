# Report: exact-rational thermodynamic-limit bounds for 2D frustrated spin-1/2 Heisenberg antiferromagnets

**Convention.** S = sigma/2, H = sum J_ij S_i . S_j, J1 = 1. A singlet bond has energy -3/4, a triplet +1/4. In the sigma . sigma convention every energy is four times larger. All energies are per site, and e0 denotes the ground-state energy per site in the thermodynamic limit (TL).

## 1. Results

Every number in the bound columns is proved by a JSON certificate that `verify_heisenberg_lti.py` checks with integers and fractions only. Decimals are exact unless marked approximately.

### 1.1 Lower bounds

| System | Certificate | e0 >= | Decimal | Sites | Orbits | Blocks | Max dim | Tag |
|---|---|---|---|---|---|---|---|---|
| square J2=0 | `square_J2_0p0_b16` | -3471839/5000000 | -0.6943678 | 16 | 324 | 8 | 1709 | N0 |
| square J2=1/4 | `square_J2_0p25_b16` | -184563/312500 | -0.5906016 | 16 | 324 | 8 | 1709 | N2 |
| square J2=1/2 | `square_J2_0p5_b16` | -159417/312500 | -0.5101344 | 16 | 324 | 8 | 1709 | N2 |
| square J2=11/20 | `square_J2_0p55_b16` | -1009067/2000000 | -0.5045335 | 16 | 324 | 8 | 1709 | N2 |
| square J2=3/5 | `square_J2_0p6_b16` | -2521953/5000000 | -0.5043906 | 16 | 324 | 8 | 1709 | N2 |
| square J2=1 | `square_J2_1p0_r44` | -7698361/10000000 | -0.7698361 | 16 | 7 | 10 | 1632 | N2 |
| kagome | `kagome_k14` | -915439/2000000 | -0.4577195 | 14 | 251 | 4 | 868 | N0 |
| triangular | `triangular_t14` | -58359/100000 | -0.5835900 | 14 | 143 | 8 | 460 | N0 |
| chain J2=0 | `chain_J2_0p0_13site` | -279623/625000 | -0.4473968 | 13 | 281 | 2 | 868 | N0 |
| chain J2=1/2 | `chain_J2_0p5_majumdar_ghosh_3site` | -3/8 | -0.375 | 3 | 2 | 2 | 2 | N0 |

Weaker auxiliary certificates, kept as independent tests and for the mutation suite:

| System | Certificate | e0 >= | Decimal | Sites | Orbits | Blocks | Max dim |
|---|---|---|---|---|---|---|---|
| square J2=1 | `square_J2_1p0_b16` | -7705733/10000000 | -0.7705733 | 16 | 8 | 8 | 1709 |
| square J2=1/2 | `square_J2_0p5_aux_diamond13_6spin` | -5175551/10000000 | -0.5175551 | 13 | 275 | 5 | 424 |
| kagome | `kagome_aux_star12` | -2322261/5000000 | -0.4644522 | 12 | 6 | 8 | 131 |
| chain J2=0 | `chain_J2_0p0_aux_8site` | -4563867/10000000 | -0.4563867 | 8 | 5 | 4 | 23 |

The J2=1 certificates use 2-spin gauge terms only. The other `b16`, `k14`, `t14` and 13-site chain certificates also use 4-spin terms, and the diamond uses 4- and 6-spin terms.

### 1.2 Two-sided exact brackets for the square-lattice J1-J2 model

| J2 | e_LB | e_UB | Upper fraction | Width |
|---|---|---|---|---|
| 0 | -0.6943678 | -0.5743254 | -2871627/5000000 | 0.1200424 |
| 1/4 | -0.5906016 | -0.5187188 | -1296797/2500000 | 0.0718828 |
| 1/2 | -0.5101344 | -0.4690973 | -4690973/10000000 | 0.0410371 |
| 11/20 | -0.5045335 | -0.4603138 | -2301569/5000000 | 0.0442197 |
| 3/5 | -0.5043906 | -0.4520883 | -4520883/10000000 | 0.0523023 |
| 1 | -0.7698361 | -0.5014150 | -100283/200000 | 0.2684211 |

The upper ends are simple product states of 4x4 tiles. They are far from the best variational energies and serve only to close the bracket with exact arithmetic. For the other lattices the verifier uses the elementary upper bound -3/8 (a product of nearest-neighbour singlets).

### 1.3 Priority accounting

All five positive-J2 square lower bounds strictly improve every located exact-rational thermodynamic-limit bound as of 30 December 2026. The comparisons below use the S = sigma/2, J1 = 1 convention throughout.

**Square J2 = 1/4.** Our bound -184563/312500 = -0.5906016 improves on -0.638375 from Zenodo 25774407 Remark 2 (interpolation between the zero-coupling star and the 0.40 row) and on -0.611702901875 obtained by combining the J2=0 record from Zenodo 25023397 with the 0.40 row. Upper bound: -0.5187188.

**Square J2 = 1/2.** Our bound -159417/312500 = -0.5101344 improves on -0.5563 exact TL in Zenodo 25563872 and 25774407, on -0.541429 numerical TL in Zenodo 25526038 Remark 5.3, and even on the finite 10x10 floating-point SDP value -0.510813 in Wang et al. 2026 (SciPost Phys. 21, 074, Table 12). Upper bound: -0.4690973.

**Square J2 = 11/20.** Our bound -1009067/2000000 = -0.5045335 improves on -0.5508 from Zenodo 25774407 Remark 2 (midpoint interpolation between 0.50 and 0.60) and on the 10x10 FP SDP value -0.504854. Upper bound: -0.4603138.

**Square J2 = 3/5.** Our bound -2521953/5000000 = -0.5043906 improves on -0.5453 exact TL in Zenodo 25563872 and 25774407, and on the 10x10 FP SDP value -0.505984. Upper bound: -0.4520883.

**Square J2 = 1.** Our bound -7698361/10000000 = -0.7698361 improves on -0.7962 exact TL in Zenodo 25563872 and 25774407. It remains weaker than the finite 10x10 FP SDP value -0.717637. Upper bound: -0.5014150.

**N0 results.** The triangular bound -0.5835900 is tighter than the archival Zenodo records -0.584281 (Zenodo 25027064) and -0.5967 (Zenodo 25643657), but stronger posted claims (-0.568440 and -0.568445) exist whose arithmetic was not independently replayed. It is conservatively tagged N0.

The kagome bound -0.4577195 is weaker than Zenodo 25721159 (-0.45188) and posted claims (-0.446080), tagged N0. The square J2=0 bound -0.6943678 is weaker than Zenodo 25023397 (-0.678874405), tagged N0.

The chain J2=0 bound -0.4473968 is weaker than the exact Bethe-Hulthen value 1/4 - ln 2 = -0.4431472, tagged N0. The chain J2=1/2 bound -3/8 equals the exact Majumdar-Ghosh dimer value, tagged N0.

## 2. The decomposition theorem

**Setting.** Lambda is the chain, square, triangular or kagome lattice, embedded in Z or Z^2. P is its translation group and c the number of sites per unit cell (c = 3 for kagome, otherwise 1). G0 is the point group used (order 2 for the chain, 8 for square, 12 for triangular and kagome).

A monomial is a finite set m = {{i1,j1},...,{ir,jr}} of pairwise disjoint site pairs, standing for the operator product of S_ik . S_jk; its factors commute. The space group acts on monomials. For an orbit O let nu_O be the number of members of O per unit cell. Let J_O = J1 or J2 if O is the corresponding bond orbit, else 0.

**Theorem 1.** Let C be a finite cluster and W = sum_m w_m m a real combination of non-empty monomials supported on C such that the sum of w_m over each orbit O equals nu_O J_O. If W >= c e on the full Hilbert space of C, then for every periodic lattice Lambda_N = Lambda/P' with P' a finite-index subgroup of P such that every image gC (g in G0) maps injectively into Lambda_N, we have H_N >= N e, that is E0(N)/N >= e.

*Proof.* Fix a monomial m' of an orbit O and a member m of O. The number of pairs (g,t) in G0 x P with tau_t g m = m' does not depend on m or m'; it is the order s_O of the stabiliser of m' in the space group, which is finite because m' is a finite set.

Counting orbit members per unit cell gives nu_O = |G0|/s_O (orbit-stabiliser). So in the formal sum over g and t of tau_t g(W), the coefficient of m' is s_O times the orbit sum of w_m, which equals s_O nu_O J_O = |G0| J_O.

Hence, as an identity between formal sums over the infinite lattice, averaging over G0 and summing over P gives exactly H. Now reduce modulo P'. By injectivity each gC becomes |C| distinct sites of Lambda_N, so gW becomes an operator unitarily equivalent to W, tensored with the identity on the other sites.

The sum over t becomes a sum over P/P', which has N/c elements, and the right-hand side becomes the periodic Hamiltonian H_N. Therefore H_N = (1/|G0|) sum_g sum_t tau_t g(W) >= (1/|G0|) |G0| (N/c) c e = N e.

Periodic rectangles need no rotation symmetry: only gC, not Lambda_N, is rotated. The 16-site cluster `b16` (rows of 4, 4, 4, 2, 2 sites) embeds in every LxL torus with L >= 5, and the 4x4 square in every one with L >= 4.

**Scope of "all finite N".** The bound holds for every periodic lattice into which the cluster embeds. It is not claimed for smaller tori, where the reduced operator is undefined, nor for open boundaries, whose energy per site carries an O(boundary/N) correction. Neither restriction affects the limit.

**Corollary 1 (thermodynamic limit).** e0 = lim E0(N)/N exists along periodic LxL lattices and e0 >= e.

*Proof.* Cut a large box into lxl boxes. Removing the bonds between boxes changes the energy by at most (number of removed bonds) max|J| 3/4, which is O(1/l) per site; the same holds for wrap-around bonds. So the energies per site are Cauchy and the open and periodic limits agree. For large L the cluster embeds and Theorem 1 applies.

**Corollary 2 (all J2 between certified points).** If W_a, W_b on the same cluster satisfy Theorem 1 at couplings a, b with constants e_a, e_b, then (1-lambda)W_a + lambda W_b satisfies it at (1-lambda)a + lambda b with (1-lambda)e_a + lambda e_b.

So the piecewise-linear interpolation of the lower bounds is a rigorous lower bound for every J2 in [0,1]. (For different clusters use concavity of e0 in J2, a limit of minima of functions affine in J2.) For example e0(2/5) >= (2/5)(-0.5906016) + (3/5)(-0.5101344) = -0.54232128.

**Applying it to each lattice.**

| Lattice | Coordinates and sites | c | Bonds per unit cell (nu_O) |
|---|---|---|---|
| chain | Z | 1 | J1: 1, J2: 1 |
| square | Z^2 | 1 | J1: 2, J2 (diagonals): 2 |
| triangular | Z^2, neighbours +/- (1,0), +/- (0,1), +/- (1,-1) | 1 | 3 |
| kagome | the same Z^2 without points having both coordinates even; P = (2Z)^2 | 3 | 6 |

The verifier computes nu_O itself from the stabiliser count; it does not read it from the certificate.

**How the sum rule is checked.** Certificates store W through swaps P_ij = 2 S_i . S_j + 1/2 of disjoint pairs: W = (1/D)(c_I + sum_k c_k product of P_ij over pi_k) with integers c_k, c_I. The verifier expands every product into monomials with rational coefficients, reduces each monomial to a canonical representative under the space group, and compares every orbit sum with nu_O J_O.

The identity coefficient must be 0. Matching coefficients suffices; linear independence of the monomials is not needed.

As a separate check, `--torus-check` sums all translated and rotated copies of W on a concrete torus, applies the sum to explicit basis states, and compares the result with H built from the bond list. It does no orbit counting.

## 3. Reducing positivity to small blocks

**Lemma 2 (middle S^z space suffices).** Let W commute with total spin, let n = |C|, and let m0 = 0 for n even, 1/2 for n odd. If W >= e on the space S^z = m0, then W >= e everywhere.

*Proof.* From [S+,S-] = 2S^z one has S+S- = S^2 - (S^z)^2 + S^z, and S^2 = S-S+ + (S^z)^2 + S^z >= m^2 + m on the space S^z = m. So for a unit vector psi with S^z psi = m psi, ||S- psi||^2 = <S^2> - m^2 + m >= 2m.

If m > 0 and W psi = lambda psi, then S- psi is nonzero and is an eigenvector with the same lambda and S^z = m-1. Repeating, lambda occurs at m0. (For n odd, m runs over half-integers and the descent stops at 1/2.) Negative m follows by the global spin flip, which commutes with W.

W is a combination of permutations of tensor factors, so it commutes with total spin by construction. The verifier additionally evaluates [S+,S-] = 2S^z on all basis states of 1 to 6 spins, and [W,S-] = 0 on all basis states (n <= 8) or on four explicit states (n > 8).

**Spatial symmetry.** Let G be the listed group of cluster permutations. The verifier checks that each one is the restriction of a lattice symmetry and that G is closed. Orbit representatives are expanded over G, so W is G-invariant by construction.

For an elementary abelian subgroup K of G and each real character chi of K (combined with the +/- eigenvalue of the spin flip when n is even), the vectors v_a = sum_g chi(g) g|s_a>, one for each compatible orbit of basis states, span the chi-sector. Vectors from different orbits have disjoint supports, so the block of W in this basis is an integer matrix up to one common factor.

When G has order 8 (the dihedral group of the square), the four real one-dimensional characters of G are used, together with one character chi of a four-element subgroup that is not invariant under conjugation. The conjugate character gives a unitarily equivalent block, so this block is checked once and counted twice.

Completeness is checked, not assumed: every chi is tested to be multiplicative; any two sectors are orthogonal because some common group element has different characters on them; the dimensions, with multiplicity, add up to that of the S^z = m0 space.

So W >= c e on the whole space follows from positivity of all blocks. For 16 sites the middle space has dimension 12870 and the largest block 1709.

## 4. Exact positivity

Let e = c e_LB and D e = p/q in lowest terms. The verifier forms the integer matrix of q(sum c_k pi_k + c_I) - p on each sector, that is qD(W - e) in the orbit basis, then rescales each basis vector by a positive integer so that the vector lengths are nearly equal. This is a congruence and preserves the signs of the eigenvalues.

**Blocks of dimension <= 24: rational LDL^T.** Exact elimination over fractions gives A = LDL^T with L unit lower triangular. The verifier requires every D_jj >= 0 (and a zero column when D_jj = 0), then multiplies LDL^T back and compares it with A entry by entry.

**Larger blocks: integer Cholesky with a dominated remainder.** Scale A by a positive integer so that its diagonal lies below 2^60, and let sigma = n 2^29 for block size n.

**Lemma 3.** Let U be an integer upper-triangular matrix with positive diagonal and A - sigma I = U^T U + R exactly, with R_jj >= 0 and sum of |R_ij| over i != j at most sigma for every j. Then A >= 0.

*Proof.* A = U^T U + (sigma I + R). The matrix sigma I + R is symmetric with diagonal entries at least sigma >= sum of |R_ij| over i != j, so it is diagonally dominant and positive semidefinite.

U is built row by row. With exact residuals d_j (diagonal) and x (off-diagonal), take u_j = floor(sqrt(d_j)) by integer square root, requiring d_j > 0, and U_ji the nearest integer to x/u_j by floor division. Then R_jj = d_j - u_j^2 >= 0 and |R_ji| <= floor((u_j+1)/2). The verifier sums these bounds for each row and compares them with sigma.

**Machine words and the signed-slot guard (F1).** Rows are packed into one large integer with 64-bit slots, so residuals are computed modulo 2^64 per slot. The hardened verifier enforces four guards.

First, every nonzero value passed to the packer must have magnitude below 2^63 (the signed slot bound). Second, every partial signed projection sum, including columns later discarded, is bounded by the total absolute coefficient sum T, and T < 2^63 is required before packing.

Third, large rows must have maximum absolute entry below 2^61 before packing and after positive scaling. Fourth, before storing row k of U, every updated column sum of squares must be below 2^62.

By Cauchy-Schwarz every partial sum of products is then below 2^62 in absolute value; with |A_ij| < 2^61 and sigma small, the true residuals lie inside (-2^63, 2^63) and equal the computed ones. The guard is conservative: it may decline a valid very large input whose cancellations would fit. The largest T among the 14 lower-bound inputs is 3,060,422,208 on the 13-site diamond.

The Cholesky blocks prove A >= 0, which is all Theorem 1 needs. No strict inequality e0 > e_LB is claimed.

### 4.1 Rounding of the numerical solutions, and the repaired margin

The gauge coefficients came from a floating-point optimisation that plays no role in the proof. They are rounded to integers over D = 12 2^24 (or 60 2^22, so that 11/20 and 3/5 are representable). One coefficient of each lattice orbit is then solved exactly from the sum rule, and e_LB is lowered by a small margin.

Three earlier 16-site files were rejected with "block not positive". Their margin had been computed for an earlier verifier version with a smaller shift sigma. The shift costs about (n/2^31) times the largest diagonal entry of W - e, and the integer length rescaling can cost a further factor of up to 9/8.

The margin now uses 1.2 times the shift cost plus 2 10^-8, about 10^-6 in total. The verifier was not relaxed. The rejected files were replaced.

## 5. Exact variational upper bounds

**Theorem 4.** Let psi be a real vector on a 4x4 tile with S^z = 0, invariant under the global spin flip, and let H_tile contain the J1 and J2 bonds inside the tile. Then e0(J2) <= <psi|H_tile|psi> / (16 <psi|psi>).

*Proof.* Tile an LxL torus, L a multiple of 4 and L >= 8, with copies of psi. Flip invariance gives <S_i^z> = 0, and S^z psi = 0 gives <S_i^+-> = 0. For a bond between different tiles <S_i . S_j> = <S_i> . <S_j> = 0. So the energy is (L^2/16) times the tile energy, and E0(N)/N is at most the stated value. Let L go to infinity.

The certificates list integer amplitudes on orbits of basis states under the spin flip, the two reflections and the transposition. The verifier expands the orbits, evaluates the quotient as a fraction, and compares it with the claimed value.

The bound -3/8 for the other lattices is the same argument with singlets on a nearest-neighbour dimer covering.

## 6. Verification

Requires Python 3 with the standard library only. From this directory:

```
sha256sum -c SHA256SUMS
python3 -I -B verify_heisenberg_lti.py --jobs=4
python3 -I -B independent_heisenberg_recheck.py
python3 -I -B verify_heisenberg_lti.py --torus-check
python3 -I -B -W error mutate_heisenberg_lti.py
python3 -I -B check_boundaries_v2.py
```

The independent verifier and boundary suite require `CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS="1"` and `OPENBLAS_NUM_THREADS="1"`.

### 6.1 Parity of three interpreter modes

The main verifier was run in three modes: `-I -B`, `-I -O -B`, and `-I -B -W error`. All three returned exit 0 with empty stderr and byte-identical stdout, saved as `verification.txt` with SHA-256 `6c866004d53fac57e95d11acad651705bd2e6c7af3e4b98b816025ffff7d1e52`. Result: 20 of 20 files verified (14 lower, 6 upper bounds).

The independent verifier was run in the same three modes. All three returned exit 0 with empty stderr and byte-identical stdout, saved as `independent_verification.txt` with SHA-256 `f712002cac2e31399c5b0df4f294895b09dbfd9cbc5bcaa516b04bbb773c1dbf`. Result: PASS 14 lower, 6 upper.

The torus check accepted all 14 lower-bound certificates, exit 0, output SHA-256 `fddbe14cc2a395f1fba9ef7a0061c5d1bed63ef3a6a435460c846aa7b89f17bd`.

### 6.2 Mutation audit

`mutation_audit.txt` holds the full output.

The source audit found no float literal, true division, assert statement, or import beyond `hashlib, json, os, sys, fractions, math` in the verifier; the mutation script is clean as well.

All 20 unmutated certificates are accepted (positive controls). All 242 distinct mutants touching all 20 files were rejected, 0 survivors, exit 0.

Each lower-bound file is attacked by raising e_LB by 2 10^-5, by changing or deleting single coefficients, by changing the identity term or J1, by moving a site, and, where possible, by a zero-sum gauge move that keeps the sum rule and so tests positivity alone.

Further mutants damage the verifier at run time: dropped or doubled symmetry sectors, a wrong character, broken spin symmetry, altered matrix entries, a removed shift.

### 6.3 Boundary suite

`boundary_audit.txt` holds the full output. Five required boundary cases are rejected in all three R4 modes with exit 1 for the stated reasons: `wide_indefinite` (signed projection slot bound), `repeated_key` (repeated JSON key), `boolean_permutation` (permutation indices), `unknown_coupling` (upper couplings), `negative_tile` (tile).

Twenty-five additional boundary rejections and one positive control (a valid large unbounded diagonal, accepted) also pass.

## 7. Limitations

1. The bounds are limited by cluster size. The remaining gap to numerical estimates is about 0.013 at J2 = 1/2 and larger elsewhere.

2. The gauge coefficients are not fully optimised. The optimiser's own (uncertified) model values suggest that the same cluster with 4-spin terms could gain at most about 5 10^-5 at J2 = 1/2, but up to about 8 10^-4 at J2 = 0.55 and 5 10^-4 at J2 = 0.6. At J2 = 1 no 4-spin solution was completed.

3. The verifier is a Python program and has not itself been formally verified. Trust rests on its source, the Python integer implementation, the independent zero-shared-code re-verification, and the arguments above.

4. The comparison with prior work covers what a search on 2026-12-30 found. Third-party certificates were not re-run.
