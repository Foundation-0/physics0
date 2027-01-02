# Independent Exact-Arithmetic Audit 17: Certified Results and Errata


| Claim | Verdict | Decisive evidence or restriction |
|---|---|---|
| First source | Missing | The requested file was absent. Only the claims in the request could be tested. |
| Regular covers | Certified for explicit models | Rank collisions at 32 and 36. Five distinct rank triples classify the 168 connected labeled triples on the complete four-vertex base. |
| Cylindric atoms | Count certified, scope limited | 8, 56, 682, 11002. The count alone cannot establish rigidity. |
| Twistor and Cayley | Repaired | Exterior rank 15, all 105 brackets. The determinant converse requires a traceless domain and an invertible I−X. |
| Tensor speeds and nonlinear grid | Conditional | Ratios and a manufactured 125-cell example pass. Original actions and lattice data are unavailable. |
| Both 192-bit CSS codes | Certified | Exact distances 16 in both directions, dimensions 20 and 16. Use the stated indexing and separate Tanner graphs. |
| Dihedral orbits | Repaired | The three triangle profiles refine to four actual check orbits. |
| Odd-prime census | Repaired | 62/64 and 79/79 sharp on Fricke minus at good primes. At 2089 the unrestricted 9-fold claim is false. |
| Class modules | Repaired | At 1297 the dimension is ten over the binary field. At 2089 a different test recovers a trace-compatible space. |
| Fields and indices | Certified for the named levels | Both wreath groups, five symmetric groups and both exact nine-digit indices. No priority claim. |
| Progression optimum | Certified on both intervals | Explicit witness and exhaustive five-term forcing at 178. Only the lower bound 1132 for six terms is certified. |
| Seven sequences | Universal label falsified | All seven maxima reproduced with a specified Toeplitz example. Mixed digit parity is binary automatic. |
| Size-coloring minimum | Certified under stated definition | First excess at 11, exact minima through 16. Unrestricted antichain bound falsified. |
| Plane arcs | Partial | All seven arc sizes verified. Matrix, benchmark and vectors unspecified. The claimed spectral fractions and minimality remain open here. |
| Quaternion graphs | Certified with conventions | All 125 intersection counts, moments, ranks and two pinned rounds. The second round separates. |
| Symplectic theorem | Certified with scope | Dimension ten is maximal, unique up to conjugacy in the compact case. The formula needs a scalar division. |

## Scope and evidence

Only the second and third requested claim sheets were available at their exact locations. The first requested location did not exist. A differently named candidate was left unopened. No other source in any claim directory, earlier implementation, exported data, online source or external computation was used. All numerical checks below were constructed anew. The first group of results responds to the mathematical statements in the request and cannot authenticate an unseen sheet. Metadata about source lines, runtimes, file digests, exports and historical records is outside these checks.

A certificate here combines a finite computation with the proof given below. The number-theoretic interpretations explicitly invoke standard structural theorems. They are not formal reproofs of those theorems. A successful execution verifies the stated checks, including counterexamples. It does not certify any unspecified convention.

## First group of claims

### Regular group covers

Use a spanning tree with identity voltages, oriented cotree edges in lexicographic order, and right multiplication along an edge, with the inverse on reversal. For the complete graph use the tree at vertex zero. For the complete bipartite graph use all edges incident to vertex zero or vertex three, the first vertex of each part. This model has one group state per vertex. A product-constrained triple gadget is a different construction.

Encode quaternions by 0 through 3 for 1, i, j, k and add four for negatives. For permutations use lexicographic image tuples on 0,1,2 with composition from right to left. Use field characteristics 2, 3 and 5 in that order.

| Base and group | Cotree voltages | Common rank triple | Distinguishing ordered pairs |
|---|---|---|---|
| Complete graph, quaternions | (1,2,3) and (1,2,7) | (32,27,29) | Adjacent with one common neighbor, 0 versus 48 |
| Complete bipartite graph, permutations | (0,1,3,3) and (0,1,3,4) | (26,26,26) | Nonadjacent distinct with two common neighbors, 48 versus 24 |

Each pair is connected. The twists preserve the abelianization, since the central sign is a commutator in the first group and the two changed permutations have the same parity in the second. The second twist need not be central. The counts separate in the first pair-refinement round. The rank computation uses normalized pivot rows and packed 16-bit digits. The maximum accumulated digit is bounded by 1 plus the number of vertices times the square of one less than the characteristic.

For the permutation group on the complete graph, scan all 216 triples. Connectivity is checked by reachability. Changing the base ordering to i,j,k,l and renormalizing the tree reads the products around the triangles i→a→b→i with ab equal to jk, jl, kl. Simultaneous conjugation and these base changes preserve the lift by relabeling the fibers. The five disjoint orbits are as follows.

| Rank triple | Connected labeled triples |
|---|---:|
| (16,20,20) | 6 |
| (20,21,23) | 72 |
| (20,22,21) | 36 |
| (24,22,23) | 36 |
| (24,22,24) | 18 |

Thus none of the 168 has a rank-matched nonisomorphic partner in this census. This proof uses actual equivalences within each orbit. Equality of ranks alone would not suffice.

### Cylindric algebra

Write the base as k labeled pairs. On a k-tuple retain its sequence of pair labels and the relative bits within each used label. Independent flips of the pairs have these records as orbits. If r labels occur there are S(k,r) partitions of coordinate positions, (k)_r injections into the labels and 2^(k-r) relative choices. The Stirling recurrence is S(k,r)=r S(k-1,r)+S(k-1,r-1), obtained by adjoining the last position. Thus the displayed sum counts these atoms **before** the additional two. Adding two gives 8, 56, 682, 11002, and then 217394 at six.

For an explicit full-square realization when k is at least two, split the two all-distinct records with label word the identity or the first transposition into even and odd bit parity. Each piece has the same projection as the unsplit record after deleting any one coordinate. Thus cylindrifications of atoms remain unions of atoms, and diagonal equalities remain recognizable. The verifier enumerates every tuple through dimension five and checks that each coordinate line through an atom encounters the same set of atoms. This proves existence. The full power set on the same square instead has (2k)^k atoms.

For the unsplit algebra, unary atoms identify the k labels. Diagonal equality transfers those labels to each other coordinate by intersecting with a diagonal and projecting. Labels and diagonal equalities determine every unsplit atom, so the automorphisms in this signature are exactly the simultaneous label permutations. In the split example only two label permutations preserve the selected pair of words. Each new parity pair can independently be swapped as an abstract pair of atoms, since both members have the same projections and diagonal memberships. Thus even this concrete atom count does not imply the claimed symmetry. NOR determines Boolean negation and hence the Boolean operations. An additional operator must be defined to determine which permutations survive. No definition of the fifth operator was available, so its specific rigidity is unverified.

### Tensor symbols and a manufactured nonlinear grid

For the conditional speed calculation take a diagonal tensor symbol with positive time and spatial coefficients K and G. Its coordinate speed squared is G/K. If matter measures the coordinate light speed as M, the relative squared speed is G/(K M²). Equal coefficients and M=1 give 1. Equal coefficients and M=101/100 give 10000/10201. The latter also corresponds to M=exp(2φ) with that chosen value. Neither a field equation nor those coefficients follow from a theory name. Without an action, frame, background and couplings these are arithmetic consistency checks only.

For an independent nonlinear test on cells with coordinates 0 through 4 use unit spacing, analytic ghost values and potential

    Φ_E(x,y,z) = (3+E)x + 2(-1)^(x+y+z),     E in {0, 9/2}.

At each face take a normal forward difference and the mean of the two adjacent centered transverse differences. Use the AQUAL flux g |g|/(1+|g|) with acceleration scale one. All square roots are checked by squaring rational values. The transverse oscillations cancel. On the y and z faces the norms are 5 and 17/2 in the two cases. The divergence is outgoing minus incoming flux. Summation cancels all interior faces, leaving the independently summed boundary flux.

The two totals are −479/24 and −94792/4275. Using the first divergence as manufactured source, the second residual is −75761/34200 on 63 cells and its opposite on 62. This is a nonzero external-field response of the discretization, with a signed manufactured source. It is not a reproduction of an unspecified physical source, boundary condition or solver residual.

## Codes, Hecke arithmetic and number fields


### Binary CSS distances and group conventions

**Certified under explicit indexing.** Use zero-based group indices \(4i+t\) on \(C_{24}\times C_4\), and \(12(4e+r)+t\) for \((R^r S^e,t)\) in \(D_4\times C_{12}\), with \(R^4=S^2=1\) and \(SRS=R^{-1}\). Row \(g\) of \(H_X\) uses \((Ag,gB)\) in two separate blocks for the two support tuples as printed. Write these blocks as \(L,R'\). Left and right actions commute, so \(H_Z=[(R')^T,L^T]\) gives \(H_X H_Z^T=0\) in characteristic two. Both matrices have row weight eight and column weight four. For each matrix separately, rows intersect in at most one coordinate and some adjacent row pair has more than two common neighbors in the row intersection graph. Only two can be through the same shared bit, proving Tanner girth six. The combined Tanner graph has four-cycles since nonzero cross-check intersections have even cardinality.

The dihedral convention is common but not canonical. Keeping the same integers and using \(12(2r+e)+t\) gives \(k=10\) and a four-cycle. Making \(t\) the major index, \(8t+4e+r\), gives \(k=8\) and a four-cycle. Inverting only the right support gives \(k=14\). Inverting both corresponds to interchanging the checks and swapping blocks.

| Construction and kernel | Ranks X, Z | Retained words at lengths 24, 48, 96, 192 | Final multiplicities for weights 0, 8, 14 |
|---|---|---|---|
| Abelian X | 86, 86 | 19670, 186049, 1360, 26 | 1, 1, 24 |
| Dihedral X | 88, 88 | 4896, 44669, 1305, 53 | 1, 4, 48 |
| Dihedral Z | 88, 88 | 4896, 44669, 1305, 53 | 1, 4, 48 |

These are counts after symmetry reduction, with possible redundant representatives. Here is why the search covers all relevant logical classes.

1. The all-ones vector belongs to each check row span at each stage, so all kernel words have even weight. A lower-bound search only needs weight at most 14. Use the four groups in each printed chain. Project by summing bits on each fiber modulo two, separately by block. Each group shift intertwines this projection, including the inverse shifts for the transposed blocks. Thus kernel words project to kernel words of no greater weight.
2. At length 24 enumerate an echelon kernel basis by a binary Gray walk over all coefficient choices. Reduce only by translations that lift to central translations of the full group. Use all 12 translations in the abelian case and only the three cyclic translations in the dihedral case.
3. At each doubling a fixed projected word \(w\) has one canonical lift choosing the first copy of every supported bit. Every other lift toggles both copies of some subset. For nonzero \(w\), translating by the central involution of that stage exchanges copies globally, so fix the first supported bit. This involution itself lifts to a central translation of the final group, including the lift of the central half-turn from the dihedral stage. For zero projection every lift duplicates an entire parent kernel word of weight at most seven. These are available from the same parent list, including representatives for the zero word.
4. On the remaining supported positions all pair toggles are free in weight. Gaussian elimination on their syndromes records the toggles and a basis of all dependencies. The unsupported positions permit at most \(b=(14-|w|)/2\) toggles. For \(b\le1\) test directly. Otherwise reduce their syndromes modulo the free columns and match complementary sums. Every sorted subset of size \(j\le b\) has a unique split into a prefix of length \(\lfloor j/2\rfloor\) and the remaining suffix. The search includes empty lists, requires the prefix to precede the suffix strictly, and retains every collision. Recover all free solutions by adding all dependencies. Central translations preserve both CSS row spaces, so any omitted equivalent word has the same stabilizer status as its representative.

All final representatives reduce to zero modulo the opposite row basis. The verifier supplies explicit weight-16 words and checks zero syndrome and nonzero opposite-row remainder. In the abelian case, coordinate inversion followed by a block swap explicitly interchanges both row sets. This proves both distances in both codes, with \(k=192-\operatorname{rank}H_X-\operatorname{rank}H_Z\) respectively 20 and 16. Their exact \(kd^2/n\) values are \(80/3\) and \(64/3\). The displayed decimals are rounded. If the comparisons use \([[144,12,12]]\) and \([[288,12,18]]\), the relative increases are \(11/9\) and \(79/81\). The one-third size reduction refers to the second baseline only. The sheet does not specify those baseline parameters, the 168-bit supports or the exported artifacts, so these comparisons are conditional and the export is unverified.

**Orbit wording needs tightening.** In either dihedral check intersection graph every vertex belongs to 78 triangles. The multiset of common-neighbor counts over incident edges instead gives class sizes 24, 24, 48. Group the same counts by shared bit, preserving the sorted triple for each bit, and the classes split to four of size 24. Label each bit by the multiset of incident refined check labels paired with their triples for that bit. This gives eight classes of size 24. Central translations act freely in orbits of size 24, so the refined classes are exact orbits for incidence automorphisms, even for a single check type. The coarse partition alone excludes a transitive abelian group presentation up to row and column permutations. Arbitrary invertible changes of stabilizer generating sets do not preserve this test.

The abelian supports are (0,1,4,91) and (0,5,25,42), with quotient orders 6×2, 12×2, 24×2, 24×4. The dihedral supports are (0,12,29,69) and (0,39,46,53). First quotient by the central half-turn and reduce the cyclic coordinate modulo three, then restore the dihedral group, then lift the cyclic factor to six and twelve. For clarity, the explicitly checked zero-based logical supports are listed here. A kernel of X certifies a Z-type operator and conversely.

| Kernel | Support of a nonstabilizer of weight sixteen |
|---|---|
| Abelian X | 12,14,36,38,60,62,84,86,109,111,133,135,157,159,181,183 |
| Dihedral X | 1,7,14,20,37,43,76,82,121,122,127,128,137,143,180,186 |
| Dihedral Z | 1,7,16,17,22,23,48,54,101,107,124,130,137,143,158,164 |

For the mentioned 168-bit parameters, 18·14²/168=21 is arithmetic only. Neither distance nor export fidelity can be established from that triple alone.

### Odd primes and class modules

**The sign and prime set matter.** Work in weight two at prime level p with trivial character, Fricke sign −1 and one complex conjugation sign. Write m=(p−1)/gcd(p−1,12), e=v_q(m), and D(ell)=v_q det(T_ell−(ell+1)I). A good prime ell differs from p, is not 1 modulo q and is not a qth power modulo p. We allow ell=q when it satisfies these tests. The factor reported here is q raised to the excess of the minimum D over e. These definitions supply missing hypotheses.

The fresh computation uses right Manin symbols with bottom row (1,i), quotienting by i↦−i and antisymmetry under i↦−1/i. The symbols 0 and infinity are boundary terms and cancel on cuspidal paths. The triangle has indices i, −1−1/i and −1/(i+1). Inversion reverses it, so one representative suffices. Dividing each relation by its content preserves the torsion-free quotient, and all resulting pivots are units. The rank agrees with the prime-level genus. The path from infinity to i/p computes minus Fricke by continued fractions since the starting path is from −1/i to zero. Quotient by minus Fricke minus identity, with a dimension check against its trace. At two, saturation needs just one more binary elimination after division of the even relations by two modulo four. Indeed the rational image of an involution minus identity is the negative eigenspace and twice every integral negative eigenvector belongs to the image.

The usual Manin and Heilbronn formulas give T_ell by summing indices (b+id)/(a+ic) over determinant-ell matrices with a>b≥0 and d>c≥0, ignoring the cancelling boundary. For prime ell the Euclidean chains start at (ell,j,0,1) and the extra (1,0,0,ell). If c>0 the reverse step uses the ceiling of d/c and decreases the lower coordinate, giving uniqueness. The verifier bounds each packed coefficient to preclude carries. Minimum-valuation column elimination factors q^d from each pivot column, dropping d digits of precision. A return equal to the precision only certifies a lower bound.

The infinite implications below use standard theorems as inputs. Mazur's prime-level Eisenstein index gives the lower bound e for every ell by the quotient of the cuspidal Hecke algebra by the Eisenstein ideal and the determinant or characteristic polynomial on sign −1. In fact the characteristic polynomial vanishes on the operator and its value at ell+1 must vanish in that quotient. The verifier finds a sharp good witness through 83 on 62 of 64 levels at three and all 79 at five. For q=3 the allowed levels run through 2600 with p=1 modulo 9, and for q=5 through 2200 with p=1 modulo 5. For primes other than five, the three allowed residues 2,3,4 modulo five give shifts 3,4,0. If five itself is admitted, it supplies a fourth residue and shift 1. For example at level 11, 5² is 3 modulo 11, so five passes both good-prime tests. The residue observation alone does not prove a general absence of overshoot.

At 307 a good witness is 53 with D=2. At 2089 one is 59 with D=3. Both have e=1 and the mixed operator T_5+T_2−9I has determinant valuation one. At 2089 the full cuspidal space instead gives 8 at 59 and 10 for the mix. More importantly, **163 gives D=2 even on sign −1**. Thus the unrestricted 9-fold claim fails. Here and below the unrestricted set means all primes other than the level. Its minimum is 2 at both levels, and the good-prime factors are 3 and 9.

At 2089 the index parameter is 2088/12=174 and v₃(174)=1. The mixed operator on 97 dimensions has one-dimensional right and left nullspaces modulo three with nonzero pairing. Its zero root is simple. The Eisenstein system exists by the index theorem and lies here, so Hensel decomposition splits off just one free rank-one summand over the 3-adic integers. The commuting Hecke algebra acts there by scalars, contains those scalars, and the mixed operator is invertible on the complementary summand. This proves the completed local algebra is the 3-adic integers, hence a DVR and Gorenstein with residual socle and minimal generator counts one. A valuation-one determinant alone would not prove simplicity. Solving the normalized eigenvector equation one digit at a time gives mixed eigenvalue 48 modulo 729. The local shifts at 59 and 163 are 39 and 414 modulo 729. Direct multiplication checks the good/bad rule through 59 and at 163. For every prime away from 3 and p the universal implication invokes Mazur's good-prime generator criterion for the localized Eisenstein ideal, which here is (3). The prime 3 was checked directly.

### Why no better good prime exists

This extra proof distinguishes a true minimum from a finite search. Besides standard modular-symbol theory and Mazur's theorem it uses modularity of elliptic curves, the modular Galois representation theorem, Chebotarev, Kummer theory and ray class reciprocity.

1. In the binary sense of recording *nonzero* as one, the following table lists common residual lines over F_3. The first three traces at 2,3,5 cut out each line uniquely. All other operators commute and hence act by F_3 scalars. The last entry in each row records nonvanishing at 2,5 for 307 and 2,5,11 for 2089, with 2 as the low bit.

   | Level | Trace triples | Nonvanishing masks |
   |---|---|---|
   | 307 | (2,2,0), (0,0,1), (2,0,2) | 1,2,3 |
   | 2089 | (1,0,1), (2,0,0), (1,1,0), (0,0,2), (0,1,1) | 7,5,1,6,2 |

   The first 2089 system occurs at least twice in characteristic zero after reduction. The elliptic curves y²+xy=x³−x²+bx+c with (b,c) equal to (−214,−1153) and (−43,120) both have discriminant 2089 and split multiplicative reduction there by the −c6 square test. They have conductor 2089 and Fricke sign −1. Direct point counts at 2,3,5,59 give (1,3,1,−6) and (1,0,−2,−6). The forms are distinct. Scaling integral eigenvectors primitively before reduction puts both on the same residual line. At 59 each shift is −66 with valuation one. Together they account for precisely the extra two digits.

2. Every line lifts to a characteristic zero eigensystem by lying over for the finite torsion-free Hecke algebra, and therefore has a residual two-dimensional semisimple Galois representation unramified outside 3,p with cyclotomic determinant. By Chebotarev all traces lie in F_3. It descends to F_3. Indeed, diagonalize complex conjugation with eigenvalues 1,−1. Traces of g and its product with conjugation give both diagonal entries. Reducibility would force diagonal characters in F_3 and hence zero trace at every prime 2 modulo 3, contrary to the masks. For an irreducible system normalize one upper-right entry to one. Products then put all lower-left entries and in turn all upper-right entries in F_3.

   Projectively this is a subgroup of PGL_2(F_3)=S_4 acting on four points, with sign given by determinant. Odd Frobenius has order four when its trace is nonzero and is a transposition otherwise. The action on the three pair partitions has image S_3. Otherwise the image has order two, and the original subgroup lies in a dihedral group of order eight. A four-cycle together with an odd involution already generates that group. To rule this out, one needs control of inertia at p. The weight-two prime-level newforms are Steinberg up to unramified twist there, so residual inertia is unipotent, hence of order dividing three. The dihedral possibility would therefore be unramified outside three, yet have three quadratic subfields. Only one quadratic field is unramified at all finite primes away from three. This excludes the possibility.

3. The cubic resolvent splitting field contains the cube roots of unity and is generated over them by a cube root of a rational number supported on 3,p. Indeed complex conjugation inverts the order-three subgroup and the roots of unity, hence fixes the Kummer class. Taking the norm gives its square, which generates the same line. Unramified primes outside 3,p have valuations divisible by three. On every selected line there is trace zero at u=7 for 307 or u=163 for 2089. Such Frobenius is an even involution, trivial on the partitions. Since p is a cube and 3 a noncube modulo u, the radical must be p up to cubes and inversion.

   Over K=Q(cuberoot(p)), the partition stabilizer acts on its two blocks by a quadratic character. At any prime ell equal to 2 modulo 3 there is a unique degree-one prime of K, hence a fixed partition. A transposition preserves both blocks and a four-cycle swaps them. Thus this character gives exactly the nonvanishing bit. It is trivial at the real place by complex conjugation, unramified above p because the stabilizer has order eight and inertia divides three, and at worst tame above three. It factors through the ordinary ray class group modulo 3.

4. The verifier bounds the binary ranks of the ordinary class groups of K by 1 and 2. Here p=1 modulo 9, so the power order has index three (the element (1+t+t²)/3 for t³=p is integral, and p is totally ramified by Eisenstein). Thus the discriminant is −3p² and the Minkowski bound 8 sqrt(3) p/(9 pi) is less than p/2. Away from three, linear primes correspond to roots of x³−p. An inert prime is principal and a degree-two prime is inverse to its linear partner. At three, p is a cube in Q_3 and the local algebra is Q_3 times its ramified quadratic extension by cube roots of unity. The unramified degree-one factor of (3) therefore vanishes in the class group modulo two.

   Relations use norms a³+p b³+p² c³−3pabc for a+bt+ct². Above three, if the norm vanishes modulo three but b+2c is a unit, the ramified prime has valuation one by expansion at t=1. Other uncertain cases are skipped. Away from three, after discarding rational factors, one root hit takes the whole valuation, no root hit forces the degree-two factor and multiple hits are used only if all are simple. The verified relation ranks are 28 of 29 and 158 of 160. The ray kernel contributes at most one more bit, since the two residue fields are F_3, higher units have odd order and −1 removes the diagonal bit.

5. Consequently the character spaces have dimensions at most two and three. The displayed masks span those dimensions, so evaluation is injective. For 307 the three bits sum to zero at every such Frobenius, forcing a zero. For 2089 the first mask is the sum of the second and fifth, and also the sum of the third and fourth. If its bit is zero the rational pair supplies two zeros. If one, each of those disjoint pairs supplies a zero. For ell equal to 2 modulo 3 these zeros are extra determinant factors because the shift is zero modulo three. They occupy residual systems distinct from the Eisenstein one. The prime three is checked separately. For ell equal to 1 modulo three the localized Eisenstein generator criterion gives valuation at least two. This proves both stated minima with the prime-set distinction.

### Real quadratic and mod-two checks

For D=1297,1129,2089 enumerate complete quotients (b+sqrt(D))/(2a), 1≤a,b≤floor(sqrt(D)), b odd and 4a dividing D−b². This includes every reduced quotient. The continued fraction tail criterion identifies ordinary ideal classes by cycles. Lifting the odd root b modulo powers of two selects compatible prime powers via the primitive ideals generated by a and (b+sqrt(D))/2. Class numbers and orders of the prime above two are respectively (11,11), (9,9), (3,1). At 1297 the principal cycle has unsigned length three with pairs (1,35),(18,1),(18,35). Retaining alternating orientation gives length six, with leading magnitudes 1 and 18.

On the saturated Fricke minus space at 1297 the kernel of Phi_11(T_2) has **dimension ten over F_2 and one over F_1024**. The full cusp kernel has dimension twenty. The order of 2 modulo 11 is ten, proving irreducibility and semisimplicity there. For 3,5,7,11,13,17,19,23,29 the chosen exponents are 5,0,8,0,9,0,7,4,0, where zero also denotes inert primes. Every basis vector satisfies the trace formula T_ell=T_2^j+T_2^(−j) on this module. This certifies the finite matches, with no extrapolation from nine primes.

At 1129 compatible choices give [p_3]=[p_2]^6, with exponent three for the conjugate. The Phi_3 and Phi_9 kernels have dimensions two and six, and T_3 acts by zero and one respectively. For an odd-order class character the split trace x+x^(-1) vanishes in characteristic two exactly when x=1. At 2089 the Phi_3 and T_3−1 kernels meet trivially as claimed, but **this is not a proof of absence of dihedral systems**. The prime over two is principal. Using T_2−1 instead gives a three-dimensional intersection with T_3−1 on which the trace predictions hold through 29.

### Prime-level Hecke fields

Take weight two, trivial character, prime level, Fricke sign +1 and the field generated by the indicated eigenvalue of T₂. This convention pins down the algebra without relying on orbit labels. The verifier prints every defining polynomial with constant coefficient first.

For the rational even Manin presentation use projective bottom rows [c,d]. Impose [c,d]=[-c,d], [c,d]+[d,-c]=0 and the three-term relation on (c,d), (d,-c-d), (-c-d,c). These are reflection, reversal and triangle subdivision for paths between neighboring Farey fractions. The four determinant-two terms are (2c,d), (c,2d), (2c,c+d), (c+d,2d). Fricke sends the representative path {0,1/i} to {infinity,-i/p}, decomposed by Euclid. The infinity label reverses its path. Both operators respect every reduction. Fricke squares to identity and commutes with T₂. The boundary line has sign minus, so traces of (I+W)T₂^j/2 recover exactly the desired cuspidal polynomial by Newton identities, using the usual modular-symbol correspondence. At 491 divide out x²-x-1. There is no old weight-two space from level one.

| Level | Degree | Frobenius test primes | Power-basis index |
|---|---:|---|---:|
|509|14|83, 53, 37|1|
|521|14|23, 3, 131|1|
|569|16|11, 103, 29|1|
|631|20|2, 7, 43|182645809|
|701|21|17, 47, 107|103597411|

Successive gcds against x^(q^j)-x at unramified primes give an n-cycle, an (n-1)-cycle and a permutation whose sole even cycle has length two. The first gives irreducibility, the second makes the transitive action doubly transitive and an odd power of the third supplies a transposition. Conjugating gives every transposition, proving S_n.

The Sylvester discriminants at 509, 521, 569 factor as 2^4·3^3·13·1277·3691783·42330311, 1089951135204631559833 and 73·449531828286229614392569. The complete products at 631 and 701 are respectively 6827·215080688866081·135630553079599471·182645809² and 53·520293513207723644846291941973988137·103597411². Recursive Pocklington uses base two for every large node, checking known F dividing N-1 with F²>N, the full power and each required gcd. Leaves use trial division.

Only repeated prime factors can divide the index. With B the lifted radical of f mod q and C the lifted quotient, Dedekind's test is gcd(B,C,(f-BC)/q) mod q. The radical routine also handles factors invisible to the derivative via q-th roots. At 509 both gcds are one. At 631 and 701 all primes below 500 pass, yet the large repeated primes give x+106352033 and x+35115996 respectively. Their discriminant exponents force index valuation exactly one. The result at 631 thus strengthens divisibility to equality. These obstructions concern this generator alone.

At 491 the ten-degree factor satisfies 4f=A²-5B² with A=2x⁵+3x⁴-8x³-8x²+6x-1 and B=x⁴+2x³-2x²-4x+1, placing the group in S₅ wr C₂. The types at 3,11,61 are (10), (1,4,5), (2,3,5). The last preserves the two blocks with its 5-cycle in one block. Powers 15 and 6 isolate a transposition and a 5-cycle. The 10-cycle exchanges blocks, so conjugation gives both generators separately in each block. The translates of an edge around a prime cycle form a connected graph, hence generate S₅. This proves order 28800 and index 126.

At 293 put y=x⁴+x³-4x²-x+2. Modulo the octic, y⁴+3y³-4y²-8y-1 vanishes. The quartic has types (4), (1,3), (1,1,2) at 2,7,13, giving S₄. The octic is irreducible mod 2, so each quartic root has two lifts. Cubing the type (1,1,6) at 17 flips three pairs, since the 6-cycle projects onto a 3-cycle of pairs. Its four conjugate flip vectors span the entire binary space of dimension four. Thus the group is C₂ wr S₄ of order 384 and index 105.

At 137 and 173 the pair-product resolvent has a rational root -1 and -2 respectively. A fixed pairing bounds the group by D₄, and the types (4) and (1,1,2) at 2 and 11 attain it. At 97 and 127 the irreducible cubics mod 2 have square discriminants 49 and 81, giving C₃. Priority and superlatives require an explicit comparison class and independent historical evidence.

## Progressions, sublattices and planes

### Finite progression proofs

Let R_p(x) equal one on nonzero quadratic residues modulo p and zero elsewhere. Use

    c(x) = R_113(x) XOR (x mod 2).

Translation by 113 complements the bit. For each positive step, partition the interval into chains by residue modulo that step, and scan constant runs. Stop when the step times the current best length exceeds the interval diameter, since even one further term would no longer fit. The maxima on 0 through 1024 and 0 through 1129 are both five. The six terms at multiples of 226 from zero through 1130 all have color zero.

For clarity W(2,k) denotes the first interval length forcing a monochromatic positive-step k-term progression in every binary coloring. For 177 positions take R_11 XOR the periodic bits 1,1,0,0. Replace the bits at multiples 11j by bit j of 4228, numbering from zero at the low bit. This avoids five. For 1131 positions take R_113 XOR periodic bits 1,0, assigning multiples 113j instead from bit j of 33. This avoids six, proving the lower bound 1132 without claiming an upper-bound computation.

The exact five-term upper bound needs no imported table. At length 178 enumerate all five-term progressions, assigning one bit to each. In a search node each color keeps two bitplanes for its hit counts modulo four. On adding a point, the progressions already at three hits force their remaining point to the opposite color. An opposite assignment already present satisfies that constraint. A contradiction rejects the node. A count of four never needs a fifth increment because the complementary assignment has been enforced. Once the queue empties both colors are branched at the next free point. Setting the right central bit to one uses complementation. When the central eight positions are filled, compare that byte with its reversal, normalizing both by complementation at the same central position. Keeping the smaller retains an entire representative from every reflection and complement orbit. The 802127 search nodes leave no complete assignment. Together with the construction, this proves W(2,5)=178 and the requested optimum on the two longer intervals.

| Binary rule, evaluated at n from 0 through 1024 | Length | Start | Step |
|---|---:|---:|---:|
| Parity of prime factors with multiplicity, zero at 0 | 15 | 114 | 49 |
| Floor of n³√2 modulo two | 17 | 16 | 34 |
| Binary digit sum XOR ternary digit sum, low bit | 19 | 483 | 30 |
| Floor of n²√3 modulo two | 25 | 235 | 31 |
| Floor of n²√2 modulo two | 43 | 443 | 13 |
| Odd-prime Toeplitz example below | 171 | 4 | 6 |
| Prime indicator | 511 | 4 | 2 |

The floor computations use the integer square root of d times n^(2r). For step 13 the second-order coefficient 169√2 differs from 239 by 1/(169√2+239), since 2·13⁴−239²=1. This gives a small curvature error on the stated run. The integer floors verify the run including its linear term. The Pell identity by itself would not certify its length or optimality.

**The claim that all seven are nonautomatic is false.** Because 3 is odd, the ternary digit sum modulo two equals n modulo two. The mixed bit therefore equals the binary digit-sum parity of floor(n/2). A finite automaton need only remember the last input bit and the parity so far. No appeal to independence of the two bases can fix this cancellation. This sequence is nonperiodic. For any putative period P of binary digit parity compare 2^m−P with 2^m as m varies. The first has m minus the digit sum of P−1 ones, while the second has just one. Repeating every bit twice preserves nonperiodicity.

For the Toeplitz example, XOR n modulo two with the parity of the zero-based index of the first odd prime not dividing n+1. Every coordinate repeats along a progression of period twice the product of the inspected primes. The sheet supplied no rule, so agreement of the maximum does not identify its intended sequence. For any proposed automatic base b let D be the product of its odd prime divisors. In the b-kernel consider subsequences at b^a n+D−1 with b^a>D. For two distinct exponents choose the first odd prime outside b at which the powers differ. The Chinese remainder theorem lets one force divisibility of the first expression plus one by all odd primes up through that prime, so the second fails there first. Continue imposing divisibility on the first until a later prime outside b of opposite index parity, and force nondivisibility there. Primes dividing b impose no constraint. The two n-position parities agree, so these kernel sequences differ. Infinitely many distinct kernel sequences preclude automaticity.

For the irrational polynomial rules, Weyl equidistribution of n^r√d modulo two distinguishes the kernel subsequences at b^a n for different a. The two scaled floor parities differ on an open subinterval. For primes, pumping a nonempty repeated digit block in a sufficiently long prime's base-b representation produces a larger multiple of that prime. Indeed, appending the block is an invertible affine map modulo the prime if the prime exceeds b. Repeat it a full order more times, choosing a prime with a nonzero leading digit and pumping within the string so the result grows. An automaton recognizing primes cannot permit that loop. For Liouville, eventual periodicity contradicts opposite signs at large multiples of a period and their doubles. Nonautomaticity also follows if one imports the logarithmically averaged two-point Chowla theorem for distinct nonproportional affine forms. Equal kernel sequences at b^a n+1 and b^c n+1 would give correlation one. These infinite-sequence arguments distinguish theorem inputs from finite tests.

### Reconstructed size-coloring extremum

**Conditional on definitions.** The sheet does not define \(g\) or \(P_w\). The following natural Boolean-lattice interpretation reproduces every number. Color each subset of an \(n\)-set by the bit \(w_{|S|}\). For each color take the maximum cardinality of a family closed under both union and intersection, permitting an empty family and not requiring either endpoint of the full lattice. Define \(P_w(n)\) as the sum of these two maxima and \(g(n)\) as its minimum over size colorings. This calculation does not address general colorings of all subsets.

For a color with allowed levels \(C\), a chain gives at least \(|C|\). For the matching upper tests, take any nonempty closed family, remove its common core and discard unused points. Declare \(x\preceq y\) if every member containing \(y\) contains \(x\). Identify equivalent points, weighting each class by its size. Every member is a downset. Conversely, each principal downset is an intersection of members containing its generator and every downset is their union, with the empty downset supplied by the core. Thus each family is represented exactly by a weighted poset with core offset. Conversely disjoint blocks realize any such poset with all resulting levels in \(C\). A maximal family can start at \(\min C\), since a missing lower level can be adjoined inside the common core.

The verifier grows a poset in linear extension order. A new maximal block has an arbitrary old downset of predecessors. New ideals are that block plus each old ideal containing those predecessors. Enumerate all positive block weights by the new top level, rejecting any forbidden level. Removing a maximal block preserves validity, proving completeness by induction. The only early exit is attainment of a sufficient lower bound.

Fixing the first bit to zero by complement, the counts attaining the chain bound for \(n=1,\ldots,11\) are \(2,3,5,7,10,12,13,12,6,2,0\), the last out of 2048. Exhaustion also forces the first monochromatic triple at nine levels. For \(n=11,\ldots,16\), the following words attain \(n+2\).

| Word in increasing level order | Two maxima |
|---|---|
| 000101100110 | 8, 5 |
| 0010001101001 | 9, 5 |
| 00100011010011 | 9, 6 |
| 001001110010110 | 8, 8 |
| 0010011100101100 | 9, 8 |
| 00100111010011001 | 9, 9 |

In fact, restricting to the first \(n-1\) points and adjoining the full set to its color's family proves \(g(n)\ge g(n-1)+1\). Thus all six witness values are exact minima under these definitions.

**Antichain scope.** For incomparable blocks of a common size \(d\), with core size \(a\), the obtainable levels are exactly the progression \(a,a+d,\ldots,a+rd\) and there are \(2^r\) distinct unions. For the quadratic character modulo 1033 on levels 0 through 1024, either binary assignment at zero gives longest progression eight by exact enumeration. Thus the reduction from 128 to 16 is correct for equal-size blocks given a longest progression of five. It fails for unrestricted antichains. Every 226-periodic binary coloring has a monochromatic triple \(a,a+d,a+2d\) in levels 0 through 8 by the exhaustive nine-bit check. Take six disjoint blocks of sizes \(d,d,226,226,226,226\) above a core of size \(a\). All 64 unions have the same color and the largest level is at most 912.

### Plane arcs and a missing spectral definition

The arc sizes are reproducible. For 19 through 41 in the stated list take (1,t,t²) for all squares t including zero and adjoin (1,0,-b) for the least positive nonsquare b. A finite secant with parameters t,u could contain the extra point only for tu=b. At 43 an independent complete 16-arc consists of (1,4^j,a(-2)^j) for j=0 through 6 and a in {1,17}, together with (1,0,0),(0,1,0). Distinct projective cross products certify the secants. Grouping intersections and accounting for the remaining single incidences certifies every outside point lies on a secant at all seven levels.

The numerical claims at issue are 20625919/1617856 at 23, 1911076/86471 at 43, and the bracket from 43/4 to 431/40 with a reported failure at pivot 53 at 19. The sheet omits coordinates, the construction of W_K, the definition of μ and R_FL, the vectors, and the convention for λ₂. The pivot count 54 suggests centering on 55 secants. Two explicit stress tests illustrate why the missing data matter. Use the secants as vertices and all triples of secants concurrent off the arc as hyperedges, with W the off-diagonal pair counts. An intersection of multiplicity t contributes t-2. Compare also retaining only intersections with exactly three secants. Use μ=sum(W)/(2n) and the 3-uniform benchmark 1+sqrt(8(μ-1)).

| q | μ for all triples | Exact spectral result for this construction |
|---|---:|---|
|19|1389/55|Centered maximum strictly between 11 and 12|
|23|103/2|Centered maximum strictly between 15 and 16|
|29|2387/20|Centered maximum below 31|
|31|597/4|Centered maximum below 35|
|37|26094/95|Centered maximum below 95/2|
|41|29826/77|Ordinary second eigenvalue above 57|
|43|637/8|Ordinary second eigenvalue above 27|

The first five upper bounds are strictly below the corresponding benchmark. The last two lower bounds exceed it. For the exact-three variant both 19 and 23 instead have centered maximum below 7. The verifier uses signed Bareiss minors on the basis e_i-e_last for the upper bounds and centered brackets. At 41 and 43 it checks positive definiteness above the given shift on the span of the constant vector and an explicit deterministically generated centered integer vector. Iteration only selects the vector. The certificate is the exact two-dimensional determinant test.

For irregular W a centered maximum generally gives an upper bound on ordinary λ₂. A single large centered Rayleigh quotient need not prove a lower bound. The three-vertex path with weights 1 and 2 has second eigenvalue zero and centered vector (-3,1,2) of quotient 1/7. Thus a specification and, for ordinary λ₂, an additional lower-bound argument are needed. These comparisons concern the stated test conventions only. The quoted fractions and the specific pivot failure cannot be certified from the sheet. One smaller example would also leave prime minimality open.

## Product-constrained quaternion graphs

At base vertex i order the other three vertices increasingly. For charge t use all (a,b,c) with abc=t, so c=(ab)^(-1)t. Adjacent vertices must have inverse labels in the two entries corresponding to their common edge. These choices matter in a noncommutative group. There are 64 states per fiber and eight possible neighbors in each other fiber. Changing just the final charge to −1 inserts the commutator of i and j. Merely testing the abelianization would miss it.

For an ordered pair (x,y) refine its current color by the multiplicities of all pairs of colors (color(x,z), color(z,y)). Intersections of bit sets implement these counts exactly. The stable unpinned relations in both graphs are diagonal, same fiber sharing one label, same fiber sharing none, adjacent, and other cross-fiber. Their valencies are 1,21,42,24,168. The verifier compares all 125 coefficients, including zeros. For reproducibility the following are the five matrices of coefficients, one per output class in that order. Within each matrix the row and column are the two input classes.

    1 0 0 0 0       0 1 0 0 0       0 0 1 0 0
    0 21 0 0 0      1 8 12 0 0      0 6 15 0 0
    0 0 42 0 0      0 12 30 0 0     1 15 26 0 0
    0 0 0 24 0      0 0 0 8 16      0 0 0 0 24
    0 0 0 0 168     0 0 0 16 152    0 0 0 24 144

    0 0 0 1 0       0 0 0 0 1
    0 0 0 7 14      0 0 0 2 19
    0 0 0 0 42      0 0 0 6 36
    1 7 0 2 14      0 2 6 2 14
    0 14 42 14 98   1 19 36 14 98

Multiplying by the adjacency relation in this algebra and taking 256 times the diagonal coefficient gives the moments 0, 6144, 12288, 688128, 7864320, 213909504, 4580179968, 111534931968. The same recurrence works for all powers, proving cospectrality. The first eight moments alone would not prove it. Both modular rank lists in characteristics 2,3,5,7 are 64,87,88,88.

Seven explicit permutations suffice for the orbit reduction. Follow an oriented edge into a vertex and take the next edge in cyclic neighbor order. There are two cycles of oriented edges. Give each cycle a multiplier h. Replace the label on uv by h(uv) times the label times the inverse of h(vu). Independent multipliers i and j on each cycle give four permutations. Add rotation of the four base vertices, correcting the sign on edge 23 before rotation when twisted, cycling the three quaternion units, and negating the labels on the triangle 012. All seven pass bijection and adjacency checks. Their generated orbits have sizes 64 and 192.

With one pin the initial pair colors record equality, adjacency and which endpoints are the pin. The class counts after the first two rounds are (26,65) for 64 pins in the untwisted graph versus (26,73) in the twisted graph. Both have (26,76) for the remaining 192 pins. These are **round counts**, not stable counts. Since the signatures differ inside each graph, the two generated orbits also cannot merge under the full automorphism group. The distinction survives multiset comparison and proves nonisomorphism. In the tuple convention with joint replacement colors, three-dimensional refinement can simulate the pinned pair test by retaining the distinguished third entry. This implication does not identify the two procedures in general.

For a separate fixed-fiber test write C((xy)^(-1))=(A(x)B(y))^(-1)t at one vertex. Substitution of identity in each slot gives A(x)=hφ(x), B(y)=φ(y)k for a common automorphism φ, and determines C. There are 24 choices of φ. The reverse edge map is x↦A(x^(-1))^(-1). Thus the next vertex has only one freely chosen multiplier. Enumeration gives 12288 choices for the first two vertices, 3072 consistent through three, 768 untwisted completions and zero twisted ones. A single Latin square with shifted output does admit an isotopy. The obstruction requires simultaneous edge compatibility. The sheet does not state the parameterization giving denominator 131072, so only the vanishing conclusion is recovered.

## Exterior geometry and the Cayley transform

### Real forms, dimensions and brackets

Use Gaussian rationals stored as pairs of rationals. Let Y be the Hermitian Pauli matrix with off-diagonal entries −i and i. Take J=iY tensor I₂. Use H=I₄ for the compact case and H=Y tensor I₂ for the split case, where H has signature (2,2). From the 15 nonidentity Pauli tensors multiply each by i if it commutes with H, leaving the anticommuting ones unchanged. These traceless matrices satisfy X†H+HX=0, are real-linearly independent, and span the respective special unitary algebra. The ten satisfying XᵀJ+JX=0 give the compact symplectic algebra and, in the split model, real matrices spanning the real symplectic algebra.

On the exterior square in order 01,02,03,12,13,23 let G be the symmetric matrix of wedge pairing against the volume form. The quadratic form divided by two is

    z01 z23 − z02 z13 + z03 z12.

A decomposable bivector squares to zero. Conversely, when z01 is nonzero, wedge the vectors (1,0,−z12/z01,−z13/z01) and (0,z01,z02,z03). The equation gives the required last minor. Permuting indices treats any other nonzero coordinate. Thus the projective equation describes the Klein quadric. The verifier also checks every pair from the ternary coordinate box and the non-null control e02+e13.

The exterior derivative sends u∧v to Xu∧v+u∧Xv. It preserves G by tracelessness and commutes with the antilinear involution z↦G conjugate((Λ²H)z). The verifier checks the involution, real rank 15 and every one of the 105 bracket identities in each case. In an oriented unitary basis diagonalizing H, the involution pairs complementary minors with the product of the two relevant signs and the wedge sign. On its real fixed space G has the signature of the exterior Hermitian form, six positive in the compact case and two positive, four negative in the split case. Equal dimensions prove the real Lie algebra isomorphisms with so(6) and so(2,4).

The ten symplectic generators fix ω=e02+e13. In the compact real form iω is fixed by the real structure and has positive square. In the split form ω is real for that structure and has negative square. Restrict to its perpendicular space to obtain so(5) and so(2,3) respectively. All 45 brackets and 220 unordered symmetric cubic entries per algebra pass. The orthogonal six-dimensional control gives 56 zeros. Both block algebras of dimensions nine and seven have nonzero cubic entries, for example on i diag(1,1,1,−3). Each of the five complementary basis vectors generates dimension 15 upon adjunction. For arbitrary extensions, the quotient by the stabilizer is the standard five-dimensional module, irreducible since its complexification is the defining orthogonal module. Thus both are maximal proper Lie subalgebras.

### Why ten is the maximum

Testing five extensions alone cannot prove a global dimension bound. In fact a stronger linear-space argument works. If the four eigenvalues sum to zero, the exterior derivative has the six pairwise sums as eigenvalues. Their product equals −(tr(X³)/3)² by direct substitution of the fourth eigenvalue. This holds also for triangularized matrices. Multiplication by G identifies the orthogonal algebra with alternating forms on a six-dimensional real space, preserving singularity. Cubic-free linear spaces therefore correspond to linear spaces of singular alternating forms.

Take a member of greatest rank. If this rank is two, in a decomposition into a nondegenerate plane and its four-dimensional radical every other form vanishes on the radical. This follows by taking the linear term of each four-by-four Pfaffian of the pencil on the plane and two radical vectors. The dimension is at most 1+8=9. Rank zero is immediate.

At rank four write the chosen form as diag(A,0) with A invertible, and write another form in blocks B,C,−Cᵀ,D. The linear Pfaffian coefficient forces D=0. The next coefficient, or the Schur complement for the pencil, forces c₁ᵀA^(-1)c₂=0 for the two columns of C. This is a nondegenerate split quadratic form on eight coordinates. A totally isotropic linear image has dimension at most four by taking orthogonal complements. The kernel of projection to C has dimension at most six, giving the upper bound ten.

Equality supplies every B in that kernel. Varying the invertible four-dimensional block freely forces the columns of each C to be dependent, since two independent vectors can pair nontrivially under some invertible alternating form. A linear space of rank-at-most-one rectangular matrices has either a common image line or a common kernel hyperplane. Indeed two rank-one tensors with independent factors on both sides have sum of rank two, and comparing each member against a pair sharing just one factor forces that factor throughout. A common image line would allow dimension at most two. Hence all C have a common kernel line in the two-dimensional radical. All forms annihilate the same vector and exhaust its ten-dimensional annihilator. In the compact case rotations act transitively on such lines, and the connected exterior image covers the rotation group by its full Lie algebra. This proves uniqueness **up to conjugacy**. In indefinite signature the sign or nullity of the line must be kept.

### Determinant, polynomial evaluation and poles

Write e_j for elementary symmetric functions of the four eigenvalues. On the domain det(I−X)≠0,

    det((I+X)(I−X)^(-1)) = 1   iff   e₁+e₃ = 0.

This follows by subtracting the two determinant expansions. For tr X=0, Newton identities give e₃=tr(X³)/3, proving the restricted criterion. Without the trace hypothesis diag(2,2,2,−14/13) gives det(I+X)=det(I−X)=−27/13 despite nonzero trace. Even the skew-Hermitian matrix iI has transform iI and determinant one. Ten freshly chosen traceless indefinite updates preserve H exactly but have determinant different from one at every step.

For the cubic-free traceless generators put c₂=−tr(X²)/2 and c₄=det X. The characteristic polynomial is x⁴+c₂x²+c₄. Multiply the following numerator by I−X and substitute X⁴=−c₂X²−c₄I.

    U = ((1+c₂−c₄)I + 2(1+c₂)X + 2X² + 2X³)/(1+c₂+c₄).

The product is (1+c₂+c₄)(I+X), and the denominator equals det(I−X). The formula eliminates matrix inversion and still requires scalar division. Symplectic eigenvalues pair under sign because X is similar to −Xᵀ. In the compact case they are ±ia, ±ib for real a,b. The denominator is (1+a²)(1+b²)≥1, with equality only at zero. In the split model diag(1,1,−1,−1) is a pole. The block diagonal cubic control above also fails the polynomial identity.

Expanding the two sides with I±X shows their pullbacks of H agree, and likewise their transpose pullbacks of J for symplectic X. Each of ten rational steps in each symplectic model is checked by multiplication and the cumulative products satisfy U†HU=H, UᵀJU=J and det U=1. The compact identity gives Euclidean norm preservation. These tests supplement the algebraic proof.

## Reproduction receipt

The public program is self-contained and takes no arguments or input files. Each run uses integer arithmetic and rational pairs, with no floating-point or complex literals and no optimization-sensitive assertions. The only true division expressions have rational operands. No random or clock-dependent choices enter the output.

| Interpreter flags | Exit | Standard output bytes | Standard error bytes |
|---|---:|---:|---:|
| `-I -B` | 0 | 4764 | 0 |
| `-I -O -B` | 0 | 4764 | 0 |
| `-I -B -W error` | 0 | 4764 | 0 |

All three outputs compare byte for byte. Their common SHA256 is `7e527a71eda865da3f80728e5e0a098f3477853420ff1416c29d2500123a9ae4`.

The verifier source SHA256 is `11c9751b30523e6d76bd5d877fbd61d305a4dca18ca4c0ec764bb169bd2817dc`. The requested hygiene gate returned zero violations for the public directory.

