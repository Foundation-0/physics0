# Executive Verdict -- Independent Audit Report

**Independent local audit**

The 120-qubit example survives exact distance and equivalence tests. The heptic field, central-value calculations and the single-orbit obstruction survive with the conventions below. The unqualified graph theorem and the description of the Dumbbell do not survive. Both have explicit repairs.

| Pillar | Verdict | What the certificate establishes | Required qualification |
|---|---|---|---|
| 1. Eichler orders and CSS | Repaired | Prime obstruction, levels 39, 65 and 91, exact $[[120,8,12,12]]$, no abelian BB/GB presentation, sharp central threshold | Column weight is three per matrix. Girth six is per matrix. Both $C_3$ matches are permutations of the specified IBM codes. |
| 2. Hecke fields and twists | Repaired | Heptic splitting group $S_7$, index 64, discriminant 1,124,401,088, two Bass factors, exact signs, twist lists and level 157 | $S_7$ acts on the normal closure. The higher-dimensional rank bounds are analytic. At 101a the twist by $-24$ also has algebraic rank at least two. |
| 3. Rédei and Eichler | Repaired | A single Galois orbit in the Fricke-minus space suffices. The divisors at 97, 83 and 101 are 8, 41 and 25. Both reducible controls fail orbitwise. | Frobenius invariance alone does not imply divisibility. The full level-17 window includes $-3$. The level-83 nearest deviation has two minimizers. |
| 4. Compact CFI | Repaired | Leaf-aware iff, parity law for all $K_{2,m}$ with $m\ge2$, exact pin costs and 209-atom tie | The short iff needs a hypothesis such as minimum degree two. The specified Dumbbell has cut vertices. A second link repairs it. |

## Scope and independence

The two discovery maps and local instance specifications define the claims, voltage assignments, models and benchmark graphs. I used no project code as a library, copied no verifier routines and ran neither reference verifier. The deliverable is one standalone Python file. It derives the matrices and checks the proposed factorizations without loading a result file. The main independent methods are Hasse coefficients and rational modular correspondences, local maximal-order changes and theta series, dual Farey symbols, an unsatisfied-check search for minimal binary supports, and simultaneous refinement of Boolean relations. Independent calculations meet at explicit equality tests. Every numerical conclusion below refers to exact integers, rational numbers or finite fields.

This is a proof with finite machine checks, conditional only on standard named mathematical theorems used below in their usual settings. It is not a proof-assistant formalization. The local names 97a, 109c and similar labels identify the displayed Hecke factors. The tests certify the mathematics of the specified instances. They do not establish bibliographic priority, catalogue numbering, optimality over all codes, an experimental advantage, or the forward research proposals. Everything was local, with `WEIGHTS=0` and no remote publication or repository history changes.

## Pillar 1. The prime obstruction and its squarefree escape

### Three operators and the obstruction

Use functions on geometric supersingular classes, with $B_\ell(i,j)$ the number of cyclic subgroups of order $\ell$ on class $i$ giving quotient $j$ for $\ell\ne p$. Write $u_i=|\mathrm{Aut}(E_i)|$ and $L=\mathrm{lcm}_i u_i$. Dual isogeny counts maps in both directions, giving $B_\ell(i,j)u_j=B_\ell(j,i)u_i$. Thus $W_{\rm wt}=\operatorname{diag}(L/u_i)$ makes $W_{\rm wt}B_\ell$ symmetric. The second operator $U=B_p(p)$ is the permutation $j\mapsto j^p$ by Deuring correspondence, equivalently the ramified two-sided ideal. This is an involution and commutes with the away-from-$p$ operators by functoriality. The third operator $\epsilon$ is reflection of modular symbols. Its two eigenspaces are used below. It is independent of both the automorphism weights and the Fricke sign.

For $p\ge5$, only $0,1728$ can have extra units. They are supersingular exactly for $p\equiv2\bmod 3$ and $p\equiv3\bmod4$, with orders 6 and 4 respectively. The other orders are 2. The class count is $\lfloor p/12\rfloor$ plus $0,1,1,2$ in residues $1,5,7,11$ respectively. Thus all $u_i=2$ exactly in residue 1, and equal weights also occur at 5 and 7 with just one class. Characteristics 2 and 3 each have one geometric supersingular class $j=0$ with respectively 24 and 12 units, so they too give primitive weight 1 and trace 1.

Here $h(D)$ counts primitive reduced positive definite forms of discriminant $D$. The Deuring rational-class count for $p>3$ gives
$$
 \operatorname{tr}U=\#SS(\mathbf F_p)=
 \begin{cases}h(-4p)/2&p\equiv1\bmod4,\\
 (h(-4p)+h(-p))/2&p\equiv3\bmod4.\end{cases}
$$
In the second row the conductor-two formula gives $h(-4p)=(2-\left(\frac{-p}{2}\right))h(-p)$ with the Kronecker symbol. This yields $2h(-p)$ in residue 3 modulo 8 and $h(-p)$ in residue 7. In all cases there is a positive class number and the count is integral, proving the obstruction at **every** prime. In the first row evenness also follows from genus theory. The finite check below computes both sides independently.

Under the prime-level Brandt correspondence (Jacquet-Langlands with the weight-two local Steinberg convention), the constant line has $U=+1$, and on cusp forms $U=a_p=-W_p$ where $W_p$ is Fricke. In particular $\operatorname{tr}W_p=1-\operatorname{tr}U$. The Fricke-plus dimension is the number of conjugate pairs of nonrational classes and equals the genus of $X_0(p)^+$. This proves the Ogg criterion for $U=I$ when Ogg means genus zero of that quotient. Direct enumeration through 193 gives exactly $2,3,5,7,11,13,17,19,23,29,31,41,47,59,71$ with $U=I$. The first nonidentity is at 37. The counts for 2 and 3 use the single-class observation above. At 71 the seven classes are all fixed, with unit multiset $2,2,2,2,2,4,6$. At 37 the weights are trivial and the permutation is nontrivial.

### Independent Hasse and Hecke calculation

For every prime $5\le p\le193$ use $\mathbf F_p[\sqrt d]$ for the least positive nonsquare $d$. Apart from the special classes, write $E_t:y^2=x^3+3tx+2t$ with $j=1728t/(t+1)$. Put $m=(p-1)/2$. The Hasse criterion is vanishing of the $x^{p-1}$ coefficient in $(x^3+3tx+2t)^m$. Choosing $i$ cubic, $a=2m-3i$ linear and $b=2i-m$ constant terms gives
$$
 \sum_{i=\lceil m/2\rceil}^{\lfloor 2m/3\rfloor}\binom mi\binom{m-i}a3^a2^b t^{m-i}.
$$
Remove the common monomial, enumerate all field elements, append the special classes and require the Deuring count with no duplicates. All supersingular classes lie over this quadratic field. Frobenius changes the sign of the second coordinate. The full-unit mass check is $\sum 1/u_i=(p-1)/24$.

For clarity, the cyclic-subgroup covers used to reconstruct $B_\ell$ are given here. The columns $j(t)$ and $j'(t)$ give the source and target.

| $\ell$ | $j(t)$ | $j'(t)$ |
|---|---|---|
| 2 | $(t+16)^3/t$ | $(t+256)^3/t^2$ |
| 3 | $(t+27)(t+3)^3/t$ | $(t+27)(t+243)^3/t^3$ |
| 5 at 101 | $(t^2+10t+5)^3/t$ | $(t^2+250t+3125)^3/t^5$ |

These are the usual $X_0(\ell)$ parametrizations. They follow by taking a point at the origin and applying Vélu's quotient formulas. For 2 use $y^2=x^3+ax^2+bx$ with $t=16(a^2/b-4)$ and quotient coefficients $-2a,a^2-4b$. For 3 use the flex form $y^2+axy+by=x^3$ and $t=a^3/b-27$. For 5 use $y^2+(1-b)xy-by=x^3-bx^2$ and $t=b-1/b-11$, identifying the generators up to sign and doubling. The respective generic degrees in the source column are $3,4,6$. Count a parameter with its local multiplicity, since stabilizer orbits of subgroups coalesce over the extra-unit classes. For 2 the triple and double roots occur at $-16,8$. For 3 the triple root is $-3$, and both roots over 1728 are double. For 5 at 101 only the triple roots above zero matter. These multiplicities follow by factoring the source equation or differentiating. Each row attains $\ell+1$, exhausting the geometric fiber. The verifier checks detailed balance, every commutation including all six pairs at 101, and both sign restrictions by exact characteristic polynomials.

| $p$ | 11 | 13 | 19 | 23 | 31 | 37 | 41 | 53 | 61 | 67 | 71 | 73 | 97 | 109 | 157 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Classes | 2 | 1 | 2 | 3 | 3 | 3 | 4 | 5 | 5 | 6 | 7 | 6 | 8 | 9 | 13 |
| Fixed | 2 | 1 | 2 | 3 | 3 | 1 | 4 | 3 | 3 | 2 | 7 | 2 | 2 | 3 | 3 |

### Orders of level $q$ in discriminant 13

Take $i^2=-2,\ j^2=-p,\ ij=k=-ji$ for $p=13,101,109$. The algebra ramifies at infinity and $p$, by the real sign, $(-2/p)=-1$, unramified odd places away from $p$, and reciprocity at 2. Use the basis
$$
 1,\quad i,\quad (1+i+j)/2,\quad (2+i+k)/4 .
$$
The verifier multiplies all basis pairs, checks closure and checks determinant $1/8$ in standard coordinates. The trace pairing $\operatorname{trd}(x\bar y)$ has determinant $p^2$, so the order is maximal. At 13 enumeration of the diagonal norm $a^2+2b^2+13c^2+26d^2$ on this lattice gives counts modulo sign $1,3,4,6,8,1$ at norms $1,2,3,5,7,13$. Each coordinate of a numerator with denominator four is bounded by the integer square root of $16\cdot13$ divided inside the root by its norm coefficient. There are just two units, and the mass $1/2$ leaves room for no further ideal class.

For $q=3,5,7$ send
$$
 i\longmapsto\begin{pmatrix}0&-2\\1&0\end{pmatrix},\qquad
 j\longmapsto\begin{pmatrix}r&2s\\s&-r\end{pmatrix},
 \qquad r^2+2s^2=-13\bmod q .
$$
Take $(r,s)=(0,1),(0,1),(0,2)$ respectively. Products and full rank modulo $q$ are verified. This is a choice of splitting, canonical only up to conjugation. The preimage of upper triangular matrices is the intersection of maximal orders attached locally to $\mathbf Z_q^2$ and $\mathbf Z_q\oplus q\mathbf Z_q$. It has index $q$, trace determinant $(13q)^2$ and reduced discriminant $13q$. The verifier constructs its basis by clearing the lower left entry with multiples of $i$ and replacing $i$ by $qi$. It checks index and closure.

The level classes above the single maximal class are lines modulo $q$, modulo the two scalar units acting trivially. This follows by forgetting the local index-$q$ sublattice, whose possibilities are precisely those lines. Every stabilizer still has two units. Label the lines $(1,t)$ followed by $(0,1)$. The three norm-two generators act on them by their matrices, giving $B_2$. Indeed the three kernels at 2 are distinct, since equal kernels would give generators differing by a unit, and transporting the level line uses the same map. The unique norm-13 generator $j$ acts as $F=W_{13}$. The norm-$q$ generators modulo sign have one distinct kernel each, checked by exhaustive enumeration. Replacing the line by the kernel of the dual isogeny gives $D=W_q$, sending each kernel to the corresponding image line. The product $FD$ is $W_{13q}$. These operations implement the Brandt and Atkin-Lehner correspondences with no choice of a nontrivial unit.

| $N$ | $h$ | $F$ as image list | $D$ as image list | Traces of $F,D,FD$ |
|---|---:|---|---|---|
| 39 | 4 | 3,2,1,0 | 3,2,1,0 | 0,0,4 |
| 65 | 6 | 5,3,4,1,2,0 | 5,3,2,1,4,0 | 0,2,4 |
| 91 | 8 | 7,4,2,6,1,5,3,0 | 4,7,2,6,0,5,3,1 | 2,2,4 |

Here $F$ has exactly the eigenlines of a trace-zero matrix squaring to $-13$, giving $1+(-13/q)$ fixed points at any odd $q\ne13$. All three permutations $F,D,FD$ square to identity, which also proves commutation. Each preserves the symmetric row-sum-three $B_2$. At 65 the two listed actions are simultaneously conjugate to the advertised actions by the label map $(2,0,4,5,1,3)$ from advertised to current labels. The four permutations are distinct, giving a Klein four action. Only $F$ is fixed-point-free among the three nonidentity elements there. The diagonal of $B_2$ is zero. At 39 **the two involutions coincide** and
$$
 B_2=\begin{pmatrix}0&0&1&2\\0&1&1&1\\1&1&1&0\\2&1&0&0\end{pmatrix}.
$$
The two looped vertices and two unlooped vertices already preclude vertex transitivity on this base. The lifted-code question requires the stronger argument below.

### Binary certificate for the lifts

For a shift $s$, use the matrix $T_s$ with the 1 of row $g$ in column $g+s$. Order the fibres and group coordinates lexicographically, starting at zero. The left and right blocks are $A,B$, and
$$
H_X=[A\ B],\qquad H_Z=[B^t\ A^t].
$$
In the relabelled Eichler basis $W(i)=3-i$, the first two rows of the block array for $A$ have entries $(2,x),(3,y),(3,z)$ and $(1,t),(2,u),(3,v)$, where a pair means target fibre and shift. Obtain the other rows by applying $W$ to both fibre labels, preserving shifts. The multiplicities are checked against the independent Brandt matrix. Set $B=I\otimes(T_0+T_r)+W\otimes T_s$. The voltage data, written as coordinate pairs without commas, are

| group | $x,y,z,t,u,v$ | $r,s$ |
|---|---|---|
| $C_3\times C_5$ | 10, 02, 04, 02, 20, 01 | 21, 24 |
| $C_3\times C_6$ | 12, 04, 15, 12, 20, 05 | 22, 21 |

Hence $A$ commutes with $B$ by equivariance and abelian translation, so $H_XH_Z^t=AB+BA=0$. The verifier independently takes all binary row dot products. At length 120, the two square blocks have nullities 4 and 8. Changing only the shift on $3\to1$ from 10 to 20 destroys orthogonality. Replacing $W$ by $I$ in $B$ preserves $k=8$ but gives girth 4 and $d_X=d_Z=8$.

**Degree correction.** Each check has weight 6. Each qubit has degree **3 in each** of the two matrices, hence 6 across both. Indeed average column weight in a single half must be 3 since there are $n/2$ rows. The separate Tanner graphs are connected by incidence closure. No pair of rows in the same matrix shares two columns. Three rows whose pairwise intersections give three distinct columns are a complete certificate of girth 6. The combined Tanner graph has 4-cycles since intersecting opposite checks overlap evenly.

| instance | ranks $X,Z$ | $H_X$ cycle | $H_Z$ cycle |
|---|---|---|---|
| Eichler 120 | 56,56 | 0,60,9,108,48,119 | 0,9,9,55,51,51 |
| $C_3$ 90 | 41,41 | 0,2,15,17,30,32 | 0,63,15,78,30,48 |
| $C_3$ 144 | 66,66 | 0,0,25,56,56,31 | 0,97,25,90,71,143 |

Cycles alternate row, column, row, column, row, column and close to the initial row. The two vertex sets are disjoint even when numeric labels agree. Binary pivot elimination gives $k=n-r_X-r_Z$.

**Exact minimum distances.** For a Z logical take $H=H_X$ and $S=\mathrm{row}(H_Z)$. Interchange the matrices for X. Seek a nonzero $v$ with $Hv^t=0,\ v\notin S$. The verifier implements the following complete search, independently of any block solver.

1. Every kernel word has even weight by summing the checks, as all columns have weight three. Thus weights up to 11 reduce to weights up to 10, and weights up to 9 reduce to weights up to 8.
2. Anchor the first occupied coordinate. Where a cyclic permutation within all successive equal blocks simultaneously preserves **both** row sets, anchor at the first position in the first occupied block and forbid earlier blocks. The permutation is checked directly and is transitive inside each block. The lower-bound search uses this only at target distance 12, with block size 5 at length 120, and 6 or 8 at length 144.
3. Track the XOR syndrome of the partial support. With $b$ positions remaining, more than $3b$ unsatisfied checks cannot be fixed. Otherwise choose the lowest unsatisfied row. Every completion adds a column from that row. Branch on its least added column in the row, forbidding selected columns and all earlier possibilities for that branch. This covers every completion by its first such choice.
4. At zero syndrome test membership by elimination and stop this path. A minimum logical cannot contain a proper nonempty zero-syndrome subset. Either that subset is a shorter logical or it is a stabilizer whose removal shortens the same logical class. The stopping rule therefore cannot hide a smaller distance. An accepted witness is checked again for weight, zero syndrome, and a one-dimensional rank increase on adjoining it to the stabilizers. Adding the first stabilizer to the length-120 witnesses preserves nontriviality and the stabilizers themselves are rejected.

At length 120 the lower searches visited 737629 nodes for Z and 335190 for X, finding no logical. At length 90 the counts were 150651 and 165898. At length 144 the $C_3$ searches visited 466246 and 517355 nodes in the same order. The following upper witnesses were found by the same search at the next even weight.

| code | type | zero-based support |
|---|---|---|
| Eichler 120 | X | 0, 8, 9, 11, 13, 52, 59, 63, 79, 96, 102, 107 |
| Eichler 120 | Z | 0, 12, 15, 23, 29, 37, 40, 43, 46, 52, 70, 114 |
| $C_3$ 90 | X | 0, 1, 2, 3, 4, 25, 26, 27, 28, 29 |
| $C_3$ 90 | Z | 0, 1, 2, 3, 4, 15, 16, 17, 18, 19 |
| $C_3$ 144 | X | 0, 3, 7, 10, 32, 35, 50, 53, 72, 75, 97, 100 |
| $C_3$ 144 | Z | 0, 3, 12, 15, 25, 31, 37, 43, 50, 59, 62, 71 |

### Equivalence audit

**The 120-qubit CSS code excludes every abelian two-block group-algebra presentation up to qubit permutation.** Run the same search without symmetry through weight six and collect every first zero syndrome, ignoring stabilizer status. On each side the set equals the 60 opposite check rows, all weight six. Any additional word of weight at most six would contain an inclusion-minimal one, already of weight six, so this enumeration is exhaustive. In particular those 60 rows are intrinsic to each stabilizer space, independent of generator choice. In the Tanner graph built from those rows, the number of simple 6-cycles through a qubit is $1,3,4,7$, each occurring 30 times, for either species of check. This count uses every unordered row triple exactly once.

A qubit permutation preserving the CSS spaces must preserve this invariant. A two-block abelian group-algebra code would admit simultaneous regular translations on the two 60-element halves, giving at most two qubit types. Four types contradict this, including after arbitrary stabilizer basis changes or global X/Z exchange. This also excludes a qubit-transitive Cayley action preserving the CSS spaces. This argument does not classify arbitrary nonabelian left-right constructions, local Clifford equivalence, or lifts with more block orbits.

**Both $C_3$ matches are exactly IBM relabellings.** In source coordinates $(a,b,c)$, the two trinomials use shifts $(002,104,202)$, $(023,114,204)$ at length 90 and $(000,111,205)$, $(024,130,215)$ at length 144. In the following table map a left or right qubit $q$ to $\phi(q)+t_L$ or $\phi(q)+t_R$, respectively. The target triples are the indicated CRT coordinates of the IBM labels $(i,j)$.

| length | IBM coordinates | $\phi(a,b,c)$ | $t_L,t_R$ |
|---|---|---|---|
| 90 | $(i\bmod3,j,i\bmod5)$ | $(b,a+b,2c)$ | $(0,2,1),(1,1,4)$ |
| 144 | $(i\bmod3,i\bmod4,j)$ | $(a+2c,3b,2a+3b+5c)$ | $(0,0,2),(2,3,4)$ |

The map is bijective in each case. The target shift sets are $(90,01,02)$ and $(00,20,70)$ at 90, and $(30,01,02)$ and $(03,10,20)$ at 144, on $C_{15}\times C_3$ and $C_{12}\times C_6$ coded in the verifier. Check rows transform by $\phi$ on X and $\phi+t_L+t_R$ on Z. Both transformed row sets are checked exactly. Thus the two matches give no independent new permutation classes. The discovery map's distance upper bounds alone were insufficient to establish the 144 match. Here equivalence and independent distance searches both establish equality.

### Matched controls and limits

The same lower and upper proof applies to **every** listed pair. Each has equal X and Z distances, connected separate Tanner graphs of girth 6, and the weights stated above. The $B_{37}$ template follows directly from the computed $B_2$ with rows $(1,1,1),(1,0,2),(1,2,0)$ after ordering the unique Frobenius-fixed class first. The 72-qubit $B_{37}$ shift specification comes from an earlier local example. All remaining benchmark parameters are taken as inputs defining instances, with their claimed properties recomputed.

| family | $n$ | $k$ | exact $d$ | $kd^2/n$ |
|---|---:|---:|---:|---:|
| IBM | 72 | 12 | 6 | 6 |
| $B_{37},C_3\times C_4$ | 72 | 8 | 8 | $64/9$ |
| IBM or $C_3$ | 90 | 8 | 10 | $80/9$ |
| IBM | 108 | 8 | 10 | $200/27$ |
| $B_{37},C_3\times C_6$ or Heisenberg order 27 times $C_2$ | 108 | 8 | 8 | $128/27$ |
| Eichler 39 | 120 | 8 | 12 | $48/5$ |
| $C_{10}\times C_6$ | 120 | 8 | 10 | $20/3$ |
| $A_4\times C_5$ | 120 | 8 | 8 | $64/15$ |
| IBM or $C_3$ | 144 | 12 | 12 | $12$ |
| Eichler 39 or $B_{37}, C_3\times C_8$ | 144 | 8 | 12 | $8$ |
| $B_{37}, C_4\times C_6$ or $S_3\times S_3\times C_2$ | 144 | 12 | 8 | $16/3$ |

The Eichler 120 ratios against IBM 72, $B_{37}$ 72, IBM 108, IBM 90 and the two length-120 controls in table order are $8/5,27/20,162/125,27/25,36/25,9/4$. These compare $kd^2/n$ only. They prove neither optimality over unlisted lifts nor an advantage under any decoder or noise model.

**Odd-order $B_{37}$ obstruction.** In the specified template at length 90 the group is cyclic of order 15. Over $\mathbf F_{16}$ translations diagonalize since $X^{15}-1$ splits with simple roots. On each character, write the two matrices as
$$
 A=\begin{pmatrix}a&b&b\\ b&0&c\\ b&c&0\end{pmatrix},
 \qquad B=iI+(j+k)W,
$$
where $W$ exchanges the last two coordinates, $a,b,i,j,k$ are nonzero monomial values, and $c$ is a sum of two monomial values of distinct shifts. In characteristic two $B$ is invertible unless $i+j+k=0$. In the singular case its kernel consists of $(x,y,y)$. Then $A(x,y,y)^t=0$ forces $x=0,\ cy=0$. Each singular common kernel therefore has dimension one exactly when $c=0$. The same computation gives the left nullities because the character matrices are symmetric, with inverse characters used for transposed translations. Thus each contributing character accounts for two encoded qubits in the total dimension formula.

The condition $c=0$ forces character order dividing 3 or 5, since the difference of the repeated shifts is nonzero modulo 15. Three fifth roots cannot sum to zero in characteristic two. Repetitions cancel in pairs and a primitive fifth root has degree four, with minimal polynomial $1+X+\cdots+X^4$. Only the two order-three characters remain. Thus $k\le4$ for this template. The verifier enumerates all normalized triples and nonzero repeated differences using $t^4=t+1$. Semisimplicity alone would not remove the need to analyze the $W$ block.

**Central girth threshold.** Suppose $B=I\otimes\sum_{s\in S}T_s$ with $S=\{0,a,b\}$ after translation in an abelian group. In a fixed row fibre, coincident ordered differences of distinct elements of $S$ give two shared columns, hence a square. These six differences must be distinct. Two genuine parallel edges in one block of $A$ give differences $\pm d$. They too must be distinct and must avoid the six others, since the two halves of the check matrix have disjoint columns. This requires eight distinct nonzero elements, hence $|G|\ge9$. Counting unordered $\{a,b\}$ and oriented $d$ gives $0,0,0,36,48$ for $C_8,C_4\times C_2,C_2^3,C_9,C_3^2$, respectively. These are local counts. The counting lower bound also works for a regular noncommutative right action by using ordered quotients $s_i s_j^{-1}$ in place of differences. No global sufficiency of the local difference test is assumed. For attainment the verifier constructs a full connected central example over $C_3^2$ with $S=\{00,01,10\}$ and the $B_{37}$ left template with $a=T_{00}, b=T_{01}, c=T_{00}+T_{11}$. It certifies $[[54,4,6,6]]$ and both girths exactly six.

**Survival qualification.** A sufficient hypothesis for $d_X\le d_{\rm cl}(\ker B^t)$ is that some **minimum** kernel word $v$ has $(v,0)\notin\mathrm{row}(H_X)$. Its syndrome under $H_Z$ vanishes by construction. A longer survivor alone does not justify this argument. For a counterexample to the unrestricted central statement over $C_6$, use $A=1+x,\ B=(1+x)(1+x^3)$. Classical minimum weight is 2. A surviving left support $\{0,1,2\}$ exists and exhaustive testing of all 12-bit vectors of weight below three gives $d_X=3$. This example is outside the girth-six trinomial subclass. If the classical kernel is generated by its minimum words, any survivor does suffice by linearity.

## Pillar 2. The heptic, its order and the other Hecke factors

### Splitting at 101

At 101 take $\sqrt2$ as quadratic generator. In increasing lexicographic coordinates the supersingular list is
$$
 0,\ 3,\ 21,\ 37+\sqrt2,\ 37-\sqrt2,\ 57,\ 59,\ 64,\ 66.
$$
The unit list starts with 6 and has eight 2s. Thus full-unit mass is $1/6+8/2=25/6$. Using units modulo sign would give $25/3$. Only one pair is exchanged. The **Brandt** polynomial of $U$ is $(x-1)^8(x+1)$. On cusp forms Fricke has trace $-6$, with the rational orbit of sign $+1$ and the heptic of sign $-1$.

Here is the complete $B_2$ calculation in compressed form. The rows list the zero-based target indices, with repetitions.
$$
 (888),\ (677),\ (234),\ (258),\ (258),\ (347),\ (177),\ (116),\ (034).
$$
For sign $s$ take one index $i$ from each Frobenius pair and include fixed indices only for $s=+1$. On functions of sign $s$ the column of a pair is the sum of the selected column and $s$ times its partner. For the matrix $M$ so obtained, start with $c_0=1$ and compute $kc_k=-\sum_{j=1}^k c_{k-j}\mathrm{tr}(M^j)$. This gives the descending characteristic coefficients. Removing the constant eigenvalue $\ell+1$ from $U=+1$ gives the following two factors of degree seven. The $U=-1$ factors are $x$ and $x+2$ respectively.
$$
\begin{aligned}
 P_7(x)&=x^7-13x^5+2x^4+47x^3-16x^2-43x+14,\\
 P_{7,3}(x)&=x^7-4x^6-7x^5+38x^4+4x^3-96x^2+13x+68.
\end{aligned}
$$
The relative Manin dimensions at 101 are 8 for reflection minus and 9 for reflection plus. The first polynomial is irreducible by the next calculation. Multiplicity one and dimension therefore give one orbit of degree seven with coefficient field generated by $a_2$. This also identifies which orbit has the second polynomial.

### Galois group and the meaning of "first"

For each prime $l$ the degree of $\gcd(P,x^{l^k}-x)$ counts roots over $\mathbf F_{l^k}$. Subtract the contributions from proper divisor degrees and divide by $k$. Total recovered degree equal to $\deg P$ checks separability. The verifier uses modular squaring and polynomial Euclidean division. Dedekind's Frobenius theorem then supplies permutations with exactly those cycle lengths.

| Prime | Cycle type for $P_7$ | Use |
|---:|---|---|
| 3 | $3,4$ | Corrects the ancillary claim of a 7-cycle here |
| 5 | $1,6$ | Odd permutation |
| 17 | $1,1,5$ | 5-cycle |
| 29 | $7$ | Irreducibility and transitivity |
| 109 | $1,1,1,1,3$ | 3-cycle |
| 883 | $1,1,1,1,1,2$ | Independent transposition |

There are 12 distinct separable types below 600. Transitivity in prime degree gives primitivity. Jordan's theorem for a primitive permutation group with a prime cycle of length at most $n-3$ applies to **3** at 109. The 5-cycle does not satisfy this hypothesis in degree 7. Hence the group contains $A_7$, and the 6-cycle gives $S_7$ of order 5040. Independently, the conjugates of the transposition define an invariant graph on the roots. Its connected components are blocks, so primitivity forces connectedness. Edge transpositions of a connected graph generate the full symmetric group.

**Field correction.** For $K=\mathbf Q(a_2)$ it is $\operatorname{Gal}(\widetilde K/\mathbf Q)=S_7$ for the normal closure $\widetilde K$. The literal degree-seven field cannot have 5040 automorphisms. In fact its point stabilizer $S_6$ fixes only that point, so $K$ contains no other root and $\operatorname{Aut}_{\mathbf Q}K=1$. The normal closure is unsolvable since $A_7$ is nonabelian simple.

For every smaller prime level both Fricke eigenspaces have dimension at most six as checked by the prime census, including genus zero at 2 and 3. A Galois orbit has constant Fricke sign. Thus 101 is the first **prime level in weight two with trivial character** admitting a degree-seven orbit. No claim of historical priority follows. The comparison sequence at $11,23,41,47,59,83,101$ has groups $1,C_2,S_3,S_4,S_5,S_6,S_7$ on the successive selected fields. This is a sequence of examples, with no field inclusions asserted. Unsolvability already occurs at $S_5$.

For the smaller symmetric cases the table gives primes realizing an $n$-cycle, an $(n-1)$-cycle with a fixed point, and a transposition, respectively. Transitivity and the transitive point stabilizer imply double transitivity. Conjugating the transposition then gives every transposition. At 23 the quadratic is irreducible modulo 2.

| Level or orbit | $n$ | Primes |
|---|---:|---|
| 41 | 3 | 3, 5, 5 |
| 47 | 4 | 2, 3, 43 |
| 59 | 5 | 3, 7, 61 |
| 83b | 6 | 3, 5, 313 |
| 97b | 4 | 3, 2, 23 |
| 109c | 4 | 5, 2, 19 |

### Integral closure

For a root $\alpha$ of a monic irreducible $P$ of degree $n$, use Newton sums to compute $\det(\mathrm{Tr}(\alpha^{i+j}))_{0\le i,j<n}$. For 101b this is
$$
 4\,605\,546\,856\,448=2^{18}\cdot17\,568\,767.
$$
Trial division proves the odd factor prime. The index-discriminant identity eliminates every odd index divisor. Start with the power basis in ascending order. For each nonempty bit mask test half the sum of the selected current basis vectors for integrality. To do so clear denominator $d$, compute powers of the numerator modulo $P$, take traces using the power sums, and use Newton's identities for its multiplication characteristic polynomial. Its coefficient of degree $n-j$ must be divisible by $d^j$. This is necessary and sufficient since the characteristic polynomial of an integral element is integral and conversely a monic integral annihilator suffices.

On success replace the highest selected basis vector by this half-sum. This contains the old lattice and halves its covolume. The process need only maintain a lattice of integral elements. If a larger integral lattice has even relative index, the finite quotient contains an element of order two. Subtracting a current lattice element leaves exactly one of the tested masks. Thus failure of every mask proves maximality once odd factors are excluded.

| Orbit | Power discriminant | Successful masks in order | Index | Field discriminant |
|---|---:|---|---:|---:|
| 101b | 4,605,546,856,448 | 10, 20, 34, 39, 68, 68 | 64 | 1,124,401,088 |
| 83b | 579,816,704 | 30, 34, 48 | 8 | 9,059,636 |
| 97b | 2,777 | none | 1 | 2,777 |
| 109c | 7,537 | none | 1 | 7,537 |

Bit zero denotes the first vector. All 127 terminal masks fail at 101b, and the determinant of the final change of basis has absolute value $1/64$. In particular $D_K=2^6\cdot17\,568\,767$. For the other rows the same computation verifies squarefreeness of the odd part and exhausts the corresponding masks.

### Exact Sturm tests and the degree-14 factors

For $P=P_{7,\ell}$ with $P_{7,2}=P_7$ define
$$
 Q(y)=-P(\sqrt y)P(-\sqrt y),\qquad
 R(t)=t^7P(t^{-1}+\ell t)=\prod_\lambda(1-\lambda t+\ell t^2).
$$
Both are expanded by integer coefficient convolution. With ascending coefficients the outputs are

| $\ell$ | $Q$ | $R$ |
|---:|---|---|
| 2 | $(-196,2297,-4354,3391,-1312,263,-26,1)$ | $(1,0,1,2,1,0,-1,-2,-2,0,8,32,32,0,128)$ |
| 3 | $(-4624,13225,-14280,7674,-2242,361,-30,1)$ | $(1,-4,14,-34,88,-180,364,-616,1092,-1620,2376,-2754,3402,-2916,2187)$ |

For each input $f$ the chain begins $f,f'$ and repeatedly appends the negative rational remainder until a nonzero constant. The endpoints are checked nonroots of $f$. Ignoring zero entries, subtract right sign variations from left. Sturm's theorem counts seven roots for each $P$ in $(-4,4)$ and seven for each $Q$ in $(0,4\ell)$. Thus each quadratic in $R$ has conjugate nonreal roots with product $1/\ell$ and modulus $1/\sqrt\ell$. The coefficient checks give $R(t)=\ell^7t^{14}R(1/(\ell t))$. This proves the claimed RH property of the **heptic factors** of the Bass determinant. The Brandt matrices have automorphism weights. No unweighted simple-graph zeta interpretation or assertion about trivial factors is needed.

At level 157 the two polynomials in the next table of Manin factors have degrees 5 and 7, irreducible modulo 2 and 3 respectively. Both lie strictly within the Ramanujan window. The same Sturm calculation gives 5 and 7 roots between $\pm2828/1000$ and only 3 and 5 between $\pm2$. The squared outer endpoint is $499849/62500<8$. The dimensions exhaust genus 12. The Fricke trace is $5-7=-2=1-h(-628)/2$. In particular there is no degree-three orbit there.

### Independent Manin computation for pillars 2 and 3

Here $\eta$ is the reflection sign and $W$ is Fricke. In particular, the minus in the modular-symbol calculation selects one copy of **all** cusp forms. The sign $W=-1$ is a different cut. The convention below records monic polynomials by coefficients in **ascending** degree.

For $g\in\mathrm{SL}_2(\mathbf Z)$ with bottom row $(c,d)$, denote the path from $g0$ to $g\infty$ by $[c:d]$. Left cosets at prime level are indexed by $\mathbf P^1(\mathbf F_p)$. The Manin presentation of rational relative homology follows by triangulating with Farey edges. Reversing an edge negates it and the oriented boundary of a triangle sums to zero. Stabilizers of elliptic points contribute no rational torsion. On the dual we therefore solve
$$
 v(c,d)+v(d,-c)=0,\quad
 v(c,d)+v(d,-c-d)+v(-c-d,c)=0,\quad
 v(-c,d)=\eta v(c,d).
$$
The last identity implements reflection $z\mapsto-\bar z$. Sparse elimination over $\mathbf Q$ expresses each edge as a row of values on a free dual basis. For $F(r)=\{\infty,r\}$ we expand the continued fraction into consecutive convergents. Successive denominator pairs give the bottom rows, multiplying by $\eta$ on edges with determinant $-1$ to correct the first column. We check $F(1/c)-F(0)=[c:1]$ for every residue, including $c=0$.

Fricke sends $[c:1]$ to $F(-c/p)$. For $\ell\ne p$ the weight-two Hecke correspondence sends it to
$$
 F(\ell/c)-F(0)+\sum_{j=0}^{\ell-1}\bigl(F((1+jc)/(\ell c))-F(j/\ell)\bigr).
$$
These are the images under $z\mapsto\ell z$ and $z\mapsto(z+j)/\ell$. We derive the matrices from the free edges and test their action on every finite label. The omitted label $[1:0]$ is the reverse of $[0:1]$. We test $W^2=1$ and commutation, then use the power sums $\mathrm{tr}((1\pm W)T_\ell^j)/2$ in Newton's identities. The two-cusp boundary adds just one $\eta=+1,W=-1$ line with $T_\ell=\ell+1$, since Fricke exchanges the cusps. The Eichler-Shimura identification and complex conjugation give one copy of each cusp eigenform per reflection sign. Level one contributes no weight-two cusp forms. Both signs give the following cuspidal results after removing the boundary.

| $p$ | $W=+1$ factors of $T_2$ | $W=-1$ factors of $T_2$ | cusp trace of $W$ |
|---|---|---|---:|
|17|none|$(1,1)$|−1|
|73|$(1,3,1)$|$(-1,1),(-3,-1,1)$|−1|
|83|$(1,1)$|$(-8,-12,20,7,-9,-1,1)$|−5|
|97|$(-1,3,4,1)$|$(-1,6,-1,-3,1)$|−1|
|101|$(0,1)$|$(14,-43,-16,47,2,-13,0,1)$|−6|
|109|$(-1,-1,2,1)$|$(-1,1),(3,-4,-5,1,1)$|−2|
|113|$(-1,-1,2,1)$|$(-1,1)$ twice, $(1,1),(-9,-5,2,1)$|−3|
|157|$(1,-7,-6,5,5,1)$|$(-1,27,-21,-22,21,2,-5,1)$|−2|

In particular the reflection-minus space at 109 has dimension eight. Its $T_2$ polynomial is $(x-1)(x^3+2x^2-x-1)(x^4+x^3-5x^2-4x+3)$, equal to the Brandt polynomial after removing $x-3$. The three Fricke signs in this order are $-1,+1,-1$. Both calculations give $\mathrm{tr}(W_{109})=-2$. At 157 the reflection-minus dimension is twelve, while Fricke minus has dimension seven.

Each block is isolated by evaluating the product of all **other distinct** factors at $T_2$. We verify that the product of all distinct factors annihilates the space, that each complementary product is nonzero, and that $W$ acts on its image by the given sign. At 113 the two copies of $x-1$ form one quadratic orbit. On this image $T_3^2=2T_3+2I$ and $x^2-2x-2$ is irreducible. The $W=-1$ cubic is irreducible modulo 2. The 73 quadratics have discriminants 5 and 13. The 97 quartic has no roots among $\pm1$, and a factorization into integral monic quadratics would require opposite constant terms $\pm1$ and middle coefficients summing to $-3$ with product $-1$, impossible. For $t=\zeta_7+\zeta_7^{-1}$, $t^3+t^2-2t-1=0$ by summing the seventh roots of unity. Thus $t-1$ and $-1-t$ give the 97a and 109b cubics. Their discriminants are 49 and no index 7 is possible by Minkowski's discriminant bound.

### Exact periods and twist tests

For a fundamental discriminant $D$ coprime to $p$, put $q=|D|$, $\eta=\mathrm{sgn}(D)$ and $e=(D/p)$. The primitive quadratic Gauss sum identity gives, up to the nonzero Gauss and period factors,
$$
 L(f\otimes\chi_D,1)\ \longleftrightarrow\ \sum_{a\bmod q}\chi_D(a)F(a/q).
$$
Indeed integrating $2\pi i f(z)\,dz$ against the sum of paths gives the twisted Fourier series via additive character orthogonality, with the central value obtained by the Mellin integral at the cusps (Birch-Stevens). Reflection pairs $a$ with $q-a$, so we evaluate half the sum. Quadratic reciprocity gives $\chi_D$ as a product of Legendre tables for the odd prime discriminants and the periodic character of $-4$, $8$ or $-8$ where applicable. Each resulting row is tested to be a left $W$-eigenvector of sign $-\eta e$ or zero. The functional equation has sign $-W\chi_D(-p)=-W\eta e$. Only sign $+1$ zeros count as non-parity hits.

The period pairing on each reflection eigenspace of cuspidal homology is nondegenerate by Eichler-Shimura. The complementary product for an irreducible block acts invertibly there and kills every other block, including the Eisenstein line. Thus a zero projected row proves vanishing for every conjugate. Conversely the projected rational row on a multiplicity-one field block is either zero or cyclic over the field, hence in the latter case no conjugate can annihilate it. We also project the untwisted $\{0,\infty\}$ in the positive reflection space. **Every** $W=-1$ orbit above has nonzero untwisted central value, and all $W=+1$ blocks have zero. In particular the 113 and 73 exceptions below are genuine individual twist zeros.

Each conjugate with even functional equation and central zero contributes order at least two to the product $L$-function. The resulting bounds 6 and 8 are **lower bounds on analytic rank**, with no assertion of equality. Turning these into Mordell-Weil ranks for the higher-dimensional factors would require additional arguments.

* Among 605 negative split fundamental discriminants with $|D|<4000$ at 109, the 109b zeros are exactly $-1844,-1959,-2099,-2207$. Among the 63 in that interval of odd prime absolute value split at **both** 97 and 109, the 97a zero set is $\{-727\}$ and the 109b zero set is $\{-2099,-2207\}$. Each zero yields analytic rank at least 6.
* Among 304 negative inert fundamental discriminants with $|D|<2000$ at 109, 82 have odd prime absolute value. Exactly $-199,-367,-419,-1423$ of those 82 vanish on 109c, giving analytic rank at least 8. At $-1487$ the 109c value is nonzero. The only other 109c hit is $-1687=-7\cdot241$, also the sole simultaneous 109a and 109c hit in that range. The 109a hits with $|D|<100$ are exactly $-8,-51,-52,-59,-67$.
* For 83b there are no zeros on the 54 positive fundamental $1<D<400$ split at 83. Independent negative inert tests give zero hits on 83b and 101b among respectively 222 and 221 cases with $|D|<1500$. At 97b exactly one of 598 negative inert cases with $|D|<4000$ vanishes, namely $D=-2739$ with $h=16$.

### The rational factors at 101 and 73

The integral curve $y^2+y=x^3+x^2-x-1$ has $(b_2,b_4,b_6,b_8)=(4,-2,-3,-4)$, discriminant $101$ and multiplicative reduction at 101, hence conductor 101. Point counting gives $a_2,a_3,a_5=0,-2,-1$, exactly the three Manin eigenvalues of its unique rational factor by modularity. The 101b $T_3$ polynomial is $(68,13,-96,4,38,-7,-4,1)$. At $D=-24$, split at 101, both projections vanish, with an even sign on 101a only.

Here we also certify **algebraic** rank at least two. Completing the square and taking twist parameter $d=-6$ gives $Y^2=C(X)=X^3-24X^2-576X+10368$ via $X=4dx$, $Y=4d^2(2y+1)/\sqrt d$ over the quadratic field. There is no rational 2-torsion since the monic cubic has no root modulo 5. The points $P=(4,88)$ and $Q=(9,63)$ satisfy the equation. The slope $-5$ gives $X(P+Q)=36$. Reduction modulo 43 is good, with roots $14,20,33$ of $C$. The Legendre signs of the three differences from these roots are respectively $(-,-,+),(+,-,-),(-,+,-)$ for $P,Q,P+Q$. For a finite double $2R$, evaluating the tangent-line identity $C(X)-L(X)^2=(X-X(R))^2(X-X(2R))$ at each root shows every nonzero such difference is a square. Thus none of the three can be divisible by two even after reduction. An integral dependence could be divided by its common power of two since there is no 2-torsion, contradicting this test.

For completeness the models $y^2+xy=x^3-x^2+bx+c$ for $(b,c)=(-1,0),(4,-3)$ have discriminants $73,-73^2$ and $a_2=1$. Both have conductor 73 since $c_4=9-48b$ is a unit there. Completing the square gives the first cubic $x^3+Ax^2-x$ with $A=-3/4$. The quotient by $(0,0)$ has cubic $z^3-2Az^2+(A^2+4)z$ by the elementary two-isogeny formula. Substitution $z=x+A$ recovers the second completed cubic. This proves the isogeny internally, leaving catalogue numbering a naming convention.

## Pillar 3. Exactly when the divisibility argument works

### The single-orbit implication

Let $p\ge5$ be prime and $D<0$ a fundamental discriminant inert at $p$. Write $w=|\mathcal O_D^\times|/2$ and use geometric supersingular classes indexed by $i$. In a maximal order $R_i$ put
$$
 L_i=(\mathbf Z+2R_i)\cap B^0,\qquad
 r_i(n)=\#\{x\in L_i:\operatorname{nrd}x=n\},\qquad
 e_i=\frac{w\,r_i(|D|)}{u_i}.
$$
Here $B^0$ means trace zero. With this normalization $e=e_D$ is the integral CM divisor of degree $h(D)$. To see the normalization, a vector maps $\sqrt D$ into $R_i$, and its scalar congruence modulo $2R_i$ is the one needed for $(D+\sqrt D)/2$. The norm modulo 4 determines this parity. Conversely each embedding gives such a vector. Fundamental discriminants guarantee optimality. Stabilizers under conjugation have order $2w$, so the number of conjugacy classes is $2wr_i/u_i$. The two orientations at the inert prime are exchanged by conjugating the quadratic source. They are distinct since inner conjugation by local units is trivial on the residue field of the maximal order. Thus either orientation gives $e_i\in\mathbf Z$. The Eichler optimal embedding formula, equivalently Deuring reduction of the ideal classes with one orientation, gives $\sum_i e_i=h(D)$. This also handles the extra units at $-3,-4$.

For a right ideal $I$, right multiplication by the invertible two-sided ramified ideal $\mathfrak P$ preserves its left order. Indeed $xI\mathfrak P\subset I\mathfrak P$ iff $xI\subset I$. Thus the representation numbers and units agree in each Frobenius pair. **$U^t e=e$ holds before imposing any vanishing condition.** The same holds for the degree-zero part
$$
 w_D^{\rm cusp}=e-\frac{h(D)}{M}\,(1/u_i)_i,\qquad M=\sum_i1/u_i=(p-1)/24 .
$$
This is the vector denoted by full $w_D$ in the question, up to harmless normalization. In function coordinates, multiplication by $\operatorname{diag}(u_i)$ identifies the divisor representation with the previously used Hecke representation by detailed balance. Then $e$ becomes $w r$, and the Eisenstein line is constant.

Use the weight-two prime-level Gross central-value formula, i.e. the definite quaternion specialization of the Waldspurger period formula. For a normalized newform $f$ of trivial character with $W_p=-1$, and the inert fundamental $D$ above, it identifies
$$
 L(f,1)L(f\otimes\chi_D,1)=C(f,D)\,
 \big|\textstyle\sum_i e_i\phi_f(i)\big|^2,\qquad C(f,D)>0,
$$
where $\phi_f$ is a nonzero corresponding Brandt eigenfunction. The normalization of the eigenfunction and the positive norms and local factors are immaterial to the zero test. This uses the trivial ideal class character, no conductor factors at $p$, and the definite algebra ramified at $p,\infty$. One must retain the untwisted factor when reversing an implication.

**Theorem.** If the cuspidal $U=+1$ space is a single Galois orbit and $f$ belongs to it, then
$$
 L(f\otimes\chi_D,1)=0\quad\Longrightarrow\quad
 w_D^{\rm cusp}=0\quad\Longrightarrow\quad
 m_p=\frac{p-1}{\gcd(p-1,12)}\ \mid\ h(D).
$$

Indeed one zero implies the corresponding period is zero. The eigenline is defined over algebraic numbers, and $e$ is rational, so all its Galois conjugate periods vanish. The functional given by $e$ already annihilates $U=-1$ by invariance. By the single-orbit hypothesis this exhausts the cusp space. The only remaining functional is the mass functional scaled to degree $h(D)$, proving full vanishing. Consequently $e_i=24h(D)/((p-1)u_i)$. Since $u_i$ is even and $e_i$ integral, $(p-1)\mid12h(D)$, exactly the displayed divisor. If $L(f,1)\ne0$, full vanishing also forces the individual central zero. The divisibility alone is only necessary.

The argument requires no simplicity of $J_0(p)$. With multiple $U=+1$ orbits the same conclusion follows from vanishing on **all** of them. It need not follow for a given orbit. The examples below refute removing the hypothesis in general. They do not prove that every reducible level must have an exception. As a concrete check against the bare inference from invariance, take $p=17,D=-3$. The entire Brandt space is fixed by $U$, yet $4\nmid1$ and the twist is nonzero.

The sign table and irreducibility certificates give the following sharp uses.

| $p$ | Fricke-minus orbit degrees | $m_p$ | Consequence for an inert twist zero |
|---|---|---:|---|
| 17 | 1 | 4 | $4\mid h(D)$ |
| 73 | 1, 2 | 6 | The quadratic alone can fail |
| 83 | 6 | 41 | $41\mid h(D)$ on 83b |
| 97 | 4 | 8 | $8\mid h(D)$ on 97b |
| 101 | 7 | 25 | $25\mid h(D)$ on 101b |
| 109 | 1, 4 | 9 | The proof needs both projections |
| 113 | 2, 1, 3 | 28 | The cubic alone can fail |

At 97 and 113 the other Fricke sign already precludes a simple full Jacobian. At 109c all four listed prime hits happen to have $h=9$. Their rational companion is nonzero, so these examples give no general orbitwise theorem for level 109.

For $p\equiv1\bmod4$, $\nu_2(\gcd(p-1,12))=\min(\nu_2(p-1),2)=2$. Hence $\nu_2(m_p)=\nu_2(p-1)-2$ exactly, also checked across the 20 such primes through 193. The forced lower bound on $\nu_2(h(D))$ applies to full vanishing or to the single-orbit setting just proved. In particular, for $p\equiv1\bmod16$ it excludes both odd class numbers and $2\parallel h$. For a two-prime discriminant the Sylow 2-subgroup is cyclic, so the bound at 97 requires an element of order at least 8. No such 2-adic gain holds at 101. For an odd prime discriminant genus theory gives odd class number, so the necessary residues at 83 and 101 are respectively $41\bmod82$ and $25\bmod50$.

### Independent quaternion cross-check of the individual projections

In addition to the Manin calculation I constructed the Gross lattices for 17, 73, 83, 97, 101, 109 and 113. This permits checks of the **actual** CM vectors and their projections, including the reducible levels. Here are construction details sufficient to reproduce the computation.

Write $i^2=-a,\ j^2=-p,\ k=ij=-ji$. Use $a=1$ at 83, $a=2$ at 101 and 109, $a=3$ at 17 and 113, $a=7$ at 73 and 97. In each case $(-a/p)=-1$. For $a=3,7$ choose an even $b$ with $b^2\equiv-p\bmod a$, so the symbol at $a$ is split. The real sign and reciprocity then leave only $p,\infty$ ramified.

* At $a=1$ take $\mathbf Z[i]+\mathbf Z[i](1+j)/2$. The element $z=(1+j)/2$ satisfies $z^2=z-21$ and $zi=i(1-z)$. The trace determinant is $83^2$ and the trace-zero basis is $2i,j,i+k$ for the Gross lattice.
* At $a=2$ the order above yields Gross basis $2i,i+j,(i+k)/2$.
* At $a=3,7$ put $z=(1+i)/2$, $R_0=\mathbf Z[z]+\mathbf Z[z]j$ and $v=(bi+k)/a$. Enlarge $R_0$ by $\mathbf Z v$. Indeed $v^2=-(b^2+p)/a$, $jv=-bv+((p+b^2)/a)i$, $vj=-jv$, $iv=-b-j$, $vi=-b+j$. Since $av\equiv b+j\bmod 2R_0$, both $zv$ and $vz$ lie in the enlarged lattice. Its index over $R_0$ is $a$, giving trace determinant $p^2$ and maximality. The Gross basis is $i,2j,j+v$. To check this, $2R_0$ with scalar parts subtracted gives $i,2j,j+k$, and adjoining $2v$ permits $j+v$ since $a$ is odd. Conversely these three proposed vectors generate $2v$ and $j+k$.

For each small odd auxiliary prime $q\nmid ap$, split $i$ as the two-by-two matrix with rows $(0,-a),(1,0)$ and $j$ with rows $(A,aB),(B,-A)$ where $A^2+aB^2=-p\bmod q^2$. A unit derivative allows a lift. The relations and determinant show that this is a splitting over $\mathbf Z_q$. Choose a determinant-one basis change $C$ with first column lifting each projective line. Change the local order to the endomorphisms of the lattice with basis $C\operatorname{diag}(1,q)$, holding all other localizations fixed. Their intersection is a global maximal order. A new Gross vector has the form $V/q$ for an old Gross vector $V$. Conjugating into that basis shows the lower left entry of $C^{-1}VC$ must vanish modulo $q^2$ and its first diagonal entry modulo $q$. Trace zero handles the other diagonal entry. These are also sufficient. The verifier solves the lattice congruences by unit pivots, reduces by integral shears and verifies Gram determinant $4p^2$. For a Gram matrix $G$, Cauchy-Schwarz gives $v_i^2\le M(G^{-1})_{ii}$ when $v^tGv\le M$. Two coordinates are bounded this way and the third by completing the square with integer square roots.

To prove coverage, maximal order types are the orbits of ideal classes under $U$. Indeed every type occurs as a left order by local principality. After conjugating to equal left orders, the quotient of two ideals is two-sided. Away from $p$ such ideals are scalar and at $p$ the radical squares to $(p)$, leaving just the two possibilities modulo scalars. Thus the type count is $(\#SS+\operatorname{tr}U)/2$. Distinct lists of representation numbers through $4p$ already realize exactly this many types in each run. A type occurs once exactly when its order contains a norm-$p$ element, which generates the radical locally and is a unit elsewhere. Its trace is divisible by $p$ and bounded by $2\sqrt p$, hence zero. This is equivalent to $r(4p)>0$, since a Gross vector whose norm is divisible by four is twice an order element by the scalar parity condition. Unit traces give $u=2+2r(3)+r(4)$. Both multiplicities and mass are checked.

For the final identification, impose these multiplicities and unit orders and match each type to a Frobenius orbit. The remaining permutation is unique at every level after imposing
$$
 B_3 r(n)=r(9n)+\left(\frac{-n}{3}\right)r(n)+3r(n/9)
$$
with nonintegral indices interpreted as zero. This is the local neighbor count. An integral trace-zero vector of norm $n$ belongs to one neighbor per invariant line of its reduction. A nonzero reduction has $1+(-n/3)$ such lines, with the symbol interpreted as Legendre, and a zero reduction has four. This gives $(1+(-n/3))r(n)+3r(n/9)$. A nonintegral neighbor vector multiplied by three is a vector of norm $9n$ with nonzero nilpotent reduction. Its image equals its kernel, specifying a unique line. In that basis both diagonals are multiples of three, the upper right is a unit, and the determinant condition gives the required lower left divisibility by nine. This contributes $r(9n)-r(n)$, proving the identity.

On every negative inert case included in the Manin tests, the verifier checks integrality, degree, $U^t e=e$, and equality of the two independently obtained lists of zero and nonzero projections. In function coordinates it removes the mass line by $B_2-3I$, then applies every other distinct Fricke-minus factor. All relevant factors are distinct as polynomials after grouping the repeated eigenvalue at 113. The following vectors are in lexicographic supersingular order. The last column uses 1 for nonzero in the orbit order of the table above.

| $p$ | $D$ | $h(D)$ | $e_D$ | Surviving blocks |
|---:|---:|---:|---|---|
| 73 | −31 | 3 | 0,0,1,1,1,0 | 1,0 |
| 113 | −71 | 7 | 0,1,1,0,0,1,1,1,1,1 | 1,1,0 |
| 113 | −431 | 21 | 1,2,2,2,2,2,2,2,3,3 | 1,1,0 |
| 113 | −1163 | 7 | 1,0,0,2,2,0,0,0,1,1 | 1,1,0 |
| 113 | −2239 | 35 | 2,4,4,3,4,3,3,4,4,4 | 1,1,0 |
| 97 | −2739 | 16 | 2,2,2,2,2,2,2,2 | 0 |
| 109 | −1687 | 18 | 2,2,2,2,2,2,2,2,2 | 0,0 |

At 113 the full prime window below 1500 contains 64 inert odd prime discriminants, with three cubic zeros. Excluding $-3$ gives the quoted 3 hits and 60 misses. All four displayed 113 class numbers violate $28\mid h$. All the displayed 73 and 113 divisors are nonconstant in function coordinates.

### Rédei census and reducibility tests

We enumerate fundamental $D$ by the squarefree criterion on $D$ or $D/4$ with its appropriate residue class. For $D<0$, count reduced forms $[a,b,c]$ with $|b|\le a\le c$, $b^2-4ac=D$, taking $b\ge0$ on either boundary. The bound $3a^2\le |D|$ makes this exhaustive. Write $t$ for the number of prime discriminants. Genus theory gives $2$-rank $t-1$. For $t=2$, write $D=d_1d_2$ with $q_i$ the rational prime below $d_i$. The Rédei matrix has off-diagonal bits $[(d_i/q_j)=-1]$ and the diagonals fixed by the sum condition. Its rank is zero exactly when both symbols are $+1$, using the Kronecker symbol at 2. By the Rédei rank formula the 4-rank is then one, and otherwise zero. The verifier independently checks equivalence to $4\mid h(D)$ in every two-prime case.

**Window repair.** The full open interval $-1500<D<0$ at 17 has 212 inert fundamental discriminants. The one-prime count includes $D=-3$, inert with $h=1$ and nonzero period. Beginning at $|D|=7$ removes precisely that case because $-4$ splits. Thus the advertised first denominator 63 is correct only with that exclusion.

| Inert stratum at 17 | All cases | Vanishing | Vanishing with $4\mid h$ |
|---|---:|---:|---:|
| One prime | 64 | 0 | 0 |
| Two primes, 4-rank zero | 57 | 0 | 0 |
| Two primes, 4-rank one | 46 | 24 | 24 |
| At least three primes | 45 | 17 | 17 |

At 113, $m=28$. Among 142 inert negative discriminants of odd prime absolute value below 4000, the cubic zeros are exactly $-71,-431,-1163,-2239$ with respective class numbers $7,21,7,35$. Both other $W=-1$ blocks remain nonzero on every such prime. The first three hits occur below 1500. At 73, $m=6$ and $D=-31$ is inert with $h=3$. Its $x^2-x-3$ projection vanishes while the rational $x-1$ projection survives. These are explicit failures of an orbit-by-orbit divisibility rule with irreducibility omitted. The nonzero complementary components also exclude full vanishing in these examples. At level 17 all $24+17=41$ hits have $4\mid h(D)$, while the other $22+28$ members of the last two strata show that this divisibility is insufficient. The class-number obstruction excludes full vanishing on **all** inert prime discriminants at either level since $m$ is even and $h$ is odd.

### Additional 83b test through absolute discriminant 99,999

**The minimum deviation is attained twice.** The seven types at 83 have $(u,\text{multiplicity})$ in construction order $(2,1),(2,1),(2,1),(4,1),(6,1),(2,2),(2,1)$ and total mass $41/12$. The expanded vectors below use that order, before matching them to the lexicographic supersingular list.

For fundamental $D=-n$ inert at 83, vectors of norm $n$ correspond to optimal embeddings via the image of $\sqrt D$. The embedding formula gives $\sum_i r_i(n)/u_i=h(D)/w$ with $w=|\mathcal O_D^\times|/2$. The verifier checks this identity on **all 15,013** such discriminants in the interval, including $-3,-4$. The representation function is $U=+1$ invariant. By the irreducible sextic calculation its nonconstant part belongs entirely to 83b. A nonzero rational projection on this simple orbit is nonzero on each conjugate eigenspace. Gross's central-value formula then gives nonvanishing of every corresponding twisted central value. A constant would have to be $12h(D)/(41w)$, so only the 199 cases with $41\mid h(D)$ remain eligible. The verifier takes the ordinary unweighted sum of absolute deviations over all eight coordinates on **every** candidate, without first imposing any one coordinate.

| $D$ | $h$ | Target | $r$ in verifier order | Sum of deviations |
|---|---:|---:|---|---:|
| $-25959$ | 164 | 48 | 50,44,48,48,48,48,48,50 | 8 |
| $-38023$ | 82 | 24 | 24,24,28,24,24,22,22,24 | 8 |

Both minimize the deviation. The first is the earliest minimizer by absolute discriminant. There is no zero on this negative inert range. The reference comparison keeps only strict improvements, hence reports just the earlier minimizer. Its first-coordinate equality filter is safe for detecting zeros, but on its own cannot certify a global nearest deviation. Both issues are avoided here.

## Pillar 4. Compact CFI, parity and pinning

### Corrected false-twin theorem

Take a finite simple undirected base graph $G$. The fiber $F_u$ consists of all even subsets $s$ of $N(u)$, written as bit strings. A pair over $uw$ is adjacent exactly when $s_w\oplus t_u$ equals the twist bit on $uw$. The superscripts 0 and 1 mean no twists and a single twisted edge, respectively. The suite twists the lexicographically first edge. Flipping two coordinates at a vertex preserves even parity and moves a twist between those edges, so the choice within a connected component is immaterial. No base or fiber colors are supplied. Distinct vertices are false twins when their open neighborhoods coincide.

**On bases of minimum degree at least two the stated criterion holds.** In the untwisted graph each neighbor fiber projects onto both bits on the given edge, so the base support of a lifted neighborhood is exactly $N(u)$. Different masks within a fiber give different rows. Equality across two fibers therefore requires nonadjacent base twins $u,v$. At a common neighbor $w$ the two slices of $F_w$ are given by $r_u=s_w$ and $r_v=t_w$. If $d(w)\ge3$ then these two bits vary independently, since a third bit can absorb the parity. The slices cannot agree. At degree two the bits coincide, so equality holds exactly when $s_w=t_w$. Thus all common neighbors must have degree two, and this suffices by taking the all-zero masks. For each such base pair of degree $m>0$ there are $2^{m-1}$ matching lifted pairs.

**The unrestricted statement fails even for a connected base.** On the path $0,1,2,3,4$ all five base neighborhoods differ. Upstairs the all-ones masks over 1 and 3 both see just the all-ones mask over 2. Their leaf bits have no matching partners. The exact arbitrary-base correction for distinct nonadjacent $u,v$ uses $L_u$, the leaf neighbors of $u$, and $C_u=N(u)\setminus L_u$. Require $C_u=C_v=C$, every member of $C$ to have degree two, all leaf bits of both masks to be 1, and the masks on $C$ to agree. Indeed a leaf has only its zero bit, so it must be hidden, while every nonleaf neighbor appears. The slice argument then applies. Same-fiber masks remain distinguishable even at a leaf, by presence versus absence. Adjacent bases cannot work, since at least one endpoint sees the other's fiber, also when both are leaves. Even masks satisfying these conditions exist iff the two leaf counts have the same parity when $C\ne\varnothing$, or both are even when $C=\varnothing$. This includes isolated vertices. The verifier compares the corrected relation pair by pair on all 1,099 labeled graphs of orders 1 through 5 and the full boundary suite.

### Why parity affects the bare algebra

Use Boolean union and complement, equivalently NOR, and existential composition $\circ$. Write $A$ for adjacency, $J$ for the universal relation, and $I$ for equality when supplied. Separation means that some term is empty on exactly one graph. The two hubs of $K_{2,m}$ give one side $X$ of an incidence graph, the other side $Y$ being the $2m$ labels $(i,b)$ of degree-two fibers. A word $x$ sees exactly the labels $(i,x_i)$. Without a twist, $X$ consists of two copies of the even words. A single twist flips one coordinate on one hub, giving one copy of every word. This analysis concerns the specified family. It gives no global characterization of blindness by twin counts. Duplicate words occur for either parity of $m$.

For $m\ge3$, $A^3$ is all cross pairs, since assignments at two distinct coordinates always extend to an even word. On each side $A^2$ relates exactly the non-opposite pairs. Opposites are complementary words, or labels at the same coordinate with opposite bits. Consequently $P=J\setminus(A^2\cup A^3)$ is opposition. For odd $m$ no untwisted word has its complement in $X$, whereas every twisted word does. Thus $J\setminus(P\circ J)$ separates. For $m=2$, the two graphs are two disjoint squares and an eight-cycle. Only the latter has $A^4\setminus A^2$ nonempty.

For even $m\ge4$, $\bar s$ has even parity for every even $s$. Collapse duplicate words temporarily. A bare term is constant on every pair of duplicate classes, since adjacency has that property and the quotient map is onto, so composition also pulls back. On both quotients let $D$ denote equality, $H$ the remaining same-side pairs after removing $D,P$, and $B$ cross nonedges. These five nonempty relations $D,P,H,A,B$ have the same Boolean products in the two quotients. With $S=D\cup P\cup H$ and $T=A\cup B$ the entire symmetric product table is determined by
$$
 D\circ R=R,\quad P^2=D,\quad P\circ H=H,\quad
 P\circ A=B,\quad P\circ B=A,\quad H^2=S,
$$
$$
 H\circ A=H\circ B=T,\qquad
 A^2=B^2=D\cup H,\qquad A\circ B=P\cup H .
$$
Indeed each side has at least three opposite pairs, giving $H^2=S$. To realize $H\circ A$ from a word, prescribe the target coordinate and avoid the original word and its opposite. There are at least four choices before avoidance. From a label one uses a different coordinate. Opposition exchanges incidence and nonincidence, giving the other identities. The five classes are definable, since $P$ and $A^3$ are available, $D=P^2$, $H=A^2\setminus D$ and $B=A^3\setminus A$. Thus there are exactly five common bare atoms, proving blindness for all even $m\ge4$. In the original graphs $D$ pulls back to equal-neighborhood pairs. With equality, $D\setminus I$ separates. A single diagonal pin $\Delta$ at an untwisted word also separates in bare language, by $(D\circ\Delta\circ D)\setminus\Delta$. The exceptional $C_4$ and the edge perturbation $K_{2,4}+01$ therefore need separate checks. The latter has zero twin pairs and separates with five versus four bare atoms at the first unequal support.

### Exhaustive pin and width certificates

Here $k^*$ is the least number of ordered singleton diagonal pins chosen on either structure for which **every** reply on the other structure separates. Repeated pins are redundant and mismatched coincidences are visible by intersection. Test bare and equality-enriched signatures separately, using that a bare win survives adding equality and a tie with equality survives forgetting it.

Start with the common Boolean atoms of the generators on the two pair spaces. At each refinement give every composable ordered atom pair one bit, using a shared dictionary. For each $(x,y)$ OR those bits over middle vertices in its own graph, then refine by the old atom and this bit mask. Each new atom is a Boolean combination of products and old atoms. Conversely, at stability each product is a union of atoms, hence so is every term by distributivity. Refinement is monotone on a finite set, so a stable common support proves a tie without a round cutoff. Unequal supports prove separation even if their cardinalities agree. In particular Triforce separates with 19 against 19 and Dumbbell with 22 against 22 at first divergence.

To cover replies, the verifier constructs simultaneous bit flips on triangles and four-cycles and certain base transpositions. It verifies every resulting permutation against the entire adjacency matrix before using it, and traverses the orbits of **all** ordered injective tuples. Missing automorphisms would only increase the work. No degree filter is used. A mismatch of pinned adjacency is witnessed by $\Delta_1\circ A\circ\Delta_2$. For both cases with $k^*=2$, every singleton orbit in each direction has an equality-enriched matching response. Bare upper bounds use one explicit winning tuple and all reply orbits. A zero mask over the indicated base vertex is understood below, on side 0 unless specified.

For each induced base subgraph the verifier minimizes over elimination orders, filling the remaining neighbors of each deleted vertex into a clique and charging its remaining degree. The minimum maximum charge equals treewidth. An order gives bags consisting of the vertex and its later neighbors, attached at the first later neighbor. Conversely, pruning contained leaf bags of a decomposition leaves an exclusive leaf vertex whose neighbors fit in that bag, so filling and deleting it preserves the width bound. Filled adjacency depends only on which vertices were eliminated, by paths with eliminated internal vertices. This justifies memoization within each induced subgraph. Minimizing deletions to widths two and one gives the modulator and FVS numbers, since width at most one is equivalent to being a forest. Connectivity after each single deletion tests 2-connectivity.

| Base | Untwisted twin pairs | tw | mod to tw ≤ 2 | FVS | $k^*_{\rm bare}$ | $k^*_I$ | Winning bare pins |
|---|---:|---:|---:|---:|---:|---:|---|
| $C_4$ | 4 | 2 | 0 | 1 | 0 | 0 | none |
| $K_{2,3}$ | 4 | 2 | 0 | 1 | 0 | 0 | none |
| $K_{2,4}$ | 8 | 2 | 0 | 1 | 1 | 0 | 0 |
| $K_{2,4}+01$ | 0 | 2 | 0 | 1 | 0 | 0 | none |
| $K_{2,5}$ | 16 | 2 | 0 | 1 | 0 | 0 | none |
| $K_{2,6}$ | 32 | 2 | 0 | 1 | 1 | 0 | 0 |
| Triangular prism | 0 | 3 | 1 | 2 | 1 | 1 | 0 |
| $K_{3,4}$ | 0 | 3 | 1 | 2 | 1 | 1 | 0 |
| Two $K_4$ sharing vertex 0 | 0 | 3 | 1 | 3 | 1 | 1 | 0 |
| Two $K_4$ with bridge 04 | 0 | 3 | 2 | 4 | 2 | 2 | 0, 4 |
| Octahedron | 0 | 4 | 2 | 3 | 2 | 2 | 0, 1 |
| Disjoint $K_4+K_4$ | 0 | 3 | 2 | 4 | 1 | 1 | 0 on twisted side |
| Triforce | 0 | 2 | 0 | 2 | 0 | 0 | none |
| Dumbbell | 0 | 2 | 0 | 2 | 0 | 0 | none |
| Dumbbell with second link | 0 | 2 | 0 | 2 | 0 | 0 | none |

In $K_{3,4}$ a pin at 0 wins although deleting 0 leaves $K_{2,4}$. A pin at 3 admits a match. In the wedge a noncut pin at 1 admits a match over 4. In the octahedron the missing pairs sum to 5 and the twisted edge is 01. The untwisted antipodal pins $(0,\varnothing),(5,\varnothing)$ match $(0,\varnothing),(0,\{1,2\})$ on the twisted side with identical stable supports of **209 atoms in both signatures**. No false twins occur. Adjacent pins win, with 16 reply orbits requiring refinement after the adjacency test. The bridge needs 20 such orbits. In the disconnected case unpinned support has four common atoms in both signatures. Pinning in the twisted component beats all 32 responses. This refutes an unrestricted modulator equality. The finite suite alone proves no universal connected-case equality.

A single hub deletion makes $K_{2,3}$ a tree, and a square forces at least one deletion. Triforce is a triangle with one extra vertex attached to both ends of each edge. It is 2-connected, and no vertex meets all three outer triangles. Two central deletions suffice. **Dumbbell as specified is not 2-connected.** Its two disjoint triangles are joined by one bridge, so either endpoint is a cut vertex. Its FVS, treewidth and pin claims hold. Adding the second link 14 to bridge 03 yields a tested 2-connected replacement, still of width two and FVS two with zero pins. Triforce already refutes $k^*=\mathrm{fvs}-1$ on 2-connected bases.

## Replay and integrity record

The [standalone verifier](verify_o13_3_120_b101_s7_redei_irreducible_cfi_twins_certified.py) requires no arguments or project modules. The inputs describing the target findings are the two discovery maps for the certified instances, held outside this repository. The calculation needs neither map at runtime.

Run from the project root.

```sh
v=research/certified_eichler_120_heptic_s7_redei_cfi/verify_o13_3_120_b101_s7_redei_irreducible_cfi_twins_certified.py
python3 -I -B "$v"
python3 -I -O -B "$v"
python3 -I -B -W error "$v"
```

Measured sequentially on the staged copy of this repository. Timings are excluded from verifier output. All three stdout streams were compared directly byte for byte and are identical.

| Mode | Exit | stderr bytes | stdout bytes | stdout SHA-256 |
|---|---:|---:|---:|---|
| `python3 -I -B` | 0 | 0 | 21,651 | `6876d23e3654d34d8e58c807f458da81e4ed3081cec162d414090580f0430c96` |
| `python3 -I -O -B` | 0 | 0 | 21,651 | `6876d23e3654d34d8e58c807f458da81e4ed3081cec162d414090580f0430c96` |
| `python3 -I -B -W error` | 0 | 0 | 21,651 | `6876d23e3654d34d8e58c807f458da81e4ed3081cec162d414090580f0430c96` |

The staged verifier source is 67,063 bytes with SHA-256 `ab42d547818d2f44b39e6d29a842e259e9287b820a99f6542754d085082154a1`; it differs from the audited original only in two public-hygiene scrubs of a docstring codename and a final print banner, with every mathematical calculation and check intact. Static inspection found zero `Assert` nodes, zero true-division operators including augmented division, zero floating or complex literals or constructors, and 174 explicit `check` call sites. Exponents are nonnegative by the displayed loop bounds, including the Hasse exponents $a,b$ and modular inversions by Fermat. Rational arithmetic uses `Fraction`. A failed check raises an exception even with optimization enabled. The verifier reads no files, uses no random choices and imports only the Python standard library. The recorded runtime is specific to this machine and run.
