# Exact PDE Enclosures and Quantum Many-Body Bounds

**16 PDE equilibria, two dissipative systems, 34 energy certificates and 11 gap or obstruction files.** All 63 JSON files replay with integer and rational arithmetic. The 214 reported quantities are in [results/summary.csv](results/summary.csv). The strongest comparisons are the two enclosure refinements below.

| Verdict | Scope |
|---|---|
| **N1** | At $\nu=3/4$ the KS error about the same three-mode center falls from $0.084$ to at most $41/12500$ in the reference normalization. At the printed Day–Lessard–Mischaikow SH parameters the new ball fits strictly within $1/5500$ of every reference half-width. These are strict improvements over the specified published enclosures. |
| **N0** | Other Fourier solutions, Lyapunov identities, energy and gap bounds are self-contained exact benchmark verifications or examples. Historical priority for exact arithmetic and global records are unestablished. |
| **OBSTRUCTION** | Finite Fourier support fails for nonconstant KS and SH. Specific two-edge and star gap tests fail on the patches identified below. Each obstruction is local to the method and size tested. |

## Reproduction and trust

From this directory, run

~~~sh
export CUDA_VISIBLE_DEVICES=""
python3 -I -B run_r4.py --check
sha256sum -c SHA256SUMS
~~~

Omit `--check` to regenerate [R4.txt](R4.txt) and the CSV. The two entry points are `verify_cap_pde_exact.py` and `verify_quantum_bounds_exact.py`. Add `--mutations` to either. The offline standard-library replay checks exact inequalities independently of search. The saved R4 run used Python 3.14.8 and found identical output and diagnostics under `-I -B`, `-I -O -B` and `-I -B -W error`. Each profile rejected **42,062** mutations (2,606 KS/SH/Lorenz, 99 matched SH, 8,049 NS, 29,066 energy and 2,242 gap). The AST audit found no bare assertions or floating-point literals in the 12 Python files (`run_r4.py:16`).

The tests mutate every stored scalar individually, including rational radii and pivot data. Exact replay, canonical comparisons and fixed witness digests also reject changes that would give another valid bound. Separate arithmetic tests bypass identity checks to exercise false inequalities, nonpositive pivots, nonzero columns under zero pivots, false transfers and bad window weights. These counts describe executed tests. Rejection of arbitrary altered entries follows from comparison against the recomputed or pinned values. The proofs below supply the analytic and representation-theoretic steps external to the finite arithmetic. CPU numerical search proposed quantum candidates. Its approximate eigenvalues play no role in verification.

## Fourier equilibria

For a fixed-point map $\mathcal T$ centered at $\bar a$, bound the displacement by $Y_0$, the derivative there by $Z_0+Z_1$ and its variation at distance $s\le r$ by $2Z_2s$. The closed symmetry subspaces below are complete. The weight satisfies $\rho^{|p+q|_1}\le\rho^{|p|_1}\rho^{|q|_1}$, giving the convolution estimate by absolute summation. Positive exponential weight gives classical solutions by termwise differentiation with a smaller weight.

Every row satisfies both
$$p(r)=Y_0+(Z_0+Z_1-1)r+Z_2r^2<0,\qquad \kappa=Z_0+Z_1+2Z_2r<1.$$
The integrated derivative estimate gives displacement from the center at most $p(r)+r<r$. Thus Banach's theorem applies. **The second test matters.** With $Y_0=Z_0=Z_1=0$, $Z_2=3/4$, $r=1$, one gets $p=-1/4$ and $\kappa=3/2$. All 16 primary radii additionally pass $Z_2r^2\le Y_0$ (`verify_cap_pde_exact.py:18`). Uniqueness is local in the stated spaces. Continuous spatial translations can prevent it in a larger space.

### Odd Kuramoto–Sivashinsky and even Swift–Hohenberg

Each row is a real, nonconstant analytic equilibrium, unique in its **symmetry-restricted** closed ball. No stability or dynamical chaos is inferred. KS suffixes give viscosity denominators, except `ks_3of4` at $\nu=3/4$. The suffixes a and b distinguish balls separated even up to translation by a harmonic magnitude (`pde_1d.py:375`). The first two SH rows take $\mu=1/4$, with $\nu_2=0,1/2$ respectively. All three are periodic patterns. In the table `ae-j` means exactly $a/10^j$. The final column bounds the inverse diagonal on the entire omitted tail.

| Certificate | $N$ | $Y_0$ | $Z_0$ | $Z_1$ | $Z_2$ | $r$ | $t$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| ks_3of4 | 30 | 963e-42 | 307e-53 | 24e-5 | 142e-2 | 965e-42 | 2/89249 |
| ks_04 | 40 | 122e-41 | 362e-53 | 163e-6 | 482e-2 | 123e-41 | 2/68757 |
| ks_08a | 48 | 25e-30 | 371e-53 | 643e-6 | 139e-2 | 251e-31 | 4/117257 |
| ks_08b | 48 | 354e-27 | 141e-53 | 892e-6 | 939e-3 | 355e-27 | 4/117257 |
| ks_16a | 60 | 342e-32 | 48e-52 | 317e-6 | 868e-2 | 343e-32 | 8/226005 |
| ks_16b | 60 | 352e-23 | 241e-53 | 141e-5 | 102e-2 | 353e-23 | 8/226005 |
| ks_32a | 80 | 683e-26 | 734e-53 | 118e-5 | 162e-2 | 685e-26 | 16/528849 |
| ks_32b | 80 | 131e-26 | 735e-53 | 882e-6 | 2 | 132e-26 | 16/528849 |
| ks_64a | 104 | 555e-30 | 117e-52 | 286e-6 | 126e-1 | 556e-30 | 32/1150905 |
| ks_64b | 104 | 144e-23 | 106e-52 | 16e-4 | 232e-2 | 145e-23 | 32/1150905 |
| ks_80 | 120 | 702e-25 | 161e-52 | 105e-5 | 458e-2 | 704e-25 | 40/1761881 |
| ks_100 | 120 | 473e-20 | 132e-52 | 273e-5 | 847e-3 | 475e-20 | 50/1759461 |
| sh_cubic | 32 | 42e-56 | 315e-52 | 113e-8 | 36e-1 | 421e-57 | 4/4734975 |
| sh_mixed | 32 | 127e-55 | 782e-52 | 182e-8 | 543e-2 | 128e-55 | 4/4734975 |
| dlm | 50 | 278e-57 | 461e-52 | 148e-8 | 108e-1 | 279e-57 | 1250000000000000/1506791435670107317211 |

Use complex Fourier coefficients with weight $\rho^{|k|}$, $\rho=33/32$. The independent-coordinate weights are $w_0=1$ and $w_k=2\rho^k$ for $k>0$. The triangle inequality makes convolution submultiplicative. For KS put $u_k=-i a_k$, $a_{-k}=-a_k$, $a_0=0$. For SH put $u_k=a_{-k}=a_k$, with frequency $qk$ ($q=1$ except in `dlm`). The equations for nonnegative independent indices are $Da+P(a)=0$ with convolution powers (`pde_1d.py:50`).

* KS, $k>0$ after dividing by $-ik/2$, has $D_k=2(\nu k^3-k)$ and $P=a*a$.
* SH, $k\ge0$, has $D_k=\mu-(1-q^2 k^2)^2$ and $P=\nu_2a*a-a*a*a$.

Write $F$ for projection through $N$, $T=I-F$, and $K=P'(\bar a)$ for convolution by $h$. The preconditioner $A$ is the direct sum of a rational approximate inverse $B$ on $F$ and $D^{-1}$ on $T$. Define the map $a\mapsto (I-AD)a-AP(a)$, extending the linear term by zero on $T$. This avoids applying an unbounded diagonal to general inputs. With $t=1/|D_{N+1}|$ (monotone tail), the code rounds the following upper bounds outward (`pde_1d.py:103–169`).

$$
\begin{aligned}
Y_0&\ge\|BF(D\bar a+P(\bar a))\|+t\|TP(\bar a)\|,\\
Z_0&\ge\|I_F-BF(D+K)F\|,\\
Z_1&\ge\|BFKT\|+t\|h\|,\\
Z_2&\ge\max(\|B\|,t)\times
\begin{cases}1&\mathrm{KS},\\|\nu_2|+3\|\bar a\|+3r&\mathrm{SH}.\end{cases}
\end{aligned}
$$

All finite operator norms use weighted absolute column sums. Both the residual and the input columns of $BFKT$ vanish past $2N$ (KS) or $3N$ (SH). Submultiplicativity gives the derivative variation $\le 2 Z_2\|a-\bar a\|$ throughout the ball. Integrating along a radius gives the self-map bound, and the independent contraction check supplies a unique fixed point. Since $Z_0<1$, the square finite block $B$ is invertible. The tail equation then gives $Da=-P(a)$ there, so this fixed point solves the original equations. At least two positive harmonics are separated from zero in each ball. The seed and fixed-point arithmetic in `gen_1d.py` and `pde_1d.py:193` only propose centers. Verification checks pinned coefficients and recomputes the full inequalities.

**N1 against a matched enclosure, at one viscosity.** [Zgliczyński, 2002, Theorem 4.1](https://ww2.ii.uj.edu.pl/~zgliczyn/papers/ks/ksstable.pdf#page=7) uses $v=-u/2$ and $v_0=-2(0.711691\sin x-0.123059\sin 2x+0.01011\sin 3x)$. At $\nu=3/4$ the entire certified ball obeys the following bounds in that normalization (`pde_1d.py:474`). The paper additionally proves attraction and covers a viscosity interval. We compare only the enclosure at its midpoint.

| Error about the same $v_0$ | Published | Here |
|---|---:|---:|
| $C^0$ | $0.084$ | $41/12500$ |
| $L^2$ | $0.104$ | $123/12500$ |
| $L^2$ of derivative | $0.132$ | $1209/50000$ |

These follow by absolute sums of the sine coefficient differences, $k\le32\rho^k$ and $\sqrt{2\pi}<3$. Around our own 30-term center, $\|v-\bar v\|_\infty\le r/2=4.825\times10^{-40}$, compared with the published 30-term existence guarantee of $9.57396\times10^{-16}$ [Zgliczyński–Mischaikow, Theorem 1.2](https://arxiv.org/pdf/math/0005247#page=4).

For identification, the full published $C^0$ ball contains only one odd equilibrium. Indeed, in unweighted $\ell^2$ the finite-output defect has at most 60 columns, each of norm $\le\rho^{60}(Z_0+Z_1)$ by the weighted column estimates. The tail-output norm is $\le Z_1$ and $\|A\|_2<2$ by the finite Frobenius and tail bounds. For two putative roots $a,b$ there, subtract their fixed-point equations. By Parseval, convolution of $a-b$ with $a+b-2\bar a$ has operator factor bounded by $4(0.084+41/12500)$, since $u=-2v$. The resulting factor on $\|a-b\|_2$ is at most $8\rho^{60}(Z_0+Z_1)+Z_1+8(0.084+41/12500)\le711/1000<1$. This proves equality.

**OBSTRUCTION** for finite Fourier support. A nonconstant real Fourier polynomial with largest positive frequency index $m$ has uncancellable residual $im u_m^2$ at $2m$ in KS or $-u_m^3$ at $3m$ in SH. Thus none of these solutions has finite support.

### Matched Swift–Hohenberg refinement

**N1 against the printed product box.** Use $\mu=0.6674701641462312$ exactly, $\nu_2=0$, $q=13/20$ and period $2\pi/q$. [Day, Lessard and Mischaikow, Fig. 5.4 and the interval calculation following Theorem 5.3](https://chomp.rutgers.edu/Projects/Rigorous_Computational_Dynamics/Validation_Continuation_of_Equilibria_of_PDEs/papers/continuation.pdf#page=18) give the odd-index coefficients $b_k$ (others zero) and interval half-widths $d_k=3.373873850437415\times10^{-9}$ through $k=26$, then $1/(500k^4)$. The comparison uses the interval result on page 19, with the published decimal parameters and center treated as rationals. It needs no assumption about unprinted digits.

The `dlm` row uses the preceding verifier. From a single cosine, `sh_matched.py:23–42` obtains a 50-mode cutoff and checks
$$|\bar a_k-b_k|+r/w_k < d_k/5500\qquad (k\ge0).$$
The finite check ends at 200, after which both centers vanish and $(201/200)^4<33/32$ controls every successive tail ratio. To identify the solution independently, the old box has unweighted $\ell^1$ diameter at most $2(53d_0+2/(1500\cdot26^3))<10^{-5}$. It contains the new center. In the unweighted ball of radius $10^{-5}$, `sh_matched.py:44–55` reruns the contraction inequalities. For finite-output columns, removing the input weight costs at most $\rho^N$ on the finite block and $\rho^{3N}$ on the spill. The weighted tail convolution estimate still bounds the unweighted one. This proves uniqueness throughout the printed box in the even space.

### Kolmogorov flow on the square torus

**N0.** Take period $2\pi$ in both directions, viscosity one, $-\Delta\psi=\omega$, $J=\psi_x\omega_y-\psi_y\omega_x$ and $f=-34\cos(2y)$ in $\Delta\omega-J=f$. This is a periodic non-shear equilibrium at a linearly unstable laminar forcing. [Prior Kolmogorov existence verifications](https://www.sciencedirect.com/science/article/pii/S0377042716300358) also address nontrivial steady flows. No matched accuracy claim is made here.

| Center box | Inverse box | $Y_0$ | $Z_0$ | $Z_1$ | $Z_2$ | $r$ |
|---|---|---:|---:|---:|---:|---:|
| $(26,16)$ | $(11,7)$ | 7559002e-34 | 712679e-34 | 550569089675668106e-18 | 3177933e-5 | 17e-28 |

Indices $(a,b)$ denote physical wave vectors $k=(a,2b)$. A box bounds $|a|,|b|$ separately. Use zero mean, real coefficients, inversion symmetry and $\omega_{a,-b}=(-1)^{a+b+1}\omega_{a,b}$. The latter implements $\omega(x,y)=-\omega(x+\pi,-y+\pi/2)$. Reflection reverses the Jacobian, so this subspace is preserved, including the forced mode. Axial indices of even parity vanish. Sum over nonnegative representatives with orbit multiplicity and weight $(101/100)^{|a|+2|b|}$ (`kolmogorov.py:14–36`). Each of $(1,0),(0,1),(1,1)$ has coefficient $>2/5$ throughout the ball.

Write $t=17/4$ and $e$ for unit coefficients at $(0,\pm2)$ in **physical** coordinates. Invert the negative Laplacian to obtain
$$F(\omega)=\omega-te+B(\omega,\omega),\quad
B(u,v)_k=\sum_{p+q=k}\frac{-p\times q}{|p|^2 |k|^2}u_pv_q,\quad k\ne0.$$
The zero mode of the Jacobian vanishes. The velocity $(-\psi_y,\psi_x)$ is divergence-free and advects vorticity by $J$ (vorticity convention $\partial_y u_x-\partial_x u_y$). Since $|p\times q|=|p\times k|\le |p||k|$ with Euclidean lengths, the bilinear norm is at most one. The map is $I-AF$, with rational matrix $A$ on the inverse box and identity elsewhere. `certificates/pde/ns.json` stores center and matrix in the order of `modes`, both scaled by $10^{32}$. The residual includes every output through twice the center box (`kolmogorov.py:65–85`). Thus $Y_0$ bounds $\|AF(\bar\omega)\|$, and $Z_2$ bounds $\|A\|$.

For the derivative first retain just the inverse-box portion $c$ of the center. The discarded portion costs $2\|A\|\|\bar\omega-c\|\le2632386106\times10^{-18}$. The two quadratic derivative terms combine to multiplier $-(p\times q)(|p|^{-2}-|q|^{-2})/|k|^2$ with input $q$. `kolmogorov.py:38–63,90–129` computes weighted column sums of $I-AF'(c)$ through twice the inverse box. The finite-to-finite part is bounded by $Z_0<1$, proving invertibility of the square matrix. The remaining part of these columns is bounded by $377910837394903\times10^{-15}$. Farther inputs satisfy $|q|\ge23$, $|p+q|\ge12$ and cannot reach the inverse box. Their column bound is
$$\sum_p |c_p|\rho^{|p|_1}\frac{1/\lfloor|p|\rfloor+1/23}{12}
\le550569087043282\times10^{-15}.$$
$Z_1$ is the larger column bound plus the discarded-center cost. This covers the entire infinite derivative.

**Instability at the same forcing.** Consider $\partial_\tau\omega=\Delta\omega-J-f$. The laminar solution is $2t\cos(2y)$. On waves $(1,2j)$ set $W_j=1+4j^2$, $c_j=2t(1/4-1/W_j)$ and impose $v_{-j}=(-1)^jv_j$. The linearized eigenproblem is
$$(W_j+\lambda)v_j+c_{j-1}v_{j-1}-c_{j+1}v_{j+1}=0.$$
For $j\ge1$ set $d_j=W_j+\lambda+c_jc_{j+1}/d_{j+1}$. On $0\le\lambda\le1$ this is a contraction on bounded nonnegative offsets $d_j-W_j-\lambda$, with Lipschitz constant $(t/2)^2/17^2=1/64$. Its fixed point is continuous in $\lambda$ by uniform convergence. With $v_0=1$, set $v_j=-c_{j-1}v_{j-1}/d_j$. Since $|c_j|\le t/2$ for $j\ge1$ and $d_j\ge W_j$, the coefficients decay faster than exponentially and reflection gives the negative indices. The remaining equation is $S(\lambda)=1+\lambda+2c_0c_1/d_1=0$. Using $5+\lambda\le d_1\le5+\lambda+c_1c_2/17$ gives $S(0)\le-121/1613$ and $S(1)\ge351/320$ (`kolmogorov.py:135–142`). A positive eigenvalue follows. Adding conjugate modes gives a real perturbation. This test concerns the shear, leaving the new equilibrium's stability undetermined.

## Lorenz absorbing sets and long-time averages

Write $E=\|x\|_2^2$ and use upper Cesàro limits. The code differentiates sparse rational polynomials along the actual vector fields, matches every coefficient against $v^TQv$, computes strictly positive pivots and reconstructs $Q=LDL^T$ (`pde_1d.py:214–340`). The sharp identities use shifted linear forms as basis, so the corresponding Gram matrices are strictly positive on that basis.

| System | Eventual $E\le R^2$ | $\overline E$ upper | Dissipation $D$ | $\overline D$ upper |
|---|---:|---:|---|---:|
| Lorenz-63, $(10,28,8/3)$ | 4193 | 13456/15 | $10x^2+y^2+(8/3)z^2$ | 2736 |
| Lorenz-96, eight sites, $F=8$ | $512+10^{-12}$ | 512 | $E$ | 512 |

For Lorenz-63 let $H(a,c)=a x^2+y^2+(z-c)^2$, $V=H(9/20,3093/100)$. Strict SOS gives $-\dot V>E-4193$, $-\dot V>(17/10)(V-1102)$ and $E<4193+(223/100)(V-1102)$. A strictly positive constant remainder in the decay inequality forces finite entry into $V\le1102$. The containment inequality then yields the stated ball. With $U=H(1/10,29)$, $-\dot U/2-E+13456/15=(5/3)(z-116/5)^2$. With $b=65/54$, $W=bH(77/(135b),38/b)$ the exact identity is
$$
-\dot W-D+2736=\tfrac{38}{27}(x-y)^2+\tfrac{304}{81}(z-27)^2.
$$
Integration supplies the two average bounds. The equilibria $(\pm6\sqrt2,\pm6\sqrt2,27)$ with equal signs attain the dissipation bound.

For Lorenz-96, $\dot x_i=(x_{i+1}-x_{i-2})x_{i-1}-x_i+8$ with cyclic indices gives $-\dot E-E+512=\sum_i(x_i-8)^2$. Thus $E(t)\le512+(E(0)-512)e^{-t}$, giving the eventual bound and $E\le512$ on the attractor. The constant equilibrium attains both average bounds.

## Spin-½ Anderson certificates

**N0.** The normalization is one copy of $S_i\cdot S_j$ per undirected nearest bond and $J_2 S_i\cdot S_j$ per second bond where specified. Square second bonds include both diagonals. The entries are exact lower bounds on energy **per site**. The 34 files in `certificates/quantum/energy_*.json` contain 383 blocks and 10,620 strictly positive rational pivots. The search used untrusted CPU sparse eigenvalue estimates and quasi-Newton optimization, then rounded weights while repairing orbit sums. The verifier requires only Python integers and fractions. No optimality of the transfers is claimed.

| Sites | Chain | Square | Square $J_2=1/2$ |
|---:|---:|---:|---:|
| 4 | −500001/1000000 | −1000001/1000000 | −750001/1000000 |
| 6 | −46713/100000 | −416667/500000 | −629731/1000000 |
| 8 | −456387/1000000 | −803349/1000000 | −629657/1000000 |
| 10 | −90309/200000 | −784673/1000000 | −152217/250000 |
| 12 | −449/1000 | −1327/1875 | −1997/3750 |

| Further 12-site clusters | Bound | Nonzero four-spin terms |
|---|---:|---:|
| Triangular | −17971/30000 | 165 |
| Honeycomb | −5787/10000 | 0 |
| Kagome | −27887/60000 | 72 |

| Chain $J_2$ | 10-site bound | Chain $J_2$ | 10-site bound |
|---:|---:|---:|---:|
| 0 | −90309/200000 | 3/5 | −191403/500000 |
| 1/10 | −432867/1000000 | 5/8 | −193067/500000 |
| 1/8 | −428329/1000000 | 7/10 | −403289/1000000 |
| 1/5 | −415097/1000000 | 3/4 | −41809/100000 |
| 1/4 | −203329/500000 | 4/5 | −216953/500000 |
| 3/10 | −99717/250000 | 7/8 | −18349/40000 |
| 3/8 | −193789/500000 | 9/10 | −23361/50000 |
| 2/5 | −76859/200000 | 1 | −31501/62500 |
| 1/2 | −375001/1000000 | | |

Between successive couplings $a,b$, the chord $((b-J) L_a + (J-a)L_b)/(b-a)$ remains a lower bound because the Hamiltonian is affine in $J$ and ground energy is concave. At 0 use the stronger 12-site bound. This gives the full interval $[0,1]$.

### Why the local inequalities imply thermodynamic bounds

For common denominator $D$ and integer numerator $E$, the tested matrix in the product basis before symmetry reduction is
$$4D(h-EI/D) = \sum_{ij} w_{ij}(2P_{ij}-I) + \sum_{ij,kl} c_{ij,kl} P_{ij}P_{kl} -4EI.$$
Here $P$ is SWAP and $2P-I=4 S_i\cdot S_j$. Weights use lexicographically ordered pairs of zero-based indices. Each four-spin term acts on distinct sites. Every sum of $w/D$ over equivalent pairs equals the target bond count per site times the coupling. All extra pair classes and all double-SWAP classes sum to zero. Averaging $h$ over lattice translations and point symmetries of a sufficiently large compatible torus therefore gives $H/N$, since each orbit average is uniform. Splitting an orbit into smaller zero-sum classes is harmless. The local inequality is preserved by averaging, with no assumption on the ground state's symmetry. Boundary corrections for open boxes vanish per site by finite range and bounded local norm. See `energy.py:75`, `energy.py:99`, `energy.py:129`, `energy.py:151`, `energy.py:172`, `energy.py:260`.

Square clusters are row-major rectangles of widths 2,3,4,5 at 4,6,8,10 sites. At 12 sites the unfrustrated square uses a 4×4 array without its four corners (`cross`, 58 double swaps), and the frustrated square uses 4×3 (232 double swaps). The triangular patch is 4×3 in a 60-degree primitive basis. Kagome omits the even-even sublattice of the triangular grid and uses a central hexagon with its six outer triangle tips. Triangular and kagome isometries are generated by $(x,y)\mapsto(-y,x+y)$, exchange of coordinates, and translations, restricted to even translations for kagome. The 4×3 honeycomb brick wall has horizontal edges and vertical edges upward from even $x+y$. Its nearest bonds are equivalent under honeycomb symmetries. For other bonds the test uses only parity-preserving translations and central inversion about a center whose doubled coordinates sum to an odd integer.

### Exact sector coverage

The pair singlets and remaining up spins at `energy.py:16–68` lie in the kernel of the collective raising operator $S^+$ at $k$ down spins. For $k\le n/2$ the dimension of this kernel is $\binom nk-\binom n{k-1}$ since $[S^+,S^-]=n-2(k-1)>0$ on the target layer makes the raising map onto. Every term commutes with collective spin, so the highest-weight sectors see every eigenvalue. Indeed any eigenvector of fixed magnetization can be raised to its last nonzero descendant, with nonnegative magnetization by the same commutator. Inversion and optional commuting reflection split these spaces into orthogonal blocks. Selection modulo three only proposes columns. The exact dimensions and positive congruence blocks guarantee independence and completeness (`energy.py:281–353`).

For the column matrix $V$ of each block, `energy.py:192` forms the lower triangle of the congruence with $V$. Bareiss elimination (`energy.py:239`) checks every division remainder and every leading minor $d_j>0$. The recorded integers encode the rational LDL pivots $d_j/(4D d_{j-1})$ with $d_0=1$. The multiplier at stage $j$ is the current subdiagonal entry divided by $d_j$. Each recorded minor must equal its exact recomputation. The file roster and digest pins prevent a change to another mathematically valid candidate. The negative tests at `energy.py:407` exercise both artifact equality and independent arithmetic failure.

## Local projectors and uniform spectral gaps

**N0.** The finite-volume convention is a sum of unit-strength projectors, each orthogonal on its edge. A common null vector gives frustration freedom. Bounds hold for the first strictly positive eigenvalue on every sufficiently large periodic volume and therefore for its liminf. All displayed local gaps are lower bounds unless equality is stated.

### Exact local matrices

For AKLT with coordination $z$, realize spin $z/2$ on degree-$z$ binary forms. The monomial $x^{z-j}y^j$ is the symmetrized tensor with $j$ down spins, of squared norm $1/\binom{z}{j}$. Full symmetrization of two neighboring sites projects to their maximal total spin. On any input with m lowerings across the edge the output coefficient for (u,m−u) is

$$\binom zu\binom z{m-u}/\binom{2z}m.$$

Indeed the output is the uniformly symmetrized tensor on 2z spins. For z=2 this gives the integer action of 6H in `gap.py:84`. The product of brackets $[ij] = x_i y_j - y_i x_j$ over all edges is nonzero and lies in the common kernel, since fusing any pair of neighboring variable sets kills its bracket. Fill free half-edges with x for open boundaries.

The following argument justifies the symmetry reduction in `gap.py:45–115`.

1. With E = ∑ xᵢ∂/∂yᵢ and F its adjoint, [E,F] equals twice the magnetization. Edge symmetrization commutes with these operators and magnetization. A negative eigenspace of H²−γH would contain a nonzero vector of maximal magnetization s killed by E. Then 2s times its squared norm equals the squared norm of its F image, so s ≥ 0. On magnetization s+1 with s ≥ 0, EF = FE + 2(s+1)I is positive definite. Thus E maps the magnetization-s space onto the next space. The needed highest-weight dimension is the difference of successive coefficients of (t⁻¹+1+t)ⁿ, checked in `gap.py:137`.
2. Each generated diagram yields a product of brackets oriented left to right with 2s unpaired x factors. It has weight s and E kills it. Its leading monomial, with y exponents compared lexicographically from the rightmost site, places each y on the closing end of its bracket. These exponents recover the diagram uniquely by closing the most recently opened strands first and opening the remaining strands of each site. The vectors are independent, and the checked count proves completeness.
3. Reflection permutes diagrams with the common sign $(-1)^{n-s}$. Orbit sums and differences span the orthogonal reflection sectors. The code checks the sign of every basis vector. It computes both forms in these bases, including all off-diagonal entries within each sector. For γ=p/q the integer matrix before removal of its positive gcd is 2ⁿ·36q times the form of H²−γH. The largest block has dimension 148 at n=8.

In `gap.py:17` the fraction-free LDL algorithm starts with d=1. The active integer matrix is d times the Schur complement. With positive diagonal entry b the rational pivot is b/d and the unit-lower multiplier for row i is Aᵢₖ/b. Replacing Aᵢⱼ by (bAᵢⱼ−AᵢₖAⱼₖ)/d and d by b preserves the invariant. Every division is checked. A zero pivot requires a zero residual column, and leaves d unchanged. The JSON minors encode these b values with zeros for the skipped columns. Replaying elimination reconstructs the rational factors, including the nullspace. The gap tests require semidefiniteness, since zero modes are physical.

### Translated chain windows

Use [Gosset and Mozgunov's weighted windows](https://arxiv.org/abs/1512.00088) on a periodic chain of length M ≥ 2n. Put L=n−1 and Bᵢ = ∑ⱼ cⱼ Pᵢ₊ⱼ on L bonds. Write T = ∑cⱼ and Cₖ = ∑ⱼ cⱼcⱼ₊ₖ with zero extension. If Cₖ ≤ C₁ for k≥2, expansion and positivity of disjoint anticommutators give

$$\sum_i B_i^2\preceq C_1 H^2+(C_0-C_1)H.$$

Take a joint unit eigenvector of translation and H with energy λ>0. Every bond expectation equals λ/M. The support projector Π of an unweighted window U satisfies γΠ ≤ U by the local certificate. Since ΠB=B, Cauchy–Schwarz gives

$$\langle B^2\rangle\ge \langle B\rangle^2/\langle\Pi\rangle
\ge \gamma T^2\lambda/(LM).$$

Thus λ ≥ (γT²/L−C₀+C₁)/C₁. Uniform weights give the Knabe bound. For cⱼ=j(n−j), 1≤j≤L, the threshold is 6/[n(n+1)]. The tuned weights, including $(73,102,113,116,113,102,73)$ at eight sites, are additional integer choices checked by the same inequality, without an optimality claim. See `gap.py:118–158`.

| n | Open γ | Knabe | Parabolic | Tuned |
|---:|---:|---:|---:|---:|
|3|1/2|0|0|0|
|4|101/225|13/75|67/324|273217/1316250|
|5|50/121|79/363|215/847|104491/407407|
|6|51/128|127/512|1145/4096|1834771/6444800|
|7|46/119|157/595|133/459|205971/692461|
|8|11/29|8/29|103/348|997151/3256120|

### Square-lattice qubits and obstruction witnesses

Choose the symmetric edge projector with kernel spanned by |00⟩ and (|0⟩+b|1⟩)⊗². The all-zero state is a common zero. Edge idempotence and adjacent noncommutation are verified at `gap.py:165–181`. For degree z on simple periodic lattices, each edge meets D=2(z−1) others. The two-edge gap γ gives {P,Q} ≥ (γ−1)(P+Q). Summing over unordered incident pairs gives H² ≥ [1+D(γ−1)]H. The square threshold is 5/6.

A star Sᵥ is the sum of all edges incident at v. Each edge contributes twice to the linear sum and every adjacent pair occurs once in the square sum. Disjoint anticommutators are nonnegative. Consequently 2γH ≤ ∑ Sᵥ² ≤ H²+H if the star gap is at least γ. The star threshold is 1/2. See `gap.py:192–213`.

| b | Patch | Local γ | Uniform gap |
|---:|---|---:|---:|
|10|pair|9/10|2/5|
|2|star|619/1000|119/500|
|4|star|7/8|3/4|
|10|star|49/50|24/25|

**OBSTRUCTION** at the specified patch sizes, from `gap.py:216–259`. A negative value at threshold disproves crossing. It leaves the global spectral gap open unless another patch succeeds.

* For b=4 the three-site form at 5/6 has scaled value −312. The five-site star succeeds. For b=1 the star at 1/2 has scaled value −24. The integer scaling is q(b²+2)² at threshold p/q. Star amplitudes depend on the center bit and number of excited leaves.
* For AKLT on any of the three lattices the vector (1,−2,1) in the single-lowering three-site basis is an eigenvector at 1/2. This gives equality at the chain threshold and failure at the higher honeycomb and square pair thresholds.
* For the AKLT star put two lowerings on its z+1 sites. Set amplitude zero when a leaf has two. Otherwise index coefficients by the central lowering count 0,1,2. For spin 3/2 honeycomb the coefficients (−2,3,−3) give the unnormalized form of S²−S/2 equal to −1/6. For spin 2 square, (−2,5,−8) gives −27/196. These are explicit tests using the monomial norms above.

## Literature and normalization checks

The numbers from papers below are for comparison only. None is an input to a quantum inequality. The two matched PDE comparisons above use only printed rationals.

* **Anderson baselines.** Apply [Anderson's cluster method](https://doi.org/10.1103/PhysRev.83.1260) to a center with $z$ neighbors and weight each bond by $1/2$. Coupling the center spin to neighbor spin $j\le z/2$ gives minimum $-(z+2)/8$ for that weighted star. Hence the elementary chain, square and honeycomb bounds are $-1/2,-3/4,-5/8$. On triangular and kagome lattices each triangle has minimum $-3/4$, giving $-3/4$ and $-1/2$ per site after bond counting. On square $J_2=1/2$ take half the six-pair sum per plaquette, with minimum $-3/4$. All six 12-site bounds improve these elementary comparisons. At chain $J_2=1/2$ the three-site half-triangle gives $-3/8$, attained by dimers. The strictly positive 10-site certificate loses $1/10^6$ there.
* **Chain.** The [Bethe value](https://arxiv.org/pdf/cond-mat/9608114#page=8) exceeds $-449/1000$ by $699/1000-\ln 2$, about $0.005853$. [Kull, Schuch, Dive and Navascués, section V.E and Fig. 9](https://arxiv.org/pdf/2212.03014#page=25) report errors near $0.0003$ for their isotropic chain and $0.002$ for [Barthel and Hübener](https://arxiv.org/pdf/1106.4966#page=4). Both are tighter. They also distinguish the roughly $0.01$ deviation of [Baumgratz and Plenio](https://doi.org/10.1088/1367-2630/14/2/023027) for periodic chains up to 50 sites. The two infinite-lattice studies plot square-lattice comparisons. I did not infer exact rational values from graphs.
* **Finite tori.** At $L=10$ [Wang et al., Tables IX and XIII](https://wangjie212.github.io/jiewang/research/ManyBodySOS.pdf#page=20) report square bounds $-0.68003093$ and $-0.51462802$ at $J_2=0,1/2$. Their [later structured optimization, Tables 4, 10 and 12](https://arxiv.org/pdf/2604.01555#page=32) gives $-0.674768$ and $-0.510813$, and $-0.4901516$ on the 40-site chain at $J_2=1$. These finite sizes cannot establish the corresponding infinite-volume values by themselves. [Hastings' perturbative SOS work](https://arxiv.org/abs/2412.03564) provides a methodological comparison. I found no joint Wang–Hastings thermodynamic table for these models.
* **Kagome.** [Misguich and Bernu, Eq. 1 and note 29](https://arxiv.org/pdf/cond-mat/0407277#page=6) report $-0.909952$ with twice the exchange on a 24-site open cluster. Their $-0.454976$ in our units is stronger than $-27887/60000$. No best-in-literature claim is made for triangular or honeycomb.
* **AKLT.** [Rai et al., section 4.1 and Fig. 2](https://arxiv.org/pdf/2411.03680#page=9) give $0.24806$ for Knabe's historical chain result and $0.34976$ for their SDP method. Our tuned eight-site lower bound lies between these. [Lemm, Sandvik and Wang](https://arxiv.org/abs/1910.11810) use a 36-site honeycomb patch with a numerical gap test. Our smaller-patch obstructions do not address that criterion.

## Lean and archive scope

[lean/RadiiPolynomial.lean](lean/RadiiPolynomial.lean) is compiled with Lean v4.37.1 (`import Init` only) and passes the independent kernel re-check `leanchecker --fresh` with exit code 0. The file declares 12 theorems (11 public, 1 private) with zero `sorry`, `admit`, `axiom`, `native_decide` or `unsafe`. The scalar results over `Rat` are the self-map inequality (line 17), contraction with the exact extra margin (29) and a sufficient small-radius condition (168), equality of total expectation functions plus the Anderson bound (79), and Knabe's quadratic-form estimate (116). For $a=n-1$ its positive factor is $a(\gamma-1/a)/(a-1)$. Lines 153 and 161 separate the positive-eigenvalue and eventual-lower-bound implications. Geometric counting identities, positivity of distant pairs and the meaning of a lower limit are explicit hypotheses. Banach's theorem, real or complex spectral theory and the Python computations remain outside Lean.

The JSON files are the primary witnesses. The checks at `pde_1d.py:440`, `sh_matched.py:62`, `kolmogorov.py:177`, `energy.py:450` and `gap.py:317` cover the full inventory. `gen_1d.py`, `sh_matched.py --generate`, `gen_ns.py` and `gen_gap.py` can recreate the corresponding witnesses. Energy search is unnecessary for replay because the selected integer weights are included. `SHA256SUMS` covers all delivered sources, data, transcript and report. It omits itself.
