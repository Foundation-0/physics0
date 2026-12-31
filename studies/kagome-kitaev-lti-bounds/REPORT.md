# Exact energy enclosures on Kagome J1-J2 and honeycomb Kitaev-Heisenberg

**Result.** The [20 JSON witnesses](certificates/) give rational lower and upper bounds on the thermodynamic ground energy per spin. The [exact fraction transcript](verification.txt) records every endpoint. The Klein point has **$e_0(1,-2)=-3/8$**. The two pure Kitaev signs share the independently evaluated integral in **$[-0.1968246546939868,-0.1968246546939867]$**.

The strongest result here for the honeycomb antiferromagnet is the 12-site lower bound **$-0.5689324$**. For nearest-neighbor Kagome the lower bound **$-0.4652609$** improves on triangles and falls short of the 24-site result and several later witnesses.

The numerical search proposes operators and states. The proof uses integer matrices, fraction-free elimination and exact expectations. Each direct enclosure stands independently of the literature. The pure-point comparison and the optional sharpenings use the known Kitaev solution. The interval extensions below distinguish the bounds from the files alone and the improvements that use the integral.

## Pointwise results

Use $\mathbf S=\boldsymbol\sigma/2$, one copy of each undirected bond and energy per spin. All $L$ decimals in these two tables are exact. $U$ is rounded **toward positive infinity** to nine places. The width uses the original fractions, rounded to nearest to six places. Throughout the report nearest means ties away from zero. JSON fractions are reduced pairs [numerator, positive denominator].

Labels assess the **direct lower** endpoints. N0 covers exact controls and equal or stronger earlier bounds or implications. N1 means a direct rational certificate found here above the comparisons located, without a stronger novelty claim. N2 would require a strict gain over an explicit comparable published number, surviving the stronger checks. **11 N1, 9 N0, no N2**.

See [the search ledger](PRIOR_ART.md) for all margins, the role of pending submissions and limitations of the search. There is no priority claim for upper energies or algorithms.

### Kagome $J_1=1,\ J_2=q$

| $q$ and file | $L$ | $U$ rounded up | Width | Tag |
|---|---:|---:|---:|:---:|
| [-1/10](certificates/kagome_1_-1_10.json) | -0.4858669 | -0.427822185 | 0.058045 | N1 |
| [0](certificates/kagome_1_0_1.json) | -0.4652609 | -0.418530712 | 0.046730 | N0 |
| [1/20](certificates/kagome_1_1_20.json) | -0.4618887 | -0.415565453 | 0.046323 | N1 |
| [1/10](certificates/kagome_1_1_10.json) | -0.4668569 | -0.414458162 | 0.052399 | N1 |
| [3/20](certificates/kagome_1_3_20.json) | -0.4758779 | -0.416689444 | 0.059188 | N1 |
| [1/5](certificates/kagome_1_1_5.json) | -0.4872043 | -0.419768679 | 0.067436 | N1 |
| [1/4](certificates/kagome_1_1_4.json) | -0.4998735 | -0.423633543 | 0.076240 | N1 |

Here $J_2$ is the whole distance-$\sqrt3$ shell, with no across-hexagon diameter or other third neighbor. The negative sample tests ferromagnetic second exchange. All five positive samples improve on the comparison obtained by splitting the two shells, including when the unpublished $-0.445996$ nearest-neighbor claim is used. The narrowest such advantage is $0.0064071$ at $1/20$.

### Honeycomb $J\sum\mathbf S_i\cdot\mathbf S_j+K\sum_{\gamma}S_i^\gamma S_j^\gamma$

The second sum runs over all bonds, using the indicated component of that bond. The first sum includes that component too.

| $(J,K)$ and file | $L$ | $U$ rounded up | Width | Tag |
|---|---:|---:|---:|:---:|
| [(1, -16)](certificates/kh_1_-16_1.json) | -3.1771861 | -2.777718839 | 0.399467 | N0 |
| [(1, -8)](certificates/kh_1_-8_1.json) | -1.5008267 | -1.366466559 | 0.134360 | N1 |
| [(1, -4)](certificates/kh_1_-4_1.json) | -0.7010815 | -0.679774806 | 0.021307 | N1 |
| [(1, -3)](certificates/kh_1_-3_1.json) | -0.5259294 | -0.518555749 | 0.007374 | N1 |
| [(1, -2)](certificates/kh_1_-2_1.json) | -0.3750000 | -0.375000000 | 0.000000 | N0 |
| [(1, -1)](certificates/kh_1_-1_1.json) | -0.3931058 | -0.327622682 | 0.065483 | N1 |
| [(1, 0)](certificates/kh_1_0_1.json) | -0.5689324 | -0.501066999 | 0.067865 | N1 |
| [(1, 2)](certificates/kh_1_2_1.json) | -0.9805408 | -0.853367977 | 0.127173 | N0 |
| [(1, 4)](certificates/kh_1_4_1.json) | -1.3773052 | -1.207453401 | 0.169852 | N0 |
| [(1, 8)](certificates/kh_1_8_1.json) | -2.1779157 | -1.922698882 | 0.255217 | N0 |
| [(1, 16)](certificates/kh_1_16_1.json) | -3.7995017 | -3.362643490 | 0.436858 | N0 |
| [(0, -1)](certificates/kh_0_-1_1.json) | -0.2111033 | -0.180003654 | 0.031100 | N0 |
| [(0, 1)](certificates/kh_0_1_1.json) | -0.2110773 | -0.180003654 | 0.031074 | N0 |

At $(1,-1)$ the margin over a decomposition into two Kitaev terms is only **0.0005435094** per site to the nearest ten places. At positive $K$ the direct certificates are superseded by combinations below. No energy table here establishes an ordered phase, topological order, a gap or a transition location.

In particular, positive $J$ on both sides of $K=0$ does not sample the entire zigzag sector of the conventional diagram.

## Continuous enclosures

Let $x=q$ or $x=K$ with the first exchange fixed at one. For every adjacent pair $r<s$ in the corresponding fixed-first-exchange rows and $r\le x\le s$, the certificate-only prescription is

$$
\frac{(s-x)L_r+(x-r)L_s}{s-r}
\ \le e_0(x)\le\ \min_{t\ \mathrm{of\ that\ lattice}}(a_t+b_t x).
$$

All $a_t,b_t$ are exact in [tile_lines.txt](tile_lines.txt), including both pure Kitaev trials. The energy is the infimum of affine expectations, hence concave. Equivalently the lower witness at an intermediate point is the convex combination of the endpoint decompositions. Each fixed tile is an affine upper function everywhere.

An upper chord between separately optimized states need not be an upper bound.

For $J>0$ multiply the honeycomb bounds at $x=K/J$ by $J$. To include both infinite tails use $K=\pm1$, $x=J\in[0,1/16]$, interpolating between the corresponding pure point and $L_{1,\pm16}/16$. In that chart use $\min_t(\pm b_t+a_t x)$ above, then multiply by $|K|$ at $x=J/|K|$. This covers the entire $J\ge0$ half-plane including zero by homogeneity.

The four-sublattice identity below also transfers the bounds to negative $J$.

The [tile checker](check_periodic_tiles.py) tests every endpoint and every intersection of two distinct nonparallel lines within each interval. The difference between the envelope and the lower chord is affine between consecutive such knots. The exact maxima and maximizing arguments are in its transcript. Here maxima are rounded **up** to seven places. Approximate arguments use nearest rounding.

| Slice | Interval | Maximum width at most | Maximizing argument |
|---|---|---:|---:|
| Kagome, q | [-1/10, 0] | 0.0580448 | -1/10 |
| Kagome, q | [0, 1/20] | 0.0468183 | ≈ 0.025220 |
| Kagome, q | [1/20, 1/10] | 0.0523988 | 1/10 |
| Kagome, q | [1/10, 3/20] | 0.0591885 | 3/20 |
| Kagome, q | [3/20, 1/5] | 0.0674357 | 1/5 |
| Kagome, q | [1/5, 1/4] | 0.0762400 | 1/4 |
| KH, K | [-16, -8] | 0.3994673 | -16 |
| KH, K | [-8, -4] | 0.1343602 | -8 |
| KH, K | [-4, -3] | 0.0213067 | -4 |
| KH, K | [-3, -2] | 0.0101642 | ≈ -2.391992 |
| KH, K | [-2, -1] | 0.1054523 | ≈ -1.263117 |
| KH, K | [-1, 0] | 0.0678655 | 0 |
| KH, K | [0, 2] | 0.1271729 | 2 |
| KH, K | [2, 4] | 0.1698518 | 4 |
| KH, K | [4, 8] | 0.2552169 | 8 |
| KH, K | [8, 16] | 0.4368583 | 16 |
| KH, J at K=1 | [0, 1/16] | 0.0310737 | 0 |
| KH, J at K=-1 | [0, 1/16] | 0.0320604 | ≈ 0.012653 |

**Sharpening with the Kitaev solution.** Write $c=-1968246546939868/10^{16}$, the outward lower endpoint from the integral. For $J=1$ take the maximum of the above lower bounds and

$$
 \max_{s\in\{-16,-8,-4,-3,-2,-1,0,2,4,8,16\}}
       (L_{1,s}+c|K-s|).
$$

This uses superadditivity of the minimum energy of a sum, including when the summands fail to commute. Even $s=0$ suffices to give the following better rational floors at positive $K$. At $-16$ use $s=-8$. The direct tile remains valid in each case.

| $K$ | Additional lower bound at $J=1$ |
|---:|---:|
| -16 | -3.0754239375518944 |
| 2 | -0.9625817093879736 |
| 4 | -1.3562310187759472 |
| 8 | -2.1435296375518944 |
| 16 | -3.7181268751037888 |

These stronger values require the Kitaev theorem. The files separately prove the displayed direct bounds via LTI. At $J=0$ the integral enclosure itself supersedes both file endpoints.

## Lattice and proof of the lower bounds

### Geometry and counting

Take a triangular coordinate system with $d^2(x,y)=x^2+xy+y^2$. The origin is a hexagon center. The point group consists of powers of $(x,y)\mapsto(-y,x+y)$, with and without exchanging the coordinates first. There are twelve orientations, including inversions and mirrors.

* Kagome has primitive vectors $(2,0),(0,2)$ and basis $A=(1,0), B=(0,1), C=(1,1)$. Omit all even-even sites. For $J_1$ use positive offsets $(1,0),(0,1),(-1,1)$ and for $J_2$ use $(1,1),(-1,2),(-2,1)$, always omitting vacancies. This gives six bonds of each family per three spins.

* Honeycomb has primitive vectors $(1,1),(-1,2)$, with $A=(1,0), B=(-1,0)$. Omit $x-y=0\bmod 3$. From every A take displacements $(1,0),(0,-1),(-1,1)$ for $x,y,z$ respectively. This gives one of each per two spins. In cell coordinates the B offsets are $(2,-1),(1,-1),(1,0)$. The action on unoriented lines induces all six permutations of the axes.

  A signed permutation with determinant $+1$ lifts to a spin rotation. The extra signs cancel because every stored Pauli word contains each axis an even number of times. No continuous spin symmetry is assumed at anisotropic points.

### Operator identity

Let $n$ be spins per cell, $D=10^7$, $C$ the integer scalar in the file, $T_p$ the integer local operators and $f_p$ their floors. Each stored term is expanded once per **distinct** image under the indicated patch symmetries below. Let $\mathcal A$ average the twelve orientations and then all cell translates on a large compatible torus. The identity certified is

$$
 \frac{H}{N}=\frac{C I+\sum_p\mathcal A(T_p)}{D},
 \qquad T_p-f_p I\succeq0,\qquad L=\frac{C+\sum_p f_p}{D}.
$$

Here $N$ counts spins. On the plane the identity is an identity of interaction densities modulo translates. For an undirected matching or Pauli word take the lexicographically smallest form over the twelve actions, subtracting the minima of the two primitive cell coordinates and retaining all basis labels. This is a complete orbit key.

Symmetrizing two words with the same key produces identical averages, including their stabilizer factors. It therefore suffices to compare the sums of coefficients separately for each key to the physical one-cell sum divided by $n$. The physical density is invariant under this orientation average modulo translations. Auxiliary orbits must cancel exactly.

No linear independence of swap products is required.

* Kagome words are products of one or two disjoint swaps, $P_{ij}=2\mathbf S_i\cdot\mathbf S_j+I/2$. The two target swap totals are $D,Dq$, and $C=-D(1+q)/2$.

* Honeycomb words list (site, axis) pairs with $0,1,2=x,y,z$ and distinct sites. The two target Pauli totals are $3D(J+K)/8$ parallel and $6DJ/8$ transverse. $C=0$. In particular a directional bond carries $(J+K)/4$ on its own Pauli component before division by spins.

The optional [torus replay](torus_verification.txt) separately expands all twelve orientations and every translation on $6\times6$ and $8\times8$ **primitive cells**. It rejects site collisions within a patch. Its target enumerates unordered pairs by squared length and assigns the physical spin axes from displacement lines.

After multiplying through by $12DN$, each translated local operator carries multiplier $n$, and the identity term is $12NC$. Both checks compare actual coefficients, including all four-site cancellations. These are checks of a plane proof. They do not diagonalize a finite torus or extrapolate its energy.

For the thermodynamic limit, all supports have bounded diameter. On boxes, omit images that touch the boundary layer. The residual interactions and missing floor terms have total norm or absolute value $O(|\partial\Lambda|)$ from a finite number of bounded terms per boundary cell. After dividing by $N$ they vanish along van Hove boxes.

Tiling large boxes with smaller boxes and estimating the cut bonds the same way gives the usual boundary-independent energy-density limit for these finite-range interactions. The argument needs no hypothesis on symmetry of a particular ground state.

### Patches, sectors and positivity

Write $R$ for the six unit vectors in triangular coordinates. Positions are stored in sorted order with zero-based indices. The verifier reconstructs them.

| Use | Sites | Computational subspace | Nonempty blocks |
|---|---|---:|---:|
| Kagome star | $R$ plus the six rotations of $(1,1)$ | 924 | 8 |
| Kagome adjacent hexagons | $R\cup(R+(2,0))$ | 462 | 4 |
| Honeycomb mixed and pure Kitaev | $R\cup(R+(1,1))$ | 1024 | 8 |
| Honeycomb AFHM | $R\cup 2R$ | 924 | 8 |
| Klein | $(1,0),(0,1)$ | 4 | 4 |

Each Kagome proof uses **both** patches, allowing cancellations across them. For the stars and the 11-site patch the symmetry group is generated by inversion about the patch center and the mirror $(x,y)\mapsto(x+y,-y)$. The honeycomb two-hexagon and bond patches use inversion only. The tables expand invariantly under these permutations. The verifier checks their composition law.

Swaps commute with total spin. At the honeycomb AFHM point the checker tests the Pauli coefficients explicitly for isotropy before using the same reduction. A two-index tensor must be proportional to $\delta_{ab}$. A four-index tensor must be a sum of the three pairings of deltas. The coefficients follow from xxyy, xyxy and xyyx, and the program compares every axis assignment on that support.

Thus the even-size $S^z=0$ slice or the odd-size minimal $|S^z|=1/2$ slice sees every spin multiplet, with the same eigenvalue on every weight of a multiplet. Only those isotropic checks use this restriction.

In all other honeycomb cases both parities of computational Hamming weight are retained. Pauli words flip X and Y bits and acquire the sign $i^{\#Y}(-1)^{\sum_{Y,Z}z_i}$. Even counts make the matrix real and preserve parity and global bit complement. Neither a third independent unitary spin parity nor a fixed plaquette-flux sector is needed.

For all even patches also use complement, which commutes with the spatial involutions. On the 11-site slice omit it.

For each character of the commuting involutions, a state orbit contributes one signed sum of distinct states if the character is trivial on its stabilizer, otherwise zero. These vectors form an orthogonal basis by character projection. The verifier checks the total dimension.

In a quadratic-form entry the row representative contributes once per state in its orbit, giving the row orbit-size factor in the code. This is an integer congruence, with no square-root normalization. Block commitments hash signed decimal rows joined by commas, each followed by LF. All entries and each block order are rebuilt.

For every symmetric integer block of $T_p-f_p I$ use **Bareiss elimination**. If $p$ is the current diagonal and $d$ the preceding nonzero pivot (initially one), the update is $(pA_{ij}-A_{ik}A_{kj})/d$. Every remainder must vanish. For $p>0$ this is $p/d$ times the Schur complement, preserving positivity. A zero pivot is allowed only with a zero remaining row and is skipped without changing $d$.

A negative pivot fails. The [replay](verification.txt) certifies 184 blocks, largest order 142. The Klein slack has rank one in dimension four. All other tested blocks have full rank.

## Variational upper bounds

A tile stores its rectangular cell periods and actual site representatives. Their residues, including the basis labels, must be a bijection onto one period. Repeat the tensor product of the stored nonzero state over the period lattice. This is a legitimate trial state on compatible tori and gives the same energy density in the limit of boxes. The state need not have one-cell symmetry.

Averaging translates would leave the energy unchanged.

A zero value of bit $i$ means the positive Z eigenvalue at site $i$. Kagome tiles use 18 spins in $3\times2$ cells. In increasing order of weight-nine masks, the first half of integer amplitudes determines the second by reversing and negating. The moments vanish by the fixed weight and complement symmetry.

Honeycomb uses 16 spins in $4\times2$ or $8\times1$ cells, except for the Klein product in $1\times2$ cells. All coefficients of the indicated bit parity are listed in increasing mask order. X and Y moments vanish by parity, and Z moments can be nonzero.

For norm squared $B=\sum_z c_z^2$ and mask $m=2^i+2^j$ put $s_z=(-1)^{z_i+z_j}$. Inside one copy the Pauli correlations are

$$
 B^{-1}\sum_z\left(c_z c_{z\oplus m},\ -s_z c_z c_{z\oplus m},\ s_z c_z^2\right).
$$

Absent amplitudes are zero. Across copies only the product of the two Z moments survives, each $\sum_z(-1)^{z_i}c_z^2/B$. Divide by four for spin products. The verifier anchors every bond at an actual tile site, distinguishing physical membership from mere congruence.

The separate checker builds all copies on $24\times24$ cells, uses its own basis-pair hop table, computes two-site density entries and checks **both** affine coefficients against the primary calculation. It reports crossing counts by shell or axis. The lower-operator tori need not be commensurate with these particular upper witnesses.

## Exact controls and conventions

### Four-sublattice transformation

Let $X,Y,Z$ now denote physical rotations by $\pi$ about the named axes in $SO(3)$. They commute there and $XY=Z$. Give both sublattices in cell $(i,h)$ the rotation $Z^i X^h$. The three B offsets above give relative rotations $X,Y,Z$ in the prescribed order. On a $\gamma$-link the dot product becomes minus the dot product plus twice the $\gamma$ product, leaving the latter invariant. Thus

$$
 e_0(J,K)=e_0(-J,K+2J).
$$

At $(1,-2)$ the image is the isotropic ferromagnet. Each bond has minimum $-1/4$ and the polarized state attains all of them, giving $-3/8$ per spin. The inverse image is polarized along Z with signs $(-1)^h$. The bond slack and the four-spin tile certify equality separately.

In [Chaloupka, Jackeli and Khaliullin 2010](https://arxiv.org/pdf/1004.2964), $J=1-\alpha,\ K=-2\alpha$ in the interpolating energy unit. Their $\alpha=1/2$ point is half our $(1,-2)$. In [their 2013 paper, Eqs. 1-2](https://arxiv.org/pdf/1209.5100), $J=J_{\rm paper}$ and $K=2K_{\rm paper}$, equivalently $J=A\cos\phi,\ K=2A\sin\phi$.

A convention with $-K_{\rm spin}S^\gamma S^\gamma$ uses $K=-K_{\rm spin}$. [Kitaev 2006, sections 2-4](https://arxiv.org/pdf/cond-mat/0506438) uses $-J_\gamma^{\rm Kit}\sigma^\gamma\sigma^\gamma$, so the isotropic pure model has $J_\gamma^{\rm Kit}=-K/4$.

### Pure Kitaev integral, including the numerical proof

The external input is Kitaev's vortex-free thermodynamic energy and Majorana dispersion. With the two primitive momentum angles $u,v$, the positive band is $2|J_\gamma^{\rm Kit}||1+e^{iu}+e^{iv}|$. One positive mode per two-site cell contributes minus half its energy in the vacuum. Dividing by two sites and inserting $|K|=1$ gives, for either sign,

$$
 e_*=-\frac{1}{8(2\pi)^2}\int_0^{2\pi}\int_0^{2\pi}
    |1+e^{iu}+e^{iv}|\,du\,dv.
$$

The Pauli-unit answer is $4e_*$, about $-0.787298618775947$. The checker verifies the numerical enclosure and comparison. It takes the exact solution as a theorem and uses no assumption about fluxes for its local PSD proof.

The integer quadrature in `kitaev()` is exact integer arithmetic throughout. Put $r=2\cos t,\ 0\le t\le\pi/2$ with density $2/\pi$, by conditioning on $|1+e^{iu}|$. Averaging over the other phase pairs equal powers in the two conjugate binomial series, giving $\max(1,r)\sum_{n\ge0}c_n\min(r,1/r)^{2n}$, interpreted continuously at zero. Here $c_0=1,\ c_n/c_{n-1}=(2n-3)^2/(4n^2)$.

The absolutely summable squared coefficients justify the unit-radius limit. Consequently

$$
 e_*=-\frac{1}{4\pi}\sum_{n\ge0}c_n(M_n+N_n),\qquad
 M_n=\int_{\pi/3}^{\pi/2}r^{2n}\,dt,\qquad
 N_n=\int_0^{\pi/3}r^{1-2n}\,dt .
$$

Integration by parts yields

$$
 M_{n-1}=\frac{2nM_n+\sqrt3}{8n-4},\quad
 N_0=\sqrt3,\quad N_1=\tfrac12\log(2+\sqrt3),\quad
 N_n=\frac{\sqrt3+(2n-3)N_{n-1}}{8n-8}\quad(n\ge2).
$$

Use $M_0=\pi/6$ and check the backward recursion against it. Start $M_{100000}$ in $[0,1]$. Keep lower and upper integers scaled by $10^{40}$, rounding each endpoint outward. Integer square root bounds $\sqrt3$. Machin's $16\arctan(1/5)-4\arctan(1/239)$ bounds $\pi$ using 100 terms and the first omitted term.

For $N_1=\operatorname{atanh}(1/\sqrt3)$ use $\sqrt3\sum_{i=0}^{99}3^{-i-1}/(2i+1)$ plus a tail between zero and $\sqrt3/(2\cdot3^{100})$.

For $n\ge1$, $c_n\le1/(4n^3)$ by the ratio and induction from $n=1$. Since $d\log r/dt=-\tan t$, $M_n\le1/(2n\sqrt3)$. On the first part of $N_n$ up to $\pi/4$ use $r\ge\sqrt2$, giving at most $1/n$. On the rest use $\tan t\ge1$, giving at most $1/(2n-1)$. Hence $M_n+N_n\le3/n$. The omitted positive sum after $m$ terms indexed 1 through $m$ is at most $1/(4m^3)$ by integral comparison.

These bounds include the Dirac zeros without a smoothness assumption. The [outward interval](verification.txt) fixes the value to **$-0.196824654693987$** at 15 places, nearest. Both pure-point LTI and trial results contain that entire interval.

## Reproduction and audit

Use **Python >= 3.10** on Linux with `fork` for the default five workers. Use `--jobs 1` for serial verification. The test interpreter was system Python 3.14.8. Every verification script uses only the standard library, and the independent recheck shares no code with the main verifier.

There is no runtime dependency on a sibling project. Static checks found zero floating point literals and zero `assert` statements in `verify_kagome_kitaev_lti.py` and `independent_kagome_kitaev_recheck.py`, with standard-library imports only, and zero `assert` statements across every shipped script. The AST test complements review of the integer and Fraction operations.

```bash
export CUDA_VISIBLE_DEVICES=""
sha256sum -c SHA256SUMS
python3 -I -B verify_kagome_kitaev_lti.py
python3 -I -B verify_kagome_kitaev_lti.py --torus-check
python3 -I -B mutate_kagome_kitaev_lti.py
python3 -I -B check_boundaries.py
python3 -I -B independent_kagome_kitaev_recheck.py
python3 -I -B check_periodic_tiles.py
python3 -I -B compare_bounds.py
```

The main verifier, the mutation suite and the boundary suite were each run under `python3 -I -B`, `python3 -I -O -B` and `python3 -I -B -W error`. All three modes gave **exit 0, zero stderr bytes and byte-identical stdout**; [parity.txt](parity.txt) records the per-mode digests. The remaining transcripts come from single `python3 -I -B` runs. Each digest is for the raw stdout, including final LF.

| Transcript | Modes | SHA-256 of stdout |
|---|---|---|
| [verification.txt](verification.txt) | 3x R4, byte-identical | `9362d1ba2c37d69700a0398cab257e58d87b567e49a8dba1320dbab3765d0a55` |
| [mutation_audit.txt](mutation_audit.txt) | 3x R4, byte-identical | `f3db4c68a9c6b9e5c94ef90be5c9c2e6bd45f15fb39f9d5cb1066ef1d27fd1dc` |
| [boundary_audit.txt](boundary_audit.txt) | 3x R4, byte-identical | `d41362e57df3bc551aee78ed87e7a02bd063047e0ff2d12b134551d572c609d7` |
| [torus_verification.txt](torus_verification.txt) | single `-I -B` | `c3442615aeedf4a9abe79b13526e9bd48de1055e09bd626d1223bf511ca4f91b` |
| [tile_lines.txt](tile_lines.txt) | single `-I -B` | `23c04661b08d969940a8f2fb2de61dc8f1db16ce4eb09e9374f9a124ec9931ce` |
| [comparisons.txt](comparisons.txt) | single `-I -B` | `a953b4ee673115454cbf4c5fc8190b281d7359399521113ca0b57444fbd57dd4` |
| [independent_recheck.txt](independent_recheck.txt) | single `-I -B` | `e54884be3297f64f0233e913454bb1e590b0d1859b01c3ac12d53f4d0329a409` |

The strict decoder rejects duplicate keys, noninteger numbers and nonfinite constants. It converts `RecursionError` to `ValueError` and checks depth explicitly because some JSON decoders accept 20,000 nested arrays. All input integer checks exclude booleans.

The fixed inventory, exchange field sets, reduced fractions, geometry, symmetry, disjoint supports, axes, scalar terms, floors, tile coverage, ray norm and block commitments are checked.

The [mutation suite](mutation_audit.txt) rejected **2,096 of 2,096** cases. Two coordinated forgeries raise a patch floor and the total bound and recompute all its hashes. Both fail on a negative Bareiss pivot.

Other tests include deep structures, escaped duplicate fields, altered rays, broken isotropic contractions, torus imbalances, zero pivots and indefinite matrices with integer scales up to $2^{4096}$. Positive and singular controls must also pass. The count includes repeated test patterns across files and direct unit tests of routines. It cannot establish software infallibility.

### Blinded audit

An independent blinded audit re-derived every enclosure with a separate verifier that shares no code with the main one. All 20 certificates reproduced exactly, all 184 PSD blocks were certified by exact rational LDL^T elimination, and all 34 adversarial boundary mutants were rejected with 3 of 3 controls passing. The audit found zero soundness defects.

Its informational findings are disclosed here and in the ledger. The orbit-sum plane test in the main verifier is sufficient but not necessary; the independent Pauli-basis identity is exact in both directions. The honeycomb AFHM baseline $-74897/128040$ is an implied conversion of a published local operator, re-certified here by Bareiss elimination at rank 924.

The $(1,-1)$ margin of $0.0005435094$ over two decoupled Kitaev terms is fragile, as are the Kagome $q=-1/10$ and $q=1/20$ tags. The four Kagome N1 points at $q=1/10, 3/20, 1/5, 1/4$ hold against any admissible nearest-neighbor anchor.

### Optional discovery

[generate_kagome_kitaev.py](generate_kagome_kitaev.py) is outside the proof path. To preserve the sealed files, regenerate in a separate child directory with copies of the generator and verifier.

```bash
mkdir -p regeneration
cp generate_kagome_kitaev.py verify_kagome_kitaev_lti.py regeneration/
(
  cd regeneration
  export CUDA_VISIBLE_DEVICES=""
  TMPDIR="$PWD" python3 -I -B generate_kagome_kitaev.py
  python3 -I -B verify_kagome_kitaev_lti.py --torus-check
)
```

The generator requires NumPy and SciPy, which are outside the trust base. Discovery used NumPy 2.5.5 and SciPy 1.18.1 on CPU with numerical thread counts set to one. Independent jobs were grouped on up to five workers. The dual SDP maximizes the sum of local eigenvalue floors subject to plane coefficients. Orbit contrasts preserve the sum constraints.

L-BFGS-B searches a smoothed minimum using a truncated low spectrum, so its reported objective has no certified optimality meaning. After rounding orbit totals to multiples of four (sixteen for the halo), repair each sum exactly, divide by orbit size and propose integer floors below the computed minima. The halo search uses swaps internally and expands them to explicit Pauli words.

Tile searches use sparse eigensolvers and, on the honeycomb, iterated crossing fields. Only the final integer amplitudes matter. Degenerate numerical solutions and different library builds can yield different valid witnesses. The byte reproducibility claim concerns replay of the sealed evidence.

[SHA256SUMS](SHA256SUMS) covers every shipped file except the manifest itself.
