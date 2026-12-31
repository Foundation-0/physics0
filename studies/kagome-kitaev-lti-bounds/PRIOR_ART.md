# Prior-art audit and comparison arithmetic

**Search date 2026-12-30.** All comparisons are thermodynamic ground energy per spin, $S=\sigma/2$, one copy per undirected bond. [The report](REPORT.md) fixes the shells and spin axes. [compare_bounds.py](compare_bounds.py) reproduces the [numerical ledger](comparisons.txt) using integer arithmetic, including independent reconstruction of a prior honeycomb spin inequality.

No novelty label is an input to a certificate.

## Decision rule and scope

* **N0** includes exact controls, matches and any case where an earlier result or a conservative implication is at least as strong.

* **N1** means the first direct rational lower witness for this coupling found in this search above the listed baselines. This also covers an improvement over an indirect conversion of a result given for another observable. An unlocated earlier comparable result could change the classification.

* **N2** would require a strict improvement over a directly comparable, explicitly reported lower endpoint after also accounting for stronger implications. I assign none. I count neither beating a textbook cluster estimate alone nor combining an earlier result with an exact solution as evidence of such priority.

The labels are for the individual LTI floors, before any improvement from this portfolio's other points. They carry no claim of optimality. The supporting search used general web and arXiv metadata and full text, APS, Zenodo record and file APIs, the Left to Solve catalogue, and public GitHub submissions.

Query families included Kagome/kagomé, honeycomb/hexagonal, spin half, AFHM, nearest and next-nearest, J1 J2, Kitaev-Heisenberg and Heisenberg-Kitaev, together with energy density, lower bound, rigorous, certified, thermodynamic, LTI, NPA, SDP, Anderson, star, David, and 6/12/13/18/19/24/29 sites. Additional searches used the named authors.

Zenodo cross-checks included the terms kagome + Heisenberg + certified, kagome + lower bound, honeycomb + Heisenberg + rigorous, honeycomb + Heisenberg + energy + bounds and Kitaev-Heisenberg + lower bound. Index coverage is incomplete. Mutable submissions, papers under other names, supplementary material and unpublished work can be missed. No exhaustive worldwide first is asserted.

Unless a recheck is identified, a reported bound below is credited to its source. I did not replay the large external packages. I distinguish manuscript and submission claims from the exact proofs shipped here, and allow stronger unreviewed lower claims to count against novelty.

## Kagome

### Nearest neighbors

[Anderson's cluster principle](https://doi.org/10.1103/PhysRev.83.1260) bounds the minimum energy of a sum below by the sum of local minima. On the triangle the spin-$1/2$ doublets have energy $-3/4$ by the total-spin square. With two triangles per three sites this gives **$-1/2$**. A plain six-ring has $E_6=-(2+\sqrt{13})/2$ as shown below.

Kagome has one such hexagon per three sites, each nearest edge in just one hexagon, so $E_6/3$ is weaker. Six triangles around a hexagon with equal edge weights also give the triangle result. The six local minima are attained simultaneously on that open star by pairing each outer tip to the next inner vertex cyclically. Reweighting or adding canceling terms matters.

| Source | Comparable lower per spin | Scope and interpretation |
|---|---:|---|
| [Goel, Table 1 and Appendix A](https://hexagonmath.org/pdf/2612.06697v1) | -0.4729 | Weighted 12-site star entry. Its positive comparison-cost floor is a different quantity. Its $J_1,J_2$ columns concern the square lattice. |
| [Henry, Prop. 5.2](https://doi.org/10.5281/zenodo.25526038) | -0.4669 | A 12-site star, weights $2/5,3/10$, and a second-neighbor difference with coefficient $19/1000$ that cancels globally. Physical $q=0$. |
| [Misguich and Bernu, Fig. 2 and note 29](https://arxiv.org/pdf/cond-mat/0407277) | -0.454976 | Reported open 24-site cluster, $-0.909952$ divided by two for their doubled exchange. [Xu et al., supplement near S138](https://arxiv.org/pdf/2606.03836) confirm the conversion. Their primary Kagome SDP result concerns an upper bound on the bulk gap. |
| [Raikos, Capponi and Alet, Appendix D](https://arxiv.org/pdf/2602.12998) | -0.47519361 | Eq. D8, open 29-spin cluster. The main text rounds down to -0.4752. |
| [McBee deposit](https://doi.org/10.5281/zenodo.25645573) | -0.4531 | 16-site extension of the star, invariant auxiliary terms. |
| [Marchesi deposit](https://doi.org/10.5281/zenodo.25262294) | -0.453345290336 and -0.452432292647 | Three-center construction, maximum support 19 and 21 respectively. |
| [Avon Labs deposit](https://doi.org/10.5281/zenodo.25025685) and [project index](https://avonlabs.com/papers) | $-7588503/16777216$ | 19 sites, double star. Also reports $U=-4266797/10^7$. |
| [Wigner-Eckart deposit](https://doi.org/10.5281/zenodo.25721159) | -0.45188 | 19-site operator with multiple support sizes. The record also flags stronger open submissions. |

The 13-site radial example in Henry, Remark 5.3, is triangular and marked numerical. The [18-site crown of Kránitz and Penc](https://arxiv.org/abs/2601.07800) is pyrochlore. I did not find a separate usable 13- or 18-site Kagome TL bound in the searches for these sizes. A small periodic spectrum by itself does not supply a one-sided TL comparison.

For upper bounds, [Evenbly and Vidal](https://arxiv.org/abs/0904.3383) report -0.43221, and [Yan, Huse and White, Sec. IV](https://arxiv.org/pdf/1011.6114) give a tiling bound below -0.4332. These are stronger than the present zero-coupling upper state. The often quoted extrapolations around -0.438 are estimates.

The [catalogue](https://lefttosolve.com/physics/p/kagome-heisenberg-ground-state-energy) gives useful context but does not track every later claim in its baseline.

### Public submissions at $q=0$

The public repository search for the exact problem slug in PR titles returned 32 entries. Two ([155716](https://github.com/lefttosolve2/open-math-agents/pull/155716), [155786](https://github.com/lefttosolve2/open-math-agents/pull/155786)) propose the problem. The following 30 intervals are the declared claim files in the returned changes, including duplicates, upper-only and superseded proposals.

The entries can share data or techniques. The table does not imply independent validation or acceptance.

| Submission | Lower | Upper |
|---|---:|---:|
| [382474](https://github.com/lefttosolve2/open-math-agents/pull/382474) | -0.446080 | -0.421290 |
| [359114](https://github.com/lefttosolve2/open-math-agents/pull/359114) | -89219/200000 | -3/8 |
| [344906](https://github.com/lefttosolve2/open-math-agents/pull/344906) | -89806453/200000000 | -3/8 |
| [300432](https://github.com/lefttosolve2/open-math-agents/pull/300432) | -1796130471/4000000000 | -3/8 |
| [252723](https://github.com/lefttosolve2/open-math-agents/pull/252723) | -4492189/10000000 | -3/8 |
| [250613](https://github.com/lefttosolve2/open-math-agents/pull/250613) | -135067/300000 | -32832704119357/77589101426316 |
| [241386](https://github.com/lefttosolve2/open-math-agents/pull/241386) | -18009/40000 | -81/200 |
| [236033](https://github.com/lefttosolve2/open-math-agents/pull/236033) | -1801/4000 | -3/8 |
| [235259](https://github.com/lefttosolve2/open-math-agents/pull/235259) | -0.45165 | -3/8 |
| [294621](https://github.com/lefttosolve2/open-math-agents/pull/294621) | -451863/1000000 | -3/8 |
| [290556](https://github.com/lefttosolve2/open-math-agents/pull/290556) | -11297/25000 | -3/8 |
| [228880](https://github.com/lefttosolve2/open-math-agents/pull/228880) | -113/250 | -3/8 |
| [225764](https://github.com/lefttosolve2/open-math-agents/pull/225764) | -0.45212 | -3/8 |
| [241704](https://github.com/lefttosolve2/open-math-agents/pull/241704) | -4523101/10000000 | -1066699/2500000 |
| [365134](https://github.com/lefttosolve2/open-math-agents/pull/365134) | -0.452421 | -0.429700 |
| [371432](https://github.com/lefttosolve2/open-math-agents/pull/371432) | -4531/10000 | -3/8 |
| [280141](https://github.com/lefttosolve2/open-math-agents/pull/280141) | -0.4533 | -3/8 |
| [346719](https://github.com/lefttosolve2/open-math-agents/pull/346719) | -909/2000 | -1037/2500 |
| [346440](https://github.com/lefttosolve2/open-math-agents/pull/346440) | -909/2000 | -3/8 |
| [267515](https://github.com/lefttosolve2/open-math-agents/pull/267515) | -0.4547700 | -0.4336693 |
| [251403](https://github.com/lefttosolve2/open-math-agents/pull/251403) | -4732/10000 | -3/8 |
| [411347](https://github.com/lefttosolve2/open-math-agents/pull/411347) | -1/2 | -0.434242 |
| [401942](https://github.com/lefttosolve2/open-math-agents/pull/401942) | -1/2 | -0.434236 |
| [399403](https://github.com/lefttosolve2/open-math-agents/pull/399403) | -1/2 | -0.43421 |
| [355120](https://github.com/lefttosolve2/open-math-agents/pull/355120) | -1/2 | -0.433881 |
| [355117](https://github.com/lefttosolve2/open-math-agents/pull/355117) | -0.5 | -0.43394 |
| [296279](https://github.com/lefttosolve2/open-math-agents/pull/296279) | -1/2 | -0.433871 |
| [286904](https://github.com/lefttosolve2/open-math-agents/pull/286904) | -1/2 | -0.4338268 |
| [272856](https://github.com/lefttosolve2/open-math-agents/pull/272856) | -1/2 | -0.4336802 |
| [248900](https://github.com/lefttosolve2/open-math-agents/pull/248900) | -1/2 | -314219482257/799998198512 |

Submission 382474 also quotes a local calculation of $-111516621/250000000$. Its documentation and submission 359114 credit an earlier, larger [research version](https://github.com/lefttosolve2/open-math-agents/commit/d976b0a231cf08ae7b95e62f0f55e8519d516ae0) at **-0.445996**.

I use that stronger research claim as a sensitivity test even though it is outside the compact declared result. The Kagome $q=0$ classification already follows from Misguich-Bernu.

### Second neighbors and fragility

The second shell alone breaks into three copies of the nearest-neighbor graph. The vectors $(1,1),(-1,2)$ generate an index-three sublattice, preserve the triangular metric up to a factor of three in squared length and give a bijection on parities (odd determinant). In each coset a translated even-even vacancy pattern removes exactly one of four parity classes. The induced graph is Kagome.

For a negative coefficient the maximum dot product per bond is $1/4$, attained simultaneously by polarization. Thus **if** the earlier $q=0$ floor is $A$, a rigorous implication is

$$
 B(q)=\begin{cases}A(1+q)& q\ge0,\\ A+q/2& q<0.\end{cases}
$$

Use $A=-0.445996$ for conservative grading. Substituting the published $-0.454976$ or the Zenodo $-0.45188$ makes every nonzero comparison easier. The tie column gives the value of $A$ that would erase the gain by this argument alone. A separate joint-shell bound at least $L$ would also erase it. Comparisons and thresholds are rounded to nearest, exact ties away from zero.

| $q$ | Anchor at tie | $B$ | Direct $L$ | $L-B$ | Tag |
|---:|---:|---:|---:|---:|:---:|
| -1/10 | -0.435866900 | -0.495996000 | -0.4858669 | 0.010129100 | N1 |
| 0 | -0.465260900 | -0.445996000 | -0.4652609 | -0.019264900 | N0 |
| 1/20 | -0.439894000 | -0.468295800 | -0.4618887 | 0.006407100 | N1 |
| 1/10 | -0.424415364 | -0.490595600 | -0.4668569 | 0.023738700 | N1 |
| 3/20 | -0.413806870 | -0.512895400 | -0.4758779 | 0.037017500 | N1 |
| 1/5 | -0.406003583 | -0.535195200 | -0.4872043 | 0.047990900 | N1 |
| 1/4 | -0.399898800 | -0.557495000 | -0.4998735 | 0.057621500 | N1 |

The smallest positive-shell margin occurs at $1/20$, where an anchor as high as $-0.439894$ would remove it. On $[1/20,1/4]$ the lower chords beat this affine reference throughout. The negative sample is separate.

I found no direct rational TL lower table for these nonzero second-shell couplings. [Kolley et al.](https://arxiv.org/abs/1410.7911) study this plane by DMRG. [Ralko, Mila and Rousochatzakis](https://arxiv.org/abs/1707.09666) address the restricted nearest-neighbor valence-bond sector. Restricting states for minimization cannot by itself lower-bound the unrestricted energy.

The [Schwinger-boson study of $J_2=J_3$](https://arxiv.org/abs/2206.00547) has an additional exchange. Neither phase predictions nor a variational or finite-size energy estimate receive lower-bound credit.

## Honeycomb

### Controls and elementary comparisons

[Kitaev's free-fermion solution](https://arxiv.org/pdf/cond-mat/0506438) fixes both signs at $J=0, |K|=1$. Call this energy $e_*$.

The [main derivation](REPORT.md) accounts for Majorana counting and Pauli units and verifies the numerical interval. [Chaloupka, Jackeli and Khaliullin 2010](https://arxiv.org/pdf/1004.2964) give the exact stripy point via four sublattices, and [their 2013 extension](https://arxiv.org/pdf/1209.5100) uses a factor two on its directional coefficient.

The $24$-site phase-diagram data there do not certify arbitrary thermodynamic minima. In our coordinates the transformation is $(J,K)\to(-J,2J+K)$, and $(1,-2)$ has energy $-3/8$.

For pure antiferromagnetic Heisenberg exchange, $3/2$ bonds per spin times the two-spin minimum gives **$-9/8$**. A singlet covering gives **$-3/8$ above**. On the four-spin star combine the three leaves to $T=1/2$ or $3/2$. The lower coupling of the center to the leaves gives $-(T+1)/2$, hence $-5/4$ at $3/2$. Each edge occurs twice among all stars, so the lower bound is **$-5/8$**.

Each edge is also on two hexagons and there is half a hexagon per site. The plain ring bound is $E_6/4=-(2+\sqrt{13})/8$.

To check $E_6$, use $S^z=0$ and change signs by the parity of down spins on one sublattice. For $4H_6$, group basis states by 2, 4 or 6 antiparallel edges. Acting on vectors constant on each group gives

$$
 \begin{pmatrix}2&-4&0\\ -2&-6&-2\\0&-12&-6\end{pmatrix}.
$$

Each antiparallel exchange has entry $-2$. The eigenvalue $-4-2\sqrt{13}$ has a strictly positive lifted eigenvector (take the middle component one and solve rows one and three). The nonpositive off-diagonals imply it is the minimum by Perron-Frobenius after a scalar shift and sign reversal. Every spin multiplet reaches this weight.

For the anisotropic comparisons, [the script](compare_bounds.py) bisects the bottom eigenvalue of each star and hexagon by exact PSD tests, preserving both computational parities, with the cyclic axes $xyzxyz$ on the ring. The table gives the lower grid point after the cover factors, with error strictly less than $10^{-8}$. The star includes the single-bond minimum bound by summation.

At the pure Kitaev point the three star terms anticommute, giving $-\sqrt3/8$ per site. The pure hexagon gives $-1/4$.

### An indirect stronger Heisenberg reference

Henry, Theorem 4.4(2) and cert_11 (Zenodo record 25526038) reports a strong-coupling Hubbard inequality. We can use its **local spin operator directly**. Let $h=12(27/80)^2,\ s=24(13/80)^2$. The operator is one half of the weighted six-edge ring plus six radial edges with respective coefficients $h,s$, acting on $\mathbf S_i\cdot\mathbf S_j-1/4$. Its floor is $-3841/1000$.

The factor one half is the cluster count per spin. A bond occurs twice on rings and twice as a spoke. The resulting exchange multiplier is $d=2(h+s)=3201/800$. The per-site inequality $d(e-3/8)\ge-3841/1000$ gives

$$
 A_H=3/8-(3841/1000)/d=-74897/128040 .
$$

[Our independent reconstruction](comparisons.txt) checks the local spin inequality by Bareiss on all eight sectors covering dimension 924, without invoking the Hubbard limit or using an external binary. The original paper tabulates the Hubbard coefficient. The spin conversion is an implied baseline. This distinction motivates conservative N1 for the improved AFHM point here.

The preprint [Ground-State Néel Order and Ballistic Spin Transport, pp. 2-3](https://hexagonmath.org/pdf/2612.03256v2) uses $T_1=-2e/3$. Its star bound $T_1\le5/12$ recovers $-5/8$. Its variational $10^{10}T_1\ge3629725841$ gives an **upper** energy $-0.54445887615$, better than our tile. A lower bound on the magnitude of energy gain has the opposite direction from a lower bound on energy.

### Mixed couplings and fragility

Split Heisenberg exchange into three pure Kitaev Hamiltonians using the identity and both cyclic permutations of $x,y,z$ relative to the bond directions. Each has the same exact minimum for a fixed absolute coefficient. For $J\ge0$ this yields $(2J+|J+K|)e_*$. Other comparisons split off a pure Kitaev term from $J$ times the antiferromagnet, the Klein point or the $K=-3$ ring bound.

Let $R=-0.55245010$ be that last certified grid point. Define $B$ as the maximum of the two displayed cluster floors and

$$
 (2J+|J+K|)e_*,\quad JA_H+|K|e_*,\quad
 -3J/8+|K+2J|e_*,\quad JR+|K+3J|e_* .
$$

These are implications I computed for comparison. No paper is being credited with reporting the whole mixed table. $B$ uses the lower side of the integral interval and the downward cluster grid. The routine checks that allowing the integral and cluster uncertainty cannot change the tags. $B$ and $L-B$ use nearest rounding to nine places, ties away from zero.

| $(J,K)$ | Star | Hexagon | $B$ | Direct $L$ | $L-B$ | Tag |
|---|---:|---:|---:|---:|---:|:---:|
| (1, -16) | -3.35493559 | -3.75558301 | -3.111170611 | -3.1771861 | -0.066015489 | N0 |
| (1, -8) | -1.62500000 | -1.76217504 | -1.536573373 | -1.5008267 | 0.035746673 | N1 |
| (1, -4) | -0.76538821 | -0.78117815 | -0.749274755 | -0.7010815 | 0.048193255 | N1 |
| (1, -3) | -0.55618622 | -0.55245010 | -0.552450100 | -0.5259294 | 0.026520700 | N1 |
| (1, -2) | -0.37500000 | -0.37500000 | -0.375000000 | -0.3750000 | 0.000000000 | N0 |
| (1, -1) | -0.42677670 | -0.46770718 | -0.393649309 | -0.3931058 | 0.000543509 | N1 |
| (1, 0) | -0.62500000 | -0.70069391 | -0.584950016 | -0.5689324 | 0.016017616 | N1 |
| (1, 2) | -1.05039053 | -1.16930493 | -0.978599325 | -0.9805408 | -0.001941475 | N0 |
| (1, 4) | -1.48110723 | -1.64046989 | -1.372248634 | -1.3773052 | -0.005056566 | N0 |
| (1, 8) | -2.34538183 | -2.58969025 | -2.159547253 | -2.1779157 | -0.018368447 | N0 |
| (1, 16) | -4.07630697 | -4.51192436 | -3.734144491 | -3.7995017 | -0.065357209 | N0 |
| (0, -1) | -0.21650636 | -0.25000000 | -0.196824655 | -0.2111033 | -0.014278645 | N0 |
| (0, 1) | -0.21650636 | -0.25000000 | -0.196824655 | -0.2110773 | -0.014252645 | N0 |

The fragile point is $(1,-1)$. Any direct bound of $-0.3931058$ or better would change N1 to N0, requiring only about 0.000544 over the two-Kitaev comparison. For $K=-3,-4,-8$ an improved $R$ in the last formula would have to rise by the corresponding margin in the table, up to rounding, to erase the gain. At $K=0$ a prior spin bound of $-0.5689324$ would suffice.

At $K=2,4$ ignoring the converted Henry operator would misleadingly suggest gains over the three-Kitaev line. The converted reference reverses both. The main report also gives better combinations using the **new** AFHM witness, separate from this grading.

### LTI, SDP and related checks

* [Kull, Schuch, Dive and Navascués, Phys. Rev. X 14, 021008](https://doi.org/10.1103/PhysRevX.14.021008), [arXiv Fig. 9](https://arxiv.org/pdf/2212.03014). The 2D examples have square-lattice geometry, including when a region is triangular. Their frustrated chain does not give a 2D sample. The journal is Physical Review X.

* [Wang et al., PRX 14, 031006](https://arxiv.org/pdf/2310.05844), especially Figs. 8-12 and Appendix G, and [Wang et al., structured optimization, Table 12](https://arxiv.org/pdf/2604.01555) treat finite chains and square samples. A square $J_1,J_2$ torus has different coordination, shells and boundary status.

  I did not identify a separate Wang-Lin result with either target table under that attribution. I also checked [Lin and Lindsey's variational embedding](https://arxiv.org/pdf/1910.00560) for relevant spin numbers.

* [Baumgratz and Plenio, Table II](https://arxiv.org/pdf/1106.5275) develop moment relaxations with Heisenberg chain data. Xu et al. (arXiv 2606.03836) use Kagome explicitly, but the cited energy input for the gap comparison is Misguich-Bernu. A gap upper estimate cannot be inverted into that energy lower bound.

* The [honeycomb XY ordering paper](https://doi.org/10.1103/PhysRevB.107.064409) and [the later quantum XY preprint](https://hexagonmath.org/pdf/2612.01675v1) concern a common easy plane. Even the transverse-only point $(1,-1)$ here omits a **different** spin axis on each bond type. I found no applicable direct rigorous mixed KH TL energy table in those sources or the other searches.

These exclusions refer to numerical comparisons. The general methods are relevant precedent. The search cannot rule out a better application of a known method, a different analytic decomposition, a non-indexed proof or a later submission.
