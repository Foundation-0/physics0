# Prior art and energy conventions for the 3D suite

## Scope and units

Every energy in the tables below is **per spin** in the spin-half Hamiltonian
\(H=\sum_{\{i,j\}} J_{ij}\mathbf S_i\cdot\mathbf S_j\), each pair once, \(\mathbf S=\boldsymbol\sigma/2\), \(J_1=1\) or \(J_A=1\). A value for a Hamiltonian written with Pauli matrices alone would be four times as large in magnitude. No Pauli-unit benchmark is used below.

For a uniform single shell the energy per bond is the per-site energy divided by \(z/2\), respectively 3, 2, 3 and 6 for pyrochlore, hyperkagome, simple cubic and FCC. With multiple couplings we compare energy per spin at identical couplings. A mean over all bonds cannot identify the individual shell correlations.

The calibration covers the sources and versions linked below, their references and searches for cluster, SDP, RDM, Anderson, variational and numerical results for the four named graphs. It does not establish worldwide priority or exclude unpublished certificates. Parentheses on numerical values are retained as printed.

The precise meaning of numerical precision and extrapolation depends on the source. A finite-cluster minimum used in a proved covering inequality, a periodic finite-system energy, a variational expectation and an extrapolated estimate have different logical status. A finite-torus ED energy alone has no guaranteed direction relative to the infinite-volume energy.

## Rigorous methods and control values

[Anderson, Phys. Rev. 83, 1260 (1951)](https://doi.org/10.1103/PhysRev.83.1260) gives the local energy argument. The modern full-text presentation in [Kránitz and Penc, Secs. I-III and Table I][kp] spells out the star and tetrahedron cases.

The controls below follow by applying this argument here. Except where explicitly attributed, they are elementary evaluations, with no claim that Anderson printed these lattice-specific numbers.

| Control | Derivation and normalized lower bound |
|---|---|
| Pyrochlore tetrahedron | Local minimum −3/2 on six bonds. There are 1/2 tetrahedra per spin, giving −3/4 or **−1/4 per bond**. For breathing exchange this becomes −3(1+B)/8 with B = J_B. |
| Pyrochlore extra exchange j | Add independent two-spin minima for six second-neighbor bonds per site, each contributing −3j/4 for j ≥ 0 or j/4 for j < 0. The resulting references at j = −1/4, 1/10, 1/4 are −9/8, −6/5, −15/8. These deliberately elementary references are weaker than the published hourglass method. |
| Hyperkagome triangle | Local minimum −3/4 on three bonds, 2/3 triangles per spin, hence −1/2 or **−1/4 per bond**. |
| Simple cubic star | Six neighbors of maximum total spin 3 couple to the center for a local minimum −2. Each bond occurs twice, giving −1 at j = 0. |
| Simple cubic plaquette | Three elementary faces per site. Edge weights 1/4 and diagonal weights j in each face. Coupling opposite pairs to spin 1 or 0 gives the lower envelope min(−3/2 + 3j/2, −9j/2) per site. At j = 1/5, 1/4, 3/10, 1/2 the references are −6/5, −9/8, −27/20, −9/4. |
| FCC tetrahedron and octahedron | Six nearest-neighbor bonds per site. The tetrahedron minimum −3/2 is already normalized by the orbit average. The octahedron has three opposite pairs of spin at most 1 and minimum −3 on twelve bonds, giving −3/2 per site as well. |

The tetrahedron and triangle values also follow from \(2\sum_{i<j}S_i\cdot S_j=S_{\rm tot}^2-3n/4\). The proposed −3/8 per bond would correspond to different per-site values.

### Cluster and SDP literature

- [Kránitz, 2023 MSc thesis](https://www.szfki.hu/~penc/Pyrochlore_lower_bound_Kranitz.pdf), Sec. 2.1, Fig. 2.11 and the larger-motif calculations, precedes the [Kránitz-Penc paper](https://doi.org/10.1515/zna-2026-0009). The numerical comparisons below use the [full arXiv text][kp], particularly Table I, Eqs. (16), (64), (67)-(69), Fig. 4 and Appendix D.

- [Tarrach and Valentí](https://doi.org/10.1103/PhysRevB.41.9611) concern the 2D problem. [Barthel and Hübener](https://arxiv.org/abs/1106.4966), [Baumgratz and Plenio](https://arxiv.org/abs/1106.5275), [Kull, Schuch, Dive and Navascués](https://arxiv.org/abs/2212.03014) and [Wang et al.](https://doi.org/10.1103/PhysRevX.14.031006) provide relevant SDP, positivity and consistency methods.

- I did not identify a matching exact-rational 3D suite in these sources. Searches using the names Wittmann and Tarrataca did not establish a specific applicable energy bound. No value is attributed to either based on a name match.

- The present search varies two-body weights subject to symmetry-averaged local consistency. It does not implement the entire hierarchy of overlapping density matrices. The exact proof needs just one feasible decomposition and PSD test per inequality.

## Pyrochlore

| Source and location | Method and energy per site |
|---|---|
| [Kránitz and Penc, Table I and Eq. (16)][kp] | Rigorous star −1, tetrahedron −3/4, optimized hourglass **−9/16** at J′ = 3/8. |
| [Same, Sec. V and Appendix D][kp] | Authors' Anderson lower bounds with numerical cluster optimization. The 16-site cactus gives −0.560048(7), a different 16-site supertetrahedron −0.681155(0), the constrained 18-site crown −0.550158(2) and the unrestricted crown **−0.549832(8)**. The printed decimal centers are comparisons. The large eigenproblems have not been independently certified here. |
| [Same, Sec. IV A, Fig. 4, Table IV][kp] | Further-neighbor hourglass analytic spectra and optimized lower-bound curve. Our same-motif rational replays for j = −1/4, 1/10, 1/4 are −72955451/100000000, −3/5, −3/4. Those fractions come from this suite. Table V treats a different line with third-neighbor exchange. |
| [Same, Eq. (63)][kp] and [Schäfer et al., Table I and supplemental Table S1](https://arxiv.org/pdf/2210.07235) | A product of bare disjoint hexagons gives about −0.467. The optimized dressed-hexagon variational estimate is **−0.489472(8)**, with second-order numerical linked-cluster expansion −0.4917(5). |
| [Hagymási et al., abstract and Fig. 1](https://arxiv.org/pdf/2010.03563) | SU(2) DMRG with size and bond-dimension extrapolations, **−0.490(6)**. |
| [Astrakhantsev et al., Sec. III A and Table II](https://arxiv.org/pdf/2101.08787) | Isotropic limit. Many-variable VMC on 256 spins gives −0.4831(1). The infinite-volume fit gives −0.477(3). Both concern j = 0. The phase diagram also varies anisotropy and further-neighbor coupling. |
| [Pohle, Yamaji and Imada, Appendix B and Fig. 12](https://arxiv.org/pdf/2311.11561) | Variance and size extrapolations from optimized wavefunctions, **−0.4921(4)**. This is an estimate with two extrapolations. The Eq. (S32) label could not be confirmed; the same value is reported with the Appendix B / Fig. 12 extrapolation, so cite the location as Appendix B, Fig. 12 and supplement. |
| [Cheng and Li, Conclusions](https://arxiv.org/pdf/2509.13746) | Extrapolated nearest-neighbor and generalized RVB estimates −0.4827 and −0.4846, respectively. |
| [Ravi Chandra and Sahoo, Eq. (1), Fig. 2 and Table I](https://arxiv.org/pdf/1710.11316) | Breathing ED on finite [111] sections, with second tetrahedron exchange called J₂ in that paper. At equal coupling the 28- and 36-site energies are −0.482081 and −0.466971. Surfaces and the finite geometry preclude using this curve as a bulk upper bound. |
| [Iqbal et al., Sec. III](https://arxiv.org/pdf/1802.09546) | Pseudofermion FRG and classical phase analysis of competing exchanges. A flow instability or ordering vector provides no variational energy. |

For the three nonuniform breathing ratios and three nonzero further-neighbor ratios I did not verify matching numerical bulk variational energy tables. The report uses the computed ring-product upper bounds and marks missing comparisons. The nearest-neighbor values cannot be transferred to those six models. The uniform point is both B = 1 and j = 0.

## Hyperkagome

The conventional cubic 12-site coordinates are exactly [Parymuda, Krokhmalskii and Derzhko, Eq. (1)](https://arxiv.org/pdf/2507.20662) multiplied by four, reduced modulo four. Only the geometry is used from this ferromagnetic study. The Hamiltonian here is antiferromagnetic. The ideal exchange graph omits material-specific interactions.

| Source | Method and energy per site |
|---|---|
| [Lawler, Paramekanti, Kim and Balents, p. 3, uniform-state discussion](https://arxiv.org/pdf/0806.4395) | Gutzwiller-projected uniform state, VMC ≈ **−0.424**. |
| [Bergholtz, Läuchli and Moessner, Table I](https://arxiv.org/pdf/1010.1345) | Valence-bond crystal series, −0.375, −0.421875, −0.427979, **−0.430115** at the successive reported truncations. The last value is a perturbative estimate. |
| [Hutak et al., abstract and Sec. III](https://arxiv.org/pdf/2311.08210) | Entropy interpolation of a high-temperature series gives about **−0.441 to −0.435**. The finite 12-, 24-, 36-spin diagonalization estimates are −0.45374, −0.44633, −0.44510. |
| [Zhou et al.](https://doi.org/10.1103/PhysRevLett.101.197201) | Fermionic spinon proposal. No separately verified comparable variational energy used. |

The pyrochlore FRG calculation above and studies of rare-earth hyperkagome compounds with additional exchanges are excluded from the numerical hyperkagome comparison. I found no directly matching rational SDP lower benchmark beyond the triangle control in the checked material.

## Simple cubic

Use face diagonals only for J₂. [Farnell, Götze and Richter, Eq. (2), Fig. 5 and Sec. III B](https://arxiv.org/pdf/1606.00388) define \(p=z_2J_2/(z_1J_1)=2j\) for this lattice. Their BCC transition and energy data are excluded. The central values below are estimates, never verified upper bounds.

| j | p | Method and energy per site |
|---|---|---|
| 0 | 0 | Extrapolated coupled cluster (CCM) −0.9024. Sec. III B also compares the series −0.9021 and third-order spin-wave −0.9025 from [Oitmaa, Hamer and Zheng](https://doi.org/10.1103/PhysRevB.50.3877). |
| 1/5 | 0.4 | CCM ≈ −0.668 |
| 1/4 | 0.5 | CCM ≈ −0.622 |
| 3/10 | 0.6 | CCM ≈ −0.583 |
| 1/2 | 1 | CCM ≈ −0.655 |

The four nonzero entries are **plot readings**, rounded to 0.001, on the red extrapolated 4-10 curves in the main panel of Fig. 5. To reproduce the readings, use the PDF vector coordinates with the vertical ticks −0.95 and −0.55 at 4834.79 and 7029.93. The four sampled ordinates are about 6382.90, 6636.44, 6850.25 and 6454.57. At p = 0.6 this follows the striped branch.

The inset is a different lattice. Plot precision and the approximation itself limit these comparisons.

[Majumdar and Datta, Fig. 4](https://arxiv.org/pdf/0910.0638) use nonlinear spin waves with an extrapolation near the unstable region. [Kishi and Kubo](https://doi.org/10.1103/PhysRevB.43.10844) are the variational spin-wave reference discussed there. The transition ratio is not an energy. No exact-rational record comparison is inferred.

## FCC

[Schick et al., Eqs. (35)-(36) and Table I](https://arxiv.org/pdf/2206.12102) report spin-half AF1 and AF3 energies per site for the nearest-neighbor model. Self-consistent magnon calculations give −0.72425 and −0.72160. CCM gives **−0.7267(3)** and −0.7244(3), respectively.

The report takes the lower CCM central value for orientation. Neither method supplies the rigorous upper endpoint. No matching stronger certified lower benchmark or directly comparable thermodynamic VMC/DMRG energy was established by this search.

## Novelty decision

N0 denotes an elementary control or a known exact result, including the seven-site hourglass. N1 is provisional evidence of a rational, independently replayable improvement over the explicitly identified control for this parameter, subject to this search.

N1 is not a claim to have invented the method or proved global priority. No N2 is assigned. In particular the best uniform pyrochlore value in this package is weaker than the published numerical cactus and crown bounds. For the other models the literature search is insufficient to certify a record.

[kp]: https://arxiv.org/pdf/2601.07800
