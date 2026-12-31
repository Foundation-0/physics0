# Prior art: rigorous ground-state energy lower bounds for 2D spin-1/2 Heisenberg antiferromagnets

Literature check made 2026-12-30 (arXiv, Zenodo, GitHub, web search). Energies are per site. Convention: S = sigma/2, J1 = 1, H = sum J S_i . S_j, so a singlet bond is -3/4.

A paper that uses sigma_i . sigma_j has energies four times larger; every number below is in the S . S convention. TL means the thermodynamic limit.

Four kinds of number appear and must not be mixed up.

- **[E]** a lower bound with exact or rigorously error-controlled arithmetic (a proof, if the record is right).

- **[F]** a lower bound read off a floating-point SDP or diagonalisation (mathematically a bound, but not a verified certificate).

- **[V]/[approx]** a variational energy (an upper bound for the stated lattice) or an estimate or extrapolation (no bound).

- **[P]** a posted claim whose arithmetic was not independently replayed.

Novelty tags: **N0** = a stronger or equal bound exists in the search record. **N2** = strictly better than the sharpest bound found for the same object and parameter. Tags describe what this search found; they cannot prove that nothing else exists.

What was read: for the arXiv papers, the text of the PDF, searched for the quoted numbers; for Zenodo records and pull requests, only the public description. None of those third-party certificates was re-run.

## 1. Square lattice J1-J2, thermodynamic limit

### 1a. Certified bounds from a sign-problem paper

Goel's Zenodo records 25504226 (21 December 2026), 25563872 (23 December 2026) and 25774407 (30 December 2026) share the same six square rows. Equation (6) has the factor 1/4 on Pauli products. Table 1 gives e_And per spin in units of J1. Appendix A gives the weights.

An independent exact reconstruction from the published weights confirmed all four direction totals and all 126 positive leading principal minors at each of the six couplings.

| g | TL e_And (exact) | Source |
|---|---|---|
| 0.40 | -0.5714 | Zenodo 25504226/25563872/25774407, Table 1 |
| 0.50 | -0.5563 | same |
| 0.60 | -0.5453 | same |
| 0.65 | -0.5623 | same |
| 0.70 | -0.5922 | same |
| 1.00 | -0.7962 | same |

Remark 2 of version 3 (Zenodo 25774407) gives the line between the zero-coupling star and the 0.40 row, and the lines between tabulated points. For any finite system the energy is the infimum of affine functions of g, hence concave. This inequality survives the TL.

- At g = 1/4 the line gives (3/8)(-0.75) + (5/8)(-0.5714) = -0.638375.
- At g = 11/20 the midpoint of 0.50 and 0.60 gives (-0.5563 - 0.5453)/2 = -0.5508.

These are evaluations of published inequalities. Neither number appears as a separate row in Table 1.

### 1b. Other exact and numerical TL evidence

| Source | Value | Kind | Note |
|---|---|---|---|
| Zenodo 25023397 (Patel) | [-0.678874405, -0.666485499] at g=0 | E | Reflection positivity transfers the 6x6 result to the TL |
| Zenodo 25586773 (Goel), section 4.2 | -0.531764 at g = 300429/524288 | E | A different coupling from all five certified here |
| Zenodo 25526038 (Henry), Remark 5.3 | -0.541429 at g=1/2 | F | 12-site square cross, numerical diagonalisation |
| Zenodo 25750641 (Su) | -0.582992 at triangular j2=1/8 | E | A different problem (triangular with further-neighbour coupling) |
| Zenodo 25645573 (McBee) | [-0.4531, -0.375] kagome, 16 sites | E | Weaker than our kagome bound |
| Zenodo 25214331 (Marchesi), Table II | kagome rows -0.500000 to -0.457469 | F | Numerical; headline -0.539668 is 3D pyrochlore |
| Zenodo 24618645 (Pullagurla) | kagome -46453/100000 = -0.46453, 12 sites | E | Secondary kagome result; pyrochlore -0.54599 is a different lattice |

### 1c. Finite periodic lattices, floating-point SDP

Wang et al. 2024 (PhysRevX.14.031006, Table XIII) and Wang et al. 2026 (SciPost Phys. 21, 074, Table 12) give SDP lower bounds for the 10x10 periodic torus. Both include the Pauli factor 1/4 and use energy per spin. These are [F] bounds for one finite torus, not TL certificates.

| g | 2024 SDP (10x10) | 2026 SDP (10x10) | Our exact TL bound | Our bound vs 2026 SDP |
|---|---|---|---|---|
| 0.50 | -0.51462802 | -0.510813 | -0.5101344 | +0.0006786 tighter |
| 0.55 | -0.50930924 | -0.504854 | -0.5045335 | +0.0003205 tighter |
| 0.60 | -0.51136063 | -0.505984 | -0.5043906 | +0.0015934 tighter |
| 1.00 | -0.72475248 | -0.717637 | -0.7698361 | -0.0521991 weaker |

Our 16-site cluster embeds in every LxL torus with L >= 5, so each bound also holds on the 10x10 torus. The comparison is legitimate for that torus. A finite-torus SDP value is not a TL bound.

### 1d. Priority decision for the five positive couplings

| g | Our exact TL lower | Prior best exact TL | Gain | Tag |
|---|---|---|---|---|
| 1/4 | -0.5906016 | -0.638375 (Remark 2 interpolation) | +0.0477734 | N2 |
| 1/2 | -0.5101344 | -0.5563 (Table 1) | +0.0461656 | N2 |
| 11/20 | -0.5045335 | -0.5508 (Remark 2 interpolation) | +0.0462665 | N2 |
| 3/5 | -0.5043906 | -0.5453 (Table 1) | +0.0409094 | N2 |
| 1 | -0.7698361 | -0.7962 (Table 1) | +0.0263639 | N2 |

At g = 1/4, combining the Patel zero-coupling record (Zenodo 25023397) with the 0.40 row gives -0.611702901875, still weaker than our -0.5906016 by 0.021101301875. No equal or tighter exact or numerical TL result for these five couplings was located.

At g = 1/4 and g = 11/20 no separately tabulated prior row was found; the comparison uses published interpolation lines.

### 1e. Square at J2 = 0

| Lower bound (TL) | Source | Kind |
|---|---|---|
| -0.678874405 | Zenodo 25023397 | E |
| -0.6735290 | posted PR, 30 December 2026 | P |
| -0.6735306 | posted PR, 29 December 2026 | P |
| -0.673596411 | posted PR, 23 December 2026 | P |
| -3/4 | Anderson 1951, 5-site star | E |

Our bound -0.6943678 is weaker than all of these. Tag: N0. QMC estimate: approximately -0.669441857(7).

## 2. Triangular lattice

| Lower bound (TL) | Source | Kind |
|---|---|---|
| -0.568440 | posted PR, 27 December 2026 | P |
| -0.568445 | posted PR, 26 December 2026 | P |
| -0.584281 | Zenodo 25027064 (Patel), 18-site patch | E |
| -0.5967 | Zenodo 25643657 (McBee), 13-site star | E |
| -0.631966 = (2 sqrt(5) - 7)/4 | Zenodo 25526038, 7-site wheel | E |

Our bound -0.5835900 is stronger than the archival Zenodo records -0.584281 (by 0.000691) and -0.5967 (by 0.01311), but weaker than the posted claims -0.568440 and -0.568445 (by 0.015150). The posted arithmetic was not independently replayed.

Conservatively tagged N0 because stronger posted claims exist. Reference estimate: approximately -0.5513.

## 3. Kagome lattice

All kagome rows refer to nearest-neighbour spin 1/2 with J = 1, N = 3L^2, 6L^2 undirected bonds, energy per site.

| Lower bound (TL) | Source | Kind |
|---|---|---|
| -0.446080 | posted PR, 27 December 2026 | P |
| -0.446095 | posted PR, 25 December 2026 | P |
| -0.449032265 | posted PR, 23 December 2026 | P |
| -0.45188 | Zenodo 25721159, 19-site cluster | E |
| -0.4531 | Zenodo 25645573, 16-site cluster | E |
| -0.452310 | Zenodo 25025685, 19-site cluster | E |
| -0.452432 | Zenodo 25262294, clusters up to 21 sites | E (description) |
| -0.4644522 | our auxiliary `kagome_aux_star12` | E (this work) |
| -0.46453 | Zenodo 24618645, 12 sites | E |
| -0.4669 | Zenodo 25526038, 12-site star | E |
| -0.454976 | Misguich and Bernu, PRB 71, 014417 (2005), 24 sites | F |
| -0.475194 | arXiv 2602.12998, 29-site cluster | F |
| -1/2 | triangle Anderson bound | E |

Our best kagome bound -0.4577195 is weaker than Zenodo 25721159 (-0.45188, by 0.0058395) and the strongest posted claim (-0.446080, by 0.0116395). Tag: N0. The conclusion holds without relying on the postings. DMRG estimate: approximately -0.4386(5).

## 4. Chains

Majumdar-Ghosh (J2 = 1/2): e0 = -3/8 exactly, by the classical 3-site argument, attained by alternating singlets. Our certificate proves e0 >= -3/8, which is equality. Tag: N0.

Nearest-neighbour chain (J2 = 0): e0 = 1/4 - ln 2 = -0.4431472 exactly (Bethe, Hulthen). Our bound -0.4473968 is weaker by about 0.00425. Tag: N0.

## 5. Method lineage

Cluster lower bounds: Anderson 1951; Tarrach-Valenti 1990; optimised cluster couplings credited to Nishimori and Ozeki; decomposition bounds for finite spin systems: Barwinkel, Schmidt, Schnack (cond-mat/0210458). SDP duals of the same idea: Barthel-Hubener, Kull et al.

Zero-sum multi-spin counterterms with exact arithmetic are already used for pyrochlore (Zenodo 24618645, 18 sites), kagome and triangular lattices. The method used here is not new. What appears to be new is the set of J1-J2 certificates on the square lattice at the five positive couplings.

## 6. Summary table

| Object | This work (exact) | Sharpest found | Difference | Tag |
|---|---|---|---|---|
| square, J2=0 | -0.6943678 | -0.678874405 (Zenodo 25023397) | 0.015493395 weaker | N0 |
| square, J2=1/4 | -0.5906016 | -0.638375 (Remark 2 interp.) | 0.0477734 tighter | N2 |
| square, J2=1/2 | -0.5101344 | -0.5563 (Table 1) | 0.0461656 tighter | N2 |
| square, J2=11/20 | -0.5045335 | -0.5508 (Remark 2 interp.) | 0.0462665 tighter | N2 |
| square, J2=3/5 | -0.5043906 | -0.5453 (Table 1) | 0.0409094 tighter | N2 |
| square, J2=1 | -0.7698361 | -0.7962 (Table 1) | 0.0263639 tighter | N2 |
| kagome | -0.4577195 | -0.45188 (Zenodo 25721159) | 0.0058395 weaker | N0 |
| triangular | -0.5835900 | -0.568440 (posted) | 0.015150 weaker | N0 |
| chain, J2=0 | -0.4473968 | -0.4431472 (exact) | 0.0042496 weaker | N0 |
| chain, J2=1/2 | -3/8 | -3/8 (exact) | equal | N0 |
