# Sources and comparators

All energies are per spin for $H=\sum_{\langle ij\rangle}\mathbf S_i\cdot\mathbf S_j$, each bond once, $\mathbf S=\boldsymbol\sigma/2$. Searches were made on 1 January 2027.

## Repository sources

| Source | Pin | Used for |
|---|---|---|
| [physics0#44](https://github.com/Foundation-0/physics0/pull/44), `frustrated-3d-quantum-magnets-lti` | `1f7b44c9c0afa04e3af7d6f21241187da9d6ecff` (open) | Hamiltonian, lattice convention, bounds P10 and P12, exact upper endpoint |
| [physics0#47](https://github.com/Foundation-0/physics0/pull/47), `quantum_magnetism_exact_tightenings` | `da75ecc38829731d2c1ca7547361f7768e93a3f8` (merged) | Exact-arithmetic conventions. It has no pyrochlore bound |

## Published comparators

The main comparator is P. Kránitz and K. Penc, *Rigorous Anderson-type lower bounds on the ground-state energy of the pyrochlore Heisenberg antiferromagnet*, Z. Naturforsch. A 81(5), 373–393 (2026), [doi:10.1515/zna-2026-0009](https://doi.org/10.1515/zna-2026-0009), [arXiv:2601.07800](https://arxiv.org/abs/2601.07800).

**The papers below were not opened in this session**, because arXiv was not reachable. Values marked "via #44" are quoted from that study's source ledger, which gives section and table locations. A search excerpt of the Kránitz-Penc abstract confirms $-0.549832$, the nearest-neighbour model and unit exchange. The normalisation is also tested directly: this study's calculations reproduce their bonds-only cactus and crown values to every printed digit.

| Source | Value | Kind |
|---|---:|---|
| Kránitz and Penc, via #44 | $-0.560048(7)$ | 16-spin cactus, numerical |
| Kránitz and Penc, via #44 | $-0.550158(2)$ | Constrained 18-spin crown, numerical |
| Kránitz and Penc, via #44 | $-0.549832(8)$ | Unrestricted 18-spin crown, numerical |
| [Schäfer et al., arXiv:2210.07235](https://arxiv.org/abs/2210.07235), via #44 | $-0.489472(8)$ | Variational estimate |
| [Hagymási et al., arXiv:2010.03563](https://arxiv.org/abs/2010.03563), via #44 | $-0.490(6)$ | DMRG extrapolation |
| [arXiv:cond-mat/0108070](https://arxiv.org/abs/cond-mat/0108070), search excerpt | about $-0.517$ | 32-spin periodic cluster |

## Claims found but not checked

These appeared in a web search. Only the search summaries were seen. The documents, code and certificates were **not** opened, because this session could not access them, so their correctness and exact hypotheses are unknown.

| Claim | Value | Against $-0.5387135$ |
|---|---:|---|
| OpenRSI-Foundation/physics-commons issue 6183, "valid for every network of corner-sharing tetrahedra without short rings" | $-0.513117068$ | **Stronger by 0.0256 if valid for this lattice** |
| marcomarchesi/pyrochlore-bounds, several clusters with zero-sum four-body counterterms | $-0.539668116433$ | Weaker by 0.00095 |
| A. R. Pullagurla, Zenodo (2026), 18-site cluster with four-spin counterterms | $-0.545990$ | Weaker by 0.0073 |
| OpenRSI-Foundation/physics-commons issue 801, 20-site extended crown | $-0.547448$ | Weaker by 0.0087 |
| OpenRSI-Foundation/physics-commons issue 2497, 18-site crown | $-0.549606323766$ | Weaker by 0.0109 |

Three consequences follow.

- This study makes no claim to a record or to the idea of four-spin counterterms on an 18-spin cluster. That idea is publicly documented before this work. The method here was developed before these claims were found, but that does not give it priority.
- The 32-spin periodic cluster has an energy of $-0.5168588$ or lower, which is below $-0.513117$. So the strongest claim cannot hold on that cluster, whose periodic wrapping creates rings shorter than a hexagon. This is consistent with the "no short rings" condition in its title and does not refute it for the infinite lattice.
- The value in issue 2497 agrees with the numerical optimum found here for two-spin null terms, about $-0.549606$.

What this study adds is a compact exact certificate (59 kB) at $-0.5387135$, two unrelated checkers, a separate certificate for each layer of the ansatz, and an explanation of the gap between #44 and the published crown.
