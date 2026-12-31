# Exact-rational cluster bounds for four three-dimensional quantum magnets

## Findings

The uniform pyrochlore lower bound reaches **-14059891/25000000 (-0.562396) per spin**. This improves the analytic seven-site result by 2609/25000000 (0.000104). The published 18-site crown remains stronger. The largest absolute gain over the corresponding elementary control among the highlighted examples is on FCC, where the centered 13-site cluster improves the tetrahedron value by 312499/500000 (0.624998).

| Problem | Best ID | Certified interval per spin | U − L |
|---|---|---|---|
| Uniform pyrochlore | P12 | -14059891/25000000 (-0.562396) to -370581/793316 (-0.467129) | 472352872139/4958225000000 (0.095267) |
| Hyperkagome | H13 | -464379/1000000 (-0.464379) to -3/8 (-0.375000) | 89379/1000000 (0.089379) |
| Simple cubic j = 1/4 | S25 | -35223659/50000000 (-0.704473) to -1011/2312 (-0.437284) | 3860887451/14450000000 (0.267189) |
| FCC | F13 | -437501/500000 (-0.875002) to -1483/2738 (-0.541636) | 228188869/684500000 (0.333366) |

All 24 certificate files together contain **40 independent lower-bound proofs**. They cover 455 blocks, 15737 pivots including 32 zeros, and a maximum block dimension of 142. The combined JSON payload is **144,023 bytes**.

All endpoints and all differences between proved endpoints use exact rational arithmetic. Parentheses in the tables here give decimals rounded to six places. For use as an inequality always use the fraction, since rounding can move either endpoint inward.

**Priority is unresolved.** The suite has 7 N0 controls and 17 provisional N1 results. No N2 or first-ever claim is made. The [source ledger](PRIOR_ART_3D_MAGNETS.md) gives the numerical and analytic context. Energy bounds alone cannot decide whether any of these ground states is a spin liquid, a crystal or magnetically ordered.

## Per-certificate ledger

All rows use spin 1/2 and count an unordered bond once. P denotes uniform pyrochlore, B breathing pyrochlore with J_A = 1, J pyrochlore with second neighbors, H hyperkagome, S simple cubic with face diagonals and F FCC.

Here j = J₂/J₁ and J₁ = 1. Uniform P also covers B = 1 and j = 0. S00 is j = 0. Numeric suffixes in the P, H and F series give site counts. S04 and S08 are the four- and eight-site controls at j = 1/4. Other S suffixes give 100j.

| ID | Tag | Model | Motif | Lower L | Upper U | L − Anderson |
|---|---|---|---|---|---|---|
| [P04](certificates/P04.json) | N0 | uniform | tet | -3/4 (-0.750000) | -370581/793316 (-0.467129) | 0 (0.000000) |
| [P07](certificates/P07.json) | N0 | uniform | hour | -9/16 (-0.562500) | -370581/793316 (-0.467129) | 3/16 (0.187500) |
| [P10](certificates/P10.json) | N1 | uniform | tree | -56241679/100000000 (-0.562417) | -370581/793316 (-0.467129) | 18758321/100000000 (0.187583) |
| [P12](certificates/P12.json) | N1 | uniform | hex012 | -14059891/25000000 (-0.562396) | -370581/793316 (-0.467129) | 4690109/25000000 (0.187604) |
| [B02](certificates/B02.json) | N1 | B = 1/5 | tree | -38795787/100000000 (-0.387958) | -12933999/34299220 (-0.377093) | 6204213/100000000 (0.062042) |
| [B05](certificates/B05.json) | N1 | B = 1/2 | tree | -5476177/12500000 (-0.438094) | -8465277/21646544 (-0.391068) | 1555073/12500000 (0.124406) |
| [B08](certificates/B08.json) | N1 | B = 4/5 | tree | -25415199/50000000 (-0.508304) | -19312803/45244280 (-0.426856) | 8334801/50000000 (0.166696) |
| [Jm25](certificates/Jm25.json) | N1 | j = -1/4 | tree | -70973579/100000000 (-0.709736) | -17725005/34032016 (-0.520833) | 41526421/100000000 (0.415264) |
| [J10](certificates/J10.json) | N1 | j = 1/10 | tree | -28851753/50000000 (-0.577035) | -39589409/88632040 (-0.446672) | 31148247/50000000 (0.622965) |
| [J25](certificates/J25.json) | N1 | j = 1/4 | tree | -67249947/100000000 (-0.672499) | -19113/45776 (-0.417533) | 120250053/100000000 (1.202501) |
| [H03](certificates/H03.json) | N0 | uniform | tri | -1/2 (-0.500000) | -3/8 (-0.375000) | 0 (0.000000) |
| [H09](certificates/H09.json) | N1 | uniform | wind | -47300401/100000000 (-0.473004) | -3/8 (-0.375000) | 2699599/100000000 (0.026996) |
| [H13](certificates/H13.json) | N1 | uniform | branch | -464379/1000000 (-0.464379) | -3/8 (-0.375000) | 35621/1000000 (0.035621) |
| [S00](certificates/S00.json) | N0 | uniform | star | -1 (-1.000000) | -31623/40804 (-0.774998) | 0 (0.000000) |
| [S04](certificates/S04.json) | N0 | j = 1/4 | square | -9/8 (-1.125000) | -1011/2312 (-0.437284) | 0 (0.000000) |
| [S08](certificates/S08.json) | N1 | j = 1/4 | cube | -46233641/50000000 (-0.924673) | -1011/2312 (-0.437284) | 10016359/50000000 (0.200327) |
| [S20](certificates/S20.json) | N1 | j = 1/5 | twins | -71697449/100000000 (-0.716974) | -259/520 (-0.498077) | 48302551/100000000 (0.483026) |
| [S25](certificates/S25.json) | N1 | j = 1/4 | twins | -35223659/50000000 (-0.704473) | -1011/2312 (-0.437284) | 21026341/50000000 (0.420527) |
| [S30](certificates/S30.json) | N1 | j = 3/10 | twins | -222481/312500 (-0.711939) | -3079/6760 (-0.455473) | 99697/156250 (0.638061) |
| [S50](certificates/S50.json) | N1 | j = 1/2 | twins | -84464921/100000000 (-0.844649) | -1483/2738 (-0.541636) | 140535079/100000000 (1.405351) |
| [F04](certificates/F04.json) | N0 | uniform | tet | -3/2 (-1.500000) | -1483/2738 (-0.541636) | 0 (0.000000) |
| [F06](certificates/F06.json) | N0 | uniform | oct | -3/2 (-1.500000) | -1483/2738 (-0.541636) | 0 (0.000000) |
| [F10](certificates/F10.json) | N1 | uniform | pyr | -104162147/100000000 (-1.041621) | -1483/2738 (-0.541636) | 45837853/100000000 (0.458379) |
| [F13](certificates/F13.json) | N1 | uniform | shell | -437501/500000 (-0.875002) | -1483/2738 (-0.541636) | 312499/500000 (0.624998) |

N0 includes the known analytic hourglass even though it is stronger than the tetrahedron. N1 indicates an exact rational replay that improves the elementary reference, without a verified prior rational package for that case in the search. For J rows the reference combines a tetrahedron with independent second-neighbor bonds.

This elementary J reference is deliberately weak, so the large L − Anderson entries for J10 and J25 overstate the progress; the informative comparison for all B and J rows is the same-suite hourglass replay in the "Also verified" table below (gains between 0.000105 and 0.077501 per spin).

Kránitz and Penc print optimized further-neighbor values only on the J₂ = J₃b line, which is a different Hamiltonian. For S rows it is the six-arm star at zero and the weighted face at positive j. Stronger Anderson constructions can exist. The [ledger](PRIOR_ART_3D_MAGNETS.md) derives each one.

In spin units both the pyrochlore tetrahedron and hyperkagome triangle have energy **−1/4 per bond**. Dividing their local minima by the number of sites in the isolated motif would instead give a different normalization.

### Motif key

- Pyrochlore uses one tetrahedron (`tet`), two sharing a vertex (`hour`), or a central tetrahedron with two neighbors on distinct corners (`tree`). The 12-site loop is `hex012`.

- Hyperkagome uses a triangle (`tri`), one triangle with three neighbors (`wind`), or two sharing a vertex with four further triangles (`branch`). The decagon is `loop`. Adding one triangle on each of two opposite edges gives `loop05`.

- Simple cubic uses a square, star, cube, 3 × 2 × 2 double cube (`box`), and the union of two six-arm stars at adjacent centers (`twins`).

- FCC uses a tetrahedron, octahedron (`oct`), subdivided tetrahedron (`pyr`), the even-parity sites of a 4 × 3 × 2 box (`prism`) and a center with its full cuboctahedral neighbor shell (`shell`).

### Gains over smaller or competing clusters

| New | Reference | Gain per spin |
|---|---|---|
| P10 | P07 | 8321/100000000 (0.000083) |
| P12 | P10 | 423/20000000 (0.000021) |
| P12 | P07 | 2609/25000000 (0.000104) |
| H13 | H09 | 862501/100000000 (0.008625) |
| S25 | S08 | 5504991/25000000 (0.220200) |
| F13 | F10 | 16661947/100000000 (0.166619) |

Each row below is another complete proof of the same physical problem in the indicated file. Each competes independently with the primary result. Their energies are never added. In particular, the two hyperkagome rings are **weaker than the triangle**. Their extra sites do not compensate for the loss of shared triangles. At j = 0 a simple-cubic star beats the cube and double cube.

| ID | Also verified | Other lower R | L − R |
|---|---|---|---|
| B02 | hour | -3880627/10000000 (-0.388063) | 10483/100000000 (0.000105) |
| B05 | hour | -43861881/100000000 (-0.438619) | 10493/20000000 (0.000525) |
| B08 | hour | -50860193/100000000 (-0.508602) | 5959/20000000 (0.000298) |
| Jm25 | hour | -72955451/100000000 (-0.729555) | 123867/6250000 (0.019819) |
| J10 | hour | -3/5 (-0.600000) | 1148247/50000000 (0.022965) |
| J25 | hour | -3/4 (-0.750000) | 7750053/100000000 (0.077501) |
| H09 | loop | -1411077/1562500 (-0.903089) | 43008527/100000000 (0.430085) |
| H13 | loop05 | -561099/1000000 (-0.561099) | 1209/12500 (0.096720) |
| S00 | cube | -24100447/20000000 (-1.205022) | 4100447/20000000 (0.205022) |
| S00 | box | -54193497/50000000 (-1.083870) | 4193497/50000000 (0.083870) |
| S20 | cube | -19322941/20000000 (-0.966147) | 3114657/12500000 (0.249173) |
| S25 | box | -638793/800000 (-0.798491) | 9401807/100000000 (0.094018) |
| S30 | cube | -9/10 (-0.900000) | 58769/312500 (0.188061) |
| S50 | cube | -1 (-1.000000) | 15535079/100000000 (0.155351) |
| S50 | box | -4232443/5000000 (-0.846489) | 183939/100000000 (0.001839) |
| F13 | prism | -200149/200000 (-1.000745) | 125743/1000000 (0.125743) |

The uniform 12-site pyrochlore ring is short of the published 16-site cactus center by 58691/25000000 (0.002348) and the 18-site crown center by 314091/25000000 (0.012564). These differences use the reported decimal centers of [Kránitz and Penc, Eqs. (64), (68)](https://arxiv.org/pdf/2601.07800).

The 12-site construction fills three successive edges of an actual hexagon with tetrahedra. The other three edges close the ring. It does not contain all six tetrahedra of the 18-site motif.

## Numerical comparisons

Each difference C − L subtracts the certified lower bound from a reported central decimal or rounded graph reading in the same units. Their physical precision is limited by the underlying methods. None enters a certificate.

[Source locations, uncertainties and plot extraction](PRIOR_ART_3D_MAGNETS.md) distinguish measured variational energies from fits, linked-cluster series, entropy estimates and coupled cluster (CCM). C is not a certified upper endpoint.

No comparable bulk point value was verified for B02, B05, B08, Jm25, J10 or J25. For those six the first table gives independently proved trial energies.

| ID | Reference | Printed or read center C | C − L |
|---|---|---|---|
| P04 | Schäfer variational | -0.489472 | 16283/62500 (0.260528) |
| P04 | Hagymási DMRG | -0.490 | 13/50 (0.260000) |
| P04 | Pohle extrapolated mVMC | -0.4921 | 2579/10000 (0.257900) |
| P04 | Astrakhantsev mVMC fit | -0.477 | 273/1000 (0.273000) |
| P04 | Cheng-Li generalized RVB | -0.4846 | 1327/5000 (0.265400) |
| P07 | Schäfer variational | -0.489472 | 18257/250000 (0.073028) |
| P07 | Hagymási DMRG | -0.490 | 29/400 (0.072500) |
| P07 | Pohle extrapolated mVMC | -0.4921 | 44/625 (0.070400) |
| P07 | Astrakhantsev mVMC fit | -0.477 | 171/2000 (0.085500) |
| P07 | Cheng-Li generalized RVB | -0.4846 | 779/10000 (0.077900) |
| P10 | Schäfer variational | -0.489472 | 7294479/100000000 (0.072945) |
| P10 | Hagymási DMRG | -0.490 | 7241679/100000000 (0.072417) |
| P10 | Pohle extrapolated mVMC | -0.4921 | 7031679/100000000 (0.070317) |
| P10 | Astrakhantsev mVMC fit | -0.477 | 8541679/100000000 (0.085417) |
| P10 | Cheng-Li generalized RVB | -0.4846 | 7781679/100000000 (0.077817) |
| P12 | Schäfer variational | -0.489472 | 1823091/25000000 (0.072924) |
| P12 | Hagymási DMRG | -0.490 | 1809891/25000000 (0.072396) |
| P12 | Pohle extrapolated mVMC | -0.4921 | 1757391/25000000 (0.070296) |
| P12 | Astrakhantsev mVMC fit | -0.477 | 2134891/25000000 (0.085396) |
| P12 | Cheng-Li generalized RVB | -0.4846 | 1944891/25000000 (0.077796) |
| H03 | Lawler VMC | -0.424 | 19/250 (0.076000) |
| H03 | Bergholtz series | -0.430115 | 13977/200000 (0.069885) |
| H03 | Hutak lower end | -0.441 | 59/1000 (0.059000) |
| H03 | Hutak upper end | -0.435 | 13/200 (0.065000) |
| H09 | Lawler VMC | -0.424 | 4900401/100000000 (0.049004) |
| H09 | Bergholtz series | -0.430115 | 4288901/100000000 (0.042889) |
| H09 | Hutak lower end | -0.441 | 3200401/100000000 (0.032004) |
| H09 | Hutak upper end | -0.435 | 3800401/100000000 (0.038004) |
| H13 | Lawler VMC | -0.424 | 40379/1000000 (0.040379) |
| H13 | Bergholtz series | -0.430115 | 4283/125000 (0.034264) |
| H13 | Hutak lower end | -0.441 | 23379/1000000 (0.023379) |
| H13 | Hutak upper end | -0.435 | 29379/1000000 (0.029379) |
| S00 | Farnell CCM | -0.9024 | 61/625 (0.097600) |
| S04 | Farnell CCM, plot | -0.622 | 503/1000 (0.503000) |
| S08 | Farnell CCM, plot | -0.622 | 15133641/50000000 (0.302673) |
| S20 | Farnell CCM, plot | -0.668 | 4897449/100000000 (0.048974) |
| S25 | Farnell CCM, plot | -0.622 | 4123659/50000000 (0.082473) |
| S30 | Farnell CCM, plot | -0.583 | 80587/625000 (0.128939) |
| S50 | Farnell CCM, plot | -0.655 | 18964921/100000000 (0.189649) |
| F04 | Schick AF1 CCM | -0.7267 | 7733/10000 (0.773300) |
| F06 | Schick AF1 CCM | -0.7267 | 7733/10000 (0.773300) |
| F10 | Schick AF1 CCM | -0.7267 | 31492147/100000000 (0.314921) |
| F13 | Schick AF1 CCM | -0.7267 | 74151/500000 (0.148302) |

## Why the bounds apply to the infinite model

### Geometry and weights

Use integer Cartesian coordinates and translations by the side of a conventional cubic cell. Write T for the four triples 000, 011, 101 and 110. FCC uses T modulo 2, pyrochlore uses 2T + T modulo 4 (all 16 sums), simple cubic uses the origin modulo 1, and hyperkagome uses the twelve sites in the [coordinate reference](https://arxiv.org/pdf/2507.20662).

Squared NN distances are 2 except on simple cubic, where the value is 1. Squared J₂ distances are 6 on pyrochlore and 2 on simple cubic. A pyrochlore A edge stays inside the same even-origin box of side 2. The other NN edges are B. Coordination is checked from distances at every basis site, including the zero-coupling shell.

| Lattice | Conventional cells | Spins | Bonds tested including inactive shells | Images per cell |
|---|---|---|---|---|
| Pyrochlore | 4³ | 1024 | 1536 A, 1536 B, 6144 J₂ | 192, or 96 for breathing |
| Hyperkagome | 4³ | 768 | 1536 | 24 |
| Simple cubic | 6³ | 216 | 648 NN, 1296 J₂ | 48 |
| FCC | 6³ | 864 | 5184 | 192 |

For each motif K the verifier enumerates signed axis permutations and basis shifts preserving the crystal, with exchange type preserved for breathing. If the cell has b spins and g such maps, each image has positive multiplier b/g.

For every unordered infinite bond, the verifier accumulates the coefficients in these images modulo cell translations while retaining the **full displacement**. This equals the independently enumerated target coupling. It also expands these sums at every periodic translation and compares every pair with an independent minimum-image distance scan.

Consequently the translation sum of (b/g)K over all images is H, with exactly one effective K per spin. Signed edge coefficients inside K are permitted. A local inequality K ≥ L I gives H/N ≥ L on compatible large tori and in the bulk limit, because open boundaries change only a vanishing fraction of finite-range terms.

### Search and PSD proof

The optimization is a restricted dual of a local consistency relaxation. Maximize L over edge weights subject to the covering equations and K − L I positive semidefinite. Equivalent edges can exchange weight because one may average over lattice symmetries as well as translations.

Only pair terms are varied. No full hierarchy of locally consistent many-site reduced density matrices is solved. The optional CPU search uses spectra of linear combinations of basis operators and adds the linear constraints from low-energy eigenvectors to a SciPy linear program.

Orbit weights are rounded and the covering equalities repaired exactly. Search tolerances and approximate eigenvectors supply no part of the proof. No proof of optimality of the weight choices is intended.

The verifier rebuilds 4 Sᵢ·Sⱼ with diagonal +1 on equal bits, −1 on opposite bits and exchange amplitude 2 on opposite bits. This is 2 Swap − I and commutes with global SU(2). Each spin multiplet contains the minimal absolute magnetization, so checking all states with floor(n/2) up spins suffices even for signed couplings.

The seven-spin matrix represents a 128-state system through a 35-state sector. Commuting site involutions and, for even n, bit complement yield integer character columns. Disjoint supports across configuration orbits and explicit local Gram checks give positive diagonal PᵀP.

Additional involutions can split a block when they permute its columns with signs. Each replacement pair has disjoint support and equal norms before taking the sum and difference. Full dimensions, symmetry, and the residual of every transformed column are checked.

Each proof regenerates every LDLᵀ entry. With positive common denominator m, the current integer matrix A represents the active Schur complement A/(m d), starting at d = 1. A positive pivot p gives the true diagonal p/(m d) and lower multipliers Aᵢₖ/p. Every trailing entry is reconstructed by exact division of (p Aᵢⱼ − Aᵢₖ Aₖⱼ) by d, then d becomes p.

This entrywise identity is the rank-one LDLᵀ update in reverse as well. At a zero pivot the remaining row must vanish and the unit column is used. A negative pivot, remainder or off-block residual fails. Thus the tested factorization is for Pᵀ(K − L I)P including the column norms.

Instead of storing large dense fractions, a block records explicit sample L and D entries when present, dimensions, nullity, a digest of the integer columns and a digest of every integer pivot row in order. PSD follows from the replayed arithmetic even without digest security.

### Independent upper endpoints

- Pyrochlore uses a periodic 8 × 8 × 12 coordinate box containing 32 disjoint hexagons. Exact set coverage is checked modulo these periods. The trial has 20 integer amplitudes per ring in increasing order of six-bit masks of weight three.

- Spin reversal changes their sign. Fixed magnetization and this reversal give zero one-point functions. The verifier computes every intra-ring exchange, including J₂ chords when present. Inter-ring expectations vanish. The construction follows the bare-hexagon strategy of [Schäfer et al.](https://arxiv.org/pdf/2210.07235) with our own integer states. It omits their dressing.

- Hyperkagome uses a periodic nearest-neighbor singlet matching. Simple cubic and FCC use periodically matched dimers with amplitudes 1 and −t in the two antiparallel configurations, oriented by Néel, stripe or type-I order.

- The internal expectation is −1/4 − t/(1+t²), and the moment has magnitude (1−t²)/(2(1+t²)). The checker confirms the involution, geometry and periodic signs and sums all inter-dimer terms by factorization. These are trial states of the infinite crystal.

- Every lower endpoint is compared to its trial endpoint exactly. This is a useful independent consistency test. The covering and PSD proofs are essential because a sandwich alone cannot rule out every systematic error.

## Reproduction and limits

Run from this directory with system Python 3.10 or newer. The recorded runs used system Python 3.14.8 with GPU visibility disabled. Neither checker imports a third-party package.

The manifest covers the README, this report, the prior-art ledger, all JSON certificates, the builder, the rational recipes, both checkers, the report generator, the replay program and the receipt. A local checksum list detects changes against the supplied manifest and does not authenticate its publisher.

```sh
export CUDA_VISIBLE_DEVICES=""
sha256sum -c SHA256SUMS
python3 -I -B verify_3d_magnets.py
python3 -I -B mutate_3d_magnets.py
python3 -I -B replay_3d_magnets.py
```

[R4.json](R4.json) records exit codes, stderr lengths, stdout hashes and the parsed canonical output. The replay program compares raw stdout bytes separately for each program under isolated, optimized and warnings-as-errors modes.

The mutation suite targets parser and integrity boundaries separately from semantic verification. In particular, it changes actual basis columns at the Gram gate and raises 17 shifts by 1/1000000, including exactly saturated controls. The 688 distinct tests must all fail at the specified gates. Successful mutations cannot be excused as rounding.

For a deterministic rebuild, run `python3 -I -B generate_3d_magnets.py` using the included [rational weights](recipes.json). To repeat the optional floating search in a separate working copy, run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -I -B generate_3d_magnets.py --search` with NumPy and SciPy installed.

This overwrites the recipes and numerical results may vary. Regenerate certificates, regenerate this report with `python3 -I -B report_3d_magnets.py` and use `python3 -I -B replay_3d_magnets.py --seal` only when intentionally replacing the evidence. The default replay is read-only.
