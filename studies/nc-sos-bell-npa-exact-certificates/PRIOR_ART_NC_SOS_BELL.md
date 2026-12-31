# Prior-art ledger: exact-rational NC-SOS / NPA certificates

This ledger records the literature check behind the novelty tag of every certificate in this
study. The check used public papers, publication records and full-text search. Anything that
could not be read in primary text is marked UNCONFIRMED.

"Arithmetic type" means how a published bound was obtained: analytic (a closed-form proof),
float-SDP (floating-point SDP output), exact-rational (a published rational certificate), or
rigorous-interval (an interval-arithmetic enclosure).

Tagging policy: `N0` is the default. `N1_provisional` is used only when the published NPA bound
at that level is float-only and no exact certificate was found. `N2_provisional` is used only if
the best published exact or verified bound is strictly beaten. No certificate in this study
qualifies for N2.

## 1. Decision for this release

All 24 certificates are tagged `N0`: A01-A12, B01-B09 and C01-C03.

The decisive prior art for the CGLMP family is Ioannou and Rosset, *Noncommutative polynomial
optimization under symmetry* (https://arxiv.org/abs/2112.10803), public since December 2021 and
revised June 2022.

It gives exact analytic SOS results in the unrestricted Bell algebra for three and four
outcomes, in sections VII-VIII. Here d counts outputs. The upper bounds apply without a local
dimension cap. No refereed journal version was established.

The IQOQI open-problem review
(https://oqp.iqoqi.oeaw.ac.at/the-power-of-cglmp-inequalities) also describes this partial
resolution.

Rational-only question: no earlier public all-rational, near-optimal Gram certificate with a
rational bound and a Gaussian-rational realizing lower witness was located for these instances,
and no priority was established for the rational Gram data alone.

A symbolic computation over algebraic numbers may be exact and use no floating point while still
requiring irrational coefficients. No advantage in bound quality or new general certification
method is demonstrated.

## 2. Comparing the actual CGLMP problems

The original CGLMP paper, Eqs. (5)-(6) (https://arxiv.org/pdf/quant-ph/0106024#page=2), gives a
convenient normalization with local maximum 2. After shifting input indices to 0,1, the four
residues modulo d are:

$$A_0-B_0,\qquad B_0-A_1-1,\qquad A_1-B_1,\qquad B_1-A_0.$$

These are differences of outcome labels. Score each residue t in 0 through d-1 by
1 - 2t/(d-1) and add the four expected scores. Pairing t with d-1-t recovers the usual positive
and negative terms. An odd central residue has weight zero. The checker expands each event with
the last outcome eliminated by completeness. All coefficients agree with B04-B07.

The two joint-input swaps x -> 1-x, y -> 1-y take the displayed projector expressions in
Ioannou-Rosset, Eqs. (149) and (155) (https://arxiv.org/pdf/2112.10803#page=18), to this
convention. In particular, their single-setting penalties on A1 and B0 become those on A0 and
B1.

The generating list in Eq. (140) (https://arxiv.org/pdf/2112.10803#page=15) consists of the
identity, individual retained projectors and all cross-party products. Its size is
(1 + 2(d-1))^2. It therefore has the same 25 or 49 words, up to labeling, as B04 or B06.

Level 2 adds the ordered same-party, different-setting products. A permutation followed by zero
extension gives a PSD Gram matrix on that larger list with exactly the same polynomial. This
establishes prior exact level-2 feasibility even though the earlier authors used 1+AB. The
matching lower strategies force the same optimum at both levels.

| ID | Basis | Submitted U, exact decimal | Prior result | Tag |
|---|---:|---:|---|---|
| B04_CGLMP3_L1AB | 25 | 2.914854216012710 | Algebraic optimal SOS | N0 |
| B05_CGLMP3_L2 | 41 | 2.914854215612620 | Same SOS extends by 16 words | N0 |
| B06_CGLMP4_L1AB | 49 | 2.972698267223650 | Algebraic optimal SOS | N0 |
| B07_CGLMP4_L2 | 85 | 2.972698267598940 | Same SOS extends by 36 words | N0 |

Three outputs: the optimal value is 1 + sqrt(11/3). Section VIII.B, Eqs. (150)-(154), exhibits
the nonzero blocks, their factors and the SOS. The independent check compares each rational
endpoint by signed squaring. Both U values strictly exceed the optimum.

Four outputs: section VIII.C, Table VI (https://arxiv.org/pdf/2112.10803#page=19), reports the
exact construction and sends the reader to the NPOsym supplement
(https://github.com/marieio/NPOsym) for the matrices. The article and repository listing were
checked, not a replay of that Mathematica computation.

The published value was independently evaluated with rational intervals. For the fifth real
root g in increasing order of

$$g^8-8g^7+12g^6+24g^5-34g^4-24g^3+12g^2+8g+1=0,$$

Eqs. (137)-(138) give

$$3\mu_4=-g^7+7g^6-4g^5-37g^4+17g^3+51g^2-8g-9.$$

The checker certifies eight disjoint sign changes, bisects the fifth interval (0.73, 0.74)
90 times and applies interval Horner arithmetic. It obtains
2.9726982671022438 < mu_4 < 2.9726982671022439, strictly between L and U for each file.

This checks the comparison to the published number, independently of whether one accepts the
external optimality proof. Since g is an algebraic integer, so is 3 mu_4. The displayed
enclosure puts it strictly between consecutive integers, proving irrationality.

Slack: B07 exceeds B06 by exactly 37529/10^14 = 0.00000000037529. The independent program
embeds the actual B06 Gram into B07's basis and verifies it, giving rank 49 and 36 zero pivots
with the sharper rational U. The reversal is slack in the submitted feasible bounds.

Feasible moment sets shrink under projection to the smaller basis, whereas SOS cones grow. The
generation log lacks B04-B07, so it cannot isolate how much of the slack came from optimization,
PSD margins or rational rounding.

### Why existence of rational near-optimal matrices is unsurprising

On the 1+AB list, for each fixed pair of settings, take all joint outcome projectors, including
eliminated outcomes expanded in that list. Their squared norms sum as an operator identity to 1.
Averaging over all four setting pairs gives a rational Gram for 1 that is positive definite.

For any rational U strictly above an exact SOS optimum, add the positive slack times this Gram
to the optimal Gram (take its real part in this real word basis if necessary). This gives a
strictly feasible real matrix for a rational linear system.

Rational row reduction produces a rational particular solution and rational nullspace basis.
Density and openness of positive definiteness give a rational feasible Gram at that U. Zero
extension suffices at level 2.

This argument does not supply the submitted fractions or establish publication priority. At
exact optimality a rational Gram is impossible in these bases because the identity coefficient
would force the irrational optimum to be rational.

## 3. Search scope and exclusions

Searches combined CGLMP, I3/I4, 1+AB, NPA, rational Gram, rounding, exact certificates, sum of
Hermitian squares and solver names. The earlier numerical results were checked, the symmetry
reference was followed, and the following full texts were searched for the CGLMP family and
relevant examples. A failed keyword search cannot rule out alternate notation, appendices or
unindexed data.

| Source | Evidence relevant to priority |
|---|---|
| Acin, Durt, Gisin and Latorre (https://arxiv.org/pdf/quant-ph/0111143#page=3) | Spectral solution for chosen qutrit measurements and numerical exploration of measurement optimality. An unconditional optimized qutrit proof is not attributed to this paper alone. |
| Zohren and Gill (https://arxiv.org/pdf/quant-ph/0612020) | Reformulation and numerical optimization, including large d. No rational universal dual for these levels identified. |
| Navascues, Pironio and Acin, Table 1 (https://arxiv.org/pdf/0803.4290#page=22) | Numerical values 2.9149 and 2.9727, sizes 25 and 49 with rank-loop results. The displayed precision cannot certify the rational endpoints. |
| Pironio, Navascues and Acin (https://arxiv.org/pdf/0903.4368); Klep, Magron and Povh (https://arxiv.org/pdf/1909.00569); Wang and Magron (https://arxiv.org/pdf/2010.06956); TSSOS (https://arxiv.org/pdf/2103.00915) | General convergence, sparse noncommutative optimization or software work. No matching CGLMP certificate located in the searched texts. |
| Tavakoli et al., RMP review (https://arxiv.org/pdf/2307.02551#page=52) | The symmetry discussion cites Ioannou and Rosset. Table II concerns I3322. Its entries use local bound 1. |
| Naceur, Wang, Magron and Acin, sections 5-5.2 (https://arxiv.org/pdf/2512.17713#page=15) | Established certification by rationalization. Their A2-A89 benchmark is dichotomic. No CGLMP match in the article. Figure 4's footnote explicitly omits index 7, so no stronger I4422 bound was inferred from that plot. |
| Salavrakos et al. (https://arxiv.org/abs/1607.04578) and Klep, Leijenhorst and Magron (https://arxiv.org/abs/2604.03700) | Related exact results for different Bell functionals. Shared outcomes or measurement choices do not identify the same polynomial. |

## 4. Convention checks for the remaining IDs

The following conventions were used to derive the independent polynomials. The checker also
enumerates deterministic assignments subject to the stated orthogonality and Hardy constraints.

| IDs | Convention and source |
|---|---|
| A01-A03 | Bamps and Pironio, Eqs. (1), (5), (25) (https://arxiv.org/pdf/1504.06960). The tilt adds alpha A0 to A0(B0+B1)+A1(B0-B1). At alpha equal to 0, 2/7 and 14/17 the reference is the positive root of 8+2 alpha^2. |
| A04-A05 | Mermin (https://doi.org/10.1103/PhysRevLett.65.1838) uses the GHZ full correlations, here the real part of the product of three factors X+iY. Mitchell, Popescu and Roberts, Eq. (4) (https://arxiv.org/pdf/quant-ph/0202009#page=2), gives the Svetlichny signs, positive for input Hamming weight 0 or 1. The deterministic maximum is 4. |
| A06 | Almeida et al. (https://arxiv.org/pdf/1003.3844#page=2). Three cyclic guesses, uniform even-parity promise. The objective is an average over four inputs. This accounts for the factor 1/4. |
| A07-A08 | Cabello, Eq. (4) (https://arxiv.org/pdf/0808.2456#page=2), uses three row products plus the first two column products minus the third. KCBS exclusivity form (https://arxiv.org/pdf/1210.2988#page=2) sums five adjacent-exclusive event probabilities, with noncontextual bound 2. |
| A09 | Gisin, Eq. (17) (https://arxiv.org/pdf/quant-ph/0702021#page=7). For successive Bob settings the signs across Alice's settings are +++, +--, -+-, --+. |
| A10 | Rabelo, Zhi and Scarani, Eqs. (2)-(3) (https://arxiv.org/pdf/1205.3280#page=2). Swap both input labels and identify + with outcome 0. The success event becomes 00 at inputs 00. |
| A11-A12 | Wehner (https://arxiv.org/pdf/quant-ph/0510076#page=5). The chain contains N diagonal edges, N-1 forward edges and one negative closing edge, with quantum maximum 2N cos(pi/(2N)). |
| B01-B03, B08-B09 | Collins and Gisin, Eqs. (19) and (38) (https://arxiv.org/pdf/quant-ph/0306129#page=4). For one-based i,j and n=3,4 the joint coefficient is +1 for i+j <= n+1, -1 for i+j = n+2, then zero. Subtract A1 and the sum of (n-j)Bj. Complementing Alice in RMP Eq. (70) (https://arxiv.org/pdf/2307.02551#page=22) and subtracting 1 gives this I3322 convention. Pal and Vertesi, Table II (https://arxiv.org/pdf/0810.1615#page=7), identify the I4422 variant with A7. |
| C01-C03 | Masanes, Pironio and Acin, Eq. (12) and Appendix A (https://arxiv.org/pdf/1009.1567#page=6). For a fixed Alice input the bound is (1+sqrt(2-s^2/4))/2. The local value 2 refers to the CHSH score. Eve's two events and the polynomial identity were checked directly. |

## 5. Bottom line for tags

Every A-family and C-family certificate is `N0`. Each bound is known analytically, and for A02,
A03, A06 and C01-C03 an analytic SOS with rational specialisations is already published or
easily derived.

I3322 and I4422 are `N0`. Exact rational certificates exist, and for I3322 they are tighter.
The I3322 value 1/4 in this study is a realized lower bound.

The Pauwels (https://arxiv.org/abs/2608.29734) and Coladangelo
(https://arxiv.org/abs/2609.06038) preprints address finite-dimensional nonattainment. The
submitted B03 interval is much wider than the enclosure reported by Krohn-Grimberghe
(https://arxiv.org/abs/2609.29693). No outside computational proof was replayed.

CGLMP-3 and CGLMP-4 at NPA 1+AB and level 2 are `N0` for the reason given in section 1: exact
optimal algebraic SOS proofs at 1+AB, embedding into level 2, are public prior art.

No N2 claims.
