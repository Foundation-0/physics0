# Recursive Why-Peel: Bare-Operator Sieve for December 31 Operators

**Purpose.** "Peeling" strips PDE, relativistic, celestial-mechanics, and
arithmetic-geometry vocabulary down to bare operators (matrices, finite rings,
polynomials, bit strings) so that every transferable claim becomes finitely
checkable exact algebra, and, just as important, so that **false bedrock**
(claims that look foundational but collapse under a change of representation)
is exposed before it propagates into "verified" status. This document records
the explicit **T1-T4 false-bedrock sieve** applied to every chain in this
study, together with the exact oracle evidence.

**Sieve format.** For each chain:
- **T1 (Prototype):** the paper:line statement as staged.
- **T2 (Representation change):** the bare-operator re-representation.
- **T3 (False-bedrock trap):** the overclaim that FAILS under T2, with the
  exact counterexample.
- **T4 (Stopping test):** what would actually certify the claim.

---

## Chain 1: Non-normal transport: spectral radius is not safety

- **T1:** staged report A1: `R = U^{-1} D U`, `H = U^{-T} U^{-1}`,
  `I - R^T R = U^T (H - D H D) U`; witness `U=[[2,1],[1,1]]`,
  `D=diag(3/4,1/4)`, `R e_1 = (5/4,-1)^T`.
- **T2:** exact `Fraction` 2x2 algebra; gain tested by PSD of `I - R^T R`
  (principal minors), never by floats.
- **T3:** "`rho(R) < 1` implies no amplification" **FAILS**: `rho(R) = 3/4`
  (eigenvalues 3/4, 1/4 exact) yet `||R e_1||^2 = 41/16 > 1`. Normality of `U`
  is insufficient; `[D, UU^T] = 0` is sufficient (then `H - DHD = H(I-D^2) >= 0`).
- **T4:** certify no-gain by exact PSD of `I - R^T R` (equivalently `H - DHD`),
  not by spectral radius. Oracle: suite S1, 2392 checks, incl. 256 non-vacuous
  orthogonal-transport no-gain nulls.
- **Wording flag (F4):** the staged "symmetric positive definite" phrase for this
  `R` is imprecise: `R` is similar to SPD `D` but not itself symmetric; the
  `41/16` amplification is exact regardless.

## Chain 2: Frame-switched gate: single-pass stability is not switched stability

- **T1:** switching example `M = [[1/2, 4/3],[0, 1/2]]` (staged
  `switching_paradox`): `rho(M) = 1/2 < 1`.
- **T2:** rational `SO(2,Q)` rotations from Pythagorean triples,
  `Q = (1/(m^2+n^2))[[m^2-n^2, -2mn],[2mn, m^2-n^2]]`.
- **T3:** "single-pass `rho(M) < 1` implies stability under frame switches"
  **FAILS**: `||M||_2 = 3/2 > 1` (exact: `det(M^T M - (9/4)I) = 0`) and some
  rational `Q` gives `rho(QM) > 1`; identity `max_{Q in SO(2)} rho(QM) = ||M||_2`
  holds (upper bound verified on a 12-element `SO(2,Q)` grid x 4 matrices;
  equality witnesses include the Pythagorean `Q = (1/85)[[77,-36],[36,77]]` with
  `R = [[13/15,3/5],[0,5/12]]`, `||R||_2 = 13/12`).
- **T4:** any single-pass certificate `rho(M) < 1` must be paired with the exact
  bound `max_Q rho(QM) = ||M||_2` and the dual-transport cycle
  `rho(R^T R) = ||R||_2^2` (alternating identity `(U^T D U^{-T})(U^{-1} D U) =
  R^T R`, `= I` at `D = I`, verified exactly). Oracle: suite S2, 205 checks.

## Chain 3: Schur feedback window: stabilizing is not improving

- **T1:** discrete scalar unstable mode `a > 1`, sensor `c > 0`, gain `g`;
  closed-loop pole `a - g c`; staged window `L < g < V` with
  `L = (a-1)/c`, `V = (a+1)/c`.
- **T2:** DC-gain representation: open `c/(1-a)`, closed `c/(1-a+gc)`.
- **T3:** "any stabilizing `g` strictly improves DC" **FAILS**: strict
  improvement holds iff `2L < g < V` (independently derived; `|DC|` exactly equal
  at `g = 2L`; the improving window is empty for `a >= 3`). Also "gc = 1-a"
  exactly halves the DC gain (verified), and deadbeat (`pole = 0`) iff `gc = a`.
- **T4:** exact pole/DC algebra on rational grids plus the waterbed identity
  `S + T = 1` with `|S|^2 + |T|^2 >= 1/2` on rational unit-circle points; the
  singular point (`q = -1`, loop gain `-1`) is logged and skipped, never silently
  passed. Schur stability itself cross-validated by three independent exact
  methods (Jury, bilinear+Routh, Schur recursion) on 77 (t,d) pairs. Oracle: suite S3, 978 checks.
- **Domain ambiguity (F3, RESOLVED):** the assignment's literal 2x2 no-gain
  certificate is not equivalent to no-gain over single-pass `D in [0,1]^2` (all 8
  test `U` gain somewhere on that grid; 4 pass the certificate). A clarifying note
  states the certificate concerns the **two-pass** map `M = U^{-1} D U D` with
  `sup ||M||^2 = max(1, c1, c2)` corner-attained and `sup rho(M) <= 1 iff
  -2 <= bc/Delta <= 0`, confirmed on exact grids by suite S1B
  (432 checks, incl. the tight `c2 = 1` case `U=[[0,1],[-1,1]]`).

## Chain 4: DVR Hom-dual lifting: finite-order success is not integral lifting

- **T1:** Curve paper `XXV:414-435` (`intro:packet`): functional `B -> O_s` lifts to
  `O_{s+r}` iff it kills `B[varpi^r]`; with bounded torsion,
  `0 -> Hom(B,O)/varpi^s -> Hom(B,O_s) -> Hom(T,O_s) -> 0`.
- **T2:** finite shadow `O -> Z/p^w`, `B -> Z/p^w + T`; Hom sets counted by
  exhaustive enumeration over full tuple spaces.
- **T3:** "lifts at every finite order imply an integral lift" **FAILS**
  (paper XXV:42848-42860, `recovery:incompatible`): finite shadows have NONZERO Hom
  (exhaustive enumeration on the quotient form: `|Hom| = 2, 8, 64` for p=2, N=1..3;
  `3, 27, 729` for p=3) while the profinite `Hom^cts(B, Z_p) = 0`. The count
  identity `|Hom(B,O_s)| = |im red| * |Hom(T,O_s)|` holds only under the derived
  hypothesis `s + r <= w`. Outside it, it fails (logged as DATA).
- **T4:** bounded torsion (`exists r, varpi^r T = 0`) is the stopping test;
  without it, finite-precision success is consistent with zero integral lifts.
  Oracle: suite S4, 471 checks. **Finding F1 (raised adversarially, resolved):** an earlier draft of the study text (section 4 item 8) originally claimed the finite
  shadow shows `len Hom = 0`, which is false (exhaustive enumeration: `|Hom| = 2, 8, 64` for
  p=2, N=1..3); the study was corrected to state `Hom != 0` at every finite
  N with the wall profinite-limit-only, matching their (always correct) script.

## Chain 5: Prony-Hankel: determinant valuation is not Smith profile

- **T1:** Newtonian tidal `III:408-464` (`CI:prony`): moments `M_m = sum w_i b_i^m`,
  Hankel `H = (M_{2+i+j})`.
- **T2:** exact factorization `H = V^T diag(w_i b_i^2) V` (Vandermonde), so
  `det(H) = (Prod w_i b_i^2) Prod_{i<j} (b_j - b_i)^2`, verified by exact
  Bareiss determinant on 24 node/weight configurations.
- **T3:** "identical `v_p(det H)` implies identical Smith profile" **FAILS**:
  at the same `v_p(det) = 2k`, weights `(1,1)` give SNF `(1, p^{2k})` while
  weights `(1, p^k - 1)` give SNF `(p^k, p^k)` (nodes `(1, 1+p^k)`; confirmed
  exactly for p = 3,5,7 and k = 1,2,3: `d1 = 1` vs `v_p(d1) = k`).
- **T4:** compute the SNF exactly (for 2x2: `d1 = gcd(entries)`,
  `d1*d2 = |det|`), never just the determinant valuation. Guaranteed-digit
  counts differ (`w - 2k` vs `w - k`).

## Chain 6: Clean scratch vs dirty catalytic words

- **T1:** Newtonian tidal `III:3898-3911` (`CB:query`): reversible clean-scratch XOR
  `(x, b, 0) -> (x, b (+) f(x), 0)`.
- **T2:** dirty-word extension `(x, b, s1, s2) -> (x, b (+) x, s1, s2 (+) s1)`.
- **T3:** "satisfying the clean contract implies dirty-scratch safety"
  **FAILS**: the extension is a bijection on all strings (verified by
  enumeration) and honors the clean contract, yet corrupts dirty scratch:
  `(0,0,1,0) -> (0,0,1,1)` exactly.
- **T4:** require exact clean-scratch initialization, or a strictly stronger
  catalytic invariance for dirty registers; verify bijectivity by enumeration,
  not by appeal to reversibility of the clean map alone.

## Chain 7: Remaining-mass domination: pointwise is not tail domination

- **T1:** staged counterexample family (Newtonian universal `IV:1447-1458` region):
  `M_m = sum_{k<=m} 4^{-k} -> 1/3`, `P_m = 1/2 - 8^{-m} -> 1/2`.
- **T2:** tail representation `P - P_m = 8^{-m}`, `M - M_m = (1/3) 4^{-m}`.
- **T3:** "pointwise `P_m >= c M_m` implies remaining-mass domination"
  **FAILS**: `P_m >= M_m/2` holds for all m (verified m = 1..40) yet
  `(P - P_m)/(M - M_m) = 3 * 2^{-m} -> 0` exactly, so universality destroyed,
  computable rational limit.
- **T4:** certify the tails `P - P_m >= c (M - M_m)` directly; pointwise
  domination alone certifies nothing about limits.

## Chain 8: Horizon formation is not singularity concealment

- **T1:** Vacuum collapse paper `VI:137-147` (abstract) and `VI:224-270` (`thm:phase`): two
  interior thresholds `B < C` for late-news strength `b`.
- **T2:** earliest-arrival optical map toy with exact rational arrival times
  `t_d(b) = c_d/(C_d - b)` (trapped beyond `C_d`; huge-but-finite at `b = C_d`).
- **T3:** "a formed horizon (growing area) implies the singularity is hidden"
  **FAILS** throughout `B < b < C` (formation true, emitter visible, horizon
  area `sum 1/(C-b)` growing without bound as `b -> C^-`) and even at `b = C`
  (still visible). Only `b > C` conceals.
- **T4:** trapping and concealment are distinct observer-inversion thresholds;
  proving one certifies nothing about the other. Oracle: suite S6, 15 checks over a
  5-regime rational grid; crease (earliest-ray uniqueness loss) logged separately
  at `b = 2` with `t_1 = t_2 = 1/2`.

## Chain 9: Zero-jet restorer basin: the obvious interval is wrong

- **T1:** Paper `I:2527-2529`: restorer `h(t) = (4t^4 - t^16)/3`; `f(t) = 3t^2 - 2t^3`.
- **T2:** algebraic representation in `Q[t]/(2t^2 - 2t - 1)` for the endpoint
  `(1+sqrt3)/2`, with zero floats.
- **T3:** "the real basin of 1 is `(1/2, 3/2)`" **FAILS**: the connected
  immediate basin is `(1/2, (1+sqrt3)/2)`; `f(7/5) = 49/125 < 1/2`,
  `f(3/2) = 0`, remote preimages `f(-1/2) = 1` and `h(-1) = 1` (even mirror);
  `f(1/2) = 1/2` is a fixed point and `f((1+sqrt3)/2) = 1/2` exactly (certified
  in the quotient ring). `Z_2` inversion `v_2(h(1-2^k)-1) = 2k+5` confirmed for
  k = 2..7 (independent cross-check of a separate claim).
- **T4:** certify basin endpoints by exact polynomial-remainder algebra in
  quotient rings, never by float iteration.

---

## Why peel: summary

Every chain above shows the same lesson: the vocabulary-level claim (stability,
lifting, reconstruction, concealment, basin) is either uncheckable or false at
the finite level, while the peeled bare-operator statement is exactly checkable
and often **sharper** (the sieve repeatedly found the staged claim weaker or
wrong: `41/16` amplification under `rho < 1`; Smith split at equal determinant
valuation; dirty corruption under a clean contract; tail ratio `3*2^{-m} -> 0`;
visibility throughout `B < b <= C`; basin endpoint `(1+sqrt3)/2` not `3/2`).
Peeling is not dumbing down. It is the only step that converts manuscript
assertions into falsifiable exact algebra, and it is what lets an independent
oracle attack them. All headline PDE/GR/global claims remain unverified
manuscript assertions under strict NO_FORCED_LINK; nothing in this study
certifies them.
