# Processed symplectic integration, long-time error and reversible coarse graining

**Decision.** Keep the one-gradient kernel as a specialized option. The experiments reject a general claim of 8×–100× smaller energy **and** phase errors against the strongest tested methods at equal cost. All six designed exponential products pass the algebraic checks at orders four, six and eight. The independent Python verifier and the separate published-weight audit passed all three isolated modes. The certification applies to the mathematical maps. Finite-precision drift, failed runs and timing dispersion are recorded below.

![Kepler wall-time comparisons of energy and precession](kepler-frontier.svg)

### Results that determine the decision

* **Eccentric Kepler.** At $e=.99$, 10,000 nominal orbits took FG4 28.340 s, or 2834 µs/orbit. Its observed peak relative energy error was $3.421\times10^{-5}$ and absolute precession 0.01678 rad. Y4 took 26.819 s, with 54.8× more energy error and 51.5× more precession. Y6 took 29.352 s, with 5.16× and 7.89× the errors. BM6 took 28.384 s with **less** energy error ($1.614\times10^{-5}$) and 0.01717 rad precession. BM6 also gave a much smaller mean-anomaly error. FG6's 0.00353 rad precession came with larger energy error. The choice depends on the observable.
* **Cost of decoding.** At $e=.5$, Lift4 and BM11 took 138.92 and 139.01 ms respectively. BM11 reduced energy error by a further 11.2× and precession by 8.0×. Lift4 did improve both by over 90× against Y4 at 136.27 ms. At $e=.9$, Lift4 used 1348 ms with $1.91\times10^{-7}$ energy error and 0.00122 rad precession. BM11 used 1445 ms with $5.29\times10^{-8}$ and 0.000444 rad. A high-order method can be underresolved even when the elementary maps are exact. At $e=.99$ the coarse FG8 run became unbound. At 14,000 steps per orbit it completed with 1.78% peak relative energy error and large period drift.
* **Six-body Solar System.** Over 100,000 years BM11 reached $1.30\times10^{-10}$ relative energy error and $7.48\times10^{-5}$ rad Jupiter longitude error in 353 ms. FG4 reached $1.81\times10^{-8}$ and 0.0105 rad in 373 ms. BM11 also led at the middle force budget. Use BM11 as the gravitational reference for this regime.
* **Spin lattice.** At about 40 ms PRK10 had the smallest sampled energy error, $9.19\times10^{-9}$. After 100,000 steps at 0.03 the processed spin methods showed squared-length errors from $9.38\times10^{-14}$ to $2.85\times10^{-13}$ in binary64 without projection. Only the extended-precision control met one binary64 epsilon. No claim of long-horizon trajectory agreement follows from these invariants.
* **NLS.** At exactly 3072 FFTs, P4 improved sampled H by about 334× and soliton phase by 175× over Strang at 7.24 versus 7.40 ms. The unprocessed Y4 phase error was already slightly smaller, and BM6 had much smaller phase error at 3068 FFTs. At higher resolutions the energy errors approach roundoff and the phase approaches a spatial floor. A universal binary64 one-step echo below $10^{-15}$ fails, including $1.74\times10^{-14}$ for P8 on the NLS wall run.
* **Equilibrium.** At $h=.32$ the FG4 FPUT energy envelope stayed below $6.80\times10^{-6}$ for 100,000 steps. RK4 lost 8.63% and contracted local phase volume along the path by 241.29 log units. The ensemble returned to zero projected entropy for both maps. Only FG4 returned the samples to their original cell. Resolution and reversibility must be tested separately.

**Scope.** All algorithmic ingredients have prior art (N0). The chosen combinations, CPU implementations, verification and comparative measurements are local work (N1). There is no N2 priority claim. No remote writes, GPU execution or Lean builds were performed. The PR review is for mathematical alignment only.

## Construction and proof

### Bracket conventions and the factor of two

Use $L_F u=\{u,F\}$, $\{q_i,p_j\}=\delta_{ij}$, $[A,B]=AB-BA$, $A=L_T$, $B=L_V$. Products below are pullbacks, written in chronological application order. Jacobi gives $[L_F,L_G]=L_{\{G,F\}}$. For a constant positive definite mass matrix, $T=p^TM^{-1}p/2$, $g=\nabla V$ and $K=V''$,
$$
 \{T,V\}=-(M^{-1}p)^Tg,\qquad
 D=[B,[A,B]]=L_W,\qquad W=\{V,\{T,V\}\}=-g^TM^{-1}g.
$$
Hence $[B,D]=0$, and $\exp(ch B+d h^3D)$ updates momentum by
$$
 -ch g+2d h^3 K M^{-1}g.
$$
The requested scalar $-2g^TM^{-1}g$ would follow with twice the kinetic energy. Under the conventional normalization the factor two comes from differentiating the quadratic form. For $V=q^2/2,M=1$, $W=-q^2$ and $D p=2q$. Using the doubled scalar would destroy the cancellation below. In velocity coordinates the kick is $ch f+2d h^3 f'f$, $f=-M^{-1}g$. For a nonquadratic $T(p)$, replace $M^{-1}$ in $W$ by $T''(p)$. That result need not be a position potential. No cheap kick follows in general.

### Why a single gradient suffices at order four

Write $A_a=\exp(ah A)$, $B_b=\exp(bh B)$, $B_{b,d}=\exp(bh B+dh^3D)$ and $X=A+B$. The two cubic independent defects in the logarithm of
$K=A_{1/2} B_{1,d} A_{1/2}$ are
$$
 \log K=hX+h^3\left(-[A,[A,B]]/24+(d-1/12)D\right)+O(h^5).
$$
Indeed, the ABA word products at AAB and ABB before adding $D$ give $1/8,1/4$ against $1/6,1/6$, and the coefficient of ABB in $D$ is $-1$. Choose $d=1/24$. Both cubic coefficients become equal, giving $-[X,[A,B]]/24$.

**FG4.** Use actual substep times $t=|h|/\sqrt{48}$ and $C(t)=e^{-tA} e^{tB} e^{tA} e^{-tB}$. Set $P=C(t)C(-t)$. The group commutator starts at $-t^2[A,B]$, and the cubic terms cancel in the pair. Thus $\log P=-h^2[A,B]/24+O(h^4)$. The leading conjugation term in $P K P^{-1}$ is $+h^3[X,[A,B]]/24$. This proves local error $O(h^5)$. The physical sequence is encode once, apply $K^n$, decode once. Decode copies at intermediate outputs. The processor uses four ordinary kicks each way. Only the middle kernel kick needs a gradient of the force. With $V=-1/r$, the increment is $-ch q/r^3-4d h^3q/r^6$, using one inverse cube.

**Lift4.** For Kepler a cheaper decoder uses the cotangent lift of $Q(q)=(1+a)q$, where $a=h^2/(24r^3)$. Decode momentum as $(Q')^{-T}p$. This preserves $p^Tdq$ exactly. The eigenvalues of $Q'$ are $1-2a$ radially and $1+a$ transversely. Encoding solves $r+h^2/(24r^2)=|Q|$ on the near-identity branch and applies $(Q')^T$ to physical momentum. The C code checks the inverse residual and $1-2a>0$. This branch restriction matters near collision. The encoding displacement is $(h^2/24)(f,-(f')^Tp)$, up to fourth order, exactly the required leading processor term. The fourth-order proof therefore carries over. This N1 implementation adapts the N0 cotangent processor of Hairer, McLachlan and Skeel (Eq. 5) to drift-first ordering. Its independent Kepler slope was 3.998648 with a one-step echo of $2.17\times10^{-78}$ or smaller. It is external to the finite exponential-word tests.

### Raising the order and processing general splits

Use the two N0 symmetric seeds
$$
 S_2=A_{1/2}B_1 A_{1/2},\qquad
 F_4=B_{1/6} A_{1/2} B_{2/3,1/72} A_{1/2} B_{1/6}.
$$
For the second seed the unmodified AAB and ABB coefficients are $1/6,13/72$. Adding $D/72$ fixes ABB. Symmetry excludes even log degrees. The exact rational expansion independently checks every word through degree four.

For either symmetric seed of order $p$ use the recursion
$$
 U_{p+2}(h)=U_p(xh)U_p(yh)U_p(xh),\quad
 \alpha^{p+1}=2,\quad 1<\alpha<2,\quad x=(2-\alpha)^{-1},\quad y=-\alpha x.
$$
If $\log U_p(h)=hX+h^{p+1}E+O(h^{p+3})$, the linear and leading error multipliers are $2x+y=1$ and $2x^{p+1}+y^{p+1}=0$. Lower commutators of $X$ with itself vanish. Symmetry removes degree $p+2$. This is the exact algebraic argument in the field generated by the indicated roots. Negative coefficients require well-defined backward subflows. For modified kicks, scale the cubic term by the **cube** of the stage weight.

For the family P4/P6/P8 use $S_p$ as kernel. For FG6/FG8 use $F_p$. For these five maps define, with $t=|h|$,
$$
 P=S_{p-2}(t/4)S_{p-2}(t/2)S_{p-2}(-t/4)S_{p-2}(-t/2).
$$
This group commutator starts at degree $p$, since both lower-order logs are multiples of $X$ up to their degree-$p-1$ errors. Conjugation first affects degree $p+1$. These processors retain the kernel order and can change its leading error constant. Only FG4 and Lift4 raise effective order by processing here. No optimization or guaranteed improvement is assumed for the others. Using the identical processor for both signs of $h$ makes the physical inverse exact because $K_{-h}=K_h^{-1}$. Series checks use positive $h$. The absolute-value convention may make higher terms nonanalytic through zero. Only the analytic symmetric seeds are recursively composed.

| Gravitational step | Ordinary force sites | Directional derivatives | Extra ordinary kicks per encode or decode |
|---|---:|---:|---:|
| RK4 / LF / Y4 / Y6 / PEFRL | 4 / 1 / 3 / 7 / 4 | 0 | 0 |
| BM6 / BM11 | 7 / 12 | 0 | 0 |
| Chin4 | 3 | 1 | 0 |
| FG4 / Lift4 | 1 | 1 | 4 / 0 |
| FG6 / FG8 | 7 / 19 | 3 / 9 | 12 / 36 |

The table counts calls in the actual gravity codes. Adjacent stages within one kernel merge. The gravitational loops do not reuse boundary forces across time steps. A specialized BM implementation could amortize the first and last kicks to 6 or 11 per step. A force-gradient site also counts as an ordinary force site. For six bodies the derivative is a second all-pairs traversal. Lift4 pays for scalar and matrix operations outside that accounting.

### Complete free-algebra certificate

Work in the completed free associative algebra on A and B with grading by word length. For each exponential use the homogeneous generator $chL+d h^3(2BAB-BBA-ABB)$, with $L=A$ or $B$ and the cubic term carrying three letters. Equivalently drop $h$ and read it back from length. Use the full product including both processors. If $M_w$ denotes its coefficient, the entire finite system through order $p$ is
$$
 M_{\emptyset}=1,\qquad M_w=1/|w|!\quad (1\le |w|\le p).
$$
To compute the BCH coefficient of any nonempty word sum
$$
 (\log M)_w=\sum_{k=1}^{|w|}\frac{(-1)^{k+1}}k
 \sum_{w_1\cdots w_k=w,\ |w_i|>0}M_{w_1}\cdots M_{w_k}.
$$
Require the two linear coefficients to equal one and all higher coefficients to vanish. The exponential and log are inverse in the truncated algebra, so the two tests are equivalent. The Lie reduction is complete because the log of a product of Lie exponentials is primitive. With $A<B$, take every word strictly smaller than each nonempty proper suffix. Bracket it recursively at its longest proper Lyndon suffix. The resulting brackets have a triangular expansion with leading coefficient one. In increasing lexicographic order, subtract the bracket times the current coefficient. Vanishing of every Lyndon pivot is necessary and sufficient. The counts in degrees one through eight are $2,1,2,3,6,9,18,30$, totaling 71. Testing all 510 nonempty associative words through eight also checks the redundant coordinates. The algorithm therefore specifies every condition without a basis-dependent list of hundreds of expressions.

The independent verifier multiplies unmerged stage exponentials by truncated Horner expansion. Rational seeds use Fraction. Each positive radical is enclosed by adjacent integers divided by $10^{88}$, with exact integer power inequalities. Each interval product uses the minimum and maximum of all endpoint products, rounding outwards on the same lattice. Reciprocals require positive denominator intervals. Each defect enclosure must contain zero. The next-degree check requires a Lyndon word separated from zero. The proof above supplies exact equality, while the enclosures catch implementation or transcription errors.

| Family | p | Tested words | Largest absolute endpoint, units of $10^{-88}$ |
|---|---:|---:|---:|
| FG4 / P4 | 4 | 30 each | 48 / 285 |
| FG6 / P6 | 6 | 126 each | 154384 / 3298509 |
| FG8 / P8 | 8 | 510 each | 27095783993 / 1843061506573 |

The measured double-precision weights are rounded. Neither interval arithmetic on coefficients nor the formal series certifies the physical trajectory in floating point.

### Adversarial mutations

All 796 unmerged ordinary stage occurrences, including independent pre- and postprocessor occurrences, were perturbed one at a time by $+10^{-6}$. Each changes the sum of its letter by that amount, failing consistency. All 13 nonzero cubic slots were separately perturbed. The BAB residual then changes by $2\times10^{-6}$. The oscillator check starts at $(1,0)$, integrates to one with 4096 and 8192 steps by high-precision matrix powers, and compares with $(\cos1,-\sin1)$.

* The first ordinary kernel coefficient of each of six schemes gave slopes between −0.000157 and +0.000048. Each modified kernel converges toward a different differential equation.
* Each cubic mutation gave a slope in [1.999975, 2.000015] to the printed precision. An $h^3$ local defect generally accumulates to second order.
* Correlating changes can preserve consistency or even preserve order. For example, changing the scale $1/4$ in both corresponding factors of a generic commutator processor leaves it of order $O(h^p)$. A blanket claim about **any** parameter forcing order two is false.

## What was measured

### Gravity and clocks

All clocks use elapsed CLOCK_MONOTONIC time on a shared Intel Core i9-11900H Linux host with GCC 16.2.1, C11, $-O3$, native instructions, libm and no fast-math flag. Each executable is single-threaded and pinned. The host also ran other jobs. Separate pinned jobs could overlap on distinct logical CPUs. Pinning does not eliminate descheduling or frequency changes. A time target is a calibration objective. The measured ms column is the cost used in each comparison. Treat times outside ±15% of their target as unmatched. No interpolation, clock normalization or extrapolation enters the frontier. Gravitational runs use one full timed trajectory per point, with no confidence interval. Fields use three. Tiny margins are descriptive only.

**Kepler.** Start with $GM=a=1$, $q=(-1-e,0)$, $v=(0,-\sqrt{1-e^2}/(1+e))$, $H_0=-1/2$. Each step is $2\pi/n$ in physical time. Each horizon is 10,000 exact periods. Counting nominal periods avoids mistaking a numerical change in orbital period for a change in experiment length. Stop when a sampled relative energy change exceeds two or becomes nonfinite. Any unfinished case or one reaching unit relative energy error is excluded from the orbital frontier as unreliable. A failed run's raw ms is time to failure. Its cost per completed 10,000-period experiment is undefined. Incomplete rows use NaN for µs/orbit. The high-eccentricity refinement file retains additional runs of methods that failed at the first budget.

At each nominal period compute the angle of $(v_yJ-q_x/r,-v_xJ-q_y/r)$, where $J=q_xv_y-q_yv_x$. Sum principal differences for signed apsidal precession. Also unwrap the osculating mean anomaly defect from its initial $\pi$, using $e\sin E=q\cdot v/\sqrt{a_{osc}}$, $e\cos E=1-r/a_{osc}$, $M=E-e\sin E$. These diagnostics test different errors. Unwrapping can alias a change exceeding half a turn per sample. Grossly inaccurate or unbound states have no trustworthy orbital phase. The raw CSV retains signed angles. The Apsis columns report magnitudes. Wall ΔM is signed.

Energy and angular momentum compare decoded physical states. At 0.5 and 0.9 all steps are observed. At 0.99 the generic code observes every step with internal radius at most 0.05, every 64th step elsewhere, and each period boundary. The threshold changes only the observation cadence. It does not change any step. Lift4 evaluates the physical energy **at every step at all three eccentricities**. Maxima from sparse observations are lower bounds on all-step maxima. No continuous-time extrema are claimed.

The work grid rounds ordinary kernel evaluations per orbit to feasible stage counts. The first table column excludes gradient and processor calls, reported separately in the raw files. Total ordinary calls on a completed orbit experiment are $10000n\times\text{force}+\text{extra_force}$. The wall grid at 0.5 and 0.9 rescales the middle work run toward 140 and 1500 ms, with fallback estimates when RK4 fails. At 0.99 it uses the fastest of three 32-orbit pilots for a 28,000 ms target. An initial integer overflow in the pilot extrapolation gave an invalid negative LF step count. It was corrected by promoting the multiplication to double and guarding against nonpositive counts. The entire affected series was discarded and rerun. Lift4 scales from its own full work run. Timings include observation and decoding. The CPU-3 work run had large scheduling variation, especially at 0.99. Use the independently calibrated CPU-15 wall rows for the main high-e comparison.

**Outer Solar System.** The six bodies are the Sun with the inner planets aggregated, Jupiter, Saturn, Uranus, Neptune and Pluto. [The published initial data, Table 1](https://doi.org/10.1088/0004-6256/138/1/86) are transcribed in `solar.h` and translated to the barycentric rest frame. Use AU, solar mass and day, $G=0.000295912208286$, and 36,525,000 days. There is no softening, relativistic term, close-encounter switch or ephemeris fit. Sample every 10 years up to rounding to the previous step. The work cap includes all decoder forces and excludes separate directional derivatives. For a pair with $r=q_j-q_i$, $w=f_j-f_i$, the derivative contribution for body $i$ is
$$
 Gm_j\left(w-3r(r\cdot w)/|r|^2\right)/|r|^3.
$$
Both $V$ and $W$ are invariant under common rotations and translations. Their complete kicks conserve total linear and angular momentum algebraically even though a single pair's derivative need not be central. Energy uses all 15 pair potentials and the full kinetic energy. The angular momentum diagnostic is $\|J-J_0\|_2/\|J_0\|_2$.

Jupiter phase is the final absolute wrapped difference in heliocentric xy longitude from BM11 at 3,000,000 steps, −0.28087725767322286 rad. BM11 at half as many steps differs by $4.96\times10^{-8}$ rad and Y6 at 3,000,000 by $1.26\times10^{-7}$. The cross-check measures disagreement between integrations. It gives no rigorous accuracy bound. Wrapped agreement can hide missed revolutions. A coarse solar RK4 run with catastrophic energy error remains visible in the table.

### How to read the tables

H denotes the maximum observed $|H-H_0|/|H_0|$. Invariant denotes the maximum relative angular momentum change, absolute spin squared-length error or relative NLS mass change as appropriate. Echo is the absolute one-step round-trip error in the code's native coordinates, with no post hoc normalization. Work means ordinary **kernel calls per orbit** for Kepler, **total force calls** for solar, **bond sweeps** for spin and **individual FFTs** for NLS. Steps means steps per orbit for Kepler and total steps elsewhere. The full ladders, signed terminal energy changes and counts are in the CSV files.

### Verification design

The isolated verifier uses 76 decimal digits for dynamics, explicit exceptions and no imports from the benchmark. It builds its own unmerged factors. High-precision convergence uses
$$
 \widehat p=\log_2\frac{\|z_n-z_{2n}\|_\infty}{\|z_{2n}-z_{4n}\|_\infty}
$$
at fixed $T=.35$ with a tolerance of .085 from the design order. Echo uses $h=T/4$ followed by $-h$. The independent checks use nontrivial small systems to stay above arithmetic noise. They include a Kepler orbit starting at radius .75, three unequal planar masses, four spins, four Fourier nodes with a direct DFT, and the magnetic Hamiltonian
$$
 A=(p_x+y)^2/2,\qquad B=(p_y^2+x^2)/2.
$$
The A flow keeps $p_x+y$ fixed and changes $(x,p_y)$ by $t(p_x+y)(1,-1)$. B changes $(y,p_x)$ by $t(p_y,-x)$. The general processors therefore handle this genuinely nonseparable problem. There is no assertion of an explicit exact split for arbitrary nonseparable Hamiltonians.

The compiled refinement test uses actual C stages on the same short Kepler case, the benchmark solar state over 800 days, eight spins over one time unit and the 256-point soliton over 0.5. Components are compared in the max norm. The C test intentionally retains noise-dominated ratios. The algebraic proof supplies order. The state ratios are numerical evidence.

### Verification receipts


| Command in the mpmath environment | Result | Receipt |
|---|---:|---:|
| `python -I -B verify_symplectic.py` | PASS | [Log](receipts/isolated.txt) |
| `python -I -O -B verify_symplectic.py` | PASS | [Log](receipts/optimize.txt) |
| `python -I -B -W error verify_symplectic.py` | PASS | [Log](receipts/warnings.txt) |

The high-precision state differences use 8, 16 and 32 steps. The final two columns are maxima over orders 4, 6 and 8. The invariant column applies to spin and NLS.


| Case | p4 | p6 | p8 | Echo | Invariant |
|---|---:|---:|---:|---:|---:|
| Kepler | 3.99697081 | 5.96896222 | 8.02145337 | 3.54e-77 | NA |
| N-body | 3.99947468 | 5.9940745 | 8.0003286 | 1.01e-76 | NA |
| Spin | 4.00024195 | 5.99498322 | 8.00101205 | 1.73e-76 | 6.39e-76 |
| NLS | 3.96616075 | 5.99868391 | 7.99797009 | 2.6e-76 | 7.76e-75 |
| Magnetic | 3.99728073 | 5.99897589 | 7.99597947 | 5.18e-77 | NA |

Binary64 C ratios are shown for all refinements. Each column gives the finer step count of a three-grid estimate. A tiny last difference signals loss of slope resolution.


| C model | 16 | 32 | 64 | 128 | Last difference |
|---|---:|---:|---:|---:|---:|
| Kepler FG4 | 3.99 | 4 | 4 | 4 | 1.88e-10 |
| Kepler FG6 | 5.88 | 5.94 | 5.95 | 3.98 | 4e-15 |
| Kepler FG8 | 8.1 | 6.73 | 0.305 | 1.04 | 1.83e-15 |
| Solar FG4 | 3.95 | 3.99 | 3.99 | 4 | 1.72e-08 |
| Solar FG6 | 6.07 | 6.05 | 6.03 | 6.01 | 5.65e-13 |
| Solar FG8 | 8.05 | 8.05 | 8.01 | -0.237 | 5.86e-14 |
| Spin P4 | 3.81 | 3.95 | 3.99 | 4 | 1.43e-08 |
| Spin P6 | 5.72 | 5.93 | 5.98 | 6 | 1.84e-11 |
| Spin P8 | 7.59 | 7.9 | 7.98 | 7.8 | 2.51e-14 |
| NLS P4 | 3.98 | 3.94 | 3.98 | 3.99 | 4.49e-10 |
| NLS P6 | 5.35 | 5.59 | 5.89 | 5.99 | 9.3e-13 |
| NLS P8 | 7.23 | 7.31 | 7.75 | 4.5 | 9.07e-14 |

## Work and precision by system

### Kepler 0.50

The left pair of errors uses the 256 work target. The right block uses the 140 ms target. A dagger marks a completed wall run outside ±15% of the target.


| Method | Work | ms | H | Apsis | Wall steps | ms | H | Apsis | Invariant | Echo | µs/orbit | ΔM |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RK4 | 256 | NA | fail | NA | 332 | 160 | 0.000736 | 0.00668 | 0.000114 | 6.24e-14 | 16 | 34.7 |
| LF | 256 | 80 | 0.000429 | 23.8 | 448 | 153 | 0.00014 | 7.78 | 4.58e-13 | 0 | 15.3 | 0.335 |
| Y4 | 255 | 49.8 | 0.000269 | 12.5 | 239 | 136 | 4.55e-06 | 0.217 | 3.93e-13 | 0 | 13.6 | 0.0309 |
| Y6 | 259 | 44.5 | 0.000108 | 5.79 | 116 | 142 | 1.02e-07 | 0.00782 | 7.95e-14 | 1.73e-18 | 14.2 | 0.00184 |
| PEFRL | 256 | 48.2 | 7.26e-05 | 1.74 | 186 | 139 | 1.01e-06 | 0.0245 | 1.16e-13 | 1.3e-18 | 13.9 | 0.00606 |
| BM6 | 259 | 43.7 | 4.66e-06 | 0.472 | 118 | 139 | 1.16e-08 | 0.000376 | 1.74e-13 | 2.6e-18 | 13.9 | 3.3e-05 |
| BM11 | 252 | 42.1 | 0.0003 | 0.309 | 70 | 139 | 2.88e-09 | 0.000277 | 1.04e-13 | 4.34e-18 | 13.9 | 8.36e-05 |
| Chin4 | 255 | 46.6 | 9.49e-06 | 0.658 | 256 | 141 | 1.15e-07 | 0.00803 | 2.53e-13 | 1.52e-18 | 14.1 | 0.00194 |
| FG4 | 256 | 152 | 6.5e-07 | 0.0481 | 237 | 153 | 8.85e-07 | 0.0655 | 8.82e-14 | 6.51e-19 | 15.3 | 0.0159 |
| FG6 | 259 | 114 | 8.88e-05 | 0.666 | 46 | 146 | 1.02e-05 | 0.182 | 1.99e-13 | 2.22e-16 | 14.6 | 0.00118 |
| FG8 | 247 | 128 | 0.0116 | 185 | 14 | 134 | 0.00338 | 133 | 1.92e-13 | 2.22e-16 | 13.4 | -0.00149 |
| Lift4 | 256 | 64.8 | 7.04e-07 | 0.0481 | 553 | 139 | 3.23e-08 | 0.00221 | 3.13e-13 | 1.11e-16 | 13.9 | 0.000536 |

Excluded runs include RK4 work 256 (2201 periods, H 2), RK4 work 128 (67 periods, H 2.06), FG8 work 128 (10000 periods, H 1.46).

### Kepler 0.90

The left pair of errors uses the 3,072 work target. The right block uses the 1500 ms target. A dagger marks a completed wall run outside ±15% of the target.


| Method | Work | ms | H | Apsis | Wall steps | ms | H | Apsis | Invariant | Echo | µs/orbit | ΔM |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RK4 | 3072 | NA | fail | NA | 3291 | 1.53e+03 | 0.00924 | 0.00755 | 0.000193 | 0 | 153 | 435 |
| LF † | 3072 | 3.64e+03 | 0.00171 | 11.5 | 1267 | 342 | 0.01 | 67.3 | 4.37e-13 | 1.08e-19 | 34.2 | 0.746 |
| Y4 | 3072 | 632 | 0.000604 | 3.02 | 2429 | 1.53e+03 | 2e-05 | 0.102 | 5.19e-13 | 0 | 153 | 0.00052 |
| Y6 | 3073 | 589 | 0.000383 | 2.49 | 1118 | 1.51e+03 | 1.28e-06 | 0.0108 | 5.43e-13 | 2.17e-19 | 151 | 0.000266 |
| PEFRL | 3072 | 635 | 0.000498 | 0.744 | 1815 | 1.5e+03 | 1.53e-05 | 0.0238 | 4.45e-13 | 2.71e-20 | 150 | 0.000504 |
| BM6 | 3073 | 564 | 1.42e-05 | 0.243 | 1167 | 1.49e+03 | 2.56e-07 | 0.000341 | 4.38e-13 | 1.08e-19 | 149 | 3.46e-06 |
| BM11 | 3072 | 557 | 1.05e-05 | 0.26 | 690 | 1.45e+03 | 5.29e-08 | 0.000444 | 3.06e-13 | 2.57e-19 | 145 | -7.27e-08 |
| Chin4 | 3072 | 594 | 5.8e-05 | 0.27 | 2588 | 1.42e+03 | 1.39e-06 | 0.00662 | 4.65e-13 | 4.07e-20 | 142 | 0.000137 |
| FG4 | 3072 | 1.8e+03 | 3.39e-06 | 0.02 | 2559 | 1.54e+03 | 7.07e-06 | 0.0415 | 3.81e-13 | 1.9e-19 | 154 | 0.00086 |
| FG6 | 3073 | 1.25e+03 | 0.000199 | 0.0236 | 526 | 1.36e+03 | 3.98e-05 | 0.00816 | 2.48e-13 | 5.42e-20 | 136 | 5.62e-07 |
| FG8 | 3078 | NA | fail | NA | 175 | NA | fail | NA | NA | NA | NA | NA |
| Lift4 | 3072 | 745 | 3.14e-06 | 0.02 | 6185 | 1.35e+03 | 1.91e-07 | 0.00122 | 4.49e-13 | 2.22e-16 | 135 | 2.51e-05 |

Excluded runs include RK4 work 3072 (749 periods, H 2), RK4 work 1536 (25 periods, H 2), FG8 work 3072 (10000 periods, H 1.01), FG8 work 1536 (10000 periods, H 1.24), FG8 wall 1500 (10000 periods, H 1.04).

### Kepler 0.99

The left pair of errors uses the 98,304 work target. The right block uses the 28000 ms target. A dagger marks a completed wall run outside ±15% of the target.


| Method | Work | ms | H | Apsis | Wall steps | ms | H | Apsis | Invariant | Echo | µs/orbit | ΔM |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RK4 | 98304 | NA | fail | NA | 55165 | NA | fail | NA | NA | NA | NA | NA |
| LF | 98304 | 2.89e+04 | 0.0167 | 10.1 | 100453 | 2.79e+04 | 0.016 | 9.7 | 8.12e-12 | 0 | 2.79e+03 | 0.00364 |
| Y4 | 98304 | 2.7e+04 | 0.00494 | 2.24 | 41941 | 2.68e+04 | 0.00187 | 0.864 | 4.79e-12 | 8.47e-22 | 2.68e+03 | 4.16e-05 |
| Y6 | 98301 | 7.59e+04 | 0.013 | 2.26 | 22992 | 2.94e+04 | 0.000176 | 0.132 | 6.81e-12 | 8.47e-22 | 2.94e+03 | -8.88e-08 |
| PEFRL | 98304 | 6.34e+04 | 0.00534 | 0.65 | 36568 | 2.85e+04 | 0.00107 | 0.132 | 3.57e-12 | 4.24e-22 | 2.85e+03 | 0.000194 |
| BM6 | 98301 | 5.85e+04 | 0.00526 | 0.21 | 21031 | 2.84e+04 | 1.61e-05 | 0.0172 | 5.39e-12 | 3.39e-21 | 2.84e+03 | 2.53e-09 |
| BM11 | 98304 | 5.44e+04 | 0.171 | 0.165 | 12011 | 2.86e+04 | 0.00184 | 0.0148 | 2.43e-12 | 1.61e-20 | 2.86e+03 | 60 |
| Chin4 | 98304 | 4.78e+04 | 0.000637 | 0.235 | 45659 | 2.81e+04 | 0.000163 | 0.0624 | 2.78e-12 | 3.39e-21 | 2.81e+03 | 4.03e-05 |
| FG4 | 98304 | 2.99e+04 | 3.55e-05 | 0.0174 | 99206 | 2.83e+04 | 3.42e-05 | 0.0168 | 2.44e-12 | 2.12e-21 | 2.83e+03 | 1.23e-05 |
| FG6 | 98301 | 2.1e+04 | 0.0354 | 0.0548 | 19409 | 2.79e+04 | 0.000201 | 0.00353 | 4.26e-12 | 1.69e-20 | 2.79e+03 | 0.0016 |
| FG8 | 98306 | NA | fail | NA | 7629 | NA | fail | NA | NA | NA | NA | NA |
| Lift4 † | 98304 | 3.4e+04 | 3.23e-05 | 0.0174 | 80963 | 5.24e+04 | 7.04e-05 | 0.0378 | 1.19e-12 | 3.39e-21 | 5.24e+03 | 2.38e-05 |

Excluded runs include RK4 work 98304 (66 periods, H 2), FG8 work 98304 (10000 periods, H 1.13), RK4 wall 28000 (3655 periods, H 2), FG8 wall 28000 (10000 periods, H 1.05).

Additional 10,000-period refinements are outside the common budget.

| Method | Steps/orbit | ms | H | Apsis | ΔM |
|---|---:|---:|---:|---:|---:|
| RK4 | 120000 | 5.36e+04 | 0.0502 | 0.00419 | 2.36e+03 |
| FG8 | 14000 | 5.84e+04 | 0.0178 | -0.0503 | -372 |

### Solar

The left pair of errors uses the 2,400,000 work target. The right block uses the 350 ms target. A dagger marks a completed wall run outside ±15% of the target.


| Method | Work | ms | H | Jupiter | Wall steps | ms | H | Jupiter | Invariant | Echo |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RK4 | 2400000 | 279 | 0.00758 | 0.153 | 752859 | 348 | 0.00235 | 0.359 | 0.000835 | 5.1e-09 |
| LF | 2400000 | 251 | 1.05e-05 | 2.16 | 3348874 | 348 | 5.46e-06 | 2.03 | 1.27e-13 | 2.71e-20 |
| Y4 | 2400000 | 248 | 1.29e-06 | 0.843 | 1127997 | 337 | 3.28e-07 | 0.201 | 1.12e-13 | 1.08e-19 |
| Y6 | 2399999 | 241 | 8.25e-08 | 0.0536 | 496995 | 353 | 9.07e-09 | 0.00586 | 5.04e-14 | 1.78e-15 |
| PEFRL | 2400000 | 241 | 1.29e-07 | 0.0537 | 871298 | 350 | 2.9e-08 | 0.012 | 2.16e-13 | 5.42e-20 |
| BM6 | 2399999 | 242 | 3.51e-09 | 0.00324 | 496813 | 344 | 5.4e-10 | 0.000603 | 7.36e-14 | 2.17e-19 |
| BM11 | 2400000 | 240 | 1.27e-09 | 0.000726 | 292211 | 353 | 1.3e-10 | 7.48e-05 | 1.72e-13 | 4.44e-16 |
| Chin4 | 2400000 | 345 | 3.49e-08 | 0.0211 | 811508 | 346 | 3.29e-08 | 0.0199 | 9.8e-14 | 2.71e-20 |
| FG4 | 2400000 | 554 | 2.9e-09 | 0.00167 | 1491465 | 373 | 1.81e-08 | 0.0105 | 6.92e-14 | 2.22e-16 |
| FG6 | 2399996 | 388 | 2.36e-08 | 0.00709 | 293897 | 330 | 4.38e-08 | 0.0132 | 5.11e-14 | 8.88e-16 |
| FG8 | 2399990 | 372 | 1.85e-06 | 0.0423 | 101019 | 351 | 2.98e-06 | 0.139 | 1.27e-13 | 3.55e-15 |

### Spin

The left pair of errors uses the 480,000 work target. The right block uses the 40 ms target. A dagger marks a completed wall run outside ±15% of the target.


| Method | Work | ms | H | ΔS | Wall steps | ms | H | ΔS | Invariant | Echo |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RK4 † | 480000 | 6.06 | 0.00344 | 5.36e-14 | 348634 | 48 | 4.89e-07 | 1.21e-13 | 6.36e-08 | 4.67e-13 |
| LF | 480000 | 45 | 0.000304 | 6.64e-14 | 225564 | 40.6 | 0.00031 | 5.87e-14 | 8.02e-14 | 1.73e-18 |
| Y4 | 479998 | 42.8 | 4.02e-06 | 5.34e-14 | 73655 | 40.4 | 4.22e-06 | 4.96e-14 | 6.48e-14 | 1.11e-16 |
| Y6 | 479992 | 44 | 7.75e-08 | 5.75e-14 | 29290 | 38.2 | 1.81e-07 | 5.84e-14 | 7.12e-14 | 2.24e-16 |
| PEFRL | 479996 | 44.2 | 7.11e-07 | 8.42e-14 | 55898 | 39.7 | 6.24e-07 | 5.79e-14 | 1.22e-13 | 5.55e-17 |
| BM6 | 479992 | 42.3 | 4.65e-07 | 5.48e-14 | 36957 | 40.8 | 6.55e-07 | 9.22e-14 | 1e-13 | 2.22e-16 |
| BM11 | 479986 | 42.3 | 2.25e-07 | 6.16e-14 | 20634 | 41.4 | 2.88e-07 | 6.63e-14 | 8.07e-14 | 2.24e-16 |
| PRK6 | 479992 | 42.4 | 1.94e-07 | 7.33e-14 | 37430 | 39.9 | 3.36e-07 | 9.23e-14 | 9.23e-14 | 6.21e-17 |
| PRK10 | 480000 | 45.5 | 4.07e-09 | 6.28e-14 | 21341 | 39.5 | 9.19e-09 | 7.68e-14 | 9.6e-14 | 1.92e-16 |
| P4 | 479995 | 43 | 3.61e-06 | 8.22e-14 | 75096 | 40.4 | 4.68e-06 | 5.17e-14 | 7.59e-14 | 1.14e-16 |
| P6 | 479985 | 44.6 | 9.01e-06 | 9.78e-14 | 16771 | 38.9 | 0.000143 | 3.06e-14 | 5.85e-14 | 3.51e-16 |
| P8 | 479973 | 52.7 | 0.00466 | 6.67e-14 | 6286 | 40.4 | 0.132 | 3.5e-14 | 1.34e-13 | 1.24e-15 |

### NLS

The left pair of errors uses the 3,072 work target. The right block uses the 25 ms target. A dagger marks a completed wall run outside ±15% of the target.


| Method | Work | ms | H | Phase | Wall steps | ms | H | Phase | Invariant | Echo |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RK4 | 3072 | 5.47 | 4.55e-11 | 1.33e-08 | 1769 | 24.9 | 2.1e-14 | 1.95e-11 | 6.66e-15 | 9.33e-15 |
| LF | 3072 | 7.17 | 3.54e-11 | 2.06e-05 | 5347 | 24.9 | 5.99e-13 | 1.67e-06 | 2.52e-13 | 4.78e-16 |
| Y4 | 3072 | 8.51 | 1.22e-13 | 1.04e-07 | 1773 | 25.9 | 6.62e-13 | 6.92e-10 | 2.21e-13 | 9.33e-16 |
| Y6 | 3062 | 7.01 | 1.15e-13 | 1.29e-09 | 751 | 24.5 | 1.36e-13 | 9.44e-12 | 4.46e-14 | 1.88e-15 |
| PEFRL | 3072 | 7.1 | 5.5e-14 | 1.6e-08 | 1261 | 23.7 | 2.94e-13 | 1.23e-10 | 9.73e-14 | 1.25e-15 |
| BM6 | 3068 | 7.19 | 1.3e-13 | 6.57e-11 | 899 | 25.1 | 8.74e-13 | 1.19e-11 | 2.9e-13 | 1.4e-15 |
| BM11 | 3066 | 7.16 | 1.44e-13 | 5.67e-11 | 482 | 25.4 | 4.4e-13 | 1.05e-11 | 1.46e-13 | 2.7e-15 |
| PRK6 | 3072 | 7.2 | 1.3e-13 | 7.14e-09 | 895 | 25 | 4.41e-13 | 3.58e-11 | 1.46e-13 | 1.68e-15 |
| PRK10 | 3064 | 7.2 | 1.74e-13 | 5.66e-10 | 537 | 25.3 | 7.81e-13 | 1.08e-11 | 2.6e-13 | 2.59e-15 |
| P4 | 3072 | 7.24 | 1.06e-13 | 1.17e-07 | 1729 | 25.2 | 6.32e-13 | 7.66e-10 | 2.1e-13 | 3.13e-15 |
| P6 † | 3066 | 7.23 | 1.8e-13 | 1.31e-07 | 366 | 18.7 | 5.45e-13 | 7.44e-10 | 1.81e-13 | 8.63e-15 |
| P8 | 3066 | 8.55 | 0.00334 | 6.88e-05 | 181 | 25.2 | 4.29e-13 | 1.98e-09 | 1.44e-13 | 1.74e-14 |

### Observed Pareto frontier

A row remains when no other eligible point in the same system weakly improves all three of elapsed time, energy error and the secondary error with one strict gain. Secondary error is absolute apsidal precession, wrapped Jupiter angle, total-spin drift or NLS phase. Invariant errors are shown alongside. The spin frontier includes the fixed-step long run. Small differences near a numerical floor or within timing noise are unresolved.


| System | Method | Series | Work | Steps | ms | H | Secondary | Invariant |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Kepler 0.50 | BM11 | work | 132 | 11 | 21.7 | 0.00417 | 9.24 | 6.53e-14 |
| Kepler 0.50 | BM6 | work | 133 | 19 | 23.4 | 0.000159 | 24.3 | 5.68e-14 |
| Kepler 0.50 | Chin4 | work | 129 | 43 | 23.5 | 0.000151 | 9.94 | 4.71e-14 |
| Kepler 0.50 | BM11 | work | 252 | 21 | 42.1 | 0.0003 | 0.309 | 1.44e-13 |
| Kepler 0.50 | BM6 | work | 259 | 37 | 43.7 | 4.66e-06 | 0.472 | 1.75e-13 |
| Kepler 0.50 | Lift4 | work | 256 | 256 | 64.8 | 7.04e-07 | 0.0481 | 1.98e-13 |
| Kepler 0.50 | BM11 | work | 504 | 42 | 83.3 | 6.33e-08 | 0.00588 | 1.9e-13 |
| Kepler 0.50 | Lift4 | wall | 553 | 553 | 139 | 3.23e-08 | 0.00221 | 3.13e-13 |
| Kepler 0.50 | BM11 | wall | 840 | 70 | 139 | 2.88e-09 | 0.000277 | 1.04e-13 |
| Kepler 0.90 | BM11 | work | 1536 | 128 | 264 | 0.00285 | 11.7 | 6.33e-13 |
| Kepler 0.90 | Chin4 | work | 1536 | 512 | 297 | 0.000947 | 4.32 | 2.71e-13 |
| Kepler 0.90 | BM11 | work | 3072 | 256 | 557 | 1.05e-05 | 0.26 | 3.51e-13 |
| Kepler 0.90 | BM6 | work | 3073 | 439 | 564 | 1.42e-05 | 0.243 | 4.13e-13 |
| Kepler 0.90 | RK4 | work | 6144 | 1536 | 706 | 0.551 | 0.217 | 0.0118 |
| Kepler 0.90 | Lift4 | work | 3072 | 3072 | 745 | 3.14e-06 | 0.02 | 4.66e-13 |
| Kepler 0.90 | BM11 | work | 6144 | 512 | 1.12e+03 | 4.07e-07 | 0.00268 | 5.26e-13 |
| Kepler 0.90 | Lift4 | wall | 6185 | 6185 | 1.35e+03 | 1.91e-07 | 0.00122 | 4.49e-13 |
| Kepler 0.90 | BM11 | wall | 8280 | 690 | 1.45e+03 | 5.29e-08 | 0.000444 | 3.06e-13 |
| Kepler 0.90 | BM6 | wall | 8169 | 1167 | 1.49e+03 | 2.56e-07 | 0.000341 | 4.38e-13 |
| Kepler 0.99 | FG6 | work | 98301 | 14043 | 2.1e+04 | 0.0354 | 0.0548 | 1.26e-12 |
| Kepler 0.99 | Y4 | wall | 125823 | 41941 | 2.68e+04 | 0.00187 | 0.864 | 4.79e-12 |
| Kepler 0.99 | FG6 | wall | 135863 | 19409 | 2.79e+04 | 0.000201 | 0.00353 | 4.26e-12 |
| Kepler 0.99 | Chin4 | wall | 136977 | 45659 | 2.81e+04 | 0.000163 | 0.0624 | 2.78e-12 |
| Kepler 0.99 | FG4 | wall | 99206 | 99206 | 2.83e+04 | 3.42e-05 | 0.0168 | 2.44e-12 |
| Kepler 0.99 | BM6 | wall | 147217 | 21031 | 2.84e+04 | 1.61e-05 | 0.0172 | 5.39e-12 |
| Solar | BM6 | work | 1199996 | 171428 | 117 | 1.59e-07 | 0.106 | 6.42e-14 |
| Solar | BM11 | work | 1200000 | 100000 | 120 | 8.01e-08 | 0.0463 | 4.07e-14 |
| Solar | Y4 | work | 1200000 | 400000 | 123 | 1.89e-05 | 0.0134 | 4.24e-14 |
| Solar | BM11 | work | 2400000 | 200000 | 240 | 1.27e-09 | 0.000726 | 1.04e-13 |
| Solar | BM6 | wall | 3477691 | 496813 | 344 | 5.4e-10 | 0.000603 | 7.36e-14 |
| Solar | BM11 | wall | 3506532 | 292211 | 353 | 1.3e-10 | 7.48e-05 | 1.72e-13 |
| Solar | BM6 | work | 4799998 | 685714 | 475 | 1.18e-10 | 0.00015 | 5.54e-14 |
| Solar | BM11 | work | 4800000 | 400000 | 478 | 1.97e-11 | 1.14e-05 | 1.61e-13 |
| Spin | RK4 | work | 240000 | 30000 | 3.08 | 0.107 | 3e-14 | 0.0106 |
| Spin | RK4 | work | 480000 | 60000 | 6.06 | 0.00344 | 5.36e-14 | 0.000338 |
| Spin | RK4 | long | 800000 | 100000 | 10.4 | 0.00026 | 6.42e-14 | 2.55e-05 |
| Spin | RK4 | work | 960000 | 120000 | 12.2 | 0.000106 | 8.48e-14 | 1.18e-05 |
| Spin | LF | long | 200100 | 100000 | 20.3 | 0.00151 | 2.88e-14 | 5.04e-14 |
| Spin | PEFRL | work | 239996 | 29987 | 21.6 | 1.02e-05 | 6.52e-14 | 4.91e-14 |
| Spin | BM6 | work | 239992 | 19991 | 21.7 | 7.04e-06 | 5.88e-14 | 4.35e-14 |
| Spin | BM11 | work | 239988 | 10904 | 21.9 | 3.48e-06 | 7.88e-14 | 4.17e-14 |
| Spin | PRK6 | work | 239992 | 19991 | 22.2 | 2.92e-06 | 5.93e-14 | 3.31e-14 |
| Spin | LF | work | 240000 | 119950 | 22.5 | 0.00112 | 4.77e-14 | 4.84e-14 |
| Spin | P6 | work | 239991 | 13187 | 22.6 | 0.000526 | 4.44e-14 | 5.73e-14 |
| Spin | P4 | work | 239995 | 39831 | 23 | 8.65e-05 | 5.43e-14 | 7.69e-14 |
| Spin | Y4 | work | 239998 | 39983 | 23.1 | 5.86e-05 | 5.69e-14 | 4.71e-14 |
| Spin | PRK10 | work | 240000 | 11995 | 23.4 | 3.43e-07 | 4.6e-14 | 6.06e-14 |
| Spin | Y6 | wall | 410160 | 29290 | 38.2 | 1.81e-07 | 5.84e-14 | 7.12e-14 |
| Spin | P6 | wall | 304503 | 16771 | 38.9 | 0.000143 | 3.06e-14 | 5.85e-14 |
| Spin | PRK10 | wall | 426920 | 21341 | 39.5 | 9.19e-09 | 7.68e-14 | 9.6e-14 |
| Spin | Y6 | work | 479992 | 34278 | 44 | 7.75e-08 | 5.75e-14 | 6.79e-14 |
| Spin | PRK10 | work | 480000 | 23995 | 45.5 | 4.07e-09 | 6.28e-14 | 7.11e-14 |
| Spin | Y6 | work | 959996 | 68564 | 85.9 | 1.14e-09 | 7.55e-14 | 1.64e-13 |
| Spin | PRK10 | work | 960000 | 47995 | 88.5 | 4.72e-11 | 9.43e-14 | 1.17e-13 |
| Spin | PRK10 | long | 2000100 | 100000 | 207 | 6.1e-13 | 1.3e-13 | 1.51e-13 |
| NLS | RK4 | work | 3072 | 383 | 5.47 | 4.55e-11 | 1.33e-08 | 1.52e-11 |
| NLS | Y6 | work | 3062 | 217 | 7.01 | 1.15e-13 | 1.29e-09 | 3.77e-14 |
| NLS | PEFRL | work | 3072 | 381 | 7.1 | 5.5e-14 | 1.6e-08 | 1.84e-14 |
| NLS | BM11 | work | 3066 | 139 | 7.16 | 1.44e-13 | 5.67e-11 | 4.64e-14 |
| NLS | BM6 | work | 3068 | 255 | 7.19 | 1.3e-13 | 6.57e-11 | 4.24e-14 |
| NLS | PRK10 | work | 6144 | 306 | 14.3 | 4.41e-13 | 1.86e-12 | 1.46e-13 |
| NLS | BM6 | work | 6140 | 511 | 14.3 | 3.73e-13 | 1.73e-11 | 1.25e-13 |
| NLS | BM11 | work | 6124 | 278 | 14.3 | 1.47e-13 | 9.13e-12 | 4.86e-14 |
| NLS | Y6 | work | 6142 | 437 | 14.4 | 4.35e-13 | 9.09e-12 | 1.45e-13 |
| NLS | RK4 | work | 12288 | 1535 | 21.5 | 4.98e-14 | 4.19e-11 | 1.58e-14 |
| NLS | Y6 | wall | 10538 | 751 | 24.5 | 1.36e-13 | 9.44e-12 | 4.46e-14 |
| NLS | RK4 | wall | 14160 | 1769 | 24.9 | 2.1e-14 | 1.95e-11 | 6.66e-15 |

### Repeat timings at fixed Kepler step counts
The CPU-15 repeat uses three independent trajectories in alternating method order, each with 10,000 periods. It keeps the original step counts and does not replace the main elapsed times. The errors were reproducible. Scheduling variation makes the timing spread material.


| e | Method | Steps/orbit | ms 1 | ms 2 | ms 3 | Median |
|---|---:|---:|---:|---:|---:|---:|
| 0.50 | Y4 | 239 | 181.79 | 206.06 | 180.33 | 181.79 |
| 0.50 | BM6 | 118 | 184.03 | 186.63 | 192.11 | 186.63 |
| 0.50 | BM11 | 70 | 183.51 | 182.3 | 188.78 | 183.51 |
| 0.50 | FG4 | 237 | 242.52 | 217.82 | 300.36 | 242.52 |
| 0.50 | Lift4 | 553 | 161.92 | 159.47 | 149.32 | 159.47 |
| 0.90 | Y4 | 2429 | 1754.51 | 1757.02 | 1794.15 | 1757.02 |
| 0.90 | BM6 | 1167 | 1683.86 | 1774.85 | 1752.53 | 1752.53 |
| 0.90 | BM11 | 690 | 1690.92 | 1801.12 | 1763.5 | 1763.5 |
| 0.90 | FG4 | 2559 | 1914.98 | 2347.68 | 2245.83 | 2245.83 |
| 0.90 | Lift4 | 6185 | 1574.7 | 1658.54 | 1663.01 | 1658.54 |

### Exact FFT pairs


| Method | FFTs | ms | LF ms | H | LF H | Phase | LF phase | Phase gain |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| P4 | 3072 | 7.24 | 7.4 | 1.06e-13 | 3.54e-11 | 1.17e-07 | 2.06e-05 | 175 |
| P6 | 3066 | 7.23 | 7.3 | 1.8e-13 | 3.58e-11 | 1.31e-07 | 2.07e-05 | 157 |
| P8 | 3066 | 8.55 | 7.34 | 0.00334 | 3.58e-11 | 6.88e-05 | 2.07e-05 | 0.3 |
| P4 | 6144 | 14.5 | 14.5 | 1.74e-13 | 2.12e-12 | 6.79e-09 | 5.11e-06 | 752 |
| P6 | 6144 | 14.6 | 14.5 | 3.99e-13 | 2.12e-12 | 1.48e-09 | 5.11e-06 | 3.46e+03 |
| P8 | 6144 | 14.7 | 14.6 | 3.68e-11 | 2.12e-12 | 6.35e-08 | 5.11e-06 | 80.5 |
| P4 | 12288 | 28.6 | 28.9 | 3.9e-14 | 3.98e-13 | 4e-10 | 1.27e-06 | 3.18e+03 |
| P6 | 12282 | 29.3 | 29.9 | 4.98e-13 | 5.07e-13 | 9.57e-12 | 1.27e-06 | 1.33e+05 |
| P8 | 12246 | 29 | 29.2 | 6.55e-13 | 1.1e-12 | 6e-10 | 1.28e-06 | 2.13e+03 |

### Spin at 100,000 steps


| Method | ms | H | Signed final H | Casimir | ΔS | Echo |
|---|---:|---:|---:|---:|---:|---:|
| RK4 | 10.4 | 0.00026 | 0.00026 | 2.55e-05 | 6.42e-14 | 8.26e-10 |
| LF | 20.3 | 0.00151 | -0.00115 | 5.04e-14 | 2.88e-14 | 2.78e-17 |
| Y4 | 59.4 | 1.03e-06 | -9.3e-07 | 1.09e-13 | 8.78e-14 | 1.11e-16 |
| Y6 | 139 | 6.88e-11 | 1.5e-11 | 1.48e-13 | 1.12e-13 | 1.92e-16 |
| PEFRL | 79.7 | 6.92e-08 | 6.76e-09 | 8.19e-14 | 1.38e-13 | 1.11e-16 |
| BM6 | 124 | 1.52e-08 | 2.4e-11 | 8.24e-14 | 2.05e-13 | 1.11e-16 |
| BM11 | 223 | 5.36e-10 | -1.66e-10 | 1.4e-13 | 1.48e-13 | 7.85e-17 |
| PRK6 | 118 | 7.6e-09 | -2.07e-09 | 1.29e-13 | 1.7e-13 | 5.55e-17 |
| PRK10 | 207 | 6.1e-13 | -1.48e-13 | 1.51e-13 | 1.3e-13 | 1.14e-16 |
| P4 | 59.7 | 1.35e-06 | -2.8e-07 | 9.38e-14 | 7.49e-14 | 1.24e-16 |
| P6 | 178 | 3.02e-09 | -1.12e-09 | 1.67e-13 | 1.6e-13 | 1.67e-16 |
| P8 | 554 | 1.67e-11 | 5.49e-12 | 2.85e-13 | 1.45e-13 | 6.38e-16 |

## Spin and NLS models

### Spin dynamics and the coadjoint double bracket

On the product of unit coadjoint orbits use
$\{F,G\}=\sum_i s_i\cdot(\partial_i F\times\partial_i G)$, with $L_H f=\{f,H\}$.
The eight-site periodic chain has $H=\sum_i s_i\cdot s_{i+1}$, with even starting indices in $A$ and odd in $B$. Each subflow consists of four disjoint pairs. For one pair $(i,j)$, $m=s_i+s_j$ is constant and $\dot s_i=m\times s_i$. Thus the exact time-$t$ map rotates both vectors by $t|m|$ about $m$, using the identity when $m=0$. With $v=m\times s_i$, the increment is
$$
\Delta s_i = \frac{\sin(t|m|)}{|m|}v+
\frac{1-\cos(t|m|)}{|m|^2}m\times v,\qquad \Delta s_j=-\Delta s_i .
$$
Each map is Hamiltonian on the product of spheres, preserving the orbit forms, total spin and every squared length in exact arithmetic. No normalization is applied. A spinor implementation can lift each rotation to $\exp(-it\,m\cdot\sigma/2)$ for Pauli matrices $\sigma$. The benchmark integrates the conservative spin equation. Damping in the Landau–Lifshitz–Gilbert equation changes the geometric claim.

The Jacobi identity gives $[L_A,L_B]=L_{\{B,A\}}$ and
$[L_B,[L_A,L_B]]=L_W$, where $W=\{B,\{A,B\}\}=-L_B^2 A$.
Along $B$, write $m_i$ for the sum of the two spins of the odd bond containing $i$, $v_i=m_i\times s_i$ and $w_i=m_i\times v_i$. The exact expression is
$$
W=-\sum_{i\ \mathrm{even}}(w_i\cdot s_{i+1}+2v_i\cdot v_{i+1}+s_i\cdot w_{i+1}).
$$
The middle term and the acceleration terms follow from differentiating the dot product twice. On the four-site example $(e_x,e_y,e_z,-e_y)$, repeated cross products give $(A,L_B A,L_B^2 A,L_B^3 A)=(0,-2,-2,16)$. At aligned spins all positive derivatives vanish. Thus $L_B W$ varies on the leaf and the third adjoint does not vanish. A modified kick that assumes commutation would be unjustified. The generic processors use only exact rotations.

The initial azimuth and height at site $j=0,\ldots,7$ are $0.35j+0.14j^2$ and $0.6\sin(2.3j)-0.2$. Spin runs end at $T=3000$. The long series has 100,000 steps with $h=0.03$. In `spin.csv`, `max_invariant` is the largest sampled $|s_i^2-1|$ across sites and `phase` stores the maximum Euclidean change of the total spin vector. This quantity does not certify a chaotic trajectory's phase. In `spin_extended.csv` the processed methods repeat the long test with 64-bit significands in C `long double`, recomputed initial data, half-angle evaluation and unmerged step boundaries, retaining the same double coefficients. It is a separate precision check, outside the timing comparisons. Its P4, P6 and P8 sampled Casimir errors were $6.96\times10^{-17},1.00\times10^{-16},1.21\times10^{-16}$, respectively. Those errors are below one **binary64** epsilon. The binary64 trajectories themselves accumulate much larger roundoff.

### NLS dynamics and spatial resolution control

The focusing equation $i u_t=-u_{xx}/2-|u|^2u$ has the line solution $u=\operatorname{sech}(x)e^{it/2}$, by $\operatorname{sech}''=\operatorname{sech}-2\operatorname{sech}^3$. Use periodic Fourier collocation at 256 points of $[-32,32)$, $T=8$, and a radix-2 FFT with unnormalized forward transform. Flow $A$ multiplies Fourier modes by $e^{-it k^2/2}$, $k=2\pi\ell/64$, and flow $B$ multiplies samples by $e^{it|u_j|^2}$. Each preserves discrete mass exactly before floating-point rounding. RK4 differentiates the same collocation system. With $\Delta x=64/N$, the recorded Hamiltonian and mass are
$$
H_N=\frac{\Delta x}{2}\left(\frac1N\sum_k k^2|\widehat u_k|^2-\sum_j |u_j|^4\right),\qquad
M_N=\Delta x\sum_j |u_j|^2.
$$
In `nls.csv`, `max_invariant` is the maximum relative change in $M_N=\|u\|_2^2$. A signed relative mass change $d$ gives relative norm change $d/(1+\sqrt{1+d})$. The final `phase` is the absolute principal angle of $e^{-iT/2}\sum_j \overline{u_j(0)}u_j(T)$ in radians. It includes spatial and finite-domain errors.

Running `CPU=6 ./fields_resolution.sh` generates `nls_resolution.csv`. The stationary defect is $\|\dot u(0)-iu(0)/2\|_2/\|u(0)\|_2$. At fixed box length, these signed phase errors for P6 illustrate cancellation between time and spatial errors.

| Grid | Stationary defect | 256 steps | 512 steps | 1024 steps | 2048 steps |
|---:|---:|---:|---:|---:|---:|
| 128 | 4.14e−4 | +2.36e−4 | +2.36e−4 | +2.36e−4 | +2.36e−4 |
| 256 | 4.28e−8 | −6.51e−9 | −8.97e−11 | +9.63e−12 | +1.21e−11 |
| 512 | 8.30e−14 | −6.52e−9 | −9.96e−11 | −4.62e−14 | +2.39e−12 |

Y6 and PRK10 also approach roughly $+10^{-11}$ radians on the 256-point grid. The especially small P6 residual on 512 points at 1024 steps increases again at 2048 steps. Small differences at this scale cannot establish an order or a speedup.

### Field timing and work counts

The `work` series uses the most steps within each cap. A spin sweep processes four bonds, so one RK4 step counts as eight sweep equivalents. A kinetic flow costs two individual FFTs, an NLS RK4 step eight FFTs, and each energy sample one forward transform. Consecutive equal generators at internal step boundaries are merged within each output interval. All processor operations count, including the inverse applied to a copy for every output. The `pair_P4`, `pair_P6` and `pair_P8` rows repeat Strang at exactly the corresponding achieved FFT count. No equal-cost assumption is made for local nonlinear phases or spin trigonometry.

Outputs occur at steps $\lfloor jn/m\rfloor$ for $j=1,\ldots,m$, $m=100$ for spin and $m=8$ for NLS. Energy columns give maximum sampled absolute and signed terminal changes divided by $|H(0)|$. These maxima can miss excursions between samples. The `reverse` column is the maximum sitewise Euclidean or complex error after one forward and one backward step from the initial state. Timing includes stage setup, kinetic phase tables, propagation, output decoding and diagnostics. It excludes common FFT roots, initial data and initial energy, reversal, calibration and file writes. Each time is a median of three trials with all three retained. The `wall` series estimates a step count from the middle work cap, rescales once after a pilot and reports the actual median against the 40 ms spin or 25 ms NLS target.

## Energy-preserving wave and KdV controls

An exact continuous flow conserves energy. A generic symplectic time step need not. To test a scheme with an energy identity, `avf.c` implements the N0 [average vector field method of Celledoni et al., 2012](https://arxiv.org/abs/1202.4555) and the same symmetric order-raising recursion. The local implementations and measurements are N1. On a periodic mesh of 24 sites with spacing one, take
$$
 z^+-z=hJ\bar g,\qquad \bar g=\int_0^1\nabla H((1-s)z+sz^+)\,ds,\qquad J^T=-J .
$$
Then $H(z^+)-H(z)=\bar g^T(z^+-z)=0$ in an exact solve. The update is consistent and symmetric on the branch continuous at zero, hence at least second order. Each signed substep of the composition preserves the same H. No general symplecticity claim is needed.

* **Sine-Gordon.** Use canonical J and $H=\sum_j[p_j^2/2+(u_{j+1}-u_j)^2/2+1-\cos u_j]$. Average the quadratic gradients at the midpoint. The local averaged potential derivative is $\sin((u+v)/2)\operatorname{sinc}((v-u)/2)$, with $v=u^+$ and $\operatorname{sinc}(0)=1$.
* **KdV.** Use the skew centered difference $(Jg)_j=(g_{j+1}-g_{j-1})/2$, $H=\sum_j[(u_{j+1}-u_j)^2/2-u_j^3]$. The averaged cubic gradient is $-(u^2+uv+v^2)$. This discretizes $u_t=-u_{xxx}-6uu_x$. The finite mesh has its own invariants and dispersion.

Use $x=2\pi j/24$, $u=.15\cos2x+.09\sin7x$, with $p=.25\cos5x$ for the wave. Each substep checks a max-norm Picard residual below $3\times10^{-16}$ in binary64 within 80 iterations. The finite-state discrepancy below compares against an order-eight run at 1024 steps on the same mesh. The full iteration counts, echoes and three step sizes are in [avf.csv](avf.csv). These are short time-integration controls to $T=8$, with no continuum-limit or matched-cost claim.

| System | Order | 128-step max relative H | 128-step state error | 256-step state error | 512-step state error |
|---|---:|---:|---:|---:|---:|
| KdV | 2 | 9.57e−14 | .00609 | .00152 | .000380 |
| KdV | 4 | 9.08e−14 | 1.44e−4 | 9.15e−6 | 5.74e−7 |
| KdV | 6 | 1.49e−13 | 7.02e−6 | 1.15e−7 | 1.83e−9 |
| KdV | 8 | 4.90e−13 | 5.33e−7 | 2.30e−9 | 1.05e−11 |
| Sine-Gordon | 2 | 6.16e−14 | .00274 | .000688 | .000172 |
| Sine-Gordon | 4 | 1.14e−13 | 2.58e−5 | 1.62e−6 | 1.02e−7 |
| Sine-Gordon | 6 | 2.05e−13 | 5.45e−7 | 8.71e−9 | 1.38e−10 |
| Sine-Gordon | 8 | 4.74e−13 | 1.88e−8 | 7.79e−11 | 2.92e−12 |

At order eight the 512-step wave run reached a maximum relative H change of 5.38e−12. Tighter time steps can accumulate more nonlinear-solve and rounding error. This illustrates why a small energy residual alone is an inadequate accuracy measure.

## Thermostats, dissipation and spinors

Two additional controls are in the verifier. They test specific geometric claims and do not benchmark a full molecular or learned system.

1. For $H=-s_z$ and damping coefficient $1/5$, evolve $s_z(t)=\tanh(\operatorname{atanh}s_z(0)+t/5)$, rotate $s_x+i s_y$ by $-t$, and scale its magnitude to $\sqrt{1-s_z(t)^2}$. Starting at $(.8,0,.6)$ the spin stays on the unit sphere while H falls from −.6 to −.75870109 at time 1.5. The area element in azimuth and height scales by $(1-s_z(t)^2)/(1-s_z(0)^2)$. This N0 constant-field Landau–Lifshitz control is a time-rescaled Gilbert case. For a lattice, pair rotations give the conservative split. A damping leg changes the structure.
2. For BAOAB on a unit-mass harmonic mode, take inverse temperature one, $\omega^2=9/4$, $h=1/4$. The half B kick subtracts $h\omega^2q/2$, the half A drift adds $hp/2$ to position and O scales p by $\rho$ with independent noise variance $1-\rho^2$. Exact Fraction covariance propagation for $\rho\in\{1,7/8,1/2\}$ fixes $(\operatorname{Var} q,\operatorname{Cov}(q,p),\operatorname{Var} p)=(4/9,0,247/256)$. This displays the kinetic bias even with the correct configurational variance. At $\rho=1$ this is an invariant covariance with no thermal mixing. For friction, calling the whole update symplectic would contradict its Jacobian. Reversible high-order conservative stages should be assessed separately from a thermostat's sampling error.

## Resolution, volume and reversibility in a nonlinear lattice

**The same final histogram entropy can hide different outcomes.** At step size 0.32, both FG4 and RK4 took a small cloud from one local histogram cell to many cells and back to one. After reversal FG4 put all 256 points in the original cell. RK4 put all 256 in a different cell.

### Model and shadow Hamiltonian

Use fixed ends $q_0=q_9=0$, $r_j=q_{j+1}-q_j$, and

$$
 H=\tfrac12\sum_{j=1}^8 p_j^2+
 V(q),\qquad V=\sum_{j=0}^8(r_j^2/2+r_j^4/4).
$$

Let $U_{jk}=\sqrt{2/9}\sin(\pi jk/9)$. Start at $q=1.4U_{:1}+0.45U_{:2}$, $p=0$. For the bond difference matrix $D$, the gradient is $g=D^T(r+r^3)$, and $K=V''=D^T\operatorname{diag}(1+3r^2)D$, with componentwise powers. FG4 uses the kick $p\gets p-hg+h^3Kg/12$. No dense Hessian is required.

For drift–kick–drift leapfrog (LF), the two third-degree log terms give $(2g^Tg-p^TKp)/24$ as the order-$h^2$ correction to the Hamiltonian. The modified kick subtracts $g^Tg/24$ from that coefficient. We therefore monitor, **on internal kernel variables**,

$$
 H_{[2]}=H+\frac{h^2}{24}(c\,g^Tg-p^TKp),\qquad c_{\mathrm{LF}}=2,\quad c_{\mathrm{FG4}}=1.
$$

The measured physical energy uses a decoded copy at every step. The shadow is a truncated series. The long-time interpretation requires a small step and controlled trajectories, as discussed by [Hairer, Lubich and Wanner, §§4–5](https://www.math.mcgill.ca/gantumur/docs/down/gniverlet.pdf). The underlying RK4 and LF formulas are N0. The combined comparison, implementation and diagnostics are N1.

Each row advances to $T=32{,}000$ in 100,000, 200,000 or 400,000 steps and then repeats with negative step. Each maximum is the largest absolute change from that observable's initial value, divided by physical $H_0$. Echo is the infinity norm of the full state error after both legs.

| Scheme | h | Physical max | Kernel max | Kernel shadow max | Forward log volume | Echo |
|---|---:|---:|---:|---:|---:|---:|
| LF | .32 | 6.302e−3 | 6.302e−3 | 4.550e−5 | 0 | 1.39e−12 |
| LF | .16 | 1.558e−3 | 1.558e−3 | 2.781e−6 | 0 | 2.33e−12 |
| LF | .08 | 3.887e−4 | 3.887e−4 | 1.735e−7 | 0 | 1.24e−12 |
| FG4 | .32 | 6.795e−6 | 4.077e−3 | 7.053e−6 | 0 | 3.21e−12 |
| FG4 | .16 | 4.232e−7 | 1.020e−3 | 4.427e−7 | 0 | 4.74e−12 |
| FG4 | .08 | 2.651e−8 | 2.551e−4 | 2.772e−8 | 0 | 5.31e−12 |
| RK4 | .32 | 8.632e−2 | NA | NA | −241.290 | .453 |
| RK4 | .16 | 3.567e−3 | NA | NA | −7.858 | .460 |
| RK4 | .08 | 1.146e−4 | NA | NA | −.248 | .0138 |

For FG4, halving the step gives slopes 1.999 and 2.000 on the uncorrected kernel energy, 3.994 and 3.998 on its shadow, and **4.005 and 3.997** on the physical energy. LF gives 2.016 and 2.003 on energy and 4.032 and 4.003 on the shadow. At $h=.32$, the FG4 physical maxima through times 320, 3,200 and 32,000 were 6.21e−6, 6.62e−6 and 6.79e−6. RK4 reached 1.08e−3, 1.08e−2 and 8.63e−2, ending with a loss of energy. This is an equal-step diagnostic. It makes no wall-time claim.

### Three entropy measurements

**Fine-grained volume.** For a smooth invertible map $F$ of a continuous density $\rho$, change of variables gives $S(F_*\rho)-S(\rho)=\mathbb E_\rho\log|\det DF|$ for differential entropy in nats. Hamiltonian flow has zero divergence, and every LF or FG4 shear including the processor has a block triangular Jacobian with unit diagonal. Their zero log volumes follow algebraically in real arithmetic. Floating-point rounding remains visible in the echoes.

For RK4 we propagate the derivative of each stage with the same stage weights using $Df=\left(\begin{smallmatrix}0&I\\-K&0\end{smallmatrix}\right)$. We reset the derivative to identity each step and sum each local log determinant by pivoted elimination. A centered difference check covers all 256 Jacobian entries at the initial point. At the origin the code also checks the determinant against $\prod_k(1-z_k^6/72+z_k^8/576)$, the squared RK4 stability moduli with $z_k=2h\sin(\pi k/18)$. The single-path column above measures local volume along a trajectory. The ensemble average below estimates a change in differential entropy under the invertibility hypothesis. Positive local determinants on the samples do not prove global injectivity. The numerical artifact here is **contraction**, so a universal claim of positive spurious entropy production would have the wrong sign.

**Modal entropy.** For $Q=U^Tq,P=U^Tp$, sum $(P_k^2+4\sin^2(\pi k/18)Q_k^2)/2$ into 2, 4 or 8 contiguous equal-size mode groups and normalize by the total harmonic energy. Compute $-\sum_b w_b\log w_b$ on these weights. This diagnostic omits the quartic interaction, a limitation of this [FPUT spectral entropy measure](https://pmc.ncbi.nlm.nih.gov/articles/PMC9954834/). For FG4 at $h=.08$, the three initial values were approximately $(0,0,.598645)$. They changed to $(.006154,.109368,.699110)$ at $T$, then returned within 3e−14 of their initial values. Eight-mode entropy already fell from .66088 at 28.8 to .63669 at 35.2. Redistribution is reversible and nonmonotone in this example.

**Local measurement.** Perturb all 16 initial coordinates in a cube of half-width .001 using points 1–256 of the [Halton sequence](https://doi.org/10.1007/BF01386213) in the first 16 prime bases. Measure the empirical Shannon entropy of the projected $(q_4,p_4)$ counts in nested square bins of width $d$, with one cell centered on the original unperturbed pair. All three entropies start at zero. Each entry below uses a forward horizon of 3,200 before the reverse leg. The final two columns test the finest grid after reversal.

| Scheme | h | Mean forward log volume | d=.125 | d=.025 | d=.005 | Echo entropy | Points in original cell |
|---|---:|---:|---:|---:|---:|---:|---:|
| FG4 | .32 | 0 | .691 | .714 | 2.585 | 0 | 256 |
| FG4 | .16 | 0 | .691 | .714 | 2.712 | 0 | 256 |
| FG4 | .08 | 0 | .691 | .714 | 2.712 | 0 | 256 |
| RK4 | .32 | −24.273 | 0 | .743 | 2.193 | 0 | 0 |
| RK4 | .16 | −.786 | .669 | .768 | 2.692 | .427 | 39 |

At .16, the two finest-grid forward entropies differ by only .020 nats although the volume and return tests separate the methods. Refining a nested histogram can itself raise count entropy. The physical comparison uses the **same bins over time**. The finite cloud, chosen origin and short chain limit interpretation. This experiment demonstrates reversible local spreading and a numerical source of apparent irreversibility. It establishes neither equipartition nor a continuum limit.

To reproduce both raw files, use a single CPU. The run used GCC 16.2.1 with a 256 MiB virtual-memory cap. The echo rows in `entropy.csv` retain the forward maxima and accumulate log volume across both legs.

```sh
export CUDA_VISIBLE_DEVICES=""
ulimit -v 262144
gcc -std=c11 -O3 -march=native -Wall -Wextra -Werror entropy.c -lm -o entropy
taskset -c 4 ./entropy > entropy.csv
taskset -c 4 ./entropy --ensemble > ensemble.csv
```

## Prior art and independent audit of published weights

**Attribution.** N0 covers published schemes and routine consequences. N1 covers the local implementations, cross-checks and measured comparisons against named baselines. N2 would require a defensible advance against comparable prior work. No N2 claim is made.

| Scheme or result | Tag and scope | Source |
|---|---|---|
| RK4, LF, Strang, symmetric composition and backward error analysis | N0. Symplecticity concerns the two-form. Long-time near-conservation needs small steps and regularity. | [Hairer, Lubich and Wanner, *Geometric Numerical Integration*, 2nd ed., 2006](https://doi.org/10.1007/3-540-30666-8) |
| Y4 / FR and Y6 | N0. Forest–Ruth and the fourth-order triple jump coincide with the same choice of outer flow. Y6 uses the seven-factor solution A. | [Forest and Ruth, 1990](https://doi.org/10.1016/0167-2789(90)90019-L), [Yoshida, 1990, Table 1](https://tlakoba.w3.uvm.edu/math6737/for_final_topics/SSM_1990_Yoshida.pdf) |
| PEFRL | N0. The position form has four forces per step. | [Omelyan, Mryglod and Folk, 2002, Eq. 20](https://arxiv.org/pdf/cond-mat/0110585#page=5), [journal version](https://doi.org/10.1016/S0010-4655(02)00451-4) |
| BM6, BM11, PRK6, PRK10 | N0. BM means the kick-first SRKN families with 6 and 11 stages in Table 3. The general PRK splittings in Table 2 have 6 and 10 stages. | [Blanes and Moan, 2002, p. 318](https://personales.upv.es/serblaza/2002JCAM.pdf#page=6) |
| Chin4, force gradients | N0. Forward fourth-order factorization with a cubic term in the central kick, and higher-order extensions. | [Chin, 1997](https://doi.org/10.1016/S0375-9601(97)00003-0), [Omelyan, Mryglod and Folk, 2002](https://doi.org/10.1103/PhysRevE.66.026701) |
| FG4 | N0 kernel of Takahashi–Imada type, N1 choice and test of a processor. The original quantum trace correction and the classical change of variables have different objectives. | [Takahashi and Imada, 1984](https://doi.org/10.1143/JPSJ.53.3765), [Hairer, McLachlan and Skeel, §1.2](https://www.unige.ch/~hairer/preprints/taka-imada.pdf#page=3), [Chambers, 2019](https://doi.org/10.1093/mnras/sty3447) |
| FG6, FG8 and P4, P6, P8 | N0 composition and conjugacy principles, N1 specific combinations and tests. High-order processed modified potentials already appear in the literature. | [Wisdom, Holman and Touma, *Symplectic Correctors*, 1996, Fields Institute Communications 10, 217–244](https://web.mit.edu/wisdom/www/Symplectic_Correctors.pdf), [Blanes, Casas and Ros, Table 1](https://personales.upv.es/serblaza/2000NAA.pdf#page=5) |
| Hamiltonian spin-pair rotations, split-step Fourier NLS, BAOAB | N0. Each has a different preserved structure. | [Frank, Huang and Leimkuhler, 1997](https://doi.org/10.1006/jcph.1997.5672), [Weideman and Herbst, 1986](https://doi.org/10.1137/0723033), [Leimkuhler and Matthews, 2013](https://doi.org/10.1093/amrx/abs010) |

### Rounded tables and nearby exact algebraic solutions

The standalone command `python3 -I -B -W error audit_published.py` reproduces `published_receipt.txt` without reading C code. It gives identical output in all three requested interpreter modes. It tests printed decimals as exact fractions, then isolates nearby algebraic solutions. In a family with extra parameters, fixing some at printed values selects one representative. This does not recover unknown extra digits of an author's optimizer. The C benchmark runs ordinary binary64 weights, with extra digits for Y6A.

The middle columns below are maximum absolute word defects through nominal order $p$, first in the free algebra and then after RKN reduction. The final column bounds **all** word defects through $p$ on each certified box, using the free algebra except for SRKN11b.

| Source table | p | Printed, free | Printed, RKN | Refined enclosure |
|---|---:|---:|---:|---:|
| Y6A | 6 | 1.50e−15 | 2.18e−15 | <1.38e−67 |
| PEFRL | 4 | 1.73e−17 | 1.73e−17 | <1.37e−71 |
| PRK6 | 4 | 3.84e−17 | 3.84e−17 | <1.03e−71 |
| PRK10 | 6 | 1.43e−16 | 1.43e−16 | <7.23e−69 |
| SRKN6b | 4 | 1.40e−16 | 1.40e−16 | <2.05e−71 |
| SRKN11b | 6 | 1.48e−5 | 5.93e−17 | <2.08e−69 |

**The distinction matters for spins and NLS.** For quadratic kinetic energy and a position potential, $[B,[B,[B,A]]]=0$. Substitute $ABBB\mapsto 3BABB-3BBAB+BBBA$ until no occurrence remains. With A before B, each substitution increases lexicographic order at fixed length and the leading word has no self-overlap, so reduction is unambiguous. SRKN11b has a generic degree-five residual. It is only a fourth-order baseline on unrestricted splits. PRK10 provides the general sixth-order comparison.

**Proof of isolation.** Coordinates $z$ are the independent left halves of the outer then inner coefficient arrays. Reflection and consistency fill the middle entry or pair. For Y6A they are the first three leapfrog weights in application order. For a palindrome the first unsatisfied defect is an odd-degree Lie element. The degree-three tests use AAB, ABB. At degree five use AAAAB, AAABB, AABAB, AABBB, ABABB, ABBBB. Lyndon brackets are triangular in these words. In the RKN quotient omit AABBB and ABBBB, the leading words of the two independent degree-five consequences of the relation. For Y6A use AAB, AAAAB, AABAB. Indeed, writing the log of leapfrog as $hF+h^3E_3+h^5E_5+\cdots$, the cubic error is a multiple of $E_3$. On its zero set the fifth-degree error lies in the span of $E_5,[F,[F,E_3]]$. The certified nonsingular three-row Jacobian implies that the last two tests have rank two on this span, by restricting to directions tangent to the first equation.

For the selected equations $f$, choose independent columns by pivoting and hold every other coordinate fixed. At each rational center $z_0$, invert the square Jacobian exactly to obtain $J^{-1}$. The closed infinity-norm box of radius $r=10^{-74}$ satisfies
$$
 \|J^{-1}f(z_0)\|_\infty<r/4,\qquad
 \|J^{-1}\|_\infty Lr<1/2.
$$
Here $L$ bounds the Hessian as a bilinear map. If $n$ coordinates vary, $s$ bounds the column sums of absolute stage derivatives, $C=\sum_i |c_i(z_0)|+nsr$, and $R$ bounds the absolute coefficient sum after reducing any single word, take
$$
 L=R(ns)^2\max_{0\le j\le p-3} C^j/j!.
$$
This follows by differentiating the exponential product twice and bounding absolute coefficient sums by the scalar exponential series. One derivative analogously gives $Rns\max_{0\le j\le p} C^j/j!$ for all words through $p+1$. Thus $z\mapsto z-J^{-1}f(z)$ contracts the box into itself, and the root has invertible Jacobian. It is isolated and algebraic since the system is polynomial over the rationals. The verifier also checks a nonzero degree-$p+1$ defect throughout each box. These bounds concern formal coefficients. They do not bound trajectory errors.

## Alignment with continuum and spinor dynamics

All three requested PRs were open at the read-only inspection on 2026-12-29. The links below pin the reviewed text. No upstream code was executed.

* [#101, research intake, 5cc964c](https://github.com/Foundation-0/continuum/blob/5cc964c906658bd801d3234088987227ef74d7a8/studies/entropic-madelung-equilibrium/README.md) distinguishes an exploratory transcript from a derivation, and stationary regularity from stability under perturbation.
* [#102, d440074](https://github.com/Foundation-0/continuum/blob/d4400746ee13ca42502dafcd284fb93db056e16d/studies/entropic-madelung-equilibrium/THEOREM.md) gives a vacuum counterexample to the original horizon mechanism. Finite-time lattice invariants here carry no implication for gravitational regularity, cosmic censorship or thermodynamic equilibrium.
* [#104, c0f35da, §6](https://github.com/Foundation-0/continuum/blob/c0f35dab73a16d5ab192cf0e0631540afb578397/studies/entropic-madelung-equilibrium/connections/CONNECTIONS.md#6-the-finite-resolution-identities) separates the one-step marginal defect from path memory. Let $\pi$ collect block masses, $\Pi$ average within blocks, $\Pi_\vee$ average within $P\vee\Phi^{-1}P$, and $\Phi_*$ push forward a finite probability law. Then
$$
 R\mu=\pi\Phi_*(\Pi_\vee\mu-\Pi\mu),\qquad
 \|R\mu\|_1\le\sqrt{2D(\Pi_\vee\mu\Vert\Pi\mu)}.
$$
Only masses of the source-destination intersections determine the next block marginal. The inequality follows from contraction and Pinsker in nats. For an exact example take $i\mapsto i+2\pmod8$, blocks $0,1,2,3$ and $4,5,6,7$. A point mass at zero has fine, refined and block-averaged entropies $0,\log2,\log4$, respectively, with $\|R\mu\|_1=1$. Equal mass at 0 and 2 instead gives zero defect while $D(\mu\Vert\Pi\mu)=\log2$. A projected histogram or modal entropy alone cannot estimate this closure error.

**Transfer to spinors.** For a pure quaternion $s$, rotation through $\theta$ about unit $u$ is $s\mapsto q s\bar q$ with $q=\cos(\theta/2)+u\sin(\theta/2)$. Both signs of $q\in S^3$ give the same spin. In a local scan script, the adjoint step divides $m s\bar m$ by $\|m\|^2+\epsilon$. Its norm factor is $\|m\|^2/(\|m\|^2+\epsilon)$. Test the pure rotation and the regularized readout separately. A local spinor flow guide also uses damped dynamics. A conservative rotation provides a control for its precession step. Neither the full estimator nor the driven network inherits a symplecticity claim.

For unit spins, adding $\alpha s\times(s\times\nabla H)$ gives $\dot H=-\alpha\|s\times\nabla H\|^2$ per site in the dissipative contribution. For canonical BAOAB with constant friction and a fixed Gaussian draw, $p\gets e^{-\gamma h}p+\eta$ in the O step scales the canonical two-form by $e^{-\gamma h}$ and phase volume by $e^{-d\gamma h}$ for $d$ momentum components. Reverse-time high-order stages cannot be applied naively to the stochastic step because its covariance contains $1-e^{-2\gamma h}$. Compare stationary sampling bias and autocorrelation for a thermostat. Reserve Casimir, volume and reversal tests for the corresponding conservative dynamics.

## Decision framework and staging plan

Why can higher order fail to buy both smaller energy and smaller phase errors per second? The leading error constant depends on the observable. A symplectic map can stay on a nearby energy surface with the wrong frequency. Conjugation can correct the coordinates while leaving the kernel's eigenvalues at a fixed point unchanged. The cost of observing corrected coordinates then determines how much step refinement fits in a time budget.

| Check | Evidence and decision |
|---|---|
| T1. Implementation | Trace a decoded state, check both processor directions, and compare the rational weight audit with the implemented family. A mislabeled SRKN11b or an energy measured on internal variables can imitate a loss of order. |
| T2. Objective | Require both phase and energy on the same run. Compare echoes with cell identities. Neither a small energy error nor a recovered histogram entropy certifies return of the state. |
| T3. Cost | Count force gradients and transforms separately and include decoding in timed output. Equal kernel force counts do not fix wall time, especially for dense output. |
| T4. Decision | Promote a multiplier only after both errors improve at least eightfold against the strongest applicable comparator at a common measured budget, with repeat timings and the same observation cadence. Retain a losing configuration as a regression case. |

1. **Foundation-0/physics0.** Stage a short methods note with links to coefficient enclosures, mutation checks, the pinned C harness and complete work tables. Follow the [hub's verification and project guidance](https://github.com/Foundation-0/physics0/blob/913468f093f82d869dc58b404039ea0a416cfb80/README.md). Keep larger code and raw receipts in a companion package. Label proofs, numerical evidence and unresolved performance questions separately.
2. **Foundation-0/continuum.** Stage an independent lattice study with the volume calculation, the eight-state example, the local histograms and all reverse runs. Add a check that detects a return to the wrong cell. Link the pinned section 6 of the connections document and keep the gravitational hypotheses outside the claim.
3. **Moissanite-Labs follow-up.** Propose CPU fixtures for quaternion sign invariance, the regularization factor and a friction sweep with fixed draws. Require a separate sampling study before changing any training or Langevin default. This is a proposed interface only.

## Reproduction and limits of the evidence

Work in the directory containing this document. The verification run used CPython 3.14.8 with mpmath 1.3.0 in a temporary virtual environment, since the system interpreter lacked mpmath. The two verifiers share no C implementation, generated coefficient data, benchmark output or test routines. They evaluate mathematics independently. The compiled refinement runs test the actual C variants separately. The Python tests are not a bit-level equivalence proof of the executable.

```bash
export CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
sha256sum -c SHA256SUMS
./replay.sh verify
./replay.sh
```

Each replay writes to a fresh temporary directory. When Python lacks mpmath, the launcher uses uv to install the pinned requirement into an isolated temporary environment. For offline use, set PYTHON to the absolute path of a Python executable with mpmath already installed. The full replay runs verification, all native experiments and fresh numerical tables. Override CPU with a single available logical CPU to serialize everything on that CPU. Recalibration can change step counts. The repeats retain the step counts used in this study. Narrative and summary claims refer only to the sealed run.

The C build needs Linux, GCC, taskset and libm. No FFT library or GPU is needed. The native benchmarks used single-core affinity per process, a virtual memory ceiling no higher than 1,250,000 KiB per main process, and small, fixed state arrays. The replay uses a 1 GiB ceiling and the isolated verifier launcher uses 512 MiB. Stages and arrays are statically bounded. The artifact set omits machine-specific executables. No run approached a problem size requiring 2 GiB. There is no measured whole-host peak RSS claim.

For a short compiled check, use a scratch copy and run

```bash
gcc -std=c11 -O3 -march=native -Wall -Wextra -Werror bench.c -lm -o bench
taskset -c 2 ./bench convergence
taskset -c 2 ./bench pilot
```

The native source includes common.h, kepler.h, lift.h, solar.h, fields.h and convergence.h. The pilot covers 20 nominal periods and is excluded from the results. A separate undefined-behavior sanitizer build completed the pilot and the short convergence grids. The main C modes and output files are as follows.

| Mode or source | Recorded CPU | Data |
|---|---:|---|
| kepler | 3 | [Force ladders and wall runs](kepler.csv) |
| eccentric, repeats | 15 | [High-e pilots and wall runs](eccentric.csv), [repeat trials](repeats.csv) |
| lift, refine | 2, 11 | [Cotangent processor](lift.csv), [additional high-e runs](refine.csv) |
| solar | 15 | [Six-body curves](solar.csv), [longitude reference](solar_reference.txt) |
| fields | 15 | [Spin](spin.csv), [extended precision](spin_extended.csv), [NLS](nls.csv) |
| fields_resolution.sh | 6 | [Grid study](nls_resolution.csv) |
| convergence, avf.c | 2 | [Binary64 slopes](convergence.csv), [wave and KdV](avf.csv) |
| entropy.c | 4 | [FPUT history](entropy.csv), [ensemble](ensemble.csv) |

[The published coefficient receipt](published_receipt.txt) contains the rational centers, radii and bounds. The three independent R4 logs include all root endpoints. Running `python3 -I -B tables.py` prints the data-driven tables. The report assembles the Markdown sections, data tables and the SVG figure. SHA256SUMS covers the resulting report, the numerical and editorial source files, logs produced by the study and all datasets. It excludes itself and the pre-existing live orchestration log, which continues to change outside this study.

The Markdown is the primary report. The accompanying HTML reader embeds the chart and uses native MathML. An HTML reader view can be generated from the Markdown with Pandoc. SHA256SUMS covers all study files.
