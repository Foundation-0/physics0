# Exact equilibrium, finite reconstruction, and observer inversion

This manuscript proves exact rational theorems about two finite observation models. Part I concerns a bijective map T on a finite set X observed through a surjective partition pi. Part II concerns a rational linear medium M observed through a rational matrix O. All computations use integer and fraction arithmetic.

Scope accounting follows three classes. N0 marks established results or direct consequences of standard identities. N1 marks additional exact derivations proved here without claiming research priority. N2 marks proposed assertions that fail as stated or require additional hypotheses.

## 1. Exact coarse-graining theorem (N0)

Let X be a finite set of cardinality N, T a bijection on X, and pi a surjection onto Y of cardinality m < N. Write F_i = pi^{-1}(i) and n_i = |F_i|. Define integer transition counts C_ij = |F_i cap T^{-1} F_j|. The coarse transition matrix is P_ij = C_ij / n_i. The invariant microstate distribution is uniform, projecting to mu_i = n_i / N.

### Theorem 1. Collision defect

Define Delta_coll = 1 - (1/N) sum_{i,j} n_i P_ij^2. Then

Delta_coll = (2/N) sum_i (1/n_i) sum_{j < l} C_ij C_il,

and the following are equivalent: Delta_coll = 0; every row of P is a point mass; there exists f with pi T = f pi; the partition into fibers is permuted by T. Moreover f is a permutation.

Proof. Each row satisfies sum_j C_ij = n_i. Then n_i^2 - sum_j C_ij^2 = 2 sum_{j < l} C_ij C_il. Substitution yields the identity. Every term is nonnegative. The defect vanishes precisely when each row has exactly one nonzero count, giving a unique f with T(F_i) subseteq F_{f(i)}. Surjectivity of T and pi makes f surjective, hence bijective on a finite set. Then T(F_i) = F_{f(i)}. The converse is immediate.

Under stationary sampling of a coarse state i with probability mu_i and two independent uniform microstates from F_i, Delta_coll equals the probability that pi(Tx) differs from pi(Tx'). This is an exact rational prediction ambiguity. The bound 0 <= Delta_coll <= 1 - 1/m holds because each probability row satisfies sum_j P_ij^2 >= 1/m.

### Theorem 2. Stationarity and double stochasticity

For every partition, mu P = mu. If all fibers have equal cardinality, P is doubly stochastic.

Proof. Bijectivity gives sum_j C_ij = n_i and sum_i C_ij = n_j. Then (mu P)_j = sum_i (n_i/N)(C_ij/n_i) = (1/N) sum_i C_ij = n_j/N = mu_j. When every n_i = n, column sums are (1/n) sum_i C_ij = 1.

Detailed balance means mu_i P_ij = mu_j P_ji, which by substitution is equivalent to C_ij = C_ji for all i, j. Bijectivity imposes equal incoming and outgoing totals but not pairwise symmetry.

### Minimal detailed-balance counterexample (N2)

Take X = (Z/2Z)^2 with T = [[0,1],[1,1]] mod 2. The orbit structure is 00 -> 00 and 01 -> 11 -> 10 -> 01. Choose fibers F_0 = {00,11}, F_1 = {10}, F_2 = {01}. Then

C = [[1,1,0],[0,0,1],[1,0,0]],
P = [[1/2,1/2,0],[0,0,1],[1,0,0]],
mu = (1/2,1/4,1/4).

Directly, mu P = mu and Delta_coll = 1/4. Yet mu_0 P_01 = 1/4 while mu_1 P_10 = 0. Detailed balance fails. This is minimal among proper coarse-grainings since stationary two-state kernels always satisfy detailed balance, requiring m >= 3 and N >= 4.

### Equal-fiber counterexample (N2)

Take six microstates with T = (0 1 2)(3)(4)(5) and fibers F_i = {i, i+3} for i = 0,1,2. Then

P = (1/2) [[1,1,0],[0,1,1],[1,0,1]].

This kernel is doubly stochastic with Delta_coll = 1/2, while detailed balance fails since P_01 = 1/2 but P_10 = 0.

### Physical limitation

A finite permutation preserves microscopic ensemble entropy, and every deterministic observation has zero asymptotic entropy rate. At most N distinct observation histories exist regardless of length. Delta_coll > 0 measures finite-resolution prediction uncertainty, not positive thermodynamic entropy production.

## 2. Exact finite delay reconstruction (N1)

Define the delay map Phi_k(x) = (pi(x), pi(Tx), ..., pi(T^{k-1}x)). Write H_k = Phi_k(X) and D_k = |H_k|. For an observed word w, let n_w = |Phi_k^{-1}(w)| and n_{wa} = |Phi_{k+1}^{-1}(wa)|. Define the branching excess B_k = sum_w (|{a : n_{wa} > 0}| - 1) = D_{k+1} - D_k and the collision defect Delta_k = 1 - (1/N) sum_{w,a} n_{wa}^2 / n_w.

The argument of Theorem 1 gives Delta_k = 0 iff B_k = 0 iff D_{k+1} = D_k.

### Theorem 3. Finite stabilization

Define prediction depth h = min{k >= 1 : B_k = 0}. Then h <= N - m + 1. Once B_h = 0, we have D_{h+t} = D_h, B_{h+t} = 0, and Delta_{h+t} = 0 for all t >= 0.

Proof. If B_h = 0, every realized length-h word has a unique successor symbol. Two states with equal length-h histories agree at time h, and their shifted length-h histories agree as well. Induction gives agreement at every future time. Before stabilization each increase of D_k is at least one. Since D_1 = m and D_k <= N, at most N - m strict increases occur.

A further identity is sum_{k=1}^{h-1} B_k = D_h - m. With D_infty = D_h, the residual loss N - D_infty = N - m - sum_{k=1}^{h-1} B_k counts indistinguishable state classes.

Under the stationary uniform distribution, Delta_{k+1} <= Delta_k. The next-symbol distribution conditional on a length-k suffix is a weighted mixture of distributions conditional on length-(k+1) histories.

For probability vectors p_j and weights alpha_j summing to one, sum_j alpha_j ||p_j||^2 - ||sum_j alpha_j p_j||^2 = (1/2) sum_{i,j} alpha_i alpha_j ||p_i - p_j||^2 >= 0. Stationarity identifies the suffix problem with the original length-k problem.

### Theorem 4. Sharp reconstruction bounds

Define k* = min{k : Phi_k injective}, with k* = infinity when no such k exists. For 2 <= m < N, whenever k* < infinity,

min{k : m^k >= N} <= k* <= N - m + 1.

Both bounds are attainable for every admissible pair (N, m).

Proof of bounds. At most m^k length-k words exist, so injectivity requires N <= m^k. For the upper bound, if reconstruction is possible then stabilization cannot occur before D_k = N. Apply Theorem 3.

Sharp upper-bound construction. Let T be a single cycle of length N. Put a = N - m + 1. Color successive points by the cyclic word 0^a 1 2 ... (m-1).

For 1 <= k <= a, all starts whose entire length-k window lies in the zero run give the same word. There are exactly a - k + 1 such starts. Every remaining window contains a nonzero symbol occurring exactly once, so its position identifies the start. Hence D_k = N - (a - k + 1) + 1 = m + k - 1. In particular D_{a-1} = N - 1 and D_a = N, giving k* = N - m + 1.

Sharp lower-bound construction. Let K = min{j : m^j >= N}. Construct nonnegative integer multiplicities c_j(w) on words of length j with total N, any two differing by at most one, and prefix and suffix marginals both equal to c_{j-1}. For j = 1, distribute N evenly over m letters.

Given c_j, for each middle word u of length j-1 construct an m by m integer matrix with entries c_{j+1}(aub), row sums c_j(au), and column sums c_j(ub). Set q = floor(N / m^{j+1}). Begin each entry at q. The remaining row and column degrees lie in {0,...,m} and are balanced.

A binary matrix with these degrees exists by sorting columns in descending desired degree, visiting rows in order, and placing ones in cyclically consecutive columns. At length K every multiplicity is zero or one. Regard each occupied length-K word as a state.

Match states ending in each length-(K-1) word bijectively to states beginning in it. The combined matching defines a permutation T. Let pi read the first letter. The overlap condition ensures the first K observations reproduce the defining word. Balanced multiplicities give D_j = min(N, m^j) at every earlier depth, so k* = K.

For m = 1 and N > 1, h = 1 and k* = infinity. Prediction is perfect while no microstate can be identified.

## 3. Exact symmetry-obstruction theorem (N1)

Let Cent(T) = {sigma in S_X : sigma T = T sigma} and G_pi = {sigma in Cent(T) : pi sigma = pi}.

### Theorem 5. Complete obstruction criterion

k* = infinity if and only if G_pi is nontrivial. Equivalently, Phi_{N-m+1} is injective if and only if G_pi = {id}.

Proof. Suppose sigma != id belongs to G_pi. Choose x with sigma x != x. For every t >= 0, pi(T^t sigma x) = pi(sigma T^t x) = pi(T^t x). Two distinct states have identical histories of every length.

Conversely, suppose reconstruction fails. By finite stabilization there exist distinct x, y with pi(T^t x) = pi(T^t y) for all t >= 0.

If x and y lie on the same cycle, write y = T^a x with nontrivial shift. Define sigma = T^a on that cycle and identity elsewhere. It commutes with T and preserves every observed symbol.

If x and y lie on different cycles of lengths p and q, their common infinite observation sequence is periodic with least period r dividing both p and q. If p > r, the shift T^r on the first cycle is a nonidentity observation-preserving symmetry. The same holds when q > r.

The remaining case p = q = r is handled by exchanging the two cycles via T^i x <-> T^i y for 0 <= i < r and fixing all other states. This exchanges equal observation symbols and commutes with T.

Scope. This theorem uses the full permutation centralizer. Restricting sigma to linear or symplectic transformations requires separate justification for the converse.

### Algebraic torus witnesses

Consider T_b = [[1,b],[0,1]] in SL_2(Z/qZ) with pi(x,y) = x. Then T_b^t(x,y) = (x + tby, y). Put g = gcd(b,q).

The complete history determines x and by. There are exactly g possible values of y for every realized by. Hence D_1 = q, D_k = q^2/g for k >= 2, and Delta_coll = 1 - g/q. Therefore k* = 2 when g = 1 and k* = infinity when g > 1.

When g > 1, the translation sigma(x,y) = (x, y + q/g) commutes with T_b, preserves pi, and is nontrivial.

Observing y instead gives Delta_coll = 0 and k* = infinity.

### Minimal branching obstruction

On the four-state shear, label two fixed points and one point of the two-cycle by zero and the remaining point by one. With T = (0)(1)(2 3) and pi = (0,0,0,1), we have D_1 = 2, D_2 = 3, D_k = 3 for k >= 2, and Delta_coll = 1/3. Exchanging the two fixed points is a hidden symmetry. This is minimal for positive branching with permanent reconstruction failure, since for N = 3, m = 2 positive branching forces D_2 = 3.

### Reversible binary shift

Take X = {0,1}^l with T the cyclic left shift. For pi(x) = x_0, D_k = 2^{min(k,l)} and k* = l. For l >= 2, Delta_coll = 1/2, achieving the information-theoretic lower bound. For pi'(x) = x_0 xor x_1, the first l-1 successive differences determine the word up to its initial bit. Thus D_k = 2^{min(k,l-1)}, h = l-1, and k* = infinity. The complement transformation sigma(x) = x xor (1,...,1) is the hidden symmetry.

### Exhaustive finite census

The program enumerates every permutation and every unlabeled non-discrete partition of labeled sets through N = 5. Three mutually exclusive outcome counts are recorded: C_0 for deterministic coarse factors, C_1 for branching systems with finite microstate recovery, and C_2 for branching systems with permanent hidden ambiguity.

| N | C_0 | C_1 | C_2 | Total |
|---:|---:|---:|---:|---:|
| 2 | 2 | 0 | 0 | 2 |
| 3 | 12 | 12 | 0 | 24 |
| 4 | 96 | 216 | 24 | 336 |
| 5 | 720 | 4,320 | 1,080 | 6,120 |
| Total | 830 | 4,548 | 1,104 | 6,482 |

For every case the program independently enumerates fiber-preserving candidate permutations and checks the centralizer obstruction. All 6,482 cases passed.

## 4. Exact observer-medium inversion (N0)

Let M = M_L ... M_1 be a rational d by d matrix and O a rational r by d matrix. Define the observability matrix A_k with blocks O, OM, ..., OM^{k-1}. Observed data satisfy Y_k = A_k s_0 + epsilon. No invertibility assumption on individual propagation stages is needed.

### Theorem 6. Cayley-Hamilton cutoff

Let K_k = ker A_k. Then K_d = K_{d+1} = ... = cap_{t >= 0} ker(OM^t). Full state reconstruction is possible precisely when rank(A_d) = d.

Proof. The characteristic polynomial of M is p(z) = z^d + sum_{j=0}^{d-1} a_j z^j. Cayley-Hamilton gives M^d = -sum_{j=0}^{d-1} a_j M^j. Multiplying by O expresses OM^d as a linear combination of the first d blocks. Repeated multiplication expresses every subsequent block similarly. No later observation introduces a new row direction.

If the minimal polynomial of M has degree nu, the same cutoff holds at nu. If s = rank(O) > 0, an observable system satisfies ceil(d/s) <= k_obs <= d - s + 1.

The lower bound follows because each block contributes at most s independent rows. For the upper bound, a rank plateau makes the accumulated row space invariant under right multiplication by M, so it cannot grow later. Before full rank each step must increase rank by at least one. The universal cutoff d is sharp for a single-coordinate observer of a cyclic coordinate permutation.

Over a splitting field, observability is equivalent to: Mv = lambda v and Ov = 0 implies v = 0. Any invisible eigenvector is invisible at every time. Conversely, K_d is M-invariant, and if nonzero its scalar extension contains an eigenvector of the restricted operator. The rational rank test itself requires no extension field.

### Theorem 7. Rational gauge decomposition

Set A = A_k and K = ker A. Using the ordinary rational Euclidean inner product, define V_rec = K^perp = im A^T. Then Q^d = V_rec direct-sum K. At k >= d this is the permanent observable-unobservable decomposition.

Proof. Every A^T z is orthogonal to every v in K since v^T A^T z = (Av)^T z = 0. Rank-nullity gives complementary dimensions. An element in both spaces is orthogonal to itself, so its sum of squared rational coordinates vanishes and it must be zero.

Every state decomposes uniquely as s_0 = s_rec + s_gauge with A s_0 = A s_rec. No observer using these measurements can distinguish states differing by an element of K.

### Theorem 8. Exact rational minimum-norm inverse

Let W be a rational symmetric positive-definite matrix on observation space. If A has full column rank, then R_W = (A^T W A)^{-1} A^T W satisfies R_W A = I_d. All entries are rational.

At deficient rank, choose any rational matrix U whose columns form a basis of V_rec and put C = A U. The correct formula is R_W = U (C^T W C)^{-1} C^T W. For zero rank, take R_W = 0.

Proof. The restriction of A to V_rec is injective, so C has full column rank. Every candidate signal is s = Uz + v with v in K. The weighted residual (As - Y)^T W (As - Y) = (Cz - Y)^T W (Cz - Y).

The unique minimizing coordinate vector satisfies the normal equations C^T W C z = C^T W Y. The Gram matrix is positive definite, giving z = (C^T W C)^{-1} C^T W Y. The kernel component does not affect the residual. Orthogonality shows the unique minimum-Euclidean-norm minimizing signal has v = 0. All steps are rational.

The resulting operators satisfy A R A = A, R A R = R, (RA)^T = RA, and (WAR)^T = WAR. For W = I these are the Moore-Penrose equations. In particular RA is the orthogonal projector onto V_rec.

### Rank-deficient witness

Take M = I_2, O = (1,1), k = 2. Then A = [[1,1],[1,1]]. Its ordinary Gram inverse does not exist. Nonetheless A^+ = (1/4)[[1,1],[1,1]] and A^+ A = (1/2)[[1,1],[1,1]]. Thus V_rec = span{(1,1)} and K = span{(1,-1)}. The signal (3,1)^T produces measurements (4,4)^T. Its minimum-norm reconstruction is (2,2)^T.

### Weighted witness

Take M = diag(1,0), O = (1,1), A = [[1,1],[1,0],[1,0]], W = diag(1,2,3). Exact inversion yields

R_W = [[0, 2/5, 3/5], [1, -2/5, -3/5]].

Direct multiplication gives R_W A = I_2.

## 5. Exact noise-amplification law (N0)

Assume A has full column rank and W = I. Let G_k = A_k^T A_k and R_k = G_k^{-1} A_k^T. Define the rational squared amplification amp_k = ||R_k||_F^2.

### Theorem 9. Trace identity

amp_k = Tr(G_k^{-1}). For every deterministic error vector, ||R_k epsilon||^2 <= amp_k ||epsilon||^2. For zero-mean noise with covariance sigma^2 I, the exact mean squared error is E||s_hat - s_0||^2 = sigma^2 Tr(G_k^{-1}).

Proof. R_k R_k^T = G_k^{-1} A_k^T A_k G_k^{-1} = G_k^{-1}. Taking traces gives the identity. Cauchy-Schwarz applied to each row of R_k proves the deterministic inequality. Finally, E||R_k epsilon||^2 = Tr(R_k E[epsilon epsilon^T] R_k^T) = sigma^2 Tr(G_k^{-1}).

For rational positive-definite covariance Sigma, choosing W = Sigma^{-1} gives Cov(s_hat - s_0) = (A^T Sigma^{-1} A)^{-1}.

A scale-invariant squared Frobenius condition measure is kappa_F^2(A) = Tr(A^T A) Tr((A^T A)^{-1}). For full column rank, kappa_F^2(A) >= d^2 with equality precisely when A^T A is a scalar multiple of I_d.

More observations cannot worsen white-noise amplification. Write H = OM^k. Then G_{k+1} = G_k + H^T H. For full-rank G_k, the inverse update gives G_k^{-1} - G_{k+1}^{-1} = G_k^{-1} H^T (I + H G_k^{-1} H^T)^{-1} H G_k^{-1}, which is positive semidefinite. Consequently amp_{k+1} <= amp_k, with equality precisely when H = 0.

### Coordinate-exchange medium

Consider M = [[0,1],[1,0]] with O = (1,0). At depth two, A_2 = I_2. Both coordinates are fully recovered despite the single-coordinate observer. For arbitrary k >= 2, G_k = diag(ceil(k/2), floor(k/2)), giving amp_k = 1/ceil(k/2) + 1/floor(k/2). At even k, amp_k = 4/k. The medium M = I_2 with this observer leaves the second coordinate permanently invisible.

### Exact two-mode spectral-gap law (N1)

Consider M_b = diag(1,b) with O = (1,1). Let S_1 = sum_{t=0}^{k-1} b^t and S_2 = sum_{t=0}^{k-1} b^{2t}. Then

G_k = [[k, S_1], [S_1, S_2]],
det G_k = k S_2 - S_1^2 = sum_{0 <= i < j < k} (b^i - b^j)^2.

For k >= 2, full reconstruction is possible precisely when b != 1. Moreover,

amp_k = (k + S_2) / sum_{i < j} (b^i - b^j)^2.

At k = 2, A_2 = [[1,1],[1,b]] and R_2 = (1/(b-1)) [[b,-1],[-1,1]]. Writing g = |1-b| for the rational spectral separation,

amp_2 = (3 + b^2) / g^2.

Verified values: b = 0 gives 3; b = 1/2 gives 13; b = 9/10 gives 381; b = 99/100 gives 39,801. All were verified by exact Gram inversion.

For arbitrary k, every difference factors as b^i - b^j = (1-b) b^i sum_{a=0}^{j-i-1} b^a for i < j. Therefore amp_k = (k + S_2) / (g^2 Q_k(b)) where Q_k(b) = sum_{i<j} b^{2i} (sum_{a=0}^{j-i-1} b^a)^2. This separates the inverse-square spectral-gap factor from temporal accumulation. The law applies to the specified two-mode observation geometry and cannot be generalized using eigenvalue separation alone.

## 6. Exact link between resolution and reconstruction error (N1)

An error formula requires a prior or signal ensemble, a loss function, and a quantizer. Choose a uniform finite codebook S subseteq Q^d with |S| = N. Let each scalar observation be quantized into m bins. With r observer coordinates and k time steps, the complete quantized history is w(s) = Q_m(A_k s). There are at most m^{rk} possible words.

For each nonempty observation cell S_w, define n_w = |S_w| and s_bar_w = (1/n_w) sum_{s in S_w} s.

### Theorem 10. Exact minimum reconstruction risk

Under squared Euclidean loss, the optimal estimator is s_hat(w) = s_bar_w. Its risk is

E_{m,k} = (1/N) sum_w sum_{s in S_w} ||s - s_bar_w||^2
= (1/(2N)) sum_w (1/n_w) sum_{s,t in S_w} ||s - t||^2.

Proof. For an arbitrary reconstruction a_w, sum_{s in S_w} ||s - a_w||^2 = sum_{s in S_w} ||s - s_bar_w||^2 + n_w ||s_bar_w - a_w||^2. The unique minimizer is s_bar_w. Expanding pairwise squared distances gives sum_{s,t} ||s-t||^2 = 2 n_w sum_s ||s - s_bar_w||^2.

This yields E_{m,k} = 0 if and only if Q_m A_k is injective on S.

Define delta^2 = min_{s != t in S} ||s - t||^2 and D_{m,k} = |{w(s) : s in S}|. Each cell contains n_w(n_w - 1) ordered pairs of distinct states. Consequently,

E_{m,k} >= (delta^2 / (2N)) (N - D_{m,k}) >= (delta^2 / (2N)) max(0, N - m^{rk}).

For the finite permutation problem, the optimal probability of correctly identifying a uniformly chosen microstate is p_correct(k) = D_k / N = (m + sum_{j=1}^{k-1} B_j) / N. Each nonempty observation cell contributes exactly 1/N. The exact improvement from one additional observation is p_correct(k+1) - p_correct(k) = B_k / N.

### Exact gauge-resolution-medium decomposition

Let A = A_k, R = A^+, P = R A. For each observation cell, write u_s = s - s_bar_w and z_s = A u_s. Because P is an orthogonal projector, u_s = (I-P) u_s + R z_s is an orthogonal decomposition. Therefore

E_{m,k} = E_gauge + Tr(R Sigma_{m,k} R^T),

where E_gauge = (1/N) sum_w sum_{s in S_w} ||(I-P)(s - s_bar_w)||^2 and Sigma_{m,k} = (1/N) sum_w sum_{s in S_w} z_s z_s^T.

The first term records hidden state variation. The second records variation in unquantized measurements that remains inside each quantized observation cell, transformed by the reconstruction operator.

Suppose all scalar observations lie in [-H, H] with equal-width bins of width eta = 2H/m. The variance of any scalar supported on an interval of width eta is at most eta^2/4. Hence Tr(Sigma_{m,k}) <= r k H^2 / m^2. Using the Frobenius amplification inequality,

E_{m,k} <= E_gauge + (r k H^2 / m^2) ||A_k^+||_F^2.

In the full-rank case this becomes

(delta^2 / (2N)) max(0, N - m^{rk}) <= E_{m,k} <= (r k H^2 / m^2) Tr(G_k^{-1}).

For the two-mode medium, E_{m,k} <= k H^2 (k + S_2) / (m^2 g^2 Q_k(b)). At k = 2, E_{m,2} <= 2 H^2 (3 + b^2) / (m^2 g^2).

## 7. Falsification of a universal scalar spectral-gap law (N2)

Use the codebook S = {(-1,-1), (-1,1), (1,-1), (1,1)}, observer O = (1,1), and window k = 2. Consider three media:

M_A = diag(1, 1/2),
M_B = [[3/4, 1/4], [1/4, 3/4]],
M_C = [[1, -3/2], [0, 1/2]].

All three have eigenvalues 1 and 1/2. Their spectral separation is exactly 1/2. Their observation matrices are

A_A = [[1,1],[1,1/2]],
A_B = [[1,1],[1,1]],
A_C = [[1,1],[1,-1]].

Quantize scalar measurements on [-2,2] using Q_m(v) = min(m-1, floor(m(v+2)/4)). Exact enumeration gives minimum mean squared reconstruction errors:

| Medium | Rank | Gap | m=2 | m=3 | m=4 |
|---|---:|---:|---:|---:|---:|
| M_A | 2 | 1/2 | 1/2 | 1 | 0 |
| M_B | 1 | 1/2 | 4/3 | 1 | 1 |
| M_C | 2 | 1/2 | 1/2 | 0 | 0 |

The full-rank channels A_A and A_C yield different risks at m = 3 despite identical m, k, observer, eigenvalues, codebook, and quantizer. Hence no universal function E = F(m, k, spectral gap) can exist. The actual observation geometry matters.

This example also shows why increasing the number of bins need not monotonically improve error when quantizer boundaries move. Monotonicity is guaranteed for nested refinements.

## 8. Synthesis

The common mathematical object underlying both problems is the equivalence relation induced by complete observations. For reversible finite dynamics, x ~ y iff pi(T^t x) = pi(T^t y) for all t >= 0. For rational linear dynamics, s ~ s' iff s - s' is in ker A_d. For quantized observation, s ~ s' iff Q_m(A_k s) = Q_m(A_k s'). The permanent observation classes determine the exact limit of recoverability.

| Property | Finite reversible system | Rational linear medium |
|---|---|---|
| Observation refinement | D_k increases | rank A_k increases |
| Stabilization cutoff | N - m + 1 | d |
| Permanent ambiguity | Identical infinite words | Kernel of A_d |
| Obstruction | Observation-preserving centralizer symmetry | Invisible invariant subspace |
| Exact reconstruction | Singleton history cells | Full column rank |
| Finite-resolution uncertainty | Collision defect | Within-cell covariance |
| Noise sensitivity | Cell geometry | Inverse Gram trace |

The strongest justified physical conclusions are these. Reversible microscopic dynamics can generate positive finite-resolution prediction ambiguity at exact macroscopic equilibrium. Finite observation histories always restore deterministic prediction in a finite reversible system.

Complete microstate recovery additionally requires the absence of hidden observational symmetries. A spatially localized observer can recover an entire multidimensional latent state through temporal measurements precisely when the accumulated observations separate its degrees of freedom.

Medium inversion has a mathematically unavoidable noise cost, the exact white-noise cost being the inverse Gram trace. Resolution, observation time, and spectral separation interact through observation geometry, and their scalar values alone cannot determine reconstruction accuracy.

Extending these statements to thermodynamic entropy production, continuous phase spaces, or physical spacetime propagation would require additional physical assumptions beyond the finite models proved here.
