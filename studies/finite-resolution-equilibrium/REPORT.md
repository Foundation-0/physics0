# Finite-resolution equilibrium: exact identities and obstructions

Draft study for collaboration alongside the Foundation-0/continuum entropic Madelung program. Every identity below is checked in exact rational or symbolic arithmetic. The results are classical facts applied to a common finite-resolution setting; no priority is claimed.

## 1. Entropy at finite resolution

Let `X` be a finite set, `Phi` a permutation, `Pi` the average over blocks of a partition, and `H(mu) = -sum mu ln mu` with natural logarithms.

**Theorem 1.1.** `H(Phi mu) = H(mu)` and `H(Pi mu) - H(mu) = D(mu || Pi mu) >= 0`, with equality exactly when `mu = Pi mu`. When `Phi` is measure preserving, composing the deterministic step gives the companion form `H(Pi Phi mu) - H(mu) = D(Phi mu || Pi Phi mu)`.

*Proof.* A permutation reorders the sum. Since `ln Pi mu` is constant on each block and `Pi mu` has the same block masses as `mu`, `sum Pi mu ln Pi mu = sum mu ln Pi mu`. The same argument holds for an invertible measure-preserving map on a probability space with `Pi = E[.|G]`.

*Peer correction.* Foundation-0/continuum#104 caught the typo that previously put `D(Phi mu || Pi mu)` in Theorem 1.1 and equality at `Phi mu = Pi mu`.

*Planned refinement.* The same study gives a sharper join-partition one-step bound. With `Pi_vee` the block average over the join partition `P vee Phi^{-1}P` (cells `B_i cap Phi^{-1}B_j`), `R mu = pi Phi (Pi_vee mu - Pi mu)` and `||R mu||_1 <= sqrt(2 D(Pi_vee mu || Pi mu))`, using `D(mu || Pi mu) = D(mu || Pi_vee mu) + D(Pi_vee mu || Pi mu)`. Adding this to the compiled Lean formalization is planned next work.

For a point mass, `H = 0` at all times and resolved entropy is `ln|block|`; all of it is resolution. The entropy of the block law itself can only fall (`ln 4` to `ln 2` for four equal states in two blocks), so the first reading is required.

**Theorem 1.2 (nested-resolution chain rule).** For `Pi_2` coarser than `Pi_1`, with blocks of `Pi_2` unions of blocks of `Pi_1`, `D(mu || Pi_2 mu) = D(mu || Pi_1 mu) + D(Pi_1 mu || Pi_2 mu)`.

*Proof.* The log ratio `ln(Pi_1 mu / Pi_2 mu)` is constant on each fine block. Integrating against `mu` or against `Pi_1 mu` gives the same value, because both have equal block mass. This is the Bregman-Pythagoras identity for the negative entropy. The quadratic twin `|mu|^2 - |Pi mu|^2 = |mu - Pi mu|^2` also holds.

## 2. Coarse commutation defect and Pinsker bound

Let `pi` give block masses, `s` the uniform even lift, and `Phi_macro = pi Phi s`, a stochastic map on the block law. Then `R mu = (pi Phi - Phi_macro pi)mu = pi Phi(mu - Pi mu)`.

**Theorem 2.1.** `||R mu||_1 <= ||mu - Pi mu||_1 <= sqrt(2 D(mu || Pi mu))` in nats.

The first inequality is the `L^1` contraction of `pi Phi`; the second is Pinsker's inequality. Since `Phi_macro` is stochastic, iterating gives `||pi Phi^T mu_0 - Phi_macro^T pi mu_0||_1 <= sum_{t<T} sqrt(2[H(Pi mu_t) - H(mu_0)])`. Hidden entropy bounds the error of the coarse law; if it stays zero, the coarse law is exact.

Sharpness uses `mu = (1+e, 1-e, 1+e, 1-e)/4` for `0 < e < 1` with pairs as blocks and `Phi` swapping the middle two coordinates. The `L^1` defect is exactly `e`, while `2D = (1+e)ln(1+e) + (1-e)ln(1-e) = e^2 + e^4/6 + O(e^6)`, so the ratio `e/sqrt(2D)` tends to one from below. The constant `2` is optimal as a limit.

Fine equilibrium does not imply coarse detailed balance. On nine states `(b,k)` in `Z/3 x Z/3`, moving `k = 0,1` to `b+1` and `k = 2` to `b-1` is a permutation preserving the uniform measure, yet its block flows are `2/9` forwards and `1/9` backwards, with current `1/9` on each edge. Discrete dissipation is `2/9`, a strict lower bound for Schnakenberg entropy production `(ln 2)/3`.

## 3. Discrete Mori-Zwanzig memory identity

With `U` linear, projection `Pi` and `Q = 1 - Pi`, induction on inserting `Pi + Q = 1` at each unresolved factor gives

    Pi U^{t+1} = sum_{s=0}^{t} [Pi U (Q U)^s Pi] U^{t-s} + Pi U (Q U)^t Q.

The `s = 0` term is the Markov update `Phi_macro`; the rest is memory, and the final term is the initial hidden part, which vanishes for a resolved start. The per-step defect `R = Pi U Q` vanishes only when every memory term vanishes.

Closing the projected process by repeatedly discarding `Q` changes the trajectory, so feeding back predictions need not reproduce the resolved truth. The verifier checks this identity for 30 exact rational linear maps through `t = 5`.

## 4. Obstruction A: the arrow of time

**Theorem 4.1.** Let `mu_0 = Pi mu_0`.

1. For every permutation `Psi`, `H(Pi Psi mu_0) >= H(mu_0)`, including `Phi^t` and `Phi^{-t}`.
2. If a reversal `J` with `J Phi J^{-1} = Phi^{-1}` permutes blocks of equal size and fixes `mu_0`, then `H(Pi mu_t) = H(Pi mu_{-t})` for all `t`.
3. On a finite space `t -> H(Pi mu_t)` is periodic; if it is monotone, it is constant.

The cat map on `(Z/15)^2` with `3x3` cells realizes the second point: resolved entropy is the same forwards and backwards at every step, rises at once, and returns to its initial value at `t = 20`.

A strict arrow needs one extra input. Repeated averaging, `mu_{t+1} = Pi Phi mu_t`, gives `H(mu_{t+1}) - H(mu_t) = D(Phi mu_t || Pi Phi mu_t) >= 0`, and the same holds for `Phi^{-1}`. The direction lies in the order of evolve then forget. Two equilibria do not replace either a special initial state or repeated loss of hidden information.

## 5. Obstruction B: conservative and oscillatory transport

**Theorem 5.1.** Let `x_dot = M(x) grad S` with `M` symmetric and positive semidefinite.

1. `S_dot = grad S . M grad S >= 0`, and every periodic orbit is a rest point.
2. At a critical point of `S`, the linearisation `M Hess S` has real spectrum.

For (1), integrating `S_dot` around a periodic orbit forces `M^{1/2} grad S = 0` throughout. For (2), `M = K K^T` gives `K K^T Hess S` and `K^T Hess S K` the same characteristic polynomial, and the second is symmetric. With indefinite `M = diag(1,-1)` and `S = x p`, the harmonic oscillator *is* `M grad S`, so positivity and not symmetry is what blocks oscillation.

**GENERIC.** Let `x_dot = L grad E + M grad S` with `L` skew, `M` positive semidefinite, `L grad S = 0` and `M grad E = 0`. Then `E_dot = 0` and `S_dot >= 0`. A maximum of `S` at fixed `E` with `grad S = b grad E` and `b` nonzero is a rest point.

The converse information is missing: equilibrium does not determine `L`, as the driven ring shows with the same uniform state stationary at current `0` or `1/9`. Each of the three directed edges carries current `1/9` (`2/9` forward minus `1/9` backward), so the sum over all three edges is `3 * (1/9) = 1/3`, matching the total reported in Foundation-0/continuum#103.

Relaxation, diffusion and friction come from `M`. Inertia, oscillation and magnetic forces need `L`. A stationary action gives conservative motion, but stationarity need not be minimality: for the oscillator on `[0,T]`, the second variation on `sin(pi t/T)` is `(T/2)[(pi/T)^2 - w^2]`, negative once `T > pi/w`.

## 6. Obstruction C: winding, exact variations and squarefree entropy

**Theorem 6.1.** Integer winding is an extra condition, not a hydrodynamic equation. The action depends on `theta` only through `d theta`, and single-valued variations have zero period, so its equations hold for any winding. In the plane, `u = sin(k r)/sqrt(r)` with winding `1/2` is an exact solution of the radial equation.

On a ring, `theta = nu varphi` is harmonic for every real `nu`, with free period `2 pi nu`. Quantisation needs the statement that `d theta / (2 pi hbar)` has integer periods, or that the matter field is single-valued.

**Squarefree words.** Let `A` be the set of `0-1` sequences whose support misses a residue class mod `p^2` for every prime `p`. By Sarnak's theorem, `A` is the orbit closure of the squarefree indicator `mu^2(n)`, and its topological entropy is `(6/pi^2) ln 2`.

The lower bound counts squarefree subsets of `{1..N}`, whose density tends to `6/pi^2`; the upper bound fixes a missed class mod `p^2` for each `p <= z` and lets `z` grow.

The Kolmogorov-Sinai entropy for the measure sampled by `mu^2(n)` is `0`, while the unique measure of maximal entropy has entropy `(6/pi^2) ln 2`. In this subject a flow is deterministic when its topological entropy is zero, so `mu^2` is not deterministic.

The verifier checks that length-6 words of `mu^2(n)` for `n < 4*10^5` are exactly the 55 admissible words out of 64, and that word counts at lengths 8, 10 and 12 obey the squarefree density bounds.

## 7. Attribution and verification

Pinsker's inequality, Bregman-Pythagoras projections, the Mori-Zwanzig decomposition, GENERIC, Sarnak's squarefree theorem and Peckner's maximal-entropy result are established literature. Law-4 status is N0 for the classical identities and N1 for this exact-arithmetic finite-state presentation. No novelty is claimed.

References: [Sarnak, Three Lectures on the Mobius Function](https://arxiv.org/abs/1509.06551); [Peckner, The ergodic theory of squarefree flows](https://arxiv.org/abs/1205.2905); [Cellarosi and Sinai, Ergodic properties of squarefree numbers](https://arxiv.org/abs/1112.4691).

`verify_finite_resolution_equilibrium.py` reports `42/42` checks passed with SymPy 1.14.0 and exact `Fraction` arithmetic, under `-I -B`, `-I -O -B`, and `-I -B -W error` with byte-identical stdout. No floating point, bare asserts, GPU calls or Lean tooling are used.

Limits: entropy log sums are represented exactly in the free rational vector space on `ln(prime)`, which is exact for the rational laws tested; the Mori-Zwanzig check covers finite-dimensional exact rational linear maps; the squarefree check covers finite word lengths and finite `n`, not the asymptotic theorem itself.
