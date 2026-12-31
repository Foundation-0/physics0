# Methods

## 1. Fourier contraction for the pattern theorem

Use complex Fourier coefficients with basis e^{ik.x}, real and constant on
independent sign orbits, and norm sum_k |v_k| (11/10)^{|k_1|+|k_2|}. This
closed weighted l^1 space is complete and a convolution algebra by the
triangle inequality on indices. Products below denote convolution. Let P
keep the orbits

C = ((2,0), (0,2), (1,2), (2,1)),   Q = I - P.

The exact center c has per-index values (4, 0, 3, 5) there and zero
elsewhere. Thus u_bar = s c and a = ||c|| = 6534/125. Write n = |k|^2,
L = (n-4)(n-5), B = 1122 - 129n. Off P, for n < 8 the possibilities are
0, 1, 2, giving L = 20, 12, 6 and |B| = 1122, 993, 864. For n = 8 + j,
j >= 0, L = 12 + 7j + j^2 and |B| <= 90 + 129j. Consequently
l = ||L^{-1} Q|| <= 1/6 and ||L^{-1} B Q|| <= 144.

The bounded formulation after scaling is

G_t(v) = (P(Bv - v^3), Qv - t L^{-1} Q(Bv - v^3)).

For s > 0 its zeros are exactly the steady solutions in scaled
coordinates, coefficient by coefficient. At t = 0, G_0(c) = 0. The head
derivative M = P(B - 3c^2)P in orbit coordinates has inverse

R = (1/15840) * [[105, 0, -240, 24], [0, 330, 0, 0], [-120, 0, 400, -128], [12, 0, -128, 48]].

The verifier checks RM = I and each weighted absolute column sum divided
by the input orbit weight, giving ||R|| <= m = 1/20. Set

A(y, z) = (R(y + 3P(c^2 z)), z),   F_t = I - A G_t.

This triangular operator is invertible and A DG_0(c) = I. Its tail-input
norm is at most K = 1 + 3 m a^2. With f = L^{-1} Q c^3 and
h = R P(c^2 f),

F_t(c) - c = -t(3h, f),   D_0 = 3||h|| + ||f|| = 30116899991681916213581 / 2792345692500000000.

For T = 1/1800^2, r = 1/200 the following rational majorants hold.

Y_0 = 1/300 >= T D_0,   Z_1 = 1/5 >= T K (144 + 3 l a^2),
Z_2 = 16 >= (m + T K l)(6a + 3r).

Indeed the change in DG_t(c) from t = 0 occurs only in the tail row and
has norm at most t(144 + 3 l a^2). For ||w|| <= r the cubic derivative
changes by multiplication by 3(2cw + w^2) up to sign, of norm at most
(6a + 3r)||w||. Applying the two columns of A gives the displayed bound.
Thus the derivative norm on the ball is at most q = Z_1 + Z_2 r = 7/25.
The image radius is at most 71/15000, with strict polynomial margin
-1/3750. Banach gives existence and uniqueness. The analytic implicit
function theorem applies since I - DF_t is invertible by the Neumann
series. Exponential summability gives holomorphy for
|Im x_j| < log(11/10), with termwise differentiation on smaller strips.

The first iterate has (0,2) coefficient -3t(4052525/6006). Its distance
from the fixed point is at most t D_0 q/(1-q), strictly less than
2(11/10)^2 times the absolute value of this coefficient for t > 0.
Hence v_{0,2} < 0. Its modulus is at most r, whereas v_{2,0} >= 4 - r.
Translations preserve moduli. The nonzero indices (2,0), (1,2), (2,1)
generate Z^2 since their two-row minors include 2 and -3. Thus the
translation stabilizer is trivial.

## 2. Spectral separation and Temple bound

The confining polynomial gives compact form embedding by local Rellich
compactness and the vanishing mass bound outside large intervals from
inf W there. Each parity sector is unitarily equivalent to a half-line
problem with Neumann or Dirichlet condition at zero. Impose one extra
trace condition u(3) = 0. On [0,2], W >= 25. On [2,3] put t = 3 - x, and
on [3, infinity) put t = x - 3. Write g for the function in the new
variable. For either interval use

integral (|g'|^2 + (W-12)|g|^2) = integral (|g' - pg|^2 + (W-12-p'-p^2)|g|^2) + [p|g|^2].

On the left take p = 1/t - 4t + 3t^3, so p(1) = 0. The remainder is

t^2 [16(t - 3/8)^2 + 11/4 + 9t^2(1-t^2) + (6-t)^2(3-t)^2/36] >= 0.

On the right take p = 1/t - 4t. The remainder is

t^2 [20 + 12t + t^2 + (6+t)^2(3+t)^2/36] >= 0.

At zero, |g(t)|^2/t <= integral_0^t |g'|^2 -> 0. Integrate first away
from zero with compact support at infinity and pass to the limit, using
cutoffs at infinity in the form norm. The code checks the identities by
interpolation at nine distinct rational points after implicit clearing
of t^2 denominators, degree at most eight. Thus the constrained form is
at least 12 times the squared norm. Min-max gives a second level at
least 12 in each parity.

Let h_n = He_n(6x) e^{-9x^2} for probabilists' Hermite polynomials. The
recurrence and oscillator equation give

x h_n = (h_{n+1} + n h_{n-1})/6,
H h_n = (36n + 99 - 1359x^2/4 + x^4/2 + x^6/36) h_n.

Indeed -d^2/dx^2 + 324x^2 has eigenvalue 36n + 18 here. For parity p use
h_{2i+p} / (2^i i!). After dropping the common sqrt(2*pi)/6 the Gram
diagonal is (2i+p)! / (2^i i!)^2. The trial generator uses 560
coordinates and rational floors. Its accuracy is never assumed. The full
product Hv needs exactly three extra available coordinates because the
potential raises degree by at most six. The code retains all of them.

For each trial set mu = <Hv, v>/||v||^2,
sigma^2 = ||Hv||^2/||v||^2 - mu^2. Opposite parity makes the two Ritz
and Gram matrices diagonal. After normalization the first upper test is
scalar and the joint upper test at (O+1)/D checks both leading minors by
Sylvester. For k = E, O the verifier gives

k/D + 1/(100D) <= mu < (k+1)/D < 7,   0 <= sigma^2 < 1/(100D).

In either parity the lowest level lambda <= mu is the only one below 12.
Integrating (x - lambda)(x - 12) >= 0 on the spectral support gives
(mu - lambda)(12 - mu) <= sigma^2. Therefore
lambda >= mu - sigma^2/(12 - mu) > k/D. The disjoint intervals fix the
order and subtraction gives the gap.

## 3. Lean arithmetic kernel

All rational quantities in the ball lemma share a positive denominator d.
The polynomial is multiplied by d^3. For Temple use units 1/(100D) for
energies and their square for variance. The inputs a, b, w are lower
bounds for the mean excess over the lower endpoint and separation, and an
upper bound for variance, respectively. They are 1, 5(100D), 100D in
these units. The lemma uses g as an upper bound for the mean minus the
lowest level satisfying the product bound. For the analytic application
one may take the rational g = w/b and l = m - g as a rational lower bound
for the level, then clear any further denominators, scaling variance
quadratically. The kernel proves arithmetic implications and endpoint
checks. Fourier analysis, the variational principle and the Python
computations remain outside Lean.
