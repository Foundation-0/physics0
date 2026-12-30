# Report: exact rational bounds for the half-filled 2D Hubbard model, U in [0, 12]

Convention: h_std(U) = - sum_<xy>,s (c+_xs c_ys + h.c.) + U sum_x n_xu n_xd,
with t = 1 and one electron per site (n = 1); energies are per site.
The particle-hole form h_PH(U) = h_std(U) - (U/2) N + U M/4 on M sites satisfies
e_std = e_PH + U/4 at unit mean density, an exact operator shift on the
half-filled sector. All arithmetic in the verifier uses integers and
Fractions; no floating point appears anywhere.

## 1. Energy lower bounds at five positive couplings

Each certificate proves, from the anticommutation relations upwards, an identity
of the form S h_V = P + sum_j w_j [H_U, E_j] + lam I + mu n + sum_p r_p E(p)
after averaging over translations, the point group D4 and the adjoint, where P
is a positive form given as an exact LDL^T factorisation with positive pivots.

With the remainder charge C = sum_p 2^|p| |r_p| (every C is nonzero), the bound
is B = (lam + mu - C)/S. The charge converts into explicit rational squares via
I + eps Re W = (1/2)(I + eps W)^dagger (I + eps W) + (1/2)(I - W^dagger W) for
each spin word W and sign eps = +-1, since I - W^dagger W telescopes into a sum
of B_i^dagger (I - A_i^dagger A_i) B_i with each middle factor A_i A_i^dagger.

The five energy certificates use no stationarity rows (no commutator terms).
They hold for every half-filled translation-invariant CAR state on the infinite
lattice Z^2, and for the spatial average on any periodic L x L torus with
L >= L_min(U).

| U | exact lower bound on e_std(U) | decimal (rounded down) | charge numerator (units of 1/2^80) | L_min | orbits (fermion + triplet) | Pauli rows |
|---|---|---|---|---|---|---|
| 2 | -1456482737212002632486617/1208925819614629174706176 | -1.204774282739935 | 16176275390884510 | 21 | 185 + 37 | 2759 |
| 4 | -1087595618222593003201429/1208925819614629174706176 | -0.899638009691354 | 30868460415103186 | 13 | 218 + 32 | 3497 |
| 6 | -209318196282376467112217/302231454903657293676544 | -0.692575815277405 | 39306320776591124 | 11 | 218 + 50 | 4262 |
| 8 | -669497305724815777794505/1208925819614629174706176 | -0.553795191452055 | 75307330925572142 | 9 | 150 + 39 | 2634 |
| 12 | -467218082995978437538481/1208925819614629174706176 | -0.386473740088465 | 35396083609909530 | 9 | 170 + 46 | 3131 |

The same certificates give e_PH >= e_std - U/4 exactly, e.g. at U = 8,
e_PH >= -3087348944954074127206857/1208925819614629174706176.

At U = 0 both spins fill the negative half of the band
eps = -2(cos k_x + cos k_y), giving e_std(0) = -16/pi^2 on the infinite lattice.

Machin's formula ((5+i)^4 = 476+480i, multiplied by 239-i) yields
pi > 16 A_16(5) - 4 A_5(239) > 3141592653589793/10^15 for the alternating
series A_m(b), hence the exact rational bound
e_std(0) >= -16000000000000000000000000000000/9869604401089357120529513782849
(decimal rounded down: -1.621138938277405).

## 2. The continuous lower curve on [0, 12]

e_std(U) = inf (kinetic energy + U D) over a fixed state space is an infimum of
functions affine in U, hence concave on the whole half-line. Every chord between
two certified points is therefore a lower bound in between. Each
positive-to-positive chord uses the side cutoffs of both endpoints; the first
chord anchors at the infinite-lattice free endpoint.

| interval | lower line L(U) (coefficients rounded down) |
|---|---|
| [0, 2] | -1.621138939 + 0.208182327 (U - 0) |
| [2, 4] | -1.204774283 + 0.152568136 (U - 2) |
| [4, 6] | -0.899638010 + 0.103531097 (U - 4) |
| [6, 8] | -0.692575816 + 0.069390311 (U - 6) |
| [8, 12] | -0.553795192 + 0.041830362 (U - 8) |

Scope of the curve: it is stated on the infinite lattice Z^2 only. The U = 0
anchor -16/pi^2 is an infinite-lattice value and does not lower-bound arbitrary
finite tori.

On the odd 21 x 21 periodic torus (441 sites, 441 particles, band
-4 cos(2 pi a/21) cos(2 pi b/21) under the bijective momentum map
k_x = a+b, k_y = a-b mod 21) the free energy per site satisfies
e_21(0) = (4/441)(s^2 - s^-2) < -1.6228 < -16/pi^2 with s = sin(pi/42), and the
same Slater trial state has energy below -1.6203 at U = 1/100, under the exact
first chord. So the curve is not claimed on finite tori.

Continuity holds for the exact rational piecewise-linear interpolant built from
the fractions of section 1. The printed downward-rounded decimals are not a
single-valued definition on overlapping closed intervals: at U = 2 the left
piece prints -1.204774285 while the right piece prints -1.204774283. Both
printed values are strictly valid lower bounds; the exact fractions are what
join the pieces.

## 3. Double-occupancy brackets

For a translation-invariant half-filled ground-state energy minimizer at U with
e_std(U) <= E, and certified lower bounds L at couplings V- < U < V+,
(L(V+) - E)/(V+ - U) <= D <= (E - L(V-))/(U - V-).

Two families of L are used: the concavity chords of section 2, and the sharper
stationarity certificates below, which control <hopping> + V D for ground states
at U only.

These brackets hold for ground-state energy minimizers on Z^2 (or the
corresponding spatial averages), not for arbitrary translation-invariant
half-filled states: the fully polarized product state has n = 1, D = 0 and an
equal mixture of empty and doubly-occupied checkerboards has n = 1, D = 1/2,
and neither is an energy minimizer.

The nine offset certificates (dynamics coupling U, target coefficient V of the
double occupancy) use commutator rows <[H_U, X]> = 0; zero such rows enter the
five energy certificates.

| U | V | exact lower bound on <hopping> + V D | decimal (rounded down) | charge numerator | L_min | Pauli rows | commutator rows |
|---|---|---|---|---|---|---|---|
| 2 | 5 | -433645354837479192376135/604462909807314587353088 | -0.717406060491 | 25275945140861182 | 15 | 1869 | 135 |
| 4 | 2 | -1445405789185600903058715/1208925819614629174706176 | -1.195611646087 | 13971394266456736 | 9 | 1713 | 168 |
| 4 | 8 | -546762991318175260611721/1208925819614629174706176 | -0.452271746080 | 23019889240241152 | 9 | 1717 | 168 |
| 6 | 4 | -1077837165341307939507579/1208925819614629174706176 | -0.891566006660 | 17103269237187088 | 9 | 1718 | 168 |
| 6 | 12 | -77246880884585122710905/302231454903657293676544 | -0.255588488992 | 28219627423970486 | 9 | 1718 | 168 |
| 8 | 6 | -207434315520002337298891/302231454903657293676544 | -0.686342576706 | 16655485097501796 | 9 | 1718 | 90 |
| 8 | 16 | -96447509969695383592529/604462909807314587353088 | -0.159559020752 | 30045543756078262 | 9 | 1718 | 90 |
| 12 | 9 | -147107344757218992346363/302231454903657293676544 | -0.486737374190 | 20293145471977618 | 9 | 1717 | 90 |
| 12 | 24 | -2656866393639117728961/37778931862957161709568 | -0.070326667871 | 36308935253335834 | 9 | 1717 | 90 |

Totals across all 14 certificates: 210 Gram blocks, 20173 positive pivots,
31888 Pauli rows, 1167 commutator rows.

### (a) Conditional on e_std(U) <= E_AFQMC(U) + 2 sigma

The upper inputs E are the published AFQMC energies (LeBlanc et al. 2015) plus
two listed standard errors, rounded up. These brackets are conditional on that
assumption.

| U | E used (rounded up) | concavity only | with stationarity | V+, V- | Han K = 7 | AFQMC D |
|---|---|---|---|---|---|---|
| 2 | -1.175900000 | [0.138130, 0.222620] | [0.152831, 0.222620] | 5, 0 | [0.160, 0.224] | 0.1923 |
| 4 | -0.859900000 | [0.083662, 0.172438] | [0.101907, 0.167856] | 8, 2 | [0.106, 0.169] | 0.1262 |
| 6 | -0.656200000 | [0.051202, 0.121720] | [0.066768, 0.117684] | 12, 4 | [0.071, 0.117] | 0.0810 |
| 8 | -0.524300000 | [0.034456, 0.084138] | [0.045592, 0.081022] | 16, 6 | [0.049, 0.079] | 0.0540 |
| 12 | -0.368900000 | D <= 0.046224 | [0.024881, 0.039280] | 24, 9 | none | 0.0278 |

### (b) Unconditional: antiferromagnetic Slater determinant upper bounds

For a staggered field g > 0 the folded spin matrix squares to w^2 I with
w = sqrt(eps^2 + g^2); filling the lower projector for both spins and mixing
over one-site translations gives an infinite-lattice projection state with
kinetic trace per site -<x/w>, x = eps^2, magnetization m = g<1/w>/2 and
D = 1/4 - m^2.

With g = 4/q - q/2 and b = g + q, the Taylor polynomial
T_n(x) = b^-1 sum_j binom(2j,j) ((8-x)/(4b^2))^j lower-bounds 1/w for odd n on
[0,16], and the Haar moments M_j = binom(2j,j)^2 give the exact rational upper
bound E_AF = -<x T_n> + U(1/4 - g^2 <T_n>^2/4), rounded up below.

| U | q | n | E_AF (rounded up, 15 places) | concavity only | with stationarity | V+, V- |
|---|---|---|---|---|---|---|
| 2 | 2478/1000 | 401 | -1.138855080145054 | [0.119608, 0.241142] | [0.140483, 0.241142] | 5, 0 |
| 4 | 1767/1000 | 101 | -0.797029049549677 | [0.060808, 0.203873] | [0.086189, 0.199292] | 8, 2 |
| 6 | 1280/1000 | 101 | -0.592695420765923 | [0.034370, 0.153020] | [0.056184, 0.149436] | 12, 4 |
| 8 | 986/1000 | 101 | -0.465877058301433 | [0.019850, 0.108441] | [0.038289, 0.108441] | 16, 4 |
| 12 | 664/1000 | 61 | -0.322471250264924 | D <= 0.057831 | [0.021012, 0.054756] | 24, 9 |

All 20 printed brackets (both columns, both families) were confirmed by the
independent verifier. Table entries use directed floors and ceilings.

## 4. Stationarity, proved directly for CAR systems

A translation-invariant minimizer need not be pure, spin symmetric or
particle-hole invariant, but gauge, spin, point-group and particle-hole
averaging preserve the target values, so a symmetric minimizer exists.

The stationarity identity <[H_U, X]> = 0 for local number-conserving X is proved
without any spin-system theorem:

- Given a local self-adjoint number-conserving X, place copies of exp(i t X) on
  a periodic array with disjoint supports, far enough apart that no interaction
  term meets two supports. The copies are even and commute at disjoint supports,
  so their product defines an automorphism of the local algebra.

- Average the perturbed state over one period to recover translation invariance.
  The charge per cell is unchanged because each copy conserves the charge on its
  support.

- The energy-density change is exactly the single-copy change of the terms
  meeting the support, divided by the cell area. Its derivative at t = 0 is
  i <[H_U, X]> per cell area (convention A -> e^{-itX} A e^{itX}) and must
  vanish at a minimum.

- Split a general number-conserving X into self-adjoint parts; every E(p) in the
  data qualifies and commutes with the total number operator, so the density
  multiplier drops out.

For the CAR equilibrium framework see Araki and Moriya, arXiv:math-ph/0211016.
No uniqueness, gap, clustering or differentiability in U is assumed. On a torus
the local stationary inequalities survive inside the applicable windows.

## 5. Verification receipts

Run from this directory on CPU only (CUDA_VISIBLE_DEVICES=""):

| flags after python3 | verify_mott_curve.py stdout SHA-256 | ed_sanity.py stdout SHA-256 |
|---|---|---|
| -I -B | 121738535814caceb03f16adcd45e11eab60fcf95c6345719efcd9eab01c0d56 | 6975dab5d8658e713c87784125d5b287639ebbd51ee0577dfe4d70e60ef9fa60 |
| -I -O -B | 121738535814caceb03f16adcd45e11eab60fcf95c6345719efcd9eab01c0d56 | 6975dab5d8658e713c87784125d5b287639ebbd51ee0577dfe4d70e60ef9fa60 |
| -I -B -W error | 121738535814caceb03f16adcd45e11eab60fcf95c6345719efcd9eab01c0d56 | 6975dab5d8658e713c87784125d5b287639ebbd51ee0577dfe4d70e60ef9fa60 |

All six exit codes were zero and all stderr streams were empty; pairwise byte
comparison against the first run succeeded for each script.

The primary verifier rejected 1196 of 1196 deliberate mutations (79/79 at
U = 2, 4, 6, 12 and 86/86 at U = 8 for the energy certificates, 84/84 for each
of the nine offset certificates, plus the mutations of the envelope and of the
brackets). It raises ValueError subclasses and contains no assert statement.

An independent verifier sharing no code with the primary one re-derived all 14
rational bounds (including the remainder charge subtracted from every claim),
re-eliminated all 210 Gram blocks from the assembled matrices (20173 positive
pivots, smallest factor diagonal 7801973, largest block of order 345), and
rebuilt the CAR word algebra by direct normal ordering.

It rejected 209 of 209 of its own adversarial mutations: numerators and
denominators with both signs, negative and coupled zero pivots, factor
diagonals, orbit coefficients, CAR exchange, hopping/interaction/Pauli
multipliers, the particle-hole shift, commutator signs and dynamics couplings,
false pi bounds, Taylor orders, chord slopes and trial energies.

It also confirmed the 21 x 21 torus counterexample of section 2 and the
small-cluster behaviour of section 7 by exact characteristic-polynomial methods.

## 6. Comparison with the literature

- Xizhi Han, arXiv:2006.06002v2, Table 2 (numerical bootstrap, level K = 7):
  -1.221, -0.913, -0.705, -0.565 at U = 2, 4, 6, 8. The certified bounds sit
  above these by 0.016225, 0.013361, 0.012424 and 0.011204 respectively, each
  gain larger than one last displayed unit. Table 2 has no entry at U = 12.
  Han's printed numerical optima are not machine-checked rational bounds.

- Han, Table 3 (double occupancy, using DMRG energy uppers): [0.160, 0.224],
  [0.106, 0.169], [0.071, 0.117], [0.049, 0.079] at U = 2, 4, 6, 8. The
  conditional upper ends here improve the first two; neither end improves the
  last two. The two studies use different energy inputs: the plus-two-error
  AFQMC inputs used here are less restrictive than the quoted DMRG centers.

- LeBlanc et al., Phys. Rev. X 5, 041041 (2015), Tables II-III: AFQMC energies
  -1.1763, -0.8603, -0.6568, -0.5247, -0.3693 at U = 2, 4, 6, 8, 12. The
  certified lower bounds sit below these centers by 0.028475, 0.039339,
  0.035776, 0.029096 and 0.017174, as a rigorous lower bound must.

  A finite-sample thermodynamic extrapolation is not a rigorous one-sided bound,
  which is why the AFQMC-based brackets are labelled conditional.

- Qin, Shi and Zhang, arXiv:1605.09421 (2016), p. 8: energies -1.1760(2),
  -0.8603(2), -0.6567(3), -0.5243(2) at U = 2, 4, 6, 8, with double occupancies
  matching the cited AFQMC values; no U = 12 datum. These do not replace the
  expressly selected LeBlanc inputs.

## 7. Small-cluster check (ed_sanity.py)

Exact LDL^T bisection on the open dimer, the open 2x2 plaquette (4 bonds) and
the periodic 2x2 torus (8 bonds) confirms the operator identity
h_std - h_PH = (U/4) N as an exact integer matrix identity at every U in
{2, 4, 6, 8, 12}, with ground-state energies per site bracketing the shift, and
confirms that on the periodic 2x2 cluster no spin sector lies below the
half-filled one.

Open clusters tile the plane, so their energies per site are upper bounds and
lie above every certified lower bound. The periodic 2x2 cluster doubles its
bonds, is smaller than every certificate window, and only tests the convention;
it is not a counterexample to any statement here.

## 8. What is not claimed

- No proof-assistant formalization of any bound in this study. The U = 8
  energy certificate shipped here (150 + 39 orbits) also has no generated
  proof-assistant proof; the proof-assistant verification in PR #38 covers that
  study's own weaker certificate.

- The U = 6 bound reached -0.692576 (decimal rounded down), short of the
  -0.692 target; the other stated numerical targets were met.

- The operator bases came from floating-point searches; nothing here shows they
  are optimal, and no priority claim over all published bounds is made.

- Valenti, Stolze and Hirschfeld, Phys. Rev. B 43, 13743 (1991) already gave
  lower bounds at arbitrary filling and coupling; monotonicity transports a
  bound at U = 8 to U = 12. The certificates here are direct optimizations at
  each coupling, not transports.
