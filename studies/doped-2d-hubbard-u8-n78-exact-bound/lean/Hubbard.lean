import Hubbard.Reach
import Hubbard.Run.Pairs0
import Hubbard.Run.Pairs1
import Hubbard.Run.Pairs2
import Hubbard.Run.Pairs3
import Hubbard.Run.Pairs4
import Hubbard.Run.Pairs5
import Hubbard.Run.Pairs6
import Hubbard.Run.Pairs7
import Hubbard.Run.Pairs8
import Hubbard.Run.Pairs9
import Hubbard.Run.Pairs10
import Hubbard.Run.Pairs11
import Hubbard.Run.Pairs12
import Hubbard.Run.Pairs13
import Hubbard.Run.Pairs14
import Hubbard.Run.Pairs15
import Hubbard.Run.Ward0
import Hubbard.Run.Sym
import Hubbard.Run.Static

/-!
# A lower bound for the ground-state energy of the doped Hubbard model on the infinite square lattice

`t = 1`, `U = 8`, `7/8` electrons per site.  The certificate is a sum of squares over 80 orbits of operators; its complete
evaluation is carried out by the kernel, in the segments `Run.*`.  Only `Init` is imported.

* `CAR A`: a ring with involution containing fermion annihilators `c i s` for every site `i` of `ℤ²` and spin `s`.
* `State M K`: the real part of a state, with values in a linearly ordered commutative ring `K` (for instance the reals).
* `TransInv S`: translation invariance of all normal ordered monomials.
* `M.ham`: the Hamiltonian per site.
-/

namespace Hubbard
open Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast

/-- The exact value of the certificate, `-4178090731359259806605745/4835703278458516698824704 = -0.864008912616969…`. -/
theorem energy_exact : EnergyBound 4178090731359259806605745 4835703278458516698824704 := by
  have h0 : Reach Data.cert 0 0 Data.P0 Data.N0 Data.S0 := Reach.zero Data.cert
  have h1 : Reach Data.cert 6 0 Data.P1 Data.N1 Data.S1 := h0.pairs0 Run.okT Run.okB0 6 (hs := Data.hs0) rfl Run.pairs0
  have h2 : Reach Data.cert 12 0 Data.P2 Data.N2 Data.S2 := h1.pairs0 Run.okT Run.okB0 6 (hs := Data.hs1) rfl Run.pairs1
  have h3 : Reach Data.cert 18 0 Data.P3 Data.N3 Data.S3 := h2.pairs0 Run.okT Run.okB0 6 (hs := Data.hs2) rfl Run.pairs2
  have h4 : Reach Data.cert 25 0 Data.P4 Data.N4 Data.S4 := h3.pairs0 Run.okT Run.okB0 7 (hs := Data.hs3) rfl Run.pairs3
  have h5 : Reach Data.cert 33 0 Data.P5 Data.N5 Data.S5 := h4.pairs0 Run.okT Run.okB0 8 (hs := Data.hs4) rfl Run.pairs4
  have h6 : Reach Data.cert 43 0 Data.P6 Data.N6 Data.S6 := h5.pairs0 Run.okT Run.okB0 10 (hs := Data.hs5) rfl Run.pairs5
  have h7 : Reach Data.cert 55 0 Data.P7 Data.N7 Data.S7 := h6.pairs0 Run.okT Run.okB0 12 (hs := Data.hs6) rfl Run.pairs6
  have h8 : Reach Data.cert 80 0 Data.P8 Data.N8 Data.S8 := h7.pairs0 Run.okT Run.okB0 25 (hs := Data.hs7) rfl Run.pairs7
  have h9 : Reach Data.cert 80 7 Data.P9 Data.N9 Data.S9 := h8.pairs1 Run.okT Run.okB1 7 (hs := Data.hs8) rfl Run.pairs8
  have h10 : Reach Data.cert 80 13 Data.P10 Data.N10 Data.S10 := h9.pairs1 Run.okT Run.okB1 6 (hs := Data.hs9) rfl Run.pairs9
  have h11 : Reach Data.cert 80 20 Data.P11 Data.N11 Data.S11 := h10.pairs1 Run.okT Run.okB1 7 (hs := Data.hs10) rfl Run.pairs10
  have h12 : Reach Data.cert 80 28 Data.P12 Data.N12 Data.S12 := h11.pairs1 Run.okT Run.okB1 8 (hs := Data.hs11) rfl Run.pairs11
  have h13 : Reach Data.cert 80 37 Data.P13 Data.N13 Data.S13 := h12.pairs1 Run.okT Run.okB1 9 (hs := Data.hs12) rfl Run.pairs12
  have h14 : Reach Data.cert 80 46 Data.P14 Data.N14 Data.S14 := h13.pairs1 Run.okT Run.okB1 9 (hs := Data.hs13) rfl Run.pairs13
  have h15 : Reach Data.cert 80 58 Data.P15 Data.N15 Data.S15 := h14.pairs1 Run.okT Run.okB1 12 (hs := Data.hs14) rfl Run.pairs14
  have h16 : Reach Data.cert 80 80 Data.P16 Data.N16 Data.S16 := h15.pairs1 Run.okT Run.okB1 22 (hs := Data.hs15) rfl Run.pairs15
  have h17 : Reach Data.cert 80 80 Data.P17 Data.N17 Data.S17 := h16.ward Run.okT Data.ward0 Run.ward0
  have h18 : Reach Data.cert 80 80 Data.P18 Data.N18 Data.S18 := h17.sym Run.okT Data.sym Run.sym
  have hl : Data.cert.orbs.length = 80 := rfl
  have hf : Reach Data.cert Data.cert.orbs.length Data.cert.orbs.length Data.P18 Data.N18 Data.S18 := by rw [hl]; exact h18
  exact @Reach.bound _ _ _ _ _ _ hf Run.okT Run.okB0 Run.okB1 Run.last

section
variable {A : Type} [Ring A] (M : CAR A) {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K] [OrderedRing K]
  (S : State M K)

/-- the same bound, written out -/
theorem energy_ge_exact (ti : TransInv S) (density : 8 * S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 7) :
    -4178090731359259806605745 ≤ 4835703278458516698824704 * S.w M.ham := by
  have h := energy_exact M S ti density
  rwa [← Semiring.ofNat_eq_natCast, ← Semiring.ofNat_eq_natCast] at h

/-- **Main theorem.**  In every translation-invariant state with `7/8` electrons per site the energy per site of the Hubbard model with
`U/t = 8` satisfies `e ≥ -86401/100000 = -0.86401`. -/
theorem energy_ge (ti : TransInv S) (density : 8 * S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 7) :
    -86401 ≤ 100000 * S.w M.ham := by
  have h := energy_ge_exact M S ti density
  have o : (0 : K) < 1 := OrderedRing.zero_lt_one
  grind

/-- The headline in decimals: `e ≥ -0.864008912617`. -/
theorem energy_ge_decimal (ti : TransInv S) (density : 8 * S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 7) :
    -864008912617 ≤ 1000000000000 * S.w M.ham := by
  have h := energy_ge_exact M S ti density
  have o : (0 : K) < 1 := OrderedRing.zero_lt_one
  grind

/-- In particular `e > -0.867`. -/
theorem energy_gt_han (ti : TransInv S) (density : 8 * S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 7) :
    -867 < 1000 * S.w M.ham := by
  have h := energy_ge M S ti density
  have o : (0 : K) < 1 := OrderedRing.zero_lt_one
  grind
end
end Hubbard
