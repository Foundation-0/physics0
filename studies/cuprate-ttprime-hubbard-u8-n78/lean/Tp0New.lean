import Hubbard.Diag
import Tp0New.Run.Pairs0
import Tp0New.Run.Pairs1
import Tp0New.Run.Pairs2
import Tp0New.Run.Pairs3
import Tp0New.Run.Pairs4
import Tp0New.Run.Pairs5
import Tp0New.Run.Pairs6
import Tp0New.Run.Pairs7
import Tp0New.Run.Pairs8
import Tp0New.Run.Pairs9
import Tp0New.Run.Pairs10
import Tp0New.Run.Pairs11
import Tp0New.Run.Pairs12
import Tp0New.Run.Pairs13
import Tp0New.Run.Pairs14
import Tp0New.Run.Pairs15
import Tp0New.Run.Pairs16
import Tp0New.Run.Pairs17
import Tp0New.Run.Pairs18
import Tp0New.Run.Pairs19
import Tp0New.Run.Pairs20
import Tp0New.Run.Pairs21
import Tp0New.Run.Ward0
import Tp0New.Run.Ward1
import Tp0New.Run.Sym
import Tp0New.Run.Static

/-!
# A lower bound for the doped t-t'-U Hubbard model on the infinite square lattice, `t' = 0`

`t = 1`, `t' = 0`, `U = 8`, `7/8` electrons per site.  The certificate is a sum of squares over 125 orbits of operators; its complete
evaluation is carried out by the kernel, in the segments `Run.*`.  Only `Init` is imported.

* `CAR A`: a ring with involution containing fermion annihilators `c i s` for every site `i` of `ℤ²` and spin `s`.
* `State M K`: the real part of a state, with values in a linearly ordered commutative ring `K` (for instance the reals).
* `TransInv S`: translation invariance of all normal ordered monomials.
* `M.hamT (0) 1`: `1` times the Hamiltonian per site.
-/

namespace Hubbard.Tp0New
open Hubbard Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast

/-- The exact value of the certificate: `e ≥ -4138173705709097433413873/4835703278458516698824704 = -0.855754265184820922…`. -/
theorem energy_exact : EnergyBoundT (0) 1 4138173705709097433413873 4835703278458516698824704 := by
  have h0 : Reach Data.cert 0 0 Data.P0 Data.N0 Data.S0 := Reach.zero Data.cert
  have h1 : Reach Data.cert 7 0 Data.P1 Data.N1 Data.S1 := h0.pairs0 Run.okT Run.okB0 7 (hs := Data.hs0) rfl Run.pairs0
  have h2 : Reach Data.cert 13 0 Data.P2 Data.N2 Data.S2 := h1.pairs0 Run.okT Run.okB0 6 (hs := Data.hs1) rfl Run.pairs1
  have h3 : Reach Data.cert 20 0 Data.P3 Data.N3 Data.S3 := h2.pairs0 Run.okT Run.okB0 7 (hs := Data.hs2) rfl Run.pairs2
  have h4 : Reach Data.cert 27 0 Data.P4 Data.N4 Data.S4 := h3.pairs0 Run.okT Run.okB0 7 (hs := Data.hs3) rfl Run.pairs3
  have h5 : Reach Data.cert 35 0 Data.P5 Data.N5 Data.S5 := h4.pairs0 Run.okT Run.okB0 8 (hs := Data.hs4) rfl Run.pairs4
  have h6 : Reach Data.cert 43 0 Data.P6 Data.N6 Data.S6 := h5.pairs0 Run.okT Run.okB0 8 (hs := Data.hs5) rfl Run.pairs5
  have h7 : Reach Data.cert 52 0 Data.P7 Data.N7 Data.S7 := h6.pairs0 Run.okT Run.okB0 9 (hs := Data.hs6) rfl Run.pairs6
  have h8 : Reach Data.cert 63 0 Data.P8 Data.N8 Data.S8 := h7.pairs0 Run.okT Run.okB0 11 (hs := Data.hs7) rfl Run.pairs7
  have h9 : Reach Data.cert 75 0 Data.P9 Data.N9 Data.S9 := h8.pairs0 Run.okT Run.okB0 12 (hs := Data.hs8) rfl Run.pairs8
  have h10 : Reach Data.cert 91 0 Data.P10 Data.N10 Data.S10 := h9.pairs0 Run.okT Run.okB0 16 (hs := Data.hs9) rfl Run.pairs9
  have h11 : Reach Data.cert 125 0 Data.P11 Data.N11 Data.S11 := h10.pairs0 Run.okT Run.okB0 34 (hs := Data.hs10) rfl Run.pairs10
  have h12 : Reach Data.cert 125 7 Data.P12 Data.N12 Data.S12 := h11.pairs1 Run.okT Run.okB1 7 (hs := Data.hs11) rfl Run.pairs11
  have h13 : Reach Data.cert 125 14 Data.P13 Data.N13 Data.S13 := h12.pairs1 Run.okT Run.okB1 7 (hs := Data.hs12) rfl Run.pairs12
  have h14 : Reach Data.cert 125 21 Data.P14 Data.N14 Data.S14 := h13.pairs1 Run.okT Run.okB1 7 (hs := Data.hs13) rfl Run.pairs13
  have h15 : Reach Data.cert 125 29 Data.P15 Data.N15 Data.S15 := h14.pairs1 Run.okT Run.okB1 8 (hs := Data.hs14) rfl Run.pairs14
  have h16 : Reach Data.cert 125 38 Data.P16 Data.N16 Data.S16 := h15.pairs1 Run.okT Run.okB1 9 (hs := Data.hs15) rfl Run.pairs15
  have h17 : Reach Data.cert 125 47 Data.P17 Data.N17 Data.S17 := h16.pairs1 Run.okT Run.okB1 9 (hs := Data.hs16) rfl Run.pairs16
  have h18 : Reach Data.cert 125 56 Data.P18 Data.N18 Data.S18 := h17.pairs1 Run.okT Run.okB1 9 (hs := Data.hs17) rfl Run.pairs17
  have h19 : Reach Data.cert 125 66 Data.P19 Data.N19 Data.S19 := h18.pairs1 Run.okT Run.okB1 10 (hs := Data.hs18) rfl Run.pairs18
  have h20 : Reach Data.cert 125 79 Data.P20 Data.N20 Data.S20 := h19.pairs1 Run.okT Run.okB1 13 (hs := Data.hs19) rfl Run.pairs19
  have h21 : Reach Data.cert 125 96 Data.P21 Data.N21 Data.S21 := h20.pairs1 Run.okT Run.okB1 17 (hs := Data.hs20) rfl Run.pairs20
  have h22 : Reach Data.cert 125 125 Data.P22 Data.N22 Data.S22 := h21.pairs1 Run.okT Run.okB1 29 (hs := Data.hs21) rfl Run.pairs21
  have h23 : Reach Data.cert 125 125 Data.P23 Data.N23 Data.S23 := h22.ward Run.okT Data.ward0 Run.ward0
  have h24 : Reach Data.cert 125 125 Data.P24 Data.N24 Data.S24 := h23.ward Run.okT Data.ward1 Run.ward1
  have h25 : Reach Data.cert 125 125 Data.P25 Data.N25 Data.S25 := h24.sym Run.okT Data.sym Run.sym
  have hl : Data.cert.orbs.length = 125 := rfl
  have hf : Reach Data.cert Data.cert.orbs.length Data.cert.orbs.length Data.P25 Data.N25 Data.S25 := by rw [hl]; exact h25
  exact @Reach.boundT _ _ _ _ _ _ _ _ _ _ _ _ _ _ hf Run.okT Run.okB0 Run.okB1 (by decide) Run.scale Run.weight Run.diag Run.last

section
variable {A : Type} [Ring A] (M : CAR A) {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K] [OrderedRing K]
  (S : State M K)

/-- the same bound, written out for `1` times the energy per site -/
theorem energy_ge_exact (ti : TransInv S) (density : 8 * S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 7) :
    -(1 * 4138173705709097433413873) ≤ 4835703278458516698824704 * S.w (M.hamT (0) 1) := by
  have h := energy_exact M S ti density
  rwa [← Semiring.ofNat_eq_natCast, ← Semiring.ofNat_eq_natCast, ← Semiring.ofNat_eq_natCast] at h

/-- the headline in decimals: `e ≥ -0.855754265185` -/
theorem energy_ge_decimal (ti : TransInv S) (density : 8 * S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 7) :
    -(1 * 855754265185) ≤ 1000000000000 * S.w (M.hamT (0) 1) := by
  have h := energy_ge_exact M S ti density
  have o : (0 : K) < 1 := OrderedRing.zero_lt_one
  grind

/-- rounded: `e ≥ -0.85576` -/
theorem energy_ge (ti : TransInv S) (density : 8 * S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 7) :
    -(1 * 85576) ≤ 100000 * S.w (M.hamT (0) 1) := by
  have h := energy_ge_exact M S ti density
  have o : (0 : K) < 1 := OrderedRing.zero_lt_one
  grind
end
end Hubbard.Tp0New
