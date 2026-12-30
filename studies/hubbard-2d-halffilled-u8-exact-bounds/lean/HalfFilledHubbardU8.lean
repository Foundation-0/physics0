import Hubbard.PH
import HalfFilledHubbardU8.Run.Pairs0
import HalfFilledHubbardU8.Run.Pairs1
import HalfFilledHubbardU8.Run.Pairs2
import HalfFilledHubbardU8.Run.Pairs3
import HalfFilledHubbardU8.Run.Pairs4
import HalfFilledHubbardU8.Run.Pairs5
import HalfFilledHubbardU8.Run.Pairs6
import HalfFilledHubbardU8.Run.Pairs7
import HalfFilledHubbardU8.Run.Pairs8
import HalfFilledHubbardU8.Run.Pairs9
import HalfFilledHubbardU8.Run.Pairs10
import HalfFilledHubbardU8.Run.Pairs11
import HalfFilledHubbardU8.Run.Pairs12
import HalfFilledHubbardU8.Run.Pairs13
import HalfFilledHubbardU8.Run.Pairs14
import HalfFilledHubbardU8.Run.Pairs15
import HalfFilledHubbardU8.Run.Pairs16
import HalfFilledHubbardU8.Run.Pairs17
import HalfFilledHubbardU8.Run.Pairs18
import HalfFilledHubbardU8.Run.Pairs19
import HalfFilledHubbardU8.Run.Pairs20
import HalfFilledHubbardU8.Run.Pairs21
import HalfFilledHubbardU8.Run.Pairs22
import HalfFilledHubbardU8.Run.Pairs23
import HalfFilledHubbardU8.Run.Pairs24
import HalfFilledHubbardU8.Run.Pairs25
import HalfFilledHubbardU8.Run.Pairs26
import HalfFilledHubbardU8.Run.Pairs27
import HalfFilledHubbardU8.Run.Pairs28
import HalfFilledHubbardU8.Run.Pairs29
import HalfFilledHubbardU8.Run.Pairs30
import HalfFilledHubbardU8.Run.Pairs31
import HalfFilledHubbardU8.Run.Pairs32
import HalfFilledHubbardU8.Run.Pairs33
import HalfFilledHubbardU8.Run.Pairs34
import HalfFilledHubbardU8.Run.Pairs35
import HalfFilledHubbardU8.Run.Pairs36
import HalfFilledHubbardU8.Run.Pairs37
import HalfFilledHubbardU8.Run.Pairs38
import HalfFilledHubbardU8.Run.Pairs39
import HalfFilledHubbardU8.Run.Ward0
import HalfFilledHubbardU8.Run.Ward1
import HalfFilledHubbardU8.Run.Sym
import HalfFilledHubbardU8.Run.Static

/-!
# A lower bound for the half-filled Hubbard model on the infinite square lattice

`t = 1`, `t' = 0`, `U = 8`, one electron per site.  The certificate is a sum of squares over 130 orbits of operators `E(D) c_r`, their
adjoints, and 37 orbits of spin-triplet operators; its complete evaluation (17260 operator classes) is carried out by the kernel, in the
segments `Run.*`.  Only `Init` is imported.

* `CAR A`: a ring with involution containing fermion annihilators `c i s` for every site `i` of `ℤ²` and spin `s`.
* `State M K`: the real part of a state, with values in a linearly ordered commutative ring `K` (for instance the reals).
* `TransInv S`: translation invariance of all normal ordered monomials.
* `M.ham`: the energy per site `-t ∑ (c⁺c + h.c.) + U n↑ n↓`;  `M.hamPH`: the same with `U (n↑ - 1/2)(n↓ - 1/2)`.

Neither particle-hole symmetry nor spin or pseudospin rotation symmetry of the state is assumed.
-/

namespace HalfFilledHubbardU8
open Hubbard Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast

/-- The exact value of the certificate: `e ≥ -41933872420224234341557/75557863725914323419136 = -0.554990180404505524…`. -/
theorem energy_exact : EnergyBound 41933872420224234341557 75557863725914323419136 := by
  have h0 : Reach Data.cert 0 0 0 Data.P0 Data.N0 Data.S0 := Reach.zero Data.cert
  have h1 : Reach Data.cert 4 0 0 Data.P1 Data.N1 Data.S1 := h0.pairs0 Run.okT Run.okB0 4 (hs := Data.hs0) rfl Run.pairs0
  have h2 : Reach Data.cert 8 0 0 Data.P2 Data.N2 Data.S2 := h1.pairs0 Run.okT Run.okB0 4 (hs := Data.hs1) rfl Run.pairs1
  have h3 : Reach Data.cert 12 0 0 Data.P3 Data.N3 Data.S3 := h2.pairs0 Run.okT Run.okB0 4 (hs := Data.hs2) rfl Run.pairs2
  have h4 : Reach Data.cert 17 0 0 Data.P4 Data.N4 Data.S4 := h3.pairs0 Run.okT Run.okB0 5 (hs := Data.hs3) rfl Run.pairs3
  have h5 : Reach Data.cert 21 0 0 Data.P5 Data.N5 Data.S5 := h4.pairs0 Run.okT Run.okB0 4 (hs := Data.hs4) rfl Run.pairs4
  have h6 : Reach Data.cert 25 0 0 Data.P6 Data.N6 Data.S6 := h5.pairs0 Run.okT Run.okB0 4 (hs := Data.hs5) rfl Run.pairs5
  have h7 : Reach Data.cert 30 0 0 Data.P7 Data.N7 Data.S7 := h6.pairs0 Run.okT Run.okB0 5 (hs := Data.hs6) rfl Run.pairs6
  have h8 : Reach Data.cert 35 0 0 Data.P8 Data.N8 Data.S8 := h7.pairs0 Run.okT Run.okB0 5 (hs := Data.hs7) rfl Run.pairs7
  have h9 : Reach Data.cert 40 0 0 Data.P9 Data.N9 Data.S9 := h8.pairs0 Run.okT Run.okB0 5 (hs := Data.hs8) rfl Run.pairs8
  have h10 : Reach Data.cert 46 0 0 Data.P10 Data.N10 Data.S10 := h9.pairs0 Run.okT Run.okB0 6 (hs := Data.hs9) rfl Run.pairs9
  have h11 : Reach Data.cert 52 0 0 Data.P11 Data.N11 Data.S11 := h10.pairs0 Run.okT Run.okB0 6 (hs := Data.hs10) rfl Run.pairs10
  have h12 : Reach Data.cert 58 0 0 Data.P12 Data.N12 Data.S12 := h11.pairs0 Run.okT Run.okB0 6 (hs := Data.hs11) rfl Run.pairs11
  have h13 : Reach Data.cert 65 0 0 Data.P13 Data.N13 Data.S13 := h12.pairs0 Run.okT Run.okB0 7 (hs := Data.hs12) rfl Run.pairs12
  have h14 : Reach Data.cert 73 0 0 Data.P14 Data.N14 Data.S14 := h13.pairs0 Run.okT Run.okB0 8 (hs := Data.hs13) rfl Run.pairs13
  have h15 : Reach Data.cert 81 0 0 Data.P15 Data.N15 Data.S15 := h14.pairs0 Run.okT Run.okB0 8 (hs := Data.hs14) rfl Run.pairs14
  have h16 : Reach Data.cert 91 0 0 Data.P16 Data.N16 Data.S16 := h15.pairs0 Run.okT Run.okB0 10 (hs := Data.hs15) rfl Run.pairs15
  have h17 : Reach Data.cert 103 0 0 Data.P17 Data.N17 Data.S17 := h16.pairs0 Run.okT Run.okB0 12 (hs := Data.hs16) rfl Run.pairs16
  have h18 : Reach Data.cert 130 0 0 Data.P18 Data.N18 Data.S18 := h17.pairs0 Run.okT Run.okB0 27 (hs := Data.hs17) rfl Run.pairs17
  have h19 : Reach Data.cert 130 5 0 Data.P19 Data.N19 Data.S19 := h18.pairs1 Run.okT Run.okB1 5 (hs := Data.hs18) rfl Run.pairs18
  have h20 : Reach Data.cert 130 9 0 Data.P20 Data.N20 Data.S20 := h19.pairs1 Run.okT Run.okB1 4 (hs := Data.hs19) rfl Run.pairs19
  have h21 : Reach Data.cert 130 13 0 Data.P21 Data.N21 Data.S21 := h20.pairs1 Run.okT Run.okB1 4 (hs := Data.hs20) rfl Run.pairs20
  have h22 : Reach Data.cert 130 18 0 Data.P22 Data.N22 Data.S22 := h21.pairs1 Run.okT Run.okB1 5 (hs := Data.hs21) rfl Run.pairs21
  have h23 : Reach Data.cert 130 22 0 Data.P23 Data.N23 Data.S23 := h22.pairs1 Run.okT Run.okB1 4 (hs := Data.hs22) rfl Run.pairs22
  have h24 : Reach Data.cert 130 27 0 Data.P24 Data.N24 Data.S24 := h23.pairs1 Run.okT Run.okB1 5 (hs := Data.hs23) rfl Run.pairs23
  have h25 : Reach Data.cert 130 32 0 Data.P25 Data.N25 Data.S25 := h24.pairs1 Run.okT Run.okB1 5 (hs := Data.hs24) rfl Run.pairs24
  have h26 : Reach Data.cert 130 37 0 Data.P26 Data.N26 Data.S26 := h25.pairs1 Run.okT Run.okB1 5 (hs := Data.hs25) rfl Run.pairs25
  have h27 : Reach Data.cert 130 43 0 Data.P27 Data.N27 Data.S27 := h26.pairs1 Run.okT Run.okB1 6 (hs := Data.hs26) rfl Run.pairs26
  have h28 : Reach Data.cert 130 49 0 Data.P28 Data.N28 Data.S28 := h27.pairs1 Run.okT Run.okB1 6 (hs := Data.hs27) rfl Run.pairs27
  have h29 : Reach Data.cert 130 54 0 Data.P29 Data.N29 Data.S29 := h28.pairs1 Run.okT Run.okB1 5 (hs := Data.hs28) rfl Run.pairs28
  have h30 : Reach Data.cert 130 61 0 Data.P30 Data.N30 Data.S30 := h29.pairs1 Run.okT Run.okB1 7 (hs := Data.hs29) rfl Run.pairs29
  have h31 : Reach Data.cert 130 67 0 Data.P31 Data.N31 Data.S31 := h30.pairs1 Run.okT Run.okB1 6 (hs := Data.hs30) rfl Run.pairs30
  have h32 : Reach Data.cert 130 75 0 Data.P32 Data.N32 Data.S32 := h31.pairs1 Run.okT Run.okB1 8 (hs := Data.hs31) rfl Run.pairs31
  have h33 : Reach Data.cert 130 84 0 Data.P33 Data.N33 Data.S33 := h32.pairs1 Run.okT Run.okB1 9 (hs := Data.hs32) rfl Run.pairs32
  have h34 : Reach Data.cert 130 93 0 Data.P34 Data.N34 Data.S34 := h33.pairs1 Run.okT Run.okB1 9 (hs := Data.hs33) rfl Run.pairs33
  have h35 : Reach Data.cert 130 106 0 Data.P35 Data.N35 Data.S35 := h34.pairs1 Run.okT Run.okB1 13 (hs := Data.hs34) rfl Run.pairs34
  have h36 : Reach Data.cert 130 130 0 Data.P36 Data.N36 Data.S36 := h35.pairs1 Run.okT Run.okB1 24 (hs := Data.hs35) rfl Run.pairs35
  have h37 : Reach Data.cert 130 130 6 Data.P37 Data.N37 Data.S37 := h36.pairs2 Run.okT Run.okB2 6 (hs := Data.hs36) rfl Run.pairs36
  have h38 : Reach Data.cert 130 130 13 Data.P38 Data.N38 Data.S38 := h37.pairs2 Run.okT Run.okB2 7 (hs := Data.hs37) rfl Run.pairs37
  have h39 : Reach Data.cert 130 130 21 Data.P39 Data.N39 Data.S39 := h38.pairs2 Run.okT Run.okB2 8 (hs := Data.hs38) rfl Run.pairs38
  have h40 : Reach Data.cert 130 130 37 Data.P40 Data.N40 Data.S40 := h39.pairs2 Run.okT Run.okB2 16 (hs := Data.hs39) rfl Run.pairs39
  have h41 : Reach Data.cert 130 130 37 Data.P41 Data.N41 Data.S41 := h40.ward Run.okT Data.ward0 Run.ward0
  have h42 : Reach Data.cert 130 130 37 Data.P42 Data.N42 Data.S42 := h41.ward Run.okT Data.ward1 Run.ward1
  have h43 : Reach Data.cert 130 130 37 Data.P43 Data.N43 Data.S43 := h42.sym Run.okT Data.sym Run.sym
  have hl : Data.cert.orbs.length = 130 := rfl
  have ht : Data.cert.orbsT.length = 37 := rfl
  have hf : Reach Data.cert Data.cert.orbs.length Data.cert.orbs.length Data.cert.orbsT.length Data.P43 Data.N43 Data.S43 := by rw [hl, ht]; exact h43
  exact @Reach.bound _ _ _ _ _ _ hf Run.okT Run.okB0 Run.okB1 Run.okB2 Run.last

section
variable {A : Type} [Ring A] (M : CAR A) {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K] [OrderedRing K]
  (S : State M K)

/-- the bound for `U n↑ n↓`, written out -/
theorem energy_std (ti : TransInv S) (density : S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 1) :
    -(41933872420224234341557 : K) ≤ 75557863725914323419136 * S.w M.ham := by
  have h := energy_exact M S ti density
  rwa [← Semiring.ofNat_eq_natCast, ← Semiring.ofNat_eq_natCast] at h

/-- the bound for `U (n↑ - 1/2)(n↓ - 1/2)`: `e ≥ -193049599872052881179829/75557863725914323419136 = -2.554990180404505524…` -/
theorem energy_ph (ti : TransInv S) (density : S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 1) :
    -(193049599872052881179829 : K) ≤ 75557863725914323419136 * S.w M.hamPH := by
  have h := energy_std M S ti density
  have o : (0 : K) < 1 := OrderedRing.zero_lt_one
  rw [S.w_hamPH density]
  grind

/-- in decimals: `e ≥ -0.554990180405` -/
theorem energy_std_decimal (ti : TransInv S) (density : S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 1) :
    -(554990180405 : K) ≤ 1000000000000 * S.w M.ham := by
  have h := energy_std M S ti density
  have o : (0 : K) < 1 := OrderedRing.zero_lt_one
  grind

/-- rounded: `e ≥ -0.55500`, above the value `-0.565` of the numerical bootstrap -/
theorem energy_std_rounded (ti : TransInv S) (density : S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 1) :
    -(55500 : K) ≤ 100000 * S.w M.ham := by
  have h := energy_std M S ti density
  have o : (0 : K) < 1 := OrderedRing.zero_lt_one
  grind

/-- strictly better than `-0.565` -/
theorem energy_beats_565 (ti : TransInv S) (density : S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 1) :
    -(565 : K) < 1000 * S.w M.ham := by
  have h := energy_std M S ti density
  have o : (0 : K) < 1 := OrderedRing.zero_lt_one
  grind
end
end HalfFilledHubbardU8
