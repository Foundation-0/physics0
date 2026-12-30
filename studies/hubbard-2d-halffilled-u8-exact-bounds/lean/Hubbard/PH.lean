import Hubbard.Reach

/-!
# The particle-hole symmetric form of the Hamiltonian

`U (n↑ - 1/2)(n↓ - 1/2) = U n↑ n↓ - (U/2)(n↑ + n↓) + U/4`; for `U = 8` the left side is `2 (2 n↑ - 1)(2 n↓ - 1)`.  At one electron per
site the energies differ by `U/2 - U/4 = 2`.
-/

namespace Hubbard
open Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast

/-- the energy per site with the interaction `8 (n↑ - 1/2)(n↓ - 1/2)`, written without fractions -/
def CAR.hamPH {A : Type} [Ring A] (M : CAR A) : A :=
  -(M.hop (0, 0) (1, 0)) + -(M.hop (0, 0) (0, 1)) + 2 * ((2 * M.dens (0, 0) false - 1) * (2 * M.dens (0, 0) true - 1))

theorem CAR.hamPH_eq {A : Type} [Ring A] (M : CAR A) :
    M.hamPH = M.ham + (((-4 : Int) : A) * (M.dens (0, 0) false + M.dens (0, 0) true) + ((2 : Int) : A) * 1) := by
  unfold CAR.hamPH CAR.ham
  rw [show ((8 : Int) : A) = 8 from Ring.intCast_ofNat (α := A) 8, show ((2 : Int) : A) = 2 from Ring.intCast_ofNat (α := A) 2,
    show ((-4 : Int) : A) = -4 from (Ring.intCast_neg (α := A) 4).trans (by rw [show ((4 : Int) : A) = 4 from Ring.intCast_ofNat (α := A) 4])]
  generalize M.dens (0, 0) false = a
  generalize M.dens (0, 0) true = b
  grind

theorem State.w_hamPH {A : Type} [Ring A] {M : CAR A} {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K]
    [OrderedRing K] (S : State M K) (density : S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 1) : S.w M.hamPH = S.w M.ham - 2 := by
  rw [M.hamPH_eq, S.add, S.add, S.intMul, S.intMul, density, S.one,
    show ((2 : Int) : K) = 2 from Ring.intCast_ofNat (α := K) 2,
    show ((-4 : Int) : K) = -4 from (Ring.intCast_neg (α := K) 4).trans (by rw [show ((4 : Int) : K) = 4 from Ring.intCast_ofNat (α := K) 4])]
  grind

end Hubbard
