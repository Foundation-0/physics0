import Hubbard.Reach

/-!
# The diagonal hopping `t'`

`Bound.lean` treats `t' = 0`.  Here the Hamiltonian per site also has the two diagonal bonds that start at the origin, with amplitude
`-t'`, `t' = p / q`.  To stay inside a ring without division the statements are about `q` times the Hamiltonian,

  `M.hamT p q = -q (hop₁₀ + hop₀₁) - p (hop₁₁ + hop₁₋₁) + 8 q n↑ n↓`.

The certificate is evaluated by the same functions as before.  One additional call of `step` (the segment `Run.Diag`) adds the diagonal
hopping term to the accumulator before the final comparison, so `Check.lean` is unchanged.
-/

namespace Hubbard
open Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast
set_option linter.unusedSectionVars false

namespace CAR
variable {A : Type} [Ring A] (M : CAR A)

/-- `q` times the **t-t'-U Hamiltonian per site** for `t = 1`, `t' = p / q`, `U = 8`: the bonds from the origin to `(1, 0)` and `(0, 1)`
with amplitude `-1`, those to `(1, 1)` and `(1, -1)` with amplitude `-t'`, and the repulsion at the origin. -/
def hamT (p : Int) (q : Nat) : A :=
  -((q : A) * (M.hop (0, 0) (1, 0) + M.hop (0, 0) (0, 1))) + -((p : A) * (M.hop (0, 0) (1, 1) + M.hop (0, 0) (1, -1)))
    + ((8 * q : Nat) : A) * (M.dens (0, 0) false * M.dens (0, 0) true)
end CAR

section
variable {A : Type} [Ring A] {M : CAR A} {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K]
  [OrderedRing K] (S : State M K)

/-- the averaged moment of a diagonal pair is twice the sum of the two diagonal bonds of a site -/
theorem wb_diag (ti : TransInv S) : S.wb [((-7, -7), (-8, -8))] = 2 * (S.w (M.hop (0, 0) (1, 1)) + S.w (M.hop (0, 0) (1, -1))) := by
  have h : ∀ i j, S.w (M.hop i j) = S.w (M.E [(i, j)]) + S.w (M.E [(j, i)]) := by
    intro i j; rw [← S.add, M.E_one, M.E_one]; rfl
  have t := fun v D D' h => w_shift S ti v D D' h
  rw [h, h]
  unfold State.wb
  rw [range8]
  simp only [lsum_cons, lsum_nil]
  rw [t (-8, -8) (onP (act 0) [((-7, -7), (-8, -8))]) [((1, 1), (0, 0))] (by decide),
    t (7, -7) (onP (act 1) [((-7, -7), (-8, -8))]) [((0, 0), (1, -1))] (by decide),
    t (7, 7) (onP (act 2) [((-7, -7), (-8, -8))]) [((0, 0), (1, 1))] (by decide),
    t (-8, 8) (onP (act 3) [((-7, -7), (-8, -8))]) [((1, -1), (0, 0))] (by decide),
    t (7, -7) (onP (act 4) [((-7, -7), (-8, -8))]) [((0, 0), (1, -1))] (by decide),
    t (-8, 8) (onP (act 5) [((-7, -7), (-8, -8))]) [((1, -1), (0, 0))] (by decide),
    t (-8, -8) (onP (act 6) [((-7, -7), (-8, -8))]) [((1, 1), (0, 0))] (by decide),
    t (7, 7) (onP (act 7) [((-7, -7), (-8, -8))]) [((0, 0), (1, 1))] (by decide)]
  grind

/-- pair code `65` is the diagonal pair of the class above -/
theorem val_diag : val S [65] = S.wb [((-7, -7), (-8, -8))] := rfl

/-- `final_sound` for an accumulator whose value `a` is bounded below by `b` instead of by zero -/
theorem final_soundT {tab nc lam nu de P N T : Nat} {a b : K} (h4 : 4 ≤ nc) (hA : Acc S tab nc P N T a) (hb : b ≤ a)
    (hf : final tab nc lam nu de P N T = true) (v0 : cv S tab nc 0 = 8) (v1 : cv S tab nc 1 = 7) :
    ((de : Nat) : K) * b ≤ ((lam : Nat) : K) * (2 * ((nu : Nat) : K) + ((de : Nat) : K) * (cv S tab nc 3 - cv S tab nc 2)) := by
  obtain ⟨p, q, hP, hN, hS, hv⟩ := hA
  have h1 := bif_and hf
  have hT : T < 2 ^ 128 := Nat.le_of_ble_eq_true h1.1
  have hp : ∀ i < nc, p i < 2 ^ 128 := fun i hi => by have := sm_ge nc p i hi; omega
  have hq : ∀ i < nc, q i < 2 ^ 128 := fun i hi => by have := sm_ge nc q i hi; omega
  obtain ⟨m, rfl⟩ : ∃ m, nc = m + 4 := ⟨nc - 4, by omega⟩
  have h2 := h1.2
  rw [hP, hN, fld_pk 0 _ p (by omega) hp, fld_pk 1 _ p (by omega) hp, fld_pk 2 _ p (by omega) hp, fld_pk 3 _ p (by omega) hp,
    fld_pk 0 _ q (by omega) hq, fld_pk 1 _ q (by omega) hq, fld_pk 2 _ q (by omega) hq, fld_pk 3 _ q (by omega) hq] at h2
  have sh : ∀ r : Nat → Nat, (∀ i < m + 4, r i < 2 ^ 128) → Nat.shiftRight (pk (m + 4) r) 512 = pk m (fun i => r (i + 4)) := by
    intro r hr
    show pk (m + 4) r >>> (128 + (128 + (128 + 128))) = _
    rw [Nat.shiftRight_add, Nat.shiftRight_add, Nat.shiftRight_add, (pk_split (m + 3) r (hr 0 (by omega))).2,
      (pk_split (m + 2) (fun i => r (i + 1)) (hr 1 (by omega))).2, (pk_split (m + 1) (fun i => r (i + 1 + 1)) (hr 2 (by omega))).2,
      (pk_split m (fun i => r (i + 1 + 1 + 1)) (hr 3 (by omega))).2]
  simp only [forceInt_eq] at h2
  rw [sh p hp, sh q hq, show Nat.sub (m + 4) 4 = m from rfl, tailAbs_eq _ _ m _ _ _ _ _ (fun i hi => hp (i + 4) (by omega)) (fun i hi => hq (i + 4) (by omega))] at h2
  have h3 : (de : Int) * (8 * ((p 0 : Int) - (q 0 : Int)) + 7 * ((p 1 : Int) - (q 1 : Int))
      + ((cw tab (m + 4) 2 * ((p 2 : Int) - (q 2 : Int) + (lam : Int)).natAbs + cw tab (m + 4) 3 * ((p 3 : Int) - (q 3 : Int) - (lam : Int)).natAbs
        + absS m (fun i => cw tab (m + 4) (i + 4)) (fun i => p (i + 4)) (fun i => q (i + 4)) : Nat) : Int))
      ≤ ((2 * lam * nu : Nat) : Int) := (Int.ble'_eq_true _ _).mp h2
  have r := rest_le m (fun i => cw tab (m + 4) (i + 4)) (fun i => p (i + 4)) (fun i => q (i + 4)) (fun i => cv S tab (m + 4) (i + 4)) (fun i _ => cv_bound S)
  have r2 := abs_le (cw tab (m + 4) 2) ((p 2 : Int) - (q 2 : Int) + (lam : Int)) (cv S tab (m + 4) 2) (cv_bound S)
  have r3 := abs_le (cw tab (m + 4) 3) ((p 3 : Int) - (q 3 : Int) - (lam : Int)) (cv S tab (m + 4) 3) (cv_bound S)
  have hv' : a = (((p 0 : Nat) : K) - ((q 0 : Nat) : K)) * 8 + ((((p 1 : Nat) : K) - ((q 1 : Nat) : K)) * 7 + ((((p 2 : Nat) : K) - ((q 2 : Nat) : K)) * cv S tab (m + 4) 2
      + ((((p 3 : Nat) : K) - ((q 3 : Nat) : K)) * cv S tab (m + 4) 3 + num (fun i => cv S tab (m + 4) (i + 4)) m (fun i => p (i + 4)) (fun i => q (i + 4))))) := by
    rw [hv, ← v0, ← v1]; rfl
  have h4 := ints_le (K := K) h3
  generalize ((p 2 : Int) - (q 2 : Int) + (lam : Int)).natAbs = a2 at *
  generalize ((p 3 : Int) - (q 3 : Int) - (lam : Int)).natAbs = a3 at *
  generalize absS m (fun i => cw tab (m + 4) (i + 4)) (fun i => p (i + 4)) (fun i => q (i + 4)) = a4 at *
  generalize cw tab (m + 4) 2 = w2 at *
  generalize cw tab (m + 4) 3 = w3 at *
  generalize num (fun i => cv S tab (m + 4) (i + 4)) m (fun i => p (i + 4)) (fun i => q (i + 4)) = R at *
  generalize cv S tab (m + 4) 2 = c2 at *
  generalize cv S tab (m + 4) 3 = c3 at *
  have n8 : ((8 : Int) : K) = 8 := (Ring.intCast_ofNat (α := K) 8)
  have n7 : ((7 : Int) : K) = 7 := (Ring.intCast_ofNat (α := K) 7)
  simp only [Ring.intCast_mul, Ring.intCast_add, Ring.intCast_sub, Ring.intCast_natCast, Semiring.natCast_mul, Semiring.natCast_add, n8, n7] at h4 r2 r3
  rw [show ((2 : Nat) : K) = 2 from (Semiring.ofNat_eq_natCast 2).symm] at h4
  have key : 0 ≤ (8 * (((p 0 : Nat) : K) - ((q 0 : Nat) : K)) + 7 * (((p 1 : Nat) : K) - ((q 1 : Nat) : K))
      + (((w2 : Nat) : K) * ((a2 : Nat) : K) + ((w3 : Nat) : K) * ((a3 : Nat) : K) + ((a4 : Nat) : K))) + ((lam : Nat) : K) * (c3 - c2) - b := by grind
  have k2 := OrderedRing.mul_nonneg (natCast_nonneg (K := K) de) key
  grind
end

/-- `q` times the energy per site is at least `-q nu / de` in every translation-invariant state with `7/8` electrons per site, that is
`e ≥ -nu / de` for the `t-t'-U` model with `t = 1`, `t' = p / q`, `U = 8`; for every CAR algebra over `ℤ²` and every linearly ordered
commutative ring of values. -/
def EnergyBoundT (p : Int) (q nu de : Nat) : Prop :=
  ∀ {A : Type} [Ring A] (M : CAR A) {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K] [OrderedRing K]
    (S : State M K), TransInv S → 8 * S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 7 →
      -(((q : Nat) : K) * ((nu : Nat) : K)) ≤ ((de : Nat) : K) * S.w (M.hamT p q)

/-- the additional segment and the final comparison: `W = p l` is `t'` times the scale `lam = q l` -/
theorem Reach.boundT {C : Cert} {P N T P' N' T' nu de q l h : Nat} {p W : Int} (r : Reach C C.orbs.length C.orbs.length P N T)
    (hT : C.okT = true) (hB0 : C.okB false = true) (hB1 : C.okB true = true) (hl : 1 ≤ l) (hlam : C.lam = q * l) (hW : W = p * (l : Int))
    (hs : step C.tab C.nc W [65] (stop P' N' T') h P N T = true)
    (hf : final C.tab C.nc C.lam nu de P' N' T' = true) : EnergyBoundT p q nu de := by
  intro A _ M K _ _ _ _ _ _ S ti hd
  have t := okT_sound hT
  have b0 := okB_sound hB0
  have b1 := okB_sound hB1
  have c := cv_head S t.2.2.1
  have nonneg : 0 ≤ tri S false C.blk0 C.orbs C.orbs.length + tri S true C.blk1 C.orbs C.orbs.length := by
    have e0 := tri_full S false b0.1 C.orbs (fun x hx => (b0.2 x hx).2)
    have e1 := tri_full S true b1.1 C.orbs (fun x hx => (b1.2 x hx).2)
    have n0 := AA_nonneg S false (C.blk false) C.orbs
    have n1 := AA_nonneg S true (C.blk true) C.orbs
    rw [← e0] at n0
    rw [← e1] at n1
    have n0' : 0 ≤ tri S false C.blk0 C.orbs C.orbs.length := n0
    have n1' : 0 ≤ tri S true C.blk1 C.orbs C.orbs.length := n1
    grind
  have acc : Acc S C.tab C.nc P' N' T' (tri S false C.blk0 C.orbs C.orbs.length + tri S true C.blk1 C.orbs C.orbs.length + ((W : K) * val S [65] + 0)) :=
    step_good ti t.2.2.2 W [65] (stop_good (S := S) P' N' T') h P N T _ (r S ti) hs
  have hd' : S.w (M.dens (0, 0) false + M.dens (0, 0) true) = S.w (M.dens (0, 0) false) + S.w (M.dens (0, 0) true) := S.add _ _
  have lower : (W : K) * val S [65]
      ≤ tri S false C.blk0 C.orbs C.orbs.length + tri S true C.blk1 C.orbs C.orbs.length + ((W : K) * val S [65] + 0) := by grind
  have f := final_soundT S t.1 acc lower hf (by rw [c.1]; exact wb_unit S) (by rw [c.2.1, wb_site S ti, ← hd', hd])
  rw [c.2.2.1, c.2.2.2, wb_docc S ti, wb_bond S ti, val_diag S, wb_diag S ti, hlam, hW, Ring.intCast_mul, Ring.intCast_natCast, Semiring.natCast_mul] at f
  have e : S.w (M.hamT p q) = -(((q : Nat) : K) * (S.w (M.hop (0, 0) (1, 0)) + S.w (M.hop (0, 0) (0, 1))))
      + -((p : K) * (S.w (M.hop (0, 0) (1, 1)) + S.w (M.hop (0, 0) (1, -1)))) + 8 * ((q : Nat) : K) * S.w (M.dens (0, 0) false * M.dens (0, 0) true) := by
    unfold CAR.hamT
    rw [S.add, S.add, S.neg, S.neg, S.natMul, S.intMul, S.natMul, S.add, S.add, Semiring.natCast_mul]
    rw [show ((8 : Nat) : K) = 8 from (Semiring.ofNat_eq_natCast 8).symm]
  have g : 0 ≤ ((l : Nat) : K) * (((2 : Nat) : K) * (((q : Nat) : K) * ((nu : Nat) : K) + ((de : Nat) : K) * S.w (M.hamT p q))) := by
    rw [e, show ((2 : Nat) : K) = 2 from (Semiring.ofNat_eq_natCast 2).symm]
    generalize S.w (M.hop (0, 0) (1, 0)) = h1 at *
    generalize S.w (M.hop (0, 0) (0, 1)) = h2 at *
    generalize S.w (M.hop (0, 0) (1, 1)) = h3 at *
    generalize S.w (M.hop (0, 0) (1, -1)) = h4 at *
    generalize S.w (M.dens (0, 0) false * M.dens (0, 0) true) = d at *
    grind
  have := pos_cancel (by omega) (pos_cancel hl g)
  grind

end Hubbard
