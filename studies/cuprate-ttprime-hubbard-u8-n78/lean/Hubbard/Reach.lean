import Hubbard.Bound

/-!
# From accepted segments to the bound

`Reach C i j P N T`: the accumulator state `(P, N, T)` represents the first `i` rows of the pair sum of the first sector plus the
first `j` rows of the second one, in every translation-invariant state.  Segments that the kernel accepts extend it.
-/

namespace Hubbard
open Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast
set_option linter.unusedSectionVars false

/-- The energy per site is at least `-nu/de` in every translation-invariant state with `7/8` electrons per site, for every CAR
algebra over `ℤ²` and every linearly ordered commutative ring of values. -/
def EnergyBound (nu de : Nat) : Prop :=
  ∀ {A : Type} [Ring A] (M : CAR A) {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K] [OrderedRing K]
    (S : State M K), TransInv S → 8 * S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 7 → -((nu : Nat) : K) ≤ ((de : Nat) : K) * S.w M.ham

def Reach (C : Cert) (i j P N T : Nat) : Prop :=
  ∀ {A : Type} [Ring A] {M : CAR A} {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K] [OrderedRing K]
    (S : State M K), TransInv S → Acc S C.tab C.nc P N T (tri S false C.blk0 C.orbs i + tri S true C.blk1 C.orbs j)

theorem okT_sound {C : Cert} (h : C.okT = true) : 4 ≤ C.nc ∧ 1 ≤ C.lam ∧ headOk C.tab C.nc = true ∧ tabOk C.nc C.tab = true := by
  have h1 := bif_and h
  have h2 := bif_and h1.2
  have h3 := bif_and h2.2
  exact ⟨Nat.le_of_ble_eq_true h1.1, Nat.le_of_ble_eq_true h2.1, h3.1, h3.2⟩

theorem okB_sound {C : Cert} {sec : Bool} (h : C.okB sec = true) : BsOk (C.blk sec) ∧ ∀ o ∈ C.orbs, OrbOk (C.blk sec) o := by
  have h1 := bif_and h
  have h2 := bif_and h1.2
  refine ⟨⟨Nat.le_of_ble_eq_true h1.1, all'_mem h2.1⟩, fun o ho => ?_⟩
  have h3 := bif_and (all'_mem h2.2 o ho)
  exact ⟨h3.1, rowOk_sound o _ h3.2⟩

theorem nthTail_eq (l : List Orb) : ∀ a, Cert.xsh.nthTail l a = l.drop a := by
  induction l with
  | nil => intro a; cases a <;> rfl
  | cons x t ih => intro a; cases a with
    | zero => rfl
    | succ a => exact ih a

theorem Reach.zero (C : Cert) : Reach C 0 0 0 0 0 := by
  intro A _ M K _ _ _ _ _ _ S _
  have := acc_zero (S := S) (tab := C.tab) (nc := C.nc)
  rwa [show tri S false C.blk0 C.orbs 0 + tri S true C.blk1 C.orbs 0 = 0 by simp only [tri]; grind]

section
variable {C : Cert} {i j P N T P' N' T' : Nat}

/-- a segment of the pair loop of the first sector -/
theorem Reach.pairs0 (h : Reach C i j P N T) (hT : C.okT = true) (hB : C.okB false = true) (m : Nat) {hs : List (List Nat)} (hm : hs.length = m)
    (hr : C.xsh false i hs P N T P' N' T' = true) : Reach C (i + m) j P' N' T' := by
  intro A _ M K _ _ _ _ _ _ S ti
  have t := okT_sound hT
  have b := okB_sound hB
  have hr' : xloop C.tab C.nc false (C.blk false) (stop P' N' T') hs (Cert.xsh.nthTail C.orbs i) P N T = true := hr
  rw [nthTail_eq] at hr'
  have := xloop_good ti t.2.2.2 false b.1 (stop_good (S := S) P' N' T') hs (C.orbs.drop i) (fun x hx => b.2 x (List.mem_of_mem_drop hx)) 0 P N T _ (h S ti) hr'
  rw [hm] at this
  rw [tri_add]
  rwa [show tri S false C.blk0 C.orbs i + tri S false C.blk0 (C.orbs.drop i) m + tri S true C.blk1 C.orbs j
    = tri S false C.blk0 C.orbs i + tri S true C.blk1 C.orbs j + (tri S false (C.blk false) (C.orbs.drop i) m + 0) by
      show _ = _ + (tri S false C.blk0 (C.orbs.drop i) m + 0); grind]

/-- a segment of the pair loop of the second sector -/
theorem Reach.pairs1 (h : Reach C i j P N T) (hT : C.okT = true) (hB : C.okB true = true) (m : Nat) {hs : List (List Nat)} (hm : hs.length = m)
    (hr : C.xsh true j hs P N T P' N' T' = true) : Reach C i (j + m) P' N' T' := by
  intro A _ M K _ _ _ _ _ _ S ti
  have t := okT_sound hT
  have b := okB_sound hB
  have hr' : xloop C.tab C.nc true (C.blk true) (stop P' N' T') hs (Cert.xsh.nthTail C.orbs j) P N T = true := hr
  rw [nthTail_eq] at hr'
  have := xloop_good ti t.2.2.2 true b.1 (stop_good (S := S) P' N' T') hs (C.orbs.drop j) (fun x hx => b.2 x (List.mem_of_mem_drop hx)) 0 P N T _ (h S ti) hr'
  rw [hm] at this
  rw [tri_add]
  rwa [show tri S false C.blk0 C.orbs i + (tri S true C.blk1 C.orbs j + tri S true C.blk1 (C.orbs.drop j) m)
    = tri S false C.blk0 C.orbs i + tri S true C.blk1 C.orbs j + (tri S true (C.blk true) (C.orbs.drop j) m + 0) by
      show _ = _ + (tri S true C.blk1 (C.orbs.drop j) m + 0); grind]

/-- adding multiples of the linear identities between moments -/
theorem Reach.ward (h : Reach C i j P N T) (hT : C.okT = true) (ws : List Ward) (hr : wloop C.tab C.nc ws (stop P' N' T') P N T = true) : Reach C i j P' N' T' := by
  intro A _ M K _ _ _ _ _ _ S ti
  have := wloop_good ti (okT_sound hT).2.2.2 ws (stop_good (S := S) P' N' T') 0 P N T _ (h S ti) hr
  rwa [show ∀ z : K, z + 0 = z by intro z; grind] at this

/-- moving weight between classes that are images of each other -/
theorem Reach.sym (h : Reach C i j P N T) (hT : C.okT = true) (ws : List Sym) (hr : sloop C.tab C.nc ws (stop P' N' T') P N T = true) : Reach C i j P' N' T' := by
  intro A _ M K _ _ _ _ _ _ S ti
  have := sloop_good ti (okT_sound hT).2.2.2 ws (stop_good (S := S) P' N' T') 0 P N T _ (h S ti) hr
  rwa [show ∀ z : K, z + 0 = z by intro z; grind] at this
end

/-- the four special classes -/
theorem cv_head {A : Type} [Ring A] {M : CAR A} {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K] [OrderedRing K]
    (S : State M K) {tab nc : Nat} (h : headOk tab nc = true) :
    cv S tab nc 0 = S.wb [] ∧ cv S tab nc 1 = S.wb [((-8, -8), (-8, -8))] ∧ cv S tab nc 2 = S.wb [((-7, -8), (-8, -8))]
      ∧ cv S tab nc 3 = S.wb [((-8, -8), (-8, -8)), ((-8, -8), (-8, -8))] := by
  have h1 := bif_and h
  have h2 := bif_and h1.2
  have h3 := bif_and h2.2
  unfold cv val wbs
  rw [Nat.eq_of_beq_eq_true h1.1, Nat.eq_of_beq_eq_true h2.1, Nat.eq_of_beq_eq_true h3.1, Nat.eq_of_beq_eq_true h3.2]
  exact ⟨rfl, rfl, rfl, rfl⟩

/-- the final comparison -/
theorem Reach.bound {C : Cert} {P N T nu de : Nat} (h : Reach C C.orbs.length C.orbs.length P N T) (hT : C.okT = true) (hB0 : C.okB false = true) (hB1 : C.okB true = true)
    (hf : final C.tab C.nc C.lam nu de P N T = true) : EnergyBound nu de := by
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
  have hd' : S.w (M.dens (0, 0) false + M.dens (0, 0) true) = S.w (M.dens (0, 0) false) + S.w (M.dens (0, 0) true) := S.add _ _
  have f := final_sound S t.1 t.2.1 (h S ti) nonneg hf (by rw [c.1]; exact wb_unit S) (by rw [c.2.1, wb_site S ti, ← hd', hd])
  rw [c.2.2.1, c.2.2.2, wb_docc S ti, wb_bond S ti] at f
  have e : S.w M.ham = -(S.w (M.hop (0, 0) (1, 0))) + -(S.w (M.hop (0, 0) (0, 1))) + 8 * S.w (M.dens (0, 0) false * M.dens (0, 0) true) := by
    unfold CAR.ham
    rw [S.add, S.add, S.neg, S.neg, S.intMul]
    rw [show ((8 : Int) : K) = 8 from Ring.intCast_ofNat (α := K) 8]
  have g : 0 ≤ ((2 : Nat) : K) * (((nu : Nat) : K) + ((de : Nat) : K) * S.w M.ham) := by
    rw [e, show ((2 : Nat) : K) = 2 from (Semiring.ofNat_eq_natCast 2).symm]; grind
  have := pos_cancel (by omega) g
  grind

/-- **Soundness of the checker for arbitrary certificates**: whatever the data are, acceptance implies the energy bound. -/
theorem Cert.run_sound (C : Cert) (hint0 hint1 : List (List Nat)) (ward : List Ward) (sym : List Sym) (nu de : Nat)
    (h : C.run hint0 hint1 ward sym nu de = true) : EnergyBound nu de := by
  have h1 := bif_and h
  have h2 := bif_and h1.2
  have h3 := bif_and h2.2
  have h4 := bif_and h3.2
  have h5 := bif_and h4.2
  have l0 := Nat.eq_of_beq_eq_true h1.1
  have l1 := Nat.eq_of_beq_eq_true h2.1
  have t := okT_sound h3.1
  have b0 := okB_sound h4.1
  have b1 := okB_sound h5.1
  intro A _ M K _ _ _ _ _ _ S ti hd
  let Q : K → Prop := fun a => ∃ P N T, Acc S C.tab C.nc P N T a ∧ final C.tab C.nc C.lam nu de P N T = true
  have g0 : Good S C.tab C.nc Q (fun _ => final C.tab C.nc C.lam nu de) 0 := by
    intro _ P N T a hA hr
    exact ⟨P, N, T, by rwa [show a + 0 = a by grind], hr⟩
  have g := xloop_good ti t.2.2.2 false b0.1 (xloop_good ti t.2.2.2 true b1.1 (wloop_good ti t.2.2.2 ward (sloop_good ti t.2.2.2 sym g0)) hint1 C.orbs b1.2) hint0 C.orbs b0.2
  obtain ⟨P, N, T, hA, hf⟩ := g 0 0 0 0 0 acc_zero h5.2
  have c := cv_head S t.2.2.1
  rw [l0, l1] at hA
  have e0 := tri_full S false b0.1 C.orbs (fun x hx => (b0.2 x hx).2)
  have e1 := tri_full S true b1.1 C.orbs (fun x hx => (b1.2 x hx).2)
  have n0 := AA_nonneg S false (C.blk false) C.orbs
  have n1 := AA_nonneg S true (C.blk true) C.orbs
  rw [← e0] at n0
  rw [← e1] at n1
  have hd' : S.w (M.dens (0, 0) false + M.dens (0, 0) true) = S.w (M.dens (0, 0) false) + S.w (M.dens (0, 0) true) := S.add _ _
  have f := final_sound S t.1 t.2.1 hA (by grind) hf (by rw [c.1]; exact wb_unit S) (by rw [c.2.1, wb_site S ti, ← hd', hd])
  rw [c.2.2.1, c.2.2.2, wb_docc S ti, wb_bond S ti] at f
  have e : S.w M.ham = -(S.w (M.hop (0, 0) (1, 0))) + -(S.w (M.hop (0, 0) (0, 1))) + 8 * S.w (M.dens (0, 0) false * M.dens (0, 0) true) := by
    unfold CAR.ham
    rw [S.add, S.add, S.neg, S.neg, S.intMul]
    rw [show ((8 : Int) : K) = 8 from Ring.intCast_ofNat (α := K) 8]
  have g : 0 ≤ ((2 : Nat) : K) * (((nu : Nat) : K) + ((de : Nat) : K) * S.w M.ham) := by
    rw [e, show ((2 : Nat) : K) = 2 from (Semiring.ofNat_eq_natCast 2).symm]; grind
  have := pos_cancel (by omega) g
  grind

end Hubbard
