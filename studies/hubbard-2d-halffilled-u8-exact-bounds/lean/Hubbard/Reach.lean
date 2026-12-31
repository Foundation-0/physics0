import Hubbard.Bound

/-!
# From accepted segments to the bound

`Reach C i j k P N T`: the accumulator state `(P, N, T)` represents the first `i`, `j`, `k` rows of the pair sums of the three
kinds of operators, in every translation-invariant state.  Segments that the kernel accepts extend it.
-/

namespace Hubbard
open Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast
set_option linter.unusedSectionVars false

/-- The energy per site is at least `-nu/de` in every translation-invariant state with one electron per site (half filling), for every CAR
algebra over `ℤ²` and every linearly ordered commutative ring of values. -/
def EnergyBound (nu de : Nat) : Prop :=
  ∀ {A : Type} [Ring A] (M : CAR A) {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K] [OrderedRing K]
    (S : State M K), TransInv S → S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 1 → -((nu : Nat) : K) ≤ ((de : Nat) : K) * S.w M.ham

def Reach (C : Cert) (i j k P N T : Nat) : Prop :=
  ∀ {A : Type} [Ring A] {M : CAR A} {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K] [OrderedRing K]
    (S : State M K), TransInv S → Acc S C.tab C.nc P N T (tri S .m C.blk0 C.orbs i + tri S .p C.blk1 C.orbs j + tri S .t C.blk2 C.orbsT k)

theorem okT_sound {C : Cert} (h : C.okT = true) : 4 ≤ C.nc ∧ 1 ≤ C.lam ∧ headOk C.tab C.nc = true ∧ tabOk C.nc C.tab = true := by
  have h1 := bif_and h
  have h2 := bif_and h1.2
  have h3 := bif_and h2.2
  exact ⟨Nat.le_of_ble_eq_true h1.1, Nat.le_of_ble_eq_true h2.1, h3.1, h3.2⟩

theorem okB_sound {C : Cert} {sec : Sec} (h : C.okB sec = true) : BsOk (C.blk sec) ∧ ∀ o ∈ C.orb sec, OrbOk (C.blk sec) o := by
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

theorem Reach.zero (C : Cert) : Reach C 0 0 0 0 0 0 := by
  intro A _ M K _ _ _ _ _ _ S _
  have := acc_zero (S := S) (tab := C.tab) (nc := C.nc)
  rwa [show tri S .m C.blk0 C.orbs 0 + tri S .p C.blk1 C.orbs 0 + tri S .t C.blk2 C.orbsT 0 = 0 by simp only [tri]; grind]

section
variable {C : Cert} {i j k P N T P' N' T' : Nat}

/-- a segment of the pair loop for the operators `E D * c r` -/
theorem Reach.pairs0 (h : Reach C i j k P N T) (hT : C.okT = true) (hB : C.okB .m = true) (m : Nat) {hs : List (List Nat)} (hm : hs.length = m)
    (hr : C.xsh .m i hs P N T P' N' T' = true) : Reach C (i + m) j k P' N' T' := by
  intro A _ M K _ _ _ _ _ _ S ti
  have t := okT_sound hT
  have b := okB_sound hB
  have hr' : xloop C.tab C.nc .m (C.blk .m) (stop P' N' T') hs (Cert.xsh.nthTail (C.orb .m) i) P N T = true := hr
  rw [nthTail_eq] at hr'
  have := xloop_good ti t.2.2.2 .m b.1 (stop_good (S := S) P' N' T') hs ((C.orb .m).drop i) (fun x hx => b.2 x (List.mem_of_mem_drop hx)) 0 P N T _ (h S ti) hr'
  rw [hm] at this
  rw [tri_add]
  have e : (tri S .m C.blk0 C.orbs i + tri S .m C.blk0 (C.orbs.drop i) m) + tri S .p C.blk1 C.orbs j + tri S .t C.blk2 C.orbsT k = tri S .m C.blk0 C.orbs i + tri S .p C.blk1 C.orbs j + tri S .t C.blk2 C.orbsT k + (tri S .m (C.blk .m) ((C.orb .m).drop i) m + 0) := by
    show _ = _ + (tri S .m C.blk0 (C.orbs.drop i) m + 0); grind
  rw [e]; exact this

/-- a segment of the pair loop for their adjoints -/
theorem Reach.pairs1 (h : Reach C i j k P N T) (hT : C.okT = true) (hB : C.okB .p = true) (m : Nat) {hs : List (List Nat)} (hm : hs.length = m)
    (hr : C.xsh .p j hs P N T P' N' T' = true) : Reach C i (j + m) k P' N' T' := by
  intro A _ M K _ _ _ _ _ _ S ti
  have t := okT_sound hT
  have b := okB_sound hB
  have hr' : xloop C.tab C.nc .p (C.blk .p) (stop P' N' T') hs (Cert.xsh.nthTail (C.orb .p) j) P N T = true := hr
  rw [nthTail_eq] at hr'
  have := xloop_good ti t.2.2.2 .p b.1 (stop_good (S := S) P' N' T') hs ((C.orb .p).drop j) (fun x hx => b.2 x (List.mem_of_mem_drop hx)) 0 P N T _ (h S ti) hr'
  rw [hm] at this
  rw [tri_add]
  have e : tri S .m C.blk0 C.orbs i + (tri S .p C.blk1 C.orbs j + tri S .p C.blk1 (C.orbs.drop j) m) + tri S .t C.blk2 C.orbsT k = tri S .m C.blk0 C.orbs i + tri S .p C.blk1 C.orbs j + tri S .t C.blk2 C.orbsT k + (tri S .p (C.blk .p) ((C.orb .p).drop j) m + 0) := by
    show _ = _ + (tri S .p C.blk1 (C.orbs.drop j) m + 0); grind
  rw [e]; exact this

/-- a segment of the pair loop for the spin-triplet operators -/
theorem Reach.pairs2 (h : Reach C i j k P N T) (hT : C.okT = true) (hB : C.okB .t = true) (m : Nat) {hs : List (List Nat)} (hm : hs.length = m)
    (hr : C.xsh .t k hs P N T P' N' T' = true) : Reach C i j (k + m) P' N' T' := by
  intro A _ M K _ _ _ _ _ _ S ti
  have t := okT_sound hT
  have b := okB_sound hB
  have hr' : xloop C.tab C.nc .t (C.blk .t) (stop P' N' T') hs (Cert.xsh.nthTail (C.orb .t) k) P N T = true := hr
  rw [nthTail_eq] at hr'
  have := xloop_good ti t.2.2.2 .t b.1 (stop_good (S := S) P' N' T') hs ((C.orb .t).drop k) (fun x hx => b.2 x (List.mem_of_mem_drop hx)) 0 P N T _ (h S ti) hr'
  rw [hm] at this
  rw [tri_add]
  have e : tri S .m C.blk0 C.orbs i + tri S .p C.blk1 C.orbs j + (tri S .t C.blk2 C.orbsT k + tri S .t C.blk2 (C.orbsT.drop k) m) = tri S .m C.blk0 C.orbs i + tri S .p C.blk1 C.orbs j + tri S .t C.blk2 C.orbsT k + (tri S .t (C.blk .t) ((C.orb .t).drop k) m + 0) := by
    show _ = _ + (tri S .t C.blk2 (C.orbsT.drop k) m + 0); grind
  rw [e]; exact this

/-- adding multiples of the linear identities between moments -/
theorem Reach.ward (h : Reach C i j k P N T) (hT : C.okT = true) (ws : List Ward) (hr : wloop C.tab C.nc ws (stop P' N' T') P N T = true) : Reach C i j k P' N' T' := by
  intro A _ M K _ _ _ _ _ _ S ti
  have := wloop_good ti (okT_sound hT).2.2.2 ws (stop_good (S := S) P' N' T') 0 P N T _ (h S ti) hr
  rwa [show ∀ z : K, z + 0 = z by intro z; grind] at this

/-- moving weight between classes that are images of each other -/
theorem Reach.sym (h : Reach C i j k P N T) (hT : C.okT = true) (ws : List Sym) (hr : sloop C.tab C.nc ws (stop P' N' T') P N T = true) : Reach C i j k P' N' T' := by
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
theorem Reach.bound {C : Cert} {P N T nu de : Nat} (h : Reach C C.orbs.length C.orbs.length C.orbsT.length P N T) (hT : C.okT = true)
    (hB0 : C.okB .m = true) (hB1 : C.okB .p = true) (hB2 : C.okB .t = true)
    (hf : final C.tab C.nc C.lam nu de P N T = true) : EnergyBound nu de := by
  intro A _ M K _ _ _ _ _ _ S ti hd
  have t := okT_sound hT
  have b0 := okB_sound hB0
  have b1 := okB_sound hB1
  have b2 := okB_sound hB2
  have c := cv_head S t.2.2.1
  have nonneg : 0 ≤ tri S .m C.blk0 C.orbs C.orbs.length + tri S .p C.blk1 C.orbs C.orbs.length + tri S .t C.blk2 C.orbsT C.orbsT.length := by
    have e0 := tri_full S .m b0.1 C.orbs (fun x hx => (b0.2 x hx).2)
    have e1 := tri_full S .p b1.1 C.orbs (fun x hx => (b1.2 x hx).2)
    have e2 := tri_full S .t b2.1 C.orbsT (fun x hx => (b2.2 x hx).2)
    have n0 := AA_nonneg S .m (C.blk .m) C.orbs
    have n1 := AA_nonneg S .p (C.blk .p) C.orbs
    have n2 := AA_nonneg S .t (C.blk .t) C.orbsT
    rw [← e0] at n0
    rw [← e1] at n1
    rw [← e2] at n2
    have n0' : 0 ≤ tri S .m C.blk0 C.orbs C.orbs.length := n0
    have n1' : 0 ≤ tri S .p C.blk1 C.orbs C.orbs.length := n1
    have n2' : 0 ≤ tri S .t C.blk2 C.orbsT C.orbsT.length := n2
    grind
  have hd' : S.w (M.dens (0, 0) false + M.dens (0, 0) true) = S.w (M.dens (0, 0) false) + S.w (M.dens (0, 0) true) := S.add _ _
  have f := final_sound S t.1 t.2.1 (h S ti) nonneg hf (by rw [c.1]; exact wb_unit S) (by rw [c.2.1, wb_site S ti, ← hd', hd]; grind)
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
