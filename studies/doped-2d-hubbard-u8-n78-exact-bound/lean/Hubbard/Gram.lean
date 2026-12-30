import Hubbard.Pack

/-!
# The pair loop is a sum of squares

The weights computed for an unordered pair of orbits and a relative orientation are the coefficients of
`∑_blocks wt ∑_columns ∑_s w (v† v)`, where `v` runs over combinations of the images of the seed operators.
-/

namespace Hubbard
open Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast
set_option linter.unusedSectionVars false

theorem mulK_eq (g h : Nat) : mulK g h = mulT g h := rfl
theorem inv_tab : ∀ m < 8, ∀ k < 8, ∀ q < 8, mulT (mulT (mulT m k) (invK q)) q = mulT m k := by decide +kernel
theorem r_perm : ∀ m < 8, ∀ q < 8, ((List.range 8).map (fun k => mulT (mulT m k) (invK q))).Perm (List.range 8) := by decide +kernel

theorem psi_eq (ph : List Int) (g g' k : Nat) :
    psi ph g g' k = lsum (List.range 8) (fun g0 => nth 0 ph g0 * nth 0 ph (mulT (mulT (mulT g0 g) k) (invK g'))) := by
  unfold psi
  rw [lrec_lsum, range8]
  exact Int.add_zero _

/-- the orbit representative at its site -/
noncomputable def Xo (o : Orb) : Seed Site := onS st (dS (nth ([], 0) o.im 0))

section
variable {A : Type} [Ring A] {M : CAR A} {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K]
  [OrderedRing K] (S : State M K)

theorem intCast_lsum {ι : Type} (l : List ι) (f : ι → Int) : ((lsum l f : Int) : K) = lsum l (fun x => ((f x : Int) : K)) := by
  induction l with
  | nil => exact Ring.intCast_zero
  | cons x l ih => rw [lsum_cons, lsum_cons, ← ih]; exact Ring.intCast_add _ _

theorem im (a b : Int) : ((a * b : Int) : K) = (a : K) * (b : K) := Ring.intCast_mul a b

/-- Schur-type identity: the `psi`-weighted sum over orientations is a double sum over the group. -/
theorem grp (sec : Bool) (ph : List Int) (X Y : Seed Site) {p q : Nat} (hp : p < 8) (hq : q < 8) :
    lsum (List.range 8) (fun k => ((psi ph p q k : Int) : K) * S.Yb sec X (onS (act k) Y))
      = lsum (List.range 8) (fun g0 => lsum (List.range 8) (fun h => ((nth 0 ph g0 : Int) : K) * ((nth 0 ph h : Int) : K)
          * S.Yb sec (onS (act g0) (onS (act p) X)) (onS (act h) (onS (act q) Y)))) := by
  have e : ∀ k, ((psi ph p q k : Int) : K) * S.Yb sec X (onS (act k) Y)
      = lsum (List.range 8) (fun g0 => ((nth 0 ph g0 : Int) : K) * ((nth 0 ph (mulT (mulT (mulT g0 p) k) (invK q)) : Int) : K) * S.Yb sec X (onS (act k) Y)) := by
    intro k; rw [psi_eq, intCast_lsum, ← lsum_mul_right]; apply lsum_congr; intro g0 _; rw [im]
  simp only [e]
  rw [lsum_swap]
  apply lsum_congr; intro g0 hg0
  have hg0 := List.mem_range.mp hg0
  have hm : mulT g0 p < 8 := mulT_lt _ _
  refine Eq.trans ?_ (lsum_perm (r_perm _ hm q hq) _)
  rw [lsum_map]
  apply lsum_congr; intro k hk
  have hk := List.mem_range.mp hk
  congr 1
  rw [onS_mulT' hg0 hp, onS_mulT' (mulT_lt _ _) hq, inv_tab _ hm k hk q hq, ← onS_mulT' hm hk, S.Yb_act sec hm]
where onS_mulT' {g h : Nat} (hg : g < 8) (hh : h < 8) {x : Seed Site} : onS (act g) (onS (act h) x) = onS (act (mulT g h)) x := State.onS_mulT hg hh x

/-- the bilinear form of averaged moments -/
def B2 (sec : Bool) (U V : List (Int × Seed Site)) : K := lsum U (fun t => lsum V (fun t' => (t.1 : K) * (t'.1 : K) * S.Yb sec t.2 t'.2))

theorem B2_symm (sec : Bool) (U V : List (Int × Seed Site)) : B2 S sec U V = B2 S sec V U := by
  unfold B2
  rw [lsum_swap]
  apply lsum_congr; intro t _; apply lsum_congr; intro t' _
  rw [S.Yb_symm]; grind

theorem B2_flat {ι : Type} (sec : Bool) (l : List ι) (T : ι → List (Int × Seed Site)) :
    B2 S sec (l.flatMap T) (l.flatMap T) = lsum l (fun x => lsum l (fun y => B2 S sec (T x) (T y))) := by
  unfold B2
  rw [lsum_flatMap]
  apply lsum_congr; intro x _
  simp only [lsum_flatMap]
  rw [lsum_swap]

/-- the part of a factor column on one orbit, as a combination of seed operators -/
noncomputable def Tx (b : Blk × Nat) (C : Nat) (o : Orb) : List (Int × Seed Site) :=
  (nth [] o.rows b.2).flatMap (fun p => (List.range 8).map (fun g0 => (ent C p.1 * nth 0 b.1.ph g0, onS (act g0) (onS (act p.2) (Xo o)))))

/-- the double sum over the group for two rows -/
noncomputable def ZZ (sec : Bool) (ph : List Int) (X Y : Seed Site) (p q : Nat) : K :=
  lsum (List.range 8) (fun g0 => lsum (List.range 8) (fun h => ((nth 0 ph g0 : Int) : K) * ((nth 0 ph h : Int) : K)
          * S.Yb sec (onS (act g0) (onS (act p) X)) (onS (act h) (onS (act q) Y))))

theorem B2_Tx (sec : Bool) (b : Blk × Nat) (C : Nat) (x y : Orb) : B2 S sec (Tx b C x) (Tx b C y)
    = lsum (nth [] x.rows b.2) (fun p => lsum (nth [] y.rows b.2) (fun q => ((ent C p.1 * ent C q.1 : Int) : K) * ZZ S sec b.1.ph (Xo x) (Xo y) p.2 q.2)) := by
  unfold B2 Tx ZZ
  simp only [lsum_flatMap, lsum_map]
  apply lsum_congr; intro p _
  rw [lsum_swap]
  apply lsum_congr; intro q _
  rw [← lsum_mul_left]
  apply lsum_congr; intro g0 _
  rw [← lsum_mul_left]
  apply lsum_congr; intro h _
  simp only [im]; grind

/-- total weight of a pair of orbits in the sum of squares -/
noncomputable def AA (sec : Bool) (bs : List Blk) (x y : Orb) : K :=
  lsum (ib bs 0) (fun b => ((b.1.wt : Int) : K) * lsum b.1.cols (fun C => B2 S sec (Tx b C x) (Tx b C y)))

/-- total weight of a pair of orbits as computed -/
noncomputable def PV (sec : Bool) (bs : List Blk) (f : Int) (x y : Orb) : K :=
  ks 8 (fun k => ((wk f (rxOf x.rows bs 0) y.rows k : Int) : K) * S.Yb sec (Xo x) (onS (act k) (Xo y)))

def BsOk (bs : List Blk) : Prop := bs.length ≤ 8 ∧ ∀ b ∈ bs, blkOk b = true
def RowsOk (bs : List Blk) (o : Orb) : Prop := ∀ b ∈ ib bs 0, (nth [] o.rows b.2).length ≤ 2 ∧ ∀ p ∈ nth [] o.rows b.2, p.1 < b.1.n ∧ p.2 ≤ 1

theorem blkOk_sound {b : Blk} (h : blkOk b = true) : b.cols.length ≤ 512 ∧ b.wt ≤ 2 ∧ sgOk b = true ∧ ∀ C ∈ b.cols, digOk b.n C = true := by
  have h1 := bif_and h
  have h2 := bif_and h1.2
  have h3 := bif_and h2.2
  exact ⟨Nat.le_of_ble_eq_true h1.1, Nat.le_of_ble_eq_true h2.1, h3.1, all'_mem h3.2⟩

theorem rowOk_sound (o : Orb) (bs : List Blk) (h : rowOk bs o = true) : RowsOk bs o := by
  have key : ∀ (bs : List Blk) (i : Nat), lrec (fun _ => true) (fun b _ ih i => bif' (Nat.ble (nth [] o.rows i).length 2)
      (bif' (all' (nth [] o.rows i) (fun p => bif' (Nat.ble (Nat.succ p.1) b.n) (Nat.ble p.2 1) false)) (ih (Nat.succ i)) false) false) bs i = true →
      ∀ b ∈ ib bs i, (nth [] o.rows b.2).length ≤ 2 ∧ ∀ p ∈ nth [] o.rows b.2, p.1 < b.1.n ∧ p.2 ≤ 1 := by
    intro bs
    induction bs with
    | nil => intro i _ b hb; cases hb
    | cons a bs ih =>
      intro i h b hb
      have h1 := bif_and h
      have h2 := bif_and h1.2
      cases hb with
      | head =>
        refine ⟨Nat.le_of_ble_eq_true h1.1, fun p hp => ?_⟩
        have h3 := bif_and (all'_mem h2.1 p hp)
        exact ⟨Nat.le_of_ble_eq_true h3.1, Nat.le_of_ble_eq_true h3.2⟩
      | tail _ hb => exact ih _ h2.2 b hb
  exact key bs 0 h

theorem rxOk {bs : List Blk} (hb : BsOk bs) {x : Orb} (hx : RowsOk bs x) : RxOk (rxOf x.rows bs 0) := by
  unfold rxOf
  refine ⟨by rw [List.length_map, ib_length]; exact hb.1, fun b hb' => ?_⟩
  obtain ⟨b0, h0, rfl⟩ := List.mem_map.mp hb'
  have s := blkOk_sound (hb.2 _ (ib_mem _ _ _ h0))
  refine ⟨s.2.2.1, s.2.1, by simpa using (hx b0 h0).1, fun p hp => ?_⟩
  obtain ⟨p0, hp0, rfl⟩ := List.mem_map.mp hp
  exact ((hx b0 h0).2 p0 hp0).2

theorem ryOk {bs : List Blk} {x y : Orb} (hy : RowsOk bs y) : RyOk (rxOf x.rows bs 0) y.rows := by
  intro b hb'
  obtain ⟨b0, h0, rfl⟩ := List.mem_map.mp hb'
  exact ⟨(hy b0 h0).1, fun q hq => ((hy b0 h0).2 q hq).2⟩

theorem PV_eq (sec : Bool) {bs : List Blk} (hb : BsOk bs) (f : Int) {x y : Orb} (hx : RowsOk bs x) (hy : RowsOk bs y) :
    PV S sec bs f x y = (f : K) * AA S sec bs x y := by
  have e0 : PV S sec bs f x y = lsum (List.range 8) (fun k => ((wk f (rxOf x.rows bs 0) y.rows k : Int) : K) * S.Yb sec (Xo x) (onS (act k) (Xo y))) := rfl
  have e1 : ∀ k, ((wk f (rxOf x.rows bs 0) y.rows k : Int) : K) * S.Yb sec (Xo x) (onS (act k) (Xo y))
      = lsum (ib bs 0) (fun b => lsum (nth [] y.rows b.2) (fun q => lsum (nth [] x.rows b.2) (fun p =>
          ((f * (b.1.wt : Int) * gent (rowpack b.1 p.1) q.1 : Int) : K) * (((psi b.1.ph p.2 q.2 k : Int) : K) * S.Yb sec (Xo x) (onS (act k) (Xo y)))))) := by
    intro k
    unfold wk rxOf
    rw [lsum_map, intCast_lsum, ← lsum_mul_right]
    apply lsum_congr; intro b _
    rw [intCast_lsum, ← lsum_mul_right]
    apply lsum_congr; intro q _
    rw [lsum_map, intCast_lsum, ← lsum_mul_right]
    apply lsum_congr; intro p _
    rw [im _ (psi _ _ _ _)]; grind
  rw [e0]
  simp only [e1]
  rw [lsum_swap]
  unfold AA
  rw [← lsum_mul_left]
  apply lsum_congr; intro b hb'
  have s := blkOk_sound (hb.2 _ (ib_mem _ _ _ hb'))
  have e2 : lsum b.1.cols (fun C => B2 S sec (Tx b C x) (Tx b C y))
      = lsum (nth [] y.rows b.2) (fun q => lsum (nth [] x.rows b.2) (fun p => ((gram b.1 p.1 q.1 : Int) : K) * ZZ S sec b.1.ph (Xo x) (Xo y) p.2 q.2)) := by
    simp only [B2_Tx]
    rw [lsum_swap, lsum_swap (nth [] y.rows b.2)]
    apply lsum_congr; intro p _
    rw [lsum_swap]
    apply lsum_congr; intro q _
    unfold gram
    rw [intCast_lsum, ← lsum_mul_right]
  rw [e2, ← lsum_mul_left, ← lsum_mul_left, lsum_swap]
  apply lsum_congr; intro q hq
  rw [lsum_swap, ← lsum_mul_left, ← lsum_mul_left]
  apply lsum_congr; intro p hp
  have hp' := (hx b hb').2 p hp
  have hq' := (hy b hb').2 q hq
  rw [lsum_mul_left, grp S sec b.1.ph (Xo x) (Xo y) (by omega) (by omega), gent_rowpack b.1 s.1 s.2.2.2 hp'.1 hq'.1, im, im]
  show _ = _ * (_ * (_ * ZZ S sec b.1.ph (Xo x) (Xo y) p.2 q.2))
  unfold ZZ; grind

theorem AA_symm (sec : Bool) (bs : List Blk) (x y : Orb) : AA S sec bs x y = AA S sec bs y x := by
  unfold AA; apply lsum_congr; intro b _; congr 1; apply lsum_congr; intro C _; exact B2_symm S sec _ _

/-- **The whole pair sum is a sum of squares.** -/
theorem AA_nonneg (sec : Bool) (bs : List Blk) (orbs : List Orb) : 0 ≤ lsum orbs (fun x => lsum orbs (fun y => AA S sec bs x y)) := by
  have e : lsum orbs (fun x => lsum orbs (fun y => AA S sec bs x y))
      = lsum (ib bs 0) (fun b => ((b.1.wt : Int) : K) * lsum b.1.cols (fun C => B2 S sec (orbs.flatMap (Tx b C)) (orbs.flatMap (Tx b C)))) := by
    unfold AA
    have e1 : ∀ x, lsum orbs (fun y => lsum (ib bs 0) (fun b => ((b.1.wt : Int) : K) * lsum b.1.cols (fun C => B2 S sec (Tx b C x) (Tx b C y))))
        = lsum (ib bs 0) (fun b => ((b.1.wt : Int) : K) * lsum b.1.cols (fun C => lsum orbs (fun y => B2 S sec (Tx b C x) (Tx b C y)))) := by
      intro x; rw [lsum_swap]; apply lsum_congr; intro b _; rw [lsum_mul_left, lsum_swap]
    simp only [e1]
    rw [lsum_swap]; apply lsum_congr; intro b _; rw [lsum_mul_left, lsum_swap]
    congr 1; apply lsum_congr; intro C _; rw [B2_flat]
  rw [e]
  apply lsum_nonneg; intro b _
  apply OrderedRing.mul_nonneg
  · exact intCast_nonneg (Int.natCast_nonneg _)
  · apply lsum_nonneg; intro C _; exact S.psd sec _

/-- sum over the first `n` rows of unordered pairs -/
noncomputable def tri (sec : Bool) (bs : List Blk) : List Orb → Nat → K
  | _, 0 => 0
  | [], _ + 1 => 0
  | x :: t, n + 1 => PV S sec bs 1 x x + (lsum t (fun y => PV S sec bs 2 x y) + tri sec bs t n)

theorem tri_nil (sec : Bool) (bs : List Blk) (n : Nat) : tri S sec bs [] n = 0 := by cases n <;> rfl

theorem tri_add (sec : Bool) (bs : List Blk) (m n : Nat) : ∀ xs, tri S sec bs xs (m + n) = tri S sec bs xs m + tri S sec bs (xs.drop m) n := by
  induction m with
  | zero => intro xs; simp [tri]; grind
  | succ m ih =>
    intro xs
    cases xs with
    | nil => simp [tri_nil]; grind
    | cons x t => rw [show m + 1 + n = (m + n) + 1 by omega]; simp only [tri, List.drop_succ_cons]; rw [ih t]; grind

theorem tri_full (sec : Bool) {bs : List Blk} (hb : BsOk bs) (xs : List Orb) (h : ∀ x ∈ xs, RowsOk bs x) :
    tri S sec bs xs xs.length = lsum xs (fun x => lsum xs (fun y => AA S sec bs x y)) := by
  induction xs with
  | nil => rfl
  | cons x t ih =>
    have hx := h x List.mem_cons_self
    have ht := fun y hy => h y (List.mem_cons_of_mem x hy)
    have e1 : lsum t (fun y => PV S sec bs 2 x y) = lsum t (fun y => AA S sec bs x y) + lsum t (fun y => AA S sec bs y x) := by
      rw [← lsum_add]; apply lsum_congr; intro y hy
      rw [PV_eq S sec hb 2 hx (ht y hy), AA_symm S sec bs y x]
      have : ((2 : Int) : K) = 1 + 1 := by
        have := Ring.intCast_add (α := K) 1 1
        rw [Ring.intCast_one] at this; exact this
      rw [this]; grind
    simp only [tri, List.length_cons, lsum_cons]
    rw [ih ht, e1, PV_eq S sec hb 1 hx hx, Ring.intCast_one, lsum_add]; grind

end
end Hubbard
