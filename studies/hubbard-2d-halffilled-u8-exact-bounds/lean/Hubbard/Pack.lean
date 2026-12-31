import Hubbard.Walk

/-!
# Packed integer vectors

`pkI B n f = ∑_{i<n} B^i f i`.  The rows of the Gram matrix and the weights of a pair of orbits are computed in this form;
the bounds that make the digits recoverable are proved here from the static checks.
-/

namespace Hubbard
open Lean.Grind

def pkI (B : Int) : Nat → (Nat → Int) → Int
  | 0, _ => 0
  | n + 1, f => f 0 + B * pkI B n (fun i => f (i + 1))

theorem pkI_congr {B : Int} (n : Nat) : ∀ {f g : Nat → Int}, (∀ i < n, f i = g i) → pkI B n f = pkI B n g := by
  induction n with
  | zero => intro f g _; rfl
  | succ n ih => intro f g h; simp only [pkI]; rw [h 0 (by omega), ih (fun i hi => h (i + 1) (by omega))]

theorem pkI_add {B : Int} (n : Nat) : ∀ f g : Nat → Int, pkI B n (fun i => f i + g i) = pkI B n f + pkI B n g := by
  induction n with
  | zero => intro f g; rfl
  | succ n ih => intro f g; simp only [pkI]; rw [ih, Int.mul_add]; omega

theorem pkI_mul {B : Int} (n : Nat) (a : Int) : ∀ f : Nat → Int, pkI B n (fun i => a * f i) = a * pkI B n f := by
  induction n with
  | zero => intro f; simp [pkI]
  | succ n ih => intro f; simp only [pkI]; rw [ih, Int.mul_add, Int.mul_left_comm]

theorem pkI_lsum {B : Int} {ι : Type} (n : Nat) (l : List ι) (f : ι → Nat → Int) : pkI B n (fun i => lsum l (fun x => f x i)) = lsum l (fun x => pkI B n (f x)) := by
  induction l with
  | nil =>
    simp only [lsum_nil]
    have := pkI_mul (B := B) n 0 (fun _ => 0)
    simpa using this
  | cons x l ih => simp only [lsum_cons]; rw [← ih]; exact pkI_add n _ _

theorem pkI_nonneg {B : Nat} (n : Nat) : ∀ f : Nat → Int, (∀ i < n, 0 ≤ f i) → 0 ≤ pkI B n f := by
  induction n with
  | zero => intro f _; exact Int.le_refl _
  | succ n ih =>
    intro f h
    have h0 := h 0 (by omega)
    have h1 := Int.mul_nonneg (Int.natCast_nonneg B) (ih (fun i => f (i + 1)) (fun i hi => h (i + 1) (by omega)))
    simp only [pkI]; omega

/-- the lowest digit and the rest -/
theorem pkI_split {B : Nat} (n : Nat) (f : Nat → Int) (h : ∀ i < n + 1, 0 ≤ f i ∧ f i < B) :
    (((pkI B (n + 1) f).toNat % B : Nat) : Int) = f 0 ∧ (pkI B (n + 1) f).toNat / B = (pkI B n (fun i => f (i + 1))).toNat := by
  have h0 := h 0 (by omega)
  have h1 := pkI_nonneg (B := B) n (fun i => f (i + 1)) (fun i hi => (h (i + 1) (by omega)).1)
  simp only [pkI]
  generalize pkI B n (fun i => f (i + 1)) = Z at *
  obtain ⟨z, rfl⟩ := Int.eq_ofNat_of_zero_le h1
  obtain ⟨a, ha⟩ := Int.eq_ofNat_of_zero_le h0.1
  rw [ha] at h0 ⊢
  have hB : a < B := by omega
  have e : ((a : Int) + (B : Int) * (z : Int)).toNat = a + B * z := by
    rw [← Int.natCast_mul, ← Int.natCast_add]; exact Int.toNat_natCast _
  rw [e, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt hB, Nat.add_mul_div_left _ _ (by omega), Nat.div_eq_of_lt hB]
  simp

theorem pkI_digit {B : Nat} (n : Nat) : ∀ f : Nat → Int, (∀ i < n, 0 ≤ f i ∧ f i < B) → ∀ i < n, (((pkI B n f).toNat / B ^ i % B : Nat) : Int) = f i := by
  induction n with
  | zero => intro f _ i hi; omega
  | succ n ih =>
    intro f h i hi
    have s := pkI_split n f h
    cases i with
    | zero => simpa using s.1
    | succ i =>
      have := ih (fun i => f (i + 1)) (fun i hi => h (i + 1) (by omega)) i (by omega)
      rw [Nat.pow_succ, Nat.mul_comm, ← Nat.div_div_eq_div_mul, s.2]; exact this

theorem lrec_lsum {α : Type} (l : List α) (f : α → Int) (z : Int) : lrec z (fun a _ ih => Int.add (f a) ih) l = lsum l f + z := by
  induction l with
  | nil => show z = 0 + z; omega
  | cons a l ih =>
    show f a + lrec z (fun a _ ih => Int.add (f a) ih) l = _
    rw [ih, lsum_cons]
    show f a + (lsum l f + z) = f a + lsum l f + z
    omega

/-! ### Bounds -/

theorem lsum_bound {α : Type} (l : List α) (f : α → Int) (c : Nat) (h : ∀ x ∈ l, (f x).natAbs ≤ c) : (lsum l f).natAbs ≤ l.length * c := by
  induction l with
  | nil => simp
  | cons x l ih =>
    have h1 := h x List.mem_cons_self
    have h2 := ih (fun y hy => h y (List.mem_cons_of_mem _ hy))
    have h3 := Int.natAbs_add_le (f x) (lsum l f)
    rw [lsum_cons, List.length_cons, Nat.succ_mul]
    exact Nat.le_trans h3 (by omega)

theorem natAbs_mul_le {a b : Int} {m n : Nat} (h : a.natAbs ≤ m) (h' : b.natAbs ≤ n) : (a * b).natAbs ≤ m * n := by
  rw [Int.natAbs_mul]; exact Nat.mul_le_mul h h'

theorem nth_mem {α : Type} (d : α) (l : List α) : ∀ i < l.length, nth d l i ∈ l := by
  induction l with
  | nil => intro i hi; simp at hi
  | cons a l ih =>
    intro i hi
    cases i with
    | zero => exact List.mem_cons_self
    | succ i => exact List.mem_cons_of_mem _ (ih i (by simpa using hi))

/-! ### The Gram matrix -/

abbrev B112 : Nat := 0x10000000000000000000000000000

theorem digOk_sound (n : Nat) : ∀ C, digOk n C = true → (C : Int) = pkI B112 n (fun i => ((C / B112 ^ i % B112 : Nat) : Int)) ∧ ∀ i < n, C / B112 ^ i % B112 ≤ 0x800000000000 := by
  induction n with
  | zero => intro C h; exact ⟨by rw [Nat.eq_of_beq_eq_true h]; rfl, fun i hi => by omega⟩
  | succ n ih =>
    intro C h
    have h' := bif_and (show bif' (Nat.ble (Nat.mod C B112) 0x800000000000) (force (Nat.shiftRight C 112) (digOk n)) false = true from h)
    have h2 := h'.2
    rw [force_eq] at h2
    have e : Nat.shiftRight C 112 = C / B112 := by show C >>> 112 = _; rw [Nat.shiftRight_eq_div_pow]
    rw [e] at h2
    obtain ⟨i1, i2⟩ := ih _ h2
    have sh : ∀ i, C / B112 / B112 ^ i = C / B112 ^ (i + 1) := by intro i; rw [Nat.div_div_eq_div_mul, Nat.pow_succ, Nat.mul_comm]
    simp only [sh] at i1 i2
    constructor
    · simp only [pkI]; rw [← i1]; simp; omega
    · intro i hi
      cases i with
      | zero =>
        have := Nat.le_of_ble_eq_true h'.1
        rw [Nat.pow_zero, Nat.div_one]; exact this
      | succ i => exact i2 i (by omega)

theorem ones_pk (n : Nat) : ((ones n : Nat) : Int) = pkI B112 n (fun _ => 1) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    have e : ones (n + 1) = 1 + ones n * B112 := by show 1 + (ones n) <<< 112 = _; rw [Nat.shiftLeft_eq]
    simp only [pkI]; rw [← ih, e, Nat.mul_comm, Int.natCast_add, Int.natCast_mul]; rfl

theorem ent_eq (C i : Nat) : ent C i = ((C / B112 ^ i % B112 : Nat) : Int) - offL := by
  unfold ent
  show ((((C >>> (112 * i)) % B112 : Nat) : Int)) - _ = _
  rw [Nat.shiftRight_eq_div_pow, Nat.pow_mul]; rfl

theorem gent_eq (R j : Nat) : gent R j = ((R / B112 ^ j % B112 : Nat) : Int) - offG := by
  unfold gent
  show ((((R >>> (112 * j)) % B112 : Nat) : Int)) - _ = _
  rw [Nat.shiftRight_eq_div_pow, Nat.pow_mul]; rfl

theorem ent_bound {n C i : Nat} (h : digOk n C = true) (hi : i < n) : (ent C i).natAbs ≤ 0x400000000000 := by
  have := (digOk_sound n C h).2 i hi
  rw [ent_eq]; unfold offL; omega

/-- entry of the Gram matrix `L Lᵀ` -/
noncomputable def gram (b : Blk) (i j : Nat) : Int := lsum b.cols (fun C => ent C i * ent C j)

theorem gent_bound (R j : Nat) : (gent R j).natAbs ≤ 0x8000000000000000000000000000 := by
  have : R / B112 ^ j % B112 < B112 := Nat.mod_lt _ (by decide)
  rw [gent_eq]; unfold offG; unfold B112 at *; omega

theorem gent_rowpack (b : Blk) (hl : b.cols.length ≤ 512) (hd : ∀ C ∈ b.cols, digOk b.n C = true) {i j : Nat} (hi : i < b.n) (hj : j < b.n) :
    gent (rowpack b i) j = gram b i j := by
  have hc : ∀ C ∈ b.cols, Int.sub (Int.ofNat C) (Int.ofNat (Nat.mul offL (ones b.n))) = pkI B112 b.n (fun j => ent C j) := by
    intro C hC
    have h1 := (digOk_sound b.n C (hd C hC)).1
    have h2 : pkI B112 b.n (fun j => ent C j) + offL * pkI B112 b.n (fun _ => 1) = pkI B112 b.n (fun i => ((C / B112 ^ i % B112 : Nat) : Int)) := by
      rw [← pkI_mul, ← pkI_add]; apply pkI_congr; intro i _; rw [ent_eq]; omega
    rw [← ones_pk, ← h1] at h2
    show (C : Int) - ((offL * ones b.n : Nat) : Int) = _
    rw [Int.natCast_mul]; omega
  have hr : rowpack b i = (pkI B112 b.n (fun j => gram b i j + offG)).toNat := by
    unfold rowpack
    rw [force_eq, force_eq, lrec_lsum]
    congr 1
    rw [pkI_add]
    have e1 : lsum b.cols (fun C => Int.mul (ent C i) (Int.sub (Int.ofNat C) (Int.ofNat (Nat.mul offL (ones b.n))))) = pkI B112 b.n (fun j => gram b i j) := by
      unfold gram
      rw [pkI_lsum]; apply lsum_congr; intro C hC; rw [hc C hC, pkI_mul]; rfl
    rw [e1]
    have e2 : pkI B112 b.n (fun _ => (offG : Int)) = ((Nat.mul offG (ones b.n) : Nat) : Int) := by
      have := pkI_mul (B := B112) b.n (offG : Int) (fun _ => 1)
      rw [← ones_pk] at this
      show _ = ((offG * ones b.n : Nat) : Int)
      rw [Int.natCast_mul, ← this]; apply pkI_congr; intro i _; omega
    rw [e2]
    show pkI B112 b.n (fun j => gram b i j) + 0 + _ = _
    rw [Int.add_zero]; rfl
  have bd : ∀ j < b.n, (gram b i j).natAbs ≤ 0x40000000000000000000000000 := by
    intro j hj
    have := lsum_bound b.cols (fun C => ent C i * ent C j) (0x400000000000 * 0x400000000000) (fun C hC => natAbs_mul_le (ent_bound (hd C hC) hi) (ent_bound (hd C hC) hj))
    have h2 := Nat.mul_le_mul_right (0x400000000000 * 0x400000000000) hl
    exact Nat.le_trans this (Nat.le_trans h2 (by decide))
  have dg := pkI_digit (B := B112) b.n (fun j => gram b i j + offG) (fun j hj => by have := bd j hj; unfold offG B112; omega) j hj
  rw [gent_eq, hr, dg]; omega

/-! ### The packed weights -/

/-- the numbered blocks -/
def ib : List Blk → Nat → List (Blk × Nat)
  | [], _ => []
  | b :: bs, i => (b, i) :: ib bs (i + 1)

theorem ib_length (bs : List Blk) (i : Nat) : (ib bs i).length = bs.length := by
  induction bs generalizing i with
  | nil => rfl
  | cons b bs ih => simp [ib, ih]

theorem ib_mem (bs : List Blk) : ∀ i, ∀ b ∈ ib bs i, b.1 ∈ bs := by
  induction bs with
  | nil => intro i b hb; cases hb
  | cons a bs ih =>
    intro i b hb
    cases hb with
    | head => exact List.mem_cons_self
    | tail _ hb => exact List.mem_cons_of_mem _ (ih _ b hb)

noncomputable def rxOf (rows : List (List (Nat × Nat))) (bs : List Blk) (i : Nat) : RowsX :=
  (ib bs i).map (fun b => (b.1, b.2, (nth [] rows b.2).map (fun p => (p.2, rowpack b.1 p.1))))

theorem rowsB_eq {β : Type} (b : Blk) (l : List (Nat × Nat)) : ∀ c : List (Nat × Nat) → β, rowsB b l c = c (l.map (fun p => (p.2, rowpack b p.1))) := by
  induction l with
  | nil => intro c; rfl
  | cons p l ih =>
    intro c
    show force (rowpack b p.1) (fun R => rowsB b l (fun r => c ((p.2, R) :: r))) = _
    rw [force_eq, ih]; rfl

theorem rowsX_eq {β : Type} (rows : List (List (Nat × Nat))) (bs : List Blk) : ∀ i (c : RowsX → β), rowsX rows bs i c = c (rxOf rows bs i) := by
  induction bs with
  | nil => intro i c; rfl
  | cons b bs ih =>
    intro i c
    show rowsB b (nth [] rows i) (fun r => rowsX rows bs (i + 1) (fun rs => c ((b, i, r) :: rs))) = _
    rw [rowsB_eq, ih]; rfl

/-- the weight for the relative orientation `k` -/
noncomputable def wk (f : Int) (rx : RowsX) (ry : List (List (Nat × Nat))) (k : Nat) : Int :=
  lsum rx (fun b => lsum (nth [] ry b.2.1) (fun q => lsum b.2.2 (fun p => f * (b.1.wt : Int) * gent p.2 q.1 * psi b.1.ph p.1 q.2 k)))

theorem range8 : List.range 8 = [0, 1, 2, 3, 4, 5, 6, 7] := rfl

theorem psiP_pk (ph : List Int) (g g' : Nat) : psiP ph g g' = pkI B128 8 (psi ph g g') := by
  simp only [pkI]; rfl

theorem sgOk_sound {b : Blk} (h : sgOk b = true) {g g' : Nat} (hg : g ≤ 1) (hg' : g' ≤ 1) :
    nth 0 (nth [] b.sg g) g' = pkI B128 8 (psi b.ph g g') ∧ ∀ k < 8, (psi b.ph g g' k).natAbs ≤ 8 := by
  have m : ∀ g ≤ 1, g ∈ [0, 1] := by intro g hg; simp; omega
  have h1 := bif_and (all'_mem (all'_mem h g (m g hg)) g' (m g' hg'))
  refine ⟨by rw [← psiP_pk]; exact of_decide_eq_true h1.1, fun k hk => ?_⟩
  exact Nat.le_of_ble_eq_true (all'_mem h1.2 k (by rw [← range8]; exact List.mem_range.mpr hk))

theorem lrec_lsum' {α : Type} (l : List α) (F : α → Int → Int) (f : α → Int) (z : Int) (h : ∀ a ∈ l, ∀ i, F a i = f a + i) : lrec z (fun a _ ih => F a ih) l = lsum l f + z := by
  induction l with
  | nil => show z = 0 + z; omega
  | cons a l ih =>
    show F a (lrec z (fun a _ ih => F a ih) l) = _
    rw [h a List.mem_cons_self, ih (fun b hb => h b (List.mem_cons_of_mem _ hb)), lsum_cons]
    show f a + (lsum l f + z) = f a + lsum l f + z
    omega

/-- the hypotheses on a list of numbered packed rows -/
def RxOk (rx : RowsX) : Prop := rx.length ≤ 8 ∧ ∀ b ∈ rx, sgOk b.1 = true ∧ b.1.wt ≤ 2 ∧ b.2.2.length ≤ 2 ∧ ∀ p ∈ b.2.2, p.1 ≤ 1
def RyOk (rx : RowsX) (ry : List (List (Nat × Nat))) : Prop := ∀ b ∈ rx, (nth [] ry b.2.1).length ≤ 2 ∧ ∀ q ∈ nth [] ry b.2.1, q.2 ≤ 1

theorem wts_pk {f : Int} {rx : RowsX} {ry : List (List (Nat × Nat))} (hx : RxOk rx) (hy : RyOk rx ry) : wts f rx ry = pkI B128 8 (wk f rx ry) := by
  unfold wts wk
  rw [pkI_lsum]
  refine (lrec_lsum' rx _ (fun b => lsum (nth [] ry b.2.1) (fun q => lsum b.2.2 (fun p => pkI B128 8 (fun k => f * (b.1.wt : Int) * gent p.2 q.1 * psi b.1.ph p.1 q.2 k)))) 0 ?_).trans ?_
  · intro b hb i
    refine lrec_lsum' _ _ _ i (fun q hq i => ?_)
    refine lrec_lsum' _ _ _ i (fun p hp i => ?_)
    show f * (b.1.wt : Int) * gent p.2 q.1 * nth 0 (nth [] b.1.sg p.1) q.2 + i = _
    rw [(sgOk_sound (hx.2 b hb).1 ((hx.2 b hb).2.2.2 p hp) ((hy b hb).2 q hq)).1, pkI_mul]
  · rw [show ∀ z : Int, z + 0 = z from Int.add_zero]
    apply lsum_congr; intro b _
    rw [pkI_lsum]; apply lsum_congr; intro q _
    rw [pkI_lsum]

theorem wk_bound {f : Int} (hf : f.natAbs ≤ 2) {rx : RowsX} {ry : List (List (Nat × Nat))} (hx : RxOk rx) (hy : RyOk rx ry) {k : Nat} (hk : k < 8) :
    (wk f rx ry k).natAbs ≤ 0x2000000000000000000000000000000 := by
  have h := lsum_bound rx (fun b => lsum (nth [] ry b.2.1) (fun q => lsum b.2.2 (fun p => f * (b.1.wt : Int) * gent p.2 q.1 * psi b.1.ph p.1 q.2 k)))
    (2 * (2 * (2 * 2 * 0x8000000000000000000000000000 * 8))) (fun b hb => by
      refine Nat.le_trans (lsum_bound _ _ (2 * (2 * 2 * 0x8000000000000000000000000000 * 8)) (fun q hq => ?_)) (Nat.mul_le_mul_right _ (hy b hb).1)
      refine Nat.le_trans (lsum_bound _ _ (2 * 2 * 0x8000000000000000000000000000 * 8) (fun p hp => ?_)) (Nat.mul_le_mul_right _ (hx.2 b hb).2.2.1)
      exact natAbs_mul_le (natAbs_mul_le (natAbs_mul_le hf (by simpa using (hx.2 b hb).2.1)) (gent_bound _ _))
        ((sgOk_sound (hx.2 b hb).1 ((hx.2 b hb).2.2.2 p hp) ((hy b hb).2 q hq)).2 k hk))
  exact Nat.le_trans h (Nat.le_trans (Nat.mul_le_mul_right _ hx.1) (by decide))

theorem offW8_pk : ((offW8 : Nat) : Int) = pkI B128 8 (fun _ => (offW : Int)) := by decide

theorem wts_add {f : Int} {rx : RowsX} {ry : List (List (Nat × Nat))} (hx : RxOk rx) (hy : RyOk rx ry) :
    Int.toNat (Int.add (wts f rx ry) (Int.ofNat offW8)) = (pkI B128 8 (fun k => wk f rx ry k + offW)).toNat := by
  rw [pkI_add, ← offW8_pk, wts_pk hx hy]; rfl

end Hubbard
