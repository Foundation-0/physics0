import Hubbard.Check

/-!
# Soundness of the elementary checker steps

`Good c X` says: if the continuation `c` accepts an accumulator that represents the number `A`, then `Q (A + X)` holds.
Every program that accounts for a further contribution `V` turns `Good c X` into `Good _ (V + X)`.
-/

namespace Hubbard
open Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast
set_option linter.unusedSectionVars false

theorem force_eq {β : Type} (x : Nat) (f : Nat → β) : force x f = f x := by cases x <;> rfl
theorem seqN_eq (x : Nat) (f : Nat → Bool) : seqN x f = f x := by
  have h : Nat.ble 0 x = true := Nat.ble_eq_true_of_le (Nat.zero_le x)
  unfold seqN; rw [h]
theorem forceInt_eq {β : Type} (x : Int) (f : Int → β) : forceInt x f = f x := by
  cases x with
  | ofNat m => exact force_eq m fun m => f (Int.ofNat m)
  | negSucc m => exact force_eq m fun m => f (Int.negSucc m)
theorem bif_eq {β : Type} (b : Bool) (x y : β) : bif' b x y = if b = true then x else y := by cases b <;> rfl
theorem bif_and {b x : Bool} (h : bif' b x false = true) : b = true ∧ x = true := by cases b with | false => cases h | true => exact ⟨rfl, h⟩

theorem all'_mem {α : Type} {l : List α} {f : α → Bool} (h : all' l f = true) : ∀ x ∈ l, f x = true := by
  induction l with
  | nil => intro x hx; cases hx
  | cons a l ih =>
    have h' := bif_and (show bif' (f a) (all' l f) false = true from h)
    intro x hx
    cases hx with
    | head => exact h'.1
    | tail _ hx => exact ih h'.2 x hx

theorem ins_perm (p : Nat) (l : PL) : (ins p l).Perm (p :: l) := by
  induction l with
  | nil => exact List.Perm.refl _
  | cons q t ih =>
    show (bif' (Nat.ble p q) (p :: q :: t) (q :: ins p t)).Perm _
    rw [bif_eq]; split
    · exact List.Perm.refl _
    · exact (List.Perm.cons q ih).trans (List.Perm.swap p q t)

theorem mrg_perm (acc D : PL) : (mrg acc D).Perm (acc ++ D) := by
  induction acc with
  | nil => exact List.Perm.refl _
  | cons p acc ih => exact (ins_perm p (mrg acc D)).trans (List.Perm.cons p ih)

theorem rapp_eq (pre t : PL) : rapp pre t = pre.reverse ++ t := by
  induction pre generalizing t with
  | nil => rfl
  | cons a pre ih => show rapp pre (a :: t) = _; rw [ih]; simp

/-! ### Site and pair codes -/

/-- the pair of a code -/
def dc (q : Nat) : Nat × Nat := (fs q, sn q)
theorem fs_eq (q : Nat) : fs q = q % 4096 := rfl
theorem sn_eq (q : Nat) : sn q = q / 4096 % 4096 := rfl
theorem mkp_eq (a b : Nat) : mkp a b = a + 4096 * b := rfl
theorem dc_mkp {a b : Nat} (ha : a < 4096) (hb : b < 4096) : dc (mkp a b) = (a, b) := by
  unfold dc; rw [fs_eq, sn_eq, mkp_eq]; congr 1 <;> omega
theorem fs_lt (q : Nat) : fs q < 4096 := Nat.mod_lt _ (by omega)
theorem sn_lt (q : Nat) : sn q < 4096 := Nat.mod_lt _ (by omega)

theorem revK_perm (l : PL) : ((revK l).map dc).Perm (rev (l.map dc)) := by
  induction l with
  | nil => exact List.Perm.refl _
  | cons p l ih =>
    have e : revK (p :: l) = ins (mkp (sn p) (fs p)) (revK l) := by
      show force (mkp (sn p) (fs p)) (fun q => ins q (revK l)) = _
      exact force_eq _ _
    rw [e]
    refine ((ins_perm _ _).map dc).trans ?_
    rw [List.map_cons, dc_mkp (sn_lt p) (fs_lt p)]
    exact List.Perm.cons _ ih

theorem st_beq (a b : Nat) : seq (st a) (st b) = Nat.beq a b := by
  rw [Bool.eq_iff_iff, Nat.beq_eq]
  unfold seq st
  simp only [decide_eq_true_eq, Prod.mk.injEq]
  omega

theorem st_add {a t : Nat} (h : a % 64 + t % 64 < 64) : st (a + t) = shift (((t % 64 : Nat) : Int), ((t / 64 : Nat) : Int)) (st a) := by
  unfold st shift
  simp only [Prod.mk.injEq]
  omega

theorem enc_cons (q : Nat) (d : PL) : enc (q :: d) = q % 16777216 + 16777216 * enc d := rfl
theorem enc_nil : enc [] = 1 := rfl
theorem enc_pos (d : PL) : 1 ≤ enc d := by
  induction d with
  | nil => rw [enc_nil]; omega
  | cons q d ih => rw [enc_cons]; omega

theorem enc_inj (d : PL) : ∀ d' : PL, enc d = enc d' → d.map dc = d'.map dc := by
  induction d with
  | nil =>
    intro d' h
    cases d' with
    | nil => rfl
    | cons q d' => have := enc_pos d'; rw [enc_nil, enc_cons] at h; omega
  | cons q d ih =>
    intro d' h
    cases d' with
    | nil => have := enc_pos d; rw [enc_nil, enc_cons] at h; omega
    | cons q' d' =>
      rw [enc_cons, enc_cons] at h
      have h1 : q % 16777216 = q' % 16777216 := by omega
      have h2 := ih d' (by omega)
      rw [List.map_cons, List.map_cons, h2]
      congr 1
      unfold dc; rw [fs_eq, fs_eq, sn_eq, sn_eq]; congr 1 <;> omega

/-- the `L` pair codes stored in `E` -/
def dpl : Nat → Nat → PL
  | 0, _ => []
  | L + 1, E => E % 16777216 :: dpl L (E / 16777216)
theorem dpl_length (L E : Nat) : (dpl L E).length = L := by
  induction L generalizing E with
  | zero => rfl
  | succ L ih => simp [dpl, ih]

def onesR : Nat → Nat
  | 0 => 0
  | L + 1 => 1 + 16777216 * onesR L
theorem onesR_eq {L : Nat} (h : L < 8) : Nat.mod 0x1000001000001000001000001000001000001 (Nat.pow 2 (Nat.mul 24 L)) = onesR L := by
  have : L = 0 ∨ L = 1 ∨ L = 2 ∨ L = 3 ∨ L = 4 ∨ L = 5 ∨ L = 6 ∨ L = 7 := by omega
  rcases this with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl <;> decide

/-- the four coordinates of a pair code are below 32 -/
def small (q : Nat) : Prop := q < 16777216 ∧ q % 64 < 32 ∧ q / 64 % 64 < 32 ∧ q / 4096 % 64 < 32 ∧ q / 262144 % 64 < 32

theorem small_add {q t : Nat} (h : small q) (h1 : t % 64 ≤ 15) (h2 : t / 64 ≤ 15) :
    q + 4097 * t < 16777216 ∧ q % 4096 % 64 + t % 64 < 64 ∧ q / 4096 % 4096 % 64 + t % 64 < 64
      ∧ (q + 4097 * t) % 4096 = q % 4096 + t ∧ (q + 4097 * t) / 4096 % 4096 = q / 4096 % 4096 + t := by
  obtain ⟨h0, a, b, c, d⟩ := h
  have e1 : q / 64 / 64 = q / 4096 := Nat.div_div_eq_div_mul q 64 64
  have e2 : q / 4096 / 64 = q / 262144 := Nat.div_div_eq_div_mul q 4096 64
  have lo : q % 4096 ≤ 2015 := by omega
  have hi : q / 4096 ≤ 2015 := by omega
  have ht : t ≤ 975 := by omega
  have m1 : q % 4096 % 64 = q % 64 := Nat.mod_mod_of_dvd q (by decide)
  have m2 : q / 4096 % 4096 = q / 4096 := Nat.mod_eq_of_lt (by omega)
  rw [m1, m2]
  clear e1 e2 b d m1 m2
  refine ⟨by omega, by omega, by omega, by omega, ?_⟩
  have k : (q + 4097 * t) / 4096 = q / 4096 + t := by omega
  rw [k]; omega

theorem enc_shift (t0 : Nat) (h1 : t0 % 64 ≤ 15) (h2 : t0 / 64 ≤ 15) (L : Nat) : ∀ E, E >>> (24 * L) = 1 → (∀ q ∈ dpl L E, small q) →
    E + 4097 * t0 * onesR L = enc ((dpl L E).map (fun q => q + 4097 * t0)) := by
  induction L with
  | zero => intro E h _; simp at h; subst h; rfl
  | succ L ih =>
    intro E h hs
    have e : E / 16777216 = E >>> 24 := by rw [Nat.shiftRight_eq_div_pow]
    have h' : (E / 16777216) >>> (24 * L) = 1 := by
      rw [e, ← Nat.shiftRight_add]; rwa [show 24 + 24 * L = 24 * (L + 1) by omega]
    have h3 := ih _ h' (fun q hq => hs q (List.mem_cons_of_mem _ hq))
    have h4 := hs (E % 16777216) List.mem_cons_self
    have h5 := (small_add h4 h1 h2).1
    simp only [dpl, List.map_cons, enc_cons, onesR]
    rw [← h3, Nat.mul_add, Nat.mul_left_comm (4097 * t0) 16777216, Nat.mod_eq_of_lt h5]
    clear h3 h4 h5 ih hs h h'
    generalize 4097 * t0 * onesR L = Z
    omega

theorem fld_eq (tab i : Nat) : fld tab i = (tab >>> (128 * i)) % 2 ^ 128 := rfl

/-- pairs of a stored class code -/
def dcl (F : Nat) : PL := dpl (F % 8) (F / 8)

theorem small_of (L : Nat) : ∀ E, (∀ j < 4 * L, (E >>> (6 * j)) % 64 < 32) → ∀ q ∈ dpl L E, small q := by
  induction L with
  | zero => intro E _ q hq; cases hq
  | succ L ih =>
    intro E h q hq
    cases hq with
    | head =>
      have h0 := h 0 (by omega); have h1 := h 1 (by omega); have h2 := h 2 (by omega); have h3 := h 3 (by omega)
      simp only [Nat.shiftRight_eq_div_pow] at h0 h1 h2 h3
      simp at h0 h1 h2 h3
      unfold small
      have hl : E % 16777216 < 16777216 := Nat.mod_lt _ (by omega)
      refine ⟨hl, ?_, ?_, ?_, ?_⟩ <;> omega
    | tail _ hq =>
      refine ih _ (fun j hj => ?_) q hq
      have := h (j + 4) (by omega)
      rw [show E / 16777216 = E >>> 24 by rw [Nat.shiftRight_eq_div_pow], ← Nat.shiftRight_add]
      rwa [show 24 + 6 * j = 6 * (j + 4) by omega]

theorem mask_ok {E : Nat} (h : E &&& 0x820820820820820820820820820820820820820820 = 0) : ∀ j < 28, (E >>> (6 * j)) % 64 < 32 := by
  intro j hj
  have hm : ∀ j < 28, Nat.testBit 0x820820820820820820820820820820820820820820 (6 * j + 5) = true := by decide
  have h1 : Nat.testBit (E &&& 0x820820820820820820820820820820820820820820) (6 * j + 5) = false := by rw [h]; exact Nat.zero_testBit _
  rw [Nat.testBit_and, hm j hj, Bool.and_true] at h1
  have h2 : (E >>> (6 * j + 5)) % 2 = 0 := by
    have := h1
    rw [Nat.testBit_eq_decide_div_mod_eq] at this
    rw [Nat.shiftRight_eq_div_pow]
    simp at this; omega
  rw [Nat.shiftRight_add, Nat.shiftRight_eq_div_pow _ 5] at h2
  omega

def clsOk (F : Nat) : Prop := (F / 8) >>> (24 * (F % 8)) = 1 ∧ ∀ q ∈ dcl F, small q

theorem tabOk_sound (n : Nat) : ∀ T, tabOk n T = true → ∀ i < n, clsOk (fld T i) := by
  induction n with
  | zero => intro T _ i hi; omega
  | succ n ih =>
    intro T h i hi
    have h' : force (Nat.mod T B128) (fun F => bif' (Nat.beq (Nat.shiftRight (Nat.div F 8) (Nat.mul 24 (Nat.mod F 8))) 1)
      (bif' (Nat.beq (Nat.land (Nat.div F 8) 0x820820820820820820820820820820820820820820) 0) (seqN (Nat.shiftRight T 128) (tabOk n)) false) false) = true := h
    rw [force_eq, seqN_eq] at h'
    have h1 := bif_and h'
    have h2 := bif_and h1.2
    cases i with
    | zero =>
      have e : fld T 0 = T % 2 ^ 128 := by rw [fld_eq]; simp
      rw [e]
      have m := mask_ok (Nat.eq_of_beq_eq_true h2.1)
      exact ⟨Nat.eq_of_beq_eq_true h1.1, small_of _ _ (fun j hj => m j (by omega))⟩
    | succ i =>
      have := ih _ h2.2 i (by omega)
      have e : fld T (i + 1) = fld (T >>> 128) i := by
        rw [fld_eq, fld_eq, ← Nat.shiftRight_add, show 128 + 128 * i = 128 * (i + 1) by omega]
      rw [e]; exact this

/-! ### Packed accumulators -/

/-- `∑_{i<n} 2^(128 i) p i` -/
def pk : Nat → (Nat → Nat) → Nat
  | 0, _ => 0
  | n + 1, p => p 0 + 2 ^ 128 * pk n (fun i => p (i + 1))
def sm : Nat → (Nat → Nat) → Nat
  | 0, _ => 0
  | n + 1, p => p 0 + sm n (fun i => p (i + 1))
/-- add `m` to entry `i` -/
def upd (p : Nat → Nat) (i m : Nat) : Nat → Nat := fun j => if j = i then p j + m else p j

theorem upd_zero_succ (p : Nat → Nat) (m : Nat) : (fun i => upd p 0 m (i + 1)) = fun i => p (i + 1) := by funext i; simp [upd]
theorem upd_succ_succ (p : Nat → Nat) (k m : Nat) : (fun i => upd p (k + 1) m (i + 1)) = upd (fun i => p (i + 1)) k m := by funext i; simp [upd]

theorem pk_upd (n : Nat) : ∀ (p : Nat → Nat) (i m : Nat), i < n → pk n (upd p i m) = pk n p + m <<< (128 * i) := by
  induction n with
  | zero => intro p i m h; omega
  | succ n ih =>
    intro p i m h
    cases i with
    | zero => simp only [pk, upd_zero_succ]; simp [upd]; omega
    | succ i =>
      simp only [pk, upd_succ_succ]
      rw [ih _ i m (by omega), show upd p (i + 1) m 0 = p 0 by simp [upd]]
      rw [Nat.shiftLeft_eq, Nat.shiftLeft_eq, show 128 * (i + 1) = 128 + 128 * i by omega, Nat.pow_add, Nat.mul_add]
      rw [Nat.mul_left_comm m]; omega

theorem sm_upd (n : Nat) : ∀ (p : Nat → Nat) (i m : Nat), i < n → sm n (upd p i m) = sm n p + m := by
  induction n with
  | zero => intro p i m h; omega
  | succ n ih =>
    intro p i m h
    cases i with
    | zero => simp only [sm, upd_zero_succ]; simp [upd]; omega
    | succ i =>
      simp only [sm, upd_succ_succ]
      rw [ih _ i m (by omega), show upd p (i + 1) m 0 = p 0 by simp [upd]]; omega

section Good
variable {A : Type} [Ring A] {M : CAR A} {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K]
  [OrderedRing K] (S : State M K)

/-- `∑_{i<n} f i` -/
def ks : Nat → (Nat → K) → K
  | 0, _ => 0
  | n + 1, f => f 0 + ks n (fun i => f (i + 1))

/-- the number represented by a pair of accumulators, for class values `v` -/
def num (v : Nat → K) (nc : Nat) (p n : Nat → Nat) : K := ks nc (fun i => ((p i : K) - (n i : K)) * v i)

theorem num_updP (nc : Nat) : ∀ (v : Nat → K) (p n : Nat → Nat) (i m : Nat), i < nc → num v nc (upd p i m) n = num v nc p n + (m : K) * v i := by
  induction nc with
  | zero => intro v p n i m h; omega
  | succ nc ih =>
    intro v p n i m h
    unfold num at ih ⊢
    cases i with
    | zero =>
      simp only [ks]
      simp only [upd, ite_true, Semiring.natCast_add]
      grind
    | succ i =>
      simp only [ks]
      have := ih (fun i => v (i + 1)) (fun i => p (i + 1)) (fun i => n (i + 1)) i m (by omega)
      rw [← upd_succ_succ] at this
      rw [this, show upd p (i + 1) m 0 = p 0 by simp [upd]]; grind

theorem num_updN (nc : Nat) : ∀ (v : Nat → K) (p n : Nat → Nat) (i m : Nat), i < nc → num v nc p (upd n i m) = num v nc p n - (m : K) * v i := by
  induction nc with
  | zero => intro v p n i m h; omega
  | succ nc ih =>
    intro v p n i m h
    unfold num at ih ⊢
    cases i with
    | zero =>
      simp only [ks]
      simp only [upd, ite_true, Semiring.natCast_add]
      grind
    | succ i =>
      simp only [ks]
      have := ih (fun i => v (i + 1)) (fun i => p (i + 1)) (fun i => n (i + 1)) i m (by omega)
      rw [← upd_succ_succ] at this
      rw [this, show upd n (i + 1) m 0 = n 0 by simp [upd]]; grind

/-- averaged moment of a list of coded pairs -/
def wbs (d : List (Nat × Nat)) : K := S.wb (onP st d)
def val (d : PL) : K := wbs S (d.map dc)
/-- the value of class `i` -/
def cv (tab nc i : Nat) : K := val S (dcl (tfld tab nc i))

theorem wbs_perm {d d' : List (Nat × Nat)} (h : d.Perm d') : wbs S d = wbs S d' := S.wb_perm (h.map _)
theorem val_perm {d d' : PL} (h : d.Perm d') : val S d = val S d' := wbs_perm S (h.map _)

/-- `(P, N)` represents the number `a` and has weight at most `T` -/
def Acc (tab nc P N T : Nat) (a : K) : Prop :=
  ∃ p n : Nat → Nat, P = pk nc p ∧ N = pk nc n ∧ sm nc p + sm nc n ≤ T ∧ a = num (cv S tab nc) nc p n

def Good (tab nc : Nat) (Q : K → Prop) (c : Cont) (X : K) : Prop :=
  ∀ h P N T a, Acc S tab nc P N T a → c h P N T = true → Q (a + X)

variable {S} {tab nc : Nat} {Q : K → Prop}

theorem Good.congr {c : Cont} {X Y : K} (h : Good S tab nc Q c X) (e : X = Y) : Good S tab nc Q c Y := e ▸ h

theorem cmp_val (ti : TransInv S) {F x : Nat} (ok : clsOk F) {d : PL}
    (h : enc d = Nat.add (Nat.div F 8) (Nat.mul (Nat.mul 4097 (Nat.land x 975)) (Nat.mod 0x1000001000001000001000001000001000001 (Nat.pow 2 (Nat.mul 24 (Nat.mod F 8)))))) :
    val S d = val S (dcl F) := by
  rw [onesR_eq (show Nat.mod F 8 < 8 from Nat.mod_lt _ (by omega))] at h
  have t1 : (x &&& 975) % 64 ≤ 15 := by
    have := Nat.and_mod_two_pow (a := x) (b := 975) (n := 6)
    show (x &&& 975) % 2 ^ 6 ≤ 15
    rw [this]; exact Nat.and_le_right
  have t2 : (x &&& 975) / 64 ≤ 15 := by
    have : x &&& 975 ≤ 975 := Nat.and_le_right
    omega
  have e := enc_inj _ _ (h.trans (enc_shift (x &&& 975) t1 t2 (F % 8) (F / 8) ok.1 ok.2))
  unfold val wbs
  rw [e]
  have e2 : onP st (((dpl (F % 8) (F / 8)).map (fun q => q + 4097 * (x &&& 975))).map dc)
      = onP (shift ((((x &&& 975) % 64 : Nat) : Int), (((x &&& 975) / 64 : Nat) : Int))) (onP st ((dcl F).map dc)) := by
    show List.map _ (List.map _ (List.map _ (dcl F))) = List.map _ (List.map _ (List.map _ (dcl F)))
    simp only [List.map_map]
    apply List.map_congr_left
    intro q hq
    have s := ok.2 q hq
    have a := small_add s t1 t2
    show (st ((q + 4097 * (x &&& 975)) % 4096), st ((q + 4097 * (x &&& 975)) / 4096 % 4096))
      = (shift _ (st (q % 4096)), shift _ (st (q / 4096 % 4096)))
    rw [← st_add a.2.1, ← st_add a.2.2.1, a.2.2.2.1, a.2.2.2.2]
  rw [e2, S.wb_shift ti]

theorem step_good (ti : TransInv S) (ht : tabOk nc tab = true) (W : Int) (d : PL) {c : Cont} {X : K} (hc : Good S tab nc Q c X) :
    Good S tab nc Q (step tab nc W d c) ((W : K) * val S d + X) := by
  intro h P N T a hA hr
  unfold step at hr
  simp only [force_eq, seqN_eq] at hr
  have h1 := bif_and hr
  have h2 := bif_and h1.2
  have h3 := h2.2
  have hi : Nat.mod h 32768 < nc := Nat.le_of_ble_eq_true h1.1
  have hi' : Nat.sub (Nat.pred nc) (Nat.mod h 32768) < nc := by
    show nc - 1 - Nat.mod h 32768 < nc
    omega
  have v : val S d = cv S tab nc (Nat.mod h 32768) := cmp_val ti (tabOk_sound nc tab ht _ hi') (Nat.eq_of_beq_eq_true h2.1)
  rw [v]
  obtain ⟨p, n, hP, hN, hS, ha⟩ := hA
  generalize Nat.mod h 32768 = i at *
  cases W with
  | ofNat m =>
    have hA' : Acc S tab nc (Nat.add P (Nat.shiftLeft m (Nat.mul 128 i))) N (Nat.add T m) (a + (m : K) * cv S tab nc i) := by
      refine ⟨upd p i m, n, ?_, hN, ?_, ?_⟩
      · rw [pk_upd nc p i m hi, hP]; rfl
      · rw [sm_upd nc p i m hi]; show _ ≤ T + m; omega
      · rw [num_updP nc _ p n i m hi, ha]
    have := hc _ _ _ _ _ hA' h3
    rw [show ((Int.ofNat m : Int) : K) = (m : K) from Ring.intCast_natCast m]
    rwa [show a + ((m : K) * cv S tab nc i + X) = a + (m : K) * cv S tab nc i + X by grind]
  | negSucc m =>
    have hA' : Acc S tab nc P (Nat.add N (Nat.shiftLeft (Nat.succ m) (Nat.mul 128 i))) (Nat.add T (Nat.succ m)) (a - ((m + 1 : Nat) : K) * cv S tab nc i) := by
      refine ⟨p, upd n i (m + 1), hP, ?_, ?_, ?_⟩
      · rw [pk_upd nc n i _ hi, hN]; rfl
      · rw [sm_upd nc n i _ hi]; show _ ≤ T + (m + 1); omega
      · rw [num_updN nc _ p n i _ hi, ha]
    have := hc _ _ _ _ _ hA' h3
    rw [show Int.negSucc m = -((m + 1 : Nat) : Int) from rfl, Ring.intCast_neg, Ring.intCast_natCast]
    rwa [show a + (-((m + 1 : Nat) : K) * cv S tab nc i + X) = a - ((m + 1 : Nat) : K) * cv S tab nc i + X by grind]

/-! ### Walking over products -/

/-- contractions and products on codes -/
def contrC (j : Nat) : PL → List (PL × Nat)
  | [] => []
  | q :: D => (if Nat.beq j (fs q) = true then [(D, q)] else []) ++ (contrC j D).map (fun r => (q :: r.1, r.2))
def mulC : PL → PL → List PL
  | [], D' => [D']
  | p :: D, D' => (mulC D D').map (p :: ·) ++ (contrC (sn p) D').flatMap (fun r => (mulC D r.1).map (mkp (fs p) (sn r.2) :: ·))

theorem contr_dc (j : Nat) (D : PL) : contr Nat.beq j (D.map dc) = (contrC j D).map (fun r => (r.1.map dc, sn r.2)) := by
  induction D with
  | nil => rfl
  | cons q D ih =>
    simp only [List.map_cons, contr, contrC, ih, List.map_append, List.map_map]
    by_cases h : Nat.beq j (fs q) = true
    · rw [show Nat.beq j (dc q).1 = true from h, h]; simp [Function.comp_def, dc]
    · rw [show Nat.beq j (dc q).1 = false from Bool.eq_false_iff.mpr h, Bool.eq_false_iff.mpr h]; simp [Function.comp_def]

theorem mul_dc (D : PL) : ∀ D' : PL, mul Nat.beq (D.map dc) (D'.map dc) = (mulC D D').map (List.map dc) := by
  induction D with
  | nil => intro D'; rfl
  | cons p D ih =>
    intro D'
    simp only [List.map_cons, mul, mulC, ih]
    rw [show (dc p).2 = sn p from rfl, contr_dc]
    simp only [List.map_append, List.map_map, List.map_flatMap, List.flatMap_map]
    congr 1
    apply congrArg (fun f => List.flatMap f _)
    funext r
    simp only [ih, List.map_map]
    apply List.map_congr_left
    intro d _
    simp only [Function.comp, List.map_cons]
    rw [dc_mkp (fs_lt p) (sn_lt r.2)]; rfl

theorem contrF_good (j : Nat) (g : PL → Nat → Cont → Cont) (G : PL → Nat → K)
    (hg : ∀ r l c X, Good S tab nc Q c X → Good S tab nc Q (g r l c) (G r l + X)) (D : PL) :
    ∀ (pre : PL) (c : Cont) (X : K), Good S tab nc Q c X →
      Good S tab nc Q (contrF j g D pre c) (lsum (contrC j D) (fun r => G (pre.reverse ++ r.1) r.2) + X) := by
  induction D with
  | nil => intro pre c X hc; exact hc.congr (by simp [contrC]; grind)
  | cons q t ih =>
    intro pre c X hc
    have h := ih (q :: pre) c X hc
    have e : lsum (contrC j t) (fun r => G ((q :: pre).reverse ++ r.1) r.2)
        = lsum (contrC j t) (fun r => G (pre.reverse ++ (q :: r.1)) r.2) := by
      apply lsum_congr; intro r _; simp
    rw [e] at h
    show Good S tab nc Q (bif' (Nat.beq j (fs q)) (g (rapp pre t) q (contrF j g t (q :: pre) c)) (contrF j g t (q :: pre) c)) _
    simp only [contrC, lsum_append, lsum_map]
    by_cases hb : Nat.beq j (fs q) = true
    · have h2 := hg (rapp pre t) q _ _ h
      rw [rapp_eq] at h2
      rw [hb, rapp_eq]
      exact h2.congr (by simp; grind)
    · rw [Bool.eq_false_iff.mpr hb]
      exact h.congr (by simp; grind)

theorem mulF_good (s : PL → Cont → Cont) (F : PL → K) (hs : ∀ d c X, Good S tab nc Q c X → Good S tab nc Q (s d c) (F d + X))
    (hF : ∀ d d' : PL, d.Perm d' → F d = F d') (D : PL) :
    ∀ (D' acc : PL) (c : Cont) (X : K), Good S tab nc Q c X →
      Good S tab nc Q (mulF s D D' acc c) (lsum (mulC D D') (fun d => F (acc ++ d)) + X) := by
  induction D with
  | nil =>
    intro D' acc c X hc
    exact (hs (mrg acc D') c X hc).congr (by simp only [mulC, lsum_cons, lsum_nil]; rw [hF _ _ (mrg_perm acc D')]; grind)
  | cons p D ih =>
    intro D' acc c X hc
    have h1 := contrF_good (sn p) (fun r q c' => mulF s D r (mkp (fs p) (sn q) :: acc) c') (fun r q => lsum (mulC D r) (fun d => F ((mkp (fs p) (sn q) :: acc) ++ d)))
      (fun r q c X hc => ih r (mkp (fs p) (sn q) :: acc) c X hc) D' [] c X hc
    have h2 := ih D' (p :: acc) _ _ h1
    have e : mulF s (p :: D) D' acc c = mulF s D D' (p :: acc) (contrF (sn p) (fun r q c' => mulF s D r (mkp (fs p) (sn q) :: acc) c') D' [] c) := by
      show mulF s D D' (p :: acc) (force (sn p) fun j => contrF j (fun r q c' => force (mkp (fs p) (sn q)) fun n => mulF s D r (n :: acc) c') D' [] c) = _
      simp only [force_eq]
    rw [e]
    refine Good.congr h2 ?_
    simp only [mulC, lsum_append, lsum_map, lsum_flatMap, List.reverse_nil, List.nil_append]
    have sw : ∀ (q : Nat) (d : PL), F ((q :: acc) ++ d) = F (acc ++ q :: d) := by
      intro q d; exact hF _ _ (List.perm_middle.symm)
    simp only [sw]; grind

/-- moments of a product of two operators -/
theorem lsum_mul_wbs (z B : List (Nat × Nat)) : lsum (mul Nat.beq z B) (wbs S)
    = lsum (List.range 8) (fun g => S.w (M.E (onP (act g) (onP st z)) * M.E (onP (act g) (onP st B)))) := by
  have hst : ∀ g x y, seq (act g (st x)) (act g (st y)) = Nat.beq x y := by
    intro g x y; rw [← st_beq]; unfold seq; simp [act_inj]
  have e : ∀ g, S.w (M.E (onP (act g) (onP st z)) * M.E (onP (act g) (onP st B)))
      = lsum (mul Nat.beq z B) (fun d => S.w (M.E (onP (act g) (onP st d)))) := by
    intro g
    rw [State.onP_onP, State.onP_onP, M.E_mul, mul_map Nat.beq seq (fun x => act g (st x)) (hst g), lsum_map, S.lsum]
    apply lsum_congr; intro d _; rw [State.onP_onP]
  simp only [e]
  rw [lsum_swap]; rfl

/-- the same with a further pair around the product -/
theorem lsum_mul_wbs1 (p : Nat × Nat) (z B : List (Nat × Nat)) : lsum (mul Nat.beq z B) (fun d => wbs S (p :: d))
    = lsum (List.range 8) (fun g => S.w (M.phi (act g (st p.1)) (act g (st p.2)) (M.E (onP (act g) (onP st z)) * M.E (onP (act g) (onP st B))))) := by
  have hst : ∀ g x y, seq (act g (st x)) (act g (st y)) = Nat.beq x y := by
    intro g x y; rw [← st_beq]; unfold seq; simp [act_inj]
  have e : ∀ g, S.w (M.phi (act g (st p.1)) (act g (st p.2)) (M.E (onP (act g) (onP st z)) * M.E (onP (act g) (onP st B))))
      = lsum (mul Nat.beq z B) (fun d => S.w (M.E (onP (act g) (onP st (p :: d))))) := by
    intro g
    rw [State.onP_onP, State.onP_onP, M.E_mul, mul_map Nat.beq seq (fun x => act g (st x)) (hst g), lsum_map, M.phi_lsum, S.lsum]
    apply lsum_congr; intro d _; rw [State.onP_onP]; rfl
  simp only [e]
  rw [lsum_swap]; rfl

theorem mul_wbs_perm {z z' B B' : List (Nat × Nat)} (h : z.Perm z') (h' : B.Perm B') : lsum (mul Nat.beq z B) (wbs S) = lsum (mul Nat.beq z' B') (wbs S) := by
  rw [lsum_mul_wbs, lsum_mul_wbs]
  apply lsum_congr; intro g _
  rw [M.E_perm (show (onP (act g) (onP st z)).Perm (onP (act g) (onP st z')) from (h.map _).map _),
    M.E_perm (show (onP (act g) (onP st B)).Perm (onP (act g) (onP st B')) from (h'.map _).map _)]

theorem mul_wbs1_perm (p : Nat × Nat) {z z' B B' : List (Nat × Nat)} (h : z.Perm z') (h' : B.Perm B') :
    lsum (mul Nat.beq z B) (fun d => wbs S (p :: d)) = lsum (mul Nat.beq z' B') (fun d => wbs S (p :: d)) := by
  rw [lsum_mul_wbs1, lsum_mul_wbs1]
  apply lsum_congr; intro g _
  rw [M.E_perm (show (onP (act g) (onP st z)).Perm (onP (act g) (onP st z')) from (h.map _).map _),
    M.E_perm (show (onP (act g) (onP st B)).Perm (onP (act g) (onP st B')) from (h'.map _).map _)]

/-- the nested product only depends on the lists up to order -/
theorem mul2_perm (p : Nat × Nat) {z z' : List (Nat × Nat)} (h : z.Perm z') (B B' : List (Nat × Nat)) :
    lsum (mul Nat.beq z B) (fun u => lsum (mul Nat.beq u B') (fun d => wbs S (p :: d)))
      = lsum (mul Nat.beq z' B) (fun u => lsum (mul Nat.beq u B') (fun d => wbs S (p :: d))) := by
  have hst : ∀ g x y, seq (act g (st x)) (act g (st y)) = Nat.beq x y := by
    intro g x y; rw [← st_beq]; unfold seq; simp [act_inj]
  have e : ∀ z : List (Nat × Nat), lsum (mul Nat.beq z B) (fun u => lsum (mul Nat.beq u B') (fun d => wbs S (p :: d)))
      = lsum (List.range 8) (fun g => S.w (M.phi (act g (st p.1)) (act g (st p.2))
          (M.E (onP (act g) (onP st z)) * M.E (onP (act g) (onP st B)) * M.E (onP (act g) (onP st B'))))) := by
    intro z
    simp only [lsum_mul_wbs1]
    rw [lsum_swap]
    apply lsum_congr; intro g _
    have c1 : ∀ D : List (Nat × Nat), onP (act g) (onP st D) = onP (fun x => act g (st x)) D := fun D => State.onP_onP _ _ D
    simp only [c1]
    rw [M.E_mul, mul_map Nat.beq seq (fun x => act g (st x)) (hst g), lsum_map, ← lsum_mul_right, M.phi_lsum, S.lsum]
  rw [e, e]
  apply lsum_congr; intro g _
  rw [M.E_perm (show (onP (act g) (onP st z)).Perm (onP (act g) (onP st z')) from (h.map _).map _)]

theorem mulC_val (z B : PL) : lsum (mulC z B) (val S) = lsum (mul Nat.beq (z.map dc) (B.map dc)) (wbs S) := by
  rw [mul_dc, lsum_map]; rfl

/-- the decoded seed -/
def dS (x : CS) : Seed Nat := (x.1.map dc, fs x.2, sn x.2)

theorem mulC_val1 {p q : Nat} (hp : p < 4096) (hq : q < 4096) (z B : PL) : lsum (mulC z B) (fun d => val S ([mkp p q] ++ d))
    = lsum (mul Nat.beq (z.map dc) (B.map dc)) (fun d => wbs S ((p, q) :: d)) := by
  rw [mul_dc, lsum_map]
  apply lsum_congr; intro d _
  show wbs S (dc (mkp p q) :: d.map dc) = _
  rw [dc_mkp hp hq]

theorem prodF_good (ti : TransInv S) (ht : tabOk nc tab = true) (sec : Sec) (W : Int) (x y : CS)
    {c : Cont} {X : K} (hc : Good S tab nc Q c X) :
    Good S tab nc Q (prodF tab nc sec W x y c) ((W : K) * S.Yb sec (onS st (dS x)) (onS st (dS y)) + X) := by
  have hY : S.Yb sec (onS st (dS x)) (onS st (dS y)) = lsum (prod Nat.beq sec (dS x) (dS y)) (fun t => (t.1 : K) * wbs S t.2) := by
    rw [S.Yb_eq, prod_map Nat.beq seq st st_beq, lsum_map]; rfl
  rw [hY]
  have hstep : ∀ W : Int, ∀ d c X, Good S tab nc Q c X → Good S tab nc Q (step tab nc W d c) ((W : K) * val S d + X) :=
    fun W d c X hc => step_good ti ht W d hc
  have hp : ∀ W : Int, ∀ d d' : PL, d.Perm d' → (W : K) * val S d = (W : K) * val S d' := fun W d d' h => by rw [val_perm S h]
  have hx := fs_lt x.2
  have hy := fs_lt y.2
  have hx' := sn_lt x.2
  have hy' := sn_lt y.2
  cases sec with
  | m =>
    have h := mulF_good (step tab nc W) (fun d => (W : K) * val S d) (hstep W) (hp W) (revK x.1) y.1 [mkp (fs x.2) (fs y.2)] c X hc
    show Good S tab nc Q (mulF (step tab nc W) (revK x.1) y.1 [mkp (fs x.2) (fs y.2)] c) _
    refine h.congr ?_
    rw [lsum_mul_left]
    simp only [prod, lsum_map]
    have one : ((1 : Int) : K) = 1 := Ring.intCast_one
    rw [mulC_val1 hx hy, mul_wbs1_perm (fs x.2, fs y.2) (revK_perm x.1) (List.Perm.refl _)]
    congr 2
    apply lsum_congr; intro d _; rw [one]; show _ = 1 * wbs S ((fs x.2, fs y.2) :: d); grind
  | p =>
    have inner : Good S tab nc Q (forceInt (Int.neg W) fun Wm => mulF (fun z c' => mulF (step tab nc Wm) z (revK y.1) [] c') x.1 [mkp (fs y.2) (fs x.2)] [] c)
        ((W : K) * lsum ((mul Nat.beq (dS x).1 [(fs y.2, fs x.2)]).flatMap (fun z => (mul Nat.beq z (rev (dS y).1)).map (fun d => ((-1 : Int), d)))) (fun t => (t.1 : K) * wbs S t.2) + X) := by
      rw [forceInt_eq]
      have h := mulF_good (fun z c' => mulF (step tab nc (Int.neg W)) z (revK y.1) [] c')
        (fun z => lsum (mulC z (revK y.1)) (fun d => ((Int.neg W : Int) : K) * val S ([] ++ d)))
        (fun z c X hc => mulF_good (step tab nc (Int.neg W)) (fun d => ((Int.neg W : Int) : K) * val S d) (hstep _) (hp _) z (revK y.1) [] c X hc)
        (fun z z' hz => by
          simp only [List.nil_append, lsum_mul_left]
          rw [mulC_val, mulC_val, mul_wbs_perm (hz.map dc) (List.Perm.refl _)]) x.1 [mkp (fs y.2) (fs x.2)] [] c X hc
      refine h.congr ?_
      have e1 : ∀ z : PL, lsum (mulC z (revK y.1)) (val S) = lsum (mul Nat.beq (z.map dc) (rev (dS y).1)) (wbs S) := by
        intro z; rw [mulC_val]; exact mul_wbs_perm (List.Perm.refl _) (revK_perm y.1)
      have e2 : lsum (mulC x.1 [mkp (fs y.2) (fs x.2)]) (fun z => lsum (mul Nat.beq (z.map dc) (rev (dS y).1)) (wbs S))
          = lsum (mul Nat.beq (dS x).1 [(fs y.2, fs x.2)]) (fun z => lsum (mul Nat.beq z (rev (dS y).1)) (wbs S)) := by
        have m := mul_dc x.1 [mkp (fs y.2) (fs x.2)]
        rw [show [mkp (fs y.2) (fs x.2)].map dc = [(fs y.2, fs x.2)] by rw [List.map_cons, dc_mkp hy hx]; rfl] at m
        rw [show mul Nat.beq (dS x).1 [(fs y.2, fs x.2)] = mul Nat.beq (x.1.map dc) [(fs y.2, fs x.2)] from rfl, m, lsum_map]
      simp only [List.nil_append, lsum_mul_left, lsum_flatMap, lsum_map, e1, e2]
      rw [show ((Int.neg W : Int) : K) = -(W : K) from Ring.intCast_neg W, show ((-1 : Int) : K) = -1 from Ring.intCast_neg_one]
      grind
    by_cases hb : Nat.beq (fs x.2) (fs y.2) = true
    · have h := mulF_good (step tab nc (Int.mul 2 W)) (fun d => ((Int.mul 2 W : Int) : K) * val S d) (hstep _) (hp _) x.1 (revK y.1) [] _ _ inner
      show Good S tab nc Q (bif' (Nat.beq (fs x.2) (fs y.2)) _ _) _
      rw [hb]
      show Good S tab nc Q (forceInt (Int.mul 2 W) fun W2 => mulF (step tab nc W2) x.1 (revK y.1) [] _) _
      rw [forceInt_eq]
      refine h.congr ?_
      simp only [prod, show Nat.beq (dS x).2.1 (dS y).2.1 = true from hb, ite_true, lsum_append, lsum_map, List.nil_append, lsum_mul_left]
      rw [mulC_val, mul_wbs_perm (List.Perm.refl _) (revK_perm y.1)]
      rw [show ((Int.mul 2 W : Int) : K) = ((2 : Int) : K) * (W : K) from Ring.intCast_mul 2 W]
      show _ = (W : K) * (((2 : Int) : K) * lsum (mul Nat.beq (x.1.map dc) (rev (y.1.map dc))) (wbs S)
        + lsum ((mul Nat.beq (dS x).1 [(fs y.2, fs x.2)]).flatMap (fun z => (mul Nat.beq z (rev (dS y).1)).map (fun d => ((-1 : Int), d)))) (fun t => (t.1 : K) * wbs S t.2)) + X
      grind
    · have hb' : Nat.beq (fs x.2) (fs y.2) = false := Bool.eq_false_iff.mpr hb
      show Good S tab nc Q (bif' (Nat.beq (fs x.2) (fs y.2)) _ _) _
      rw [hb']
      refine Good.congr inner ?_
      simp only [prod, show Nat.beq (dS x).2.1 (dS y).2.1 = false from hb', Bool.false_eq_true, ite_false, List.nil_append]
      rfl
  | t =>
    -- the contraction term, present if the two creation sites agree
    have i4 : Good S tab nc Q (bif' (Nat.beq (fs x.2) (fs y.2)) (forceInt (Int.mul 4 W) fun W4 => mulF (step tab nc W4) (revK x.1) y.1 [mkp (sn x.2) (sn y.2)] c) c)
        ((W : K) * lsum (if Nat.beq (fs x.2) (fs y.2) = true then (mul Nat.beq (rev (dS x).1) (dS y).1).map (fun d => ((4 : Int), (sn x.2, sn y.2) :: d)) else [])
          (fun t => (t.1 : K) * wbs S t.2) + X) := by
      by_cases hb : Nat.beq (fs x.2) (fs y.2) = true
      · rw [hb]
        show Good S tab nc Q (forceInt (Int.mul 4 W) fun W4 => mulF (step tab nc W4) (revK x.1) y.1 [mkp (sn x.2) (sn y.2)] c) _
        rw [forceInt_eq]
        refine (mulF_good (step tab nc (Int.mul 4 W)) (fun d => ((Int.mul 4 W : Int) : K) * val S d) (hstep _) (hp _) (revK x.1) y.1 [mkp (sn x.2) (sn y.2)] c X hc).congr ?_
        simp only [ite_true, lsum_map, lsum_mul_left]
        rw [mulC_val1 hx' hy', mul_wbs1_perm (sn x.2, sn y.2) (revK_perm x.1) (List.Perm.refl _),
          show ((Int.mul 4 W : Int) : K) = ((4 : Int) : K) * (W : K) from Ring.intCast_mul 4 W]
        show _ = (W : K) * (((4 : Int) : K) * lsum (mul Nat.beq (rev (x.1.map dc)) (y.1.map dc)) (fun d => wbs S ((sn x.2, sn y.2) :: d))) + X
        grind
      · rw [Bool.eq_false_iff.mpr hb]
        refine Good.congr hc ?_
        simp only [Bool.false_eq_true, ite_false, lsum_nil]; grind
    -- the exchange term
    have i2 := mulF_good (fun z c' => mulF (step tab nc (Int.mul (-2) W)) z y.1 [mkp (sn x.2) (sn y.2)] c')
      (fun z => lsum (mulC z y.1) (fun d => ((Int.mul (-2) W : Int) : K) * val S ([mkp (sn x.2) (sn y.2)] ++ d)))
      (fun z c X hc => mulF_good (step tab nc (Int.mul (-2) W)) (fun d => ((Int.mul (-2) W : Int) : K) * val S d) (hstep _) (hp _) z y.1 [mkp (sn x.2) (sn y.2)] c X hc)
      (fun z z' hz => by
        simp only [lsum_mul_left]
        rw [mulC_val1 hx' hy', mulC_val1 hx' hy', mul_wbs1_perm _ (hz.map dc) (List.Perm.refl _)]) (revK x.1) [mkp (fs y.2) (fs x.2)] [] _ _ i4
    have i1 := mulF_good (step tab nc (Int.neg W)) (fun d => ((Int.neg W : Int) : K) * val S d) (hstep _) (hp _)
      (mkp (sn x.2) (fs x.2) :: revK x.1) (ins (mkp (fs y.2) (sn y.2)) y.1) [] _ _ i2
    show Good S tab nc Q (forceInt (Int.neg W) fun Wm => mulF (step tab nc Wm) (mkp (sn x.2) (fs x.2) :: revK x.1) (ins (mkp (fs y.2) (sn y.2)) y.1) []
      (forceInt (Int.mul (-2) W) fun W2 => mulF (fun z c' => mulF (step tab nc W2) z y.1 [mkp (sn x.2) (sn y.2)] c') (revK x.1) [mkp (fs y.2) (fs x.2)] [] _)) _
    rw [forceInt_eq, forceInt_eq]
    refine i1.congr ?_
    simp only [prod, lsum_append, lsum_flatMap, lsum_map, List.nil_append, lsum_mul_left]
    have e2 : lsum (mulC (revK x.1) [mkp (fs y.2) (fs x.2)]) (fun z => lsum (mulC z y.1) (fun d => val S ([mkp (sn x.2) (sn y.2)] ++ d)))
        = lsum (mul Nat.beq (rev (dS x).1) [(fs y.2, fs x.2)]) (fun z => lsum (mul Nat.beq z (dS y).1) (fun d => wbs S ((sn x.2, sn y.2) :: d))) := by
      simp only [mulC_val1 hx' hy']
      have m := mul_dc (revK x.1) [mkp (fs y.2) (fs x.2)]
      rw [show [mkp (fs y.2) (fs x.2)].map dc = [(fs y.2, fs x.2)] by rw [List.map_cons, dc_mkp hy hx]; rfl] at m
      have r := lsum_map (mulC (revK x.1) [mkp (fs y.2) (fs x.2)]) (List.map dc) (fun z => lsum (mul Nat.beq z (y.1.map dc)) (fun d => wbs S ((sn x.2, sn y.2) :: d)))
      rw [← m] at r
      show _ = lsum (mul Nat.beq (rev (x.1.map dc)) [(fs y.2, fs x.2)]) (fun z => lsum (mul Nat.beq z (y.1.map dc)) (fun d => wbs S ((sn x.2, sn y.2) :: d)))
      rw [← r]
      exact mul2_perm (sn x.2, sn y.2) (revK_perm x.1) _ _
    have e3 : lsum (mulC (mkp (sn x.2) (fs x.2) :: revK x.1) (ins (mkp (fs y.2) (sn y.2)) y.1)) (val S)
        = lsum (mul Nat.beq ((sn x.2, fs x.2) :: rev (dS x).1) ((fs y.2, sn y.2) :: (dS y).1)) (wbs S) := by
      have hl : ((mkp (sn x.2) (fs x.2) :: revK x.1).map dc).Perm ((sn x.2, fs x.2) :: rev (dS x).1) := by
        rw [List.map_cons, dc_mkp hx' hx]; exact List.Perm.cons _ (revK_perm x.1)
      have hr : ((ins (mkp (fs y.2) (sn y.2)) y.1).map dc).Perm ((fs y.2, sn y.2) :: (dS y).1) := by
        refine ((ins_perm _ _).map dc).trans ?_
        rw [List.map_cons, dc_mkp hy hy']; exact List.Perm.refl _
      rw [mulC_val]; exact mul_wbs_perm hl hr
    rw [e2, e3, show ((Int.neg W : Int) : K) = -(W : K) from Ring.intCast_neg W, show ((-1 : Int) : K) = -1 from Ring.intCast_neg_one,
      show ((Int.mul (-2) W : Int) : K) = ((-2 : Int) : K) * (W : K) from Ring.intCast_mul (-2) W]
    show _ = (W : K) * (lsum (if Nat.beq (fs x.2) (fs y.2) = true then (mul Nat.beq (rev (dS x).1) (dS y).1).map (fun d => ((4 : Int), (sn x.2, sn y.2) :: d)) else [])
        (fun t => (t.1 : K) * wbs S t.2) + (((-2 : Int) : K) * lsum (mul Nat.beq (rev (dS x).1) [(fs y.2, fs x.2)]) (fun z => lsum (mul Nat.beq z (dS y).1) (fun d => wbs S ((sn x.2, sn y.2) :: d)))
      + -1 * lsum (mul Nat.beq ((sn x.2, fs x.2) :: rev (dS x).1) ((fs y.2, sn y.2) :: (dS y).1)) (wbs S))) + X
    grind

end Good
end Hubbard
