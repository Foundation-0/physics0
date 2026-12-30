import Hubbard.Sound

/-!
# The energy bound

The Hamiltonian per site of the square-lattice Hubbard model with hopping `t = 1` and repulsion `U = 8`, and the theorem that an
accepted certificate bounds its expectation value from below in every translation-invariant state of density one (half filling).
-/

namespace Hubbard
open Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast
set_option linter.unusedSectionVars false

/-! ## The model -/
namespace CAR
variable {A : Type} [Ring A] (M : CAR A)

/-- number of electrons with spin `s` at site `i` -/
def dens (i : Site) (s : Bool) : A := M.star (M.c i s) * M.c i s
/-- `∑_s (c†_{i s} c_{j s} + c†_{j s} c_{i s})` -/
def hop (i j : Site) : A :=
  (M.star (M.c i false) * M.c j false + M.star (M.c i true) * M.c j true) + (M.star (M.c j false) * M.c i false + M.star (M.c j true) * M.c i true)
/-- **Hubbard Hamiltonian per site**, `t = 1`, `U = 8`: the two bonds leaving the origin to the right and upwards, and the
repulsion at the origin. -/
def ham : A := -(M.hop (0, 0) (1, 0)) + -(M.hop (0, 0) (0, 1)) + ((8 : Int) : A) * (M.dens (0, 0) false * M.dens (0, 0) true)

theorem E_one (i j : Site) : M.E [(i, j)] = M.star (M.c i false) * M.c j false + M.star (M.c i true) * M.c j true := by
  simp only [E]; unfold phi ph; grind

/-- twice the operator `E` of a doubly occupied site is four times the double occupancy -/
theorem E_docc (i : Site) : M.E [(i, i), (i, i)] + M.E [(i, i), (i, i)]
    = (M.dens i false * M.dens i true + M.dens i false * M.dens i true) + (M.dens i false * M.dens i true + M.dens i false * M.dens i true) := by
  simp only [E]; unfold phi ph dens
  have a := M.cc i i false false; have b := M.cc i i true true
  have d := M.cd i i false true
  simp at d
  have t := M.cc' i i true false
  have s := M.dd i i true false
  generalize M.c i false = x at *
  generalize M.c i true = y at *
  generalize M.star x = X at *
  generalize M.star y = Y at *
  have d' : Y * x = -(x * Y) := by grind
  have h1 : X * Y * (y * x) = X * x * (Y * y) := by
    calc X * Y * (y * x) = X * Y * (-(x * y)) := by rw [t]
      _ = -(X * (Y * x) * y) := by grind
      _ = X * (x * Y) * y := by rw [d']; grind
      _ = _ := by grind
  have h2 : Y * X * (x * y) = X * x * (Y * y) := by
    rw [← h1, s, t]; grind
  have g1 : X * (X * 1 * x + Y * 1 * y) * x + Y * (X * 1 * x + Y * 1 * y) * y
      = X * X * (x * x) + X * Y * (y * x) + Y * X * (x * y) + Y * Y * (y * y) := by grind
  rw [g1, h1, h2]
  have z1 : X * X * (x * x) + X * X * (x * x) = 0 := by
    have : X * X * (x * x) + X * X * (x * x) = X * X * (x * x + x * x) := by grind
    rw [this, a]; grind
  have z2 : Y * Y * (y * y) + Y * Y * (y * y) = 0 := by
    have : Y * Y * (y * y) + Y * Y * (y * y) = Y * Y * (y * y + y * y) := by grind
    rw [this, b]; grind
  clear g1 h1 h2 a b d d' t s
  generalize X * X * (x * x) = P at *
  generalize Y * Y * (y * y) = Q at *
  generalize X * x * (Y * y) = D at *
  calc P + D + D + Q + (P + D + D + Q) = (P + P) + (Q + Q) + (D + D + (D + D)) := by grind
    _ = _ := by rw [z1, z2]; grind
end CAR

section
variable {A : Type} [Ring A] {M : CAR A} {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K]
  [OrderedRing K] (S : State M K)

/-! ## The special classes -/

/-- a translated operator has the same expectation value -/
theorem w_shift (ti : TransInv S) (v : Site) (D D' : List (Site × Site)) (h : D = onP (shift v) D') : S.w (M.E D) = S.w (M.E D') := by
  rw [h, S.E_shift ti]

theorem wb_unit : S.wb [] = 8 := by
  unfold State.wb
  rw [range8]
  simp only [onP, List.map_nil, CAR.E, S.one, lsum_cons, lsum_nil]; grind

theorem wb_site (ti : TransInv S) (s : Site) : S.wb [(s, s)] = 8 * (S.w (M.dens (0, 0) false) + S.w (M.dens (0, 0) true)) := by
  have e : ∀ g, S.w (M.E (onP (act g) [(s, s)])) = S.w (M.dens (0, 0) false) + S.w (M.dens (0, 0) true) := by
    intro g
    rw [w_shift S ti (act g s) _ [((0, 0), (0, 0))] (by simp [onP, shift]), M.E_one, S.add]; rfl
  unfold State.wb
  simp only [e]
  rw [range8]; simp only [lsum_cons, lsum_nil]; grind

theorem wb_docc (ti : TransInv S) (s : Site) : S.wb [(s, s), (s, s)] = 16 * S.w (M.dens (0, 0) false * M.dens (0, 0) true) := by
  have h := congrArg S.w (M.E_docc (0, 0))
  simp only [S.add] at h
  have h' : S.w (M.E [((0, 0), (0, 0)), ((0, 0), (0, 0))]) = 2 * S.w (M.dens (0, 0) false * M.dens (0, 0) true) := by grind
  have e : ∀ g, S.w (M.E (onP (act g) [(s, s), (s, s)])) = 2 * S.w (M.dens (0, 0) false * M.dens (0, 0) true) := by
    intro g
    rw [w_shift S ti (act g s) _ [((0, 0), (0, 0)), ((0, 0), (0, 0))] (by simp [onP, shift]), h']
  unfold State.wb
  simp only [e]
  rw [range8]; simp only [lsum_cons, lsum_nil]; grind

theorem wb_bond (ti : TransInv S) : S.wb [((-7, -8), (-8, -8))] = 2 * (S.w (M.hop (0, 0) (1, 0)) + S.w (M.hop (0, 0) (0, 1))) := by
  have h : ∀ i j, S.w (M.hop i j) = S.w (M.E [(i, j)]) + S.w (M.E [(j, i)]) := by
    intro i j; rw [← S.add, M.E_one, M.E_one]; rfl
  have t := fun v D D' h => w_shift S ti v D D' h
  rw [h, h]
  unfold State.wb
  rw [range8]
  simp only [lsum_cons, lsum_nil]
  rw [t (-8, -8) (onP (act 0) [((-7, -8), (-8, -8))]) [((1, 0), (0, 0))] (by decide),
    t (8, -8) (onP (act 1) [((-7, -8), (-8, -8))]) [((0, 1), (0, 0))] (by decide),
    t (7, 8) (onP (act 2) [((-7, -8), (-8, -8))]) [((0, 0), (1, 0))] (by decide),
    t (-8, 7) (onP (act 3) [((-7, -8), (-8, -8))]) [((0, 0), (0, 1))] (by decide),
    t (7, -8) (onP (act 4) [((-7, -8), (-8, -8))]) [((0, 0), (1, 0))] (by decide),
    t (-8, 8) (onP (act 5) [((-7, -8), (-8, -8))]) [((1, 0), (0, 0))] (by decide),
    t (-8, -8) (onP (act 6) [((-7, -8), (-8, -8))]) [((0, 1), (0, 0))] (by decide),
    t (8, 7) (onP (act 7) [((-7, -8), (-8, -8))]) [((0, 0), (0, 1))] (by decide)]
  grind

/-! ## The final comparison -/

theorem sm_ge (n : Nat) : ∀ (p : Nat → Nat) (i : Nat), i < n → p i ≤ sm n p := by
  induction n with
  | zero => intro p i h; omega
  | succ n ih =>
    intro p i h
    simp only [sm]
    cases i with
    | zero => omega
    | succ i => have := ih (fun i => p (i + 1)) i (by omega); omega

theorem pk_split (n : Nat) (p : Nat → Nat) (h : p 0 < 2 ^ 128) : pk (n + 1) p % 2 ^ 128 = p 0 ∧ pk (n + 1) p >>> 128 = pk n (fun i => p (i + 1)) := by
  simp only [pk]
  rw [Nat.shiftRight_eq_div_pow, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt h, Nat.add_mul_div_left _ _ (by decide), Nat.div_eq_of_lt h]
  exact ⟨rfl, Nat.zero_add _⟩

theorem fld_pk (i : Nat) : ∀ (n : Nat) (p : Nat → Nat), i < n → (∀ i < n, p i < 2 ^ 128) → fld (pk n p) i = p i := by
  induction i with
  | zero =>
    intro n p hi h
    cases n with
    | zero => omega
    | succ n => rw [fld_eq]; simpa using (pk_split n p (h 0 (by omega))).1
  | succ i ih =>
    intro n p hi h
    cases n with
    | zero => omega
    | succ n =>
      have := ih n (fun i => p (i + 1)) (by omega) (fun i hi => h (i + 1) (by omega))
      rw [← (pk_split n p (h 0 (by omega))).2] at this
      rw [← this, fld_eq, fld_eq, ← Nat.shiftRight_add, show 128 + 128 * i = 128 * (i + 1) by omega]

/-- `∑_{i<n} w i * |p i - q i|` -/
def absS : Nat → (Nat → Nat) → (Nat → Nat) → (Nat → Nat) → Nat
  | 0, _, _, _ => 0
  | n + 1, w, p, q => w 0 * ((p 0 - q 0) + (q 0 - p 0)) + absS n (fun i => w (i + 1)) (fun i => p (i + 1)) (fun i => q (i + 1))

theorem tailAbs_eq (tab nc n : Nat) (c : Nat → Bool) : ∀ (i : Nat) (p q : Nat → Nat) (a : Nat), (∀ i < n, p i < 2 ^ 128) → (∀ i < n, q i < 2 ^ 128) →
    tailAbs tab nc n i (pk n p) (pk n q) a c = c (a + absS n (fun j => cw tab nc (j + i)) p q) := by
  induction n with
  | zero => intro i p q a _ _; rfl
  | succ n ih =>
    intro i p q a hp hq
    have s1 := pk_split n p (hp 0 (by omega))
    have s2 := pk_split n q (hq 0 (by omega))
    show force (cw tab nc i) (fun w => force (Nat.mod (pk (n + 1) p) B128) fun x => force (Nat.mod (pk (n + 1) q) B128) fun y =>
      seqN (Nat.shiftRight (pk (n + 1) p) 128) fun P' => seqN (Nat.shiftRight (pk (n + 1) q) 128) fun N' => force (Nat.succ i) fun i' =>
        force (Nat.add a (Nat.mul w (Nat.add (Nat.sub x y) (Nat.sub y x)))) fun a' => tailAbs tab nc n i' P' N' a' c) = _
    simp only [force_eq, seqN_eq]
    rw [show Nat.shiftRight (pk (n + 1) p) 128 = pk n (fun i => p (i + 1)) from s1.2, show Nat.shiftRight (pk (n + 1) q) 128 = pk n (fun i => q (i + 1)) from s2.2,
      show Nat.mod (pk (n + 1) p) B128 = p 0 from s1.1, show Nat.mod (pk (n + 1) q) B128 = q 0 from s2.1,
      force_eq (Nat.succ i), ih _ _ _ _ (fun i hi => hp (i + 1) (by omega)) (fun i hi => hq (i + 1) (by omega))]
    have hw : (fun j => cw tab nc (j + Nat.succ i)) = fun j => cw tab nc (j + 1 + i) := by
      funext j; rw [show j + Nat.succ i = j + 1 + i by omega]
    rw [hw]
    simp only [absS, Nat.zero_add]
    congr 1
    exact Nat.add_assoc _ _ _

theorem ints_le {m n : Int} (h : m ≤ n) : (m : K) ≤ (n : K) := by
  have h1 := intCast_nonneg (K := K) (n := n - m) (by omega)
  rw [Ring.intCast_sub] at h1; grind

/-- `d x ≤ w |d|` for a value `x` between `-w` and `w` -/
theorem abs_le (w : Nat) (d : Int) (x : K) (h : -((w : Nat) : K) ≤ x ∧ x ≤ ((w : Nat) : K)) : (d : K) * x ≤ ((w : Nat) : K) * ((d.natAbs : Nat) : K) := by
  by_cases hd : 0 ≤ d
  · obtain ⟨n, rfl⟩ := Int.eq_ofNat_of_zero_le hd
    have := OrderedRing.mul_le_mul_of_nonneg_left h.2 (natCast_nonneg (K := K) n)
    rw [Int.natAbs_natCast, Ring.intCast_natCast]; grind
  · obtain ⟨n, hn⟩ := Int.eq_ofNat_of_zero_le (show 0 ≤ -d by omega)
    obtain rfl : d = -(n : Int) := by omega
    have := OrderedRing.mul_le_mul_of_nonneg_left h.1 (natCast_nonneg (K := K) n)
    rw [Int.natAbs_neg, Int.natAbs_natCast, Ring.intCast_neg, Ring.intCast_natCast]; grind

theorem rest_le (n : Nat) : ∀ (w p q : Nat → Nat) (v : Nat → K), (∀ i < n, -((w i : Nat) : K) ≤ v i ∧ v i ≤ ((w i : Nat) : K)) →
    num v n p q ≤ ((absS n w p q : Nat) : K) := by
  induction n with
  | zero => intro w p q v _; unfold num; simp only [ks, absS]; rw [Semiring.natCast_zero]; exact Std.IsPreorder.le_refl _
  | succ n ih =>
    intro w p q v hv
    have h1 := ih (fun i => w (i + 1)) (fun i => p (i + 1)) (fun i => q (i + 1)) (fun i => v (i + 1)) (fun i hi => hv (i + 1) (by omega))
    have h2 := abs_le (w 0) ((p 0 : Int) - (q 0 : Int)) (v 0) (hv 0 (by omega))
    rw [Ring.intCast_sub, Ring.intCast_natCast, Ring.intCast_natCast, show ((p 0 : Int) - (q 0 : Int)).natAbs = (p 0 - q 0) + (q 0 - p 0) by omega] at h2
    unfold num at h1 ⊢
    simp only [ks, absS]
    rw [Semiring.natCast_add (w 0 * _), Semiring.natCast_mul]; grind

/-- the value of class `i` lies between `-cw i` and `cw i` -/
theorem cv_bound {tab nc i : Nat} : -((cw tab nc i : Nat) : K) ≤ cv S tab nc i ∧ cv S tab nc i ≤ ((cw tab nc i : Nat) : K) := by
  have h := S.wb_abs (onP st ((dcl (tfld tab nc i)).map dc))
  have l : (onP st ((dcl (tfld tab nc i)).map dc)).length = Nat.mod (tfld tab nc i) 8 := by
    simp only [onP, List.length_map]; unfold dcl; exact dpl_length _ _
  rw [l] at h
  exact h

theorem pos_cancel {lam : Nat} (hl : 1 ≤ lam) {z : K} (h : 0 ≤ ((lam : Nat) : K) * z) : 0 ≤ z := by
  have hp : (0 : K) < ((lam : Nat) : K) := by
    have h1 := natCast_nonneg (K := K) (lam - 1)
    have h2 : ((lam - 1 + 1 : Nat) : K) = ((lam - 1 : Nat) : K) + 1 := Semiring.natCast_succ _
    rw [show lam - 1 + 1 = lam by omega] at h2
    have h3 : (0 : K) < 1 := OrderedRing.zero_lt_one
    grind
  by_cases hz : 0 ≤ z
  · exact hz
  · have hz' : z < 0 := by grind
    have := OrderedRing.mul_lt_mul_of_pos_left hz' hp
    grind

theorem final_sound {tab nc lam nu de P N T : Nat} {a : K} (h4 : 4 ≤ nc) (hl : 1 ≤ lam) (hA : Acc S tab nc P N T a) (ha : 0 ≤ a)
    (hf : final tab nc lam nu de P N T = true) (v0 : cv S tab nc 0 = 8) (v1 : cv S tab nc 1 = 8) :
    0 ≤ 2 * ((nu : Nat) : K) + ((de : Nat) : K) * (cv S tab nc 3 - cv S tab nc 2) := by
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
  have h3 : (de : Int) * (8 * ((p 0 : Int) - (q 0 : Int)) + 8 * ((p 1 : Int) - (q 1 : Int))
      + ((cw tab (m + 4) 2 * ((p 2 : Int) - (q 2 : Int) + (lam : Int)).natAbs + cw tab (m + 4) 3 * ((p 3 : Int) - (q 3 : Int) - (lam : Int)).natAbs
        + absS m (fun i => cw tab (m + 4) (i + 4)) (fun i => p (i + 4)) (fun i => q (i + 4)) : Nat) : Int))
      ≤ ((2 * lam * nu : Nat) : Int) := (Int.ble'_eq_true _ _).mp h2
  have r := rest_le m (fun i => cw tab (m + 4) (i + 4)) (fun i => p (i + 4)) (fun i => q (i + 4)) (fun i => cv S tab (m + 4) (i + 4)) (fun i _ => cv_bound S)
  have r2 := abs_le (cw tab (m + 4) 2) ((p 2 : Int) - (q 2 : Int) + (lam : Int)) (cv S tab (m + 4) 2) (cv_bound S)
  have r3 := abs_le (cw tab (m + 4) 3) ((p 3 : Int) - (q 3 : Int) - (lam : Int)) (cv S tab (m + 4) 3) (cv_bound S)
  have hv' : a = (((p 0 : Nat) : K) - ((q 0 : Nat) : K)) * 8 + ((((p 1 : Nat) : K) - ((q 1 : Nat) : K)) * 8 + ((((p 2 : Nat) : K) - ((q 2 : Nat) : K)) * cv S tab (m + 4) 2
      + ((((p 3 : Nat) : K) - ((q 3 : Nat) : K)) * cv S tab (m + 4) 3 + num (fun i => cv S tab (m + 4) (i + 4)) m (fun i => p (i + 4)) (fun i => q (i + 4))))) := by
    have e : a = (((p 0 : Nat) : K) - ((q 0 : Nat) : K)) * cv S tab (m + 4) 0 + ((((p 1 : Nat) : K) - ((q 1 : Nat) : K)) * cv S tab (m + 4) 1
        + ((((p 2 : Nat) : K) - ((q 2 : Nat) : K)) * cv S tab (m + 4) 2 + ((((p 3 : Nat) : K) - ((q 3 : Nat) : K)) * cv S tab (m + 4) 3
        + num (fun i => cv S tab (m + 4) (i + 4)) m (fun i => p (i + 4)) (fun i => q (i + 4))))) := by rw [hv]; rfl
    rwa [v0, v1] at e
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
  simp only [Ring.intCast_mul, Ring.intCast_add, Ring.intCast_sub, Ring.intCast_natCast, Semiring.natCast_mul, Semiring.natCast_add, n8] at h4 r2 r3
  rw [show ((2 : Nat) : K) = 2 from (Semiring.ofNat_eq_natCast 2).symm] at h4
  have key : 0 ≤ (8 * (((p 0 : Nat) : K) - ((q 0 : Nat) : K)) + 8 * (((p 1 : Nat) : K) - ((q 1 : Nat) : K))
      + (((w2 : Nat) : K) * ((a2 : Nat) : K) + ((w3 : Nat) : K) * ((a3 : Nat) : K) + ((a4 : Nat) : K))) + ((lam : Nat) : K) * (c3 - c2) := by grind
  have k2 := OrderedRing.mul_nonneg (natCast_nonneg (K := K) de) key
  apply pos_cancel hl
  grind
end

end Hubbard
