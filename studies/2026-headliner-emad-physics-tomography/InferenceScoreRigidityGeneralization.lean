import Mathlib

/-!
Complete fibres of quadratic scores for a weighted finite alphabet.
Status: uncompiled_source. Target: Lean 4.34.1 with matching Mathlib.
-/
namespace InferenceScoreRigidity
noncomputable section

abbrev V (n : ℕ) := Fin n → ℝ
variable {n m k : ℕ}

def total (x : V n) : ℝ := ∑ i, x i
def dot (x y : V n) : ℝ := ∑ i, x i * y i
def flat (n : ℕ) (a : ℝ) : V n := fun _ => a
def axis (i : Fin n) : V n := fun j => if j = i then 1 else 0

theorem total_add (x y : V n) : total (x + y) = total x + total y := by
  simp [total, Finset.sum_add_distrib]

theorem total_scale (a : ℝ) (x : V n) : total (a • x) = a * total x := by
  simp [total, Finset.mul_sum]

theorem total_flat (a : ℝ) : total (flat n a) = (n : ℝ) * a := by
  simp [total, flat]

theorem dot_plus (x y z : V n) : dot (x + y) z = dot x z + dot y z := by
  simp [dot, add_mul, Finset.sum_add_distrib]

theorem dot_minus (x y z : V n) : dot (x - y) z = dot x z - dot y z := by
  simp [dot, sub_mul, Finset.sum_sub_distrib]

theorem dot_diff (x y z : V n) : dot x (y - z) = dot x y - dot x z := by
  simp [dot, mul_sub, Finset.sum_sub_distrib]

theorem dot_axis (i : Fin n) (x : V n) : dot (axis i) x = x i := by
  simp [dot, axis, ite_mul]

theorem dot_flat (x : V n) (t : ℝ) : dot x (flat n t) = total x * t := by
  simp [dot, flat, total, Finset.sum_mul]

/-- The rows are probes. Weights may have mixed signs. -/
def gram (A : Fin m → V n) (w : V m) : V n →ₗ[ℝ] V n where
  toFun x i := ∑ r, w r * dot (A r) x * A r i
  map_add' x y := by
    funext i
    simp [dot, mul_add, add_mul, Finset.sum_add_distrib]
  map_smul' a x := by
    funext i
    change (∑ r, w r * dot (A r) (a • x) * A r i) =
      a * ∑ r, w r * dot (A r) x * A r i
    have h (z : V n) : dot z (a • x) = a * dot z x := by
      simp only [dot, Pi.smul_apply, smul_eq_mul, Finset.mul_sum]
      exact Finset.sum_congr rfl fun i _ => by ring
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro r _
    rw [h]
    ring

theorem gram_form (A : Fin m → V n) (w : V m) (x y : V n) :
    dot x (gram A w y) = ∑ r, w r * dot (A r) x * dot (A r) y := by
  change (∑ i, x i * ∑ r, w r * dot (A r) y * A r i) = _
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro r _
  have h : dot (A r) x = ∑ i, A r i * x i := rfl
  rw [h, Finset.mul_sum, Finset.sum_mul]
  exact Finset.sum_congr rfl fun i _ => by ring

def SymmetricGram (G : V n →ₗ[ℝ] V n) : Prop := ∀ x y, dot x (G y) = dot y (G x)

theorem gram_symm (A : Fin m → V n) (w : V m) : SymmetricGram (gram A w) := by
  intro x y
  rw [gram_form, gram_form]
  exact Finset.sum_congr rfl fun r _ => by ring

def profile (G : V n →ₗ[ℝ] V n) (c : ℝ) (x : V n) : V n := fun i =>
  let z := x + flat n c - axis i
  dot z (G z)

def Complete (G : V n →ₗ[ℝ] V n) (c : ℝ) (T : V n →ₗ[ℝ] V n) : Prop :=
  ∀ x y, profile G c y = profile G c x ↔ y = x ∨ y = T x

variable {G : V n →ₗ[ℝ] V n}

theorem secant (hs : SymmetricGram G) (c : ℝ) (x y : V n) (i : Fin n) :
    profile G c y i - profile G c x i =
      dot (y + x + flat n c + flat n c) (G (y - x)) - 2 * G (y - x) i := by
  have pol (u v : V n) : dot u (G u) - dot v (G v) = dot (u + v) (G (u - v)) := by
    rw [map_sub, dot_plus, dot_diff, dot_diff, hs u v]
    ring
  simp only [profile]
  rw [pol, show y + flat n c - axis i - (x + flat n c - axis i) = y - x by abel,
    show y + flat n c - axis i + (x + flat n c - axis i) =
      y + x + flat n c + flat n c - axis i - axis i by abel,
    dot_minus, dot_minus, dot_axis]
  ring

/-- A common fibre reduces to a scalar equation even for singular G. -/
theorem collision (hs : SymmetricGram G) (c : ℝ) (x y : V n) :
    profile G c y = profile G c x ↔
      ∃ t : ℝ, G (y - x) = flat n t ∧
        t * (total y + total x + 2 * ((n : ℝ) * c - 1)) = 0 := by
  let z := y + x + flat n c + flat n c
  constructor
  · intro h
    let t := dot z (G (y - x)) / 2
    have e : G (y - x) = flat n t := by
      funext i
      have a := secant hs c x y i
      rw [h] at a
      change G (y - x) i = dot (y + x + flat n c + flat n c) (G (y - x)) / 2
      linarith
    refine ⟨t, e, ?_⟩
    have b : 2 * t = dot z (G (y - x)) := by unfold t; ring
    rw [e, dot_flat] at b
    simp only [z, total_add, total_flat] at b
    linarith
  · rintro ⟨t, e, b⟩
    funext i
    have a := secant hs c x y i
    rw [e, dot_flat, total_add, total_add, total_add, total_flat] at a
    change profile G c y i - profile G c x i =
      (total y + total x + (n : ℝ) * c + n * c) * t - 2 * t at a
    linarith

def reflection (v : V n) : V n →ₗ[ℝ] V n where
  toFun x := x + (-2 * total x / total v) • v
  map_add' x y := by
    rw [total_add]
    funext i
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
    ring
  map_smul' a x := by
    change a • x + (-2 * total (a • x) / total v) • v =
      a • (x + (-2 * total x / total v) • v)
    rw [total_scale]
    funext i
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
    ring

theorem direction (v : V n) (hv : G v = flat n 1) (x : V n) (t : ℝ) :
    G (x + t • v - x) = flat n t := by
  rw [show x + t • v - x = t • v by abel, map_smul, hv]
  funext i
  simp [flat]

theorem complete_reflection (hs : SymmetricGram G) (c : ℝ) (hc : (n : ℝ) * c = 1)
    (hi : Function.Injective G) (v : V n) (hv : G v = flat n 1) (hn : total v ≠ 0) :
    Complete G c (reflection v) := by
  intro x y
  rw [collision hs]
  constructor
  · rintro ⟨t, e, b⟩
    have hy : y = x + t • v := by
      have u := hi (e.trans (direction v hv x t).symm)
      simpa only [sub_add_cancel] using congrArg (fun z => z + x) u
    rw [hy, total_add, total_scale, hc] at b
    rcases mul_eq_zero.mp b with h | h
    · left
      simpa [h] using hy
    · right
      have et : t = -2 * total x / total v := (eq_div_iff hn).mpr (by linarith)
      rw [et] at hy
      exact hy
  · rintro (rfl | rfl)
    · refine ⟨0, ?_, by ring⟩
      simp only [sub_self, map_zero]
      rfl
    · let t := -2 * total x / total v
      refine ⟨t, direction v hv x t, ?_⟩
      change t * (total (x + t • v) + total x + 2 * ((n : ℝ) * c - 1)) = 0
      have ht : t * total v = -2 * total x := div_mul_cancel₀ _ hn
      rw [total_add, total_scale, ht, hc]
      ring

theorem necessary (hs : SymmetricGram G) (i : Fin n) (c : ℝ)
    (T : V n →ₗ[ℝ] V n) (h : Complete G c T) :
    Function.Injective G ∧ (∃ v, G v = flat n 1 ∧ total v ≠ 0) ∧ (n : ℝ) * c = 1 := by
  have origin (y : V n) (e : profile G c y = profile G c 0) : y = 0 := by
    simpa using (h 0 y).mp e
  have hi : Function.Injective G := by
    intro x y e
    apply sub_eq_zero.mp
    apply origin
    apply (collision hs c _ _).mpr
    refine ⟨0, ?_, by ring⟩
    simp only [sub_zero, map_sub, e, sub_self]
    rfl
  have onto : Function.Surjective G := LinearMap.injective_iff_surjective.mp hi
  obtain ⟨v, hv⟩ := onto (flat n 1)
  have vn : v ≠ 0 := by
    intro z
    rw [z, map_zero] at hv
    have bad := congrFun hv i
    change (0 : ℝ) = 1 at bad
    exact zero_ne_one bad
  have hn : total v ≠ 0 := by
    intro hz
    let x := axis i - flat n c
    have hx : total x = 1 - (n : ℝ) * c := by
      simp [x, total, axis, flat, Finset.sum_sub_distrib]
    have other (t : ℝ) (ht : t ≠ 0) : x + t • v = T x := by
      have he : profile G c (x + t • v) = profile G c x := by
        apply (collision hs c _ _).mpr
        refine ⟨t, direction v hv x t, ?_⟩
        rw [total_add, total_scale, hx, hz]
        ring
      apply ((h x _).mp he).resolve_left
      intro e
      exact (smul_ne_zero ht vn) (add_left_cancel (e.trans (add_zero x).symm))
    have e := (other 1 one_ne_zero).trans (other 2 (by norm_num)).symm
    rw [one_smul, two_smul] at e
    have eq : v = v + v := add_left_cancel e
    exact vn (add_left_cancel ((add_zero v).trans eq)).symm
  refine ⟨hi, ⟨v, hv, hn⟩, ?_⟩
  let t := -(2 * ((n : ℝ) * c - 1)) / total v
  have ht : t * total v = -(2 * ((n : ℝ) * c - 1)) := div_mul_cancel₀ _ hn
  have e : (0 : V n) + t • v = 0 := by
    apply origin
    apply (collision hs c _ _).mpr
    refine ⟨t, direction v hv 0 t, ?_⟩
    rw [total_add, total_scale, ht, show total (0 : V n) = 0 by simp [total]]
    ring
  have a := congrArg total e
  rw [total_add, total_scale, ht] at a
  linarith

/-- Classification for arbitrary k-valued observations with real row weights. -/
theorem weighted_iff (d : ℕ) (code : Fin k → ℝ) (rows : Fin m → Fin (d + 3) → Fin k)
    (w : V m) (c : ℝ) :
    let M := gram (fun r j => code (rows r j)) w
    (∃ T, Complete M c T) ↔
      Function.Injective M ∧ (∃ v, M v = flat (d + 3) 1 ∧ total v ≠ 0) ∧
      c = 1 / ((d + 3 : ℕ) : ℝ) := by
  let A : Fin m → V (d + 3) := fun r j => code (rows r j)
  have hs := gram_symm A w
  have hn : ((d + 3 : ℕ) : ℝ) ≠ 0 := by positivity
  constructor
  · rintro ⟨T, h⟩
    obtain ⟨hi, hv, hc⟩ := necessary hs 0 c T h
    exact ⟨hi, hv, (eq_div_iff hn).mpr ((mul_comm _ _).trans hc)⟩
  · rintro ⟨hi, ⟨v, hv, nz⟩, hc⟩
    exact ⟨reflection v, complete_reflection hs c
      ((mul_comm _ _).trans ((eq_div_iff hn).mp hc)) hi v hv nz⟩

end
end InferenceScoreRigidity
