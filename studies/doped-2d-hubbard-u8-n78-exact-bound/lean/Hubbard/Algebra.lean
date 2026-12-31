import Init

/-!
# Spin-summed operators in a CAR algebra over the square lattice

`A` is any ring with an involution `star` containing annihilators `c i s` (`i` a site of `ℤ²`, `s` a spin) that satisfy
the canonical anticommutation relations.  For a list `D` of pairs `(i, j)` of sites

  `E D = ∑_{spins} c†_{i₁ s₁} ⋯ c†_{iₚ sₚ} c_{jₚ sₚ} ⋯ c_{j₁ s₁}`.

Everything here is derived from the relations; only `Init` is imported.
-/

namespace Hubbard
open Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast

abbrev Site := Int × Int

/-! ## Finite sums over lists -/
section Sum
variable {R : Type} [Ring R]

/-- `∑_{x ∈ l} f x` -/
def lsum {ι : Type} (l : List ι) (f : ι → R) : R := l.foldr (fun x a => f x + a) 0

@[simp] theorem lsum_nil {ι : Type} (f : ι → R) : lsum [] f = 0 := rfl
@[simp] theorem lsum_cons {ι : Type} (x : ι) (l : List ι) (f : ι → R) : lsum (x :: l) f = f x + lsum l f := rfl

theorem lsum_append {ι : Type} (l m : List ι) (f : ι → R) : lsum (l ++ m) f = lsum l f + lsum m f := by
  induction l with
  | nil => simp; grind
  | cons x l ih => simp [ih]; grind

theorem lsum_map {ι κ : Type} (l : List ι) (g : ι → κ) (f : κ → R) : lsum (l.map g) f = lsum l (fun x => f (g x)) := by
  induction l with
  | nil => rfl
  | cons x l ih => simp [ih]

theorem lsum_congr {ι : Type} {l : List ι} {f g : ι → R} (h : ∀ x ∈ l, f x = g x) : lsum l f = lsum l g := by
  induction l with
  | nil => rfl
  | cons x l ih => simp [h x (by simp), ih (fun y hy => h y (by simp [hy]))]

theorem lsum_flatMap {ι κ : Type} (l : List ι) (g : ι → List κ) (f : κ → R) :
    lsum (l.flatMap g) f = lsum l (fun x => lsum (g x) f) := by
  induction l with
  | nil => rfl
  | cons x l ih => simp [List.flatMap_cons, lsum_append, ih]

theorem lsum_add {ι : Type} (l : List ι) (f g : ι → R) : lsum l (fun x => f x + g x) = lsum l f + lsum l g := by
  induction l with
  | nil => simp; grind
  | cons x l ih => simp [ih]; grind

theorem lsum_zero {ι : Type} (l : List ι) : lsum l (fun _ => (0 : R)) = 0 := by
  induction l with
  | nil => rfl
  | cons x l ih => simp [ih]; grind

theorem lsum_mul_left {ι : Type} (l : List ι) (f : ι → R) (a : R) : lsum l (fun x => a * f x) = a * lsum l f := by
  induction l with
  | nil => simp; grind
  | cons x l ih => simp [ih]; grind

theorem lsum_mul_right {ι : Type} (l : List ι) (f : ι → R) (a : R) : lsum l (fun x => f x * a) = lsum l f * a := by
  induction l with
  | nil => simp; grind
  | cons x l ih => simp [ih]; grind

theorem lsum_swap {ι κ : Type} (l : List ι) (m : List κ) (f : ι → κ → R) :
    lsum l (fun x => lsum m (f x)) = lsum m (fun y => lsum l (fun x => f x y)) := by
  induction l with
  | nil => simp [lsum_zero]
  | cons x l ih => simp [ih, lsum_add]

theorem lsum_perm {ι : Type} {l m : List ι} (h : l.Perm m) (f : ι → R) : lsum l f = lsum m f := by
  induction h with
  | nil => rfl
  | cons x _ ih => simp [ih]
  | swap x y l => simp; grind
  | trans _ _ h1 h2 => exact h1.trans h2

end Sum

/-! ## The algebra -/

/-- A ring with involution and fermion annihilators obeying the canonical anticommutation relations. -/
structure CAR (A : Type) [Ring A] where
  star : A → A
  star_star : ∀ x, star (star x) = x
  star_add : ∀ x y, star (x + y) = star x + star y
  star_mul : ∀ x y, star (x * y) = star y * star x
  c : Site → Bool → A
  cc : ∀ i j s t, c i s * c j t + c j t * c i s = 0
  cd : ∀ i j s t, c i s * star (c j t) + star (c j t) * c i s = if i = j ∧ s = t then 1 else 0

/-- Reversal of all pairs. -/
def rev {τ : Type} (D : List (τ × τ)) : List (τ × τ) := D.map (fun p => (p.2, p.1))

namespace CAR
variable {A : Type} [Ring A] (M : CAR A)

theorem star_zero : M.star 0 = 0 := by
  have h := M.star_add 0 0
  have e : (0 : A) + 0 = 0 := by grind
  rw [e] at h
  grind

theorem star_one : M.star 1 = 1 := by
  have h := M.star_mul (M.star 1) 1
  rw [M.star_star] at h
  have e : M.star 1 * 1 = M.star 1 := by grind
  rw [e, M.star_star] at h
  grind

theorem star_lsum {ι : Type} (l : List ι) (f : ι → A) : M.star (lsum l f) = lsum l (fun x => M.star (f x)) := by
  induction l with
  | nil => exact M.star_zero
  | cons x l ih => simp [M.star_add, ih]

theorem dd (i j : Site) (s t : Bool) : M.star (M.c i s) * M.star (M.c j t) = -(M.star (M.c j t) * M.star (M.c i s)) := by
  have h := congrArg M.star (M.cc i j s t)
  rw [M.star_add, M.star_mul, M.star_mul, M.star_zero] at h
  grind

theorem cc' (i j : Site) (s t : Bool) : M.c i s * M.c j t = -(M.c j t * M.c i s) := by
  have h := M.cc i j s t
  grind

/-- one spin component of `phi` -/
def ph (i j : Site) (s : Bool) (X : A) : A := M.star (M.c i s) * X * M.c j s

/-- `phi i j X = ∑_s c†_{i s} X c_{j s}` -/
def phi (i j : Site) (X : A) : A := M.ph i j false X + M.ph i j true X

/-- The spin-summed normal ordered operator of a list of pairs. -/
def E : List (Site × Site) → A
  | [] => 1
  | p :: D => M.phi p.1 p.2 (E D)

theorem ph_comm (i j k l : Site) (s t : Bool) (X : A) : M.ph i j s (M.ph k l t X) = M.ph k l t (M.ph i j s X) := by
  unfold ph
  have h1 := M.dd i k s t
  have h2 := M.cc' l j t s
  calc M.star (M.c i s) * (M.star (M.c k t) * X * M.c l t) * M.c j s
      = (M.star (M.c i s) * M.star (M.c k t)) * X * (M.c l t * M.c j s) := by grind
    _ = _ := by rw [h1, h2]; grind

theorem ph_add (i j : Site) (s : Bool) (X Y : A) : M.ph i j s (X + Y) = M.ph i j s X + M.ph i j s Y := by unfold ph; grind

theorem phi_add (i j : Site) (X Y : A) : M.phi i j (X + Y) = M.phi i j X + M.phi i j Y := by
  unfold phi; rw [ph_add, ph_add]; grind

theorem phi_zero (i j : Site) : M.phi i j 0 = 0 := by unfold phi ph; grind

theorem phi_lsum {ι : Type} (i j : Site) (l : List ι) (f : ι → A) :
    M.phi i j (lsum l f) = lsum l (fun x => M.phi i j (f x)) := by
  induction l with
  | nil => exact M.phi_zero i j
  | cons x l ih => simp [phi_add, ih]

theorem phi_comm (i j k l : Site) (X : A) : M.phi i j (M.phi k l X) = M.phi k l (M.phi i j X) := by
  unfold phi
  simp only [ph_add]
  rw [M.ph_comm i j k l false false, M.ph_comm i j k l false true, M.ph_comm i j k l true false, M.ph_comm i j k l true true]
  grind

theorem E_perm {D D' : List (Site × Site)} (h : D.Perm D') : M.E D = M.E D' := by
  induction h with
  | nil => rfl
  | cons x _ ih => simp [E, ih]
  | swap x y l => simp only [E]; exact M.phi_comm _ _ _ _ _
  | trans _ _ h1 h2 => exact h1.trans h2

theorem star_phi (i j : Site) (X : A) : M.star (M.phi i j X) = M.phi j i (M.star X) := by
  unfold phi ph
  rw [M.star_add, M.star_mul, M.star_mul, M.star_mul, M.star_mul, M.star_star, M.star_star]; grind

theorem star_E (D : List (Site × Site)) : M.star (M.E D) = M.E (rev D) := by
  induction D with
  | nil => exact M.star_one
  | cons p D ih => simp only [E, star_phi, ih, rev, List.map_cons]

end CAR

/-! ## The product rule -/

/-- All ways to contract an annihilator at `j` with the first site of a pair of `D`:
the remaining list and the new partner site. -/
def contr {τ : Type} (eq : τ → τ → Bool) (j : τ) : List (τ × τ) → List (List (τ × τ) × τ)
  | [] => []
  | p :: D => (if eq j p.1 then [(D, p.2)] else []) ++ (contr eq j D).map (fun r => (p :: r.1, r.2))

/-- Lists whose operators sum to the product `E D * E D'`. -/
def mul {τ : Type} (eq : τ → τ → Bool) : List (τ × τ) → List (τ × τ) → List (List (τ × τ))
  | [], D' => [D']
  | p :: D, D' => (mul eq D D').map (p :: ·) ++ (contr eq p.2 D').flatMap (fun r => (mul eq D r.1).map ((p.1, r.2) :: ·))

/-- Equality test on sites. -/
def seq (i j : Site) : Bool := decide (i = j)

namespace CAR
variable {A : Type} [Ring A] (M : CAR A)

theorem c_phi (j k l : Site) (s : Bool) (X : A) :
    M.c j s * M.phi k l X = (if seq j k then X * M.c l s else 0)
      - (M.star (M.c k false) * (M.c j s * X) * M.c l false + M.star (M.c k true) * (M.c j s * X) * M.c l true) := by
  have h1 := M.cd j k s false
  have h2 := M.cd j k s true
  unfold phi ph
  have e : M.c j s * (M.star (M.c k false) * X * M.c l false + M.star (M.c k true) * X * M.c l true)
      = (M.c j s * M.star (M.c k false)) * X * M.c l false + (M.c j s * M.star (M.c k true)) * X * M.c l true := by grind
  have f1 : M.c j s * M.star (M.c k false) = (if j = k ∧ s = false then 1 else 0) - M.star (M.c k false) * M.c j s := by grind
  have f2 : M.c j s * M.star (M.c k true) = (if j = k ∧ s = true then 1 else 0) - M.star (M.c k true) * M.c j s := by grind
  rw [e, f1, f2]
  unfold seq
  by_cases hjk : j = k
  · cases s
    · simp [hjk]; grind
    · simp [hjk]; grind
  · simp [hjk]; grind

theorem c_E (j : Site) (s : Bool) (D : List (Site × Site)) :
    M.c j s * M.E D = M.E D * M.c j s + lsum (contr seq j D) (fun r => M.E r.1 * M.c r.2 s) := by
  induction D with
  | nil => simp only [E, contr, lsum_nil]; grind
  | cons p D ih =>
    simp only [E, contr, lsum_append, lsum_map]
    rw [c_phi, ih]
    have split : ∀ (Z : A), M.star (M.c p.1 false) * (M.E D * M.c j s + Z) * M.c p.2 false
          + M.star (M.c p.1 true) * (M.E D * M.c j s + Z) * M.c p.2 true
        = -(M.phi p.1 p.2 (M.E D) * M.c j s) + (M.ph p.1 p.2 false Z + M.ph p.1 p.2 true Z) := by
      intro Z
      have a1 := M.cc' j p.2 s false
      have a2 := M.cc' j p.2 s true
      unfold phi ph
      calc _ = M.star (M.c p.1 false) * M.E D * (M.c j s * M.c p.2 false) + M.star (M.c p.1 true) * M.E D * (M.c j s * M.c p.2 true)
              + (M.star (M.c p.1 false) * Z * M.c p.2 false + M.star (M.c p.1 true) * Z * M.c p.2 true) := by grind
        _ = _ := by rw [a1, a2]; grind
    rw [split]
    have inner : M.ph p.1 p.2 false (lsum (contr seq j D) (fun r => M.E r.1 * M.c r.2 s))
          + M.ph p.1 p.2 true (lsum (contr seq j D) (fun r => M.E r.1 * M.c r.2 s))
        = -(lsum (contr seq j D) (fun r => M.phi p.1 p.2 (M.E r.1) * M.c r.2 s)) := by
      have := M.phi_lsum p.1 p.2 (contr seq j D) (fun r => M.E r.1 * M.c r.2 s)
      unfold phi at this
      rw [this]
      have neg : -(lsum (contr seq j D) (fun r => (M.ph p.1 p.2 false (M.E r.1) + M.ph p.1 p.2 true (M.E r.1)) * M.c r.2 s))
          = lsum (contr seq j D) (fun r => (-1) * ((M.ph p.1 p.2 false (M.E r.1) + M.ph p.1 p.2 true (M.E r.1)) * M.c r.2 s)) := by
        rw [lsum_mul_left]; grind
      rw [show (fun r : List (Site × Site) × Site => M.phi p.1 p.2 (M.E r.1) * M.c r.2 s)
          = (fun r => (M.ph p.1 p.2 false (M.E r.1) + M.ph p.1 p.2 true (M.E r.1)) * M.c r.2 s) from rfl, neg]
      apply lsum_congr
      intro r _
      have a1 := M.cc' r.2 p.2 s false
      have a2 := M.cc' r.2 p.2 s true
      unfold ph
      calc _ = M.star (M.c p.1 false) * M.E r.1 * (M.c r.2 s * M.c p.2 false) + M.star (M.c p.1 true) * M.E r.1 * (M.c r.2 s * M.c p.2 true) := by grind
        _ = _ := by rw [a1, a2]; grind
    rw [inner]
    by_cases h : seq j p.1
    · simp [h]; grind
    · simp [h]; grind

theorem phi_mul (i j : Site) (X : A) (D : List (Site × Site)) :
    M.phi i j X * M.E D = M.phi i j (X * M.E D) + lsum (contr seq j D) (fun r => M.phi i r.2 (X * M.E r.1)) := by
  have e : M.phi i j X * M.E D = M.star (M.c i false) * X * (M.c j false * M.E D) + M.star (M.c i true) * X * (M.c j true * M.E D) := by
    unfold phi ph; grind
  rw [e, c_E, c_E]
  have h : lsum (contr seq j D) (fun r => M.phi i r.2 (X * M.E r.1))
      = M.star (M.c i false) * X * lsum (contr seq j D) (fun r => M.E r.1 * M.c r.2 false)
        + M.star (M.c i true) * X * lsum (contr seq j D) (fun r => M.E r.1 * M.c r.2 true) := by
    rw [← lsum_mul_left, ← lsum_mul_left, ← lsum_add]
    apply lsum_congr; intro r _; unfold phi ph; grind
  rw [h]; unfold phi ph; grind

/-- **Product rule** for spin-summed operators. -/
theorem E_mul (D D' : List (Site × Site)) : M.E D * M.E D' = lsum (mul seq D D') M.E := by
  induction D generalizing D' with
  | nil => simp only [E, mul, lsum_cons, lsum_nil]; grind
  | cons p D ih =>
    simp only [E, mul, lsum_append, lsum_map, lsum_flatMap]
    rw [phi_mul, ih, phi_lsum]
    congr 1
    apply lsum_congr; intro r _
    rw [ih, phi_lsum]

/-! ## The Pauli identity: symmetrising over three annihilation sites gives zero -/

theorem three (x y z : Site) (s t u : Bool) :
    M.c z u * M.c y t * M.c x s + M.c y u * M.c z t * M.c x s + M.c z u * M.c x t * M.c y s
      + M.c x u * M.c z t * M.c y s + M.c y u * M.c x t * M.c z s + M.c x u * M.c y t * M.c z s = 0 := by
  by_cases h1 : s = t
  · subst h1
    have a := M.cc y x s s; have b := M.cc z x s s; have d := M.cc z y s s
    have e : ∀ p q r : A, q * r + r * q = 0 → p * q * r + p * r * q = 0 := by
      intro p q r h; have : p * q * r + p * r * q = p * (q * r + r * q) := by grind
      rw [this, h]; grind
    have a' := e (M.c z u) _ _ a; have b' := e (M.c y u) _ _ b; have d' := e (M.c x u) _ _ d
    grind
  · by_cases h2 : t = u
    · subst h2
      have a := M.cc z y t t; have b := M.cc z x t t; have d := M.cc y x t t
      have e : ∀ p q r : A, q * r + r * q = 0 → q * r * p + r * q * p = 0 := by
        intro p q r h; have : q * r * p + r * q * p = (q * r + r * q) * p := by grind
        rw [this, h]; grind
      have a' := e (M.c x s) _ _ a; have b' := e (M.c y s) _ _ b; have d' := e (M.c z s) _ _ d
      grind
    · have h3 : u = s := by cases s <;> cases t <;> cases u <;> simp_all
      subst h3
      have k : ∀ p q r : Site, M.c p u * M.c q t * M.c r u + M.c r u * M.c q t * M.c p u = 0 := by
        intro p q r
        have a := M.cc' q r t u; have b := M.cc' q p t u; have d := M.cc p r u u
        calc _ = M.c p u * (M.c q t * M.c r u) + M.c r u * (M.c q t * M.c p u) := by grind
          _ = -((M.c p u * M.c r u + M.c r u * M.c p u) * M.c q t) := by rw [a, b]; grind
          _ = 0 := by rw [d]; grind
      have a := k z y x; have b := k y z x; have d := k z x y
      grind

theorem pauli (i j k x y z : Site) (X : A) :
    M.phi i x (M.phi j y (M.phi k z X)) + M.phi i x (M.phi j z (M.phi k y X)) + M.phi i y (M.phi j x (M.phi k z X))
      + M.phi i y (M.phi j z (M.phi k x X)) + M.phi i z (M.phi j x (M.phi k y X)) + M.phi i z (M.phi j y (M.phi k x X)) = 0 := by
  have term : ∀ s t u : Bool,
      M.ph i x s (M.ph j y t (M.ph k z u X)) + M.ph i x s (M.ph j z t (M.ph k y u X)) + M.ph i y s (M.ph j x t (M.ph k z u X))
        + M.ph i y s (M.ph j z t (M.ph k x u X)) + M.ph i z s (M.ph j x t (M.ph k y u X)) + M.ph i z s (M.ph j y t (M.ph k x u X)) = 0 := by
    intro s t u
    have h := M.three x y z s t u
    unfold ph
    calc _ = M.star (M.c i s) * M.star (M.c j t) * M.star (M.c k u) * X *
          (M.c z u * M.c y t * M.c x s + M.c y u * M.c z t * M.c x s + M.c z u * M.c x t * M.c y s
            + M.c x u * M.c z t * M.c y s + M.c y u * M.c x t * M.c z s + M.c x u * M.c y t * M.c z s) := by grind
      _ = 0 := by rw [h]; grind
  unfold phi
  simp only [ph_add]
  have := term false false false; have := term false false true; have := term false true false; have := term false true true
  have := term true false false; have := term true false true; have := term true true false; have := term true true true
  grind

end CAR
end Hubbard
