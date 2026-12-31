import Hubbard.Algebra

/-!
# Translation-invariant states, the average over the point group, and positivity

`K` is any ordered commutative ring, for instance the real numbers.  A `State` is the real part of a state on the CAR
algebra.  `wb` averages (sums) it over the eight lattice symmetries of the square; nothing is assumed about the
behaviour of the state itself under these symmetries or under spin rotations.
-/

namespace Hubbard
open Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast
set_option linter.unusedSectionVars false

section Order
variable {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K] [OrderedRing K]

theorem lsum_nonneg {ι : Type} {l : List ι} {f : ι → K} (h : ∀ x ∈ l, 0 ≤ f x) : 0 ≤ lsum l f := by
  induction l with
  | nil => simp
  | cons x l ih =>
    have h1 := h x (by simp)
    have h2 := ih (fun y hy => h y (by simp [hy]))
    simp; grind

theorem intCast_nonneg {n : Int} (h : 0 ≤ n) : (0 : K) ≤ (n : K) := OrderedRing.nonneg_intCast_of_nonneg (R := K) n h

theorem natCast_nonneg (n : Nat) : (0 : K) ≤ (n : K) := by
  have h := intCast_nonneg (K := K) (n := (n : Int)) (by omega)
  rwa [Ring.intCast_natCast] at h
end Order

/-! ## The eight point-group maps -/

/-- rotations `0..3`, reflections `4..7` -/
def act (g : Nat) (s : Site) : Site :=
  match g with
  | 0 => s
  | 1 => (-s.2, s.1)
  | 2 => (-s.1, -s.2)
  | 3 => (s.2, -s.1)
  | 4 => (-s.1, s.2)
  | 5 => (s.1, -s.2)
  | 6 => (s.2, s.1)
  | _ => (-s.2, -s.1)

/-- multiplication table, three bits per entry -/
def mulT (g h : Nat) : Nat := (0x99ba740b9ee2c2d3d650f7497e443de521ab370d1fac688 >>> (3 * (8 * g + h))) % 8

/-- translation -/
def shift (v s : Site) : Site := (s.1 + v.1, s.2 + v.2)

/-- apply a site map to a list of pairs -/
def onP {τ σ : Type} (f : τ → σ) (D : List (τ × τ)) : List (σ × σ) := D.map (fun p => (f p.1, f p.2))

/-- a seed `(D, i, j)`: the operator `E D * c i` or, for the triplet kind, `c†_i (E D) c_j` -/
abbrev Seed (τ : Type) := List (τ × τ) × τ × τ
def onS {τ σ : Type} (f : τ → σ) (x : Seed τ) : Seed σ := (onP f x.1, f x.2.1, f x.2.2)

theorem lt8 {g : Nat} (h : g < 8) : g = 0 ∨ g = 1 ∨ g = 2 ∨ g = 3 ∨ g = 4 ∨ g = 5 ∨ g = 6 ∨ g = 7 := by omega

theorem mulT_lt (g h : Nat) : mulT g h < 8 := by unfold mulT; omega

theorem act_mul {g h : Nat} (hg : g < 8) (hh : h < 8) (s : Site) : act (mulT g h) s = act g (act h s) := by
  rcases lt8 hg with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl <;> rcases lt8 hh with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl <;>
    simp [mulT, act]

theorem act_inj (g : Nat) (s t : Site) : act g s = act g t ↔ s = t := by
  obtain ⟨a, b⟩ := s; obtain ⟨c, d⟩ := t
  unfold act; split <;> simp <;> omega

theorem act_shift (g : Nat) (v s : Site) : act g (shift v s) = shift (act g v) (act g s) := by
  unfold act shift; split <;> simp <;> omega

/-- right translation permutes the group -/
theorem mulT_perm : ∀ g < 8, ((List.range 8).map (fun h => mulT h g)).Perm (List.range 8) := by decide

/-! ## Products are natural under injective site maps -/
section Natural
variable {τ σ : Type} (eq : τ → τ → Bool) (eq' : σ → σ → Bool) (f : τ → σ) (hf : ∀ x y, eq' (f x) (f y) = eq x y)
include hf

theorem contr_map (j : τ) (D : List (τ × τ)) :
    contr eq' (f j) (onP f D) = (contr eq j D).map (fun r => (onP f r.1, f r.2)) := by
  induction D with
  | nil => rfl
  | cons p D ih =>
    simp only [onP] at ih
    simp only [onP, List.map_cons, contr, hf, ih, List.map_append, List.map_map]
    by_cases h : eq j p.1 <;> simp [h, Function.comp_def]

theorem mul_map (D D' : List (τ × τ)) : mul eq' (onP f D) (onP f D') = (mul eq D D').map (onP f) := by
  induction D generalizing D' with
  | nil => rfl
  | cons p D ih =>
    have ih' : ∀ D', mul eq' (List.map (fun p => (f p.1, f p.2)) D) (onP f D') = (mul eq D D').map (onP f) := ih
    have c := contr_map eq eq' f hf p.2 D'
    rw [show onP f (p :: D) = (f p.1, f p.2) :: List.map (fun p => (f p.1, f p.2)) D from rfl]
    simp only [mul, ih', c, List.map_append, List.map_map, List.map_flatMap, List.flatMap_map]
    congr 1
end Natural

theorem rev_onP {τ σ : Type} (f : τ → σ) (D : List (τ × τ)) : rev (onP f D) = onP f (rev D) := by
  simp [rev, onP, Function.comp_def]

/-- The three kinds of operators: `m` is `E D * c r`, `p` its adjoint, `t` the spin-triplet operators
`c†_{i s} (E D) c_{j s'}` with vanishing trace over the spins. -/
inductive Sec where
  | m
  | p
  | t

/-- The three families of products `∑_s op(x)† op(y)`; each is a list of integer coefficients and pair lists. -/
def prod {τ : Type} (eq : τ → τ → Bool) (sec : Sec) (x y : Seed τ) : List (Int × List (τ × τ)) :=
  match sec with
  | .m => (mul eq (rev x.1) y.1).map (fun d => (1, (x.2.1, y.2.1) :: d))
  | .p => (if eq x.2.1 y.2.1 then (mul eq x.1 (rev y.1)).map (fun d => (2, d)) else [])
      ++ (mul eq x.1 [(y.2.1, x.2.1)]).flatMap (fun z => (mul eq z (rev y.1)).map (fun d => (-1, d)))
  | .t => (if eq x.2.1 y.2.1 then (mul eq (rev x.1) y.1).map (fun d => (4, (x.2.2, y.2.2) :: d)) else [])
      ++ ((mul eq (rev x.1) [(y.2.1, x.2.1)]).flatMap (fun z => (mul eq z y.1).map (fun d => (-2, (x.2.2, y.2.2) :: d)))
      ++ (mul eq ((x.2.2, x.2.1) :: rev x.1) ((y.2.1, y.2.2) :: y.1)).map (fun d => (-1, d)))

theorem prod_map {τ σ : Type} (eq : τ → τ → Bool) (eq' : σ → σ → Bool) (f : τ → σ) (hf : ∀ x y, eq' (f x) (f y) = eq x y)
    (sec : Sec) (x y : Seed τ) : prod eq' sec (onS f x) (onS f y) = (prod eq sec x y).map (fun t => (t.1, onP f t.2)) := by
  cases sec
  · simp only [prod, onS, rev_onP]
    rw [mul_map eq eq' f hf]; simp [Function.comp_def, onP]
  · simp only [prod, onS, rev_onP, hf]
    have h1 := mul_map eq eq' f hf x.1 [(y.2.1, x.2.1)]
    rw [show onP f [(y.2.1, x.2.1)] = [(f y.2.1, f x.2.1)] from rfl] at h1
    rw [h1]
    by_cases h : eq x.2.1 y.2.1 <;>
      simp [h, mul_map eq eq' f hf, List.map_flatMap, List.flatMap_map, Function.comp_def]
  · simp only [prod, onS, rev_onP, hf]
    have h1 := mul_map eq eq' f hf (rev x.1) [(y.2.1, x.2.1)]
    rw [show onP f [(y.2.1, x.2.1)] = [(f y.2.1, f x.2.1)] from rfl] at h1
    have h2 := mul_map eq eq' f hf ((x.2.2, x.2.1) :: rev x.1) ((y.2.1, y.2.2) :: y.1)
    rw [show onP f ((x.2.2, x.2.1) :: rev x.1) = (f x.2.2, f x.2.1) :: onP f (rev x.1) from rfl,
      show onP f ((y.2.1, y.2.2) :: y.1) = (f y.2.1, f y.2.2) :: onP f y.1 from rfl] at h2
    rw [h1, h2]
    by_cases h : eq x.2.1 y.2.1 <;>
      simp [h, mul_map eq eq' f hf, List.map_flatMap, List.flatMap_map, Function.comp_def] <;> simp [onP]

/-! ## Moments of products -/
namespace CAR
variable {A : Type} [Ring A] (M : CAR A)

/-- `c†_{i s} X c_{j s'}` -/
def tr (i j : Site) (s s' : Bool) (X : A) : A := M.star (M.c i s) * X * M.c j s'

/-- spin components of a seed operator; for the triplet these are `S⁺`-, `S⁻`- and `Sᶻ`-like -/
def op (sec : Sec) (k : Nat) (x : Seed Site) : A :=
  match sec with
  | .m => M.E x.1 * M.c x.2.1 (k == 1)
  | .p => M.star (M.E x.1 * M.c x.2.1 (k == 1))
  | .t => match k with
    | 0 => M.tr x.2.1 x.2.2 false true (M.E x.1)
    | 1 => M.tr x.2.1 x.2.2 true false (M.E x.1)
    | _ => M.tr x.2.1 x.2.2 false false (M.E x.1) - M.tr x.2.1 x.2.2 true true (M.E x.1)

/-- the components that are summed, with multiplicity -/
def comps : Sec → List Nat
  | .m => [0, 1]
  | .p => [0, 1]
  | .t => [0, 0, 1, 1, 2]

/-- `∑_k op(x)† op(y)` -/
def Y (sec : Sec) (x y : Seed Site) : A := lsum (comps sec) (fun k => M.star (M.op sec k x) * M.op sec k y)

theorem intCast_two : ((2 : Int) : A) = 1 + 1 := by
  have := Ring.intCast_add (α := A) 1 1
  rw [Ring.intCast_one] at this; exact this
theorem intCast_four : ((4 : Int) : A) = 1 + 1 + 1 + 1 := by
  have := Ring.intCast_add (α := A) 2 2
  rw [intCast_two] at this; rw [show (4 : Int) = 2 + 2 from rfl, this]; grind

theorem star_neg (x : A) : M.star (-x) = -M.star x := by
  have h := M.star_add x (-x)
  have e : x + -x = 0 := by grind
  rw [e, M.star_zero] at h; grind
theorem star_sub (x y : A) : M.star (x - y) = M.star x - M.star y := by
  rw [show x - y = x + -y by grind, M.star_add, M.star_neg]; grind

/-- the triplet products: twice the sum over all four spin components minus the product of the traces -/
theorem triplet (i j i' j' : Site) (X Z : A) :
    M.star (M.tr i j false true X) * M.tr i' j' false true Z + (M.star (M.tr i j false true X) * M.tr i' j' false true Z
      + (M.star (M.tr i j true false X) * M.tr i' j' true false Z + (M.star (M.tr i j true false X) * M.tr i' j' true false Z
      + (M.star (M.tr i j false false X - M.tr i j true true X) * (M.tr i' j' false false Z - M.tr i' j' true true Z) + 0))))
    = (if seq i i' then (1 + 1 + 1 + 1) * M.phi j j' (M.star X * Z) else 0)
      + (-(1 + 1) * M.phi j j' (M.star X * M.phi i' i 1 * Z) + -(M.phi j i (M.star X) * M.phi i' j' Z)) := by
  have st : ∀ s s', M.star (M.tr i j s s' X) = M.star (M.c j s') * M.star X * M.c i s := by
    intro s s'; unfold tr; rw [M.star_mul, M.star_mul, M.star_star]; grind
  have f : ∀ s, M.c i s * M.star (M.c i' s) = (if i = i' then 1 else 0) - M.star (M.c i' s) * M.c i s := by
    intro s; have := M.cd i i' s s
    by_cases h : i = i'
    · simp [h] at this ⊢; grind
    · simp [h] at this ⊢; grind
  have U : ∀ s', M.star (M.tr i j false s' X) * M.tr i' j' false s' Z + M.star (M.tr i j true s' X) * M.tr i' j' true s' Z
      = M.star (M.c j s') * (M.star X * ((if i = i' then 1 + 1 else 0) - M.phi i' i 1) * Z) * M.c j' s' := by
    intro s'
    rw [st, st]
    calc _ = M.star (M.c j s') * M.star X * (M.c i false * M.star (M.c i' false)) * Z * M.c j' s'
          + M.star (M.c j s') * M.star X * (M.c i true * M.star (M.c i' true)) * Z * M.c j' s' := by unfold tr; grind
      _ = _ := by
        rw [f, f]; unfold phi ph
        by_cases h : i = i'
        · simp [h]; grind
        · simp [h]; grind
  have u0 := U false
  have u1 := U true
  have T : M.phi j i (M.star X) * M.phi i' j' Z
      = M.star (M.tr i j false false X + M.tr i j true true X) * (M.tr i' j' false false Z + M.tr i' j' true true Z) := by
    rw [M.star_add, st, st]; unfold phi ph tr; rfl
  rw [T, M.star_sub, M.star_add]
  have goal2 : (if seq i i' = true then (1 + 1 + 1 + 1) * M.phi j j' (M.star X * Z) else 0) + -(1 + 1) * M.phi j j' (M.star X * M.phi i' i 1 * Z)
      = (1 + 1) * (M.star (M.c j false) * (M.star X * ((if i = i' then 1 + 1 else 0) - M.phi i' i 1) * Z) * M.c j' false
        + M.star (M.c j true) * (M.star X * ((if i = i' then 1 + 1 else 0) - M.phi i' i 1) * Z) * M.c j' true) := by
    unfold seq
    by_cases h : i = i'
    · simp [h]; unfold phi ph; grind
    · simp [h]; unfold phi ph; grind
  rw [show ∀ a b d : A, a + (b + -d) = (a + b) + -d by intro a b d; grind, goal2, ← u0, ← u1]
  generalize M.star (M.tr i j false true X) = a1
  generalize M.star (M.tr i j true false X) = a2
  generalize M.star (M.tr i j false false X) = a3
  generalize M.star (M.tr i j true true X) = a4
  grind

theorem Y_eq (sec : Sec) (x y : Seed Site) : M.Y sec x y = lsum (prod seq sec x y) (fun t => (t.1 : A) * M.E t.2) := by
  have mul2 : ∀ (z w u : List (Site × Site)), lsum (mul seq z w) (fun z => lsum (mul seq z u) (fun d => M.E d)) = M.E z * M.E w * M.E u := by
    intro z w u
    rw [M.E_mul z w, ← lsum_mul_right]; apply lsum_congr; intro z _; rw [M.E_mul]
  cases sec with
  | m =>
    simp only [prod, Y, op, comps, lsum_cons, lsum_nil, lsum_map, E]
    have h := M.E_mul (rev x.1) y.1
    have p := M.phi_lsum x.2.1 y.2.1 (mul seq (rev x.1) y.1) M.E
    rw [← h] at p
    have one : ∀ Z : A, ((1 : Int) : A) * Z = Z := by intro Z; rw [Ring.intCast_one]; grind
    simp only [one]
    rw [← p]; simp only [M.star_mul, M.star_E]; unfold phi ph
    simp only [show ((0 : Nat) == 1) = false from rfl, show ((1 : Nat) == 1) = true from rfl]; grind
  | p =>
    simp only [prod, Y, op, comps, lsum_cons, lsum_nil, M.star_star, lsum_append, lsum_flatMap, lsum_map]
    simp only [show ((0 : Nat) == 1) = false from rfl, show ((1 : Nat) == 1) = true from rfl]
    have two := intCast_two (A := A)
    have e2 : lsum (mul seq x.1 [(y.2.1, x.2.1)]) (fun z => lsum (mul seq z (rev y.1)) (fun d => ((-1 : Int) : A) * M.E d))
        = -(M.E x.1 * M.phi y.2.1 x.2.1 1 * M.E (rev y.1)) := by
      have h' : M.E [(y.2.1, x.2.1)] = M.phi y.2.1 x.2.1 1 := rfl
      simp only [lsum_mul_left]
      rw [mul2, h', Ring.intCast_neg_one]; grind
    have e1 : lsum (if seq x.2.1 y.2.1 = true then (mul seq x.1 (rev y.1)).map (fun d => ((2 : Int), d)) else []) (fun t => (t.1 : A) * M.E t.2)
        = if seq x.2.1 y.2.1 = true then (1 + 1) * (M.E x.1 * M.E (rev y.1)) else 0 := by
      by_cases h : seq x.2.1 y.2.1
      · simp only [h, ite_true, lsum_map, two]; rw [lsum_mul_left, ← M.E_mul]
      · simp [h]
    rw [e1, e2]
    simp only [M.star_mul, M.star_E]
    have c1 := M.cd x.2.1 y.2.1 false false
    have c2 := M.cd x.2.1 y.2.1 true true
    have f1 : M.c x.2.1 false * M.star (M.c y.2.1 false) = (if x.2.1 = y.2.1 ∧ false = false then 1 else 0) - M.star (M.c y.2.1 false) * M.c x.2.1 false := by grind
    have f2 : M.c x.2.1 true * M.star (M.c y.2.1 true) = (if x.2.1 = y.2.1 ∧ true = true then 1 else 0) - M.star (M.c y.2.1 true) * M.c x.2.1 true := by grind
    calc _ = M.E x.1 * (M.c x.2.1 false * M.star (M.c y.2.1 false)) * M.E (rev y.1)
            + M.E x.1 * (M.c x.2.1 true * M.star (M.c y.2.1 true)) * M.E (rev y.1) := by grind
      _ = _ := by
        rw [f1, f2]; unfold seq phi ph
        by_cases h : x.2.1 = y.2.1
        · simp [h]; grind
        · simp [h]; grind
  | t =>
    simp only [prod, Y, op, comps, lsum_cons, lsum_nil, lsum_append, lsum_flatMap, lsum_map]
    rw [M.triplet, M.star_E]
    have e1 : lsum (if seq x.2.1 y.2.1 = true then (mul seq (rev x.1) y.1).map (fun d => ((4 : Int), (x.2.2, y.2.2) :: d)) else []) (fun t => (t.1 : A) * M.E t.2)
        = if seq x.2.1 y.2.1 = true then (1 + 1 + 1 + 1) * M.phi x.2.2 y.2.2 (M.E (rev x.1) * M.E y.1) else 0 := by
      by_cases h : seq x.2.1 y.2.1
      · simp only [h, ite_true, lsum_map, intCast_four, E]; rw [lsum_mul_left, ← M.phi_lsum, ← M.E_mul]
      · simp [h]
    have e2 : lsum (mul seq (rev x.1) [(y.2.1, x.2.1)]) (fun z => lsum (mul seq z y.1) (fun d => ((-2 : Int) : A) * M.E ((x.2.2, y.2.2) :: d)))
        = -(1 + 1) * M.phi x.2.2 y.2.2 (M.E (rev x.1) * M.phi y.2.1 x.2.1 1 * M.E y.1) := by
      have h' : M.E [(y.2.1, x.2.1)] = M.phi y.2.1 x.2.1 1 := rfl
      simp only [lsum_mul_left, E, ← M.phi_lsum]
      rw [← h', ← mul2, show ((-2 : Int) : A) = -(1 + 1) by rw [show (-2 : Int) = -(2 : Int) from rfl, Ring.intCast_neg, intCast_two]]
    have e3 : lsum (mul seq ((x.2.2, x.2.1) :: rev x.1) ((y.2.1, y.2.2) :: y.1)) (fun d => ((-1 : Int) : A) * M.E d)
        = -(M.phi x.2.2 x.2.1 (M.E (rev x.1)) * M.phi y.2.1 y.2.2 (M.E y.1)) := by
      rw [lsum_mul_left, ← M.E_mul, Ring.intCast_neg_one]; simp only [E]; grind
    rw [e1, e2, e3]

theorem star_Y (sec : Sec) (x y : Seed Site) : M.star (M.Y sec x y) = M.Y sec y x := by
  unfold Y; rw [M.star_lsum]; apply lsum_congr; intro k _; rw [M.star_mul, M.star_star]

/-- ordered product of annihilators -/
def word : List (Site × Bool) → A
  | [] => 1
  | p :: u => M.c p.1 p.2 * word u
end CAR

/-! ## States -/

/-- The real part of a state on the algebra: additive, normalised, hermitian and positive. -/
structure State {A : Type} [Ring A] (M : CAR A) (K : Type) [CommRing K] [LE K] where
  w : A → K
  add : ∀ x y, w (x + y) = w x + w y
  one : w 1 = 1
  herm : ∀ x, w (M.star x) = w x
  pos : ∀ x, 0 ≤ w (M.star x * x)

/-- Translation invariance of all normal ordered monomials. -/
def TransInv {A : Type} [Ring A] {M : CAR A} {K : Type} [CommRing K] [LE K] (S : State M K) : Prop :=
  ∀ (v : Site) (u u' : List (Site × Bool)),
    S.w (M.star (M.word (u.map (fun p => (shift v p.1, p.2)))) * M.word (u'.map (fun p => (shift v p.1, p.2))))
      = S.w (M.star (M.word u) * M.word u')

namespace State
variable {A : Type} [Ring A] {M : CAR A} {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K]
  [OrderedRing K] (S : State M K)

theorem zero : S.w 0 = 0 := by
  have h := S.add 0 0
  have e : (0 : A) + 0 = 0 := by grind
  rw [e] at h; grind

theorem neg (x : A) : S.w (-x) = -S.w x := by
  have h := S.add x (-x)
  have e : x + -x = 0 := by grind
  rw [e, S.zero] at h; grind

theorem lsum {ι : Type} (l : List ι) (f : ι → A) : S.w (Hubbard.lsum l f) = Hubbard.lsum l (fun x => S.w (f x)) := by
  induction l with
  | nil => exact S.zero
  | cons x l ih => simp [S.add, ih]

theorem natMul (n : Nat) (x : A) : S.w ((n : A) * x) = (n : K) * S.w x := by
  induction n with
  | zero => rw [Semiring.natCast_zero, Semiring.natCast_zero, Semiring.zero_mul, Semiring.zero_mul, S.zero]
  | succ n ih =>
    rw [Semiring.natCast_succ, Semiring.natCast_succ]
    have e : ((n : A) + 1) * x = (n : A) * x + x := by grind
    rw [e, S.add, ih]; grind

theorem intMul (n : Int) (x : A) : S.w ((n : A) * x) = (n : K) * S.w x := by
  cases n with
  | ofNat n =>
    have h := S.natMul n x
    rw [← Ring.intCast_natCast (α := A) n, ← Ring.intCast_natCast (α := K) n] at h; exact h
  | negSucc n =>
    have h := S.natMul (n + 1) x
    rw [← Ring.intCast_natCast (α := A) (n + 1), ← Ring.intCast_natCast (α := K) (n + 1)] at h
    have e : Int.negSucc n = -((n + 1 : Nat) : Int) := rfl
    rw [e, Ring.intCast_neg, Ring.intCast_neg, Ring.neg_mul, Ring.neg_mul, S.neg, h]

/-! ### Norm bounds -/

theorem word_le (u : List (Site × Bool)) : S.w (M.star (M.word u) * M.word u) ≤ 1 := by
  induction u with
  | nil => simp only [CAR.word]; rw [M.star_one]; have e : (1 : A) * 1 = 1 := by grind
           rw [e, S.one]; exact Std.IsPreorder.le_refl _
  | cons p u ih =>
    have h := M.cd p.1 p.1 p.2 p.2
    simp at h
    have p0 := S.pos (M.star (M.c p.1 p.2) * M.word u)
    rw [M.star_mul, M.star_star] at p0
    have e : M.star (M.word u) * M.word u = M.star (M.word (p :: u)) * M.word (p :: u)
        + M.star (M.word u) * M.c p.1 p.2 * (M.star (M.c p.1 p.2) * M.word u) := by
      simp only [CAR.word]; rw [M.star_mul]
      calc _ = M.star (M.word u) * (M.c p.1 p.2 * M.star (M.c p.1 p.2) + M.star (M.c p.1 p.2) * M.c p.1 p.2) * M.word u := by rw [h]; grind
        _ = _ := by grind
    rw [e, S.add] at ih
    grind

theorem word_abs (u v : List (Site × Bool)) :
    -1 ≤ S.w (M.star (M.word u) * M.word v) ∧ S.w (M.star (M.word u) * M.word v) ≤ 1 := by
  have hu := S.word_le u
  have hv := S.word_le v
  have hs : S.w (M.star (M.word v) * M.word u) = S.w (M.star (M.word u) * M.word v) := by
    rw [← S.herm (M.star (M.word u) * M.word v), M.star_mul, M.star_star]
  have p := S.pos (M.word u + M.word v)
  have q := S.pos (M.word u + -M.word v)
  have sn : M.star (-M.word v) = -M.star (M.word v) := by
    have h := M.star_add (M.word v) (-M.word v)
    have e : M.word v + -M.word v = 0 := by grind
    rw [e, M.star_zero] at h; grind
  have e1 : M.star (M.word u + M.word v) * (M.word u + M.word v) = M.star (M.word u) * M.word u + M.star (M.word v) * M.word v
      + (M.star (M.word u) * M.word v + M.star (M.word v) * M.word u) := by rw [M.star_add]; grind
  have e2 : M.star (M.word u + -M.word v) * (M.word u + -M.word v) = M.star (M.word u) * M.word u + M.star (M.word v) * M.word v
      + -(M.star (M.word u) * M.word v + M.star (M.word v) * M.word u) := by rw [M.star_add, sn]; grind
  rw [e1, S.add, S.add, S.add, hs] at p
  rw [e2, S.add, S.add, S.neg, S.add, hs] at q
  constructor <;> grind

theorem E_abs' (D : List (Site × Site)) : ∀ u v : List (Site × Bool),
    -((2 ^ D.length : Nat) : K) ≤ S.w (M.star (M.word u) * M.E D * M.word v)
      ∧ S.w (M.star (M.word u) * M.E D * M.word v) ≤ ((2 ^ D.length : Nat) : K) := by
  induction D with
  | nil =>
    intro u v
    have h := S.word_abs u v
    have e : M.star (M.word u) * M.E [] * M.word v = M.star (M.word u) * M.word v := by simp only [CAR.E]; grind
    rw [e]; simpa [Semiring.natCast_one] using h
  | cons p D ih =>
    intro u v
    have a := ih ((p.1, false) :: u) ((p.2, false) :: v)
    have b := ih ((p.1, true) :: u) ((p.2, true) :: v)
    have e : M.star (M.word u) * M.E (p :: D) * M.word v
        = M.star (M.word ((p.1, false) :: u)) * M.E D * M.word ((p.2, false) :: v)
          + M.star (M.word ((p.1, true) :: u)) * M.E D * M.word ((p.2, true) :: v) := by
      simp only [CAR.E, CAR.word, M.star_mul]; unfold CAR.phi CAR.ph; grind
    have n : ((2 ^ (p :: D).length : Nat) : K) = ((2 ^ D.length : Nat) : K) + ((2 ^ D.length : Nat) : K) := by
      rw [← Semiring.natCast_add]; congr 1; simp [Nat.pow_succ]; omega
    rw [e, S.add, n]
    constructor <;> grind

theorem E_abs (D : List (Site × Site)) : -((2 ^ D.length : Nat) : K) ≤ S.w (M.E D) ∧ S.w (M.E D) ≤ ((2 ^ D.length : Nat) : K) := by
  have h := S.E_abs' D [] []
  have e : M.star (M.word []) * M.E D * M.word [] = M.E D := by simp only [CAR.word]; rw [M.star_one]; grind
  rwa [e] at h

/-! ### Translation invariance of the spin-summed operators -/

theorem E_shift' (ti : TransInv S) (v : Site) (D : List (Site × Site)) : ∀ u u' : List (Site × Bool),
    S.w (M.star (M.word (u.map (fun p => (shift v p.1, p.2)))) * M.E (onP (shift v) D) * M.word (u'.map (fun p => (shift v p.1, p.2))))
      = S.w (M.star (M.word u) * M.E D * M.word u') := by
  induction D with
  | nil =>
    intro u u'
    have h := ti v u u'
    have e : ∀ x y : A, x * M.E [] * y = x * y := by intro x y; simp only [CAR.E]; grind
    rw [show onP (shift v) ([] : List (Site × Site)) = [] from rfl, e, e, h]
  | cons p D ih =>
    intro u u'
    have e : ∀ (x y : List (Site × Bool)) (q : Site × Site) (F : List (Site × Site)), M.star (M.word x) * M.E (q :: F) * M.word y
        = M.star (M.word ((q.1, false) :: x)) * M.E F * M.word ((q.2, false) :: y)
          + M.star (M.word ((q.1, true) :: x)) * M.E F * M.word ((q.2, true) :: y) := by
      intro x y q F
      simp only [CAR.E, CAR.word, M.star_mul]; unfold CAR.phi CAR.ph; grind
    have a := ih ((p.1, false) :: u) ((p.2, false) :: u')
    have b := ih ((p.1, true) :: u) ((p.2, true) :: u')
    rw [show onP (shift v) (p :: D) = (shift v p.1, shift v p.2) :: onP (shift v) D from rfl, e, e, S.add, S.add, ← a, ← b]
    rfl

theorem E_shift (ti : TransInv S) (v : Site) (D : List (Site × Site)) : S.w (M.E (onP (shift v) D)) = S.w (M.E D) := by
  have h := S.E_shift' ti v D [] []
  have e : ∀ F, M.star (M.word []) * M.E F * M.word [] = M.E F := by intro F; simp only [CAR.word]; rw [M.star_one]; grind
  simpa only [List.map_nil, e] using h

/-! ### The sum over the point group -/

/-- `∑_{g ∈ D₄} w (E (g D))` -/
def wb (D : List (Site × Site)) : K := Hubbard.lsum (List.range 8) (fun g => S.w (M.E (onP (act g) D)))

theorem range8_nonempty : (List.range 8).length = 8 := rfl

theorem wb_perm {D D' : List (Site × Site)} (h : D.Perm D') : S.wb D = S.wb D' := by
  unfold wb; apply lsum_congr; intro g _; rw [M.E_perm (show (onP (act g) D).Perm (onP (act g) D') from h.map _)]

theorem wb_rev (D : List (Site × Site)) : S.wb (rev D) = S.wb D := by
  unfold wb; apply lsum_congr; intro g _; rw [← rev_onP, ← M.star_E, S.herm]

theorem onP_onP {τ σ ρ : Type} (f : σ → ρ) (g : τ → σ) (D : List (τ × τ)) : onP f (onP g D) = onP (fun x => f (g x)) D := by
  simp [onP, Function.comp_def]

theorem wb_shift (ti : TransInv S) (v : Site) (D : List (Site × Site)) : S.wb (onP (shift v) D) = S.wb D := by
  unfold wb; apply lsum_congr; intro g _
  rw [onP_onP]
  have e : (fun x => act g (shift v x)) = (fun x => shift (act g v) (act g x)) := by funext x; exact act_shift g v x
  rw [e, ← onP_onP (shift (act g v)) (act g), S.E_shift ti]

/-- the averaged moment of `L` pairs lies between `-8 * 2^L` and `8 * 2^L` -/
theorem wb_abs (D : List (Site × Site)) : -((2 ^ (3 + D.length) : Nat) : K) ≤ S.wb D ∧ S.wb D ≤ ((2 ^ (3 + D.length) : Nat) : K) := by
  have hb : ∀ g, -((2 ^ D.length : Nat) : K) ≤ S.w (M.E (onP (act g) D)) ∧ S.w (M.E (onP (act g) D)) ≤ ((2 ^ D.length : Nat) : K) := by
    intro g
    have a := S.E_abs (onP (act g) D)
    have l : (onP (act g) D).length = D.length := by simp [onP]
    rwa [l] at a
  have e : 2 ^ (3 + D.length) = 2 ^ D.length + 2 ^ D.length + 2 ^ D.length + 2 ^ D.length + 2 ^ D.length + 2 ^ D.length + 2 ^ D.length + 2 ^ D.length := by
    rw [Nat.pow_add]; omega
  rw [e]
  generalize 2 ^ D.length = m at hb
  simp only [Semiring.natCast_add]
  have b0 := hb 0; have b1 := hb 1; have b2 := hb 2; have b3 := hb 3; have b4 := hb 4; have b5 := hb 5; have b6 := hb 6; have b7 := hb 7
  unfold wb
  rw [show List.range 8 = [0, 1, 2, 3, 4, 5, 6, 7] from rfl]
  simp only [lsum_cons, lsum_nil]
  constructor <;> grind

/-- `∑_{g ∈ D₄} ∑_s w ((g x)† (g y))` -/
def Yb (sec : Sec) (x y : Seed Site) : K := Hubbard.lsum (List.range 8) (fun h => S.w (M.Y sec (onS (act h) x) (onS (act h) y)))

theorem Yb_eq (sec : Sec) (x y : Seed Site) : S.Yb sec x y = Hubbard.lsum (prod seq sec x y) (fun t => (t.1 : K) * S.wb t.2) := by
  unfold Yb wb
  have e : ∀ h, S.w (M.Y sec (onS (act h) x) (onS (act h) y))
      = Hubbard.lsum (prod seq sec x y) (fun t => (t.1 : K) * S.w (M.E (onP (act h) t.2))) := by
    intro h
    have hf : ∀ a b, seq (act h a) (act h b) = seq a b := by intro a b; unfold seq; simp [act_inj]
    rw [M.Y_eq, prod_map seq seq (act h) hf, lsum_map, S.lsum]
    apply lsum_congr; intro t _; exact S.intMul _ _
  simp only [e]
  rw [lsum_swap]
  apply lsum_congr; intro t _; rw [lsum_mul_left]

theorem Yb_symm (sec : Sec) (x y : Seed Site) : S.Yb sec x y = S.Yb sec y x := by
  unfold Yb; apply lsum_congr; intro h _; rw [← S.herm, M.star_Y]

theorem onS_onS {τ σ ρ : Type} (f : σ → ρ) (g : τ → σ) (x : Seed τ) : onS f (onS g x) = onS (fun a => f (g a)) x := by
  simp [onS, onP_onP]

theorem onS_mulT {g h : Nat} (hg : g < 8) (hh : h < 8) (x : Seed Site) : onS (act g) (onS (act h) x) = onS (act (mulT g h)) x := by
  rw [onS_onS]; congr 1; funext s; exact (act_mul hg hh s).symm

theorem Yb_act (sec : Sec) {g : Nat} (hg : g < 8) (x y : Seed Site) : S.Yb sec (onS (act g) x) (onS (act g) y) = S.Yb sec x y := by
  unfold Yb
  have e : Hubbard.lsum (List.range 8) (fun h => S.w (M.Y sec (onS (act h) (onS (act g) x)) (onS (act h) (onS (act g) y))))
      = Hubbard.lsum (List.range 8) (fun h => S.w (M.Y sec (onS (act (mulT h g)) x) (onS (act (mulT h g)) y))) := by
    apply lsum_congr; intro h hh
    have := List.mem_range.mp hh
    rw [onS_mulT this hg, onS_mulT this hg]
  rw [e, ← lsum_map (List.range 8) (fun h => mulT h g) (fun h => S.w (M.Y sec (onS (act h) x) (onS (act h) y)))]
  exact lsum_perm (mulT_perm g hg) _

/-- **Positivity of the averaged moment form** on every finite integer combination of seed operators. -/
theorem psd (sec : Sec) (T : List (Int × Seed Site)) :
    0 ≤ Hubbard.lsum T (fun t => Hubbard.lsum T (fun t' => (t.1 : K) * (t'.1 : K) * S.Yb sec t.2 t'.2)) := by
  have key : ∀ (h s : Nat), S.w (M.star (Hubbard.lsum T (fun t => (t.1 : A) * M.op sec s (onS (act h) t.2)))
        * Hubbard.lsum T (fun t => (t.1 : A) * M.op sec s (onS (act h) t.2)))
      = Hubbard.lsum T (fun t => Hubbard.lsum T (fun t' => (t.1 : K) * (t'.1 : K)
          * S.w (M.star (M.op sec s (onS (act h) t.2)) * M.op sec s (onS (act h) t'.2)))) := by
    intro h s
    rw [M.star_lsum, ← lsum_mul_right, S.lsum]
    apply lsum_congr; intro t _
    rw [← lsum_mul_left, S.lsum]
    apply lsum_congr; intro t' _
    have sc : ∀ (n : Int), M.star (n : A) = (n : A) := by
      intro n
      have nat : ∀ m : Nat, M.star (m : A) = (m : A) := by
        intro m; induction m with
        | zero => rw [Semiring.natCast_zero]; exact M.star_zero
        | succ m ih => rw [Semiring.natCast_succ, M.star_add, ih, M.star_one]
      have ng : ∀ x : A, M.star (-x) = -M.star x := by
        intro x
        have h := M.star_add x (-x)
        have e : x + -x = 0 := by grind
        rw [e, M.star_zero] at h; grind
      cases n with
      | ofNat m => have := nat m; rw [← Ring.intCast_natCast] at this; exact this
      | negSucc m =>
        have := nat (m + 1); rw [← Ring.intCast_natCast] at this
        have e : Int.negSucc m = -((m + 1 : Nat) : Int) := rfl
        rw [e, Ring.intCast_neg, ng, this]
    rw [M.star_mul, sc]
    have e : M.star (M.op sec s (onS (act h) t.2)) * (t.1 : A) * ((t'.1 : A) * M.op sec s (onS (act h) t'.2))
        = (t.1 : A) * ((t'.1 : A) * (M.star (M.op sec s (onS (act h) t.2)) * M.op sec s (onS (act h) t'.2))) := by
      have c1 := Ring.intCast_mul_comm t.1 (M.star (M.op sec s (onS (act h) t.2)))
      have c2 := Ring.intCast_mul_comm t'.1 (M.star (M.op sec s (onS (act h) t.2)))
      calc _ = (M.star (M.op sec s (onS (act h) t.2)) * (t.1 : A)) * (t'.1 : A) * M.op sec s (onS (act h) t'.2) := by grind
        _ = (t.1 : A) * (M.star (M.op sec s (onS (act h) t.2)) * (t'.1 : A)) * M.op sec s (onS (act h) t'.2) := by rw [← c1]; grind
        _ = _ := by rw [← c2]; grind
    rw [e, S.intMul, S.intMul]; grind
  have tot : Hubbard.lsum T (fun t => Hubbard.lsum T (fun t' => (t.1 : K) * (t'.1 : K) * S.Yb sec t.2 t'.2))
      = Hubbard.lsum (List.range 8) (fun h => Hubbard.lsum (CAR.comps sec) (fun s =>
          S.w (M.star (Hubbard.lsum T (fun t => (t.1 : A) * M.op sec s (onS (act h) t.2))) * Hubbard.lsum T (fun t => (t.1 : A) * M.op sec s (onS (act h) t.2))))) := by
    simp only [key]
    have sw : ∀ h, Hubbard.lsum (CAR.comps sec) (fun s => Hubbard.lsum T (fun t => Hubbard.lsum T (fun t' => (t.1 : K) * (t'.1 : K)
          * S.w (M.star (M.op sec s (onS (act h) t.2)) * M.op sec s (onS (act h) t'.2)))))
        = Hubbard.lsum T (fun t => Hubbard.lsum T (fun t' => (t.1 : K) * (t'.1 : K) * S.w (M.Y sec (onS (act h) t.2) (onS (act h) t'.2)))) := by
      intro h
      rw [lsum_swap]; apply lsum_congr; intro t _
      rw [lsum_swap]; apply lsum_congr; intro t' _
      unfold CAR.Y; rw [S.lsum, ← lsum_mul_left]
    simp only [sw]
    refine Eq.trans ?_ (lsum_swap (List.range 8) T _).symm
    apply lsum_congr; intro t _
    refine Eq.trans ?_ (lsum_swap (List.range 8) T _).symm
    apply lsum_congr; intro t' _
    unfold Yb
    rw [← lsum_mul_left]
  rw [tot]
  apply lsum_nonneg; intro h _
  apply lsum_nonneg; intro s _
  exact S.pos _

/-- the Pauli identity for the averaged moments -/
theorem wb_pauli (i j k x y z : Site) (D : List (Site × Site)) :
    S.wb ((i, x) :: (j, y) :: (k, z) :: D) + S.wb ((i, x) :: (j, z) :: (k, y) :: D) + S.wb ((i, y) :: (j, x) :: (k, z) :: D)
      + S.wb ((i, y) :: (j, z) :: (k, x) :: D) + S.wb ((i, z) :: (j, x) :: (k, y) :: D) + S.wb ((i, z) :: (j, y) :: (k, x) :: D) = 0 := by
  unfold wb
  simp only [← lsum_add, ← S.add]
  rw [lsum_congr (g := fun _ => (0 : K)), lsum_zero]
  intro g _
  have h := M.pauli (act g i) (act g j) (act g k) (act g x) (act g y) (act g z) (M.E (onP (act g) D))
  rw [← S.zero, ← h]
  simp only [onP, List.map_cons, CAR.E]

end State
end Hubbard
