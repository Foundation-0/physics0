import Init

/-!
# Kagome spin-1/2 Heisenberg antiferromagnet: a sum-of-squares lower bound on every torus

`ψ : Cfg → Int` is a wave function on spin configurations of the `L × L` periodic kagome lattice (`3 L²` spins).
`energy4 L ψ` is `4 ⟨ψ, H ψ⟩` for `H = ∑ S_i · S_j`, written with spin swaps: `4 S_i·S_j = 2 P_ij - 1`.
The main theorem `kagome_energy_bound` says `⟨ψ, H ψ⟩ ≥ e · 3 L² · ⟨ψ, ψ⟩` for every `L ≥ 3` and every `ψ`.
Only `Init` is imported.
-/

namespace Kagome

/-! ## Finite sums -/

def total {I : Type} (xs : List I) (f : I → Int) : Int := xs.foldr (fun x a => f x + a) 0

@[simp] theorem total_nil {I : Type} (f : I → Int) : total [] f = 0 := rfl
@[simp] theorem total_cons {I : Type} (x : I) (xs : List I) (f : I → Int) : total (x :: xs) f = f x + total xs f := rfl

theorem total_append {I : Type} (xs ys : List I) (f : I → Int) : total (xs ++ ys) f = total xs f + total ys f := by
  induction xs with
  | nil => simp
  | cons x xs ih => simp [ih]; omega

theorem total_add {I : Type} (xs : List I) (f g : I → Int) : total xs (fun i => f i + g i) = total xs f + total xs g := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [ih]; omega

theorem total_mul {I : Type} (xs : List I) (a : Int) (f : I → Int) : total xs (fun i => a * f i) = a * total xs f := by
  induction xs with
  | nil => simp
  | cons x xs ih => simp [ih, Int.mul_add]

theorem total_zero {I : Type} (xs : List I) : total xs (fun _ => 0) = 0 := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [ih]

theorem total_congr {I : Type} {xs : List I} {f g : I → Int} (h : ∀ i ∈ xs, f i = g i) : total xs f = total xs g := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [h x (by simp), ih (fun i hi => h i (by simp [hi]))]

theorem total_nonneg {I : Type} {xs : List I} {f : I → Int} (h : ∀ i ∈ xs, 0 ≤ f i) : 0 ≤ total xs f := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have h1 := h x (by simp); have h2 := ih (fun i hi => h i (by simp [hi])); simp; omega

theorem total_comm {I J : Type} (xs : List I) (ys : List J) (f : I → J → Int) :
    total xs (fun i => total ys (f i)) = total ys (fun j => total xs (fun i => f i j)) := by
  induction xs with
  | nil => simp [total_zero]
  | cons x xs ih => simp [ih, total_add]

theorem total_map {I J : Type} (xs : List I) (g : I → J) (f : J → Int) : total (xs.map g) f = total xs (fun i => f (g i)) := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [ih]

theorem total_flatMap {I J : Type} (xs : List I) (g : I → List J) (f : J → Int) :
    total (xs.flatMap g) f = total xs (fun i => total (g i) f) := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [total_append, ih]

theorem total_filter {I : Type} (xs : List I) (p : I → Bool) (f : I → Int) :
    total xs f = total (xs.filter p) f + total (xs.filter (fun x => !p x)) f := by
  induction xs with
  | nil => rfl
  | cons x xs ih => cases h : p x <;> simp [h, ih] <;> omega

theorem total_ite_notMem {I : Type} [DecidableEq I] (xs : List I) (z : I) (c : Int) (f : I → Int) (h : z ∉ xs) :
    total xs (fun s => (if z = s then c else 0) * f s) = 0 := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp at h; simp [h.1, ih h.2]

theorem total_ite {I : Type} [DecidableEq I] (xs : List I) (z : I) (c : Int) (f : I → Int) (hn : xs.Nodup) (h : z ∈ xs) :
    total xs (fun s => (if z = s then c else 0) * f s) = c * f z := by
  induction xs with
  | nil => simp at h
  | cons x xs ih =>
    rw [List.nodup_cons] at hn
    by_cases hx : z = x
    · subst hx; simp [total_ite_notMem xs z c f hn.1]
    · have : z ∈ xs := by simpa [hx] using h
      simp [hx, ih hn.2 this]

/-! ## Exact `L D Lᵀ` test (fraction-free) and its soundness -/

def dot : List Int → List Int → Int
  | a :: as, b :: bs => a * b + dot as bs
  | _, _ => 0

def quad : List (List Int) → List Int → List Int → Int
  | r :: rs, x :: xs, ys => x * dot r ys + quad rs xs ys
  | _, _, _ => 0

def elimRow (prev p ri : Int) : List Int → List Int → List Int
  | m :: ms, r :: rs => ((p * m - ri * r) / prev) :: elimRow prev p ri ms rs
  | _, _ => []

def okRow (prev p ri : Int) : List Int → List Int → Bool
  | m :: ms, r :: rs => (prev * ((p * m - ri * r) / prev) == p * m - ri * r) && okRow prev p ri ms rs
  | [], [] => true
  | _, _ => false

/-- One elimination step on the rows below the pivot row `p :: r`. -/
def elim (prev p : Int) (r : List Int) : List Int → List (List Int) → List (List Int)
  | ri :: rr, (_ :: ms) :: rows => elimRow prev p ri ms r :: elim prev p r rr rows
  | _, _ => []

def okElim (prev p : Int) (r : List Int) : List Int → List (List Int) → Bool
  | ri :: rr, (q :: ms) :: rows => (q == ri) && okRow prev p ri ms r && okElim prev p r rr rows
  | [], [] => true
  | _, _ => false

/-- Every pivot strictly positive, every division exact, matrix symmetric. -/
def chk : Nat → Int → List (List Int) → Bool
  | _, _, [] => true
  | n + 1, prev, (p :: r) :: rows => decide (0 < p) && okElim prev p r r rows && chk n p (elim prev p r r rows)
  | _, _, _ => false

theorem dot_elimRow (prev p ri : Int) : ∀ (ms r xs : List Int), okRow prev p ri ms r = true →
    prev * dot (elimRow prev p ri ms r) xs = p * dot ms xs - ri * dot r xs
  | [], [], xs, _ => by simp [elimRow, dot]
  | m :: ms, r :: rs, [], _ => by simp [elimRow, dot]
  | m :: ms, r :: rs, x :: xs, h => by
    simp only [okRow, Bool.and_eq_true, beq_iff_eq] at h
    have ih := dot_elimRow prev p ri ms rs xs h.2
    simp only [elimRow, dot]
    have h1 := h.1
    grind
  | [], _ :: _, _, h => by simp [okRow] at h
  | _ :: _, [], _, h => by simp [okRow] at h

theorem quad_elim (prev p : Int) (r : List Int) (x0 : Int) (ys : List Int) : ∀ (rr : List Int) (rows : List (List Int)) (xs : List Int),
    okElim prev p r rr rows = true →
    p * quad rows xs (x0 :: ys) = prev * quad (elim prev p r rr rows) xs ys + dot rr xs * (p * x0 + dot r ys)
  | [], [], xs, _ => by simp [elim, quad, dot]
  | ri :: rr, (q :: ms) :: rows, [], _ => by simp [elim, quad, dot]
  | ri :: rr, (q :: ms) :: rows, x :: xs, h => by
    simp only [okElim, Bool.and_eq_true, beq_iff_eq] at h
    have ih := quad_elim prev p r x0 ys rr rows xs h.2
    have h1 := dot_elimRow prev p ri ms r ys h.1.2
    have h2 := h.1.1
    simp only [elim, quad, dot]
    subst h2
    grind
  | [], _ :: _, _, h => by simp [okElim] at h
  | _ :: _, [], _, h => by simp [okElim] at h
  | _ :: _, [] :: _, _, h => by simp [okElim] at h

theorem sq_nonneg (a : Int) : 0 ≤ a * a := by
  rcases Int.le_total 0 a with h | h
  · exact Int.mul_nonneg h h
  · have := Int.mul_nonneg (Int.neg_nonneg.mpr h) (Int.neg_nonneg.mpr h); rwa [Int.neg_mul_neg] at this

/-- Soundness: a matrix that passes the pivot test has a nonnegative quadratic form. -/
theorem chk_sound : ∀ (n : Nat) (prev : Int) (M : List (List Int)) (xs : List Int),
    0 < prev → chk n prev M = true → 0 ≤ quad M xs xs
  | _, _, [], xs, _, _ => by simp [quad]
  | n + 1, prev, (p :: r) :: rows, [], _, _ => by simp [quad]
  | n + 1, prev, (p :: r) :: rows, x :: xs, hp, h => by
    simp only [chk, Bool.and_eq_true, decide_eq_true_eq] at h
    obtain ⟨⟨h1, h2⟩, h3⟩ := h
    have ih := chk_sound n p _ xs h1 h3
    have e := quad_elim prev p r x xs r rows xs h2
    have k : p * (x * (p * x + dot r xs) + quad rows xs (x :: xs)) =
        (p * x + dot r xs) * (p * x + dot r xs) + prev * quad (elim prev p r r rows) xs xs := by grind
    have s1 := sq_nonneg (p * x + dot r xs)
    have s2 := Int.mul_nonneg (Int.le_of_lt hp) ih
    simp only [quad, dot]
    have : 0 ≤ p * (x * (p * x + dot r xs) + quad rows xs (x :: xs)) := by rw [k]; omega
    exact Int.nonneg_of_mul_nonneg_right this h1
  | 0, _, _ :: _, _, _, h => by simp [chk] at h
  | _ + 1, _, [] :: _, _, _, h => by simp [chk] at h

/-! ## Spin configurations, swaps and sums over all configurations -/

/-- A site: cell coordinates `(x, y)` and sublattice `s < 3`. -/
abbrev Site := Nat × Nat × Nat
abbrev Cfg := Site → Bool

def put1 (a : Site) (b : Bool) (σ : Cfg) : Cfg := fun x => if x = a then b else σ x
/-- Exchange the spins at `a` and `b`. -/
def sw (a b : Site) (σ : Cfg) : Cfg := fun x => if x = a then σ b else if x = b then σ a else σ x

/-- Sum of `f` over all spin assignments on the listed sites (other sites are read from `σ`). -/
def sumS : List Site → (Cfg → Int) → Cfg → Int
  | [], f, σ => f σ
  | a :: l, f, σ => sumS l f (put1 a false σ) + sumS l f (put1 a true σ)

theorem sumS_add (l : List Site) (f g : Cfg → Int) : ∀ σ, sumS l (fun τ => f τ + g τ) σ = sumS l f σ + sumS l g σ := by
  induction l with
  | nil => intro σ; rfl
  | cons a l ih => intro σ; simp only [sumS, ih]; omega

theorem sumS_mul (l : List Site) (c : Int) (f : Cfg → Int) : ∀ σ, sumS l (fun τ => c * f τ) σ = c * sumS l f σ := by
  induction l with
  | nil => intro σ; rfl
  | cons a l ih => intro σ; simp only [sumS, ih, Int.mul_add]

theorem sumS_zero (l : List Site) : ∀ σ, sumS l (fun _ => 0) σ = 0 := by
  induction l with
  | nil => intro σ; rfl
  | cons a l ih => intro σ; simp only [sumS, ih]; rfl

theorem sumS_total {I : Type} (l : List Site) (xs : List I) (f : I → Cfg → Int) (σ : Cfg) :
    sumS l (fun τ => total xs (fun i => f i τ)) σ = total xs (fun i => sumS l (f i) σ) := by
  induction xs with
  | nil => simp [sumS_zero]
  | cons x xs ih => simp [sumS_add, ih]

theorem sumS_nonneg (l : List Site) (f : Cfg → Int) (h : ∀ τ, 0 ≤ f τ) : ∀ σ, 0 ≤ sumS l f σ := by
  induction l with
  | nil => intro σ; exact h σ
  | cons a l ih => intro σ; have h1 := ih (put1 a false σ); have h2 := ih (put1 a true σ); simp only [sumS]; omega

theorem put1_put1 (a : Site) (b b' : Bool) (σ : Cfg) : put1 a b (put1 a b' σ) = put1 a b σ := by
  funext x; simp only [put1]; split <;> rfl

theorem put1_comm {a c : Site} (h : a ≠ c) (b b' : Bool) (σ : Cfg) : put1 a b (put1 c b' σ) = put1 c b' (put1 a b σ) := by
  funext x; simp only [put1]
  by_cases h1 : x = a
  · subst h1; simp [h]
  · simp [h1]

theorem sumS_put1 (a : Site) (b : Bool) (f : Cfg → Int) : ∀ (l : List Site) (σ : Cfg), a ∉ l →
    sumS l (fun τ => f (put1 a b τ)) σ = sumS l f (put1 a b σ)
  | [], σ, _ => rfl
  | c :: l, σ, h => by
    simp at h
    simp only [sumS]
    rw [sumS_put1 a b f l _ h.2, sumS_put1 a b f l _ h.2, put1_comm h.1, put1_comm h.1]

/-- Summing over the value of one listed spin counts every configuration twice. -/
theorem sumS_double (a : Site) (f : Cfg → Int) : ∀ (l : List Site) (σ : Cfg), a ∈ l →
    sumS l (fun τ => f (put1 a false τ) + f (put1 a true τ)) σ = 2 * sumS l f σ
  | c :: l, σ, h => by
    by_cases hl : a ∈ l
    · simp only [sumS]; rw [sumS_double a f l _ hl, sumS_double a f l _ hl]; omega
    · have hc : a = c := by simpa [hl] using h
      subst hc
      simp only [sumS]
      rw [sumS_add, sumS_add, sumS_put1 a _ f l _ hl, sumS_put1 a _ f l _ hl, sumS_put1 a _ f l _ hl, sumS_put1 a _ f l _ hl]
      simp only [put1_put1]; omega

/-! ## Restriction to a cluster -/

def putL : List Site → List Bool → Cfg → Cfg
  | a :: l, b :: bs, σ => put1 a b (putL l bs σ)
  | _, _, σ => σ

def states : Nat → List (List Bool)
  | 0 => [[]]
  | n + 1 => (states n).map (false :: ·) ++ (states n).map (true :: ·)

theorem sumS_cluster (l : List Site) (σ : Cfg) : ∀ (C : List Site) (f : Cfg → Int), (∀ a ∈ C, a ∈ l) →
    sumS l (fun τ => total (states C.length) (fun bs => f (putL C bs τ))) σ = 2 ^ C.length * sumS l f σ
  | [], f, _ => by simp [states, putL]
  | a :: C, f, h => by
    have h1 := sumS_cluster l σ C (fun τ => f (put1 a false τ) + f (put1 a true τ)) (fun b hb => h b (by simp [hb]))
    rw [sumS_double a f l σ (h a (by simp))] at h1
    simp only [List.length_cons, states, total_append, total_map, putL]
    simp only [total_add] at h1
    rw [h1, Int.pow_succ, Int.mul_assoc]

theorem states_length : ∀ (n : Nat) (bs : List Bool), bs ∈ states n → bs.length = n
  | 0, bs, h => by simp [states] at h; simp [h]
  | n + 1, bs, h => by
    simp only [states, List.mem_append, List.mem_map] at h
    rcases h with ⟨t, ht, rfl⟩ | ⟨t, ht, rfl⟩ <;> simp [states_length n t ht]

theorem putL_notMem : ∀ (C : List Site) (bs : List Bool) (σ : Cfg) (x : Site), x ∉ C → putL C bs σ x = σ x
  | [], _, _, _, _ => rfl
  | a :: C, [], _, _, _ => rfl
  | a :: C, b :: bs, σ, x, h => by simp at h; simp [putL, put1, h.1, putL_notMem C bs σ x h.2]

theorem putL_get : ∀ (C : List Site) (bs : List Bool) (σ : Cfg) (k : Nat) (h : k < C.length), C.Nodup → bs.length = C.length →
    putL C bs σ C[k] = bs.getD k false
  | a :: C, b :: bs, σ, 0, _, _, _ => by simp [putL, put1]
  | a :: C, b :: bs, σ, k + 1, h, hn, hl => by
    rw [List.nodup_cons] at hn
    have hk : k < C.length := by simpa using h
    have hne : C[k] ≠ a := fun e => hn.1 (e ▸ List.getElem_mem hk)
    have := putL_get C bs σ k hk hn.2 (by simpa using hl)
    simp [putL, put1, hne, this]
  | a :: C, [], _, _, _, _, hl => by simp at hl

/-- The swap of entries `i`, `j` on a list of spins. -/
def swapL (n i j : Nat) (bs : List Bool) : List Bool :=
  (List.range n).map (fun k => if k = i then bs.getD j false else if k = j then bs.getD i false else bs.getD k false)

theorem sw_putL (C : List Site) (bs : List Bool) (σ : Cfg) (i j : Nat) (hi : i < C.length) (hj : j < C.length)
    (hn : C.Nodup) (hl : bs.length = C.length) :
    sw C[i] C[j] (putL C bs σ) = putL C (swapL C.length i j bs) σ := by
  funext x
  by_cases hx : x ∈ C
  · obtain ⟨k, hk, rfl⟩ := List.getElem_of_mem hx
    rw [putL_get C _ σ k hk hn (by simp [swapL])]
    have e1 : (C[k] = C[i]) = (k = i) := propext (List.Nodup.getElem_inj hn)
    have e2 : (C[k] = C[j]) = (k = j) := propext (List.Nodup.getElem_inj hn)
    simp only [sw, e1, e2, putL_get C bs σ _ hi hn hl, putL_get C bs σ _ hj hn hl, putL_get C bs σ _ hk hn hl]
    simp [swapL, List.getD, hk]
  · have h1 : x ≠ C[i] := fun e => hx (e ▸ List.getElem_mem hi)
    have h2 : x ≠ C[j] := fun e => hx (e ▸ List.getElem_mem hj)
    simp [sw, h1, h2, putL_notMem C _ σ x hx]

/-! ## Local operators given by swap words -/

abbrev Word := Int × Nat × Nat

def coef (ws : List Word) (n : Nat) (s t : List Bool) : Int := total ws (fun w => if swapL n w.2.1 w.2.2 s = t then w.1 else 0)
def matrix (ws : List Word) (n : Nat) (st : List (List Bool)) : List (List Int) := st.map (fun s => st.map (coef ws n s))
def form (ws : List Word) (n : Nat) (v : List Bool → Int) (s : List Bool) : Int := v s * total ws (fun w => w.1 * v (swapL n w.2.1 w.2.2 s))
def closed (ws : List Word) (n : Nat) (st : List (List Bool)) : Bool := st.all (fun s => ws.all (fun w => decide (swapL n w.2.1 w.2.2 s ∈ st)))

theorem dot_map (st : List (List Bool)) (f v : List Bool → Int) : dot (st.map f) (st.map v) = total st (fun t => f t * v t) := by
  induction st with
  | nil => rfl
  | cons s st ih => simp [dot, ih]

theorem quad_map (st : List (List Bool)) (g : List Bool → List Int) (v : List Bool → Int) (ys : List Int) :
    quad (st.map g) (st.map v) ys = total st (fun s => v s * dot (g s) ys) := by
  induction st with
  | nil => rfl
  | cons s st ih => simp [quad, ih]

theorem quad_matrix (ws : List Word) (n : Nat) (st : List (List Bool)) (v : List Bool → Int) (hn : st.Nodup)
    (hc : closed ws n st = true) : quad (matrix ws n st) (st.map v) (st.map v) = total st (form ws n v) := by
  rw [matrix, quad_map]
  apply total_congr
  intro s hs
  simp only [form]
  congr 1
  rw [dot_map]
  have h1 : ∀ t ∈ st, coef ws n s t * v t = total ws (fun w => (if swapL n w.2.1 w.2.2 s = t then w.1 else 0) * v t) := by
    intro t _; rw [coef, Int.mul_comm, ← total_mul]; exact total_congr (fun w _ => Int.mul_comm _ _)
  rw [total_congr h1, total_comm]
  apply total_congr
  intro w hw
  simp only [closed, List.all_eq_true, decide_eq_true_eq] at hc
  exact total_ite st _ w.1 v hn (hc s hs w hw)

/-! ### Fast kernel evaluation: states as binary numbers -/

def enc : List Bool → Nat
  | [] => 0
  | b :: bs => cond b (2 * enc bs + 1) (2 * enc bs)

theorem enc_inj : ∀ (s t : List Bool), s.length = t.length → enc s = enc t → s = t
  | [], [], _, _ => rfl
  | [], _ :: _, h, _ => by simp at h
  | _ :: _, [], h, _ => by simp at h
  | a :: s, b :: t, h, e => by
    have h' : s.length = t.length := by simpa using h
    cases a <;> cases b <;> simp only [enc, Bool.cond_true, Bool.cond_false] at e
    · rw [enc_inj s t h' (by omega)]
    · omega
    · omega
    · rw [enc_inj s t h' (by omega)]

def images (ws : List Word) (n : Nat) (s : List Bool) : List (Int × Nat) := ws.map (fun w => (w.1, enc (swapL n w.2.1 w.2.2 s)))
def entry : List (Int × Nat) → Nat → Int
  | [], _ => 0
  | p :: ps, t => cond (Nat.beq p.2 t) (p.1 + entry ps t) (entry ps t)
def matrixN (ws : List Word) (n : Nat) (st : List (List Bool)) : List (List Int) := st.map (fun s => st.map (fun t => entry (images ws n s) (enc t)))
def lengths (n : Nat) (st : List (List Bool)) : Bool := st.all (fun s => Nat.beq s.length n)
def closedN (ws : List Word) (n : Nat) (st : List (List Bool)) : Bool :=
  st.all (fun s => (images ws n s).all (fun p => st.any (fun t => Nat.beq p.2 (enc t))))
def distinct : List Nat → Bool
  | [] => true
  | x :: xs => xs.all (fun y => !Nat.beq x y) && distinct xs

theorem swapL_length (n i j : Nat) (s : List Bool) : (swapL n i j s).length = n := by simp [swapL]

theorem entry_eq (n : Nat) (s t : List Bool) (ht : t.length = n) : ∀ ws : List Word, entry (images ws n s) (enc t) = coef ws n s t
  | [] => rfl
  | w :: ws => by
    have ih := entry_eq n s t ht ws
    simp only [images, List.map_cons, entry, coef, total_cons] at ih ⊢
    by_cases e : swapL n w.2.1 w.2.2 s = t
    · have : Nat.beq (enc (swapL n w.2.1 w.2.2 s)) (enc t) = true := by rw [e]; exact Nat.beq_refl _
      rw [this, Bool.cond_true, ih]; simp [e]
    · have : Nat.beq (enc (swapL n w.2.1 w.2.2 s)) (enc t) = false := by
        cases hb : Nat.beq (enc (swapL n w.2.1 w.2.2 s)) (enc t) with
        | false => rfl
        | true => exact absurd (enc_inj _ _ (by rw [swapL_length, ht]) (Nat.eq_of_beq_eq_true hb)) e
      rw [this, Bool.cond_false, ih]; simp [e]

theorem lengths_mem {n : Nat} {st : List (List Bool)} (h : lengths n st = true) {s : List Bool} (hs : s ∈ st) : s.length = n := by
  simp only [lengths, List.all_eq_true] at h; exact Nat.eq_of_beq_eq_true (h s hs)

theorem matrixN_eq (ws : List Word) (n : Nat) (st : List (List Bool)) (h : lengths n st = true) : matrixN ws n st = matrix ws n st := by
  unfold matrixN matrix
  apply List.map_congr_left; intro s _
  apply List.map_congr_left; intro t ht
  exact entry_eq n s t (lengths_mem h ht) ws

theorem closedN_sound (ws : List Word) (n : Nat) (st : List (List Bool)) (h : lengths n st = true) (hc : closedN ws n st = true) :
    closed ws n st = true := by
  simp only [closed, List.all_eq_true, decide_eq_true_eq]
  simp only [closedN, List.all_eq_true, List.any_eq_true] at hc
  intro s hs w hw
  obtain ⟨t, ht, e⟩ := hc s hs (w.1, enc (swapL n w.2.1 w.2.2 s)) (List.mem_map.mpr ⟨w, hw, rfl⟩)
  rw [enc_inj _ t (by rw [swapL_length, lengths_mem h ht]) (Nat.eq_of_beq_eq_true e)]; exact ht

theorem distinct_sound : ∀ st : List (List Bool), distinct (st.map enc) = true → st.Nodup
  | [], _ => by simp
  | s :: st, h => by
    simp only [List.map_cons, distinct, Bool.and_eq_true, List.all_eq_true] at h
    rw [List.nodup_cons]
    refine ⟨fun hs => ?_, distinct_sound st h.2⟩
    have := h.1 (enc s) (List.mem_map.mpr ⟨s, hs, rfl⟩)
    rw [show Nat.beq (enc s) (enc s) = true from Nat.beq_refl _] at this
    exact Bool.noConfusion this

/-- All tests for one magnetization block. -/
def block (ws : List Word) (n k : Nat) : Bool :=
  let a := (states n).filter (fun s => Nat.beq (s.count true) k)
  lengths n a && distinct (a.map enc) && closedN ws n a && chk a.length 1 (matrixN ws n a)

theorem block_sound (ws : List Word) (n k : Nat) (v : List Bool → Int) (h : block ws n k = true) :
    0 ≤ total ((states n).filter (fun s => Nat.beq (s.count true) k)) (form ws n v) := by
  simp only [block, Bool.and_eq_true] at h
  obtain ⟨⟨⟨h1, h2⟩, h3⟩, h4⟩ := h
  rw [matrixN_eq ws n _ h1] at h4
  have p := chk_sound _ 1 _ (((states n).filter (fun s => Nat.beq (s.count true) k)).map v) (by decide) h4
  rwa [quad_matrix ws n _ v (distinct_sound _ h2) (closedN_sound ws n _ h1 h3)] at p

theorem split_blocks (f : List Bool → Int) : ∀ (k : Nat) (st : List (List Bool)), (∀ s ∈ st, s.count true < k) →
    (∀ j < k, 0 ≤ total (st.filter (fun s => Nat.beq (s.count true) j)) f) → 0 ≤ total st f
  | 0, st, h, _ => by
    cases st with
    | nil => simp
    | cons s st => exact absurd (h s (by simp)) (by omega)
  | k + 1, st, h, hb => by
    rw [total_filter st (fun s => Nat.beq (s.count true) k) f]
    refine Int.add_nonneg (hb k (by omega)) (split_blocks f k _ ?_ ?_)
    · intro s hs
      rw [List.mem_filter] at hs
      have h1 := h s hs.1
      have h2 : s.count true ≠ k := by
        intro e; rw [e] at hs; simp at hs
      omega
    · intro j hj
      have e : (st.filter (fun s => !Nat.beq (s.count true) k)).filter (fun s => Nat.beq (s.count true) j) =
          st.filter (fun s => Nat.beq (s.count true) j) := by
        rw [List.filter_filter]
        apply List.filter_congr
        intro s _
        cases hb' : Nat.beq (s.count true) j with
        | false => rfl
        | true =>
          have h3 := Nat.eq_of_beq_eq_true hb'
          cases hk : Nat.beq (s.count true) k with
          | false => rfl
          | true => have := Nat.eq_of_beq_eq_true hk; omega
      rw [e]; exact hb j (by omega)

theorem blocks_sound (ws : List Word) (n : Nat) (v : List Bool → Int) (h : ∀ k < n + 1, block ws n k = true) :
    0 ≤ total (states n) (form ws n v) := by
  refine split_blocks _ (n + 1) _ ?_ (fun j hj => block_sound ws n j v (h j hj))
  intro s hs
  have h1 := states_length n s hs
  have h2 : s.count true ≤ s.length := List.count_le_length
  omega

/-! ## Correlations of a wave function -/

/-- `⟨ψ, P_ab ψ⟩`, summed over all configurations of the sites `l`. -/
def corr (l : List Site) (ψ : Cfg → Int) (a b : Site) : Int := sumS l (fun σ => ψ σ * ψ (sw a b σ)) (fun _ => false)

theorem sw_comm (a b : Site) (σ : Cfg) : sw a b σ = sw b a σ := by
  funext x; simp only [sw]; by_cases h1 : x = a
  · by_cases h2 : x = b
    · rw [ite_eq_left h1, ite_eq_left h2, ← h1, ← h2]
    · rw [ite_eq_left h1, ite_eq_right h2, ite_eq_left h1]
  · by_cases h2 : x = b
    · rw [ite_eq_right h1, ite_eq_left h2, ite_eq_left h2]
    · rw [ite_eq_right h1, ite_eq_right h2, ite_eq_right h2, ite_eq_right h1]
theorem corr_comm (l : List Site) (ψ : Cfg → Int) (a b : Site) : corr l ψ a b = corr l ψ b a := by
  simp only [corr, sw_comm a b]
theorem sw_self (a : Site) (σ : Cfg) : sw a a σ = σ := by
  funext x; simp only [sw]; by_cases h : x = a <;> simp [h]

/-- A positive cluster operator has nonnegative expectation wherever it is placed. -/
theorem cluster_nonneg (l : List Site) (ψ : Cfg → Int) (C : List Site) (ws : List Word)
    (hC : ∀ a ∈ C, a ∈ l) (hn : C.Nodup) (hw : ∀ w ∈ ws, w.2.1 < C.length ∧ w.2.2 < C.length)
    (hb : ∀ k < C.length + 1, block ws C.length k = true) :
    0 ≤ total ws (fun w => w.1 * corr l ψ (C.getD w.2.1 (0, 0, 0)) (C.getD w.2.2 (0, 0, 0))) := by
  have h1 : total ws (fun w => w.1 * corr l ψ (C.getD w.2.1 (0, 0, 0)) (C.getD w.2.2 (0, 0, 0))) =
      sumS l (fun σ => ψ σ * total ws (fun w => w.1 * ψ (sw (C.getD w.2.1 (0, 0, 0)) (C.getD w.2.2 (0, 0, 0)) σ))) (fun _ => false) := by
    simp only [corr, ← total_mul, sumS_total]
    apply total_congr; intro w _
    rw [← sumS_mul]; congr 1; funext σ; rw [Int.mul_left_comm]
  have h2 := sumS_cluster l (fun _ => false) C (fun σ => ψ σ * total ws (fun w => w.1 * ψ (sw (C.getD w.2.1 (0, 0, 0)) (C.getD w.2.2 (0, 0, 0)) σ))) hC
  rw [h1]
  have h3 : 0 ≤ (2 : Int) ^ C.length * sumS l (fun σ => ψ σ * total ws (fun w => w.1 * ψ (sw (C.getD w.2.1 (0, 0, 0)) (C.getD w.2.2 (0, 0, 0)) σ))) (fun _ => false) := by
    rw [← h2]
    apply sumS_nonneg
    intro τ
    have := blocks_sound ws C.length (fun bs => ψ (putL C bs τ)) hb
    refine Int.le_trans this (Int.le_of_eq (total_congr ?_))
    intro bs hbs
    simp only [form]
    congr 1
    apply total_congr
    intro w hw'
    have ⟨hi, hj⟩ := hw w hw'
    have := sw_putL C bs τ w.2.1 w.2.2 hi hj hn (states_length _ _ hbs)
    simp [List.getD, hi, hj, this]
  exact Int.nonneg_of_mul_nonneg_right h3 (Int.pow_pos (by decide))

/-! ## The certificate: seven spins, seventeen swaps, blocks of size at most 35 -/

/-- Integer coefficients of the swap words on the seven-spin cluster; the first word is the identity. -/
def ws : List Word := [(-1314, 0, 0), (8060, 0, 1), (11170, 0, 2), (6190, 0, 3), (6190, 0, 4), (8060, 1, 2), (6190, 2, 5), (6190, 2, 6), (3975, 3, 4), (3975, 5, 6), (395, 0, 5), (-395, 1, 3), (-395, 1, 6), (395, 2, 4), (395, 0, 6), (-395, 1, 4), (-395, 1, 5), (395, 2, 3)]

/-- The cluster in its twelve lattice orientations, as offsets from a cell. -/
def copies : List (List Site) := [
  [(0, 1, 0), (0, 1, 1), (0, 1, 2), (0, 0, 2), (1, 0, 1), (1, 1, 1), (0, 2, 0)],
  [(1, 0, 1), (0, 0, 2), (0, 1, 0), (1, 0, 0), (1, 0, 2), (0, 1, 2), (0, 1, 1)],
  [(1, 0, 2), (1, 0, 0), (1, 0, 1), (2, 0, 1), (1, 1, 0), (0, 1, 0), (0, 0, 2)],
  [(0, 1, 0), (1, 0, 1), (0, 0, 2), (0, 1, 2), (0, 1, 1), (0, 0, 1), (0, 0, 0)],
  [(1, 1, 1), (1, 1, 2), (1, 1, 0), (0, 2, 0), (0, 1, 2), (1, 0, 2), (2, 0, 1)],
  [(0, 0, 2), (0, 1, 0), (1, 0, 1), (0, 0, 1), (0, 0, 0), (1, 0, 0), (1, 0, 2)],
  [(0, 1, 0), (0, 0, 2), (1, 0, 1), (0, 1, 1), (0, 1, 2), (1, 0, 2), (1, 0, 0)],
  [(1, 0, 1), (1, 0, 0), (1, 0, 2), (0, 0, 2), (0, 1, 0), (1, 1, 0), (2, 0, 1)],
  [(0, 0, 2), (1, 0, 1), (0, 1, 0), (0, 0, 0), (0, 0, 1), (0, 1, 1), (0, 1, 2)],
  [(1, 1, 0), (1, 1, 2), (1, 1, 1), (2, 0, 1), (1, 0, 2), (0, 1, 2), (0, 2, 0)],
  [(1, 0, 1), (0, 1, 0), (0, 0, 2), (1, 0, 2), (1, 0, 0), (0, 0, 0), (0, 0, 1)],
  [(0, 1, 2), (0, 1, 1), (0, 1, 0), (0, 2, 0), (1, 1, 1), (1, 0, 1), (0, 0, 2)]]

theorem block_0 : block ws 7 0 = true := by decide +kernel
theorem block_1 : block ws 7 1 = true := by decide +kernel
theorem block_2 : block ws 7 2 = true := by decide +kernel
theorem block_3 : block ws 7 3 = true := by decide +kernel
theorem block_4 : block ws 7 4 = true := by decide +kernel
theorem block_5 : block ws 7 5 = true := by decide +kernel
theorem block_6 : block ws 7 6 = true := by decide +kernel
theorem block_7 : block ws 7 7 = true := by decide +kernel
theorem cert_ok : ∀ k < 7 + 1, block ws 7 k = true := by
  intro k hk
  match k, hk with
  | 0, _ => exact block_0
  | 1, _ => exact block_1
  | 2, _ => exact block_2
  | 3, _ => exact block_3
  | 4, _ => exact block_4
  | 5, _ => exact block_5
  | 6, _ => exact block_6
  | 7, _ => exact block_7
  | k + 8, h => omega
theorem index_ok : ∀ C ∈ copies, C.length = 7 ∧ C.Nodup ∧ (∀ a ∈ C, a.1 < 3 ∧ a.2.1 < 3 ∧ a.2.2 < 3) := by decide +kernel
theorem word_ok : ∀ w ∈ ws, w.2.1 < 7 ∧ w.2.2 < 7 := by decide +kernel

/-! ## The torus -/

def sites (L : Nat) : List Site :=
  (List.range L).flatMap (fun x => (List.range L).flatMap (fun y => (List.range 3).map (fun s => (x, y, s))))
/-- The site with offset `p` from the cell `(x, y)`, coordinates modulo `L`. -/
def at' (L : Nat) (p : Site) (x y : Nat) : Site := ((x + p.1) % L, (y + p.2.1) % L, p.2.2)
def cellSum (L : Nat) (f : Nat → Nat → Int) : Int := total (List.range L) (fun x => total (List.range L) (f x))

/-- The six nearest-neighbour bonds of a kagome cell: the triangle inside it and the one shared with two neighbours. -/
def bonds : List (Site × Site) := [((0,0,0),(0,0,1)), ((0,0,0),(0,0,2)), ((0,0,1),(0,0,2)),
  ((0,0,2),(1,0,1)), ((0,0,2),(0,1,0)), ((0,1,0),(1,0,1))]

def normSq (L : Nat) (ψ : Cfg → Int) : Int := sumS (sites L) (fun σ => ψ σ * ψ σ) (fun _ => false)
/-- `4 ⟨ψ, H ψ⟩` with `4 S_a·S_b = 2 P_ab - 1`. -/
def energy4 (L : Nat) (ψ : Cfg → Int) : Int :=
  cellSum L (fun x y => total bonds (fun b => 2 * corr (sites L) ψ (at' L b.1 x y) (at' L b.2 x y) - normSq L ψ))

theorem corr_self (L : Nat) (ψ : Cfg → Int) (a : Site) : corr (sites L) ψ a a = normSq L ψ := by
  simp only [corr, sw_self, normSq]

theorem total_range_succ (n : Nat) (f : Nat → Int) : total (List.range (n + 1)) f = total (List.range n) f + f n := by
  rw [List.range_succ, total_append]; simp
theorem total_range_succ' (n : Nat) (f : Nat → Int) : total (List.range (n + 1)) f = f 0 + total (List.range n) (fun x => f (x + 1)) := by
  rw [List.range_succ_eq_map, total_cons, total_map]

theorem shift_one (L : Nat) (f : Nat → Int) : total (List.range L) (fun x => f ((x + 1) % L)) = total (List.range L) f := by
  cases L with
  | zero => rfl
  | succ n =>
    rw [total_range_succ, total_range_succ' n f, Nat.mod_self]
    have : total (List.range n) (fun x => f ((x + 1) % (n + 1))) = total (List.range n) (fun x => f (x + 1)) := by
      apply total_congr; intro x hx; rw [List.mem_range] at hx; rw [Nat.mod_eq_of_lt (by omega)]
    rw [this]; omega

theorem shift (L : Nat) : ∀ (a : Nat) (f : Nat → Int), total (List.range L) (fun x => f ((x + a) % L)) = total (List.range L) f
  | 0, f => by apply total_congr; intro x hx; rw [List.mem_range] at hx; rw [Nat.add_zero, Nat.mod_eq_of_lt hx]
  | a + 1, f => by
    rw [← shift L a f, ← shift_one L (fun x => f ((x + a) % L))]
    apply total_congr; intro x _
    rw [Nat.mod_add_mod]; congr 2; omega

theorem cell_shift (L a b : Nat) (f : Nat → Nat → Int) : cellSum L (fun x y => f ((x + a) % L) ((y + b) % L)) = cellSum L f := by
  unfold cellSum
  rw [← shift L a (fun x => total (List.range L) (f x))]
  apply total_congr; intro x _
  exact shift L b (fun y => f ((x + a) % L) y)

/-- Bring a pair of offsets to a normal form under translations and exchange of its ends. -/
def key (p q : Site) : Site × Site :=
  let a := min p.1 q.1; let b := min p.2.1 q.2.1
  let p' : Site := (p.1 - a, p.2.1 - b, p.2.2); let q' : Site := (q.1 - a, q.2.1 - b, q.2.2)
  if 100 * p'.1 + 10 * p'.2.1 + p'.2.2 ≤ 100 * q'.1 + 10 * q'.2.1 + q'.2.2 then (p', q') else (q', p')

def pairSum (L : Nat) (ψ : Cfg → Int) (k : Site × Site) : Int :=
  cellSum L (fun x y => corr (sites L) ψ (at' L k.1 x y) (at' L k.2 x y))

theorem pairSum_comm (L : Nat) (ψ : Cfg → Int) (p q : Site) : pairSum L ψ (p, q) = pairSum L ψ (q, p) := by
  simp only [pairSum, corr_comm (sites L) ψ (at' L p _ _)]

theorem at_shift (L : Nat) (p : Site) (a b x y : Nat) (ha : a ≤ p.1) (hb : b ≤ p.2.1) :
    at' L p x y = at' L (p.1 - a, p.2.1 - b, p.2.2) ((x + a) % L) ((y + b) % L) := by
  simp only [at', Nat.mod_add_mod]
  rw [show x + a + (p.1 - a) = x + p.1 by omega, show y + b + (p.2.1 - b) = y + p.2.1 by omega]

theorem pairSum_key (L : Nat) (ψ : Cfg → Int) (p q : Site) : pairSum L ψ (p, q) = pairSum L ψ (key p q) := by
  have h : pairSum L ψ (p, q) = pairSum L ψ ((p.1 - min p.1 q.1, p.2.1 - min p.2.1 q.2.1, p.2.2), (q.1 - min p.1 q.1, q.2.1 - min p.2.1 q.2.1, q.2.2)) := by
    unfold pairSum
    refine Eq.trans ?_ (cell_shift L (min p.1 q.1) (min p.2.1 q.2.1) (fun x y => corr (sites L) ψ
      (at' L (p.1 - min p.1 q.1, p.2.1 - min p.2.1 q.2.1, p.2.2) x y) (at' L (q.1 - min p.1 q.1, q.2.1 - min p.2.1 q.2.1, q.2.2) x y)))
    unfold cellSum
    apply total_congr; intro x _; apply total_congr; intro y _
    dsimp only
    rw [← at_shift L p _ _ x y (Nat.min_le_left _ _) (Nat.min_le_left _ _), ← at_shift L q _ _ x y (Nat.min_le_right _ _) (Nat.min_le_right _ _)]
  rw [h, key]
  simp only
  split
  · rfl
  · exact pairSum_comm L ψ _ _

theorem mod_inj {L d e x : Nat} (hd : d < L) (he : e < L) (h : (x + d) % L = (x + e) % L) : d = e := by
  have key : ∀ d < L, (x + d) % L = if x % L + d < L then x % L + d else x % L + d - L := by
    intro d hd
    have hx : x % L < L := Nat.mod_lt _ (by omega)
    rw [Nat.add_mod, Nat.mod_eq_of_lt hd]
    split
    · next h => exact Nat.mod_eq_of_lt h
    · next h => rw [Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt (by omega)]
  rw [key d hd, key e he] at h
  split at h <;> split at h <;> omega

theorem nodup_map {I J : Type} (g : I → J) : ∀ (xs : List I), xs.Nodup → (∀ a ∈ xs, ∀ b ∈ xs, g a = g b → a = b) → (xs.map g).Nodup
  | [], _, _ => by simp
  | x :: xs, h, hi => by
    rw [List.nodup_cons] at h
    rw [List.map_cons, List.nodup_cons]
    refine ⟨?_, nodup_map g xs h.2 (fun a ha b hb => hi a (by simp [ha]) b (by simp [hb]))⟩
    intro hm
    obtain ⟨b, hb, e⟩ := List.mem_map.mp hm
    exact h.1 (hi b (by simp [hb]) x (by simp) e ▸ hb)

/-! ## Collecting equal pair classes -/

def allPairs : List (Int × (Site × Site)) :=
  copies.flatMap (fun C => ws.map (fun w => (w.1, key (C.getD w.2.1 (0, 0, 0)) (C.getD w.2.2 (0, 0, 0)))))
def selfKeys : List (Site × Site) := [((0,0,0),(0,0,0)), ((0,0,1),(0,0,1)), ((0,0,2),(0,0,2))]
def rest : List (Site × Site) := ((allPairs.map (·.2)).eraseDups).filter (fun k => !(bonds ++ selfKeys).contains k)
def keys : List (Site × Site) := bonds ++ selfKeys ++ rest
def weight (k : Site × Site) : Int := total allPairs (fun t => if t.2 = k then t.1 else 0)

theorem keys_nodup : keys.Nodup := by decide +kernel
theorem keys_cover : ∀ t ∈ allPairs, t.2 ∈ keys := by
  have h : allPairs.all (fun t => keys.contains t.2) = true := by decide +kernel
  intro t ht
  exact List.contains_iff_mem.mp (List.all_eq_true.mp h t ht)
/-- Every bond of the lattice receives the same weight. -/
theorem weight_bonds : ∀ k ∈ bonds, weight k = 120000 := by decide +kernel
theorem weight_self : ∀ k ∈ selfKeys, weight k = -5256 := by decide +kernel
/-- All other pair classes cancel exactly. -/
theorem weight_rest : ∀ k ∈ rest, weight k = 0 := by decide +kernel

theorem collect (f : Site × Site → Int) : total allPairs (fun t => t.1 * f t.2) = total keys (fun k => weight k * f k) := by
  have h : ∀ k ∈ keys, weight k * f k = total allPairs (fun t => (if t.2 = k then t.1 else 0) * f k) := by
    intro k _; rw [weight, Int.mul_comm, ← total_mul]; exact total_congr (fun t _ => Int.mul_comm _ _)
  rw [total_congr h, total_comm]
  apply total_congr
  intro t ht
  exact (total_ite keys t.2 t.1 f keys_nodup (keys_cover t ht)).symm

theorem cellSum_const (L : Nat) (c : Int) : cellSum L (fun _ _ => c) = ((L * L : Nat) : Int) * c := by
  have h : ∀ (n : Nat) (c : Int), total (List.range n) (fun _ => c) = (n : Int) * c := by
    intro n c; induction n with
    | zero => simp
    | succ n ih => rw [total_range_succ, ih]; push_cast; rw [Int.add_mul]; omega
  unfold cellSum
  rw [h, h]; push_cast; rw [Int.mul_assoc]

theorem cellSum_total {I : Type} (L : Nat) (xs : List I) (f : I → Nat → Nat → Int) :
    cellSum L (fun x y => total xs (fun i => f i x y)) = total xs (fun i => cellSum L (f i)) := by
  unfold cellSum
  rw [← total_comm (List.range L) xs]
  exact total_congr (fun x _ => total_comm _ _ _)

theorem cellSum_mul (L : Nat) (c : Int) (f : Nat → Nat → Int) : cellSum L (fun x y => c * f x y) = c * cellSum L f := by
  simp only [cellSum, total_mul]

/-- The sum of all placed copies of the positive cluster operator is nonnegative. -/
theorem placed_nonneg (L : Nat) (hL : 3 ≤ L) (ψ : Cfg → Int) : 0 ≤ total allPairs (fun t => t.1 * pairSum L ψ t.2) := by
  rw [allPairs, total_flatMap]
  apply total_nonneg
  intro C hC
  obtain ⟨hlen, hnd, hof⟩ := index_ok C hC
  rw [total_map]
  have h1 : total ws (fun w => w.1 * pairSum L ψ (key (C.getD w.2.1 (0, 0, 0)) (C.getD w.2.2 (0, 0, 0)))) =
      cellSum L (fun x y => total ws (fun w => w.1 * corr (sites L) ψ (at' L (C.getD w.2.1 (0, 0, 0)) x y) (at' L (C.getD w.2.2 (0, 0, 0)) x y))) := by
    rw [cellSum_total]
    apply total_congr; intro w _
    rw [← pairSum_key, cellSum_mul]; rfl
  show 0 ≤ total ws (fun w => w.1 * pairSum L ψ (key (C.getD w.2.1 (0, 0, 0)) (C.getD w.2.2 (0, 0, 0))))
  rw [h1]
  unfold cellSum
  apply total_nonneg; intro x _; apply total_nonneg; intro y _
  have hlen' : (C.map (fun p => at' L p x y)).length = 7 := by simp [hlen]
  have h2 := cluster_nonneg (sites L) ψ (C.map (fun p => at' L p x y)) ws ?_ ?_ ?_ ?_
  · refine Int.le_trans h2 (Int.le_of_eq (total_congr ?_))
    intro w hw
    obtain ⟨hi, hj⟩ := word_ok w hw
    have hi' : w.2.1 < C.length := by omega
    have hj' : w.2.2 < C.length := by omega
    simp [List.getD, hi', hj']
  · intro a ha
    obtain ⟨p, hp, rfl⟩ := List.mem_map.mp ha
    have := (hof p hp).2.2
    simp only [sites, List.mem_flatMap, List.mem_map, List.mem_range, at']
    exact ⟨_, Nat.mod_lt _ (by omega), _, Nat.mod_lt _ (by omega), _, this, rfl⟩
  · apply nodup_map _ _ hnd
    intro a ha b hb e
    have oa := hof a ha; have ob := hof b hb
    simp only [at', Prod.mk.injEq] at e
    have e1 := mod_inj (L := L) (by omega) (by omega) e.1
    have e2 := mod_inj (L := L) (by omega) (by omega) e.2.1
    exact Prod.ext e1 (Prod.ext e2 e.2.2)
  · rw [hlen']; exact word_ok
  · rw [hlen']; exact cert_ok

/-- **Kagome lower bound.** For every `L ≥ 3` and every integer wave function `ψ` on the `L × L` torus with `3 L²` spins,
`⟨ψ, H ψ⟩ ≥ -(4781/10000) · 3 L² · ⟨ψ, ψ⟩`. -/
theorem kagome_energy_bound (L : Nat) (hL : 3 ≤ L) (ψ : Cfg → Int) :
    4 * (-4781) * ((3 * (L * L) : Nat) : Int) * normSq L ψ ≤ 10000 * energy4 L ψ := by
  have h := placed_nonneg L hL ψ
  rw [collect (pairSum L ψ)] at h
  simp only [keys, total_append] at h
  rw [total_congr (g := fun k => 120000 * pairSum L ψ k) (fun k hk => by rw [weight_bonds k hk]),
    total_congr (xs := selfKeys) (g := fun k => -5256 * pairSum L ψ k) (fun k hk => by rw [weight_self k hk]),
    total_congr (xs := rest) (g := fun _ => 0) (fun k hk => by rw [weight_rest k hk]; simp), total_zero, total_mul, total_mul] at h
  have hs : ∀ k ∈ selfKeys, pairSum L ψ k = ((L * L : Nat) : Int) * normSq L ψ := by
    intro k hk
    have : k.1 = k.2 := by revert k; decide
    simp only [pairSum, this, corr_self, cellSum_const]
  rw [total_congr (xs := selfKeys) hs] at h
  have he : energy4 L ψ = 2 * total bonds (pairSum L ψ) - 6 * (((L * L : Nat) : Int) * normSq L ψ) := by
    unfold energy4
    rw [cellSum_total]
    have : ∀ b ∈ bonds, cellSum L (fun x y => 2 * corr (sites L) ψ (at' L b.1 x y) (at' L b.2 x y) - normSq L ψ) =
        2 * pairSum L ψ b + (-1) * (((L * L : Nat) : Int) * normSq L ψ) := by
      intro b _
      rw [← cellSum_const, pairSum, ← cellSum_mul, ← cellSum_mul]
      unfold cellSum
      rw [← total_add]; apply total_congr; intro x _
      rw [← total_add]; apply total_congr; intro y _
      dsimp only; omega
    rw [total_congr this, total_add, total_mul]
    simp only [bonds, total_cons, total_nil]; omega
  rw [he]
  have e3 : 4 * (-4781) * ((3 * (L * L) : Nat) : Int) * normSq L ψ = -57372 * (((L * L : Nat) : Int) * normSq L ψ) := by
    push_cast; grind
  rw [e3]
  simp only [selfKeys, total_cons, total_nil] at h
  omega

end Kagome
