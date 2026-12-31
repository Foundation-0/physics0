import Init

/-!
# Doped square-lattice Hubbard model: a translation-invariant sum-of-squares lower bound

Everything is stated over an arbitrary ordered commutative ring `K` (in particular the reals), so that the
expectation values of a state are not assumed rational.  Only `Init` is imported.
-/

namespace HubbardDoped

open Lean.Grind

attribute [local instance] Semiring.natCast Ring.intCast
set_option linter.unusedSectionVars false

section Order
variable {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K] [OrderedRing K]

theorem mul_nonneg' {a b : K} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ a * b := OrderedRing.mul_nonneg ha hb

theorem intCast_nonneg {n : Int} (h : 0 ≤ n) : (0 : K) ≤ (n : K) := by
  have := OrderedRing.nonneg_intCast_of_nonneg (R := K) n h
  exact this

/-! ## Finite sums -/

/-- Sum of `f` over a list. -/
def total {I : Type} (xs : List I) (f : I → K) : K := xs.foldr (fun x a => f x + a) 0

@[simp] theorem total_nil {I : Type} (f : I → K) : total [] f = 0 := rfl
@[simp] theorem total_cons {I : Type} (x : I) (xs : List I) (f : I → K) :
    total (x :: xs) f = f x + total xs f := rfl

theorem total_append {I : Type} (xs ys : List I) (f : I → K) :
    total (xs ++ ys) f = total xs f + total ys f := by
  induction xs with
  | nil => simp; grind
  | cons x xs ih => simp [ih]; grind

theorem total_nonneg {I : Type} {xs : List I} {f : I → K} (h : ∀ i ∈ xs, 0 ≤ f i) : 0 ≤ total xs f := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have h1 := h x (by simp)
    have h2 := ih (fun i hi => h i (by simp [hi]))
    simp; grind

theorem total_congr {I : Type} {xs : List I} {f g : I → K} (h : ∀ i ∈ xs, f i = g i) : total xs f = total xs g := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [h x (by simp), ih (fun i hi => h i (by simp [hi]))]

theorem total_add {I : Type} (xs : List I) (f g : I → K) :
    total xs (fun i => f i + g i) = total xs f + total xs g := by
  induction xs with
  | nil => simp; grind
  | cons x xs ih => simp [ih]; grind

theorem total_mul {I : Type} (xs : List I) (f : I → K) (a : K) :
    total xs (fun i => a * f i) = a * total xs f := by
  induction xs with
  | nil => simp; grind
  | cons x xs ih => simp [ih]; grind

theorem total_zero {I : Type} (xs : List I) : total xs (fun _ => (0 : K)) = 0 := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [ih]; grind

theorem total_mul_zero {I : Type} (xs : List I) (f : I → K) : total xs (fun i => f i * (0 : K)) = 0 := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [ih]; grind

theorem total_swap {I J : Type} (xs : List I) (ys : List J) (f : I → J → K) :
    total xs (fun i => total ys (f i)) = total ys (fun j => total xs (fun i => f i j)) := by
  induction xs with
  | nil => simp [total_zero]
  | cons x xs ih => simp [ih, total_add]

/-! ## Torus sum to energy per site, and the infinite-volume limit -/

/-- Operator splitting: if every translated local term has expectation at least `e`, then the
energy of a torus with those translates is at least `e` times the number of sites. -/
theorem torus_split {I : Type} (sites : List I) (h : I → K) (e : K) (loc : ∀ i ∈ sites, e ≤ h i) :
    (sites.length : K) * e ≤ total sites h := by
  induction sites with
  | nil => simp; grind
  | cons x xs ih =>
    have h1 := loc x (by simp)
    have h2 := ih (fun i hi => loc i (by simp [hi]))
    have h3 : (((x :: xs).length : Nat) : K) = (xs.length : K) + 1 := by
      simp [List.length_cons]; grind
    rw [h3]; simp; grind

/-- A bound valid on every large torus survives the infinite-volume limit. -/
theorem limit_lower {E : Nat → K} {e einf : K} (N : Nat) (fin : ∀ L, N ≤ L → e ≤ E L)
    (lim : ∀ d : K, 0 < d → ∃ M, ∀ L, M ≤ L → E L ≤ einf + d) : ∀ d : K, 0 < d → e ≤ einf + d := by
  intro d hd
  obtain ⟨M, hM⟩ := lim d hd
  have h1 := fin (max N M) (Nat.le_max_left _ _)
  have h2 := hM (max N M) (Nat.le_max_right _ _)
  exact Std.IsPreorder.le_trans _ _ _ h1 h2

/-! ## Positive functionals give positive moment matrices -/

/-- For a positive functional `w` on operators, `sum_ij v_i v_j w(o_i* o_j)` is nonnegative.
`pr i j` stands for `o_i* o_j`; `sq v` stands for `O* O` with `O = sum v_i o_i`. -/
theorem moment_nonneg {I : Type} (ops : List I) (m : I → I → K) (v : I → K) (sq : K)
    (expand : sq = total ops (fun i => total ops (fun j => v i * v j * m i j))) (pos : 0 ≤ sq) :
    0 ≤ total ops (fun i => total ops (fun j => v i * v j * m i j)) := by rw [← expand]; exact pos

/-! ## Explicit certificates, stored class by class -/

/-- A sparse entry `(i, j, f)` of one coefficient matrix. -/
structure Entry where
  i : Nat
  j : Nat
  f : Int

/-- `dot y k [g0, g1, ..] = g0 * y k + g1 * y (k+1) + ..` -/
def dot (y : Nat → K) : Nat → List Int → K
  | _, [] => 0
  | k, g :: gs => (g : K) * y k + dot y (k+1) gs

/-- The quadratic form `sum_a y_a sum_(i,j,f) f v_i v_j` of the moment matrix at `v`. -/
def form (y : Nat → K) (v : Nat → K) : Nat → List (List Entry) → K
  | _, [] => 0
  | k, es :: rest => y k * total es (fun e => (e.f : K) * (v e.i * v e.j)) + form y v (k+1) rest

/-- Integer sum over a list. -/
def isum {I : Type} (f : I → Int) : List I → Int
  | [] => 0
  | x :: xs => f x + isum f xs

/-- One moment block: its coefficient matrices and an integer lower triangular factor with integer pivots.
`low i k` is the entry in row `i`, column `k`, and is used only for `k ≤ i`. -/
structure Block where
  mats : List (List Entry)
  size : Nat
  low : Nat → Nat → Int
  piv : Nat → Int

/-- Column `k` of the factor. -/
def Block.col (b : Block) (k i : Nat) : Int := if k ≤ i then b.low i k else 0

/-- `Q_ij = sum_k D_k L_ik L_jk`, the matrix `L D L^T`. -/
def Block.q (b : Block) (i j : Nat) : Int :=
  isum (fun k => b.piv k * (b.col k i * b.col k j)) (List.range b.size)

/-- The same entry computed from the first `min(i, j) + 1` columns only. -/
def Block.qfast (b : Block) (i j : Nat) : Int :=
  isum (fun k => b.piv k * (b.low i k * b.low j k)) (List.range (min (min i j + 1) b.size))

/-- gradient `a ↦ <F_a, Q>`, with `Q` read from a table. -/
def grad (q : Nat → Nat → Int) (mats : List (List Entry)) : List Int :=
  mats.map (isum (fun e => e.f * q e.i e.j))

theorem isum_append {I : Type} (f : I → Int) (xs ys : List I) : isum f (xs ++ ys) = isum f xs + isum f ys := by
  induction xs with
  | nil => simp [isum]
  | cons x xs ih => simp only [List.cons_append, isum, ih]; omega

/-- Trailing zero terms may be dropped. -/
theorem isum_range_trim (f : Nat → Int) (m n : Nat) (h : m ≤ n) (z : ∀ k, m ≤ k → k < n → f k = 0) :
    isum f (List.range n) = isum f (List.range m) := by
  induction n with
  | zero => have : m = 0 := by omega
            rw [this]
  | succ n ih =>
    by_cases e : m = n + 1
    · rw [e]
    · rw [List.range_succ, isum_append, ih (by omega) (fun k h1 h2 => z k h1 (by omega))]
      simp only [isum, z n (by omega) (by omega)]; omega

theorem isum_congr {I : Type} {f g : I → Int} {xs : List I} (h : ∀ i ∈ xs, f i = g i) : isum f xs = isum g xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp only [isum, h x (by simp), ih (fun i hi => h i (by simp [hi]))]

theorem Block.qfast_eq (b : Block) : b.qfast = b.q := by
  funext i j
  unfold Block.qfast Block.q
  rw [isum_range_trim _ (min (min i j + 1) b.size) b.size (by omega)]
  · apply isum_congr
    intro k hk
    have : k < min (min i j + 1) b.size := List.mem_range.mp hk
    simp only [Block.col, show k ≤ i by omega, show k ≤ j by omega, ite_true]
  · intro k hk hn
    have : i < k ∨ j < k := by omega
    cases this with
    | inl h => simp only [Block.col, show ¬ k ≤ i by omega, ite_false]; simp
    | inr h => simp only [Block.col, show ¬ k ≤ j by omega, ite_false]; simp

theorem cast_isum {I : Type} (f : I → Int) (xs : List I) :
    ((isum f xs : Int) : K) = total xs (fun x => ((f x : Int) : K)) := by
  induction xs with
  | nil => simp [isum]; exact Ring.intCast_zero
  | cons x xs ih => simp only [isum, total_cons, ← ih]; exact Ring.intCast_add _ _

theorem form_total (y : Nat → K) (b : Block) (ks : List Nat) (k : Nat) (mats : List (List Entry)) :
    total ks (fun c => (b.piv c : K) * form y (fun i => (b.col c i : K)) k mats)
      = dot y k (grad (fun i j => isum (fun c => b.piv c * (b.col c i * b.col c j)) ks) mats) := by
  induction mats generalizing k with
  | nil =>
    simp only [form, grad, List.map_nil, dot]
    exact total_mul_zero _ _
  | cons es rest ih =>
    have h1 : total ks (fun c => (b.piv c : K) * form y (fun i => (b.col c i : K)) k (es :: rest))
        = total ks (fun c => y k * total es (fun e => (e.f : K) * ((b.piv c : K) * ((b.col c e.i : K) * (b.col c e.j : K)))))
          + total ks (fun c => (b.piv c : K) * form y (fun i => (b.col c i : K)) (k+1) rest) := by
      rw [← total_add]
      apply total_congr
      intro c _
      have : total es (fun e => (e.f : K) * ((b.piv c : K) * ((b.col c e.i : K) * (b.col c e.j : K))))
          = (b.piv c : K) * total es (fun e => (e.f : K) * ((b.col c e.i : K) * (b.col c e.j : K))) := by
        rw [← total_mul]; apply total_congr; intro e _; grind
      simp only [form, this]; grind
    rw [h1, ih, total_mul, total_swap]
    simp only [grad, List.map_cons, dot]
    have h2 : total es (fun e => total ks (fun c => (e.f : K) * ((b.piv c : K) * ((b.col c e.i : K) * (b.col c e.j : K)))))
        = ((isum (fun e => e.f * isum (fun c => b.piv c * (b.col c e.i * b.col c e.j)) ks) es : Int) : K) := by
      rw [cast_isum]
      apply total_congr
      intro e _
      rw [total_mul, Ring.intCast_mul, cast_isum]
      congr 1
      apply total_congr
      intro c _
      rw [Ring.intCast_mul, Ring.intCast_mul]
    rw [h2]; grind

end Order
section Cert
variable {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K] [OrderedRing K]

/-- Coordinatewise sum of integer vectors, the shorter one padded by zeros. -/
def vadd : List Int → List Int → List Int
  | [], bs => bs
  | a :: as, [] => a :: as
  | a :: as, b :: bs => (a + b) :: vadd as bs

theorem dot_vadd (y : Nat → K) (k : Nat) (a b : List Int) : dot y k (vadd a b) = dot y k a + dot y k b := by
  induction a generalizing k b with
  | nil => simp only [vadd, dot]; grind
  | cons x xs ih =>
    cases b with
    | nil => simp only [vadd, dot]; grind
    | cons z zs => simp only [vadd, dot, ih, Ring.intCast_add]; grind

/-- Negated scalar multiple. -/
def vscale (s : Int) (a : List Int) : List Int := a.map (fun x => s * x)

theorem dot_vscale (y : Nat → K) (s : Int) (k : Nat) (a : List Int) : dot y k (vscale s a) = (s : K) * dot y k a := by
  induction a generalizing k with
  | nil => simp only [vscale, List.map_nil, dot]; grind
  | cons x xs ih =>
    have h := ih (k+1)
    simp only [vscale] at h
    simp only [vscale, List.map_cons, dot, h, Ring.intCast_mul]; grind

/-- Add `v` at position `a`. -/
def addAt : Nat → Int → List Int → List Int
  | 0, v, [] => [v]
  | 0, v, g :: gs => (g + v) :: gs
  | n+1, v, [] => 0 :: addAt n v []
  | n+1, v, g :: gs => g :: addAt n v gs

theorem dot_addAt (y : Nat → K) (a : Nat) (v : Int) (k : Nat) (l : List Int) :
    dot y k (addAt a v l) = dot y k l + (v : K) * y (k + a) := by
  induction a generalizing k l with
  | zero =>
    cases l with
    | nil => simp only [addAt, dot, Nat.add_zero]; grind
    | cons g gs => simp only [addAt, dot, Nat.add_zero, Ring.intCast_add]; grind
  | succ n ih =>
    have e : k + 1 + n = k + (n + 1) := by omega
    cases l with
    | nil => simp only [addAt, dot, ih, e, Ring.intCast_zero]; grind
    | cons g gs => simp only [addAt, dot, ih, e]; grind

/-- Value of a sparse linear form at `y`. -/
def rowval (y : Nat → K) (r : List (Nat × Int)) : K := total r (fun p => (p.2 : K) * y p.1)

def addRow (x : Int) : List (Nat × Int) → List Int → List Int
  | [], acc => acc
  | p :: r, acc => addAt p.1 (x * p.2) (addRow x r acc)

theorem dot_addRow (y : Nat → K) (x : Int) (r : List (Nat × Int)) (acc : List Int) :
    dot y 0 (addRow x r acc) = dot y 0 acc + (x : K) * rowval y r := by
  induction r with
  | nil => simp only [addRow, rowval, total_nil]; grind
  | cons p r ih =>
    simp only [rowval] at ih
    simp only [addRow, rowval, total_cons, dot_addAt, ih, Ring.intCast_mul, Nat.zero_add]; grind

def addRows : List (Int × List (Nat × Int)) → List Int → List Int
  | [], acc => acc
  | p :: rs, acc => addRow p.1 p.2 (addRows rs acc)

theorem dot_addRows (y : Nat → K) (rs : List (Int × List (Nat × Int))) (acc : List Int)
    (h : ∀ p ∈ rs, rowval y p.2 = 0) : dot y 0 (addRows rs acc) = dot y 0 acc := by
  induction rs with
  | nil => rfl
  | cons p rs ih =>
    have h1 := h p (by simp)
    have h2 := ih (fun q hq => h q (by simp [hq]))
    simp only [addRows, dot_addRow, h1, h2]; grind

/-- An explicit certificate: positivity blocks, multipliers of linear identities, objective, scale. -/
structure Cert where
  blocks : List Block
  rows : List (Int × List (Nat × Int))
  obj : List Int
  scale : Int

/-- `y` satisfies the relaxation: normalised, bounded by one, positive moment blocks, linear identities. -/
structure Feasible (c : Cert) (y : Nat → K) : Prop where
  one : y 0 = 1
  low : ∀ a, -1 ≤ y a
  high : ∀ a, y a ≤ 1
  psd : ∀ b ∈ c.blocks, ∀ v : Nat → K, 0 ≤ form y v 0 b.mats
  ident : ∀ p ∈ c.rows, rowval y p.2 = 0

/-- Sum of the block gradients. -/
def grads : List Block → List Int
  | [] => []
  | b :: bs => vadd (grad b.qfast b.mats) (grads bs)

/-- What is left of the scaled objective after all positive and vanishing terms are removed. -/
def Cert.resid (c : Cert) : List Int :=
  addRows c.rows (vadd (vscale c.scale c.obj) (vscale (-1) (grads c.blocks)))

theorem block_nonneg (y : Nat → K) (b : Block) (hp : ∀ k ∈ List.range b.size, 0 ≤ b.piv k)
    (psd : ∀ v : Nat → K, 0 ≤ form y v 0 b.mats) : 0 ≤ dot y 0 (grad b.q b.mats) := by
  have h := form_total y b (List.range b.size) 0 b.mats
  have e : (fun i j => isum (fun c => b.piv c * (b.col c i * b.col c j)) (List.range b.size)) = b.q := rfl
  rw [e] at h
  rw [← h]
  exact total_nonneg (fun k hk => mul_nonneg' (intCast_nonneg (hp k hk)) (psd _))

theorem grads_nonneg (y : Nat → K) (bs : List Block) (hp : ∀ b ∈ bs, ∀ k ∈ List.range b.size, 0 ≤ b.piv k)
    (psd : ∀ b ∈ bs, ∀ v : Nat → K, 0 ≤ form y v 0 b.mats) : 0 ≤ dot y 0 (grads bs) := by
  induction bs with
  | nil => simp only [grads, dot]; exact Std.IsPreorder.le_refl _
  | cons b bs ih =>
    have h1 := block_nonneg y b (hp b (by simp)) (psd b (by simp))
    have h2 := ih (fun q hq => hp q (by simp [hq])) (fun q hq => psd q (by simp [hq]))
    simp only [grads, dot_vadd, Block.qfast_eq]; grind

/-- Total absolute value. -/
def absSum : List Int → Int
  | [] => 0
  | x :: xs => (if 0 ≤ x then x else -x) + absSum xs

theorem dot_lower (y : Nat → K) (low : ∀ a, -1 ≤ y a) (high : ∀ a, y a ≤ 1) (k : Nat) (r : List Int) :
    -((absSum r : Int) : K) ≤ dot y k r := by
  induction r generalizing k with
  | nil => simp only [absSum, dot, Ring.intCast_zero]; grind
  | cons x xs ih =>
    have h := ih (k+1)
    have l := low k
    have u := high k
    simp only [absSum, dot, Ring.intCast_add]
    by_cases hx : 0 ≤ x
    · have hx' : (0 : K) ≤ (x : K) := intCast_nonneg hx
      have := mul_nonneg' hx' (show 0 ≤ y k + 1 by grind)
      simp only [hx, ite_true]; grind
    · have hx' : (0 : K) ≤ ((-x : Int) : K) := intCast_nonneg (by omega)
      have := mul_nonneg' hx' (show 0 ≤ 1 - y k by grind)
      simp only [hx, ite_false]
      rw [Ring.intCast_neg] at *; grind

/-- The kernel-evaluated test: positive pivots, positive scale, and the final integer inequality. -/
def Cert.check (c : Cert) (num den : Int) : Bool :=
  c.blocks.all (fun b => (List.range b.size).all (fun k => decide (0 < b.piv k))) &&
  decide (0 < c.scale) && decide (0 < den) &&
  match c.resid with
  | [] => false
  | r :: rs => decide (num * c.scale ≤ den * (r - absSum rs))

/-- **Dual certificate theorem.**  A certificate that passes the test bounds the objective from below
for every feasible `y` with values in any ordered commutative ring. -/
theorem cert_sound (c : Cert) (num den : Int) (ok : c.check num den = true) (y : Nat → K) (F : Feasible c y) :
    (num : K) ≤ (den : K) * dot y 0 c.obj := by
  unfold Cert.check at ok
  simp only [Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true] at ok
  obtain ⟨⟨⟨hp, hs⟩, hd⟩, hr⟩ := ok
  have g := grads_nonneg y c.blocks (fun b hb k hk => Int.le_of_lt (hp b hb k hk)) F.psd
  have r1 : dot y 0 c.resid = (c.scale : K) * dot y 0 c.obj - dot y 0 (grads c.blocks) := by
    unfold Cert.resid
    rw [dot_addRows y c.rows _ F.ident, dot_vadd, dot_vscale, dot_vscale, Ring.intCast_neg, Ring.intCast_one]; grind
  revert hr
  cases e : c.resid with
  | nil => intro hr; simp at hr
  | cons r rs =>
    intro hr
    simp only [decide_eq_true_eq] at hr
    rw [e] at r1
    simp only [dot, F.one] at r1
    have t := dot_lower y F.low F.high 1 rs
    have q1 : ((r - absSum rs : Int) : K) ≤ (c.scale : K) * dot y 0 c.obj := by
      rw [Ring.intCast_sub]
      have e1 : (0 + 1 : Nat) = 1 := rfl
      rw [e1] at r1; grind
    have q2 : (0 : K) ≤ ((den * (r - absSum rs) - num * c.scale : Int) : K) := intCast_nonneg (by omega)
    have hd' : (0 : K) ≤ (den : K) := intCast_nonneg (by omega)
    have q3 := mul_nonneg' hd' (show 0 ≤ (c.scale : K) * dot y 0 c.obj - ((r - absSum rs : Int) : K) by grind)
    rw [Ring.intCast_sub, Ring.intCast_mul, Ring.intCast_mul] at q2
    have q4 : (0 : K) ≤ (c.scale : K) * ((den : K) * dot y 0 c.obj - (num : K)) := by grind
    have hs' : (1 : K) ≤ (c.scale : K) := by
      have : (0 : K) ≤ ((c.scale - 1 : Int) : K) := intCast_nonneg (by omega)
      rw [Ring.intCast_sub, Ring.intCast_one] at this; grind
    by_cases hneg : (num : K) ≤ (den : K) * dot y 0 c.obj
    · exact hneg
    · exfalso
      have h1 : (den : K) * dot y 0 c.obj - (num : K) < 0 := by grind
      have h2 := mul_nonneg' (show 0 ≤ (c.scale : K) - 1 by grind) (show 0 ≤ (num : K) - (den : K) * dot y 0 c.obj by grind)
      grind

end Cert
/-! ## Data

Every factor is packed into one natural number, `44` bits per entry with offset `2^43`. -/

/-- Split a natural number into `fuel` fields of 24 bits. -/
def fields : Nat → Nat → List Nat
  | 0, _ => []
  | fuel + 1, N => N % 16777216 :: fields fuel (N / 16777216)

/-- Decode the coefficient matrices: field `0` closes a class, any other field is
`1 + i + 64 j + 4096 (f + 2048)`. -/
def classes : List Nat → List Entry → List (List Entry)
  | [], _ => []
  | 0 :: r, acc => acc :: classes r []
  | (x + 1) :: r, acc => classes r (⟨x % 64, x / 64 % 64, Int.ofNat (x / 4096) - 2048⟩ :: acc)

/-- A block with factor unpacked from `N` and matrices from the `len` fields of `M`; all pivots are one.
The soundness theorem holds for whatever these numbers decode to. -/
def blk (n : Nat) (N : Nat) (len : Nat) (M : Nat) : Block where
  mats := classes (fields len M) []
  size := n
  low := fun i k => Int.ofNat ((N >>> (44 * (i * n + k))) % 17592186044416) - 8796093022208
  piv := fun _ => 1

/-- sector m1, irrep/spin label A1/1, size 15 -/
def b0 : Block := blk 15 0x8000011e1187ffff890caa80000acc28680000306e367fffff83b8f7fffff11846800000274707ffff1f951680001e27166800037f877c8001d591ce77ffa8da7c567ffd6a1731080082931a4f7fff7f5ac308000000000080000075ba47fffffc1e797fffffdb64b8000000c2648000001d6ff8000000d24680000023cdc7ffffd66f0e80000a0d59e7fffe9da00c8000a46ef11800014a3f787fffd0918a87ffff5862d680000000000800000000008000006c50d8000001b0c9800000045308000000a977800000100047fffff4c24d7fffff9105980000b33cde8000069140180001f09caa7ffff5de8f480007cd64c7800038e8aac800000000008000000000080000000000800000c9f6c7ffffffe9a87fffffcad058000004baaf80000064f3a8000004751b7ffffe15a547fffefc8a59800001dfe4d7ffffd24a0d7ffff13cade80000f182b980000000000800000000008000000000080000000000800000835967fffff9d5a58000006c7587ffffec8bec7ffffac62f080002e8c1387ffff48584680004832fcf8000282803180000ef013b7fffb903b328000000000080000000000800000000008000000000080000000000800000109d080000015ab87ffffff0d477fffffc07a98000022b09b7ffffc3d73f800004277a3800000cc9a580000840a6f80000e440048000000000080000000000800000000008000000000080000000000800000000008000001b2c88000000107d7fffffea996800000c16e87ffffaf863e800004b26068000009ac728000039549e80000aecdb780000000000800000000008000000000080000000000800000000008000000000080000000000800001a1d4f8000053ffa07fffd1bce6280000fb1e6d80001fff08a7fffee57e60800072da4f97fff305e0888000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800004d76c97fffdba3c0380001bc2b0880000c207f57fffd418cf58000184cf248000770aacd800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800009950c08000079b9368000033c0857fffe3fa892800001d584d80002152b28800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000193e7d37fff6a336a880004adc2cd8001682d57a8000506e1e380000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000aa2cfc27fffc38bbe67fff057554c7fff57e865a800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800016e57d780008dbfce57fffe19f8458000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080002ffe3b17fffe5dda78800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080004b89bd2
  683 0x7fc2cc0000008042cc0000008182cd0000008302cd0000007f82cc0000008082cc0000007fc24a7f820a7fc2090000007f824a7f020a7f82090000007f434e7e830e81830d80428b0000007e834e7d030e83030d80828b0000007f024a81020a7fc20900000081024e81024d7f024b7f820e7f820d80820b0000007e024e7e024d82024b81020e81020d7f020b0000007e024a82020a7f820900000080824a7f820a7f02090000007fc24a81020a7f02090000007d020a81820900000081820c0000007f824e7f824d80824b7e020e82820d7f020b0000007f824e7f824d80824b82820e7e020d80820b00000081024e81024d7f024b7b020e84020d7f020b00000083020c00000081024a7f020a7e020900000081024e81024d7f024b84020e7b020d82020b0000007a020a8302090000007f824a82020a7e02090000007f434e7e830e81830d8042cc80428b81824a81820f7e820a7f42097e81ce0000007f018a7f01890000007f018a82018900000082018a7f018900000081018b0000007f018e7f018d0000007f01ca7f01c981018e81018d00000081018c0000007f018e82018d00000082018e7f018d0000007f01ca8201c97e018e81018d0000008201ca7f01c981018e7e018d0000008101cb81018c0000007f01ce7f01cd81018a8101890000008101cc81018b0000007f01ce8201cd7e018a8101890000008201ce7f01cd81018a7e01890000008041460000007f814a7f81490000008081480000007f814a81014900000081014a7f814900000080814b0000008101470000007f814e7f814d0000007f014e7f014d0000007f81ca7f81c980814e80814d00000080814c0000007f814e81014d00000081014e7f814d0000008041c880818780814f00000082014e7f014d0000007f81ca8101c97f014e80814d0000007f014e82014d00000081014c0000008101ca7f81c980814e7f014d0000008081cb80814c0000007f014a7f014900000081014b00000082014a7f01490000007f014a8201490000008101888101480000008041878081460000007f81ce7f81cd80814a8081490000008081cc80814b0000007f81ce8101cd7f014a8081490000008101ce7f81cd80814a7f01490000008182cd81824e81824d7e824b7d020e81820d8081cf8101888081480000008081c880818f8101470000007fc34e7f830e7fc30d7fc24a7f820a7fc2097f810a7f81098080ce8080cd0000007ec34e82030e7ec30d7ec24a82020a7ec20980810a7f01098100ce7f80cd00000081034e7d830e81030d81024a7d820a8102097f010a8081097f80ce8100cd0000007f82cf7f81cb80810c8080cb0000007f00ca7f00c981008e81008d0000008100ca7e00c982008e7f008d0000007e00ca8100c97f008e82008d0000008100cb81008c0000007f834e7f030e7f830d8100ce8100cd7f008a7f00890000007d02ce8302cd8100cc81008b00000082034e7b030e82030d7f00ce8200cd7e008a8100890000007d834e84030e7d830d8200ce7f00cd81008a7e00890000008080460000007f804a7f804900000080804a7f00490000007f004a80804900000080804b0000007f804e7f804d0000007f80ca7f80c980804e80804d00000080804c00000080804e7f004d0000007f004e80804d0000008080ca7f00c981004e7f804d0000007f00ca8080c97f804e81004d0000008080cb80804c00000080434e80830e80430d7f80ce7f80cd80804a8080490000007e82ce8182cd8080cc80804b0000007f034e82830e7f030d8080ce7f00cd81004a7f804900000081434e7e030e81430d7f00ce8080cd7f804a8100490000007ff38f7fc2cc7fc28b7fc1c87fc1877fc14680210f8080c88080878080460000008100060000007f000a7f000900000081008681004781000800000081000a7e00090000007e000a81000900000081000b0000008080c68080488100070000008100078100060000007f000a7f000900000080808781004681000800000081000a7e00090000007e000a81000900000081000b0000007f000e7f000d0000007f000e7f000d0000007f004a7f004981000e81000d0000007f008a7f008981000e81000d00000081000c00000081000e7e000d00000081000c00000081000e7e000d0000007e000e81000d0000007e000e81000d00000081004a7e004982000e7f000d00000081008a7e008982000e7f000d0000007e004a8100497f000e82000d00000081004b81000c0000007e008a8100897f000e82000d00000081008b81000c00000081004e81004d7f000a7f000900000081004c81000b0000007f004e82004d7e000a81000900000082004e7f004d81000a7e00090000008081068080c881008780804f8100080000008100c78100c681008881004881000f8100078100060000007f008e7f008d81000a81000900000081008c81000b00000081008e7e008d82000a7f00090000007e008e81008d7f000a8200090000008081078100c880808f8100868100478100080000007e834f81830f7e82ce8182cd7e824b81820b7e81ca8181c981810e7e810d80810b8081088080cf8080cc8180ca7e80c98100c78080c68100888080488100078100060000008080010000008100020000008040428080010000008080010000008080448100030000008100038100020000008040838080428100040000008100438100048100010000008100848100448100058100038100020000008080c48080858100438100048080010000008040c48080838080458100048080010000008080c58100848080448100038100020000008011058040c4804083804042808001000000

/-- sector m1, irrep/spin label A1/4, size 2 -/
def b1 : Block := blk 2 0x80000056b2a7fffffec93c8000000000080000019a44
  185 0x7fc0010000007f800100000080c0420000008180420000007fc0010000007f80020000008100020000007f80010000008080010000007fc0010000000000000000008100020000008100020000007e00020000000000008100010000007e00020000000000007f800100000080c04280c0010000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000007e80020000000000007fc0427fc0010000007f80427f80010000007f80427f80010000000000000000000000000000000000007f80420000000000007f00420000007f0042000000000000000000000000000000000000000000000000000000000000000000000000000000000000804042000000000000808042000000808042000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000

/-- sector m1, irrep/spin label A2/1, size 1 -/
def b2 : Block := blk 1 0x8000001c876
  21 0x8080010000000000007f80010000007f80010000000000000000000000008100010000000000007f80010000007f8001000000000000808001000000

/-- sector m1, irrep/spin label B1/1, size 11 -/
def b3 : Block := blk 11 0x80000013bc98000001aa327ffffff94bd7fffffffa1680000007c847ffffffd00e7fffffb4ab180000079a9480000481f5a8000026568d800007526cb800000000008000002203880000002f6380000000cee80000008244800000011807fffffe11f380000012b868000021d69980000115692800009acee68000000000080000000000800000b80c080000006a3d8000000b92e7fffffc726a7fffff2d723800000ce9087ffffa2f170800002f4ef280001a16b27800000000008000000000080000000000800000838a87ffffe712a9800000e513c80000a33c377fffeaa90557fffff3d6107fffcacfd9c7fffe77183e800000000008000000000080000000000800000000008000004522d7ffffffada17ffffee852c800002429098000028e091800006f61818000093331e800000000008000000000080000000000800000000008000000000080000042bab80000190ba97ffffcc6bf5800003fdbf17ffffae327980000b34431800000000008000000000080000000000800000000008000000000080000000000800005ad3917ffff4bfa40800001f5a657ffffc9dc757fff6fceba1800000000008000000000080000000000800000000008000000000080000000000800000000008000012d5918000038f383800007e81a5800013c365a8000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800007c09cb8000009588f800024e65188000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000050dc1a7fffd0a440480000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800017108cc
  563 0x7fc20900000080420900000081820a0000007d020a0000008082090000007f82090000007fc1877f81477fc1460000008081878101478081460000007f428b7e824b81824a8041c800000081828b83024b7d024a7f81c80000007f01878101477fc14600000081018b81018a7f01887f814b7f814a80814800000082018b82018a7e01887f014b7f014a8101480000008201877e01478081460000008081877f81477f01460000007fc1878101477f01460000007d01478181460000008181490000007f818b7f818a8081887e014b82814a7f01480000007f818b7f818a80818882814b7e014a8081480000007f018b7f018a81018885014b7c014a8101480000007d01490000007f01878101478201460000007f018b7f018a8101887c014b85014a7e01480000008601477d01460000008081877e01478201460000007f428b7e824b81824a8042098041c88181877e81477f41467e810b0000000000000000000000000000000000008101078101060000000000000000000000008101077e01060000007e01078101060000007f010800000081010b81010a0000007f010900000081010b7e010a0000007e010b81010a0000008040c40000007f80c77f80c60000008080c50000007f80c78100c60000008100c77f80c60000008080c80000000000007f80cb7f80ca0000008100cb8100ca0000007f81077f81068080cb8080ca0000008080c90000007f80cb8100ca0000008100cb7f80ca0000008041050000007e00cb8100ca0000007f81078101067f00cb8080ca0000008100cb7e00ca0000007f00c90000008101077f81068080cb7f00ca0000008081088080c90000008100c78100c60000007f00c80000007e00c78100c60000008100c77e00c60000007f00c50000007f80c40000007f810b7f810a8080c78080c60000008081098080c80000007f810b81010a7f00c78080c600000081010b7f810a8080c77f00c600000081820a81818b81818a7e81887d014b81814a8080c50000007f81050000007fc28b7f824b7fc24a7fc1877f81477fc14680808b80808a0000007ec28b82024b7ec24a7ec1878201477ec14681008b7f808a00000081028b7d824b81024a8101877d81478101467f808b81008a0000007f81088080880000008100878100860000007f00878200860000008200877f00860000007f008800000080828b81024b80824a7f008b7f008a00000083020b7d020a7f00890000007e028b85024b7e024a81008b7e008a00000082828b7c024b82824a7e008b81008a0000008080440000007f80477f80460000008080477f00460000007f00478080460000008080480000007f804b7f804a0000007f80877f808680804b80804a00000080804900000080804b7f004a0000007f004b80804a0000008080877f008681004b7f804a0000007f00878080867f804b81004a00000080808880804900000080428b80824b80424a7f808b7f808a8080478080460000007e820b81820a8080898080480000007f028b82824b7f024a80808b7f008a8100477f804600000081428b7e024b81424a7f008b80808a7f80478100460000007fc2097fc1c87fc1057fc0c48080858080440000008100040000007f00077f00060000008100050000008100077e00060000007e00078100060000008100080000008080848080450000007f00040000008100078100060000007f00447f00050000007f00078200060000008200077f00060000007f00080000007f000b7f000a00000081000b81000a0000008100478100467f000b7f000a00000081000b81000a00000081000900000081000b7e000a0000007f00090000007f000b82000a0000007e000b81000a00000082000b7f000a0000007f00478200467e000b81000a00000082000b7f000a0000008200477f004681000b7e000a0000007f00487f00090000007f000b82000a0000008100090000007f004b7f004a8100078100060000007f00497f000800000081004b7e004a8200077f00060000007e004b81004a7f00078200060000008080857f00050000007f00847f00457f00040000008100078100060000008100080000008200077f00060000007f00078200060000007f00858100050000007e820b81820a7e81888181487e81078181068080898180877e80868080848080458100040000008080010000008100020000008040428080010000007f80010000008080430000007f00020000007f80427f00030000008100037f00010000007f00437f00020000007f80838100037f80010000008040837f0003808001000000808043810002000000804083804042808001000000

/-- sector m1, irrep/spin label B1/4, size 2 -/
def b4 : Block := blk 2 0x8000002f3aa7fffffbac8380000000000800003327b8
  185 0x7fc00100000080800100000080c0420000007e80420000007fc0010000007f80020000007f00020000008080010000008080010000007fc0010000000000000000008100020000008100020000008200020000000000007f000100000082000200000000000080800100000080c04280c0010000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000007e80020000000000007fc0427fc0010000007f80427f80010000007f80427f8001000000000000000000000000000000000000808042000000000000810042000000810042000000000000000000000000000000000000000000000000000000000000000000000000000000000000804042000000000000808042000000808042000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000

/-- sector m1, irrep/spin label B2/1, size 3 -/
def b5 : Block := blk 3 0x800000a373080000024131800001afb69800000000008000002c23c7fffff7278880000000000800000000008000008639f
  128 0x7f80830000000000000000000000000000000000000000000000000000000000000000000000008040830000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000007fc0838080430000000000000000000000000000000000000000007f00030000008100030000000000008080430000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000007f00430000007f00030000000000000000000000000000000000008100030000008080010000000000007f80010000008080010000007f00020000008100020000008040420000007f00010000007f00020000008080010000007f80427f8001000000810002000000804042808001000000

/-- sector m1, irrep/spin label E/1, size 14 -/
def b6 : Block := blk 14 0x8000001bebb80000013e407fffffe901c7fffffffa838000000c4e1800000111de7fffffd5bfa80000009c927fffffd9feb8000059c8ee800002e249f80001226c447ffffc7bff180000c660418000000000080000028ce38000003a5697ffffff9ea47ffffff9d4f8000000219c800000170dc7fffffd819c7ffffff15f1800002e00a07fffff98e5180000b8416d7ffffc5f6ad80001110d2f80000000000800000000008000025959f7fffffd8d607fffff96d3a7fffff430a5800000267478000005cf178000005e2f87ffffffa61a80000382f36800016c6ccd7ffffca18d78000307d973800000000008000000000080000000000800001138b57ffffee622e8000012ca6080000590c7e7ffff9695827fffff16b627fffef06e7e7fffa64d0847fffac9a7918000120b6fb7fffdb7a7b5800000000008000000000080000000000800000000008000002ff00800000193cd7fffffac74c80000027fc27fffffeb7f1800004d8b17800005609ce800012503fd7ffffa9b1aa80000e97ed7800000000008000000000080000000000800000000008000000000080000068c9a800000ed6627ffffe6f68f7fffff6d3c9800005a56547fffefdeb9280000624bdf7ffffb20afe80001318e8c800000000008000000000080000000000800000000008000000000080000000000800003223a17ffffc99c597fffff395247ffffcee0e47fffd9ef27b80003f74d8f8000336b9ad7ffecbe5a76800000000008000000000080000000000800000000008000000000080000000000800000000008000010128d800000629fd80000089fdb800007e227b800018d0df380002a0c658800058e86cf8000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800001801c37ffff33a14580000915930800008b413f7fffe11017980001b7ed7380000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000836fea800001cf56080000a582f77ffffb298098000bf3fd448000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000346d5d80001b92552800002eb6f37fff86395618000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800016ba494800010ee3cc7fff837cc4780000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000b4acc48000109bdf38000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080003dde7c8
  543 0x8022cc0000007fe2cc0000007f42cd00000000000000000000000080224a80420a80220900000000000080634e80c30e7f430d7fe28b00000000000080824a7f820a8022090000007f824e7f824d80824b80420e80420d7fc20b0000000000000000007fc24a80420a80820900000080224a7f820a80820900000081820a7f42090000007f420c00000080424e80424d7fc24b81020e7ec20d80820b00000080424e80424d7fc24b7ec20e81020d7fc20b0000000000000000000000000000000000000000007fa34e7f430e80c30d8022cc80228b80c24a7f420a7fa2097f41ce00000080818a80818900000080818a7f01890000007f018a8081890000007f818b00000080818e80818d00000080818e80818d0000007f818c00000080818e7f018d0000007f018e80818d0000007f018e80818d00000080818e7f018d00000080818c00000080818a80818900000080818b0000007f018a80818900000080818a7f01890000007fe14600000080414a8041490000007fc14800000080414a7f81490000007f814a8041490000007fc14b0000007f814700000080414e80414d0000000000008041ca8041c980414e80414d0000007fc14c00000080414e7f814d0000007f814e80414d0000007fe1c80000000000008041ca7f81c97f814e80414d0000000000000000007f81ca8041c980414e7f814d0000007fc1cb80414c0000000000000000000000000000007f81880000007fc1870000008041ce8041cd80414a8041490000007fc1cc80414b0000008041ce7f81cd7f814a8041490000007f81ce8041cd80414a7f814900000080c2cd80c24e80c24d7f424b7e820e80c20d8081888041480000008081470000007fe34e7fc30e7fe30d7fe24a7fc20a7fe20980410e80410d0000007f634e81030e7f630d7f624a81020a7f620980810e7fc10d00000080834e7ec30e80830d80824a7ec20a8082097fc10e80810d0000007fc1cb80410b0000008080ce8080cd0000008100ce7f80cd0000007f80ce8100cd0000008080cc0000007f80ca7f80c90000008080cb0000007f00ca8080c90000008080ca7f00c90000007fc08600000080408a8040890000007fc08a80808900000080808a7fc0890000007fc08b00000080408e80408d00000080410a80410980408e80408d0000007fc08c0000007fc08e80808d00000080808e7fc08d0000007fc10a80810980808e7fc08d00000080810a7fc1097fc08e80808d0000007fc10b80408c0000007fe34e7fc30e7fe30d80410e80410d80408a80408900000080c2ce7f42cd7fc10c80408b00000080834e7ec30e80830d7fc10e80810d80808a7fc0890000007f634e81030e7f630d80810e7fc10d7fc08a8080890000007fe2cc7fe28b7fe1c87fc1877fe1468041088080c78040860000007f800600000080800a8080090000007f80c67f80877f80080000007f800a81000900000081000a7f80090000007f800b0000007fc1067fc0888080477f80070000007f80477f80467f800700000080804a8080490000007f80c77f80480000007f804a81004900000081004a7f80490000007f804b00000080800e80800d00000080804e80804d00000080804e80804d0000008080ca8080c980800e80800d0000007f800c0000007f800e81000d0000007f804c0000007f804e81004d00000081000e7f800d00000081004e7f804d00000081004e7f804d0000007f80ca8100c981000e7f800d0000007f804e81004d00000080804c0000008100ca7f80c97f800e81000d0000007f80cb80800c0000007f804a7f804900000080804b0000007f004a80804900000080804a7f00490000007fc1088080480000007f81077f80c87f80478080468080070000008080ce8080cd80800a8080090000007f80cc80800b0000007f80ce8100cd81000a7f80090000008100ce7f80cd7f800a8100090000008080c68080878080080000007f42ce80c2cd7f424b80c20b7f41ca80c1c980410c80c10a7f41098081078041068080c88040888080478080078080060000007fc0427fc0010000007f80030000007fe0838040427fc0010000007f80020000007fc0858080447f80040000007f80447f80437f80040000007fc0c47f80450000007f80847f80050000007f80c57f80448080438080040000008080848080058080020000007fe1058080457fc0428040010000008080c58040858080448080048080030000008021058040c4802083804042804001000000

/-- sector m1, irrep/spin label E/4, size 2 -/
def b7 : Block := blk 2 0x8000003d3a180000129ddb8000000000080000ab54ef
  174 0x8020010000000000007fa0420000000000008020010000008040020000000000000000007fc0010000008020010000000000000000007f80020000007f80020000000000000000000000000000000000000000008060428060010000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000007f40020000000000007fe0427fe0010000007fc0427fc0010000007fc0427fc0010000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000007fe0420000000000007fc0420000007fc042000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000

/-- sector p1, irrep/spin label A1/0, size 15 -/
def b8 : Block := blk 15 0x800000576f98000002e262800000099f280000000fe37fffff05ee880000013c1380000183c7e7ffffed9839800001df4fa800001969cc7ffffe28c2f8000845f5387fffdeda4737ffefe02e9d8002dd62118800000000008000001f2de800000071027ffffffe94480000008fdd800000050d67fffffe8ce27fffffc47948000004a7358000003e47f8000001ab2f800000633d280000c45918800004884b08000132d68d8000000000080000000000800000106157ffffffc68e80000000a5a80000000c387fffffce92e7ffffff4dd07ffffff7e0f7ffffffdfdf800000329497ffff67c49e7ffff2a8fe77ffff295c6f7fffca482fe80000000000800000000008000000000080000048697800000077c880000000f647ffffffbc877fffffa1b97800000740048000005f3f07fffffe2d8180001c67ea2800015d1990800016bf04a800004dd6b480000000000800000000008000000000080000000000800000eeb7e80000034d5a7fffff9a7f6800000b166c7fffff2e2337fffff3a2e68000002530a7fff7c0c4d180001df6c417fffd1e96f38000316b0848000000000080000000000800000000008000000000080000000000800000120e68000001a6a58000000370680000008207800000042e58000000dc2180000249587800001cdc0c800007ab0ae7ffff5af06e80000000000800000000008000000000080000000000800000000008000000000080000041db77ffffff8ada8000001f35f80000016e948000002191e80000c301878000047e15f8000085fddf7ffffca68078000000000080000000000800000000008000000000080000000000800000000008000000000080000084e4e7fffff6d4ff7fffff8184e7ffffff83b27fffb667a287fffa21e3d97fff0f841d680002a8a5b38000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000479d480000028948800000001e78000169d3697fffdb325387fffacbf6c87fff6bd27458000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000003291d8000000141280000956d1e8000078e3287fffe6a36d97fffd4ffa8d80000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800002787e680006093ffa80006f1db26800242d05df7ffc9a8be8680000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000419b2948000785ef4d80016ae5b067fff9941e1380000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080004bc21078000af5ce89800093119e38000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080002e3a2ee8000355c2ed800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080004c7814a
  800 0x7f024a81020a7fc2090000007e024a82020a7f820900000080824a7f820a7f02090000007f824a80820a7ec20900000081024a7f020a7e02090000007f024a81020a7d82090000000000007fc2cc0000007e82cd0000007d02cd0000000000007f82cc00000080424a80820a80420900000080824a81020a80820900000080c34e81830e7e830d7fc28b00000081834e83030e7d030d7f828b00000081024a7f020a8042090000007f024e7f024d81024b80820e80820d7f820b00000082024e82024d7e024b7f020e7f020d81020b00000082024a7e020a8082090000007f824a80820a81020900000080424a7f020a81020900000083020a7e82090000007e820c00000080824e80824d7f824b82020e7d820d81020b00000080824e80824d7f824b7d820e82020d7f820b0000007f024e7f024d81024b85020e7c020d81020b0000007d020c0000007f024a81020a8202090000007f024e7f024d81024b7c020e85020d7e020b00000086020a7d020900000080824a7e020a82020900000080c34e81830e7e830d7fc2cc7fc28b7e824a7e820f81820a80c2098181ce00000081018a81018900000081018a7e01890000007e018a8101890000007f018b00000081018e81018d0000008101ca8101c97f018e7f018d0000007f018c00000081018e7e018d0000007e018e81018d0000008101ca7e01c982018e7f018d0000007e01ca8101c97f018e82018d0000007f01cb7f018c0000008101ce8101cd7f018a7f01890000007f01cc7f018b0000008101ce7e01cd82018a7f01890000007e01ce8101cd7f018a8201890000007fc14600000080814a8081490000007f814800000080814a7f01490000007f014a8081490000007f814b0000007f014700000080814e80814d00000081014e81014d0000008081ca8081c97f814e7f814d0000007f814c00000080814e7f014d0000007f014e80814d0000007fc1c87f81877f814f0000007e014e81014d0000008081ca7f01c981014e7f814d00000081014e7e014d0000007f014c0000007f01ca8081c97f814e81014d0000007f81cb7f814c00000081014a8101490000007f014b0000007e014a81014900000081014a7e01490000007f01887f01480000007fc1877f81460000008081ce8081cd7f814a7f81490000007f81cc7f814b0000008081ce7f01cd81014a7f81490000007f01ce8081cd7f814a8101490000007e82cd7e824e7e824d81824b83020e7e820d7f81cf7f01887f81480000007f81c87f818f7f014700000080834e7f830e81430d8042cc80428b7f824f81424a81020f7f820a8082097f01ce8081cd7f810a7f81098080ce8080cd00000081034e7f030e80430d8042cc80428b80824f80424a80820f7f020a8102097f81ce7f81cd80810a7f01098100ce7f80cd0000007f834e80830e81030d7f024f81024a80820f80820a7f82097f81ce8101cd7f010a8081097f80ce8100cd00000081828e7e820c80810c8080cb0000007e024e81024d7f024b81020e7b020d82020b7f00ca7f00c981008e81008d00000082024e7f024d81024b7f020e7c020d81020b8100ca7e00c982008e7f008d0000007c024e82024d7e024b82020e7f020d81020b7e00ca8100c97f008e82008d00000083028e8100cb81008c00000081034e7f030e82830d80828b8100ce8100cd7f008a7f00890000008100cc81008b0000007f034e81030e82030d7f00ce8200cd7e008a81008900000082034e7e030e80830d80828b8200ce7f00cd81008a7e00890000008080460000007f804a7f804900000080804a7f00490000007f004a80804900000080804b0000007f804e7f804d0000007f024e80824d7f824b80820e7d820d81020b7f80ca7f80c980804e80804d00000080804c00000080804e7f004d0000007f004e80804d00000081024e7f824d80824b7f820e7e020d80820b8080ca7f00c981004e7f804d0000007e024e81024d7f024b81020e7f820d80820b7f00ca8080c97f804e81004d00000081828e8080cb80804c0000007f834e80830e7ec30d7fc28b7f80ce7f80cd80804a8080490000008080cc80804b00000080834e7f830e7f030d8080ce7f00cd81004a7f80490000007f034e81030e7fc30d7fc28b7f00ce8080cd7f804a81004900000080138f7f434e7e830e81830d81824a7e820a7f42098041c880418780414680210f8080c88080878080460000008100060000007f000a7f000900000081008681004781000800000081000a7e00090000007e000a81000900000081000b0000008080c68080488100070000008100078100060000007f000a7f000900000080808781004681000800000081000a7e00090000007e000a81000900000081000b0000007f000e7f000d0000007f000e7f000d0000007f004a7f004981000e81000d0000007f008a7f008981000e81000d00000081000c00000081000e7e000d00000081000c00000081000e7e000d0000007e000e81000d0000007e000e81000d00000081004a7e004982000e7f000d00000081008a7e008982000e7f000d0000007e004a8100497f000e82000d00000081004b81000c0000007e008a8100897f000e82000d00000081008b81000c00000081004e81004d7f000a7f000900000081004c81000b0000007f004e82004d7e000a81000900000082004e7f004d81000a7e00090000008081068080c881008780804f8100080000008100c78100c681008881004881000f8100078100060000007f008e7f008d81000a81000900000081008c81000b00000081008e7e008d82000a7f00090000007e008e81008d7f000a8200090000008081078100c880808f81008681004781000800000081834f7e82cd80828f81824e7d024d81824b7d020e81820d8081cc7e81c981810e7e810d80810b8081088080cf8080cc8180ca7e80c98100c78080c68100888080488100078100060000007f80010000007f00020000007fc0427f80010000007f80010000007f80447f00030000007f00037f00020000007fc0837f80427f00040000007f00437f00047f00010000007f00847f00447f00057f00037f000200000080828b7f80c47f80857f00437f00047f800100000080428b7fc0c47f80837f80457f00047f800100000080828f83024e7e824d7e820e83020d8081cc7e810d80810b8080cc8180ca7f80c57f00847f80447f00037f000200000080138f81834e7e830e81830d8042cc80428b81824a7e820a8182098041c880418780414680210f7e81097ff1058180ce8080c87fc0c48080877fc0838080467fc0427f80010000008011058040c4804083804042808001

/-- sector p1, irrep/spin label A1/3, size 2 -/
def b9 : Block := blk 2 0x8000003132f800000098bd8000000000080000017f86
  215 0x7fc0010000007f80010000008080010000007f80010000008100010000007f00010000000000000000000000000000000000000000008040010000008080010000007f40420000007e80420000008040010000008080020000007f00020000008080010000007f80010000008040010000000000000000007f00020000007f00020000008200020000000000007f00010000008200020000000000008080010000007f40427f40010000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000008180020000000000008080428080010000008040428040010000007f80427f80010000000000007e00020000008200020000007f00020000000000008100420000000000007f00420000008080420000000000000000000000000000000000000000007f00020000000000000000000000008100020000007f80020000000000007f80420000000000008080420000007fc04200000080c04280c00100000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000083000200000000000000000000000000000000000000000000000000000000000000000000000081800200000080c04280c001000000

/-- sector p1, irrep/spin label A2/0, size 1 -/
def b10 : Block := blk 1 0x8000001b3a9
  22 0x7f80010000000000008080010000008080010000000000000000000000007f00010000000000008080010000008080010000000000007f8001000000808001

/-- sector p1, irrep/spin label B1/0, size 11 -/
def b11 : Block := blk 11 0x80000015f878000000933d8000000333a7ffffffde5d7fffffe11b87ffffffbd207fffff8e7c580000087a177ffff089097800005fe3b0800009bb61580000000000800000126f67ffffffb2d37ffffffaeb47ffffffecea7fffffeb26e7fffffeeec980000012aa07ffffc9c691800001464488000006dc0b80000000000800000000008000005b0728000002357d8000000b4268000000dfa97fffff09e7880000132de17fffde1875e80000c8c62b800016b21d080000000000800000000008000000000080000061375800000234847fffff237d8800001082737ffffea80bf800018541197ffff849d717ffffe1f9008000000000080000000000800000000008000000000080000020238800000388257ffffffb56b800000064d97fffffa0f0c7fffffbdee87ffffbfd0868000000000080000000000800000000008000000000080000000000800000827a37fffff6ba44800000b9ee37ffff265ce08000047e0778000069f61f800000000008000000000080000000000800000000008000000000080000000000800000c4cdb7fffff1d7f080000d4f4b77ffffa4ef0e7fffd7a88368000000000080000000000800000000008000000000080000000000800000000008000000000080000044a927ffffde46078000000ff447ffff17b11e800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000c294a57ffffc4fb0680001e6f954800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000f46e980001cb83de800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000074b63a
  665 0x7f01878101477fc1460000008201877e01478081460000008081877f81477f01460000007f81878081477ec1460000007f01878101478201460000008101877f01478281460000000000007fc2090000007e820a00000083020a0000000000008082090000008041878081478041460000007f81877f01477f814600000080c28b81824b7e824a7fc1c80000007e828b7d024b83024a8081c80000008101877f01478041460000007f018b7f018a81018880814b80814a7f81480000007e018b7e018a82018881014b81014a7f01480000007e01878201477f81460000007f81878081478101460000008041877f01478101460000008301477e81460000007e814900000080818b80818a7f818882014b7d814a81014800000080818b80818a7f81887d814b82014a7f814800000081018b81018a7f01887b014b84014a7f01480000008301490000008101877f01477e014600000081018b81018a7f018884014b7b014a8201480000007a01478301460000007f81878201477e014600000080c28b81824b7e824a7fc2097fc1c87e818781814780c14681810b0000000000000000000000000000000000007f01077f01060000000000000000000000007f01078201060000008201077f01060000008101080000007f010b7f010a0000008101090000007f010b82010a00000082010b7f010a0000007fc0c40000008080c78080c60000007f80c50000008080c77f00c60000007f00c78080c60000007f80c80000000000008080cb8080ca0000007f00cb7f00ca0000008081078081067f80cb7f80ca0000007f80c90000008080cb7f00ca0000007f00cb8080ca0000007fc1050000008200cb7f00ca0000008081077f01068100cb7f80ca0000007f00cb8200ca0000008100c90000007f01078081067f80cb8100ca0000007f81087f80c90000007f00c77f00c60000008100c80000008200c77f00c60000007f00c78200c60000008100c50000008080c400000080810b80810a7f80c77f80c60000007f81097f80c800000080810b7f010a8100c77f80c60000007f010b80810a7f80c78100c60000007e820a7e818b7e818a81818883014b7e814a7f80c500000080810500000080828b7f824b81424a8042098041c88141877f81478081467f010b80810a80808b80808a00000081028b7f024b80424a8042098041c88041877f01478101467f810b7f810a81008b7f808a0000007f828b80824b81024a8101878081477f81467f810b81010a7f808b81008a0000008181cb7e814980808800000082018b7f018a8101887f014b85014a7e01488100878100860000007e018b81018a7f018881014b84014a7f01487f008782008600000084018b7e018a8201887e014b81014a7f01488200877f00860000007d01cb7f00880000007f028b81024b7d824a7f81c87f008b7f008a0000007f008900000081028b7f024b7e024a81008b7e008a0000007e028b82024b7f824a7f81c87e008b81008a0000008080440000007f80477f80460000008080477f00460000007f00478080460000008080480000007f804b7f804a0000007f018b80818a7f818880814b7d814a8101487f80877f808680804b80804a00000080804900000080804b7f004a0000007f004b80804a00000081018b7f818a8081887f814b7e014a8081488080877f008681004b7f804a0000007e018b81018a7f018881014b7f814a8081487f00878080867f804b81004a0000008181cb8080888080490000007f828b80824b7ec24a7fc1c87f808b7f808a80804780804600000080808980804800000080828b7f824b7f024a80808b7f008a8100477f80460000007f028b81024b7fc24a7fc1c87f008b80808a7f80478100460000007f428b7e824b81824a8181877e81477f41468041058040c48080858080440000008100040000007f00077f00060000008100050000008100077e00060000007e00078100060000008100080000008080848080450000007f00040000008100078100060000007f00447f00050000007f00078200060000008200077f00060000007f00080000007f000b7f000a00000081000b81000a0000008100478100467f000b7f000a00000081000b81000a00000081000900000081000b7e000a0000007f00090000007f000b82000a0000007e000b81000a00000082000b7f000a0000007f00478200467e000b81000a00000082000b7f000a0000008200477f004681000b7e000a0000007f00487f00090000007f000b82000a0000008100090000007f004b7f004a8100078100060000007f00497f000800000081004b7e004a8200077f00060000007e004b81004a7f00078200060000008080857f00050000007f00847f00457f00040000008100078100060000008100080000008200077f00060000007f00078200060000007f00858100050000007e820a81818b7d018a8181887d014b81814a8081097e81068080898180877e80868080848080458100040000007f80010000007f00020000007fc0427f80010000008080010000007f80430000008100020000008080428100030000007f00038100010000008100438100020000007f81c88080837f00038080010000008041c87fc0838100037f800100000083018b7e818a7e814b83014a8081098080898180877f80437f000200000081828b7e824b81824a8042098041c88181877e81478181468041058040c481808b8080857fc0838080447fc0427f8001000000804083804042808001

/-- sector p1, irrep/spin label B1/3, size 2 -/
def b12 : Block := blk 2 0x80000029d2f7fffffd2a2f8000000000080000053866
  215 0x7fc0010000008080010000008080010000007f80010000007f00010000008100010000000000000000000000000000000000000000008040010000007f80010000007f40420000008180420000008040010000008080020000008100020000007f80010000007f80010000008040010000000000000000007f00020000007f00020000007e00020000000000008100010000007e00020000000000007f80010000007f40427f40010000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000008180020000000000008080428080010000008040428040010000007f80427f80010000000000008200020000007e00020000008100020000000000007f00420000000000008100420000007f80420000000000000000000000000000000000000000007f00020000000000000000000000008100020000007f80020000000000007f80420000000000008080420000007fc04200000080c04280c00100000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000083000200000000000000000000000000000000000000000000000000000000000000000000000081800200000080c04280c001000000

/-- sector p1, irrep/spin label B2/0, size 3 -/
def b13 : Block := blk 3 0x8000002ba037fffffb9ec67ffffd805b68000000000080000045308800002ccaa7800000000008000000000080000123b5f
  132 0x8080830000000000000000000000000000000000000000000000000000000000000000000000007fc0830000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000008040838080430000000000000000000000000000000000000000007f00030000008100030000000000008080430000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000007f00430000007f00030000000000000000000000000000000000008100030000007f80010000000000008080010000007f80010000008100020000007f00020000007fc0420000008100010000008100020000007f80010000008080428080010000007f00020000008040838080437fc0427f8001000000804042808001

/-- sector p1, irrep/spin label E/0, size 14 -/
def b14 : Block := blk 14 0x8000001f1b380000010cfc7ffffff8f1f7ffffff89f27fffffdf67f7ffffff714b7fffffa9d2d8000004e50a8000013ff3d7ffffdb68cf8000000b4a7800000d55c07fffdcb03de80000d36fdd800000000008000001f2d47fffffebd7d7fffffff2cf7ffffffb6c07fffffe32c07fffffd652a8000000e5348000004a65f7fffff998d3800000151288000003bb467ffff8e3365800003eb5188000000000080000000000800000afa7c8000000e5ec8000000abea80000038e7a7fffff5827d800000a8bfa800002c4e5d7ffffaf24487fffffeb24a800001edd667fffb0ec90280001fbbba180000000000800000000008000000000080000086729800000205e77fffff70fa5800000391a07fffff7784a7ffffdba1bf80000355a50800000020ea7ffffeaa5bd80002ea3b447fffef319a1800000000008000000000080000000000800000000008000002ba068000003e5118000001fcd87ffffffbb037fffffd967b7fffffda7497fffffe937d7fffffce44780000093308800000d2a0480000000000800000000008000000000080000000000800000000008000008a74a7fffffe70358000005e017800001600d57ffffdda9d07fffffe867e800000c5e577fffe2b331080000b9b45f800000000008000000000080000000000800000000008000000000080000000000800000ac05c7fffff7fd587ffffde86488000017951e7fffff33e417ffffe0704f80000f434457ffed06fc3c800000000008000000000080000000000800000000008000000000080000000000800000000008000003eaf480000088bf17fffff757347fffff8accd800000503837fffeb2f17d7fff67175478000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000a99747fffff4958e8000002c3577fffffd5f157ffffd733577fffcc398b68000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000023555c800000eb24e800000af55b80002eaa7a48001829a262800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000009e7b280000030b7080000f811be8000f62d9d88000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000a54057ffffb9047280008ead6ad8000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000045508c8000219089280000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800000000008000000000080000000000800031203b5
  621 0x80824a7f820a8022090000000000007fc24a80420a80820900000080424a7fc20a80a2090000000000000000000000008022cc00000080c2cd0000000000000000000000007fe24a7fc20a7fe2090000000000007fa34e7f430e80c30d80228b0000000000007f824a80820a7fe20900000080824e80824d7f824b7fc20e7fc20d80420b00000000000000000080424a7fc20a7f82090000007fe24a80820a7f82090000007e820a80c20900000080c20c0000007fc24e7fc24d80424b7f020e81420d7f820b0000007fc24e7fc24d80424b81420e7f020d80420b00000000000000000000000000000000000000000080634e80c30e7f430d7fe2cc7fe28b7f424a80c20a80620980c1ce0000007f818a7f81890000007f818a81018900000081018a7f818900000080818b0000007f818e7f818d0000007f818e7f818d00000080818c0000007f818e81018d00000081018e7f818d00000081018e7f818d0000007f818e81018d0000007f818c0000007f818a7f81890000007f818b00000081018a7f81890000007f818a8101890000008021460000007fc14a7fc1490000008041480000007fc14a80814900000080814a7fc14900000080414b0000008081470000007fc14e7fc14d0000000000007fc1ca7fc1c97fc14e7fc14d00000080414c0000007fc14e80814d00000080814e7fc14d0000008021c80000000000007fc1ca8081c980814e7fc14d0000000000000000008081ca7fc1c97fc14e80814d0000008041cb7fc14c0000000000000000000000000000008081880000008041870000007fc1ce7fc1cd7fc14a7fc1490000008041cc7fc14b0000007fc1ce8081cd80814a7fc1490000008081ce7fc1cd7fc14a8081490000007f42cd7f424e7f424d80c24b81820e7f420d7f81887fc1480000007f814700000080434e7fc30e80a30d8022cc80228b80a24a7fc20a8042097f81ce8041cd80410e80410d00000080834e7f830e80230d8022cc80228b80224a7f820a8082097fc1ce7fc1cd80810e7fc10d0000007fc34e80430e80830d80824a80420a7fc2097fc1ce8081cd7fc10e80810d00000080c28e7f420c80410b0000008080ce8080cd0000008100ce7f80cd0000007f80ce8100cd0000008080cc0000007f80ca7f80c90000008080cb0000007f00ca8080c90000008080ca7f00c90000007fc08600000080408a8040890000007fc08a80808900000080808a7fc0890000007fc08b00000080408e80408d00000080824e7fc24d80424b7fc20e81420d7f820b80410a80410980408e80408d0000007fc08c0000007fc08e80808d00000080808e7fc08d0000007f824e80424d7fc24b80420e81020d7fc20b7fc10a80810980808e7fc08d00000081024e7f824d80824b7f820e80420d7fc20b80810a7fc1097fc08e80808d0000007f428e7fc10b80408c00000080434e7fc30e80a30d80228b80410e80410d80408a8040890000007fc10c80408b0000007fc34e80430e80830d7fc10e80810d80808a7fc08900000080834e7f830e80230d80228b80810e7fc10d7fc08a8080890000007fa34e7f430e80c30d80c24a7f420a7fa2098021c88041878021468041088080c78040860000007f800600000080800a8080090000007f80c67f80877f80080000007f800a81000900000081000a7f80090000007f800b0000007fc1067fc0888080477f80070000007f80477f80467f800700000080804a8080490000007f80c77f80480000007f804a81004900000081004a7f80490000007f804b00000080800e80800d00000080804e80804d00000080804e80804d0000008080ca8080c980800e80800d0000007f800c0000007f800e81000d0000007f804c0000007f804e81004d00000081000e7f800d00000081004e7f804d00000081004e7f804d0000007f80ca8100c981000e7f800d0000007f804e81004d00000080804c0000008100ca7f80c97f800e81000d0000007f80cb80800c0000007f804a7f804900000080804b0000007f004a80804900000080804a7f00490000007fc1088080480000007f81077f80c87f80478080468080070000008080ce8080cd80800a8080090000007f80cc80800b0000007f80ce8100cd81000a7f80090000008100ce7f80cd7f800a8100090000008080c68080878080080000007f42cd80c24e7e824d80c24b7e820e80c20d8041cc7f41c980410c80c10a7f41098081078041068080c88040888080478080078080060000008040428040010000008080030000008020837fc0428040010000008080020000008040857f80448080040000008080448080438080040000008040c48080450000008080848080050000008080c58080447f80437f80040000007f80847f80057f80020000007fe28b8021057f80458040427fc00100000081824e7f424d7f420e81820d8041cc80410c80c10a7f80c57fc0857f80447f80047f800300000080c34e7f430e80c30d8022cc80228b80c24a7f420a80c2098021c880418780214680c10e8041087fe1058080c77fc0c48040867fe0837fc0427fc0010000008021058040c4802083804042804001

/-- sector p1, irrep/spin label E/3, size 2 -/
def b15 : Block := blk 2 0x800000326637ffff7c13c2800000000008000112b333
  198 0x8020010000000000007fc0010000008040010000000000000000000000000000000000000000000000000000007fe0010000000000008060420000000000007fe0010000007fc0020000000000000000008040010000007fe0010000000000000000008080020000008080020000000000000000000000000000000000000000007fa0427fa00100000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000080c0020000000000008040428040010000008020428020010000007fc0427fc0010000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000008080020000000000000000000000007f80020000008040020000000000008040420000000000007fc04200000080204200000080604280600100000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000081800200000000000000000000000000000000000000000000000000000000000000000000000080c002000000806042806001000000

def cert : Cert where
  blocks := [b0, b1, b2, b3, b4, b5, b6, b7, b8, b9, b10, b11, b12, b13, b14, b15]
  scale := 1152921504606846976
  obj := [0, 0, -8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
  rows := [
   (-256738987867530336, [(1, 16), (0, -7)]),
   (-10, [(16, 1), (17, 1), (19, -1)]),
   (-11, [(22, 1), (23, 1), (25, -1)]),
   (-12, [(27, 1), (30, 1), (38, -1)]),
   (-1, [(29, 1), (31, 1), (39, -1)]),
   (-10, [(32, 1), (34, 1), (40, -1)]),
   (-5, [(33, 1), (36, 1), (41, -1)]),
   (-3, [(43, 1), (44, 1), (46, -1)]),
   (-2, [(50, 1), (51, 1), (53, -1)]),
   (-151259154279712, [(56, 1), (57, 1), (59, -1)]),
   (622106859762225, [(61, 1), (62, 1), (66, -1)]),
   (56826890930, [(73, 1), (74, 1), (76, -1)]),
   (1078519648857, [(78, 1), (79, 1), (80, -1)]),
   (-1099968260218054, [(82, 1), (83, 1), (84, -1)]),
   (1, [(93, 1), (94, 1), (96, 1)]),
   (-3, [(98, 1), (101, 1), (107, 1)]),
   (3, [(100, 1), (102, 1), (108, 1)]),
   (-1, [(104, 1), (105, 1), (109, 1)]),
   (2, [(117, 1), (118, 1), (120, 1)]),
   (43, [(122, 1), (123, 1), (127, 1)]),
   (-11, [(124, 1), (125, 1), (128, 1)]),
   (1, [(130, 1), (131, 1), (132, 1)]),
   (-44483396180639, [(134, 1), (135, 2), (152, -1)]),
   (-88966792361276, [(137, 1), (146, 1), (135, -1), (134, -1)]),
   (-13995650710610, [(136, 1), (139, 1), (147, 1)]),
   (-684574872788618, [(140, 1), (141, 1), (148, 1)]),
   (-220268933763701, [(143, 1), (144, 1), (149, -1), (145, -1)]),
   (-220268933763700, [(153, 1), (149, -1), (143, -1), (145, -1)]),
   (859237618366, [(160, 1), (161, -1), (164, -1)]),
   (647690485307088, [(162, 1), (163, -1), (165, -1)]),
   (6669363451252308, [(86, 8), (14, 8), (15, 2), (81, 1), (82, 1), (83, -1), (55, 1), (57, -1), (60, 1), (56, 1), (74, 2), (77, 2), (73, -2), (21, 1)]),
   (105216273373415136, [(85, 8), (15, 8), (20, 2), (14, 2), (75, 2), (78, 2), (79, -2), (17, -2), (26, 2), (16, 2)]),
   (-10918480235066864, [(92, 8), (20, 8), (52, 1), (18, 1), (27, 1), (30, -1), (21, 1), (15, 1), (36, -1), (49, 1), (33, 1), (34, -1), (42, 1), (32, 1), (24, 1), (29, 1), (31, -1), (45, 1)]),
   (32857456561116848, [(103, 8), (21, 8), (58, 1), (61, 1), (62, -1), (20, 2), (64, -1), (68, 1), (63, 1), (23, 2), (28, 2), (22, -2), (14, 1), (48, 1)])]


set_option maxRecDepth 100000 in
/-- The explicit certificate passes the kernel-evaluated test. -/
theorem cert_checked : cert.check (-98352) 100000 = true := by decide +kernel

/-- **Kernel-checked bound for the explicit relaxation.**  For every feasible moment vector, over any ordered
commutative ring (for instance the reals), `-98352 / 100000` is at most the energy per site. -/
theorem star_relaxation_bound {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K]
    [OrderedRing K] (y : Nat → K) (F : Feasible cert y) :
    ((-98352 : Int) : K) ≤ ((100000 : Int) : K) * dot y 0 cert.obj :=
  cert_sound cert _ _ cert_checked y F

/-- **Infinite-volume form.**  If the moments of the finite tori are feasible from some size on and their
energies per site converge from above to `einf`, the same bound holds for `einf`, up to any `d > 0`. -/
theorem thermodynamic_bound {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K]
    [OrderedRing K] (Y : Nat → Nat → K) (N : Nat) (feas : ∀ L, N ≤ L → Feasible cert (Y L)) (einf : K)
    (lim : ∀ d : K, 0 < d → ∃ M, ∀ L, M ≤ L →
      ((100000 : Int) : K) * dot (Y L) 0 cert.obj ≤ ((100000 : Int) : K) * einf + d) :
    ∀ d : K, 0 < d → ((-98352 : Int) : K) ≤ ((100000 : Int) : K) * einf + d :=
  limit_lower N (fun L h => star_relaxation_bound (Y L) (feas L h)) lim

/-- The bound is strictly better than the earlier certified value `-10724884625 / 10^10`. -/
theorem improves_previous : (-10724884625 : Int) * 100000 < -98352 * 10000000000 := by decide

end HubbardDoped
