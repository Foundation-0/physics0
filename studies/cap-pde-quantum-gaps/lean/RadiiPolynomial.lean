import Init

/-!
Exact scalar kernels for the three estimates. Status: compiled with Lean v4.37.1; leanchecker --fresh RC=0.
Operators are represented by their expectation functions on normalized states.
The Knabe counting identities, positivity of distant pairs and the local
operator bounds are explicit inputs. No spectral theory is assumed by Init.
-/
namespace ExactBounds

def polynomial (y z₀ z₁ z₂ r : Rat) : Rat :=
  y + (z₀ + z₁ - 1) * r + z₂ * r ^ 2

private theorem square (r : Rat) : r ^ 2 = r * r :=
  (Rat.pow_succ r 1).trans (congrArg (fun a : Rat => a * r) (Rat.pow_one r))

theorem selfMap {y z₀ z₁ z₂ r : Rat} (hp : polynomial y z₀ z₁ z₂ r < 0) :
    y + (z₀ + z₁ + z₂ * r) * r < r := by
  have iden : polynomial y z₀ z₁ z₂ r =
      (y + (z₀ + z₁ + z₂ * r) * r) - r := by
    simp only [polynomial, square, Rat.sub_eq_add_neg,
      Rat.add_mul, Rat.neg_mul, Rat.one_mul, Rat.mul_assoc,
      Rat.add_assoc, Rat.add_left_comm, Rat.add_comm]
  rw [iden, Rat.sub_lt_iff, Rat.zero_add] at hp
  exact hp

/-- The extra margin is essential when the derivative uses a factor of two.
    A sufficient condition in addition to hp is z₂ * r ^ 2 ≤ y. -/
theorem radiiPolynomial {y z₀ z₁ z₂ r : Rat}
    (_hy : 0 ≤ y) (h₀ : 0 ≤ z₀) (h₁ : 0 ≤ z₁) (h₂ : 0 ≤ z₂)
    (hr : 0 < r) (hp : polynomial y z₀ z₁ z₂ r < 0)
    (margin : polynomial y z₀ z₁ z₂ r + z₂ * r ^ 2 < y) :
    (0 ≤ z₀ + z₁ + 2 * z₂ * r ∧ z₀ + z₁ + 2 * z₂ * r < 1) ∧
    y + (z₀ + z₁ + z₂ * r) * r < r := by
  refine ⟨⟨Rat.add_nonneg (Rat.add_nonneg h₀ h₁)
    (Rat.mul_nonneg (Rat.mul_nonneg (show (0 : Rat) ≤ 2 by decide) h₂) (Rat.le_of_lt hr)), ?_⟩, selfMap hp⟩
  have iden : polynomial y z₀ z₁ z₂ r + z₂ * r ^ 2 =
      (y + (z₀ + z₁ + 2 * z₂ * r) * r) - r := by
    have two : (2 : Rat) = 1 + 1 := by rw [Rat.add_def']; rfl
    rw [two]
    simp only [polynomial, square, Rat.sub_eq_add_neg,
      Rat.add_mul, Rat.neg_mul, Rat.one_mul, Rat.mul_assoc,
      Rat.add_assoc, Rat.add_left_comm, Rat.add_comm]
  rw [iden, Rat.sub_lt_iff, Rat.add_lt_add_left] at margin
  apply (Rat.mul_lt_mul_right hr).mp
  rw [Rat.one_mul]
  exact margin

def total {ι : Type} (f : ι → Rat) : List ι → Rat
  | [] => 0
  | i :: rest => f i + total f rest

theorem totalAdd {ι : Type} (f g : ι → Rat) (xs : List ι) :
    total (fun i => f i + g i) xs = total f xs + total g xs := by
  induction xs with
  | nil => exact (Rat.add_zero 0).symm
  | cons i rest ih =>
    simp only [total, ih, Rat.add_left_comm, Rat.add_comm]

theorem totalScale {ι : Type} (c : Rat) (f : ι → Rat) (xs : List ι) :
    total (fun i => c * f i) xs = c * total f xs := by
  induction xs with
  | nil => exact (Rat.mul_zero c).symm
  | cons i rest ih => simp only [total, ih, Rat.mul_add]

theorem totalMono {ι : Type} {f g : ι → Rat}
    (h : ∀ i, f i ≤ g i) (xs : List ι) : total f xs ≤ total g xs := by
  induction xs with
  | nil => exact Rat.le_refl
  | cons i rest ih =>
    exact Rat.le_trans ((Rat.add_le_add_right (c := total f rest)).mpr (h i))
      ((Rat.add_le_add_left (c := g i)).mpr ih)

def formSum {ι State : Type} (xs : List ι) (h : ι → State → Rat) (v : State) : Rat :=
  total (fun i => h i v) xs

/-- Equality of total quadratic forms and a lower bound per cluster.
    A cluster may already include a sum over orientations. -/
theorem anderson {ι State : Type} (xs : List ι) (h g : ι → State → Rat) (e : Rat)
    (nonempty : 0 < total (fun _ => 1) xs)
    (zeroSum : ∀ v, formSum xs g v = 0)
    (localBound : ∀ i v, e ≤ h i v + g i v) :
    formSum xs (fun i v => h i v + g i v) = formSum xs h ∧
    ∀ v, e ≤ formSum xs h v / total (fun _ => 1) xs := by
  have same : formSum xs (fun i v => h i v + g i v) = formSum xs h := by
    funext v
    exact (totalAdd (fun i => h i v) (fun i => g i v) xs).trans
      (by change formSum xs h v + formSum xs g v = formSum xs h v
          rw [zeroSum v, Rat.add_zero])
  refine ⟨same, ?_⟩
  intro v
  apply Rat.not_lt.mp
  rw [Rat.div_lt_iff nonempty]
  apply Rat.not_lt.mpr
  rw [← same, ← totalScale]
  change total (fun _ => e * 1) xs ≤ total (fun i => h i v + g i v) xs
  apply totalMono
  intro i
  rw [Rat.mul_one]
  exact localBound i v

/-- For a = n - 1, the threshold is 1/a and the familiar prefactor is a/(a-1). -/
def knabeFactor (a γ : Rat) : Rat := a / (a - 1) * (γ - 1 / a)

theorem knabeFactorIdentity {a γ : Rat} (ha : 0 < a) (hb : 0 < a - 1) :
    (a - 1) * knabeFactor a γ = γ * a - 1 := by
  unfold knabeFactor
  rw [← Rat.mul_assoc, Rat.mul_comm (a - 1), Rat.div_mul_cancel (Rat.ne_of_gt hb),
    Rat.mul_comm a, Rat.sub_eq_add_neg, Rat.add_mul, Rat.neg_mul,
    Rat.div_mul_cancel (Rat.ne_of_gt ha), Rat.sub_eq_add_neg]

/-- Pointwise quadratic form version of the Knabe inequality.
    E, S denote expectations of H and H squared. Adj is the sum of adjacent
    anticommutators. Each distant pair has nonnegative expectation and
    occurs in at most a-1 windows. -/
theorem knabe {ι Pair : Type} (windows : List ι) (far : List Pair)
    (u w : ι → Rat) (d m : Pair → Rat) (a γ E S adj : Rat)
    (ha : 0 < a) (hb : 0 < a - 1) (threshold : 1 / a < γ)
    (localGap : ∀ i, γ * u i ≤ w i)
    (first : total u windows = a * E)
    (second : total w windows = a * E + (a - 1) * adj + total (fun j => m j * d j) far)
    (globalSquare : S = E + adj + total d far)
    (distant : ∀ j, 0 ≤ d j) (count : ∀ j, m j ≤ a - 1) :
    0 < knabeFactor a γ ∧ knabeFactor a γ * E ≤ S := by
  constructor
  · have hdiv : 0 < a / (a - 1) := by
      rw [Rat.lt_div_iff hb, Rat.zero_mul]
      exact ha
    exact Rat.mul_pos hdiv ((Rat.lt_iff_sub_pos _ _).mp threshold)
  · have low := totalMono localGap windows
    rw [totalScale, first, second] at low
    have farBound : total (fun j => m j * d j) far ≤ (a - 1) * total d far := by
      rw [← totalScale]
      exact totalMono (fun j => Rat.mul_le_mul_of_nonneg_right (count j) (distant j)) far
    have upper : a * E + (a - 1) * adj + (a - 1) * total d far = (a - 1) * S + E := by
      rw [globalSquare, Rat.mul_add, Rat.mul_add]
      have coeff : (a - 1) * E + E = a * E := by
        have h := congrArg (fun z : Rat => z * E) (Rat.sub_add_cancel (a := a) (b := 1))
        change (a - 1 + 1) * E = a * E at h
        rw [Rat.add_mul, Rat.one_mul] at h
        exact h
      rw [← coeff]
      simp only [Rat.add_assoc, Rat.add_comm]
    have both := Rat.le_trans low
      ((Rat.add_le_add_left (c := a * E + (a - 1) * adj)).mpr farBound)
    rw [upper, Rat.le_add_iff_sub_le, ← Rat.mul_assoc] at both
    refine Rat.le_of_mul_le_mul_left ?_ hb
    rw [← Rat.mul_assoc, knabeFactorIdentity ha hb, Rat.sub_eq_add_neg, Rat.add_mul,
      Rat.neg_mul, Rat.one_mul]
    rw [Rat.sub_eq_add_neg (γ * a * E) E] at both
    exact both

theorem gapOfSquare {factor E S eigenvalue : Rat}
    (bound : factor * E ≤ S) (excited : 0 < E) (eigen : S = eigenvalue * E) :
    factor ≤ eigenvalue := by
  rw [eigen] at bound
  exact Rat.le_of_mul_le_mul_right bound excited

/-- Any uniform bound passes to a lower limit. The sole order-theoretic
    premise says every eventual lower bound lies below that limit. -/
theorem thermodynamic {f : Nat → Rat} {b limit : Rat} (start : Nat)
    (uniform : ∀ n, start ≤ n → b ≤ f n)
    (liminf : ∀ x, (∃ m, ∀ n, m ≤ n → x ≤ f n) → x ≤ limit) : b ≤ limit :=
  liminf b ⟨start, uniform⟩

/-- A convenient sufficient margin that only compares the constant and
    quadratic terms. All primary Fourier certificates satisfy this condition. -/
theorem smallerRadius {y z₀ z₁ z₂ r : Rat}
    (hy : 0 ≤ y) (h₀ : 0 ≤ z₀) (h₁ : 0 ≤ z₁) (h₂ : 0 ≤ z₂)
    (hr : 0 < r) (hp : polynomial y z₀ z₁ z₂ r < 0)
    (small : z₂ * r ^ 2 ≤ y) :
    (0 ≤ z₀ + z₁ + 2 * z₂ * r ∧ z₀ + z₁ + 2 * z₂ * r < 1) ∧
    y + (z₀ + z₁ + z₂ * r) * r < r := by
  apply radiiPolynomial hy h₀ h₁ h₂ hr hp
  have h := (Rat.add_lt_add_right (c := z₂ * r ^ 2)).mpr hp
  rw [Rat.zero_add] at h
  apply Rat.not_le.mp
  intro hbad
  exact (Rat.not_le.mpr h) (Rat.le_trans small hbad)

end ExactBounds
