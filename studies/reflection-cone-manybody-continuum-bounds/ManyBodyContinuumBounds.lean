import Init

/-!
# Cone certificates, transfer, sixth-order entropy and charged area

All scalars are rational.  Analytic inputs (logarithmic curvature, the integrated slice constraint,
reflection positivity of the thermal trace) enter as explicit hypotheses.
-/
set_option autoImplicit false

namespace ManyBodyContinuum

variable {I J : Type}

def total (xs : List I) (f : I → Rat) : Rat := xs.foldr (fun x a => f x + a) 0

@[simp] theorem total_nil (f : I → Rat) : total [] f = 0 := rfl
@[simp] theorem total_cons (i : I) (xs : List I) (f : I → Rat) :
    total (i :: xs) f = f i + total xs f := rfl

theorem sq_nonneg (x : Rat) : 0 ≤ x * x := by
  rcases Rat.le_total (a := 0) (b := x) with h | h
  · exact Rat.mul_nonneg h h
  · have h' : 0 ≤ -x := by grind
    have := Rat.mul_nonneg h' h'
    grind

theorem total_nonneg {xs : List I} {f : I → Rat} (h : ∀ i ∈ xs, 0 ≤ f i) : 0 ≤ total xs f := by
  induction xs with
  | nil => exact Rat.le_refl
  | cons i xs ih => exact Rat.add_nonneg (h i (by simp)) (ih (fun j hj => h j (by simp [hj])))

theorem total_le {xs : List I} {f g : I → Rat} (h : ∀ i ∈ xs, f i ≤ g i) : total xs f ≤ total xs g := by
  induction xs with
  | nil => exact Rat.le_refl
  | cons i xs ih =>
    have h1 := h i (by simp)
    have h2 := ih (fun j hj => h j (by simp [hj]))
    simp only [total_cons]; grind

theorem total_congr {xs : List I} {f g : I → Rat} (h : ∀ i ∈ xs, f i = g i) : total xs f = total xs g := by
  induction xs with
  | nil => rfl
  | cons i xs ih => rw [total_cons, total_cons, h i (by simp), ih (fun j hj => h j (by simp [hj]))]

theorem total_zero (xs : List I) : total xs (fun _ => 0) = 0 := by
  induction xs with
  | nil => rfl
  | cons i xs ih => rw [total_cons, ih]; grind

theorem total_add (xs : List I) (f g : I → Rat) :
    total xs (fun i => f i + g i) = total xs f + total xs g := by
  induction xs with
  | nil => simp only [total_nil]; grind
  | cons i xs ih => simp only [total_cons, ih]; grind

theorem total_mul (xs : List I) (f : I → Rat) (a : Rat) :
    total xs (fun i => a * f i) = a * total xs f := by
  induction xs with
  | nil => simp only [total_nil]; grind
  | cons i xs ih => simp only [total_cons, ih]; grind

theorem total_swap (xs : List I) (ys : List J) (f : I → J → Rat) :
    total xs (fun i => total ys (f i)) = total ys (fun j => total xs (fun i => f i j)) := by
  induction xs with
  | nil => simp only [total_nil]; exact (total_zero ys).symm
  | cons i xs ih => simp only [total_cons, ih]; exact (total_add ys _ _).symm

/-! ## Tiles -/

def quad (rows : List I) (M : I → I → Rat) (v : I → Rat) : Rat :=
  total rows (fun i => total rows (fun j => v i * M i j * v j))

def gram (cols : List J) (L : I → J → Rat) (D : J → Rat) (i j : I) : Rat :=
  total cols (fun k => D k * (L i k * L j k))

theorem gram_quad (rows : List I) (cols : List J) (L : I → J → Rat) (D : J → Rat) (v : I → Rat) :
    quad rows (gram cols L D) v =
      total cols (fun k => D k * (total rows (fun i => L i k * v i) * total rows (fun i => L i k * v i))) := by
  have inner : ∀ i, total rows (fun j => v i * gram cols L D i j * v j) =
      total cols (fun k => D k * (L i k * v i) * total rows (fun j => L j k * v j)) := by
    intro i
    have h1 : ∀ j, v i * gram cols L D i j * v j =
        total cols (fun k => (D k * (L i k * v i)) * (L j k * v j)) := by
      intro j
      have := total_mul cols (fun k => D k * (L i k * L j k)) (v i * v j)
      unfold gram
      calc v i * total cols (fun k => D k * (L i k * L j k)) * v j
          = v i * v j * total cols (fun k => D k * (L i k * L j k)) := by grind
        _ = _ := by rw [← this]; exact total_congr (fun k _ => by grind)
    rw [total_congr (fun j _ => h1 j), total_swap]
    exact total_congr (fun k _ => total_mul rows _ _)
  unfold quad
  rw [total_congr (fun i _ => inner i), total_swap]
  refine total_congr (fun k _ => ?_)
  have := total_mul rows (fun i => L i k * v i) (D k * total rows (fun j => L j k * v j))
  calc total rows (fun i => D k * (L i k * v i) * total rows (fun j => L j k * v j))
      = total rows (fun i => D k * total rows (fun j => L j k * v j) * (L i k * v i)) :=
        total_congr (fun i _ => by grind)
    _ = _ := by rw [this]; grind

/-- `H - e I = L D Lᵀ` with nonnegative pivots bounds every rational trial energy from below. -/
theorem psd_tile_lower {rows : List I} {cols : List J} {H E : I → I → Rat} {L : I → J → Rat}
    {D : J → Rat} {e : Rat} (pivot : ∀ k ∈ cols, 0 ≤ D k)
    (norm : ∀ v, quad rows E v = total rows (fun i => v i * v i))
    (split : ∀ v, quad rows H v = e * quad rows E v + quad rows (gram cols L D) v) (v : I → Rat) :
    e * total rows (fun i => v i * v i) ≤ quad rows H v := by
  have h : 0 ≤ quad rows (gram cols L D) v := by
    rw [gram_quad]
    exact total_nonneg (fun k hk => Rat.mul_nonneg (pivot k hk) (sq_nonneg _))
  rw [split v, norm v]; grind

/-- Summing translated tiles gives a bound per site, with no symmetry assumed of the state. -/
theorem tile_average {xs : List I} {h : I → Rat} {e N H : Rat} (tile : ∀ x ∈ xs, e * N ≤ h x)
    (cover : H = total xs h) : e * N * total xs (fun _ => 1) ≤ H := by
  have := total_le tile
  have h2 := total_mul xs (fun _ => (1 : Rat)) (e * N)
  have h3 : total xs (fun _ => e * N) = total xs (fun _ => e * N * 1) := total_congr (fun _ _ => by grind)
  grind

/-! ## Positive cones -/

/-- Pairing of two factorized positive matrices `Σ dₖ aₖaₖᵀ`, `Σ cₗ bₗbₗᵀ`. -/
def pairing (rows : List I) (A B : I → I → Rat) : Rat :=
  total rows (fun i => total rows (fun j => A i j * B i j))

/-- The cone of positive matrices is self dual (rank-one form used by the certificate). -/
theorem cone_pairing {rows : List I} {cols : List J} {A : I → I → Rat} {L : I → J → Rat} {D : J → Rat}
    (hA : ∀ v, 0 ≤ quad rows A v) (hD : ∀ k ∈ cols, 0 ≤ D k) :
    0 ≤ pairing rows A (gram cols L D) := by
  have key : pairing rows A (gram cols L D) = total cols (fun k => D k * quad rows A (fun i => L i k)) := by
    have h1 : ∀ i j, A i j * gram cols L D i j = total cols (fun k => D k * (L i k * A i j * L j k)) := by
      intro i j; unfold gram; rw [← total_mul]; exact total_congr (fun k _ => by grind)
    unfold pairing
    rw [total_congr (fun i _ => (total_congr (fun j _ => h1 i j)).trans (total_swap _ _ _)), total_swap]
    refine total_congr (fun k _ => ?_)
    unfold quad
    rw [← total_mul]
    exact total_congr (fun i _ => total_mul rows _ _)
  rw [key]
  exact total_nonneg (fun k hk => Rat.mul_nonneg (hD k hk) (hA _))

/-- Noncommutative Collatz–Wielandt bound.  `ground` is the pairing of the eigenvalue equation of a
ground matrix `X` with the certificate `W`; self-adjointness has already moved `H` onto `W`. -/
theorem cone_lower {rows : List I} {X W HW R : I → I → Rat} {E l : Rat}
    (ground : pairing rows X HW = E * pairing rows X W)
    (residual : ∀ i j, HW i j = l * W i j + R i j)
    (pos : 0 < pairing rows X W) (res : 0 ≤ pairing rows X R) : l ≤ E := by
  have h : pairing rows X HW = l * pairing rows X W + pairing rows X R := by
    unfold pairing
    have h1 : ∀ i, total rows (fun j => X i j * HW i j) =
        l * total rows (fun j => X i j * W i j) + total rows (fun j => X i j * R i j) := by
      intro i
      rw [← total_mul, ← total_add]
      exact total_congr (fun j _ => by rw [residual i j]; grind)
    rw [total_congr (fun i _ => h1 i), total_add, total_mul]
  have h2 : 0 ≤ (E - l) * pairing rows X W := by grind
  rcases Rat.le_total (a := l) (b := E) with h3 | h3
  · exact h3
  · rcases Rat.le_iff_lt_or_eq.mp h3 with h4 | h4
    · have := Rat.mul_pos (show 0 < l - E by grind) pos
      grind
    · grind

/-! ## Transfer to larger tori -/

theorem pow_nonneg' {x : Rat} (h : 0 ≤ x) (n : Nat) : 0 ≤ x ^ n := by
  induction n with
  | zero => rw [Rat.pow_zero]; decide
  | succ n ih => rw [Rat.pow_succ]; exact Rat.mul_nonneg ih h

theorem superadditive_pow {a b : Rat} (ha : 0 ≤ a) (hb : 0 ≤ b) (k : Nat) :
    a ^ (k+1) + b ^ (k+1) ≤ (a + b) ^ (k+1) := by
  induction k with
  | zero => simp only [Rat.pow_succ, Rat.pow_zero]; grind
  | succ k ih =>
    have hab := Rat.add_nonneg ha hb
    have h1 := Rat.mul_le_mul_of_nonneg_right ih hab
    have h2 := Rat.mul_nonneg (pow_nonneg' ha (k+1)) hb
    have h3 := Rat.mul_nonneg (pow_nonneg' hb (k+1)) ha
    rw [Rat.pow_succ a (k+1), Rat.pow_succ b (k+1), Rat.pow_succ (a+b) (k+1)]
    grind

/-- `Tr K^k ≤ (Tr K)^k` for a nonnegative spectrum: the partition function of `k` glued blocks is at
most the `k`-th power of one block. -/
theorem transfer_power {xs : List I} {f : I → Rat} (h : ∀ i ∈ xs, 0 ≤ f i) (k : Nat) :
    total xs (fun i => f i ^ (k+1)) ≤ total xs f ^ (k+1) := by
  induction xs with
  | nil => simp only [total_nil]; exact pow_nonneg' Rat.le_refl _
  | cons i xs ih =>
    have h1 := ih (fun j hj => h j (by simp [hj]))
    have h2 := superadditive_pow (h i (by simp)) (total_nonneg (fun j hj => h j (List.mem_cons_of_mem i hj))) k
    simp only [total_cons]; grind

/-- A concave even function of the anisotropy is largest at the isotropic point. -/
theorem isotropic_max {e : Rat → Rat} (even : ∀ a, e (-a) = e a)
    (concave : ∀ a b, (e a + e b) / 2 ≤ e ((a + b) / 2)) (a : Rat) : e a ≤ e 0 := by
  have h := concave a (-a)
  rw [even a, show (a + -a) / 2 = (0 : Rat) by grind] at h
  grind

/-! ## Sixth order entropy -/

/-- Integral of the truncated curvature `1 + u² + u⁴ + u⁶` against `1 - t`, `u = h + e t`. -/
def profile (h e : Rat) : Rat :=
  1/2 + (h^2/2 + h*e/3 + e^2/12)
    + (h^4/2 + 2*h^3*e/3 + h^2*e^2/2 + h*e^3/5 + e^4/30)
    + (h^6/2 + h^5*e + 5*h^4*e^2/4 + h^3*e^3 + h^2*e^4/2 + h*e^5/7 + e^6/56)

/-- Exact sum-of-squares remainder in `v = h + e/3`. -/
theorem profile_split (v e : Rat) :
    profile (v - e/3) e = 1/2 + e^2/36 + e^4/270 + e^6/2500
      + ((v + 2*e^3/135)*(v + 2*e^3/135)/2 + (v^2)*(v^2)/2 + (v*e)*(v*e)/6 + (v^3)*(v^3)/2
        + 5/12*((v*e*(v + 4*e/45))*(v*e*(v + 4*e/45)))
        + 127/2430*((e^2*(v + 60*e/889))*(e^2*(v + 60*e/889)))
        + (31/40824 - 2/18225 - 127/2430*(60/889)^2 - 1/2500)*(e^3*e^3)) := by
  unfold profile; grind

theorem sixth_order_profile (h e : Rat) : 1/2 + e^2/36 + e^4/270 + e^6/2500 ≤ profile h e := by
  have key := profile_split (h + e/3) e
  rw [show h + e/3 - e/3 = h by grind] at key
  generalize h + e/3 = v at key
  have h1 := sq_nonneg (v + 2*e^3/135)
  have h2 := sq_nonneg (v^2)
  have h3 := sq_nonneg (v*e)
  have h4 := sq_nonneg (v^3)
  have h5 := sq_nonneg (v*e*(v + 4*e/45))
  have h6 := sq_nonneg (e^2*(v + 60*e/889))
  have h7 := Rat.mul_nonneg (show (0:Rat) ≤ 31/40824 - 2/18225 - 127/2430*(60/889)^2 - 1/2500 by decide +kernel)
    (sq_nonneg (e^3))
  generalize (31/40824 - 2/18225 - 127/2430*(60/889)^2 - 1/2500 : Rat)*(e^3*e^3) = z7 at key h7
  generalize (v + 2*e^3/135)*(v + 2*e^3/135) = z1 at key h1
  generalize (v^2)*(v^2) = z2 at key h2
  generalize (v*e)*(v*e) = z3 at key h3
  generalize (v^3)*(v^3) = z4 at key h4
  generalize (v*e*(v + 4*e/45))*(v*e*(v + 4*e/45)) = z5 at key h5
  generalize (e^2*(v + 60*e/889))*(e^2*(v + 60*e/889)) = z6 at key h6
  generalize profile h e = pr at key ⊢
  generalize e^2 = e2 at key ⊢
  generalize e^4 = e4 at key ⊢
  generalize e^6 = e6 at key ⊢
  grind

/-- Sixth-order divergence bound; `curvature` is the integrated log curvature of the binary marginal. -/
theorem sixth_order_entropy {D h e : Rat} (curvature : e^2 * profile h e ≤ D) :
    e^2/2 + e^4/36 + e^6/270 + e^8/2500 ≤ D := by
  have h1 := sixth_order_profile h e
  have h2 := Rat.mul_nonneg (sq_nonneg e) (show 0 ≤ profile h e - (1/2 + e^2/36 + e^4/270 + e^6/2500) by grind)
  generalize profile h e = pr at *
  have h3 : e*e*(pr - (1/2 + e^2/36 + e^4/270 + e^6/2500)) =
      e^2*pr - (e^2/2 + e^4/36 + e^6/270 + e^8/2500) := by grind
  rw [h3] at h2
  generalize e^2*pr = q at *
  generalize e^2/2 + e^4/36 + e^6/270 + e^8/2500 = r at *
  grind

def budget (D0 : Rat) (m b : Nat → Rat) : Nat → Rat
  | 0 => D0
  | t+1 => budget D0 m b t + (m t - b t)

/-- Many steps: only the terminal error and the reverse-corrected budget appear. -/
theorem sixth_order_budget (D m b : Nat → Rat) (step : ∀ t, D t + m t = D (t+1) + b t)
    (T : Nat) {h e : Rat} (curvature : e^2 * profile h e ≤ D T) :
    e^2/2 + e^4/36 + e^6/270 + e^8/2500 ≤ budget (D 0) m b T := by
  have tele : ∀ t, D t = budget (D 0) m b t := by
    intro t
    induction t with
    | zero => rfl
    | succ t ih => have := step t; simp only [budget]; rw [← ih]; grind
  rw [← tele T]; exact sixth_order_entropy curvature

/-- No sixth-order constant above `1/270` survives: on the curve `h = -e/3` the upper curvature
estimate forces a violation as soon as `K e² < C - 1/270`. -/
theorem sextic_constant_sharp {D e C K : Rat} (he : 0 < e) (small : K * e^2 < C - 1/270)
    (upper : D ≤ e^2/2 + e^4/36 + e^6/270 + K * e^8) : D < e^2/2 + e^4/36 + C * e^6 := by
  have h2 : 0 < e^6 := by
    have a := Rat.mul_pos he he
    have b := Rat.mul_pos (Rat.mul_pos a a) a
    rw [show e^6 = e*e*(e*e)*(e*e) by grind]; exact b
  have h3 := Rat.mul_pos h2 (show 0 < C - 1/270 - K*e^2 by grind)
  have h4 : e^6*(C - 1/270 - K*e^2) = C*e^6 - e^6/270 - K*e^8 := by grind
  rw [h4] at h3
  generalize K*e^8 = z at *
  generalize C*e^6 = w at *
  generalize e^6 = e6 at *
  generalize e^4 = e4 at *
  generalize e^2 = e2 at *
  grind

/-! ## Charged area with several fields -/

/-- `N` abelian fields.  Each field obeys the completed-square identity with its own charge `s I`
and loss `r I`; the axial twist loses `q`.  One test parameter `c` serves all fields. -/
theorem multi_charge_slice {fs : List I} {s r a : I → Rat} {lam j c q : Rat}
    (field : ∀ i ∈ fs, a i = 2*(1 - c^2)*s i + r i)
    (slice : q + total fs a ≤ 2*(1 + lam) + 2*c^2*(1 + lam/3) - 2*c*j) :
    q + total fs r ≤ 2*(1 + lam - total fs s) + 2*c^2*(1 + lam/3 + total fs s) - 2*c*j := by
  rw [total_congr field, total_add, total_mul] at slice
  generalize total fs s = S at *
  generalize total fs r = Rr at *
  grind

/-- Optimizing the test parameter gives the area bound with its exact deficit. -/
theorem charged_area {X Y j loss : Rat} (hY : 0 < Y)
    (slice : loss ≤ 2*X + 2*Y*(j/(2*Y))^2 - 2*(j/(2*Y))*j) : j^2 + 2*Y*loss ≤ 4*X*Y := by
  have h1 := Rat.mul_nonneg (show 0 ≤ 2*Y by grind)
    (show 0 ≤ 2*X + 2*Y*(j/(2*Y))^2 - 2*(j/(2*Y))*j - loss by grind)
  have h2 : 2*Y*(2*X + 2*Y*(j/(2*Y))^2 - 2*(j/(2*Y))*j - loss) = 4*X*Y - j^2 - 2*Y*loss := by grind
  rw [h2] at h1
  generalize j^2 = jj at *
  generalize X*Y = xy at *
  grind

/-- The equality profile solves the scalar constraint for either sign of the cosmological term. -/
theorem equality_constraint {lam s b C d x : Rat} (hC : C = 1 + b*(1 + lam/3)) (hd : d = -lam*b/3)
    (balance : b*(1 + lam/3 + s) = 1 + lam - s) :
    (1 + b*x^2)*(2*(d - C) - 12*d*x^2) - 2*b*x*(2*(d - C)*x - 4*d*x^3)
      + 2*b*(C + (d - C)*x^2 - d*x^4) = 2*lam*(1 + b*x^2)^2 - 2*s*(1 + b)^2 := by
  subst hC hd; grind

/-- The equality section stays regular down to `lam = -1`, i.e. for positive cosmological constant. -/
theorem equality_positive {lam b y : Rat} (hb : 0 ≤ b) (hl : -1 ≤ lam) (h0 : 0 ≤ y) (h1 : y ≤ 1) :
    1 ≤ 1 + b*(1 + lam/3) + (-lam*b/3)*y := by
  have a := Rat.mul_nonneg (Rat.mul_nonneg hb (show 0 ≤ 1 - y by grind)) (show 0 ≤ lam + 1 by grind)
  have c := Rat.mul_nonneg hb h0
  grind

/-- Charges add in quadrature.  Data with charges `(2/5, 4/5)`, `λ = 0`, `j = 6/5` saturate the bound
and violate the one with coherently added charges. -/
theorem coherent_charge_fails :
    let s : Rat := (2/5)^2 + (4/5)^2
    let S : Rat := (2/5 + 4/5)^2
    (6/5 : Rat)^2 = 4*(1 - s)*(1 + s) ∧ 4*(1 - S)*(1 + S) < (6/5 : Rat)^2 := by decide +kernel

/-- A constant gauge coupling `k` replaces `s` by `k sₑ + sₘ/k`, bounded below only by the product. -/
theorem dilaton_charge {k se sm : Rat} (hk : 0 < k) : 4*se*sm ≤ (k*se + sm/k)^2 := by
  have h := sq_nonneg (k*se - sm/k)
  have h2 : (k*se + sm/k)^2 = (k*se - sm/k)*(k*se - sm/k) + 4*se*sm := by grind
  rw [h2]; generalize (k*se - sm/k)*(k*se - sm/k) = z at *; grind

/-! ## Certified rows -/

theorem improved_rows :
    (-68968807476/100000000000 : Rat) < -68912/100000 ∧ (-53273969/100000000 : Rat) < -52255/100000 ∧
    (-7689225/10000000 : Rat) < -2117073/800000 + 2 := by decide +kernel

end ManyBodyContinuum
