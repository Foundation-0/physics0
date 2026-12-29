import Init

/-!
# Rational many-body certificate calculus

The scalar field is Rat. Energies are predicates on rational lower bounds, so
spectral infima and limits need not lie in Rat. The torus hypotheses below are
identities of quadratic forms for all admissible test states. Finite lists can
index sites, factors, symmetry sectors, and spectator basis states of a local
operator. There is no assumption that a test state has translation symmetry.
-/

namespace ManyBody

variable {I J X A V : Type}

def total (xs : List I) (f : I → Rat) : Rat :=
  xs.foldr (fun x a => f x + a) 0

@[simp] theorem total_nil (f : I → Rat) : total [] f = 0 := rfl
@[simp] theorem total_cons (i : I) (xs : List I) (f : I → Rat) :
    total (i :: xs) f = f i + total xs f := rfl

theorem total_congr {xs : List I} {f g : I → Rat} (h : ∀ i ∈ xs, f i = g i) :
    total xs f = total xs g := by
  induction xs with
  | nil => rfl
  | cons i xs ih =>
    rw [total_cons, total_cons, h i (by simp), ih (fun j hj => h j (by simp [hj]))]

theorem total_nonneg {xs : List I} {f : I → Rat} (h : ∀ i ∈ xs, 0 ≤ f i) :
    0 ≤ total xs f := by
  induction xs with
  | nil => exact Rat.le_refl
  | cons i xs ih =>
    exact Rat.add_nonneg (h i (by simp)) (ih (fun j hj => h j (by simp [hj])))

@[simp] theorem total_zero (xs : List I) : total xs (fun _ => 0) = 0 := by
  induction xs with
  | nil => rfl
  | cons i xs ih => rw [total_cons, ih, Rat.add_zero]

theorem total_add (xs : List I) (f g : I → Rat) :
    total xs (fun i => f i + g i) = total xs f + total xs g := by
  induction xs with
  | nil => rw [total_nil, total_nil, total_nil, Rat.add_zero]
  | cons i xs ih =>
    simp only [total_cons, ih, Rat.add_assoc]
    rw [Rat.add_left_comm (g i)]

theorem total_neg (xs : List I) (f : I → Rat) :
    total xs (fun i => -f i) = -total xs f := by
  apply Rat.add_right_cancel (total xs f)
  rw [← total_add, Rat.neg_add_cancel]
  simp only [Rat.neg_add_cancel, total_zero]

theorem total_sub (xs : List I) (f g : I → Rat) :
    total xs (fun i => f i - g i) = total xs f - total xs g := by
  simp only [Rat.sub_eq_add_neg, total_add, total_neg]

theorem total_mul (xs : List I) (f : I → Rat) (a : Rat) :
    total xs (fun i => f i * a) = total xs f * a := by
  induction xs with
  | nil => rw [total_nil, total_nil, Rat.zero_mul]
  | cons i xs ih => rw [total_cons, total_cons, ih, Rat.add_mul]

theorem mul_total (xs : List I) (f : I → Rat) (a : Rat) :
    total xs (fun i => a * f i) = a * total xs f := by
  induction xs with
  | nil => rw [total_nil, total_nil, Rat.mul_zero]
  | cons i xs ih => rw [total_cons, total_cons, ih, Rat.mul_add]

theorem total_swap (xs : List I) (ys : List J) (f : I → J → Rat) :
    total xs (fun i => total ys (f i)) = total ys (fun j => total xs (fun i => f i j)) := by
  induction xs with
  | nil => simp
  | cons i xs ih => simp only [total_cons, total_add, ih]

theorem total_perm {xs ys : List I} (p : xs.Perm ys) (f : I → Rat) :
    total xs f = total ys f := by
  induction p with
  | nil => rfl
  | cons i _ ih => rw [total_cons, total_cons, ih]
  | swap i j xs => exact Rat.add_left_comm _ _ _
  | trans _ _ ih₁ ih₂ => exact ih₁.trans ih₂

theorem total_map (xs : List I) (t : I → J) (f : J → Rat) :
    total (xs.map t) f = total xs (fun i => f (t i)) := by
  induction xs with
  | nil => rfl
  | cons i xs ih => rw [List.map_cons, total_cons, total_cons, ih]

theorem square_nonneg (x : Rat) : 0 ≤ x * x := by
  rcases Rat.nonneg_total x with h | h
  · exact Rat.mul_nonneg h h
  · have hh := Rat.mul_nonneg h h
    rwa [Rat.neg_mul, Rat.mul_neg, Rat.neg_neg] at hh

/-- Entrywise rectangular LDLᵀ. The row set need not equal the factor index set. -/
def ldl (cols : List J) (L : I → J → Rat) (D : J → Rat) (i j : I) : Rat :=
  total cols (fun k => L i k * (D k * L j k))

def quad (rows : List I) (M : I → I → Rat) (v : I → Rat) : Rat :=
  total rows (fun i => v i * total rows (fun j => M i j * v j))

def projection (rows : List I) (L : I → J → Rat) (v : I → Rat) (k : J) : Rat :=
  total rows (fun j => L j k * v j)

theorem ldl_action (rows : List I) (cols : List J) (L : I → J → Rat)
    (D : J → Rat) (v : I → Rat) (i : I) :
    total rows (fun j => ldl cols L D i j * v j) =
    total cols (fun k => L i k * (D k * projection rows L v k)) := by
  simp only [ldl, ← total_mul]
  rw [total_swap]
  simp only [projection, Rat.mul_assoc, mul_total]

theorem ldl_squares (rows : List I) (cols : List J) (L : I → J → Rat)
    (D : J → Rat) (v : I → Rat) :
    quad rows (ldl cols L D) v =
    total cols (fun k => D k * (projection rows L v k * projection rows L v k)) := by
  simp only [quad, ldl_action, ← mul_total]
  rw [total_swap]
  apply total_congr
  intro k _
  calc
    _ = total rows (fun i => (L i k * v i) * (D k * projection rows L v k)) := by
      apply total_congr
      intro i _
      rw [Rat.mul_comm (L i k) (v i), Rat.mul_assoc]
    _ = _ := by
      rw [total_mul]
      change projection rows L v k * _ = _
      rw [← Rat.mul_assoc, Rat.mul_comm (projection rows L v k) (D k), Rat.mul_assoc]

/-- Matrix entries need to match the factorization only on the tested rows. -/
theorem ldl_positive {rows : List I} {cols : List J} {M : I → I → Rat}
    {L : I → J → Rat} {D : J → Rat}
    (entries : ∀ i ∈ rows, ∀ j ∈ rows, M i j = ldl cols L D i j)
    (pivots : ∀ k ∈ cols, 0 ≤ D k) (v : I → Rat) :
    0 ≤ quad rows M v := by
  have h : quad rows M v = quad rows (ldl cols L D) v := by
    apply total_congr
    intro i hi
    apply congrArg (v i * ·)
    apply total_congr
    intro j hj
    rw [entries i hi j hj]
  rw [h, ldl_squares]
  exact total_nonneg (fun k hk => Rat.mul_nonneg (pivots k hk) (square_nonneg _))

/-- For a real symmetric matrix, the Hermitian form on u + i v is this sum. -/
theorem hermitian_positive {rows : List I} {cols : List J} {M : I → I → Rat}
    {L : I → J → Rat} {D : J → Rat}
    (entries : ∀ i ∈ rows, ∀ j ∈ rows, M i j = ldl cols L D i j)
    (pivots : ∀ k ∈ cols, 0 ≤ D k) (u v : I → Rat) :
    0 ≤ quad rows M u + quad rows M v :=
  Rat.add_nonneg (ldl_positive entries pivots u) (ldl_positive entries pivots v)

/-- Translation acts by a permutation of the list of periodic translates. -/
theorem telescope {xs : List X} {t : X → X} (perm : (xs.map t).Perm xs) (f : X → Rat) :
    total xs (fun x => f x - f (t x)) = 0 := by
  rw [total_sub, ← total_map xs t f, total_perm perm, Rat.sub_self]

def divergence (channels : List A) (shift : A → X → X) (F : A → X → Rat) (x : X) : Rat :=
  total channels (fun a => F a x - F a (shift a x))

theorem divergence_zero {xs : List X} {channels : List A} {shift : A → X → X}
    (perm : ∀ a ∈ channels, (xs.map (shift a)).Perm xs) (F : A → X → Rat) :
    total xs (divergence channels shift F) = 0 := by
  unfold divergence
  rw [total_swap]
  calc
    _ = total channels (fun _ => 0) := total_congr (fun a ha => telescope (perm a ha) (F a))
    _ = 0 := total_zero _

/-- A block evaluated on a pulled-back test vector, including any spectator index. -/
structure Block (V : Type) where
  rows : List Nat
  cols : List Nat
  M : Nat → Nat → Rat
  L : Nat → Nat → Rat
  D : Nat → Rat
  pull : V → Nat → Rat
  entries : ∀ i ∈ rows, ∀ j ∈ rows, M i j = ldl cols L D i j
  pivots : ∀ k ∈ cols, 0 ≤ D k

def Block.value (b : Block V) (v : V) := quad b.rows b.M (b.pull v)

theorem Block.positive (b : Block V) (v : V) : 0 ≤ b.value v :=
  ldl_positive b.entries b.pivots (b.pull v)

/-- H and norm are unnormalized energy and squared norm. Weights allow multiple
    sublattices, overlapping tiles and different fundamental-cell sizes. F may
    absorb any signed rational dual multiplier. -/
structure Torus (X A V : Type) (n : Nat) (H norm : V → Rat) (allowed : V → Prop)
    (lo : Rat) where
  tiles : List X
  weight : X → Rat
  volume : total tiles weight = n
  raw : X → V → Rat
  cover : ∀ v, allowed v → total tiles (fun x => raw x v) = H v
  channels : List A
  shift : A → X → X
  perm : ∀ a ∈ channels, (tiles.map (shift a)).Perm tiles
  F : V → A → X → Rat
  blocks : X → List (Block V)
  residual : ∀ x ∈ tiles, ∀ v, allowed v →
    raw x v - lo * weight x * norm v + divergence channels shift (F v) x =
      total (blocks x) (fun b => b.value v)

theorem cluster_lower {n : Nat} {H norm : V → Rat} {allowed : V → Prop} {lo : Rat}
    (c : Torus X A V n H norm allowed lo) (v : V) (hv : allowed v) :
    lo * (n : Rat) * norm v ≤ H v := by
  have pos : 0 ≤ total c.tiles (fun x =>
      c.raw x v - lo * c.weight x * norm v + divergence c.channels c.shift (c.F v) x) := by
    apply total_nonneg
    intro x hx
    rw [c.residual x hx v hv]
    exact total_nonneg (fun b _ => b.positive v)
  rw [total_add, divergence_zero c.perm, Rat.add_zero, total_sub, c.cover v hv,
      total_mul, mul_total, c.volume] at pos
  exact (Rat.le_iff_sub_nonneg _ _).mpr pos

/-- No completeness assumption on Rat. E q means that q is a lower bound on E.
    In particular this convention represents irrational ground energies exactly. -/
abbrev Energy := Rat → Prop

def Upper (E : Energy) (u : Rat) : Prop := ∀ q, E q → q ≤ u

def Bracket (lo : Rat) (E : Energy) (hi : Rat) : Prop := E lo ∧ Upper E hi

def ground (H norm : V → Rat) (allowed : V → Prop) : Energy :=
  fun q => ∀ v, allowed v → 0 < norm v → q ≤ H v / norm v

def perSite (n : Nat) (E : Energy) : Energy := fun q => E (q * (n : Rat))

theorem le_quotient {a b c : Rat} (hc : 0 < c) : a ≤ b / c ↔ a * c ≤ b := by
  have hn : c ≠ 0 := Ne.symm (Rat.lt_iff_le_and_ne.mp hc).2
  constructor
  · intro h
    have h' := Rat.mul_le_mul_of_nonneg_right h (Rat.le_of_lt hc)
    rwa [Rat.div_mul_cancel hn] at h'
  · intro h
    apply Rat.le_of_mul_le_mul_right _ hc
    rwa [Rat.div_mul_cancel hn]

theorem torus_ground {n : Nat} {H norm : V → Rat} {allowed : V → Prop} {lo : Rat}
    (c : Torus X A V n H norm allowed lo) :
    perSite n (ground H norm allowed) lo := by
  intro v hv hn
  exact (le_quotient hn).mpr (cluster_lower c v hv)

theorem rayleigh_ritz {H norm : V → Rat} {allowed : V → Prop} {lo hi : Rat}
    (lb : ground H norm allowed lo) (trial : V) (ok : allowed trial)
    (hn : 0 < norm trial) (energy : H trial ≤ hi * norm trial) :
    Bracket lo (ground H norm allowed) hi := by
  refine ⟨lb, ?_⟩
  intro q hq
  exact Rat.le_of_mul_le_mul_right
    (Rat.le_trans ((le_quotient hn).mp (hq trial ok hn)) energy) hn

theorem cluster_bracket {n : Nat} {H norm : V → Rat} {allowed : V → Prop} {lo hi : Rat}
    (c : Torus X A V n H norm allowed lo) (hn : 0 < n)
    (trial : V) (ok : allowed trial) (hnorm : 0 < norm trial)
    (energy : H trial ≤ hi * (n : Rat) * norm trial) :
    Bracket lo (perSite n (ground H norm allowed)) hi := by
  have r := rayleigh_ritz (torus_ground c) trial ok hnorm energy
  exact ⟨r.1, fun q hq => Rat.le_of_mul_le_mul_right
    (r.2 (q * (n : Rat)) hq) (Rat.natCast_pos.mpr hn)⟩

theorem between {p q : Rat} (hp : p < q) : ∃ r, p < r ∧ r < q := by
  have two : (0 : Rat) < 1 + 1 := by
    change (0 : Rat) < ((1 : Nat) : Rat) + ((1 : Nat) : Rat)
    rw [← Rat.natCast_add 1 1]
    exact Rat.natCast_pos.mpr (by decide)
  refine ⟨(p + q) / (1 + 1), ?_, ?_⟩
  · apply (Rat.lt_div_iff two).mpr
    rw [Rat.mul_add, Rat.mul_one]
    exact Rat.add_lt_add_left.mpr hp
  · apply (Rat.div_lt_iff two).mpr
    rw [Rat.mul_add, Rat.mul_one]
    exact Rat.add_lt_add_right.mpr hp

theorem le_of_below {x y : Rat} (h : ∀ p : Rat, p < x → p ≤ y) : x ≤ y := by
  rcases Rat.le_total (a := x) (b := y) with done | hy
  · exact done
  by_cases e : y = x
  · rw [e]
    exact Rat.le_refl
  obtain ⟨r, hr, hr'⟩ := between (Rat.lt_of_le_of_ne hy e)
  exact False.elim ((Rat.lt_iff_le_and_not_ge.mp hr).2 (h r hr'))

theorem le_of_above {x y : Rat} (h : ∀ p : Rat, y < p → x ≤ p) : x ≤ y := by
  rcases Rat.le_total (a := x) (b := y) with done | hy
  · exact done
  by_cases e : y = x
  · rw [e]
    exact Rat.le_refl
  obtain ⟨r, hr, hr'⟩ := between (Rat.lt_of_le_of_ne hy e)
  exact False.elim ((Rat.lt_iff_le_and_not_ge.mp hr').2 (h r hr))

/-- Lower cuts for liminf and limsup, with no assumption of convergence. -/
def limInf (E : Nat → Energy) : Energy :=
  fun q => ∀ p : Rat, p < q → ∃ m, ∀ n ≥ m, E n p

def limSup (E : Nat → Energy) : Energy :=
  fun q => ∀ p : Rat, p < q → ∀ m, ∃ n ≥ m, E n p

theorem limInf_le_limSup {E : Nat → Energy} {q : Rat} (h : limInf E q) :
    limSup E q := by
  intro p hp m
  obtain ⟨k, hk⟩ := h p hp
  exact ⟨max m k, Nat.le_max_left _ _, hk _ (Nat.le_max_right _ _)⟩

theorem eventual_upper {E : Nat → Energy} {hi : Rat} {m : Nat}
    (h : ∀ n ≥ m, Upper (E n) hi) : Upper (limSup E) hi := by
  intro q hq
  apply le_of_below
  intro p hp
  obtain ⟨n, hn, hn'⟩ := hq p hp m
  exact h n hn p hn'

/-- A different finite-size threshold is allowed for each upper tolerance. -/
theorem vanishing_upper {E : Nat → Energy} {hi : Rat}
    (h : ∀ b : Rat, hi < b → ∃ k, ∀ m ≥ k, Upper (E m) b) :
    Upper (limSup E) hi := by
  intro q hq
  apply le_of_above
  intro b hb
  obtain ⟨k, hk⟩ := h b hb
  exact eventual_upper hk q hq

section Family

variable {sites : Nat → Nat} {States Tiles Channels : Nat → Type}
    {H norm : ∀ m, States m → Rat} {ok : ∀ m, States m → Prop}
    {size : Nat} {lo hi : Rat}

/-- A family of periodic samples with m indexing the linear size. The actual
    number of lattice sites, including any basis, is sites m. -/
def specific (sites : Nat → Nat) {States : Nat → Type}
    (H norm : ∀ m, States m → Rat) (ok : ∀ m, States m → Prop) (m : Nat) : Energy :=
  perSite (sites m) (ground (H m) (norm m) (ok m))

theorem all_large_tori
    (cert : ∀ m ≥ size, Torus (Tiles m) (Channels m) (States m)
      (sites m) (H m) (norm m) (ok m) lo) :
    ∀ m ≥ size, specific sites H norm ok m lo :=
  fun m hm => torus_ground (cert m hm)

theorem thermodynamic_lower
    (cert : ∀ m ≥ size, Torus (Tiles m) (Channels m) (States m)
      (sites m) (H m) (norm m) (ok m) lo) :
    limInf (specific sites H norm ok) lo := by
  intro p hp
  refine ⟨size, ?_⟩
  intro m hm v hv hn
  exact Rat.le_trans (Rat.mul_le_mul_of_nonneg_right (Rat.le_of_lt hp)
    Rat.natCast_nonneg) (all_large_tori cert m hm v hv hn)

theorem thermodynamic_bracket
    (cert : ∀ m ≥ size, Torus (Tiles m) (Channels m) (States m)
      (sites m) (H m) (norm m) (ok m) lo)
    (positive : ∀ m ≥ size, 0 < sites m)
    (trials : ∀ m ≥ size, ∃ v, ok m v ∧ 0 < norm m v ∧
      H m v ≤ hi * (sites m : Rat) * norm m v) :
    limInf (specific sites H norm ok) lo ∧ Upper (limSup (specific sites H norm ok)) hi := by
  refine ⟨thermodynamic_lower cert, eventual_upper (m := size) ?_⟩
  intro m hm
  obtain ⟨v, hv, hpos, hhi⟩ := trials m hm
  exact (cluster_bracket (cert m hm) (positive m hm) v hv hpos hhi).2

/-- The upper trial may change with the sample size. The excess in energy
    density need only vanish, allowing for boundary and momentum-grid errors. -/
theorem thermodynamic_bracket_vanishing
    (cert : ∀ m ≥ size, Torus (Tiles m) (Channels m) (States m)
      (sites m) (H m) (norm m) (ok m) lo)
    (positive : ∀ m ≥ size, 0 < sites m)
    (trials : ∀ b : Rat, hi < b → ∃ k, ∀ m ≥ k, ∃ v, ok m v ∧ 0 < norm m v ∧
      H m v ≤ b * (sites m : Rat) * norm m v) :
    limInf (specific sites H norm ok) lo ∧ Upper (limSup (specific sites H norm ok)) hi := by
  refine ⟨thermodynamic_lower cert, vanishing_upper ?_⟩
  intro b hb
  obtain ⟨k, hk⟩ := trials b hb
  refine ⟨max k size, ?_⟩
  intro m hm
  have hs := Nat.le_trans (Nat.le_max_right k size) hm
  obtain ⟨v, hv, hpos, he⟩ := hk m (Nat.le_trans (Nat.le_max_left k size) hm)
  exact (cluster_bracket (cert m hs) (positive m hs) v hv hpos he).2

/-- Both endpoints may have finite-size corrections. Strict rational tests
    avoid introducing real sequences or assuming a convergence rate. -/
theorem thermodynamic_bracket_errors (lower upper : Nat → Rat)
    (cert : ∀ m ≥ size, Torus (Tiles m) (Channels m) (States m)
      (sites m) (H m) (norm m) (ok m) (lower m))
    (positive : ∀ m ≥ size, 0 < sites m)
    (trials : ∀ m ≥ size, ∃ v, ok m v ∧ 0 < norm m v ∧
      H m v ≤ upper m * (sites m : Rat) * norm m v)
    (left : ∀ a : Rat, a < lo → ∃ k, ∀ m ≥ k, a ≤ lower m)
    (right : ∀ b : Rat, hi < b → ∃ k, ∀ m ≥ k, upper m ≤ b) :
    limInf (specific sites H norm ok) lo ∧ Upper (limSup (specific sites H norm ok)) hi := by
  constructor
  · intro a ha
    obtain ⟨k, hk⟩ := left a ha
    refine ⟨max k size, ?_⟩
    intro m hm v hv hn
    have hs := Nat.le_trans (Nat.le_max_right k size) hm
    have hl := hk m (Nat.le_trans (Nat.le_max_left k size) hm)
    exact Rat.le_trans (Rat.mul_le_mul_of_nonneg_right hl Rat.natCast_nonneg)
      (torus_ground (cert m hs) v hv hn)
  · apply vanishing_upper
    intro b hb
    obtain ⟨k, hk⟩ := right b hb
    refine ⟨max k size, ?_⟩
    intro m hm q hq
    have hs := Nat.le_trans (Nat.le_max_right k size) hm
    obtain ⟨v, hv, hpos, he⟩ := trials m hs
    exact Rat.le_trans ((cluster_bracket (cert m hs) (positive m hs) v hv hpos he).2 q hq)
      (hk m (Nat.le_trans (Nat.le_max_left k size) hm))

end Family

/-- Supremum cut. Each strict lower approximation comes from some member of the
    family. The optimizing parameter need never be attained. -/
def supremum (E : I → Energy) : Energy := fun q => ∀ p : Rat, p < q → ∃ i, E i p

def canonical (H Q norm : V → Rat) (allowed : V → Prop) (n : Rat) : Energy :=
  ground H norm (fun v => allowed v ∧ Q v = n * norm v)

def grand (H Q norm : V → Rat) (allowed : V → Prop) (μ : Rat) : Energy :=
  ground (fun v => H v - μ * Q v) norm allowed

def shiftEnergy (E : Energy) (offset : Rat) : Energy := fun p => E (p - offset)

/-- H and Q use the same volume convention. For densities, norm can incorporate
    the volume. The charge equation holds in a fixed-particle-number sector. -/
theorem grand_to_canonical {H Q norm : V → Rat} {allowed : V → Prop} {n μ p : Rat}
    (h : shiftEnergy (grand H Q norm allowed μ) (μ * n) p) :
    canonical H Q norm allowed n p := by
  intro v hv hn
  have hm := (le_quotient hn).mp (h v hv.1 hn)
  dsimp only at hm
  rw [hv.2, Rat.sub_eq_add_neg, Rat.add_mul, Rat.neg_mul, Rat.mul_assoc μ,
      Rat.sub_eq_add_neg] at hm
  exact (le_quotient hn).mpr (Rat.add_le_add_right.mp hm)

/-- The Legendre lower bound as inclusion of lower cuts. G may be any certified
    family of lower bounds, including the exact grand-canonical ground cut. -/
theorem legendre {H Q norm : V → Rat} {allowed : V → Prop} {n : Rat}
    {G : Rat → Energy} (gc : ∀ μ r, G μ r → grand H Q norm allowed μ r) :
    ∀ q, supremum (fun μ => shiftEnergy (G μ) (μ * n)) q →
      canonical H Q norm allowed n q := by
  intro q hq v hv hn
  apply le_of_below
  intro p hp
  obtain ⟨μ, hμ⟩ := hq p hp
  exact grand_to_canonical (n := n) (μ := μ) (p := p) (gc μ _ hμ) v hv hn

/-- Apply charge restriction on every sufficiently large torus, then pass to the
    liminf. For each p strictly below the supremum a single μ suffices. -/
theorem thermodynamic_legendre {States : Nat → Type}
    (H Q norm : ∀ m, States m → Rat) (ok : ∀ m, States m → Prop) (n : Rat) :
    ∀ q, supremum (fun μ => shiftEnergy
      (limInf (fun m => grand (H m) (Q m) (norm m) (ok m) μ)) (μ * n)) q →
      limInf (fun m => canonical (H m) (Q m) (norm m) (ok m) n) q := by
  intro q hq p hp
  obtain ⟨r, left, right⟩ := between hp
  obtain ⟨μ, hμ⟩ := hq r right
  have hs : p - μ * n < r - μ * n := by
    simp only [Rat.sub_eq_add_neg]
    exact Rat.add_lt_add_right.mpr left
  obtain ⟨k, hk⟩ := hμ _ hs
  exact ⟨k, fun m hm => grand_to_canonical (μ := μ) (hk m hm)⟩

/-! A general Hermitian extension over Gaussian rationals. This includes complex
    amplitudes and complex factors, and proves that the imaginary part vanishes. -/
namespace Hermitian

abbrev Z := Rat × Rat

def bar (a : Z) : Z := (a.1, -a.2)
def times (a b : Z) : Z := (a.1 * b.1 - a.2 * b.2, a.1 * b.2 + a.2 * b.1)
local infixl:70 " ⋆ " => times

def sumZ (xs : List I) (f : I → Z) : Z :=
  (total xs (fun i => (f i).1), total xs (fun i => (f i).2))

theorem sumZ_congr {xs : List I} {f g : I → Z} (h : ∀ i ∈ xs, f i = g i) :
    sumZ xs f = sumZ xs g := by
  exact Prod.ext (total_congr (fun i hi => congrArg Prod.fst (h i hi)))
    (total_congr (fun i hi => congrArg Prod.snd (h i hi)))

theorem sumZ_swap (xs : List I) (ys : List J) (f : I → J → Z) :
    sumZ xs (fun i => sumZ ys (f i)) = sumZ ys (fun j => sumZ xs (fun i => f i j)) :=
  Prod.ext (total_swap xs ys (fun i j => (f i j).1)) (total_swap xs ys (fun i j => (f i j).2))

theorem sumZ_times (xs : List I) (f : I → Z) (z : Z) :
    sumZ xs (fun i => f i ⋆ z) = sumZ xs f ⋆ z := by
  simp only [sumZ, times, total_sub, total_add, total_mul]

theorem times_sumZ (xs : List I) (f : I → Z) (z : Z) :
    sumZ xs (fun i => z ⋆ f i) = z ⋆ sumZ xs f := by
  simp only [sumZ, times, total_sub, total_add, mul_total]

theorem sumZ_bar (xs : List I) (f : I → Z) :
    sumZ xs (fun i => bar (f i)) = bar (sumZ xs f) := by
  simp only [sumZ, bar, total_neg]

theorem times_assoc (x y z : Z) : (x ⋆ y) ⋆ z = x ⋆ (y ⋆ z) := by
  simp only [times, Prod.mk.injEq]
  constructor <;> grind

theorem bar_pair (x y : Z) : bar (bar x ⋆ y) = bar y ⋆ x := by
  simp only [bar, times, Prod.mk.injEq]
  constructor <;> grind

theorem norm_pair (x : Z) (d : Rat) :
    bar x ⋆ ((d, 0) ⋆ x) = (d * (x.1 * x.1 + x.2 * x.2), 0) := by
  simp only [bar, times, Prod.mk.injEq]
  constructor <;> grind

def factor (cols : List J) (L : I → J → Z) (D : J → Rat) (i j : I) : Z :=
  sumZ cols (fun k => L i k ⋆ ((D k, 0) ⋆ bar (L j k)))

def form (rows : List I) (M : I → I → Z) (v : I → Z) : Z :=
  sumZ rows (fun i => bar (v i) ⋆ sumZ rows (fun j => M i j ⋆ v j))

def component (rows : List I) (L : I → J → Z) (v : I → Z) (k : J) : Z :=
  sumZ rows (fun i => bar (L i k) ⋆ v i)

theorem action (rows : List I) (cols : List J) (L : I → J → Z)
    (D : J → Rat) (v : I → Z) (i : I) :
    sumZ rows (fun j => factor cols L D i j ⋆ v j) =
    sumZ cols (fun k => L i k ⋆ ((D k, 0) ⋆ component rows L v k)) := by
  simp only [factor, ← sumZ_times]
  rw [sumZ_swap]
  simp only [component, times_assoc, times_sumZ]

theorem squares (rows : List I) (cols : List J) (L : I → J → Z)
    (D : J → Rat) (v : I → Z) :
    form rows (factor cols L D) v =
    sumZ cols (fun k => (D k * ((component rows L v k).1 * (component rows L v k).1 +
      (component rows L v k).2 * (component rows L v k).2), 0)) := by
  simp only [form, action, ← times_sumZ]
  rw [sumZ_swap]
  apply sumZ_congr
  intro k _
  calc
    _ = sumZ rows (fun i =>
      bar (bar (L i k) ⋆ v i) ⋆ ((D k, 0) ⋆ component rows L v k)) := by
        apply sumZ_congr
        intro i _
        rw [bar_pair, times_assoc]
    _ = _ := by
      rw [sumZ_times, sumZ_bar]
      exact norm_pair (component rows L v k) (D k)

theorem ldl_positive {rows : List I} {cols : List J} {M : I → I → Z}
    {L : I → J → Z} {D : J → Rat}
    (entries : ∀ i ∈ rows, ∀ j ∈ rows, M i j = factor cols L D i j)
    (pivots : ∀ k ∈ cols, 0 ≤ D k) (v : I → Z) :
    0 ≤ (form rows M v).1 ∧ (form rows M v).2 = 0 := by
  have h : form rows M v = form rows (factor cols L D) v := by
    apply sumZ_congr
    intro i hi
    apply congrArg (bar (v i) ⋆ ·)
    apply sumZ_congr
    intro j hj
    rw [entries i hi j hj]
  rw [h, squares]
  exact ⟨total_nonneg (fun k hk => Rat.mul_nonneg (pivots k hk)
    (Rat.add_nonneg (square_nonneg _) (square_nonneg _))), total_zero cols⟩

end Hermitian
end ManyBody
