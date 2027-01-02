import Init

namespace LiebKagomeQgtGaugeCore

/-!
Universal cleared-denominator algebra for two- and three-component quantum
geometric tensors, gauge-shift quadratics, and RGBV polynomial identities.
All coordinates are integers. Gaussian integers are pairs of integers, so no
floating point, normalization, or external algebra package is used.
-/

def twoMul (x : Int) : Int := x + x
def sq (x : Int) : Int := x * x

private theorem sq_nonneg (x : Int) : 0 ≤ x * x := by
  rcases (by omega : 0 ≤ x ∨ x < 0) with h | h
  · exact Int.mul_nonneg h h
  · exact Int.le_of_lt (Int.mul_pos_of_neg_of_neg h h)

private theorem sq_pos {x : Int} (hx : x ≠ 0) : 0 < x * x := by
  rcases (by omega : x < 0 ∨ 0 < x) with h | h
  · exact Int.mul_pos_of_neg_of_neg h h
  · exact Int.mul_pos h h

private theorem sq_eq_zero {x : Int} (h : x * x = 0) : x = 0 := by
  rcases Int.mul_eq_zero.mp h with h' | h' <;> exact h'

/-! ## Gaussian integers and the two-component QGT -/

structure Gauss where
  re : Int
  im : Int
deriving DecidableEq

structure CVec2 where
  b : Gauss
  c : Gauss
deriving DecidableEq

structure CVec3 where
  a : Gauss
  b : Gauss
  c : Gauss
deriving DecidableEq

def gzero : Gauss := ⟨0, 0⟩
def gadd (z w : Gauss) : Gauss := ⟨z.re + w.re, z.im + w.im⟩
def gneg (z : Gauss) : Gauss := ⟨-z.re, -z.im⟩
def gsub (z w : Gauss) : Gauss := gadd z (gneg w)
def gmul (z w : Gauss) : Gauss :=
  ⟨z.re * w.re - z.im * w.im, z.re * w.im + z.im * w.re⟩
def gconj (z : Gauss) : Gauss := ⟨z.re, -z.im⟩
def gscale (n : Int) (z : Gauss) : Gauss := ⟨n * z.re, n * z.im⟩
def gnorm (z : Gauss) : Int := z.re * z.re + z.im * z.im

private theorem gauss_ext {z w : Gauss} (hre : z.re = w.re) (him : z.im = w.im) : z = w := by
  cases z
  cases w
  dsimp at hre him
  rw [hre, him]

def inner2 (u v : CVec2) : Gauss :=
  gadd (gmul (gconj u.b) v.b) (gmul (gconj u.c) v.c)
def norm2 (u : CVec2) : Int := gnorm u.b + gnorm u.c
def det2 (u x : CVec2) : Gauss := gsub (gmul u.b x.c) (gmul u.c x.b)

def qHxx (u x : CVec2) : Int :=
  norm2 u * (inner2 x x).re - gnorm (inner2 u x)
def qHxy (u x y : CVec2) : Gauss :=
  gsub (gscale (norm2 u) (inner2 x y)) (gmul (gconj (inner2 u x)) (inner2 u y))
def qDet (u x y : CVec2) : Int :=
  qHxx u x * qHxx u y - gnorm (qHxy u x y)
def qDetG (u x y : CVec2) : Int :=
  qHxx u x * qHxx u y - (qHxy u x y).re * (qHxy u x y).re
def qFHalf (u x y : CVec2) : Int := (qHxy u x y).im

theorem gauss_norm_mul (z w : Gauss) : gnorm (gmul z w) = gnorm z * gnorm w := by
  dsimp [gnorm, gmul]
  grobner

theorem gauss_conj_mul_self (z : Gauss) :
    (gmul (gconj z) z).re = gnorm z ∧ (gmul (gconj z) z).im = 0 := by
  constructor <;> dsimp [gmul, gconj, gnorm] <;> grobner

theorem qHxx_det (u x : CVec2) : qHxx u x = gnorm (det2 u x) := by
  dsimp [qHxx, norm2, inner2, det2, gnorm, gscale, gsub, gadd, gneg, gmul, gconj]
  grobner

theorem qHxy_det (u x y : CVec2) :
    qHxy u x y = gmul (gconj (det2 u x)) (det2 u y) := by
  apply gauss_ext
  · dsimp [qHxy, norm2, inner2, det2, gnorm, gscale, gsub, gadd, gneg, gmul, gconj]
    grobner
  · dsimp [qHxy, norm2, inner2, det2, gnorm, gscale, gsub, gadd, gneg, gmul, gconj]
    grobner

theorem qgt_det_zero (u x y : CVec2) : qDet u x y = 0 := by
  dsimp [qDet]
  rw [qHxx_det, qHxx_det, qHxy_det]
  dsimp [gnorm, gmul, gconj]
  grobner

theorem qgt_det_g_eq_f_half_sq (u x y : CVec2) :
    qDetG u x y = qFHalf u x y * qFHalf u x y := by
  have h := qgt_det_zero u x y
  dsimp [qDet, qDetG, qFHalf, gnorm] at h ⊢
  grobner

theorem qgt_det_g_eq_zero_iff_f_half_zero (u x y : CVec2) :
    qDetG u x y = 0 ↔ qFHalf u x y = 0 := by
  have h := qgt_det_g_eq_f_half_sq u x y
  constructor
  · intro hd
    have hf : qFHalf u x y * qFHalf u x y = 0 := by omega
    rcases Int.mul_eq_zero.mp hf with h0 | h0 <;> exact h0
  · intro hf
    rw [hf] at h
    omega

/-- A real two-component slice has zero cleared curvature and zero metric determinant. -/
def realVec2 (a b : Int) : CVec2 := ⟨⟨a, 0⟩, ⟨b, 0⟩⟩

theorem real_qgt_f_half_zero (a b c d e f : Int) :
    qFHalf (realVec2 a b) (realVec2 c d) (realVec2 e f) = 0 := by
  dsimp [qFHalf, qHxy, realVec2, norm2, inner2, gscale, gsub, gadd, gneg, gmul, gconj]
  grobner

theorem real_qgt_det_g_zero (a b c d e f : Int) :
    qDetG (realVec2 a b) (realVec2 c d) (realVec2 e f) = 0 := by
  apply (qgt_det_g_eq_zero_iff_f_half_zero _ _ _).mpr
  exact real_qgt_f_half_zero a b c d e f

/-- The complex law is non-trivial: this state has positive cleared det g but det Q = 0. -/
theorem complex_qgt_positive_witness :
    let u : CVec2 := ⟨⟨1, 0⟩, ⟨0, 1⟩⟩
    let x : CVec2 := ⟨⟨1, 0⟩, ⟨0, 0⟩⟩
    let y : CVec2 := ⟨⟨0, 0⟩, ⟨1, 0⟩⟩
    qDetG u x y = 1 ∧ qDet u x y = 0 ∧ qFHalf u x y = 1 := by
  decide

/-- Twelve integer coordinates give the universal Lieb two-component null law. -/
theorem lieb_qgt_det_zero_coords (a b c d e f g h i j k l : Int) :
    qDet (⟨⟨a, b⟩, ⟨c, d⟩⟩ : CVec2)
      (⟨⟨e, f⟩, ⟨g, h⟩⟩ : CVec2) (⟨⟨i, j⟩, ⟨k, l⟩⟩ : CVec2) = 0 := by
  exact qgt_det_zero _ _ _

theorem lieb_qgt_det_g_coords (a b c d e f g h i j k l : Int) :
    qDetG (⟨⟨a, b⟩, ⟨c, d⟩⟩ : CVec2)
      (⟨⟨e, f⟩, ⟨g, h⟩⟩ : CVec2) (⟨⟨i, j⟩, ⟨k, l⟩⟩ : CVec2) =
    qFHalf (⟨⟨a, b⟩, ⟨c, d⟩⟩ : CVec2)
      (⟨⟨e, f⟩, ⟨g, h⟩⟩ : CVec2) (⟨⟨i, j⟩, ⟨k, l⟩⟩ : CVec2) *
    qFHalf (⟨⟨a, b⟩, ⟨c, d⟩⟩ : CVec2)
      (⟨⟨e, f⟩, ⟨g, h⟩⟩ : CVec2) (⟨⟨i, j⟩, ⟨k, l⟩⟩ : CVec2) := by
  exact qgt_det_g_eq_f_half_sq _ _ _

/-! ### The same law in the `(0, uB, uC)` three-component embedding -/

def inner3 (u v : CVec3) : Gauss :=
  gadd (gadd (gmul (gconj u.a) v.a) (gmul (gconj u.b) v.b)) (gmul (gconj u.c) v.c)
def norm3G (u : CVec3) : Int := gnorm u.a + gnorm u.b + gnorm u.c
def liebEmbed (u : CVec2) : CVec3 := ⟨gzero, u.b, u.c⟩
def q3HxxG (u x : CVec3) : Int :=
  norm3G u * (inner3 x x).re - gnorm (inner3 u x)
def q3HxyG (u x y : CVec3) : Gauss :=
  gsub (gscale (norm3G u) (inner3 x y)) (gmul (gconj (inner3 u x)) (inner3 u y))
def q3DetGauss (u x y : CVec3) : Int :=
  q3HxxG u x * q3HxxG u y - gnorm (q3HxyG u x y)

theorem inner3_liebEmbed (u v : CVec2) :
    inner3 (liebEmbed u) (liebEmbed v) = inner2 u v := by
  apply gauss_ext <;>
    dsimp [inner3, inner2, liebEmbed, gzero, gadd, gmul, gconj] <;> grobner

theorem norm3G_liebEmbed (u : CVec2) : norm3G (liebEmbed u) = norm2 u := by
  dsimp [norm3G, norm2, liebEmbed, gzero, gnorm]
  grobner

theorem q3HxxG_liebEmbed (u x : CVec2) : q3HxxG (liebEmbed u) (liebEmbed x) = qHxx u x := by
  dsimp [q3HxxG, qHxx]
  simp only [inner3_liebEmbed, norm3G_liebEmbed]

theorem q3HxyG_liebEmbed (u x y : CVec2) :
    q3HxyG (liebEmbed u) (liebEmbed x) (liebEmbed y) = qHxy u x y := by
  apply gauss_ext <;>
    dsimp [q3HxyG, qHxy] <;>
    simp only [inner3_liebEmbed, norm3G_liebEmbed]

theorem lieb_cp1_qgt_det_zero (u x y : CVec2) :
    q3DetGauss (liebEmbed u) (liebEmbed x) (liebEmbed y) = 0 := by
  dsimp [q3DetGauss]
  rw [q3HxxG_liebEmbed, q3HxxG_liebEmbed, q3HxyG_liebEmbed]
  exact qgt_det_zero u x y

/-! ## Gauge-shift quadratic and the corrected minus-tau vertex -/

def quad (Q0 B A s : Int) : Int := Q0 + twoMul (B * s) + A * s * s
def quadRatNum (Q0 B A n d : Int) : Int :=
  Q0 * d * d + twoMul (B * n * d) + A * n * n

def quadCross (A B t : Int) : Int := A * t + B

theorem quad_complete_square (Q0 B A s : Int) :
    A * quad Q0 B A s = (A * s + B) * (A * s + B) + (A * Q0 - B * B) := by
  dsimp [quad, twoMul]
  grobner

theorem quad_difference_of_cross_zero (Q0 B A s t : Int) (h : A * t + B = 0) :
    quad Q0 B A s - quad Q0 B A t = A * ((s - t) * (s - t)) := by
  dsimp [quad, twoMul] at *
  grobner

theorem quad_minimal_of_cross_zero (Q0 B A s t : Int) (hA : 0 ≤ A)
    (h : A * t + B = 0) : quad Q0 B A t ≤ quad Q0 B A s := by
  have hd := quad_difference_of_cross_zero Q0 B A s t h
  have hp : 0 ≤ A * ((s - t) * (s - t)) := Int.mul_nonneg hA (sq_nonneg (s - t))
  omega

theorem quad_vertex_unique (_Q0 B A s t : Int) (hA : 0 < A)
    (hs : A * s + B = 0) (ht : A * t + B = 0) : s = t := by
  have hp : A * (s - t) = 0 := by
    rw [Int.mul_sub]
    omega
  rcases Int.mul_eq_zero.mp hp with h0 | h0
  · omega
  · omega

theorem quad_vertex_neg_tau (Q0 B A tau s : Int) (hA : 0 ≤ A)
    (h : A * (-tau) + B = 0) : quad Q0 B A (-tau) ≤ quad Q0 B A s := by
  exact quad_minimal_of_cross_zero Q0 B A s (-tau) hA h

theorem quad_vertex_neg_tau_unique (Q0 B A tau s : Int) (hA : 0 < A)
    (h : A * (-tau) + B = 0) (hs : A * s + B = 0) : s = -tau := by
  exact quad_vertex_unique Q0 B A s (-tau) hA hs h

theorem quad_periodic_to_embedding (Q0 B A tau s : Int)
    (h : A * (-tau) + B = 0) :
    quad Q0 B A (s - tau) = (Q0 - A * tau * tau) + A * s * s := by
  have hB : B = A * tau := by grobner
  rw [hB]
  dsimp [quad, twoMul]
  grobner

theorem quad_embedding_even (Q0 B A tau s : Int)
    (h : A * (-tau) + B = 0) :
    quad Q0 B A (s - tau) = quad Q0 B A ((-s) - tau) := by
  rw [quad_periodic_to_embedding Q0 B A tau s h,
    quad_periodic_to_embedding Q0 B A tau (-s) h]
  grobner

theorem quad_stationary_iff_cross_zero (Q0 B A t : Int) :
    (∀ k : Int, quad Q0 B A (t + k) - quad Q0 B A t = A * k * k) ↔ A * t + B = 0 := by
  constructor
  · intro h
    have h1 := h 1
    dsimp [quad, twoMul] at h1
    grobner
  · intro h k
    have hB : B = -(A * t) := by omega
    rw [hB]
    dsimp [quad, twoMul]
    grobner

theorem quadRatNum_vertex_difference (Q0 B A t : Int) :
    quadRatNum Q0 B A (-B) A - quad Q0 B A t * A * A =
      -(A * ((A * t + B) * (A * t + B))) := by
  dsimp [quadRatNum, quad, twoMul]
  grobner

theorem quadRatNum_sub_vertex (Q0 B A t n d : Int) (h : A * t + B = 0) :
    quadRatNum Q0 B A n d - quad Q0 B A t * d * d =
      A * ((n - t * d) * (n - t * d)) := by
  have hB : B = -(A * t) := by omega
  rw [hB]
  dsimp [quadRatNum, quad, twoMul]
  grobner

/-- Rational shifts are cleared by `d^2`; this gives the exact minimal-vertex iff law. -/
theorem quad_rational_minimal_iff_cross_zero (Q0 B A t : Int) (hA : 0 < A) :
    (∀ n d : Int, 0 < d → quad Q0 B A t * d * d ≤ quadRatNum Q0 B A n d) ↔
      A * t + B = 0 := by
  constructor
  · intro hmin
    have h := hmin (-B) A hA
    have hid := quadRatNum_vertex_difference Q0 B A t
    have hp : A * ((A * t + B) * (A * t + B)) ≤ 0 := by omega
    have hn : 0 ≤ A * ((A * t + B) * (A * t + B)) :=
      Int.mul_nonneg (by omega) (sq_nonneg (A * t + B))
    have hz : A * ((A * t + B) * (A * t + B)) = 0 := Int.le_antisymm hp hn
    rcases Int.mul_eq_zero.mp hz with h0 | h0
    · omega
    · exact sq_eq_zero h0
  · intro h n d hd
    have hid := quadRatNum_sub_vertex Q0 B A t n d h
    have hp : 0 ≤ A * ((n - t * d) * (n - t * d)) :=
      Int.mul_nonneg (by omega) (sq_nonneg (n - t * d))
    omega

theorem quad_vertex_eq_neg_div (B A : Int) (hA : A ≠ 0) (hdiv : A ∣ B) :
    A * (-(B / A)) + B = 0 := by
  rcases hdiv with ⟨k, hk⟩
  have hBk : B = A * k := by rw [hk, Int.mul_comm]
  have hkey : B / A = k := by
    rw [hBk]
    exact Int.mul_ediv_cancel_left k hA
  rw [hkey, hBk]
  grobner

theorem quad_minimal_at_neg_div (Q0 B A s : Int) (hA : 0 < A) (hdiv : A ∣ B) :
    quad Q0 B A (-(B / A)) ≤ quad Q0 B A s := by
  apply quad_minimal_of_cross_zero Q0 B A s (-(B / A)) (by omega)
  exact quad_vertex_eq_neg_div B A (by omega) hdiv

/-! ## Three-sublattice real metric variation and QGT witnesses -/

structure Vec3 where
  a : Int
  b : Int
  c : Int
deriving DecidableEq

def vdot (u v : Vec3) : Int := u.a * v.a + u.b * v.b + u.c * v.c
def vnorm (u : Vec3) : Int := vdot u u

def metricVar (u : Vec3) (i j : Fin 3) : Int :=
  match i, j with
  | 0, 0 => u.a * u.a * vnorm u - (u.a * u.a) * (u.a * u.a)
  | 0, 1 => -(u.a * u.a * (u.b * u.b))
  | 0, 2 => -(u.a * u.a * (u.c * u.c))
  | 1, 0 => -(u.b * u.b * (u.a * u.a))
  | 1, 1 => u.b * u.b * vnorm u - (u.b * u.b) * (u.b * u.b)
  | 1, 2 => -(u.b * u.b * (u.c * u.c))
  | 2, 0 => -(u.c * u.c * (u.a * u.a))
  | 2, 1 => -(u.c * u.c * (u.b * u.b))
  | 2, 2 => u.c * u.c * vnorm u - (u.c * u.c) * (u.c * u.c)

def metricRowSum (u : Vec3) (i : Fin 3) : Int :=
  metricVar u i 0 + metricVar u i 1 + metricVar u i 2

def metricDet (u : Vec3) : Int :=
  let m00 := metricVar u 0 0
  let m01 := metricVar u 0 1
  let m02 := metricVar u 0 2
  let m10 := metricVar u 1 0
  let m11 := metricVar u 1 1
  let m12 := metricVar u 1 2
  let m20 := metricVar u 2 0
  let m21 := metricVar u 2 1
  let m22 := metricVar u 2 2
  m00 * (m11 * m22 - m12 * m21) - m01 * (m10 * m22 - m12 * m20) +
    m02 * (m10 * m21 - m11 * m20)

def metricMinor (u : Vec3) : Int :=
  metricVar u 0 0 * metricVar u 1 1 - metricVar u 0 1 * metricVar u 1 0

def q3Hxx (u x : Vec3) : Int := vnorm u * vdot x x - vdot u x * vdot u x
def q3Hxy (u x y : Vec3) : Int := vnorm u * vdot x y - vdot u x * vdot u y
def q3DetG (u x y : Vec3) : Int := q3Hxx u x * q3Hxx u y - q3Hxy u x y * q3Hxy u x y
def q3DetQ (u x y : Vec3) : Int := q3DetG u x y

theorem metric_row_sum_zero (u : Vec3) (i : Fin 3) : metricRowSum u i = 0 := by
  match i with
  | 0 => dsimp [metricRowSum, metricVar, vnorm, vdot]; grobner
  | 1 => dsimp [metricRowSum, metricVar, vnorm, vdot]; grobner
  | 2 => dsimp [metricRowSum, metricVar, vnorm, vdot]; grobner

theorem metric_det_zero (u : Vec3) : metricDet u = 0 := by
  dsimp [metricDet, metricVar, vnorm, vdot]
  grobner

theorem metric_minor_formula (a b c : Int) :
    metricMinor (⟨a, b, c⟩ : Vec3) =
      ((a * a) * (b * b)) * (a * a + b * b + c * c) * (c * c) := by
  dsimp [metricMinor, metricVar, vnorm, vdot]
  grobner

theorem metric_rank_two_of_active (a b c : Int) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) :
    metricDet (⟨a, b, c⟩ : Vec3) = 0 ∧ 0 < metricMinor (⟨a, b, c⟩ : Vec3) := by
  constructor
  · exact metric_det_zero _
  · rw [metric_minor_formula]
    have ha2 := sq_pos ha
    have hb2 := sq_pos hb
    have hc2 := sq_pos hc
    have hn : 0 < a * a + b * b + c * c := by omega
    exact Int.mul_pos (Int.mul_pos (Int.mul_pos ha2 hb2) hn) hc2

def liebDir (i : Fin 3) : Int :=
  match i with
  | 0 => 0
  | 1 => 1
  | 2 => -1

theorem metric_lieb_a0_outer (b c : Int) (i j : Fin 3) :
    metricVar (⟨0, b, c⟩ : Vec3) i j =
      (b * b * c * c) * (liebDir i * liebDir j) := by
  match i, j with
  | 0, 0 => dsimp [metricVar, liebDir, vnorm, vdot]; grobner
  | 0, 1 => dsimp [metricVar, liebDir, vnorm, vdot]; grobner
  | 0, 2 => dsimp [metricVar, liebDir, vnorm, vdot]; grobner
  | 1, 0 => dsimp [metricVar, liebDir, vnorm, vdot]; grobner
  | 1, 1 => dsimp [metricVar, liebDir, vnorm, vdot]; grobner
  | 1, 2 => dsimp [metricVar, liebDir, vnorm, vdot]; grobner
  | 2, 0 => dsimp [metricVar, liebDir, vnorm, vdot]; grobner
  | 2, 1 => dsimp [metricVar, liebDir, vnorm, vdot]; grobner
  | 2, 2 => dsimp [metricVar, liebDir, vnorm, vdot]; grobner

theorem metric_lieb_a0_nonzero (b c : Int) (hb : b ≠ 0) (hc : c ≠ 0) :
    metricVar (⟨0, b, c⟩ : Vec3) 1 1 ≠ 0 := by
  rw [metric_lieb_a0_outer]
  dsimp [liebDir]
  have hb2 : b * b ≠ 0 := Int.mul_ne_zero hb hb
  have hc2 : c * c ≠ 0 := Int.mul_ne_zero hc hc
  have hp : (b * b) * (c * c) ≠ 0 := Int.mul_ne_zero hb2 hc2
  intro h
  apply hp
  grobner

theorem metric_lieb_a0_minor_zero (b c : Int) : metricMinor (⟨0, b, c⟩ : Vec3) = 0 := by
  dsimp [metricMinor, metricVar, vnorm, vdot]
  grobner

/-- The real Kagome cosine gauge has F = 0, so det Q and det g coincide here. -/
theorem kagome_escape_witness :
    let u : Vec3 := ⟨-28, -60, 80⟩
    let x : Vec3 := ⟨-117, -45, 120⟩
    let y : Vec3 := ⟨96, -80, 0⟩
    u.a ≠ 0 ∧ u.b ≠ 0 ∧ u.c ≠ 0 ∧
      0 < q3DetQ u x y ∧ q3DetQ u x y = 194795274240000 := by
  decide

theorem kagome_cosine_identity_witness :
    25 * (15 * 15 + 20 * 20 + 24 * 24) - 2 * 15 * 20 * 24 = 25 * 25 * 25 := by
  decide

theorem kagome_metric_rank_two_witness :
    metricDet (⟨-28, -60, 80⟩ : Vec3) = 0 ∧
      0 < metricMinor (⟨-28, -60, 80⟩ : Vec3) := by
  decide

theorem lieb_contrast_qgt_witness :
    let u : Vec3 := ⟨0, 50, -78⟩
    let x : Vec3 := ⟨0, 0, 52⟩
    let y : Vec3 := ⟨0, -60, 0⟩
    q3DetQ u x y = 0 ∧ metricMinor u = 0 := by
  decide

/-! ## RGBV null cone and metallic-mean quartic -/

def rgbvG (x y : Int) : Int := x * x + y * y
def rgbvB (x y : Int) : Int := x * x - y * y
def rgbvR (x y : Int) : Int := twoMul (x * y)
def rgbvQuartic (G s : Int) : Int := G * G * G * G - s * s * G * G - s * s
def rgbvUniversalQuartic (x y : Int) : Int :=
  let G := rgbvG x y
  let B := rgbvB x y
  let R := rgbvR x y
  G * G * G * G - B * B * G * G - (R * G) * (R * G)

theorem rgbv_null_cone (x y : Int) :
    rgbvR x y * rgbvR x y + rgbvB x y * rgbvB x y = rgbvG x y * rgbvG x y := by
  dsimp [rgbvR, rgbvB, rgbvG, twoMul]
  grobner

theorem rgbv_GB (x y : Int) :
    rgbvG x y * rgbvB x y = x * x * x * x - y * y * y * y := by
  dsimp [rgbvG, rgbvB]
  grobner

theorem rgbv_universal_quartic (x y : Int) : rgbvUniversalQuartic x y = 0 := by
  dsimp [rgbvUniversalQuartic, rgbvG, rgbvB, rgbvR, twoMul]
  grobner

private theorem quartic_elim (G B R s : Int)
    (hcone : R * R + B * B = G * G)
    (hR2 : (R * G) * (R * G) = s * s)
    (hB2 : B * B = s * s) :
    G * G * G * G - s * s * G * G - s * s = 0 := by
  grobner

theorem rgbv_quartic_of_signs (x y s : Int)
    (hR : rgbvR x y * rgbvG x y = s ∨ rgbvR x y * rgbvG x y = -s)
    (hB : rgbvB x y = s ∨ rgbvB x y = -s) :
    rgbvQuartic (rgbvG x y) s = 0 := by
  have hR2 : (rgbvR x y * rgbvG x y) * (rgbvR x y * rgbvG x y) = s * s := by
    rcases hR with h | h <;> rw [h] <;> grobner
  have hB2 : rgbvB x y * rgbvB x y = s * s := by
    rcases hB with h | h <;> rw [h] <;> grobner
  exact quartic_elim _ _ _ _ (rgbv_null_cone x y) hR2 hB2

private theorem rgbv_collapse (G B R s : Int)
    (hcone : R * R + B * B = G * G)
    (hR2 : (R * G) * (R * G) = s * s)
    (hB2 : B * B = s * s) : G = 0 ∧ B = 0 ∧ R = 0 ∧ s = 0 := by
  have hGn := sq_nonneg G
  have hEq : G * G = (R * R) * (G * G + 1) := by grobner
  have hRzero : R = 0 := by
    by_cases hR : R = 0
    · exact hR
    · have hR1 : 1 ≤ R * R := by
        have hp := sq_pos hR
        omega
      have hf : G * G + 1 ≤ (R * R) * (G * G + 1) := by
        have hh := Int.mul_le_mul_of_nonneg_right hR1 (by omega : 0 ≤ G * G + 1)
        simpa using hh
      omega
  have hG2 : G * G = 0 := by rw [hRzero] at hEq; simpa using hEq
  have hG : G = 0 := sq_eq_zero hG2
  have hB2zero : B * B = 0 := by
    rw [hRzero, hG] at hcone
    simpa using hcone
  have hB : B = 0 := sq_eq_zero hB2zero
  have hs : s = 0 := by
    rw [hB] at hB2
    have : s * s = 0 := by omega
    exact sq_eq_zero this
  exact ⟨hG, hB, hRzero, hs⟩

theorem rgbv_signs_force_zero (x y s : Int)
    (hR : rgbvR x y * rgbvG x y = s ∨ rgbvR x y * rgbvG x y = -s)
    (hB : rgbvB x y = s ∨ rgbvB x y = -s) : x = 0 ∧ y = 0 ∧ s = 0 := by
  have hR2 : (rgbvR x y * rgbvG x y) * (rgbvR x y * rgbvG x y) = s * s := by
    rcases hR with h | h <;> rw [h] <;> grobner
  have hB2 : rgbvB x y * rgbvB x y = s * s := by
    rcases hB with h | h <;> rw [h] <;> grobner
  have hc := rgbv_collapse (rgbvG x y) (rgbvB x y) (rgbvR x y) s
    (rgbv_null_cone x y) hR2 hB2
  have hG := hc.1
  have hs := hc.2.2.2
  dsimp [rgbvG] at hG
  have hxn := sq_nonneg x
  have hyn := sq_nonneg y
  have hx2 : x * x = 0 := by omega
  have hy2 : y * y = 0 := by omega
  exact ⟨sq_eq_zero hx2, sq_eq_zero hy2, hs⟩

theorem purple_star_no_integer (s : Int) : 2 * s * s ≠ 1 := by
  intro h
  have h' : 2 * (s * s) = 1 := by simpa only [Int.mul_assoc] using h
  omega

/-- Cleared form of the real crossing `G^2 = 1`, `s = p/q`, `2s^2 = 1`. -/
theorem purple_star_cleared_quartic (p q G : Int)
    (hcross : 2 * p * p = q * q) (hG : G * G = 1) :
    q * q * G * G * G * G - p * p * G * G - p * p = 0 := by
  have hleft : q * q * G * G * G * G = q * q := by grobner
  have hmid : p * p * G * G = p * p := by grobner
  rw [hleft, hmid]
  grobner

end LiebKagomeQgtGaugeCore
