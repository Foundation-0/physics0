import Hubbard.Gram

/-!
# Soundness of the checker

For every certificate: if the checker accepts, the energy bound holds for every translation-invariant state with density
one.  `Reach` is the invariant that lets the run be split over several theorems.
-/

namespace Hubbard
open Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast
set_option linter.unusedSectionVars false

/-! ### Images under the point group -/

theorem beqL_sound (a : PL) : ∀ b, beqL a b = true → a = b := by
  induction a with
  | nil => intro b h; cases b with
    | nil => rfl
    | cons y t => cases h
  | cons x a ih => intro b h; cases b with
    | nil => cases h
    | cons y t =>
      have h1 := bif_and (show bif' (Nat.beq x y) (beqL a t) false = true from h)
      rw [Nat.eq_of_beq_eq_true h1.1, ih t h1.2]

theorem siteOk_sound {n : Nat} (h : siteOk n = true) : n % 64 ≤ 16 ∧ n / 64 ≤ 16 := by
  have h1 := bif_and h
  exact ⟨Nat.le_of_ble_eq_true h1.1, Nat.le_of_ble_eq_true h1.2⟩

theorem nth8 (a b c d e f g h : Nat) : nth 0 [a, b, c, d, e, f, g, h] 0 = a ∧ nth 0 [a, b, c, d, e, f, g, h] 1 = b ∧ nth 0 [a, b, c, d, e, f, g, h] 2 = c
    ∧ nth 0 [a, b, c, d, e, f, g, h] 3 = d ∧ nth 0 [a, b, c, d, e, f, g, h] 4 = e ∧ nth 0 [a, b, c, d, e, f, g, h] 5 = f ∧ nth 0 [a, b, c, d, e, f, g, h] 6 = g
    ∧ nth 0 [a, b, c, d, e, f, g, h] 7 = h := ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

theorem actN_sound {g n : Nat} (hg : g < 8) (h : siteOk n = true) : st (actN g n) = act g (st n) ∧ actN g n < 4096 := by
  obtain ⟨h1, h2⟩ := siteOk_sound h
  have e : actN g n = nth 0 [actN.mkp' (n % 64) (n / 64), actN.mkp' (Nat.sub 16 (n / 64)) (n % 64), actN.mkp' (Nat.sub 16 (n % 64)) (Nat.sub 16 (n / 64)),
      actN.mkp' (n / 64) (Nat.sub 16 (n % 64)), actN.mkp' (Nat.sub 16 (n % 64)) (n / 64), actN.mkp' (n % 64) (Nat.sub 16 (n / 64)), actN.mkp' (n / 64) (n % 64),
      actN.mkp' (Nat.sub 16 (n / 64)) (Nat.sub 16 (n % 64))] g := by
    unfold actN; rw [force_eq, force_eq]; rfl
  rw [e]
  have sb : ∀ a, Nat.sub 16 a = 16 - a := fun _ => rfl
  have mk : ∀ a b, actN.mkp' a b = a + 64 * b := fun _ _ => rfl
  simp only [sb, mk]
  obtain ⟨n0, n1, n2, n3, n4, n5, n6, n7⟩ := nth8 (n % 64 + 64 * (n / 64)) (16 - n / 64 + 64 * (n % 64)) (16 - n % 64 + 64 * (16 - n / 64))
    (n / 64 + 64 * (16 - n % 64)) (16 - n % 64 + 64 * (n / 64)) (n % 64 + 64 * (16 - n / 64)) (n / 64 + 64 * (n % 64)) (16 - n / 64 + 64 * (16 - n % 64))
  clear e
  rcases lt8 hg with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl <;>
    simp only [n0, n1, n2, n3, n4, n5, n6, n7, act, st, Prod.mk.injEq] <;> clear n0 n1 n2 n3 n4 n5 n6 n7 <;> omega

theorem sitesOk_sound {D : PL} (h : sitesOk D = true) : ∀ q ∈ D, siteOk (fs q) = true ∧ siteOk (sn q) = true :=
  fun q hq => bif_and (all'_mem h q hq)

theorem actP_sound {g : Nat} (hg : g < 8) (r : Bool) (D : PL) (h : ∀ q ∈ D, siteOk (fs q) = true ∧ siteOk (sn q) = true) :
    (onP st ((actP g r D).map dc)).Perm (onP (act g) (if r = true then rev (onP st (D.map dc)) else onP st (D.map dc))) := by
  induction D with
  | nil => cases r <;> exact List.Perm.refl _
  | cons q D ih =>
    have ih := ih (fun q hq => h q (List.mem_cons_of_mem _ hq))
    have hq := h q List.mem_cons_self
    have a1 := actN_sound hg hq.1
    have a2 := actN_sound hg hq.2
    have e : actP g r (q :: D) = ins (bif' r (mkp (actN g (sn q)) (actN g (fs q))) (mkp (actN g (fs q)) (actN g (sn q)))) (actP g r D) := by
      show force _ (fun n => ins n (actP g r D)) = _
      exact force_eq _ _
    rw [e]
    refine (((ins_perm _ _).map dc).map _).trans ?_
    rw [List.map_cons, List.map_cons]
    cases r with
    | false =>
      refine List.Perm.trans (List.Perm.cons _ ih) ?_
      show List.Perm ((fun p : Nat × Nat => (st p.1, st p.2)) (dc (mkp (actN g (fs q)) (actN g (sn q)))) :: _) _
      rw [dc_mkp a1.2 a2.2]
      show List.Perm ((st (actN g (fs q)), st (actN g (sn q))) :: _) _
      rw [a1.1, a2.1]; exact List.Perm.refl _
    | true =>
      refine List.Perm.trans (List.Perm.cons _ ih) ?_
      show List.Perm ((fun p : Nat × Nat => (st p.1, st p.2)) (dc (mkp (actN g (sn q)) (actN g (fs q)))) :: _) _
      rw [dc_mkp a2.2 a1.2]
      show List.Perm ((st (actN g (sn q)), st (actN g (fs q))) :: _) _
      rw [a1.1, a2.1]; exact List.Perm.refl _

theorem imOk_sound {o : Orb} (h : imOk o = true) {g : Nat} (hg : g < 8) :
    (onS st (dS (nth ([], 0) o.im g))).1.Perm (onS (act g) (Xo o)).1 ∧ (onS st (dS (nth ([], 0) o.im g))).2 = (onS (act g) (Xo o)).2 := by
  have h1 := bif_and h
  have h2 := bif_and h1.2
  have hs := bif_and h2.1
  have h3 := bif_and (all'_mem h2.2 g (by rw [← range8]; exact List.mem_range.mpr hg))
  refine ⟨?_, ?_⟩
  · show (onP st ((nth ([], 0) o.im g).1.map dc)).Perm _
    rw [beqL_sound _ _ h3.1]
    exact actP_sound hg false _ (sitesOk_sound h1.1)
  · show (st (fs (nth ([], 0) o.im g).2), st (sn (nth ([], 0) o.im g).2)) = (act g (st (fs (nth ([], 0) o.im 0).2)), act g (st (sn (nth ([], 0) o.im 0).2)))
    have a1 := actN_sound hg hs.1
    have a2 := actN_sound hg hs.2
    rw [Nat.eq_of_beq_eq_true h3.2]
    have d := dc_mkp a1.2 a2.2
    rw [show ∀ q, (st (fs q), st (sn q)) = (st (dc q).1, st (dc q).2) from fun _ => rfl, d]
    show (st (actN g _), st (actN g _)) = _
    rw [a1.1, a2.1]

section
variable {A : Type} [Ring A] {M : CAR A} {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K]
  [OrderedRing K] {S : State M K}

theorem Yb_perm (sec : Sec) {x x' y y' : Seed Site} (h1 : x.1.Perm x'.1) (h2 : x.2 = x'.2) (h3 : y.1.Perm y'.1) (h4 : y.2 = y'.2) :
    S.Yb sec x y = S.Yb sec x' y' := by
  unfold State.Yb
  apply lsum_congr; intro h _
  have op : ∀ s (x x' : Seed Site), x.1.Perm x'.1 → x.2 = x'.2 → M.op sec s (onS (act h) x) = M.op sec s (onS (act h) x') := by
    intro s x x' h1 h2
    have e : M.E (onS (act h) x).1 = M.E (onS (act h) x').1 := M.E_perm (h1.map _)
    have e2 : (onS (act h) x).2 = (onS (act h) x').2 := by unfold onS; rw [h2]
    unfold CAR.op
    rw [e, e2]
  unfold CAR.Y
  congr 1
  apply lsum_congr; intro s _
  rw [op s x x' h1 h2, op s y y' h3 h4]

theorem wb_act {g : Nat} (hg : g < 8) (D : List (Site × Site)) : S.wb (onP (act g) D) = S.wb D := by
  unfold State.wb
  have e : lsum (List.range 8) (fun h => S.w (M.E (onP (act h) (onP (act g) D)))) = lsum (List.range 8) (fun h => S.w (M.E (onP (act (mulT h g)) D))) := by
    apply lsum_congr; intro h hh
    rw [State.onP_onP]
    congr 3
    funext s; exact (act_mul (List.mem_range.mp hh) hg s).symm
  rw [e, ← lsum_map (List.range 8) (fun h => mulT h g) (fun h => S.w (M.E (onP (act h) D)))]
  exact lsum_perm (mulT_perm g hg) _

variable {tab nc : Nat} {Q : K → Prop}

/-! ### The loops -/

theorem kstep_good (ti : TransInv S) (ht : tabOk nc tab = true) (sec : Sec) {x y : Orb} (hx : imOk x = true) (hy : imOk y = true) {k : Nat} (hk : k < 8)
    (W : Int) {c : Cont} {X : K} (hc : Good S tab nc Q c X) :
    Good S tab nc Q (kstep tab nc sec x.im y.im k W c) ((W : K) * S.Yb sec (Xo x) (onS (act k) (Xo y)) + X) := by
  intro h P N T a hA hr
  unfold kstep at hr
  simp only [force_eq] at hr
  have hg : Nat.mod h 8 < 8 := Nat.mod_lt _ (by omega)
  have hg2 : mulK (Nat.mod h 8) k < 8 := mulT_lt _ _
  generalize Nat.mod h 8 = g at *
  have ix := imOk_sound hx hg
  have iy := imOk_sound hy hg2
  have e : S.Yb sec (onS st (dS (nth ([], 0) x.im g))) (onS st (dS (nth ([], 0) y.im (mulK g k)))) = S.Yb sec (Xo x) (onS (act k) (Xo y)) := by
    rw [Yb_perm sec ix.1 ix.2 iy.1 iy.2, mulK_eq, ← State.onS_mulT hg hk, S.Yb_act sec hg]
  rw [bif_eq] at hr
  split at hr
  · have := prodF_good ti ht sec W _ _ hc _ _ _ _ _ hA hr
    rwa [S.Yb_symm, e] at this
  · have := prodF_good ti ht sec W _ _ hc _ _ _ _ _ hA hr
    rwa [e] at this

theorem kloop_good (ti : TransInv S) (ht : tabOk nc tab = true) (sec : Sec) {x y : Orb} (hx : imOk x = true) (hy : imOk y = true)
    {c : Cont} {X : K} (hc : Good S tab nc Q c X) (n : Nat) : ∀ (k V : Nat) (f : Nat → Int), k + n ≤ 8 → V = (pkI B128 n (fun i => f i + offW)).toNat →
      (∀ i < n, (f i).natAbs ≤ 0x2000000000000000000000000000000) →
      Good S tab nc Q (kloop tab nc sec x.im y.im c n k V) (ks n (fun i => ((f i : Int) : K) * S.Yb sec (Xo x) (onS (act (k + i)) (Xo y))) + X) := by
  induction n with
  | zero => intro k V f _ _ _; exact hc.congr (by simp only [ks]; grind)
  | succ n ih =>
    intro k V f hk hV hf
    have s := pkI_split (B := B128) n (fun i => f i + offW) (fun i hi => by have := hf i hi; unfold offW B128; omega)
    rw [← hV] at s
    have e1 : Int.sub (Int.ofNat (Nat.mod V B128)) (Int.ofNat offW) = f 0 := by
      show ((V % B128 : Nat) : Int) - ((offW : Nat) : Int) = f 0
      rw [s.1]; omega
    have e2 : Nat.shiftRight V 128 = (pkI B128 n (fun i => f (i + 1) + offW)).toNat := by
      show V >>> 128 = _
      rw [Nat.shiftRight_eq_div_pow]; exact s.2
    have e : kloop tab nc sec x.im y.im c (n + 1) k V = kstep tab nc sec x.im y.im k (f 0) (kloop tab nc sec x.im y.im c n (k + 1) (Nat.shiftRight V 128)) := by
      show forceInt (Int.sub (Int.ofNat (Nat.mod V B128)) (Int.ofNat offW)) (fun W => kstep tab nc sec x.im y.im k W
        (force (Nat.succ k) fun k' => force (Nat.shiftRight V 128) fun V' => kloop tab nc sec x.im y.im c n k' V')) = _
      rw [forceInt_eq, e1, force_eq, force_eq]
    rw [e]
    have h1 := ih (k + 1) (Nat.shiftRight V 128) (fun i => f (i + 1)) (by omega) e2 (fun i hi => hf (i + 1) (by omega))
    refine (kstep_good ti ht sec hx hy (by omega) (f 0) h1).congr ?_
    simp only [ks]
    rw [show (fun i => ((f (i + 1) : Int) : K) * S.Yb sec (Xo x) (onS (act (k + 1 + i)) (Xo y))) = (fun i => ((f (i + 1) : Int) : K) * S.Yb sec (Xo x) (onS (act (k + (i + 1))) (Xo y))) by
      funext i; rw [show k + 1 + i = k + (i + 1) by omega]]
    simp only [Nat.add_zero]; grind

def OrbOk (bs : List Blk) (o : Orb) : Prop := imOk o = true ∧ RowsOk bs o

theorem yloop_good (ti : TransInv S) (ht : tabOk nc tab = true) (sec : Sec) {bs : List Blk} (hb : BsOk bs) {x : Orb} (hx : OrbOk bs x)
    {f : Int} (hf : f.natAbs ≤ 2) (ys : List Orb) (hys : ∀ y ∈ ys, OrbOk bs y) {c : Cont} {X : K} (hc : Good S tab nc Q c X) :
    ∀ hs : List Nat, Good S tab nc Q (fun _ => yloop tab nc sec x.im (rxOf x.rows bs 0) f ys c hs) (lsum ys (fun y => PV S sec bs f x y) + X) := by
  induction ys with
  | nil => intro hs; exact Good.congr (c := fun _ => c 0) (fun _ P N T a hA hr => hc 0 P N T a hA hr) (by simp only [lsum_nil]; grind)
  | cons y ys ih =>
    intro hs
    cases hs with
    | nil => intro _ P N T a _ hr; cases hr
    | cons h t =>
      have h1 := ih (fun y hy => hys y (List.mem_cons_of_mem _ hy)) t
      have hy := hys y List.mem_cons_self
      have rx := rxOk hb hx.2
      have ry := ryOk (x := x) hy.2
      intro _ P N T a hA hr
      have hr' : force (Int.toNat (Int.add (wts f (rxOf x.rows bs 0) y.rows) (Int.ofNat offW8)))
        (fun V => kloop tab nc sec x.im y.im (fun _ => yloop tab nc sec x.im (rxOf x.rows bs 0) f ys c t) 8 0 V h P N T) = true := hr
      rw [force_eq] at hr'
      have := kloop_good ti ht sec hx.1 hy.1 h1 8 0 _ (wk f (rxOf x.rows bs 0) y.rows) (by omega) (wts_add rx ry) (fun i hi => wk_bound hf rx ry hi) h P N T a hA hr'
      simp only [Nat.zero_add] at this
      rw [lsum_cons, show PV S sec bs f x y + lsum ys (fun y => PV S sec bs f x y) + X = PV S sec bs f x y + (lsum ys (fun y => PV S sec bs f x y) + X) by grind]
      exact this

theorem xloop_good (ti : TransInv S) (ht : tabOk nc tab = true) (sec : Sec) {bs : List Blk} (hb : BsOk bs) {c : Cont} {X : K} (hc : Good S tab nc Q c X)
    (hs : List (List Nat)) : ∀ xs : List Orb, (∀ x ∈ xs, OrbOk bs x) →
      Good S tab nc Q (fun _ => xloop tab nc sec bs c hs xs) (tri S sec bs xs hs.length + X) := by
  induction hs with
  | nil => intro xs _; exact Good.congr (c := fun _ => c 0) (fun _ P N T a hA hr => hc 0 P N T a hA hr) (by simp only [tri, List.length_nil]; grind)
  | cons h hs ih =>
    intro xs hxs
    cases xs with
    | nil => intro _ P N T a _ hr; cases hr
    | cons x t =>
      have hx := hxs x List.mem_cons_self
      have ht' := fun y hy => hxs y (List.mem_cons_of_mem _ hy)
      have h1 := ih t ht'
      have h2 := yloop_good ti ht sec hb hx (f := 2) (by decide) t ht' h1 (List.tail h)
      have h3 := yloop_good ti ht sec hb hx (f := 1) (by decide) [x] (fun y hy => by rw [List.mem_singleton.mp hy]; exact hx) h2 h
      intro z P N T a hA hr
      have hr' : rowsX x.rows bs 0 (fun rx => yloop tab nc sec x.im rx 1 [x] (fun _ => yloop tab nc sec x.im rx 2 t (fun _ => xloop tab nc sec bs c hs t) (List.tail h)) h P N T) = true := hr
      rw [rowsX_eq] at hr'
      have := h3 z P N T a hA hr'
      simp only [tri, List.length_cons]
      rw [lsum_cons, lsum_nil] at this
      rwa [show PV S sec bs 1 x x + (lsum t (fun y => PV S sec bs 2 x y) + tri S sec bs t hs.length) + X
        = PV S sec bs 1 x x + 0 + (lsum t (fun y => PV S sec bs 2 x y) + (tri S sec bs t hs.length + X)) by grind]

theorem wloop_good (ti : TransInv S) (ht : tabOk nc tab = true) (ws : List Ward) {c : Cont} {X : K} (hc : Good S tab nc Q c X) :
    Good S tab nc Q (fun _ => wloop tab nc ws c) X := by
  induction ws with
  | nil => exact fun _ P N T a hA hr => hc 0 P N T a hA hr
  | cons w ws ih =>
    have s := fun d {c : Cont} {X : K} (hc : Good S tab nc Q c X) => step_good ti ht w.m d hc
    have h := s (mrg [mkp (fs w.q1) (sn w.q1), mkp (fs w.q2) (sn w.q2), mkp (fs w.q3) (sn w.q3)] w.D) <|
      s (mrg [mkp (fs w.q1) (sn w.q1), mkp (fs w.q2) (sn w.q3), mkp (fs w.q3) (sn w.q2)] w.D) <|
      s (mrg [mkp (fs w.q1) (sn w.q2), mkp (fs w.q2) (sn w.q1), mkp (fs w.q3) (sn w.q3)] w.D) <|
      s (mrg [mkp (fs w.q1) (sn w.q2), mkp (fs w.q2) (sn w.q3), mkp (fs w.q3) (sn w.q1)] w.D) <|
      s (mrg [mkp (fs w.q1) (sn w.q3), mkp (fs w.q2) (sn w.q1), mkp (fs w.q3) (sn w.q2)] w.D) <|
      s (mrg [mkp (fs w.q1) (sn w.q3), mkp (fs w.q2) (sn w.q2), mkp (fs w.q3) (sn w.q1)] w.D) ih
    refine Good.congr (c := fun _ => wloop tab nc (w :: ws) c) (fun _ P N T a hA hr => h w.h P N T a hA hr) ?_
    have v : ∀ a b c d e f : Nat, a < 4096 → b < 4096 → c < 4096 → d < 4096 → e < 4096 → f < 4096 →
        val S (mrg [mkp a b, mkp c d, mkp e f] w.D) = S.wb ((st a, st b) :: (st c, st d) :: (st e, st f) :: onP st (w.D.map dc)) := by
      intro a b c d e f ha hb hc hd he hf
      rw [val_perm S (mrg_perm _ _)]
      unfold val wbs
      simp only [List.cons_append, List.nil_append, List.map_cons, dc_mkp ha hb, dc_mkp hc hd, dc_mkp he hf]; rfl
    have f := fs_lt
    have n := sn_lt
    rw [v _ _ _ _ _ _ (f _) (n _) (f _) (n _) (f _) (n _), v _ _ _ _ _ _ (f _) (n _) (f _) (n _) (f _) (n _), v _ _ _ _ _ _ (f _) (n _) (f _) (n _) (f _) (n _),
      v _ _ _ _ _ _ (f _) (n _) (f _) (n _) (f _) (n _), v _ _ _ _ _ _ (f _) (n _) (f _) (n _) (f _) (n _), v _ _ _ _ _ _ (f _) (n _) (f _) (n _) (f _) (n _)]
    have p := S.wb_pauli (st (fs w.q1)) (st (fs w.q2)) (st (fs w.q3)) (st (sn w.q1)) (st (sn w.q2)) (st (sn w.q3)) (onP st (w.D.map dc))
    generalize ((w.m : Int) : K) = m at *
    have := congrArg (fun z => m * z) p
    grind

theorem sloop_good (ti : TransInv S) (ht : tabOk nc tab = true) (ws : List Sym) {c : Cont} {X : K} (hc : Good S tab nc Q c X) :
    Good S tab nc Q (fun _ => sloop tab nc ws c) X := by
  induction ws with
  | nil => exact fun _ P N T a hA hr => hc 0 P N T a hA hr
  | cons w ws ih =>
    intro _ P N T a hA hr
    have h1 := bif_and (show bif' (sitesOk w.D) (bif' (Nat.ble w.g 7)
      (step tab nc w.m (mrg w.D []) (step tab nc (Int.neg w.m) (actP w.g w.r w.D) (fun _ => sloop tab nc ws c)) w.h P N T) false) false = true from hr)
    have h2 := bif_and h1.2
    have hg : w.g < 8 := Nat.lt_succ_of_le (Nat.le_of_ble_eq_true h2.1)
    have h := step_good ti ht w.m (mrg w.D []) (step_good ti ht (Int.neg w.m) (actP w.g w.r w.D) ih) w.h P N T a hA h2.2
    have e1 : val S (mrg w.D []) = S.wb (onP st (w.D.map dc)) := by
      rw [val_perm S (mrg_perm _ _), List.append_nil]; rfl
    have e2 : val S (actP w.g w.r w.D) = S.wb (onP st (w.D.map dc)) := by
      show S.wb (onP st ((actP w.g w.r w.D).map dc)) = _
      rw [S.wb_perm (actP_sound hg w.r w.D (sitesOk_sound h1.1)), wb_act hg]
      cases w.r with
      | false => rfl
      | true => exact S.wb_rev _
    rw [e1, e2, show ((Int.neg w.m : Int) : K) = -((w.m : Int) : K) from Ring.intCast_neg w.m] at h
    rwa [show a + X = a + (((w.m : Int) : K) * S.wb (onP st (w.D.map dc)) + (-((w.m : Int) : K) * S.wb (onP st (w.D.map dc)) + X)) by grind]

/-- the end of a segment: the stored state represents the number reached -/
theorem stop_good (P' N' T' : Nat) : Good S tab nc (fun a => Acc S tab nc P' N' T' a) (stop P' N' T') 0 := by
  intro _ P N T a hA hr
  have h1 := bif_and (show bif' (Nat.beq P P') (bif' (Nat.beq N N') (Nat.beq T T') false) false = true from hr)
  have h2 := bif_and h1.2
  rw [← Nat.eq_of_beq_eq_true h1.1, ← Nat.eq_of_beq_eq_true h2.1, ← Nat.eq_of_beq_eq_true h2.2]
  rwa [show a + 0 = a by grind]

theorem acc_zero : Acc S tab nc 0 0 0 0 := by
  refine ⟨fun _ => 0, fun _ => 0, ?_, ?_, ?_, ?_⟩
  · induction nc with
    | zero => rfl
    | succ n ih => simp only [pk]; rw [← ih]
  · induction nc with
    | zero => rfl
    | succ n ih => simp only [pk]; rw [← ih]
  · have : ∀ n, sm n (fun _ => 0) = 0 := by intro n; induction n with
      | zero => rfl
      | succ n ih => simp only [sm]; rw [ih]
    rw [this]; exact Nat.le_refl _
  · unfold num
    have : ∀ (n : Nat) (v : Nat → K), ks n (fun i => (((0 : Nat) : K) - ((0 : Nat) : K)) * v i) = 0 := by
      intro n; induction n with
      | zero => intro v; rfl
      | succ n ih => intro v; simp only [ks]; rw [ih (fun i => v (i + 1))]; grind
    rw [this]
end
end Hubbard
