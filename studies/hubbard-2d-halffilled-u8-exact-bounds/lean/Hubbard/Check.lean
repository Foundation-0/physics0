import Hubbard.State

/-!
# The certificate checker

All functions are written with recursors and the primitive operations on natural numbers, because they are evaluated by
the kernel.  `Sound.lean` proves that acceptance implies the energy bound, whatever the data are.

Site code `n` stands for the site `(n % 64 - 8, n / 64 - 8)`, pair code `q` for the pair of site codes
`(q % 4096, q / 4096 % 4096)`.  The run is resumable: a segment starts from one accumulator state and ends in another, so
that a long computation can be split over several theorems.
-/

namespace Hubbard
noncomputable section

/-- evaluate `x` before calling `f` -/
@[reducible] def force {β : Type} (x : Nat) (f : Nat → β) : β := Nat.rec (motive := fun _ => β) (f 0) (fun m _ => f (Nat.succ m)) x
@[reducible] def forceInt {β : Type} (x : Int) (f : Int → β) : β :=
  Int.rec (motive := fun _ => β) (fun m => force m fun m => f (Int.ofNat m)) (fun m => force m fun m => f (Int.negSucc m)) x
/-- evaluate a huge `x`, which the kernel then remembers, before continuing -/
@[reducible] def seqN (x : Nat) (f : Nat → Bool) : Bool := Bool.rec (motive := fun _ => Bool) false (f x) (Nat.ble 0 x)
@[reducible] def lrec {α β : Type} (z : β) (f : α → List α → β → β) (l : List α) : β := List.rec (motive := fun _ => β) z f l
@[reducible] def bif' {β : Type} (b : Bool) (x y : β) : β := Bool.rec (motive := fun _ => β) y x b

/-- the site of a code -/
def st (n : Nat) : Site := ((((n % 64 : Nat) : Int) - 8), ((n / 64 : Nat) : Int) - 8)

/-- list of pair codes -/
abbrev PL := List Nat
/-- coded seed: pair list and the pair code of its two marked sites -/
abbrev CS := PL × Nat

/-- offset of factor entries -/
abbrev offL : Nat := 0x400000000000
/-- offset of Gram entries -/
abbrev offG : Nat := 0x8000000000000000000000000000
/-- `2^128`, the lane size of the accumulators -/
abbrev B128 : Nat := 0x100000000000000000000000000000000
/-- `2^127`, the offset of the packed weights -/
abbrev offW : Nat := 0x80000000000000000000000000000000
/-- `2^24`, the size of a pair code -/
abbrev B24 : Nat := 0x1000000

def nth {α : Type} (d : α) (l : List α) : Nat → α :=
  lrec (fun _ => d) (fun a _ ih k => Nat.rec (motive := fun _ => α) a (fun m _ => ih m) k) l
def all' {α : Type} (l : List α) (f : α → Bool) : Bool := lrec true (fun a _ ih => bif' (f a) ih false) l

@[reducible] def fs (q : Nat) : Nat := Nat.mod q 4096
@[reducible] def sn (q : Nat) : Nat := Nat.mod (Nat.div q 4096) 4096
@[reducible] def mkp (a b : Nat) : Nat := Nat.add a (Nat.mul 4096 b)

def ins (p : Nat) (l : PL) : PL := lrec [p] (fun q t ih => bif' (Nat.ble p q) (p :: q :: t) (q :: ih)) l
/-- insert all of `acc` into `D` -/
def mrg (acc D : PL) : PL := lrec D (fun p _ ih => ins p ih) acc
/-- all pairs reversed, sorted -/
def revK (l : PL) : PL := lrec [] (fun p _ ih => force (mkp (sn p) (fs p)) fun q => ins q ih) l
def rapp (pre : PL) : PL → PL := lrec (fun t => t) (fun a _ ih t => ih (a :: t)) pre

/-- a huge number from chunks of 8192 bits -/
def cat (l : List Nat) : Nat := lrec 0 (fun c _ ih => Nat.add c (Nat.shiftLeft ih 8192)) l

/-- continuation: remaining hints, positive accumulator, negative accumulator, total weight -/
abbrev Cont := Nat → Nat → Nat → Nat → Bool

/-- a list of pair codes as one number, ending with the digit one -/
def enc (d : PL) : Nat := lrec 1 (fun q _ ih => Nat.add (Nat.mod q B24) (Nat.mul B24 ih)) d

/-- the stored code of class `i`: its length plus eight times its `enc` -/
@[reducible] def fld (tab i : Nat) : Nat := Nat.mod (Nat.shiftRight tab (Nat.mul 128 i)) B128

/-- the code of class `i`; the table is stored in reverse order, so that frequent classes are found fast -/
@[reducible] def tfld (tab nc i : Nat) : Nat := fld tab (Nat.sub (Nat.pred nc) i)

/-- account for `W * (moment of d)` -/
def step (tab nc : Nat) (W : Int) (d : PL) (c : Cont) : Cont := fun h P N S =>
  force (Nat.mod h 32768) fun i => force (Nat.mul 4097 (Nat.land (Nat.shiftRight h 15) 975)) fun t => force (tfld tab nc i) fun F =>
  bif' (Nat.ble (Nat.succ i) nc)
   (bif' (Nat.beq (enc d) (Nat.add (Nat.div F 8) (Nat.mul t (Nat.mod 0x1000001000001000001000001000001000001 (Nat.pow 2 (Nat.mul 24 (Nat.mod F 8)))))))
    (force (Nat.shiftRight h 25) fun h' =>
      Int.rec (motive := fun _ => Bool)
        (fun m => seqN (Nat.add P (Nat.shiftLeft m (Nat.mul 128 i))) fun P' => force (Nat.add S m) fun S' => c h' P' N S')
        (fun m => seqN (Nat.add N (Nat.shiftLeft (Nat.succ m) (Nat.mul 128 i))) fun N' => force (Nat.add S (Nat.succ m)) fun S' => c h' P N' S') W)
    false) false

/-- run `g` over all contractions of an annihilator at `j` with `D` -/
def contrF (j : Nat) (g : PL → Nat → Cont → Cont) (D : PL) : PL → Cont → Cont :=
  lrec (fun _ c => c) (fun q t ih pre c => bif' (Nat.beq j (fs q)) (g (rapp pre t) q (ih (q :: pre) c)) (ih (q :: pre) c)) D

/-- run `st` over all terms of the product `E D * E D'`, with the pairs `acc` added -/
def mulF (st : PL → Cont → Cont) (D : PL) : PL → PL → Cont → Cont :=
  lrec (fun D' acc c => st (mrg acc D') c)
    (fun p _ ih D' acc c => ih D' (p :: acc) (force (sn p) fun j =>
      contrF j (fun r q c' => force (mkp (fs p) (sn q)) fun n => ih r (n :: acc) c') D' [] c)) D

/-- all terms of `W * Y sec x y` -/
def prodF (tab nc : Nat) (sec : Sec) (W : Int) (x y : CS) (c : Cont) : Cont :=
  Sec.rec (motive := fun _ => Cont)
    (mulF (step tab nc W) (revK x.1) y.1 [mkp (fs x.2) (fs y.2)] c)
    (bif' (Nat.beq (fs x.2) (fs y.2))
      (forceInt (Int.mul 2 W) fun W2 => mulF (step tab nc W2) x.1 (revK y.1) [] (forceInt (Int.neg W) fun Wm =>
        mulF (fun z c' => mulF (step tab nc Wm) z (revK y.1) [] c') x.1 [mkp (fs y.2) (fs x.2)] [] c))
      (forceInt (Int.neg W) fun Wm => mulF (fun z c' => mulF (step tab nc Wm) z (revK y.1) [] c') x.1 [mkp (fs y.2) (fs x.2)] [] c))
    (forceInt (Int.neg W) fun Wm => mulF (step tab nc Wm) (mkp (sn x.2) (fs x.2) :: revK x.1) (ins (mkp (fs y.2) (sn y.2)) y.1) []
      (forceInt (Int.mul (-2) W) fun W2 => mulF (fun z c' => mulF (step tab nc W2) z y.1 [mkp (sn x.2) (sn y.2)] c') (revK x.1) [mkp (fs y.2) (fs x.2)] []
        (bif' (Nat.beq (fs x.2) (fs y.2)) (forceInt (Int.mul 4 W) fun W4 => mulF (step tab nc W4) (revK x.1) y.1 [mkp (sn x.2) (sn y.2)] c) c)))
    sec

@[reducible] def mulK (g h : Nat) : Nat :=
  Nat.mod (Nat.shiftRight 0x99ba740b9ee2c2d3d650f7497e443de521ab370d1fac688 (Nat.mul 3 (Nat.add (Nat.mul 8 g) h))) 8

/-- one relative orientation `k`; the hint chooses a common rotation and the order of the factors -/
def kstep (tab nc : Nat) (sec : Sec) (ix iy : List CS) (k : Nat) (W : Int) (c : Cont) : Cont := fun h P N S =>
  force (Nat.mod h 8) fun g => force (mulK g k) fun g2 => force (Nat.shiftRight h 4) fun h' =>
    bif' (Nat.beq (Nat.mod (Nat.shiftRight h 3) 2) 1)
      (prodF tab nc sec W (nth ([], 0) iy g2) (nth ([], 0) ix g) c h' P N S)
      (prodF tab nc sec W (nth ([], 0) ix g) (nth ([], 0) iy g2) c h' P N S)

/-- the `n` relative orientations from `k` on, with weights packed in `V` -/
def kloop (tab nc : Nat) (sec : Sec) (ix iy : List CS) (c : Cont) (n : Nat) : Nat → Nat → Cont :=
  Nat.rec (motive := fun _ => Nat → Nat → Cont) (fun _ _ => c) (fun _ ih k V =>
    forceInt (Int.sub (Int.ofNat (Nat.mod V B128)) (Int.ofNat offW)) fun W => kstep tab nc sec ix iy k W
      (force (Nat.succ k) fun k' => force (Nat.shiftRight V 128) fun V' => ih k' V')) n

/-- A Gram block `wt * L Lᵀ` with class function `ph`; the columns of `L` are packed naturals and `sg` is a table of packed
values of `psi`. -/
structure Blk where
  n : Nat
  ph : List Int
  wt : Nat
  cols : List Nat
  sg : List (List Int)

/-- An operator orbit: its eight images and, for each block, its rows `(index, group element)`. -/
structure Orb where
  im : List CS
  rows : List (List (Nat × Nat))

def ones (n : Nat) : Nat := Nat.rec (motive := fun _ => Nat) 0 (fun _ ih => Nat.add 1 (Nat.shiftLeft ih 112)) n
def ent (C i : Nat) : Int := Int.sub (Int.ofNat (Nat.mod (Nat.shiftRight C (Nat.mul 112 i)) 0x10000000000000000000000000000)) (Int.ofNat offL)

/-- packed row `i` of the Gram matrix -/
def rowpack (b : Blk) (i : Nat) : Nat :=
  force (ones b.n) fun o => force (Nat.mul offL o) fun oL =>
    Int.toNat (Int.add (lrec 0 (fun C _ ih => Int.add (Int.mul (ent C i) (Int.sub (Int.ofNat C) (Int.ofNat oL))) ih) b.cols) (Int.ofNat (Nat.mul offG o)))
def gent (R j : Nat) : Int := Int.sub (Int.ofNat (Nat.mod (Nat.shiftRight R (Nat.mul 112 j)) 0x10000000000000000000000000000)) (Int.ofNat offG)

def invK (g : Nat) : Nat := Nat.mod (Nat.shiftRight 0o76541230 (Nat.mul 3 g)) 8
def psi (ph : List Int) (g g' k : Nat) : Int :=
  lrec 0 (fun g0 _ ih => Int.add (Int.mul (nth 0 ph g0) (nth 0 ph (mulK (mulK (mulK g0 g) k) (invK g')))) ih) [0, 1, 2, 3, 4, 5, 6, 7]
/-- the eight values of `psi`, packed -/
def psiP (ph : List Int) (g g' : Nat) : Int := lrec 0 (fun k _ ih => Int.add (psi ph g g' k) (Int.mul (Int.ofNat B128) ih)) [0, 1, 2, 3, 4, 5, 6, 7]

/-- rows of the Gram matrix belonging to one orbit: block, block number, list of (group element, packed row) -/
abbrev RowsX := List (Blk × Nat × List (Nat × Nat))

def rowsB {β : Type} (b : Blk) (l : List (Nat × Nat)) : (List (Nat × Nat) → β) → β :=
  lrec (fun c => c []) (fun p _ ih c => force (rowpack b p.1) fun R => ih (fun r => c ((p.2, R) :: r))) l
def rowsX {β : Type} (rows : List (List (Nat × Nat))) (bs : List Blk) : Nat → (RowsX → β) → β :=
  lrec (fun _ c => c []) (fun b _ ih i c => rowsB b (nth [] rows i) fun r => ih (Nat.succ i) fun rs => c ((b, i, r) :: rs)) bs

/-- the eight weights of a pair of orbits, times `f`, packed -/
def wts (f : Int) (rx : RowsX) (ry : List (List (Nat × Nat))) : Int :=
  lrec 0 (fun b _ ih => lrec ih (fun q _ ih2 => lrec ih2 (fun p _ ih3 =>
    Int.add (Int.mul (Int.mul (Int.mul f (Int.ofNat b.1.wt)) (gent p.2 q.1)) (nth 0 (nth [] b.1.sg p.1) q.2)) ih3) b.2.2) (nth [] ry b.2.1)) rx
/-- `2^127` in each of eight lanes -/
abbrev offW8 : Nat := 0x8000000000000000000000000000000080000000000000000000000000000000800000000000000000000000000000008000000000000000000000000000000080000000000000000000000000000000800000000000000000000000000000008000000000000000000000000000000080000000000000000000000000000000

/-- all partners `y` of the orbit `x`, with one hint per partner -/
def yloop (tab nc : Nat) (sec : Sec) (ix : List CS) (rx : RowsX) (f : Int) (ys : List Orb) (c : Cont) : List Nat → Nat → Nat → Nat → Bool :=
  lrec (fun _ => c 0) (fun y _ ih hs => lrec (fun _ _ _ => false) (fun h t _ P N S =>
    force (Int.toNat (Int.add (wts f rx y.rows) (Int.ofNat offW8))) fun V => kloop tab nc sec ix y.im (fun _ => ih t) 8 0 V h P N S) hs) ys

/-- as many rows of unordered pairs of orbits as there are hints -/
def xloop (tab nc : Nat) (sec : Sec) (bs : List Blk) (c : Cont) (hs : List (List Nat)) : List Orb → Nat → Nat → Nat → Bool :=
  lrec (fun _ => c 0) (fun h _ ih xs => lrec (fun _ _ _ => false) (fun x t _ P N S => rowsX x.rows bs 0 fun rx =>
    yloop tab nc sec x.im rx 1 [x] (fun _ => yloop tab nc sec x.im rx 2 t (fun _ => ih t) (List.tail h)) h P N S) xs) hs

/-- A linear identity between moments: multiplier, three pairs whose annihilation sites are permuted, further pairs, hint. -/
structure Ward where
  m : Int
  q1 : Nat
  q2 : Nat
  q3 : Nat
  D : PL
  h : Nat

def wloop (tab nc : Nat) (ws : List Ward) (c : Cont) : Nat → Nat → Nat → Bool :=
  lrec (c 0) (fun w _ ih =>
    (step tab nc w.m (mrg [mkp (fs w.q1) (sn w.q1), mkp (fs w.q2) (sn w.q2), mkp (fs w.q3) (sn w.q3)] w.D) <|
     step tab nc w.m (mrg [mkp (fs w.q1) (sn w.q1), mkp (fs w.q2) (sn w.q3), mkp (fs w.q3) (sn w.q2)] w.D) <|
     step tab nc w.m (mrg [mkp (fs w.q1) (sn w.q2), mkp (fs w.q2) (sn w.q1), mkp (fs w.q3) (sn w.q3)] w.D) <|
     step tab nc w.m (mrg [mkp (fs w.q1) (sn w.q2), mkp (fs w.q2) (sn w.q3), mkp (fs w.q3) (sn w.q1)] w.D) <|
     step tab nc w.m (mrg [mkp (fs w.q1) (sn w.q3), mkp (fs w.q2) (sn w.q1), mkp (fs w.q3) (sn w.q2)] w.D) <|
     step tab nc w.m (mrg [mkp (fs w.q1) (sn w.q3), mkp (fs w.q2) (sn w.q2), mkp (fs w.q3) (sn w.q1)] w.D) (fun _ => ih)) w.h) ws

/-- image of a site code (both coordinates at most 16) under the point group -/
def actN (g n : Nat) : Nat :=
  force (Nat.mod n 64) fun x => force (Nat.div n 64) fun y =>
    nth 0 [mkp' x y, mkp' (Nat.sub 16 y) x, mkp' (Nat.sub 16 x) (Nat.sub 16 y), mkp' y (Nat.sub 16 x), mkp' (Nat.sub 16 x) y, mkp' x (Nat.sub 16 y), mkp' y x, mkp' (Nat.sub 16 y) (Nat.sub 16 x)] g
where mkp' (a b : Nat) : Nat := Nat.add a (Nat.mul 64 b)
/-- image of a pair list, reversed if `r`, sorted -/
def actP (g : Nat) (r : Bool) (D : PL) : PL :=
  lrec [] (fun q _ ih => force (bif' r (mkp (actN g (sn q)) (actN g (fs q))) (mkp (actN g (fs q)) (actN g (sn q)))) fun n => ins n ih) D
def siteOk (n : Nat) : Bool := bif' (Nat.ble (Nat.mod n 64) 16) (Nat.ble (Nat.div n 64) 16) false
def sitesOk (D : PL) : Bool := all' D fun q => bif' (siteOk (fs q)) (siteOk (sn q)) false

/-- The identity `moment of D = moment of D'`, where `D'` is the image of `D` under the point-group map `g`, reversed if `r`. -/
structure Sym where
  m : Int
  g : Nat
  r : Bool
  D : PL
  h : Nat

def sloop (tab nc : Nat) (ws : List Sym) (c : Cont) : Nat → Nat → Nat → Bool :=
  lrec (c 0) (fun w _ ih P N S => bif' (sitesOk w.D) (bif' (Nat.ble w.g 7)
    (step tab nc w.m (mrg w.D []) (step tab nc (Int.neg w.m) (actP w.g w.r w.D) (fun _ => ih)) w.h P N S) false) false) ws

/-- the weight `8 * 2^L` of class `i`, where `L` is the number of pairs in its code: a bound for the averaged moment -/
@[reducible] def cw (tab nc i : Nat) : Nat := Nat.pow 2 (Nat.add 3 (Nat.mod (tfld tab nc i) 8))

/-- `a + ∑ cw i * |P_i - N_i|` over the remaining `n` lanes, the first of which is lane `i` -/
def tailAbs (tab nc : Nat) (n : Nat) : Nat → Nat → Nat → Nat → (Nat → Bool) → Bool :=
  Nat.rec (motive := fun _ => Nat → Nat → Nat → Nat → (Nat → Bool) → Bool) (fun _ _ _ a c => c a) (fun _ ih i P N a c =>
    force (cw tab nc i) fun w => force (Nat.mod P B128) fun p => force (Nat.mod N B128) fun q =>
    seqN (Nat.shiftRight P 128) fun P' => seqN (Nat.shiftRight N 128) fun N' => force (Nat.succ i) fun i' =>
    force (Nat.add a (Nat.mul w (Nat.add (Nat.sub p q) (Nat.sub q p)))) fun a' => ih i' P' N' a' c) n

/-- final comparison, `lam` is the common scale and `-num/den` the claimed bound; classes `0, 1, 2, 3` are the unit,
the density, the hopping term and the double occupancy; the remainder of class `i` is charged with its weight `cw i` -/
def final (tab nc lam num den : Nat) (P N S : Nat) : Bool :=
  bif' (Nat.ble (Nat.succ S) B128)
   (forceInt (Int.sub (Int.ofNat (fld P 0)) (Int.ofNat (fld N 0))) fun d0 => forceInt (Int.sub (Int.ofNat (fld P 1)) (Int.ofNat (fld N 1))) fun d1 =>
    forceInt (Int.add (Int.sub (Int.ofNat (fld P 2)) (Int.ofNat (fld N 2))) (Int.ofNat lam)) fun d2 =>
    forceInt (Int.sub (Int.sub (Int.ofNat (fld P 3)) (Int.ofNat (fld N 3))) (Int.ofNat lam)) fun d3 =>
    tailAbs tab nc (Nat.sub nc 4) 4 (Nat.shiftRight P 512) (Nat.shiftRight N 512)
      (Nat.add (Nat.mul (cw tab nc 2) (Int.natAbs d2)) (Nat.mul (cw tab nc 3) (Int.natAbs d3))) fun a =>
      Int.ble' (Int.mul (Int.ofNat den) (Int.add (Int.add (Int.mul 8 d0) (Int.mul 8 d1)) (Int.ofNat a))) (Int.ofNat (Nat.mul (Nat.mul 2 lam) num)))
   false

/-- the end of a segment -/
def stop (P' N' S' : Nat) : Cont := fun _ P N S => bif' (Nat.beq P P') (bif' (Nat.beq N N') (Nat.beq S S') false) false

/-! ### Static checks of the tables -/

def digOk (n : Nat) : Nat → Bool :=
  Nat.rec (motive := fun _ => Nat → Bool) (fun C => Nat.beq C 0) (fun _ ih C =>
    bif' (Nat.ble (Nat.mod C 0x10000000000000000000000000000) 0x800000000000) (force (Nat.shiftRight C 112) ih) false) n
/-- the table `sg` is correct for the group elements `0, 1` -/
def sgOk (b : Blk) : Bool := all' [0, 1] fun g => all' [0, 1] fun g' => bif' (decide (nth 0 (nth [] b.sg g) g' = psiP b.ph g g'))
  (all' [0, 1, 2, 3, 4, 5, 6, 7] fun k => Nat.ble (Int.natAbs (psi b.ph g g' k)) 8) false
def blkOk (b : Blk) : Bool := bif' (Nat.ble b.cols.length 512) (bif' (Nat.ble b.wt 2) (bif' (sgOk b) (all' b.cols (digOk b.n)) false) false) false

def beqL (a : PL) : PL → Bool := lrec (fun b => lrec true (fun _ _ _ => false) b) (fun x _ ih b => lrec false (fun y t _ => bif' (Nat.beq x y) (ih t) false) b) a
def imOk (o : Orb) : Bool :=
  let z := nth ([], 0) o.im 0
  bif' (sitesOk z.1) (bif' (bif' (siteOk (fs z.2)) (siteOk (sn z.2)) false) (all' [0, 1, 2, 3, 4, 5, 6, 7] fun g =>
    let a := nth ([], 0) o.im g
    bif' (beqL a.1 (actP g false z.1)) (Nat.beq a.2 (mkp (actN g (fs z.2)) (actN g (sn z.2)))) false) false) false
/-- at most two rows per block, row numbers in range and group elements `0` or `1` -/
def rowOk (bs : List Blk) (o : Orb) : Bool :=
  lrec (fun _ => true) (fun b _ ih i => bif' (Nat.ble (nth [] o.rows i).length 2) (bif' (all' (nth [] o.rows i) (fun p => bif' (Nat.ble (Nat.succ p.1) b.n) (Nat.ble p.2 1) false)) (ih (Nat.succ i)) false) false) bs 0
/-- every class code ends with the digit one, and all coordinates are below 32 -/
def tabOk (n : Nat) : Nat → Bool :=
  Nat.rec (motive := fun _ => Nat → Bool) (fun _ => true) (fun _ ih T => force (Nat.mod T B128) fun F =>
    bif' (Nat.beq (Nat.shiftRight (Nat.div F 8) (Nat.mul 24 (Nat.mod F 8))) 1) (bif' (Nat.beq (Nat.land (Nat.div F 8) 0x820820820820820820820820820820820820820820) 0)
      (seqN (Nat.shiftRight T 128) ih) false) false) n
def headOk (tab nc : Nat) : Bool :=
  bif' (Nat.beq (tfld tab nc 0) 8) (bif' (Nat.beq (tfld tab nc 1) 0x8000001) (bif' (Nat.beq (tfld tab nc 2) 0x8000009) (Nat.beq (tfld tab nc 3) 0x8000000000002) false) false) false

structure Cert where
  nc : Nat
  tab : Nat
  orbs : List Orb
  blk0 : List Blk
  blk1 : List Blk
  orbsT : List Orb
  blk2 : List Blk
  lam : Nat

def Cert.blk (C : Cert) (sec : Sec) : List Blk := Sec.rec (motive := fun _ => List Blk) C.blk0 C.blk1 C.blk2 sec
/-- the orbits of one kind of operators -/
def Cert.orb (C : Cert) (sec : Sec) : List Orb := Sec.rec (motive := fun _ => List Orb) C.orbs C.orbs C.orbsT sec

/-- the static part for the class table -/
def Cert.okT (C : Cert) : Bool := bif' (Nat.ble 4 C.nc) (bif' (Nat.ble 1 C.lam) (bif' (headOk C.tab C.nc) (tabOk C.nc C.tab) false) false) false
/-- the static part for the factors -/
def Cert.okB (C : Cert) (sec : Sec) : Bool :=
  bif' (Nat.ble (C.blk sec).length 8) (bif' (all' (C.blk sec) blkOk) (all' (C.orb sec) fun o => bif' (imOk o) (rowOk (C.blk sec) o) false) false) false

/-- one segment of the pair loop: the rows from number `a` on, one for every hint -/
def Cert.xsh (C : Cert) (sec : Sec) (a : Nat) (hs : List (List Nat)) (P N S P' N' S' : Nat) : Bool :=
  xloop C.tab C.nc sec (C.blk sec) (stop P' N' S') hs (nthTail (C.orb sec) a) P N S
where nthTail (l : List Orb) : Nat → List Orb := lrec (fun _ => []) (fun x t ih k => Nat.rec (motive := fun _ => List Orb) (x :: t) (fun m _ => ih m) k) l

end
end Hubbard
