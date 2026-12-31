"""Assemble the Lean module: usage data.txt out.lean num den (theory part is reused from the existing module)."""
import sys
src,dst,num,den=sys.argv[1:5]
s=open('HubbardDopedLowerBound.lean').read()
i=s.index('/-! ## Data')
blk='''/-! ## Data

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

'''
end='''

set_option maxRecDepth 100000 in
/-- The explicit certificate passes the kernel-evaluated test. -/
theorem cert_checked : cert.check (%s) %s = true := by decide +kernel

/-- **Kernel-checked bound for the explicit relaxation.**  For every feasible moment vector, over any ordered
commutative ring (for instance the reals), `%s / %s` is at most the energy per site. -/
theorem star_relaxation_bound {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K]
    [OrderedRing K] (y : Nat → K) (F : Feasible cert y) :
    ((%s : Int) : K) ≤ ((%s : Int) : K) * dot y 0 cert.obj :=
  cert_sound cert _ _ cert_checked y F

/-- **Infinite-volume form.**  If the moments of the finite tori are feasible from some size on and their
energies per site converge from above to `einf`, the same bound holds for `einf`, up to any `d > 0`. -/
theorem thermodynamic_bound {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K]
    [OrderedRing K] (Y : Nat → Nat → K) (N : Nat) (feas : ∀ L, N ≤ L → Feasible cert (Y L)) (einf : K)
    (lim : ∀ d : K, 0 < d → ∃ M, ∀ L, M ≤ L →
      ((%s : Int) : K) * dot (Y L) 0 cert.obj ≤ ((%s : Int) : K) * einf + d) :
    ∀ d : K, 0 < d → ((%s : Int) : K) ≤ ((%s : Int) : K) * einf + d :=
  limit_lower N (fun L h => star_relaxation_bound (Y L) (feas L h)) lim

/-- The bound is strictly better than the earlier certified value `-10724884625 / 10^10`. -/
theorem improves_previous : (-10724884625 : Int) * %s < %s * 10000000000 := by decide

end HubbardDoped
'''%(num,den,num,den,num,den,den,den,num,den,den,num)
open(dst,'w').write(s[:i]+blk+open(src).read()+end)
