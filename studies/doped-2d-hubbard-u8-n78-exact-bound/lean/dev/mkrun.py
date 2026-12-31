"""write the modules in which the kernel evaluates one segment each, and the top-level file that joins them"""
import json,os
j=json.load(open('dev/shards.json'));n=len(j['shards']);d='Hubbard/Run';os.makedirs(d,exist_ok=True);p_,q_=j['bound'];LANES=4
for z in os.listdir(d): os.remove(d+'/'+z)
names=['Pairs%d'%i for i in range(n)]+['Ward%d'%i for i in range(j['nlin'])]+['Sym','Static']
def w(k,imp,b):
    i=names.index(k);prev='import Hubbard.Run.%s\n'%names[i-LANES] if i>=LANES else ''
    open(d+'/%s.lean'%k,'w').write('import Hubbard.Data.Base\nimport Hubbard.Data.States\n%s%s\n/-! The kernel evaluates one segment of the certificate%s. -/\n\nnamespace Hubbard.Run\nset_option maxRecDepth 1000000\n\n%s\n\nend Hubbard.Run\n'%(imp,prev,' (the import of another segment only serialises the build)' if prev else '',b))
st=lambda a,b:' '.join('Data.%s%d'%(c,i) for i in (a,b) for c in 'PNS')
for i,(s,a,m) in enumerate(j['shards']): w('Pairs%d'%i,'import Hubbard.Data.Pairs%d\n'%i,'theorem pairs%d : Data.cert.xsh %s %d Data.hs%d %s = true := by decide +kernel'%(i,['false','true'][s],a,i,st(i,i+1)))
k=n
for i in range(j['nlin']): w('Ward%d'%i,'import Hubbard.Data.Ward%d\n'%i,'theorem ward%d : wloop Data.cert.tab Data.cert.nc Data.ward%d (stop Data.P%d Data.N%d Data.S%d) Data.P%d Data.N%d Data.S%d = true := by decide +kernel'%(i,i,k+1,k+1,k+1,k,k,k));k+=1
w('Sym','import Hubbard.Data.Sym\n','theorem sym : sloop Data.cert.tab Data.cert.nc Data.sym (stop Data.P%d Data.N%d Data.S%d) Data.P%d Data.N%d Data.S%d = true := by decide +kernel'%(k+1,k+1,k+1,k,k,k));k+=1
fin='final Data.cert.tab Data.cert.nc Data.cert.lam %d %d Data.P%d Data.N%d Data.S%d = true := by decide +kernel'
w('Static','','theorem okT : Data.cert.okT = true := by decide +kernel\ntheorem okB0 : Data.cert.okB false = true := by decide +kernel\ntheorem okB1 : Data.cert.okB true = true := by decide +kernel\n\n/-- the final comparison with the exact value of the certificate -/\ntheorem last : '+fin%(-p_,q_,k,k,k))
L=[];ro=[0,0]
ty=lambda k:'Reach Data.cert %d %d Data.P%d Data.N%d Data.S%d'%(ro[0],ro[1],k,k,k)
L.append('  have h0 : %s := Reach.zero Data.cert'%ty(0))
for i,(sec,a,m) in enumerate(j['shards']):
    if ro[sec]!=a: raise SystemExit('segments do not join')
    ro[sec]+=m;L.append('  have h%d : %s := h%d.pairs%d Run.okT Run.okB%d %d (hs := Data.hs%d) rfl Run.pairs%d'%(i+1,ty(i+1),i,sec,sec,m,i,i))
if ro!=[j['n']]*2: raise SystemExit('segments do not cover all orbits')
for i in range(j['nlin']): L.append('  have h%d : %s := h%d.ward Run.okT Data.ward%d Run.ward%d'%(n+i+1,ty(n+i+1),n+i,i,i))
L.append('  have h%d : %s := h%d.sym Run.okT Data.sym Run.sym'%(k,ty(k),k-1))
END='''  have hl : Data.cert.orbs.length = %d := rfl
  have hf : Reach Data.cert Data.cert.orbs.length Data.cert.orbs.length Data.P%d Data.N%d Data.S%d := by rw [hl]; exact h%d
  exact @Reach.bound _ _ _ _ _ _ hf Run.okT Run.okB0 Run.okB1 Run.last'''%(j['n'],k,k,k,k)
open('Hubbard.lean','w').write('''import Hubbard.Reach
%s

/-!
# A lower bound for the ground-state energy of the doped Hubbard model on the infinite square lattice

`t = 1`, `U = 8`, `7/8` electrons per site.  The certificate is a sum of squares over %d orbits of operators; its complete
evaluation is carried out by the kernel, in the segments `Run.*`.  Only `Init` is imported.

* `CAR A`: a ring with involution containing fermion annihilators `c i s` for every site `i` of `ℤ²` and spin `s`.
* `State M K`: the real part of a state, with values in a linearly ordered commutative ring `K` (for instance the reals).
* `TransInv S`: translation invariance of all normal ordered monomials.
* `M.ham`: the Hamiltonian per site.
-/

namespace Hubbard
open Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast

/-- The exact value of the certificate, `%d/%d = -0.%015d…`. -/
theorem energy_exact : EnergyBound %d %d := by
%s
%s

section
variable {A : Type} [Ring A] (M : CAR A) {K : Type} [CommRing K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K] [OrderedRing K]
  (S : State M K)

/-- the same bound, written out -/
theorem energy_ge_exact (ti : TransInv S) (density : 8 * S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 7) :
    -%d ≤ %d * S.w M.ham := by
  have h := energy_exact M S ti density
  rwa [← Semiring.ofNat_eq_natCast, ← Semiring.ofNat_eq_natCast] at h

/-- **Main theorem.**  In every translation-invariant state with `7/8` electrons per site the energy per site of the Hubbard model with
`U/t = 8` satisfies `e ≥ -86401/100000 = -0.86401`. -/
theorem energy_ge (ti : TransInv S) (density : 8 * S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 7) :
    -86401 ≤ 100000 * S.w M.ham := by
  have h := energy_ge_exact M S ti density
  have o : (0 : K) < 1 := OrderedRing.zero_lt_one
  grind

/-- The headline in decimals: `e ≥ -0.864008912617`. -/
theorem energy_ge_decimal (ti : TransInv S) (density : 8 * S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 7) :
    -864008912617 ≤ 1000000000000 * S.w M.ham := by
  have h := energy_ge_exact M S ti density
  have o : (0 : K) < 1 := OrderedRing.zero_lt_one
  grind

/-- In particular `e > -0.867`. -/
theorem energy_gt_han (ti : TransInv S) (density : 8 * S.w (M.dens (0, 0) false + M.dens (0, 0) true) = 7) :
    -867 < 1000 * S.w M.ham := by
  have h := energy_ge M S ti density
  have o : (0 : K) < 1 := OrderedRing.zero_lt_one
  grind
end
end Hubbard
'''%('\n'.join('import Hubbard.Run.%s'%z for z in names),j['n'],p_,q_,-p_*10**15//q_,-p_,q_,'\n'.join(L),END,-p_,q_))
print('segments',n,'final state',k)
