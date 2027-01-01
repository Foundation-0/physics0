import itertools, functools
T=[(0,0,0),(0,1,1),(1,0,1),(1,1,0)]
BASIS=sorted({tuple((2*a[k]+b[k])%4 for k in range(3)) for a in T for b in T})
BS=set(BASIS)
def insite(p): return tuple(x%4 for x in p) in BS
def d2(p,q): return sum((a-b)**2 for a,b in zip(p,q))
FCC=[tuple(2*x for x in t) for t in T]
# space group mod FCC translations: 48 ops
OPS=[]
for perm in itertools.permutations(range(3)):
  for sg in itertools.product((1,-1),repeat=3):
    for s in itertools.product(range(4),repeat=3):
      f=lambda p:tuple(sg[k]*p[perm[k]]+s[k] for k in range(3))
      if all(insite(f(b)) for b in BASIS): OPS.append((perm,sg,s)); break
assert len(OPS)==48
def ap(g,p): perm,sg,s=g; return tuple(sg[k]*p[perm[k]]+s[k] for k in range(3))
def sub(p): # fcc translation vector t with p-t in primitive rep
  # sublattice b in T, p-b in 2T+4Z (fcc)
  for b in T:
    q=tuple(p[k]-b[k] for k in range(3))
    if all(x%2==0 for x in q) and (sum(q)//2)%2==0: return q
  raise ValueError(p)
def canon(struct):
  """struct: tuple of tuples of sites (unordered inside, unordered outer)."""
  best=None
  for g in OPS:
    im=[[ap(g,p) for p in c] for c in struct]
    for c in im:
      for p in c:
        t=sub(p)
        k=tuple(sorted(tuple(sorted(tuple(x-y for x,y in zip(q,t)) for q in cc)) for cc in im))
        if best is None or k<best: best=k
  return best
def nn(p):
  return [q for d in itertools.product((-1,0,1),repeat=3) if sum(map(abs,d))==2 for q in [tuple(a+b for a,b in zip(p,d))] if insite(q)]
def tets(p):
  N=nn(p); assert len(N)==6
  out=[]
  for c in itertools.combinations(N,3):
    if all(d2(a,b)==2 for a,b in itertools.combinations(c,2)): out.append(tuple(sorted((p,)+c)))
  assert len(out)==2
  return out
def tet_of(p,q): return [t for t in tets(p) if q in t][0]
def hexagon():
  s=(0,0,0)
  def rec(path,used):
    if len(path)==6:
      if d2(path[-1],s)==2:
        t=tet_of(path[-1],s)
        if t not in used: return path
      return None
    for q in nn(path[-1]):
      if q in path: continue
      t=tet_of(path[-1],q)
      if t in used: continue
      r=rec(path+[q],used+[t])
      if r: return r
  return rec([s],[])
def crown():
  h=hexagon()
  out=[]
  for i in range(6):
    t=tet_of(h[i],h[(i+1)%6]); o=[x for x in t if x not in h]; assert len(o)==2
    # tip: in plane of hexagon
    out.append(o)
  # plane normal
  a,b,c=h[0],h[2],h[4]
  u=[b[k]-a[k] for k in range(3)]; v=[c[k]-a[k] for k in range(3)]
  n=(u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0])
  f=lambda p:sum(n[k]*(p[k]-a[k]) for k in range(3))
  tip=[[x for x in o if f(x)==0][0] for o in out]; api=[[x for x in o if f(x)!=0][0] for o in out]
  return h+tip+api
def symm(sites):
  """site permutations of cluster induced by space group"""
  S=set(sites); res=set()
  ix={p:i for i,p in enumerate(sites)}
  for g in OPS:
    for q in sites:
      t0=ap(g,sites[0]); t=tuple(a-b for a,b in zip(q,t0))
      if any(x%2 for x in t) or (sum(t)//2)%2: continue
      im=[tuple(a+b for a,b in zip(ap(g,p),t)) for p in sites]
      if set(im)==S: res.add(tuple(ix[p] for p in im))
  return sorted(res)
if __name__=="__main__":
  c=crown(); print(c); G=symm(c); print(len(G))
  from collections import defaultdict
  orb=defaultdict(list)
  for i,j in itertools.combinations(range(18),2): orb[canon(((c[i],c[j]),))].append((i,j))
  for k,v in orb.items(): print(d2(*k[0]),len(v),v[:8])
