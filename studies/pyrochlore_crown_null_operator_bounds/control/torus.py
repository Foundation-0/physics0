# 32-site torus = 2x2x2 primitive fcc cells; write bonds + symmetry perms
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "search"))
from geom import *
import itertools
def red(p):
  # torus lattice: (4,4,0),(4,0,4),(0,4,4)
  b=[x%4 for x in p]; k=[(x-y)//4 for x,y in zip(p,b)]
  b[0]+=4*(sum(k)%2); return tuple(b)
S=sorted({red(p) for p in itertools.product(range(8),repeat=3) if insite(p)}); assert len(S)==32
ix={p:i for i,p in enumerate(S)}
bonds=sorted({tuple(sorted((ix[p],ix[red(q)]))) for p in S for q in nn(p)}); assert len(bonds)==96
perms=set()
for g in OPS:
  for t in itertools.product((0,2,4,6),repeat=3):
    if (sum(t)//2)%2: continue
    perms.add(tuple(ix[red(tuple(a+b for a,b in zip(ap(g,p),t)))] for p in S))
print(len(perms)); c=crown(); print('crown injective',len({red(p) for p in c}))
bs=set(bonds)
for g in perms: assert {tuple(sorted((g[i],g[j]))) for i,j in bonds}==bs
with open('t32.txt','w') as f:
  f.write(f"{len(bonds)} {len(perms)}\n"); 
  for b in bonds: f.write("%d %d\n"%b)
  for g in sorted(perms): f.write(' '.join(map(str,g))+'\n')
