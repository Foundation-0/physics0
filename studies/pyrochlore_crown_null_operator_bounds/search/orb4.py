import itertools, pickle, sys, multiprocessing as mp
from geom import *
# orbits of pair-pairs (disjoint) under cluster symmetry, with lattice classes
def orbits(c,G,maxd=None):
  n=len(c); prs=list(itertools.combinations(range(n),2)); o2=[];seen=set()
  for p in prs:
    if p in seen: continue
    o=sorted({tuple(sorted((g[p[0]],g[p[1]]))) for g in G}); seen|=set(o); o2.append(o)
  seen=set();o4=[]
  for p,q in itertools.combinations(prs,2):
    if set(p)&set(q) or (p,q) in seen: continue
    o=sorted({tuple(sorted((tuple(sorted((g[p[0]],g[p[1]]))),tuple(sorted((g[q[0]],g[q[1]])))))) for g in G}); seen|=set(o); o4.append(o)
  return o2,o4
def lat2(a): return canon(a)
def work(c,out):
  G=symm(c); o2,o4=orbits(c,G)
  with mp.Pool(4) as P:
    l2=P.map(canon,[((c[o[0][0]],c[o[0][1]]),) for o in o2])
    l4=P.map(canon,[(tuple(c[i] for i in o[0][0]),tuple(c[i] for i in o[0][1])) for o in o4],chunksize=8)
  pickle.dump((c,G,o2,o4,l2,l4),open(out,'wb'))
  from collections import Counter
  cc=Counter(l4); print(len(G),len(o2),len(o4),'lattice classes2',len(set(l2)),'4:',len(cc),'null dims',len(o2)-len(set(l2)),len(o4)-len(cc))
if __name__=='__main__': work(crown(),'crown.pkl')
