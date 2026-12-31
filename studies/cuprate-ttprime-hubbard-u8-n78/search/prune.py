"""rank D4 orbits of seeds by use in the optimal certificate; write seed lists with the least used orbits removed.  prune.py tag nkeep1 nkeep2 .."""
import sys;from sfprob import *
tag=sys.argv[1];p=sf_load(tag);s=pickle.load(open(TMP+'/'+tag+'.sol','rb'))
def orb(sd):
    D,r=sd;f=lambda g,a:(g[0]*a[0]+g[1]*a[1],g[2]*a[0]+g[3]*a[1])
    return min((tuple(sorted((f(g,a),f(g,b)) for a,b in D)),f(g,r)) for g in G4)
use={};mem={}
for (sec,ir,c,nn),X,B,k in zip(p.d['blocks'],s['X'],p.B,p.K):
    M=np.asarray(B@s['y']).reshape(k,k);w=2 if ir=='E' else 1
    for a,i in enumerate(c): o=orb(p.d['seeds'][i]);use[o]=use.get(o,0)+w*X[a,a]*M[a,a];mem.setdefault(o,set()).add(p.d['seeds'][i])
r=sorted(use,key=lambda o:-use[o]);print(tag,'orbits',len(r))
kinds=lambda o:'%d/%d'%(2*len(o[0])+1,len({x for ab in o[0] for x in ab}|{o[1]}))
from collections import Counter
for n in sys.argv[2:]:
    n=int(n);keep=[q for o in r[:n] for q in [(tuple((( g[0]*a[0]+g[1]*a[1],g[2]*a[0]+g[3]*a[1]),(g[0]*b[0]+g[1]*b[1],g[2]*b[0]+g[3]*b[1])) for a,b in o[0]),(g[0]*o[1][0]+g[1]*o[1][1],g[2]*o[1][0]+g[3]*o[1][1])) for g in G4]]
    pickle.dump(sorted(set(keep)),open(f'{TMP}/{tag}_{n}.seeds','wb'));print(n,'kept by letters/sites',sorted(Counter(map(kinds,r[:n])).items()),'smallest use %.1e'%use[r[n-1]])
