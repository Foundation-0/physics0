"""rank D4 orbits by their largest relative use over several optimal solutions (joint seed set); prune2.py out n1,n2,.. tag1 tag2 .."""
import sys;from sfprob import *
from collections import Counter
f=lambda g,a:(g[0]*a[0]+g[1]*a[1],g[2]*a[0]+g[3]*a[1])
def orb(sd): D,r=sd;return min((tuple(sorted((f(g,a),f(g,b)) for a,b in D)),f(g,r)) for g in G4)
out,ns,tags=sys.argv[1],[int(z) for z in sys.argv[2].split(',')],sys.argv[3:];tot={}
for tag in tags:
    p=sf_load(tag);s=pickle.load(open(TMP+'/'+tag+'.sol','rb'));use={}
    for (sec,ir,c,nn),X,B,k in zip(p.d['blocks'],s['X'],p.B,p.K):
        M=np.asarray(B@s['y']).reshape(k,k);w=2 if ir=='E' else 1
        for a,i in enumerate(c): o=orb(p.d['seeds'][i]);use[o]=use.get(o,0)+w*X[a,a]*M[a,a]
    T=sum(use.values())
    for o,v in use.items(): tot[o]=max(tot.get(o,0),v/T)
r=sorted(tot,key=lambda o:-tot[o]);print('orbits',len(r))
kinds=lambda o:'%d/%d'%(2*len(o[0])+1,len({x for ab in o[0] for x in ab}|{o[1]}))
for n in ns:
    keep={(tuple((f(g,a),f(g,b)) for a,b in o[0]),f(g,o[1])) for o in r[:n] for g in G4}
    pickle.dump(sorted(keep),open(f'{TMP}/{out}_{n}.seeds','wb'));print(n,'letters/sites',sorted(Counter(map(kinds,r[:n])).items()),'smallest use %.1e'%tot[r[n-1]])
