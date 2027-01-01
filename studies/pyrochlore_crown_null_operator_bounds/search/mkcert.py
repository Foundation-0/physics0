import pickle,sys
from collections import defaultdict
from geom import d2
pre,w,out,L=sys.argv[1:5]; D=10**9
var0,_=pickle.load(open(pre+'.pkl','rb')); W=pickle.load(open(w,'rb')); c=pickle.load(open('crown.pkl','rb'))[0]
cls=defaultdict(list)
for t,o,l in var0: cls[t,l].append(o)
terms={}
for (t,l),os in cls.items():
  tgt=3*D if t==2 and d2(*l[0])==2 else 0
  x={o[0]:round(W.get((t,o[0]),0.)*D) for o in os}
  os=sorted(os,key=len); o0=os[0]; r=tgt-sum(len(o)*x[o[0]] for o in os); assert r%len(o0)==0,(r,[len(o) for o in os]); x[o0[0]]+=r//len(o0)
  for o in os:
    for p in o: terms[t,p]=x[o[0]]
with open(out,'w') as f:
  f.write("# K = sum_b w/D S_i.S_j + sum_q u/D P_ij P_kl ; claim e0 >= L/D\nD %d\nL %d\n"%(D,int(L)))
  for i,p in enumerate(c): f.write("site %d %d %d %d\n"%((i,)+p))
  for (t,p),v in sorted(terms.items()):
    if v==0: continue
    f.write(("b %d %d %d\n"%(p+(v,))) if t==2 else ("q %d %d %d %d %d\n"%(p[0]+p[1]+(v,))))
