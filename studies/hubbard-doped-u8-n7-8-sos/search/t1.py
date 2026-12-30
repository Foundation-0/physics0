import sys;sys.path.insert(0,'search')
from run import *
star=disk(1);sq=disk(2);d13=disk(4);d21=disk(5)
which=sys.argv[1]
if which=='a': spec=[(s,basis(s,d13,star,star)) for s in('m1','p1','z0','m2','p2')]
if which=='b': spec=[(s,basis(s,d21,star,d13)) for s in('m1','p1','z0','m2','p2','m3','p3')]
def plaq(P): # local doublon/density products
    e=[]
    for a in P: e.append(((md(*a,0),md(*a,1)),(md(*a,0),md(*a,1))))
    for i,a in enumerate(P):
        for b in P[i+1:]:
            for s in(0,1):
                for t in(0,1):
                    e.append((tuple(sorted((md(*a,s),md(*b,t)))),tuple(sorted((md(*a,s),md(*b,t))))))
            e.append((tuple(sorted((md(*a,0),md(*b,1)))),tuple(sorted((md(*b,0),md(*a,1))))))
            e.append((tuple(sorted((md(*b,0),md(*a,1)))),tuple(sorted((md(*a,0),md(*b,1))))))
    return e
def four(P): # all 2-creator 2-annihilator operators, Sz=0
    m=[(r,s) for r in P for s in(0,1)];pr=list(it.combinations(m,2));e=[]
    for a in pr:
        for b in pr:
            if a[0][1]+a[1][1]==b[0][1]+b[1][1]:
                e.append((tuple(sorted(md(*r,s) for r,s in a)),tuple(sorted(md(*r,s) for r,s in b))))
    return e
if which=='c': spec=[(s,basis(s,d21,star,d13)) for s in('m1','p1','z0','m2','p2')]
if which=='d': spec=[(s,basis(s,star,star,star,plaq(star) if s=='z0' else ())) for s in('m1','p1','z0','m2','p2')]
if which=='e': spec=[(s,basis(s,d13,sq,d13)) for s in('m1','p1','z0','m2','p2')]
def tri(P,filt,name,R1,extra1=()):
    L=[((),(md(*r,0),)) for r in R1]
    for a in P:
        for b in P:
            for r in P:
                if filt(a,b,r): L.append(((md(*a,1),),tuple(sorted((md(*b,1),md(*r,0))))))
        for b,r in it.combinations(P,2):
            if filt(a,b,r): L.append(((md(*a,0),),tuple(sorted((md(*b,0),md(*r,0))))))
    if name=='p1': L=[dag(o)[0] for o in L]
    return L
d1=lambda a,b:abs(a[0]-b[0])+abs(a[1]-b[1])
def mst(a,b,c):
    x=sorted((d1(a,b),d1(b,c),d1(a,c)));return x[0]+x[1]
O0=(0,0)
F={'f1':(d13,lambda a,b,c:len({a,b,c})<3 and mst(a,b,c)<=2),
   'f2':(d13,lambda a,b,c:mst(a,b,c)<=1 or (mst(a,b,c)<=2 and O0 in(a,b,c))),
   'f3':(d13,lambda a,b,c:len({a,b,c})==1 or mst(a,b,c)<=1 or (max(d1(x,O0) for x in(a,b,c))<=1)),
   'f4':(d21,lambda a,b,c:mst(a,b,c)<=1 or (max(d1(x,O0) for x in(a,b,c))<=1))}
if which in F: spec=[(s,tri(F[which][0],F[which][1],s,d21)) for s in('m1','p1')]+[(s,basis(s,d13,star,d13)) for s in('z0','m2','p2')]
f3=lambda r:[(s,tri(d13,F['f3'][1],s,d21)) for s in('m1','p1')]
if which=='h1': spec=f3(0)+[(s,basis(s,d13,star,d13,plaq(star) if s=='z0' else ())) for s in('z0','m2','p2')]
if which=='h2': spec=f3(0)+[(s,basis(s,d13,star,d21)) for s in('z0','m2','p2')]
if which=='h3': spec=f3(0)+[('z0',basis('z0',d13,star,star))]
def full(sites,name,kmin):
    """all products on a cluster, sector m1 (remove one up) or z0, with >=kmin letters"""
    mo=[md(*r,s) for r in sites for s in(0,1)];out=[]
    q=1 if name in('m1','p1') else 0
    for k in range(0,len(mo)-q+1):
        if 2*k+q<kmin: continue
        for A in it.combinations(sorted(mo),k):
            for B in it.combinations(sorted(mo),k+q):
                if sum(1-2*(m&1) for m in B)-sum(1-2*(m&1) for m in A)==q: out.append((A,B))
    return out
def clusters(P,k):
    if k==2: return [(a,b) for a,b in it.combinations(P,2) if d1(a,b)==1]
    if k==3: return [c for c in it.combinations(P,3) if mst(*c)==2]
    return [c for c in [((x,y),(x+1,y),(x,y+1),(x+1,y+1)) for x in range(-3,3) for y in range(-3,3)] if all(z in P for z in c)]
def merge(name,*Ls):
    out=[];seen=set()
    for L in Ls:
        for o in L:
            if o not in seen: seen.add(o);out.append(o)
    return [dag(o)[0] for o in out] if name[0]=='p' else out
def fam(P,filt,R1,extra,z):
    return [(s,merge(s,tri(P,filt,'m1',R1),*[full(c,'m1',5) for c in extra])) for s in('m1','p1')]+[('z0',merge('z0',basis('z0',star,star,star),*z))]
f1=F['f1'][1];f3f=F['f3'][1];dim1=lambda a,b,c:mst(a,b,c)<=1
S={'k1':lambda:fam(d13,f1,d21,[],[]),
   'k2':lambda:fam(d13,f1,d21,clusters(d13,2),[]),
   'k3':lambda:fam(d13,dim1,d21,clusters(d13,2),[]),
   'k4':lambda:fam(d13,f3f,d21,clusters(d13,2),[]),
   'k5':lambda:fam(d13,dim1,d21,[],[]),
   'k6':lambda:fam(d13,f3f,d21,clusters(d13,2),[full(c,'z0',4) for c in clusters(star,2)]),
   'k7':lambda:fam(d21,f1,d21,[],[]),
}
alltri=lambda a,b,c:mst(a,b,c)<=2
S['n1']=lambda:fam(d21,f1,d21,clusters(d13,2),[])
S['n2']=lambda:fam(d13,alltri,d21,clusters(d13,2),[])
S['n3']=lambda:fam(d13,f1,d21,clusters(d13,2)+[c for c in clusters(star,3)],[])
q1=lambda a,b,c:f1(a,b,c) or (mst(a,b,c)<=2 and O0 in(a,b,c))
q2=lambda a,b,c:f1(a,b,c) or (mst(a,b,c)<=2 and O0 in(a,b,c) and sum(d1(x,O0) for x in(a,b,c))==2)
S['q1']=lambda:fam(d13,q1,d21,clusters(d13,2),[])
S['q2']=lambda:fam(d13,q2,d21,clusters(d13,2),[])
coin=lambda a,b,c:len({a,b,c})<3 and mst(a,b,c)<=1
star1=lambda P:(lambda a,b,c:len({a,b,c})==1 or (len({a,b,c})==2 and mst(a,b,c)<=1 and O0 in(a,b,c)))
ons=lambda a,b,c:len({a,b,c})==1
def small(P,filt,R1,P2): return [(s,tri(P,filt,s,R1)) for s in('m1','p1')]+([('z0',basis('z0',star,star,P2))] if P2 else [])
S['s1']=lambda:small(star,star1(0),star,[])
S['s2']=lambda:small(star,star1(0),d13,[])
S['s3']=lambda:small(star,star1(0),star,star)
S['s4']=lambda:small(star,lambda a,b,c:True,star,[])
S['s5']=lambda:small(star,star1(0),d13,star)
S['s6']=lambda:small(star,coin,d13,[O0])
S['s7']=lambda:small(d13,coin,d21,[])
S['s8']=lambda:small(d13,star1(0),d21,[])
S['s9']=lambda:small(d13,lambda a,b,c:len({a,b,c})==1 or (len({a,b,c})==2 and mst(a,b,c)<=1 and max(d1(x,O0) for x in(a,b,c))<=1),d21,[])
d37=disk(10);d61=disk(18)
S['r1']=lambda:small(d13,star1(0),d37,[])
S['r2']=lambda:small(d13,star1(0),d61,[])
S['r3']=lambda:small(d13,coin,d37,[])
S['r4']=lambda:[(s,merge(s,tri(d21,lambda a,b,c:len({a,b,c})<3 and (mst(a,b,c)<=1 or (O0 in(a,b,c) and len({a,b,c})==2)),'m1',d37),)) for s in('m1','p1')]
if which in S: spec=S[which]()
if __name__=='__main__':
    fr=int(sys.argv[2]) if len(sys.argv)>2 else 0;tg=which+(('_%d'%fr) if fr else '');print(tg,go(spec,save='search/%s.pkl'%tg,front=fr)[0])
