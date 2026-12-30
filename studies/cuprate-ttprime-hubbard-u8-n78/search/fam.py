"""operator families"""
from ops import *
O=(0,0)
d1=lambda a,b:abs(a[0]-b[0])+abs(a[1]-b[1])
e2=lambda a,b:(a[0]-b[0])**2+(a[1]-b[1])**2
def mst(a,b,c):
    x=sorted((d1(a,b),d1(b,c),d1(a,c)));return x[0]+x[1]
def tri_sites(W,f): return [(s,t,r) for s in W for t in W for r in W if f(s,t,r)]
def H1(W): return [half([],[],r) for r in W]
def H3(W,f): return [half([s],[t],r) for s,t,r in tri_sites(W,f)]
def Q3(W,f): return [threehalf([],[],s,t,r) for s,t,r in tri_sites(W,f) if t<r]
def cl_half(C,p): # all S=1/2 with p creators on cluster C
    return [half(ss,ts,r) for ss in it.combinations_with_replacement(C,p) for ts in it.product(C,repeat=p) for r in C]
def cl_q(C,p):
    return [threehalf(ss,ts,s,t,r) for ss in it.combinations_with_replacement(C,p-1) for ts in it.product(C,repeat=p-1) for s in C for t in C for r in C]
def bonds(P): return [(a,b) for a,b in it.combinations(P,2) if d1(a,b)==1]
def neg(L_): return [adj(p) for p in L_ if p]
def both(lab,kind,seeds): return [(lab+'m',kind,seeds),(lab+'p',kind,neg(seeds))]
ONE_={((),()):1}
def ZS(prs,one=True): return ([ONE_] if one else [])+[sing([s],[t]) for s,t in prs]
def ZT(prs): return [trip([],[],s,t) for s,t in prs]
def PS(prs): return [pair0(a,b) for a,b in prs if a<=b]
def PT(prs): return [pair1(a,b) for a,b in prs if a<b]
def prs(W,r2=99,r1=99): return [(a,b) for a in W for b in W if e2(a,b)<=r2]
def zsec(kind,W,r2=99,pairs=True):
    q=prs(W,r2);g=kind=='G';l='G' if g else ''
    s=[(l+'z0',kind,ZS(q,not g)),(l+'z1',kind,ZT(q))]
    if pairs: s+=[(l+'d0-',kind,PS(q)),(l+'d1-',kind,PT(q)),(l+'d0+',kind,neg(PS(q))),(l+'d1+',kind,neg(PT(q)))]
    return s
