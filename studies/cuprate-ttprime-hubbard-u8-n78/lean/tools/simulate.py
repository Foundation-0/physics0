"""Pre-build test: evaluates in Python the statements that the kernel has to decide, reading only the generated Lean files.
simulate.py lean_dir Tag [first last]      (stdlib only; a port of Hubbard/Check.lean, no substitute for the kernel)"""
import os,re,sys
root,tag=sys.argv[1],sys.argv[2];D=lambda *a:open(os.path.join(root,tag,*a)).read()
num=lambda t:int(t,0)
class Fail(Exception): pass
def need(c,m):
    if not c: raise Fail(m)
def term(s):
    """parser for the literals used in the data files -> nested lists, integers, names"""
    tk=re.findall(r"n%0x[0-9a-f]+|n%\d+|Int\.negSucc|Int\.ofNat|cat|true|false|[A-Za-z_]\w*|[\[\]⟨⟩(),]",s);i=0
    def p():
        nonlocal i
        t=tk[i];i+=1
        if t in '[⟨(':
            o=[]
            while tk[i] not in ']⟩)':
                o.append(p())
                if tk[i]==',': i+=1
            i+=1;return o
        if t.startswith('n%'): return num(t[2:])
        if t=='Int.negSucc': return -p()-1
        if t=='Int.ofNat': return p()
        if t=='cat': return sum(z<<(8192*k) for k,z in enumerate(p()))
        return {'true':True,'false':False}.get(t,t)
    return p()
def defs(txt):
    return {m.group(1):m.group(2) for m in re.finditer(r"^def (\w+) : [^\n]*? := (.*)$",txt,re.M)}
base=defs(D('Data','Base.lean'));tab=term(base['tab']);nc=num(re.match(r"⟨n%(\w+), tab, orbs, blk0, blk1, n%(\w+)⟩",base['cert']).group(1));lam=num(re.match(r"⟨n%(\w+), tab, orbs, blk0, blk1, n%(\w+)⟩",base['cert']).group(2))
orbs=[term(base[n]) for n in term(base['orbs'])];blk=[[term(base[n]) for n in term(base['blk%d'%s])] for s in (0,1)]
M128=(1<<128)-1;F=[tab>>(128*(nc-1-i))&M128 for i in range(nc)]
fs=lambda q:q%4096
sn=lambda q:q//4096%4096
def enc(d):
    e=1
    for q in reversed(d): e=q%(1<<24)+(e<<24)
    return e
OL=[sum(1<<(24*k) for k in range(n)) for n in range(8)]
acc=[0]*nc;neg=[0]*nc;T=0;steps=0
def step(W,d,h):
    global T,steps
    i=h%16384;t=4097*((h>>14)&975);need(i<nc,'class index');f=F[i];need(enc(d)==f//8+t*OL[f%8],'class of a term');steps+=1
    if W>=0: acc[i]+=W
    else: neg[i]-=W
    T+=abs(W);return h>>24
mrg=lambda a,d:sorted(a+d)
rev=lambda d:sorted(sn(q)+4096*fs(q) for q in d)
def mulF(st,D,D2,ac,h):
    if not D: return st(mrg(ac,D2),h)
    p,t=D[0],D[1:];h=mulF(st,t,D2,[p]+ac,h)
    for k,q in enumerate(D2):
        if fs(q)==sn(p): h=mulF(st,t,D2[:k]+D2[k+1:],[fs(p)+4096*sn(q)]+ac,h)
    return h
def prodF(sec,W,x,y,h):
    if not sec: return mulF(lambda d,h:step(W,d,h),rev(x[0]),y[0],[x[1]+4096*y[1]],h)
    if x[1]==y[1]: h=mulF(lambda d,h:step(2*W,d,h),x[0],rev(y[0]),[],h)
    return mulF(lambda z,h:mulF(lambda d,h:step(-W,d,h),z,rev(y[0]),[],h),x[0],[y[1]+4096*x[1]],[],h)
MT=0x99ba740b9ee2c2d3d650f7497e443de521ab370d1fac688
mulK=lambda g,h:(MT>>(3*(8*g+h)))%8
invK=lambda g:(0o76541230>>(3*g))%8
psi=lambda ph,g,g2,k:sum(ph[a]*ph[mulK(mulK(mulK(a,g),k),invK(g2))] for a in range(8))
def unpack(sg): # signed base-2^128 digits
    o=[]
    for _ in range(8):
        d=sg&M128;d-=(d>>127)<<128;o.append(d);sg=(sg-d)>>128
    need(sg==0,'sg');return o
off=1<<46
GR=[[],[]];SG=[[],[]]
def grams():
    for s in (0,1):
        for n,ph,wt,cols,sg in blk[s]:
            need(len(cols)<=512 and wt<=2,'block');L=[]
            for C in cols:
                r=[];
                for _ in range(n): z=C&((1<<112)-1);need(z<=0x800000000000,'factor entry');r.append(z-off);C>>=112
                need(C==0,'column length');L.append(r)
            R=[[L[j][i] for j in range(len(cols))] for i in range(n)]
            GR[s].append([[sum(map(int.__mul__,R[i],R[j])) if j<=i else 0 for j in range(n)] for i in range(n)])
            need(max(abs(z) for r in GR[s][-1] for z in r)<1<<111,'Gram entry');u=[[unpack(sg[a][b]) for b in (0,1)] for a in (0,1)]
            need(all(u[a][b][k]==psi(ph,a,b,k) and abs(u[a][b][k])<=8 for a in (0,1) for b in (0,1) for k in range(8)),'psi table');SG[s].append(u)
def acts(g,n): x,y=n%64,n//64;return [(x,y),(16-y,x),(16-x,16-y),(y,16-x),(16-x,y),(x,16-y),(y,x),(16-y,16-x)][g]
actN=lambda g,n:(lambda p:p[0]+64*p[1])(acts(g,n))
actP=lambda g,r,D:sorted((actN(g,sn(q))+4096*actN(g,fs(q))) if r else (actN(g,fs(q))+4096*actN(g,sn(q))) for q in D)
siteOk=lambda n:n%64<=16 and n//64<=16
sitesOk=lambda D:all(siteOk(fs(q)) and siteOk(sn(q)) for q in D)
def static():
    need(nc>=4 and lam>=1 and F[:4]==[8,0x8000001,0x8000009,0x8000000000002],'headOk')
    for f in F: need((f//8)>>(24*(f%8))==1 and (f//8)&0x820820820820820820820820820820820820820820==0,'tabOk')
    for o in orbs:
        z=o[0][0];need(sitesOk(z[0]) and siteOk(z[1]),'imOk')
        for g in range(8): need(o[0][g][0]==actP(g,False,z[0]) and o[0][g][1]==actN(g,z[1])<=4095,'image')
        for b,(rs,B0,B1) in enumerate(zip(o[1],blk[0],blk[1])): need(len(rs)<=2 and all(p<B0[0] and p<B1[0] and g<=1 for p,g in rs),'rowOk')
def pairs(sec,a,hs):
    f=lambda x,y,fac:[sum(fac*blk[sec][b][2]*(GR[sec][b][p][r] if p>=r else GR[sec][b][r][p])*SG[sec][b][gp][gq][k] for b in range(len(blk[sec])) for p,gp in x[1][b] for r,gq in y[1][b]) for k in range(8)]
    for n,hx in enumerate(hs):
        x=orbs[a+n]
        for m,h in enumerate(hx):
            y=orbs[a+n+m];V=f(x,y,1 if m==0 else 2)
            for k in range(8):
                g=h%8;g2=mulK(g,k);sw=(h>>3)%2;h>>=4;X,Y=x[0][g],y[0][g2];h=prodF(sec,V[k],*((Y,X) if sw else (X,Y)),h)
        need(m==len(orbs)-a-n-1,'hint row length')
def packed(v): return int.from_bytes(b''.join(z.to_bytes(16,'little') for z in v),'little')
stt=defs(D('Data','States.lean'))
def state(i): need(packed(acc)==term(stt['P%d'%i]) and packed(neg)==term(stt['N%d'%i]) and T==term(stt['S%d'%i]),'state %d'%i)
state(0);static();grams();print(tag,'classes',nc,'orbits',len(orbs),'static checks true',flush=True)
stat=D('Run','Static.lean');k=0
top=open(os.path.join(root,tag+'.lean')).read();segs=re.findall(r":= h(\d+)\.(pairs0|pairs1|ward|sym)",top)
for i,(a,kind) in enumerate(segs):
    need(int(a)==k,'order of the segments')
    if kind.startswith('pairs'):
        d=defs(D('Data','Pairs%d.lean'%i));t=re.search(r"theorem pairs%d : Data\.cert\.xsh (\w+) (\d+) Data\.hs%d (.*?) = true"%(i,i),D('Run','Pairs%d.lean'%i))
        need(t and (t.group(1)=='true')==(kind=='pairs1') and t.group(3)==' '.join('Data.%s%d'%(c,j) for j in (k,k+1) for c in 'PNS'),'statement')
        pairs(int(kind[-1]),int(t.group(2)),[term(d[n]) for n in term(d['hs%d'%i])])
    elif kind=='ward':
        w=int(re.search(r"h%s\.ward Run\.okT Data\.ward(\d+)"%a,top).group(1));d=defs(D('Data','Ward%d.lean'%w))
        for n in term(d['ward%d'%w]):
            m,q1,q2,q3,E,h=term(d[n]);I=[fs(q1),fs(q2),fs(q3)];X=[sn(q1),sn(q2),sn(q3)]
            for pr in ((0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)): h=step(m,mrg([I[z]+4096*X[pr[z]] for z in range(3)],E),h)
    else:
        d=defs(D('Data','Sym.lean'));pre=[a-b for a,b in zip(acc,neg)]
        for n in term(d['sym']): m,g,r,E,h=term(d[n]);need(sitesOk(E) and g<=7,'sym');step(-m,actP(g,r,E),step(m,sorted(E),h))
    k+=1;state(k)
print(tag,'segments',len(segs),'true;',steps,'steps',flush=True)
q,l=map(int,re.search(r"theorem scale : Data\.cert\.lam = (\d+) \* (\d+) ",stat).groups());need(lam==q*l,'scale')
sg,w,p,l2=re.search(r"theorem weight : \(Int\.(negSucc|ofNat) \(nat_lit (\d+)\) : Int\) = \((-?\d+) : Int\) \* \(\((\d+) : Nat\)",stat).groups();W=-int(w)-1 if sg=='negSucc' else int(w);need(int(l2)==l and W==int(p)*l,'weight')
m=re.search(r"theorem diag : step Data\.cert\.tab Data\.cert\.nc \(Int\.(\w+) \(nat_lit (\d+)\)\) \[65\] \(stop Data\.P(\d+) Data\.N\3 Data\.S\3\) (\d+) Data\.P(\d+) Data\.N\5 Data\.S\5 = true",stat)
need(m and m.group(1)==sg and m.group(2)==w and int(m.group(5))==k and int(m.group(3))==k+1,'diag statement');step(W,[65],int(m.group(4)));state(k+1)
nu,de,z=map(int,re.search(r"theorem last : final Data\.cert\.tab Data\.cert\.nc Data\.cert\.lam (\d+) (\d+) Data\.P(\d+) ",stat).groups());need(z==k+1,'last')
R=[a-b for a,b in zip(acc,neg)];R[2]+=lam;R[3]-=lam;a=sum(abs(R[i])<<(3+F[i]%8) for i in range(2,nc))
lhs=lambda:de*(8*R[0]+7*R[1]+a)
need(T<1<<128 and lhs()<=2*lam*nu,'final');need(lhs()>2*lam*(nu-1),'the bound should be tight to one unit')
need('EnergyBoundT (%s) %d %d %d :='%(p,q,nu,de) in top,'headline')
print(tag,"final comparison true and tight: t' = %s/%d, e >= -%d/%d"%(p,q,nu,de))
# negative controls of dev/Neg<Tag>.lean, evaluated with the same functions
need(not lhs()<=2*lam*(nu-1),'neg_claim')
def proves(Z): Z=Z[:];Z[2]+=lam;Z[3]-=lam;return de*(8*Z[0]+7*Z[1]+sum(abs(Z[j])<<(3+F[j]%8) for j in range(2,nc)))<=2*lam*nu
if W:
    Z=[a-b for a,b in zip(acc,neg)];Z[int(m.group(4))]-=W;need(not proves(Z),'neg_no_diag');need(enc([1])!=F[int(m.group(4))]//8,'neg_bond')
else: need(not proves(pre),'neg_no_sym')      # t' = 0: the diagonal segment adds zero, so the controls change it to a non-zero weight
print(tag,'negative controls false as stated')
