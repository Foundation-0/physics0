#!/usr/bin/env python3
"""Exact checker for a thermodynamic lower bound of the doped square-lattice Hubbard model.

Only int / Fraction arithmetic.  It shares no code with search/.

Let w be the average, over translations, the 8 point-group maps, spin SU(2) and complex conjugation, of a
fixed-number ground state of  H = -sum_<rs>,s (c+_rs c_ss + h.c.) + U sum_r n_r,up n_r,dn  on an L x L torus
(L > every support below) with density n.  Then for every local operator:
  (P) w(O+ O) >= 0      (E) w([H,X]) = 0      (S) w([S+,X]) = 0      (N) |w(c+_A c_B)| <= 1
  (I) w is invariant under translation, point group, spin flip, and w(X)=w(X+).
The certificate supplies operators O = sum_i v_i o_i, integer unit-lower-triangular-type factors L and positive
rational pivots D, rational multipliers x_k, and mu.  We expand
  R = h - sum_b sum_k D_k (L_k.O)+ (L_k.O) - sum_k x_k [G_k,X_k] - mu n_up
in classes of monomials modulo (I).  Then e(n) >= R_1 + mu n/2 - sum_{a != 1} |R_a|.
"""
import sys, json, gzip, hashlib, os   # claim.json holds the claimed values; they are compared, never used in the computation
from fractions import Fraction as Fr
from itertools import combinations

class Reject(ValueError): pass
def need(c,msg):
    if not c: raise Reject(msg)

# ---- fermion words: a monomial is a tuple of letters (dagger, x, y, s) with all daggers first, each part sorted
def order(letters):
    """sort distinct letters of one kind; return tuple, sign (0 if repeated)"""
    a=list(letters);inv=0
    for i in range(len(a)):
        for j in range(i+1,len(a)):
            if a[i]==a[j]: return None,0
            if a[i]>a[j]: inv+=1
    a.sort()
    return tuple(a),-1 if inv&1 else 1

def product(P,Q):
    """normal order (P.cr)(P.an)(Q.cr)(Q.an) by moving the creators of Q left one at a time"""
    terms=[(P[1],(),1)]                         # (annihilators still to cross, creators already moved, sign)
    # treat an . cr = sum over contractions, creators processed from the left
    for q in Q[0]:
        new=[]
        for an,cr,s in terms:
            # an q = (-1)^{|an|} q an + sum_i (-1)^{|an|-1-i} delta(an_i,q) an\i ; q also must pass nothing in cr:
            new.append((an,cr+(q,),-s if len(an)&1 else s))
            if q in an:
                i=an.index(q)
                new.append((an[:i]+an[i+1:],cr,-s if (len(an)-1-i)&1 else s))
        terms=new
    out={}
    for an,cr,s in terms:
        a,s1=order(P[0]+cr)
        if not s1: continue
        b,s2=order(an+Q[1])
        if not s2: continue
        k=(a,b);out[k]=out.get(k,0)+s*s1*s2
    return out

def adjoint(P):
    a,s=order(P[1][::-1]);b,t=order(P[0][::-1])
    return (a,b),s*t

POINT=((1,0,0,1),(1,0,0,-1),(-1,0,0,1),(-1,0,0,-1),(0,1,1,0),(0,1,-1,0),(0,-1,1,0),(0,-1,-1,0))
ONE=((),())
MEMO={}
def klass(P):
    """canonical representative and sign; sign 0 means w(P)=0"""
    got=MEMO.get(P)
    if got is not None: return got
    if P==ONE: return ONE,1
    H,sh=adjoint(P)
    best=None;sg=0
    for (cr,an),s0 in ((P,1),(H,sh)):
        for a,b,c,d in POINT:
            u=[(a*x+b*y,c*x+d*y,s) for x,y,s in cr];v=[(a*x+b*y,c*x+d*y,s) for x,y,s in an]
            mx=min(t[0] for t in u+v);my=min(t[1] for t in u+v)
            for f in (0,1):
                A,s1=order([(x-mx,y-my,s^f) for x,y,s in u]);B,s2=order([(x-mx,y-my,s^f) for x,y,s in v])
                k=(A,B);z=s0*s1*s2
                if best is None or k<best: best=k;sg=z
                elif k==best and z!=sg: sg=0 if sg in (1,-1) else sg
    MEMO[P]=(best,sg)
    return best,sg

def add(R,poly,w):
    for k,v in poly.items():
        c,s=klass(k)
        if s: R[c]=R.get(c,0)+w*s*v

def commutator_H(X,U):
    sites=sorted({l[:2] for l in X[0]+X[1]})
    terms=[];bonds=set()
    for x,y in sites:
        n2=((x,y,0),(x,y,1))
        # n_up n_dn = c+u cu c+d cd = - c+u c+d cu cd
        terms.append((n2,n2,-U))
        for t in ((x+1,y),(x-1,y),(x,y+1),(x,y-1)): bonds.add((min((x,y),t),max((x,y),t)))
    for a,b in sorted(bonds):
        for s in (0,1):
            terms.append((((*a,s),),((*b,s),),-1));terms.append((((*b,s),),((*a,s),),-1))
    out={}
    for cr,an,v in terms:
        for k,z in product((cr,an),X).items(): out[k]=out.get(k,0)+v*z
        for k,z in product(X,(cr,an)).items(): out[k]=out.get(k,0)-v*z
    return out

def commutator_S(X):
    out={}
    for x,y in sorted({l[:2] for l in X[0]+X[1]}):
        T=(((x,y,0),),((x,y,1),))
        for k,z in product(T,X).items(): out[k]=out.get(k,0)+z
        for k,z in product(X,T).items(): out[k]=out.get(k,0)-z
    return out

def mono(j):
    need(isinstance(j,list) and len(j)==2,'monomial')
    P=tuple(tuple(tuple(l) for l in part) for part in j)
    for part in P:
        for l in part: need(len(l)==3 and all(type(z) is int for z in l) and l[2] in (0,1) and max(abs(l[0]),abs(l[1]))<=8,'letter')
        need(list(part)==sorted(set(part)),'monomial order')
    return P

def gram_integer(L,D):
    """G = sum_k D_k L_k L_k^T for integer lower triangular L (rows) and positive integers D; packed big-int product"""
    n=len(L)
    top=max((abs(v) for r in L for v in r),default=0);d=max(D)
    bits=(2*top.bit_length()+d.bit_length()+n.bit_length()+2)
    base=1<<bits;half=base>>1
    cols=[]
    for k in range(n):               # pack column k (entries i>=k) as one integer, position i
        z=0
        for i in range(n-1,k-1,-1): z=(z<<bits)+L[i][k]
        cols.append(z*D[k]<<(bits*k))
    off=sum(half<<(bits*i) for i in range(n));mask=base-1
    G=[]
    for i in range(n):
        z=0
        for k in range(i+1):
            v=L[i][k]
            if v: z+=v*cols[k]
        z+=off
        G.append([((z>>(bits*j))&mask)-half for j in range(n)])
    return G

def block_part(args):
    """rows of sum_ij Q_ij o_i+ o_j, normal ordered but not yet reduced to classes"""
    ops,rows,todo=args
    R={}
    for i,row in zip(todo,rows):
        A,s=adjoint(ops[i])
        for j in range(i,len(ops)):
            v=row[j]
            if v:
                v=s*v if i==j else 2*s*v                 # w(o_i+ o_j)=w(o_j+ o_i)
                for k,z in product(A,ops[j]).items(): R[k]=R.get(k,0)+v*z
    return R

def class_part(items):
    R={}
    for k,v in items:
        c,s=klass(k)
        if s: R[c]=R.get(c,0)+s*v
    return R

def expand(cert,pool=None):
    """returns residual dict (class -> Fraction), pivots, statistics"""
    U=cert['U'];need(type(U) is int and U>=0,'U')
    R={};piv=0;minp=None;big=0
    # h per site: -2 bonds * (hop+h.c.) both spins, + U n_up n_dn
    for s in (0,1):
        for t in ((1,0),(0,1)):
            for a,b in (((0,0,s),(*t,s)),((*t,s),(0,0,s))): add(R,{((a,),(b,)):1},Fr(-1))
    add(R,{(((0,0,0),(0,0,1)),((0,0,0),(0,0,1))):-1},Fr(U))
    for bl in cert['blocks']:
        ops=[mono(o) for o in bl['ops']];need(len(set(ops))==len(ops),'repeated operator')
        q={(len(o[0])-len(o[1]),sum(1-2*l[2] for l in o[0])-sum(1-2*l[2] for l in o[1])) for o in ops}
        need(len(q)==1,'mixed charge')
        N=len(ops);Q=[[0]*N for _ in range(N)];scale=bl['scale'];need(type(scale) is int and scale>0,'scale')
        for f in bl['factors']:
            V=f['vectors'];L=f['L'];D=f['D'];n=len(L)
            need(len(V)==n==len(D),'shape')
            need(all(type(d) is int and d>0 for d in D),'pivot not positive')
            for i,r in enumerate(L):
                need(len(r)==i+1 and all(type(v) is int for v in r) and r[i]>0,'L not lower triangular with positive diagonal')
            for v in V: need(all(type(i) is int and 0<=i<N and type(z) is int for i,z in v),'vector')
            piv+=n;big=max(big,n);p=min(Fr(d*r[i]*r[i],scale) for i,(d,r) in enumerate(zip(D,L)));minp=p if minp is None else min(minp,p)
            G=gram_integer([r+[0]*(n-1-i) for i,r in enumerate(L)],D)
            for a in range(n):
                acc={}
                for b in range(n):
                    g=G[a][b]
                    if g:
                        for j,z in V[b]: acc[j]=acc.get(j,0)+g*z
                for i,z in V[a]:
                    row=Q[i]
                    for j,g in acc.items(): row[j]+=z*g
        parts=max(1,min(N,24))
        jobs=[(ops,[Q[i] for i in range(k,N,parts)],list(range(k,N,parts))) for k in range(parts)]
        raw={}
        for S in (pool.imap(block_part,jobs) if pool else map(block_part,jobs)):
            for k,v in S.items(): raw[k]=raw.get(k,0)+v
        items=[(k,raw[k]) for k in sorted(raw) if raw[k]]
        jobs=[items[k::parts] for k in range(parts)]
        for S in (pool.imap(class_part,jobs) if pool else map(class_part,jobs)):
            for k,v in S.items(): R[k]=R.get(k,0)-Fr(v,scale)
    for t,X,num in cert['ward']:
        need(t in ('H','S') and type(num) is int,'ward');P=mono(X)
        need(len(P[0])==len(P[1]),'ward charge')
        add(R,commutator_H(P,U) if t=='H' else commutator_S(P),-Fr(num,cert['ward_scale']))
    mu=Fr(*cert['mu']);add(R,{(((0,0,0),),((0,0,0),)):1},-mu)
    return R,mu,piv,minp,big

def bound(cert,pool=None):
    n=Fr(*cert['density']);need(0<n<2,'density')
    R,mu,piv,minp,big=expand(cert,pool)
    slack=sum(abs(v) for k,v in R.items() if k!=ONE)
    return R.get(ONE,Fr(0))+mu*n/2-slack,slack,dict(classes=len(R),pivots=piv,min_pivot=minp,largest=big,mu=mu)

def load(path):
    with open(path,'rb') as f: raw=f.read()
    return json.loads(gzip.decompress(raw) if path.endswith('.gz') else raw),hashlib.sha256(raw).hexdigest()
def dec(x,k=12):
    s='-' if x<0 else '';x=abs(x);z=x.numerator*10**k//x.denominator
    return f'{s}{z//10**k}.{z%10**k:0{k}d}'

# ---- algebra self-test: compare the symbolic rules with explicit operators on occupation-number states
def apply_mono(P,modes,state):
    """P acting on a basis state given as a bit mask: returns (mask, sign) or None"""
    s=1
    for dagger,part in ((0,P[1]),(1,P[0])):
        for l in reversed(part):                       # rightmost letter acts first
            b=modes.index(l)
            if ((state>>b)&1)==dagger: return None
            if bin(state&((1<<b)-1)).count('1')&1: s=-s
            state^=1<<b
    return state,s

def same_operator(poly,seq,modes):
    """sum of monomials == sum of signed products of monomials, checked on every basis state"""
    for st in range(1<<len(modes)):
        acc={}
        for P,v in poly.items():
            r=apply_mono(P,modes,st)
            if r: acc[r[0]]=acc.get(r[0],0)+v*r[1]
        for Ps,v in seq:
            t=(st,1)
            for P in reversed(Ps):
                r=apply_mono(P,modes,t[0])
                if r is None: t=None;break
                t=(r[0],t[1]*r[1])
            if t: acc[t[0]]=acc.get(t[0],0)-v*t[1]
        if any(acc.values()): return False
    return True

def algebra_test():
    """deterministic pseudo-random monomials on a 2x2 plaquette (8 modes, 256 states)"""
    modes=sorted((x,y,s) for x in (0,1) for y in (0,1) for s in (0,1));z=20261229;cnt=0
    def rnd(n):
        nonlocal z
        z=(z*6364136223846793005+1442695040888963407)%2**64
        return (z>>33)%n
    def pick(k):
        p=set()
        while len(p)<k: p.add(modes[rnd(8)])
        return tuple(sorted(p))
    U=8;hop=[]
    for a in ((0,0),(1,1)):
        for b in ((0,1),(1,0)):
            for s in (0,1): hop+= [((((*a,s),),((*b,s),)),-1),((((*b,s),),((*a,s),)),-1)]
    for x in (0,1):
        for y in (0,1): d=((x,y,0),(x,y,1));hop.append(((d,d),-U))
    for _ in range(120):
        P=(pick(rnd(4)),pick(rnd(4)));Q=(pick(rnd(4)),pick(rnd(4)))
        need(same_operator(product(P,Q),[((P,Q),1)],modes),'product rule');cnt+=1
        A,s=adjoint(P);d1={}
        for st in range(256):
            r=apply_mono(P,modes,st)
            if r: need(apply_mono(A,modes,r[0])==(st,s*r[1]),'adjoint rule')
        cnt+=1
    for _ in range(25):
        k=1+rnd(2);X=(pick(k),pick(k))
        seq=[((h,X),v) for h,v in hop]+[((X,h),-v) for h,v in hop]
        # commutator_H also contains bonds leaving the plaquette; drop them before comparing
        inside={P:v for P,v in commutator_H(X,U).items() if all(l in modes for l in P[0]+P[1])}
        need(same_operator(inside,seq,modes),'[H,X] rule');cnt+=1
        T=[((((x,y,0),),((x,y,1),))) for x in (0,1) for y in (0,1)]
        need(same_operator(commutator_S(X),[((t,X),1) for t in T]+[((X,t),-1) for t in T],modes),'[S+,X] rule');cnt+=1
    return cnt

def main(argv):
    import multiprocessing as mp
    here=os.path.dirname(os.path.abspath(__file__));spec=None
    with open(os.path.join(here,'claim.json')) as f: spec=json.load(f)
    print('algebra checks on 256 Fock states:',algebra_test())
    old=Fr(*spec['previous_certified']);ceil8=Fr(*spec['eight_site_ceiling']);ref=Fr(*spec['reference_upper'])
    with mp.get_context('fork').Pool(int(os.environ.get('WORKERS','4'))) as pool:
        for item in spec['certificates']:
            cert,sha=load(os.path.join(here,item['file']));claim=Fr(*item['claim'])
            need(cert['U']==8 and cert['density']==[7,8],'parameters')
            b,slack,info=bound(cert,pool)
            print(item['file'],'sha256',sha)
            print('  U = 8, n = 7/8; blocks',sum(len(x['factors']) for x in cert['blocks']),'positive pivots',info['pivots'],'largest block',info['largest'],
                  'operators',sum(len(x['ops']) for x in cert['blocks']),'classes',info['classes'],'identities',len(cert['ward']))
            print('  smallest pivot > 0:',dec(info['min_pivot'],18),' residual l1:',dec(slack,12),' mu:',dec(info['mu'],9))
            print('  exact bound (truncated):',dec(b,15))
            need(b>=claim,'claim not certified');need(claim<ref,'claim crosses the reference upper value')
            print('  CERTIFIED e(U=8,n=7/8) >=',claim,'=',dec(claim,9),' gain over previous certificate:',dec(claim-old,9),' minus 8-site ceiling:',dec(claim-ceil8,9))
        # mutations on the small certificate
        cert,_=load(os.path.join(here,spec['mutation_file']));base,_,_=bound(cert,pool);rej=0;tot=0
        def attempt(f,floor):
            nonlocal rej,tot
            c=json.loads(json.dumps(cert));f(c);tot+=1
            try: ok=bound(c,pool)[0]>=floor
            except Reject: ok=False
            rej+=not ok
        floor=base-Fr(1,10**7)
        muts=[lambda c:c.update(U=9),lambda c:c.update(U=7),lambda c:c['mu'].__setitem__(0,c['mu'][0]*2),
          lambda c:c['blocks'][0]['factors'][0]['D'].__setitem__(0,-1),lambda c:c['blocks'][0]['factors'][0]['D'].__setitem__(0,0),
          lambda c:c['blocks'][0]['factors'][0]['L'][0].__setitem__(0,0),lambda c:c['blocks'][1]['factors'][1]['L'][-1].append(1),
          lambda c:c['blocks'][0]['ops'].__setitem__(1,c['blocks'][0]['ops'][0]),lambda c:c['blocks'][-1]['ops'].__setitem__(1,[[],[]]),
          lambda c:c.update(density=[1,1]) or c.update(mu=[c['mu'][0]*3,c['mu'][1]]),lambda c:c['blocks'].pop(),lambda c:c['blocks'].pop(0),
          lambda c:c['blocks'][0].update(scale=c['blocks'][0]['scale']*2),lambda c:c['ward'][0].__setitem__(0,'Q')]
        muts+=[lambda c,i=i:c['blocks'][i%len(c['blocks'])]['factors'][i%3]['L'][-1].__setitem__(0,c['blocks'][i%len(c['blocks'])]['factors'][i%3]['L'][-1][0]+(1<<30)) for i in range(12)]
        muts+=[lambda c,i=i:c['ward'][i*3].__setitem__(2,c['ward'][i*3][2]+(1<<60)) for i in range(12)]
        for f in muts: attempt(f,floor)
        attempt(lambda c:None,ref);attempt(lambda c:None,base+Fr(1,10**9))
        print('mutations rejected',rej,'of',tot,'(small certificate, exact bound',dec(base,12)+')');need(rej==tot,'a mutation was accepted')
    print('ALL CHECKS PASSED')

if __name__=='__main__':
    try: main(sys.argv)
    except Reject as e:
        print('REJECTED:',e);sys.exit(1)
