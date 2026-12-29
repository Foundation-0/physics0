"""Floating discovery for the two-kernel Hubbard pencil."""
import json,itertools as it,math
from fractions import Fraction as F
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize
from collections import defaultdict

def geom(n):
    if n==5:
        return [(0,0),(1,0),(0,1),(-1,0),(0,-1)]
    return [(i,j) for j in range(2) for i in range(3)]

def setup():
    specs=defaultdict(list)
    for n in (5,6):
        X=geom(n)
        for a in range(1,3):
            groups=defaultdict(list)
            for edge in it.combinations(range(n),a):
                if a==1:d=0
                else:
                    (x,y),(r,s)=map(X.__getitem__,edge)
                    d=(x-r)**2+(y-s)**2
                    if d>4:continue
                label=sum(1 for i in edge if (i==0 if n==5 else i%3==1))
                groups[d,label].append(edge)
            for (d,label),edges in groups.items():
                for tag in (['D','N'] if d==0 else ['T','Q','V','C','B'] if d==1 else ['T','Q','V']):
                    specs[tag+str(d)].append((n,edges))
    return specs

def sector(n,a,b):
    states=[p+(q<<n) for p in range(1<<n) if p.bit_count()==a
            for q in range(1<<n) if q.bit_count()==b]
    loc={v:i for i,v in enumerate(states)}
    m=len(states)
    X=geom(n)
    groups=[]
    for r,s,t in it.product(range(2),repeat=3):
        if t and a!=b:continue
        perm=[X.index(((0 if n==5 else 2)-x if r else x,(0 if n==5 else 1)-y if s else y))
                     +n*(t^spin) for spin in range(2) for x,y in X]
        maps=[]
        for w in states:
            ids=[k for i,k in enumerate(perm) if (w>>i)&1]
            maps.append((loc[sum(1<<i for i in ids)],(-1)**sum(i>j for i,j in it.combinations(ids,2))))
        groups.append(((r,s,t),maps))
    bases=[]
    for ch,_ in groups:
        B=np.zeros((m,m))
        for g,maps in groups:
            sign=(-1)**sum(i*j for i,j in zip(ch,g))
            for i,(j,h) in enumerate(maps):B[j,i]+=sign*h
        cols=np.where((np.argmax(abs(B),axis=0)==np.arange(m)) & (np.diag(B)>0))[0]
        if len(cols):
            A=B[:,cols]
            bases.append(A/np.linalg.norm(A,axis=0))
    if sum(x.shape[1] for x in bases)!=m:raise ArithmeticError
    sites={i:np.array([((v>>i)&1)+((v>>(i+n))&1) for v in states]) for i in range(n)}
    def term(t,edge):
        i=edge[0]
        if t=='D':return np.diag(sites[i]==2).astype(float)
        if t=='N':return np.diag(sites[i])
        j=edge[1]
        if t=='V':return np.diag((sites[i]-1)*(sites[j]-1))
        T=np.zeros((m,m))
        for r,x in enumerate(states):
            for l in [0,n]:
                u,v=i+l,j+l
                if ((x>>u)^(x>>v))&1:
                    y=x^(1<<u)^(1<<v)
                    T[loc[y],r]+=(-1)**(x&((1<<v)-(1<<(u+1)))).bit_count()
        if t=='T':return T
        if t=='Q':return T@T
        return T*(sites[i]+sites[j]-2)**(1 if t=='C' else 2)
    return bases,term

def setup_data():
    specs=setup()
    keys=[]
    for tag,terms in specs.items():
        for k,(n,edges) in enumerate(terms):
            keys.append((tag,n,edges))
    m=len(keys)
    A=[]
    for tag,v in specs.items():
        ids=[i for i,(q,_,_) in enumerate(keys) if tag==q]
        for i in ids if tag=='N0' else ids[1:]:
            a=np.zeros(m)
            a[i]=1
            if tag!='N0':a[ids[0]]=-1
            A.append(a)
    A=np.array(A)
    mats={}
    dims={}
    for n in [5,6]:
        mats[n]=[]
        dims[n]=[]
        for count in range(2*n+1):
            bases,term=sector(n,(count+1)//2,count//2)
            size=bases[0].shape[0]
            C=[sum(term(tag[0],edge) for edge in edges)/len(edges)
                if p==n else np.zeros((size,size)) for tag,p,edges in keys]
            for Q in bases:
                mats[n].append(np.array([(Q.T@H@Q).ravel() for H in C]))
                dims[n].append(Q.shape[1])
        mats[n]=np.concatenate(mats[n],axis=1)
    return keys,A,mats,dims

def solve():
    keys,A,mats,dims=setup_data()
    print(len(keys),A.shape,flush=True)
    den=10**7
    charges=np.array([int(q=='N0') for q,_,_ in keys])
    def value(c,temp):
        costs=[]
        grad=np.zeros(len(keys))
        for n in [5,6]:
            z=c@mats[n]
            i=0
            ev=[]
            for r in dims[n]:
                w,Q=eigh(z[i:i+r*r].reshape((r,r)),driver='evr',check_finite=False)
                ev.append((w,Q))
                i+=r*r
            e=min(w[0] for w,_ in ev)
            rho=[];tot=0
            for w,Q in ev:
                a=np.exp((e-w)/temp)
                tot+=a.sum()
                stop=np.count_nonzero(a>1e-18)
                rho.append(((Q[:,:stop]*a[:stop])@Q[:,:stop].T).ravel() if stop else np.zeros(Q.size))
            grad+=mats[n]@np.concatenate(rho)/tot
            costs.append((e,e-temp*np.log(tot)))
        return costs,grad
    out={}
    for U in [0,2,4,8,12]:
        c0=np.zeros(len(keys))
        for tag,amount in [('D0',U),('T1',-2)]:
            c0[next(i for i,k in enumerate(keys) if k[0]==tag)]=amount
        for n0 in [F(1),F(7,8)]:
            density=float(n0)
            def fg(x,t):
                c=c0+x@A
                costs,g=value(c,t)
                return density*(c@charges)-sum(e for _,e in costs),A@(density*charges-g)
            x=np.zeros(len(A))
            for t in [1e-2,5e-4,2e-5,5e-7]:
                opt=minimize(fg,x,jac=True,args=(t,),method='BFGS',options=dict(gtol=2e-6,maxiter=130))
                x=opt.x
                print(U,n0,t,opt.nit,-opt.fun,flush=True)
            c=np.rint(den*c0+np.rint(x*den)@A).astype(int)
            costs,_=value(c/den,1e-7)
            out[str(U)+'@'+str(n0)]=dict(coeff=c.tolist(),mu=-int(c@charges),lower=[math.floor(e*den)-1 for e,_ in costs])
            with open('hubbard.json','w') as f:json.dump(dict(keys=keys,den=den,results=out),f,separators=(',',':'))

if __name__=='__main__':solve()
