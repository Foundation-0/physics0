"""Supplementary support obstruction. The bulk energy bounds do not use this test."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from collections import defaultdict
import json

def check(x):
    if not x:raise ValueError('twisted quotient')

def reject(x):
    raise ValueError('unexpected value '+x)

def load(stem):
    return json.loads(Path(stem+'.json').read_bytes(),parse_float=reject,parse_constant=reject)

def fold(x,y):
    q,t=divmod(y,2)
    return (x-2*q)%4+4*t,1-2*(q%2)

def edge(z,p):
    i,a=fold(*z)
    j,b=fold(*p)
    check(i!=j)
    return (min(i,j),max(i,j)),a*b

def coordinates(n):
    return [(0,0),(1,0),(0,1),(-1,0),(0,-1)] if n==5 else [(i%3,i//3) for i in range(6)]

def images(coords):
    for x,y,a,b,t in product(range(4),range(2),(-1,1),(-1,1),(0,1)):
        Z=[(x+a*(v if t else u),y+b*(u if t else v)) for u,v in coords]
        check(len({fold(*z)[0] for z in Z})==len(Z))
        yield Z

def coefficients(data):
    orbits=[]
    for tag,n,edges in data['keys']:
        sums=defaultdict(int)
        for Z in images(coordinates(n)):
            for e in edges:
                if len(e)==1:key=(fold(*Z[e[0]])[0],)
                else:key=edge(Z[e[0]],Z[e[1]])
                sums[tag[0],key]+=1
        orbits.append({k:F(v,8*len(edges)) for k,v in sums.items()})
    return orbits

def square_bonds():
    bonds={}
    for x,y in product(range(4),range(2)):
        for u,v in ((1,0),(0,1)):
            t,s=edge((x,y),(x+u,y+v))
            check(t not in bonds)
            bonds[t]=s
    check(len(bonds)==16)
    return bonds

def cover(data,maps,u,item,bonds):
    rem=defaultdict(F)
    for a,M in zip(item['coeff'],maps,strict=True):
        for k,v in M.items():rem[k]+=v*a
    for i in range(8):
        rem['N',(i,)]+=item['mu']
        rem['D',(i,)]-=u*data['den']
    for k in bonds.items():rem['T',k]+=data['den']
    check(not any(rem.values()))

def expectation(v,p,u,bonds):
    words=[b for b in range(65536) if (b>>8).bit_count()==p-4 and (b&255).bit_count()==4]
    check(len(words)==len(v) and all(type(a) is int for a in v))
    psi=dict(zip(words,v))
    Z=sum(a*a for a in v)
    check(Z>0)
    E=0
    for x,a in psi.items():
        E+=u*((x>>8)&x).bit_count()*a*a
        for (i,j),s in bonds.items():
            for off in (0,8):
                r,t=i+off,j+off
                if ((x>>r)^(x>>t))&1:
                    inside=x&((1<<t)-(2<<r))
                    sign=1-2*(inside.bit_count()%2)
                    E-=s*sign*a*psi[x^(1<<r)^(1<<t)]
    return F(E,8*Z)

def run():
    data=load('hubbard')
    w=load('flux')
    maps=coefficients(data)
    bonds=square_bonds()
    check(set(w)=={'7','8'})
    for p in (8,7):
        check(set(w[str(p)])=={'0','2','4','8','12'})
        for u in (0,2,4,8,12):
            key=str(u)+'@'+str(F(p,8))
            item=data['results'][key]
            cover(data,maps,u,item,bonds)
            e=expectation(w[str(p)][str(u)],p,u,bonds)
            lower=F(sum(item['lower'])+F(p,8)*item['mu'],data['den'])
            check(e>=lower)
            print(key,lower,e,e-lower)

if __name__=='__main__':run()
