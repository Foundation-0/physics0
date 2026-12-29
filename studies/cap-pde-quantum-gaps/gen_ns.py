"""Regenerate the witness by integer fixed-point Newton iteration, then certify."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import kolmogorov as ns
from kolmogorov import CORE, INDEX, SCALE

def inverse(c):
    jac,den = ns.jacobian(c,CORE,False)
    n=len(CORE)
    m=[[col.get(k,0)*SCALE//den for col in jac] +
       [SCALE*int(i==j) for j in range(n)] for i,k in enumerate(CORE)]
    for i in range(n):
        h=max(range(i,n),key=lambda j:abs(m[j][i]))
        m[i],m[h] = m[h],m[i]
        r=m[i]
        r=[u*SCALE//r[i] for u in r]
        m[i]=r
        for j,t in enumerate(m):
            if i!=j and t[i]:
                v=t[i]
                m[j]=[x-v*y//SCALE for x,y in zip(t,r)]
    return [row[n:] for row in m]

def search():
    c=[0]*len(CORE)
    c[INDEX[0,1]]=int(ns.T*SCALE)
    c[INDEX[1,0]]=SCALE
    c[INDEX[1,1]]=SCALE
    for _ in range(14):
        z,den = ns.residual(c)
        A=inverse(c)
        corr=[sum(v*z.get(k,0) for k,v in zip(CORE,row))//den for row in A]
        c=[x-y for x,y in zip(c,corr)]
        if max(map(abs,corr)) < 100:
            return c,inverse(c)
    raise ArithmeticError('Newton failed')


def polish(c,A):
    u = dict.fromkeys(ns.BOX,0)
    u.update(zip(CORE,c))
    # Broaden the box, iterating the preconditioned fixed point map.
    scale = SCALE*10**10
    for _ in range(48):
        fields=ns.expand(list(u.values()),ns.BOX)
        conv=dict.fromkeys(ns.BOX,0)
        for (x,y),v in fields.items():
            t = 2*v*scale//ns.sq((x,y))
            for (a,b),w in fields.items():
                k=x+a,y+b
                if k in conv:
                    conv[k]+=(y*a-x*b)*t*w
        rem={k:u[k]+(v+ns.sq(k)*scale*SCALE//2)//(ns.sq(k)*scale*SCALE)
             for k,v in conv.items()}
        rem[0,1]-=int(ns.T*SCALE)
        step=[(sum(v*rem[k] for k,v in zip(CORE,row))+SCALE//2)//SCALE for row in A]
        rem.update(zip(CORE,step))
        for k in ns.BOX:
            u[k]-=rem[k]
        if max(map(abs,rem.values()))<=10:
            break
    return list(u.values()),inverse([u[k] for k in CORE])

if __name__=='__main__':
    c,A=polish(*search())
    ns.PATH.write_bytes(ns.encode(ns.build(c,A)))
