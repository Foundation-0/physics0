"""Finite quotients giving ceilings for any translation-compatible kernel on a support."""
from search_witness import ground
from verify_manybody_sdp_exact import *

def solve(name):
    X,m=geometry(name)
    if name=='sq':X=[(x//2,y//2) for x,y in X]
    cell=2 if name=='kg' else 1
    best={}
    seen=set()
    for N in ([16] if name in ("sq","tri") else (range(12,17) if name=="diamond" else [12])):
        if name=='kg' and N%3:continue
        area=N//(3 if cell==2 else 1)
        for w in range(1,area+1):
            if area%w:continue
            h=area//w
            for s in range(w):
                if name in ("sq","tri") and (w,h,s)!=(4,4,0):continue
                if name=="diamond" and (w,h,s) not in [(14,1,4),(7,2,4),(7,2,3)]:continue
                def wrap(x,y):return ((x-(y//(cell*h))*cell*s)%(cell*w),y%(cell*h))
                if len({wrap(*p) for p in X})!=len(X):continue
                Y=[(i,j) for i in range(w*cell) for j in range(h*cell) if cell==1 or i%2 or j%2]
                terms=defaultdict(int)
                for a,(x,y) in enumerate(Y):
                    for dx,dy in [(1,0),(0,1),(1,-1)]+([(1,1)] if m==4 else []):
                        p=wrap(x+dx,y+dy)
                        if p in Y:terms[tuple(sorted((a,Y.index(p)))),int(m==4 and dy!=0 and dx!=0)]+=1
                if tuple(sorted(terms.items())) in seen:continue
                seen.add(tuple(sorted(terms.items())))
                for j in (JS if name=='sq' else JS[4:] if name=='diamond' else ('0',)):
                    if j=='0' and m==4 and N not in (12,14,16):continue
                    A=defaultdict(int)
                    for (edge,d),count in terms.items():A[(edge,)]+=int(20*(F(j) if d else 1))*count
                    E,v=ground({b:spin_row(b,A,0) for b in range(1<<N) if b.bit_count()==N//2})
                    r=E/(80*N)
                    if j not in best or best[j][0]>r:best[j]=(r,[w,s,h,v])
        if best and N>=14 and name not in ('diamond','kg'):break
    for k,(r,d) in best.items():print(name,k,r,d[:3],flush=True)
    return {name+k:d for k,(r,d) in best.items()}

if __name__=='__main__':
    out={}
    for typ in ['sq','tri','kg','diamond']:
        out.update(solve(typ))
    with open('quotient.json','w') as f:json.dump(out,f,separators=(',',':'))
