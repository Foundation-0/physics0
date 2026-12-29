"""Materialize a receipt's complete integer LDL columns in a gzip JSON-lines file."""
from hashlib import sha256
from pathlib import Path
import gzip
import json
import sys
import verify_manybody_sdp_exact as check

class Stream:
    def __init__(self):
        self.hash=sha256()
        self.parts=[]
    def update(self,part):
        self.parts.append(part)
        self.hash.update(part)
    def hexdigest(self):return self.hash.hexdigest()

class Expanded(check.Receipt):
    def __init__(self):
        super().__init__()
        self.h=Stream()
    def ldl(self,M):
        super().ldl(M)
        it=iter(self.h.parts)
        size,common=map(int,next(it)[:-1].split(b'/'))
        columns=[]
        for i in range(size):
            col=[]
            for _ in range(i,size):
                part=next(it)
                count=int.from_bytes(part[:4],'little')
                b=part[4:]
                check.require(len(b)==count,'column encoding')
                col.append(int.from_bytes(b,'little',signed=True))
            columns.append(col)
        check.require(next(it,None) is None,'column count')
        self.h.parts.clear()
        # Check the factor stream against all entries walking backwards.
        rem=[]
        for i in reversed(range(size)):
            c=columns[i]
            p=c[0]
            q=columns[i-1][0] if i else 1
            check.require(p>0,'diagonal')
            rows=[c]
            for a,r in enumerate(rem):
                row=[c[a+1]]
                for b,x in enumerate(r):
                    y,t=divmod(q*x+c[a+1]*c[b+1],p)
                    check.require(not t,'reconstruction')
                    row.append(y)
                rows.append(row)
            rem=rows
        check.require([[common*x for x in r] for r in rem]==M,'expanded matrix')
        record=dict(G=common,M=M,columns=columns)
        output.write((check.canonical(record)+'\n').encode())

def run(key):
    data=check.read('receipts')
    check.require(key in data,'unknown case')
    check.Receipt=Expanded
    if key=='motifs':
        rec=check.small_check()[-1]
    elif key.startswith('kernel'):
        h=check.read('hubbard')
        u=int(key[6:].split('@')[0])
        rec=check.hub_check(h,u,h['results'][key[6:]])[-1]
    else:
        name=next(n for n in ['kg','tri','sq','diamond'] if key.startswith(n))
        obj=check.read(name)
        j=key[len(name):]
        rec=check.spin_check(name,j,obj['template'],obj['results'][j])[-1]
    check.require(rec==data[key][-1],'record digest')
    print(key,*rec)

if __name__=='__main__':
    key=sys.argv[1]
    check.require(key in check.read('receipts'),'case')
    dest=check.ROOT/('factors_'+key.replace('/','_')+'.jsonl.gz')
    with dest.open('wb') as f:
        with gzip.GzipFile(filename='',fileobj=f,mode='wb',mtime=0,compresslevel=1) as output:
            run(key)
