from verify_manybody_sdp_exact import *
from search_witness import ground
def run():
    d={}
    for name,(n,h) in small_graphs().items():
        E,v=ground({b:spin_row(b,h,0) for b in range(1<<n) if b.bit_count()==n//2})
        print(name,E,flush=True)
        d[name]=[int(E*10**6)-2,v]
    with open('small.json','w') as f:json.dump(d,f,separators=(',',':'))
if __name__=='__main__':run()
