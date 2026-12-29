"""Run the entire verifier in three independent, isolated interpreters."""
import hashlib
import os
import resource
import subprocess
import sys
from pathlib import Path

root=Path(__file__).resolve().parent
modes=(('-I','-B'),('-I','-O','-B'),('-I','-B','-W','error'))
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',CUDA_VISIBLE_DEVICES='')
def start(i):
    flags=modes[i]
    with (root/('verification'+str(i)+'.txt')).open('wb') as f:
        return subprocess.Popen([sys.executable,*flags,'verify_manybody_sdp_exact.py'],cwd=root,stdout=f)

def finish(i,proc):
    if proc.wait()!=0:raise ValueError('failed verification '+str(i))
    out=(root/('verification'+str(i)+'.txt')).read_bytes()
    if b'\nPASS ' not in out:raise ValueError('truncated verification')
    return out

def main():
    outs=[finish(0,start(0))]
    procs=[start(1),start(2)]
    outs.extend(finish(i+1,p) for i,p in enumerate(procs))
    if len(set(outs))!=1:raise ValueError('parity')
    entries=['Python '+sys.version.split()[0]]
    for mode,b in zip(modes,outs):
        entries.append(' '.join(mode)+' RC=0 bytes='+str(len(b))+' sha256='+hashlib.sha256(b).hexdigest())
    entries.extend(outs[0].decode().splitlines()[-2:])
    entries.append('Maximum child RSS (KiB) '+str(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss))
    entries.append('Byte parity PASS')
    s='\n'.join(entries)+'\n'
    print(s,end='')
    (root/'R4.txt').write_text(s)

if __name__=='__main__':main()
