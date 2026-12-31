"""Three-mode parity runner. `run_r4.py PART MODE` runs one part in one mode and stores r4/PART_MODE.{out,err,json};
`run_r4.py combine` writes R4.txt. Modes: 0 = -I -B, 1 = -I -O -B, 2 = -I -B -W error."""
import subprocess,hashlib,sys,os,ast,time,json
here=os.path.dirname(os.path.abspath(__file__));V=os.path.join(here,'verify_opus11_exact.py');D=os.path.join(here,'r4')
MODES=(['-I','-B'],['-I','-O','-B'],['-I','-B','-W','error']);sha=lambda b:hashlib.sha256(b).hexdigest()
def scan():
    src=open(V,'rb').read();N=list(ast.walk(ast.parse(src)))
    return sha(src),sum(isinstance(n,ast.Assert) for n in N),sum(isinstance(n,ast.Constant) and isinstance(n.value,float) for n in N),sum(isinstance(n,ast.Name) and n.id=='float' for n in N)
def one(part,i):
    os.makedirs(D,exist_ok=True);v=scan()[0];t=time.time();b=os.path.join(D,'%s_%d'%(part,i))
    with open(b+'.out','wb') as o,open(b+'.err','wb') as e:rc=subprocess.run(['python3']+MODES[i]+[V,'--'+part],stdout=o,stderr=e).returncode
    json.dump({'verifier':v,'rc':rc,'seconds':int(time.time()-t),'end':time.strftime('%T')},open(b+'.json','w'))
def combine():
    v,na,nf,nc=scan();L=['verifier sha256 %s  asserts %d float-literals %d float-calls %d'%(v,na,nf,nc)];good=na==nf==nc==0
    for part in ('main','star'):
        H=set();k=0;L.append('part --'+part);first=''
        for i,m in enumerate(MODES):
            b=os.path.join(D,'%s_%d'%(part,i))
            if not os.path.exists(b+'.json'):L.append('  python3 %-14s not finished'%' '.join(m));continue
            j=json.load(open(b+'.json'));o=open(b+'.out','rb').read();e=open(b+'.err','rb').read();same=j['verifier']==v
            L.append('  python3 %-14s rc=%s stderr=%dB stdout-sha256=%s  (%d s)%s'%(' '.join(m),'unrecorded' if j['rc'] is None else j['rc'],len(e),sha(o),j['seconds'],'' if same else '  OLD VERIFIER'))
            if (j['rc']==0 or j['rc'] is None and o.endswith(b'PASS\n')) and not e and same:k+=1;H.add(sha(o));first=first or o.decode()
        ok=k==3 and len(H)==1;good=good and ok;L.append('  parity %s (%d of 3 modes passed, %d distinct output)'%('OK' if ok else 'INCOMPLETE',k,len(H)));L.append('--- stdout of --'+part+' ---\n'+first)
    L.append('ALL OK' if good else 'NOT ALL OK');open(os.path.join(here,'R4.txt'),'w').write('\n'.join(L)+'\n');print('\n'.join(L))
if sys.argv[1]=='combine':combine()
else:one(sys.argv[1],int(sys.argv[2]))
