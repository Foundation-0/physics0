"""corrupted certificate files: each must give exit code 1 and an empty stderr (writes only to a temporary directory)"""
import concurrent.futures,gzip,json,os,subprocess,sys,tempfile
H=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));V=os.path.join(H,'verify_cuprate_ttprime_hubbard.py');c=json.loads(gzip.open(os.path.join(H,'cert_t0_80orbs.json.gz')).read())
def var(f): d=json.loads(json.dumps(c));f(d);return json.dumps(d,separators=(',',':')).encode()
def unit(d): r=d['sectors'][0][0]['L'][5];r[2]=format(int(r[2],16)+1,'x')
def sett(k,v): return lambda d:d.__setitem__(k,v)
B={'factor entry + 1':var(unit),'float in the data':var(sett('U',8.0)),'density 9/8':var(sett('density',[9,8])),"t' = 1/5 in the t' = 0 file":var(sett('tprime',[1,5])),'extra field':var(sett('note','x')),'NaN':var(sett('U',float('nan'))),'scale 0':var(sett('scale','0'))}
with tempfile.TemporaryDirectory() as T:
    jobs={'missing file':os.path.join(T,'none.gz')}
    for i,(n,b) in enumerate(B.items()): jobs[n]=os.path.join(T,'b%d.gz'%i);gzip.open(jobs[n],'wb').write(b)
    run=lambda p:subprocess.run([sys.executable,'-I','-B',V,'--file',p,'t0_80orbs'],capture_output=True,text=True)
    with concurrent.futures.ThreadPoolExecutor(3) as ex: res=dict(zip(jobs,ex.map(run,jobs.values())))
    ok=True
    for n,r in res.items(): g=r.returncode==1 and r.stderr=='';ok&=g;print('%-4s %-30s rc=%d stderr_bytes=%d  %s'%('ok' if g else 'BAD',n,r.returncode,len(r.stderr),r.stdout.strip().splitlines()[-1].replace(T,'<tmp>')[:150]))
sys.exit(not ok)
