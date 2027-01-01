"""Exercise real comparison, mathematical, source and no-clobber guards."""
from collections import Counter
from copy import deepcopy
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
MAIN = 'verify_bio_chirality.py'
OTHER = 'independent_checks.py'
DRIVER = 'run_r4.py'
SCRIPTS = [MAIN,OTHER,'mutate_bio_chirality.py',DRIVER]
COUNTS = Counter()
LOG = []


def outcome(group, name, expected, run):
    try:
        run()
    except SystemExit as failure:
        if str(failure) == 'reject '+expected:
            COUNTS[group] += 1
            LOG.append((group,name,expected))
            return
        sys.exit(f'misattribution {name} expected {expected} received {failure}')
    except Exception as problem:
        sys.exit(f'exception-only {name} {problem!r}')
    sys.exit('survivor '+name)


def corrupt(v, expected, actual):
    validate = v['validate']
    key = v['CERT']
    validate(expected, actual)
    doc = json.loads(actual[key])
    def trial(path, replacement):
        test = deepcopy(doc)
        parent = test
        for field in path[:-1]:
            parent = parent[field]
        if parent[path[-1]] == replacement and type(parent[path[-1]]) is type(replacement):
            sys.exit('unchanged mutation')
        parent[path[-1]] = replacement
        damaged = dict(actual)
        damaged[key] = v['canonical'](test).encode()
        outcome('data', str(path), path[0], lambda:validate(expected,damaged))

    e = doc['exact']
    for name in e['clouds']:
        lead = ['exact','clouds',name]
        trial(lead+['points',0,0], '997/13')
        trial(lead+['channel'], 'unknown')
        for side in ['original','mirror']:
            for metric in ['velocity','seven','nine','thirteen','weighted']:
                trial(lead+[side,metric], '997/13')
    for name in e['factors']:
        for field in ['U','P','measured','printed','prefactor','opposite']:
            trial(['exact','factors',name,field], -7 if field == 'opposite' else '0/1')
    for j in range(7):
        lead = ['exact','rotations',j]
        for pos in [['q',0],['cayley',1],['R',0,0]]+[['D',l,1,0] for l in range(4)]:
            trial(lead+pos,'11/7')
    for j in range(2):
        for k in range(10):
            trial(['exact','dimensions',j,k], -1)
        for end in [['p',1],['q',0],['minimum'],['residual']]:
            trial(['exact','pade',j]+end,'-42/1')
    for k in e['summary']:
        trial(['exact','summary',k], -1)
    trial(['exact','determinant'], '0/1')
    trial(['exact','weights',1], 9)
    trial(['exact','dimensions',0,1], False)
    trial(['exact','dimensions',1,3], 0.0)
    for k in doc['float64']:
        if k != 'rows':
            trial(['float64',k], -1)
    for j,row in enumerate(doc['float64']['rows']):
        for k in row:
            trial(['float64','rows',j,k], 'altered')
    for bad,reason in [(b'{','syntax'),(b'{}','schema'),(actual[key]+b' ',key),
                       (actual[key].replace(b'{',b'{"exact":{},',1),key)]:
        outcome('encoding',reason,reason,lambda:validate(expected,{**actual,key:bad}))
    for k in expected:
        if k != key:
            for token in (b'N0',b'N1_prov',b'+21',b'-63',b'identity',b'0'):
                wrong = actual[k].replace(token,b'changed',1)
                outcome('prose',k+token.decode(),k,lambda:validate(expected,{**actual,k:wrong}))


def logic(doc):
    # Bypass source pins in memory. Require the intended mathematical diagnostic.
    cases = [
        ('w*w-dot(v, v)','w*w+dot(v, v)','rotation','lifts'),
        ('k == [z/q[0]','k == [2*z/q[0]','cayley','lifts'),
        ('Q(-value,','Q(value,','inverse','lifts'),
        ('m+a-b','m+a+b','degrees','exact'),
        ('Q(-4,5)','Q(-3,5)','matching','charts'),
        ('right = Q(3,4)','right = Q(2,3)','minimum','charts'),
        ("velocity=velocity(d)","velocity=velocity(d)+raw[0][0]",'blindness','exact'),
        ('seven=odd(raw,7)','seven=abs(odd(raw,7))','inversion','exact'),
        ('weighted=labelled(c)','weighted=Q(0)','separation','exact'),
        ('(j,(-1)**j,0)','(j,(-1)**j,int(j == 1))','controls','exact'),
        ('u-3*p, u-4*p','u-4*p, u-4*p','contraction','exact'),
        ('u-3*p, u-4*p','u-3*p, u-3*p','sign','exact'),
        ('< 1e-14,','< 1e-18,','stable','binary64'),
        ('else math.nan','else 1.0','naive','binary64'),
        ('/5.0','/5.0+p[0][0]','float-blindness','binary64'),
        ('high -= term*a*b','high += term*a*b','replay-scores','replay'),
        ('sum(sq)**2-6*P','sum(sq)**2-5*P','replay-factor','replay'),
        ('(b-a)*(c-a)','(a-b)*(c-a)','replay-scores','replay'),
        ('row[0]-row[1]','row[0]+row[1]','replay-threshold','replay')]
    for old,new,reason,entry in cases:
        file = OTHER if entry == 'replay' else MAIN
        code = (ROOT/file).read_text()
        if code.count(old) != 1:
            sys.exit('ambiguous mutation '+old)
        scope = {'__name__':'mutated','__file__':str(ROOT/file)}
        exec(compile(code.replace(old,new),file,'exec'),scope)
        args = {'binary64':(doc['exact'],),'replay':(doc,)}.get(entry,())
        outcome('logic',old+new,reason,lambda:scope[entry](*args))


def refusal(actual):
    with TemporaryDirectory() as folder:
        path = Path(folder)
        source = {k:(ROOT/k).read_bytes() for k in SCRIPTS}
        def attempt(tag,patch,diagnostic):
            for p in path.iterdir():
                p.unlink()
            content = {**source,**patch}
            for k,b in content.items():
                (path/k).write_bytes(b)
            def call():
                cmd = [sys.executable,'-I','-B',DRIVER,'--write','--jobs','2']
                r = subprocess.run(cmd,cwd=path,capture_output=True,timeout=20)
                if {p.name:p.read_bytes() for p in path.iterdir()} != content:
                    sys.exit('changed workspace')
                if r.returncode == 1 and not r.stdout:
                    sys.exit(r.stderr.decode().strip())
                if r.returncode:
                    sys.exit('unexpected status')
            outcome('refusal',tag,diagnostic,call)
        for file,b in source.items():
            attempt(file,{file:b+b'\n# drift\n'},'source '+file)
        for file,b in actual.items():
            attempt(file,{**actual,file:b+b' '},'artifact '+file)
        attempt('partial',{'MANUSCRIPT.md':b''},'partial')
        attempt('loose',{'surprise':b''},'inventory')
        attempt('receipt',{'R4_RECEIPT.json':b'{}'},'partial')
        attempt('manifest',{'SHA256SUMS.txt':b''},'partial')
        attempt('folded',{MAIN:source[MAIN]+b"\nprobe = '/' + 'home' + '/' + 'alice'\n"},'clean '+MAIN)
        attempt('decoded',{'R4_RECEIPT.json':b'{"a":"\\u2014"}'},'clean R4_RECEIPT.json')
        attempt('check removal',{MAIN:source[MAIN]+b'\nass'+b'ert True\n'},'clean '+MAIN)
        attempt('type',{OTHER:source[OTHER]+b'\ny = 0.5\n'},'exact '+OTHER)


def main():
    os.environ.update(CUDA_VISIBLE_DEVICES='',PYTHONDONTWRITEBYTECODE='1',PYCACHE='0')
    v = runpy.run_path(str(ROOT/MAIN))
    expected = v['artifacts']()
    real = {k:(ROOT/k).read_bytes() for k in expected}
    corrupt(v,expected,real)
    logic(json.loads(real[v['CERT']]))
    refusal(real)
    print(json.dumps(dict(groups=dict(COUNTS), killed=len(LOG), survivors=0,
                          misattributions=0, exception_only=0),sort_keys=True))


if __name__ == '__main__':
    main()
