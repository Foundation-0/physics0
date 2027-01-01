"""Pinned replay and staged publication. The final receipt commits a new seal."""
import argparse
import ast
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

BASE = Path(__file__).resolve().parent
DRIVER = 'run_r4.py'
MAIN = 'verify_bio_chirality.py'
REPLAY = 'independent_checks.py'
MUTATE = 'mutate_bio_chirality.py'
SEAL = 'R4_RECEIPT.json'
LIST = 'SHA256SUMS.txt'
README = 'README.md'
MODES = ['-I -B','-I -O -B','-I -B -W error']
PIN = 'e12177ca4be4fb9cd427cacf3dc5313d79eb054867d74aa64ec96f5883b77717'
SOURCES = {'verify_bio_chirality.py': 'fb9fb5facc2e20dcd839a9c4c45652efcec5789b4c35088e3efd46d797c88e1a', 'independent_checks.py': '8eb94ae64824058eaf11213bd5bc399bf50b2b69708c192948ea2206bad04ca3', 'mutate_bio_chirality.py': '95e9b7979be86232f4bbe0a09d5ce4e117e0337171865676d3a80197a364060c'}
RESULTS = {'bio_chirality_certificates.json': '54db8388c1de549ef9fb00059520ee490d93db1a82c3e409c1b8a0db126002ad', 'MANUSCRIPT.md': 'e0deb4f9a1e60913e3b35bda493551351002f0bd48915fa659a22e43ae471a1f', 'STUDY_REPORT.md': '89a443aebcec9cc555e81329ea6f5187e3d34f128c0da71016ec8debd18e7ba2'}
EXPECTED = {'data':429,'logic':19,'encoding':4,'prose':12,'refusal':15}


def demand(ok, label):
    if not ok:
        raise SystemExit('reject '+label)


def sha(blob):
    return hashlib.sha256(blob).hexdigest()


def clean(name, blob):
    tag = 'clean '+name
    terms = list(map(chr,(8211,8212)))
    for word in ('home','Users'):
        terms.append(chr(47)+word+chr(47))
    def scan(value):
        demand(not any(x in value for x in terms),tag)
    try:
        raw = blob.decode('utf8')
        scan(name)
        scan(raw)
        if name.endswith('.json'):
            def walk(o):
                if isinstance(o,dict):
                    for k,v in o.items():
                        scan(k)
                        walk(v)
                elif isinstance(o,list):
                    for x in o:
                        walk(x)
                elif isinstance(o,str):
                    scan(o)
            walk(json.loads(raw))
        if not name.endswith('.py'):
            return
        tree = ast.parse(raw)
    except (ValueError,SyntaxError):
        raise SystemExit('reject '+tag)

    def fold(n):
        if isinstance(n,ast.Constant):
            return n.value
        if isinstance(n,ast.BinOp):
            a,b = fold(n.left),fold(n.right)
            if isinstance(n.op,ast.Add) and type(a) is type(b) and type(a) in (str,bytes,int):
                return a+b
            if isinstance(n.op,ast.Mult) and type(a) in (str,bytes) and type(b) is int and 0<=b<=256:
                return a*b
        if isinstance(n,ast.JoinedStr):
            fragments = [fold(x.value if isinstance(x,ast.FormattedValue) else x) for x in n.values]
            if None not in fragments:
                return ''.join(map(str,fragments))
        if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id == 'chr' and len(n.args)==1:
            i = fold(n.args[0])
            if type(i) is int and 0 <= i <= 1114111:
                return chr(i)
        if isinstance(n,ast.Call) and isinstance(n.func,ast.Attribute) and n.func.attr == 'join':
            sep = fold(n.func.value)
            if isinstance(sep,str) and len(n.args)==1 and isinstance(n.args[0],(ast.List,ast.Tuple)):
                parts = list(map(fold,n.args[0].elts))
                if all(isinstance(t,str) for t in parts):
                    return sep.join(parts)
        return None

    for node in ast.walk(tree):
        demand(not isinstance(node,ast.Assert),tag)
        if isinstance(node,(ast.BinOp,ast.JoinedStr,ast.Constant,ast.Call)):
            s = fold(node)
            if isinstance(s,bytes):
                s = s.decode('latin1')
            if isinstance(s,str):
                scan(s)
    if name in (MAIN,REPLAY):
        for top in tree.body:
            if name == MAIN and isinstance(top,ast.FunctionDef) and top.name == 'binary64':
                continue
            for node in ast.walk(top):
                numeric = isinstance(node,ast.Constant) and isinstance(node.value,(float,complex))
                convert = isinstance(node,ast.Name) and node.id in ('float','complex')
                demand(not (numeric or convert),'exact '+name)


def snapshot(root):
    out = {}
    for path in sorted(root.iterdir()):
        demand(path.is_file() and not path.is_symlink(),'inventory')
        out[path.name] = path.read_bytes()
    return out


def preflight(files, write):
    src = set(SOURCES)|{DRIVER}
    full = src|set(RESULTS)|{LIST,SEAL,README}
    demand(src <= files.keys() <= full,'inventory')
    for file,b in files.items():
        clean(file,b)
    normalized = re.sub(rb"^PIN = '[0-9a-f]{64}'$",b"PIN = 'SELF'",files[DRIVER],flags=re.M)
    demand(sha(normalized) == PIN,'source '+DRIVER)
    for file,digest in SOURCES.items():
        demand(sha(files[file]) == digest,'source '+file)
    if (files.keys() == src or files.keys() == src | {README}) and write:
        return True
    demand(set(RESULTS) <= files.keys(),'partial')
    for file,digest in RESULTS.items():
        demand(sha(files[file]) == digest,'artifact '+file)
    demand(files.keys() == full or files.keys() == full - {README},'partial')
    return False


def child(root, flags, script, *args):
    p = subprocess.run([sys.executable,*flags.split(),script,*args],
                       cwd=root,capture_output=True,timeout=180)
    if p.returncode or p.stderr:
        sys.stderr.buffer.write(p.stderr)
        raise SystemExit('reject subprocess '+script)
    return p.stdout


def build(before, stage, jobs):
    for file in [*SOURCES,DRIVER]:
        (stage/file).write_bytes(before[file])
    if README in before:
        (stage/README).write_bytes(before[README])
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        rendered = list(pool.map(lambda mode:child(stage,mode,MAIN,'--render'),MODES))
        demand(len(set(rendered)) == 1,'mode render')
        data = json.loads(rendered[0])
        demand(data.keys() == RESULTS.keys(),'rendered names')
        for file,body in data.items():
            demand(sha(body.encode()) == RESULTS[file],'render '+file)
            (stage/file).write_bytes(body.encode())
        work = [(mode,script) for script in (MAIN,REPLAY,MUTATE) for mode in MODES]
        checks = list(pool.map(lambda pair:child(stage,*pair),work))
    messages = {}
    for i,script in enumerate((MAIN,REPLAY,MUTATE)):
        results = checks[3*i:3*i+3]
        demand(len(set(results)) == 1 and results[0].strip(),'mode '+script)
        messages[script] = results[0].decode().strip()
    counts = json.loads(messages.pop(MUTATE))
    demand(counts == dict(groups=EXPECTED,killed=sum(EXPECTED.values()),survivors=0,
                          exception_only=0,misattributions=0),'mutation counts')
    payload = snapshot(stage)
    expected = set(RESULTS)|set(SOURCES)|{DRIVER}
    if README in before:
        expected.add(README)
    demand(payload.keys() == expected,'stage')
    for file,content in payload.items():
        demand(content == (before[file] if file not in RESULTS else data[file].encode()),'drift')
    facts = json.loads(data['bio_chirality_certificates.json'])
    numeric = facts['float64']
    receipt = dict(files_checked=sorted([*payload,SEAL,LIST]),PYCACHE=0,cpu_only=True,
                   modes=MODES, byte_identical=True,cleanliness='raw, decoded and folded',
                   mutations=counts,replay=messages,exact=facts['exact']['summary'],
                   float64={k:v for k,v in numeric.items() if k != 'rows'},
                   payload={file:sha(content) for file,content in payload.items()})
    payload[SEAL] = (json.dumps(receipt,sort_keys=True,indent=2,allow_nan=False)+'\n').encode()
    payload[LIST] = ''.join(sha(payload[k])+'  '+k+'\n' for k in sorted(payload)).encode()
    for name in (SEAL,LIST):
        (stage/name).write_bytes(payload[name])
    preflight(payload,False)
    demand(snapshot(stage) == payload,'staged bytes')
    return payload,receipt


def commit(stage, payload):
    # Same filesystem. Atomic no-replace links, with the receipt published last.
    created = []
    try:
        for name in [*RESULTS,LIST,SEAL]:
            os.link(stage/name,BASE/name)
            created.append(name)
        demand(snapshot(BASE) == payload,'commit')
    except BaseException:
        for name in reversed(created):
            if (BASE/name).samefile(stage/name):
                (BASE/name).unlink()
        raise


def main():
    parser = argparse.ArgumentParser()
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument('--write',action='store_true')
    action.add_argument('--check',action='store_true')
    parser.add_argument('--jobs',type=int,default=2)
    args = parser.parse_args()
    demand(args.jobs > 0,'workers')
    os.environ.update(CUDA_VISIBLE_DEVICES='',PYTHONDONTWRITEBYTECODE='1',PYCACHE='0')
    demand(sys.flags.isolated and sys.dont_write_bytecode,'interpreter')
    before = snapshot(BASE)
    fresh = preflight(before,args.write)
    with TemporaryDirectory(dir=BASE.parent if fresh else None) as tmp:
        stage = Path(tmp)
        payload,receipt = build(before,stage,args.jobs)
        demand(snapshot(BASE) == before,'concurrent change')
        if fresh:
            commit(stage,payload)
        else:
            for name,blob in payload.items():
                demand(before[name] == blob,'mismatch '+name)
    checked = snapshot(BASE)
    preflight(checked,False)
    demand(checked == payload,'final bytes')
    for message in receipt['replay'].values():
        print(message)
    print(json.dumps(receipt['mutations'],sort_keys=True))
    print(f'verified files={len(receipt["files_checked"])} modes=3 byte-identical PYCACHE=0')


if __name__ == '__main__':
    main()
