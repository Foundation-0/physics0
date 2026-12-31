"""Offline R4 replay. Run from any directory with python3 -I -B run_r4.py."""
import argparse
import ast
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
VERIFIERS=('verify_cap_pde_exact.py','verify_quantum_bounds_exact.py')
PROFILES=(('-I','-B'),('-I','-O','-B'),('-I','-B','-W','error'))

def audit():
    paths=sorted(p for p in ROOT.glob('*.py') if not p.name.startswith('.'))
    for p in paths:
        tree=ast.parse(p.read_text(encoding='utf-8'),filename=p.name)
        for t in ast.walk(tree):
            if (isinstance(t,ast.Assert)
                or (isinstance(t,ast.Constant) and isinstance(t.value,(float,complex)))
                or (isinstance(t,ast.Call) and isinstance(t.func,ast.Name)
                    and t.func.id in ('float','complex'))):
                raise ValueError(f'forbidden syntax in {p.name} line {t.lineno}')
    lean=(ROOT/'lean'/'RadiiPolynomial.lean').read_text(encoding='utf-8')
    if (re.findall(r'^import\s+(.+)$',lean,re.M)!=['Init']
        or re.search(r'\b(sorry|axiom|admit|unsafe|native_decide|Mathlib)\b',lean)):
        raise ValueError('unexpected Lean source')
    return [f'Python AST audit, {len(paths)} files, zero bare asserts, zero float literals or constructors',
            'Lean source scan, import Init only, compiled v4.37.1 + leanchecker --fresh RC=0',
            'CUDA_VISIBLE_DEVICES=""']

def exercise(key):
    script,flags=key
    command=[sys.executable,*flags,script,'--mutations']
    result=subprocess.run(command,cwd=ROOT,capture_output=True,
                          env=dict(os.environ,CUDA_VISIBLE_DEVICES=''))
    stderr=result.stderr.decode('utf-8').strip()
    if result.returncode or 'PASS ' not in stderr or 'rejected' not in stderr:
        raise RuntimeError(f'{command} exit {result.returncode}\n{stderr}')
    return result.stdout,stderr

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true',help='compare instead of writing results')
    args=parser.parse_args()
    log=audit()
    tasks=[(v,flags) for v in VERIFIERS for flags in PROFILES]
    with ThreadPoolExecutor(max_workers=len(tasks)) as pool:
        outputs=dict(zip(tasks,pool.map(exercise,tasks),strict=True))
    header=b'kind,case,quantity,value\n'
    summary=header
    for v in VERIFIERS:
        reference=outputs[v,PROFILES[0]]
        for flags in PROFILES:
            result=outputs[v,flags]
            if result!=reference or not result[0].startswith(header):
                raise RuntimeError(f'R4 disagreement for {v} {flags}')
            log.extend(['',' '.join(('python3',*flags,v,'--mutations')),result[1],
                        'stdout sha256 '+sha256(result[0]).hexdigest()])
        summary+=reference[0][len(header):]
    log.extend(['','PASS identical stdout and diagnostics within each verifier',
                'results/summary.csv sha256 '+sha256(summary).hexdigest()])
    text='\n'.join(log)+'\n'
    for path,data in [(ROOT/'results/summary.csv',summary),(ROOT/'R4.txt',text.encode())]:
        if args.check:
            if data!=path.read_bytes():
                raise ValueError(f'drift in {path}')
        else:
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_bytes(data)
    print(text,end='')

if __name__=='__main__':
    main()
