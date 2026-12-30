"""Run the exact checker in three interpreter modes in parallel and compare the outputs byte for byte."""
import subprocess,sys,hashlib,os,ast,re
here=os.path.dirname(os.path.abspath(__file__));src=open(os.path.join(here,'verify_hubbard_doped_sos.py')).read()
n=sum(isinstance(x,ast.Assert) for x in ast.walk(ast.parse(src)))
fl=[x for x in ast.walk(ast.parse(src)) if (isinstance(x,ast.Constant) and isinstance(x.value,float)) or (isinstance(x,ast.Name) and x.id=='float')]
modes=[['-I','-B'],['-I','-O','-B'],['-I','-B','-W','error']]
P=[subprocess.Popen(['python3',*m,'verify_hubbard_doped_sos.py'],cwd=here,stdout=subprocess.PIPE,stderr=subprocess.PIPE) for m in modes]
res=[(*p.communicate(),p.returncode) for p in P];lines=[f'assert statements: {n}; float literals or float() calls: {len(fl)}']
for m,(o,e,r) in zip(modes,res): lines.append(f"python3 {' '.join(m)}: rc={r} stdout_sha256={hashlib.sha256(o).hexdigest()} stderr_bytes={len(e)}")
ok=len({o for o,_,_ in res})==1 and all(r==0 and not e for _,e,r in res) and n==0 and not fl
lines.append('PARITY '+('PASS' if ok else 'FAIL'));open(os.path.join(here,'R4.txt'),'w').write('\n'.join(lines)+'\n\n'+res[0][0].decode()+res[0][1].decode())
print('\n'.join(lines));print(res[0][0].decode());sys.exit(not ok)
