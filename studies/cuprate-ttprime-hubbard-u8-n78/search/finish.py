"""fill the exact claims into the verifier from the certificates (values computed by the verifier engine itself)"""
import importlib.util,gzip,os,sys
from fractions import Fraction
CERTS=[('tm1_5',Fraction(-1,5)),('tm1_4',Fraction(-1,4)),('tp1_5',Fraction(1,5)),('t0',Fraction(0)),('t0_80orbs',Fraction(0))]
exec(open('search/mkver.py').read());s=open('verify_cuprate_ttprime_hubbard.py').read()
sp=importlib.util.spec_from_file_location('v','verify_cuprate_ttprime_hubbard.py');v=importlib.util.module_from_spec(sp);sp.loader.exec_module(v)
L=[]
for n,tp in CERTS:
    f='cert_%s.json.gz'%n
    if not os.path.exists(f): print('missing',f);continue
    B,i=v.Engine().bound(v.parse(gzip.open(f).read()));L.append("    '%s': (Fraction(%d, %d), '%s',\n          Fraction(%d, %d)),"%(n,tp.numerator,tp.denominator,f,B.numerator,B.denominator));print(n,tp,B,v.dec(B,15),os.path.getsize(f))
open('verify_cuprate_ttprime_hubbard.py','w').write(s.replace('#@@CLAIMS@@','\n'.join(L)))
