"""Relaxation values (floating point) at points with independently known energies: they must stay below."""
import sys,io,contextlib;sys.path.insert(0,'search');sys.argv=['t1','s7']
from t1 import *
for U,n,ref,src in((0,7/8,-1.607770,'free band, exact'),(0,1,-1.621139,'free band, exact'),(4,7/8,-1.026,'AFQMC estimate'),(8,1,-0.5247,'AFQMC estimate'),(8,7/8,-0.766,'AFQMC estimate')):
    with contextlib.redirect_stdout(io.StringIO()): v=go(S['s7'](),dens=n,U=U)[0]
    print(f'U={U} n={n}: relaxation {v:.6f}  reference {ref:.6f} ({src})  below reference: {v<ref}',flush=True)
