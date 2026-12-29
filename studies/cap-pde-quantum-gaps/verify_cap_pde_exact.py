"""Full infinite-dimensional equilibrium and Lyapunov/SOS replay."""
import os
from fractions import Fraction as Q
from pathlib import Path
import sys

os.environ['CUDA_VISIBLE_DEVICES']=''
sys.path.insert(0,str(Path(__file__).resolve().parent))
import kolmogorov
import pde_1d
import sh_matched
from replay import ROOT, run

def verify(mutations=False):
    files={p.stem for p in (ROOT/'certificates'/'pde').glob('*.json')}
    if files != set(pde_1d.SEEDS) | {'lorenz63','lorenz96','dlm','ns'}:
        raise ValueError('PDE certificate inventory')
    rows = pde_1d.verify(mutations) + sh_matched.verify(mutations) + kolmogorov.verify(mutations)
    # Audit the stronger Lean hypothesis separately from both radii tests.
    by_case={}
    for row in rows:
        by_case.setdefault(row['case'],{})[row['quantity']]=Q(row['value'])
    balls=[v for v in by_case.values() if 'r' in v]
    if len(balls)!=len(files)-2 or any(v['Z2']*v['r']**2>v['Y0'] for v in balls):
        raise ValueError('small-radius margin')
    return rows

if __name__=='__main__':
    run('PDE and SOS',verify)
