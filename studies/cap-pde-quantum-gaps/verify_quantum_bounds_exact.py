"""Full Anderson, Knabe and weighted-window replay."""
import os
from pathlib import Path
import sys

os.environ['CUDA_VISIBLE_DEVICES']=''
sys.path.insert(0,str(Path(__file__).resolve().parent))
import energy
import gap
from replay import ROOT, run

def verify(mutations=False):
    files={p.name for p in (ROOT/'certificates'/'quantum').glob('*.json')}
    if any(not k.startswith(('gap','energy')) for k in files):
        raise ValueError('quantum certificate inventory')
    return energy.verify(mutations) + gap.verify(mutations)

if __name__=='__main__':
    run('energy and gaps',verify)
