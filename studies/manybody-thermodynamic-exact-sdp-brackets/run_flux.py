"""Replay the extra finite-system obstruction in the same three modes."""
from hashlib import sha256
from pathlib import Path
import os,sys,subprocess

os.chdir(Path(__file__).resolve().parent)
modes=(('-I','-B'),('-I','-O','-B'),('-I','-B','-W','error'))
results=[subprocess.check_output([sys.executable,*mode,'verify_flux.py']) for mode in modes]
if len(set(results))!=1:raise ValueError('quotient mode mismatch')
Path('flux_receipt.txt').write_bytes(results[0])
print('Three modes passed. SHA-256',sha256(results[0]).hexdigest())
