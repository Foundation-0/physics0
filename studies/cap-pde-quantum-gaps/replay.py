"""Small common CLI for isolated, offline certificate replay."""
import argparse
from contextlib import redirect_stdout
import csv
from fractions import Fraction
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
FIELDS = ('kind','case','quantity','value')

def run(family, verify):
    parser = argparse.ArgumentParser(description=family+' exact rational verification')
    parser.add_argument('--mutations',action='store_true',help='also run rejection tests')
    args = parser.parse_args()
    with redirect_stdout(sys.stderr):
        rows = verify(args.mutations)
    out = csv.DictWriter(sys.stdout,fieldnames=FIELDS,lineterminator='\n')
    out.writeheader()
    seen=set()
    for row in rows:
        key = tuple(row[field] for field in FIELDS[:-1])
        if key in seen or any(not isinstance(row[k],str) or not row[k] for k in FIELDS):
            raise ValueError(f'duplicate or invalid result {key}')
        if str(Fraction(row['value'])) != row['value']:
            raise ValueError(f'not a reduced rational {key}')
        seen.add(key)
        out.writerow(row)
    if not seen:
        raise ValueError('empty result')
    print(f'PASS {family}, {len(rows)} exact quantities',file=sys.stderr)
