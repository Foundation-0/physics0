"""Three-mode parity run of the exact verifier."""
import os, subprocess, sys
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MODES = (('-I', '-B'), ('-I', '-O', '-B'), ('-I', '-B', '-W', 'error'))
env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1')
procs = [subprocess.Popen([sys.executable, *m, 'verify_exact.py'], cwd=ROOT, env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE) for m in MODES]
outs = [p.communicate() for p in procs]
lines = ['Python ' + sys.version.split()[0] + '  PYTHONDONTWRITEBYTECODE=1']
for m, p, (o, e) in zip(MODES, procs, outs):
    if p.returncode or e:
        sys.stderr.buffer.write(e); raise SystemExit('mode failed: ' + ' '.join(m))
    lines.append('%-14s rc=0 stderr=0 bytes=%d sha256=%s' % (' '.join(m), len(o), sha256(o).hexdigest()))
if len({o for o, _ in outs}) != 1:
    raise SystemExit('outputs differ')
lines.append('byte parity 3/3 PASS')
(ROOT / 'R4.txt').write_bytes(('\n'.join(lines) + '\n').encode() + outs[0][0])
print('\n'.join(lines))
