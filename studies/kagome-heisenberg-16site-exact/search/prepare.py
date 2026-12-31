"""Decode the reference proposal. Run from the project root with .work/seed.py (see report)."""

import sys, hashlib, resource, pickle, os
from pathlib import Path

sys.path.insert(0, ".work")
if (
    hashlib.sha256(Path(".work/seed.py").read_bytes()).hexdigest()
    != "0d26434ae1b8b5004dc328e19223e6eb4e8802bdbb725f3b2bf0e70b2c07b5fd"
):
    raise RuntimeError("check upstream source")
if os.environ.get("CUDA_VISIBLE_DEVICES") != "":
    raise RuntimeError("CPU only")
import seed as s
import numpy as np
from threadpoolctl import threadpool_limits

threadpool_limits(4)
s.SECTORS = {S: s.sectors(S) for S in s.paths(s.N).dim}
s.say({S: list(map(len, v)) for S, v in s.SECTORS.items()})
X = []
for j, ((R, _), c, d) in enumerate(zip(s.OVERLAPS, s.CLASSES, s.DATA_X)):
    val = s.STEP_X * s.numbers(d)
    X.append(
        {
            r: s.TEMP * x
            for r, x in s.unpack(R, s.classes(R, c, s.BETA_X, 5 + j), True, val).items()
        }
    )
    s.say("X", j, len(val))
H, _ = s.exponent(X, s.TEMP)
s.say("H", resource.getrusage(0).ru_maxrss)
with open(".work/H.pkl", "wb") as f:
    pickle.dump((H, X), f, protocol=5)
start = []
for j, (R, d) in enumerate(zip(s.STARTS, s.DATA_L)):
    cl = s.classes(R, [s.parity(1, s.mirror), s.parity(-1, s.mirror)], s.BETA_L, 20 + j)
    start.append(s.unpack(R, cl, False, s.STEP_L * s.numbers(d)))
A = {
    S: [
        a + sum(b)
        for a, *b in zip(
            H[S], *(s.on_cluster(R, x, S) for R, x in zip(s.STARTS, start))
        )
    ]
    for S in H
}
s.say("starting", resource.getrusage(0).ru_maxrss)
L = s.improve(H, s.TEMP, None, s.SINGLE, s.f32, A)
del A
L = s.improve(H, s.TEMP, L, s.DOUBLE, np.float64)
with open(".work/L.pkl", "wb") as f:
    pickle.dump(L, f, protocol=5)
s.say("rss KiB", resource.getrusage(0).ru_maxrss)
