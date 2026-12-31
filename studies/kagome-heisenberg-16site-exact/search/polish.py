"""Floating proposal only. Refine the entropy dual for the uncontracted (unscaled) partial trace inequality."""

import sys, pickle, resource, os

sys.path.insert(0, ".work")
if os.environ.get("CUDA_VISIBLE_DEVICES") != "":
    raise RuntimeError("CPU only")
import seed as s
import numpy as np
from threadpoolctl import threadpool_limits

threadpool_limits(4)
s.SECTORS = {S: s.sectors(S) for S in s.paths(s.N).dim}


def fetch(fn):
    with open(".work/" + fn + ".pkl", "rb") as f:
        return pickle.load(f)


def save(x, fn):
    with open(".work/" + fn + ".pkl", "wb") as f:
        pickle.dump(x, f, protocol=5)


def sweep(H, L, cut, diag=False):
    A = {S: [a.copy() for a in b] for S, b in H.items()}
    s.lift(L, A)
    ev, z = s.density(A, 1e-16)
    val = s.log_of(ev, cut)
    raw = {q: (V * val[q]) @ V.T for q, (_, V) in ev.items()}
    if diag:
        lo = -s.TEMP * z
        test = []
        for q, x in L.items():
            w, V = np.linalg.eigh(x)
            t, U = ev[q]
            F = np.exp(-w[:, None] / 2) * (V.T @ U) * np.sqrt(np.maximum(t, 0))
            mu = np.linalg.eigvalsh(F @ F.T)[-1]
            test.append(lo - s.TEMP * np.log(mu))
            if diag == 2:
                s.say("B", q, "spec", w[0], w[-1], t[0], mu)
        s.say(
            "tr",
            lo,
            "raw",
            min(test),
            "sectors",
            " ".join("%.8f" % v for v in test),
            "rss KiB",
            resource.getrusage(0).ru_maxrss,
        )
    else:
        s.say("tr", -s.TEMP * z)
    return raw


if __name__ == "__main__":
    H, X = fetch("H")
    L = fetch("L")
    last = None
    for i in range(68):
        raw = sweep(H, L, 1e-6, 2 if i in [0, 27, 67] else i % 4 == 3)
        if i % 4 == 3 or i == 0:
            save(L, "trial")
        step, mom = (3.35, 0.78) if i < 36 else (2.95, 0.56) if i < 48 else (1.0, 0.0)
        L, last = (
            {
                q: x + step * (raw[q] - x) + (mom * (x - last[q]) if last else 0)
                for q, x in L.items()
            },
            L,
        )
    save(last, "final")
