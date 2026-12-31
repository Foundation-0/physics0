"""Create the integer witness. All arrays written here are untrusted inputs."""

from polish import fetch, np, s
import sys, resource
import hashlib, json, math
from pathlib import Path

out = Path(sys.argv[1])
out.mkdir(exist_ok=True)
H, X = fetch("H")
L = fetch(sys.argv[2])
b = s.TEMP
Q = 2**48
co = round(Q / (24 * b))
beta = 24 * co / Q
ep = float(sys.argv[3])
shift = math.floor(Q * ep * beta)
claim = (shift - 2**28) * 10**9 // (24 * co)
C = s.SITES


def ids(sites):
    return [C.index(x) for x in sites]


edges = [
    [i, j]
    for i, (x, y) in enumerate(C)
    for j, (u, v) in enumerate(C)
    if i < j and ((u - x, v - y) in s.NEIGHBOURS or (x - u, y - v) in s.NEIGHBOURS)
]
rec = {}
meta = dict(
    sites=C,
    bonds=edges,
    weights=[[1, 12]] * 24,
    cut=15,
    half_turn=[2, 0],
    mirror=ids(map(s.mirror, C)),
    beta24=co,
    shift=shift,
    claim=[claim, 10**9],
    overlaps=[[ids(R), ids(map(h, R))] for R, h in s.OVERLAPS],
    records=rec,
)


def store(key, n, raw):
    (out / (key + ".bin")).write_bytes(raw)
    rec[key] = [n, hashlib.sha256(raw).hexdigest()]


def spectral(key, A):
    w, V = np.linalg.eigh((A + A.T) / 2)
    n = len(w)
    g = np.rint(w * 2**40).astype("<i8")
    v = np.rint(V * 2**45).astype("<i8", order="C")
    raw = g.tobytes() + v.view(np.uint8).reshape(-1, 8)[:, :6].tobytes()
    store(key, n, raw)
    s.say(key, n, "spectrum", w[0], w[-1])
    return w, V


for j, x in enumerate(X):
    for r, z in x.items():
        m = -(z + z.T) / (2 * b)
        store(
            f"X{r}_{j}",
            len(m),
            np.rint(m[np.tril_indices(len(m))] * Q).astype("<i8").tobytes(),
        )
ev = {r: spectral(f"B{r}_0", z) for r, z in L.items()}
s.lift(L, H)
for S, blocks in H.items():
    for k, A in enumerate(blocks):
        A[np.diag_indices(len(A))] += shift / Q
        w, V = spectral(f"C{S}_{k}", A)
        blocks[k] = (V * np.exp(w)) @ V.T
M = s.trace_c(H)
for r, (w, V) in ev.items():
    D = (V * np.exp(w)) @ V.T - (1 + 3 / 2**20) * M[r] - np.eye(len(V)) * 2**-42
    s.say("gap", r, "minimum", np.linalg.eigvalsh(D)[0])
(out / "meta.json").write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n")
s.say("claim", claim, "rss KiB", resource.getrusage(0).ru_maxrss)
