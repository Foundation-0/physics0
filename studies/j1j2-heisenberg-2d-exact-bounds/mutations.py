"""Target individual validation paths, including arithmetic after updating the file digest."""

from pathlib import Path
import sys
import copy
from tempfile import TemporaryDirectory
from array import array

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import verify_j1j2_exact as v

base = ROOT / "certificate"
c, _ = v.audit(base)
passed = 0


def bad(name, func, expected):
    global passed
    try:
        func()
    except RuntimeError as exc:
        v.need(expected in str(exc), name + " unexpected rejection " + str(exc))
        passed += 1
        print("REJECT", name, "|", exc)
        return
    raise RuntimeError("accepted " + name)


def mutate(name, keys, value, why):
    a = copy.deepcopy(c)
    x = a
    for k in keys[:-1]:
        x = x[k]
    if value is None:
        del x[keys[-1]]
    else:
        x[keys[-1]] = value
    bad(name, lambda: v.semantic(a), why)


mutate("small torus", ["L0"], 5, "lattice sizes")
mutate("wrong cut", ["half_shape", 0], 4, "lattice sizes")
mutate("horizontal drift", ["stencil", 0, 2], 2, "translated bond")
mutate("vertical drift", ["stencil", 3, 3], 3, "translated bond")
mutate("diagonal drift", ["stencil", 4, 2], 0, "translated bond")
mutate("missing diagonal", ["stencil", 5], None, "plaquette size")
mutate("change precision", ["bits", 1], 42, "format")
mutate("drop ring", ["basis", "rings", 0], None, "basis reconstruction")
mutate("wrong ring sign", ["basis", "rings", 0, 2], -1, "basis reconstruction")
mutate(
    "duplicate pair",
    ["basis", "outer", 0],
    c["basis"]["outer"][1],
    "basis reconstruction",
)
mutate("omit sector", ["basis", "sectors", 0], None, "basis reconstruction")
mutate(
    "basis fingerprint", ["basis", "sectors", 3, 2], "1" * 64, "basis reconstruction"
)
mutate("drop D4 record", ["local", "records", "local0"], None, "local block")
mutate("wrong D4 parity", ["local", "records", "local0", "sector", 0], -1, "D4 basis")
for j in (0, 4, 8, 14):
    mutate(
        "local orbit " + str(j),
        ["local", "coeff", j],
        c["local"]["coeff"][j] + 1,
        "translation sums",
    )
mutate(
    "local bound +1", ["local", "shift"], c["local"]["shift"] + 1, "local energy shift"
)
for i, (g, b) in enumerate(c["points"]):
    mutate("claim +1 at " + str(g), ["points", i, 1, 0], b[0] + 1, "claimed bounds")
for j in range(3):
    mutate("alter slope " + str(j), ["chords", j, 2, 0], 0, "chord coefficients")
for name in v.core.CASES:
    tag = next(iter(c["records"][name]))
    mutate("drop " + name, ["records", name, tag], None, "block coverage")
    mutate(
        "energy +1 " + name, ["cases", name, 1], v.core.CASES[name][1] + 1, "targets"
    )
    mutate("size " + name, ["records", name, tag, "n"], 0, "block dimensions")

# Rehash the manipulated factor to reach the pivot and Gram tests.
with TemporaryDirectory(dir=ROOT) as tmp:
    p = Path(tmp)
    v.core.base = p
    records = c["records"]["half"]
    tag = next(k for k, x in records.items() if x["n"] == 2)
    raw = (base / (tag + ".bin")).read_bytes()
    for label, idx, f, msg in [
        ("sign", 0, lambda x: -x, "nonpositive pivot"),
        ("zero", 2, lambda x: 0, "nonpositive pivot"),
        ("off diagonal", 1, lambda x: x + 1, "exact Gram identity"),
        ("pivot increment", 0, lambda x: x + 1, "exact Gram identity"),
        ("trace overrun", 2, lambda x: 1 << 55, "Gram trace"),
    ]:
        a = array("q")
        a.frombytes(raw)
        a[idx] = f(a[idx])
        data = a.tobytes()
        (p / (tag + ".bin")).write_bytes(data)
        v.core.records = {tag: dict(records[tag], sha256=v.hashhex(data))}
        bad("rehashed " + label, lambda: v.core.gram_job(tag), msg)
    for label, data in [("truncated", raw[:-1]), ("trailing", raw + b"x")]:
        (p / (tag + ".bin")).write_bytes(data)
        v.core.records = {tag: dict(records[tag], sha256=v.hashhex(data))}
        bad(label + " block", lambda: v.core.gram_job(tag), "triangle byte count")
    v.core.records = {tag: dict(records[tag], sha256="0" * 64)}
    bad("factor digest", lambda: v.core.gram_job(tag), "factor digest")
    (p / (tag + ".bin")).unlink()
    for file in v.inventory(c):
        (p / file).symlink_to(base / file)
    (p / "meta.json").write_bytes((base / "meta.json").read_bytes())
    sums = (base / "CERTIFICATE_SHA256SUMS").read_bytes()
    (p / "CERTIFICATE_SHA256SUMS").write_bytes(
        sums.replace(v.hashhex((p / "meta.json").read_bytes()).encode(), b"0" * 64)
    )
    bad("corrupt meta.json hash", lambda: v.audit(p), "manifest")

bad("noninteger JSON", lambda: v.hand.read_json(b"[1.0]"), "non-integer")
bad("boolean JSON", lambda: v.hand.read_json(b"[true]"), "integer or text")
bad("duplicate JSON", lambda: v.hand.read_json(b'{"n":1,"n":1}'), "duplicate")
bs = list(v.hand.spaces(8))
bs[0][1][1] = bs[0][1][0].copy()
bad("nonorthogonal basis", lambda: v.hand.audit_basis(8, 4, bs), "orthogonality")
a = v.hand.read_json((ROOT / "lean_handoff.json").read_bytes())
a["blocks"][0]["L"][0][0] *= -1
bad("handoff negative root", lambda: v.hand.check_handoff(a), "handoff pivot")
a["blocks"][0]["L"][0][0] *= -1
next(b for b in a["blocks"] if len(b["L"]) > 1)["L"][1][0] += 1
bad("handoff LDL entry", lambda: v.hand.check_handoff(a), "handoff LDL")
# A one-dimensional shifted matrix exercises the DD test independent of the manifest.
bad(
    "negative DD slack",
    lambda: v.core.check_local_factor(array("q", [1]).tobytes(), [{0: 0}]),
    "Cholesky residual",
)
print("PASS", passed, "of", passed, "rejected")
