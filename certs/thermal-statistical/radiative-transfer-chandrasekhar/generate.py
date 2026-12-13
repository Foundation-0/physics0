"""Construct deterministic witnesses. No verifier imports this file."""

import argparse
import hashlib
import json
import struct
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def solve(matrix, rhs):
    """Gauss-Jordan elimination over Q, including row interchange."""
    rows = [row + [value] for row, value in zip(matrix, rhs)]
    for i in range(len(rows)):
        pivot = next(k for k in range(i, len(rows)) if rows[k][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [v / rows[i][i] for v in rows[i]]
        for k, row in enumerate(rows):
            if i != k and row[i]:
                rows[k] = [x - row[i] * y for x, y in zip(row, rows[i])]
    return [row[-1] for row in rows]


def box(g, eps, eb, kind="enclosure"):
    n = len(g)
    area = list(map(sum, g))
    view = [[x / a for x in row] for row, a in zip(g, area)]
    if kind == "reciprocity":
        view[0][1:] = [Q(3, 4), Q(1, 4)]
    if kind == "summation":
        view[0][1] = view[1][0] = Q(1, 4)
    m = [[Q(i == k) - (1 - eps[i]) * f for k, f in enumerate(row)]
         for i, row in enumerate(view)]
    j = solve(m, [e * b for e, b in zip(eps, eb)])
    q = [a * e * (b - x) / (1 - e) if e < 1 else
         a * (x - sum(f * y for f, y in zip(row, j)))
         for a, e, b, x, row in zip(area, eps, eb, j, view)]
    margin = min(map(sum, m))
    return dict(kind=kind, area=area, eps=eps, eb=eb, view=view, j=j, q=q,
                margin=margin, net=sum(q))


def enclosures():
    triangle = [[Q(i != j, 2) for j in range(3)] for i in range(3)]
    yield box(triangle, [Q(1, 100000)] * 3, [Q(1), Q(20), Q(900)])
    for n in range(3, 9):
        for k in range(12):
            # Symmetric exchange areas. Include concave and zero-self-view walls.
            g = [[Q(0) if i == j and k % 2 == 0 else
                  Q(1 + (7 * (i+j) + 3*i*j + k) % 17, 2 + (i+j+k) % 5)
                  for j in range(n)] for i in range(n)]
            eps = [Q(1 + (3*i + k) % 11, 11) for i in range(n)]
            if k == 0:
                eb = [Q(0)] * n
            elif k == 1:
                eb = [Q(100, 7)] * n
            else:
                eb = [Q((57*i + k**2) % 251 + 1, 1 + (i+k) % 6) for i in range(n)]
                if k % 3 == 0:
                    eb[0] = Q(0)
            yield box(g, eps, eb)
    for kind in ("reciprocity", "summation"):
        yield box(triangle, [Q(1, 2)] * 3, list(map(Q, (1, 2, 4))), kind)


def scatter(mu, widths, left, right):
    """Eliminate the rays, then solve the coupled source fixed point."""
    if len(mu) == 1:
        w = [Q(1)]
    else:
        a, b = (x*x for x in mu)
        p = (b - Q(1, 3)) / (b - a)
        w = [p, 1-p]
    n = len(widths)

    def sweep(source):
        plus, minus = [left], [right]
        for i, dt in enumerate(widths):
            plus.append([(a*x + dt*source[i]) / (a+dt) for x, a in zip(plus[-1], mu)])
        for i in reversed(range(n)):
            dt = widths[i]
            minus.append([(a*x + dt*source[i]) / (a+dt) for x, a in zip(minus[-1], mu)])
        minus.reverse()
        mean = [sum(p*(x+y) for p, x, y in zip(w, u, v)) / 2
                for u, v in zip(plus[1:], minus[:-1])]
        return mean, plus, minus

    rhs = sweep([Q(0)] * n)[0]
    cols = [sweep([Q(i == j) for i in range(n)])[0] for j in range(n)]
    matrix = [[Q(i == j) - cols[j][i] + rhs[i] for j in range(n)] for i in range(n)]
    source = solve(matrix, rhs)
    _, plus, minus = sweep(source)
    flux = sum(p*a*(x-y) for p, a, x, y in zip(w, mu, left, minus[0])) / 2
    return dict(kind="scatter", mu=mu, w=w, dt=widths, plus=plus, minus=minus,
                source=source, flux=flux)


def transport():
    for nodes in ((Q(1, 2),), (Q(2, 3),), (Q(1, 3), Q(4, 5)), (Q(1, 4), Q(3, 4))):
        for k in range(6):
            widths = [Q(1 + (7*i+k) % 13, 3+i) for i in range(3+k)]
            hot = [Q(5+i, 2) for i in range(len(nodes))]
            cold = [Q(k % 2, 3)] * len(nodes)
            if k == 0:
                hot = cold = [Q(7, 4)] * len(nodes)
            if k % 2:
                hot, cold = cold, hot
            yield scatter(list(nodes), widths, hot, cold)

    # Gauss S2 with the square root eliminated. Set J on the entrance
    # face, and use the integrated first moment to obtain the other faces.
    for k in range(-4, 5):
        widths = [Q(i+1, 7) for i in range(3+abs(k))]
        h = Q(k, 40)
        mean = [Q(3) - 3*h*sum(widths[:i]) for i in range(len(widths)+1)]
        yield dict(kind="gauss2", dt=widths, mean=mean, flux=[h]*len(mean),
                   second=[x/3 for x in mean])

    for mu in [Q(1, 4), Q(1, 3), Q(1, 2), Q(3, 4), Q(9, 10)]:
        for ratio in [Q(1, 4), Q(1), Q(1999, 1000), Q(2), Q(2001, 1000), Q(3), Q(100)]:
            dt = ratio * mu
            for s in [Q(0), Q(1, 5), Q(1)]:
                x = Q(1)
                yield dict(kind="cell", mu=mu, dt=dt, incoming=x, source=s,
                           dd=x+(s-x)*2*dt/(2*mu+dt), step=x+(s-x)*dt/(mu+dt))
        for k in range(2, 9):
            if k == 8:
                widths = [mu * t for t in (Q(1, 4), Q(7, 4), 3, 8, 16)]
            else:
                widths = [mu * Q(2*i+1, k*k) for i in range(k)]
            vals = [Q(k+1, 3)]
            for dt in widths:
                vals.append(vals[-1] / (1 + dt/mu))
            yield dict(kind="beer", mu=mu, dt=widths, intensity=vals, terms=14)


def rounding(case, bits):
    """Ordinary floating solve with a format conversion after each operation."""
    fmt = ">f" if bits == 32 else ">d"

    def cast(x):
        return struct.unpack(fmt, struct.pack(fmt, float(x)))[0]

    def encode(x):
        return struct.pack(fmt, x).hex()

    eps = cast(case["eps"][0])
    rho = cast(1-eps)
    eb = list(map(cast, case["eb"]))
    m = [[cast((i == j) - cast(rho*cast(f))) for j, f in enumerate(row)]
         + [cast(eps*eb[i])] for i, row in enumerate(case["view"])]
    for k in range(3):
        for i in range(k+1, 3):
            factor = cast(m[i][k] / m[k][k])
            for j in range(k, 4):
                m[i][j] = cast(m[i][j] - cast(factor*m[k][j]))
    x = [0.0] * 3
    for i in reversed(range(3)):
        value = m[i][-1]
        for j in range(i+1, 3):
            value = cast(value - cast(m[i][j]*x[j]))
        x[i] = cast(value / m[i][i])
    q = [cast(cast(eps/rho) * cast(b-y)) for b, y in zip(eb, x)]
    g = [cast(cast(x[(i+1) % 3] + x[(i+2) % 3]) * 0.5) for i in range(3)]
    exchange = [cast(y-z) for y, z in zip(x, g)]

    def net(values):
        return encode(cast(cast(values[0]+values[1])+values[2]))

    return dict(bits=bits, j=list(map(encode, x)), q=list(map(encode, q)),
                net=net(q), exchange_net=net(exchange))


def produce():
    cases = list(enclosures())
    groups = {"enclosures": cases, "rounding": [rounding(cases[0], b) for b in (32, 64)],
              "transport": list(transport())}
    files = {}
    for name, rows in groups.items():
        payload = "".join(json.dumps(row, default=str, sort_keys=True,
                                     separators=(",", ":")) + "\n" for row in rows)
        files[f"data/{name}.jsonl"] = payload.encode("ascii")
    files["SHA256SUMS"] = "".join(
        f"{hashlib.sha256(data).hexdigest()}  {path}\n" for path, data in files.items()
    ).encode("ascii")
    return files


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace data and checksums")
    args = parser.parse_args()
    for relative, content in produce().items():
        target = ROOT / relative
        if args.write:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(content)
        elif target.read_bytes() != content:
            raise SystemExit(f"regeneration mismatch in {relative}")
    print("Generated data and hashes written" if args.write else "Byte regeneration PASS")
