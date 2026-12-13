"""Write the canonical rational certificates into a specified directory."""

import subprocess
import sys
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from json import dumps
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory


def lattices():
    # Squared speed indexes the weight table. Omitted shells have zero weight.
    for name, dim, table in (
        ("D1Q3", 1, [Q(2, 3), Q(1, 6)]),
        ("D2Q9", 2, [Q(4, 9), Q(1, 9), Q(1, 36)]),
        ("D3Q19", 3, [Q(1, 3), Q(1, 18), Q(1, 36)]),
        ("D2Q5", 2, [Q(1, 3), Q(1, 6)]),
    ):
        velocities = [(0,) * dim]
        weights = [table[0]]
        for c in product((-1, 0, 1), repeat=dim):
            shell = sum(x * x for x in c)
            if 0 < shell < len(table):
                velocities.append(c)
                weights.append(table[shell])
        yield name, velocities, weights


def tensor(velocities, populations, rank):
    dim = len(velocities[0])
    return [
        sum(f * prod(c[a] for a in axes) for c, f in zip(velocities, populations))
        for axes in product(range(dim), repeat=rank)
    ]


def quadrature():
    for name, velocities, weights in lattices():
        yield [name, velocities, weights,
               [tensor(velocities, weights, rank) for rank in range(5)]]


def equilibria():
    for name, velocities, weights in lattices():
        if name == "D2Q5":
            continue
        dim = len(velocities[0])
        # This perturbation preserves density and every momentum component.
        seed = [-2 if not any(c) else int(not any(c[1:])) for c in velocities]
        for rho in (Q(1, 3), Q(1), Q(7, 4)):
            for t in product(range(-3, 4), repeat=dim):
                # t = 3u clears denominators in the quadratic polynomial.
                norm = sum(x * x for x in t)
                eq = []
                for c, w in zip(velocities, weights):
                    v = sum(x * y for x, y in zip(c, t))
                    eq.append(w * rho * Q(6 + 6 * v + 3 * v * v - norm, 6))
                before = [f + rho * s / 1000 for f, s in zip(eq, seed)]
                post = [g + Q(4, 5) * (f - g) for f, g in zip(eq, before)]
                yield [name, rho, [Q(x, 3) for x in t], eq, sum(eq),
                       tensor(velocities, eq, 1), tensor(velocities, eq, 2), post]


def channels():
    # Lexicographically sorted unit axes put opposites at reflected indices.
    # In the reduction the central bin holds a per-direction transverse value.
    for model, size in (("four", 4), ("six", 6), ("reduced", 3)):
        pairs = [(i, size - i - 1) for i in range((size + 1) // 2)]
        for (i, j), (k, ell) in combinations(pairs, 2):
            indices = sorted({i, j, k, ell})
            for values in product((Q(1, 3), Q(1), Q(2)), repeat=len(indices)):
                f = [Q(1)] * size
                for index, value in zip(indices, values):
                    f[index] = value
                a, b = f[i] * f[j], f[k] * f[ell]
                # On [min(a,b),max(a,b)] the derivative of log is 1/x.
                factor = -(b - a) ** 2
                yield [model, [i, j, k, ell], f, a, b,
                       factor / min(a, b), factor / max(a, b)]


def transport():
    times = [Q(n, 32) for n in range(1, 97)] + [Q(499, 1000), Q(501, 1000)]
    for tau, dt in product(times, (Q(1, 5), Q(1), Q(3, 2))):
        multiplier = 1 - 1 / tau
        growth = int(abs(multiplier) > 1) - int(abs(multiplier) < 1)
        yield [tau, dt, multiplier, dt * (tau - Q(1, 2)) / 3, growth]


def gas():
    # Monatomic first Sonine approximation and the single-rate closure.
    for kb, m, mu in product((Q(1, 7), Q(1), Q(3, 2), Q(5)), repeat=3):
        cp = Q(5, 2) * kb / m
        kappa = Q(15, 4) * kb / m * mu
        kappa_bgk = cp * mu
        yield [kb, m, mu, cp, kappa, mu * cp / kappa, kappa_bgk, mu * cp / kappa_bgk]


def knudsen():
    points = [1, 9, 10, 11, 99, 100, 101, 999, 1000, 9999, 10000, 10001, 100000]
    labels = ["continuum", "slip", "transition", "free-molecular"]
    for n, length in product(points, (Q(1, 13), Q(1), Q(20))):
        index = sum(n > bound for bound in (10, 100, 10000))
        kn = Q(n, 1000)
        yield [kn * length, length, kn, labels[index]]


def stress():
    gradients = [[Q(int(i == j)) for i in range(9)] for j in range(9)]
    gradients.extend([Q(i * k % 17 - 8, 7) for i in range(1, 10)] for k in range(10))
    for mu, g in product((Q(1, 5), Q(1), Q(7, 3)), gradients):
        dilation = Q(2, 3) * sum(g[::4])
        pi = [-mu * (g[3 * i + j] + g[3 * j + i] - (dilation if i == j else 0))
              for i, j in product(range(3), repeat=2)]
        yield [mu, g, pi]


def write_certificates(directory):
    directory.mkdir(parents=True, exist_ok=True)
    subprocess.run([sys.executable, "-I", "-B", "-W", "error",
                    str(Path(__file__).with_name("drift.py")), str(directory)], check=True)
    files = ["drift.jsonl"]
    for name, rows in (
        ("channels", channels),
        ("equilibrium", equilibria),
        ("gas", gas),
        ("knudsen", knudsen),
        ("lattice", quadrature),
        ("stress", stress),
        ("transport", transport),
    ):
        filename = name + ".jsonl"
        lines = sorted(dumps(row, separators=(",", ":"), default=str) for row in rows())
        payload = ("\n".join(lines) + "\n").encode("ascii")
        (directory / filename).write_bytes(payload)
        files.append(filename)
    sums = []
    for filename in sorted(files):
        digest = sha256((directory / filename).read_bytes()).hexdigest()
        sums.append(f"{digest}  {filename}\n")
    (directory / "SHA256SUMS").write_bytes("".join(sums).encode("ascii"))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--check", action="store_true", help="compare without writing to directory")
    args = parser.parse_args()
    if args.check:
        with TemporaryDirectory() as tmp:
            target = Path(tmp)
            write_certificates(target)
            for item in target.iterdir():
                if item.read_bytes() != (args.directory/item.name).read_bytes():
                    raise SystemExit(f"reproduction failed for {item.name}")
            if {p.name for p in target.iterdir()} != {p.name for p in args.directory.iterdir()}:
                raise SystemExit("unexpected file in data directory")
    else:
        write_certificates(args.directory)
