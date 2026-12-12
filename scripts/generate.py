"""Construct deterministic exact certificates. No verifier code is imported."""

import argparse
import json
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"


def square(n, entry):
    return [[Q(entry(i, j)) for j in range(n)] for i in range(n)]


def diagonal(n, value):
    return square(n, lambda i, j: value if i == j else 0)


def multiply(left, right):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*right)]
            for row in left]


def rank_one(n, scale, v):
    """Return scale*I + vv' and its inverse by the rank-one update formula."""
    denom = scale + sum(x * x for x in v)
    matrix = square(n, lambda i, j: scale * (i == j) + v[i] * v[j])
    inverse = square(n, lambda i, j: ((i == j) - v[i] * v[j] / denom) / scale)
    return matrix, inverse


def moment_row(kind, gamma, theta, omega, K, B, A, D, S, H, t):
    n = len(A)
    m = [Q((-1) ** (i + t) * (i + 2), t + 1) for i in range(n)]
    C, _ = rank_one(n, Q(t, 4), m)
    dm = [-sum(x * y for x, y in zip(row, m)) for row in A]
    # Subtract the stationary equation before evolving the covariance.
    flow = multiply(A, square(n, lambda i, j: S[i][j] - C[i][j]))
    dC = square(n, lambda i, j: flow[i][j] + flow[j][i])
    return dict(kind=kind, gamma=gamma, theta=theta, omega=omega, K=K, B=B,
                A=A, D=D, S=S, m=m, C=C, dm=dm, dC=dC, H=H)


def ou():
    for t, (drag, amp) in enumerate([(Q(2), Q(1)), (Q(3, 2), Q(2, 3)),
                                     (Q(4, 5), Q(7, 4))], 1):
        heat = drag * amp ** 2
        for n in range(1, 5):
            B = diagonal(n, amp)
            D = diagonal(n, amp ** 2)
            K = diagonal(n, drag ** 2)
            S = diagonal(n, amp ** 2 / drag)
            zero = diagonal(n, 0)
            yield moment_row("thermal", drag, heat, Q(0), K, B, diagonal(n, drag),
                             D, S, zero, t)
            if n == 2:
                for omega in (Q(t, 3), Q(-2, t)):
                    A = [[drag, -omega], [omega, drag]]
                    H = [[Q(0), omega], [-omega, Q(0)]]
                    yield moment_row("rotation", drag, heat, omega, K, B, A, D, S, H, t)

            v = [Q((-1) ** i * (i + t), t + 2) for i in range(n)]
            K, inv = rank_one(n, Q(t + 1, 2), v)
            A = square(n, lambda i, j: K[i][j] / drag)
            S = square(n, lambda i, j: heat * inv[i][j])
            yield moment_row("gibbs", drag, heat, Q(0), K, B, A, D, S, zero, t)

            # Choose S and an antisymmetric circulation R, then solve AS = D + R.
            S, inv = rank_one(n, Q(1, t), v)
            B = square(n, lambda i, j: Q(t + i + j + 1, t + 3) if i >= j else 0)
            D = multiply(B, list(zip(*B)))
            R = square(n, lambda i, j: Q(i - j, t))
            A = multiply(square(n, lambda i, j: D[i][j] + R[i][j]), inv)
            H = multiply(square(n, lambda i, j: -R[i][j]), inv)
            yield moment_row("general", Q(0), Q(0), Q(0), [], B, A, D, S, H, t)


def discrete():
    times = [(0, 0), (0, -1), (1, 1), (2, 2), (3, -2),
             (7, 8), (16, -17), (31, 31), (64, -64), (256, 127)]
    for alpha in (Q(-3, 4), Q(-1, 2), Q(0), Q(1, 2), Q(2, 3), Q(99, 100)):
        for sigma, m0, scale in [(Q(1), Q(-1), Q(1, 2)), (Q(2, 5), Q(0), Q(1)),
                                 (Q(4, 3), Q(3, 7), Q(2))]:
            s = sigma ** 2 / (1 - alpha ** 2)
            v0 = scale * s
            for n, k in times:
                m, v, corr = m0, v0, s
                for _ in range(n):
                    m, v = alpha * m, alpha * alpha * v + sigma * sigma
                for _ in range(abs(k)):
                    corr *= alpha
                yield dict(alpha=alpha, sigma=sigma, m0=m0, v0=v0, n=n, k=k,
                           m=m, v=v, s=s, corr=corr)


def cycles(W, edges):
    """Merge tree components while preserving each internal rate ratio."""
    label = list(range(len(W)))
    mass = [Q(1)] * len(W)
    for u, v in sorted(edges):
        factor = mass[u] * W[u][v] / (mass[v] * W[v][u])
        if label[u] == label[v]:
            yield [u, v, factor]
        else:
            old = label[v]
            for i in range(len(W)):
                if label[i] == old:
                    mass[i] *= factor
                    label[i] = label[u]


def normalise(entries):
    total = sum(entries)
    return [Q(x, total) for x in entries]


def chains():
    for n in (2, 3, 5, 9):
        yield "path", 1, n, [(i, i + 1) for i in range(n - 1)], []
    for rows, cols in [(2, 2), (2, 3), (3, 3), (3, 4)]:
        edges = [(i, j) for i, j in combinations(range(rows * cols), 2)
                 if j - i == cols or (j - i == 1 and j % cols)]
        yield "grid", rows, cols, edges, []
    yield "ring", 1, 3, [(0, 1), (0, 2), (1, 2)], [0, 1, 2]
    for n, edges in [(4, list(combinations(range(4), 2))),
                     (6, [(0, 1), (0, 2), (1, 2), (2, 3), (3, 4), (3, 5), (4, 5)])]:
        yield "network", 1, n, edges, []
        yield "network", 1, n, edges, [0, 1, 2]


def graph():
    # Set the directed stationary fluxes first. Adding a constant flux around
    # an oriented cycle leaves zero divergence at every node.
    for kind, rows, cols, edges, loop in chains():
        n = rows * cols
        for t in (1, 2):
            pi = normalise([(i + 2) ** t for i in range(n)])
            uniform_ring = kind == "ring" and t == 1
            if uniform_ring:
                pi = [Q(1, 3)] * n
            flux = diagonal(n, 0)
            for i, j in edges:
                c = Q(1, 3) if uniform_ring else Q(t + i + j, n + t + i)
                flux[i][j] = flux[j][i] = c
            route = loop if t == 1 else loop[::-1]
            for i, j in zip(route, route[1:] + route[:1]):
                flux[i][j] += Q(t, 3)
            W = square(n, lambda i, j: flux[i][j] / pi[i])
            J = square(n, lambda i, j: flux[i][j] - flux[j][i])
            lower = sum(2 * J[i][j] ** 2 / (flux[i][j] + flux[j][i]) for i, j in edges)
            basis = list(cycles(W, edges))
            for p in (pi, normalise(range(n, 0, -1))):
                dp = [Q(0)] * n
                for i, j in edges:
                    net = p[i] * W[i][j] - p[j] * W[j][i]
                    dp[i] -= net
                    dp[j] += net
                chi = sum((x - y) ** 2 / y for x, y in zip(p, pi))
                loss = -2 * sum((x / y - 1) * dx for x, y, dx in zip(p, pi, dp))
                yield dict(kind=kind, rows=rows, cols=cols, W=W, pi=pi, p=p,
                           dp=dp, J=J, chi=chi, loss=loss, lower=lower, cycles=basis)


def noise():
    for a, b, gamma, center in product(
            [Q(1), Q(3, 2), Q(2)], [Q(-1, 2), Q(-1, 5), Q(0), Q(1, 3), Q(1)],
            [Q(11), Q(31, 2)], [Q(1, 4), Q(1, 2), Q(2, 3)]):
        correction = (a + b * center) * b / 2
        ito = center - 2 * correction / (gamma + b * b)
        strat = center - correction / (gamma + b * b / 2)
        yield dict(a=a, b=b, gamma=gamma, center=center, ito=ito, strat=strat,
                   correction=correction)


def cfl():
    for n, r, ratio in product([4, 6, 8, 12], [Q(1), Q(3, 2), Q(5, 7)],
                               [Q(1, 3), Q(1, 2), Q(3, 4), Q(1), Q(101, 100), Q(7, 4)]):
        dt = ratio / (2 * r)
        i = (r.numerator + ratio.denominator) % n
        p, q = [Q(0)] * n, [Q(0)] * n
        p[i] = Q(1)
        q[i], q[i - 1], q[(i + 1) % n] = 1 - ratio, ratio / 2, ratio / 2
        yield dict(n=n, r=r, dt=dt, p=p, q=q, factor=1 - 2 * ratio)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare bytes without writing")
    args = parser.parse_args()
    if not args.check:
        DATA.mkdir(exist_ok=True)
    for family in (ou, discrete, graph, noise, cfl):
        path = DATA / (family.__name__ + ".jsonl")
        lines = [json.dumps(row, default=str, sort_keys=True, separators=(",", ":")) + "\n"
                 for row in family()]
        payload = "".join(lines).encode("ascii")
        if args.check:
            if not path.is_file() or path.read_bytes() != payload:
                raise SystemExit(f"missing or stale data/{path.name}")
        else:
            path.write_bytes(payload)
        print(f"{path.name} {len(lines)} records")


if __name__ == "__main__":
    main()
