"""Compare packed primitives against scalar Python integers without any search code."""

import importlib.util
from pathlib import Path

p = Path(__file__).with_name("verify_kagome_exact.py")
spec = importlib.util.spec_from_file_location("verify", p)
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)


def check(ok):
    if not ok:
        raise RuntimeError("scalar reference disagreement")


def test_rows():
    for n in (1, 2, 3, 5, 7, 8, 31, 160, 161, 259):
        a = [
            [((7 * i - 109 * j) ** 7) % 2**104 - 2**103 for j in range(n)]
            for i in range(n)
        ]
        b = [v.pack(row) for row in a]
        check([v.unpack(x, n) for x in v.transpose(b)] == list(map(list, zip(*a))))
        for q in (1, 27, 48, 57, 69):
            sh = v.shifter(n, q)
            check(all(v.unpack(sh(x), n) == [y >> q for y in r] for r, x in zip(a, b)))
        check(
            [
                v.unpack(x, n)
                for x in v.complete([v.pack(row[: i + 1]) for i, row in enumerate(a)])
            ]
            == [[a[max(i, j)][min(i, j)] for j in range(n)] for i in range(n)]
        )
    print("Signed lanes, floor, transpose and completion agree")


def test_grams():
    for n in (7, 163):
        u = [
            [
                (123456789 * (17 * i - 45 * j + 1) ** 5) % (2 * v.VU) - v.VU
                for j in range(n)
            ]
            for i in range(n)
        ]
        g = [-i * 64 * v.GU // (n - 1) for i in range(n)]
        e = list(map(v.scalar, g))
        for h, M in enumerate(v.grams(u, g)):
            for i, row in enumerate(M):
                for j, y in enumerate(v.unpack(row, n)[: i + 1]):
                    a, b = u[i], u[j]
                    if h == 0:
                        z = sum(x * w for x, w in zip(a, b)) >> 42
                    if h == 1:
                        z = sum(x * ((t * w) >> 24) for x, t, w in zip(a, g, b)) >> 58
                    if h == 2:
                        z = sum(x * ((t * w) >> 47) for x, t, w in zip(a, e, b)) >> 47
                    check(z == y)
    print("Three triangular products agree, including the stripe boundary")


if __name__ == "__main__":
    test_rows()
    test_grams()
    print("PASS")
