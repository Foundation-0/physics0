"""Regenerate the exact certificate tables or compare them with the checkout."""

import argparse
import hashlib
import json
from fractions import Fraction as Q
from itertools import product
from math import ceil, factorial
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def exponential(x):
    n = 3 * ceil(x) + 40
    term = lower = Q(1)
    for k in range(1, n + 1):
        term *= x / k
        lower += term
    first_omitted = term * x / (n + 1)
    upper = lower + first_omitted / (1 - x / (n + 2))
    return dict(x=x, n=n, lo=lower, hi=upper)


def spectrum():
    grid = {Q(i, 16) for i in range(1, 257)}
    grid.update(Q(1, 10**k) for k in range(1, 17))
    grid.update(map(Q, (24, 48, 90, 128)))
    for x in sorted(grid):
        yield exponential(x)


def peaks():
    for q, left in ((3, 28214393), (5, 49651142)):
        for offset, sign in enumerate((1, -1)):
            yield dict(exponential(Q(left + offset, 10**7)), q=q, sign=sign)


def bernoulli(order):
    """Akiyama–Tanigawa triangle with the generating function's B_1 sign."""
    column = []
    for k in range(order + 1):
        column.append(Q(1, k + 1))
        for j in range(k, 0, -1):
            column[j - 1] = j * (column[j - 1] - column[j])
        yield -column[0] if k == 1 else column[0]


def series(numbers):
    for k, b in enumerate(numbers):
        yield dict(k=k, b=b, coef=b / factorial(k))


def moments(numbers):
    for m in range(1, 16):
        zeta = moment = None
        if m % 2:
            k = (m + 1) // 2
            zeta = (-1)**(k + 1) * numbers[2 * k] * 2**m / factorial(2 * k)
            moment = factorial(m) * zeta
        yield dict(m=m, factorial=factorial(m), zeta=zeta, moment=moment)


def states():
    for i, j, k in product(range(1, 5), range(1, 9), range(1, 9)):
        a, t, v = Q(i, 3), Q(j, 5), Q(k, 7)
        u = a * v * t**4
        p = u / (3 * v)
        s = 4 * u / (3 * t)
        f = u - t * s
        t2 = t * (Q(3, 2) if k % 2 == 0 else Q(2, 3))
        yield dict(a=a, t=t, v=v, u=u, p=p, s=s, f=f, g=f + p * v,
                   cv=4 * u / t, t2=t2, v2=v * (t / t2)**3)


def budgets():
    yield Q(1, 10**60)
    # Straddle perfect cubes so rounding of the cutoff is observable.
    for r in (1, 2, 3, 10, 2**32, 10**60):
        for offset in (-1, 0, 1):
            yield (r**3 + Q(offset, 10**30)) / 3


def ultraviolet():
    for budget in budgets():
        target = 3 * budget
        low, high = 0, 1
        while high**3 < target:
            high *= 2
        while high - low > 1:
            mid = (low + high) // 2
            if mid**3 < target:
                low = mid
            else:
                high = mid
        x = high + 1
        yield dict(budget=budget, x=x, rj=Q(x**3, 3))


def tables():
    numbers = list(bernoulli(16))
    rows = dict(spectrum=spectrum(), peaks=peaks(), series=series(numbers),
                moments=moments(numbers), states=states(), uv=ultraviolet())
    for name in sorted(rows):
        lines = (json.dumps(row, sort_keys=True, separators=(",", ":"), default=str)
                 for row in rows[name])
        yield f"data/{name}.jsonl", "".join(line + "\n" for line in lines).encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="check bytes without writing")
    args = parser.parse_args()
    files = dict(tables())
    manifest = "".join(f"{hashlib.sha256(blob).hexdigest()}  {name}\n"
                       for name, blob in files.items())
    files["SHA256SUMS"] = manifest.encode("ascii")
    directory = ROOT / "data"
    extra = {path for path in directory.glob("*.jsonl")} - {ROOT / name for name in files}
    if extra:
        raise SystemExit("Unexpected data files " + ", ".join(sorted(p.name for p in extra)))
    if not args.check:
        directory.mkdir(exist_ok=True)
    for name, blob in files.items():
        path = ROOT / name
        if args.check:
            if not path.is_file() or path.read_bytes() != blob:
                raise SystemExit(f"Regeneration mismatch in {name}")
        else:
            path.write_bytes(blob)
    print("Regeneration matches" if args.check else "Wrote tables and SHA256SUMS")


if __name__ == "__main__":
    main()
