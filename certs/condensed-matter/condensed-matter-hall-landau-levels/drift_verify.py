"""Replay separate binary32 roundings using only integers and rational numbers."""

import json
from fractions import Fraction as F
from pathlib import Path

TABLE = Path(__file__).resolve().parent / "data" / "drift.jsonl"
FIELDS = ("a", "b", "a32", "b32", "det32", "x32", "y32", "dot32", "prod32")
HALL = (1, F(1, 3), F(2, 5), F(2, 3), F(3, 7), F(7, 3), F(5, 2), 3, 5, 7, 11, 13)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def decode(word):
    """The witness grid contains only normal, finite, nonzero numbers."""
    require(type(word) is int and 0 <= word < 2**32, "invalid binary32 word")
    exponent = (word >> 23) & 255
    require(0 < exponent < 255, "expected a finite normal")
    significand = (1 << 23) + (word & 0x7fffff)
    sign = -1 if word >> 31 else 1
    return sign * significand * F(2) ** (exponent - 127 - 23)


def rn(value):
    """Round to the closest multiple of one unit in the last place, ties to even."""
    magnitude = abs(value)
    e = magnitude.numerator.bit_length() - magnitude.denominator.bit_length()
    if magnitude < F(2) ** e:
        e -= 1
    require(-126 <= e <= 127, "outside the normal input range")
    unit = F(2) ** (e - 23)
    floor, remainder = divmod(magnitude, unit)
    if 2 * remainder > unit or (2 * remainder == unit and floor % 2):
        floor += 1
    require(floor * unit < 2**128, "overflow")
    return (-floor if value < 0 else floor) * unit


def squared_norm(a, b):
    return rn(rn(a * a) + rn(b * b))


def verify(row, a, b):
    require(tuple(row) == FIELDS, "unexpected field names or order")
    require((row["a"], row["b"]) == (str(a), str(b)), "unexpected conductivities")
    exact = a * a + b * b
    x0, y0 = a / exact, -b / exact
    require(a * x0 - b * y0 == 1 and a * y0 + b * x0 == 0, "exact inverse")
    require(exact * (x0 * x0 + y0 * y0) == 1, "exact determinant")

    u, v, d, x, y, dot, product = (decode(row[name]) for name in FIELDS[2:])
    require(u == rn(a) and v == rn(b), "input rounding")
    require(d == squared_norm(u, v), "rounded determinant")
    require(x == rn(u / d) and y == rn(-v / d), "rounded inverse")
    require(dot == rn(rn(u * x) - rn(v * y)), "rounded diagonal")
    require(product == rn(d * squared_norm(x, y)), "rounded determinant product")

    # Evaluate the stored entries as rationals, without another rounding.
    require(u * x - v * y != 1, "expected drift in stored diagonal")
    require((u * u + v * v) * (x * x + y * y) != 1, "expected determinant drift")
    absorbed = d == rn(v * v)
    if a == F(1, 100000) and b == 1:
        require(0 < rn(u * u) < F(1, 2**24), "half-ulp bound")
        require(rn(1 + rn(a * a)) == 1, "lost decimal square")
        require(u == F(2748779, 2**38) and x == u and y == -1, "stored example")
        require(d == dot == product == 1, "hidden drift example")
    if a == F(1, 100000) and b == F(1, 3):
        require(absorbed and dot == product == 1 - F(1, 2**24), "visible drift example")
    return absorbed, dot != 1, product != 1


def mutations(row, a, b):
    for name, value in row.items():
        fault = row.copy()
        fault[name] = value ^ 1 if type(value) is int else "-" + value
        try:
            verify(fault, a, b)
        except ValueError:
            continue
        raise ValueError(f"accepted drift mutation in {name}")
    return len(row)


def main():
    half = F(1, 2**24)
    require(rn(1 + half) == 1 and rn(1 + 3 * half) == 1 + 4 * half, "even ties")
    require(rn(1 - half / 2) == 1 and rn(-1 - half) == -1, "boundary ties")
    grid = [(F(1, 10**k), F(b)) for k in range(3, 10) for b in HALL]
    lines = TABLE.read_bytes().splitlines(keepends=True)
    require(len(lines) == len(grid), "incomplete or extended drift table")
    absorbed = diagonals = products = rejected = 0
    for line, (a, b) in zip(lines, grid):
        row = json.loads(line)
        canonical = json.dumps(row, separators=(",", ":")).encode("ascii") + b"\n"
        require(line == canonical, "noncanonical drift row")
        lost, diagonal, product = verify(row, a, b)
        absorbed += lost
        diagonals += diagonal
        products += product
        rejected += mutations(row, a, b)
    require((absorbed, diagonals, products) == (72, 18, 73), "unexpected drift counts")
    print(f"binary32 rows={len(grid)} absorbed={absorbed} nonunit_dot={diagonals} "
          f"nonunit_product={products} mutations_rejected={rejected}")


if __name__ == "__main__":
    main()
