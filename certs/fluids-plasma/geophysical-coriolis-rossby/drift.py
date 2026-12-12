"""Replay one pressure field in exact arithmetic and two binary formats."""

import struct
from fractions import Fraction as Q


def nearest(x, bits):
    """Round a rational to a normal binary number, ties to even."""
    x = Q(x)
    if not x:
        return x
    e = abs(x.numerator).bit_length() - x.denominator.bit_length()
    if abs(x) < Q(2)**e:
        e -= 1
    if not -100 <= e <= 100:
        raise ValueError("witness left the common normal exponent range")
    spacing = Q(2)**(e + 1 - bits)
    return round(x/spacing)*spacing


def evaluate(pressure, coriolis, cast):
    def add(a, b):
        return cast(a+b)

    def sub(a, b):
        return cast(a-b)

    def mul(a, b):
        return cast(a*b)

    def dx(a, i):
        return cast(sub(a[i//4*4 + (i+1)%4], a[i//4*4 + (i-1)%4])/2)

    def dy(a, i):
        return cast(sub(a[(i+4)%16], a[(i-4)%16])/2)

    def lap(a, i):
        horizontal = add(a[i//4*4 + (i+1)%4], a[i//4*4 + (i-1)%4])
        vertical = add(a[(i+4)%16], a[(i-4)%16])
        return sub(add(horizontal, vertical), mul(4, a[i]))

    def dot(a, b):
        total = cast(0)
        for x, y in zip(a, b, strict=True):
            total = add(total, mul(x, y))
        return total

    indices = range(16)
    f = cast(coriolis)
    p = list(map(cast, pressure))
    a = [cast(x/f) for x in p]
    b = [lap(a, i) for i in indices]
    u = [-dy(a, i) for i in indices]
    v = [dx(a, i) for i in indices]
    work, balance, divergence = [], [], []
    for i in indices:
        fx, fy = mul(-f, v[i]), mul(f, u[i])
        work.append(add(mul(u[i], fx), mul(v[i], fy)))
        balance.extend((add(fx, dx(p, i)), add(fy, dy(p, i))))
        divergence.append(add(dx(u, i), dy(v, i)))

    def flux(s, t):
        sy = [mul(s[i], dy(t, i)) for i in indices]
        sx = [mul(s[i], dx(t, i)) for i in indices]
        return [sub(dx(sy, i), dy(sx, i)) for i in indices]

    px, swapped = flux(a, b), flux(b, a)
    ja = []
    for i in indices:
        pp = sub(mul(v[i], dy(b, i)), mul(-u[i], dx(b, i)))
        ja.append(cast(sub(add(pp, px[i]), swapped[i])/3))
    return (max(map(abs, balance)), max(map(abs, work)), max(map(abs, divergence)),
            dot(a, ja), dot(b, ja))


def main():
    pressure = [i*i % 11 for i in range(16)]
    exact = evaluate(pressure, 7, Q)
    if exact != (0,)*5:
        raise ValueError(f"nonzero rational residual {exact}")
    expected = {
        24: (Q(1, 2**22), Q(1, 2**24), Q(1, 2**25), Q(-17, 2**31), Q(-1949, 2**33)),
        53: (Q(1, 2**50), Q(1, 2**51), Q(1, 2**54), Q(-3, 2**59), Q(-11, 2**56)),
    }
    for bits, fmt in ((24, "!f"), (53, "!d")):
        codec = struct.Struct(fmt)

        def convert(x):
            return codec.unpack(codec.pack(x))[0]

        # Compare every rounded intermediate to rational nearest-even arithmetic.
        reference = []

        def record(x):
            value = nearest(x, bits)
            reference.append(value)
            return value

        model = evaluate(pressure, 7, record)
        stream = iter(reference)

        def replay(x):
            value = convert(x)
            if next(stream) != value:
                raise ValueError("binary rounding mismatch")
            return value

        actual = evaluate(pressure, 7, replay)
        if next(stream, None) is not None or model != actual or actual != expected[bits]:
            raise ValueError(f"witness mismatch {actual}")
        print(f"binary{codec.size*8} operations={len(reference)} "
              f"energy={model[3]} enstrophy={model[4]} exact=0")


if __name__ == "__main__":
    main()
