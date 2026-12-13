"""Generate measured roundoff witnesses with binary floating-point arithmetic."""

import struct
from fractions import Fraction


def machine(bits):
    codec = struct.Struct(">f" if bits == 32 else ">d")

    def rounded(x):
        return codec.unpack(codec.pack(float(x)))[0]

    def encoded(x):
        return codec.pack(x).hex()

    return rounded, encoded


def channel(bits, depth, gradient, viscosity, n):
    rnd, encode = machine(bits)
    height = Fraction(1, depth)
    h = rnd(height / n)
    a = rnd(gradient / (2 * viscosity))
    volume = strain = 0.0
    for k in range(n + 1):
        y = rnd(k * h)
        speed = rnd(rnd(a * y) * rnd(float(height) - y))
        slope = rnd(a * rnd(float(height) - 2 * y))
        factor = 1 if k in (0, n) else 4 if k % 2 else 2
        volume = rnd(volume + rnd(factor * speed))
        strain = rnd(strain + rnd(factor * rnd(slope * slope)))
    step = rnd(h / 3)
    work = rnd(gradient * rnd(volume * step))
    heat = rnd(viscosity * rnd(strain * step))
    return {
        "case": "channel", "bits": bits, "height": str(height),
        "G": gradient, "mu": viscosity, "intervals": n,
        "exact_work": str(gradient ** 2 * height ** 3 / (12 * viscosity)),
        "exact_residual": "0", "work": encode(work), "heat": encode(heat),
        "residual": encode(rnd(work - heat)),
    }


def projection(bits, nx, ny, ax, ay):
    rnd, encode = machine(bits)

    def stream(i, j):
        i, j = i % nx, j % ny
        return Fraction(1 + 3 * i - 2 * j + i * j, 7)

    def pressure(i, j):
        i, j = i % nx, j % ny
        return Fraction(4 * i * i - (j + 1) * i + 2 * j * j, 13)

    u, v = {}, {}
    norm = Fraction()
    for j in range(ny):
        for i in range(nx):
            sx = ay * (stream(i, j + 1) - stream(i, j))
            sy = ax * (stream(i, j) - stream(i + 1, j))
            norm += sx ** 2 + sy ** 2
            p, left, down = pressure(i, j), pressure(i - 1, j), pressure(i, j - 1)
            wx, wy = sx + ax * (p - left), sy + ay * (p - down)
            u[i, j] = rnd(rnd(wx) - rnd(ax * rnd(rnd(p) - rnd(left))))
            v[i, j] = rnd(rnd(wy) - rnd(ay * rnd(rnd(p) - rnd(down))))

    drift = []
    for j in range(ny):
        for i in range(nx):
            du = rnd(u[(i + 1) % nx, j] - u[i, j])
            dv = rnd(v[i, (j + 1) % ny] - v[i, j])
            drift.append(encode(rnd(rnd(ax * du) + rnd(ay * dv))))
    return {
        "case": "projection", "bits": bits, "grid": [nx, ny],
        "inverse_spacing": [ax, ay], "exact_norm_squared": str(norm),
        "exact_divergence": "0", "divergence": drift,
    }


def rows():
    for bits in (32, 64):
        yield channel(bits, 4096, 5, 7, 16)
        yield channel(bits, 65536, 9, 5, 64)
        yield projection(bits, 4, 3, 4096, 1)
        yield projection(bits, 3, 5, 1, 65536)
