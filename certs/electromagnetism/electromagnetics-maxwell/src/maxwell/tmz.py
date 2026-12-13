"""Unbounded integer oracle for a periodic TMz step with Courant number 1/2 per axis."""

import hashlib
import struct


def seed(nx, ny, steps, *, monopole=False):
    """Return row-major Hx, Hy, Ez. Each half-step may consume one low bit."""
    if nx < 1 or ny < 1 or steps < 0:
        raise ValueError("invalid grid or step count")
    scale = 4**steps

    def potential(x, y):
        x, y = x % nx, y % ny
        return scale * ((7*x*x + 3*x*y - 5*y) % 23 - 11)

    hx, hy, ez = [], [], []
    for y in range(ny):
        for x in range(nx):
            value = potential(x, y)
            hx.append(value - potential(x, y+1))
            hy.append(potential(x+1, y) - value)
            ez.append(scale * ((x*x - 2*y*y + 5*x*y + 11) % 29 - 14))
    if monopole:
        hx[0] += scale
    return hx, hy, ez


def halves(values):
    result = []
    for value in values:
        if value % 2:
            raise ArithmeticError("outside fixed-point lattice")
        result.append(value // 2)
    return result


def step(nx, ny, state):
    """Compute each field as a separate list, preserving the input time level."""
    x0, y0, e0 = state
    n = nx * ny
    if nx <= 0 or ny <= 0 or any(len(field) != n for field in state):
        raise ValueError("inconsistent field dimensions")
    dx = halves(e0[k] - e0[(k+nx) % n] for k in range(n))
    dy = halves(e0[k+1 if (k+1) % nx else k+1-nx] - e0[k] for k in range(n))
    x1 = [a + b for a, b in zip(x0, dx)]
    y1 = [a + b for a, b in zip(y0, dy)]
    de = halves(y1[k] - y1[k-1 if k % nx else k+nx-1] + x1[k-nx] - x1[k]
                for k in range(n))
    return x1, y1, [a + b for a, b in zip(e0, de)]


def divergence(nx, ny, state):
    x, y, _ = state
    return [x[j*nx + (i+1) % nx] - x[j*nx+i] + y[((j+1) % ny)*nx+i] - y[j*nx+i]
            for j in range(ny) for i in range(nx)]


def digest(fields, code):
    result = hashlib.sha256()
    for field in fields:
        result.update(struct.pack(f"<{len(field)}{code}", *field))
    return result.hexdigest()


def records():
    rows = []
    for nx, ny, steps in ((1, 1, 3), (1, 9, 5), (9, 1, 6), (3, 7, 4), (8, 6, 6),
                          (16, 17, 7), (17, 4, 8), (32, 32, 8), (37, 19, 9),
                          (65, 23, 7), (97, 61, 6)):
        state = seed(nx, ny, steps)
        history = hashlib.sha256()
        for _ in range(steps):
            state = step(nx, ny, state)
            div = divergence(nx, ny, state)
            if any(div):
                raise ArithmeticError("flux discrepancy")
            history.update(bytes.fromhex(digest(state, "i")))
        rows.append(dict(id=f"tmz-{nx}x{ny}", kind="tmz", nx=nx, ny=ny, steps=steps,
                         scale=4**steps, history=history.hexdigest(), div_max=max(map(abs, div))))
    return rows
