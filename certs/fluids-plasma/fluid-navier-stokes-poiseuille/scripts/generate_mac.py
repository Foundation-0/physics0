"""Build rational MAC data by solving pressure and saddle-point systems."""

from fractions import Fraction as Q


def solve(matrix, rhs):
    """Triangularize an augmented system and back-substitute over Q."""
    n = len(rhs)
    a = [row + [b] for row, b in zip(matrix, rhs)]
    for j in range(n):
        pivot = next(k for k in range(j, n) if a[k][j])
        a[j], a[pivot] = a[pivot], a[j]
        active = [k for k in range(j + 1, n + 1) if a[j][k]]
        for i in range(j + 1, n):
            if a[i][j]:
                multiplier = a[i][j] / a[j][j]
                for k in active:
                    a[i][k] -= multiplier * a[j][k]
    x = [Q(0)] * n
    for j in reversed(range(n)):
        tail = sum(a[j][k] * x[k] for k in range(j + 1, n) if a[j][k])
        x[j] = (a[j][-1] - tail) / a[j][j]
    return x


def project(edges, count, w):
    """Use one incidence update per face in the pressure normal equations."""
    a = [[Q(0)] * count for _ in range(count)]
    b = [Q(0)] * count
    for (tail, head, h), velocity in zip(edges, w):
        for i, j in ((tail, head), (head, tail)):
            a[i][i] += 1 / h**2
            a[i][j] -= 1 / h**2
        b[tail] -= velocity / h
        b[head] += velocity / h
    p = [Q(0)] + solve([row[1:] for row in a[1:]], b[1:])
    g = [(p[j] - p[i]) / step for i, j, step in edges]
    return p, g, [a - b for a, b in zip(w, g)]


def lid_flow(nx, ny, dx, dy, edges, perturbation):
    """Solve the steady Stokes equations with the first pressure fixed."""
    mu = Q(ny, nx + 1)
    lid = Q((-1)**nx * (ny + 1), nx + 2)
    nf = len(edges)
    size = nf + nx * ny - 1
    system = [[Q(0)] * size for _ in range(size)]
    rhs = [Q(0)] * size
    constant = Q(0)

    # The normal component lies on each wall. The tangential component
    # reaches the prescribed value half a mesh interval beyond its last row.
    for axis, (width, height, base) in enumerate((
        (nx - 1, ny, 0), (nx, ny - 1, (nx - 1) * ny)
    )):
        for j in range(height):
            for i in range(width):
                k = base + width * j + i
                for d, (x, end, stride, step) in enumerate((
                    (i, width, 1, dx), (j, height, width, dy)
                )):
                    for sign in (-1, 1):
                        inside = 0 <= x + sign < end
                        weight = mu / step**2
                        if not inside and d != axis:
                            weight *= 2
                        system[k][k] += weight
                        if inside:
                            system[k][k + sign * stride] -= weight
                        elif axis == 0 and d == 1 and sign == 1:
                            rhs[k] += weight * lid
                            constant += weight * lid**2
    for k, (tail, head, h) in enumerate(edges):
        for cell, sign in ((tail, -1), (head, 1)):
            if cell:
                pos = nf + cell - 1
                system[k][pos] = system[pos][k] = sign / h
    solution = solve(system, rhs)
    velocity = solution[:nf]
    pressure = [Q(0)] + solution[nf:]

    def dissipation(z):
        total = constant
        for i, u in enumerate(z):
            lap = sum(a * b for a, b in zip(system[i], z) if a)
            total += u * (lap - 2 * rhs[i])
        return dx * dy * total

    perturbed = [a + b for a, b in zip(velocity, perturbation)]
    return {
        "lid": str(lid), "mu": str(mu),
        "velocity": list(map(str, velocity)), "pressure": list(map(str, pressure)),
        "phi": str(dissipation(velocity)),
        "surplus": str(dissipation(perturbed) - dissipation(velocity)),
    }


def build(nx, ny, dx, dy, periodic):
    n = nx * ny
    edges = []
    for di, dj, step in ((1, 0, dx), (0, 1, dy)):
        for j in range(ny):
            for i in range(nx):
                if periodic or (i + di < nx and j + dj < ny):
                    head = ((j + dj) % ny) * nx + (i + di) % nx
                    edges.append((j * nx + i, head, step))
    w = [Q((7 * k**2 + 11 * k + 2) % 29 - 14, k % 5 + 1)
         for k in range(len(edges))]
    p, grad, sol = project(edges, n, w)
    record = {
        "bc": "periodic" if periodic else "walls",
        "cells": [nx, ny], "spacing": [str(dx), str(dy)],
        "input": list(map(str, w)), "solenoidal": list(map(str, sol)),
        "potential": list(map(str, p)), "mac_rank": n - 1,
        "norms2": [str(dx * dy * sum(x * x for x in vec)) for vec in (w, sol, grad)],
    }
    if periodic:
        record["collocated"] = {
            "rank": n - 4,
            "checkerboard": [(-1)**(i + j) for j in range(ny) for i in range(nx)],
            "mac_norm2": str(4 * n * dx * dy * (1 / dx**2 + 1 / dy**2)),
        }
    else:
        record["stokes"] = lid_flow(nx, ny, dx, dy, edges, sol)
    return record


def rows():
    for nx, ny, hx, hy in (
        (2, 2, "1", "1"),
        (4, 2, "1/7", "2/3"),
        (4, 4, "2/3", "2/3"),
        (6, 4, "5/3", "1/11"),
    ):
        yield build(nx, ny, Q(hx), Q(hy), True)
        yield build(nx, ny, Q(hx), Q(hy), False)
    yield build(8, 6, Q(1, 64), Q(9, 2), True)
    yield build(3, 5, Q(11, 10), Q(2, 7), False)
