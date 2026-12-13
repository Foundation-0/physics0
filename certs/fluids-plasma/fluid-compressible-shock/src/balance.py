"""Exact finite-volume balances on a uniform mesh, with cell-major tuples."""

from fractions import Fraction as Q


def _exact(x):
    if type(x) not in (Q, int):
        raise ValueError("exact data required")
    return Q(x)


def _vectors(cells):
    data = tuple(tuple(map(_exact, cell)) for cell in cells)
    if not data or not data[0] or any(len(c) != len(data[0]) for c in data):
        raise ValueError("expected a nonempty rectangular grid")
    return data


def totals(cells):
    return tuple(map(sum, zip(*_vectors(cells))))


def update(cells, faces, ratio):
    """Apply one shared transfer per face and verify the boundary balance."""
    cells, faces, ratio = _vectors(cells), _vectors(faces), _exact(ratio)
    if ratio <= 0 or len(faces) != len(cells) + 1 or len(faces[0]) != len(cells[0]):
        raise ValueError("invalid step or inconsistent face array")
    result = tuple(
        tuple(u - ratio * (r - l) for u, l, r in zip(cell, left, right))
        for cell, left, right in zip(cells, faces, faces[1:])
    )
    for a, b, l, r in zip(totals(cells), totals(result), faces[0], faces[-1]):
        if b - a != ratio * (l - r):
            raise ArithmeticError("boundary balance failed")
    return result


def _flux(cell, g, alpha):
    if len(cell) == 1:
        u, = cell
        if abs(u) > alpha:
            raise ValueError("Burgers speed exceeds bound")
        return (u**2 / 2,)
    if len(cell) != 3:
        raise ValueError("expected Burgers or Euler state")
    rho, momentum, energy = cell
    if rho <= 0:
        raise ValueError("nonpositive density")
    u = momentum / rho
    p = (g - 1) * (energy - momentum * u / 2)
    if p <= 0 or abs(u) > alpha or (alpha - abs(u))**2 * rho < g * p:
        raise ValueError("invalid pressure or Euler speed exceeds bound")
    return momentum, momentum * u + p, u * (energy + p)


def rusanov(cells, ratio, alpha, boundary="periodic", g=Q(7, 5)):
    """One exact step with a global signal-speed bound. Input rows are U_j."""
    cells = _vectors(cells)
    g, ratio, alpha = map(_exact, (g, ratio, alpha))
    if g <= 1 or ratio <= 0 or alpha <= 0 or alpha * ratio > 1:
        raise ValueError("invalid gas or time step")
    fluxes = [_flux(cell, g, alpha) for cell in cells]

    def face(i):
        return tuple((fl + fr + alpha * (l - r)) / 2
                     for fl, fr, l, r in zip(fluxes[i-1], fluxes[i], cells[i-1], cells[i]))

    if boundary == "periodic":
        end = face(0)
    elif boundary == "zero":
        end = (Q(0),) * len(cells[0])
    else:
        raise ValueError("unknown boundary")
    return update(cells, [end, *(face(i) for i in range(1, len(cells))), end], ratio)


def front_speeds(left, right):
    """Net transport at one positive Burgers jump, divided by its height."""
    left, right = map(_exact, (left, right))
    if not left > right >= 0:
        raise ValueError("expected a nonnegative, decreasing step")
    width = left - right
    conservative = (left**2 - right**2) / 2
    advective = right * (left - right)
    return conservative / width, advective / width
