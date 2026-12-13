"""Exact integer oracle for a uniform 1-D finite-volume mesh.

A state is a tuple containing either (u,) for Burgers or (rho, m, E)
for Euler with gamma = 2. Each component is a sequence of integers
in units of 1/65536. Spatial boundaries are periodic or zero flux.
"""

Q = 1 << 16


def _validate(state):
    if len(state) == 1:
        if min(state[0]) < -4 * Q or max(state[0]) > 4 * Q:
            raise ValueError("Burgers speed outside [-4,4]")
    else:
        for r, m, e in zip(*state):
            if not (Q <= r <= 2 * Q and -r <= m <= r and 0 < e <= 2 * Q
                    and 2 * r * e > m * m):
                raise ValueError("Euler state outside the fixed-point domain")


def _physical(state):
    if len(state) == 1:
        return ([u * u // (2 * Q) for u in state[0]],)
    rho, momentum, energy = state
    speed = [m * Q // r for r, m in zip(rho, momentum)]
    kinetic = [m * v // (2 * Q) for m, v in zip(momentum, speed)]
    pressure = [e - k for e, k in zip(energy, kinetic)]
    return (
        momentum,
        [p + 2 * k for p, k in zip(pressure, kinetic)],
        [(e + p) * v // Q for e, p, v in zip(energy, pressure, speed)],
    )


def _update(u, flux, boundary):
    # incoming[j] crosses the left face of cell j. Speed bound 4 and
    # dt/dx = 1/8 are applied before rounding, once per shared face.
    incoming = [
        (fl + fr - 4 * (ur - ul)) // 16
        for fl, fr, ul, ur in zip(flux[-1:] + flux[:-1], flux, u[-1:] + u[:-1], u)
    ]
    if boundary == "zero":
        incoming[0] = 0
    return [x + left - right for x, left, right in
            zip(u, incoming, incoming[1:] + incoming[:1])]


def evolve(state, steps, boundary="periodic"):
    """Advance a copy, checking the domain and all component sums at every step."""
    if type(steps) is not int or steps < 0 or boundary not in ("periodic", "zero"):
        raise ValueError("invalid steps or boundary")
    if len(state) not in (1, 3) or not state[0] or any(
            len(field) != len(state[0]) for field in state):
        raise ValueError("expected one or three nonempty fields of equal length")
    if any(type(x) is not int for field in state for x in field):
        raise ValueError("expected exact integers")
    state = tuple(list(field) for field in state)
    _validate(state)
    totals = tuple(map(sum, state))
    for _ in range(steps):
        state = tuple(_update(u, f, boundary) for u, f in zip(state, _physical(state)))
        _validate(state)
        if tuple(map(sum, state)) != totals:
            raise ArithmeticError("conserved total changed")
    return state
