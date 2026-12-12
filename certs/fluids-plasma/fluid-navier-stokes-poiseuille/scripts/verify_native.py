"""Compare one complete native batch with unbounded-integer calculations."""

import subprocess


def samples():
    state = 1
    while True:
        state = (1664525 * state + 1013904223) % 2**32
        yield state


def grid(lane, draw):
    dx, dy = draw(6) + 7, draw(6) + 7
    cells = range(48)
    east = [k + 1 if k % 8 < 7 else k - 7 for k in cells]
    north = [(k + 8) % 48 for k in cells]
    west = [k - 1 if k % 8 else k + 7 for k in cells]
    south = [(k - 8) % 48 for k in cells]
    psi, pressure = [], []
    for k in cells:
        psi.append(draw(999999))
        parity = (-1) ** (k % 8 + k // 8)
        pressure.append(parity * 999999 if lane % 4 == 3 else draw(999999))
    gx = [dx * (pressure[east[k]] - pressure[k]) for k in cells]
    gy = [dy * (pressure[north[k]] - pressure[k]) for k in cells]
    if lane % 4 == 0:
        u, v = zip(*[(draw(999999), draw(999999)) for _ in cells])
    elif lane % 4 == 1:
        u = [dy * (psi[k] - psi[south[k]]) for k in cells]
        v = [dx * (psi[west[k]] - psi[k]) for k in cells]
    else:
        u, v = gx, gy
    for k in cells:
        outward = dx * (u[k] - u[west[k]]) + dy * (v[k] - v[south[k]])
        circulation = dx * (v[east[k]] - v[k]) + dy * (u[k] - u[north[k]])
        pairing = u[k] * gx[k] + v[k] * gy[k] + pressure[k] * outward
        yield f"g {lane} {k % 8} {k // 8} {outward} {circulation} {pairing}"


def profile(lane, draw):
    family = lane % 4
    mu = 16 + draw(15)
    a = draw(32766) if family != 3 else 0
    b = draw(32766) if family >= 2 else 0
    # Expand the quadratic in the monomial basis. Differentiate at j+1/2.
    pipe = family == 1
    c0, c1 = (256 * a, 0) if pipe else (0, 16 * a + b)
    for j in range(16):
        u = c0 + j * (c1 - a * j)
        slope = c1 - (2 * j + 1) * a
        stress = mu * slope * (2 * j + 1 if pipe else 1)
        forcing = mu * a * ((8 * j or 1) if pipe else (2 if j else 0))
        reaction = stress if j == 0 and not pipe else 0
        yield f"f {lane} {j} {stress} {reaction} {stress * slope} {forcing * u}"


def expected():
    seq = samples()

    def draw(bound):
        return next(seq) % (2 * bound + 1) - bound

    mac, flow = [], []
    for lane in range(64):
        mac.extend(grid(lane, draw))
        flow.extend(profile(lane, draw))
    return mac + flow


def compare(got, reference):
    if len(got) != len(reference):
        raise ValueError("wrong native batch size")
    for i, (x, y) in enumerate(zip(got, reference)):
        if x != y:
            raise ValueError(f"native line {i + 1} differs, got {x!r}, expected {y!r}")


def check(binary, mutations):
    lines = subprocess.check_output([binary, "--dump"], encoding="ascii").splitlines()
    reference = expected()
    compare(lines, reference)
    print("native cross-check PASS — 3072 cells, 1024 profile nodes, 13312 integers")
    count = 0
    if mutations:
        for i, first in ((0, 4), (len(lines) - 1, 3)):
            fields = lines[i].split()
            for j in range(first, len(fields)):
                bad = lines.copy()
                changed = fields.copy()
                changed[j] = str(int(fields[j]) ^ 1)
                bad[i] = " ".join(changed)
                try:
                    compare(bad, reference)
                except ValueError:
                    count += 1
                else:
                    raise RuntimeError("native output corruption accepted")
    return count
