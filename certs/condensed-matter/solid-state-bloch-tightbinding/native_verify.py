"""Reconstruct exported C results with unbounded integers and rationals."""

from fractions import Fraction
from pathlib import Path
import subprocess


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_ssh(row):
    require(len(row) == 7 + 4*12, "SSH field count")
    v, w, a, b, d, energy, phase = row[:7]
    require(v > 0 and w > 0 and d > 0 and a*a+b*b == d*d, "SSH input")
    cos = Fraction(a, d)
    require(Fraction(energy, d*d) == v*v + w*w + 2*v*w*cos, "SSH dispersion")
    require(phase == (w > v) - (v > w), "SSH phase")
    ratio = Fraction(-v, w)
    require([Fraction(x, w**11) for x in row[7:19]] == [ratio**m for m in range(12)],
            "SSH input amplitudes")
    # All B, HA and HB entries except the far end must vanish.
    require(not any(row[19:-1]) and row[-1] == -(v**12), "SSH residual")


def verify_grid(kernel, row):
    size = 15
    require(len(row) == 1+6*size and row[0] > 0, "grid input")
    h = row[0]
    a, b, ha, hb, anti_a, anti_b = (row[i:i+size] for i in range(1, len(row), size))
    require(any(a+b), "empty grid state")
    # Assemble a symmetric matrix by adding each undirected bond once.
    moves = [(1, 0), (0, 1)] + ([(-1, 0), (0, -1)] if kernel == 1 else [(0, 0)])
    matrix = [[0]*(2*size) for _ in range(2*size)]
    for site in range(size):
        y, x = divmod(site, 5)
        for dx, dy in moves:
            neighbour = (x+dx) % 5 + 5*((y+dy) % 3)
            matrix[site+size][neighbour] += h
            matrix[neighbour][site+size] += h
    signs = [1]*size + [-1]*size
    action = [sum(x*y for x, y in zip(line, a+b)) for line in matrix]
    require(ha+hb == action, "grid action")
    anti = [sum(x*y*(signs[i]+s) for x, y, s in zip(line, a+b, signs))
            for i, line in enumerate(matrix)]
    require(anti_a+anti_b == anti == [0]*(2*size), "grid chiral residual")


def vanishes(terms):
    """Reduce a polynomial in primitive fifth and third roots of unity."""
    coeff = [[0]*3 for _ in range(5)]
    for x, y, value in terms:
        coeff[x % 5][y % 3] += value
    # Replace X^4 by -1-X-X^2-X^3 and Y^2 by -1-Y.
    return all(coeff[i][j]-coeff[4][j]-coeff[i][2]+coeff[4][2] == 0
               for i in range(4) for j in range(2))


def fourier_grid(kernel, row):
    """Compare F(H psi) with H(k) F(psi) at all 15 momenta."""
    h = row[0]
    for k in range(5):
        for l in range(3):
            exponents = [(-k*(j % 5), -l*(j // 5)) for j in range(15)]
            gram = [(x, y, 1) for x, y in exponents]
            gram.append((0, 0, -15 if k == l == 0 else 0))
            require(vanishes(gram), "2D Fourier orthogonality")
            for offset, sign in ((0, -1), (15, 1)):
                factors = [(k, 0), (-k, 0), (0, l), (0, -l)] if kernel == 1 else [
                    (0, 0), (sign*k, 0), (0, sign*l)]
                diff = []
                for j, (x, y) in enumerate(exponents):
                    diff.append((x, y, row[31+offset+j]))
                    weight = -h*row[16-offset+j]
                    diff.extend((x+dx, y+dy, weight) for dx, dy in factors)
                require(vanishes(diff), "2D Bloch diagonalization")


def check(kernel, row):
    require(all(-(1 << 63) <= x < (1 << 63) for x in row), "int64 range")
    if kernel:
        verify_grid(kernel, row)
    else:
        verify_ssh(row)


def main():
    binary = Path(__file__).resolve().parent / "build" / "verify"
    output = subprocess.check_output([binary, "--export"], encoding="ascii")
    records = {}
    for line in output.splitlines():
        backend, kernel, lane, *row = map(int, line.split())
        require(backend in range(3) and kernel in range(3) and 0 <= lane < 11, "row ID")
        key = backend, kernel, lane
        require(key not in records, "repeated native row")
        check(kernel, row)
        if kernel:
            fourier_grid(kernel, row)
        records[key] = row
    enabled = {k[0] for k in records}
    require(0 in enabled and len(records) == 33*len(enabled), "native coverage")
    ssh = [records[0, 0, i] for i in range(11)]
    require({r[6] for r in ssh} == {-1, 0, 1} and any(r[3] for r in ssh), "SSH coverage")
    killed = 0
    for (_, kernel, lane), row in records.items():
        require(row == records[0, kernel, lane], "backend disagreement")
        indices = (5, 6, 31, 43, 54) if kernel == 0 else (31, 46, 61, 76)
        for i in indices:
            corrupt = row.copy()
            corrupt[i] ^= 1
            try:
                check(kernel, corrupt)
            except ValueError:
                killed += 1
            else:
                raise RuntimeError(f"undetected native mutation in kernel {kernel}, index {i}")
    for kernel in (1, 2):
        corrupt = records[0, kernel, 0].copy()
        corrupt[46] += 1
        try:
            fourier_grid(kernel, corrupt)
        except ValueError:
            killed += 1
        else:
            raise RuntimeError("undetected Fourier mutation")
    print(f"native export PASS backends={len(enabled)} rows={len(records)} mutations={killed}")


if __name__ == "__main__":
    main()
