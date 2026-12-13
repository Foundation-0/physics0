"""Exact harmonic Kramers equilibrium and position-projection witnesses."""

from dataclasses import dataclass, replace
from fractions import Fraction
from itertools import product


@dataclass(frozen=True)
class Witness:
    xx: Fraction
    xv: Fraction
    vv: Fraction
    diffusion_v: Fraction
    parity_v: int
    slope: Fraction


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def verify(m, k, gamma, theta, w):
    require(min(m, k, gamma, theta, w.diffusion_v) > 0, "parameters")
    require(w.xx > 0 and w.xx * w.vv > w.xv**2, "covariance")

    # Entries of F S for dx = v dt, m dv = -(k x + gamma v) dt + noise.
    xx, xv = w.xv, w.vv
    vx = -(k * w.xx + gamma * w.xv) / m
    vv = -(k * w.xv + gamma * w.vv) / m
    require(xx == xv + vx == vv + w.diffusion_v == 0, "stationarity")
    require(k * w.xx == m * w.vv == theta, "equipartition")
    require(m**2 * w.diffusion_v == gamma * theta, "velocity diffusion")
    require(w.parity_v * w.xv == w.xv and w.parity_v * xv == vx, "time reversal")

    # C'(0+) = (F S)_xx and C''(0+) = (F^2 S)_xx = (F S)_vx.
    require(w.slope == xx and w.slope != -theta / gamma, "position slope")
    defect = w.xx * vx - w.slope**2
    require(defect == -(theta**2) / (k * m) < 0, "Markov defect")


def main():
    cases = rejected = 0
    values = (Fraction(1, 2), Fraction(1), Fraction(3))
    for m, k, gamma, theta in product(values, repeat=4):
        w = Witness(theta / k, Fraction(0), theta / m, gamma * theta / m**2, -1, Fraction(0))
        verify(m, k, gamma, theta, w)
        cases += 1
        faults = (
            (replace(w, xx=2 * w.xx), "stationarity"),
            (replace(w, xv=Fraction(1, 100)), "stationarity"),
            (replace(w, vv=2 * w.vv), "stationarity"),
            (replace(w, diffusion_v=2 * w.diffusion_v), "stationarity"),
            (replace(w, xx=2 * w.xx, vv=2 * w.vv, diffusion_v=2 * w.diffusion_v),
             "equipartition"),
            (replace(w, parity_v=1), "time reversal"),
            (replace(w, slope=-theta / gamma), "position slope"),
        )
        for faulty, reason in faults:
            try:
                verify(m, k, gamma, theta, faulty)
            except ValueError as error:
                require(str(error) == reason, "unexpected rejection")
                rejected += 1
            else:
                raise RuntimeError(f"undetected fault in {reason}")
    print(f"Kramers PASS cases={cases} rejected_mutations={rejected}")


if __name__ == "__main__":
    main()
