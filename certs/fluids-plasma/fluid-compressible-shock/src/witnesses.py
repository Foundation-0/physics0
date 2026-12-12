"""Reproduce entropy, ceiling, shock-speed and finite-precision counterexamples."""

from fractions import Fraction as Q
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from balance import front_speeds
from shock import GASES, entropy_ratio_power, expansion, residuals, shock, verify


def binary32(x):
    """Round an exact number to a normal binary32 number or exact zero."""
    if type(x) not in (int, Q):
        raise ValueError("requires an exact input")
    if not x:
        return Q(0)
    x = Q(x)
    # Find floor(log2(abs(x))) without floating-point operations.
    e = abs(x.numerator).bit_length() - x.denominator.bit_length()
    if abs(x) < Q(2)**e:
        e -= 1
    if not -126 <= e <= 127:
        raise ValueError("outside the normal range")
    unit = Q(2)**(e - 23)
    value = round(x / unit) * unit   # ties to even
    if abs(value) >= 2**128:
        raise ValueError("binary32 overflow")
    return value


def drift():
    """Run periodic positive Burgers upwinding at dt/dx = 1/4 for 1024 steps."""
    # Cells in [1,2) are integers in units of 2^-23. Fluxes in [1/2,2)
    # are integers in units of 2^-24 with even coefficients above unity.
    # Differences have magnitude < 2^25 ticks and are rounded separately.
    start = [(32 + (17 * j) % 31) << 18 for j in range(64)]
    cells = start
    for _ in range(1024):
        faces = []
        for u in cells:
            square = u * u
            shift = 23 if square < 1 << 47 else 24
            faces.append(_nearest(square, shift) << (shift - 23))
        new = []
        for j, u in enumerate(cells):
            delta = faces[j] - faces[j - 1]
            if abs(delta) >= 1 << 24:
                delta = 2 * _nearest(delta, 1)
            v = _nearest(8 * u - delta, 3)
            if not 1 << 23 <= v < 1 << 24:
                raise ArithmeticError("cell left the specified binary32 bin")
            new.append(v)
        cells = new
    return Q(sum(cells) - sum(start), 1 << 23)


def _nearest(value, shift):
    """Round an integer divided by 2**shift to nearest, ties to even."""
    q, r = divmod(value, 1 << shift)
    half = 1 << (shift - 1)
    return q + int(r > half or (r == half and q % 2 == 1))


def witnesses():
    row = expansion()
    verify(row)
    _, g, m, _, _, rho, p, _, _, m2_sq, *_ = row
    entropy = entropy_ratio_power(g, p, rho)
    if any(residuals(row).values()) or p**5 >= (1 / g)**5 * rho**7:
        raise ArithmeticError("expected a conservative entropy decrease")

    rejected = {}
    for gas in GASES:
        cap = (gas + 1) / (gas - 1)
        rejected[str(gas)] = []
        for forged in (cap, cap + 1):
            fields = list(shock(gas, 2))
            fields[5] = forged
            try:
                verify(tuple(fields))
            except ValueError as error:
                if str(error) != "strong-shock density ceiling":
                    raise
                rejected[str(gas)].append(str(forged))
            else:
                raise ArithmeticError("forged compression accepted")

    fast, slow = front_speeds(2, 0)
    near = 1 + Q(1, 1 << 25)
    exact = shock(g, near)
    verify(exact)
    pressure_jump = exact[6] * g - 1
    rounded = binary32(near)
    lost = binary32(binary32(rounded * rounded) - 1)
    defect = drift()
    if not (fast == 1 and slow == 0 and pressure_jump > 0 and lost == 0 and defect):
        raise ArithmeticError("counterexample did not reproduce")
    return {
        "expansion": {"gamma": str(g), "M1": str(m), "M2_squared": str(m2_sq),
                      "rho2": str(rho), "p2": str(p), "u2": str(row[7]),
                      "entropy_ratio_power_5": str(entropy),
                      "residuals": {k: str(v) for k, v in residuals(row).items()}},
        "rejected_density_ratios": rejected,
        "burgers_speeds_L2_R0": {"conservative": str(fast), "advective": str(slow)},
        "near_sonic": {"M1": str(near), "pressure_ratio_minus_one": str(pressure_jump),
                       "binary32_M1_squared_minus_one": str(lost)},
        "binary32_mass_change_1024_steps": str(defect),
    }


if __name__ == "__main__":
    print(json.dumps(witnesses(), indent=2, sort_keys=True))
