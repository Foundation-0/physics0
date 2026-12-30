"""Independent rational ledger for the uniform analytic constants in the report."""

from fractions import Fraction as F
import json
from pathlib import Path
import sys


def u(n):
    return F(1, 1 << n)


def check(ok, why):
    if not ok:
        raise RuntimeError(why)


def main():
    # Dimension caps for the two overlap sectors, B, C and each parity block.
    t = {0: 1}
    for n in range(1, 17):
        t = {j: t.get(j - 1, 0) + t.get(j + 1, 0) for j in range(n % 2, n + 1, 2)}
        if n >= 13:
            check(max(t.values()) <= (572, 1001, 2002, 3640)[n - 13], "spin dimension")
    d = 2002
    eps = u(34)
    tau = u(20)
    # One-sided factor floor, scalar floor and output floor. Mirroring
    # the lower triangle costs at most a factor of two in Frobenius norm.
    gram = 2 * (1 + eps) * d * u(61) + d * u(48)
    logs = gram + 64 * (2 + eps) * eps
    check(gram < u(35) and logs < u(26), "spectral log")
    expgram = 2 * (1 + eps) * d * u(68) + d * u(66) + (1 + eps) ** 2 * 2 * u(70)
    check(expgram < u(49) and (1 + eps) ** 2 + expgram < 2, "exp gram")
    # Maximum pre-rotation Frobenius norms including embeddings.
    step = (2 * 8192 + 4096) * u(48)
    check(2 * 256 + 24 * 32 + 1 < 1282, "first overlap")
    check(max(2 * 1282, 3 * 513, 65 * 61) + 1 < 8192, "input Frobenius bounds")
    bond = 25 * step + 1001 * u(48)
    y0 = 128 * step + 24 * bond
    y1 = 128 * step
    assembly = 2 * (2 * y0 + 3 * y1 + (2 + 48 + 48) * step)
    check(assembly < u(21), "Hamiltonian assembly")
    total = u(21) + 2 * u(26) + u(23)
    check(total < u(20), "exponent reserve")
    # After taking a principal block, two contributions have weights
    # adding to two. Reconstructing the lower triangle costs <= 2.
    check(2 * 61 + 1 < 128, "trace input Frobenius bound")
    trace = 2 * 2 * 2 * (2 * 128 * u(57) + 3640 * u(66))
    check(trace < u(45), "partial trace")
    eta = (1 + tau) * u(49) + (1 + 1 / tau) * eps**2
    check(eta < u(47), "polar Gram comparison")
    k = (1 + tau) / (1 + 3 * tau)
    check(
        k * (1 + tau) <= 1 and k * (u(42) - eta) > (1 + tau) * u(45) + 2 * eta,
        "trace margin",
    )
    # Signed fields during assembly, dot products, trace and elimination.
    caps = [
        2 * 8192 * 2**96,
        2 ** (45 + 70),
        d * 2 ** (45 + 68),
        2 * 3 * 2 ** (57 + 66),
        16 * 16 * 2**86,
        2**122 + 2**123 + 2**73,
    ]
    check(max(caps) < 1 << 127, "packed integers")
    print("bounds in order: assembly, log, combined exponent, exp Gram, trace, polar")
    for x in (assembly, logs, total, expgram, trace, eta):
        print(x)
    meta = json.loads(
        (Path(__file__).resolve().parent / "certificate/meta.json").read_bytes()
    )
    beta = 24 * meta["beta24"] * u(48)
    e = (meta["shift"] * u(48) - u(20)) / beta
    claimed = F(*meta["claim"])
    check(claimed <= e < claimed + F(1, 10**9), "outward flooring")
    print("before decimal floor", e)
    for s in (
        "-0.449032",
        "-0.449032265",
        "-0.447865601",
        "-0.446080",
        "-0.445996",
        "-0.4386",
        "-0.4332",
    ):
        print("difference from", s, "in billionths", (claimed - F(s)) * 10**9)
    check(
        F("-0.445996")
        < claimed
        < F("-0.4391")
        < F("-0.4386")
        < F("-0.4332")
        < F(-3, 8),
        "comparison",
    )
    print("PASS")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print("FAIL", str(e))
        sys.exit(1)
