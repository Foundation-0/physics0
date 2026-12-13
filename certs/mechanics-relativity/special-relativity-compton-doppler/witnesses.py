"""Exact counterexamples and a bounded binary32 experiment. No table inputs."""

from fractions import Fraction as Q
from struct import pack, unpack


class Invalid(ValueError):
    pass


def require(condition, description):
    if not condition:
        raise Invalid(description)


def addition(classical, lorentz):
    a = Q(3, 4)
    require(classical == 2*a == Q(3, 2) > 1, "Galilean sum")
    require(lorentz*(1 + a*a) == 2*a and lorentz == Q(24, 25), "Einstein sum")
    require(1 - lorentz**2 == Q(7, 25)**2 > 0, "subluminal gap")


def antitelephone(relay, receipt):
    """Two inertial observers coincide at t=0. Each can signal at speed 3."""
    beta, gamma = Q(4, 5), Q(5, 3)

    def to_b(event):
        time, x = event
        return gamma*(time - beta*x), gamma*(x - beta*time)

    def interval(p, q):
        return (q[0] - p[0])**2 - (q[1] - p[1])**2

    send = (Q(1), Q(0))
    send_b, relay_b, receipt_b = map(to_b, (send, relay, receipt))
    require(relay_b[1] == 0 and receipt[1] == 0, "observer worldlines")
    require(relay[0] > send[0] and relay[1] == 3*(relay[0] - send[0]), "outgoing ray")
    require(receipt_b[0] > relay_b[0] and
            receipt_b[1] == -3*(receipt_b[0] - relay_b[0]), "return ray")
    require(relay_b[0] < send_b[0] and 0 < receipt[0] < send[0], "causal loop")
    for start, end in ((send, relay), (relay, receipt)):
        require(interval(start, end) == interval(to_b(start), to_b(end)) < 0,
                "invariant spacelike interval")


def f32(value):
    """Round this experiment's operations to binary32 and return the exact value."""
    return Q(unpack(">f", pack(">f", value))[0])


def nearest_by_square(target):
    """Select the positive binary32 magnitude by exact comparisons of squares."""
    def value(bits):
        return Q(unpack(">f", pack(">I", bits))[0])

    # Nonnegative finite binary32 bit patterns have the same order as their values.
    left, right = 0, 0x7f7fffff
    require(0 <= target <= value(right)**2, "squared magnitude outside range")
    while right - left > 1:
        mid = (left + right) // 2
        if value(mid)**2 <= target:
            left = mid
        else:
            right = mid
    midpoint = (value(left) + value(right)) / 2
    if target > midpoint**2 or (target == midpoint**2 and right % 2 == 0):
        return value(right)
    return value(left)


def dispersion(energy, momentum, naive, stable):
    # At E=10000, m=1, the exact momentum is irrational. Enclose E-p
    # using integer comparisons of squares on the positive branch.
    lo = Q(1, 20000)
    hi = lo*(1 + Q(3, 10**9))
    e = 10000
    require(0 < lo < hi < e, "positive gap")
    require((e - hi)**2 < e*e - 1 < (e - lo)**2, "mass-shell enclosure")
    require(e - hi > e - Q(1, 2048), "within half a binary32 spacing")
    require(momentum == f32(e - hi) == f32(e - lo) == e, "momentum rounding")
    # The rounded radicand is an exact square. Its positive root is known.
    radicand = f32(f32(momentum*momentum) + 1)
    require(energy == e and energy*energy == radicand, "rounded dispersion")
    require(naive == f32(energy - momentum) == 0, "complete cancellation")
    require(stable == f32(1/f32(energy + momentum)), "rationalized division")
    # Both the pre-rounding quotient and the physical gap lie in this
    # binary32 rounding cell (ulp = 2**-38). This also excludes double rounding.
    half = Q(1, 2**39)
    require(stable - half < lo < hi < stable + half, "nearest binary32 result")
    require(max(abs(stable - lo), abs(stable - hi)) < lo*Q(3, 10**8),
            "relative error bound")

    # A second, exactly rational mass shell with E+p=20000.
    ep, pp = e + lo/2, e - lo/2
    require(ep**2 - pp**2 == 1 and ep - pp == 1/(ep + pp) == lo,
            "exact rational cancellation control")
    require(f32(ep) == f32(pp) == e, "rational control rounds identically")


def main():
    relay, receipt = (Q(15, 11), Q(12, 11)), (Q(81, 121), Q(0))
    addition(Q(3, 2), Q(24, 25))
    antitelephone(relay, receipt)
    momentum = nearest_by_square(10000**2 - 1)
    energy = nearest_by_square(f32(f32(momentum**2) + 1))
    naive = f32(energy - momentum)
    stable = f32(1/f32(energy + momentum))
    dispersion(energy, momentum, naive, stable)

    faults = [
        (addition, (Q(3, 4), Q(24, 25))),
        (addition, (Q(3, 2), Q(3, 2))),
        (antitelephone, ((relay[0], -relay[1]), receipt)),
        (antitelephone, ((Q(5, 4), Q(1)), receipt)),
        (antitelephone, (relay, (Q(2), Q(0)))),
        (dispersion, (energy + 1, momentum, naive, stable)),
        (dispersion, (energy, momentum + 1, naive, stable)),
        (dispersion, (energy, momentum, stable, stable)),
        (dispersion, (energy, momentum, naive, stable + Q(1, 2**38))),
    ]
    for check, args in faults:
        try:
            check(*args)
        except Invalid:
            continue
        raise RuntimeError(f"accepted a corruption in {check.__name__}")
    print(f"Galilean 3/2 vs Einstein 24/25, return at t={receipt[0]} before t=1")
    print(f"binary32 E-p={float(naive)}, stable={stable}, relative error < 3e-8, "
          f"{len(faults)} faults rejected")


if __name__ == "__main__":
    main()
