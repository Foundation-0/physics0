"""Check binary32 witnesses using integer nearest-even rounding, without floats."""

from fractions import Fraction as Q


def _round(x):
    """Return the exact rounded rational and its 32-bit encoding."""
    if x == 0:
        return Q(0), "00000000"
    magnitude = abs(x)
    exponent = magnitude.numerator.bit_length() - magnitude.denominator.bit_length()
    if magnitude < Q(2)**exponent:
        exponent -= 1
    # The subnormal spacing is fixed at 2^-149.
    exponent = max(-126, exponent)
    unit = Q(2)**(exponent - 23)
    steps = magnitude / unit
    n, rem = divmod(steps.numerator, steps.denominator)
    if 2 * rem > steps.denominator or (2 * rem == steps.denominator and n % 2):
        n += 1
    # The implicit leading bit contributes one to the biased exponent.
    # Carry out of the significand also increments the exponent automatically.
    encoding = ((exponent + 126) << 23) + n
    if encoding >= 0x7f800000:
        raise ValueError("nonfinite witness")
    if x < 0:
        encoding |= 1 << 31
        n = -n
    return n * unit, f"{encoding:08x}"


def verify(row):
    if type(row) is not dict or type(row.get("terms")) is not int:
        raise ValueError("bad rounding experiment")
    count = row["terms"]
    try:
        p = Q(row["p"])
        ratio = Q(row["ratio"])
    except (KeyError, TypeError, ZeroDivisionError) as exc:
        raise ValueError("bad frequency") from exc
    if not 0 <= count <= 4096 or p <= 0 or ratio <= 0 or (count and p <= 1):
        raise ValueError("invalid frequency or term count")
    w, _ = _round(ratio * p)
    observed, wbits = _round(w**2)
    if count == 0:
        contribution = Q(0)
        frequency, _ = _round(p)
        cutoff, pbits = _round(frequency**2)
    else:
        contribution = (p - 1) * (p + 1) / count
        step, _ = _round(contribution)
        cutoff = Q(1)
        for _ in range(count):
            cutoff, pbits = _round(cutoff + step)
    actual, bits = _round(observed - cutoff)
    exact = p**2 * (ratio - 1) * (ratio + 1)
    if row != {
        "terms": count, "term_wp2": str(contribution), "p": str(p),
        "ratio": str(ratio), "omega": str(p * ratio),
        "k2": str(exact), "inverse_skin2": str(-exact if ratio < 1 else 0),
        "w2_bits": wbits, "p2_bits": pbits, "gap_bits": bits,
        "rounded_k2": str(actual), "error": str(actual - exact),
    }:
        raise ValueError("mismatched cutoff calculation")


def check_corpus(rows):
    # In the normal finite regime, two input roundings and one product
    # rounding per square cannot erase this gap, even in the worst direction.
    u = Q(1, 2**24)
    if Q(100001, 100000)**2 * (1 - u)**3 <= (1 + u)**3:
        raise ValueError("failed direct-square bound")
    cases = set()
    for row in rows:
        y = Q(row["rounded_k2"])
        cases.add((row["p"], row["ratio"], row["terms"], (y > 0) - (y < 0)))
    required = {
        ("1", "100001/100000", 0, 1), ("1", "99999/100000", 0, -1),
        (str(Q(1, 2**70)), "100001/100000", 0, 0),
        (str(Q(1, 2**70)), "99999/100000", 0, 0),
        ("1", "33554433/33554432", 0, 0), ("1", "67108863/67108864", 0, 0),
        ("32769/32768", "100001/100000", 680, 0),
        ("32769/32768", "100001/100000", 1024, -1),
        ("32769/32768", "99999/100000", 2048, 1),
    }
    if cases != required or len(rows) != len(required):
        raise ValueError("missing cutoff rounding witness")
