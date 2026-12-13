"""Replay the small-emissivity solve with exact integer significands."""

from copy import deepcopy
from fractions import Fraction as Q


def rounded(x, p):
    """Nearest, ties to even. This witness uses only zero and normal values."""
    if not x:
        return Q(0)
    e = abs(x.numerator).bit_length() - x.denominator.bit_length()
    if abs(x) < Q(2)**e:
        e -= 1
    unit = Q(2)**(e-p+1)
    y = round(x / unit) * unit
    limit = 127 if p == 24 else 1023
    if not Q(2)**(1-limit) <= abs(y) < Q(2)**(limit+1):
        raise ValueError("unexpected exponent in rounding witness")
    return y


def decode(word, bits):
    """Decode the stored bits without using machine floating point."""
    if type(word) is not str or len(word) * 4 != bits or word != f"{int(word, 16):0{bits//4}x}":
        raise ValueError("invalid hex word")
    raw = int(word, 16)
    fraction, bias = (23, 127) if bits == 32 else (52, 1023)
    sign = -1 if raw >> (bits-1) else 1
    exponent = ((raw >> fraction) & (2*bias+1)) - bias
    if not 1-bias <= exponent <= bias:
        raise ValueError("expected a normal result")
    significand = 2**fraction + raw % (2**fraction)
    return sign * significand * Q(2)**(exponent-fraction)


def replay(bits):
    def rn(x):
        return rounded(x, 24 if bits == 32 else 53)

    e = rn(Q(1, 100000))
    r = rn(1-e)
    off = rn(-r/2)
    a = [[Q(1) if i == j else off for j in range(3)] for i in range(3)]
    powers = [1, 20, 900]
    b = [rn(e*v) for v in powers]
    # Eliminate one column at a time, rounding every operation separately.
    for k in range(2):
        for i in range(k+1, 3):
            multiple = rn(a[i][k] / a[k][k])
            b[i] = rn(b[i] - rn(multiple*b[k]))
            for j in range(k+1, 3):
                a[i][j] = rn(a[i][j] - rn(multiple*a[k][j]))
    z = rn(b[2] / a[2][2])
    y = rn(rn(b[1] - rn(a[1][2]*z)) / a[1][1])
    x = rn(rn(rn(b[0] - rn(off*y)) - rn(off*z)) / a[0][0])
    radiosities = [x, y, z]
    q = [rn(rn(e/r) * rn(t-j)) for t, j in zip(powers, radiosities)]
    exchange = []
    for i, j in enumerate(radiosities):
        other = [v for k, v in enumerate(radiosities) if k != i]
        exchange.append(rn(j - rn(rn(sum(other)) / 2)))

    def net(values):
        return rn(rn(values[0]+values[1])+values[2])

    return dict(j=radiosities, q=q, net=net(q), exchange_net=net(exchange))


def check(row, bits, truth):
    if (type(row) is not dict or set(row) != {*truth, "bits"} or
            type(row["bits"]) is not int or row["bits"] != bits):
        raise ValueError("invalid rounding record")
    for key, expected in truth.items():
        words = row[key] if key in ("j", "q") else [row[key]]
        if type(words) is not list or [decode(w, bits) for w in words] != (
                expected if type(expected) is list else [expected]):
            raise ValueError(f"wrong binary{bits} {key}")


def verify(records, case):
    view = [["0" if i == k else "1/2" for k in range(3)] for i in range(3)]
    if (len(records) != 2 or case["kind"] != "enclosure" or case["net"] != "0"
            or case["eps"] != ["1/100000"]*3 or case["area"] != ["1"]*3
            or case["eb"] != ["1", "20", "900"] or case["view"] != view):
        raise ValueError("missing exact reference for floating solve")
    results = {}
    for row, bits in zip(records, (32, 64)):
        truth = replay(bits)
        check(row, bits, truth)
        results[bits] = truth
    for key in ("net", "exchange_net"):
        if not 0 < abs(results[64][key]) < Q(1, 10**12) < Q(1, 10**5) < abs(results[32][key]):
            raise ValueError("expected separated nonzero energy defects")
    return {f"binary{bits}_{key}": f"{float(truth[key]):.12g}"
            for bits, truth in results.items() for key in ("net", "exchange_net")}


def mutations(records):
    """Individually invert every stored result bit in both formats."""
    killed = 0
    for row in records:
        bits = row["bits"]
        truth = replay(bits)
        for field in truth:
            words = row[field] if type(row[field]) is list else [row[field]]
            for index, word in enumerate(words):
                for bit in range(bits):
                    mutant = deepcopy(row)
                    changed = f"{int(word, 16) ^ (1 << bit):0{bits//4}x}"
                    if type(row[field]) is list:
                        mutant[field][index] = changed
                    else:
                        mutant[field] = changed
                    try:
                        check(mutant, bits, truth)
                    except ValueError:
                        killed += 1
                    else:
                        raise ValueError(f"binary{bits} mutation survived")
    return killed
