"""Check binary32 drift with exact nearest-even rounding, without host floats."""

from fractions import Fraction as Q
import json
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def decode(word):
    """Exact positive value for a finite, unsigned binary32 magnitude."""
    exponent, fraction = divmod(word, 1 << 23)
    if exponent == 0:
        return Q(fraction, 1 << 149)
    return (fraction + (1 << 23)) * Q(2)**(exponent-150)


def nearest(q):
    """Find the two adjacent magnitudes by bisection and break ties by parity."""
    x = abs(q)
    lo, hi = 0, 0x7f7fffff
    require(x <= decode(hi), "input outside the finite witness range")
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if decode(mid) <= x:
            lo = mid
        else:
            hi = mid
    distance = x - decode(lo) - (decode(hi) - x)
    word = hi if distance > 0 or (distance == 0 and lo % 2) else lo
    return word | (int(q < 0) << 31)


def rounded(q):
    code = nearest(q)
    return (-1 if code >> 31 else 1)*decode(code & 0x7fffffff)


def hexword(q):
    return f"{nearest(q):08x}"


def sign(q):
    return (q > 0) - (q < 0)


def gap_case(v):
    w = v + Q(1, 10000)
    a, b = rounded(v), rounded(w)
    c, d = (rounded(rounded(z.numerator) / rounded(z.denominator)) for z in (v, w))
    e2 = rounded(rounded(a*a) + rounded(b*b)) - rounded(rounded(2*a)*b)
    require(w > v and b >= a, "monotone conversion")
    if v == 1:
        require(a != b and e2 == 0, "expected cancellation")
    if v == Q(2501, 2500):
        require(e2 == -Q(1, 1 << 22), "negative squared energy witness")
    if v == 10000:
        require(a == b, "expected merged hoppings")
    if v == Q(60001, 6):
        require(a == b and c > d, "expected separate-quotient reversal")
    return dict(kind="gap", v=str(v), w=str(w), gap2=str((2*w-2*v)**2),
                direct=[hexword(a), hexword(b)], quotient=[hexword(c), hexword(d)],
                expanded_e2=hexword(e2), direct_sign=sign(b-a), quotient_sign=sign(d-c))


def tail_case(n):
    # Exact sum of ||H L||^2, using independent bond equations at each site.
    a = [Q(-1, 2)**j for j in range(n)] + [Q(0)]
    error = sum((a[j]/2 + a[j+1])**2 for j in range(n))
    require(error == Q(1, 4**n) and 0 < error < Q(2)**-48, "squared tail")
    mag = rounded(abs(a[-2])/2)
    square = rounded(mag**2)
    require((mag == 0) == (n >= 150), "amplitude threshold")
    require((square == 0) == (n >= 75), "squared threshold")
    norm2 = sum(z*z for z in a)
    physical = (norm2+error) / norm2
    shifted = rounded(1+rounded(square/rounded(norm2)))
    require(shifted == 1 < physical, "absorption of the correction")
    return dict(kind="tail", n=n, residual2=str(error), amplitude=hexword(mag),
                square=hexword(square), rayleigh=str(physical), shifted=hexword(shifted))


def verify(rows, expected):
    require(len(rows) == len(expected), "wrong witness count")
    for i, (got, want) in enumerate(zip(rows, expected)):
        # Typed equality also distinguishes integer signs from JSON booleans.
        require(json.dumps(got, sort_keys=True) == json.dumps(want, sort_keys=True),
                f"binary32 witness {i+1} failed")


def unique(pairs):
    record = dict(pairs)
    require(len(record) == len(pairs), "duplicate field")
    return record


def main():
    path = Path(__file__).resolve().parent / "data" / "drift.jsonl"
    rows = [json.loads(line, object_pairs_hook=unique) for line in path.read_bytes().splitlines()]
    expected = [gap_case(Q(v)) for v in ("1", "2501/2500", "10000", "60001/6")]
    expected.extend(tail_case(n) for n in (32, 74, 75, 80, 149, 150, 160))
    verify(rows, expected)
    killed = 0
    for i, row in enumerate(rows):
        for key, value in row.items():
            if isinstance(value, list):
                replacement = value[::-1] if value[0] != value[1] else ["00000000", value[1]]
            elif isinstance(value, str):
                replacement = value[:-1] + ("0" if value[-1] != "0" else "1")
            else:
                replacement = value ^ 1
            corrupt = rows.copy()
            corrupt[i] = {**row, key: replacement}
            try:
                verify(corrupt, expected)
            except ValueError:
                killed += 1
            else:
                raise RuntimeError(f"undetected binary32 mutation at {i+1}.{key}")
    print(f"binary32 PASS gap=4 tail=7 mutations={killed}")


if __name__ == "__main__":
    main()
