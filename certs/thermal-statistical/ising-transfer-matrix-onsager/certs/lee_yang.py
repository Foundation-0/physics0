"""Unit-circle certificates by Sturm chains over Z[t], t = x^2 - 1 > 0."""

from collections import Counter
from math import comb

# A coefficient in Z[t] is a tuple in ascending order. The empty tuple is zero.
ONE = (1,)


def trim(values):
    while values and not values[-1]:
        values.pop()
    return tuple(values)


def add(p, q):
    out = [0] * max(len(p), len(q))
    out[:len(p)] = p
    for j, v in enumerate(q):
        out[j] += v
    return trim(out)


def scale(p, k):
    return tuple(k * v for v in p) if k else ()


def sub(p, q):
    return add(p, scale(q, -1))


def mul(p, q):
    if not p or not q:
        return ()
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                out[i + j] += a * b
    return trim(out)


def exact_div(p, q):
    if not q:
        raise ValueError("zero Sturm scale")
    rest = list(p)
    quotient = [0] * max(0, len(p) - len(q) + 1)
    for i in reversed(range(len(quotient))):
        factor, residue = divmod(rest[i + len(q) - 1], q[-1])
        if residue:
            raise ValueError("fractional Sturm coefficient")
        quotient[i] = factor
        if factor:
            for j, b in enumerate(q):
                rest[i + j] -= factor * b
    if any(rest):
        raise ValueError("inexact Sturm division")
    return trim(quotient)


def field(n, edges):
    """x^|E| y^-n Z, grouped by negative spins and agreeing bonds."""
    counts = Counter()
    for config in range(1 << n):
        equal = sum(((config >> a) ^ (config >> b)) & 1 == 0 for a, b in edges)
        counts[config.bit_count(), equal] += 1
    result = [()] * (n + 1)
    for (k, equal), multiplicity in counts.items():
        # Each configuration contributes z^k (1+t)^equal.
        weight = tuple(multiplicity * comb(equal, j) for j in range(equal + 1))
        result[k] = add(result[k], weight)
    return result


def reduce_field(p):
    """Return Q such that P(z) = (1+z)^(n mod 2) z^m Q((z+1/z)/2)."""
    if not p[0] or p != p[::-1]:
        raise ValueError("broken field symmetry")
    n = len(p) - 1
    m = n // 2
    if n % 2:
        even = []
        last = ()
        for term in p[:-1]:
            last = sub(term, last)
            even.append(last)
        if last != p[-1] or even != even[::-1]:
            raise ValueError("failed to remove the odd root")
    else:
        even = p
    # C_k(w) = z^k + z^-k, with C_0 = 2 and C_1 = 2w.
    q = [even[m]] + [()] * m
    prior, current = [2], [0, 2]
    for k in range(1, m + 1):
        for j, coefficient in enumerate(current):
            q[j] = add(q[j], scale(even[m + k], coefficient))
        new = [0] + [2 * c for c in current]
        for j, c in enumerate(prior):
            new[j] -= c
        prior, current = current, new
    check_lift(p, q)
    return q


def check_lift(p, q):
    """Reconstruct 2^m P directly by the binomial theorem."""
    m = len(q) - 1
    lift = [()] * (2 * m + 1)
    for j, c in enumerate(q):
        for k in range(j + 1):
            i = m - j + 2 * k
            lift[i] = add(lift[i], scale(c, comb(j, k) << (m - j)))
    if (len(p) - 1) % 2:
        lift = [add(a, b) for a, b in zip(lift + [()], [()] + lift)]
    if lift != [scale(c, 1 << m) for c in p]:
        raise ValueError("Chebyshev lift mismatch")


def negative_remainder(a, b, divisor):
    """Compute -lc(b)^2 rem_w(a,b) / divisor when deg(a) = deg(b)+1."""
    lead = b[-1]
    work = [mul(c, lead) for c in a]
    for i, c in enumerate(b):
        work[i + 1] = sub(work[i + 1], mul(c, a[-1]))
    if work[-1]:
        raise ValueError("leading term survived elimination")
    return [exact_div(sub(mul(c, work[-2]), mul(lead, work[i])), divisor)
            for i, c in enumerate(b[:-1])]


def positive(p):
    if not any(p) or min(p) < 0:
        raise ValueError("cannot certify positivity on t > 0")
    return [len(p) - 1, sum(p)]


def sturm(q):
    """Certify a full Sturm sequence with alternating signs at -1, all + at 1."""
    sequence = [q]
    if len(q) > 1:
        sequence.append([scale(c, j) for j, c in enumerate(q) if j])
    divisor = ONE
    while len(sequence[-1]) > 1:
        a, b = sequence[-2:]
        positive(b[-1])
        sequence.append(negative_remainder(a, b, divisor))
        # Cancel a positive square to control degree growth in t.
        divisor = mul(b[-1], b[-1])
    witnesses = []
    for row in sequence:
        left = right = ()
        for c in reversed(row):
            left, right = sub(c, left), add(c, right)
        degree = len(row) - 1
        witnesses.append([positive(row[-1]), positive(scale(left, (-1)**degree)),
                          positive(right)])
    return witnesses


def graphs():
    for n in range(1, 13):
        path = [(k, k + 1) for k in range(n - 1)]
        yield "open", [n], path
        yield "ring", [n], path + [(n - 1, 0)]
    for width in (2, 3):
        for boundary in ("open", "torus"):
            edges = []
            for k in range(2 * width):
                if k < width or boundary == "torus":
                    edges.append((k, (k + width) % (2 * width)))
                if k % width != width - 1 or boundary == "torus":
                    edges.append((k, k + 1 if k % width < width - 1 else k + 1 - width))
            yield boundary, [2, width], edges


def records():
    for boundary, shape, edges in graphs():
        n = shape[0] if len(shape) == 1 else 2 * shape[1]
        p = field(n, edges)
        q = reduce_field(p)
        witnesses = sturm(q)
        yield {"shape": shape, "boundary": boundary, "bonds": len(edges),
               "field": [list(c) for c in p], "reduced": [list(c) for c in q],
               "sturm": witnesses, "variations": [len(witnesses) - 1, 0],
               "odd_root": n % 2, "unit_roots": 2 * (len(witnesses) - 1) + n % 2}


def mutations():
    p = field(4, [(0, 1), (1, 2), (2, 3)])
    q = reduce_field(p)
    faults = (
        lambda: reduce_field([ONE] + p[1:]),
        lambda: check_lift(p, q[::-1]),
        lambda: sturm(reduce_field([ONE, (3,), ONE])),  # reciprocal real pair
        lambda: sturm(reduce_field([ONE, (), (2,), (), ONE])),  # repeated pair
        lambda: sturm(reduce_field([ONE, (1, 1), ONE])),  # fails for t > 1
        lambda: exact_div((1, 1), (2, 1)),
    )
    for fault in faults:
        try:
            fault()
        except ValueError:
            continue
        raise ValueError("undetected Lee-Yang mutation")
    return len(faults)
