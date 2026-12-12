"""Reconstruct the floating witnesses using only integers and rational arithmetic."""

import json
from fractions import Fraction as Q


def require(ok, message):
    if not ok:
        raise ValueError(message)


class Binary:
    """Round to nearest, ties to even. The witnesses use only normals and zero."""

    def __init__(self, width):
        self.width = width
        self.precision, self.bias = {32: (24, 127), 64: (53, 1023)}[width]

    def split(self, value):
        a, b = abs(value.numerator), value.denominator
        exponent = a.bit_length() - b.bit_length()
        if Q(a, b) < Q(2) ** exponent:
            exponent -= 1
        unit = Q(2) ** (exponent + 1 - self.precision)
        significand, remainder = divmod(Q(a, b), unit)
        if 2 * remainder > unit or (2 * remainder == unit and significand & 1):
            significand += 1
        if significand == 1 << self.precision:
            exponent += 1
            significand >>= 1
        require(1 - self.bias <= exponent <= self.bias, "non-normal value")
        return exponent, significand

    def __call__(self, value):
        if value == 0:
            return Q()
        exponent, significand = self.split(value)
        sign = -1 if value < 0 else 1
        return sign * significand * Q(2) ** (exponent + 1 - self.precision)

    def word(self, value):
        if value == 0:
            return "0" * (self.width // 4)
        exponent, significand = self.split(value)
        fraction_bits = self.precision - 1
        bits = int(value < 0) << (self.width - 1)
        bits |= (exponent + self.bias) << fraction_bits
        bits |= significand - (1 << fraction_bits)
        return bits.to_bytes(self.width // 8, "big").hex()


def check_channel(width, height, g, mu, n):
    rnd = Binary(width)
    step = height / n
    coeff = Q(g, 2 * mu)
    # Count the weights of adjacent Simpson panels at each node.
    weights = [0] * (n + 1)
    for i in range(0, n, 2):
        for j, factor in enumerate((1, 4, 1)):
            weights[i + j] += factor
    exact_q = exact_phi = q = phi = Q()
    for i, factor in enumerate(weights):
        t = Q(i, n)
        exact_q += factor * coeff * height ** 2 * (t - t ** 2)
        exact_phi += factor * mu * coeff ** 2 * height ** 2 * (1 - 2 * t) ** 2
        # h, y, H-y and H-2y are short dyadics in both precisions.
        y = i * step
        speed = rnd(rnd(rnd(coeff) * y) * (height - y))
        shear = rnd(rnd(coeff) * (height - 2 * y))
        q = rnd(q + rnd(factor * speed))
        phi = rnd(phi + rnd(factor * rnd(shear ** 2)))
    exact_work = g * exact_q * step / 3
    exact_heat = exact_phi * step / 3
    require(exact_work == exact_heat == g ** 2 * height ** 3 / (12 * mu),
            "quadrature fails the continuous balance")
    work = rnd(g * rnd(q * rnd(step / 3)))
    heat = rnd(mu * rnd(phi * rnd(step / 3)))
    residual = rnd(work - heat)
    require(residual != 0, "vanishing channel drift")
    return dict(case="channel", bits=width, height=str(height), G=g, mu=mu,
                intervals=n, exact_work=str(exact_work),
                exact_residual=str(exact_work - exact_heat),
                work=rnd.word(work), heat=rnd.word(heat), residual=rnd.word(residual))


def check_projection(width, m, n, dx_inv, dy_inv):
    rnd = Binary(width)
    cells = range(m * n)
    x = [k % m for k in cells]
    y = [k // m for k in cells]
    # Analytical differences of the periodic stream function include the seam.
    u = [Q(dy_inv * (i - 2) * (1 if j < n - 1 else 1 - n), 7)
         for i, j in zip(x, y)]
    v = [Q(-dx_inv * (j + 3) * (1 if i < m - 1 else 1 - m), 7)
         for i, j in zip(x, y)]
    pressure = [Q(i * (4 * i - 1 - j) + 2 * j ** 2, 13)
                for i, j in zip(x, y)]
    east = [k - m + 1 if x[k] == m - 1 else k + 1 for k in cells]
    north = [(k + m) % (m * n) for k in cells]
    exact = [Q()] * len(cells)
    error = [Q()] * len(cells)
    inner = Q()
    for field, neighbor, scale in ((u, east, dx_inv), (v, north, dy_inv)):
        # A face exits cell a and enters b. Scatter equal and opposite fluxes.
        for a, b in enumerate(neighbor):
            jump = (pressure[b] - pressure[a]) * scale
            inner += field[b] * jump
            exact[a] += scale * field[b]
            exact[b] -= scale * field[b]
        corrected = [Q()] * len(cells)
        for a, b in enumerate(neighbor):
            w = field[b] + scale * (pressure[b] - pressure[a])
            fp_grad = rnd(scale * rnd(rnd(pressure[b]) - rnd(pressure[a])))
            corrected[b] = rnd(rnd(w) - fp_grad)
        for a, b in enumerate(neighbor):
            error[a] = rnd(error[a] + rnd(scale * rnd(corrected[b] - corrected[a])))
    require(not any(exact) and not inner, "invalid Hodge projection")
    require(any(error), "vanishing divergence drift")
    return dict(case="projection", bits=width, grid=[m, n],
                inverse_spacing=[dx_inv, dy_inv],
                exact_norm_squared=str(sum(c * c for c in u + v)),
                exact_divergence=str(max(map(abs, exact))),
                divergence=[rnd.word(e) for e in error])


def expected():
    for width in (32, 64):
        yield check_channel(width, Q(1, 4096), 5, 7, 16)
        yield check_channel(width, Q(1, 65536), 9, 5, 64)
        yield check_projection(width, 4, 3, 4096, 1)
        yield check_projection(width, 3, 5, 1, 65536)


def verify(rows):
    require(len(rows) == 8, "wrong number of drift witnesses")
    for k, (record, reference) in enumerate(zip(rows, expected())):
        require(json.dumps(record, sort_keys=True) == json.dumps(reference, sort_keys=True),
                f"drift witness {k} differs from rational replay")
    return "4 channel work residuals, 54 divergence words across 4 projections"


def mutations(rows):
    for offset in (0, 4):
        for key in ("heat", "work", "residual", "exact_work", "exact_residual"):
            changed = rows.copy()
            changed[offset] = dict(rows[offset])
            original = changed[offset][key]
            changed[offset][key] = original[:-1] + str(int(original[-1], 16) ^ 1)
            yield f"channel{offset} {key}", changed
        for key in ("divergence", "exact_divergence", "inverse_spacing", "exact_norm_squared"):
            changed = rows.copy()
            k = offset + 3
            changed[k] = dict(rows[k])
            if key == "divergence":
                words = rows[k][key].copy()
                words[-1] = "0" * len(words[-1])
                changed[k][key] = words
            elif key == "inverse_spacing":
                changed[k][key] = rows[k][key][::-1]
            else:
                changed[k][key] = "1"
            yield f"projection{k} {key}", changed
