"""Normal-ordered differential operators on the punctured three-dimensional space."""

from collections import defaultdict
from fractions import Fraction as F
from math import comb

# A monomial is x^a y^b z^c rho^t g^s D_x^u D_y^v D_z^w.
# rho = |r|, g = mk/hbar^2, and D_i acts on everything to its right.
UNIT = (0,) * 8
AXES = range(3)


def shift(key, index, amount=1):
    return key[:index] + (key[index]+amount,) + key[index+1:]


def derivative(i, terms):
    """Left composition by D_i, including the product rule."""
    out = defaultdict(int)
    for key, value in terms.items():
        out[shift(key, i+5)] += value
        if key[i]:
            out[shift(key, i, -1)] += key[i]*value
        if key[3]:
            out[shift(shift(key, 3, -2), i)] += key[3]*value
    return out


class Op(dict):
    def __add__(self, other):
        out = self.copy()
        for key, v in other.items():
            out[key] = out.get(key, 0) + v
        return Op((key, v) for key, v in out.items() if v)

    def __sub__(self, other):
        return self + (-1)*other

    def __rmul__(self, factor):
        return Op((k, factor*v) for k, v in self.items())

    def __mul__(self, other):
        result = defaultdict(int)
        for key, factor in self.items():
            terms = other
            for axis, power in enumerate(key[5:]):
                for _ in range(power):
                    terms = derivative(axis, terms)
            for term, coeff in terms.items():
                powers = tuple(a+b for a, b in zip(key[:5], term[:5])) + term[5:]
                result[powers] += coeff*factor
        return Op((key, v) for key, v in result.items() if v)

    def reduced(self):
        """Clear common radial denominators, expand every remaining rho²."""
        if not self:
            return {}
        floor = min(key[3] for key in self)
        out = defaultdict(int)
        for (x, y, z, t, *rest), v in self.items():
            power, parity = divmod(t-floor, 2)
            for i in range(power+1):
                for j in range(power-i+1):
                    key = (x+2*i, y+2*j, z+2*(power-i-j), parity, *rest)
                    out[key] += v * comb(power, i) * comb(power-i, j)
        return {k: v for k, v in out.items() if v}


def cross(a, b):
    return tuple(a[i]*b[j] - a[j]*b[i] for i, j in ((1, 2), (2, 0), (0, 1)))


def dot(a, b):
    return sum((x*y for x, y in zip(a, b)), Op())


def bracket(a, b):
    return a*b - b*a


def verify():
    one = Op({UNIT: 1})
    r = [Op({shift(UNIT, i): 1}) for i in AXES]
    D = [Op({shift(UNIT, i+5): 1}) for i in AXES]
    potential = Op({shift(shift(UNIT, 4), 3, -1): 1})  # g/rho
    inverse_square = Op({shift(UNIT, 3, -2): 1})
    g2 = Op({shift(UNIT, 4, 2): 1})
    H = (-1)*dot(D, D) - 2*potential  # 2mH_physical/hbar²
    R = cross(r, D)                    # L = -i hbar R
    left, right = cross(D, R), cross(R, D)
    B = [F(1, 2)*(right[i]-left[i]) - potential*r[i] for i in AXES]  # A/hbar²
    L2 = (-1)*dot(R, R)
    checks = 0

    def zero(op, identity):
        nonlocal checks
        residual = op.reduced()
        if residual:
            raise ValueError(f"{identity}: residual {residual}")
        checks += 1

    for i in AXES:
        j, k = (i+1) % 3, (i+2) % 3
        zero(bracket(H, R[i]), "rotation invariance")
        zero(bracket(H, B[i]), "LRL conservation")
        zero(bracket(R[i], R[j]) + R[k], "rotation bracket")
        zero(bracket(B[i], B[j]) + H*R[k], "LRL bracket")
        zero(bracket(R[i], B[j]) + B[k], "vector bracket +")
        zero(bracket(R[i], B[k]) - B[j], "vector bracket -")
        zero(bracket(R[i], B[i]), "parallel bracket")
        zero(bracket(inverse_square, R[i]), "central perturbation")
        if not bracket(inverse_square, B[i]).reduced():
            raise ValueError("missing quantum perturbation obstruction")

    zero(dot(R, B), "L dot A")
    zero(dot(B, R), "A dot L")
    zero(dot(B, B) - g2 - H*(L2 + one), "quantum norm")
    # Omitting symmetrization or the unit Casimir correction must fail.
    faults = (bracket(H, (-1)*left[0] - potential*r[0]),
              dot(B, B) - g2 - H*L2, bracket(B[0], B[1]) - H*R[2])
    for op in faults:
        try:
            zero(op, "mutant")
        except ValueError:
            continue
        raise ValueError("operator mutation survived")
    return dict(identities=checks, broken_components=3, mutations=len(faults))
