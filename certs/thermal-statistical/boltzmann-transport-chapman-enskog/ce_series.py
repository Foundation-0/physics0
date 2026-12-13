"""Linear shear at unit time step near rho=1, u=0.

Let z represent the spatial derivative along x and s(z) the growth rate.
The linearized streaming and collision equation for unit y momentum is
    [1 + tau (exp(cx z + s) - 1)] g_i = 3 w_i cy.
Reflection in y cancels the density and all other momentum perturbations.
Solve sum(cy g_i) = 1 order by order in z. The fourth-order coefficient
measures truncation in this one mode. A full Burnett closure would also
require other modes and nonlinear terms.
"""

from fractions import Fraction as Q
from itertools import product, zip_longest


# Ascending powers of symbolic tau. The empty tuple is zero.
ONE = (1,)
TAU = (0, 1)


def add(*terms):
    coefficients = [sum(t) for t in zip_longest(*terms, fillvalue=0)]
    while coefficients and coefficients[-1] == 0:
        coefficients.pop()
    return tuple(coefficients)


def scale(k, a):
    return tuple(k * v for v in a) if k else ()


def mul(a, b):
    return add(*((0,) * i + scale(k, b) for i, k in enumerate(a)))


def projection(dimension):
    """Group the y momentum weights by streaming velocity cx."""
    weights = {2: (16, 4, 1), 3: (12, 2, 1)}[dimension]
    projected = {-1: 0, 0: 0, 1: 0}
    for c in product((-1, 0, 1), repeat=dimension):
        norm2 = sum(v * v for v in c)
        if norm2 <= 2:
            projected[c[0]] += Q(weights[norm2] * c[1] ** 2, 12)
    if projected != {-1: Q(1, 6), 0: Q(2, 3), 1: Q(1, 6)}:
        raise ValueError("incorrect transverse quadrature")
    return projected


def response(cx, s):
    """Taylor coefficients of the reciprocal of the bracket multiplying g_i."""
    phase = list(s)
    phase[1] = add(phase[1], (cx,))
    exponential, inverse = [ONE], [ONE]
    for n in range(1, len(phase)):
        # E' = phase' E, then [1 + tau (E - 1)] inverse = 1.
        derivative = add(*(scale(j, mul(phase[j], exponential[n - j]))
                           for j in range(1, n + 1)))
        exponential.append(scale(Q(1, n), derivative))
        product_n = add(*(mul(exponential[j], inverse[n - j])
                          for j in range(1, n + 1)))
        inverse.append(scale(-1, mul(TAU, product_n)))
    return inverse


def residual(weights, s):
    streams = [(w, response(cx, s)) for cx, w in weights.items()]
    return [add(*(scale(w, h[j]) for w, h in streams), (-1,) if j == 0 else ())
            for j in range(len(s))]


def verify(dimension):
    weights = projection(dimension)
    s = [()]  # s(0) = 0 on the hydrodynamic branch.
    for n in range(1, 5):
        # Adding s_n z^n changes the order-n residual by -tau s_n.
        defect = residual(weights, s + [()])[n]
        if defect and defect[0]:
            raise ValueError("non-polynomial shear coefficient")
        s.append(defect[1:])

    shifted = (Q(-1, 2), 1)
    viscosity = scale(Q(1, 3), shifted)
    fourth = scale(Q(1, 9), mul(TAU, mul((-1, 1), shifted)))
    if s != [(), (), viscosity, (), fourth] or any(residual(weights, s)):
        raise ValueError("shear dispersion mismatch")
    for tau, expected in ((Q(3, 4), Q(-1, 192)), (Q(3, 2), Q(1, 12))):
        if sum(v * tau**i for i, v in enumerate(s[4])) != expected:
            raise ValueError("fourth-order witness mismatch")

    # Removing the half-step or suppressing the next shear term must fail.
    for order, wrong in ((2, scale(Q(1, 3), TAU)), (4, ())):
        corrupted = s.copy()
        corrupted[order] = wrong
        if not residual(weights, corrupted)[order]:
            raise ValueError("undetected dispersion defect")


if __name__ == "__main__":
    for d in (2, 3):
        verify(d)
    print("Shear D2Q9 D3Q19: s2=(tau-1/2)/3 s4=tau*(tau-1)*(tau-1/2)/9 mutations=4/4")
