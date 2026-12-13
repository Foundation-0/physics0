"""Polynomial identities for active boosts in (t,x,y). The z axis is fixed.

The grid is a proof by interpolation. All expressions are integer polynomials
in the two half-rapidities x,y after clearing denominators. Each single boost
has degree at most two in its own variable. Products of different boosts, the
collinear formulas and the rotation numerators have bidegree at most (2,2).
The effective boost numerators and quadratic norms have bound (4,4). Thus
each side of the factorization has bound (6,6), the largest bound used.

At each of seven y values, seven distinct x roots force every difference
to vanish identically in x. Each coefficient then has seven y roots, so
it too vanishes identically. Even x,y = ±1 are valid polynomial probes.
The physical domain |x|,|y| < 1 makes all denominators strictly positive.
"""

from itertools import product


def multiply(left, right):
    return tuple(tuple(sum(a * b for a, b in zip(row, col)) for col in zip(*right))
                 for row in left)


def scale(k, matrix):
    return tuple(tuple(k * v for v in row) for row in matrix)


def along_x(a, s, d):
    return ((a, s, 0), (s, a, 0), (0, 0, d))


def certify(x, y):
    def equal(label, lhs, rhs):
        if lhs != rhs:
            raise ValueError(f"{label} failed at {(x, y)}: {lhs} != {rhs}")

    # (gamma, gamma*beta) = (a,s)/d and (b,t)/e.
    a, s, d = 1 + x*x, 2*x, 1 - x*x
    b, t, e = 1 + y*y, 2*y, 1 - y*y
    equal("unit norm x", a*a - s*s, d*d)
    equal("unit norm y", b*b - t*t, e*e)

    # The composed half-rapidity is h/c. Its velocity is
    # (s/a + t/b)/(1 + (s/a)(t/b)) = (sb + at)/(ab + st).
    h, c = x + y, 1 + x*y
    k = d*e
    equal("closure", c*c - h*h, k)
    equal("Einstein addition", (2*h*c, c*c + h*h), (s*b + a*t, a*b + s*t))
    bx = along_x(a, s, d)
    equal("collinear product", multiply(bx, along_x(b, t, e)),
          along_x(c*c + h*h, 2*h*c, c*c - h*h))

    # m/k = B_y B_x. Reversing order transposes the product.
    by = ((b, 0, t), (0, e, 0), (t, 0, b))
    m = multiply(by, bx)
    rev = multiply(bx, by)
    equal("reverse order", rev, tuple(zip(*m)))
    g, p, q = a*b, b*s, d*t
    equal("forward time column", rev[0], (g, e*s, a*t))
    equal("reverse time column", m[0], (g, p, q))
    # Divide the spatial differences by g for the velocity differences.
    equal("velocity order", (rev[0][1] - p, rev[0][2] - q), (-2*s*y*y, 2*t*x*x))
    equal("commutator yx", m[2][1] - rev[2][1], 4*x*y)

    # Right boost B with (gamma, gamma*beta_vec) = (g,p,q)/k.
    # Its spatial block is I + (p,q)(p,q)^T / (k*(g+k)).
    equal("effective norm", g*g - p*p - q*q, k*k)
    w = g + k
    boost = ((g*w, p*w, q*w), (p*w, k*w + p*p, p*q), (q*w, p*q, k*w + q*q))

    # Rotation R has (cos,sin) = (r,z)/w. The tangent is z/r.
    r, z = a*e + b*d, s*t
    equal("rotation norm", r*r + z*z, w*w)
    equal("tangent factors", (z, r), (4*x*y, 2*(1 - x*x*y*y)))
    equal("extra denominator term", g - k, 2*(x*x + y*y))
    rotation = ((w, 0, 0), (0, r, -z), (0, z, r))
    # (w R) (kw B) = w² (k M).
    equal("Wigner factorization", multiply(rotation, boost), scale(w*w, m))


if __name__ == "__main__":
    grid = range(-3, 4)
    for point in product(grid, repeat=2):
        certify(*point)
    print("Polynomial identities PASS (bidegree <= (6,6), 7 x 7 exact grid)")
