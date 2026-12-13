"""First Sonine projection for elastic, isotropically distributed binary pairs.

Normalize one-particle thermal variance to 1. The modes are A = vx vy and
B = vx (|v|^2 - 5)/2. Only the ratio of the two collision brackets is
needed. A common positive collision integral cancels.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product

D = range(3)
A = {(0, 1): 1}
B = {(0, j, j): Q(1, 2) for j in D}
B[0,] = Q(-5, 2)


def gaussian(word):
    # One index per velocity factor. Pair independent standard normal factors.
    if not word:
        return 1
    return sum(gaussian(word[1:i] + word[i+1:]) for i in range(1, len(word))
               if word[i] == word[0])


def inner(left, right):
    return sum(a*b*gaussian(x+y) for x, a in left.items() for y, b in right.items())


def jump(mode):
    """Collect pair changes as G monomials times T_ij.

    Expand mode(G+r)+mode(G-r) with center G and half-relative velocity r.
    Terms with no r cancel between post and pre, odd powers cancel within
    each pair, and quadratic r_i r_j changes by T_ij. Eliminate T_zz by
    elastic energy conservation.
    """
    terms = defaultdict(int)
    for word, factor in mode.items():
        for choice in product((0, 1), repeat=len(word)):
            m = tuple(j for j, use in zip(word, choice) if not use)
            r = tuple(sorted(j for j, use in zip(word, choice) if use))
            if len(r) == 2:
                if r == (2, 2):
                    for j in (0, 1):
                        terms[m, (j, j)] -= 2*factor
                else:
                    terms[m, r] += 2*factor
    return {key: v for key, v in terms.items() if v}


def covariance(i, j, k, l):
    # Isotropic covariance of a traceless symmetric T up to an overall
    # positive factor. Choose <T_xy^2>=1 to fix that factor.
    return (int(i == k and j == l) + int(i == l and j == k)
            - Q(2, 3)*(i == j and k == l))


def bracket(terms):
    # G is independent of the relative motion and has variance 1/2.
    return sum(a*b*gaussian(g+h)*Q(1, 2)**(len(g+h)//2)*covariance(*ij, *kl)
               for (g, ij), a in terms.items() for (h, kl), b in terms.items())


def verify(shear, heat):
    invariants = [{(): 1}, *({(j,): 1} for j in D), {(j, j): 1 for j in D}]
    for mode in (shear, heat):
        if any(inner(mode, inv) for inv in invariants):
            raise ValueError("mode contains a conserved component")
    if any(sum(covariance(i, i, k, l) for i in D) for k, l in product(D, repeat=2)):
        raise ValueError("trace in scattering covariance")
    sa, sb = jump(shear), jump(heat)
    if sa != {((), (0, 1)): 2} or sb != {((j,), (0, j)): 2 for j in D}:
        raise ValueError("pair jump")
    na, nb = inner(shear, shear), inner(heat, heat)
    da, db = bracket(sa), bracket(sb)
    if (na, nb, da, db) != (1, Q(5, 2), 4, Q(20, 3)):
        raise ValueError("Sonine norm or bracket")
    # Single-mode projection: each coefficient is norm squared / rate,
    # where rate = collision bracket / norm squared.
    rate_ratio = (db/nb) / Q(da, na)
    cp = 1 + Q(sum(gaussian((j, j)) for j in D), 2)
    single = nb/na
    conductivity = single/rate_ratio
    if (conductivity, cp/conductivity, cp/single) != (Q(15, 4), Q(2, 3), 1):
        raise ValueError("transport projection")


if __name__ == "__main__":
    verify(A, B)
    for mutant in ({**B, (0,): -2}, {k: -v for k, v in B.items()}):
        try:
            verify(A, mutant)
        except ValueError:
            continue
        raise ValueError("missed heat mode corruption")
    print("Sonine norms=1,5/2 brackets=4,20/3 Pr=2/3 BGK=1 mutations=2/2")
