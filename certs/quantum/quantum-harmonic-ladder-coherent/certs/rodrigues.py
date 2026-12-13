"""Sparse differentiation of a polynomial times exp(-x²)."""


def rodrigues(n: int) -> list[int]:
    """Return ascending coefficients of (-1)^n exp(x²) D^n exp(-x²)."""
    if n < 0:
        raise ValueError("negative derivative order")
    # Strip the Gaussian factor after each differentiation. The polynomial
    # multiplier changes from P to P' - 2xP by the product rule.
    terms = {0: 1}
    for _ in range(n):
        out = {}
        for k, c in terms.items():
            if k:
                out[k - 1] = out.get(k - 1, 0) + k * c
            out[k + 1] = out.get(k + 1, 0) - 2 * c
        terms = out
    return [(-1)**n * terms.get(k, 0) for k in range(n + 1)]
