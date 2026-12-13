"""Reference integer kernels. No native bindings or fixed-width intermediates."""


def grid(w, h, u, v):
    """Compute net outward flux and CCW circulation on every unit cell."""
    div, curl = [], []
    for y in range(h):
        row = y * w
        above = (y + 1) % h * w
        below = (y - 1) % h * w
        for x in range(w):
            k = row + x
            div.append(u[row + (x + 1) % w] + v[above + x] - u[k] - v[k])
            curl.append(u[below + x] + v[k] - u[k] - v[row + (x - 1) % w])
    return div, curl


def pairs(tx, ty, xs, ys, strengths):
    """Return two numerators and the common denominator per interaction."""
    horizontal, vertical, square = [], [], []
    for x, y, strength in zip(xs, ys, strengths, strict=True):
        distance = (x - tx) ** 2 + (y - ty) ** 2
        if not distance:
            raise ValueError("coincident pair")
        horizontal.append((y - ty) * strength)
        vertical.append((tx - x) * strength)
        square.append(distance)
    return horizontal, vertical, square
