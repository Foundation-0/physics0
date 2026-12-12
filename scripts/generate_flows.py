"""Generate closed-form axial-flow certificates. Radial totals omit pi."""

from fractions import Fraction as Q


def slit(height, mu, g, speed):
    h, u = height, speed
    slope = g * h / (2 * mu) + u / h
    row = {
        "kind": "channel" if not u else ("couette_poiseuille" if g else "couette"),
        "H": str(h), "mu": str(mu), "G": str(g), "U": str(u),
        "profile": ["0", str(slope), str(-g / (2 * mu))],
        "shear_lower": str(g * h / 2 + mu * u / h),
        "shear_upper": str(g * h / 2 - mu * u / h),
        "flux": str(g * h**3 / (12 * mu) + h * u / 2),
        "wall_power": str(mu * u**2 / h - g * h * u / 2),
        "dissipation": str(g**2 * h**3 / (12 * mu) + mu * u**2 / h),
    }
    if g < 0 < u:
        critical = -g * h**2 / (2 * mu)
        ratio = u / critical
        row["onset"] = {
            "critical": str(critical),
            "ratio": str(ratio),
            "backflow_depth": str(h * max(0, 1 - ratio)),
            "regime": "reversed" if ratio < 1 else "critical" if ratio == 1 else "forward",
        }
    return row


def tube(radius, mu, g):
    k = g / (4 * mu)
    return {
        "kind": "pipe", "R": str(radius), "mu": str(mu), "G": str(g),
        "profile": [str(k * radius**2), "0", str(-k)],
        "shear_outer": str(g * radius / 2),
        "flux": str(g * radius**4 / (8 * mu)),
        "wall_power": "0",
        "dissipation": str(g**2 * radius**4 / (8 * mu)),
    }


def annulus(a, b, mu, g, speed):
    # Each pair encodes c + d / log(b/a). Only c and d enter the data.
    k = g / (4 * mu)
    gap = b**2 - a**2
    amplitude = speed + k * gap
    pressure_flux = k * (b**4 - a**4) / 2
    return {
        "kind": "annulus", "a": str(a), "b": str(b), "U": str(speed),
        "mu": str(mu), "G": str(g),
        "profile": [str(k * a**2), str(-k), str(amplitude)],
        "shear_inner": [str(-g * a / 2), str(mu * amplitude / a)],
        "shear_outer": [str(g * b / 2), str(-mu * amplitude / b)],
        "flux": [str(pressure_flux + b**2 * speed), str(-amplitude * gap / 2)],
        "wall_power": [str(-g * b**2 * speed), str(2 * mu * speed * amplitude)],
        "dissipation": [str(g * pressure_flux),
                        str(2 * mu * speed**2 - g * k * gap**2 / 2)],
    }


def rows():
    for length, viscosity in ((Q(1), Q(1)), (Q(3, 2), Q(5, 7)),
                              (Q(7, 11), Q(11, 13)), (Q(1, 4096), Q(17, 3))):
        for gradient in (Q(5, 3), Q(-7, 2)):
            yield slit(length, viscosity, gradient, Q(0))
            yield tube(length, viscosity, gradient)
        for gradient in (Q(0), Q(5, 3)):
            for velocity in (Q(2, 7), Q(-13, 19)):
                yield slit(length, viscosity, gradient, velocity)
        threshold = 7 * length**2 / (4 * viscosity)
        for factor in (Q(1, 4), Q(1, 3), Q(7, 8), Q(4095, 4096),
                       Q(1), Q(4097, 4096), Q(9, 8), Q(3, 2)):
            yield slit(length, viscosity, Q(-7, 2), threshold * factor)

    for inner, outer, viscosity in ((Q(1), Q(2), Q(1)), (Q(1, 3), Q(7, 5), Q(2, 11)),
                                    (Q(1), Q(4097, 4096), Q(17, 3))):
        for gradient, velocity in ((Q(5, 3), Q(0)), (Q(-7, 2), Q(0)),
                                   (Q(0), Q(2, 7)), (Q(-7, 2), Q(3, 5)),
                                   (Q(-7, 2), 7 * (outer**2 - inner**2) / (8 * viscosity))):
            yield annulus(inner, outer, viscosity, gradient, velocity)
