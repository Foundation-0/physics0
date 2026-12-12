"""Exact two-reservoir cycles and steady-flow exergy balances.

Heat and work inputs are magnitudes. The Clausius sum uses signed heat
entering the device. A closed ledger with negative entropy generation is
an obstruction. Malformed ledgers, including energy imbalances, raise ValueError.
"""

from fractions import Fraction as Q
from math import isqrt

_FIELDS = {
    "engine": "th tc t0 qh qc work",
    "refrigerator": "th tc t0 qh qc work",
    "carnot": "th tc t0 swing",
    "otto": "th tc t0 ratio gamma cv",
    "brayton": "th tc t0 ratio gamma cp",
    "regenerative": "th tc t0 ratio gamma cp effectiveness",
    "stirling": "th tc t0 swing cv effectiveness",
    "ericsson": "th tc t0 swing cp effectiveness",
    "exchanger": "th tc t0 heat",
    "throttle": "t0 p_in p_out h_in h_out s_in s_out",
    "mixer": "t0 m_a m_b m_out h_a h_b h_out s_a s_b s_out",
}
KINDS = frozenset(_FIELDS)
_GAMMAS = (Q(5, 3), Q(7, 5), Q(4, 3))


def _check_inputs(kind, x):
    if type(kind) is not str or kind not in KINDS:
        raise ValueError("unknown cycle or process")
    if type(x) is not dict or x.keys() != set(_FIELDS[kind].split()):
        raise ValueError(f"expected fields {_FIELDS[kind]}")
    for name, value in x.items():
        if type(value) is not Q:
            raise ValueError(f"{name} must be a Fraction")
        if name == "effectiveness":
            if not 0 <= value <= 1:
                raise ValueError("effectiveness must lie in [0,1]")
        elif name == "qc" and kind == "engine":
            if value < 0:
                raise ValueError("heat rejection must be nonnegative")
        elif not name.startswith(("h_", "s_")) and value <= 0:
            raise ValueError(f"{name} must be positive")
    if "th" in x and x["th"] <= x["tc"]:
        raise ValueError("expected distinct hot and cold reservoirs")


def _root(n, degree):
    """Exact integer root for positive n. Reject inexact compression factors."""
    if degree in (2, 4):
        candidate = isqrt(n)
        if degree == 4:
            candidate = isqrt(candidate)
    else:
        lo, hi = 1, 1 << ((n.bit_length() + degree - 1) // degree)
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if mid ** degree <= n:
                lo = mid
            else:
                hi = mid
        candidate = lo
    if candidate ** degree != n:
        raise ValueError("isentropic temperature ratio is irrational")
    return candidate


def _compression(kind, x):
    """Return the isentropic temperature multiplier for volume or pressure ratio."""
    g, r = x["gamma"], x["ratio"]
    if g not in _GAMMAS or r <= 1:
        raise ValueError("unsupported heat capacity ratio or compression ratio")
    exponent = g - 1 if kind == "otto" else (g - 1) / g
    a, b = exponent.as_integer_ratio()
    return Q(_root(r.numerator, b), _root(r.denominator, b)) ** a


def _loss(t0, s_gen, exergy_drop):
    lost = t0 * s_gen
    if lost != exergy_drop:
        raise ArithmeticError("exergy and entropy balances disagree")
    status = "obstruction" if s_gen < 0 else "irreversible" if s_gen > 0 else "reversible"
    return dict(status=status, s_gen=s_gen, lost_work=lost, exergy_drop=exergy_drop)


def _flow(kind, x):
    """Adiabatic, no shaft work. All streams use the same h and s references."""
    t0 = x["t0"]
    if kind == "throttle":
        if x["p_in"] <= x["p_out"]:
            raise ValueError("throttling requires a pressure drop")
        streams = ((Q(1), "in"), (-Q(1), "out"))
    else:
        if x["m_a"] + x["m_b"] != x["m_out"]:
            raise ValueError("mass imbalance")
        streams = ((x["m_a"], "a"), (x["m_b"], "b"), (-x["m_out"], "out"))
    dh = sum(m * x["h_" + i] for m, i in streams)
    if dh:
        raise ValueError("enthalpy imbalance")
    s_gen = -sum(m * x["s_" + i] for m, i in streams)
    drop = sum(m * (x["h_" + i] - t0 * x["s_" + i]) for m, i in streams)
    return dict(enthalpy_balance=dh, **_loss(t0, s_gen, drop))


def _cycle(x, qh, qc, work, cooling=False):
    th, tc, t0 = x["th"], x["tc"], x["t0"]
    sign = -1 if cooling else 1
    delta_u = sign * (qh - qc - work)
    if delta_u:
        raise ValueError("cycle violates the first law")
    clausius = sign * (qh / th - qc / tc)
    supply = sign * (qh * (1 - t0 / th) - qc * (1 - t0 / tc))
    result = dict(qh=qh, qc=qc, work=work, delta_u=delta_u, clausius=clausius,
                  **_loss(t0, -clausius, supply - sign * work))
    if cooling:
        limit, actual = tc / (th - tc), qc / work
        factor = th * tc / ((th - tc) * work)
        result.update(cop=actual, carnot_cop=limit)
    else:
        limit, actual = 1 - tc / th, work / qh
        factor = tc / qh
        result.update(eta=actual, carnot_eta=limit)
    # The multiplier is strictly positive, so the signs and zeros coincide.
    result["gap"] = limit - actual
    if result["gap"] != factor * result["s_gen"]:
        raise ArithmeticError("Carnot gap identity failed")
    return result


def _gas_cycle(kind, x):
    """Air-standard cycle with constant capacities and reservoir temperatures."""
    t1, t3 = x["tc"], x["th"]
    cap = x["cv" if kind == "otto" else "cp"]
    scale = _compression(kind, x)
    t2, t4 = t1 * scale, t3 / scale
    if t2 >= t3:
        raise ValueError("no positive heat addition")
    recovered = Q(0)
    if kind == "regenerative":
        if t4 <= t2:
            raise ValueError("exhaust must be hotter than the compressor discharge")
        recovered = x["effectiveness"] * cap * (t4 - t2)
    qh = cap * (t3 - t2) - recovered
    qc = cap * (t4 - t1) - recovered
    work = cap * ((t3 - t4) - (t2 - t1))
    result = _cycle(x, qh, qc, work)
    if not recovered and result["eta"] != 1 - 1 / scale:
        raise ArithmeticError("isentropic efficiency formula failed")
    return dict(scale=scale, t2=t2, t4=t4, recovered=recovered, **result)


def evaluate(kind: str, inputs: dict[str, Q]) -> dict[str, Q | str]:
    """Evaluate a closed ledger or construct one from a specific cycle model."""
    x = inputs
    _check_inputs(kind, x)
    if kind in ("throttle", "mixer"):
        return _flow(kind, x)
    th, tc, t0 = x["th"], x["tc"], x["t0"]
    if kind == "exchanger":
        heat = x["heat"]
        s_gen = heat / tc - heat / th
        drop = heat * (1 - t0 / th) - heat * (1 - t0 / tc)
        return _loss(t0, s_gen, drop)
    if kind in ("engine", "refrigerator"):
        return _cycle(x, x["qh"], x["qc"], x["work"], kind == "refrigerator")
    if kind in ("otto", "brayton", "regenerative"):
        return _gas_cycle(kind, x)

    # Isothermal entropy swing is specified directly. The unregenerated
    # sensible heat must be supplied and rejected by the two reservoirs.
    swing = x["swing"]
    if kind == "carnot":
        return _cycle(x, th * swing, tc * swing, (th - tc) * swing)
    sensible = x["cv" if kind == "stirling" else "cp"] * (th - tc)
    recovered = x["effectiveness"] * sensible
    external = sensible - recovered
    result = _cycle(x, th * swing + external, tc * swing + external, (th - tc) * swing)
    return dict(recovered=recovered, external=external, **result)


def cases():
    """Deterministic rational inputs spanning both laws and the Carnot boundary."""
    reservoirs = dict(th=Q(600), tc=Q(300), t0=Q(300))
    for qc in (500, 700, 400, 0):
        yield "engine", dict(reservoirs, qh=Q(1000), qc=Q(qc), work=Q(1000 - qc))
    for work in (100, 150, 90):
        yield "refrigerator", dict(th=Q(300), tc=Q(250), t0=Q(290), qc=Q(500),
                                   qh=Q(500 + work), work=Q(work))
    yield "carnot", dict(reservoirs, swing=Q(5, 3))
    yield "carnot", dict(reservoirs, th=Q(300) + Q(1, 10**18), swing=Q(7, 9))
    high = dict(reservoirs, th=Q(1500))
    for g in _GAMMAS:
        for base in (Q(2), Q(3, 2)):
            yield "otto", dict(high, gamma=g, ratio=base ** g.denominator, cv=1 / (g - 1))
            yield "brayton", dict(high, gamma=g, ratio=base ** g.numerator, cp=g / (g - 1))
    for eff in (Q(0), Q(1, 2), Q(1)):
        yield "regenerative", dict(high, effectiveness=eff, gamma=Q(7, 5), cp=Q(7, 2),
                                   ratio=Q(4, 3) ** 7)
        yield "stirling", dict(reservoirs, effectiveness=eff, swing=Q(2), cv=Q(5, 2))
        yield "ericsson", dict(reservoirs, effectiveness=eff, swing=Q(2), cp=Q(7, 2))
    yield "exchanger", dict(reservoirs, heat=Q(1200))
    yield "exchanger", dict(reservoirs, th=Q(350), t0=Q(295), heat=Q(25, 3))
    for ds in (Q(1, 4), Q(1, 1000), Q(-1, 8)):
        yield "throttle", dict(t0=Q(300), p_in=Q(9), p_out=Q(1), h_in=Q(100),
                               h_out=Q(100), s_in=Q(2), s_out=2 + ds)
    for s_out in (Q(7, 4), Q(3, 2)):
        yield "mixer", dict(t0=Q(300), m_a=Q(1), m_b=Q(2), m_out=Q(3),
                            h_a=Q(100), h_b=Q(400), h_out=Q(300),
                            s_a=Q(1), s_b=Q(2), s_out=s_out)
