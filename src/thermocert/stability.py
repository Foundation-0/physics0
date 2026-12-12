"""Local stability at fixed amount for fluids, or fixed T,p for mixtures.

For fluids the energy unit is the product of pressure and volume units.
In reduced van der Waals coordinates this makes R = 8/3. Only derivatives
of logarithmic entropy and mixing terms enter the certificates.
"""

from collections.abc import Iterator
from fractions import Fraction as Q


_SCHEMAS = {
    "ideal_gas": {"t", "v", "cv", "r"},
    "van_der_waals": {"t", "v", "cv"},
    "regular_solution": {"t", "x", "r", "omega"},
}
KINDS = frozenset(_SCHEMAS)
Result = dict[str, Q | str]


def _check(condition: bool, relation: str) -> None:
    if not condition:
        raise ArithmeticError(relation)


def _status(curvature: Q, third: Q) -> str:
    if curvature > 0:
        return "stable"
    if curvature < 0:
        return "unstable"
    return "critical" if third == 0 else "spinodal"


def _solution(t: Q, x: Q, r: Q, omega: Q) -> Result:
    """Gibbs curvature for x = n1/(n1+n2), evaluated at n1+n2 = 1."""
    if not 0 < x < 1:
        raise ValueError("composition must be strictly between zero and one")
    y = 1 - x
    rt = r * t
    # g_mix = RT (x log x + y log y) + omega x y.
    gxx = rt / (x * y) - 2 * omega
    gxxx = rt * (1 / y**2 - 1 / x**2)
    gxxxx = 2 * rt * (1 / y**3 + 1 / x**3)

    # Differentiate the two chemical potentials separately. The amount
    # Hessian has a null direction (x,y) from extensivity.
    mu1_x = rt / x - 2 * omega * y
    mu2_x = -rt / y + 2 * omega * x
    h11, h12 = y * mu1_x, -x * mu1_x
    h21, h22 = y * mu2_x, -x * mu2_x
    det = h11 * h22 - h12 * h21
    _check(h12 == h21, "chemical potential reciprocity")
    _check(det == 0 and x * h11 + y * h12 == x * h21 + y * h22 == 0,
           "Gibbs-Duhem null direction")
    _check(h11 + h22 - 2 * h12 == gxx, "fixed-amount projection")
    _check((h11 >= 0 and h22 >= 0) == (gxx >= 0), "mixture minors")
    return {
        "status": _status(gxx, gxxx),
        "g_xx": gxx, "g_xxx": gxxx, "g_xxxx": gxxxx,
        "g_11": h11, "g_12": h12, "g_21": h21, "g_22": h22, "g_det": det,
    }


def _fluid(t: Q, v: Q, cv: Q, r: Q | None = None) -> Result:
    if r is None:
        if v <= Q(1, 3):
            raise ValueError("reduced volume must exceed 1/3")
        d = 3 * v - 1
        p = 8 * t / d - 3 / v**2
        pv = 6 / v**3 - 24 * t / d**2
        pvv = 144 * t / d**3 - 18 / v**4
        pvvv = 72 / v**5 - 1296 * t / d**4
        pt = 8 / d
        sv = Q(8, 3) / (v - Q(1, 3))
        _check(pv * v**3 * d**2 == 6 * (d**2 - 4 * t * v**3),
               "spinodal polynomial")
    else:
        p = r * t / v
        pv, pvv, pvvv = -p / v, 2 * p / v**2, -6 * p / v**3
        pt, sv = p / t, r / v

    # From dS = Cv dT/T + S_v dV and dU = T dS - p dV.
    ss = t / cv
    sv_u = -ss * sv
    vv = -pv - pt * sv_u
    det = ss * vv - sv_u**2
    schur_v = vv - sv_u**2 / ss
    _check(sv == pt and sv_u == -pt * ss, "Helmholtz and energy Maxwell relations")
    _check(schur_v == -pv and det == -ss * pv, "isothermal Schur complement")
    _check((ss > 0 and vv > 0 and det > 0) == (pv < 0), "energy curvature")
    _check((ss >= 0 and vv >= 0 and det >= 0) == (pv <= 0), "energy semidefiniteness")
    status = _status(schur_v, -pvv)
    if status == "critical":
        _check(t == v == p == 1 and pvvv == -9, "critical inflection")
    result: Result = {
        "status": status, "p": p, "dp_dv": pv, "d2p_dv2": pvv, "d3p_dv3": pvvv,
        "dp_dt": pt, "ds_dv": sv,
        "u_ss": ss, "u_sv": sv_u, "u_vv": vv, "u_det": det, "schur_v": schur_v,
    }
    if status != "stable":
        # Direction (dS,dV) = (S_v,1) witnesses a zero or negative second variation.
        _check(ss * sv**2 + 2 * sv_u * sv + vv == -pv <= 0, "instability direction")
        result.update(direction_s=sv, direction_v=Q(1), variation=-pv)
        return result

    # At fixed p, dV/dT = -p_T/p_V. At fixed T, dS/dp = S_V/p_V.
    vt, sp = -pt / pv, sv / pv
    cp = cv + t * sv * vt
    kt, ks = -1 / (v * pv), 1 / (v * vv)
    schur_s = ss - sv_u**2 / vv
    tp_s, vs_p = -sp * t / cp, -sv_u / vv
    _check(vt == -sp, "Gibbs Maxwell relation")
    _check(tp_s == vs_p, "enthalpy Maxwell relation")
    _check(t / cp == schur_s and cp / cv == kt / ks, "isobaric Schur complement")
    _check(cp > cv > 0 and kt > ks > 0, "Le Chatelier-Braun inequalities")
    if r is not None:
        _check(cp - cv == r, "Mayer relation")

    # Hessian of G(T,p) = U - TS + pV. Its inverse relation with the
    # energy Hessian includes the sign change on the pressure coordinate.
    gtt, gtp, gpp = -cp / t, vt, -v * kt
    gdet = gtt * gpp - gtp**2
    _check((gtt * det, gtp * det, gpp * det) == (-vv, -sv_u, -ss),
           "Legendre inverse")
    _check(gtt < 0 and gpp < 0 and gdet * det == 1, "Gibbs concavity")
    result.update(
        cp=cp, cp_minus_cv=cp - cv, kappa_t=kt, kappa_s=ks, schur_s=schur_s,
        dv_dt_p=vt, ds_dp_t=sp, dt_dp_s=tp_s, dv_ds_p=vs_p,
        g_tt=gtt, g_tp=gtp, g_pp=gpp, g_det=gdet,
    )
    return result


def evaluate(kind: str, inputs: dict[str, Q]) -> Result:
    """Certify a homogeneous state. Stability here describes local curvature."""
    if (type(kind) is not str or kind not in KINDS or type(inputs) is not dict
            or inputs.keys() != _SCHEMAS[kind]):
        raise ValueError("unknown equation of state or invalid fields")
    for key, value in inputs.items():
        if type(value) is not Q:
            raise ValueError("all inputs must be fractions")
        if key != "omega" and value <= 0:
            raise ValueError(f"{key} must be positive")
    if kind == "regular_solution":
        return _solution(**inputs)
    return _fluid(**inputs)


def near_spinodal() -> dict[str, Q]:
    """Pick the unstable side by moving just below the spinodal temperature."""
    v = 1 + Q(1, 10**7)
    t = (3 * v - 1)**2 / (4 * v**3) - Q(1, 10**16)
    return {"t": t, "v": v, "cv": Q(4)}


def binary64_slope(t: Q, v: Q) -> float:
    """Diagnostic only. Explicit products specify the order of rounding."""
    x, y = float(v), float(t)
    d = 3 * x - 1
    return 6 / (x * x * x) - 24 * y / (d * d)


def cases() -> Iterator[tuple[str, dict[str, Q]]]:
    for r in (Q(1), Q(8, 3)):
        for v in (Q(1, 2), Q(1), Q(7, 3)):
            yield "ideal_gas", {"t": Q(5, 4), "v": v, "cv": 3 * r / 2, "r": r}
    for v in (Q(2, 3), Q(1), Q(3, 2), Q(2), 1 + Q(1, 10**7)):
        spinodal = (3 * v - 1)**2 / (4 * v**3)
        for t in (Q(9, 10), spinodal, Q(6, 5)):
            yield "van_der_waals", {"t": t, "v": v, "cv": Q(4)}
    yield "van_der_waals", near_spinodal()
    for x in (Q(1, 5), Q(1, 3), Q(1, 2), Q(2, 3), Q(4, 5)):
        for omega in (Q(5, 2), 1 / (2 * x * (1 - x))):
            yield "regular_solution", {"t": Q(1), "x": x, "r": Q(1), "omega": omega}
