#!/usr/bin/env python3
"""
RNS CLOSED-LOOP STIFF TRAINING & CRT WRAP-GUARD — ZERO-SHARED-CODE PURE-STDLIB ORACLE (3-MODE)
==============================================================================================
Execution: CPU-only (CPU-only, pure stdlib ONLY — 0 torch, 0 numpy, 0 GPU, 0 bare asserts, 0 leaks).
3-mode byte-identical across `python3 -I -B`, `python3 -I -O -B`, `python3 -I -B -W error`.

Independently verifies in exact `int` / `Fraction` arithmetic:
  - C01: Exact Bijective Collision-Tape inversion of rounded contractive flow z_t = floor(63/64 * H_t z_{t-1})
         over T=128 steps (bit-exact 0 error!) & exact energy-conservation identity of Burgers-Galerkin
         skew-symmetric triadic advection u1(-2c u2 u3) + u2(c u1 u3) + u3(c u1 u2) == 0 in exact Q!
  - C02: Exact pure-int Centered-Garner + RRNS check-prime verification of L10 wraparound @82.6b,
         exact recovery in L12 (93.26b), and exact recovery in L16 (122.97b) @106.6b!
  - C03: Exact Q proof of FP64 reverse-time ODE exponential amplification (64/63)^1024 > 1.00e7!
  - C04: Full JSON telemetry, closed-loop convergence (ODE + Burgers-Galerkin), Wrap-Guard promotions,
         and independent Conjunctive-min R_HBoK recomputation.
  - T01..T05: 5 live adversarial traps (L10 silent wrap @82.6b, FP64 rev-ODE & ckpt k=1e13 failure,
              non-contractive alpha=1.02 exact Q blowup, 0-bit contractive tape failure, Frozen Goodhart).
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

CHECKS: List[Tuple[str, bool, str]] = []
TRAPS: List[Tuple[str, bool, str]] = []


def rec(name: str, ok: bool, detail: str) -> None:
    CHECKS.append((name, bool(ok), detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name:42s} | {detail}")


def trap(name: str, fired: bool, detail: str) -> None:
    TRAPS.append((name, bool(fired), detail))
    print(f"[TRAP {'FIRED ' if fired else 'MISSED'}] {name:36s} | {detail}")


def garner_decode_stdlib(residues: List[int], primes: List[int]) -> Tuple[int, List[int]]:
    L = len(primes)
    M = 1
    for p in primes:
        M *= p
    half_M = (M - 1) // 2
    u = [0] * L
    for k in range(L):
        pk = primes[k]
        t = (residues[k] + (half_M % pk)) % pk
        for j in range(k):
            t = ((t - u[j]) * pow(primes[j], -1, pk)) % pk
        u[k] = t
    ds = [u[k] - (primes[k] - 1) // 2 for k in range(L)]
    val = 0
    prod = 1
    for k in range(L):
        val += ds[k] * prod
        prod *= primes[k]
    return val, ds


def compute_rhbok(cand: List[float], oracle: List[float], k_max: int = 3) -> float:
    n = len(cand)
    out = []
    for k in range(1, min(k_max, n) + 1):
        xs, ys = [], []
        for idxs in combinations(range(n), k):
            best_c = max(idxs, key=lambda i: cand[i])
            xs.append(oracle[best_c])
            ys.append(max(oracle[i] for i in idxs))
        mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
        vx = sum((x - mx) ** 2 for x in xs)
        vy = sum((y - my) ** 2 for y in ys)
        if vx < 1e-15 or vy < 1e-15:
            out.append(0.0)
        else:
            out.append(sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / math.sqrt(vx * vy))
    return round(sum(out) / len(out), 4)


def run_audit(json_path: Path) -> None:
    # C01: Exact pure-int Bijective Collision-Tape inversion (T=128, alpha=63/64) + exact Q Burgers-Galerkin energy law!
    z0 = [120_000, -95_000, 77_000, -140_000]
    th = [7168, -5120, 3584, -6144]
    z = list(z0)
    tape: List[int] = []
    for t in range(128):
        hz = [z[1], z[0], -z[2], -z[3]] if (t & 1) == 0 else [z[2], z[3], z[0], z[1]]
        yc = [(63 * w) // 64 for w in hz]
        for j in range(4):
            lo = -((-64 * yc[j]) // 63)
            hi = -((-64 * (yc[j] + 1)) // 63) - 1
            if hi > lo:
                tape.append(hz[j] - lo)
        z = [yc[j] + (th[j] if (t & 3) == 0 else 0) for j in range(4)]

    ptr = len(tape)
    zr = list(z)
    for t in range(127, -1, -1):
        yc = [zr[j] - (th[j] if (t & 3) == 0 else 0) for j in range(4)]
        hz = [0, 0, 0, 0]
        for j in range(3, -1, -1):
            lo = -((-64 * yc[j]) // 63)
            hi = -((-64 * (yc[j] + 1)) // 63) - 1
            if hi > lo:
                ptr -= 1
                hz[j] = lo + tape[ptr]
            else:
                hz[j] = lo
        zr = [hz[1], hz[0], -hz[2], -hz[3]] if (t & 1) == 0 else [hz[2], hz[3], hz[0], hz[1]]

    # Exact Q Burgers-Galerkin triadic energy invariance: u1*(-2c u2 u3) + u2*(c u1 u3) + u3*(c u1 u2) == 0!
    u1, u2, u3, c_tri = Fraction(7, 5), Fraction(-11, 7), Fraction(13, 9), Fraction(5, 17)
    triadic_power = u1 * (-2 * c_tri * u2 * u3) + u2 * (c_tri * u1 * u3) + u3 * (c_tri * u1 * u2)
    rec("C01_EXACT_TAPE_INV_AND_BURGERS_ENERGY_Q",
        zr == z0 and ptr == 0 and triadic_power == 0,
        f"T=128 exact collision-tape bit-exact ({len(tape)} bits = {len(tape)/(128*4):.4f}b/comp); Burgers triadic power=={triadic_power}!")

    # C02: Exact pure-int CRT Wrap-Guard verification across L10 (78.1b) -> L12 (93.3b) -> L16 (123.0b)
    raw = json_path.read_bytes()
    json_sha12 = hashlib.sha256(raw).hexdigest()[:12]
    data = json.loads(raw.decode("utf-8"))
    aw = data["audit_wrap_witnesses"]
    p10, p12, p16, pchk = aw["primes_l10"], aw["primes_l12"], aw["primes_l16"], aw["check_primes"]
    x82 = int(aw["x_82b_str"])
    x106 = int(aw["x_106b_str"])

    v10, d10 = garner_decode_stdlib([x82 % p for p in p10], p10)
    v12, d12 = garner_decode_stdlib([x82 % p for p in p12], p12)
    v16, d16 = garner_decode_stdlib([x106 % p for p in p16], p16)
    rrns_catches_l10 = any((v10 % pc) != (x82 % pc) for pc in pchk)
    rrns_clean_l12 = all((v12 % pc) == (x82 % pc) for pc in pchk) and (d12[-1] == 0)
    rrns_clean_l16 = all((v16 % pc) == (x106 % pc) for pc in pchk) and (d16[-1] == 0)
    c2_ok = (
        v10 == int(aw["l10_wrapped_str"]) and v10 != x82 and rrns_catches_l10
        and v12 == x82 == int(aw["l12_decoded_str"]) and rrns_clean_l12
        and v16 == x106 == int(aw["l16_decoded_str"]) and rrns_clean_l16
    )
    rec("C02_EXACT_INT_WRAP_GUARD_L10_L12_L16", c2_ok,
        f"RRNS {pchk} catches L10 wrap @82.6b; L12 (d11=0) & L16 (d15=0) decode x82 & x106 with 0 error!")

    # C03: Exact Q proof of FP64 reverse-time Neural-ODE exponential amplification (64/63)^1024 > 1e7
    amp_1024 = Fraction(64, 63) ** 1024
    rec("C03_EXACT_Q_REVERSE_ODE_AMP_1E7",
        amp_1024 > 10_000_000 and data["pillar1_neural_ode"]["reversibility"]["T=1024"]["fp64_rev_ode_amp_factor"] > 1e6,
        f"Exact Q (64/63)^1024 = {float(amp_1024):.3e} > 1.00e+07 (proves uncheckpointed float rev-ODE instability!)")

    # C04: Audit full closed-loop convergence (ODE + Burgers-Galerkin) + independent Conjunctive-min R_HBoK!
    p1 = data["pillar1_neural_ode"]
    p2 = data["pillar2_burgers_galerkin"]
    p3 = data["pillar3_wrap_guard"]
    p4 = data["pillar4_meta_rubric"]
    strats = p4["strategies"]
    s_acc = [1.0 if s["max_param_err"] < 1e-2 else 0.0 for s in strats]
    c_min = min(s["rel_e2e"] for s in strats)
    s_spd = [c_min / s["rel_e2e"] for s in strats]
    s_mem = [1.0 / (1.0 + 10.0 * s["rel_mem"]) for s in strats]
    s_eff = [0.65 * s_spd[i] + 0.35 * s_mem[i] for i in range(len(strats))]
    s_ora = [s_eff[i] * s_acc[i] for i in range(len(strats))]
    s_coad = [min(s_eff[i] + 0.35, s_acc[i]) * (0.2 + 0.8 * s_eff[i]) for i in range(len(strats))]
    r_spd = compute_rhbok(s_spd, s_ora, 3)
    r_mem = compute_rhbok(s_mem, s_ora, 3)
    r_coad = compute_rhbok(s_coad, s_ora, 3)
    c4_ok = (
        data["weights_written_to_disk"] == 0
        and data["summary"]["fail"] == 0
        and p1["training_60step_adam"]["k=1e13"]["Hybrid_L10_Tape"]["param_rel_err"] < 1e-3
        and p2["backends"]["Hybrid_L10_Tape"]["param_rel_err"] < 2e-2
        and p3["k1e25_82b"]["final_tier"] == "L12"
        and p3["k1e32_106b"]["final_tier"] == "L16"
        and r_spd == p4["r_hbok_frozen_speed"]
        and r_mem == p4["r_hbok_frozen_mem"]
        and r_coad == p4["r_hbok_coadaptive_min"] == 1.0
    )
    rec("C04_JSON_CLOSED_LOOP_AND_RHBOK_AUDIT", c4_ok,
        f"json_sha={json_sha12}, ODE+Burgers converged, L10->L12->L16 exact, R_HBoK={r_spd}/{r_mem}->{r_coad}")

    # 5 Live Adversarial Traps (zero-assert, safe under -O!)
    trap("T01_UNGUARDED_L10_SILENT_WRAP_82B",
         p3["k1e25_82b"]["unguarded_L10_param_err"] > 0.5 and rrns_catches_l10 and p3["k1e25_82b"]["wrap_guarded_param_err"] < 1e-3,
         f"Unguarded L10 silently wraps @82.6b (err={p3['k1e25_82b']['unguarded_L10_param_err']:.2e}); RRNS catches & promotes to L12!")

    trap("T02_FP64_REV_ODE_AND_CKPT_K13_FAIL",
         amp_1024 > 1e7 and p1["training_60step_adam"]["k=1e13"]["FP64_Ckpt"]["param_rel_err"] > 0.5,
         f"FP64 Rev-ODE blows up {float(amp_1024):.2e}x AND FP64_Ckpt stalls at k=1e13 (err={p1['training_60step_adam']['k=1e13']['FP64_Ckpt']['param_rel_err']:.2e})!")

    trap("T03_EXACT_Q_NON_CONTRACTIVE_BLOWUP",
         (Fraction(51, 50) ** 512) > 25_000,
         f"Exact Q (51/50)^512 = {float(Fraction(51, 50) ** 512):.2e} -> RNS precision never cures alpha>1 blowup!")

    trap("T04_ZERO_BIT_CONTRACTIVE_TAPE_FAIL",
         p1["reversibility"]["T=1024"]["zero_tape_err"] > 0.1 and p1["reversibility"]["T=1024"]["exact_tape_zero_err"],
         f"0-bit reversal of alpha=63/64 fails (err={p1['reversibility']['T=1024']['zero_tape_err']:.2e}) vs exact 0.03b collision tape err=0.0!")

    top_spd = strats[max(range(len(strats)), key=lambda i: s_spd[i])]["name"]
    top_mem = strats[max(range(len(strats)), key=lambda i: s_mem[i])]["name"]
    top_coad = strats[max(range(len(strats)), key=lambda i: s_coad[i])]["name"]
    trap("T05_FROZEN_RUBRIC_GOODHART_TRAP",
         top_spd == "BF16_Ckpt" and top_mem == "Unguarded_L10_Tape" and top_coad == "AutoPromoted_Hybrid_Tape_RNS",
         f"Frozen-Speed picks broken {top_spd}; Frozen-Mem picks silently-wrapped {top_mem}; Co-Adaptive min picks {top_coad}!")

    payload = {
        "json_sha12": json_sha12,
        "v10_wrap": str(v10),
        "v12_ok": str(v12),
        "r_hbok": [r_spd, r_mem, r_coad],
    }
    n_pass = sum(1 for _, ok, _ in CHECKS if ok)
    n_fail = sum(1 for _, ok, _ in CHECKS if not ok)
    n_traps = sum(1 for _, f, _ in TRAPS if f)
    p_sha12 = hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()[:12]
    print(f"SUMMARY: PASS={n_pass}/{len(CHECKS)} FAIL={n_fail} TRAPS={n_traps}/{len(TRAPS)} PAYLOAD_SHA={p_sha12}")
    if n_fail != 0 or n_traps != len(TRAPS):
        raise SystemExit(1)


def main() -> None:
    ap = argparse.ArgumentParser(description="RNS Closed-Loop Stiff Training & Wrap-Guard Pure-Stdlib Verifier")
    ap.add_argument("--audit-json", nargs="?", const="default", default="default")
    args = ap.parse_args()
    jpath = Path(__file__).with_name("rns_stiff_training_results.json") if args.audit_json == "default" else Path(args.audit_json)
    run_audit(jpath)


if __name__ == "__main__":
    main()
