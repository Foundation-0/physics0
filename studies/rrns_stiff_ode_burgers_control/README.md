# Stiff Probability-Flow Training, Burgers-Galerkin Control, and Redundant-RNS Wrap-Guard

Self-contained CPU study bundle for closed-loop adjoint training through stiff contractive dynamics, inverse optimal control of a skew-symmetric Burgers-Galerkin system, and exact residue-number-system (RNS) wrap detection with automatic modulus promotion.

`WEIGHTS=0` for this bundle: no model weights are stored or written, the pure-standard-library verifier uses no third-party packages and touches no GPU, and no files outside this directory are required.

## Results

1. **Stiff probability-flow / Neural-ODE closed-loop training (`T = 512..1024`, `alpha = 63/64`, `90` iterations).**
   Uncheckpointed reverse-time `FP64` diverges by `3.94e9x` at `T = 1024` (exact rational floor `(64/63)^1024 = 1.008e7`, i.e. `1.01e7x`), and checkpointed `FP64` stalls at stiffness `k = 1e13` (`param_rel_err = 1.0`). Bijective collision-tape RNS reverses the flow with `0.0` exact error using `0.0342` bits/component (`1,872x` below `FP64` checkpoint memory) at `T = 512` and `0.0964` bits/component (`664x` below `FP64`) at `T = 1024`, converging to `2.46e-4` parameter error while loss drops from `1.7e-1` to `9.2e-9`.
2. **Stiff Burgers-Galerkin optimal control (`T = 512`, `100` Adam iterations).**
   The skew-symmetric triadic advection has exact rational energy power `0` (`C01`), and the discrete adjoint matches central finite differences to `2e-10`. `BF16`, `FP32`, and checkpointed `FP64` stall (`param_rel_err = 1.00`) while reverse-ODE `FP64` diverges (`1.08`). `Hybrid_L10_Tape` reduces loss from `7.61` to `1.59e-6` and recovers the target forcing `phi*` to relative error `8.36e-4`.
3. **Exact `L10` wrap wall and Redundant-RNS (`[157, 163]`) plus top-digit canary auto-promotion.**
   Unguarded `L10` (`78.1`-bit modulus product) silently wraps at `82.6b` (`98.2%` parameter error) and `106.6b` (`100%` error). The wrap guard triggers on step `0` with `0` corrupted updates applied and promotes `L10 -> L12` (`93.27b`, `82.6b` case) and `L10 -> L12 -> L16` (`123.07b`, `106.6b` case), restoring `4.85e-4` parameter error.
4. **Co-adaptive conjunctive `min` meta-rubric.**
   Frozen-speed and frozen-memory rubrics Goodhart on broken `BF16_Ckpt` (`R_HBoK = 0.6892`) and silently wrapping `Unguarded_L10_Tape` (`R_HBoK = 0.8043`), respectively. The conjunctive-`min` policy selects `AutoPromoted_Hybrid_Tape_RNS` with `R_HBoK = 1.0000`, `2.64x` baseline end-to-end cost, and `0.0005x` activation memory.

## Contents

- `rns_adjoint_stiff_training_bench.py`: training, control, wrap-guard, and meta-rubric benchmark (`numpy` and CPU `torch` required only to re-run the benchmark; sets `CUDA_VISIBLE_DEVICES=""` itself and refuses to run if CUDA is visible).
- `rns_stiff_training_results.json`: bundled telemetry, convergence metrics, and exact integer wrap-around witnesses.
- `verify_rns_stiff_training_stdlib.py`: independent zero-shared-code standard-library oracle in exact `int` and `Fraction` arithmetic, with 4 positive checks (`C01..C04`) and 5 adversarial negative traps (`T01..T05`).
- `RNS_STIFF_TRAINING_WRAPGUARD_REPORT.md`: detailed result tables and analysis.
- `SHA256SUMS.txt`: SHA-256 digests for the files in this directory.

## Replay and verification

Run from this directory on CPU (`WEIGHTS=0`, `CUDA_VISIBLE_DEVICES=""`):

```sh
CUDA_VISIBLE_DEVICES="" WEIGHTS=0 python3 -I -B verify_rns_stiff_training_stdlib.py
CUDA_VISIBLE_DEVICES="" WEIGHTS=0 python3 -I -O -B verify_rns_stiff_training_stdlib.py
CUDA_VISIBLE_DEVICES="" WEIGHTS=0 python3 -I -B -W error verify_rns_stiff_training_stdlib.py
```

All three modes exit with code `0`, produce empty stderr, and emit byte-identical stdout:

- Stdout SHA-256: `71113beb85d0050d10c4a0f67d5d8e86eb079593dc2865dbac3d5212362092c3`
- Summary line: `SUMMARY: PASS=4/4 FAIL=0 TRAPS=5/5 PAYLOAD_SHA=8caef95d2339`

To regenerate `rns_stiff_training_results.json` (requires `numpy` and CPU-only `torch`, writes into this directory):

```sh
CUDA_VISIBLE_DEVICES="" python3 -B rns_adjoint_stiff_training_bench.py
```

## Status and scope

- Computed and cross-checked by two implementations (benchmark and independent standard-library oracle); negative traps confirm the checks detect silent CRT wraparound, reverse-ODE amplification, non-contractive blowup (`alpha = 1.02` — precision alone does not cure dynamical instability), zero-bit tape loss, and frozen-rubric Goodhart selection.
- Numerical stiffness results are finite-size computational evidence for the tested regimes, not a continuum PDE proof. No review by a person is recorded.
