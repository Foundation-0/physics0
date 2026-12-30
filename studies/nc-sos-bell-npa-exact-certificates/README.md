# Exact-rational noncommutative SOS certificates for Bell, contextuality, NPA and DI randomness

This study holds 24 machine-readable certificates that prove exact rational bounds for Bell
inequalities, contextuality scenarios, levels of the NPA hierarchy and device-independent
randomness.

Each certificate is a sum-of-squares identity in a noncommutative quotient algebra, checked
coefficient by coefficient with integer and rational arithmetic only. No floating point appears
anywhere in the proof path.

Every bound was re-proved by a second checker that shares no code with the first, and 1,140
deliberate corruptions were all rejected.

## What is included

- `certificates/`: 24 JSON certificates (12 A-family, 9 B-family, 3 C-family). Eight prove sharp
  equalities; sixteen certify exact rational intervals [L, U].

- `verify_nc_sos_bell.py`: the trusted verifier. Python standard library only.

- `independent_recheck.py`: a second checker with its own parser, algebra and PSD kernels.

- `mutate_nc_sos_bell.py`: 1,140 adversarial mutants across 202 classes, all rejected for the
  reason their class targets.

- `generate_nc_sos_bell.py`, `nc_sdp_core.py`, `nc_realize.py`: the untrusted generator. It uses
  floating-point SDP solvers by design; nothing it computes is believed until the exact verifier
  accepts it.

- `make_manifest.py`, `MANIFEST.json`: inventory binding. The manifest lists only certificates
  that fully verify, and both checkers pin its SHA-256.

- `run_r4.sh`, `R4.json`: three-mode parity runner (each script under `-I -B`, `-I -O -B` and
  `-I -B -W error`) with byte-identical stdout required.

- `seal_sha256sums.sh`, `SHA256SUMS`: deterministic checksum seal of every release file.

- `NC_SOS_BELL_NPA_REPORT.md`: full report. `PRIOR_ART_NC_SOS_BELL.md`: prior-art ledger.
  `generation_log.txt`: generation log.

## Headline results

Eight certificates are sharp (U = L exactly): A02 = 20/7, A03 = 52/17, A04 = 4, A06 = 1/4,
A07 = 6, C01 = 12/17, C02 = 3/5, C03 = 15/29.

The other sixteen certify rational intervals [L, U] with strictly positive gap. Each L is
attained by an exact Gaussian-rational finite-dimensional realization enclosed in the
certificate. Each U is a proved upper bound on every operator representation satisfying the
stated relations, in any dimension.

All 24 certificates carry the novelty tag N0. The CGLMP optima for three and four outcomes were
proved exact by Ioannou and Rosset (arXiv:2112.10803, sections VII-VIII) at level 1+AB, which
embeds into level 2, so no priority is claimed there either.

## Reproduce

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
python3 -I -B verify_nc_sos_bell.py      # exit 0, ALL_PASS true, 24/24
python3 -I -B independent_recheck.py     # exit 0, ALL_PASS true, 24/24
python3 -I -B mutate_nc_sos_bell.py      # exit 0, 1140/1140 killed
./run_r4.sh                              # 3 scripts x 3 modes -> R4.json
./seal_sha256sums.sh                     # SHA256SUMS + sha256sum -c
sha256sum -c SHA256SUMS
```

## Scope and limits

For the sixteen open intervals, U is an outer NPA upper bound and L is the attained witness.
These data do not establish attainment of U.

The B07 upper bound exceeds the B06 upper bound by exactly 37529/100000000000000; this is slack
in the individual certificates, not a tighter level-2 bound.

The generation log covers 19 of the 24 IDs (it omits A01 and B04-B07), so it cannot attribute
all rounding slack. See the report for the full honest-notes section.

Licensed under Apache-2.0, like the rest of this repository (see the root `LICENSE` file).
