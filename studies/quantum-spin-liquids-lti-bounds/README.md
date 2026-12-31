# Exact-rational thermodynamic-limit energy bounds for 2D quantum spin liquids

This study ships 14 JSON certificates that prove exact-rational lower and upper bounds on the ground-state energy per spin of two frustrated spin-1/2 Heisenberg models in the thermodynamic limit: the Shastry-Sutherland model and the triangular-lattice J1-J2 model. Every bound holds in the thermodynamic limit, and every check uses integer and rational arithmetic only.

No floating point appears anywhere in the proof path.

Two independent verifiers check each certificate. A blinded audit found four documentation and robustness findings (F1 to F4); all are fixed in this tree and disclosed in the reports.

## What is here

| Path | Contents |
|---|---|
| `certificates/` | 14 exact-rational JSON certificates (8 Shastry-Sutherland, 6 triangular) |
| `verify_spin_liquids_lti.py` | Main verifier: plane identity, exact PSD blocks, tile upper bounds, optional torus replay |
| `independent_spin_liquids_recheck.py` | Zero-shared-code independent verifier, pure standard library |
| `mutate_spin_liquids_lti.py` | Mutation suite: 896 adversarial mutants, all rejected |
| `check_boundaries.py` | Boundary-condition suite: 107 adversarial input cases |
| `check_periodic_tiles.py` | Periodic 12x12 tile audit and continuous-window width check |
| `generate_spin_liquids.py` | Optional numerical discovery search (NumPy/SciPy, outside the trust base) |
| `verification.txt` | Main verifier transcript (14/14 PASS, 140 PSD blocks) |
| `torus_verification.txt` | Torus replay transcript on 6x6 and 8x8 |
| `independent_recheck.txt` | Independent verifier transcript (14/14 exact match) |
| `mutation_audit.txt` | Mutation suite transcript (896/896 killed) |
| `boundary_audit.txt` | Boundary suite transcript (107/107 as expected) |
| `tile_lines.txt` | Periodic tile energies and interval width maxima |
| `SHA256SUMS` | SHA-256 manifest covering every shipped file |
| `REPORT.md` | Full mathematical specification and proof |
| `PRIOR_ART.md` | Literature comparison and novelty accounting |

## Quick start

Requires Python 3.10 or later, standard library only for verification. From this directory:

```bash
export CUDA_VISIBLE_DEVICES=""
sha256sum -c SHA256SUMS
python3 -I -B verify_spin_liquids_lti.py
python3 -I -B verify_spin_liquids_lti.py --torus-check
python3 -I -B independent_spin_liquids_recheck.py
python3 -I -B mutate_spin_liquids_lti.py
python3 -I -B check_boundaries.py
python3 -I -B check_periodic_tiles.py
```

Python 3.10 or later is required: the verifiers rely on zero-count `Counter` equality, `zip(strict=True)` and `int.bit_count`. Older interpreters fail closed.

## Headline results

All energies are per spin with S = sigma/2, each undirected bond counted once. Shastry-Sutherland: H = gX + D with dimer exchange one. Triangular: H = Y + qZ with J1 = 1. L and U are exact rationals; decimals of L are exact, decimals of U are rounded toward positive infinity to nine places.

### Shastry-Sutherland (8 certificates)

| g | L (exact decimal) | U (rounded up) | Width | Tag |
|---:|---:|---:|---:|:---:|
| 1/2 | -0.3750000 | -0.375000000 | 0 | N0 (exact dimer-singlet control, L = U = -3/8) |
| 27/40 | -0.3987845 | -0.375000000 | 0.023785 | N0 |
| 7/10 | -0.4117097 | -0.375000000 | 0.036710 | N0 |
| 3/4 | -0.4403443 | -0.394385278 | 0.045959 | N0 |
| 39/50 | -0.4583348 | -0.410865369 | 0.047469 | N0 |
| 4/5 | -0.4712026 | -0.421906014 | 0.049297 | N1 (fragile, see below) |
| 17/20 | -0.5035684 | -0.449658846 | 0.053910 | N1 |
| 1 | -0.6048534 | -0.533781524 | 0.071072 | N1 |

### Triangular J1-J2 (6 certificates)

| q | L (exact decimal) | U (rounded up) | Width | Tag |
|---:|---:|---:|---:|:---:|
| 0 | -0.5862295 | -0.481852706 | 0.104377 | N0 |
| 3/50 | -0.5623426 | -0.475097955 | 0.087245 | N2 |
| 1/10 | -0.5517897 | -0.471342850 | 0.080447 | N2 |
| 1/8 | -0.5474462 | -0.469301376 | 0.078145 | N2 |
| 3/20 | -0.5441961 | -0.467495167 | 0.076701 | N2 |
| 1/5 | -0.5435389 | -0.464587580 | 0.078951 | N2 |

Continuous windows: width below 0.0511831 throughout 0.76 <= g <= 0.82, and below 0.0872447 throughout 0.06 <= q <= 0.16, by concavity chords below and affine trial lines above.

## Novelty tags and their limits

- **N0**: a stronger or equal bound was located in the search record, or the point is the exact control.
- **N1**: first direct exact-rational thermodynamic-limit number located at that coupling, with weaker prior implication.
- **N2**: strict improvement over an explicit earlier result for the same Hamiltonian.

All tags are search-relative. The five triangular N2 tags compare against a publicly posted seven-site analytical cluster curve (a preprint and data deposit, not a peer-reviewed numerical cluster record); the improvements range from +0.0126 to +0.0565 per spin and survive any future improvement of the q = 0 lower bound propagated through concavity.

At q = 0 the same pipeline is N0, sitting 0.0178 per spin below the posted numerical anchor. The N1 tag at g = 4/5 (0.80) is fragile: its margin is +6.324e-5 per spin over a comparator built from unrefereed inputs, and it reverts to N0 if a rigorous dimer-phase anchor exceeds 0.6571664 or a rigorous square-lattice lower bound exceeds -0.6730865 per spin.

Tags describe what the search found; they cannot prove that nothing else exists.

## Audit fixes applied (F1 to F4)

- **F1.** Deeply nested JSON raised `RecursionError` instead of `ValueError`. Fixed: pathological nesting now fails inside the `ValueError` contract.

- **F2.** The width at g = 27/40 is an exact decimal tie (47569/2000000 = 0.0237845). The rounding rule is now stated: exact ties round half up.

- **F3.** The fragility of the g = 0.80 N1 tag is now disclosed with exact break-even thresholds (above).

- **F4.** The Python >= 3.10 requirement is now documented (above).

## Verification summary

| Check | Result | SHA-256 of stdout |
|---|---|---|
| Main verifier, 3 R4 modes | 14/14 PASS, 140 PSD blocks, byte-identical, empty stderr | `6dc91d8eb495e4454e7f29c11ff173d746b94c761ca3f24f3cd56ec28482265f` |
| Independent recheck, 3 R4 modes | 14/14 exact match, both windows confirmed, byte-identical, empty stderr | see `independent_recheck.txt` |
| Torus replay (6x6 and 8x8) | 14/14 PASS, exit 0 | `fccb63b9d2a6aab070e54efa22e5c5ccd62723398615a4ecfd814968dbd70f2c` |
| Periodic tile audit | 14/14 PASS plus both window maxima | `f234608bdb048036cdea0dfb055c8ee3fa70ad67f2a9557c49d41b3f4f1b9099` |
| Mutation suite | 896/896 killed, 0 survivors | `1e966a08970b8ae3273bc00053cf8aee61e6e8b8bcf60a24ba13bef7d406f750` |
| Boundary suite | 107/107 as expected, 0 escapes of the ValueError contract | see `boundary_audit.txt` |
| SHA256SUMS | all files OK | see `SHA256SUMS` |

The three R4 modes are `python3 -I -B`, `python3 -I -O -B` and `python3 -I -B -W error`.

## Related work

This study follows the same certificate format as the 2D square J1-J2 Heisenberg LTI bounds in Foundation-0/physics0#40.
