# Exact-rational energy bounds for Kagome J1-J2 and honeycomb Kitaev-Heisenberg

This study ships 20 JSON certificates that prove exact-rational lower and upper bounds on the ground-state energy per spin of two frustrated spin-1/2 models in the thermodynamic limit: the Kagome lattice with first and second neighbor exchange, and the honeycomb lattice with Heisenberg plus Kitaev exchange. Every check uses integer and rational arithmetic only. No floating point appears anywhere in the proof path.

Two independent verifiers check each certificate, and a blinded audit reproduced all 20 enclosures with zero soundness defects. The study follows the same certificate format as the square-lattice J1-J2 bounds in Foundation-0/physics0#40 and the Shastry-Sutherland and triangular-lattice study in Foundation-0/physics0#41.

With this PR the five-lattice suite is complete: Square J1-J2, Shastry-Sutherland, Triangular J1-J2, Kagome J1-J2 and Honeycomb Kitaev-Heisenberg.

## What is here

| Path | Contents |
|---|---|
| `certificates/` | 20 exact-rational JSON certificates (7 Kagome, 13 honeycomb) |
| `verify_kagome_kitaev_lti.py` | Main verifier: plane identity, exact PSD blocks, tile upper bounds, optional torus replay |
| `independent_kagome_kitaev_recheck.py` | Zero-shared-code independent verifier, pure standard library |
| `mutate_kagome_kitaev_lti.py` | Mutation suite: 2,096 adversarial mutants, all rejected |
| `check_boundaries.py` | Boundary suite: 34 adversarial mutants plus 3 controls |
| `check_periodic_tiles.py` | Periodic 24x24 tile audit and continuous-window width check |
| `compare_bounds.py` | Exact prior-art comparison arithmetic |
| `generate_kagome_kitaev.py` | Optional numerical discovery search (NumPy/SciPy, outside the trust base) |
| `verification.txt` | Main verifier transcript (20/20 PASS, 184 PSD blocks) |
| `torus_verification.txt` | Torus replay transcript on 6x6 and 8x8 primitive cells |
| `independent_recheck.txt` | Independent verifier transcript (20/20 exact match, 184/184 PSD blocks) |
| `mutation_audit.txt` | Mutation suite transcript (2,096/2,096 killed) |
| `boundary_audit.txt` | Boundary suite transcript (34/34 rejected, 3/3 controls pass) |
| `tile_lines.txt` | Periodic tile energies and interval width maxima |
| `comparisons.txt` | Prior-art comparison ledger |
| `parity.txt` | Three-mode digest record for the verifier, mutation and boundary suites |
| `SHA256SUMS` | SHA-256 manifest covering every shipped file |
| `REPORT.md` | Full mathematical specification and proof |
| `PRIOR_ART.md` | Literature comparison and novelty accounting |

## Quick start

Requires Python 3.10 or later; verification uses the standard library only. From this directory:

```bash
export CUDA_VISIBLE_DEVICES=""
sha256sum -c SHA256SUMS
python3 -I -B verify_kagome_kitaev_lti.py
python3 -I -B verify_kagome_kitaev_lti.py --torus-check
python3 -I -B independent_kagome_kitaev_recheck.py
python3 -I -B mutate_kagome_kitaev_lti.py
python3 -I -B check_boundaries.py
python3 -I -B check_periodic_tiles.py
python3 -I -B compare_bounds.py
```

## Headline results

All energies are per spin with S = sigma/2, each undirected bond counted once. Kagome: H = J1 X + J2 Y with J1 = 1 and q = J2. Honeycomb: H = J sum S_i.S_j + K sum S_i^g S_j^g over the bond component g. L and U are exact rationals; decimals of L are exact, decimals of U are rounded toward positive infinity to nine places.

### Kagome J1-J2 (7 certificates)

| q | L (exact decimal) | U (rounded up) | Width | Tag |
|---:|---:|---:|---:|:---:|
| -1/10 | -0.4858669 | -0.427822185 | 0.058045 | N1 (fragile) |
| 0 | -0.4652609 | -0.418530712 | 0.046730 | N0 |
| 1/20 | -0.4618887 | -0.415565453 | 0.046323 | N1 (fragile) |
| 1/10 | -0.4668569 | -0.414458162 | 0.052399 | N1 |
| 3/20 | -0.4758779 | -0.416689444 | 0.059188 | N1 |
| 1/5 | -0.4872043 | -0.419768679 | 0.067436 | N1 |
| 1/4 | -0.4998735 | -0.423633543 | 0.076240 | N1 |

### Honeycomb Kitaev-Heisenberg (13 certificates)

| (J, K) | L (exact decimal) | U (rounded up) | Width | Tag |
|---:|---:|---:|---:|:---:|
| (1, -16) | -3.1771861 | -2.777718839 | 0.399467 | N0 |
| (1, -8) | -1.5008267 | -1.366466559 | 0.134360 | N1 |
| (1, -4) | -0.7010815 | -0.679774806 | 0.021307 | N1 |
| (1, -3) | -0.5259294 | -0.518555749 | 0.007374 | N1 |
| (1, -2) | -0.3750000 | -0.375000000 | 0.000000 | N0 (exact Klein control, L = U = -3/8) |
| (1, -1) | -0.3931058 | -0.327622682 | 0.065483 | N1 (fragile) |
| (1, 0) | -0.5689324 | -0.501066999 | 0.067865 | N1 |
| (1, 2) | -0.9805408 | -0.853367977 | 0.127173 | N0 |
| (1, 4) | -1.3773052 | -1.207453401 | 0.169852 | N0 |
| (1, 8) | -2.1779157 | -1.922698882 | 0.255217 | N0 |
| (1, 16) | -3.7995017 | -3.362643490 | 0.436858 | N0 |
| (0, -1) | -0.2111033 | -0.180003654 | 0.031100 | N0 |
| (0, 1) | -0.2110773 | -0.180003654 | 0.031074 | N0 |

Between sampled points the certificates enclose every intermediate coupling by interpolating the lower endpoints against the minimum of the exact tile lines. The worst width is 0.0762400 for Kagome q in [-1/10, 1/4] and 0.4368583 for honeycomb K in [-16, 16] at J = 1. The full interval table is in REPORT.md.

## Verification

- `sha256sum -c SHA256SUMS`: all files OK.

- Main verifier in three modes (`python3 -I -B`, `python3 -I -O -B`, `python3 -I -B -W error`): 20/20 PASS, 184 PSD blocks, byte-identical stdout, empty stderr. The mutation and boundary suites pass the same three-mode check; per-mode digests are in `parity.txt`.

- Independent recheck: 20/20 certificates reproduced exactly, 184/184 PSD blocks certified by exact rational LDL^T, L <= U everywhere.

- Torus replay on 6x6 and 8x8 primitive cells: 20/20 PASS.

- Mutation suite: 2,096/2,096 killed, zero survivors. Boundary suite: 34/34 mutants rejected, 3/3 controls pass.

## Audit outcome and limits

A blinded independent audit reproduced all 20 enclosures with a verifier that shares no code with the main one, certified all 184 PSD blocks, and rejected all 34 boundary mutants. It found zero soundness defects.

The novelty tags (N0, N1) are search-relative. They describe what the search found and cannot prove that nothing else exists. The tally is 11 N1 and 9 N0, with no N2 claim.

Three N1 tags are fragile. At Kagome q = -1/10 and q = 1/20 the margin over the shell-splitting baseline depends on the nearest-neighbor anchor, and at honeycomb (1, -1) the margin over two decoupled Kitaev terms is 0.0005435094 per spin.

The four Kagome N1 points at q = 1/10, 3/20, 1/5 and 1/4 hold against any admissible nearest-neighbor anchor. Exact break-even thresholds are in PRIOR_ART.md.

Two controls anchor the conventions. The Klein-dual point (1, -2) is exact: L = U = -3/8 with zero width. The pure Kitaev points (0, 1) and (0, -1) bracket the independently evaluated integral in [-0.1968246546939868, -0.1968246546939867].

The honeycomb antiferromagnet baseline -74897/128040 at (1, 0) is an implied conversion of a published local operator, re-certified here by exact elimination at rank 924.

No energy table here establishes an ordered phase, topological order, a gap or a transition location.
