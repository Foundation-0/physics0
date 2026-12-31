# Exact-rational thermodynamic-limit bounds for 2D frustrated spin-1/2 Heisenberg antiferromagnets

This study ships 20 JSON certificates that prove exact-rational lower and upper bounds on the ground-state energy per site of spin-1/2 Heisenberg antiferromagnets on the square, triangular, kagome and chain lattices. Every bound holds in the thermodynamic limit.

Two independent verifiers check each certificate using integer and rational arithmetic only. No floating point is used anywhere in the proof path.

## What is here

| Path | Contents |
|---|---|
| `certificates/` | 20 exact-rational JSON certificates (14 lower bounds, 6 upper bounds) |
| `verify_heisenberg_lti.py` | Main verifier, hardened against signed-overflow and schema attacks |
| `independent_heisenberg_recheck.py` | Zero-shared-code independent verifier |
| `mutate_heisenberg_lti.py` | Mutation suite: 242 adversarial mutants, all rejected |
| `check_boundaries_v2.py` | Boundary-condition suite: 5 required rejections plus 25 extra cases |
| `probe_inputs/` | Malformed JSON inputs used by the boundary suite |
| `verification.txt` | Output of the main verifier (3 R4 modes, byte-identical) |
| `independent_verification.txt` | Output of the independent verifier (3 R4 modes, byte-identical) |
| `mutation_audit.txt` | Full mutation suite transcript |
| `boundary_audit.txt` | Full boundary suite transcript |
| `torus_check.txt` | Output of the torus bookkeeping check (14/14) |
| `SHA256SUMS` | SHA-256 manifest covering every shipped file |
| `REPORT.md` | Full mathematical report: theorem, proof, methods, results |
| `PRIOR_ART.md` | Literature comparison and novelty accounting |

## Quick start

Requires Python 3 with the standard library only. From this directory:

```
sha256sum -c SHA256SUMS
python3 -I -B verify_heisenberg_lti.py --jobs=4
python3 -I -B independent_heisenberg_recheck.py
python3 -I -B verify_heisenberg_lti.py --torus-check
python3 -I -B -W error mutate_heisenberg_lti.py
python3 -I -B check_boundaries_v2.py
```

The independent verifier and boundary suite require `CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS="1"` and `OPENBLAS_NUM_THREADS="1"` in the environment.

## Headline results

All energies are per site with S = sigma/2, J1 = 1, H = sum J_ij S_i . S_j. A singlet bond has energy -3/4.

### Square lattice J1-J2: exact two-sided brackets

| J2 | Lower bound (exact) | Upper bound (exact) | Prior best exact TL lower | Tag |
|---|---|---|---|---|
| 0 | -3471839/5000000 = -0.6943678 | -2871627/5000000 = -0.5743254 | -0.678874405 (Zenodo 25023397) | N0 |
| 1/4 | -184563/312500 = -0.5906016 | -1296797/2500000 = -0.5187188 | -0.638375 (Zenodo 25774407 Remark 2) | N2 |
| 1/2 | -159417/312500 = -0.5101344 | -4690973/10000000 = -0.4690973 | -0.5563 (Zenodo 25563872/25774407) | N2 |
| 11/20 | -1009067/2000000 = -0.5045335 | -2301569/5000000 = -0.4603138 | -0.5508 (Zenodo 25774407 Remark 2) | N2 |
| 3/5 | -2521953/5000000 = -0.5043906 | -4520883/10000000 = -0.4520883 | -0.5453 (Zenodo 25563872/25774407) | N2 |
| 1 | -7698361/10000000 = -0.7698361 | -100283/200000 = -0.5014150 | -0.7962 (Zenodo 25563872/25774407) | N2 |

All five positive-J2 square lower bounds strictly improve every located exact-rational thermodynamic-limit bound as of 30 December 2026. See `PRIOR_ART.md` for the full comparison.

### Other lattices

| System | Lower bound (exact) | Tag | Note |
|---|---|---|---|
| Triangular | -58359/100000 = -0.5835900 | N0 | Stronger posted claims exist (-0.568440, -0.568445); archival Zenodo records are weaker (-0.584281, -0.5967) |
| Kagome | -915439/2000000 = -0.4577195 | N0 | Zenodo 25721159 gives -0.45188; posted claims reach -0.446080 |
| Chain J2=0 | -279623/625000 = -0.4473968 | N0 | Exact value 1/4 - ln 2 = -0.4431472 is stronger |
| Chain J2=1/2 | -3/8 = -0.375 | N0 | Exact dimer value, equality |

## Novelty tags

- **N0**: a stronger or equal bound was located in the literature search.
- **N2**: strictly better than the sharpest bound found for the same object and parameter.

Tags describe what the search found. They cannot prove that nothing else exists.

## Verifier hardening

The main verifier was hardened against seven findings from a blinded audit.

**F1 (blocker).** Signed 64-bit packed-slot arithmetic can overflow and cause an indefinite matrix to be accepted as positive semidefinite.

The fix bounds every signed projection prefix, checks the fully shifted row before packing, checks the scaled row before multiplication, and checks partial column norms before using a factor. The guard is conservative: it may decline a valid very large input whose cancellations would fit.

**F2.** Duplicate JSON keys were silently resolved to the last value. Fixed with `object_pairs_hook` at every object depth.

**F3.** Unknown couplings were ignored and zero couplings could be omitted. Fixed by requiring exact field sets and exact coupling dictionaries per certificate kind.

**F4.** Boolean values in permutation indices were accepted as 0 and 1. Fixed by applying strict integer tests to every permutation entry.

**F5.** Negative tile dimensions passed the area test and failed later with an indexing error. Fixed by checking both dimensions are strictly positive before building any maps.

**F6.** Documentation and novelty claims revised in this document set.

**F7.** Documentation correction on the sign of the middle S^z sector for odd clusters. No calculation changes.

## Verification summary

| Check | Result | SHA-256 of output |
|---|---|---|
| Main verifier, 3 R4 modes | 20/20 ALL VERIFIED, byte-identical, empty stderr | `6c866004d53fac57e95d11acad651705bd2e6c7af3e4b98b816025ffff7d1e52` |
| Independent verifier, 3 R4 modes | PASS 14 lower, 6 upper, byte-identical, empty stderr | `f712002cac2e31399c5b0df4f294895b09dbfd9cbc5bcaa516b04bbb773c1dbf` |
| Torus check | 14/14 PASS, exit 0 | `fddbe14cc2a395f1fba9ef7a0061c5d1bed63ef3a6a435460c846aa7b89f17bd` |
| Mutation suite | 242/242 killed, 0 survivors, exit 0 | see `mutation_audit.txt` |
| Boundary suite | 5 required + 25 extra rejections + 1 positive control, all PASS | see `boundary_audit.txt` |
