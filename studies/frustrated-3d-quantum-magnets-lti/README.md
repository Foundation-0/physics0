# Exact-rational cluster bounds for four 3D frustrated quantum magnets

This study ships 24 JSON certificates that prove exact-rational lower and upper bounds on the ground-state energy per spin of four frustrated spin-1/2 magnets in the thermodynamic limit: uniform, breathing and further-neighbor pyrochlore, hyperkagome, simple cubic with face-diagonal exchange, and FCC.

Every check uses integer and rational arithmetic only. No floating point appears anywhere in the proof path.

An independent blinded audit re-proved all 40 lower-bound proofs with a verifier that shares no code with this one, rebuilt the crystallography from first principles, and rejected 68 adversarial attacks. It found zero soundness defects.

Its hardening fixes are applied in this release: the JSON parser now fails closed on oversized integers and deep nesting, the ring upper bound derives its divisor from the ring count and checks it, and the report wording and one citation location are corrected.

## What is here

| Path | Contents |
|---|---|
| `certificates/` | 24 exact-rational JSON certificates holding 40 proofs |
| `verify_3d_magnets.py` | Main verifier: infinite-crystal covering, exact PSD blocks, trial upper bounds |
| `mutate_3d_magnets.py` | Mutation suite: 688 adversarial mutants, all rejected |
| `replay_3d_magnets.py` | Replays the sealed R4 receipt under three interpreter flag sets |
| `report_3d_magnets.py` | Report table generator, exact rational arithmetic |
| `generate_3d_magnets.py` | Optional numerical discovery search (NumPy/SciPy, outside the proof path) |
| `recipes.json` | Rational weights for the deterministic rebuild |
| `R4.json` | Sealed receipt: exit codes, stderr lengths, stdout hashes |
| `SHA256SUMS` | SHA-256 manifest covering every shipped file |
| `REPORT.md` | Full mathematical specification and proof |
| `PRIOR_ART_3D_MAGNETS.md` | Literature comparison and novelty accounting |

## Quick start

Requires Python 3.10 or later; verification uses the standard library only. From this directory:

```bash
export CUDA_VISIBLE_DEVICES=""
sha256sum -c SHA256SUMS
python3 -I -B verify_3d_magnets.py
python3 -I -B mutate_3d_magnets.py
python3 -I -B replay_3d_magnets.py
```

## Headline results

All energies are per spin with S = sigma/2, each unordered bond counted once. L and U are exact rationals.

| Problem | Best ID | L (exact) | U (exact) | Tag |
|---|---|---|---|---|
| Uniform pyrochlore | P12 | -14059891/25000000 | -370581/793316 | N1 |
| Hyperkagome | H13 | -464379/1000000 | -3/8 | N1 |
| Simple cubic j = 1/4 | S25 | -35223659/50000000 | -1011/2312 | N1 |
| FCC | F13 | -437501/500000 | -1483/2738 | N1 |

All 24 certificates together contain 40 independent lower-bound proofs covering 455 blocks and 15,737 pivots, with a largest block dimension of 142. The tally is 7 N0 controls and 17 provisional N1 results, with no N2 claim. The full per-certificate ledger is in REPORT.md.

## Verification

- `sha256sum -c SHA256SUMS`: all files OK.

- Main verifier in three modes (`python3 -I -B`, `python3 -I -O -B`, `python3 -I -B -W error`): 24/24 certificates PASS, 40 proofs, byte-identical stdout, empty stderr. The mutation suite and the receipt replay pass the same three-mode check.

- Mutation suite: 688/688 killed, zero survivors.

- Receipt replay: all six recorded runs reproduce byte-identical stdout and the manifest verifies.

## Audit outcome and limits

A blinded independent audit re-proved every bound with a verifier that shares no code with the main one and checked all 40 proofs in every spin sector, so the bounds do not rely on the SU(2) sector argument. It found zero soundness defects and passed the suite with fixes; all four fixes are applied in this release.

The novelty tags are search-relative. They describe what the search found and cannot prove that nothing else exists. The best uniform pyrochlore bound P12 (-0.562396 per spin) is weaker than the published numerical 16-site cactus (-0.560048) and 18-site crown (-0.549832) bounds of Kránitz and Penc, which are numerical cluster results rather than exact-rational certificates.

The elementary Anderson reference for the further-neighbor J rows is deliberately weak, so the large headline gains for J10 and J25 overstate progress. The informative comparison for the breathing and J rows is the same-suite hourglass replay, with gains between 0.000105 and 0.077501 per spin.

No energy table here establishes an ordered phase, topological order, a gap or a transition location.
