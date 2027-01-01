# Verification receipt for the inference and physics study

## Evidence and scope

The [monograph](EMAD_PHYSICS_ADVERSARIAL_TOMOGRAPHY.md) distinguishes the common-law theorem from the assumptions that select each class of solutions. Its register covers 42 named proofs in `Determination.lean` and 1,517 in the 118 files under `Derivations/`. Of these 1,559 proofs, 512 are private.

The role split is 865 mathematical results or supporting steps and 694 uses of a specified reading or representation. Four further rows cover `Derivations.lean`. The roles are interpretative. The declaration lines, names, visibility and excerpts were checked separately.

See the [recursive tests](RECURSIVE_WHY_PEEL_EMAD_PHYSICS.md) and [independent audit](EMAD_TOMOGRAPHY_ADVERSARIAL_AUDIT.md). The finite sign transform gives an exact intertwiner for chosen coordinate permutations. Neither a nontrivial history horizon nor all the control and journal data follow from the original measured flow. The verdict on that stronger claim is `NO_FORCED_LINK`.

### Reference snapshots

| Collection | Local revision |
|---|---|
| Physics | `d4ce3d18175a7841c68ab4bef3a4414969b91a4e` |
| The First Principle | `38712be438c93e6f91ec6fb443898ebe425bacd3` |
| Dot product | `4ea3faa185e908199b65bc1ff08f903e593b59b8` |
| Chirality | `7e5aa24bc359df3d788ba1362e9e8e8e230347b5` |

The saved public receipt `a0d6d58a42c7` reports acceptance of `Physics.oneLaw` for revision `09ff338d7bfd2938abb1b9ae36c34fb6c6633587`. Its HTML digest is `8ea1fe4f2f16ceb351725e7c090717d1977d184be5f98faaff21b646ea00b762`. There are 227 Lean files in the supplied physics snapshot. The public record and the local checkout have different pins. No upstream build or kernel replay was performed here.

### New formal result

[InferenceScoreRigidityGeneralization.lean](InferenceScoreRigidityGeneralization.lean) is distributed as `uncompiled_source`. The independent reviewer checked the complete source in memory with Lean 4.34.1 and matching Mathlib, treating warnings as errors.

After one unused simplification rule was removed, `weighted_iff` and `gram_form` reported only `propext`, `Classical.choice` and `Quot.sound`. No compiled object is included. The verifier pins the reviewed bytes and performs static checks only.

The theorem assumes quadratic costs on arbitrary real encodings of finite rows, allowing signed weights. It proves the precise conditions for a linear companion. Singularity and a zero sum of the preimage of the ones vector are different obstructions. In the remaining class the only shift is $1/(d+3)$.

## Reproduction without the reference trees

Use Python 3.10 or later with the standard library. Keep the primary script beside the Lean file. The independent script also runs alone. Each row below was run in a fresh directory containing only the necessary inputs, with each of the three option sets `-I -B`, `-I -O -B` and `-I -B -W error`.

Within every row all three runs exited successfully, produced byte-identical standard output, wrote **0 B** to standard error and left **PYCACHE=0**.

| Invocation after the options | Output bytes | SHA-256 of standard output |
|---|---:|---|
| `verify_emad_physics_tomography.py` | 328 | `15c051744c31e3f0c5be0b65cf3223fe85268edc09efd4d6403d21d27c7965b6` |
| `verify_emad_physics_tomography_independent.py` | 421 | `f9cab67b486d8deba47edeb7ab33b8810f55e50e196e074e51d91d50987556bc` |
| `verify_emad_physics_tomography_independent.py --lean InferenceScoreRigidityGeneralization.lean` | 494 | `94b61ec26317e14c7c07f692e69c7ef8a1eb80dde0a17a17d128e4db04c8e9ba` |

The primary run tests all masks at widths three to six, odd cancellation, normalisation, centring, the four changes, charge traces, failed descent and horizon lengths one and three. The 85 weighted designs give 49 regular, 33 singular and three invertible exceptional cases. All 25 negative controls reached their intended rejection reason.

The independent run checks 729 symmetric ternary matrices by a different method. Its optional source checks also cover three mutations.

The vacuum census uses finite representatives of the source classification. The rational tests check consequences of that classification, leaving the differential geometry to the source arguments. The changed field decoder is an alternative interpretation of a reduct. The original reference equation still holds. The finite checks do not prove universal analytic statements or certify empirical agreement.

Run `sha256sum --check SHA256SUMS.txt` from this directory to verify the eight files listed in the manifest. The manifest excludes itself, working briefs and reference trees.
