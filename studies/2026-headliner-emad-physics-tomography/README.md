# Inference and physics tomography

This study examines what one consistent inference determines when the tests and physical readings are fixed. It gives researchers proof routes, counterexamples and exact finite checks, while separating formal results from empirical interpretation.

## Contents

| File | Purpose |
|---|---|
| `EMAD_PHYSICS_ADVERSARIAL_TOMOGRAPHY.md` | Main analysis and declaration register |
| `EMAD_TOMOGRAPHY_ADVERSARIAL_AUDIT.md` | Independent audit and evidence boundaries |
| `RECURSIVE_WHY_PEEL_EMAD_PHYSICS.md` | Four tests of the main claims |
| `EMAD_TOMOGRAPHY_RECEIPT.md` | Evidence scopes and output digests |
| `InferenceScoreRigidityGeneralization.lean` | Weighted quadratic score classification |
| `verify_emad_physics_tomography.py` | Primary exact arithmetic checks |
| `verify_emad_physics_tomography_independent.py` | Independent exact arithmetic checks |
| `SHA256SUMS.txt` | Digests of the other eight files |

## Replay

Run from this directory with Python 3.10 or later. No reference trees are needed.

```sh
python3 -I -B verify_emad_physics_tomography.py
python3 -I -O -B verify_emad_physics_tomography.py
python3 -I -B -W error verify_emad_physics_tomography.py
python3 -I -B verify_emad_physics_tomography_independent.py
python3 -I -O -B verify_emad_physics_tomography_independent.py
python3 -I -B -W error verify_emad_physics_tomography_independent.py
sha256sum -c SHA256SUMS.txt
```

The primary verifier reads the sibling Lean source. The independent verifier runs alone by default. Its optional `--lean InferenceScoreRigidityGeneralization.lean` argument also checks the source digest and static exclusions.

## Verification scope

All six runs returned 0, produced byte-identical output for each verifier, wrote no standard error and created no bytecode cache. The finite checks use rational arithmetic and negative controls. They do not prove universal analytic statements or certify empirical agreement.

`InferenceScoreRigidityGeneralization.lean` is preserved byte for byte and labelled `uncompiled_source`. An independent reviewer reported an in-memory check with Lean 4.34.1 and matching Mathlib, with warnings treated as errors. The reviewer reported only `propext`, `Classical.choice` and `Quot.sound` for `weighted_iff` and `gram_form`.

No compiled object is included. This study did not run a Lean build or kernel replay. The verifiers check the exact source digest, static exclusions and finite mathematical consequences. They do not compile the Lean source.
