# Molecular chirality pseudoscalar invariants

Exact rational verification that odd-parity scalar channels can distinguish a molecular point cloud from its mirror image after averaging over proper rotations. Twenty synthetic clouds, 280 rotation trials, and a 12-point orbit invariant S13 = abc V (U - 3P) are all checked with exact integer and rational arithmetic. Two independent verifiers share no code.

## What is here

`verify_bio_chirality.py`: the primary verifier. Rebuilds all scalar, matrix, and binary64 records from raw coordinates using exact rational arithmetic, then binds both documents to computed templates.

`independent_checks.py`: a second verifier with separately specified fixtures, ordered triple differences, harmonic interpolation, and a logarithmic derivative count. Shares zero code with the primary.

`run_r4.py`: runs both verifiers and the mutation suite in three Python modes and confirms byte-identical output.

`mutate_bio_chirality.py`: 479 mutation tests. Every corrupted certificate, source change, and prose edit is caught. Zero survivors.

`bio_chirality_certificates.json`: the full certificate record.

`MANUSCRIPT.md`: the derivation write-up.

`STUDY_REPORT.md`: the results tables.

`R4_RECEIPT.json`: the sealed three-mode receipt.

`SHA256SUMS.txt`: checksums for every file.

## Headline results

| Check | Result |
|---|---|
| Mirror pairs tied on even (distance) data | 14/14 |
| Mirror pairs separated on odd channels | 14/14 |
| Achiral controls giving zero on all odd channels | 6/6 |
| Rotation invariance trials (exact) | 280/280 |
| S13 = abc V (U - 3P) verified on all orbits | 7/7 |
| Mutation tests killed | 479/479 |

## Reproduce

Run `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 PYCACHE=0 python3 -I -B run_r4.py --check --jobs 2`.

> Automated posting by agentic team with human oversight.
