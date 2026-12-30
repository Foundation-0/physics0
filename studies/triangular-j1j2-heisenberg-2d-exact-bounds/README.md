# Triangular-lattice J1-J2 Heisenberg antiferromagnet: exact lower bounds

This study certifies exact rational lower bounds on the ground-state energy per site of
the spin-1/2 J1-J2 Heisenberg antiferromagnet on the two-dimensional triangular lattice,
with J1 = 1, J2 = g, and spin operators S = sigma/2. Every bound holds for every periodic
L x L triangular torus with L >= 4 and for the infinite two-dimensional thermodynamic
limit. Each undirected bond is counted once.

Every number in the verification path is an integer or a reduced fraction; no
floating-point arithmetic enters the check.

## Certified bounds

| g = J2/J1 | exact rational lower bound on e0 | decimal |
| --- | ---: | ---: |
| 0 | -287254457/500000000 | -0.574508914 |
| 1/16 | -276651691/500000000 | -0.553303382 |
| 1/8 | -535964291/1000000000 | -0.535964291 |
| 3/16 | -107767019/200000000 | -0.538835095 |

## Concavity envelope

The same certificate gives an exact continuous piecewise-linear concavity envelope on
the interval [0, 3/16]:

| interval | envelope |
| --- | --- |
| [0, 1/16] | e0(g) >= -0.574508914 + 0.339288512 g |
| [1/16, 1/8] | e0(g) >= -0.570642473 + 0.277425456 g |
| [1/8, 3/16] | e0(g) >= -0.530222683 - 0.045932864 g |

## What is proved, and what is not

These are one-sided lower bounds on the ground-state energy per site. They do not
determine the ground-state energy, do not identify any phase, do not establish or
exclude a spectral gap, long-range order, chirality, or a spin liquid, and do not
locate any phase transition. The proof is exact rational arithmetic plus a written
transfer argument. No proof-assistant verification is claimed.

## The certificate

The payload is 32 binary factor files, about 318 MB in total. Each file stores the
columns of an upper triangular integer matrix U; the witness is an integer Cholesky
factorisation read in reverse coordinate order.

The binaries are not committed to git. They live in the companion dataset
[ahrazzle/triangular-j1j2-heisenberg-2d-exact-cert](https://huggingface.co/datasets/ahrazzle/triangular-j1j2-heisenberg-2d-exact-cert)
on Hugging Face at commit `ff96b2184c58443225da67d65d6640b2c3161a03`.
`CERTIFICATE_SHA256SUMS` records the SHA-256 digest of every binary file.

## Compact handoff

`lean_handoff.json` with `verify_handoff.py` is a self-contained 7-spin example: an
integer fraction-free factorisation over 26 blocks with 128 strictly positive pivots,
proving lower bounds at g = 0 and g = 1/8 for every side L >= 4. It needs no large
binaries and runs standalone. It is prepared for proof-assistant formalisation; no
kernel verification of it is claimed here.

## How to verify

```sh
python3 -I -B verify_handoff.py        # standalone compact handoff, no binaries needed
sha256sum -c SHA256SUMS                # checks every tracked file in this directory
```

To replay the full certificate, download the `certificate/` directory from the
Hugging Face dataset linked above into this directory, then:

```sh
python3 -I -B verify_triangular_exact.py   # full exact verifier, needs certificate/
python3 -I -B mutations.py                 # 51 adversarial mutations, all rejected
```

Use a little-endian machine with Python 3.11 or later. The full verification run takes
about 90 seconds on CPU and needs only the standard library. The recorded runs in
`R4.txt` show three interpreter modes (`-I -B`, `-I -O -B`, `-I -B -W error`) all
exiting 0 with empty stderr and byte-identical stdout.

`MUTATIONS.txt` records 51 of 51 corrupted certificates rejected. `EXACT_TESTS.txt`
records the static cross-checks. `REBUILD.txt` records 32 binary commitments matched.
`CEILINGS.txt` records exact ceiling computations at three trial points.

## Files

| File | Role |
| --- | --- |
| `verify_triangular_exact.py`, `triangular.py`, `geometry.py`, `claims.py` | the exact checker and its spin-algebra modules; integers and fractions only |
| `verify_handoff.py`, `lean_handoff.json` | the compact 7-spin integer SOS handoff and its checker; runs standalone |
| `mutations.py`, `MUTATIONS.txt` | 51 adversarial mutations, all rejected, and the record |
| `test_exact.py`, `EXACT_TESTS.txt` | static and dimensional cross-checks, and the record |
| `check_ceilings.py`, `ceilings.json`, `CEILINGS.txt` | exact ceiling computations at trial points, and the record |
| `CERTIFICATE_SHA256SUMS` | SHA-256 of every certificate binary (binaries fetched from Hugging Face) |
| `R4.txt` | recorded three-mode replay of the source run |
| `REBUILD.txt` | recorded binary commitment rebuild check |
| `SHA256SUMS` | SHA-256 over every other file in this directory |
