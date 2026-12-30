# Square-lattice J1-J2 Heisenberg antiferromagnet: exact lower bounds

This study certifies exact rational lower bounds on the ground-state energy per site of
the spin-1/2 J1-J2 Heisenberg antiferromagnet on the two-dimensional square lattice,
with J1 = 1 and each undirected bond counted once. Every bound holds for every periodic
L x L torus with L >= 6, including odd L, and for the infinite lattice.

Every number in the verification path is an integer or a reduced fraction; no
floating-point arithmetic enters the check.

## Certified bounds

| J2/J1 (g) | exact rational lower bound on e0 | decimal |
| --- | ---: | ---: |
| 0 | -678873/1000000 | -0.678873 |
| 2/5 | -2119/4000 | -0.529750 |
| 1/2 | -100763/200000 | -0.503815 |
| 3/5 | -264036586999/500000000000 | -0.528073173998 |

The same certificate gives an exact concavity chord envelope. For 0 <= g <= 2/5:
e(g) >= (149123/400000) g - 678873/1000000. For 2/5 <= g <= 1/2:
e(g) >= (5187/20000) g - 63349/100000. For 1/2 <= g <= 3/5:
e(g) >= -(12129086999/50000000000) g - 38252413001/100000000000.

The verifier also computes an exact upper bound on what the auxiliary 6x6 transfer
comparison can deliver, confirming that the stretch targets -0.503 at g = 1/2 and
-0.678 at g = 0 are not reachable by that comparison.

## Comparisons

| Reference | value | kind | this bound minus reference |
| --- | ---: | --- | ---: |
| Exact reflection-cone certificate, [physics0 PR #30](https://github.com/Foundation-0/physics0/pull/30), at g = 0 | -4307/6250 = -0.68912 | exact arithmetic | +0.010247 |
| Same reflection-cone certificate, at g = 1/2 | -10451/20000 = -0.52255 | exact arithmetic | +0.018735 |
| Theorem 1.1 of the [square-lattice preprint by R. Patel](https://avonlabs.com/papers/square-lattice-heisenberg-energy-bound/square-lattice-heisenberg-energy-bound.pdf), December 2026, at g = 0 | -0.678874405 | exact claim, not replayed here | +0.000001405 |
| Numerical 10x10 SDP, [Wang et al., Table 12](https://arxiv.org/abs/2604.01555), at g = 2/5 | -0.534018 | numerical | +0.004268 |
| Numerical 10x10 SDP, Wang et al., Table 12, at g = 1/2 | -0.510813 | numerical | +0.006998 |
| Numerical 10x10 SDP, Wang et al., Table 12, at g = 3/5 | -0.505984 | numerical | -0.022089 (this bound is weaker) |

The 3/5 endpoint is weaker than the numerical SDP value at that point; it comes from a
translated 16-site cluster combined with an exact mixture of the 1/2 model. No
unconditional worldwide priority claim is made; the comparisons above are against the
listed baselines only.

## The certificate

The payload is 325 binary factor files (315 for the three reflection-positive points and
10 for the 16-site open cluster), about 269 MB in total. Each file stores the columns of
an upper triangular integer matrix U; the witness is W = 2^-68 U U^t, an ordinary integer
Cholesky factorisation read in reverse coordinate order. There are 106,930 strictly
positive integer roots in total.

The binaries are not committed to git. They live in the companion dataset
[ahrazzle/j1j2-heisenberg-2d-exact-cert](https://huggingface.co/datasets/ahrazzle/j1j2-heisenberg-2d-exact-cert)
on Hugging Face. `fetch_and_verify.sh` downloads them, checks their SHA-256 digests
against `certificate/CERTIFICATE_SHA256SUMS` and runs the exact verifier.

The transfer from the auxiliary 6x6 comparison to every side L >= 6, including odd
circumferences, and to the thermodynamic limit uses a finite-dimensional discretisation
of the reflection-positive transfer structure. It makes no infinite-dimensional trace
assumption.

## Compact handoff

`lean_handoff.json` with `verify_handoff.py` is a self-contained 8-spin example at
g = 1/2: an integer fraction-free factorisation over 34 blocks with 256 strictly
positive pivots, proving e0 >= -63/100 per site for every side L >= 4. It needs no large
binaries and runs standalone. It is prepared for proof-assistant formalisation; no
kernel verification of it is claimed here.

## What is proved, and what is not

- These are lower bounds on the ground-state energy per site. They do not determine the
  ground-state energy, do not select between gapless and gapped phases, and do not
  establish or exclude a spin liquid.

- The proof is exact rational arithmetic plus a written transfer and representation
  argument. No proof-assistant verification of the main bounds is claimed.

## How to verify

```sh
./fetch_and_verify.sh          # downloads certificate/*.bin, checks digests, verifies
sha256sum -c SHA256SUMS        # checks every tracked file in this directory
python3 -I -B verify_handoff.py  # standalone compact handoff, no binaries needed
python3 -I -B mutations.py     # 51 adversarial mutations, all rejected (needs binaries)
```

Use a little-endian machine with Python 3.11 or later. One full verification run takes
about 4 minutes on CPU and needs only the standard library. The recorded runs in `R4.txt`
show three interpreter modes (`-I -B`, `-I -O -B`, `-I -B -W error`) all exiting 0 with
empty stderr and byte-identical stdout.

`CONFIRMATION.txt` records a full passing run of the shipped copy. `MUTATIONS.txt`
records 51 of 51 corrupted certificates rejected with empty stderr.

## Files

| File | Role |
| --- | --- |
| `verify_j1j2_exact.py`, `angular.py`, `exact_core.py` | the exact checker and its spin-algebra modules; integers and fractions only |
| `verify_handoff.py`, `lean_handoff.json` | the compact 8-spin integer SOS handoff and its checker; runs standalone |
| `mutations.py`, `MUTATIONS.txt` | 51 adversarial mutations, all rejected, and the record |
| `certificate/meta.json` | certificate metadata: geometry, claims, block digests and Gram commitments |
| `certificate/CERTIFICATE_SHA256SUMS` | SHA-256 of `meta.json` and all 325 binary files (binaries fetched by `fetch_and_verify.sh`) |
| `fetch_and_verify.sh` | downloads the certificate binaries from Hugging Face, checks digests, runs the verifier |
| `R4.txt`, `CONFIRMATION.txt` | recorded three-mode replay of the source run, and the confirmation run of the shipped copy |
| `LICENSE` | CC BY 4.0 license text |
| `SHA256SUMS` | SHA-256 over every other file in this directory |
