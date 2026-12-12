# Reproducing the checks

Use Python 3.11 or later with its standard library, GNU Make, `sha256sum` and an x86-64 C compiler supporting the flags in [native/rules.mk](native/rules.mk). The complete test needs AVX2, AVX-512F and the address and undefined behaviour sanitiser runtimes. The baseline driver tests CPU support before calling either vector kernel and fails explicitly if a required feature is absent.

From the repository root run

```sh
OMP_NUM_THREADS=1 make check
```

The build fixes the thread count at one. All generated binaries, test inputs and mutated C sources live in `build/`. The following targets can also be run separately.

| Command | Effect |
| --- | --- |
| `make python` | Regenerate in memory and verify all three certificates, exercise faults and check the digests |
| `make native-check` | Compare each implementation with the integer oracle in optimised and sanitised builds |
| `make bench` | Time the three implementations and check the final output of each trial |
| `make regenerate` | Deliberately replace the three saved JSON files and their digest list |
| `make clean` | Remove build products |

## Certificate checks

The build runs [generation](generate.py), [verification](verify.py) and [fault injection](mutate.py) under each of `python3 -I -B`, `python3 -I -O -B` and `python3 -I -B -W error`. All checks use explicit exceptions. The saved JSON uses sorted keys, integer scalars and reduced fractions written as strings. The reader rejects floating-point numbers, duplicate keys and non-canonical serialisations. Regeneration compares every byte, including the digest list, without rewriting anything.

The mathematical verifier reconstructs the facet slacks, joint marginals, tensor actions, operator coefficients, state traces, principal determinants and rounding intervals. It also applies the local facet test to every rational quantum experiment, the PR box and the two rounding cases. For the quantum records, principal subsets are ordered by increasing size and then lexicographically.

A small example shows how to check an arbitrary table with [the local solver](proof/local.py).

```python
from fractions import Fraction as Q
from proof.local import certify

table = [[Q(1, 4)] * 4 for _ in range(4)]
joint = certify(table)["joint"]
```

Rows run through settings `00, 01, 10, 11` and columns through outcomes `--, -+, +-, ++`. The 16 weights of `joint` follow lexicographic order of $A_0,A_1,B_0,B_1$ with the negative sign first. For a non-local table the result contains a `facet` sign vector and its `value`. Invalid probabilities or inconsistent marginals raise an error.

## Native contract

[The oracle](native/oracle.py) writes 8,195 rows. Each contains 23 inputs followed by 20 expected outputs as signed decimal integers. The [driver](native/driver.c) transposes the rows into contiguous columns. The [kernel interface](native/kernel.h) accepts disjoint arrays and a stride in 32-bit words, at least the number of rows.

* Inputs are the denominator $d$, the 16 outcome counts in the same order as above, two same-party moments and four triple correlators in order $XYY,YXY,YYX,XXX$. The last six numbers are scaled by $d$.
* Outputs are $dS$, $dM$, a combined normalisation and non-signalling flag, 15 principal minors and two flags for positive semidefiniteness and positive definiteness. Subsets use masks 1 through 15, with $A_0,A_1,B_0,B_1$ assigned bits 0 through 3. Each order-$k$ minor has scale $d^k$.
* The driver requires $1\le d\le64$, each count in $[0,d]$ and every scaled correlator in $[-d,d]$. It allows inconsistent setting totals within these bounds to exercise the validity flag. The definiteness flags describe the supplied matrix independently of this flag. The three-party scores use separate data from the two-party table.

The [kernel](native/kernel.c) groups determinant terms by permutation cycles. A quartic expansion has 24 signed products, each of magnitude at most $64^4$. Even before cancellation their sum of magnitudes is at most $402\,653\,184$, inside signed 32-bit range. The lower-order minors have at most six terms each. The oracle uses unbounded integers and recursive cofactor expansion. The scalar kernel has automatic vectorisation disabled, while the two explicit vector paths process eight and sixteen rows at a time. A scalar tail handles the remainder.

The corpus covers deterministic assignments, mixtures, extremal moments, Gram matrices of different ranks, broken marginals and invalid setting sums. Each implementation is also checked on unaligned slices of lengths 0 through 31 with guards against stray writes. An example that defeats a leading-minors-only test has $(E_{00},E_{01},E_{10},E_{11})=(1,1,1,-1)$ and both same-party entries equal to 1. Its leading minors are $1,0,0,0$ but the principal minor on $A_0,A_1,B_1$ equals $-4$.

## Faults and timing

The Python suite changes 33 certificate fields or records, submits ten malformed inputs and changes nine generating formulae in temporary copies. Each formula change must reach the intended mathematical rejection. The native suite compiles 17 single-edit variants on each of the three paths, then also flips one bit in each of 20 output columns per path. A single surviving fault fails the run. Repeated test modes are counted once.

After warm-up, each of seven trials processes the same 8,195 rows 256 times per implementation in rotating order. Process CPU time excludes input generation, parsing and post-trial comparison. The fourth sorted time is the median. Each reported speed-up divides the scalar median by the corresponding vector median. Results depend on the processor, memory system and compiler.
