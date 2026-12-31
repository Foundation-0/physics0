# Doped square-lattice Hubbard model at U = 8, n = 7/8: an exact sum-of-squares lower bound

This study certifies an exact lower bound on the ground-state energy per site of the
two-dimensional square-lattice Hubbard model at interaction strength U = 8 and filling
n = 7/8 (one hole per eight sites):

**e(U = 8, n = 7/8) >= -5521/6250 = -0.88336**, in units of the hopping amplitude t.

The certificate is a sum-of-squares proof over local fermion operators. Every number in
the verification path is an integer or a reduced fraction; no floating-point arithmetic
enters the check.

## Result and honest comparisons

| Reference | Value | This bound minus reference |
| --- | ---: | ---: |
| Previous certified bound at this filling ([Foundation-0/physics0#28](https://github.com/Foundation-0/physics0/issues/28)) | -1.0724884625 | +0.1891284625 |
| Nonuniform 3x3 cluster sum-of-squares, floating point | -0.966536 | +0.083176 |
| Han bootstrap at K = 7, floating-point SDP ([arXiv:2006.06002](https://arxiv.org/abs/2006.06002), Table 2) | -0.867 | -0.01636 |
| 8-site twisted-torus exact diagonalization | -0.84950807 | -0.03385 |
| AFQMC / DMRG estimates, not bounds ([arXiv:1505.02290](https://arxiv.org/abs/1505.02290), Table V) | -0.766(1) / -0.759(4) | above this bound, as required |

The bound improves the best previously certified value at this filling by +0.1891284625.
It remains 0.01636 below Han's floating-point K = 7 bootstrap value and 0.03385 below the
8-site twisted-torus ceiling.

Both of those are floating-point numbers, not certificates, so this is still the strongest
certified statement at this filling. No priority is claimed for the method, which is the
known sum-of-squares and bootstrap approach.

## What is proved, and what is not

- `verify_hubbard_doped_sos.py` re-checks both certificates in exact rational arithmetic
  and certifies e >= -5521/6250 (main certificate) and e >= -6147/6250 = -0.98352 (small
  certificate).

- It recomputes all fermion algebra itself and shares no code with the search. It contains
  zero float literals and zero bare `assert` statements, and it rejects 40 of 40 mutated
  certificates.

- `HubbardDopedLowerBound.lean` imports only `Init`, has 32 theorems, and contains no
  `sorry`, `admit`, `axiom`, `native_decide`, `unsafe` or `partial`.

- It proves the soundness of the method over any ordered commutative ring (`cert_sound`),
  the per-site sum and the infinite-volume limit (`torus_split`, `limit_lower`), and it
  kernel-evaluates the small certificate to -0.98352 (`star_relaxation_bound`,
  `thermodynamic_bound`). That alone beats the previous certified bound of -1.0724884625.

- The headline value -0.88336 rests on the Python checker, not on the Lean kernel. The
  step from fermion operators to the coefficient table is also checked only in Python.

- The certified bound at half filling from [Foundation-0/physics0#30](https://github.com/Foundation-0/physics0/issues/30)
  (-0.64634125) is a different filling and is not compared directly; the same relaxation
  run at half filling gives -0.61911, which was not rounded or certified here.

## Method in one paragraph

Take a fixed-density ground state on a large torus, averaged over translations, the point
group, spin SU(2) and complex conjugation. For every local operator its expectation
satisfies positivity, the equations of motion, spin symmetry and unit bounds on one-body
density matrices.

The certificate writes the energy density as a constant plus a sum of squares with strictly
positive rational pivots, plus commutator terms, plus a chemical potential term, plus a
residual. The bound is the constant minus the full absolute residual, so all rounding
error is charged and never ignored.

The bound holds on every sufficiently large torus, hence in the infinite-volume limit.

## How to verify

```sh
sha256sum -c SHA256SUMS
python3 -I -B run_r4.py          # three interpreter modes, byte-identical output
lake build                        # Lean 4.37.1, no dependencies
lake env leanchecker --fresh HubbardDopedLowerBound
```

`run_r4.py` runs the checker under `-I -B`, `-I -O -B` and `-I -B -W error` and compares
the outputs byte for byte.

The recorded run is in `R4.txt`: all three modes return 0 with empty stderr and stdout
SHA-256 `4cfa4d5553108ea7714fcff56746ce249d02128d933706f8f2622056fbb13e5e`.

The Lean build and `lake env leanchecker --fresh HubbardDopedLowerBound` both returned 0,
and `#print axioms` reports only the standard axioms (propext, Classical.choice, Quot.sound).

## Files

| File | Role |
| --- | --- |
| `verify_hubbard_doped_sos.py` | exact rational checker (verification path) |
| `run_r4.py`, `R4.txt` | three-mode parity runner and its recorded output |
| `claim.json` | claimed values, compared against but never used in the computation |
| `cert_main.json.gz` | headline certificate (30 blocks, 1125 positive pivots, 1499 operators) |
| `cert_lean_instance.json.gz` | small certificate, same operator set as the Lean instance |
| `HubbardDopedLowerBound.lean`, `lakefile.toml`, `lake-manifest.json`, `lean-toolchain` | Lean proof of method soundness and the small certificate |
| `ed_8.txt`, `ed_10.txt`, `sanity.txt` | floating-point plausibility checks against small clusters and known energies |
| `search/` | floating-point discovery helpers, not trusted; the verifier shares no code with them and no result here depends on running them |
| `SHA256SUMS` | SHA-256 over every other file in this directory |

The small-cluster numbers in `ed_8.txt`, `ed_10.txt` and `sanity.txt` are plausibility
checks only. The operator supports do not embed in tori that small, so the theorem makes
no claim about them.
