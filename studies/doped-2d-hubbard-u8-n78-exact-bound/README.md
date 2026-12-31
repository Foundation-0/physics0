# Exact lower bound for the doped 2D Hubbard model at U = 8, n = 7/8

This study proves an exact lower bound on the energy per site of the two-dimensional Hubbard model on the infinite square lattice, with t = 1, U = 8 and density n = 7/8. Every translation-invariant state has energy per site

    e >= -4178090731359259806605745 / 4835703278458516698824704 = -0.864008912616969980...

where the denominator is 2^82. A Lean 4 kernel certificate and an independent Python verifier that uses integers and fractions only, with no floats, prove this same fraction.

| bound on e (U = 8, n = 7/8) | value | status |
|---|---|---|
| this work | -0.8640089126... | exact rational, Lean kernel plus independent Python |
| Han 2020, K = 7 (arXiv:2006.06002, Table 2) | -0.867 | infinite lattice, numerical SDP |
| physics0#31 | -5521/6250 = -0.88336 | exact rational |

This work improves on Han's K = 7 bound (-0.867, arXiv:2006.06002) by +0.002991087383, with an exact, machine-checked certificate, and on physics0#31 (-0.88336) by +0.019351087383.

## What the Lean proof covers

Lean proves the whole implication from the anticommutation relations of the fermion operators: the product rule for normal-ordered monomials, the Pauli (Ward) identities, D4 averaging over the point group, translation invariance, positivity of the averaged form, the norm bounds |w(E(D))| <= 2^p for an operator with p pairs, and the identification of the Hamiltonian per site.

The certificate is a sum of squares over 80 orbits of operators, and the kernel evaluates it in 16 pair segments, one Ward segment, one symmetry segment and a final comparison. The six headline theorems (energy_exact, energy_ge_exact, energy_ge_decimal, energy_ge, energy_gt_han, Cert.run_sound) depend only on the axioms propext, Classical.choice and Quot.sound.

## What the Lean proof does not cover

1. That the thermodynamic-limit ground-state energy per site at density 7/8 is the infimum over translation-invariant states of that density. This is the standard averaging argument, and it stays outside Lean.

2. That a CAR algebra and a state of density 7/8 exist. The theorems are universally quantified over all such algebras and states, and existence is textbook material.

3. Independence from the Lean kernel. leanchecker replays every declaration with Lean's own kernel, including its big-number arithmetic, so it is not a second kernel implementation. The independent Python verifier is the second check of the same certificate.

## Reading the comparison

Han's K = infinity entry, -0.77(3), is an extrapolation and not a rigorous bound, and his table quotes DMET -0.749(7). Numerical estimates of the true energy sit near -0.75, so the bound is still about 0.11 below them. Anderson-type bounds from exact diagonalisation of larger clusters were not exhaustively audited, so no global record is claimed here.

## Files

- cert_main80.json.gz: the exact certificate (80 seed operators, 10 blocks per sector)

- verify_hubbard_doped_beat_han.py: the independent verifier; it re-derives 51840 operator products and 909 Ward identities from the anticommutation relations and rejects 63 of 63 mutations

- lean/: the Lean 4.37.1 sources, importing only Init; Hubbard.lean states the headline theorems, and Hubbard/Data plus Hubbard/Run hold the certificate and its kernel segments

- lean/dev/Neg.lean: six negative controls, each a corrupted statement the kernel evaluates to false

- search/mklean.py and lean/dev/mkrun.py: optional generators of the data modules; they are not trusted, because the kernel checks their output

- R4.txt and lean_receipt.txt: receipts of the Python parity runs and of the Lean build, replay and axiom checks

- SHA256SUMS: sha256 of every file in this directory

## Reproduce

```bash
python3 -I -B verify_hubbard_doped_beat_han.py   # about a minute
cd lean
lake build Hubbard                               # about a minute
lake env leanchecker --fresh Hubbard             # about three minutes
lake env lean dev/Neg.lean                       # negative controls
```
