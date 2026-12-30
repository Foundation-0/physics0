# Exact lower bounds for the doped t-t'-U Hubbard model at U = 8, n = 7/8

This study proves exact rational lower bounds on the energy per site of the Hubbard model with nearest-neighbour hopping t = 1, diagonal hopping t', U = 8 and density n = 7/8 on the infinite square lattice:

    H = -t sum_<ij>,s (c+_is c_js + h.c.) - t' sum_<<ij>>,s (c+_is c_js + h.c.) + U sum_i n_iu n_id

Every translation-invariant state of density 7/8 has energy per site e >= B:

| t' | exact bound B | decimal, rounded down | Lean module |
|---|---|---|---|
| -1/5 | -10269171417025832604750499 / 12089258196146291747061760 | -0.849445950315 | TpM15 |
| -1/4 | -8238762450893512026926083 / 9671406556917033397649408 | -0.851868071352 | TpM14 |
| +1/5 | -269073466601664868292271 / 302231454903657293676544 | -0.890289419702 | TpP15 |
| 0 | -4138173705709097433413873 / 4835703278458516698824704 | -0.855754265185 | Tp0New |

Each fraction is proved twice from the same certificate: by the Lean 4 kernel and by an independent Python verifier that uses integers and fractions only.

## Comparison

| source | t' | energy per site | rigorous for the infinite lattice |
|---|---|---|---|
| this study | 0 | -0.855754265185 | yes, exact |
| physics0#33 | 0 | -0.864008912617 | yes, exact |
| Han 2020, K = 7 ([arXiv:2006.06002](https://arxiv.org/abs/2006.06002), Table 2) | 0 | -0.867 | numerical SDP |
| this study | -1/5 | -0.849445950315 | yes, exact |
| Chen 2026, Pfaffian backflow, 32x32 torus (quoted in [arXiv:2611.16430](https://arxiv.org/abs/2611.16430), Table 1) | -0.2 | -0.74569(1) | no, variational on a finite torus |

At t' = 0 the bound is higher than the earlier exact one by 0.008254647432 (+0.008255) and higher than Han's K = 7 value by 0.011245734815 (+0.011246).

The bounds are rigorous but not tight. At t' = -1/5 the bound lies 0.1038 per site (about 14 %) below the Pfaffian backflow energy. A short literature search found no earlier rigorous lower bound with non-zero t'. The search was not exhaustive, so no priority is claimed.

## Corollaries

These follow from the four fractions by hand. They are not formalised in Lean.

- **All t' in [-1/4, 0].** At fixed density e(t') is an infimum of functions linear in t', so it is concave, and the chord between two certified values is a lower bound in between: e(t') >= (1 + 4t') B(0) - 4t' B(-1/4). In particular e(t') >= -0.855754265185 on the whole interval.

- **Electron doping, n = 9/8.** The particle-hole map gives e(t', 9/8) = e(-t', 7/8) + 1 at U = 8. The certified value at +1/5 therefore gives e(-1/5, 9/8) >= 0.109710580298, and the one at -1/5 gives e(+1/5, 9/8) >= 0.150554049685.

The bounds at +1/5 and -1/5 differ, but two different lower bounds do not prove that the energies differ. The verifier proves the asymmetry exactly only on the open 2x2 cluster with three electrons.

## What the Lean proof covers

The theorem `energy_exact` of each module states `EnergyBoundT p q nu de`: for t' = p/q, every translation-invariant state with 7/8 electrons per site satisfies q e >= -q nu/de. It holds for every CAR algebra over the lattice and every linearly ordered commutative ring of values.

Lean derives this from the anticommutation relations: normal ordering, Pauli (Ward) identities, D4 averaging, positivity of the sum of squares, norm bounds, and the identification of the Hamiltonian per site including the two diagonal bonds. Each certificate has 125 operator orbits, evaluated by the kernel in 22 pair segments, 2 Ward segments, 1 symmetry segment and 1 diagonal-hopping segment.

The sources import only `Init` (Lean 4.37.1), with no `sorry`, no added axiom and no `native_decide`. All four root modules were built and replayed with `leanchecker --fresh`. The headline theorems depend on propext, Classical.choice and Quot.sound only. `lean/LEAN_RECEIPT.txt` has the exit codes, times and peak memory.

Each certificate has six negative controls, for example one unit less in the numerator or the opposite sign of t'. The kernel evaluates all 24 corrupted statements to false, and the same statements claimed true fail to compile.

## What the Lean proof does not cover

1. That the ground-state energy per site at density 7/8 is the infimum over translation-invariant states. This is the standard averaging argument.

2. That a CAR algebra and a state of density 7/8 exist. The theorems quantify over all of them.

3. Independence from the Lean kernel. `leanchecker` replays the declarations with Lean's own kernel, so the Python verifier is the separate second check.

4. The two corollaries, and the upper bounds printed by the Python verifier.

## Python verification

`verify_cuprate_ttprime_hubbard.py` needs only the standard library. It re-derives 126000 + 51840 operator products and all Ward identities from the anticommutation relations, for the four certificates above and for a fifth, `cert_t0_80orbs.json.gz`, which reproduces the earlier t' = 0 fraction.

- Three interpreter modes (`-I -B`, `-I -O -B`, `-I -B -W error`) exit with 0, leave stderr empty and print identical output, SHA-256 `6963330e6b4f3117dfd84a5fdd08a0d773960a1456ede2bfaaf99e29cc5dcaf4` (`R4.txt`).

- 353 of 353 mutations are rejected, among them a flipped t', dropped diagonal bonds, one unit added to a numerator, dropped Ward identities and changed pivots. 8 of 8 corrupted certificate files are rejected (`checks/bad_inputs.log`).

- Open 2x2 and 4x2 clusters give rigorous upper bounds between -0.546 and -0.572. They exclude a sign or normalisation error, but do not measure how tight the lower bounds are.

## Files

- `cert_*.json.gz`: the five exact certificates

- `verify_cuprate_ttprime_hubbard.py`, `r4.sh`, `R4.txt`: verifier, parity script and its receipt

- `lean/`, `lean/LEAN_RECEIPT.txt`: Lean package and its receipt; start with `lean/README.md`

- `checks/`: sign convention, solver test at U = 0, corrupted inputs, 4x4 torus (floating point except for the corrupted inputs)

- `search/`: solver, rounding and Lean data generator. None of it is trusted. The solver steps need numpy and a C++ compiler

- `SHA256SUMS`: hashes of all other files

## Reproduce

```bash
sha256sum -c SHA256SUMS
bash r4.sh                                 # three parity runs, about two minutes
cd lean
for m in TpM15 Tp0New TpM14 TpP15; do lake build $m && lake env leanchecker --fresh $m; done
bash dev/check_controls.sh                 # axioms and negative controls
```
