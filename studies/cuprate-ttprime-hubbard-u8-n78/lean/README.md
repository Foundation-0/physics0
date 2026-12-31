# Lean 4.37.1 package for the t-t'-U bounds (only `Init` is imported)

| part | content |
|---|---|
| `Hubbard/{Algebra,State,Check,Walk,Pack,Gram,Sound,Bound,Reach}.lean` | the checker and its soundness proof, taken over unchanged from the earlier t' = 0 study |
| `Hubbard/Diag.lean` | the Hamiltonian with t' (`hamT`), the diagonal-bond moment (`wb_diag`), the final comparison (`final_soundT`) and the main implication (`Reach.boundT`) |
| `TpM15`, `TpM14`, `TpP15`, `Tp0New` | generated certificates for t' = -1/5, -1/4, +1/5 and 0: data in `Data/`, kernel evaluations in `Run/`, theorems in the root module |
| `dev/Axioms*.lean`, `dev/Neg*.lean`, `dev/check_controls.sh` | axiom listings, negative controls, and the script that checks both |
| `tools/simulate.py` | evaluates every kernel statement in Python; a test of the data, not a proof |

## Statement

`EnergyBoundT p q nu de`: for t = 1, t' = p/q, U = 8 and 7/8 electrons per site, every translation-invariant state satisfies q e >= -q nu/de, that is e >= -nu/de. `M.hamT p q` is q times the Hamiltonian per site, which avoids division in the ring.

Each root module has `energy_exact`, the same bound written out (`energy_ge_exact`), and two rounded forms (`energy_ge_decimal`, `energy_ge`).

## Build

```bash
lake build Hubbard.Diag          # the general proofs, seconds
lake build TpM15                 # one certificate
lake env leanchecker --fresh TpM15
bash dev/check_controls.sh TpM15
```

One kernel evaluation needs up to about 3 GiB. The imports between `Run` modules allow two at a time, so that one certificate builds under an 8 GiB cap. A plain `lake build` runs all four certificates at once and needs about four times as much, so build them one after another.

## Negative controls

Each `dev/Neg*.lean` has six theorems saying that a corrupted statement evaluates to `false`. For t' /= 0 they are: one unit less in the numerator, no diagonal segment, the opposite sign of t', a nearest-neighbour pair in place of the diagonal pair, a skipped segment, and no Ward identities.

For t' = 0 the diagonal segment adds zero, so three of these would be empty. They are replaced by a missing symmetry segment and by non-zero weights on the diagonal and nearest-neighbour terms.

`dev/check_controls.sh` also turns every `= false` into `= true` and requires that each of these theorems fails to compile.

## Regenerating the data

`python3 -B ../search/mklean2.py ../cert_tm1_5.json.gz . TpM15 11 2` rewrites `TpM15` byte for byte. The names of the other certificates are `tm1_4` for `TpM14`, `tp1_5` for `TpP15` and `t0` for `Tp0New`.
