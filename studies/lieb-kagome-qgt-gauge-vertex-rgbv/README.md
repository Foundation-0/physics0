# Exact algebraic laws for the Lieb and Kagome quantum geometric tensor

This study proves 49 exact algebraic laws for the Lieb flat band quantum geometric tensor, the orbital embedding gauge shift quadratic form, the Kagome three sublattice metric, and RGBV polynomial identities. All statements use integer arithmetic in Lean 4.37.1 with only the Init library.

For the Lieb flat band, the cleared determinant of the quantum geometric tensor vanishes for every two component state. Its real determinant equals the squared half Berry curvature. Embedding the two components into three orbitals preserves the null determinant.

For the orbital embedding gauge shift, the quadratic form reaches its minimum at the vertex `-tau_emb` under the phase convention `e^{+i k dot tau}`. That sign is corrected relative to the opposite phase convention. Exact integer and rational minimality criteria are proved.

For the Kagome three sublattice metric, every row sums to zero and the determinant vanishes. A state with all three sublattice amplitudes nonzero gives rank two and a positive cleared quantum geometric tensor determinant, which separates Kagome from the Lieb null case.

For RGBV, the null cone `r^2 + b^2 = G^2` holds for every pair of integers. The metallic mean crossing satisfies `G^4 - s^2 G^2 - s^2 = 0` with `2 s^2 = 1` at the real purple star point, and no integer `s` solves `2 s^2 = 1`.

## Files

| File | Contents |
| --- | --- |
| `LiebKagomeQgtGaugeCore.lean` | 49 public theorems over integer coordinates, Gaussian integers, gauge shift quadratics, the three sublattice metric, and RGBV identities |
| `check_axioms.lean` | Axiom audit for all 49 theorems |
| `verify_lieb_kagome_qgt_gauge_rgbv.py` | Independent exact verifier using integers and `Fraction` only, with no floats and no bare asserts |
| `lean-toolchain` | Lean version pin `leanprover/lean4:v4.37.1` |
| `README.md` | This description and the replay commands |
| `SHA256SUMS.txt` | Hash manifest for the other five files |

## Reproduce locally

Run these commands from the study directory with Lean 4.37.1 and Python 3.10 or later. The Lean checker reads the compiled module from the local directory. Delete the generated olean file after the check so the directory keeps the six listed files.

```sh
lean -DwarningAsError=true -o LiebKagomeQgtGaugeCore.olean LiebKagomeQgtGaugeCore.lean
LEAN_PATH=. lean -DwarningAsError=true check_axioms.lean
LEAN_PATH=. leanchecker --fresh LiebKagomeQgtGaugeCore
python3 -I -B verify_lieb_kagome_qgt_gauge_rgbv.py
python3 -I -O -B verify_lieb_kagome_qgt_gauge_rgbv.py
python3 -I -B -W error verify_lieb_kagome_qgt_gauge_rgbv.py
sha256sum -c SHA256SUMS.txt
rm -f LiebKagomeQgtGaugeCore.olean
```

The three Python modes produce byte identical stdout with SHA256 `c860413ae4f0bda8cf3ed9479d0864626e48b684e37732ee605c1bca4a661c20`. The counts are 196 family A cases with 40 normalized, 6384 family B cases, 125 family C cases, 1681 family D cases with 1 signed witness, 9 mutation traps, and 0 failures.

The output also prints its own internal digest `RESULT_SHA256=9ca43a9e5dca2eb12440e5a0eaedf1d0f1279c7169fe5c72c728e2158f810604`.

The Lean files use `Init` only. The axiom audit reports only the standard Lean axioms `propext`, `Classical.choice`, and `Quot.sound`, with 0 sorry, admit, axiom, native_decide, or ofReduceBool declarations.

The external kernel check and the exactness audit report 0 policy violations, 0 cache underreports, and 0 kernel closure extras.
