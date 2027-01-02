# Cook–Mertz Catalytic Tree Evaluation, Hellerman–Xu c=25 BPS Operators, and XSA/CPLM/ICLL Exact Spectral-Causal Bounds

This bundle certifies four exact-operator results in pure standard-library
`int`/`Fraction` arithmetic (Layer-1) and declared `float64` (Layer-2), each with
adversarial negative controls:

| Result | Statement |
|---|---|
| **Cook–Mertz catalytic tree evaluation** (`arXiv:2502.17779`) | A live 3-register catalytic evaluator over $\mathbb{F}_{17}$ evaluates a height-3 nonlinear binary tree (7 gates: XOR/NAND/OR/AND, multilinear degree $D=2$) using only **3 shared field registers** — strictly beating the black-pebble space lower bound $h+1=4$. Verified across 4 `(leaves, arbitrary_garbage)` tuples covering both `truth=1` and `truth=0`: exact output delta AND bit-exact restoration of all catalytic garbage registers. Fails cleanly on `n_pts=2` under-sampling (corrupts output `delta=8 != 1` and garbage) and on omitted uncomputation (permanently corrupts all catalytic registers). |
| **Williams AM–GM block saddle** (`arXiv:2502.17779`) | At $t=2^{30}$, the optimal block size $b^*=\sqrt{t\log_2 t}$ achieves $S^*=2\sqrt{t\log_2 t} \approx 358{,}955$, which is **`99.71x` better than Hopcroft–Paul–Valiant** $t/\log_2 t$. A `4x` block mistuning pays the exact AM–GM penalty `17/8 = 2.125x`; `b=1` collapses `>10,000x`. |
| **Hellerman–Xu `c=25, a=2` modular & BPS exact operators** (`arXiv:2612.49072`) | Exact-`Q` verification that compact free-boson primaries ($R=2$) satisfy $h_L-h_R=J$, $h_L+h_R=a+\widehat{E}$, and $\widehat{E}\ge\|J\|$ across all `81/81` lattice vectors (`5` BPS saturations). Barycenter discretization achieves exact zero+first moment cancellation ($M_0=M_1=0$, $M_2=-3/20$). $\Theta_\varrho$ and Gaussian filler satisfy $T/S$ modular invariance to `<1e-12`, vs uncompensated $S=0.068$ and half-spin $T=1.329$ violations. Eq. 3.4 $O(y^{3/2})$ subtracted Poincaré tail cut: `96.6% -> 4.6%` (`21x` suppression) from $R=15 \to 30$. |
| **XSA × CPLM & ICLL × Cyborg-LM exact spectral/causal operators** (`arXiv:2603.09078`, `2610.19247`, `2401.12973`) | Hidden XSA $(1-\alpha_{ii})$ shrinkage: shifting $\alpha_{ii}$ from `1/5` to `3/5` scales $z$ by exact `1/2`. SpamLang annihilation ($\|z\|^2=0$) vs CPLM copy $p_{CP}=1$ and `250x` wider gradient channel ($D/V=9/8000$ vs $D/t=9/32$). 3-layer 2-gram head achieves `16/16` vs rank-4 LTI/1-gram ceiling `1/2` (deficit `12`). Cyborg-LM (`23,557` programs, KL gain `4/25`) prefix causality `0/3` vs lookahead leak `3/3`. |

The [full report](REPORT.md) records sources, scope boundaries, all six checks
(C01–C06) and all seven adversarial traps (T1–T7).

## Reproduce the checks

Use Python 3.10 or later on Linux. The program uses only the standard library.

~~~sh
export PYTHONDONTWRITEBYTECODE=1
python3 -I -B verify_catalytic_c25_bps_xsa_operators.py
python3 -I -O -B verify_catalytic_c25_bps_xsa_operators.py
python3 -I -B -W error verify_catalytic_c25_bps_xsa_operators.py
~~~

All three modes must print byte-identical stdout (compare with `sha256sum`) and report
`6/6` checks and `7/7` traps passed, exiting `0`. The verifier uses zero bare `assert`
statements; every check returns an explicit boolean.

## Scope & anti-confabulation notes

- **`antifold.com`** is a systems/computation research thesis site ("Computation as a
  physical process"), **not** a protein inverse-folding tool. Zero protein/backbone
  equations appear on the site; this bundle does not claim otherwise.
- **`attention-motifs.github.io/v2`** is an interactive PCA/HDBSCAN/Leiden visualization
  suite; **`poteto/brainmaxxing`** is a markdown vault agent workflow skill set. Neither
  contains closed-form equations; all operators here are drawn directly from the cited
  arXiv sources.
- Layer-1 results use exact `Fraction`/`int` arithmetic (no floats). Layer-2 results
  are explicitly declared `float64` and are labeled as such in the verifier output.

| File | Contents |
|---|---|
| `verify_catalytic_c25_bps_xsa_operators.py` | Pure-stdlib 3-mode verifier: XSA/CPLM shrinkage + SpamLang + gradient-channel laws, ICLL 2-gram head vs LTI rank wall, Cyborg-LM prefix causality, live Cook–Mertz 3-register catalytic tree evaluator over $\mathbb{F}_{17}$, Williams AM–GM block saddle, Hellerman–Xu free-boson BPS bound + barycenter moments + modular invariance + Eq. 3.4 Poincaré convergence, 7-trap ledger, and co-adaptive meta-rubric. |
| `REPORT.md` | Full report: sources, per-check results, traps, and cross-portal operator collisions. |
| `README.md` | This file. |
