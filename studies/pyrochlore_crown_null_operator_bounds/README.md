# Exact pyrochlore energy bounds from an 18-spin crown

For the spin-1/2 nearest-neighbour Heisenberg antiferromagnet on the pyrochlore lattice, this study proves

$$e_0\ \ge\ -\frac{1077427}{2000000} = -0.5387135\quad\text{per spin},\qquad H=\sum_{\langle ij\rangle}\mathbf S_i\cdot\mathbf S_j .$$

The uniform-pyrochlore bound in [physics0#44](https://github.com/Foundation-0/physics0/pull/44) is $-0.562396$ in the same units. That study left open why its exact 12-spin bound trails the published numerical 18-spin crown, $-0.549832(8)$. Here the crown is certified exactly, then improved with operators that cancel over the lattice.

| Certificate (18 spins) | Exact lower bound | Decimal |
|---|---:|---:|
| [Bond weights only](certificates/crown18-bonds.txt) | $-5501583/10^7$ | $-0.5501583$ |
| [Plus two-spin null terms](certificates/crown18-two-spin-null.txt) | $-219843/400000$ | $-0.5496075$ |
| [Plus four-spin null terms](certificates/crown18-four-spin-null.txt) | $-1077427/2000000$ | $-0.5387135$ |

**This is not claimed as a record.** An unreviewed public claim of $-0.513117$ is stronger if it is valid for this lattice. Four-spin counterterms on an 18-spin cluster were also published before this study. Neither source has been checked here. See [PRIOR_ART.md](PRIOR_ART.md).

A lower bound does not give the ground-state energy. The best variational energy we located is $-0.489472(8)$, so a gap of about $0.049$ remains. Nothing here identifies a phase.

[REPORT.md](REPORT.md) has the proof, the controls and what did not work.

## Check the results

The main checker needs Python 3.10+, NumPy and SciPy. The second needs only a C compiler with 128-bit integers.

```sh
sha256sum -c SHA256SUMS
python3 -B verify_crown.py certificates/*.txt
cc -O3 -march=native -fopenmp independent_check.c -o /tmp/independent_check
for c in certificates/*.txt; do /tmp/independent_check "$c"; done
python3 -B negative_controls.py /tmp/independent_check fast
python3 -B negative_controls.py /tmp/independent_check psd
```

On four cores each checker takes about a minute per certificate. [RESULTS.txt](RESULTS.txt) records the runs.

| Path | Contents |
|---|---|
| `certificates/` | Site coordinates, integer weights and the claimed bound, as plain text |
| `verify_crown.py`, `independent_check.c` | Two exact checkers that share no code |
| `negative_controls.py` | Corrupted certificates that both checkers must reject |
| `control/` | Finite-size calculations by other methods (floating point) |
| `search/` | The numerical search. Nothing in the proof depends on it |
