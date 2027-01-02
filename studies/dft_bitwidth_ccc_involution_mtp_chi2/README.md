# Exact-DFT bit-width conservation, CCC conformal involution, MTP rank wall, and chi^(2) ladder

This bundle certifies four exact-arithmetic operator results in pure standard-library
`int`/`Fraction` arithmetic, each with adversarial negative controls:

| Result | Statement |
|---|---|
| Exact-DFT bit-width conservation | Any linear circuit with $G$ gates and max scalar L1 weight $M$ computing the Sylvester Hadamard $H_n$ obeys $G \log_2 M \ge \tfrac12 n \log_2 n$, so the $O(n\sqrt{\log n})$ exact-DFT algorithm forces $\log_2 M = \Omega(\sqrt{\log n})$ and conserves total bit work at $\Omega(n \log n)$. Certified with exact $N=60$ NTT mod $241$ (5-smooth, Parseval-exact). |
| CCC conformal inversion | The reciprocal conformal Friedmann map conserves the charge $I = AB$, has the unique fixed point $\lambda^4 = A/B$, and induces the general barotropic involution $w' = -\tfrac23 - w$ (radiation $\leftrightarrow$ $\Lambda$, dust $\leftrightarrow$ exotic $w=-\tfrac23$). Holographic identities (I)-(III) certify symbolically, with injection-fossil hollowness $r_G > 144$ Mpc. |
| MTP rank wall | On the correlated 2-byte joint $P = \tfrac14 I_4$, every rank-1 (MTP) product satisfies $\prod u_i v_i \le 1/65536$ (exact AM-GM over 1,225 rational simplex pairs), rank-2 lifts $16\times$ to $1/4096$, rank-4 is lossless; parallel vs ordered diffusion unmasking differs by $4\times$ coherence. |
| chi^(2) photon blockade | The atom-free $\chi^{(2)}$ ladder splits by $0, 8g^2, 24g^2, 64g^2$ in sectors $N=1..4$ (exact $3{:}1$ squared anharmonicity), and the TFLN/SiO2 slab contrast $\Delta n^2 = 72/25$ gives a zero-cutoff fundamental $\mathrm{TE}_0$ guided mode. |

The [discovery map](DISCOVERY_MAP.md) records sources, factual corrections, all six
checks (E1-E6) and all six adversarial traps (T1-T6).

## Reproduce the checks

Use Python 3.10 or later on Linux. The program uses only the standard library.

~~~sh
export PYTHONDONTWRITEBYTECODE=1
python3 -I -B verify_dft_ccc_mtp_chi2.py
python3 -I -O -B verify_dft_ccc_mtp_chi2.py
python3 -I -B -W error verify_dft_ccc_mtp_chi2.py
~~~

All three modes must print byte-identical stdout (compare with `sha256sum`) and report
`6/6` checks and `6/6` traps passed, exiting `0`. The verifier uses zero floats and zero
bare `assert` statements; every check returns an explicit boolean.

| File | Contents |
|---|---|
| `verify_dft_ccc_mtp_chi2.py` | Exact Sylvester-Hadamard determinants, bit-width conservation table, Kronecker packing witness, N=60 NTT mod 241 roundtrip + Parseval, conformal Friedmann duality and barotropic involution, symbolic holographic identities, PC rank-wall AM-GM, diffusion ordering coherence, chi^(2) Fock-sector splittings, TFLN waveguide window, Machin pi bracket, and traps T1-T6. |
| `DISCOVERY_MAP.md` | Sources, corrections, per-check results, traps, and verdicts. |
| `README.md` | This file. |
