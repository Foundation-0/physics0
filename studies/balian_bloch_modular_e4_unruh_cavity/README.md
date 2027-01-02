# Balian-Bloch modular E4 Unruh cavity classification

This study proves the complete classification of discrete Unruh thermal radiation across cavity geometry, boundary condition, and spin. Every high-temperature power of the horizon ratio is fixed exactly by Seeley-DeWitt heat-kernel coefficients, computed with a Mellin-Barnes representation of the thermal energy.

The result is a no-go theorem: no physical 3D Unruh cavity can reproduce MiHsC, quadratic Ham, or MOND/SPARC behavior, verified against the Cassini Saturn ephemeris and SPARC galaxy rotation curves.

The full mathematical report with every theorem, table, and astrophysical bound is in [REPORT.md](REPORT.md). The classification continues the cavity program of Foundation-0/physics0#58.

## Main results

| Cavity | Spin | Surface term | Leading correction | Deep-MOND tail |
|---|---|---|---|---|
| 1D cavity (modular $E_2$) | Bose | $-2\alpha$ | $+\frac{\pi^2}{9}\alpha^2$ | exponential |
| 3D 1-index radial (modular $E_4$) | 1-index | $0$ | $-\frac{h^4}{16\pi^4}$ | exponential |
| Periodic torus $T^3_L$ | scalar/EM | $0$ | $-240\pi\alpha^3$ (zero-mode gap) | exponential |
| PEC parallel plates | EM | $0$ | $+\frac{\pi^4}{3}\alpha^4$ | grows as $+\frac{30\zeta(3)}{\pi^2}\alpha$ (gapless TM$_0$) |
| Cube $[0,L]^3$ Dirichlet/Neumann | scalar | $\mp\frac{90\zeta(3)}{\pi^2}\alpha$ | $\pm 15\pi\alpha^2$, corner terms | exponential |
| Cube $[0,L]^3$ PEC EM | EM | $0$ (Balian-Bloch exact) | $-15\pi\alpha^2$, $+60\pi\alpha^3$ | exponential |
| Sphere $B^3(R)$ Dirichlet/Neumann/Robin | scalar | $\mp\frac{90\zeta(3)}{\pi^2}\alpha$ | curvature and log anomalies | exponential |
| Sphere $B^3(R)$ PEC/PMC EM | EM | $0$ (Balian-Bloch exact) | $-80\alpha^2 + 450\alpha^3 + \frac{512}{7}\alpha^4\ln\alpha$ | exponential |
| Sphere $B^3(R)$ MIT-bag Weyl | spin-1/2 | $0$ (chiral) | $-\frac{80}{7}\alpha^2 + \frac{1280}{49}\alpha^4\ln\alpha$ | exponential |

Dual-boundary-condition electromagnetic and chiral fermion cavities cancel the linear term identically (Balian-Bloch), which lets them survive Cassini by four orders of magnitude over MiHsC. Every bounded cavity then fails SPARC because its positive spectral gap forces exponential Boltzmann freeze-out, giving rising rotation curves and a destroyed baryonic Tully-Fisher relation.

## Replay the verification

Requires Python 3.10+ with `numpy` and `scipy`. From this directory:

```sh
python3 -I -B verify_balian_bloch_unruh_cavity.py
python3 -I -O -B verify_balian_bloch_unruh_cavity.py
python3 -I -B -W error verify_balian_bloch_unruh_cavity.py
```

All three modes exit 0, write nothing to stderr, and produce byte-identical stdout:

- `PASS=21, FAIL=0, TRAPS=6/6`, zero bare `assert` statements
- stdout SHA-256: `d7f890aef35e3c02acb8ed8fe64cc0326b722543670814c517797ef910aa8ff7`
- script SHA-256: `199dd80e4340532e383c15742b7d559f03aa7ffba5e173d17793c43e3ce7b8e7`

## Files

| File | Contents |
|---|---|
| `REPORT.md` | Standalone mathematical report: classification theorem, exact heat-kernel coefficients, and the Cassini + SPARC double-lock kill |
| `verify_balian_bloch_unruh_cavity.py` | Executable oracle: exact rational Olver-Debye arithmetic, 60-digit modular $E_2$/$E_4$ proofs, direct Bessel-zero spectral sums, and the astrophysical confrontation, with 6 adversarial traps |
