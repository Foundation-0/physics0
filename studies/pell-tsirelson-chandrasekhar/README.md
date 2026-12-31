# How close can an exact rational calculation get?

The [Bell study](../../certs/quantum/quantum-bell-chsh-tsirelson/PROOFS.md) gives a sequence of rational measurement directions whose CHSH scores approach the Tsirelson bound. Can another direction do better with a smaller denominator? At $D=5,29,169,985,\ldots$ the answer is no. At unit visibility the deficit in the squared score $8-S^2=4/D^2$ is the least possible up to that denominator in this family. Equality in the denominator bound singles out consecutive legs of a Pythagorean triple.

The [transport study](../../certs/thermal-statistical/radiative-transfer-chandrasekhar/README.md) uses a Gauss ray at $1/\sqrt3$. Use that same ray in the conservative half-space H-function equation and its first moment is already **exact**, $2/\sqrt3$. Increasing the number of rays cannot improve it. For albedo $0<w<1$, the first moment of the full Gauss family decreases strictly to its continuum value.

[The proofs](ANALYSIS.md) derive both results, distinguish the Gram boundary from score saturation, and give the first missed moment law for each quadrature. These are separate problems. [The limits and next tests](FUTURE_BACK_UNLOCKS.md) identify what is specific to each.

## Replay

Run in this directory with Python 3.10 or later.

```sh
python3 -I -B verify.py
sha256sum -c SHA256SUMS
```

The verifier recomputes [CERT.json](CERT.json) and requires byte equality. Use `--emit` to print the calculation without reading the certificate. The 1,240 checks include all principal minors on 81 Gram matrices, eight Pell steps, both Gaussian conventions through eight streams, exact nonlinear examples, and rational root enclosures at albedo $3/4$.

**N0.** The existing certificates are unchanged. The proofs and replay have no claim of priority or independent review.
