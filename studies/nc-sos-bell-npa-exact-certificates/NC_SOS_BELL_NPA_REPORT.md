# Exact-Rational Noncommutative SOS Certificates for Bell / Contextuality / NPA / DI-Randomness

**Status: SEALED.** All 24 certificates are VERIFIED by the trusted zero-float verifier and
RECHECKED by an independent checker that shares no code with it. The mutation suite kills
1140/1140 mutants (202 classes, 0 survivors, 0 crashes, 0 wrong-reason kills).

Three-mode R4 parity holds for all three scripts. `SHA256SUMS` verifies. A blinded independent
audit re-proved every bound, and its hardening fixes are applied in this release.

## 0. What a certificate proves

Each certificate is a polynomial identity in a quotient *-algebra. The letters are Hermitian,
either involutions X^2 = 1 or projectors P^2 = P, with orthogonality PQ = 0 and commutation
between compatible letters:

```text
U*1 - B + sum_i mu_i (C_i - c_i*1) + sum_i (f_i C_i + C_i f_i^dagger)
    = sum_{a,b} Q_ab red(m_a^dagger m_b),   with Q symmetric positive semidefinite, rational.
```

The identity is checked coefficient by coefficient after reduction to normal form. Q >= 0 is
checked by exact fraction-free LDL^T (Bareiss): every pivot is >= 0, and every zero pivot must
have an identically zero remaining Schur row and column. Together these prove <B> <= U for every
state and every operator representation of the relations, in a Hilbert space of any dimension,
whenever <C_i> = c_i.

The ideal terms f_i C_i + C_i f_i^dagger are allowed only when C_i is a Hermitian projector with
c_i = 0. They are used only by A10 (Hardy). Each certificate also carries an exact
Gaussian-rational finite-dimensional realization (rho, operators) that attains
L = Tr(rho B) <= U. The true quantum value at that NPA level therefore lies in [L, U], and sharp
means U = L exactly.

For the sixteen certificates with a strictly positive gap, U is an outer NPA upper bound and L is
the attained witness. These data do not establish attainment of U on those intervals.

## 1. Certificate table (all 24)

| ID | Family | NPA level | U (exact rational, decimal truncated) | L (decimal) | Gap | Sharp | Classical | Basis | Pivots +/0/- | dim | Novelty |
|---|---|---|---|---|---|---|---|---|---|---|---|
| A01_CHSH | Bell | 1 | `141421356237477/50000000000000` (2.828427124749540) | 2.828427124745073 | 0.000000000004466 | no | 2 | 5 | 5/0/0 | 4 | `N0` |
| A02_tilted_CHSH_alpha_2_7 | Bell | 1+AB | `20/7` (2.857142857142857) | 20/7 | 0 | yes | 16/7 | 9 | 5/4/0 | 8 | `N0` |
| A03_tilted_CHSH_alpha_14_17 | Bell | 1+AB | `52/17` (3.058823529411764) | 52/17 | 0 | yes | 48/17 | 9 | 5/4/0 | 8 | `N0` |
| A04_Mermin3 | Bell | 1+ABC_terms | `4` (4.000000000000000) | 4 | 0 | yes | 2 | 5 | 4/1/0 | 8 | `N0` |
| A05_Svetlichny3 | Bell | 1+AB+AC+BC | (5.656854249500120) | 5.656854249485087 | 0.000000000015032 | no | 4 | 19 | 19/0/0 | 8 | `N0` |
| A06_GYNI_3party | Bell | 1+AB+AC+BC+ABC | `1/4` (0.250000000000000) | 1/4 | 0 | yes | 1/4 | 27 | 1/26/0 | 1 | `N0` |
| A07_Peres_Mermin | Contextuality | 1+contexts | `6` (6.000000000000000) | 6 | 0 | yes | 4 | 7 | 6/1/0 | 4 | `N0` |
| A08_KCBS_pentagon | Contextuality | 1 | (2.236067977500830) | 2.236067977499779 | 0.000000000001050 | no | 2 | 6 | 6/0/0 | 3 | `N0` |
| A09_Elegance_Gisin | Elegant | 1 | (6.928203230299170) | 6.928203230271057 | 0.000000000028112 | no | 6 | 8 | 8/0/0 | 4 | `N0` |
| A10_Hardy_paradox | Bell (constrained) | 1+AB | (0.090169943799420) | 0.090169943749465 | 0.000000000049954 | no | 0 | 9 | 9/0/0 | 4 | `N0` |
| A11_BC3_chained | Chained | 1 | (5.196152422745330) | 5.196152422702226 | 0.000000000043103 | no | 4 | 7 | 7/0/0 | 4 | `N0` |
| A12_BC4_chained | Chained | 1 | (7.391036260150370) | 7.391036260085495 | 0.000000000064874 | no | 6 | 9 | 9/0/0 | 4 | `N0` |
| B01_I3322_L1AB | NPA level | 1+AB | `6286774943697/25000000000000` (0.251470997747880) | 1/4 | 0.001470997747880 | no | 0 | 16 | 16/0/0 | 16 | `N0` |
| B02_I3322_L2 | NPA level | 2 | `12546986569639/50000000000000` (0.250939731392780) | 1/4 | 0.000939731392780 | no | 0 | 28 | 28/0/0 | 16 | `N0` |
| B03_I3322_L3 | NPA level | 3 | `1254427955181/5000000000000` (0.250885591036200) | 1/4 | 0.000885591036200 | no | 0 | 88 | 88/0/0 | 16 | `N0` |
| B04_CGLMP3_L1AB | NPA level | 1+AB | (2.914854216012710) | 2.914854215507134 | 0.000000000505575 | no | 2 | 25 | 25/0/0 | 9 | `N0` |
| B05_CGLMP3_L2 | NPA level | 2 | (2.914854215612620) | 2.914854215507134 | 0.000000000105485 | no | 2 | 41 | 41/0/0 | 9 | `N0` |
| B06_CGLMP4_L1AB | NPA level | 1+AB | (2.972698267223650) | 2.972698267094636 | 0.000000000129013 | no | 2 | 49 | 49/0/0 | 16 | `N0` |
| B07_CGLMP4_L2 | NPA level | 2 | (2.972698267598940) | 2.972698267094636 | 0.000000000504303 | no | 2 | 85 | 85/0/0 | 16 | `N0` |
| B08_I4422_L1AB | NPA level | 1+AB | `14700898234977/50000000000000` (0.294017964699540) | 0.287868304531956 | 0.006149660167583 | no | 0 | 25 | 25/0/0 | 9 | `N0` |
| B09_I4422_L2 | NPA level | 2 | `28826698193287/100000000000000` (0.288266981932870) | 0.287868304531956 | 0.000398677400913 | no | 0 | 49 | 49/0/0 | 9 | `N0` |
| C01_DI_randomness_CHSH_s46_17 | DI randomness | 1+AB+E | `12/17` (0.705882352941176) | 12/17 | 0 | yes | 2 | 18 | 10/8/0 | 16 | `N0` |
| C02_DI_randomness_CHSH_s14_5 | DI randomness | 1+AB+E | `3/5` (0.600000000000000) | 3/5 | 0 | yes | 2 | 18 | 10/8/0 | 16 | `N0` |
| C03_DI_randomness_CHSH_s82_29 | DI randomness | 1+AB+E | `15/29` (0.517241379310344) | 15/29 | 0 | yes | 2 | 18 | 10/8/0 | 16 | `N0` |

Pivot counts come from the verifier's exact Bareiss LDL^T on the integer-scaled Gram matrix:
the first number counts positive pivots (the Gram rank), the second counts zero pivots, each
with a verified identically-zero remaining Schur row. Any negative pivot is a rejection.

Long rationals are abbreviated; the full exact values are in `verification_report.json`, the
certificates, and the pinned `STATEMENTS` table in `verify_nc_sos_bell.py`.

Sharp certificates (zero gap): 8. They are A02 = 20/7, A03 = 52/17, A04 = 4, A06 = 1/4,
A07 = 6, C01 = 12/17, C02 = 3/5 and C03 = 15/29. Each is an exact rational equality.

Every other certificate sits within an exactly checked analytic reference tolerance
(L <= ref <= U <= ref + tol) where a closed-form reference exists. That covers A01, A05 and
A08-A12 with tol = 10^-10, and B04/B05 with tol = 10^-7 against 1 + sqrt(11/3). The comparisons
with surds are exact rational squaring comparisons; no floats are involved.

### Honest notes on the table

- **I3322 (B01-B03): the witness is the qubit value 1/4, not the quantum supremum.** The gap
  U - L is dominated by L. The I3322 maximum (about 0.2508753845) is not attained in finite
  dimension (Pauwels; Coladangelo; see the ledger). No d = 3 violation of 1/4 is claimed.

- **B03 carries rounding slack.** U(B03) = 0.250885591036200 with L = 1/4. Exact rounding of the
  level-3 Gram matrix only succeeded with PSD margin 1/100000 (`generation_log.txt`). B03 is
  still strictly tighter than B02 (0.250939731392780). It is looser than the published exact
  I3322 bounds of Mghirbi (0.2508753855) and Douglas (0.250875388108...).

- **B01/B02 slack** relative to the published float NPA values (0.25147090 / 0.25093972) is
  about 10^-7 / 10^-8.

- **B07 is not tighter than B06.** U(B07) exceeds U(B06) by exactly 37529/100000000000000.
  Exact NPA level 2 contains 1+AB for CGLMP, so the true level-2 value is at most the 1+AB
  value; the reversal is slack in the individual certificates. A zero-padded B06 Gram matrix
  certifies the tighter value on B07's 85 words. B05 < B04 and B09 < B08 do hold.

- **Generation log coverage.** `generation_log.txt` covers 19 of the 24 IDs, omitting A01 and
  B04-B07, so it cannot attribute the whole B07/B06 reversal to rounding, optimization margins
  or rational rounding specifically.

- **I4422 (B08/B09).** L = 0.287868304531956 is an exact rational real-qutrit see-saw
  realization, matching Pal and Vertesi's 0.2878683. B09's U is 3.99 x 10^-4 above it. The level
  that closes this gap was never produced.

- **C01-C03 scope.** Eve is a single binary projector E commuting with Alice's and Bob's
  observables, and the constraint is <CHSH> = s exactly. The certificates give
  P_guess <= 12/17, 3/5, 15/29 at s = 46/17, 14/5, 82/29.

  These equal the analytic curve 1/2 + 1/2 sqrt(2 - s^2/4) at Pythagorean points, so
  H_min(A0|E) >= -log2 U at those exact s. "Classical 2" in the table is the local CHSH
  maximum: every s > 2 is nonlocal.

## 2. Trusted verifier - `verify_nc_sos_bell.py` (zero-float, zero-trust)

`python3 -I -B verify_nc_sos_bell.py` exits 0 with `ALL_PASS: true`, `n_verified: 24/24`,
`manifest: OK` and self-audit violations `[]`.

Input checks enforced (each one is exercised by the mutation suite):

- **Strict JSON.** The input must be pure-ASCII bytes. Duplicate keys are rejected at every
  depth. Any float literal raises, including `1.0` and `1e3`; `NaN` and `Infinity` raise. The
  file must be byte-identical to its canonical re-serialisation (single trailing LF), so
  pretty-printing, extra whitespace, CRLF and key reordering are all rejected.

- **String walk.** Every decoded string, keys included, must be printable ASCII 0x20-0x7e. This
  rejects control characters and escaped unpaired UTF-16 surrogates.

- **Rationals.** A fullmatch `-?(0|[1-9][0-9]*)(/[1-9][0-9]*)?` plus a lowest-terms canonicality
  check. This rejects `-0`, `+1`, `01`, `2/4`, `3/1`, `1/0`, decimals, exponents, Unicode digits
  and non-string rationals.

- **IDs.** A fullmatch `[ABC][0-9]{2}_[A-Za-z0-9_]{1,60}`. The id must be in the built-in
  registry and match the file name.

- **Integers.** `type(v) is int` everywhere, so booleans are rejected where ints are expected:
  Gram indices, `gram.size`, `realization.dim` and the integer claims.

- **Problem binding.** Letters, relations, objective and constraints are rebuilt from the
  built-in registry keyed by id and must coincide term by term.

- **Level binding (audit fix).** The announced NPA level is reconstructed from the problem
  definition and must equal the submitted basis exactly. Ideal multipliers must lie inside the
  basis.

- **Exact LDL^T PSD.** Bareiss on the integer-scaled Gram matrix. It checks symmetry, every
  pivot >= 0, and that every zero pivot has an identically-zero remaining Schur row/column. The
  same kernel checks rho >= 0 via the real embedding.

- **Statement binding.** A `STATEMENTS` table pins the exact proven (U, L) for each of the 24
  ids. A fully valid certificate that proves a weaker bound is rejected, and so is a certificate
  swapped in from another id.

- **Reference binding (audit fix).** Each certificate's analytic reference (kind, label,
  tolerance) must equal the registered reference for its problem.

- **Novelty binding.** Every certificate must carry the tag `N0`. This release claims no
  priority anywhere.

- **Inventory / manifest binding.** `MANIFEST.json` must be strict canonical JSON listing
  exactly the 24 registry ids in sorted order. Each entry pins the file name, the SHA-256 of the
  certificate bytes, the family, the NPA level and the (U, L) statement.

  The manifest's own SHA-256 is pinned in the verifier, so editing files and hashes together
  still fails. `make_manifest.py` writes it and lists only certificates that fully verify.

- **Filesystem checks (audit fix).** The certificate directory and every file in it must be
  regular files, not symlinks. Unexpected files are rejected. I/O errors become structured
  failures instead of tracebacks.

- **Static self-audit.** An AST walk of its own source, run before anything else: no
  float/complex literals, no `float()` / `eval` / `exec` / `compile` / `__import__` / `pow`, no
  `/` or `**` operators, no relative or non-allowlisted imports, 0 `assert`s.

## 3. Independent recheck - `independent_recheck.py`

`independent_recheck_report.json`: `ALL_PASS: true`, `n_rechecked: 24`, `failures: []`,
`manifest: OK`, `inventory_missing: []`, `inventory_unexpected: []`, `selftest_ldl_ok: true`.

- **Zero shared code.** It imports only the standard library and nothing from the verifier,
  the generator or the `nc_*` modules.

- **Different algorithms throughout:** normal forms by breadth-first search over the whole
  commutation class; independently re-typed polynomials; Gram PSD by Fraction LDL^T in reverse
  index order with the same zero-pivot Schur-row rule; rho PSD by complex Hermitian LDL* on
  Gaussian rationals.

  Classical bounds come from its own enumeration, plus a hand-written rational scanner, its own
  strict JSON loader and its own 24-id inventory.

- **Canonical form (audit fix).** The input must be byte-identical to its canonical
  re-serialisation, and polynomial terms, matrix shapes, Gram ordering and claim keys are
  checked field by field.

- **Statement commitments (audit fix).** A per-id SHA-256 over the canonical
  [id, problem, family, level, U, L, reference] tuple is pinned in the checker, independent of
  the editable manifest and of the other checker.

- **Basis and level reconstruction (audit fix).** The expected word set is rebuilt from the
  problem definition and must match the submitted basis. Gram entries must be strictly sorted,
  nonzero and in range. Claim decimals, the reduced digest, constraint values and counts are
  recomputed.

- **Manifest authentication (audit fix).** The manifest SHA-256 is pinned. Symlinks and
  non-regular files are rejected, and unexpected files fail the run.

- **Complete coverage.** No skip cutoffs: every certificate is checked in full, B03 (basis 88)
  and B07 (basis 85) included.

## 4. Mutation suite - `mutate_nc_sos_bell.py`

`mutation_report.json`: kill rate **1140/1140** over **202 classes**; `survivors: []`,
`crashes: []`, `killed_wrong_reason: []`; `baseline_all_pass: true`, `ALL_KILLED: true`; kernel
known-answer controls **12/12** pass.

Each mutant must be rejected for the reason its class targets. A rejection for any other reason
counts as a failure, not a kill.

Coverage by group:

- **Semantic SOS / NPA tampering:** U lowered or raised; U and Q_00 lowered consistently
  (identity-preserving, so PSD must catch it); multipliers, ideal multipliers, objective
  coefficients, dropped terms, constraint polynomials and values; Gram entry perturbations,
  off-diagonal sign flips, size/order/duplicate/zero/out-of-range entries; basis duplicates,
  unknown letters, non-normal forms, zero words, swaps.

- **PSD tampering:** identity-preserving diagonal and off-diagonal PSD breaks; the zero-pivot
  nonzero-Schur-row tamper (8 mutants, all killed by the zero-pivot rule); 8 adversarial
  non-PSD matrices fed straight to the LDL^T kernel, 4 of them zero-pivot cases.

- **Noncommutative structure:** commutator swaps on all 5 level-2/3 certificates; an added
  xy - yx objective term; operator relation, Hermiticity, commutation and orthogonality breaks;
  7 NC-kernel known-answer controls.

- **Exact witness violations:** rho non-Hermitian, trace != 1, not PSD, scaled; realization
  constraint violated; operator sign flip; dimension mismatch; claims mismatches across all
  claim keys.

- **Statement binding:** valid-but-weaker-bound mutants on 16 certificates. U and Q_00 are both
  raised by 10^-16 and all claims recomputed. Each mutant was first shown to be a fully valid
  certificate when its own weaker statement is pinned; only the pinned `STATEMENTS` table
  rejects it.

- **Strict-parser attacks:** pretty-printing, trailing space, top-level and nested duplicate
  keys; float literal, exponent float, `NaN`, `Infinity`; bool-as-int (size, dim, Gram index,
  claim); non-ASCII, lone high/low surrogates, control characters, truncation.

  Also unknown/missing keys; malformed rationals of every kind; id swap, relabel, trailing
  newline, malformed prefix; 47 direct parser-kernel attacks on the rational, id and integer
  scanners.

- **Manifest / inventory tampering (24):** missing, unexpected or swapped certificate; manifest
  absent; sha256 flipped, uppercase or boolean; U/L changed; entries reordered, dropped or
  duplicated; schema, family, level and file-name swaps; id with newline; duplicate key; float
  literal; lone surrogate; non-canonical form.

  Also certificate bytes edited in a math-neutral field (`notes`) and certificate bytes
  replaced; both are killed only by the manifest SHA-256 binding.

- **Verifier self-audit (12):** injected float literal, `/`, `**`, `assert`, `import math`,
  numpy, `float()`, `eval`, `1j`, `/=`, `__float__`, relative import.

## 5. 3x R4 parity - `R4.json` (`R4_pass: true`)

Environment: `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, `LC_ALL=C`,
`/usr/bin/python3` 3.14.8.

| Script | `-I -B` | `-I -O -B` | `-I -B -W error` | stdout SHA-256 (identical in all 3 modes) |
|---|---|---|---|---|
| `verify_nc_sos_bell.py` | exit 0, 0 B stderr | exit 0, 0 B stderr | exit 0, 0 B stderr | `c083e11e3c8b4ab344dc600eae168e5cf0052b618c9b5ac1cefbb03f5cff8a4b` |
| `independent_recheck.py` | exit 0, 0 B stderr | exit 0, 0 B stderr | exit 0, 0 B stderr | `3de43aa32dece41394711ceab61d326de726200d274083a57731b4ff1e0241d3` |
| `mutate_nc_sos_bell.py` | exit 0, 0 B stderr | exit 0, 0 B stderr | exit 0, 0 B stderr | `31ef0584927fd6c31919805f333f6d4d260a309c7daf7bed8c5796ab0e4bf3b6` |

`-W error` turns every `ResourceWarning` into a failure. Getting 0 stderr bytes there confirms
that no file handle is leaked.

Runtime floats: 0 in the trusted path. The verifier, the independent recheck and the mutation
suite all pass their AST self-audits: no float literals, no `float()`, no `/`, no `**`. All
arithmetic is `int` / `fractions.Fraction`.

The generator (`generate_nc_sos_bell.py`, `nc_sdp_core.py`, `nc_realize.py`) uses
floating-point SDP solvers (cvxpy/SCS/numpy) by design. It is untrusted: nothing it computes is
believed until the exact verifier accepts it.

## 6. Release notes

- The verifier carries: a printable-ASCII string walk, id fullmatch, the `STATEMENTS` table,
  `MANIFEST.json` binding with `make_manifest.py`, level reconstruction, reference binding, the
  novelty restriction to `N0`, manifest SHA-256 pinning and filesystem type checks.

- The independent recheck carries: strict canonical JSON, a hand-written rational scanner, bool
  rejection, an independent inventory, statement hash commitments, basis and level
  reconstruction, manifest pinning, context-managed I/O and fail-closed catch-all handling.

- The mutation suite covers 1140 mutants across 202 classes, including zero-pivot Schur
  tampers, PSD kernel attacks, NC commutator swaps, valid-but-weaker statements, parser kernel
  attacks, manifest tampering and witness violations.

- A blinded independent audit re-proved all 24 bounds with a checker that shares no code,
  rebuilt every polynomial from first principles, and ran 78 adversarial probes per driver.

  Its findings are applied in this release: level and statement checks, reference binding,
  manifest authentication, and the novelty downgrade of B04-B07 to `N0`. Both patched drivers
  reject 78/78 probes with 0 acceptances and 0 uncaught exceptions.

- `run_r4.sh` runs all three scripts under three interpreter flag sets and writes `R4.json`.
  Sealing is a separate step, `seal_sha256sums.sh`.

## 7. Prior-art summary (see `PRIOR_ART_NC_SOS_BELL.md`)

All 24 certificates are tagged `N0`, and the verifier enforces the tag on every input.

- **Method:** no novelty claimed. Rounding NPA numerics to rational NC-SOS certificates is
  established practice (Naceur, Wang, Magron and Acin, arXiv:2512.17713; Peyrl-Parrilo 2008;
  Cafuta-Klep-Povh 2015).

- **I3322 / I4422:** `N0`. Exact certificates already exist, and the published I3322 ones
  (Mghirbi: 0.2508753855; Douglas: 0.250875388108...) are tighter than B03.

- **A-family and C-family:** `N0`. Every bound is a classical analytic result (Tsirelson;
  Acin-Massar-Pironio; Bamps-Pironio; Mermin; Mitchell-Popescu-Roberts; Almeida et al.;
  Cabello; KCBS / Lovasz; Gisin; Rabelo-Zhi-Scarani; Wehner; Pironio et al. 2010;
  Masanes-Pironio-Acin 2011). The rationality of the sharp values at the chosen parameters is an
  elementary observation.

- **CGLMP-3/4 (B04-B07):** `N0`. Ioannou and Rosset (arXiv:2112.10803, sections VII-VIII)
  publish exact optimal algebraic SOS proofs at 1+AB for three and four outcomes, which embed
  into level 2 by zero extension. The certificates here are rational near-optimal feasible
  points at rational U strictly above the algebraic optimum; no priority is claimed for them.

- **No N2 claims** anywhere in this study.

## 8. Reproduce

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
python3 -I -B verify_nc_sos_bell.py      # exit 0, ALL_PASS true, 24/24
python3 -I -B independent_recheck.py     # exit 0, ALL_PASS true, 24/24
python3 -I -B mutate_nc_sos_bell.py      # exit 0, 1140/1140 killed
./run_r4.sh                              # 3 scripts x 3 modes -> R4.json (R4_pass true)
./seal_sha256sums.sh                     # LC_ALL=C SHA256SUMS + sha256sum -c
sha256sum -c SHA256SUMS
```

`SHA256SUMS` covers every release file except `SHA256SUMS` itself: the scripts, the 24
certificates, `MANIFEST.json`, all reports, `R4.json`, `PRIOR_ART_NC_SOS_BELL.md`, `README.md`,
this report and `generation_log.txt`.
