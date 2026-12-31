# An exact operator certificate for CHSH guessing

A single sum of Hermitian squares bounds how well Eve can guess the outcome of Alice's first measurement from a CHSH score. The bound is attained by a family of two-qubit states. Two independent programs check the operator identity and nine exact witnesses, including both endpoints.

[MANUSCRIPT.md](MANUSCRIPT.md) gives the proof, the witness table and the Hardy argument for deleting zero terms from a Gram matrix. [CERTIFICATES.json](CERTIFICATES.json) stores the operator expansions and witness data. The two programs reconstruct the mathematics before checking that data.

On POSIX with Python 3.10 or later, run from the bundle directory.

```sh
python3 -I -B verify_bundle.py --check
sha256sum -c SHA256SUMS.txt
```

The bundle check runs both proofs, tests source mutations and certificate edits, and checks the receipt and file hashes. `verify_bell_sos.py` and `independent_oracle.py` each accept `--pure-math` to run the mathematical checks alone. The master accepts `--root` to select a bundle directory and `--write` to regenerate its receipt and hash list.
