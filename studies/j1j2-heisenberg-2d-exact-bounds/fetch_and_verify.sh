#!/bin/sh
# Download the 325 certificate binaries (~269 MB) from the companion Hugging Face
# dataset, check them against certificate/CERTIFICATE_SHA256SUMS, then run the
# exact verifier and the mutation suite. Requires Python 3.11+ and curl.
set -eu

HF_BASE="https://huggingface.co/datasets/ahrazzle/j1j2-heisenberg-2d-exact-cert/resolve/main"
ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

echo "Fetching certificate binaries from $HF_BASE/certificate/ ..."
while read -r digest name; do
    case "$name" in
        *.bin)
            if [ ! -f "certificate/$name" ]; then
                curl -fsSL "$HF_BASE/certificate/$name" -o "certificate/$name"
            fi
            ;;
    esac
done < certificate/CERTIFICATE_SHA256SUMS

echo "Checking certificate digests ..."
(cd certificate && sha256sum -c CERTIFICATE_SHA256SUMS)

echo "Running exact verifier ..."
python3 -I -B verify_j1j2_exact.py

echo "Running mutation suite ..."
python3 -I -B mutations.py

echo "All checks passed."
