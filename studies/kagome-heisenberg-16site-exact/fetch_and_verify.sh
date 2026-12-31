#!/usr/bin/env bash
# Download the 16-site kagome certificate binaries from the companion Hugging Face
# dataset, check their SHA-256 digests, and run the exact verifier.
#
# Usage: ./fetch_and_verify.sh
set -euo pipefail

DATASET="ahrazzle/kagome-heisenberg-16site-exact-cert"
BASE="https://huggingface.co/datasets/${DATASET}/resolve/main"

cd "$(dirname "$0")"
mkdir -p certificate

while read -r sum file; do
  case "$file" in
    certificate/*)
      if [ ! -f "$file" ]; then
        echo "fetching $file"
        curl -fSL --retry 3 "$BASE/$file" -o "$file"
      fi
      ;;
    *)
      echo "unexpected entry in CERTIFICATE_SHA256SUMS: $file" >&2
      exit 1
      ;;
  esac
done < CERTIFICATE_SHA256SUMS

sha256sum -c CERTIFICATE_SHA256SUMS
python3 -I -B verify_kagome_exact.py
