#!/usr/bin/env bash
# Deterministic LC_ALL=C seal of every release file (excludes SHA256SUMS itself).
set -eu
cd "$(dirname "$0")"
export LC_ALL=C
find . -name '__pycache__' -prune -exec rm -rf {} +
find . -type f ! -name SHA256SUMS -printf '%P\n' | sort \
  | xargs -d '\n' sha256sum > SHA256SUMS
sha256sum -c --quiet SHA256SUMS
echo "SHA256SUMS OK ($(wc -l < SHA256SUMS) files)"
