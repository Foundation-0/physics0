#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ulimit -v 524288
py=${PYTHON:-python3}
if ! "$py" -I -B -c "import mpmath" 2>/dev/null; then
  if [[ -n ${PYTHON:-} ]] || ! command -v uv >/dev/null; then
    echo 'Use PYTHON=/absolute/path/to/venv/bin/python with requirements.txt installed.' >&2
    exit 1
  fi
  envdir=$(mktemp -d)
  echo "Installing mpmath into the temporary environment $envdir"
  UV_CONCURRENT_DOWNLOADS=1 UV_CONCURRENT_INSTALLS=1 uv venv --python python3 "$envdir"
  py=$envdir/bin/python
  UV_CONCURRENT_DOWNLOADS=1 UV_CONCURRENT_INSTALLS=1 uv pip install --python "$py" -r requirements.txt
fi
mkdir -p receipts
for name in isolated optimize warnings; do
  case "$name" in
    isolated) opt=(-I -B);;
    optimize) opt=(-I -O -B);;
    warnings) opt=(-I -B -W error);;
  esac
  {
    echo "python ${opt[*]} verify_symplectic.py"
    "$py" "${opt[@]}" verify_symplectic.py
    echo "python ${opt[*]} audit_published.py"
    "$py" "${opt[@]}" audit_published.py > "receipts/$name.weights"
    cmp published_receipt.txt "receipts/$name.weights"
    tail -1 "receipts/$name.weights"
    rm "receipts/$name.weights"
    echo "PASS $name"
  } > "receipts/$name.txt"
  tail -1 "receipts/$name.txt"
done
