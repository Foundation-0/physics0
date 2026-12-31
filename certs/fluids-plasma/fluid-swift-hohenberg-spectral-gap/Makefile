export OMP_NUM_THREADS := 1

PYTHON ?= python3
LEAN_DIR := lean

.PHONY: all check python lean clean

all: check

check: python lean

python:
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) -I -B verify.py
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) -I -O -B verify.py
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) -I -B -W error verify.py

lean:
	cd $(LEAN_DIR) && lake build
	cd $(LEAN_DIR) && lake env leanchecker --fresh SpectralGapKernel

clean:
	rm -rf $(LEAN_DIR)/.lake $(LEAN_DIR)/lake-manifest.json __pycache__
