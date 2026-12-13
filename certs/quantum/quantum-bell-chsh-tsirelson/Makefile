override export OMP_NUM_THREADS := 1
PYTHON ?= python3

.NOTPARALLEL:
.PHONY: check python regenerate clean
check: python native-check bench

python:
	@set -eu; for script in generate.py verify.py mutate.py; do \
		echo "Checking $$script in three isolated modes"; \
		$(PYTHON) -I -B "$$script"; \
		$(PYTHON) -I -O -B "$$script"; \
		$(PYTHON) -I -B -W error "$$script"; \
	done
	sha256sum -c SHA256SUMS

regenerate:
	$(PYTHON) -I -B -W error generate.py --write
	sha256sum -c SHA256SUMS

build:
	mkdir -p $@

clean:
	rm -rf build

include native/rules.mk
