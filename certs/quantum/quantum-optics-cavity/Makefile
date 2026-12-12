.NOTPARALLEL:
.DELETE_ON_ERROR:

export OMP_NUM_THREADS := 1
export WEIGHTS := 0
export PYTHONDONTWRITEBYTECODE := 1

PYTHON ?= python3
STRICT := -std=c11 -O3 -Wall -Wextra -Werror
SAN := -g -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all -no-pie
KERNEL := csrc/kernel.c csrc/kernel.h
VERIFIER := csrc/verify.c csrc/verify.h csrc/rational.h
SCRIPTS := verify.py $(sort $(wildcard src/optics/*.py tests/test_*.py))
DATA := data/records.txt

.PHONY: all test verify parity sanitize bench check checksums manifest clean
all: build/check build/liboptics.so build/kernel_test

build:
	mkdir -p $@

build/check: csrc/check.c $(VERIFIER) | build
	$(CC) $(CFLAGS) $(STRICT) $(filter %.c,$^) -o $@

build/liboptics.so: $(KERNEL) $(VERIFIER) | build
	$(CC) $(CFLAGS) $(STRICT) -fPIC -shared $(filter %.c,$^) -o $@

build/kernel_test: csrc/kernel_test.c $(KERNEL) | build
	$(CC) $(CFLAGS) $(STRICT) $(filter %.c,$^) -o $@

build/bench: csrc/bench.c $(KERNEL) | build
	$(CC) $(CFLAGS) $(STRICT) $(filter %.c,$^) -o $@

build/check_san: csrc/check.c $(VERIFIER) | build
	$(CC) $(CFLAGS) $(STRICT) $(SAN) $(filter %.c,$^) -o $@

build/kernel_san: csrc/kernel_test.c $(KERNEL) | build
	$(CC) $(CFLAGS) $(STRICT) $(SAN) $(filter %.c,$^) -o $@

verify: build/check
	$(PYTHON) -I -B verify.py
	$(PYTHON) -I -B verify.py --emit > build/records.txt
	cmp $(DATA) build/records.txt
	build/check < $(DATA)

test: all verify
	build/kernel_test
	@set -e; for file in tests/test_*.py; do $(PYTHON) -I -B "$$file"; done

# Compare stdout byte for byte. Unit test timing goes to stderr.
parity: all
	@set -e; for file in $(SCRIPTS); do \
		echo "Three modes  $$file"; \
		$(PYTHON) -I -B "$$file" > build/normal; \
		$(PYTHON) -I -O -B "$$file" > build/optimized; \
		$(PYTHON) -I -B -W error "$$file" > build/strict; \
		cmp build/normal build/optimized; cmp build/normal build/strict; \
		cat build/normal; \
	done

sanitize: build/check_san build/kernel_san
	build/kernel_san
	build/check_san < $(DATA)
	OPTICS_CHECKER=build/check_san $(PYTHON) -I -B -W error tests/test_records.py
	OPTICS_CHECKER=build/check_san $(PYTHON) -I -B -W error tests/test_corruptions.py

bench: build/bench
	build/bench

checksums: | build
	sha256sum --strict --check SHA256SUMS
	@if test -e .git; then \
		git ls-files -- . ':!SHA256SUMS' > build/tracked && \
		cut -c67- SHA256SUMS > build/covered && cmp build/tracked build/covered; \
	fi

# Explicit maintenance target. Verification never rewrites the manifest.
manifest: | build
	git ls-files -z -- . ':!SHA256SUMS' > build/index
	xargs -0 sha256sum < build/index > build/SHA256SUMS
	mv build/SHA256SUMS SHA256SUMS

check: verify parity build/kernel_test sanitize checksums
	build/kernel_test

clean:
	rm -rf build
