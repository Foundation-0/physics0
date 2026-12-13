export OMP_NUM_THREADS := 1
export WEIGHTS := 0
CC ?= cc
PYTHON ?= python3
CFLAGS := -O3 -std=c11 -Wall -Wextra -Werror
KERNEL := csrc/kernels.c csrc/kernels.h csrc/lanes.inc
BINS := build/certify build/selftest build/libqcert.so
TESTS := verify.py tests/exact.py tests/native.py tests/mutations.py tests/corrupt.py tests/c_verifier.py
MODULES := $(sort $(wildcard src/qcert/*.py))
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer

.PHONY: all test verify parity bench regenerate sanitize scalar checksums manifest clean
.NOTPARALLEL:
all: $(BINS)

build:
	mkdir -p $@

build/certify: csrc/certify.c | build
	$(CC) $(CFLAGS) $< -o $@

build/selftest: $(KERNEL) csrc/selftest.c | build
	$(CC) $(CFLAGS) csrc/kernels.c csrc/selftest.c -o $@

build/libqcert.so: $(KERNEL) | build
	$(CC) $(CFLAGS) -fPIC -shared $< -o $@

verify: build/certify
	$(PYTHON) -I -B verify.py
	build/certify < data/channels.txt

test: all
	build/selftest
	build/certify < data/channels.txt
	@set -eu; for script in $(TESTS); do $(PYTHON) -I -B "$$script"; done

parity: all
	build/selftest
	build/certify < data/channels.txt
	@set -eu; for flags in "-I -B" "-I -O -B" "-I -B -W error"; do \
	    echo "$(PYTHON) $$flags"; \
	    for script in $(MODULES) $(TESTS); do $(PYTHON) $$flags "$$script"; done; \
	done

bench: build/libqcert.so
	$(PYTHON) -I -B tests/native.py --bench

regenerate:
	$(PYTHON) -I -B verify.py --write

scalar: | build
	$(CC) $(CFLAGS) -DQC_SCALAR_ONLY csrc/kernels.c csrc/selftest.c -o build/scalar
	build/scalar

sanitize: | build
	$(CC) $(CFLAGS) $(SAN) csrc/kernels.c csrc/selftest.c -o build/check-kernels
	$(CC) $(CFLAGS) $(SAN) csrc/certify.c -o build/check-certs
	build/check-kernels
	build/check-certs < data/channels.txt

checksums:
	sha256sum --check SHA256SUMS
	@if git rev-parse --is-inside-work-tree >/dev/null 2>&1; then \
	    test "$$(git ls-files -- ':!SHA256SUMS')" = "$$(cut -c67- SHA256SUMS)"; \
	fi

manifest:
	git ls-files -z -- ':!SHA256SUMS' | xargs -0 sha256sum > SHA256SUMS

clean:
	rm -rf build
