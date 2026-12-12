CC ?= cc
PYTHON ?= python3
export OMP_NUM_THREADS := 1
CFLAGS := -O3 -std=c11 -Wall -Wextra -Werror -fno-tree-vectorize
SOURCES := csrc/fluid.c csrc/fluid.h csrc/simd.h
PY := $(PYTHON) -I -B

.PHONY: all native check test verify adversarial bench clean records sums hashes
all: native

native: build/libfluid.so build/libscalar.so

build/libscalar.so: CPPFLAGS += -DFV_SCALAR_ONLY
build/libfluid.so build/libscalar.so: $(SOURCES)
	mkdir -p build
	$(CC) $(CPPFLAGS) $(CFLAGS) -fPIC -shared csrc/fluid.c -o $@

test: native
	$(PY) -m unittest discover -s tests

verify:
	$(PY) certificates.py

records:
	$(PY) certificates.py --write

adversarial:
	$(PY) tests/mutations.py
	$(PY) tests/corruptions.py

check: native
	@set -e; for mode in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$mode"; \
		$(PYTHON) $$mode certificates.py; \
		$(PYTHON) $$mode bench.py; \
		$(PYTHON) $$mode -m unittest discover -s tests; \
		$(PYTHON) $$mode tests/mutations.py; \
		$(PYTHON) $$mode tests/corruptions.py; \
	done

bench: native
	$(PY) bench.py --time

sums:
	git ls-files -z -- ':!SHA256SUMS' | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS

hashes:
	sha256sum -c SHA256SUMS

clean:
	rm -rf build
