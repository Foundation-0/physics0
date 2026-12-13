export OMP_NUM_THREADS := 1
PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
SOURCES := native/kernel.c native/verify.c
HEADERS := native/kernel.h
SANITIZE := -O1 -g -fno-omit-frame-pointer -no-pie -fsanitize=address,undefined -fno-sanitize-recover=all

.PHONY: check python-check native-check sanitize bench regenerate clean
check: python-check native-check sanitize

build:
	mkdir -p $@

build/verify: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) -O3 -fno-tree-vectorize $(SOURCES) $(LDFLAGS) -lgmp -o $@

build/sanitize: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) $(SANITIZE) $(SOURCES) $(LDFLAGS) -lgmp -o $@

python-check: | build
	sha256sum -c SHA256SUMS
	@set -eu; \
	run_checks() { \
	    $(PYTHON) "$$@" generate.py --check; \
	    $(PYTHON) "$$@" verify.py; \
	    $(PYTHON) "$$@" floating.py; \
	}; \
	run_checks -I -B > build/isolated.log; \
	cat build/isolated.log; \
	run_checks -I -O -B > build/optimized.log; \
	run_checks -I -B -W error > build/warnings.log; \
	cmp build/isolated.log build/optimized.log; \
	cmp build/isolated.log build/warnings.log; \
	echo 'Python PASS modes=3 identical_stdout=yes'

native-check: build/verify
	./build/verify

sanitize: build/sanitize
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/sanitize

bench: build/verify
	./build/verify --bench

regenerate:
	$(PYTHON) -I -B -W error generate.py

clean:
	rm -rf build
