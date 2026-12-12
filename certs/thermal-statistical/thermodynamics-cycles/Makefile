export OMP_NUM_THREADS := 1
export WEIGHTS := 0
PYTHON ?= python3
PY = $(PYTHON) -I -B
STRICT = -O3 -std=c11 -Wall -Wextra -Werror -pedantic
SANITIZERS = -fsanitize=address,undefined -fno-sanitize-recover=all
SOURCES = csrc/stencil.c csrc/stencil.h
BALANCES = csrc/rational.c csrc/relations.c csrc/cycles.c csrc/stability.c
HEADERS = csrc/rational.h csrc/relations.h
LIBS = build/stencil.so build/scalar.so build/relations.so
MODES = normal optimized warnings

.PHONY: all check test $(MODES) verify contrast bench mutations corrupt clean hashes native-test sanitize
all: $(LIBS)

build:
	mkdir -p $@

build/stencil.so: $(SOURCES) | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) -fPIC -shared $< -o $@

build/scalar.so: $(SOURCES) | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) -DTC_SCALAR_ONLY -fPIC -shared $< -o $@

build/relations.so: $(BALANCES) $(HEADERS) | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) -fPIC -shared $(BALANCES) -o $@

build/rational-checks: csrc/rational.c csrc/rational.h tests/rational_checks.c | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) -Icsrc csrc/rational.c tests/rational_checks.c -o $@

build/native-checks: $(SOURCES) tests/native_checks.c | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) -Icsrc csrc/stencil.c tests/native_checks.c -o $@

build/checks-scalar: $(SOURCES) tests/native_checks.c | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) -DTC_SCALAR_ONLY -Icsrc csrc/stencil.c tests/native_checks.c -o $@

native-test: build/native-checks build/checks-scalar build/rational-checks
	build/rational-checks
	build/native-checks
	build/checks-scalar

sanitize: $(SOURCES) tests/native_checks.c tests/rational_checks.c $(BALANCES) $(HEADERS) | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) $(SANITIZERS) -Icsrc csrc/stencil.c tests/native_checks.c -o build/sanitize
	build/sanitize
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) $(SANITIZERS) -Icsrc csrc/rational.c tests/rational_checks.c -o build/sanitize-rational
	build/sanitize-rational

optimized: MODE = -O
warnings: MODE = -W error
$(MODES): all
	$(PY) $(MODE) certify.py --native
	$(PY) $(MODE) -m unittest discover -s tests
	$(PY) $(MODE) benchmark.py

test: normal native-test
check: $(MODES) native-test hashes

verify: build/relations.so
	$(PY) certify.py --native

contrast:
	$(PY) certify.py --contrast

bench: all
	$(PY) benchmark.py --time

mutations:
	$(PY) tests/test_mutations.py
	$(PY) tests/test_native_mutations.py

corrupt: build/relations.so
	$(PY) tests/test_corrupt.py
	$(PY) tests/test_relations.py

hashes:
	sha256sum --strict -c SHA256SUMS

clean:
	rm -rf build
