export OMP_NUM_THREADS := 1
export LC_ALL := C

PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
RELEASE := -O3 -fno-tree-vectorize
SANITIZE := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all \
            -fno-omit-frame-pointer -no-pie
SOURCES := native/engine.c native/main.c
DEPS := $(SOURCES) native/engine.h native/simd.inc Makefile
BIN := build/relativity
SAN := build/sanitized

.PHONY: check python native sanitize mutants bench regen clean

check: python native sanitize mutants bench

build:
	mkdir -p $@

$(BIN): $(DEPS) | build
	$(CC) $(STRICT) $(RELEASE) $(SOURCES) -o $@

$(SAN): $(DEPS) | build
	$(CC) $(STRICT) $(SANITIZE) $(SOURCES) -o $@

python: $(BIN)
	sha256sum -c SHA256SUMS
	@set -eu; for mode in '-I -B' '-I -O -B' '-I -B -W error'; do \
	    echo "$(PYTHON) $$mode"; \
	    rm -rf build/replay; \
	    $(PYTHON) $$mode generate.py build/replay; \
	    $(PYTHON) $$mode generate_drift.py build/replay; \
	    diff -r data build/replay; \
	    $(PYTHON) $$mode proofs.py; \
	    $(PYTHON) $$mode verify.py; \
	    $(PYTHON) $$mode crosscheck.py $(BIN); \
	done

native: $(BIN)
	$(BIN)

sanitize: $(SAN)
	$(SAN)
	$(PYTHON) -I -B -W error crosscheck.py $(SAN)

mutants: $(BIN)
	$(PYTHON) -I -B -W error mutants.py $(BIN) $(CC) $(STRICT) -O1

bench: $(BIN)
	$(BIN) --bench

regen:
	$(PYTHON) -I -B -W error generate.py data
	$(PYTHON) -I -B -W error generate_drift.py data
	sha256sum data/*.jsonl > SHA256SUMS

clean:
	rm -rf build
