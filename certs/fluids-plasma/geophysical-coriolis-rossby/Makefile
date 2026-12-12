export OMP_NUM_THREADS := 1
export ASAN_OPTIONS := detect_leaks=1:halt_on_error=1
export UBSAN_OPTIONS := halt_on_error=1:print_stacktrace=1

PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
FAST := -O3 -fno-tree-vectorize
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie
SOURCES := native/engine.c native/verify.c
DEPS := $(SOURCES) native/engine.h native/vector.inc Makefile

.PHONY: check bench clean regenerate
.NOTPARALLEL:

check: build/engine build/sanitized build/scalar
	sha256sum -c SHA256SUMS
	./build/engine
	./build/sanitized
	./build/scalar
	$(call suite,-I -B,engine)
	$(call suite,-I -O -B,scalar)
	$(call suite,-I -B -W error,sanitized)
	./build/engine --bench
	@echo "All checks passed"

define suite
$(PYTHON) $(1) generate.py --check
$(PYTHON) $(1) proofs.py
$(PYTHON) $(1) drift.py
$(PYTHON) $(1) verify.py --native build/$(2)
endef

build:
	mkdir -p $@

build/engine: $(DEPS) | build
	$(CC) $(STRICT) $(FAST) $(SOURCES) -o $@

build/sanitized: $(DEPS) | build
	$(CC) $(STRICT) $(SAN) $(SOURCES) -o $@

build/scalar: $(DEPS) | build
	$(CC) $(STRICT) $(FAST) -DSCALAR_ONLY $(SOURCES) -o $@

bench: build/engine
	./build/engine --bench

regenerate:
	$(PYTHON) -I -B generate.py

clean:
	rm -rf build
