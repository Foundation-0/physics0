.DEFAULT_GOAL := check
.DELETE_ON_ERROR:
override export OMP_NUM_THREADS := 1
PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
OPT := -O3 -fno-tree-vectorize
SAN := -O1 -g -fno-omit-frame-pointer -fno-pie -no-pie -fsanitize=address,undefined -fno-sanitize-recover=all
SUITE := generate.py verify_inertia.py verify_euler.py verify_rotations.py test_files.py

.PHONY: check python native sanitize bench data clean

check: python native sanitize
	$(PYTHON) -I -B -W error test_files.py build/verify-native build/verify-sanitize
	@echo 'All checks passed'

python:
	sha256sum -c SHA256SUMS
	@set -e; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags"; \
		for script in $(SUITE); do $(PYTHON) $$flags "$$script"; done; \
	done

native: build/verify-native
	./build/verify-native data/native.jsonl --bench

bench: native

sanitize: build/verify-sanitize
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/verify-sanitize data/native.jsonl

build/verify-native: native/verify.c Makefile | build
	$(CC) $(STRICT) $(OPT) $< -o $@

build/verify-sanitize: native/verify.c Makefile | build
	$(CC) $(STRICT) $(SAN) $< -o $@

build:
	mkdir -p $@

data:
	$(PYTHON) -I -B -W error generate.py --write

clean:
	$(RM) build/verify-native build/verify-sanitize
