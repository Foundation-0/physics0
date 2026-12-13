.DEFAULT_GOAL := check
export OMP_NUM_THREADS := 1

STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie
SOURCES := native/engine.c native/verify.c
SCRIPTS := integrity.py generate.py bulk_verify.py edge_verify.py drift_verify.py native_verify.py

.PHONY: check python-check sanitize bench regenerate seal clean

build:
	mkdir -p $@

build/verify: $(SOURCES) native/engine.h Makefile | build
	$(CC) $(STRICT) -O3 $(SOURCES) -o $@

build/sanitized: $(SOURCES) native/engine.h Makefile | build
	$(CC) $(STRICT) $(SAN) $(SOURCES) -o $@

python-check: build/verify
	@set -eu; for mode in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "python3 $$mode"; \
		for script in $(SCRIPTS); do python3 $$mode "$$script"; done; \
	done

sanitize: build/sanitized
	ASAN_OPTIONS=halt_on_error=1:detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 ./build/sanitized

bench: build/verify
	./build/verify --bench

check: python-check sanitize
	./build/verify --auto
	./build/verify --bench
	@echo "make check PASS (OMP_NUM_THREADS=$(OMP_NUM_THREADS))"

regenerate:
	python3 -I -B -W error generate.py --write

seal:
	python3 -I -B -W error integrity.py --seal

clean:
	rm -rf build
