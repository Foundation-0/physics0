export OMP_NUM_THREADS := 1
export LC_ALL := C
PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
SOURCES := native/main.c native/engine.c
DEPS := $(SOURCES) native/engine.h Makefile
OPT := -O3 -fno-tree-vectorize
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie

.PHONY: check python native sanitize bench regenerate clean
check: python sanitize bench

build:
	mkdir -p $@

build/verify: $(DEPS) | build
	$(CC) $(STRICT) $(OPT) $(SOURCES) -o $@

build/sanitized: $(DEPS) | build
	$(CC) $(STRICT) $(SAN) $(SOURCES) -o $@

build/batch: data/native.jsonl Makefile | build
	sed 's/[][]//g; s/,/ /g' $< > $@

python: build/verify
	cd data && sha256sum --strict -c SHA256SUMS
	@set -eu; for mode in '-I -B' '-I -O -B' '-I -B -W error'; do \
	    echo "$(PYTHON) $$mode"; \
	    $(PYTHON) $$mode generate.py --check; \
	    for script in identities.py geometry.py verify.py drift.py; do \
	        $(PYTHON) $$mode "$$script"; \
	    done; \
	    $(PYTHON) $$mode faults.py ./build/verify; \
	done

native: build/verify build/batch
	./build/verify build/batch

sanitize: build/sanitized build/batch
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/sanitized build/batch
	$(PYTHON) -I -B -W error faults.py ./build/sanitized

bench: build/verify build/batch
	./build/verify build/batch --bench

regenerate:
	$(PYTHON) -I -B -W error generate.py --write

clean:
	rm -rf build
