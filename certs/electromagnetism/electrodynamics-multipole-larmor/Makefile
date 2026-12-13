export OMP_NUM_THREADS := 1
export LC_ALL := C
PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize
SAN := -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all -no-pie
SOURCES := native/engine.c native/verify.c
HEADERS := native/engine.h native/lanes.h
TABLES := data/harmonics.jsonl data/laws.jsonl data/moments.jsonl data/powers.jsonl

.PHONY: check tables python native sanitize mutations bench regenerate clean
.NOTPARALLEL:

check: python native sanitize mutations

tables:
	sha256sum --check --strict SHA256SUMS
	sha256sum $(TABLES) | cmp - SHA256SUMS
	test "$(wildcard data/*.jsonl)" = "$(TABLES)"

python: tables
	$(PYTHON) -I -B generate.py
	$(PYTHON) -I -B verify.py
	$(PYTHON) -I -O -B generate.py
	$(PYTHON) -I -O -B verify.py
	$(PYTHON) -I -B -W error generate.py
	$(PYTHON) -I -B -W error verify.py

native: build/verify
	./build/verify

sanitize: build/sanitize
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/sanitize

mutations:
	$(PYTHON) -I -B -W error mutate.py

bench: build/verify
	./build/verify --bench

build/verify: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) -O3 $(SOURCES) -o $@

build/sanitize: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) $(SAN) $(SOURCES) -o $@

build:
	mkdir -p build

regenerate:
	$(PYTHON) -I -B -W error generate.py --write
	sha256sum $(TABLES) > SHA256SUMS

clean:
	rm -f build/verify build/sanitize
