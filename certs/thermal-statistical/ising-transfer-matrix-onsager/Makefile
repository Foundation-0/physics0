export OMP_NUM_THREADS := 1

PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
OPT := -O3 -fno-tree-vectorize
SAN := -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all
SOURCES := $(wildcard native/*.c)
DEPS := $(SOURCES) $(wildcard native/*.h native/*.inc) Makefile

.PHONY: check mutants python native sanitize data bench clean

check: python native sanitize mutants
	$(PYTHON) -I -B verify.py --native build/ising
	sha256sum -c SHA256SUMS

python:
	$(PYTHON) -I -B verify.py
	$(PYTHON) -I -O -B verify.py
	$(PYTHON) -I -B -W error verify.py

mutants: build/ising
	$(PYTHON) -I -B -W error mutate.py

native: build/ising
	./build/ising

sanitize: build/sanitize
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/sanitize

build/ising: $(DEPS) | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) $(OPT) $(SOURCES) $(LDFLAGS) -lm -o $@

build/sanitize: $(DEPS) | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) $(SAN) $(SOURCES) $(LDFLAGS) -lm -o $@

build:
	mkdir -p $@

data:
	$(PYTHON) -I -B verify.py --write

bench: build/ising
	./build/ising --bench

clean:
	rm -f build/ising build/sanitize
