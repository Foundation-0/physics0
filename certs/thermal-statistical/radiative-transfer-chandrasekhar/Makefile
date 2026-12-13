export OMP_NUM_THREADS := 1
PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
SANITIZE := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie
SOURCES := native/verify.c native/kernels.c
HEADERS := native/engine.h native/vectors.inc

.PHONY: check python sanitize mutants bench data clean

check: python sanitize mutants bench

build:
	mkdir -p $@

build/verifier: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) -O3 -fno-tree-vectorize $(SOURCES) -o $@

build/sanitized: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) $(SANITIZE) $(SOURCES) -o $@

python: build/verifier
	sha256sum -c SHA256SUMS
	$(PYTHON) -I -B generate.py
	$(PYTHON) -I -B verify.py --native $<
	$(PYTHON) -I -O -B generate.py
	$(PYTHON) -I -O -B verify.py --native $<
	$(PYTHON) -I -B -W error generate.py
	$(PYTHON) -I -B -W error verify.py --native $<

sanitize: build/sanitized
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 $<

mutants:
	$(PYTHON) -I -B -W error mutate.py $(CC) $(STRICT) -O1

bench: build/verifier
	$< --bench

data:
	$(PYTHON) -I -B -W error generate.py --write

clean:
	rm -rf build
