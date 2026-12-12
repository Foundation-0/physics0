export OMP_NUM_THREADS := 1
PYTHON := python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize
SAN := -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all -no-pie
NATIVE := $(wildcard native/*.c)
DEPS := $(NATIVE) $(wildcard native/*.h native/*.inc) Makefile

.PHONY: check data-check python-check native-check sanitize bench clean

check: data-check python-check native-check sanitize
	@echo 'All checks passed'

build:
	mkdir -p $@

data-check:
	$(PYTHON) -I -B -W error generate.py --check data
	cd data && sha256sum -c SHA256SUMS

python-check: | build
	$(PYTHON) -I -B verify.py > build/plain
	$(PYTHON) -I -O -B verify.py > build/optimized
	$(PYTHON) -I -B -W error verify.py > build/warnings
	cmp build/plain build/optimized
	cmp build/plain build/warnings
	cat build/plain

build/verifier: $(DEPS) | build
	$(CC) $(STRICT) -O3 $(NATIVE) -o $@

build/sanitized: $(DEPS) | build
	$(CC) $(STRICT) $(SAN) $(NATIVE) -o $@

native-check: build/verifier
	./build/verifier

sanitize: build/sanitized
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/sanitized

bench: build/verifier
	./build/verifier --bench

clean:
	rm -rf build
