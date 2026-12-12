export OMP_NUM_THREADS := 1
PYTHON := python3 -I
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
SOURCES := native/kernels.c native/verify.c
HEADERS := native/engine.h
SANITIZE := -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie

.PHONY: check python native sanitize benchmark generate clean

check: python native sanitize

python: | build
	$(PYTHON) -B verify.py --jobs build/jobs.txt --wide-jobs build/wide.txt
	$(PYTHON) -O -B verify.py
	$(PYTHON) -B -W error verify.py
	cd data && sha256sum -c SHA256SUMS

generate:
	$(PYTHON) -B -W error verify.py --generate

build:
	mkdir -p $@

build/verify-native: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) -O3 -fno-tree-vectorize $(SOURCES) -o $@

build/verify-sanitize: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) -O1 -g $(SANITIZE) $(SOURCES) -o $@

native: python build/verify-native
	build/verify-native build/jobs.txt --bench
	build/verify-native build/wide.txt --bench

benchmark: native

sanitize: python build/verify-sanitize
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 build/verify-sanitize build/jobs.txt
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 build/verify-sanitize build/wide.txt

clean:
	rm -rf build
