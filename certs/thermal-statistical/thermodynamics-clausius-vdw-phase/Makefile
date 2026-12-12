export OMP_NUM_THREADS := 1
PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
SANITIZE := -O1 -g -fno-omit-frame-pointer -fno-pie -no-pie \
            -fsanitize=address,undefined -fno-sanitize-recover=all
NATIVE := native/verify.c native/kernels.h

.NOTPARALLEL:
.PHONY: check python-check regenerate bench sanitize clean

check: python-check sanitize bench

python-check:
	sha256sum -c SHA256SUMS
	$(PYTHON) -I -B -W error generate.py --check
	$(PYTHON) -I -B verify.py
	$(PYTHON) -I -O -B verify.py
	$(PYTHON) -I -B -W error verify.py

regenerate:
	$(PYTHON) -I -B -W error generate.py

build:
	mkdir -p build

build/verify: $(NATIVE) Makefile | build
	$(CC) $(STRICT) -O3 -fno-tree-vectorize $< -o $@

build/verify-san: $(NATIVE) Makefile | build
	$(CC) $(STRICT) $(SANITIZE) $< -o $@

bench: build/verify
	./build/verify --bench

sanitize: build/verify-san
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/verify-san

clean:
	rm -f build/verify build/verify-san
