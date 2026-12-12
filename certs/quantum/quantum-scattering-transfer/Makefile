override export OMP_NUM_THREADS := 1
PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie
SRC := native/engine.c native/verify.c
HEADERS := native/engine.h native/lanes.h

.PHONY: check python native sanitize bench regenerate clean

check: python native sanitize

python:
	sha256sum -c data/SHA256SUMS
	@set -eu; for script in generate.py verify.py obstructions.py; do \
		echo "Checking $$script in three isolated modes"; \
		$(PYTHON) -I -B "$$script"; \
		$(PYTHON) -I -O -B "$$script"; \
		$(PYTHON) -I -B -W error "$$script"; \
	done

build:
	mkdir -p $@

build/verify: $(SRC) $(HEADERS) Makefile | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) -O3 -fno-tree-vectorize $(SRC) $(LDFLAGS) -o $@

build/sanitized: $(SRC) $(HEADERS) Makefile | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) $(SAN) $(SRC) $(LDFLAGS) -o $@

native: build/verify
	./build/verify

sanitize: build/sanitized
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/sanitized

bench: build/verify
	./build/verify --bench

regenerate:
	$(PYTHON) -I -B -W error generate.py --write
	sha256sum -c data/SHA256SUMS

clean:
	rm -rf build
