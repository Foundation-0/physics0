export OMP_NUM_THREADS := 1
export LC_ALL := C

PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize
SANITIZE := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie
SOURCES := $(wildcard native/*.c)
HEADERS := $(wildcard native/*.h)
TRACKED := $(sort .gitignore LICENSE Makefile README.md $(wildcard data/*.jsonl docs/*.md scripts/*.py native/*))

.PHONY: check hashes python native sanitize bench regenerate seal clean

check: hashes python native sanitize

hashes:
	sha256sum --strict -c SHA256SUMS
	@sha256sum $(TRACKED) | cmp - SHA256SUMS

python:
	@set -eu; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags"; \
		$(PYTHON) $$flags scripts/generate.py --check; \
		$(PYTHON) $$flags scripts/verify.py; \
		$(PYTHON) $$flags scripts/kramers.py; \
	done

build:
	mkdir -p $@

build/verify: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) -O3 $(SOURCES) -o $@

build/sanitize: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) $(SANITIZE) $(SOURCES) -o $@

native: build/verify
	./build/verify

sanitize: build/sanitize
	ASAN_OPTIONS=halt_on_error=1:detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 ./build/sanitize

bench: build/verify
	./build/verify --bench

regenerate:
	$(PYTHON) -I -B -W error scripts/generate.py

seal:
	sha256sum $(TRACKED) > SHA256SUMS

clean:
	$(RM) build/verify build/sanitize
