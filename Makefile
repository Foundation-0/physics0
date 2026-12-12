export OMP_NUM_THREADS := 1
PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize
SAN := -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all -no-pie
SOURCES := $(wildcard native/*.c)
HEADERS := $(wildcard native/*.h)
SCRIPTS := identities.py verify.py witnesses.py generate.py

.PHONY: check python native sanitize crosscheck bench regenerate clean

check: python native sanitize crosscheck

python:
	sha256sum -c SHA256SUMS
	@set -e; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags"; \
		for script in $(SCRIPTS); do $(PYTHON) $$flags "$$script"; done; \
	done

native: build/verify
	./build/verify

sanitize: build/sanitize
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/sanitize

crosscheck: build/verify build/sanitize
	./build/verify --samples > build/samples
	./build/sanitize --samples > build/samples.san
	cmp build/samples build/samples.san
	@set -e; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		$(PYTHON) $$flags reference.py > build/reference; \
		cmp build/reference build/samples; \
	done
	@echo 'PASS native vs rational transcript, 256 rows in all three modes'

bench: build/verify
	./build/verify --bench

regenerate:
	$(PYTHON) -I -B -W error generate.py --write

build:
	mkdir -p $@

build/verify: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) -O3 $(SOURCES) -o $@

build/sanitize: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) $(SAN) $(SOURCES) -o $@

clean:
	rm -rf build
