export OMP_NUM_THREADS := 1
PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
SAN := -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all
SOURCES := $(wildcard native/*.c)
HEADERS := $(wildcard native/*.h)

.DELETE_ON_ERROR:
.PHONY: check python-check native-check sanitize bench data clean

check: python-check native-check sanitize

python-check:
	sha256sum --check --strict SHA256SUMS
	@set -eu; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		for script in verify.py crosscheck.py; do \
			echo "$(PYTHON) $$flags $$script"; \
			$(PYTHON) $$flags "$$script"; \
		done; \
	done

build:
	mkdir -p $@

build/verify: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) -O3 $(SOURCES) $(LDFLAGS) -o $@

build/sanitize: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) $(SAN) $(SOURCES) $(LDFLAGS) -o $@

native-check: build/verify
	./$<

sanitize: build/sanitize
	ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./$<

bench: build/verify
	./$< --bench

data:
	$(PYTHON) -I -B -W error verify.py --write-data
	sha256sum --check --strict SHA256SUMS

clean:
	rm -f build/verify build/sanitize
	@if test -d build; then rmdir --ignore-fail-on-non-empty build; fi
