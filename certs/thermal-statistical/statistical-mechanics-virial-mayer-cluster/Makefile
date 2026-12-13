export OMP_NUM_THREADS := 1

PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
SOURCES := native/kernel.c native/verify.c
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie

.PHONY: check python native sanitize bench regenerate clean

check: python sanitize bench

build:
	mkdir -p $@

build/virial: $(SOURCES) native/kernel.h Makefile | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) -O3 $(SOURCES) $(LDFLAGS) -o $@

build/sanitized: $(SOURCES) native/kernel.h Makefile | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) $(SAN) $(SOURCES) $(LDFLAGS) -o $@

python: build/virial
	sha256sum --check --strict SHA256SUMS
	@set -eu; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
	    echo "$(PYTHON) $$flags"; \
	    for script in verify.py generate.py compare.py mutations.py; do \
	        $(PYTHON) $$flags $$script; \
	    done; \
	done

native: build/virial
	./build/virial

sanitize: build/sanitized
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/sanitized

bench: build/virial
	./build/virial --bench

regenerate:
	$(PYTHON) -I -B -W error generate.py --write

clean:
	rm -f build/virial build/sanitized
