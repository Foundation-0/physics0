export OMP_NUM_THREADS := 1
PYTHON := python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -fno-pie -no-pie
SOURCES := native/kernels.c native/verify.c
HEADERS := native/mhd.h native/loops.h
ENGINE := build/mhd
CHECKED := build/mhd-sanitize

.PHONY: check python native sanitize bench data clean
.NOTPARALLEL:
check: python native sanitize bench

$(ENGINE): $(SOURCES) $(HEADERS) Makefile
	mkdir -p build
	$(CC) $(STRICT) -O3 $(SOURCES) -o $@

$(CHECKED): $(SOURCES) $(HEADERS) Makefile
	mkdir -p build
	$(CC) $(STRICT) $(SAN) $(SOURCES) -o $@

python: $(ENGINE)
	sha256sum -c SHA256SUMS
	@set -eu; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags"; \
		$(PYTHON) $$flags generate.py --check >/dev/null; \
		$(PYTHON) $$flags identities.py; \
		$(PYTHON) $$flags verify.py --native $(ENGINE); \
		$(PYTHON) $$flags drift.py; \
	done

native: $(ENGINE)
	$(ENGINE)

sanitize: $(CHECKED)
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 $(CHECKED)

bench: $(ENGINE)
	$(ENGINE) --bench

data:
	$(PYTHON) -I -B generate.py

clean:
	rm -rf build
