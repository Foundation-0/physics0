export OMP_NUM_THREADS := 1
export WEIGHTS := 0
PYTHON ?= python3
PY := $(PYTHON) -I -B
STRICT := -std=c11 -O3 -Wall -Wextra -Werror
SAN := -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all
BINS := build/verify build/flux build/contrast
SCRIPTS := $(sort $(wildcard src/*.py tests/*.py))

.NOTPARALLEL:
.PHONY: all check verify test parity sanitize bench manifest checksums clean
all: $(BINS)

build:
	mkdir -p $@

build/flux build/flux-san: csrc/flux_vec.h

build/%: csrc/%.c | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) $< $(LDFLAGS) -o $@

build/%-san: csrc/%.c | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) $(SAN) $< $(LDFLAGS) -o $@

verify: all
	$(PY) src/certificates.py
	build/verify < data/jumps.txt
	$(PY) src/witnesses.py > build/witnesses.json
	cmp build/witnesses.json data/witnesses.json
	build/contrast
	build/flux selftest

test: all
	$(PY) -m unittest discover -s tests -v

parity: all
	@set -eu; for opts in '-I -B' '-I -O -B' '-I -B -W error'; do \
		for script in $(SCRIPTS); do \
			echo "$(PYTHON) $$opts $$script"; \
			$(PYTHON) $$opts "$$script" > build/mode.out; \
			ref=build/$${script##*/}.out; \
			if [ "$$opts" = '-I -B' ]; then \
				cp build/mode.out "$$ref"; cat "$$ref"; \
			else cmp "$$ref" build/mode.out; fi; \
		done; \
	done

sanitize: $(addsuffix -san,$(BINS))
	SANITIZED=1 ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 \
		$(PY) -W error -m unittest discover -s tests

bench: all
	$(PY) tests/bench_flux.py

# The manifest cannot digest itself. Include every other tracked file.
manifest:
	@git ls-files -z -- . ':!SHA256SUMS' | xargs -0 sha256sum > SHA256SUMS

checksums:
	sha256sum --check --strict SHA256SUMS
	@if git rev-parse --is-inside-work-tree >/dev/null 2>&1; then \
		git ls-files -z -- . ':!SHA256SUMS' | xargs -0 sha256sum | cmp SHA256SUMS -; \
	fi

check: checksums verify parity sanitize

clean:
	rm -rf build
