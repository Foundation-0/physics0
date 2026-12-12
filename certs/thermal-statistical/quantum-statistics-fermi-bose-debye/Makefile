export OMP_NUM_THREADS := 1
export LC_ALL := C

PYTHON := python3
WARN := -std=c11 -Wall -Wextra -Werror -Wpedantic
RELEASE := -O3 -fno-tree-vectorize
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie
HEAT := -fno-fast-math -fno-builtin-expf
ENGINE := native/engine.c native/simd.h
SEALED := $(sort .gitignore LICENSE Makefile README.md PROOFS.md generate.py verify.py $(ENGINE) native/heat.c $(wildcard data/*.jsonl))

.PHONY: check integrity python native sanitize bench clean seal

check: integrity python sanitize bench

integrity:
	sha256sum --strict -c SHA256SUMS
	sha256sum $(SEALED) | diff -u SHA256SUMS -

seal:
	sha256sum $(SEALED) > SHA256SUMS

build:
	mkdir -p $@

build/engine: $(ENGINE) Makefile | build
	$(CC) $(WARN) $(RELEASE) $< -o $@

build/heat: native/heat.c Makefile | build
	$(CC) $(WARN) $(RELEASE) $(HEAT) $< -lm -o $@

build/engine-san: $(ENGINE) Makefile | build
	$(CC) $(WARN) $(SAN) $< -o $@

build/heat-san: native/heat.c Makefile | build
	$(CC) $(WARN) $(SAN) $(HEAT) $< -lm -o $@

python: build/heat
	@set -eu; \
	tmp=$$(mktemp -d build/replay.XXXXXXXX); trap 'rm -r -- "$${tmp:?}"' EXIT; \
	for mode in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$mode"; \
		$(PYTHON) $$mode generate.py "$$tmp/data"; \
		diff -r data "$$tmp/data"; \
		$(PYTHON) $$mode verify.py --mutate --witness build/heat; \
		rm -r -- "$${tmp:?}/data"; \
	done

native: build/engine
	./build/engine

sanitize: build/engine-san build/heat-san
	./build/engine-san
	./build/heat-san

bench: build/engine
	./build/engine --bench

clean:
	rm -rf build
