export OMP_NUM_THREADS := 1

PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
SAN := -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie
SRC := native/kernels.c native/verify.c
DEPS := $(SRC) native/engine.h native/vectors.inc
VERIFY := scripts/verify.py --mutations --native build/fluid

.PHONY: all check python native sanitize bench regenerate clean

all: check

check: python native sanitize

python: build/fluid
	$(PYTHON) -I -B -W error scripts/generate.py
	$(PYTHON) -I -B $(VERIFY)
	$(PYTHON) -I -O -B $(VERIFY)
	$(PYTHON) -I -B -W error $(VERIFY)

native: build/fluid
	./build/fluid --check

sanitize: build/fluid-san
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/fluid-san --check

bench: build/fluid
	./build/fluid --bench

regenerate:
	$(PYTHON) -I -B -W error scripts/generate.py --write

build:
	mkdir -p $@

build/fluid: $(DEPS) Makefile | build
	$(CC) $(STRICT) -O3 $(SRC) -o $@

build/fluid-san: $(DEPS) Makefile | build
	$(CC) $(STRICT) -O1 -g $(SAN) $(SRC) -o $@

clean:
	rm -f build/fluid build/fluid-san
