export OMP_NUM_THREADS := 1
PYTHON := python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie
SOURCES := $(wildcard native/*.c)
HEADERS := $(wildcard native/*.h)

.PHONY: check python-check data sanitize bench clean
.NOTPARALLEL:

check: python-check sanitize bench

python-check: build/verify
	$(PYTHON) -I -B verify.py --native
	$(PYTHON) -I -O -B verify.py --native
	$(PYTHON) -I -B -W error verify.py --native

data:
	$(PYTHON) -I -B -W error verify.py --write

build:
	mkdir -p build

build/verify: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) -O3 $(SOURCES) -o $@

build/sanitize: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) $(SAN) $(SOURCES) -o $@

sanitize: build/sanitize
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/sanitize

bench: build/verify
	./build/verify --bench

clean:
	rm -rf build
