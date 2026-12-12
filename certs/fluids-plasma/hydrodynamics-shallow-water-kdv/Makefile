export OMP_NUM_THREADS := 1
PYTHON := python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
CFILES := $(wildcard native/*.c)
HEADERS := $(wildcard native/*.h native/*.inc)
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie

.PHONY: all data check python-check native-check sanitize bench clean
all: build/verify

build:
	mkdir -p $@

build/verify: $(CFILES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) -O3 -fno-tree-vectorize $(CFILES) -o $@

build/sanitize: $(CFILES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) $(SAN) $(CFILES) -o $@

data:
	$(PYTHON) -I -B verify.py --write

python-check:
	sha256sum --check SHA256SUMS
	$(PYTHON) -I -B verify.py
	$(PYTHON) -I -O -B verify.py
	$(PYTHON) -I -B -W error verify.py

native-check: build/verify
	./build/verify

sanitize: build/sanitize
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/sanitize

check: python-check native-check sanitize

bench: build/verify
	./build/verify --bench

clean:
	rm -rf build
