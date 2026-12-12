export OMP_NUM_THREADS := 1
PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie
SOURCES := $(wildcard native/*.c)
HEADERS := $(wildcard native/*.h)

.PHONY: check verify bench sanitize regenerate clean
.NOTPARALLEL:
check: verify sanitize bench

build:
	mkdir -p $@

build/plasma: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) -O3 $(SOURCES) $(LDFLAGS) -o $@

build/sanitize: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) $(SAN) $(SOURCES) $(LDFLAGS) -o $@

verify: build/plasma
	$(PYTHON) -I -B -W error generate.py --check
	$(PYTHON) -I -B verify.py --native $<
	$(PYTHON) -I -O -B verify.py --native $<
	$(PYTHON) -I -B -W error verify.py --native $<

sanitize: build/sanitize
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 $<

bench: build/plasma
	$< --bench

regenerate:
	$(PYTHON) -I -B -W error generate.py

clean:
	rm -f build/plasma build/sanitize
