# One baseline driver and separate translation units for the three kernels.
NATIVE_WARN := -std=c11 -pedantic-errors -Wall -Wextra -Werror -Wconversion \
               -Wshadow -Wstrict-prototypes -Wmissing-prototypes -Inative
NATIVE_BASE := $(NATIVE_WARN) -fno-tree-vectorize -fno-tree-slp-vectorize
NATIVE_SAN := -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer
NATIVE_OBJS := driver.o scalar.o avx2.o avx512f.o
NATIVE_HEADERS := native/kernel.h native/lanes.h native/rules.mk
NATIVE_SRC := native/kernel.c build/mutants.c $(NATIVE_HEADERS)

.PHONY: native-check bench
native-check: build/fixtures.txt build/release/check build/sanitised/check
	build/release/check < build/fixtures.txt
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 \
	  build/sanitised/check < build/fixtures.txt

bench: build/fixtures.txt build/release/check
	build/release/check --bench < build/fixtures.txt

build/fixtures.txt: native/oracle.py | build
	$(PYTHON) -I -B -W error $< > $@.tmp
	mv $@.tmp $@

build/mutants.c: native/mutate.py native/kernel.c | build
	$(PYTHON) -I -B -W error $< > $@.tmp
	mv $@.tmp $@

build/release build/sanitised: | build
	mkdir -p $@

build/release/check: OPT := -O3
build/release/check: $(addprefix build/release/,$(NATIVE_OBJS))
	$(CC) $^ -o $@

build/sanitised/check: OPT := -O1 -g -fno-pie $(NATIVE_SAN)
build/sanitised/check: $(addprefix build/sanitised/,$(NATIVE_OBJS))
	$(CC) $(NATIVE_SAN) -no-pie $^ -o $@

build/%/driver.o: native/driver.c $(NATIVE_HEADERS) | build/%
	$(CC) $(NATIVE_BASE) $(OPT) -c $< -o $@

# Include the generated test variants in the same translation unit as
# the real kernel. They use identical compiler flags and lane primitives.
build/%/scalar.o: $(NATIVE_SRC) | build/%
	$(CC) $(NATIVE_BASE) $(OPT) -include build/mutants.c -c $< -o $@

build/%/avx2.o: $(NATIVE_SRC) | build/%
	$(CC) $(NATIVE_BASE) $(OPT) -mavx2 -DUSE_AVX2 -include build/mutants.c -c $< -o $@

build/%/avx512f.o: $(NATIVE_SRC) | build/%
	$(CC) $(NATIVE_BASE) $(OPT) -mavx512f -DUSE_AVX512F -include build/mutants.c -c $< -o $@
