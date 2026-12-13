CC = cc
BASE := -std=c11 -Wall -Wextra -Werror
OPT := $(BASE) -O3
SAN := $(BASE) -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all -no-pie
PY := python3 -I -B -W error
NAMES := $(basename $(notdir $(wildcard c/*.c)))
OBJECTS := $(addsuffix .o,$(NAMES))
FAST := $(addprefix .build/opt/,$(OBJECTS))
SAFE := $(addprefix .build/san/,$(OBJECTS))
HEADERS := $(wildcard c/*.h)
export TMPDIR := $(CURDIR)/.build/tmp
export OMP_NUM_THREADS := 1
export CUDA_VISIBLE_DEVICES :=
export ASAN_OPTIONS := detect_leaks=1:halt_on_error=1
export UBSAN_OPTIONS := halt_on_error=1:print_stacktrace=1

.PHONY: all verify test check consistency boundary mutations mutant benchmark regen manifest sums hygiene clean
all: .build/verify .build/verify-san

.build/tmp .build/opt .build/san:
	mkdir -p $@

.build/opt/%.o: c/%.c $(HEADERS) Makefile | .build/tmp .build/opt
	$(CC) $(OPT) -c $< -o $@

.build/san/%.o: c/%.c $(HEADERS) Makefile | .build/tmp .build/san
	$(CC) $(SAN) -c $< -o $@

.build/verify: $(FAST)
	$(CC) $(OPT) $^ -o $@

.build/verify-san: $(SAFE)
	$(CC) $(SAN) $^ -o $@

.build/measure: scripts/measure.c Makefile | .build/tmp
	$(CC) $(OPT) $< -o $@

verify: all .build/measure
	$(PY) scripts/suite.py verify

boundary: | .build/tmp
	$(PY) tests/boundary.py

mutations: all
	$(PY) tests/mutate.py

# Recompile the changed translation unit only. The harness supplies MODULE.
mutant: all
	$(CC) $(OPT) -Ic .build/mutant.c $(filter-out .build/opt/$(MODULE).o,$(FAST)) -o .build/mutant
	$(CC) $(SAN) -Ic .build/mutant.c $(filter-out .build/san/$(MODULE).o,$(SAFE)) -o .build/mutant-san

benchmark: all .build/measure
	$(PY) scripts/suite.py benchmark

regen: | .build/tmp
	$(PY) python/verify.py --emit > .build/generated.txt
	mv .build/generated.txt corpus/certificates.txt

manifest:
	git ls-files -z -- . ':!SHA256SUMS' | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS

sums:
	sha256sum -c SHA256SUMS

hygiene:
	$(PY) tests/hygiene.py

consistency:
	$(PY) tests/consistency.py

test check: verify consistency boundary mutations hygiene sums

clean:
	rm -rf .build
