export OMP_NUM_THREADS := 1
PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
OPT := -O3 -fno-tree-vectorize
SAN := -O1 -g -fno-omit-frame-pointer -fno-pie -no-pie -fsanitize=address,undefined -fno-sanitize-recover=all
SOURCES := $(wildcard native/*.c)
HEADERS := $(wildcard native/*.h native/*.inc)
BUILD := build

.PHONY: check python-check reproduce verify sanitize bench clean
.NOTPARALLEL: check
check: reproduce python-check verify sanitize bench

$(BUILD):
	mkdir -p $@

$(BUILD)/kinetic: $(SOURCES) $(HEADERS) Makefile | $(BUILD)
	$(CC) $(STRICT) $(OPT) $(SOURCES) -o $@

$(BUILD)/sanitized: $(SOURCES) $(HEADERS) Makefile | $(BUILD)
	$(CC) $(STRICT) $(SAN) $(SOURCES) -o $@

reproduce:
	$(PYTHON) -I -B -W error generate.py --check data
	cd data && sha256sum -c SHA256SUMS

python-check:
	@set -eu; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags"; \
		$(PYTHON) $$flags verify.py; \
		$(PYTHON) $$flags ce_series.py; \
		$(PYTHON) $$flags sonine.py; \
	done

verify: $(BUILD)/kinetic
	./$<

sanitize: $(BUILD)/sanitized
	ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./$<

bench: $(BUILD)/kinetic
	./$< --bench

clean:
	rm -f build/kinetic build/sanitized
