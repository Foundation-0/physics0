export OMP_NUM_THREADS := 1
export LC_ALL := C
PYTHON := python3
DOMAINS := binding threshold decay
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie
SRC := native/main.c native/engine.c
HEADERS := native/engine.h native/vector.h

.PHONY: check data-check python-check native-check sanitize bench regenerate clean
check: data-check python-check native-check sanitize

data-check:
	sha256sum data/*.jsonl | cmp - SHA256SUMS
	sha256sum --strict -c SHA256SUMS

python-check:
	@set -eu; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags"; \
		for domain in $(DOMAINS); do \
			$(PYTHON) $$flags generate_$$domain.py --check; \
			$(PYTHON) $$flags verify_$$domain.py; \
		done; \
	done

regenerate:
	@mkdir -p data
	@set -eu; for domain in $(DOMAINS); do \
		$(PYTHON) -I -B -W error generate_$$domain.py; \
	done
	sha256sum data/*.jsonl > SHA256SUMS

.build:
	mkdir -p $@

.build/verify: $(SRC) $(HEADERS) Makefile | .build
	$(CC) $(STRICT) -O3 -fno-tree-vectorize $(SRC) -o $@

.build/sanitize: $(SRC) $(HEADERS) Makefile | .build
	$(CC) $(STRICT) $(SAN) $(SRC) -o $@

native-check bench: .build/verify
	./.build/verify --bench

sanitize: .build/sanitize
	ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./.build/sanitize

clean:
	rm -rf .build
