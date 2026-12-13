.DEFAULT_GOAL := check
.NOTPARALLEL:
override export OMP_NUM_THREADS := 1
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize
SAN := -O1 -g -fno-omit-frame-pointer -fno-pie -no-pie -fsanitize=address,undefined -fno-sanitize-recover=all
SOURCES := native/verify.c native/kernels.c
CHECKS := generate.py transport_verify.py tknn_verify.py dirac_verify.py drift_verify.py

.PHONY: check python-check sanitize bench regenerate clean

build/verify build/sanitized: $(SOURCES) native/kernels.h Makefile
	mkdir -p build
	$(CC) $(STRICT) $(if $(filter build/sanitized,$@),$(SAN),-O3) $(SOURCES) -o $@

python-check: build/verify
	@set -eu; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "python3 $$flags"; \
		for f in $(CHECKS); do python3 $$flags "$$f"; done; \
		python3 $$flags corrupt_verify.py ./build/verify; \
	done
	sha256sum --check SHA256SUMS

sanitize: build/sanitized
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/sanitized

bench: build/verify
	./build/verify --bench

check: python-check sanitize bench
	@echo "PASS (OMP_NUM_THREADS=$(OMP_NUM_THREADS))"

regenerate:
	python3 -I -B -W error generate.py --write

clean:
	$(RM) build/verify build/sanitized
	@if test -d build; then rmdir build; fi
