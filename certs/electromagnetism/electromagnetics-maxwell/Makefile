export OMP_NUM_THREADS := 1
export WEIGHTS := 0
PYTHON ?= python3
CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Werror
NATIVE := csrc/yee.c csrc/verify.c
DEPS := $(NATIVE) csrc/yee.h csrc/verify.h csrc/stencil.inc
LIB := .build/libyee.so
BASE := .build/libscalar.so

.PHONY: all test parity verify records bench clean checksums integrity
all: $(LIB) $(BASE)

.build:
	mkdir -p $@

$(LIB): $(DEPS) | .build
	$(CC) $(CPPFLAGS) $(CFLAGS) -fPIC -shared $(NATIVE) $(LDFLAGS) -o $@

$(BASE): $(DEPS) | .build
	$(CC) $(CPPFLAGS) $(CFLAGS) -DYEE_SCALAR_ONLY -fPIC -shared $(NATIVE) $(LDFLAGS) -o $@

test: all
	$(PYTHON) -I -B tests/run.py

parity: all
	@set -e; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags"; \
		$(PYTHON) $$flags certify.py; \
		$(PYTHON) $$flags tests/run.py; \
		$(PYTHON) $$flags bench.py; \
	done

verify:
	$(PYTHON) -I -B certify.py

records:
	$(PYTHON) -I -B certify.py --write

bench: all
	$(PYTHON) -I -B bench.py

checksums:
	git ls-files -z -- ':!SHA256SUMS' | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS

integrity:
	sha256sum -c SHA256SUMS
	@actual="$$(git ls-files -- ':!SHA256SUMS' | LC_ALL=C sort)" && \
	test "$$actual" = "$$(cut -c67- SHA256SUMS)"

clean:
	@for file in $(LIB) $(BASE); do if test -f "$$file"; then unlink "$$file"; fi; done
