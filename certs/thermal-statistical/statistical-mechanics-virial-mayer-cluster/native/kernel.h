#ifndef VIRIAL_KERNEL_H
#define VIRIAL_KERNEL_H

#include <stddef.h>
#include <stdint.h>

enum { ROWS = 127 * 128 / 2 + 5, GRAPHS = 1024, CUTS = 15 + 5 * 7 };

struct fractions {
    _Alignas(64) int64_t p[ROWS], q[ROWS], n[ROWS];
};

struct values {
    _Alignas(64) int64_t cs[ROWS], py[ROWS], series[ROWS], formula[ROWS];
};

/* Bipartitions of all vertices precede those of the vertex-deleted graphs. */
struct cuts {
    uint32_t mask[CUTS];
    size_t intact, total;
};

struct engine {
    const char *name;
    void (*eos)(const struct fractions *, struct values *, size_t);
    void (*classify)(const struct cuts *, const uint32_t *, uint32_t *, size_t);
};

size_t available(struct engine list[3]);

#endif
