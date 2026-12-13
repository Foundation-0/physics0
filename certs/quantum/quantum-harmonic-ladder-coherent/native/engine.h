#ifndef LADDER_ENGINE_H
#define LADDER_ENGINE_H

#include <stddef.h>
#include <stdint.h>

/* Private interface for the bounded grids in verify.c. Unused input slots
   are zero, so a short last pack can be evaluated without a masked load. */
enum { CAPACITY = 1024, MAX_ENGINES = 3 };
_Static_assert(CAPACITY % 8 == 0, "complete final vector required");

struct grid {
    int degree;
    size_t count;
    int64_t p[CAPACITY], q[CAPACITY];
};

struct result {
    /* Hermite: homogeneous value and its first two p derivatives
       Trace:   sum, top diagonal, interior error mask
       Squeeze: difference of squares, 4 p² q², square of sum */
    int64_t x[CAPACITY], y[CAPACITY], z[CAPACITY];
};

enum task { HERMITE, TRACE, SQUEEZE, TASKS };
typedef void (*kernel)(const struct grid *, struct result *);

struct engine {
    const char *name;
    kernel run[TASKS];
};

/* Return all usable engines in dispatch order, preferred last. */
size_t available(struct engine engines[MAX_ENGINES]);

#endif
