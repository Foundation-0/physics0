#ifndef THERMOCERT_RELATIONS_H
#define THERMOCERT_RELATIONS_H

#include <stddef.h>
#include <string.h>

#include "rational.h"

/*
 * Independent balance checks after the wire format and field sets have
 * been checked. Input names start with "in.", output names with "out.".
 * All strings must be NUL-terminated. Invalid or excessive arithmetic
 * fails closed. A correct instability witness counts as valid evidence.
 */
int tc_relations(const char *kind, size_t count,
                 const char *const *names, const char *const *values);

typedef struct {
    const char *kind;
    size_t count;
    const char *const *names;
    const char *const *values;
} record;

const char *field(const record *r, const char *name);
int check_cycles(const record *r);
int check_stability(const record *r);

#define IN(name) qparse(field(r, "in." #name))
#define OUT(name) qparse(field(r, "out." #name))
#define STATUS(name) (strcmp(field(r, "out.status"), #name) == 0)
#define IS(name) (strcmp(r->kind, #name) == 0)
#define REQUIRE(expr) do { if (!(expr)) return 0; } while (0)
#define EQ(a,b) (qcmp((a), (b)) == 0)
#define GT(a,b) (qcmp((a), (b)) == 1)
#define LT(a,b) (qcmp((a), (b)) == -1)
#endif
