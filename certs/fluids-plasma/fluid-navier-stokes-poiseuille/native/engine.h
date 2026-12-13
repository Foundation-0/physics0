#ifndef FLUID_ENGINE_H
#define FLUID_ENGINE_H

#include <stdint.h>

/* Each lane represents a separate periodic grid or a separate profile. */
enum { NX = 8, NY = 6, N = 16, CAP = 64, MAX_ENGINES = 3 };
typedef int64_t Batch[CAP];
typedef Batch Field[NY][NX];

typedef struct {
    Batch sx, sy;
    Field u, v, p;
} Grid;

typedef struct {
    Field div, curl, adjoint;
} GridResult;

typedef struct {
    Batch u[N + 1], conductivity[N], source[N];
} Profile;

typedef struct {
    Batch flux[N], momentum[N], loss[N], work[N];
} ProfileResult;

typedef struct {
    const char *name;
    void (*mac)(const Grid *, GridResult *, int);
    void (*flow)(const Profile *, ProfileResult *, int);
} Engine;

int available_engines(Engine engines[MAX_ENGINES]);

#endif
