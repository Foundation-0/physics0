#ifndef ENGINE_H
#define ENGINE_H

#include <stdint.h>
#include <stddef.h>

enum { SIDE = 64, WAVES = 65536 };
/* Leave space for a periodic halo. Offset each active row by one
 * 64-byte cache line so the center lanes share the same alignment. */
enum { FIRST = 8, PITCH = SIDE + 2*FIRST, CELLS = (SIDE + 2) * PITCH };
enum { PP, PX, XP, AVG, FORMS };
enum { MASS, ENERGY, ENSTROPHY, MOMENTS };

static inline int row_start(int y)
{
    return y*PITCH + FIRST;
}
typedef int64_t Field[CELLS];
typedef struct {
    int height, width;
    _Alignas(64) Field psi;
} Grid;
typedef struct {
    _Alignas(64) Field zeta, jac[FORMS];
    int64_t sum[MOMENTS];
} Output;

typedef struct {
    _Alignas(64) int64_t x[WAVES], y[WAVES], b[WAVES], g[WAVES], l[WAVES];
} Waves;
typedef struct {
    _Alignas(64) int64_t wn[WAVES], wd[WAVES], gn[WAVES], gd[WAVES], sign[WAVES];
} Dispersion;

typedef struct {
    const char *name;
    void (*grid)(const Grid *, Output *);
    void (*waves)(size_t, const Waves *, Dispersion *);
} Engine;

void wrap(Field f, int h, int w);
size_t engines(Engine list[3]);

#endif
