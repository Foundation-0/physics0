#ifndef ENGINE_H
#define ENGINE_H

#include <stddef.h>
#include <stdint.h>

enum { BLOCK = 1024, PITCH = BLOCK + 8, MAX_BACKENDS = 3 };

/* a/b and c/d serve both as speeds and as half-rapidity parameters.
   The generator supplies four claims, the boost scale and energy,
   composition numerator and outgoing photon denominator. */
typedef struct {
    int64_t a[PITCH], b[PITCH], c[PITCH], d[PITCH];
    int64_t energy[PITCH], x[PITCH], y[PITCH], z[PITCH];
    int64_t boost_scale[PITCH], boosted[PITCH], composed[PITCH];
    int64_t mass[PITCH], omega[PITCH];
    int64_t cosine[PITCH], sine[PITCH], scale[PITCH], denom[PITCH];
} Input;

/* Compare actual witnesses alongside zero residuals. */
enum Column {
    BOOSTED_X, MINKOWSKI, DENOMINATOR, GAP, DOPPLER_PRODUCT,
    SCATTERED_ENERGY, MANDELSTAM_S, MANDELSTAM_T, MANDELSTAM_U,
    R_GAMMA, R_ENERGY, R_NORM, R_COMPOSITION, R_CLOSURE, R_DOPPLER,
    R_CIRCLE, R_SHIFT, R_RECOIL, R_MANDELSTAM, COLUMNS
};

typedef struct {
    int64_t v[COLUMNS][PITCH];
} Output;

typedef void (*Kernel)(const Input *, Output *, size_t);
typedef struct {
    const char *name;
    Kernel run;
} Backend;

/* Return supported implementations in preference order, best last. */
size_t discover(Backend available[MAX_BACKENDS]);

#endif
