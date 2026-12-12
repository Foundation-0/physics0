#include "verify.h"

/* Independent of the update code. Test integer equations after clearing
 * denominators. Even extreme int32 samples fit in every int64 expression. */
int verify_step(size_t nx, size_t ny,
                const int32_t *x0, const int32_t *y0, const int32_t *e0,
                const int32_t *x1, const int32_t *y1, const int32_t *e1,
                const int64_t *div)
{
    if (!nx || !ny || nx > SIZE_MAX / sizeof(*div) / ny ||
        !x0 || !y0 || !e0 || !x1 || !y1 || !e1 || !div)
        return 1;

    for (size_t k = 0; k < nx * ny; ++k) {
        size_t i = k % nx, j = k / nx;
        size_t right = j * nx + (i + 1) % nx;
        size_t left = j * nx + (i + nx - 1) % nx;
        size_t up = (j + 1) % ny * nx + i;
        size_t down = (j + ny - 1) % ny * nx + i;
        int64_t dx = (int64_t)x1[k] - x0[k];
        int64_t dy = (int64_t)y1[k] - y0[k];
        int64_t de = (int64_t)e1[k] - e0[k];
        if (2 * dx + e0[up] != e0[k] || 2 * dy + e0[k] != e0[right] ||
            2 * de + y1[left] + x1[k] != (int64_t)y1[k] + x1[down])
            return 2;
        if ((int64_t)x0[right] + y0[up] - x0[k] - y0[k] != div[k] ||
            (int64_t)x1[right] + y1[up] - x1[k] - y1[k] != div[k])
            return 2;
    }
    return 0;
}
