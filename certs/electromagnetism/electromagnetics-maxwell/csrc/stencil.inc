/* Instantiate once per path. Each pass runs to completion before the next.
 * Only interior columns use packed loads. The last or first column wraps. */
static TARGET int PATH(run)(size_t nx, size_t count, size_t steps,
                            int32_t *restrict hx, int32_t *restrict hy,
                            int32_t *restrict ez)
{
    for (size_t t = 0; t < steps; ++t) {
        int failed = 0;
#ifdef VEC
        VEC flags = ZERO();
#endif
        for (size_t row = 0; row < count; row += nx) {
            size_t above = row + nx == count ? 0 : row + nx;
            size_t x = 0;
#ifdef VEC
            for (; x + LANES < nx; x += LANES) {
                size_t k = row + x;
                VEC e = PATH(read)(ez + k);
                VEC a = PATH(read)(hx + k);
                VEC b = PATH(read)(hy + k);
                flags |= PATH(half)(hx + k, a + a + e - PATH(read)(ez + above + x));
                flags |= PATH(half)(hy + k, b + b + PATH(read)(ez + k + 1) - e);
            }
#endif
            for (; x < nx; ++x) {
                size_t k = row + x;
                size_t right = x + 1 == nx ? row : k + 1;
                failed |= store_half(hx + k, 2LL * hx[k] + ez[k] - ez[above + x]);
                failed |= store_half(hy + k, 2LL * hy[k] + ez[right] - ez[k]);
            }
        }
        for (size_t row = 0; row < count; row += nx) {
            size_t below = row == 0 ? count - nx : row - nx;
            failed |= store_half(ez + row, 2LL * ez[row] + hy[row] - hy[row + nx - 1]
                                 - hx[row] + hx[below]);
            size_t x = 1;
#ifdef VEC
            for (; x + LANES <= nx; x += LANES) {
                size_t k = row + x;
                VEC e = PATH(read)(ez + k);
                VEC dx = PATH(read)(hy + k) - PATH(read)(hy + k - 1);
                VEC dy = PATH(read)(hx + k) - PATH(read)(hx + below + x);
                flags |= PATH(half)(ez + k, e + e + dx - dy);
            }
#endif
            for (; x < nx; ++x) {
                size_t k = row + x;
                failed |= store_half(ez + k, 2LL * ez[k] + hy[k] - hy[k - 1]
                                     - hx[k] + hx[below + x]);
            }
        }
#ifdef VEC
        failed |= PATH(invalid)(flags);
#endif
        if (failed)
            return YEE_NUMERIC;
    }
    return YEE_OK;
}

static TARGET int PATH(div)(size_t nx, size_t count, const int32_t *hx,
                            const int32_t *hy, int64_t *restrict out)
{
    for (size_t row = 0; row < count; row += nx) {
        size_t above = row + nx == count ? 0 : row + nx;
        size_t x = 0;
#ifdef VEC
        for (; x + LANES < nx; x += LANES) {
            size_t k = row + x;
            VEC dx = PATH(read)(hx + k + 1) - PATH(read)(hx + k);
            VEC dy = PATH(read)(hy + above + x) - PATH(read)(hy + k);
            PATH(write)(out + k, dx + dy);
        }
#endif
        for (; x < nx; ++x) {
            size_t k = row + x;
            size_t right = x + 1 == nx ? row : k + 1;
            out[k] = (int64_t)hx[right] - hx[k] + hy[above + x] - hy[k];
        }
    }
    return YEE_OK;
}

#undef VEC
#undef ZERO
#undef LANES
#undef TARGET
#undef PATH
