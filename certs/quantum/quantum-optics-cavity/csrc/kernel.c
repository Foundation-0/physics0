#include "kernel.h"

#include <limits.h>

#if (defined(__i386__) || defined(__x86_64__)) && (defined(__GNUC__) || defined(__clang__))
#define QO_X86 1
#include <immintrin.h>
#else
#define QO_X86 0
#endif

int qo_supported(int isa)
{
    switch (isa) {
    case QO_AUTO:
    case QO_SCALAR:
        return 1;
#if QO_X86
    case QO_AVX2:
        return __builtin_cpu_supports("avx2") != 0;
    case QO_AVX512F:
        return __builtin_cpu_supports("avx512f") != 0;
#endif
    default:
        return 0;
    }
}

int qo_dispatch(void)
{
    if (qo_supported(QO_AVX512F))
        return QO_AVX512F;
    if (qo_supported(QO_AVX2))
        return QO_AVX2;
    return QO_SCALAR;
}

/* If y is null, only rescale the idle modes in x by m->a. */
typedef void (*transform)(int64_t *, int64_t *, size_t, const qo_abcd *, int);

static void scalar(int64_t *restrict x, int64_t *restrict y, size_t n,
                   const qo_abcd *m, int narrow)
{
    (void)narrow;
    if (!y) {
        for (size_t i = 0; i < n; ++i)
            x[i] *= m->a;
        return;
    }
    for (size_t i = 0; i < n; ++i) {
        const int64_t u = x[i], v = y[i];
        x[i] = m->a * u + m->b * v;
        y[i] = m->c * u + m->d * v;
    }
}

#if QO_X86
/*
 * Each signed lane u = low + high * 2^32 has a signed low word.
 * Adding 2^31 before extracting high compensates for the sign of low.
 * In a wide dot product only the low 32 bits of the high-word sum matter.
 * The range proof below guarantees that the final signed value is exact.
 * Both vector widths need only signed 32 x 32 -> 64 multiplies.
 */
#define DEFINE_VECTOR(NAME, ISA, V, OP, LOAD, STORE, SET64)                     \
__attribute__((target(ISA)))                                                    \
static void NAME(int64_t *restrict x, int64_t *restrict y, size_t n,            \
                 const qo_abcd *m, int narrow)                                  \
{                                                                               \
    const size_t lanes = sizeof(V) / sizeof(int64_t);                           \
    const V a = OP(set1_epi32)(m->a), b = OP(set1_epi32)(m->b);                 \
    const V c = OP(set1_epi32)(m->c), d = OP(set1_epi32)(m->d);                 \
    const V bias = SET64(INT64_C(1) << 31);                                     \
    size_t i = 0;                                                               \
    for (; i + lanes <= n; i += lanes) {                                        \
        const V u = LOAD((void *)(x + i));                                      \
        V s = OP(mul_epi32)(u, a);                                              \
        if (y) {                                                                \
            const V v = LOAD((void *)(y + i));                                  \
            s = OP(add_epi64)(s, OP(mul_epi32)(v, b));                          \
            V t = OP(add_epi64)(OP(mul_epi32)(u, c), OP(mul_epi32)(v, d));      \
            if (!narrow) {                                                      \
                const V h = OP(srli_epi64)(OP(add_epi64)(u, bias), 32);         \
                const V k = OP(srli_epi64)(OP(add_epi64)(v, bias), 32);         \
                const V sh = OP(add_epi64)(OP(mul_epi32)(h, a),                 \
                                           OP(mul_epi32)(k, b));                \
                const V th = OP(add_epi64)(OP(mul_epi32)(h, c),                 \
                                           OP(mul_epi32)(k, d));                \
                s = OP(add_epi64)(s, OP(slli_epi64)(sh, 32));                   \
                t = OP(add_epi64)(t, OP(slli_epi64)(th, 32));                   \
            }                                                                   \
            STORE((void *)(y + i), t);                                          \
        } else if (!narrow) {                                                   \
            const V h = OP(srli_epi64)(OP(add_epi64)(u, bias), 32);             \
            s = OP(add_epi64)(s, OP(slli_epi64)(OP(mul_epi32)(h, a), 32));      \
        }                                                                       \
        STORE((void *)(x + i), s);                                              \
    }                                                                           \
    scalar(x + i, y ? y + i : NULL, n - i, m, narrow);                          \
}

#define OP256(x) _mm256_##x
#define OP512(x) _mm512_##x
DEFINE_VECTOR(avx2, "avx2", __m256i, OP256, _mm256_loadu_si256, _mm256_storeu_si256,
              _mm256_set1_epi64x)
DEFINE_VECTOR(avx512f, "avx512f", __m512i, OP512, _mm512_loadu_si512, _mm512_storeu_si512,
              _mm512_set1_epi64)
#endif

static transform select_kernel(int isa)
{
    if (!qo_supported(isa))
        return NULL;
#if QO_X86
    if (isa == QO_AUTO)
        isa = qo_dispatch();
    if (isa == QO_AVX512F)
        return avx512f;
    if (isa == QO_AVX2)
        return avx2;
#endif
    return scalar;
}

static uint64_t magnitude(int64_t x)
{
    return x < 0 ? 0 - (uint64_t)x : (uint64_t)x;
}

typedef struct {
    uint64_t bound;
    int64_t scale;
    size_t narrow_steps;
} proof;

static int start(proof *p, const int64_t *data, size_t modes, size_t batch,
                 size_t depth, const int64_t *scale)
{
    if (!data || !scale || modes < 2 || batch == 0 ||
        modes > PTRDIFF_MAX / sizeof(*data) / batch || depth > QO_MAX_DEPTH)
        return QO_INVALID;
    *p = (proof){0, 1, 0};
    for (size_t i = 0; i < modes * batch; ++i) {
        const uint64_t a = magnitude(data[i]);
        if (a > p->bound)
            p->bound = a;
    }
    return p->bound > INT64_MAX ? QO_OVERFLOW : QO_OK;
}

/* The induced infinity norm bounds both products and their sum.
 * All factors are at least one, so narrow steps form a prefix. */
static int advance(proof *p, uint64_t norm, int32_t den)
{
    if (p->bound > INT64_MAX / norm || p->scale > INT64_MAX / den)
        return QO_OVERFLOW;
    p->narrow_steps += p->bound <= INT32_MAX;
    p->bound *= norm;
    p->scale *= den;
    return QO_OK;
}

int qo_mesh(int isa, int64_t *data, size_t modes, size_t batch,
            const qo_layer *layers, size_t depth,
            const qo_pair *pairs, size_t count, int64_t *scale)
{
    transform run = select_kernel(isa);
    if (!run)
        return QO_UNSUPPORTED;
    if ((depth && !layers) || (count && !pairs) || count > PTRDIFF_MAX / sizeof(*pairs))
        return QO_INVALID;
    proof p;
    int status = start(&p, data, modes, batch, depth, scale);
    if (status)
        return status;
    size_t index = 0;
    for (size_t i = 0; i < depth; ++i) {
        const qo_layer layer = layers[i];
        if (layer.first < 0 || (size_t)layer.first >= modes || layer.count <= 0 ||
            (size_t)layer.count > (modes - (size_t)layer.first) / 2 ||
            (size_t)layer.count > count - index || layer.den <= 0)
            return QO_INVALID;
        const uint64_t den = (uint64_t)layer.den;
        uint64_t norm = den;
        for (int32_t j = 0; j < layer.count; ++j) {
            const qo_pair r = pairs[index++];
            const uint64_t a = magnitude(r.p), b = magnitude(r.q);
            if (a * a + b * b != den * den)
                return QO_INVALID;
            if (a + b > norm)
                norm = a + b;
        }
        status = advance(&p, norm, layer.den);
        if (status)
            return status;
    }
    if (index != count)
        return QO_INVALID;

    index = 0;
    for (size_t i = 0; i < depth; ++i) {
        const qo_layer layer = layers[i];
        const int narrow = i < p.narrow_steps;
        const qo_abcd idle = {layer.den, 0, 0, layer.den, layer.den};
        size_t offset = (size_t)layer.first * batch;
        if (offset && layer.den != 1)
            run(data, NULL, offset, &idle, narrow);
        for (int32_t j = 0; j < layer.count; ++j) {
            const qo_pair r = pairs[index++];
            const qo_abcd bs = {r.p, r.q, -r.q, r.p, layer.den};
            run(data + offset, data + offset + batch, batch, &bs, narrow);
            offset += 2 * batch;
        }
        if (offset < modes * batch && layer.den != 1)
            run(data + offset, NULL, modes * batch - offset, &idle, narrow);
    }
    *scale = p.scale;
    return QO_OK;
}

int qo_cavity(int isa, int64_t *data, size_t batch,
              const qo_abcd *m, size_t trips, int64_t *scale)
{
    transform run = select_kernel(isa);
    if (!run)
        return QO_UNSUPPORTED;
    /* A difference of two signed 32-bit products fits signed 64 bits. */
    if (!m || m->den <= 0 || (int64_t)m->a * m->d - (int64_t)m->b * m->c !=
        (int64_t)m->den * m->den)
        return QO_INVALID;
    proof p;
    int status = start(&p, data, 2, batch, trips, scale);
    if (status)
        return status;
    const uint64_t top = magnitude(m->a) + magnitude(m->b);
    const uint64_t bottom = magnitude(m->c) + magnitude(m->d);
    for (size_t i = 0; i < trips; ++i) {
        status = advance(&p, top > bottom ? top : bottom, m->den);
        if (status)
            return status;
    }
    for (size_t i = 0; i < trips; ++i)
        run(data, data + batch, batch, m, i < p.narrow_steps);
    *scale = p.scale;
    return QO_OK;
}
