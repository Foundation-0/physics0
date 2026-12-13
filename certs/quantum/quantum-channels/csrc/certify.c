/*
 * Standalone C11 checker for square channels. Feed stdin a record count
 * (1..100), then for each record give n (2 or 3), k (1..16), s (1..100),
 * followed in order by
 *
 *   k matrices s K_m of size n by n
 *   s^2 J of size n^2 by n^2, with the output index fastest
 *   s V of size nk by n, with the environment index fastest.
 *
 * All tokens are whitespace-separated signed decimal integers. Each matrix
 * is in row-major order, one real and imaginary pair per entry. Components
 * must fit in [-s,s] for K and V and [-s^2,s^2] for J. This checker proves
 * complete positivity directly by the Kraus Gram identity. It requires no
 * factorization from the producer. Exit 0 means every record passed, exit 1
 * indicates bad input or a failed identity.
 *
 * Multiplications of entries only involve K and V. Either component of a
 * product has magnitude <= 2*100^2. At most 3*16 products contribute to a
 * sum, so 960000 bounds each intermediate component. A Choi partial trace
 * is bounded by 3*100^2. All entry arithmetic is signed 64-bit.
 */
#include <ctype.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>

enum { MAX_N = 3, MAX_K = 16, MAX_J = MAX_N * MAX_N };

typedef struct {
    int64_t re, im;
} Gaussian;

static int nonspace(void)
{
    int c;
    do {
        c = getchar();
    } while (c != EOF && isspace(c));
    return c;
}

static bool integer(int bound, int *out)
{
    int c = nonspace();
    bool negative = c == '-';
    if (negative || c == '+')
        c = getchar();
    if (c < '0' || c > '9')
        return false;

    int64_t magnitude = 0;
    do {
        /* Before this step magnitude <= bound <= 10000. */
        magnitude = 10 * magnitude + (c - '0');
        if (magnitude > bound)
            return false;
        c = getchar();
    } while (c >= '0' && c <= '9');
    if (c != EOF && !isspace(c))
        return false;
    *out = negative ? -(int)magnitude : (int)magnitude;
    return true;
}

static bool read_row(Gaussian *row, int width, int bound)
{
    for (int i = 0; i < width; ++i) {
        int re, im;
        if (!integer(bound, &re) || !integer(bound, &im))
            return false;
        row[i] = (Gaussian){re, im};
    }
    return true;
}

static bool equal(Gaussian x, Gaussian y)
{
    return x.re == y.re && x.im == y.im;
}

static Gaussian add(Gaussian x, Gaussian y)
{
    return (Gaussian){x.re + y.re, x.im + y.im};
}

/* x times the conjugate of y */
static Gaussian outer(Gaussian x, Gaussian y)
{
    return (Gaussian){x.re * y.re + x.im * y.im,
                      x.im * y.re - x.re * y.im};
}

static const char *check_record(void)
{
    Gaussian K[MAX_K][MAX_N][MAX_N], J[MAX_J][MAX_J], V[MAX_N * MAX_K][MAX_N];
    int n, k, s;
    if (!integer(MAX_N, &n) || n < 2 || !integer(MAX_K, &k) || k < 1 ||
        !integer(100, &s) || s < 1)
        return "invalid channel dimensions or scale";

    for (int m = 0; m < k; ++m)
        for (int b = 0; b < n; ++b)
            if (!read_row(K[m][b], n, s))
                return "invalid Kraus entry";
    for (int r = 0; r < n * n; ++r)
        if (!read_row(J[r], n * n, s * s))
            return "invalid Choi entry";
    for (int r = 0; r < n * k; ++r) {
        if (!read_row(V[r], n, s))
            return "invalid dilation entry";
        for (int i = 0; i < n; ++i)
            if (!equal(V[r][i], K[r % k][r / k][i]))
                return "dilation disagrees with Kraus operators";
    }

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            Gaussian identity = {i == j ? s * s : 0, 0};
            Gaussian tp = {0, 0}, iso = {0, 0}, trace = {0, 0};
            for (int m = 0; m < k; ++m)
                for (int b = 0; b < n; ++b)
                    tp = add(tp, outer(K[m][b][j], K[m][b][i]));
            for (int r = 0; r < n * k; ++r)
                iso = add(iso, outer(V[r][j], V[r][i]));
            for (int b = 0; b < n; ++b)
                trace = add(trace, J[i * n + b][j * n + b]);

            if (!equal(tp, identity))
                return "Kraus operators violate trace preservation";
            if (!equal(iso, identity))
                return "dilation is not an isometry";
            if (!equal(trace, identity))
                return "incorrect Choi partial trace";

            /* Compare every output entry for the input matrix unit E_ij. */
            for (int b = 0; b < n; ++b) {
                for (int c = 0; c < n; ++c) {
                    Gaussian gram = {0, 0}, reduced = {0, 0};
                    for (int m = 0; m < k; ++m) {
                        gram = add(gram, outer(K[m][b][i], K[m][c][j]));
                        reduced = add(reduced, outer(V[b * k + m][i], V[c * k + m][j]));
                    }
                    if (!equal(J[i * n + b][j * n + c], gram))
                        return "incorrect Choi Gram matrix";
                    if (!equal(gram, reduced))
                        return "incorrect reduced channel action";
                }
            }
        }
    }
    return NULL;
}

int main(void)
{
    int count;
    if (!integer(100, &count) || count < 1) {
        fputs("invalid record count\n", stderr);
        return 1;
    }
    for (int i = 1; i <= count; ++i) {
        const char *error = check_record();
        if (error != NULL) {
            fprintf(stderr, "record %d failed (%s)\n", i, error);
            return 1;
        }
    }
    if (nonspace() != EOF || ferror(stdin)) {
        fputs("extra input or read error\n", stderr);
        return 1;
    }
    return 0;
}
