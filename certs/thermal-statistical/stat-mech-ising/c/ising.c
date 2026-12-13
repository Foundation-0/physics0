#include "exact.h"
#include <string.h>

enum { MAX_ROW = 16, MAX_DEG = 32, MAX_SITES = 16 };
typedef struct { I c[MAX_DEG + 1]; } Poly;
typedef struct {
    int degree;
    Poly p[MAX_ROW][MAX_ROW];
} Matrix;

static void put_coeff(const Poly *p, int n) {
    for (int k = 0; k <= n; ++k) {
        put_str(k ? "," : " ");
        put_int(p->c[k]);
    }
}

static int spin(int bits, int v) { return (bits >> v) & 1; }

static void transfer(Matrix *t, int width) {
    memset(t, 0, sizeof *t);
    int rows = 1 << width;
    put_str("TM "); put_int(width);
    for (int a = 0; a < rows; ++a)
        for (int b = 0; b < rows; ++b) {
            int d = 0;
            for (int j = 0; j < width; ++j) {
                d += spin(a, j) != spin(a, (j + 1) % width);
                d += spin(a, j) != spin(b, j);
            }
            if (d > t->degree) t->degree = d;
            t->p[a][b].c[d] = 1;
            put_str(a || b ? "," : " ");
            put_int(d);
        }
    end_record();
}

/* Polynomial matrix product with no truncation. Output must be disjoint. */
static void product(Matrix *out, const Matrix *a, const Matrix *b, int n) {
    require(out != a && out != b && n <= MAX_ROW, "matrix bounds");
    memset(out, 0, sizeof *out);
    out->degree = a->degree + b->degree;
    require(out->degree <= MAX_DEG, "convolution degree");
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k)
                for (int x = 0; x <= a->degree; ++x) {
                    I left = a->p[i][k].c[x];
                    if (!left) continue;
                    for (int y = 0; y <= b->degree; ++y) {
                        I right = b->p[k][j].c[y];
                        if (!right) continue;
                        I *p = &out->p[i][j].c[x+y];
                        *p = add(*p, mul(left, right));
                    }
                }
}

static Poly trace(const Matrix *t, int rows, int height) {
    Matrix base = *t, result = {0}, tmp;
    for (int j = 0; j < rows; ++j) result.p[j][j].c[0] = 1;
    for (int r = height; r; r >>= 1) {
        if (r & 1) {
            product(&tmp, &result, &base, rows);
            result = tmp;
        }
        if (r > 1) {
            product(&tmp, &base, &base, rows);
            base = tmp;
        }
    }
    Poly z = {0};
    for (int j = 0; j < rows; ++j)
        for (int k = 0; k <= result.degree; ++k)
            z.c[k] = add(z.c[k], result.p[j][j].c[k]);
    return z;
}

/* Multiply n linear factors, r of which have negative slope. */
static Poly modes(int n, int r) {
    Poly out = {{1}};
    for (int j = 0; j < n; ++j)
        for (int k = j+1; k > 0; --k)
            out.c[k] = j < r ? sub(out.c[k], out.c[k-1]) : add(out.c[k], out.c[k-1]);
    return out;
}

static void chain(const Matrix *t) {
    Matrix a = *t, tmp;
    Poly gap = {0};
    put_str("CHAIN");
    for (int r = 1; r <= MAX_SITES; ++r) {
        Poly plus = modes(r, 0), minus = modes(r, r);
        for (int d = 0; d <= r; ++d) {
            for (int j = 0; j < 2; ++j) {
                I u = a.p[j][j].c[d], v = a.p[j][1-j].c[d];
                require(add(u, v) == plus.c[d] && sub(u, v) == minus.c[d],
                        "chain eigenmodes");
            }
            if (r == 2) gap.c[d] = sub(plus.c[d], minus.c[d]);
        }
        if (r == 1 || r == MAX_SITES) {
            put_coeff(&plus, r);
            put_coeff(&minus, r);
        }
        if (r == 2) {
            require(!gap.c[0] && gap.c[1] == 4 && !gap.c[2], "spectral gap");
            put_coeff(&gap, 2);
        }
        if (r < MAX_SITES) {
            product(&tmp, &a, t, 2);
            a = tmp;
        }
    }
    end_record();
}

static void lattice(const Matrix *t, int width, int height) {
    int n = width * height, m = width == 1 ? n : 2*n;
    require(n <= MAX_SITES && m <= MAX_DEG, "lattice dimensions");
    Poly z = {0}, corr[MAX_SITES] = {0};
    for (int bits = 0; bits < (1 << n); ++bits) {
        int cut = 0;
        for (int i = 0; i < n; ++i) {
            int left = i % width ? i-1 : i+width-1;
            int above = (i+n-width) % n;
            cut += spin(bits, i) ^ spin(bits, left);
            cut += spin(bits, i) ^ spin(bits, above);
        }
        z.c[cut] = add(z.c[cut], 1);
        if (width == 1)
            for (int r = 1; r < n; ++r)
                corr[r].c[cut] = add(corr[r].c[cut], spin(bits, 0) == spin(bits, r) ? 1 : -1);
    }
    Poly traced = trace(t, 1 << width, height);
    I sum = 0;
    for (int k = 0; k <= MAX_DEG; ++k) {
        require(z.c[k] == traced.c[k], "transfer trace");
        sum = add(sum, z.c[k]);
    }
    require(z.c[0] == 2 && sum == power(2, n), "degeneracy or spin count");
    if (width > 1) {
        put_str("TORUS "); put_int(width); put_str(" "); put_int(height);
        put_coeff(&z, m);
    } else {
        put_str("RING "); put_int(n);
        put_coeff(&z, n);
        for (int r = 0; r < n; ++r) {
            Poly u = modes(n, r), v = modes(n, n-r);
            const Poly *expected = r ? &corr[r] : &z;
            for (int d = 0; d <= n; ++d)
                require(add(u.c[d], v.c[d]) == expected->c[d], "ring closed form");
            if (r) put_coeff(expected, n);
        }
    }
    end_record();
}

void ising_records(void) {
    static Matrix t[5];
    for (int w = 1; w <= 4; ++w) transfer(&t[w], w);
    chain(&t[1]);
    for (int n = 3; n <= 16; ++n) lattice(&t[1], 1, n);
    for (int w = 2; w <= 4; ++w)
        for (int h = w; h <= 4; ++h) lattice(&t[w], w, h);
}
