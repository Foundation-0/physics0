/* Graph edges are indexed two-bit endpoint masks, including parallel bonds. */
#include "exact.h"
#include <string.h>

enum { MAX_BONDS = 18, COEFFS = MAX_BONDS + 1 };

typedef struct {
    int n, m;
    unsigned ends[MAX_BONDS];
} Graph;

static unsigned bit(int i) { return 1u << i; }

static int size_of(unsigned mask) {
    int count = 0;
    for (; mask; mask &= mask - 1) ++count;
    return count;
}

static void connect(Graph *g, int x, int y) {
    require(0 <= x && x < g->n && 0 <= y && y < g->n && x != y, "edge indices");
    require(g->m < MAX_BONDS, "graph size");
    g->ends[g->m++] = bit(x) | bit(y);
}

static void vector(const I *values, int len) {
    for (int i = 0; i < len; ++i) {
        put_str(i ? "," : " ");
        put_int(values[i]);
    }
}

static void header(const char *type, const char *name, const Graph *g) {
    put_str(type);
    put_str(name);
    put_str(" ");
    put_int(g->n);
    put_str(" ");
    put_int(g->m);
}

static unsigned cut(const Graph *g, unsigned spins) {
    unsigned mask = 0;
    for (int j = 0; j < g->m; ++j) {
        unsigned inside = g->ends[j] & spins;
        if (inside && inside != g->ends[j]) mask |= bit(j);
    }
    return mask;
}

/* Multiply an ascending coefficient vector by (1 + sign*x). */
static void linear(I *p, int degree, int sign) {
    for (int j = degree + 1; j > 0; --j)
        p[j] = add(p[j], mul(sign, p[j - 1]));
}

static void kw(const char *name, const Graph *g, const Graph *dual,
               unsigned seam_x, unsigned seam_y) {
    int n = g->n, m = g->m, f = dual->n;
    int sectors = (seam_x || seam_y) ? 4 : 1;
    require(m == dual->m && n - m + f == (sectors == 1 ? 2 : 0), "Euler formula");
    require((seam_x | seam_y) < bit(m), "torus seams");
    I even[COEFFS] = {0}, spins[COEFFS] = {0}, wall[4][COEFFS] = {{0}};
    static unsigned char copies[1u << MAX_BONDS];
    memset(copies, 0, bit(m));
    for (unsigned s = 0; s < bit(n); ++s) {
        int j = size_of(cut(g, s));
        spins[j] = add(spins[j], 1);
    }
    for (unsigned s = 0; s < bit(f); ++s) {
        unsigned ordinary = cut(dual, s);
        for (int t = 0; t < sectors; ++t) {
            unsigned mask = ordinary ^ (t & 1 ? seam_x : 0) ^ (t & 2 ? seam_y : 0);
            require(copies[mask] < 2, "repeated domain wall");
            ++copies[mask];
            int j = size_of(mask);
            wall[t][j] = add(wall[t][j], 1);
        }
    }

    /* XOR the endpoints of each subset. Empty boundary means even degree. */
    I cycles = 0;
    for (unsigned subset = 0; subset < bit(m); ++subset) {
        unsigned boundary = 0;
        for (int j = 0; j < m; ++j)
            if (subset & bit(j)) boundary ^= g->ends[j];
        bool is_even = boundary == 0;
        require(copies[subset] == (is_even ? 2 : 0), "dual subset coverage");
        if (is_even) {
            int k = size_of(subset);
            even[k] = add(even[k], 1);
            cycles = add(cycles, 1);
        }
    }
    require(cycles == power(2, m - n + 1), "cycle rank");
    I high[COEFFS] = {0};
    for (int k = 0; k <= m; ++k) {
        I sum = 0;
        for (int t = 0; t < sectors; ++t) sum = add(sum, wall[t][k]);
        require(sum == mul(2, even[k]), "domain-wall multiplicity");
        I p[COEFFS] = {even[k]};
        for (int j = 0; j < m; ++j) linear(p, j, j < k ? -1 : 1);
        for (int j = 0; j <= m; ++j) high[j] = add(high[j], p[j]);
    }
    for (int j = 0; j <= m; ++j)
        require(mul(power(2, n), high[j]) == mul(power(2, m), spins[j]),
                "high-temperature expansion");

    header("KW ", name, g);
    put_str(" ");
    put_int(f);
    vector(even, m + 1);
    vector(spins, m + 1);
    for (int t = 0; t < sectors; ++t) vector(wall[t], m + 1);
    end_record();
}

static void surfaces(void) {
    /* Two square caps joined by four sides. Label the caps 4 and 5. */
    Graph cube = {.n = 8}, oct = {.n = 6};
    for (int i = 0; i < 4; ++i) {
        int j = (i + 1) % 4;
        connect(&cube, i, j);
        connect(&oct, 4, i);
        connect(&cube, 4 + i, 4 + j);
        connect(&oct, 5, i);
        connect(&cube, i, i + 4);
        connect(&oct, (i + 3) % 4, i);
    }
    kw("cube", &cube, &oct, 0, 0);
    kw("octahedron", &oct, &cube, 0, 0);

    Graph tet = {.n = 4}, opposite = {.n = 4};
    for (int i = 0; i < 3; ++i) {
        int j = (i + 1) % 3;
        connect(&tet, i, j);
        connect(&opposite, i, 3);
        connect(&tet, i, 3);
        connect(&opposite, i, (i + 2) % 3);
    }
    kw("tetrahedron", &tet, &opposite, 0, 0);

    Graph wheel = {.n = 5}, fan = {.n = 5};
    for (int i = 0; i < 4; ++i) {
        int j = (i + 1) % 4;
        connect(&wheel, 4, j);
        connect(&fan, i, j);
        connect(&wheel, i, j);
        connect(&fan, 4, i);
    }
    kw("wheel4", &wheel, &fan, 0, 0);

    for (int l = 2; l <= 3; ++l) {
        Graph lattice = {.n = l*l}, plaquettes = {.n = l*l};
        unsigned h = 0, v = 0;
        /* Each site is the bottom-right corner of the like-indexed face. */
        for (int site = 0; site < l*l; ++site) {
            int right = site % l == l - 1 ? site + 1 - l : site + 1;
            int below = (site + l) % (l*l);
            int diagonal = (right + l) % (l*l);
            if (site / l == l - 1) h |= bit(lattice.m);
            connect(&lattice, site, right);
            connect(&plaquettes, right, diagonal);
            if (site % l == l - 1) v |= bit(lattice.m);
            connect(&lattice, site, below);
            connect(&plaquettes, below, diagonal);
        }
        kw(l == 2 ? "torus2" : "torus3", &lattice, &plaquettes, h, v);
    }
}

/* Evaluate the fixed point and its inverse as a + b*sqrt(2). */
typedef struct { I a, b; } Root;

static Root product(Root x, Root y) {
    return (Root){add(mul(x.a, y.a), mul(2, mul(x.b, y.b))),
                  add(mul(x.a, y.b), mul(x.b, y.a))};
}

static Root affine(I scale, Root x, I shift) {
    return (Root){add(mul(scale, x.a), shift), mul(scale, x.b)};
}

static void fixed(void) {
    Root u = {-1, 1};
    /* Test both endpoints by squaring positive quantities. */
    I irr2 = mul(2, mul(u.b, u.b)), upper = sub(1, u.a);
    require(u.a < 0 && u.b > 0 && mul(u.a, u.a) < irr2 && irr2 < mul(upper, upper),
            "positive fixed point below one");
    Root square = product(u, u);
    require(add(square.a, mul(2, u.a)) == 1 && add(square.b, mul(2, u.b)) == 0,
            "fixed point quadratic");
    Root inv = affine(1, u, 2);
    Root unit = product(inv, u);
    require(unit.a == 1 && unit.b == 0 && sub(inv.a, u.a) == 2 && inv.b == u.b,
            "hyperbolic sine condition");

    I map[2][2] = {{-1, 1}, {1, 1}};
    Root num = affine(map[0][0], u, map[0][1]);
    Root den = affine(map[1][0], u, map[1][1]);
    Root image = product(u, den);
    require(image.a == num.a && image.b == num.b, "duality fixed point");
    I det = sub(mul(map[0][0], map[1][1]), mul(map[0][1], map[1][0]));
    require(map[1][1] > 0 && add(map[1][0], map[1][1]) > 0 && det < 0,
            "decreasing on unit interval");
    require(map[0][1] == map[1][1] && add(map[0][0], map[0][1]) == 0,
            "endpoints exchanged");
    I twice[4] = {0};
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            for (int k = 0; k < 2; ++k)
                twice[2*i+j] = add(twice[2*i+j], mul(map[i][k], map[k][j]));
            require(twice[2*i+j] == (i == j ? 2 : 0), "projective involution");
        }
    }
    put_str("KW fixed");
    vector((I[]){u.a, u.b}, 2);
    vector((I[]){inv.a, inv.b}, 2);
    put_str(" ");
    put_int(det);
    vector(twice, 4);
    end_record();
}

/* Grow each connected component in the selected bond set to closure. */
static int components(const Graph *g, unsigned selected) {
    unsigned left = bit(g->n) - 1;
    int count = 0;
    while (left) {
        unsigned reached = left & (0u - left);
        unsigned prior;
        do {
            prior = reached;
            for (int j = 0; j < g->m; ++j)
                if ((selected & bit(j)) && (g->ends[j] & reached)) reached |= g->ends[j];
        } while (prior != reached);
        left &= ~reached;
        ++count;
    }
    return count;
}

static void fk(const char *name, const Graph *g) {
    I cluster[3][COEFFS] = {{0}}, proper[3] = {0};
    for (unsigned subset = 0; subset < bit(g->m); ++subset) {
        int c = components(g, subset), k = size_of(subset);
        for (int i = 0; i < 3; ++i)
            cluster[i][k] = add(cluster[i][k], power(i + 2, c));
    }
    header("FK ", name, g);
    for (int i = 0; i < 3; ++i) {
        /* Enumerate colorings as base-q integers. If equal bonds total k
           the contribution is (1+v)^k. The constant class k=0 is proper. */
        unsigned q = i + 2;
        I classes[COEFFS] = {0};
        I assignments = power(q, g->n);
        require(assignments <= UINT32_MAX, "coloring loop bound");
        for (unsigned code = 0; code < (unsigned)assignments; ++code) {
            unsigned colors[4] = {0}, digits = code;
            for (int j = 0; j < g->n; ++j) {
                colors[digits % q] |= bit(j);
                digits /= q;
            }
            int k = 0;
            for (int j = 0; j < g->m; ++j) {
                unsigned edge = g->ends[j];
                for (unsigned a = 0; a < q; ++a)
                    if ((colors[a] & edge) == edge) ++k;
            }
            classes[k] = add(classes[k], 1);
        }
        I spin[COEFFS] = {0}, chromatic = 0;
        for (int k = g->m; k >= 0; --k) {
            if (k < g->m) linear(spin, g->m - k - 1, 1);
            spin[0] = add(spin[0], classes[k]);
            chromatic = sub(cluster[i][k], chromatic);
        }
        for (int k = 0; k <= g->m; ++k)
            require(spin[k] == cluster[i][k], "FK polynomial");
        proper[i] = classes[0];
        require(chromatic == proper[i], "proper colorings");
        vector(cluster[i], g->m + 1);
    }
    vector(proper, 3);
    end_record();
}

static void prism(int len) {
    Graph g = {.n = 2 * len};
    for (int i = 0; i < g.n; ++i)
        connect(&g, i, (i + 2) % g.n);
    for (int i = 0; i < g.n; i += 2) connect(&g, i, i + 1);
    fk(len == 3 ? "prism3" : "prism4", &g);
}

static void clusters(void) {
    Graph complete = {.n = 4};
    for (int i = 1; i < 4; ++i)
        for (int j = 0; j < i; ++j) connect(&complete, i, j);
    fk("k4", &complete);
    for (int n = 4; n <= 5; ++n) {
        Graph cycle = {.n = n};
        for (int i = 0; i < n; ++i) connect(&cycle, i, (i + 1) % n);
        fk(n == 4 ? "c4" : "c5", &cycle);
    }
    Graph bipartite = {.n = 5};
    for (int i = 1; i <= 3; ++i) {
        connect(&bipartite, 0, i);
        connect(&bipartite, 4, i);
    }
    fk("k23", &bipartite);
    prism(3);
    prism(4);

    /* Petersen as the disjointness graph of pairs from five elements. */
    Graph petersen = {.n = 9};
    unsigned pairs[9];
    int count = 0;
    for (unsigned mask = 0; mask < bit(5) && count < 9; ++mask) {
        if (size_of(mask) != 2) continue;
        for (int j = 0; j < count; ++j)
            if (!(pairs[j] & mask)) connect(&petersen, j, count);
        pairs[count++] = mask;
    }
    fk("petersen9", &petersen);
}

void duality_records(void) {
    surfaces();
    fixed();
    clusters();
}
