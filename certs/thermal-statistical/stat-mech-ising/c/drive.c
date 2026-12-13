/* Traverse each trajectory backwards, accumulating exp(beta W) on the way. */
#include "exact.h"

enum { BIT, THREE, FOUR, SCALE, BROKEN, CASES };
enum { MAX_STATES = 4, LAYERS = 4 };

typedef struct {
    const char *name;
    int n, steps;
    I w[LAYERS][MAX_STATES];
} Schedule;

static const Schedule protocols[CASES] = {
    [BIT] = {"erase", 2, 2, {{1,1}, {3,1}, {1,1}}},
    [THREE] = {"three", 3, 3, {{1,2,1}, {3,1,2}, {1,1,2}, {2,2,1}}},
    [FOUR] = {"four", 4, 3, {{1,1,1,1}, {1,2,2,3}, {3,2,1,2}, {2,1,1,2}}},
    [SCALE] = {"scale", 3, 3, {{1,2,1}, {2,4,2}, {3,6,3}, {4,8,4}}},
    [BROKEN] = {"broken", 2, 2, {{1,1}, {3,1}, {1,1}}}
};

typedef struct { R lower, upper; } Divergence;

typedef struct {
    const Schedule *s;
    I z[LAYERS], paths, violations, imbalances;
    R m[LAYERS][MAX_STATES][MAX_STATES];
    R pf, pr, ratio, moment, terminal[MAX_STATES];
    Divergence kl;
} Audit;

static void enclose(Divergence *sum, R p, R q) {
    /* p log(p/q) - p + q lies between a curvature bound and chi squared. */
    require(p.n > 0 && q.n > 0, "empty support");
    R d = rsub(p, q), square = rmul(d, d);
    R lo = rdiv(square, rmul(ri(2), d.n >= 0 ? p : q));
    R hi = rdiv(square, q);
    require((lo.n == 0) == req(p, q) && lo.n >= 0 && rsub(hi, lo).n >= 0, "KL bounds");
    sum->lower = radd(sum->lower, lo);
    sum->upper = radd(sum->upper, hi);
}

static void prepare(Audit *a, int id) {
    const Schedule *s = a->s;
    bool proportional = true;
    for (int t = 0; t <= s->steps; ++t) {
        for (int i = 0; i < s->n; ++i) {
            require(s->w[t][i] > 0, "invalid Gibbs weight");
            a->z[t] = add(a->z[t], s->w[t][i]);
        }
        if (t == 0) continue;
        I scale = (s->n == 2 && t == 1) ? 1 : 2;
        for (int i = 0; i < s->n; ++i) {
            if (mul(s->w[t][i], a->z[0]) != mul(s->w[0][i], a->z[t]))
                proportional = false;
            /* Assign off-diagonal flow and put all remaining mass on i. */
            R *row = a->m[t][i];
            row[i] = ri(1);
            for (int j = 0; j < s->n; ++j) {
                if (i == j) continue;
                row[j] = rat(s->w[t][j], mul(scale, a->z[t]));
                if (id == BROKEN && t == 1 && i == 1) row[j] = rat(1, 2);
                row[i] = rsub(row[i], row[j]);
            }
            R total = ri(0);
            for (int j = 0; j < s->n; ++j) {
                require(row[j].n > 0, "transition positivity");
                total = radd(total, row[j]);
                if (j >= i) continue;
                R outward = rmul(ri(s->w[t][i]), row[j]);
                R inward = rmul(ri(s->w[t][j]), a->m[t][j][i]);
                if (!req(outward, inward)) a->imbalances = add(a->imbalances, 1);
            }
            require(req(total, ri(1)), "transition normalization");
        }
    }
    require(a->imbalances == (id == BROKEN), "detailed balance");
    require(proportional == (id == SCALE), "reversibility class");
    a->ratio = rat(a->z[s->steps], a->z[0]);
}

static void visit(Audit *a, int t, int final, int j, R f, R r, R exp_work) {
    const Schedule *s = a->s;
    if (t > 0) {
        for (int i = 0; i < s->n; ++i)
            visit(a, t - 1, final, i, rmul(f, a->m[t][i][j]), rmul(r, a->m[t][j][i]),
                  rmul(exp_work, rat(s->w[t - 1][i], s->w[t][i])));
        return;
    }
    f = rmul(f, rat(s->w[0][j], a->z[0]));
    if (!req(rdiv(f, r), rmul(a->ratio, exp_work)))
        a->violations = add(a->violations, 1);
    a->paths = add(a->paths, 1);
    a->pf = radd(a->pf, f);
    a->pr = radd(a->pr, r);
    a->terminal[final] = radd(a->terminal[final], f);
    a->moment = radd(a->moment, rdiv(f, exp_work));
    enclose(&a->kl, f, r);
}

static void certify(int id) {
    const Schedule *s = protocols + id;
    Audit a = {.s = s, .pf = ri(0), .pr = ri(0), .moment = ri(0), .kl = {ri(0), ri(0)}};
    prepare(&a, id);
    Divergence end = {ri(0), ri(0)};
    for (int j = 0; j < s->n; ++j) {
        R eq = rat(s->w[s->steps][j], a.z[s->steps]);
        a.terminal[j] = ri(0);
        visit(&a, s->steps, j, j, ri(1), eq, ri(1));
        enclose(&end, a.terminal[j], eq);
    }
    R residual = rsub(a.moment, a.ratio);
    require(a.paths == power(s->n, s->steps + 1), "missing paths");
    require(req(a.pf, ri(1)) && req(a.pr, ri(1)), "path normalization");
    require(a.violations == (id == BROKEN ? 4 : 0), "Crooks");
    require(req(residual, id == BROKEN ? rat(1, 12) : ri(0)), "Jarzynski");
    require((a.kl.lower.n == 0) == (id == SCALE), "KL saturation");
    if (id == BIT) {
        require(s->w[0][0] == s->w[0][1] && s->w[2][0] == s->w[2][1] &&
                req(a.ratio, ri(1)), "bit energies");
        require(req(a.terminal[0], rat(5, 8)) && req(a.terminal[1], rat(3, 8)), "partial reset");
        require(rsub(a.kl.lower, end.upper).n > 0 && end.lower.n > 0, "Landauer");
    }

    put_str("DRIVE "); put_str(s->name);
    put_str(" "); put_int(s->n);
    put_str(" "); put_int(s->steps);
    for (int t = 0; t <= s->steps; ++t)
        for (int i = 0; i < s->n; ++i) {
            put_str(t || i ? "," : " ");
            put_int(s->w[t][i]);
        }
    put_str(" "); put_int(a.paths);
    put_str(" "); put_int(a.imbalances);
    put_str(" "); put_int(a.violations);
    put_str(" "); put_rat(a.pf);
    put_str(" "); put_rat(a.pr);
    put_str(" "); put_rat(a.ratio);
    put_str(" "); put_rat(a.moment);
    put_str(" "); put_rat(residual);
    put_str(" "); put_rat(a.kl.lower);
    put_str(" "); put_rat(a.kl.upper);
    for (int j = 0; j < s->n; ++j) {
        put_str(j ? "," : " ");
        put_rat(a.terminal[j]);
    }
    put_str(" "); put_rat(end.lower);
    put_str(" "); put_rat(end.upper);
    end_record();
}

void drive_records(void) {
    for (int id = 0; id < CASES; ++id) certify(id);
}
