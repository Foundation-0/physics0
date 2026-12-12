#include "rational.h"

#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static unsigned checks;
#define CHECK(expr) do {                                          \
    checks++;                                                     \
    if (!(expr)) {                                                \
        fprintf(stderr, "Rational check failed at line %d (%s)\n", \
                __LINE__, #expr);                                 \
        exit(EXIT_FAILURE);                                       \
    }                                                             \
} while (0)

static void invalid_inputs(void)
{
    const char *bad[] = {NULL, "", "-", "+3", "-0", "00", "01", "-01/2",
                         "1/", "/1", "1//2", "1/2/3", "0/0", "3/-4", "3/+4",
                         "3/00", "3/04", " 1", "2 ", "1/2\n", "1.5", "2e2"};
    for (size_t i = 0; i < sizeof(bad) / sizeof(*bad); i++)
        CHECK(!qvalid(qparse(bad[i])));
    rat a = qi(1), bad_value = qdiv(a, qi(0));
    CHECK(!qvalid(bad_value) && !qvalid(qneg(bad_value)));
    CHECK(!qvalid(qadd(a, bad_value)) && !qvalid(qsub(bad_value, a)));
    CHECK(!qvalid(qmul(bad_value, qi(0))) && !qvalid(qdiv(a, bad_value)));
    CHECK(qcmp(a, bad_value) == 2 && qcmp(bad_value, bad_value) == 2);
    bad_value = a;
    bad_value.num.used = INT_MIN;
    CHECK(!qvalid(qneg(bad_value)));
    bad_value = a;
    bad_value.den.used = Q_LIMBS + 1;
    CHECK(!qvalid(qmul(bad_value, a)));
    bad_value = a;
    bad_value.num.limb[0] = UINT32_MAX;
    CHECK(!qvalid(bad_value));
}

static rat ratio(int n, int d)
{
    char buffer[64];
    if (d < 0) {
        n = -n;
        d = -d;
    }
    snprintf(buffer, sizeof(buffer), "%d/%d", n, d);
    return qparse(buffer);
}

static void small_fractions(void)
{
    for (int i = -4; i <= 4; i++)
    for (int j = 1; j <= 3; j++)
    for (int k = -4; k <= 4; k++)
    for (int l = 1; l <= 3; l++) {
        rat a = ratio(i, j), b = ratio(k, l);
        CHECK(qcmp(a, b) == (i*l > k*j) - (i*l < k*j));
        CHECK(qcmp(qadd(a, b), ratio(i*l + j*k, j*l)) == 0);
        CHECK(qcmp(qsub(a, b), ratio(i*l - j*k, j*l)) == 0);
        CHECK(qcmp(qmul(a, b), ratio(i*k, j*l)) == 0);
        if (k)
            CHECK(qcmp(qdiv(a, b), ratio(i*l, j*k)) == 0);
        else
            CHECK(!qvalid(qdiv(a, b)));
    }
}

static void boundary_cases(void)
{
    char text[Q_PARSE_DIGITS + 4];
    snprintf(text, sizeof(text), "%d", INT_MIN);
    CHECK(qcmp(qi(INT_MIN), qparse(text)) == 0);
    snprintf(text, sizeof(text), "%d", INT_MAX);
    CHECK(qcmp(qi(INT_MAX), qparse(text)) == 0);

    memset(text, '9', sizeof(text));
    text[0] = '1';
    text[1] = '/';
    text[sizeof(text)-1] = '\0';
    CHECK(!qvalid(qparse(text)) && !qvalid(qparse(text+2)));
    text[sizeof(text)-2] = '\0';
    rat x = qparse(text+2), inverse = qparse(text);
    CHECK(qcmp(qmul(x, inverse), qi(1)) == 0);
    CHECK(qcmp(qsub(qadd(x, qi(1)), x), qi(1)) == 0);
    CHECK(qcmp(qsub(qmul(x, x), qi(1)), qmul(qadd(x, qi(1)), qsub(x, qi(1)))) == 0);

    /* Fill every limb with the largest legal value. */
    rat max = qi(0);
    for (int i = 0; i < Q_LIMBS; i++)
        max = qadd(qmul(max, qi(1000000000)), qi(999999999));
    CHECK(qvalid(max) && max.num.used == Q_LIMBS);
    CHECK(qcmp(qsub(max, max), qi(0)) == 0);
    CHECK(qcmp(qdiv(max, max), qi(1)) == 0);
    CHECK(!qvalid(qadd(max, qi(1))) && !qvalid(qsub(qneg(max), qi(1))));
    CHECK(!qvalid(qmul(max, qi(2))) && !qvalid(qmul(max, max)));
    CHECK(!qvalid(qdiv(qparse("1/2"), max)));
    CHECK(qcmp(max, qparse("1/2")) == 2);
}

int main(void)
{
    invalid_inputs();
    small_fractions();
    boundary_cases();
    printf("%u rational checks passed\n", checks);
    return 0;
}
