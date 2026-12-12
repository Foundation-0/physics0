#include "exact.h"
#include "sha256.h"
#include <stdio.h>
#include <string.h>

/* Build signed limits without shifting a signed value into the sign bit. */
static const I half = (I)1 << 126;
static const I hi = (half - 1) + half;
static const I lo = -half - half;

static void arithmetic(void) {
    require(add(hi - 1, 1) == hi, "addition at maximum");
    require(sub(lo + 1, 1) == lo, "subtraction at minimum");
    require(mul(-half, 2) == lo, "multiplication at minimum");
    require(neg(lo + 1) == hi, "negation at maximum");
    require(power(-2, 127) == lo, "odd power at minimum");
    require(power(hi, 1) == hi, "no redundant square");
    require(gcd_i(-hi, 0) == hi, "gcd with zero");
    require(req(rat(hi, -hi), ri(-1)), "sign normalization");
    require(req(radd(rat(1, hi), rat(1, hi)), rat(2, hi)), "common denominator");
    require(req(rsub(ri(hi), ri(hi)), ri(0)), "zero difference");
    require(req(rmul(rat(hi, half), rat(half, hi)), ri(1)), "cross cancellation");
    require(req(rdiv(rat(half, hi), rat(-half, hi)), ri(-1)), "division cancellation");
}

static void hash_stdin(void) {
    Sha256 s = sha_start();
    int c;
    while ((c = getchar()) != EOF) sha_byte(&s, (uint8_t)c);
    require(!ferror(stdin), "reading SHA input");
    char hex[65];
    sha_finish(&s, hex);
    puts(hex);
}

int main(int argc, char **argv) {
    require(argc == 2, "boundary test name");
    const char *test = argv[1];
    if (!strcmp(test, "valid")) arithmetic();
    else if (!strcmp(test, "sha")) hash_stdin();
    else if (!strcmp(test, "add")) add(hi, 1);
    else if (!strcmp(test, "sub")) sub(lo, 1);
    else if (!strcmp(test, "mul")) mul(lo, -1);
    else if (!strcmp(test, "neg")) neg(lo);
    else if (!strcmp(test, "power")) power(2, 127);
    else if (!strcmp(test, "gcd")) gcd_i(1, lo);
    else if (!strcmp(test, "den")) rat(1, 0);
    else if (!strcmp(test, "div")) rdiv(ri(1), ri(0));
    else if (!strcmp(test, "length")) {
        Sha256 s = sha_start();
        s.bytes = UINT64_MAX / 8 + 1;
        char hex[65];
        sha_finish(&s, hex);
    } else require(false, "unknown test");
    return 0;
}
