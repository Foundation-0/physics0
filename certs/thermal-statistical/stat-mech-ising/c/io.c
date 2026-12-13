/* Replay the fixed suite in order. No numeric field is trusted as input. */
#include "exact.h"
#include "sha256.h"
#include <stdio.h>
#include <stdlib.h>

static FILE *source;
static size_t line = 1;
static Sha256 digest;

static void compare_byte(char expected) {
    int c = fgetc(source);
    if (c != (unsigned char)expected) {
        fprintf(stderr, "verification failed: record %zu differs\n", line);
        exit(EXIT_FAILURE);
    }
    sha_byte(&digest, (uint8_t)c);
}

void put_str(const char *s) {
    while (*s) compare_byte(*s++);
}

void put_int(I n) {
    /* Remain in the negative half to handle the most negative integer. */
    if (n < 0) compare_byte('-');
    else n = neg(n);
    char digits[40];
    size_t count = 0;
    do {
        digits[count++] = (char)('0' - (int)(n % 10));
        n /= 10;
    } while (n);
    while (count) compare_byte(digits[--count]);
}

void put_rat(R x) {
    put_int(x.n);
    if (x.d != 1) {
        compare_byte('/');
        put_int(x.d);
    }
}

void end_record(void) {
    compare_byte('\n');
    line++;
}

int main(int argc, char **argv) {
    require(argc == 2, "usage: verify CORPUS");
    source = fopen(argv[1], "rb");
    require(source != NULL, "opening corpus");
    digest = sha_start();
    ising_records();
    duality_records();
    lee_records();
    drive_records();
    require(fgetc(source) == EOF && !ferror(source), "trailing data or read error");
    require(fclose(source) == 0, "closing corpus");
    char hex[65];
    sha_finish(&digest, hex);
    require(puts(hex) >= 0 && fflush(stdout) == 0, "writing digest");
    return EXIT_SUCCESS;
}
