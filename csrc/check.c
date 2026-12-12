#include "verify.h"

#include <stdio.h>
#include <string.h>

int main(int argc, char **argv)
{
    int batch = argc == 2 && !strcmp(argv[1], "--batch");
    if (argc > 1 && !batch) {
        fprintf(stderr, "usage: %s [--batch] < records\n", argv[0]);
        return 2;
    }
    size_t count = 0, used = 0;
    char line[QO_LINE_LIMIT + 1];
    for (;;) {
        int ch = getchar();
        if (ch != EOF && used < sizeof(line))
            line[used++] = (char)ch;
        if (ch == EOF && !used) break;
        if (ch != '\n' && ch != EOF) continue;
        int valid = qo_verify_record(line, used);
        ++count;
        if (batch) {
            puts(valid ? "1" : "0");
        } else if (!valid) {
            fprintf(stderr, "invalid record at line %zu\n", count);
            return 1;
        }
        used = 0;
        if (ch == EOF) break;
    }
    if (ferror(stdin)) return 2;
    if (!count) {
        fputs("empty input\n", stderr);
        return 1;
    }
    if (!batch) printf("native verified %zu records\n", count);
    return fflush(stdout) || ferror(stdout) ? 2 : 0;
}
