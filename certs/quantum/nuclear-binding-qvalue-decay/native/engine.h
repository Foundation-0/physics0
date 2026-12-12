#ifndef CERT_ENGINE_H
#define CERT_ENGINE_H

#include <stddef.h>
#include <stdint.h>

/* One array per field. The four reaction positions are a, X, b, Y. */
enum { CAPACITY = 32771 };
typedef struct { int64_t row[CAPACITY]; } Column;
typedef void Kernel(const Column *src, Column *dst, size_t n);

enum { A = 0, Z = 4, MASS = 8, BIND = 12, Q = 16, NR, REL, REACTION_FIELDS };
enum { DELTA_A, DELTA_Z, MASS_Q, BIND_Q, NR_NUM, REL_NUM, LOSS_NUM,
       REACTION_OK, REACTION_RESULTS };
enum { RATE1, RATE2, RATE3, P, D, W, INITIAL, N1, N2, N3, N4, CHAIN_FIELDS };
enum { POP1, POP2, POP3, POP4, TOTAL, CHAIN_OK, CHAIN_RESULTS };
enum { REACTION, CHAIN, TASKS };

typedef struct {
    const char *name;
    Kernel *run[TASKS];
} Engine;

/* Always scalar first, widest supported instruction set last. */
enum { MAX_ENGINES = 3 };
size_t available(Engine engines[MAX_ENGINES]);

#endif
