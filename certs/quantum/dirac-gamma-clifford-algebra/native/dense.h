#ifndef DENSE_H
#define DENSE_H

#include "batch.h"
#include <stdbool.h>

enum { DENSE_CASES = 256 };

/* Exercise high limbs in both operand positions. */
bool dense(Multiply multiply, bool inject);
bool benchmark(const Engine engines[], int count);

#endif
