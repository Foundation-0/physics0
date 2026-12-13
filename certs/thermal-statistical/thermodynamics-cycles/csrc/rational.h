#ifndef THERMOCERT_RATIONAL_H
#define THERMOCERT_RATIONAL_H

#include <stdint.h>

/* Raw fractions have up to 1152 decimal digits per component. Each integer
   uses little-endian base 10^9 limbs and a signed count of active limbs. */
enum { Q_LIMBS = 128, Q_PARSE_DIGITS = 128 };
typedef struct {
    int used;
    uint32_t limb[Q_LIMBS];
} qinteger;
typedef struct { qinteger num, den; } rat;

/* Optional minus on the numerator. No leading zeros, negative zero or
   whitespace. The optional denominator must be positive. Fractions need
   not be reduced. Each parsed integer has at most Q_PARSE_DIGITS digits. */
rat qparse(const char *s);
rat qi(int x);

/* Unreduced arithmetic. Invalid inputs, division by zero and overflow
   (including intermediate products) produce an invalid result. */
int qvalid(rat a);
rat qneg(rat a);
rat qadd(rat a, rat b);
rat qsub(rat a, rat b);
rat qmul(rat a, rat b);
rat qdiv(rat a, rat b);

/* Return -1, 0, 1 for less, equal, greater or 2 on error. */
int qcmp(rat a, rat b);

#endif
