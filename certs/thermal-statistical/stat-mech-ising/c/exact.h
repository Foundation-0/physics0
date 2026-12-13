#ifndef EXACT_H
#define EXACT_H
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

typedef __int128 I;
typedef struct { I n, d; } R;

void require(bool condition, const char *message);
I add(I a, I b);
I sub(I a, I b);
I mul(I a, I b);
I neg(I a);
I power(I base, unsigned exp);
I gcd_i(I a, I b);
R rat(I n, I d);
R ri(I n);
R radd(R a, R b);
R rsub(R a, R b);
R rmul(R a, R b);
R rdiv(R a, R b);
R rneg(R a);
bool req(R a, R b);

void put_str(const char *s);
void put_int(I n);
void put_rat(R x);
void end_record(void);

void ising_records(void);
void duality_records(void);
void lee_records(void);
void drive_records(void);
#endif
