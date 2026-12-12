#ifndef SHA256_H
#define SHA256_H
#include <stdint.h>

typedef struct {
    uint32_t h[8];
    uint8_t block[64];
    uint64_t bytes;
} Sha256;

Sha256 sha_start(void);
void sha_byte(Sha256 *s, uint8_t byte);
void sha_finish(Sha256 *s, char hex[65]);
#endif
