#ifndef QO_VERIFY_H
#define QO_VERIFY_H

#include <stddef.h>

enum { QO_LINE_LIMIT = 1024 };

/* One canonical ASCII record, including the final LF. No trailing NUL. */
int qo_verify_record(const char *data, size_t size);

#endif
