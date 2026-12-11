#ifndef SPADES_WINDOWS_BWA_COMPAT_H
#define SPADES_WINDOWS_BWA_COMPAT_H

#include <io.h>

#define fsync _commit

void srand48(long seed);
double drand48(void);

#endif
