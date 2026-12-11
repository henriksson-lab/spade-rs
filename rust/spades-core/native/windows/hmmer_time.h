#ifndef SPADES_WINDOWS_HMMER_TIME_H
#define SPADES_WINDOWS_HMMER_TIME_H

#include <time.h>

static inline char *spades_ctime_r(const time_t *time, char *buffer)
{
    return ctime_s(buffer, 26, time) == 0 ? buffer : NULL;
}

#define ctime_r spades_ctime_r

#endif
