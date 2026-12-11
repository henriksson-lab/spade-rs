#ifndef SPADES_WINDOWS_RESOURCE_H
#define SPADES_WINDOWS_RESOURCE_H

#include <stdint.h>
#include <winsock2.h>
#include <windows.h>

#define RUSAGE_SELF 0

struct rusage {
    struct timeval ru_utime, ru_stime;
};

static inline struct timeval spades_process_time(FILETIME time)
{
    uint64_t ticks = ((uint64_t)time.dwHighDateTime << 32) | time.dwLowDateTime;
    struct timeval value = {(long)(ticks / 10000000), (long)((ticks / 10) % 1000000)};
    return value;
}

static inline int getrusage(int who, struct rusage *usage)
{
    FILETIME creation, exit, system, user;
    (void)who;
    usage->ru_utime = (struct timeval){0};
    usage->ru_stime = (struct timeval){0};
    if (!GetProcessTimes(GetCurrentProcess(), &creation, &exit, &system, &user))
        return -1;
    usage->ru_utime = spades_process_time(user);
    usage->ru_stime = spades_process_time(system);
    return 0;
}

#endif
