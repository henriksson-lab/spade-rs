#ifndef SPADES_WINDOWS_SYSLOG_H
#define SPADES_WINDOWS_SYSLOG_H

#include <stdarg.h>
#include <stdio.h>

#define LOG_ERR 3

/* Easel uses parent PID 1 to detect a Unix daemon. */
static inline int getppid(void) { return 0; }

static inline void vsyslog(int level, const char *format, va_list args)
{
    (void)level;
    vfprintf(stderr, format, args);
}

#endif
