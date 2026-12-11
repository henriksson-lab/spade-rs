#include <errno.h>
#include <fcntl.h>
#include <io.h>
#include <sys/stat.h>
#include <windows.h>
#undef ERROR

int esl_tmpfile(char *basename6X, FILE **ret_fp)
{
    char directory[MAX_PATH], path[MAX_PATH];
    *ret_fp = NULL;
    DWORD length = GetTempPathA(sizeof(directory), directory);
    if (length == 0 || length >= sizeof(directory))
        return eslESYS;

    for (int attempt = 0; attempt < 16; ++attempt) {
        int size = snprintf(path, sizeof(path), "%s%s", directory, basename6X);
        if (size < 0 || (size_t)size >= sizeof(path) ||
            _mktemp_s(path, sizeof(path)) != 0)
            return eslESYS;
        int fd = _open(path, _O_BINARY | _O_RDWR | _O_CREAT | _O_EXCL | _O_TEMPORARY,
                       _S_IREAD | _S_IWRITE);
        if (fd >= 0) {
            *ret_fp = _fdopen(fd, "w+b");
            if (*ret_fp != NULL)
                return eslOK;
            _close(fd);
            return eslESYS;
        }
        if (errno != EEXIST)
            return eslESYS;
    }

    return eslESYS;
}
