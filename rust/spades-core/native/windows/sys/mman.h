#ifndef SPADES_WINDOWS_MMAN_H
#define SPADES_WINDOWS_MMAN_H

#include <io.h>
#include <stdint.h>
#include <windows.h>

/* Easel uses ERROR as a cleanup label. */
#undef ERROR

#define PROT_READ 1
#define PROT_WRITE 2
#define MAP_SHARED 1
#define MAP_PRIVATE 2
#define MAP_FAILED ((void *)-1)

static inline void *mmap(void *address, size_t length, int protection, int flags,
                         int fd, uint64_t offset)
{
    (void)address;
    (void)flags;
    HANDLE file = (HANDLE)_get_osfhandle(fd);
    if (file == INVALID_HANDLE_VALUE)
        return MAP_FAILED;
    int writable = (protection & PROT_WRITE) != 0;
    HANDLE mapping = CreateFileMappingW(file, NULL, writable ? PAGE_READWRITE : PAGE_READONLY,
                                        0, 0, NULL);
    if (mapping == NULL)
        return MAP_FAILED;
    void *view = MapViewOfFile(mapping, writable ? FILE_MAP_WRITE : FILE_MAP_READ,
                               (DWORD)(offset >> 32), (DWORD)offset, length);
    CloseHandle(mapping);
    return view == NULL ? MAP_FAILED : view;
}

static inline int munmap(void *address, size_t length)
{
    (void)length;
    return UnmapViewOfFile(address) ? 0 : -1;
}

#endif
