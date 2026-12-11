#include "bwa_compat.h"

#include <ctype.h>
#include <fcntl.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "bwa/bwa.h"

static uint64_t random48_state = UINT64_C(0x1234abcd330e);

void srand48(long seed)
{
    random48_state = ((uint64_t)(uint32_t)seed << 16) | UINT64_C(0x330e);
}

double drand48(void)
{
    random48_state = (random48_state * UINT64_C(0x5deece66d) + 11)
                     & UINT64_C(0xffffffffffff);
    return (double)random48_state / 281474976710656.0;
}

/* The caller takes ownership of the returned descriptor. For a pipe, this
 * context owns the separate CRT stream used to reap the subprocess. */
struct open_input {
    FILE *pipe;
};

void *kopen(const char *filename, int *fd)
{
    struct open_input *input = calloc(1, sizeof(*input));
    *fd = -1;
    if (input == NULL)
        return NULL;
    if (strcmp(filename, "-") == 0) {
        *fd = _dup(_fileno(stdin));
        if (*fd >= 0)
            _setmode(*fd, _O_BINARY);
    } else {
        const char *command = filename;
        while (isspace((unsigned char)*command))
            ++command;
        if (*command == '<') {
            input->pipe = _popen(command + 1, "rb");
            if (input->pipe != NULL)
                *fd = _dup(_fileno(input->pipe));
        } else {
            *fd = _open(filename, _O_RDONLY | _O_BINARY);
        }
    }
    if (*fd < 0) {
        if (input->pipe != NULL)
            _pclose(input->pipe);
        free(input);
        return NULL;
    }
    return input;
}

int kclose(void *handle)
{
    struct open_input *input = handle;
    if (input->pipe != NULL)
        _pclose(input->pipe);
    free(input);
    return 0;
}

bwaidx_t *bwa_idx_load_from_shm(const char *hint)
{
    (void)hint;
    return NULL; /* Use the ordinary on-disk BWA index. */
}

int main_shm(int argc, char **argv)
{
    (void)argc;
    (void)argv;
    fprintf(stderr, "bwa shm requires POSIX shared memory.\n");
    return 1;
}
