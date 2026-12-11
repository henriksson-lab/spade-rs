// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

#include <pthread.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdlib.h>

#include "p7_config.h"
#include "easel.h"
#include "hmmer.h"

int spades_vendor_flogsum_init(void);
float spades_vendor_flogsum(float a, float b);

typedef struct {
    atomic_bool initialized;
} spades_hmmer_logsum_scope;

static _Thread_local spades_hmmer_logsum_scope *active_scope;
static pthread_once_t vendor_init_once = PTHREAD_ONCE_INIT;
static int vendor_init_status;

spades_hmmer_logsum_scope *spades_hmmer_logsum_scope_new(void) {
    spades_hmmer_logsum_scope *scope = malloc(sizeof(*scope));
    if (scope != NULL) atomic_init(&scope->initialized, false);
    return scope;
}

void spades_hmmer_logsum_scope_drop(spades_hmmer_logsum_scope *scope) {
    free(scope);
}

spades_hmmer_logsum_scope *spades_hmmer_logsum_scope_swap(spades_hmmer_logsum_scope *scope) {
    spades_hmmer_logsum_scope *previous = active_scope;
    active_scope = scope;
    return previous;
}

static void initialize_vendor_logsum(void) {
    vendor_init_status = spades_vendor_flogsum_init();
}

int p7_FLogsumInit(void) {
    if (pthread_once(&vendor_init_once, initialize_vendor_logsum) != 0) return eslESYS;
    if (vendor_init_status == eslOK && active_scope != NULL) {
        atomic_store_explicit(&active_scope->initialized, true, memory_order_release);
    }
    return vendor_init_status;
}

float p7_FLogsum(float a, float b) {
    if (active_scope == NULL ||
        atomic_load_explicit(&active_scope->initialized, memory_order_acquire)) {
        return spades_vendor_flogsum(a, b);
    }

    // Before p7_FLogsumInit, the native lookup table contains only zeroes.
    const float max = ESL_MAX(a, b);
    const float min = ESL_MIN(a, b);
    return (min == -eslINFINITY || max - min >= 15.7f) ? max : max + 0.0f;
}
