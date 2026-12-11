/* Ownership bridge for SPAdes' vendored counting quotient filter. */

#include <stdlib.h>

/* The upstream API has no return value for a failed internal allocation. */
static void *spades_gqf_calloc(size_t count, size_t width)
{
    void *result = calloc(count, width);
    if (!result)
        abort();
    return result;
}

#define calloc spades_gqf_calloc
#include "gqf_vendor.inc"
#undef calloc

QF *spades_gqf_new(uint64_t slots, uint32_t hash_bits, uint32_t seed)
{
    QF *filter = calloc(1, sizeof(*filter));
    if (filter)
        qf_init(filter, slots, hash_bits, 0, seed);
    return filter;
}

void spades_gqf_drop(QF *filter)
{
    qf_destroy(filter);
    free(filter);
}

uint64_t spades_gqf_occupied_slots(const QF *filter)
{
    return filter->metadata->noccupied_slots;
}

uint64_t spades_gqf_distinct(const QF *filter)
{
    return filter->metadata->ndistinct_elts;
}

bool spades_gqf_merge(QF *destination, QF *source)
{
    QFi iterator;
    if (!qf_iterator(source, &iterator, 0))
        return true;

    do {
        uint64_t key, value, count;
        qfi_get(&iterator, &key, &value, &count);
        /* The caller holds both filters exclusively. */
        uint64_t existing = qf_count_key_value(destination, key, value, false);
        if (count > UINT64_MAX - existing
            || !qf_insert(destination, key, value, count, false, false))
            return false;
    } while (!qfi_next(&iterator));
    return true;
}
