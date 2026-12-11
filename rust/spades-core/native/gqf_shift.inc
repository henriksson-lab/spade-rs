static inline uint8_t *remainder_word(const QF *qf, uint64_t word, qf_lockrange *lr)
{
    const uint64_t width = qf->metadata->bits_per_slot;
    qfblock *block = get_block(qf, word / width, lr);
    return &block->slots[8 * (word % width)];
}

static inline void shift_remainders(QF *qf, uint64_t start_index, uint64_t empty_index,
                                    qf_lockrange *lr)
{
    const uint64_t width = qf->metadata->bits_per_slot;
    const uint64_t start = start_index * width;
    const uint64_t end = (empty_index + 1) * width - 1;
    const uint64_t first_word = start / 64;
    const unsigned first_bit = start % 64;
    uint64_t word = end / 64;
    unsigned end_bit = end % 64 + 1;

    assert(start_index <= empty_index && empty_index < qf->metadata->xnslots);

    for (;;) {
        uint8_t *destination = remainder_word(qf, word, lr);
        const unsigned start_bit = word == first_word ? first_bit : 0;
        uint64_t previous = 0;
        uint64_t current;
        if (word != first_word)
            memcpy(&previous, remainder_word(qf, word - 1, lr), sizeof(previous));
        if (lr && !lr->ok)
            return;
        memcpy(&current, destination, sizeof(current));
        const uint64_t mask = BITMASK(end_bit - start_bit) << start_bit;
        const uint64_t shifted = ((current & mask) << width) | (previous >> (64 - width));
        const uint64_t result = (current & ~mask) | (shifted & mask);
        memcpy(destination, &result, sizeof(result));
        if (word == first_word)
            break;
        --word;
        end_bit = 64;
    }
}
