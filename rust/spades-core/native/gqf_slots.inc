/*
 * Runtime-width slot access for the vendored GQF's little-endian layout.
 * The slot can begin at a non-byte-aligned bit within its first byte, but the
 * bytes containing it never cross a block payload boundary.
 */
static inline uint64_t get_slot(const QF *qf, uint64_t index, qf_lockrange *lr)
{
    const uint64_t width = qf->metadata->bits_per_slot;
    const uint64_t bit_position = (index % SLOTS_PER_BLOCK) * width;
    const unsigned shift = bit_position % 8;
    const size_t bytes = (width + shift + 7) / 8;
    const qfblock *block = get_block(qf, index / SLOTS_PER_BLOCK, lr);
    uint64_t value = 0;
    memcpy(&value, &block->slots[bit_position / 8], bytes);
    return (value >> shift) & BITMASK(width);
}

static inline void set_slot(const QF *qf, uint64_t index, uint64_t value, qf_lockrange *lr)
{
    const uint64_t width = qf->metadata->bits_per_slot;
    const uint64_t bit_position = (index % SLOTS_PER_BLOCK) * width;
    const unsigned shift = bit_position % 8;
    const size_t bytes = (width + shift + 7) / 8;
    qfblock *block = get_block(qf, index / SLOTS_PER_BLOCK, lr);
    if (lr && !lr->ok)
        return;
    uint8_t *start = &block->slots[bit_position / 8];
    uint64_t current = 0;
    memcpy(&current, start, bytes);
    const uint64_t mask = BITMASK(width) << shift;
    current = (current & ~mask) | ((value << shift) & mask);
    memcpy(start, &current, bytes);
}
