// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2016-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "bwa/bwa.h"
#include "bwa/bwamem.h"
#include "bwa/rle.h"
#include "bwa/rope.h"

int mem_approx_mapq_se(const mem_opt_t *options, const mem_alnreg_t *alignment);

typedef struct {
    int a, b;
    int o_del, e_del, o_ins, e_ins;
    int pen_clip5, pen_clip3;
    int T, flag, min_seed_len, min_chain_weight;
    float split_factor, mask_level, drop_ratio;
} spades_bwa_options;

typedef struct {
    int64_t ref_begin, ref_end;
    int query_begin, query_end;
    int reference_id, score, secondary;
} spades_bwa_alignment;

#define BWA_ALIGNMENT_OPTIONS(X) \
    X(a) X(b) X(o_del) X(e_del) X(o_ins) X(e_ins) \
    X(pen_clip5) X(pen_clip3) X(T) X(flag) X(min_seed_len) \
    X(min_chain_weight) X(split_factor) X(mask_level) X(drop_ratio)

mem_opt_t *spades_bwa_new_options(spades_bwa_options *values)
{
    mem_opt_t *options = mem_opt_init();
    if (options) {
#define GET_OPTION(field) values->field = options->field;
        BWA_ALIGNMENT_OPTIONS(GET_OPTION)
#undef GET_OPTION
    }
    return options;
}

void spades_bwa_set_options(mem_opt_t *options, const spades_bwa_options *values)
{
#define SET_OPTION(field) options->field = values->field;
    BWA_ALIGNMENT_OPTIONS(SET_OPTION)
#undef SET_OPTION
    bwa_fill_scmat(options->a, options->b, options->mat);
}

#undef BWA_ALIGNMENT_OPTIONS

int64_t spades_bwa_rope_bwt(uint8_t *sequence, int64_t length)
{
    rope_t *rope = rope_init(ROPE_DEF_MAX_NODES, ROPE_DEF_BLOCK_LEN);
    if (!rope)
        return -1;

    int64_t primary = 0;
    for (int64_t i = length; i > 0; --i) {
        int base = sequence[i - 1] + 1;
        primary = rope_insert_run(rope, primary, base, 1, NULL) + 1;
        while (--base >= 0)
            primary += rope->c[base];
    }

    rpitr_t iterator;
    rope_itr_first(rope, &iterator);
    int64_t position = 0;
    const uint8_t *block;
    while ((block = rope_itr_next_block(&iterator)) != NULL) {
        const uint8_t *cursor = block + 2;
        const uint8_t *end = cursor + *rle_nptr(block);
        while (cursor < end) {
            int base = 0;
            int64_t size;
            rle_dec1(cursor, base, size);
            if (size < 0 || size > length + 1 - position) {
                rope_destroy(rope);
                return -1;
            }
            memset(sequence + position, (uint8_t)(base - 1), size);
            position += size;
        }
    }
    rope_destroy(rope);
    return primary;
}

bwaidx_t *spades_bwa_new_index(
    int64_t reference_len,
    const uint8_t *reference_pac,
    int n_references,
    const int *reference_lengths,
    uint64_t primary,
    const uint64_t *cumulative,
    const uint32_t *packed_bwt)
{
    bwaidx_t *index = calloc(1, sizeof(*index));
    if (!index)
        return NULL;

    index->bwt = calloc(1, sizeof(*index->bwt));
    index->bns = calloc(1, sizeof(*index->bns));
    size_t pac_size = ((size_t)reference_len + 3) / 4;
    index->pac = malloc(pac_size);
    if (!index->bwt || !index->bns || !index->pac)
        goto allocation_failed;

    bwt_t *bwt = index->bwt;
    bwt->primary = primary;
    memcpy(bwt->L2, cumulative, sizeof(bwt->L2));
    bwt->seq_len = (uint64_t)reference_len * 2;
    bwt->bwt_size = (bwt->seq_len + 15) / 16;
    bwt->bwt = malloc(bwt->bwt_size * sizeof(*bwt->bwt));
    if (!bwt->bwt)
        goto allocation_failed;
    memcpy(bwt->bwt, packed_bwt, bwt->bwt_size * sizeof(*bwt->bwt));

    bntseq_t *bns = index->bns;
    bns->l_pac = reference_len;
    bns->seed = 11;
    bns->n_seqs = n_references;
    bns->anns = calloc(n_references, sizeof(*bns->anns));
    if (!bns->anns)
        goto allocation_failed;
    int64_t offset = 0;
    for (int i = 0; i < n_references; ++i) {
        bns->anns[i].offset = offset;
        bns->anns[i].len = reference_lengths[i];
        offset += reference_lengths[i];
    }

    bwt_bwtupdate_core(bwt);
    bwt_cal_sa(bwt, 32);
    bwt_gen_cnt_table(bwt);
    memcpy(index->pac, reference_pac, pac_size);
    return index;

allocation_failed:
    bwa_idx_destroy(index);
    return NULL;
}

mem_alnreg_t *spades_bwa_align(
    const mem_opt_t *options,
    const bwaidx_t *index,
    int read_len,
    char *read,
    size_t *count)
{
    mem_alnreg_v regions = mem_align1_bin(
        options, index->bwt, index->bns, index->pac, read_len, read);
    *count = regions.n;
    return regions.a;
}

spades_bwa_alignment spades_bwa_alignment_at(const mem_alnreg_t *regions, size_t index)
{
    const mem_alnreg_t *region = &regions[index];
    return (spades_bwa_alignment){
        .ref_begin = region->rb,
        .ref_end = region->re,
        .query_begin = region->qb,
        .query_end = region->qe,
        .reference_id = region->rid,
        .score = region->score,
        .secondary = region->secondary,
    };
}

int spades_bwa_mapping_quality(const mem_opt_t *options, const mem_alnreg_t *regions, size_t index)
{
    return mem_approx_mapq_se(options, &regions[index]);
}
