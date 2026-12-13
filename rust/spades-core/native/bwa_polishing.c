/* Reference packing and batch processing follow BWA's bntseq.c and fastmap.c.
 * BWA is distributed under the MIT license. See the upstream notices.
 */

#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>

#include "bwa/bwa.h"
struct __kstring_t;
#include "bwa/bwamem.h"
#include "kseq.h"

#ifdef _WIN32
#include <wchar.h>
typedef wchar_t path_char;
#define open_gzip(path) gzopen_w((path), "rb")
#define open_sam(path) _wfopen((path), L"wb")
#else
typedef char path_char;
#define open_gzip(path) gzopen((path), "rb")
#define open_sam(path) fopen((path), "wb")
#endif

#ifndef PACKAGE_VERSION
#define PACKAGE_VERSION "0.7.16a-r1185-dirty"
#endif

enum {
    INVALID_SEQUENCE = -1,
    ALLOCATION_FAILED = -2,
    INVALID_OPTIONS = -3
};

/* Vendored kseq expects its input callback to report EOF as zero. Check the
 * underlying zlib error after each record so corrupt streams become errors.
 */
static int read_or_eof(gzFile file, void *buffer, unsigned length)
{
    int count = gzread(file, buffer, length);
    return count < 0 ? 0 : count;
}

KSEQ_INIT(gzFile, read_or_eof)

int is_bwt(uint8_t *sequence, int length);
int64_t spades_bwa_rope_bwt(uint8_t *sequence, int64_t length);
void kt_pipeline(int threads, void *(*step)(void *, int, void *),
                 void *context, int n_steps);

static int io_status(void)
{
    return errno ? errno : EIO;
}

static int read_record(kseq_t *read, int *length)
{
    *length = kseq_read(read);
    int status;
    gzerror(read->f->f, &status);
    if (status == Z_ERRNO)
        return io_status();
    if (status != Z_OK && status != Z_STREAM_END)
        return INVALID_SEQUENCE;
    if (*length < -1 || (*length >= 0 &&
        (read->seq.l > INT_MAX || !read->name.l ||
         memchr(read->name.s, 0, read->name.l) ||
         memchr(read->seq.s, 0, read->seq.l) ||
         (read->qual.l && memchr(read->qual.s, 0, read->qual.l)))))
        return INVALID_SEQUENCE;
    return 0;
}

static char *copy_text(const char *text, size_t length)
{
    char *copy = malloc(length + 1);
    if (copy) {
        if (length)
            memcpy(copy, text, length);
        copy[length] = 0;
    }
    return copy;
}

static void *reserve_array(void *array, size_t *capacity, size_t needed, size_t item_size)
{
    if (needed <= *capacity)
        return array;
    if (needed > SIZE_MAX / item_size)
        return NULL;
    size_t next = needed;
    if (*capacity <= SIZE_MAX / item_size / 2 && *capacity * 2 > needed)
        next = *capacity * 2;
    void *expanded = realloc(array, next * item_size);
    if (!expanded)
        return NULL;
    *capacity = next;
    return expanded;
}

static int pack_reference(gzFile file, bntseq_t *bns, uint8_t **sequence)
{
    kseq_t *read = kseq_init(file);
    size_t contigs = 0, ambiguous = 0, bases = 0;
    int status, length;
    while ((status = read_record(read, &length)) == 0 && length >= 0) {
        if (!length || bns->n_seqs == INT32_MAX ||
            (uint64_t)bns->l_pac + (unsigned)length > (SIZE_MAX - 1) / 2 ||
            bns->l_pac > INT64_MAX / 2 - length) {
            status = INVALID_SEQUENCE;
            break;
        }
        bntann1_t *annotations = reserve_array(bns->anns, &contigs,
                                              (size_t)bns->n_seqs + 1, sizeof(*bns->anns));
        if (!annotations) {
            status = ALLOCATION_FAILED;
            break;
        }
        bns->anns = annotations;
        uint8_t *expanded = reserve_array(*sequence, &bases,
                                          (size_t)bns->l_pac + length, sizeof(**sequence));
        if (!expanded) {
            status = ALLOCATION_FAILED;
            break;
        }
        *sequence = expanded;

        bntann1_t *contig = &bns->anns[bns->n_seqs++];
        memset(contig, 0, sizeof(*contig));
        contig->offset = bns->l_pac;
        contig->len = length;
        contig->name = copy_text(read->name.s, read->name.l);
        contig->anno = copy_text(read->comment.s, read->comment.l);
        if (!contig->name || !contig->anno) {
            status = ALLOCATION_FAILED;
            break;
        }
        for (int i = 0; i < length; ++i) {
            unsigned char residue = (unsigned char)read->seq.s[i];
            unsigned char code = nst_nt4_table[residue];
            if (code >= 4) {
                if (i > 0 && read->seq.s[i - 1] == (char)residue) {
                    ++bns->ambs[bns->n_holes - 1].len;
                } else {
                    if (bns->n_holes == INT32_MAX) {
                        status = INVALID_SEQUENCE;
                        break;
                    }
                    bntamb1_t *holes = reserve_array(bns->ambs, &ambiguous,
                                                    (size_t)bns->n_holes + 1, sizeof(*bns->ambs));
                    if (!holes) {
                        status = ALLOCATION_FAILED;
                        break;
                    }
                    bns->ambs = holes;
                    bns->ambs[bns->n_holes++] = (bntamb1_t){bns->l_pac + i, 1, (char)residue};
                    ++contig->n_ambs;
                }
                /* Preserve SPAdes's deterministic substitution in BWA's add1. */
                code = i & 3;
            }
            (*sequence)[bns->l_pac + i] = code;
        }
        if (status)
            break;
        bns->l_pac += length;
    }
    kseq_destroy(read);
    if (!status && !bns->l_pac)
        status = INVALID_SEQUENCE;
    if (!status) {
        uint8_t *expanded = reserve_array(*sequence, &bases,
                                          (size_t)bns->l_pac * 2 + 1, sizeof(**sequence));
        if (!expanded)
            status = ALLOCATION_FAILED;
        else
            *sequence = expanded;
    }
    return status;
}

static int build_transform(bwaidx_t *index, uint8_t *sequence)
{
    size_t length = index->bns->l_pac;
    bwt_t *bwt = index->bwt;
    index->pac = calloc(length / 4 + 1, 1);
    if (!index->pac)
        return ALLOCATION_FAILED;
    for (size_t i = 0; i < length; ++i) {
        index->pac[i >> 2] |= sequence[i] << ((3 - (i & 3)) * 2);
        sequence[2 * length - 1 - i] = 3 - sequence[i];
    }
    sequence[2 * length] = 0;
    bwt->seq_len = length * 2;
    bwt->bwt_size = (bwt->seq_len + 15) / 16;
    bwt->bwt = calloc(bwt->bwt_size, sizeof(*bwt->bwt));
    if (!bwt->bwt)
        return ALLOCATION_FAILED;
    for (size_t i = 0; i < length * 2; ++i)
        ++bwt->L2[sequence[i] + 1];
    for (int base = 2; base <= 4; ++base)
        bwt->L2[base] += bwt->L2[base - 1];
    int64_t primary = bwt->seq_len > 50000000
        ? spades_bwa_rope_bwt(sequence, bwt->seq_len)
        : is_bwt(sequence, (int)bwt->seq_len);
    if (primary < 0)
        return ALLOCATION_FAILED;
    bwt->primary = primary;
    for (size_t i = 0; i < length * 2; ++i)
        bwt->bwt[i >> 4] |= (uint32_t)sequence[i] << ((15 - (i & 15)) * 2);
    return 0;
}

int spades_bwa_polishing_build(const path_char *reference, bwaidx_t **result)
{
    *result = NULL;
    gzFile input = open_gzip(reference);
    if (!input)
        return io_status();

    int status = ALLOCATION_FAILED;
    uint8_t *sequence = NULL;
    bwaidx_t *index = calloc(1, sizeof(*index));
    if (index) {
        index->bns = calloc(1, sizeof(*index->bns));
        index->bwt = calloc(1, sizeof(*index->bwt));
        if (index->bns && index->bwt) {
            index->bns->seed = 11;
            status = pack_reference(input, index->bns, &sequence);
            if (!status)
                status = build_transform(index, sequence);
        }
    }
    if (gzclose(input) != Z_OK && !status)
        status = EIO;
    free(sequence);
    if (status) {
        if (index)
            bwa_idx_destroy(index);
        return status;
    }
    bwt_bwtupdate_core(index->bwt);
    bwt_gen_cnt_table(index->bwt);
    bwt_cal_sa(index->bwt, 32);
    *result = index;
    return 0;
}

typedef struct {
    bseq1_t *reads;
    size_t count, capacity;
} read_batch;

typedef struct {
    const bwaidx_t *index;
    kseq_t *first, *second;
    FILE *output;
    mem_opt_t *options;
    int64_t processed;
    int read_status, write_status, ended;
    int chunk_bases;
} mapping;

static void free_batch(read_batch *batch)
{
    for (size_t i = 0; i < batch->count; ++i) {
        bseq1_t *read = &batch->reads[i];
        free(read->name);
        free(read->seq);
        free(read->qual);
        free(read->sam);
    }
    free(batch->reads);
    free(batch);
}

static int add_read(read_batch *batch, const kseq_t *source)
{
    if (memchr(source->seq.s, '-', source->seq.l))
        return INVALID_SEQUENCE;
    bseq1_t *expanded = reserve_array(batch->reads, &batch->capacity,
                                      batch->count + 1, sizeof(*batch->reads));
    if (!expanded)
        return ALLOCATION_FAILED;
    batch->reads = expanded;
    bseq1_t *read = &batch->reads[batch->count];
    memset(read, 0, sizeof(*read));
    read->id = batch->count++;
    read->l_seq = source->seq.l;
    size_t name_length = source->name.l;
    if (name_length > 2 && source->name.s[name_length - 2] == '/' &&
        isdigit((unsigned char)source->name.s[name_length - 1]))
        name_length -= 2;
    read->name = copy_text(source->name.s, name_length);
    read->seq = copy_text(source->seq.s, source->seq.l);
    if (source->qual.l)
        read->qual = copy_text(source->qual.s, source->qual.l);
    if (!read->name || !read->seq || (source->qual.l && !read->qual))
        return ALLOCATION_FAILED;
    return 0;
}

static read_batch *read_next_batch(mapping *run)
{
    if (run->read_status || run->ended)
        return NULL;
    read_batch *batch = calloc(1, sizeof(*batch));
    if (!batch) {
        run->read_status = ALLOCATION_FAILED;
        return NULL;
    }
    int64_t bases = 0;
    while (!run->read_status && (bases < run->chunk_bases || batch->count % 2)) {
        int first, second = 0;
        run->read_status = read_record(run->first, &first);
        if (run->read_status)
            break;
        if (run->second)
            run->read_status = read_record(run->second, &second);
        if (run->read_status)
            break;
        if (first < 0 || second < 0) {
            if (run->second && first >= 0 && second < 0)
                fputs("[W::bseq_read] the 2nd file has fewer sequences.\n", stderr);
            else if (run->second && first < 0 && second >= 0)
                fputs("[W::bseq_read] the 1st file has fewer sequences.\n", stderr);
            run->ended = 1;
            break;
        }
        if (batch->count > INT_MAX - 2) {
            run->read_status = INVALID_SEQUENCE;
            break;
        }
        run->read_status = add_read(batch, run->first);
        if (!run->read_status && run->second)
            run->read_status = add_read(batch, run->second);
        bases += (int64_t)first + second;
    }
    if (run->read_status || !batch->count) {
        free_batch(batch);
        return NULL;
    }
    return batch;
}

static void align_batch(mapping *run, read_batch *batch)
{
    const bwaidx_t *idx = run->index;
    mem_opt_t *opt = run->options;
    if (opt->flag & MEM_F_SMARTPE) {
        bseq1_t *separate[2];
        int counts[2];
        mem_opt_t options = *opt;
        bseq_classify(batch->count, batch->reads, counts, separate);
        for (int paired = 0; paired < 2; ++paired) {
            if (paired)
                options.flag |= MEM_F_PE;
            else
                options.flag &= ~MEM_F_PE;
            if (counts[paired])
                mem_process_seqs(&options, idx->bwt, idx->bns, idx->pac,
                                 run->processed + (paired ? counts[0] : 0),
                                 counts[paired], separate[paired], NULL);
            for (int i = 0; i < counts[paired]; ++i) {
                bseq1_t *read = &separate[paired][i];
                batch->reads[read->id].sam = read->sam;
            }
            free(separate[paired]);
        }
    } else {
        mem_process_seqs(opt, idx->bwt, idx->bns, idx->pac, run->processed,
                         batch->count, batch->reads, NULL);
    }
    run->processed += batch->count;
}

static void *mapping_step(void *context, int step, void *payload)
{
    mapping *run = context;
    read_batch *batch = payload;
    if (step == 0)
        return read_next_batch(run);
    if (step == 1) {
        align_batch(run, batch);
        return batch;
    }
    for (size_t i = 0; i < batch->count && !run->write_status; ++i) {
        const char *sam = batch->reads[i].sam;
        if (sam && fputs(sam, run->output) == EOF)
            run->write_status = io_status();
    }
    free_batch(batch);
    return NULL;
}

static int write_header(const bntseq_t *reference, FILE *file)
{
    for (int i = 0; i < reference->n_seqs; ++i) {
        const bntann1_t *contig = &reference->anns[i];
        if (fprintf(file, "@SQ\tSN:%s\tLN:%d\n", contig->name, contig->len) < 0)
            return io_status();
    }
    if (fprintf(file, "@PG\tID:bwa\tPN:bwa\tVN:%s\n", PACKAGE_VERSION) < 0)
        return io_status();
    return 0;
}

int spades_bwa_polishing_map(const bwaidx_t *index, const path_char *first,
                            const path_char *second, int interlaced, int threads,
                            const path_char *output)
{
    mapping run = {0};
    run.index = index;
    run.options = mem_opt_init();
    if (!run.options)
        return ALLOCATION_FAILED;
    int status = INVALID_OPTIONS;
    gzFile input1 = NULL, input2 = NULL;
    if (threads <= 0 || threads > INT_MAX / run.options->chunk_size ||
        (interlaced && second))
        goto cleanup;

    run.options->n_threads = threads;
    run.chunk_bases = run.options->chunk_size * threads;
    if (interlaced)
        run.options->flag |= MEM_F_PE | MEM_F_SMARTPE;
    else if (second)
        run.options->flag |= MEM_F_PE;
    bwa_fill_scmat(run.options->a, run.options->b, run.options->mat);
    if (!(input1 = open_gzip(first)) || (second && !(input2 = open_gzip(second))) ||
        !(run.output = open_sam(output))) {
        status = io_status();
        goto cleanup;
    }
    run.first = kseq_init(input1);
    if (input2)
        run.second = kseq_init(input2);

    status = write_header(index->bns, run.output);
    if (!status) {
        kt_pipeline(2, mapping_step, &run, 3);
        status = run.read_status ? run.read_status : run.write_status;
    }

cleanup:
    kseq_destroy(run.first);
    kseq_destroy(run.second);
    if (input1 && gzclose(input1) != Z_OK && !status)
        status = EIO;
    if (input2 && gzclose(input2) != Z_OK && !status)
        status = EIO;
    if (run.output && fclose(run.output) != 0 && !status)
        status = io_status();
    free(run.options);
    return status;
}
