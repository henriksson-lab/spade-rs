// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

#include <stdio.h>
#include <stdlib.h>
#include "p7_config.h"
#include "easel.h"
#include "esl_sqio.h"
#include "hmmer.h"

typedef struct {
    P7_HMM *hmm;
    ESL_ALPHABET *alphabet;
} spades_hmm;

typedef struct {
    ESL_ALPHABET *alphabet;
    P7_BG *background;
    P7_BUILDER *builder;
} spades_hmm_builder;

typedef struct {
    P7_PROFILE *profile;
    P7_OPROFILE *optimized;
    P7_BG *background;
    P7_PIPELINE *pipeline;
    P7_TOPHITS *hits;
} spades_hmm_matcher;

typedef struct {
    int acc, noali;
    double e, t, dom_e, dom_t, inc_e, inc_t, incdom_e, incdom_t;
    int cut_ga, cut_nc, cut_tc;
    size_t z;
    int max;
    double f1, f2, f3;
    int nobias;
} spades_hmmer_config;

typedef struct {
    const char *name;
    int reported, included;
    size_t domains;
    const char *accession, *description;
    float score;
    double ln_p;
    unsigned flags;
} spades_hmm_hit;

typedef struct {
    int64_t seq_from, seq_to;
    int hmm_from, hmm_to;
    int reported, included;
    float bitscore, oasc;
    double ln_p;
    int64_t env_from, env_to, target_len;
    int model_len;
} spades_hmm_domain;

int spades_hmmer_init(void) {
    return p7_FLogsumInit();
}

int spades_hmmer_is_eof(int status) {
    return status == eslEOF;
}

int spades_hmmer_is_not_found(int status) {
    return status == eslENOTFOUND;
}

int spades_hmm_open(const char *filename, P7_HMMFILE **file) {
    return p7_hmmfile_Open(filename, NULL, file, NULL);
}

void spades_hmm_close(P7_HMMFILE *file) {
    p7_hmmfile_Close(file);
}

static int wrap_model(P7_HMM *model, ESL_ALPHABET *alphabet, spades_hmm **output) {
    spades_hmm *hmm = malloc(sizeof(*hmm));
    if (hmm == NULL) {
        p7_hmm_Destroy(model);
        esl_alphabet_Destroy(alphabet);
        return eslEMEM;
    }
    hmm->hmm = model;
    hmm->alphabet = alphabet;
    *output = hmm;
    return eslOK;
}

int spades_hmm_read(P7_HMMFILE *file, spades_hmm **output) {
    P7_HMM *model = NULL;
    ESL_ALPHABET *alphabet = NULL;
    int status = p7_hmmfile_Read(file, &alphabet, &model);
    if (status != eslOK) {
        p7_hmm_Destroy(model);
        esl_alphabet_Destroy(alphabet);
        return status;
    }
    return wrap_model(model, alphabet, output);
}

void spades_hmm_drop(spades_hmm *model) {
    p7_hmm_Destroy(model->hmm);
    esl_alphabet_Destroy(model->alphabet);
    free(model);
}

const char *spades_hmm_name(const spades_hmm *model) {
    return model->hmm->name;
}

const char *spades_hmm_accession(const spades_hmm *model) {
    return model->hmm->acc;
}

const char *spades_hmm_description(const spades_hmm *model) {
    return model->hmm->desc;
}

int spades_hmm_length(const spades_hmm *model) {
    return model->hmm->M;
}

int spades_hmm_is_amino(const spades_hmm *model) {
    return model->alphabet->type == eslAMINO;
}

float spades_hmm_ga_cutoff(const spades_hmm *model, int local) {
    return model->hmm->cutoff[local ? p7_GA2 : p7_GA1];
}

const char *spades_hmm_consensus(const spades_hmm *model) {
    return model->hmm->consensus == NULL ? NULL : model->hmm->consensus + 1;
}

int spades_hmm_alphabet_size(const spades_hmm *model) {
    return model->alphabet->K;
}

const ESL_DSQ *spades_hmm_alphabet_input_map(const spades_hmm *model) {
    return model->alphabet->inmap;
}

const float *spades_hmm_transitions(const spades_hmm *model, size_t node) {
    return model->hmm->t[node];
}

const float *spades_hmm_match_emissions(const spades_hmm *model, size_t node) {
    return model->hmm->mat[node];
}

const float *spades_hmm_insert_emissions(const spades_hmm *model, size_t node) {
    return model->hmm->ins[node];
}

int spades_hmm_amino_frequencies(float *frequencies) {
    return p7_AminoFrequencies(frequencies);
}

void spades_hmm_builder_drop(spades_hmm_builder *builder) {
    if (builder == NULL) return;
    if (builder->builder) p7_builder_Destroy(builder->builder);
    if (builder->background) p7_bg_Destroy(builder->background);
    esl_alphabet_Destroy(builder->alphabet);
    free(builder);
}

int spades_hmm_builder_new(int amino, const char *score, double open, double extend,
                          spades_hmm_builder **output) {
    int status = eslEMEM;
    spades_hmm_builder *builder = calloc(1, sizeof(*builder));
    if (builder == NULL) return status;
    builder->alphabet = esl_alphabet_Create(amino ? eslAMINO : eslDNA);
    if (builder->alphabet == NULL) goto error;
    builder->background = p7_bg_Create(builder->alphabet);
    builder->builder = p7_builder_Create(NULL, builder->alphabet);
    if (builder->background == NULL || builder->builder == NULL) goto error;
    status = p7_builder_LoadScoreSystem(builder->builder, score, open, extend, builder->background);
    if (status != eslOK) goto error;

    *output = builder;
    return eslOK;
error:
    spades_hmm_builder_drop(builder);
    return status;
}

int spades_hmm_fasta_open(const char *filename, ESL_SQFILE **output) {
    return esl_sqfile_Open(filename, eslSQFILE_FASTA, NULL, output);
}

void spades_hmm_fasta_close(ESL_SQFILE *file) {
    esl_sqfile_Close(file);
}

int spades_hmm_fasta_read(ESL_SQFILE *file, const spades_hmm_builder *builder, ESL_SQ **output) {
    ESL_SQ *sequence = esl_sq_CreateDigital(builder->alphabet);
    if (sequence == NULL) return eslEMEM;
    int status = esl_sqio_Read(file, sequence);
    if (status != eslOK) {
        esl_sq_Destroy(sequence);
        return status;
    }
    *output = sequence;
    return eslOK;
}

void spades_hmm_sequence_drop(ESL_SQ *sequence) {
    esl_sq_Destroy(sequence);
}

const char *spades_hmm_sequence_name(const ESL_SQ *sequence) {
    return sequence->name;
}

int spades_hmm_sequence_set_name(ESL_SQ *sequence, const char *name) {
    return esl_sq_SetName(sequence, name);
}

int64_t spades_hmm_sequence_length(const ESL_SQ *sequence) {
    return sequence->n;
}

int spades_hmm_build_sequence(spades_hmm_builder *builder, ESL_SQ *sequence, spades_hmm **output) {
    P7_HMM *model = NULL;
    char error[eslERRBUFSIZE];
    int status = p7_SingleBuilder(builder->builder, sequence, builder->background, &model, NULL, NULL, NULL);
    if (status != eslOK) return status;
    status = p7_hmm_Validate(model, error, 1e-5f);
    if (status != eslOK) {
        p7_hmm_Destroy(model);
        return status;
    }
    ESL_ALPHABET *alphabet = esl_alphabet_Create(builder->alphabet->type);
    if (alphabet == NULL) {
        p7_hmm_Destroy(model);
        return eslEMEM;
    }
    model->abc = alphabet;
    return wrap_model(model, alphabet, output);
}

int spades_hmm_build_string(spades_hmm_builder *builder, const char *name, const char *data,
                           const char *description, spades_hmm **output) {
    ESL_SQ *sequence = esl_sq_CreateFrom(name, data, description, NULL, NULL);
    if (sequence == NULL) return eslEMEM;
    int status = esl_sq_Digitize(builder->alphabet, sequence);
    if (status == eslOK) status = spades_hmm_build_sequence(builder, sequence, output);
    esl_sq_Destroy(sequence);
    return status;
}

static void configure_thresholds(P7_PIPELINE *pipeline, const spades_hmmer_config *cfg) {
    pipeline->E = cfg->e;
    pipeline->T = cfg->t > 0.0 ? cfg->t : 0.0;
    pipeline->by_E = cfg->t <= 0.0;
    pipeline->domE = cfg->dom_e;
    pipeline->domT = cfg->dom_t > 0.0 ? cfg->dom_t : 0.0;
    pipeline->dom_by_E = cfg->dom_t <= 0.0;
    pipeline->incE = cfg->inc_e;
    pipeline->incT = cfg->inc_t > 0.0 ? cfg->inc_t : 0.0;
    pipeline->inc_by_E = cfg->inc_t <= 0.0;
    pipeline->incdomE = cfg->incdom_e;
    pipeline->incdomT = cfg->incdom_t > 0.0 ? cfg->incdom_t : 0.0;
    pipeline->incdom_by_E = cfg->incdom_t <= 0.0;
    if (cfg->cut_ga || cfg->cut_nc || cfg->cut_tc) {
        pipeline->T = pipeline->domT = pipeline->incT = pipeline->incdomT = 0.0;
        pipeline->by_E = pipeline->dom_by_E = pipeline->inc_by_E = pipeline->incdom_by_E = FALSE;
        pipeline->use_bit_cutoffs = cfg->cut_tc ? p7H_TC : (cfg->cut_nc ? p7H_NC : p7H_GA);
    }
    if (cfg->z > 0) {
        pipeline->Z = pipeline->domZ = cfg->z;
        pipeline->Z_setby = pipeline->domZ_setby = p7_ZSETBY_OPTION;
    }
    pipeline->show_accessions = cfg->acc;
    pipeline->show_alignments = !cfg->noali;
    pipeline->F1 = ESL_MIN(1.0, cfg->f1);
    pipeline->F2 = ESL_MIN(1.0, cfg->f2);
    pipeline->F3 = ESL_MIN(1.0, cfg->f2);
    if (cfg->max) {
        pipeline->do_max = TRUE;
        pipeline->do_biasfilter = FALSE;
        pipeline->F1 = pipeline->F2 = pipeline->F3 = 1.0;
    }
}

void spades_hmm_matcher_drop(spades_hmm_matcher *matcher) {
    if (matcher == NULL) return;
    if (matcher->hits) p7_tophits_Destroy(matcher->hits);
    if (matcher->pipeline) p7_pipeline_Destroy(matcher->pipeline);
    if (matcher->background) p7_bg_Destroy(matcher->background);
    if (matcher->optimized) p7_oprofile_Destroy(matcher->optimized);
    if (matcher->profile) p7_profile_Destroy(matcher->profile);
    free(matcher);
}

int spades_hmm_matcher_new(const spades_hmm *model, const spades_hmmer_config *cfg, spades_hmm_matcher **output) {
    int status = eslEMEM;
    spades_hmm_matcher *matcher = calloc(1, sizeof(*matcher));
    if (matcher == NULL) return status;

    matcher->profile = p7_profile_Create(model->hmm->M, model->alphabet);
    matcher->optimized = p7_oprofile_Create(model->hmm->M, model->alphabet);
    matcher->background = p7_bg_Create(model->alphabet);
    matcher->pipeline = p7_pipeline_Create(NULL, model->hmm->M, 100, FALSE, p7_SEARCH_SEQS);
    matcher->hits = p7_tophits_Create();
    if (!matcher->profile || !matcher->optimized || !matcher->background || !matcher->pipeline || !matcher->hits) goto error;

    status = p7_ProfileConfig(model->hmm, matcher->background, matcher->profile, 100, p7_LOCAL);
    if (status != eslOK) goto error;
    status = p7_oprofile_Convert(matcher->profile, matcher->optimized);
    if (status != eslOK) goto error;

    matcher->pipeline->do_alignment_score_calc = FALSE;
    matcher->pipeline->do_reseeding = matcher->pipeline->ddef->do_reseeding = FALSE;
    configure_thresholds(matcher->pipeline, cfg);
    // Upstream also proceeds when a sequence-built model lacks GA thresholds.
    p7_pli_NewModel(matcher->pipeline, matcher->optimized, matcher->background);
    *output = matcher;
    return eslOK;
error:
    spades_hmm_matcher_drop(matcher);
    return status;
}

int spades_hmm_match(spades_hmm_matcher *matcher, const char *name,
                    const char *data, const char *description) {
    ESL_SQ *sequence = esl_sq_CreateFrom(name, data, description, NULL, NULL);
    if (sequence == NULL) return eslEMEM;
    int status = esl_sq_Digitize(matcher->optimized->abc, sequence);
    if (status == eslOK) status = p7_pli_NewSeq(matcher->pipeline, sequence);
    if (status == eslOK) status = p7_bg_SetLength(matcher->background, sequence->n);
    if (status == eslOK) status = p7_oprofile_ReconfigLength(matcher->optimized, sequence->n);
    if (status == eslOK) status = p7_Pipeline(
        matcher->pipeline, matcher->optimized, matcher->background, sequence, NULL, matcher->hits);
    int reused = p7_pipeline_Reuse(matcher->pipeline);
    esl_sq_Destroy(sequence);
    return status == eslOK ? reused : status;
}

int spades_hmm_reset_hits(spades_hmm_matcher *matcher) {
    P7_TOPHITS *replacement = p7_tophits_Create();
    if (replacement == NULL) return eslEMEM;
    p7_tophits_Destroy(matcher->hits);
    matcher->hits = replacement;
    return eslOK;
}

int spades_hmm_summarize(spades_hmm_matcher *matcher) {
    int status = p7_tophits_SortBySortkey(matcher->hits);
    if (status != eslOK) return status;
    return p7_tophits_Threshold(matcher->hits, matcher->pipeline);
}

int spades_hmm_write_tabular(spades_hmm_matcher *matcher, const spades_hmm *model,
                            const char *filename, int format) {
    FILE *file = fopen(filename, "w");
    if (file == NULL) return eslESYS;
    char *name = model->hmm->name;
    char *acc = model->hmm->acc;
    int status;
    switch (format) {
        case 0:
            status = p7_tophits_TabularTargets(file, name, acc, matcher->hits, matcher->pipeline, TRUE);
            break;
        case 1:
            status = p7_tophits_TabularDomains(file, name, acc, matcher->hits, matcher->pipeline, TRUE);
            break;
        case 2:
            status = p7_tophits_TabularXfam(file, name, acc, matcher->hits, matcher->pipeline);
            break;
        default:
            status = eslEINVAL;
    }
    int closed = fclose(file);
    return status == eslOK && closed != 0 ? eslEWRITE : status;
}

int spades_hmm_write_debug_stdout(spades_hmm_matcher *matcher) {
    int status = p7_tophits_Targets(stdout, matcher->hits, matcher->pipeline, 120);
    if (status == eslOK) status = p7_tophits_Domains(stdout, matcher->hits, matcher->pipeline, 120);
    if (status == eslOK) status = p7_pli_Statistics(stdout, matcher->pipeline, NULL);
    if (status == eslOK && fflush(stdout) != 0) status = eslEWRITE;
    return status;
}

size_t spades_hmm_hit_count(const spades_hmm_matcher *matcher) {
    return matcher->hits->N;
}

void spades_hmm_hit_at(const spades_hmm_matcher *matcher, size_t index, spades_hmm_hit *output) {
    const P7_HIT *hit = matcher->hits->hit[index];
    output->name = hit->name;
    output->reported = !!(hit->flags & p7_IS_REPORTED);
    output->included = !!(hit->flags & p7_IS_INCLUDED);
    output->domains = hit->ndom;
    output->accession = hit->acc;
    output->description = hit->desc;
    output->score = hit->score;
    output->ln_p = hit->lnP;
    output->flags = hit->flags;
}

void spades_hmm_domain_at(const spades_hmm_matcher *matcher, size_t hit_index, size_t domain_index,
                         spades_hmm_domain *output) {
    const P7_DOMAIN *domain = &matcher->hits->hit[hit_index]->dcl[domain_index];
    const P7_ALIDISPLAY *alignment = domain->ad;
    output->seq_from = alignment->sqfrom;
    output->seq_to = alignment->sqto;
    output->hmm_from = alignment->hmmfrom;
    output->hmm_to = alignment->hmmto;
    output->reported = domain->is_reported;
    output->included = domain->is_included;
    output->bitscore = domain->bitscore;
    output->oasc = domain->oasc;
    output->ln_p = domain->lnP;
    output->env_from = domain->ienv;
    output->env_to = domain->jenv;
    output->target_len = alignment->L;
    output->model_len = alignment->M;
}
