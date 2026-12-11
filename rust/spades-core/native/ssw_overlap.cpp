#include <ssw/ssw_cpp.h>

#include <cstddef>
#include <cstdint>

struct OverlapResult {
    int32_t query_begin;
    int32_t query_end;
    int32_t ref_begin;
    int32_t ref_end;
    size_t matches;
};

extern "C" bool spades_ssw_overlap(const char *query, const char *reference,
                                   int reference_length, OverlapResult *result) noexcept {
    try {
        static const StripedSmithWaterman::Aligner aligner(1, 3, 4, 3);
        const StripedSmithWaterman::Filter filter;
        StripedSmithWaterman::Alignment alignment;
        if (!aligner.Align(query, reference, reference_length, filter, &alignment)
            || alignment.sw_score == 0) {
            return false;
        }

        size_t matches = 0;
        for (const uint32_t entry : alignment.cigar) {
            if ((entry & 15) == 7) {
                matches += entry >> 4;
            }
        }
        *result = {alignment.query_begin, alignment.query_end,
                   alignment.ref_begin, alignment.ref_end, matches};
        return true;
    } catch (...) {
        return false;
    }
}

struct SswAlignmentResult {
    int32_t query_begin;
    int32_t query_end;
    int32_t ref_begin;
    int32_t ref_end;
    uint16_t score;
    size_t cigar_length;
};

extern "C" StripedSmithWaterman::Aligner *spades_ssw_reference(
        const char *reference, int reference_length, uint8_t match_score,
        uint8_t mismatch_penalty, uint8_t gap_opening, uint8_t gap_extension) noexcept {
    try {
        auto *aligner = new StripedSmithWaterman::Aligner(
            match_score, mismatch_penalty, gap_opening, gap_extension);
        try {
            aligner->SetReferenceSequence(reference, reference_length);
        } catch (...) {
            delete aligner;
            return nullptr;
        }
        return aligner;
    } catch (...) {
        return nullptr;
    }
}

extern "C" bool spades_ssw_align(const StripedSmithWaterman::Aligner *aligner, const char *query,
                                SswAlignmentResult *result, uint32_t *cigar,
                                size_t cigar_capacity) noexcept {
    try {
        const StripedSmithWaterman::Filter filter;
        StripedSmithWaterman::Alignment alignment;
        if (!aligner->Align(query, filter, &alignment) || alignment.cigar.size() > cigar_capacity) {
            return false;
        }
        for (size_t i = 0; i < alignment.cigar.size(); ++i) {
            cigar[i] = alignment.cigar[i];
        }
        *result = {alignment.query_begin, alignment.query_end, alignment.ref_begin, alignment.ref_end,
                   alignment.sw_score, alignment.cigar.size()};
        return true;
    } catch (...) {
        return false;
    }
}

extern "C" void spades_ssw_free_reference(StripedSmithWaterman::Aligner *aligner) noexcept {
    delete aligner;
}
