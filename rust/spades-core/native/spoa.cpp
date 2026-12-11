// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <new>
#include <string>
#include <vector>

#include <spoa/spoa.hpp>

extern "C" int spades_spoa_consensus(
    const char *const *sequences,
    const std::size_t *lengths,
    std::size_t count,
    const std::int8_t *scores,
    char **consensus,
    std::uint32_t **coverage,
    std::size_t *length) noexcept
{
    *consensus = nullptr;
    *coverage = nullptr;
    *length = 0;
    try {
        auto engine = spoa::AlignmentEngine::Create(
            spoa::AlignmentType::kNW,
            scores[0], scores[1], scores[2], scores[3], scores[4], scores[5]);
        spoa::Graph graph{};
        for (std::size_t i = 0; i < count; ++i) {
            if (lengths[i] > std::numeric_limits<std::uint32_t>::max())
                return 3;
            std::string sequence(sequences[i], lengths[i]);
            auto alignment = engine->Align(sequence, graph);
            graph.AddAlignment(alignment, sequence);
        }

        std::vector<std::uint32_t> summary;
        std::string result = graph.GenerateConsensus(&summary);
        if (result.empty())
            return 0;
        if (summary.size() != result.size())
            return 2;

        auto *bases = static_cast<char *>(std::malloc(result.size()));
        auto *depth = static_cast<std::uint32_t *>(
            std::malloc(summary.size() * sizeof(std::uint32_t)));
        if (!bases || !depth) {
            std::free(bases);
            std::free(depth);
            return 1;
        }
        std::memcpy(bases, result.data(), result.size());
        std::memcpy(depth, summary.data(), summary.size() * sizeof(std::uint32_t));
        *consensus = bases;
        *coverage = depth;
        *length = result.size();
        return 0;
    } catch (const std::bad_alloc &) {
        return 1;
    } catch (...) {
        return 2;
    }
}
