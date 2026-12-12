// C ABI adapter for the BooPHF header vendored by SPAdes.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <ios>
#include <istream>
#include <limits>
#include <memory>
#include <new>
#include <ostream>
#include <streambuf>
#include <utility>
#include <vector>

#include "boomphf/BooPHF.h"
#ifdef SPADES_BOOPHF_POPCNT
#include <cpuid.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif
#define XXH_INLINE_ALL
#include "xxh/xxhash.h"

extern "C" {
using ReadCallback = int (*)(void *, unsigned char *, std::size_t);
using WriteCallback = int (*)(void *, const unsigned char *, std::size_t);

struct PackedRange {
    const unsigned char *data;
    std::size_t size;
    std::size_t record_bytes;
};
}

namespace {

enum Status : int { ok, stream_error, invalid_archive, out_of_memory, native_error };

constexpr double build_gamma = 4.0;
constexpr int default_levels = 25;

#ifdef SPADES_BOOPHF_POPCNT
const bool use_popcnt = []() {
    unsigned eax, ebx, ecx, edx;
    return __get_cpuid(1, &eax, &ebx, &ecx, &edx) && (ecx & bit_POPCNT) != 0;
}();
#endif

struct Record {
    const unsigned char *data;
    std::size_t size;
};

struct RecordHasher {
    std::pair<std::uint64_t, std::uint64_t> operator()(const Record &record) const {
        const auto hash = XXH3_128bits(record.data, record.size);
        return {hash.high64, hash.low64};
    }
};

class RecordIterator {
  public:
    RecordIterator(const unsigned char *data, std::size_t record_bytes)
            : data_(data), record_bytes_(record_bytes) {}

    Record operator*() const { return {data_, record_bytes_}; }

    RecordIterator &operator++() {
        data_ += record_bytes_;
        return *this;
    }

    bool operator!=(const RecordIterator &other) const { return data_ != other.data_; }

  private:
    const unsigned char *data_;
    std::size_t record_bytes_;
};

using NativeMphf = boomphf::mphf<RecordHasher>;

unsigned build_threads(unsigned requested, std::size_t ranges) {
#ifdef _OPENMP
    // Rust can call the single-range builder concurrently. Avoid starting
    // another team when the caller already runs inside an OpenMP team.
    if (!omp_in_parallel()) {
        return static_cast<unsigned>(std::min<std::size_t>({
            requested, ranges, std::numeric_limits<int>::max(),
        }));
    }
#else
    (void) requested;
    (void) ranges;
#endif
    return 1;
}

struct Header {
    double gamma = build_gamma;
    int levels = default_levels;
    std::uint64_t last_rank = 0;
    std::uint64_t size = 0;
};

struct Handle {
    std::unique_ptr<NativeMphf> mphf;
    Header empty_header;
};

class OutputBuffer : public std::streambuf {
  public:
    OutputBuffer(void *context, WriteCallback callback) : context_(context), callback_(callback) {}

  protected:
    std::streamsize xsputn(const char *source, std::streamsize count) override {
        if (count <= 0)
            return 0;
        const auto *bytes = reinterpret_cast<const unsigned char *>(source);
        return callback_(context_, bytes, static_cast<std::size_t>(count)) ? 0 : count;
    }

  private:
    void *context_;
    WriteCallback callback_;
};

template<class T>
T read_value(const char *source) {
    T value;
    std::memcpy(&value, source, sizeof(value));
    return value;
}

// Bound each native allocation and lookup window by the shape written by
// BooPHF::save. The native loader still consumes the original archive bytes.
class InputBuffer : public std::streambuf {
  public:
    InputBuffer(void *context, ReadCallback callback) : context_(context), callback_(callback) {}

    Status read_header() {
        if (!read(&header_.gamma, sizeof(header_.gamma))
            || !read(&header_.levels, sizeof(header_.levels))
            || !read(&header_.last_rank, sizeof(header_.last_rank))
            || !read(&header_.size, sizeof(header_.size)))
            return stream_error;

        const double slots = std::ceil(static_cast<double>(header_.size) * header_.gamma);
        if (!std::isfinite(header_.gamma) || header_.gamma < 1.0
            || header_.levels < 1 || header_.levels > static_cast<int>(domains_.size())
            || (header_.size != 0 && header_.last_rank > header_.size)
            || slots >= static_cast<double>(std::numeric_limits<std::ptrdiff_t>::max()))
            return invalid_archive;

        if (header_.size != 0) {
            const double n = header_.gamma * static_cast<double>(header_.size);
            const double probability = 1.0 - std::pow((n - 1) / n, header_.size - 1);
            auto domain = static_cast<std::uint64_t>(slots);
            for (int i = 0; i < header_.levels; ++i) {
                const auto scaled = static_cast<std::uint64_t>(domain * std::pow(probability, i));
                const auto rounded = ((scaled + 63) / 64) * 64;
                domains_[i] = rounded == 0 ? 64 : rounded;
            }
        }
        return ok;
    }

    Status read_empty() {
        std::size_t final_count;
        if (!read(&final_count, sizeof(final_count)))
            return stream_error;
        return final_count == 0 ? ok : invalid_archive;
    }

    const Header &header() const { return header_; }
    bool invalid() const { return invalid_; }
    bool done() const { return phase_ == Phase::done; }

  protected:
    std::streamsize xsgetn(char *dest, std::streamsize count) override {
        if (count <= 0)
            return 0;
        switch (phase_) {
        case Phase::gamma:
            return replay(dest, count, header_.gamma, Phase::levels);
        case Phase::levels:
            return replay(dest, count, header_.levels, Phase::last_rank);
        case Phase::last_rank:
            return replay(dest, count, header_.last_rank, Phase::size);
        case Phase::size:
            return replay(dest, count, header_.size, Phase::bit_size);
        case Phase::bit_size:
            return expect(dest, count, domains_[level_], Phase::word_count);
        case Phase::word_count:
            return expect(dest, count, words(), Phase::words);
        case Phase::words:
            return payload(dest, count, words() * sizeof(std::uint64_t), Phase::rank_count);
        case Phase::rank_count:
            return expect(dest, count, ranks(), Phase::ranks);
        case Phase::ranks: {
            const auto ranks_read = ranks();
            const auto next = ++level_ == header_.levels ? Phase::final_count : Phase::bit_size;
            const auto result = payload(dest, count, ranks_read * sizeof(std::uint64_t), next);
            if (result != count)
                return result;
            for (std::size_t i = 0; i < ranks_read; ++i) {
                if (read_value<std::uint64_t>(dest + i * sizeof(std::uint64_t)) > header_.size)
                    return reject();
            }
            return result;
        }
        case Phase::final_count:
            if (static_cast<std::size_t>(count) != sizeof(std::size_t))
                return reject();
            if (!read(dest, sizeof(std::size_t)))
                return 0;
            remaining_ = read_value<std::size_t>(dest);
            if (remaining_ > header_.size || remaining_ > std::numeric_limits<unsigned>::max())
                return reject();
            phase_ = remaining_ == 0 ? Phase::done : Phase::final_key;
            return count;
        case Phase::final_key:
            return payload(dest, count, sizeof(boomphf::internal_hash_t), Phase::final_value);
        case Phase::final_value: {
            const auto next = --remaining_ == 0 ? Phase::done : Phase::final_key;
            const auto result = payload(dest, count, sizeof(std::uint64_t), next);
            if (result != count)
                return result;
            const auto idx = read_value<std::uint64_t>(dest);
            return (idx < header_.size || idx == NativeMphf::NOT_FOUND) ? result : reject();
        }
        case Phase::done:
            return reject();
        }
        return reject();
    }

  private:
    enum class Phase {
        gamma, levels, last_rank, size, bit_size, word_count, words,
        rank_count, ranks, final_count, final_key, final_value, done
    };

    bool read(void *dest, std::size_t count) {
        return dest && callback_(context_, static_cast<unsigned char *>(dest), count) == 0;
    }

    std::streamsize reject() {
        invalid_ = true;
        return 0;
    }

    std::uint64_t words() const { return domains_[level_] / 64 + 1; }
    std::size_t ranks() const { return static_cast<std::size_t>(domains_[level_] / 512 + 1); }

    template<class T>
    std::streamsize replay(char *dest, std::streamsize count, T value, Phase next) {
        if (static_cast<std::size_t>(count) != sizeof(T))
            return reject();
        std::memcpy(dest, &value, sizeof(T));
        phase_ = next;
        return count;
    }

    template<class T>
    std::streamsize expect(char *dest, std::streamsize count, T value, Phase next) {
        const auto result = payload(dest, count, sizeof(T), next);
        if (result != count)
            return result;
        return read_value<T>(dest) == value ? result : reject();
    }

    std::streamsize payload(char *dest, std::streamsize count, std::size_t size, Phase next) {
        if (static_cast<std::size_t>(count) != size)
            return reject();
        if (!read(dest, size))
            return 0;
        phase_ = next;
        return count;
    }

    void *context_;
    ReadCallback callback_;
    Header header_;
    std::array<std::uint64_t, 64> domains_{};
    Phase phase_ = Phase::gamma;
    int level_ = 0;
    std::size_t remaining_ = 0;
    bool invalid_ = false;
};

template<class T>
void write_value(std::ostream &stream, const T &value) {
    stream.write(reinterpret_cast<const char *>(&value), sizeof(T));
}

} // namespace

extern "C" int spades_boophf_build(
        const PackedRange *ranges, std::size_t range_count, unsigned threads, void **out) noexcept {
    *out = nullptr;
    try {
        auto handle = std::make_unique<Handle>();
        std::vector<boomphf::iter_range<RecordIterator>> native_ranges;
        native_ranges.reserve(range_count);
        std::size_t total = 0;
        for (std::size_t i = 0; i < range_count; ++i) {
            const auto &range = ranges[i];
            if (range.record_bytes == 0 || range.size % range.record_bytes != 0)
                return native_error;
            const auto records = range.size / range.record_bytes;
            if (records > std::numeric_limits<std::size_t>::max() - total)
                return native_error;
            total += records;
            if (range.size != 0) {
                native_ranges.emplace_back(
                        RecordIterator(range.data, range.record_bytes),
                        RecordIterator(range.data + range.size, range.record_bytes));
            }
        }
        if (total != 0) {
            if (threads == 0 || total >= std::numeric_limits<std::size_t>::max() / 4)
                return native_error;
            handle->mphf = std::make_unique<NativeMphf>(total, NativeMphf::Ignore, build_gamma);
            if (native_ranges.size() == 1)
                handle->mphf->build(native_ranges.front());
            else
                handle->mphf->build(native_ranges, build_threads(threads, native_ranges.size()));
        }
        *out = handle.release();
        return ok;
    } catch (const std::bad_alloc &) {
        return out_of_memory;
    } catch (...) {
        return native_error;
    }
}

extern "C" std::uint64_t spades_boophf_lookup(
        const void *self, std::uint64_t high, std::uint64_t low) noexcept {
    try {
        const auto &handle = *static_cast<const Handle *>(self);
        if (!handle.mphf)
            return NativeMphf::NOT_FOUND;
        const boomphf::hash_pair_t hash{high, low};
#ifdef SPADES_BOOPHF_POPCNT
        const auto idx = use_popcnt ? handle.mphf->lookup_popcnt(hash) : handle.mphf->lookup(hash);
#else
        const auto idx = handle.mphf->lookup(hash);
#endif
        return idx < handle.mphf->size() ? idx : NativeMphf::NOT_FOUND;
    } catch (...) {
        return NativeMphf::NOT_FOUND;
    }
}

extern "C" std::size_t spades_boophf_size(const void *self) noexcept {
    const auto &handle = *static_cast<const Handle *>(self);
    return handle.mphf ? handle.mphf->size() : 0;
}

extern "C" std::size_t spades_boophf_mem_size(const void *self) noexcept {
    const auto &handle = *static_cast<const Handle *>(self);
    return handle.mphf ? handle.mphf->mem_size() : 0;
}

extern "C" int spades_boophf_save(const void *self, void *context, WriteCallback callback) noexcept {
    try {
        OutputBuffer buffer(context, callback);
        std::ostream stream(&buffer);
        stream.exceptions(std::ios::badbit | std::ios::failbit);
        const auto &handle = *static_cast<const Handle *>(self);
        if (handle.mphf) {
            handle.mphf->save(stream);
        } else {
            const auto &header = handle.empty_header;
            write_value(stream, header.gamma);
            write_value(stream, header.levels);
            write_value(stream, header.last_rank);
            write_value(stream, header.size);
            write_value(stream, std::size_t{0});
        }
        return ok;
    } catch (const std::bad_alloc &) {
        return out_of_memory;
    } catch (const std::ios_base::failure &) {
        return stream_error;
    } catch (...) {
        return native_error;
    }
}

extern "C" int spades_boophf_load(void *context, ReadCallback callback, void **out) noexcept {
    *out = nullptr;
    try {
        InputBuffer buffer(context, callback);
        const auto status = buffer.read_header();
        if (status != ok)
            return status;
        auto handle = std::make_unique<Handle>();
        if (buffer.header().size == 0) {
            const auto empty_status = buffer.read_empty();
            if (empty_status != ok)
                return empty_status;
            handle->empty_header = buffer.header();
        } else {
            std::istream stream(&buffer);
            stream.exceptions(std::ios::badbit | std::ios::failbit);
            handle->mphf = std::make_unique<NativeMphf>();
            try {
                handle->mphf->load(stream);
            } catch (const std::ios_base::failure &) {
                return buffer.invalid() ? invalid_archive : stream_error;
            }
            if (!buffer.done())
                return invalid_archive;
        }
        *out = handle.release();
        return ok;
    } catch (const std::bad_alloc &) {
        return out_of_memory;
    } catch (...) {
        return native_error;
    }
}

extern "C" void spades_boophf_drop(void *self) noexcept {
    delete static_cast<Handle *>(self);
}
