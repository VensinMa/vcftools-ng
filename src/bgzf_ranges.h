#pragma once

#include "thread_start.h"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

namespace vcftools_ng::input {

// A full scan only needs the length chain, not genomic coordinates.
// HTSlib still inflates and checks the payload of every block.
inline unsigned bgzf_block_bytes(const unsigned char* h) {
    if (!h || h[0] != 31 || h[1] != 139 || h[2] != 8 || h[3] != 4 ||
        h[10] != 6 || h[11] || h[12] != 'B' || h[13] != 'C' ||
        h[14] != 2 || h[15]) {
        return 0;
    }
    return 1u + h[16] + 256u * h[17];
}

struct BgzfSpan {
    std::vector<std::int64_t> starts;
    std::uint64_t end = 0;

    // Walk to the first block at or beyond the cut. A normal shard spans
    // 128 blocks (at most 8 MiB before line alignment). Coalesce on huge
    // inputs to bound the number of ordered completion slots.
    template<class ReadHeader>
    void scan(std::uint64_t size, std::int64_t first, std::uint64_t cut,
              std::size_t slots, ReadHeader read_header) {
        std::uint64_t stride = 128;
        std::uint64_t block = 0;
        auto offset = static_cast<std::uint64_t>(first) >> 16;
        starts.push_back(first);
        while (offset < cut) {
            const auto bytes = size - offset < 18 ? 0 : bgzf_block_bytes(read_header(offset));
            if (bytes < 28 || bytes > size - offset) {
                starts.clear();
                return;
            }
            offset += bytes;
            if (++block == stride && offset < cut && size - offset > 28) {
                if (starts.size() == slots) {
                    for (std::size_t i = 1; i < slots / 2; ++i) {
                        starts[i] = starts[2 * i];
                    }
                    starts.resize(slots / 2);
                    stride *= 2;
                }
                starts.push_back(static_cast<std::int64_t>(offset << 16));
                block = 0;
            }
        }
        end = offset;
    }
};

inline constexpr std::size_t max_bgzf_ranges = 65536;

// Guess only where to start an independent scan. A matching header inside
// compressed data cannot establish a boundary: every guess must be reached
// exactly by following BSIZE from the previous span, back to #CHROM.
inline std::int64_t first_bgzf_candidate(const unsigned char* data, std::uint64_t begin,
                                         std::uint64_t size) {
    const auto stop = std::min(begin + 65536, size - 17);
    while (begin < stop) {
        const auto* h = static_cast<const unsigned char*>(
            std::memchr(data + begin, 31, stop - begin));
        if (!h) {
            break;
        }
        begin = h - data;
        if (bgzf_block_bytes(h) >= 28) {
            return static_cast<std::int64_t>(begin << 16);
        }
        ++begin;
    }
    return -1;
}

// Only a cached mapping uses speculative starts. Span boundaries and the
// returned shard layout are independent of worker scheduling and CPU count.
// The caller retries a single exact chain on any mismatch.
template<class Release>
std::vector<std::int64_t> parallel_bgzf_ranges(
    const unsigned char* data, std::uint64_t size, std::int64_t first,
    unsigned budget, Release release) {
    constexpr std::uint64_t mib = 1024 * 1024;
    const auto start_offset = static_cast<std::uint64_t>(first) >> 16;
    if (!data || first < 0 || start_offset >= size || budget < 2) {
        return {};
    }
    const auto base = start_offset / mib * mib;
    if (size - base < 64 * mib) {
        return {};
    }
    // Plan shorter spans in parallel and release each completed part of
    // the mapping promptly. The reader stride remains 128 BGZF blocks.
    const auto count = std::min<std::uint64_t>((size - base) / (8 * mib), 1024);
    // Spread whole-MiB remainders over the first spans. Rounding every
    // width down and appending the difference to the last span can leave
    // one worker with almost 1 GiB of extra serial header scanning.
    const auto units = (size - base) / mib;
    const auto width = units / count;
    const auto extra = units % count;
    const auto boundary = [=](std::uint64_t i) {
        return i == count ? size : base + (i * width + std::min(i, extra)) * mib;
    };
    const auto slots = max_bgzf_ranges / count / 2 * 2;
    std::vector<BgzfSpan> spans(count);
    // Allocate up front so no worker needs to allocate or throw.
    for (auto& span : spans) {
        span.starts.reserve(slots);
    }
    std::atomic<std::size_t> next{0};
    const auto scan = [&](unsigned) {
        for (;;) {
            const auto i = next.fetch_add(1, std::memory_order_relaxed);
            if (i >= count) {
                return;
            }
            const auto begin = boundary(i);
            const auto cut = boundary(i + 1);
            const auto start = i ? first_bgzf_candidate(data, begin, size) : first;
            if (start >= 0) {
                spans[i].scan(size, start, cut, slots,
                              [data](std::uint64_t p) { return data + p; });
            }
            release(begin, cut);
        }
    };
    std::vector<std::thread> workers;
    const auto n = std::min<unsigned>({budget, static_cast<unsigned>(count), 48u});
    threads::start_pool(workers, n - 1, "bgzf-planner", [&] { next.store(count); }, scan);
    scan(0);
    for (auto& worker : workers) {
        worker.join();
    }
    std::vector<std::int64_t> starts;
    auto expected = first;
    for (const auto& span : spans) {
        if (span.starts.empty() || span.starts.front() != expected) {
            return {};
        }
        starts.insert(starts.end(), span.starts.begin(), span.starts.end());
        expected = static_cast<std::int64_t>(span.end << 16);
    }
    return starts;
}

}  // namespace vcftools_ng::input
