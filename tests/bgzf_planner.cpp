#include "bgzf_ranges.h"

#include <array>
#include <atomic>
#include <iostream>
#include <stdexcept>

namespace {

void require(bool ok, const char* message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

constexpr std::size_t mib = 1024 * 1024;

// Only the first 18 bytes determine block lengths. The CLI tests separately
// exercise decompression, CRC failures and end-of-line semantics via HTSlib.
void header(unsigned char* h, unsigned bytes) {
    constexpr std::array<unsigned char, 16> prefix{
        31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 'B', 'C', 2, 0};
    std::copy(prefix.begin(), prefix.end(), h);
    h[16] = static_cast<unsigned char>(bytes - 1);
    h[17] = static_cast<unsigned char>((bytes - 1) >> 8);
}

}  // namespace

int main() {
    using namespace vcftools_ng::input;
    constexpr std::size_t offset = 91;
    constexpr std::int64_t first = (offset << 16) + 41;
    std::vector<unsigned char> data(offset + 96 * mib + 28);
    for (auto i = offset; i < data.size() - 28; i += 65536) {
        header(&data[i], 65536);
    }
    header(&data[data.size() - 28], 28);
    std::atomic<std::uint64_t> released{0};
    std::atomic<unsigned> spans{0};
    const auto release = [&](std::uint64_t start, std::uint64_t end) {
        released.fetch_add(end - start, std::memory_order_relaxed);
        spans.fetch_add(1, std::memory_order_relaxed);
    };
    auto plan = [&](unsigned threads) {
        released.store(0);
        spans.store(0);
        return parallel_bgzf_ranges(data.data(), data.size(), first, threads, release);
    };
    require(plan(1).empty() && spans == 0, "parallel planning on one CPU");
    require(parallel_bgzf_ranges(data.data(), data.size(), -1, 4, release).empty() &&
            parallel_bgzf_ranges(data.data(), data.size(), 128LL * mib << 16, 4, release).empty() &&
            spans == 0, "planned from an invalid virtual offset");
    require(parallel_bgzf_ranges(data.data(), 63 * mib, first, 96, release).empty() &&
            spans == 0, "parallel planning of a small input");
    const auto reference = plan(2);
    require(reference.size() == 12 && reference.front() == first, "bad virtual offset");
    require(released == data.size() && spans == 12, "incomplete planner span release");
    for (std::size_t i = 1; i < reference.size(); ++i) {
        require(reference[i] == static_cast<std::int64_t>((offset + 8 * mib * i) << 16),
                "gap between spans");
    }
    require(plan(96) == reference, "layout varies with worker count");
    require(released == data.size() && spans == 12, "planner spans vary with worker count");
    // Eleven 8 MiB spans leave seven whole MiB. A naive rounded width
    // would put all seven in the final span instead of distributing them.
    constexpr auto uneven = 95 * mib + offset;
    std::array<std::uint64_t, 96> lengths{};
    const auto cuts = parallel_bgzf_ranges(
        data.data(), uneven, first, 4, [&](std::uint64_t begin, std::uint64_t end) {
            lengths[begin / mib] = end - begin;
        });
    require(!cuts.empty() && cuts.front() == first, "unbalanced span seams");
    std::uint64_t cursor = 0;
    for (unsigned i = 0; i < 11; ++i) {
        const auto length = lengths.at(cursor / mib);
        require(length >= 8 * mib && length <= 9 * mib, "oversized final planner span");
        cursor += length;
    }
    require(cursor == uneven, "planner lost the partial final MiB");
    // This fake header is inside a payload and points to the true next
    // block. Its local chain is valid but its left seam does not connect.
    header(&data[32 * mib], offset);
    require(plan(8).empty(), "accepted a false block boundary");
    const auto read = [&](std::uint64_t at) { return data.data() + at; };
    BgzfSpan exact;
    exact.scan(data.size(), first, data.size(), max_bgzf_ranges, read);
    require(exact.starts == reference, "sequential fallback failed");
    BgzfSpan compact;
    compact.scan(data.size(), first, data.size(), 4, read);
    require(compact.starts.size() == 3 && compact.starts[1] == reference[4] &&
            compact.starts[2] == reference[8], "coalescing lost coverage");
    BgzfSpan truncated;
    truncated.scan(data.size() - 1, first, data.size() - 1, max_bgzf_ranges, read);
    require(truncated.starts.empty(), "accepted incomplete final block");
    std::cout << "BGZF planner seams and fallback passed\n";
}
