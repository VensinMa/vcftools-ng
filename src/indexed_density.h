#pragma once

#include <htslib/tbx.h>
#include <htslib/vcf.h>

#include <algorithm>
#include <cstdint>
#include <memory>
#include <vector>

namespace vcftools_ng::density {

constexpr hts_pos_t tile = 1 << 14;
constexpr std::size_t max_probes = 65536;

inline hts_itr_t* query(tbx_t* index, int tid, hts_pos_t begin, hts_pos_t end) {
    return tbx_itr_queryi(index, tid, begin, end);
}

inline hts_itr_t* query(hts_idx_t* index, int tid, hts_pos_t begin, hts_pos_t end) {
    return bcf_itr_queryi(index, tid, begin, end);
}

// Estimate relative work from indexed BGZF virtual spans. Empty intervals
// cost nothing, and overlapping chunks (e.g. a long REF) count only once.
// The index is a scheduling hint. Starts always begin at zero and the last
// shard retains the open-ended tail, including telomeric records.
template<typename Index>
inline std::vector<hts_pos_t> starts(
    Index* index, int tid, hts_pos_t length, std::size_t windows,
    std::size_t& remaining_probes, bool only_skewed = false) {
    if (length <= 0 || length == HTS_POS_MAX || windows < 2 || !remaining_probes) {
        return {};
    }
    const auto tiles = static_cast<std::size_t>(1 + (length - 1) / tile);
    // Bound planning time even for very long chromosomes and sparse headers.
    const auto step = 1 + (tiles - 1) / 16384;
    const auto bins = 1 + (tiles - 1) / step;
    if (bins < windows || bins > remaining_probes) {
        return {};
    }
    remaining_probes -= bins;
    std::vector<std::uint64_t> prefix(bins + 1);
    std::uint64_t previous = 0;
    const auto width = static_cast<hts_pos_t>(step) * tile;
    for (std::size_t i = 0; i < bins; ++i) {
        const auto begin = static_cast<hts_pos_t>(i) * width;
        const auto end = i + 1 == bins ? length : begin + width;
        std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> it(
            query(index, tid, begin, end), hts_itr_destroy);
        if (!it) {
            return {};
        }
        prefix[i + 1] = prefix[i];
        for (int j = 0; j < it->n_off; ++j) {
            const auto lo = std::max(previous, it->off[j].u);
            const auto hi = it->off[j].v;
            if (hi > lo) {
                prefix[i + 1] += hi - lo;
                previous = hi;
            }
        }
    }
    const auto total = prefix.back();
    if (!total) {
        return {};
    }
    std::size_t occupied = 0;
    if (only_skewed) {
        // Fused workers already claim whole windows dynamically. Preserve
        // their geometry unless equal-width windows show substantial skew.
        const long double mean = static_cast<long double>(total) / windows;
        long double variance_sum = 0;
        for (std::size_t i = 0; i < windows; ++i) {
            const auto weight = prefix[(i + 1) * bins / windows] -
                                prefix[i * bins / windows];
            occupied += weight != 0;
            variance_sum += (weight - mean) * (weight - mean);
        }
        if (variance_sum < 0.16L * windows * mean * mean) {
            return {};
        }
    }

    std::vector<hts_pos_t> result{0};
    result.reserve(windows);
    auto last = prefix.begin();
    for (std::size_t i = 1; i < windows; ++i) {
        // Split near equal percentiles without overflowing total * i.
        const auto target = (total / windows) * i + (total % windows) * i / windows;
        auto cut = std::lower_bound(last, prefix.end(), target);
        if (cut == last) {
            continue;
        }
        if (target - *(cut - 1) <= *cut - target) {
            --cut;
        }
        if (*cut > *last && *cut < total) {
            result.push_back(static_cast<hts_pos_t>(cut - prefix.begin()) * width);
            last = cut;
        }
    }
    // Coarse or repetitive bins may imply many identical cuts. Avoid
    // sacrificing most of the useful parallelism based on this estimate.
    // On a dense prefix or sparse islands the equal-width fallback may
    // leave almost every worker idle. Keep the distinct quantiles if they
    // cover substantially more windows than the fused reader would use.
    const bool improves_coverage = only_skewed && result.size() >= 4 &&
                                   result.size() > occupied * 2;
    if (!improves_coverage && result.size() * 4 < windows * 3) {
        return {};
    }
    return result;
}

}  // namespace vcftools_ng::density
