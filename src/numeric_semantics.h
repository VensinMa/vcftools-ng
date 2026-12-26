#pragma once

#include <cstdint>
#include <limits>
#include <stdexcept>

namespace vcftools_ng {

// VCFtools 0.1.17 exposes unsigned-32-bit wrapping in --site-depth and
// --site-mean-depth. The low 32 bits of each checked integer sum
// are identical to accumulating in uint32_t, including squared values.
class DepthAccumulator {
public:
    void add(std::uint32_t depth) {
        const std::uint64_t square =
            static_cast<std::uint64_t>(depth) * depth;

        if (corrected_sum_ >
            std::numeric_limits<std::uint64_t>::max() - depth) {
            throw std::overflow_error(
                "Corrected site-depth sum exceeds 64-bit range");
        }
        if (corrected_sumsq_ >
            std::numeric_limits<std::uint64_t>::max() - square) {
            throw std::overflow_error(
                "Corrected site-depth sum of squares exceeds 64-bit range");
        }
        corrected_sum_ += depth;
        corrected_sumsq_ += square;
        if (count_ == std::numeric_limits<std::uint64_t>::max()) {
            throw std::overflow_error(
                "Corrected site-depth observation count exceeds 64-bit range");
        }
        ++count_;
    }

    [[nodiscard]] std::uint32_t legacy_sum() const noexcept {
        return static_cast<std::uint32_t>(corrected_sum_);
    }
    [[nodiscard]] std::uint32_t legacy_sumsq() const noexcept {
        return static_cast<std::uint32_t>(corrected_sumsq_);
    }
    [[nodiscard]] std::uint64_t corrected_sum() const noexcept {
        return corrected_sum_;
    }
    [[nodiscard]] std::uint64_t corrected_sumsq() const noexcept {
        return corrected_sumsq_;
    }
    [[nodiscard]] std::uint64_t count() const noexcept {
        return count_;
    }

private:
    std::uint64_t corrected_sum_ = 0;
    std::uint64_t corrected_sumsq_ = 0;
    std::uint64_t count_ = 0;
};

}  // namespace vcftools_ng
