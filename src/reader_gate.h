#pragma once

#include "automatic_cpu.h"

#include <atomic>
#include <chrono>
#include <limits>
#include <mutex>

namespace vcftools_ng::input {

// The ordered consumer checks membership. Only readers that have finished
// a shard can park, so a missing first chunk can never wait on the gate.
// Only default jobs may park. Both explicit and automatic readers can
// distribute their work among local caches inside the startup CPU set.
// Neither the main thread nor another process changes its affinity here.
class ReaderGate {
public:
    ReaderGate(AutomaticCpu* jobs, unsigned workers)
        : jobs_(workers > 1 && jobs && jobs->tracks_readers() ? jobs : nullptr), workers_(workers),
          active_(workers), minimum_(workers), seen_(jobs_ ? workers : 0) {
#if defined(__linux__)
        if (jobs) {
            const auto caches = jobs->reader_caches(workers);
            group_ = reader_groups(caches, workers);
            if (!group_.empty()) {
                seen_.resize(workers);
                cache_masks_.resize(caches.size());
                for (std::size_t i = 0; i < caches.size(); ++i) {
                    CPU_ZERO(&cache_masks_[i]);
                    for (auto cpu : caches[i]) {
                        CPU_SET(cpu, &cache_masks_[i]);
                        ++startup_width_;
                    }
                }
                use_caches_ = true;
                generation_.store(1, std::memory_order_relaxed);
            }
        }
#endif
        poll();
    }

    void admit(unsigned worker) {
        auto n = active_.load(std::memory_order_relaxed);
        while (worker >= n) {
            active_.wait(n, std::memory_order_relaxed);
            n = active_.load(std::memory_order_relaxed);
        }
#if defined(__linux__)
        if (n != stopped && !seen_.empty() && generation_.load(std::memory_order_acquire) != seen_[worker].generation) {
            refresh(worker);
        }
#endif
    }

    void poll() {
        if (!jobs_) {
            return;
        }
        const auto now = Clock::now();
        if (now < next_) {
            return;
        }
        next_ = now + std::chrono::milliseconds(4);
        cpu_layout::Cpus changed;
        const auto width = jobs_->reader_limit(workers_, changed);
#if defined(__linux__)
        if (!changed.empty()) {
            std::lock_guard lock(mutex_);
            CPU_ZERO(&target_);
            for (const auto cpu : changed) {
                CPU_SET(cpu, &target_);
            }
            // A narrower reservation can span only part of the original
            // groups. Give it one common mask until the full set is back.
            use_caches_ = changed.size() == startup_width_;
            generation_.fetch_add(1, std::memory_order_release);
            ++reassignments_;
        }
#endif
        auto before = active_.load(std::memory_order_relaxed);
        if (before != stopped && width != before &&
            active_.compare_exchange_strong(before, width, std::memory_order_relaxed)) {
            minimum_ = std::min(width, minimum_);
            ++changes_;
            if (width > before) {
                active_.notify_all();
            }
        }
    }

    void finish() noexcept {
        active_.store(stopped, std::memory_order_relaxed);
        active_.notify_all();
    }

    void report() const {
#if defined(__linux__)
        if (!cache_masks_.empty()) {
            std::cerr << "Reader cache groups: " << cache_masks_.size() << '\n';
            if (!jobs_) {
                std::cerr << "Reader affinity skips: " << skipped_.load() << '\n';
            }
        }
#endif
        if (jobs_) {
            std::cerr << "Adaptive readers min: " << minimum_
                      << "\nAdaptive reader changes: " << changes_
                      << "\nReader CPU changes: " << reassignments_
                      << "\nReader affinity skips: " << skipped_.load() << '\n';
        }
    }

private:
    using Clock = std::chrono::steady_clock;
    static constexpr unsigned stopped = std::numeric_limits<unsigned>::max();
    AutomaticCpu* jobs_;
    unsigned workers_;
    std::atomic<unsigned> active_;
    unsigned minimum_;
    unsigned changes_ = 0;
    unsigned reassignments_ = 0;
    std::atomic<unsigned> skipped_{0};
    Clock::time_point next_{};
    struct Seen {
        unsigned generation = 0;
#if defined(__linux__)
        cpu_set_t last{};
#endif
    };
    std::vector<Seen> seen_;
#if defined(__linux__)
    std::atomic<unsigned> generation_{0};
    std::mutex mutex_;
    cpu_set_t target_{};
    std::vector<unsigned> group_;
    std::vector<cpu_set_t> cache_masks_;
    std::size_t startup_width_ = 0;
    bool use_caches_ = false;

    void refresh(unsigned worker) {
        auto& state = seen_[worker];
        cpu_set_t mask, current;
        {
            std::lock_guard lock(mutex_);
            state.generation = generation_.load(std::memory_order_relaxed);
            mask = use_caches_ ? cache_masks_[group_[worker]] : target_;
        }
        // A caller may independently narrow a thread while it is running.
        // In that case leave the external choice intact.
        if (sched_getaffinity(0, sizeof(current), &current)) {
            ++skipped_;
            return;
        }
        if (CPU_COUNT(&state.last)) {
            if (!CPU_EQUAL(&current, &state.last)) {
                ++skipped_;
                return;
            }
        } else {
            cpu_set_t common;
            CPU_AND(&common, &current, &mask);
            if (!CPU_EQUAL(&common, &mask)) {
                ++skipped_;
                return;
            }
        }
        if (!sched_setaffinity(0, sizeof(mask), &mask)) {
            state.last = mask;
        } else {
            ++skipped_;
        }
    }
#endif
};

}  // namespace vcftools_ng::input
