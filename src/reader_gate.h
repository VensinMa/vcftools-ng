#pragma once

#include "automatic_cpu.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <limits>
#include <mutex>

namespace vcftools_ng::input {

// Keep a large count reader on its assigned physical core, or correct
// a skewed startup for a mapped scan without explicit targets. Placement
// happens before touching the first shard, inside the inherited CPU set.
class CountReaderPlacement {
public:
    CountReaderPlacement(CpuNodes nodes, cpu_layout::Cpus targets)
        : startup_{std::move(nodes)}, targets_(std::move(targets)) {}

    void enter(unsigned worker) {
#if defined(__linux__)
        std::optional<unsigned> target;
        if (worker < targets_.size()) {
            target = targets_[worker];
        } else if (!startup_.nodes.empty()) {
            const int cpu = sched_getcpu();
            if (cpu < 0) {
                return;
            }
            std::lock_guard lock(mutex_);
            target = startup_.target(static_cast<unsigned>(cpu));
        }
        if (!target) {
            return;
        }
        cpu_set_t mask;
        if (*target >= CPU_SETSIZE || sched_getaffinity(0, sizeof(mask), &mask) ||
            !CPU_ISSET(*target, &mask)) {
            ++skipped_;
            return;
        }
        CPU_ZERO(&mask);
        CPU_SET(*target, &mask);
        if (sched_setaffinity(0, sizeof(mask), &mask)) {
            ++skipped_;
        } else if (targets_.empty()) {
            ++moved_;
        }
#else
        (void)worker;
#endif
    }

    void report() const {
        if (!targets_.empty()) {
            std::cerr << "Count reader CPU targets: " << cpu_layout::format_list(targets_) << '\n';
        }
        if (moved_ || skipped_) {
            std::cerr << "Count readers redirected: " << moved_.load()
                      << "\nCount reader affinity skips: " << skipped_.load() << '\n';
        }
    }

private:
    CountStartup startup_;
    const cpu_layout::Cpus targets_;
    std::mutex mutex_;
    std::atomic<unsigned> moved_{0}, skipped_{0};
};

// The ordered consumer checks membership. Only readers that have finished
// a shard can park, so a missing first chunk can never wait on the gate.
// Only default jobs yield to peers. A separate compression limit can
// park readers within either type of job. Automatic and explicit readers can
// distribute their work among local caches inside the startup CPU set.
// Neither the main thread nor another process changes its affinity here.
class ReaderGate {
public:
    ReaderGate(AutomaticCpu* jobs, unsigned workers, cpu_layout::Cpus startup = {})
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
        if (group_.empty() && workers > 1 && startup.size() == workers &&
            std::is_sorted(startup.begin(), startup.end()) && startup.back() < CPU_SETSIZE &&
            std::adjacent_find(startup.begin(), startup.end()) == startup.end()) {
            seen_.resize(workers);
            for (auto cpu : startup) {
                CPU_SET(cpu, &initial_mask_);
            }
            target_ = initial_mask_;
            startup_ = std::move(startup);
        }
#else
        (void)startup;
#endif
        poll();
    }

    // Allocate the decoder and its initial buffers on separate CPUs.
    // Once the first few shards are complete, let the scheduler balance
    // the rest of the scan. Never override a caller's narrower mask.
    void start(unsigned worker) {
#if defined(__linux__)
        if (startup_.empty() || generation_.load(std::memory_order_acquire) != 0) {
            return;
        }
        cpu_set_t current, single;
        CPU_ZERO(&single);
        CPU_SET(startup_[worker], &single);
        if (sched_getaffinity(0, sizeof(current), &current) ||
            !CPU_EQUAL(&current, &initial_mask_) ||
            sched_setaffinity(0, sizeof(single), &single)) {
            ++skipped_;
            return;
        }
        auto& state = seen_[worker];
        state.last = single;
        // Admit three shards locally, then restore the current job mask.
        state.until_release = 4;
#else
        (void)worker;
#endif
    }

    void admit(unsigned worker) {
        auto n = active_.load(std::memory_order_relaxed);
        while (worker >= n) {
            active_.wait(n, std::memory_order_relaxed);
            n = active_.load(std::memory_order_relaxed);
        }
#if defined(__linux__)
        if (n != stopped && !seen_.empty()) {
            auto& state = seen_[worker];
            // A changed reservation takes precedence over the startup
            // interval. Refresh verifies that our own mask is still active.
            if (generation_.load(std::memory_order_acquire) != state.generation ||
                (state.until_release && --state.until_release == 0)) {
                state.until_release = 0;
                refresh(worker);
            }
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
        set_limit(width);
    }

    // Only the ordered consumer changes the limit. It never parks a
    // reader that already owns a shard or reopens a cancelled gate.
    void set_limit(unsigned width) {
        width = std::min(workers_, std::max(1u, width));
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
        }
        if (!startup_.empty()) {
            std::cerr << "BGZF count startup CPUs: " << startup_.size() << '\n';
        }
        if (!jobs_ && (!cache_masks_.empty() || !startup_.empty())) {
            std::cerr << "Reader affinity skips: " << skipped_.load() << '\n';
        }
#endif
        if (jobs_) {
            std::cerr << "Adaptive readers min: " << minimum_
                      << "\nAdaptive reader changes: " << changes_
                      << "\nReader CPU changes: " << reassignments_
                      << "\nReader affinity skips: " << skipped_.load() << '\n';
        } else if (changes_) {
            std::cerr << "Compression readers min: " << minimum_
                      << "\nCompression reader changes: " << changes_ << '\n';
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
        unsigned until_release = 0;
        cpu_set_t last{};
#endif
    };
    std::vector<Seen> seen_;
#if defined(__linux__)
    std::atomic<unsigned> generation_{0};
    std::mutex mutex_;
    cpu_layout::Cpus startup_;
    cpu_set_t initial_mask_{};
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
