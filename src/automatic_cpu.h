#pragma once

#include "cpu_dispatch.h"

#include <array>
#include <cerrno>
#include <chrono>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <optional>
#include <string>
#include <thread>
#include <utility>

#if defined(__linux__)
#include <fcntl.h>
#include <sched.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace vcftools_ng::input {

// Divide physical cores as evenly as possible. Place each job on one node
// when it fits and alternate equally suitable nodes. No fixed CPU numbering.
inline cpu_layout::Cpus local_share(const CpuNodes& nodes, unsigned capacity,
                                    unsigned peers, unsigned rank) {
    if (!capacity || !peers || rank >= peers) {
        return {};
    }
    std::vector<std::size_t> used(nodes.size());
    // More jobs than cores must share. Always allow at least one CPU.
    rank %= capacity;
    peers = std::min(peers, capacity);
    cpu_layout::Cpus result;
    for (unsigned job = 0; job <= rank; ++job) {
        std::size_t need = capacity / peers + (job < capacity % peers);
        while (need) {
            auto best = nodes.size();
            std::size_t take = 0;
            for (std::size_t i = 0; i < nodes.size(); ++i) {
                const auto fit = std::min(need, nodes[i].size() - used[i]);
                if (fit && (best == nodes.size() || fit > take ||
                            (fit == take && used[i] < used[best]))) {
                    best = i;
                    take = fit;
                }
            }
            if (!take) {
                return {};
            }
            if (job == rank) {
                auto start = nodes[best].begin() + used[best];
                result.insert(result.end(), start, start + take);
            }
            need -= take;
            used[best] += take;
        }
    }
    std::sort(result.begin(), result.end());
    return result;
}

// Only use complete SMT pairs when the entire visible set fits the
// scheduler budget. A partial cpuset or a coordinated peer keeps the
// ordinary physical-first allocation.
inline bool use_count_smt(unsigned cores, unsigned visible, unsigned budget,
                          unsigned peers, bool paired) {
    return peers == 1 && paired && visible == 2 * cores &&
           visible >= 64 && visible <= 192 && visible == budget;
}

class AutomaticCpu {
    enum class Resize { elastic, local_stream, physical_cores };

public:
    AutomaticCpu() = default;
    AutomaticCpu(const AutomaticCpu&) = delete;
    AutomaticCpu& operator=(const AutomaticCpu&) = delete;
    ~AutomaticCpu() {
#if defined(__linux__)
#if defined(F_OFD_SETLK)
        if (split_ && !CPU_EQUAL(&split_->pipeline, &split_->allocation) &&
            on_pipeline_cpus()) {
            (void)sched_setaffinity(0, sizeof(cpu_set_t), &split_->allocation);
        }
#endif
        if (fd_ >= 0) {
            close(fd_);
        }
#endif
    }

    // group_limit is the inherited allocation, before applying -t N.
    // Explicit jobs share placement information but never divide their N.
    cpu_layout::Cpus allocate(unsigned limit, unsigned group_limit,
                              bool fixed, ReaderHints hints = {}) {
        return allocate_with_hints(limit, group_limit, fixed, [hints] { return hints; });
    }

    // Register before inspecting the input. A burst of jobs should be
    // visible during header I/O, even if some headers are already cached.
    template <typename Inspect>
    cpu_layout::Cpus allocate_with_hints(unsigned limit, unsigned group_limit,
                                         bool fixed, Inspect inspect) {
#if defined(__linux__) && defined(F_OFD_SETLK)
        const auto* mode = std::getenv("VCFTOOLS_NG_CPU_PLACEMENT");
        cpu_set_t allowed;
        if (!limit || (mode && std::string_view(mode) != "auto") ||
            std::getenv("VCFTOOLS_NG_TEST_AVAILABLE_THREADS") ||
            sched_getaffinity(0, sizeof(allowed), &allowed) || CPU_COUNT(&allowed) < 2) {
            return {};
        }
        const auto start = std::chrono::steady_clock::now();
        bool joined = join(allowed, group_limit, fixed ? limit : 0);
        // A live reservation distinguishes a late arrival from a burst
        // still registering. Only scans with a reader gate can use headroom.
        const bool occupied = joined && !fixed && peer_placed();
        const auto hints = inspect();
        elastic_ = joined && !fixed && hints.elastic;
        // On a short BGZF count, another job can still be preparing
        // ranges. Reserve only this job's share, without extra headroom.
        const bool late = occupied && !hints.plan_count_ranges &&
                          (elastic_ || (hints.adaptive && limit >= 32));
        auto topology = physical_nodes(allowed);
        if (!topology.physical) {
            // A missing sysfs topology must not cause jobs to collide on
            // CPU zero when independent logical CPUs are still available.
            topology = {};
            topology.nodes.resize(1);
            topology.siblings.resize(CPU_SETSIZE);
            topology.paired = false;
            for (unsigned cpu = 0; cpu < CPU_SETSIZE; ++cpu) {
                if (CPU_ISSET(cpu, &allowed)) {
                    topology.nodes.front().push_back(cpu);
                    topology.siblings[cpu].push_back(cpu);
                    ++topology.physical;
                }
            }
        }
        CpuGroup group;
        unsigned rank = 0;
        const auto count_limit = hints.short_count_readers ? std::min(limit, hints.short_count_readers) : limit;
        auto cached = hints.mapped_counts
            ? topology.count_cores(hints.cache.node, count_limit)
            : cpu_layout::Cpus{};
        if (joined && !fixed) {
            // Like a short scan, a local scan leaves the other socket free.
            // A burst that is already registering still gets the full wait.
            const auto wait = !cached.empty() && cached.size() <= topology.physical / 2
                ? 0u : hints.discovery_ms(topology.physical);
            joined = await_peers(start, occupied, wait);
        }
        std::vector<unsigned> load(CPU_SETSIZE);
        joined = joined && begin_placement() && snapshot(group, rank, &load);
        if (!joined) {
            leave();
            group = fixed ? CpuGroup{0, 1, limit} : CpuGroup{1, 0, 0};
            rank = 0;
            std::fill(load.begin(), load.end(), 0);
        }
        const auto capacity = std::min(limit, topology.physical);
        capacity_ = capacity;
        const auto visible = static_cast<unsigned>(CPU_COUNT(&allowed));
        logical_ = std::min(visible, group_limit);
        const bool wide_pair = joined && group.can_match_pair(topology, logical_);
        // A large scan that started alone can also meet a later explicit
        // job. Only an elastic scan can change an existing reservation.
        match_pair_ = !fixed && hints.adaptive && capacity == topology.physical &&
            (wide_pair || (elastic_ && group.size() == 1 && topology.supports_wide_pair(logical_)));
        const auto share = fixed ? limit : group.share(capacity, rank, logical_, match_pair_);
        auto width = fixed ? limit : group.ceiling(capacity, rank, late, logical_, match_pair_);
        if (hints.short_count_readers) {
            // A manual ceiling still applies independently of the peer
            // count. Reserve only the CPUs this small scan can use instead
            // of migrating twice and temporarily charging the full ceiling.
            width = std::min(width, hints.short_count_readers);
        }
        if (!fixed && hints.mapped_counts) {
            width = group.pending_count_share(width, capacity, topology, load);
        }
        cpu_layout::Cpus result;
        split_counts_ = hints.mapped_counts && hints.cache.interleave && group.size() == 1;
        full_count_smt_ = joined && use_count_smt(topology.physical, visible,
                                                  hints.count_smt_budget, group.size(), topology.paired);
        if (!fixed && full_count_smt_) {
            for (unsigned cpu = 0; cpu < CPU_SETSIZE; ++cpu) {
                if (CPU_ISSET(cpu, &allowed)) {
                    result.push_back(cpu);
                }
            }
            std::cerr << "Automatic SMT: large BGZF counts\n";
        } else {
            // Keep a wide manual job balanced if the matching default
            // job is still registering. Never displace an existing mask.
            const bool first_in_pair = fixed && wide_pair &&
                std::none_of(load.begin(), load.end(), [](unsigned n) { return n != 0; });
            if (hints.spread_counts && group.size() == 1 &&
                topology.nodes.size() == topology.node_ids.size()) {
                auto cores = count_scan_cores(
                    topology.nodes, std::min(width, topology.physical), shared_cache);
                spread_counts_ = !cores.empty();
                if (width <= topology.physical) {
                    result = std::move(cores);
                }
            }
            if (!cached.empty() && group.size() == 1 && cached.size() <= width) {
                result = std::move(cached);
                width = static_cast<unsigned>(result.size());
                std::cerr << "Count cache node: " << hints.cache.node << '\n';
            } else if (result.empty() && (group.size() == 1 || first_in_pair) &&
                       width < topology.physical) {
                result = balanced_split(topology.nodes, width,
                                         group.size() == 1 ? hints.local_width : 0);
            }
            if (result.empty() && !group.fixed && width == share) {
                result = local_share(topology.nodes, capacity, group.automatic, rank);
                // A departed peer can leave a hole outside this nominal
                // share. Look for a free core before overlapping a peer.
                if (std::any_of(result.begin(), result.end(), [&](unsigned leader) {
                        const auto& siblings = topology.siblings[leader];
                        return std::any_of(siblings.begin(), siblings.end(),
                                           [&](unsigned cpu) { return load[cpu] != 0; });
                    })) {
                    result.clear();
                }
            }
            if (result.empty()) {
                const bool distribute_smt = (fixed && wide_pair) ||
                    (!fixed && hints.adaptive && width >= 32 &&
                     group.mixed_pair(capacity) && width > capacity - group.requested);
                result = place_job(topology, width, load, {}, distribute_smt);
            }
        }
        if (joined) {
            auto unlock = region(placement);
            unlock.l_type = F_UNLCK;
            if (result.empty() || !reserve(result) || !trim_fixed_slot(width) ||
                fcntl(fd_, F_OFD_SETLK, &unlock)) {
                leave();
                joined = false;
            }
        }
        if (joined) {
            initial_ = result;
            recheck_ranges_ = hints.plan_count_ranges && !fixed && group.size() == 1;
            if (group.size() > 1) {
                std::cerr << "Physical cores shared at placement: "
                          << topology.busy_cores(load, result) << '\n';
            }
            // Skip placement beyond physical width or when the other
            // jobs have reserved all cores. Keep the process budget.
            if (result.size() >= 32 && result.size() <= topology.physical &&
                group.allow_reader_groups(fixed, std::min(group_limit, topology.physical))) {
                cache_nodes_ = topology.occupied_nodes(result);
            }
            reserved_ = static_cast<unsigned>(result.size());
            topology_ = std::move(topology);
        }
        if (!fixed) {
            std::cerr << "Auto peers: " << group.automatic << '\n';
        } else if (width < limit && !result.empty()) {
            std::cerr << "Text reader budget: " << width << '\n';
        }
        std::cerr << "CPU group jobs: " << group.size() << '\n'
                  << "CPU group explicit: " << group.fixed << '\n';
        if (!joined) {
            std::cerr << "CPU coordination unavailable, using local topology\n";
        }
        return result;
#else
        (void)limit;
        (void)group_limit;
        (void)fixed;
        (void)inspect;
        return {};
#endif
    }

    // A short full scan rarely recovers the cost of partial SMT. Keep
    // one hardware thread per core for a lone wide job, except for the
    // same large BGZF counts that can use all siblings in auto mode.
    unsigned physical_readers(unsigned threads) {
#if defined(__linux__) && defined(F_OFD_SETLK)
        unsigned width = (fixed_ && capacity_ >= 32 && !full_count_smt_)
            ? std::min(threads, capacity_) : threads;
        if (spread_counts_) {
            width = std::min(width, topology_.count_scan_limit());
        }
        if (width < threads && threads == initial_.size() &&
            narrow_stream(width, Resize::physical_cores)) {
            std::cerr << "Physical reader CPUs: " << width << '\n';
            return width;
        }
#endif
        return threads;
    }

    bool split_counts() const noexcept { return split_counts_; }

    bool localize_stream(unsigned width) {
        return narrow_stream(width, Resize::local_stream);
    }

    // Another command can arrive during newline alignment or the BGZF
    // block scan. Finalise the pool before assigning any shards. Only
    // recheck a BGZF scan that used the shorter single-job window.
    unsigned count_readers(unsigned width, bool block_scan = false) {
#if defined(__linux__) && defined(F_OFD_SETLK)
        if ((!block_scan || recheck_ranges_) && width > 1 && tracks_readers()) {
            CpuGroup group;
            unsigned rank = 0;
            if (snapshot(group, rank) && group.size() > 1) {
                const auto share = group.share(capacity_, rank, logical_, block_scan && match_pair_);
                if (share && share < width && narrow_stream(share, Resize::elastic)) {
                    std::cerr << (block_scan ? "BGZF" : "Plain")
                              << " count CPUs after peer arrival: " << share
                              << "\nCount reader allocation: " << cpu_layout::format_list(initial_) << '\n';
                    return share;
                }
            }
        }
#else
        (void)block_scan;
#endif
        return width;
    }

    // A wide text recode shares its full reservation with the reader
    // pool. Only compressors and the optional writer select individual
    // cores. Never shrink the main thread or its future reader threads.
    bool spread_text_output(unsigned output) {
#if defined(__linux__) && defined(F_OFD_SETLK)
        if (fd_ < 0 || split_ || cache_nodes_ != 2) {
            return false;
        }
        OutputPlacement plan{};
        plan.output = topology_.output_cores(initial_, output);
        if (plan.output.empty() || !owns_mask(plan.allocation)) {
            return false;
        }
        plan.pipeline = plan.allocation;
        split_ = std::move(plan);
        return true;
#else
        (void)output;
        return false;
#endif
    }

    // Called by the owner before the HTSlib threads are created. Unlike
    // localize_stream(), keep the entire job reservation, including the
    // output CPUs, visible to other commands. Never change memory policy.
    bool split_recode(unsigned pipeline, unsigned output) {
#if defined(__linux__) && defined(F_OFD_SETLK)
        // A packed BGZF pool is already large enough to contend with
        // the ordered reader as soon as a second node comes into use.
        // stream_cores leaves allocations on a single node untouched.
        if (fd_ < 0 || split_ || pipeline < 12 || output < 32 ||
            output > initial_.size() || pipeline != initial_.size() - output) {
            return false;
        }
        const auto cores = topology_.stream_cores(initial_, pipeline);
        OutputPlacement split{};
        if (cores.empty() || !owns_mask(split.allocation)) {
            return false;
        }
        CPU_ZERO(&split.pipeline);
        for (unsigned cpu : cores) {
            CPU_SET(cpu, &split.pipeline);
        }
        split.output.reserve(output);
        for (const unsigned cpu : initial_) {
            if (!CPU_ISSET(cpu, &split.pipeline)) {
                split.output.push_back(cpu);
            }
        }
        if (split.output.size() != output) {
            return false;
        }
        if (sched_setaffinity(0, sizeof(cpu_set_t), &split.pipeline)) {
            return false;
        }
        split_ = std::move(split);
        return true;
#else
        (void)pipeline;
        (void)output;
        return false;
#endif
    }

    // One physical core per output worker. A delayed compressor can block
    // the head of the ordered ring even when the other slots have finished.
    // Never override a different mask applied after thread creation.
    bool enter_output_group(std::size_t ordinal) const noexcept {
#if defined(__linux__) && defined(F_OFD_SETLK)
        if (split_) {
            if (ordinal >= split_->output.size() || !on_pipeline_cpus()) {
                return false;
            }
            cpu_set_t target;
            CPU_ZERO(&target);
            CPU_SET(split_->output[ordinal], &target);
            return !sched_setaffinity(0, sizeof(target), &target);
        }
#else
        (void)ordinal;
#endif
        return true;
    }

private:
    // Before starting any workers, reuse only CPUs from this job's own
    // reservation. Keep the original affinity on placement failure.
    bool narrow_stream(unsigned width, Resize mode) {
#if defined(__linux__) && defined(F_OFD_SETLK)
        if (fd_ < 0 || !width || width >= initial_.size()) {
            return false;
        }
        cpu_set_t current;
        if (!owns_mask(current)) {
            return false;
        }
        cpu_layout::Cpus selected;
        resize_reservation(width, selected, mode);
        if (selected.empty()) {
            return false;
        }
        cpu_set_t target;
        CPU_ZERO(&target);
        for (auto cpu : selected) {
            CPU_SET(cpu, &target);
        }
        if (sched_setaffinity(0, sizeof(target), &target) != 0) {
            leave();
            return false;
        }
        initial_ = std::move(selected);
        cache_nodes_ = mode == Resize::local_stream ? 0 : topology_.occupied_nodes(initial_);
        return true;
#else
        (void)width;
        (void)mode;
        return false;
#endif
    }

public:
    bool spread_counts() const noexcept {
#if defined(__linux__) && defined(F_OFD_SETLK)
        return spread_counts_ && fd_ >= 0;
#else
        return false;
#endif
    }

    cpu_layout::Cpus count_targets(unsigned workers) const {
#if defined(__linux__) && defined(F_OFD_SETLK)
        if (spread_counts_ && fd_ >= 0 && initial_.size() == workers) {
            return initial_;
        }
#else
        (void)workers;
#endif
        return {};
    }

    CpuNodes count_nodes(unsigned workers) const {
#if defined(__linux__) && defined(F_OFD_SETLK)
        if (workers >= 32 && cache_nodes_ == 2 && initial_.size() == workers) {
            return topology_.worker_nodes(initial_);
        }
#else
        (void)workers;
#endif
        return {};
    }

    CpuNodes reader_caches(unsigned workers) const {
#if defined(__linux__) && defined(F_OFD_SETLK)
        if (cache_nodes_ > 1 && workers >= 32) {
            auto groups = cache_groups(initial_, shared_cache);
            if (groups.size() > cache_nodes_) {
                return groups;
            }
        }
#else
        (void)workers;
#endif
        return {};
    }

    // Startup placement applies only to a lone scan using every SMT
    // sibling. Physical-core pools keep their existing cache groups.
    cpu_layout::Cpus count_startup_cpus(unsigned workers) const {
#if defined(__linux__) && defined(F_OFD_SETLK)
        if (fd_ >= 0 && full_count_smt_ && workers == logical_ &&
            initial_.size() == workers) {
            return initial_;
        }
#else
        (void)workers;
#endif
        return {};
    }

    bool tracks_readers() const noexcept {
#if defined(__linux__) && defined(F_OFD_SETLK)
        return fd_ >= 0 && !fixed_ && !initial_.empty();
#else
        return false;
#endif
    }

    // Only the ordered consumer calls this method. Readers can return
    // to their initial CPU set but can never acquire CPUs outside it.
    unsigned reader_limit(unsigned workers, cpu_layout::Cpus& changed) {
#if defined(__linux__) && defined(F_OFD_SETLK)
        CpuGroup group;
        unsigned rank = 0;
        if (tracks_readers() && snapshot(group, rank)) {
            const auto desired = group.size() == 1 ? initial_.size() :
                std::min<std::size_t>(initial_.size(),
                    group.share(capacity_, rank, logical_, match_pair_));
            if (elastic_ && desired != reserved_) {
                resize_reservation(static_cast<unsigned>(desired), changed);
            }
            return std::min<unsigned>(workers, desired);
        }
#else
        (void)changed;
#endif
        return workers;
    }

private:
    bool split_counts_ = false;
#if defined(__linux__)
    int fd_ = -1;
#if defined(F_OFD_SETLK)
    // Each live command owns one slot. The exclusive lock's length encodes
    // 1 for a default job or N+1 for a fixed job. A separate range for
    // each slot holds shared locks for the assigned CPU ranges. No file data,
    // PIDs, process scans or cross-process affinity writes are needed.
    static constexpr unsigned slots = 256;
    static constexpr unsigned slot_size = CPU_SETSIZE + 2;
    static constexpr unsigned masks = slots * slot_size;
    static constexpr unsigned placement = masks + slots * CPU_SETSIZE;
    static constexpr off_t stride = placement + 1;
    off_t base_ = 0;
    unsigned slot_ = 0;
    unsigned fixed_ = 0;
    unsigned capacity_ = 0;
    unsigned logical_ = 0;

    bool elastic_ = false;
    bool match_pair_ = false;
    bool full_count_smt_ = false;
    bool spread_counts_ = false;
    bool recheck_ranges_ = false;
    struct OutputPlacement {
        cpu_set_t allocation;
        cpu_set_t pipeline;
        cpu_layout::Cpus output;
    };
    std::optional<OutputPlacement> split_;
    CpuTopology topology_;
    cpu_layout::Cpus initial_;
    unsigned reserved_ = 0;
    unsigned cache_nodes_ = 0;

    bool owns_mask(cpu_set_t& mask) const noexcept {
        return !sched_getaffinity(0, sizeof(mask), &mask) &&
               static_cast<std::size_t>(CPU_COUNT(&mask)) == initial_.size() &&
               std::all_of(initial_.begin(), initial_.end(),
                           [&](unsigned cpu) { return CPU_ISSET(cpu, &mask); });
    }

    bool on_pipeline_cpus() const noexcept {
        cpu_set_t current;
        return !sched_getaffinity(0, sizeof(current), &current) &&
               CPU_EQUAL(&current, &split_->pipeline);
    }

    // The length of a fixed slot encodes its CPU charge. Release its tail
    // under the placement lock along with the unused part of the mask.
    bool trim_fixed_slot(unsigned width) {
        if (fixed_ <= width) {
            return true;
        }
        auto tail = region(slot_ * slot_size + 1 + width);
        tail.l_len = fixed_ - width;
        tail.l_type = F_UNLCK;
        if (fcntl(fd_, F_OFD_SETLK, &tail)) {
            return false;
        }
        fixed_ = width;
        return true;
    }

    void resize_reservation(unsigned width, cpu_layout::Cpus& changed,
                            Resize mode = Resize::elastic) {
        CpuGroup group;
        unsigned rank = 0;
        std::vector<unsigned> load(CPU_SETSIZE);
        // Leave a busy startup transaction alone. Adaptive readers can
        // retry at the next poll.
        if (!begin_placement(false)) {
            return;
        }
        auto unlock = region(placement);
        unlock.l_type = F_UNLCK;
        if (snapshot(group, rank, &load) &&
            (mode != Resize::physical_cores || group.size() == 1)) {
            const bool balance = match_pair_ && group.can_match_pair(topology_, logical_);
            auto next = (mode == Resize::physical_cores && spread_counts_)
                ? count_scan_cores(topology_.nodes, width, shared_cache)
                : place_job(topology_, width, load, initial_, balance);
            if (!next.empty() && (mode != Resize::local_stream || topology_.local_cores(next)) &&
                std::includes(initial_.begin(), initial_.end(), next.begin(), next.end())) {
                auto release = region(masks + slot_ * CPU_SETSIZE);
                release.l_type = F_UNLCK;
                release.l_len = CPU_SETSIZE;
                if (fcntl(fd_, F_OFD_SETLK, &release) || !reserve(next)) {
                    leave();
                    return;
                }
                if (mode != Resize::elastic && !trim_fixed_slot(width)) {
                    leave();
                    return;
                }
                reserved_ = width;
                changed = std::move(next);
            }
        }
        if (fcntl(fd_, F_OFD_SETLK, &unlock)) {
            leave();
        }
    }

    void leave() noexcept {
        if (fd_ >= 0) {
            close(fd_);
            fd_ = -1;
        }
    }

    static cpu_layout::Cpus shared_cache(unsigned cpu) {
        const auto path = "/sys/devices/system/cpu/cpu" + std::to_string(cpu) +
                          "/cache/index3/";
        if (cpu_layout::read_list(path + "level") == cpu_layout::Cpus{3}) {
            return cpu_layout::read_list(path + "shared_cpu_list");
        }
        return {};
    }

    static CpuTopology physical_nodes(const cpu_set_t& allowed) {
        using cpu_layout::read_list;
        CpuTopology result;
        result.siblings.resize(CPU_SETSIZE);
        cpu_set_t seen;
        CPU_ZERO(&seen);
        for (unsigned n : read_list("/sys/devices/system/node/online")) {
            auto& node = result.nodes.emplace_back();
            result.node_ids.push_back(n);
            for (unsigned cpu : read_list("/sys/devices/system/node/node" +
                                          std::to_string(n) + "/cpulist")) {
                if (cpu >= CPU_SETSIZE || !CPU_ISSET(cpu, &allowed) || CPU_ISSET(cpu, &seen)) {
                    continue;
                }
                const auto siblings = read_list("/sys/devices/system/cpu/cpu" +
                    std::to_string(cpu) + "/topology/thread_siblings_list");
                if (!std::binary_search(siblings.begin(), siblings.end(), cpu)) {
                    return {};
                }
                for (unsigned id : siblings) {
                    if (id < CPU_SETSIZE && CPU_ISSET(id, &allowed)) {
                        if (CPU_ISSET(id, &seen)) {
                            return {};
                        }
                        result.siblings[cpu].push_back(id);
                        CPU_SET(id, &seen);
                    }
                }
                result.paired = result.paired && result.siblings[cpu].size() == 2;
                node.push_back(cpu);
                ++result.physical;
            }
        }
        return CPU_EQUAL(&allowed, &seen) ? result : CpuTopology{};
    }

    // The file holds no data. Open-file-description locks are released
    // by the kernel even on SIGKILL and do not survive exec of bcftools.
    bool join(const cpu_set_t& allowed, unsigned limit, unsigned fixed) {
        fixed_ = fixed;
        const auto uid = geteuid();
        const auto user = std::to_string(uid);
        const auto dir = "/run/user/" + user;
        struct stat st{};
        const auto root = stat(dir.c_str(), &st) == 0 && S_ISDIR(st.st_mode) &&
            st.st_uid == uid && !(st.st_mode & 0077) ? dir : std::string("/dev/shm");
        const auto path = root + "/vcftools-ng-" + user + ".cpu-v2-lock";
        fd_ = open(path.c_str(), O_CREAT | O_RDWR | O_CLOEXEC | O_NOFOLLOW | O_NONBLOCK, 0600);
        if (fd_ < 0 || fstat(fd_, &st) || !S_ISREG(st.st_mode) ||
            st.st_uid != uid || (st.st_mode & 0077) || st.st_nlink != 1) {
            return false;
        }
        // Only an advisory grouping key. All selected CPUs are validated
        // against this process's own mask regardless of other jobs.
        std::size_t key = limit;
        for (unsigned i = 0; i < CPU_SETSIZE; ++i) {
            if (CPU_ISSET(i, &allowed)) {
                key = 1000003 * key + i + 1;
            }
        }
        base_ = static_cast<off_t>(key % (std::numeric_limits<off_t>::max() / stride)) * stride;
        for (slot_ = 0; slot_ < slots; ++slot_) {
            auto lock = region(slot_ * slot_size);
            lock.l_len = 1 + fixed_;
            if (fcntl(fd_, F_OFD_SETLK, &lock) == 0) {
                return true;
            }
            if (errno != EAGAIN && errno != EACCES) {
                break;
            }
        }
        return false;
    }

    struct flock region(unsigned offset) const {
        struct flock lock{};
        lock.l_type = F_WRLCK;
        lock.l_whence = SEEK_SET;
        lock.l_start = base_ + offset;
        lock.l_len = 1;
        return lock;
    }

    bool peer_placed() const {
        auto lock = region(masks);
        lock.l_len = placement - masks;
        return !fcntl(fd_, F_OFD_GETLK, &lock) && lock.l_type != F_UNLCK;
    }

    // Default commands discover a startup burst together. The first
    // reservation can release its peers immediately. Never wait for
    // a missing participant or make an explicit -t request wait.
    bool await_peers(std::chrono::steady_clock::time_point start, bool occupied,
                     unsigned discovery_ms) const {
        using namespace std::chrono;
        const auto deadline = start + milliseconds(18);
        CpuGroup group;
        unsigned rank = 0;
        if (!snapshot(group, rank)) {
            return false;
        }
        // Once a burst is visible, allow a scheduling gap between waves
        // of execs. Count quiet time from the first snapshot, not from
        // before header and topology I/O. Only a lone command can use
        // the shorter wait, which already includes that work.
        const auto quiet = occupied ? microseconds(4500) : microseconds(8000);
        auto until = group.size() > 1
            ? std::min(deadline, steady_clock::now() + quiet)
            : start + milliseconds(discovery_ms);
        while (steady_clock::now() < until) {
            const auto previous = group.size();
            std::this_thread::sleep_until(std::min(until, steady_clock::now() + microseconds(500)));
            if (!snapshot(group, rank)) {
                return false;
            }
            if (group.size() > previous) {
                until = std::min(deadline, steady_clock::now() + quiet);
            }
            if (!occupied && !group.fixed && group.size() > 1 && peer_placed()) {
                break;
            }
        }
        return true;
    }

    // Serialize only the lookup and reservation of free cores. Never
    // wait indefinitely for a stopped process holding the placement lock.
    bool begin_placement(bool wait = true) const {
        auto lock = region(placement);
        const auto until = std::chrono::steady_clock::now() + std::chrono::milliseconds(12);
        do {
            if (fcntl(fd_, F_OFD_SETLK, &lock) == 0) {
                return true;
            }
            if (!wait || (errno != EAGAIN && errno != EACCES)) {
                return false;
            }
            std::this_thread::sleep_for(std::chrono::microseconds(100));
        } while (std::chrono::steady_clock::now() < until);
        return false;
    }

    bool reserve(const cpu_layout::Cpus& cpus) const {
        // Contiguous CPU ranges usually need just one syscall per socket.
        for (std::size_t i = 0; i < cpus.size(); ++i) {
            const auto first = cpus[i];
            while (i + 1 < cpus.size() && cpus[i + 1] == cpus[i] + 1) {
                ++i;
            }
            auto lock = region(masks + slot_ * CPU_SETSIZE + first);
            lock.l_type = F_RDLCK;
            lock.l_len = cpus[i] - first + 1;
            if (fcntl(fd_, F_OFD_SETLK, &lock) != 0) {
                return false;
            }
        }
        return true;
    }

    bool read_mask(unsigned slot, std::vector<unsigned>& load, bool& placed) const {
        // GETLK need not return the first conflict. Search both remaining
        // intervals, bounded by the size of this one job's CPU mask.
        const auto offset = masks + slot * CPU_SETSIZE;
        std::vector<std::pair<unsigned, unsigned>> todo{{0, CPU_SETSIZE}};
        while (!todo.empty()) {
            const auto [begin, end] = todo.back();
            todo.pop_back();
            auto lock = region(offset + begin);
            lock.l_len = end - begin;
            if (fcntl(fd_, F_OFD_GETLK, &lock) != 0) {
                return false;
            }
            if (lock.l_type == F_UNLCK) {
                continue;
            }
            const auto first = lock.l_start - (base_ + offset);
            if (first < begin || first >= end || lock.l_len <= 0 || lock.l_len > end - first) {
                return false;
            }
            const auto after = static_cast<unsigned>(first + lock.l_len);
            placed = true;
            for (auto cpu = static_cast<unsigned>(first); cpu < after; ++cpu) {
                ++load[cpu];
            }
            if (first > begin) {
                todo.emplace_back(begin, first);
            }
            if (after < end) {
                todo.emplace_back(after, end);
            }
        }
        return true;
    }

    bool snapshot(CpuGroup& group, unsigned& rank,
                  std::vector<unsigned>* load = nullptr) const {
        group = fixed_ ? CpuGroup{0, 1, fixed_} : CpuGroup{1, 0, 0};
        rank = 0;
        // GETLK ignores our own locks and may return any conflict. Walk
        // occupied slots only. This costs a single syscall when alone and
        // at most two per peer otherwise, regardless of gaps from exits.
        std::array<std::pair<unsigned, unsigned>, slots> todo;
        unsigned count = 0;
        todo[count++] = {0, slots};
        while (count) {
            const auto [begin, end] = todo[--count];
            auto lock = region(begin * slot_size);
            lock.l_len = (end - begin) * slot_size;
            if (fcntl(fd_, F_OFD_GETLK, &lock) != 0) {
                return false;
            }
            if (lock.l_type == F_UNLCK) {
                continue;
            }
            const auto offset = lock.l_start - base_;
            if (offset < begin * slot_size || offset >= end * slot_size ||
                offset % slot_size || lock.l_len < 1 || lock.l_len > CPU_SETSIZE + 1) {
                return false;
            }
            const auto i = static_cast<unsigned>(offset / slot_size);
            if (lock.l_len == 1) {
                ++group.automatic;
                rank += i < slot_;
            } else {
                ++group.fixed;
                group.requested += static_cast<unsigned>(lock.l_len - 1);
            }
            bool placed = false;
            if (load && !read_mask(i, *load, placed)) {
                return false;
            }
            if (placed && lock.l_len == 1) {
                ++group.placed_defaults;
            }
            if (begin < i) {
                todo[count++] = {begin, i};
            }
            if (i + 1 < end) {
                todo[count++] = {i + 1, end};
            }
        }
        return true;
    }
#endif
#endif
};

}  // namespace vcftools_ng::input
