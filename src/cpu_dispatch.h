#pragma once

#include "cpu_layout.h"

#include <algorithm>
#include <cstddef>
#include <tuple>
#include <vector>

namespace vcftools_ng::input {

using CpuNodes = std::vector<cpu_layout::Cpus>;

// nodes holds one visible logical CPU per physical core. A representative
// need not be the hardware thread numbered zero in a restricted cpuset.
struct CpuTopology {
    CpuNodes nodes;
    std::vector<cpu_layout::Cpus> siblings;
    unsigned physical = 0;
    bool paired = true;

    bool supports_wide_pair(unsigned logical) const {
        return paired && nodes.size() == 2 && nodes[0].size() == nodes[1].size() &&
               physical >= 64 && logical == 2 * physical;
    }

    // A job can be running entirely on SMT siblings. The supplied
    // mask is sorted and may omit a core's representative CPU.
    bool uses_core(unsigned leader, const cpu_layout::Cpus& cpus) const {
        if (leader >= siblings.size()) {
            return false;
        }
        const auto& core = siblings[leader];
        return std::any_of(core.begin(), core.end(), [&](unsigned cpu) {
            return std::binary_search(cpus.begin(), cpus.end(), cpu);
        });
    }

    unsigned occupied_nodes(const cpu_layout::Cpus& cpus) const {
        unsigned count = 0;
        for (const auto& node : nodes) {
            count += std::any_of(node.begin(), node.end(), [&](unsigned leader) {
                return uses_core(leader, cpus);
            });
        }
        return count;
    }

    // A narrow pool may fit within one node only if each worker can
    // still use a distinct physical core.
    bool local_cores(const cpu_layout::Cpus& cpus) const {
        if (cpus.empty()) {
            return false;
        }
        for (const auto& node : nodes) {
            if (node.size() < cpus.size()) {
                continue;
            }
            const auto cores = std::count_if(node.begin(), node.end(), [&](unsigned leader) {
                return uses_core(leader, cpus);
            });
            if (static_cast<std::size_t>(cores) == cpus.size()) {
                return true;
            }
        }
        return false;
    }
};

// Partition the allowed CPUs by shared cache. Lookup returns the kernel's
// CPU list for one representative. Missing or inconsistent topology always
// leaves the process-wide mask in force.
template<class Lookup>
inline CpuNodes cache_groups(const cpu_layout::Cpus& cpus, Lookup lookup) {
    if (cpus.empty() || !std::is_sorted(cpus.begin(), cpus.end()) ||
        std::adjacent_find(cpus.begin(), cpus.end()) != cpus.end()) {
        return {};
    }
    CpuNodes groups;
    std::vector<bool> claimed(cpus.size());
    for (std::size_t i = 0; i < cpus.size(); ++i) {
        if (claimed[i]) {
            continue;
        }
        auto& group = groups.emplace_back();
        for (auto cpu : lookup(cpus[i])) {
            const auto pos = std::lower_bound(cpus.begin(), cpus.end(), cpu);
            if (pos == cpus.end() || *pos != cpu) {
                continue;
            }
            const auto index = static_cast<std::size_t>(pos - cpus.begin());
            if (claimed[index]) {
                return {};
            }
            claimed[index] = true;
            group.push_back(cpu);
        }
        if (!claimed[i]) {
            return {};
        }
    }
    return groups;
}

// Give each worker a cache group proportional to its visible capacity.
// With fewer workers than CPUs, spread the unused slots across groups.
inline std::vector<unsigned> reader_groups(const CpuNodes& groups, unsigned workers) {
    std::size_t cpus = 0;
    for (const auto& group : groups) {
        cpus += group.size();
    }
    if (!workers || workers > cpus || groups.size() < 2) {
        return {};
    }
    std::vector<unsigned> result;
    result.reserve(workers);
    // The gate admits a prefix of worker IDs. Interleave groups even
    // when all CPUs are available so that parking leaves a balanced prefix.
    std::vector<std::size_t> placed(groups.size());
    for (unsigned worker = 0; worker < workers; ++worker) {
        auto best = groups.size();
        for (auto i = groups.size(); i-- > 0;) {
            if (placed[i] == groups[i].size()) {
                continue;
            }
            // Pick the smallest midpoint (placed + 1/2) / capacity.
            if (best == groups.size() ||
                (2 * placed[i] + 1) * groups[best].size() <
                    (2 * placed[best] + 1) * groups[i].size()) {
                best = i;
            }
        }
        ++placed[best];
        result.push_back(static_cast<unsigned>(best));
    }
    return result;
}

struct ReaderHints {
    unsigned count_smt_budget = 0;
    bool adaptive = false;
    bool elastic = false;
};

struct CpuGroup {
    unsigned automatic = 0;
    unsigned fixed = 0;
    unsigned requested = 0;

    unsigned size() const { return automatic + fixed; }

    // A default scan next to one explicit request can share cores via
    // SMT. Avoid loading a single node when the unused physical cores
    // already span nodes. Keep oversubscribed jobs free to move.
    bool mixed_pair(unsigned physical) const {
        return automatic == 1 && fixed == 1 && requested < physical;
    }

    // Match a wide manual scan only when both jobs can have disjoint
    // logical CPUs on two equally sized nodes with complete SMT pairs.
    bool can_match_pair(const CpuTopology& topology, unsigned logical) const {
        return topology.supports_wide_pair(logical) && mixed_pair(topology.physical) &&
               3 * requested >= 2 * topology.physical;
    }

    bool allow_reader_groups(bool manual, unsigned physical) const {
        return size() == 1 || (manual && requested < physical) || mixed_pair(physical);
    }

    // Staggered default scans can outlive the commands that started
    // first. Reserve headroom for a later recovery. The gate still starts
    // at the current share and cannot grow beyond the startup mask.
    unsigned ceiling(unsigned capacity, unsigned rank, bool late,
                     unsigned logical = 0, bool match_pair = false) const {
        const auto now = share(capacity, rank, logical, match_pair);
        if (!late || fixed || automatic <= 2 || now == 0) {
            return now;
        }
        return std::max(now, std::min(capacity / 2, 2 * now));
    }

    // Fixed jobs keep their whole request. Share spare cores among default
    // jobs and keep all jobs runnable even on oversubscribed hosts.
    unsigned share(unsigned capacity, unsigned rank, unsigned logical = 0,
                   bool match_pair = false) const {
        if (!automatic || !capacity || rank >= automatic) {
            return 0;
        }
        if (match_pair && mixed_pair(capacity) && logical == 2 * capacity &&
            3 * requested >= 2 * capacity) {
            return requested;
        }
        const auto remaining = capacity - std::min(capacity, requested);
        const auto spare = remaining / automatic + (rank < remaining % automatic);
        const auto fair = capacity / size() + (rank < capacity % size());
        if (remaining < automatic) {
            return std::max(1u, fair);
        }
        // Prefer physical cores. If a large fixed request would cost a
        // default job at least a third of its fair share, supplement it
        // with free siblings up to that share and the inherited budget.
        if (fixed && logical > capacity && 3ULL * spare <= 2ULL * fair) {
            const auto idle = logical - requested;
            return std::min(fair, idle / automatic + (rank < idle % automatic));
        }
        return spare;
    }
};

// With no peers, balance a job that cannot fit on a single NUMA node.
// Use the fewest nodes necessary. Start with the smallest chosen node so
// sparse masks never leave a larger node with too many CPUs to supply.
// An empty result delegates a local or full-width job to normal placement.
inline cpu_layout::Cpus balanced_split(const CpuNodes& nodes, std::size_t need) {
    std::size_t total = 0;
    for (const auto& node : nodes) {
        if (node.size() >= need) {
            return {};
        }
        total += node.size();
    }
    if (!need || total <= need) {
        return {};
    }
    std::vector<std::size_t> order;
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        if (!nodes[i].empty()) {
            order.push_back(i);
        }
    }
    std::stable_sort(order.begin(), order.end(), [&](auto a, auto b) {
        return nodes[a].size() > nodes[b].size();
    });
    std::size_t count = 0;
    for (std::size_t room = 0; room < need; ++count) {
        room += nodes[order[count]].size();
    }
    cpu_layout::Cpus result;
    result.reserve(need);
    while (count) {
        const auto& node = nodes[order[count - 1]];
        const auto take = std::min(need / count, node.size());
        result.insert(result.end(), node.begin(), node.begin() + take);
        need -= take;
        --count;
    }
    std::sort(result.begin(), result.end());
    return result;
}

// Choose an exact number of logical CPUs without changing another job's
// affinity. Load counts are advisory and are indexed by Linux CPU number.
// Prefer unclaimed physical cores, then distinct SMT siblings, then reuse
// the least-contended logical CPUs. For equally loaded cores, pack a job
// on a single fitting NUMA node and give priority to the emptier node.
inline cpu_layout::Cpus place_job(const CpuTopology& topology, unsigned width,
                                  const std::vector<unsigned>& load,
                                  const cpu_layout::Cpus& allowed = {},
                                  bool distribute_smt = false) {
    using cpu_layout::Cpus;
    using Cost = std::tuple<unsigned, unsigned, unsigned>;
    struct Candidate {
        Cost cost;
        std::size_t node;
        unsigned cpu;
    };
    std::vector<Candidate> candidates;
    std::vector<unsigned> node_load(topology.nodes.size());
    candidates.reserve(topology.physical);
    for (std::size_t n = 0; n < topology.nodes.size(); ++n) {
        for (auto leader : topology.nodes[n]) {
            if (leader >= topology.siblings.size()) {
                return {};
            }
            auto core = topology.siblings[leader];
            unsigned usage = 0;
            for (auto cpu : core) {
                if (cpu >= load.size()) {
                    return {};
                }
                usage += load[cpu];
            }
            node_load[n] += usage;
            // Keep siblings in the physical load estimate even when this
            // reader can only run on a subset of them.
            if (!allowed.empty()) {
                std::erase_if(core, [&](unsigned cpu) {
                    return !std::binary_search(allowed.begin(), allowed.end(), cpu);
                });
            }
            std::sort(core.begin(), core.end(), [&](unsigned a, unsigned b) {
                return std::tie(load[a], a) < std::tie(load[b], b);
            });
            for (unsigned i = 0; i < core.size(); ++i) {
                const auto cpu = core[i];
                candidates.push_back({{load[cpu], i, usage}, n, cpu});
            }
        }
    }
    if (!width || width > candidates.size()) {
        return {};
    }
    std::sort(candidates.begin(), candidates.end(), [](const auto& a, const auto& b) {
        return std::tie(a.cost, a.cpu) < std::tie(b.cost, b.cpu);
    });
    Cpus result;
    result.reserve(width);
    CpuNodes available(topology.nodes.size());
    std::vector<unsigned> assigned(distribute_smt ? topology.nodes.size() : 0);
    unsigned used_nodes = 0;
    for (std::size_t i = 0; i < candidates.size() && result.size() < width;) {
        const auto cost = candidates[i].cost;
        do {
            const auto& cpu = candidates[i++];
            available[cpu.node].push_back(cpu.cpu);
        } while (i < candidates.size() && candidates[i].cost == cost);
        // Before a peer reserves its mask, or when it owns one CPU
        // per core, all first choices cost the same. Split a wide job
        // across nodes without skipping any cheaper physical core.
        if (distribute_smt && result.empty() && i == topology.physical &&
            (cost == Cost{} || cost == Cost{0, 0, 1})) {
            auto balanced = balanced_split(available, width);
            if (!balanced.empty()) {
                return balanced;
            }
        }
        // This job may have taken the last free physical cores on
        // several nodes. Supplement those cores with idle siblings on
        // the least populated of the same nodes, at equal cost only.
        // Do not spread a local assignment or skip an unused core.
        if (used_nodes > 1 && std::get<0>(cost) == 0 && std::get<1>(cost) == 0) {
            std::vector<std::size_t> next(assigned.size());
            while (result.size() < width) {
                auto best = available.size();
                for (std::size_t n = 0; n < available.size(); ++n) {
                    if (assigned[n] && next[n] < available[n].size() &&
                        (best == available.size() || assigned[n] < assigned[best])) {
                        best = n;
                    }
                }
                if (best == available.size()) {
                    break;
                }
                result.push_back(available[best][next[best]++]);
                ++assigned[best];
            }
            if (result.size() == width) {
                break;
            }
            // All candidates on the selected nodes were consumed.
            for (std::size_t n = 0; n < next.size(); ++n) {
                if (next[n]) {
                    available[n].clear();
                }
            }
        }
        while (result.size() < width) {
            auto best = available.size();
            std::size_t take = 0;
            for (std::size_t n = 0; n < available.size(); ++n) {
                const auto fit = std::min(width - result.size(), available[n].size());
                if (fit && (best == available.size() || fit > take ||
                            (fit == take && node_load[n] < node_load[best]))) {
                    best = n;
                    take = fit;
                }
            }
            if (!take) {
                break;
            }
            result.insert(result.end(), available[best].begin(), available[best].begin() + take);
            if (distribute_smt) {
                used_nodes += assigned[best] == 0;
                assigned[best] += static_cast<unsigned>(take);
            }
            available[best].clear();
        }
    }
    std::sort(result.begin(), result.end());
    return result;
}

}  // namespace vcftools_ng::input
