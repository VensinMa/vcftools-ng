#include "automatic_cpu.h"
#include "cpu_layout.h"
#include "cpu_quota.h"

#include <algorithm>
#include <array>
#include <climits>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>

namespace {

using vcftools_ng::input::CpuNodes;
using vcftools_ng::input::balanced_cpus;
using vcftools_ng::input::local_share;
using vcftools_ng::input::cpu_layout::Cpus;
using vcftools_ng::input::cpu_layout::parse_list;
using vcftools_ng::input::cpu_layout::select;

void require(bool ok, const char* message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

void two_nodes() {
    using vcftools_ng::input::cpu_layout::format_list;
    require(format_list({}).empty() && format_list({5}) == "5" &&
            format_list(parse_list("1-4,8,10-13")) == "1-4,8,10-13",
            "CPU allocation log changed the selected set");
    const std::vector<Cpus> nodes{
        parse_list("0-47,96-143"), parse_list("48-95,144-191")};
    Cpus allowed(192);
    std::iota(allowed.begin(), allowed.end(), 0u);
    Cpus expected;
    for (unsigned round : {0u, 96u}) {
        for (unsigned i = 0; i < 48; ++i) {
            expected.push_back(round + i);
            expected.push_back(round + 48 + i);
        }
    }
    const auto siblings = [](unsigned cpu) {
        return Cpus{cpu % 96, cpu % 96 + 96};
    };
    require(select(allowed, 192, nodes, siblings, 37) == parse_list("0-47"),
            "small pipeline should fit on one node without SMT");
    require(select(allowed, 192, nodes, siblings, 86) ==
                Cpus(expected.begin(), expected.begin() + 96),
            "large pipeline should span physical cores");
    require(select(allowed, 192, nodes, siblings, 97) == expected,
            "keep the SMT budget when physical cores are insufficient");
    for (unsigned budget = 0; budget <= 193; ++budget) {
        unsigned reads = 0;
        const auto result = select(allowed, budget, nodes, [&](unsigned cpu) {
            ++reads;
            return Cpus{cpu % 96, cpu % 96 + 96};
        });
        require(result.size() == std::min(budget, 192u), "budget mismatch");
        require(std::equal(result.begin(), result.end(), expected.begin()),
                "unbalanced physical or SMT placement");
        require(reads <= std::min(budget, 96u), "excess topology lookups");
    }
}

void count_cache() {
    using vcftools_ng::input::CountCache;
    using vcftools_ng::input::interleaved_count_index;
    std::array<int, 16> sample{};
    sample.fill(5);
    for (std::size_t n = 0; n <= sample.size(); ++n) {
        std::fill_n(sample.begin(), n, 2);
        const auto cache = CountCache::classify(sample);
        require(cache.node == (n <= 5 ? 5 : n >= 11 ? 2 : -1) &&
                cache.interleave == (n >= 6 && n <= 10), "incorrect cached count plan");
    }
    sample[1] = sample[3] = sample[5] = 5;
    require(CountCache::classify(sample).node == 2, "thirteen local samples indicate a local scan");
    sample[7] = 5;
    require(CountCache::classify(sample).node == -1, "fine mixtures need stronger evidence");
    for (std::size_t i = 0; i < sample.size(); ++i) {
        sample[i] = static_cast<int>(i % 2);
    }
    auto mixed = CountCache::classify(sample);
    require(!mixed.interleave && mixed.node == -1, "interleaved pages need no reshuffling");
    sample.fill(0);
    sample.back() = -1;
    auto unknown = CountCache::classify(sample);
    require(!unknown.interleave && unknown.node == -1, "never infer a node for a partial sample");
    for (std::size_t count = 1; count <= 1024; ++count) {
        std::vector<bool> seen(count);
        for (std::size_t slot = 0; slot < count; ++slot) {
            const auto index = interleaved_count_index(slot, count);
            require(index < count && !seen[index], "invalid or duplicated count shard");
            seen[index] = true;
        }
    }
    require(interleaved_count_index(1, 11) == 3 &&
            interleaved_count_index(4, 11) == 1, "interleave all four input bands");
}

void sparse_and_asymmetric() {
    // The first sibling of 101 is unavailable. 101 is still a physical-core
    // choice. A memory-only node contributes no CPUs.
    const std::vector<Cpus> nodes{{1, 2, 3, 101, 102, 103}, {}, {5, 105}};
    const auto siblings = [](unsigned cpu) {
        return Cpus{cpu % 100, cpu % 100 + 100};
    };
    const Cpus mask{105, 101, 3, 5, 2, 103, 102, 5};
    require(select(mask, UINT_MAX, nodes, siblings) ==
                Cpus{2, 5, 3, 101, 105, 102, 103},
            "sparse mask or asymmetric nodes");
    require(select({101, 105, 103}, 2, nodes, siblings) == Cpus{101, 105},
            "selected a sibling outside the mask");
    require(select({2, 102, 3, 103}, 3, nodes, siblings) == Cpus{2, 3, 102},
            "single visible node was not physical-first");
    const auto four_way = [](unsigned cpu) {
        return cpu < 4 ? Cpus{0, 1, 2, 3} : Cpus{4, 5, 6, 7};
    };
    require(select(parse_list("0-7"), 8, {{0,1,2,3}, {4,5,6,7}}, four_way) ==
                Cpus{0, 4, 1, 5, 2, 6, 3, 7},
            "SMT rounds were not balanced");
}

void automatic_shares() {
    using vcftools_ng::input::use_count_smt;
    require(use_count_smt(96, 192, 192, 1, true) &&
                use_count_smt(48, 96, 96, 1, true), "complete SMT pair set");
    require(!use_count_smt(96, 192, 128, 1, true) &&
                !use_count_smt(96, 192, 0, 1, true) &&
                !use_count_smt(96, 192, 192, 2, true) &&
                !use_count_smt(96, 192, 192, 1, false) &&
                !use_count_smt(96, 191, 191, 1, false) &&
                !use_count_smt(128, 256, 256, 1, true) &&
                !use_count_smt(16, 32, 32, 1, true), "unsafe SMT promotion");
    const CpuNodes nodes{parse_list("0-47"), parse_list("48-95")};
    for (unsigned peers : {2u, 4u, 8u}) {
        const unsigned width = 96 / peers;
        for (unsigned rank = 0; rank < peers; ++rank) {
            const auto first = nodes[rank % 2].begin() + rank / 2 * width;
            require(local_share(nodes, 96, peers, rank) == Cpus(first, first + width),
                    "equal shares must alternate nodes without overlapping");
        }
    }
    require(local_share(nodes, 96, 3, 0) == parse_list("0-31") &&
                local_share(nodes, 96, 3, 1) == parse_list("48-79") &&
                local_share(nodes, 96, 3, 2) == parse_list("32-47,80-95"),
            "only the third share needs to span both nodes");

    // Uneven shares, sparse CPU numbers and a node with no visible CPUs.
    const CpuNodes sparse{{2, 17, 35, 55}, {}, {4, 29, 87}};
    require(local_share(sparse, 7, 3, 0) == Cpus{2, 17, 35} &&
                local_share(sparse, 7, 3, 1) == Cpus{4, 29} &&
                local_share(sparse, 7, 3, 2) == Cpus{55, 87},
            "seven physical cores must split into sorted shares of 3, 2 and 2");
    require(local_share(sparse, 5, 2, 0) == Cpus{2, 17, 35} &&
                local_share(sparse, 5, 2, 1) == Cpus{4, 29},
            "a smaller quota must leave excess cores unused");
    require(local_share({{8}, {3, 11, 45}}, 3, 1, 0) == Cpus{3, 11, 45},
            "prefer a single fitting node over splitting the share");

    const Cpus cycle{2, 4, 17};
    for (unsigned rank = 0; rank < 5; ++rank) {
        require(local_share(sparse, 3, 5, rank) == Cpus{cycle[rank % 3]},
                "jobs beyond capacity must reuse the available single-CPU shares");
    }
    require(local_share(sparse, 0, 1, 0).empty() &&
                local_share(sparse, 7, 0, 0).empty() &&
                local_share(sparse, 7, 2, 2).empty() &&
                local_share({}, 1, 1, 0).empty() &&
                local_share(sparse, 8, 1, 0).empty(),
            "invalid requests and insufficient topology must not yield partial masks");
}

void dispatch() {
    using vcftools_ng::input::CpuTopology;
    using vcftools_ng::input::CpuGroup;
    using vcftools_ng::input::place_job;
    CpuTopology host;
    host.nodes = {parse_list("0-47"), {}, parse_list("48-95")};
    host.siblings.resize(192);
    host.physical = 96;
    for (unsigned core = 0; core < 96; ++core) {
        host.siblings[core] = {core, core + 96};
    }
    std::vector<unsigned> load(192);
    const auto claim = [&](unsigned n) {
        auto cpus = place_job(host, n, load);
        require(cpus.size() == n && std::is_sorted(cpus.begin(), cpus.end()) &&
                std::adjacent_find(cpus.begin(), cpus.end()) == cpus.end(),
                "wrong explicit job size");
        for (unsigned cpu : cpus) {
            ++load.at(cpu);
        }
        return cpus;
    };
    require(claim(32) == parse_list("0-31") && claim(16) == parse_list("48-63") &&
            claim(24) == parse_list("64-87") && claim(8) == parse_list("32-39") &&
            claim(16) == parse_list("40-47,88-95"),
            "fit on one node whenever possible before splitting the last job");
    require(claim(96) == parse_list("96-191"), "idle SMT threads must precede overlap");
    require(claim(1) == Cpus{0} && claim(1) == Cpus{48},
            "share the least busy CPUs after exhausting all logical CPUs");
    load[150] = 0;
    require(claim(1) == Cpus{150}, "vacated logical CPU must be reusable");
    load[4] = load[100] = load[13] = 0;
    require(claim(1) == Cpus{4}, "a free physical core beats an idle sibling");
    require(place_job(host, 193, load).empty() && place_job(host, 0, load).empty() &&
            place_job(host, 4, {1, 2}).empty(), "invalid placement request");

    for (unsigned i = 1; i < 96; ++i) {
        std::fill(load.begin(), load.end(), 0);
        claim(i);
        claim(96 - i);
        require(std::all_of(load.begin(), load.begin() + 96, [](unsigned x) { return x == 1; }),
                "unequal jobs must not duplicate a physical CPU");
        claim(96);
        require(std::all_of(load.begin(), load.end(), [](unsigned x) { return x == 1; }),
                "SMT round must cover each visible CPU once");
    }
    require(place_job(host, 4, load, {1, 4, 155, 188}) == Cpus{1, 4, 155, 188} &&
            place_job(host, 3, load, {2, 7}).empty(),
            "reader cannot leave its startup mask");
    using vcftools_ng::input::balanced_split;
    require(balanced_split(host.nodes, 64) == parse_list("0-31,48-79") &&
            balanced_split(host.nodes, 49) == parse_list("0-24,48-71"),
            "split a lone wide job evenly over two NUMA nodes");
    for (unsigned n = 49; n <= 62; ++n) {
        const auto cpus = balanced_split(host.nodes, n, 32);
        require(cpus.size() == n && std::is_sorted(cpus.begin(), cpus.end()) &&
                cpus.front() == 0 && cpus[31] == 31 && cpus[32] == 48 &&
                cpus.back() == 48 + n - 33, "preserve room for 32 local readers");
    }
    require(balanced_split(host.nodes, 63, 32) == balanced_split(host.nodes, 63) &&
            balanced_split(host.nodes, 72, 32) == balanced_split(host.nodes, 72),
            "do not change a sufficient local allocation");
    std::fill(load.begin(), load.end(), 0);
    require(place_job(host, 64, load, parse_list("0-95"), true) == parse_list("0-31,48-79"),
            "a late peer can register before reserving any CPU");
    std::fill_n(load.begin(), 96, 1);
    for (unsigned n = 64; n <= 95; ++n) {
        const auto peer = place_job(host, n, load, {}, true);
        require(peer.size() == n && peer.front() >= 96 && host.occupied_nodes(peer) == 2 &&
                    std::count_if(peer.begin(), peer.end(), [](unsigned id) { return id < 144; })
                        == (n + 1) / 2,
                "a late explicit scan must balance equally free siblings");
    }
    require(host.occupied_nodes({}) == 0 && host.occupied_nodes({96, 143}) == 1 &&
                host.occupied_nodes({48, 96}) == 2,
            "node membership must include non-representative CPUs");
    require(host.local_cores(parse_list("0-23")) &&
                host.local_cores(parse_list("144-167")) &&
                host.local_cores({2, 3, 96, 97}) &&
                !host.local_cores({}) && !host.local_cores({0, 96}) &&
                !host.local_cores({2, 48}) && !host.local_cores({192}) &&
                !host.local_cores(parse_list("0-48")),
            "local stream placement needs distinct cores from a single node");
    require(host.stream_cores(parse_list("0-95"), 24) == parse_list("0-23") &&
                host.stream_cores(parse_list("16-47,64-95"), 16) == parse_list("16-31") &&
                host.stream_cores(parse_list("2,4,6,51-75"), 24) == parse_list("51-74") &&
                host.stream_cores(parse_list("0-47"), 16).empty() &&
                host.stream_cores(parse_list("0-7,48-55"), 9).empty() &&
                host.stream_cores(parse_list("0-62,96"), 16).empty() &&
                host.stream_cores({48, 0, 1}, 1).empty() &&
                host.stream_cores({1, 1, 48}, 1).empty() &&
                host.stream_cores({1, 48}, 0).empty(),
            "split BCF stages only within a physical multi-node allocation");
    load[47] = 0;
    load[96] = 1;
    const auto uneven_peer = place_job(host, 64, load, {}, true);
    require(uneven_peer.front() == 47 && uneven_peer.size() == 64 &&
                !std::binary_search(uneven_peer.begin(), uneven_peer.end(), 96),
            "a free core must take priority over balanced SMT");
    for (unsigned n = 64; n <= 94; ++n) {
        std::fill(load.begin(), load.end(), 0);
        for (auto cpu : balanced_split(host.nodes, n)) {
            load[cpu] = 1;
        }
        const auto cpus = place_job(host, 48, load, {}, true);
        require(cpus.size() == 48 &&
                std::count_if(cpus.begin(), cpus.end(), [](unsigned id) { return id % 96 < 48; }) == 24,
                "idle SMT must balance an already split pair");
        std::vector<unsigned> occupied(96);
        for (auto cpu : cpus) {
            require(!load[cpu] && !occupied.at(cpu % 96)++,
                    "logical CPU overlap or duplicate sibling within the default job");
        }
        for (unsigned i = 0; i < host.physical; ++i) {
            require(load[i] || occupied[i], "a physical core was skipped before SMT");
        }
    }
    std::fill(load.begin(), load.end(), 0);
    claim(88);
    require(place_job(host, 48, load, {}, true) == parse_list("88-95,144-183"),
            "a mixed job that fits one node stays local");
    const auto sparse = parse_list("36-37,88-90,96-97,144-145");
    const auto split = place_job(host, 8, load, sparse, true);
    require(split.size() == 8 && std::includes(sparse.begin(), sparse.end(), split.begin(), split.end()),
            "balancing must never escape a restricted mask");
    const vcftools_ng::input::CpuNodes uneven = {
        {0, 1, 2, 3, 4, 5}, {}, {6, 7}, {8, 9, 10, 11}, {12}};
    require(balanced_split(uneven, 0).empty() && balanced_split(uneven, 6).empty() &&
            balanced_split(uneven, 13).empty() && balanced_split(uneven, 14).empty(),
            "delegate local, full-width or invalid requests");
    require(balanced_split(uneven, 7) == parse_list("0-3,8-10") &&
            balanced_split(uneven, 11) == parse_list("0-4,6-11"),
            "choose the smallest feasible set of nodes even under sparse masks");
    require(balanced_split(uneven, 7, 6) == parse_list("0-5,8") &&
            balanced_split(uneven, 11, 6) == parse_list("0-10") &&
            balanced_split(uneven, 7, 32) == balanced_split(uneven, 7),
            "local width must fit the inherited node sizes");
    require(CpuGroup{4, 0, 0}.ceiling(96, 0, true) == 48 &&
            CpuGroup{4, 0, 0}.ceiling(96, 0, false) == 24 &&
            CpuGroup{4, 0, 0}.ceiling(1, 1, true) == 1 &&
            CpuGroup{3, 1, 48}.ceiling(96, 0, true) == 16,
            "recovery headroom only applies to late default jobs");
    const CpuGroup pair{1, 1, 64};
    CpuTopology paired;
    paired.physical = 96;
    paired.nodes = {parse_list("0-47"), parse_list("48-95")};
    require(paired.count_cores(1, 48).empty(), "missing NUMA IDs should disable cache placement");
    paired.node_ids = {2, 5};
    require(paired.count_cores(5, 192) == paired.nodes[1] &&
            paired.count_cores(2, 48) == paired.nodes[0] &&
            paired.count_cores(5, 8) == parse_list("48-55") &&
            paired.count_cores(-1, 96).empty() && paired.count_cores(1, 64).empty(),
            "cache placement must use physical leaders on the sampled Linux node");
    require(paired.worker_nodes({0, 4, 6, 48, 59}) == CpuNodes{{0, 4, 6}, {48, 59}} &&
            paired.worker_nodes({0, 4, 6}).empty() && paired.worker_nodes({0, 48, 99}).empty() &&
            paired.worker_nodes({48, 0}).empty(), "workers need a valid split among physical cores");
    require(paired.output_cores(parse_list("0-95"), 6) == Cpus{0, 48, 1, 49, 2, 50} &&
            paired.output_cores({0, 4, 6, 48, 59}, 4) == Cpus{0, 48, 4, 59},
            "the first active output workers should span the reserved nodes");
    require(paired.output_cores({0, 4}, 1).empty() &&
            paired.output_cores({0, 48, 96}, 2).empty() &&
            paired.output_cores({0, 48}, 0).empty() &&
            paired.output_cores({0, 48}, 2).empty() &&
            paired.output_cores({0, 48}, 3).empty(), "leave unsupported output masks unchanged");
    for (unsigned width = 49; width <= 96; ++width) {
        const auto allocation = width == 96 ? parse_list("0-95") : balanced_split(paired.nodes, width);
        const auto parts = paired.worker_nodes(allocation);
        auto targets = paired.output_cores(allocation, width - 1);
        require(targets.size() == width - 1, "incomplete worker allocation");
        unsigned left = 0;
        for (unsigned i = 0; i < targets.size(); ++i) {
            left += targets[i] < 48;
            const auto right = i + 1 - left;
            require(left <= right + 1 && right <= left + 1,
                    "both nodes must contribute to each balanced prefix");
        }
        std::sort(targets.begin(), targets.end());
        require(std::includes(allocation.begin(), allocation.end(), targets.begin(), targets.end()),
                "each output worker needs a different reserved core");
        for (unsigned side : {0u, 1u}) {
            vcftools_ng::input::CountStartup crowded{parts};
            vcftools_ng::input::CountStartup balanced{parts};
            require(!crowded.target(192), "unrecognized starting CPU");
            Cpus moved;
            for (unsigned i = 0; i < width; ++i) {
                auto destination = crowded.target(parts[side][0]);
                if (destination) {
                    require(i >= 7, "premature count thread placement");
                    moved.push_back(*destination);
                }
                require(!balanced.target(parts[i % 2][0]), "do not disturb a balanced launch");
            }
            require(moved == parts[1 - side], "redistribute only to the reserved physical cores");
        }
    }
    CpuTopology narrow;
    narrow.nodes = {{4, 9}, {6, 14}};
    narrow.node_ids = {0, 1};
    require(narrow.count_cores(0, 4).empty(), "small CPU masks still need both nodes");
    {
        using vcftools_ng::input::ReaderHints;
        const ReaderHints small{.short_count_readers = 48, .mapped_counts = true};
        require(ReaderHints{}.discovery_ms(96) == 3 &&
                ReaderHints{.plan_count_ranges = true}.discovery_ms(96) == 1 &&
                ReaderHints{.mapped_counts = true}.discovery_ms(96) == 2 &&
                small.discovery_ms(95) == 2 && small.discovery_ms(96) == 0,
                "startup window must account for actual physical capacity");
        // A short first job could already have claimed 48 cores before
        // three more jobs arrive. A loaded sibling also occupies a core.
        paired.siblings.resize(96);
        std::vector<unsigned> busy(192);
        for (unsigned i = 0; i < 96; ++i) {
            paired.siblings[i] = {i, i + 96};
            busy[i + (i % 2 ? 96 : 0)] = i < 48;
        }
        require(paired.busy_cores(busy) == 48 &&
                paired.busy_cores(busy, {0, 1, 48, 96, 100, 150}) == 3 &&
                paired.busy_cores(busy, {48, 95, 191}) == 0,
                "count an occupied physical core only once, including its siblings");
        require(CpuGroup{1}.pending_count_share(32, 96, paired, busy) == 32 &&
                CpuGroup{4, 0, 0, 1}.pending_count_share(24, 96, paired, busy) == 16 &&
                CpuGroup{4, 0, 0, 1}.pending_count_share(24, 72, paired, busy) == 8 &&
                CpuGroup{4, 0, 0, 1}.pending_count_share(8, 96, paired, busy) == 8 &&
                CpuGroup{4, 1, 16, 1}.pending_count_share(20, 96, paired, busy) == 20,
                "pending count reservations must share remaining physical cores");
        busy[0] = 0;
        require(CpuGroup{4, 0, 0, 1}.pending_count_share(24, 96, paired, busy) == 17,
                "round up when dividing an uneven number of free cores");
        std::fill(busy.begin(), busy.end(), 1);
        require(CpuGroup{4, 0, 0, 1}.pending_count_share(24, 96, paired, busy) == 24,
                "saturated sets must stay runnable");
    }
    require(pair.can_match_pair(paired, 192) &&
                !pair.can_match_pair(paired, 191) &&
                !CpuGroup{1, 1, 63}.can_match_pair(paired, 192) &&
                !CpuGroup{1, 1, 96}.can_match_pair(paired, 192) &&
                !CpuGroup{2, 1, 64}.can_match_pair(paired, 192) &&
                pair.share(96, 0, 192, true) == 64 &&
                pair.ceiling(96, 0, true, 192, true) == 64 &&
                CpuGroup{1, 1, 95}.share(96, 0, 192, true) == 95 &&
                CpuGroup{2, 1, 80}.share(96, 1, 192, true) == 32 &&
                CpuGroup{1, 1, 63}.share(96, 0, 192, true) == 33 &&
                pair.share(96, 0, 104, true) == 40,
            "invalid paired scan CPU capacity");
    paired.paired = false;
    require(!pair.can_match_pair(paired, 192), "partial SMT topology matched a pair");
    paired.paired = true;
    paired.nodes = {parse_list("0-31"), parse_list("32-95")};
    require(paired.count_cores(2, 96).empty() && paired.count_cores(5, 96).empty(),
            "do not cap a wide count scan under an asymmetric CPU mask");
    require(!pair.can_match_pair(paired, 192), "asymmetric topology matched a pair");
    require(CpuGroup{1, 1, 95}.share(96, 0, 192) == 48 &&
            CpuGroup{1, 1, 95}.share(96, 0, 100) == 5 &&
            CpuGroup{1, 1, 95}.share(96, 0, 96) == 1 &&
            CpuGroup{2, 1, 80}.share(96, 1, 192) == 32 &&
            CpuGroup{1, 1, 64}.share(96, 0, 192) == 48 &&
            CpuGroup{1, 1, 64}.share(96, 0, 104) == 40 &&
            CpuGroup{1, 1, 64}.share(96, 0, 96) == 32 &&
            CpuGroup{1, 1, 63}.share(96, 0, 192) == 33 &&
            CpuGroup{2, 1, 48}.share(96, 1, 192) == 24,
            "relieve near-saturation with idle siblings without exceeding the allocation");
    const CpuGroup mixed{2, 1, 48};
    require(mixed.share(96, 0) == 24 && mixed.share(96, 1) == 24 &&
            mixed.share(95, 0) == 24 && mixed.share(95, 1) == 23 &&
            mixed.share(0, 0) == 0 && mixed.share(96, 2) == 0,
            "divide remaining cores after explicit requests");
    require(CpuGroup{3, 5, 192}.share(96, 2) == 12 &&
            CpuGroup{9, 0, 0}.share(4, 8) == 1 && CpuGroup{}.share(48, 0) == 0,
            "oversubscription must not starve a default job");
}

void quota() {
    namespace q = vcftools_ng::input::cpu_quota;
    require(q::cpus("250000", "100000") == 3 && q::cpus("100000", "100000") == 1 &&
            q::cpus("1", "100000") == 1 && q::cpus("18446744073709551615", "2") == UINT_MAX,
            "ceil fractional CPU allowance without overflow");
    for (const char* value : {"max", "", "-1", "0", "1.5", "7x", "18446744073709551616"}) {
        require(!q::cpus(value, "100000") && !q::cpus("100000", value),
                "invalid or unlimited quota treated as a budget");
    }
    const auto fake = [](const std::string& path) -> q::Limit {
        if (path == "/a/b/c") return 9;
        if (path == "/a") return 3;
        if (path.empty()) return 8;
        return {};
    };
    require(q::ancestors("/a/b/c", fake) == 3 && q::ancestors("/a/", fake) == 3 &&
            q::ancestors("/", fake) == 8, "cgroup ancestors must cap the leaf");
    for (const char* bad : {"relative", "//a", "/a/..", "/a/./c", "/a/../x", "/a//c"}) {
        require(q::ancestors(bad, fake) == 8, "invalid hierarchy escaped the root check");
    }

    namespace fs = std::filesystem;
    auto pattern = (fs::temp_directory_path() / "vcftools-ng-cgroup.XXXXXX").string();
    require(mkdtemp(pattern.data()) != nullptr, "could not create mock cgroup mount");
    struct Cleanup {
        fs::path root;
        ~Cleanup() { std::error_code ignored; fs::remove_all(root, ignored); }
    } tmp{pattern};
    const auto group = tmp.root / "membership";
    const auto detect = [&] { return q::detect(tmp.root.string(), group.string()); };
    fs::create_directories(tmp.root / "user.slice/child:7");
    std::ofstream(group) << "0::/user.slice/child:7\n";
    std::ofstream(tmp.root / "user.slice/child:7/cpu.max") << "max 100000\n";
    std::ofstream(tmp.root / "user.slice/cpu.max") << "350000 100000\n";
    require(detect() == 4, "v2 parent quota with unlimited leaf");
    std::ofstream(tmp.root / "cpu.max") << "200000 100000\n";
    require(detect() == 2, "v2 root quota must still apply");
    fs::remove(tmp.root / "cpu.max");
    fs::create_directories(tmp.root / "cpu,cpuacct/foo");
    std::ofstream(group) << "3:cpu,cpuacct:/foo/bar\n1:cpuset:/other\n";
    std::ofstream(tmp.root / "cpu,cpuacct/foo/cpu.cfs_quota_us") << "600000\n";
    std::ofstream(tmp.root / "cpu,cpuacct/foo/cpu.cfs_period_us") << "100000\n";
    require(detect() == 6, "v1 combined controller parent quota");
    std::ofstream(tmp.root / "cpu,cpuacct/foo/cpu.cfs_quota_us") << "-1\n";
    require(!detect(), "unlimited v1 hierarchy");
}

void cache_locality() {
    using vcftools_ng::input::cache_groups;
    using vcftools_ng::input::reader_groups;
    using vcftools_ng::input::CpuGroup;
    require(CpuGroup{1, 0, 0}.allow_reader_groups(false, 16) &&
            CpuGroup{0, 1, 16}.allow_reader_groups(true, 16), "single-reader job");
    require(CpuGroup{1, 1, 12}.allow_reader_groups(true, 16) &&
            CpuGroup{1, 1, 12}.allow_reader_groups(false, 16) &&
            !CpuGroup{2, 1, 12}.allow_reader_groups(false, 16) &&
            !CpuGroup{1, 2, 12}.allow_reader_groups(false, 16) &&
            !CpuGroup{1, 1, 16}.allow_reader_groups(false, 16), "mixed reader placement");
    require(!CpuGroup{1, 1, 16}.allow_reader_groups(true, 16) &&
            !CpuGroup{0, 2, 24}.allow_reader_groups(true, 16), "fully subscribed placement");
    unsigned lookups = 0;
    const auto groups = cache_groups({1, 3, 6, 8, 14}, [&](unsigned cpu) -> Cpus {
        ++lookups;
        return cpu == 1 ? Cpus{0, 1, 6, 8, 11} : Cpus{3, 4, 14};
    });
    require(groups == CpuNodes{{1, 6, 8}, {3, 14}} && lookups == 2,
            "filter CPU cache lists to a noncontiguous inherited set");
    const auto all = reader_groups(groups, 5);
    require(all.size() == 5 && std::count(all.begin(), all.end(), 0u) == 3 &&
            std::count(all.begin(), all.end(), 1u) == 2, "asymmetric cache capacities");
    require(reader_groups(groups, 0).empty() && reader_groups(groups, 6).empty() &&
            reader_groups({{1, 3}}, 2).empty(), "unsupported cache assignment");

    const CpuNodes equal{{0, 2, 8}, {1, 3, 9}, {4, 6, 10}, {5, 7, 11}};
    const auto active = reader_groups(equal, 11);
    require(active.size() == 11, "unused CPU slot");
    std::vector<unsigned> assigned(equal.size());
    for (const auto group : active) {
        require(group < equal.size(), "invalid cache group index");
        ++assigned[group];
        auto [least, most] = std::minmax_element(assigned.begin(), assigned.end());
        require(*most - *least <= 1, "parked readers should leave a balanced prefix");
    }
    const auto identity = [](unsigned cpu) { return Cpus{cpu}; };
    require(cache_groups({3, 1}, identity).empty() && cache_groups({1, 1}, identity).empty(),
            "invalid startup mask");
    require(cache_groups({1, 2}, [](unsigned) { return Cpus{}; }).empty(),
            "missing cache list");
    require(cache_groups({1, 2}, [](unsigned) { return Cpus{2}; }).empty(),
            "cache list missing its representative");
    require(cache_groups({1, 2}, [](unsigned cpu) {
                return cpu == 1 ? Cpus{1} : Cpus{1, 2};
            }).empty(), "overlapping cache groups");
}

void count_scan_placement() {
    using vcftools_ng::input::count_scan_cores;
    vcftools_ng::input::CpuTopology topology;
    for (const auto& [a, b, expected] :
         {std::array{24U, 24U, 48U}, std::array{32U, 32U, 64U},
          std::array{48U, 48U, 64U}, std::array{64U, 64U, 86U},
          std::array{48U, 40U, 88U}}) {
        topology.nodes = {Cpus(a), Cpus(b)};
        topology.physical = a + b;
        require(topology.count_scan_limit() == expected, "large count reader limit");
    }
    topology.nodes = {Cpus(96)};
    topology.physical = 96;
    require(topology.count_scan_limit() == 96, "keep a single node available");
    const CpuNodes nodes{{0, 1, 2, 3, 4, 5, 6, 7}, {8, 9, 10, 11, 12, 13, 14, 15}};
    const auto shared = [](unsigned cpu) {
        const auto base = cpu / 4 * 4;
        return Cpus{base, base + 1, base + 2, base + 3};
    };
    require(count_scan_cores(nodes, 1, shared).empty() &&
            count_scan_cores(nodes, 17, shared).empty(), "unavailable count width");
    require(count_scan_cores(nodes, 2, shared) == Cpus{0, 8} &&
            count_scan_cores(nodes, 4, shared) == Cpus{0, 4, 8, 12} &&
            count_scan_cores(nodes, 7, shared) == Cpus{0, 1, 4, 5, 8, 9, 12},
            "use separate last-level caches before adjacent cores");
    const CpuNodes sparse{{1, 3, 5, 7}, {}, {8, 11}};
    require(count_scan_cores(sparse, 5, shared) == Cpus{1, 3, 5, 8, 11} &&
            count_scan_cores({{1, 3, 5, 7}}, 3, shared) == Cpus{1, 3, 5},
            "respect sparse masks and unequal cache capacities");
    require(count_scan_cores({{1, 3}, {8, 10}}, 2, shared).empty() &&
            count_scan_cores(nodes, 4, [](unsigned) { return Cpus{}; }).empty() &&
            count_scan_cores({{0, 1, 4}, {0, 5}}, 3, shared).empty(),
            "missing or inconsistent cache topology");
}


void invalid_topology() {
    const Cpus mask{6, 3, 1, 1, 2};
    const std::vector<Cpus> nodes{{1, 2}, {3, 6}};
    const auto alone = [](unsigned cpu) { return Cpus{cpu}; };
    const Cpus lowest{1, 2};
    require(select(mask, 2, {}, alone) == lowest, "missing NUMA info");
    require(select(mask, 2, {{1, 2}, {3}}, alone) == lowest, "missing CPU");
    require(select(mask, 2, {{1, 2}, {2, 3, 6}}, alone) == lowest,
            "overlapping nodes");
    for (const Cpus& wrong : std::vector<Cpus>{{}, {6}, {3, 3}, {1, 3}, {6, 3}}) {
        require(select(mask, 2, nodes, [&](unsigned cpu) {
                    return cpu == 3 ? wrong : Cpus{cpu};
                }) == lowest, "inconsistent sibling group");
    }
    for (const auto* bad : {"", "x", "3-2", "1-", "-2", "1,", "1,,2",
                            "0-3,3", "1-4x", "0-4294967295", "4294967296"}) {
        require(parse_list(bad).empty(), "invalid CPU list accepted");
    }
    require(balanced_cpus({}, 4).empty() && balanced_cpus(mask, 0).empty() &&
                balanced_cpus(mask, 1) == Cpus{1}, "empty/single budget");
    require(balanced_cpus({UINT_MAX, 7, 2, 2}, 2) == Cpus{2, 7},
            "unknown CPU must force lowest-CPU fallback");
}

}  // namespace

int main() {
    two_nodes();
    count_cache();
    sparse_and_asymmetric();
    automatic_shares();
    dispatch();
    quota();
    cache_locality();
    count_scan_placement();
    invalid_topology();
    std::cout << "CPU_LAYOUT_PASS\n";
}
