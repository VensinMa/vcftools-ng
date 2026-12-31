#pragma once

#include <algorithm>
#include <charconv>
#include <cstddef>
#include <fstream>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace vcftools_ng::input {
namespace cpu_layout {

using Cpus = std::vector<unsigned>;

// CPU sets in allocation logs use the same sorted list format as sysfs.
inline std::string format_list(const Cpus& cpus) {
    std::string result;
    for (std::size_t i = 0; i < cpus.size(); ++i) {
        if (i) {
            result += ',';
        }
        const auto first = cpus[i];
        result += std::to_string(first);
        while (i + 1 < cpus.size() && cpus[i + 1] == cpus[i] + 1) {
            ++i;
        }
        if (first != cpus[i]) {
            result += '-';
            result += std::to_string(cpus[i]);
        }
    }
    return result;
}

// Linux list format, e.g. "0-47,96-143". Reject malformed/overlapping
// ranges and limit expansion even if a sysfs file is unexpectedly large.
inline Cpus parse_list(std::string_view text) {
    constexpr std::size_t max_entries = 1U << 20;
    Cpus result;
    const auto number = [&](unsigned& n) {
        const auto parsed = std::from_chars(text.data(), text.data() + text.size(), n);
        if (parsed.ec != std::errc{}) {
            return false;
        }
        text.remove_prefix(parsed.ptr - text.data());
        return true;
    };
    while (!text.empty()) {
        unsigned first;
        if (!number(first) || (!result.empty() && first <= result.back())) {
            return {};
        }
        unsigned last = first;
        if (!text.empty() && text.front() == '-') {
            text.remove_prefix(1);
            if (!number(last) || last < first) {
                return {};
            }
        }
        if (last - first >= max_entries - result.size()) {
            return {};
        }
        for (unsigned cpu = first;; ++cpu) {
            result.push_back(cpu);
            if (cpu == last) {
                break;
            }
        }
        if (text.empty()) {
            break;
        }
        if (text.front() != ',' || text.size() == 1) {
            return {};
        }
        text.remove_prefix(1);
    }
    return result;
}

// The sibling lookup is lazy: a small budget needs one lookup per chosen
// physical core, not one per logical CPU on the machine.
template <typename Lookup>
Cpus select(Cpus allowed, unsigned budget, const std::vector<Cpus>& nodes,
            Lookup siblings, unsigned active_workers = 0) {
    if (!std::is_sorted(allowed.begin(), allowed.end())) {
        std::sort(allowed.begin(), allowed.end());
    }
    allowed.erase(std::unique(allowed.begin(), allowed.end()), allowed.end());
    const auto limit = std::min<std::size_t>(budget, allowed.size());
    const auto lowest = [&] {
        return Cpus(allowed.begin(), allowed.begin() + limit);
    };
    if (limit <= 1 || nodes.empty()) {
        return lowest();
    }

    // Index by position in the affinity mask, never by a potentially sparse
    // kernel CPU number. Check complete, disjoint node coverage first.
    struct Node {
        std::vector<std::size_t> candidates;
        std::vector<Cpus> cores;
        std::size_t cursor = 0;
        std::size_t used = 0;
    };
    std::vector<Node> state(nodes.size());
    std::vector<std::size_t> owner(allowed.size(), nodes.size());
    for (std::size_t n = 0; n < nodes.size(); ++n) {
        for (unsigned cpu : nodes[n]) {
            const auto it = std::lower_bound(allowed.begin(), allowed.end(), cpu);
            if (it == allowed.end() || *it != cpu) {
                continue;
            }
            auto& id = owner[it - allowed.begin()];
            if (id != nodes.size()) {
                return lowest();
            }
            id = n;
        }
    }
    for (std::size_t i = 0; i < allowed.size(); ++i) {
        if (owner[i] == nodes.size()) {
            return lowest();
        }
        state[owner[i]].candidates.push_back(i);
    }

    std::vector<bool> claimed(allowed.size());
    Cpus result;
    result.reserve(limit);
    for (std::size_t round = 0; result.size() < limit; ++round) {
        const auto before = result.size();
        for (auto& node : state) {
            node.cursor = 0;
        }
        while (result.size() < limit) {
            // Prefer the least-used eligible node, including after a node
            // ran out of physical cores in a previous round.
            auto chosen = nodes.size();
            for (std::size_t n = 0; n < state.size(); ++n) {
                auto& node = state[n];
                const auto size = round ? node.cores.size() : node.candidates.size();
                while (node.cursor < size &&
                       (round ? node.cores[node.cursor].size() <= round
                              : claimed[node.candidates[node.cursor]])) {
                    ++node.cursor;
                }
                if (node.cursor < size &&
                    (chosen == nodes.size() || node.used < state[chosen].used)) {
                    chosen = n;
                }
            }
            if (chosen == nodes.size()) {
                break;
            }
            auto& node = state[chosen];
            ++node.used;
            if (round) {
                result.push_back(node.cores[node.cursor++][round]);
                continue;
            }

            const auto cpu = allowed[node.candidates[node.cursor++]];
            auto core = siblings(cpu);
            if (!std::is_sorted(core.begin(), core.end()) ||
                std::adjacent_find(core.begin(), core.end()) != core.end() ||
                !std::binary_search(core.begin(), core.end(), cpu)) {
                return lowest();
            }
            Cpus visible;
            for (unsigned sibling : core) {
                const auto it = std::lower_bound(allowed.begin(), allowed.end(), sibling);
                if (it == allowed.end() || *it != sibling) {
                    continue;
                }
                const auto i = static_cast<std::size_t>(it - allowed.begin());
                if (owner[i] != chosen || claimed[i]) {
                    return lowest();
                }
                claimed[i] = true;
                visible.push_back(sibling);
            }
            node.cores.push_back(std::move(visible));
            result.push_back(cpu);
        }
        if (before == result.size()) {
            return lowest();
        }
        if (!round && active_workers && result.size() >= active_workers) {
            // An ordered pipeline below its CPU budget can avoid SMT. Keep
            // every physical core on the first node that fits, otherwise
            // use the physical cores across all allowed nodes.
            for (const auto& node : state) {
                if (node.cores.size() >= active_workers) {
                    Cpus local;
                    for (const auto& core : node.cores) {
                        local.push_back(core.front());
                    }
                    return local;
                }
            }
            return result;
        }
    }
    return result;
}

#if defined(__linux__)
inline Cpus read_list(const std::string& path) {
    std::ifstream input(path);
    std::string line;
    if (!std::getline(input, line)) {
        return {};
    }
    return parse_list(line);
}
#endif

}  // namespace cpu_layout

inline std::vector<unsigned> balanced_cpus(
    const std::vector<unsigned>& allowed, unsigned budget,
    unsigned active_workers = 0) {
    if (!budget || allowed.empty()) {
        return {};
    }
    if (budget == 1 || allowed.size() == 1) {
        return {*std::min_element(allowed.begin(), allowed.end())};
    }
    std::vector<cpu_layout::Cpus> nodes;
#if defined(__linux__)
    for (unsigned n : cpu_layout::read_list("/sys/devices/system/node/online")) {
        nodes.push_back(cpu_layout::read_list(
            "/sys/devices/system/node/node" + std::to_string(n) + "/cpulist"));
    }
    const auto siblings = [](unsigned cpu) {
        return cpu_layout::read_list("/sys/devices/system/cpu/cpu" +
            std::to_string(cpu) + "/topology/thread_siblings_list");
    };
#else
    const auto siblings = [](unsigned) { return cpu_layout::Cpus{}; };
#endif
    return cpu_layout::select(allowed, budget, nodes, siblings, active_workers);
}

}  // namespace vcftools_ng::input
