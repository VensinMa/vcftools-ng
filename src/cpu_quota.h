#pragma once

#include <algorithm>
#include <charconv>
#include <cstdint>
#include <fstream>
#include <limits>
#include <optional>
#include <string>
#include <string_view>

namespace vcftools_ng::input::cpu_quota {

using Limit = std::optional<unsigned>;

inline Limit cpus(std::string_view quota, std::string_view period) {
    const auto number = [](std::string_view text, std::uint64_t& value) {
        if (text.empty()) {
            return false;
        }
        const auto end = text.data() + text.size();
        const auto parsed = std::from_chars(text.data(), end, value);
        return parsed.ec == std::errc{} && parsed.ptr == end && value != 0;
    };
    std::uint64_t q, p;
    if (!number(quota, q) || !number(period, p)) {
        // v2 "max", v1 "-1", or a missing/malformed control file.
        return {};
    }
    return static_cast<unsigned>(std::min<std::uint64_t>(
        1 + (q - 1) / p, std::numeric_limits<unsigned>::max()));
}

// Walk the process's hierarchy, including the visible root. A namespace
// can report paths with ".." when the real cgroup is outside its view.
// Never follow those above the mount. The root may still have a quota.
template<class Read>
inline Limit ancestors(std::string path, Read read) {
    if (!path.starts_with('/') || path.find("//") != std::string::npos ||
        path.ends_with("/..") || path.ends_with("/.") ||
        path.find("/../") != std::string::npos || path.find("/./") != std::string::npos) {
        path.clear();
    }
    if (path.ends_with('/')) {
        path.pop_back();
    }
    Limit limit;
    for (;;) {
        if (const auto n = read(path); n && (!limit || *n < *limit)) {
            limit = n;
        }
        if (path.empty() || limit == 1) {
            return limit;
        }
        path.resize(path.rfind('/'));
    }
}

// Linux's conventional cgroup mounts. Keep inspecting the root if procfs
// is not accessible or the cgroup namespace hides part of the hierarchy.
inline Limit detect(const std::string& root = "/sys/fs/cgroup",
                    const std::string& membership = "/proc/self/cgroup") {
    std::ifstream input(membership);
    std::string v1, v2, line;
    while (std::getline(input, line)) {
        const auto first = line.find(':');
        if (first == std::string::npos) {
            continue;
        }
        const auto last = line.find(':', first + 1);
        if (last == std::string::npos) {
            continue;
        }
        if (line.starts_with("0::")) {
            v2 = line.substr(3);
        } else if (("," + line.substr(first + 1, last - first - 1) + ",").find(",cpu,")
                   != std::string::npos) {
            v1 = line.substr(last + 1);
        }
    }
    auto limit = ancestors(v2, [&](const auto& path) -> Limit {
        std::ifstream maximum(root + path + "/cpu.max");
        std::string quota, period;
        if (maximum >> quota >> period) {
            return cpus(quota, period);
        }
        return {};
    });
    if (v1.empty() && !v2.empty()) {
        return limit;
    }
    for (const char* mount : {"/cpu", "/cpu,cpuacct", "/cpuacct,cpu"}) {
        const auto legacy = ancestors(v1, [&](const auto& path) -> Limit {
            const auto dir = root + mount + path;
            std::ifstream q(dir + "/cpu.cfs_quota_us");
            std::string quota, period;
            if (q >> quota && std::ifstream(dir + "/cpu.cfs_period_us") >> period) {
                return cpus(quota, period);
            }
            return {};
        });
        if (legacy && (!limit || *legacy < *limit)) {
            limit = legacy;
        }
    }
    return limit;
}

}  // namespace vcftools_ng::input::cpu_quota
