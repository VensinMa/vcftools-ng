#include "reader_gate.h"

#include <chrono>
#include <future>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <thread>
#include <vector>

#include <sched.h>
#include <sys/resource.h>

namespace {
using namespace std::chrono_literals;
using vcftools_ng::input::AutomaticCpu;
using vcftools_ng::input::ReaderGate;

void require(bool ok, const char* message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

cpu_set_t current() {
    cpu_set_t cpus;
    require(sched_getaffinity(0, sizeof(cpus), &cpus) == 0, "could not read test mask");
    return cpus;
}

// Called by auto_cpu.py on eight distinct, sparse physical cores. Two
// independent OFDs in this test exercise the kernel's actual lock protocol.
void check(AutomaticCpu& owner, bool cancel) {
    auto peer = std::make_unique<AutomaticCpu>();
    require(peer->allocate(4, 8, true).size() == 4, "explicit peer budget");
    ReaderGate gate(&owner, 7);
    const auto original = current();
    auto active = std::async(std::launch::async, [&] {
        gate.admit(0);
        return current();
    });
    const auto mask = active.get();
    cpu_set_t common;
    CPU_AND(&common, &mask, &original);
    require(CPU_COUNT(&mask) == 4 && CPU_EQUAL(&mask, &common),
            "active reader did not narrow within its inherited mask");
    auto other = std::async(std::launch::async, [&] {
        cpu_set_t single;
        CPU_ZERO(&single);
        for (int i = 0; i < CPU_SETSIZE; ++i) {
            if (CPU_ISSET(i, &original)) {
                CPU_SET(i, &single);
                break;
            }
        }
        require(!sched_setaffinity(0, sizeof(single), &single), "test affinity restriction");
        gate.admit(1);
        const auto unchanged = current();
        return CPU_EQUAL(&unchanged, &single);
    });
    require(other.get(), "reader widened an external restriction");

    std::promise<void> ready;
    auto parked = std::async(std::launch::async, [&] {
        ready.set_value();
        gate.admit(6);
        return current();
    });
    ready.get_future().wait();
    const bool blocked = parked.wait_for(20ms) == std::future_status::timeout;
    if (cancel) {
        gate.finish();
        // A racing consumer poll must never close the gate after shutdown.
        gate.poll();
    } else {
        peer.reset();
        gate.poll();
    }
    const bool released = parked.wait_for(2s) == std::future_status::ready;
    gate.finish();
    const auto recovered = parked.get();
    require(blocked && released && CPU_EQUAL(&recovered, &original), "stuck reader or bad resume");
    const auto after = current();
    require(CPU_EQUAL(&after, &original), "changed the committer's affinity");
}
// Distinct open file descriptions are independent lock owners even in a
// single process. Fill the group without spawning hundreds of commands.
void check_full_group(AutomaticCpu& owner) {
    constexpr unsigned slots = 256;
    rlimit limit{};
    if (getrlimit(RLIMIT_NOFILE, &limit) || limit.rlim_cur < slots + 64) {
        std::cout << "Skipping full group check with limited descriptors\n";
        return;
    }
    const auto allowed = current();
    std::vector<std::unique_ptr<AutomaticCpu>> peers;
    for (unsigned i = 1; i < slots; ++i) {
        auto peer = std::make_unique<AutomaticCpu>();
        require(peer->allocate(1, 8, true).size() == 1, "fixed peer lost its CPU");
        peers.push_back(std::move(peer));
    }
    vcftools_ng::input::cpu_layout::Cpus changed;
    require(owner.reader_limit(8, changed) == 1, "oversubscribed owner must stay runnable");
    AutomaticCpu overflow;
    auto local = overflow.allocate(8, 8, false);
    require(local.size() == 8 && !overflow.tracks_readers(), "full group did not fall back");
    for (auto cpu : local) {
        require(CPU_ISSET(cpu, &allowed), "fallback escaped the inherited CPU set");
    }
    // Free a slot in the middle. The newcomer must rejoin while the
    // command using local fallback is still alive.
    peers[slots / 2].reset();
    {
        AutomaticCpu replacement;
        require(replacement.allocate(8, 8, false).size() == 1 && replacement.tracks_readers(),
                "interior slot was not reusable");
    }
    peers.clear();
    require(owner.reader_limit(8, changed) == 8, "group did not return to full width");
}
}  // namespace

int main() {
    const auto cpus = current();
    if (CPU_COUNT(&cpus) != 8) {
        return 77;
    }
    AutomaticCpu owner;
    if (owner.allocate(8, 8, false, {.adaptive = true, .elastic = true}).size() != 8 || !owner.tracks_readers()) {
        return 77;
    }
    check(owner, false);
    check(owner, true);
    check_full_group(owner);
    std::cout << "READER_GATE_PASS\n";
}
