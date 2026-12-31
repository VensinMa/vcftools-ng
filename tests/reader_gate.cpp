#include "reader_gate.h"

#include <algorithm>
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

void check_count_startup() {
    using vcftools_ng::input::ReaderGate;
    const auto allowed = current();
    std::vector<unsigned> cpus;
    for (unsigned i = 0; i < CPU_SETSIZE; ++i) {
        if (CPU_ISSET(i, &allowed)) {
            cpus.push_back(i);
        }
    }
    require(cpus.size() > 1, "count test needs multiple CPUs");
    const auto count = static_cast<unsigned>(cpus.size());
    ReaderGate gate(nullptr, count, cpus);
    std::vector<std::future<void>> readers;
    for (unsigned i = 0; i < count; ++i) {
        readers.push_back(std::async(std::launch::async, [&, i] {
            gate.start(i);
            for (unsigned shard = 0; shard < 3; ++shard) {
                gate.admit(i);
                auto mask = current();
                require(CPU_COUNT(&mask) == 1 && CPU_ISSET(cpus[i], &mask),
                        "wrong initial BGZF reader CPU");
            }
            gate.admit(i);
            auto mask = current();
            require(CPU_EQUAL(&mask, &allowed), "initial reader CPU did not expire");
        }));
    }
    for (auto& reader : readers) {
        reader.get();
    }
    for (bool before : {false, true}) {
        std::async(std::launch::async, [&] {
            ReaderGate restricted(nullptr, count, cpus);
            cpu_set_t subset;
            CPU_ZERO(&subset);
            CPU_SET(cpus.back(), &subset);
            if (!before) {
                restricted.start(0);
            }
            require(!sched_setaffinity(0, sizeof(subset), &subset), "restrict startup test");
            if (before) {
                restricted.start(0);
            }
            for (unsigned i = 0; i < 5; ++i) {
                restricted.admit(0);
                auto mask = current();
                require(CPU_EQUAL(&mask, &subset), "overrode external reader mask");
            }
        }).get();
    }
}

void check_count_targets() {
    const auto allowed = current();
    std::vector<unsigned> cpus;
    for (unsigned i = 0; i < CPU_SETSIZE; ++i) {
        if (CPU_ISSET(i, &allowed)) {
            cpus.push_back(i);
        }
    }
    vcftools_ng::input::CountReaderPlacement placement({}, cpus);
    std::vector<std::future<cpu_set_t>> readers;
    for (unsigned i = 0; i < cpus.size(); ++i) {
        readers.push_back(std::async(std::launch::async, [&, i] {
            placement.enter(i);
            return current();
        }));
    }
    for (unsigned i = 0; i < readers.size(); ++i) {
        const auto affinity = readers[i].get();
        require(CPU_COUNT(&affinity) == 1 && CPU_ISSET(cpus[i], &affinity),
                "reader missed its assigned physical core");
    }
    auto restricted = std::async(std::launch::async, [&] {
        cpu_set_t subset;
        CPU_ZERO(&subset);
        CPU_SET(cpus.back(), &subset);
        require(!sched_setaffinity(0, sizeof(subset), &subset), "test count reader restriction");
        placement.enter(0);
        const auto actual = current();
        return CPU_EQUAL(&actual, &subset);
    });
    require(restricted.get(), "count reader overrode an external CPU restriction");
    const auto after = current();
    require(CPU_EQUAL(&after, &allowed), "count reader changed the parent mask");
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

// A peer can finish placement during alignment or BGZF range planning.
// Its four cores should be left alone before readers start.
void check_count_slot() {
    {
        AutomaticCpu small, other;
        const auto active = small.allocate(8, 8, true,
                                           {.short_count_readers = 3, .mapped_counts = true});
        require(active.size() == 3, "short count charged the full manual ceiling");
        const auto remaining = other.allocate(8, 8, false);
        require(remaining.size() == 5, "unused fixed charge was not returned at placement");
        for (unsigned cpu : active) {
            require(!std::binary_search(remaining.begin(), remaining.end(), cpu),
                    "a later job overlapped a short reservation");
        }
    }
    for (bool blocks : {false, true}) {
        std::async(std::launch::async, [blocks] {
            AutomaticCpu owner, peer;
            const auto active = owner.allocate(8, 8, false, {
                .mapped_counts = !blocks, .plan_count_ranges = blocks});
            require(active.size() == 8 && owner.count_readers(8, blocks) == 8,
                    "lone count lost its reservation");
            const auto busy = peer.allocate(4, 8, true);
            require(busy.size() == 4 && peer.count_readers(4, blocks) == 4,
                    "late explicit count lost its budget");
            require(owner.count_readers(8, blocks) == 4 && owner.count_readers(4, blocks) == 4,
                    "count did not yield to a peer before assigning shards");
            const auto mask = current();
            require(CPU_COUNT(&mask) == 4, "wrong count affinity after a late arrival");
            for (unsigned cpu : busy) {
                require(!CPU_ISSET(cpu, &mask), "count reused a busy CPU");
            }
        }).get();
    }
}

// A permanently narrowed stream must release both its CPU mask and the
// unused portion of its fixed-slot charge. Run it on an independent thread
// so that the following job still inherits the original eight CPUs.
void check_stream_slot() {
    AutomaticCpu stream;
    const auto active = std::async(std::launch::async, [&] {
        require(stream.allocate(8, 8, true).size() == 8, "missing explicit budget");
        require(stream.localize_stream(1), "failed to place a single reader");
        return current();
    }).get();
    require(CPU_COUNT(&active) == 1 && !stream.tracks_readers(), "lost fixed placement");
    AutomaticCpu next;
    const auto spare = next.allocate(8, 8, false);
    require(spare.size() == 7, "unused fixed slots still charged to next job");
    for (auto cpu : spare) {
        require(!CPU_ISSET(cpu, &active), "stream's active CPU was released");
    }
}
}  // namespace

int main() {
    const auto cpus = current();
    if (CPU_COUNT(&cpus) != 8) {
        return 77;
    }
    {
        AutomaticCpu owner;
        if (owner.allocate(8, 8, false, {.adaptive = true, .elastic = true}).size() != 8 || !owner.tracks_readers()) {
            return 77;
        }
        check(owner, false);
        check(owner, true);
        check_full_group(owner);
    }
    check_count_startup();
    check_count_targets();
    check_count_slot();
    check_stream_slot();
    std::cout << "READER_GATE_PASS\n";
}
