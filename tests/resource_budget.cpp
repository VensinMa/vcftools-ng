#include "resource_budget.h"
#include "input_source.h"
#include "statistics_writer.h"

#include <array>
#include <climits>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace {

constexpr std::uintmax_t mib = 1024 * 1024;
using vcftools_ng::resources::probe_count_mapping;
static_assert(!probe_count_mapping(8 * 1024 * mib, 96));
static_assert(!probe_count_mapping(8 * 1024 * mib + 1, 7));
static_assert(probe_count_mapping(8 * 1024 * mib + 1, 8));
static_assert(probe_count_mapping(32 * 1024 * mib, 96));
static_assert(!probe_count_mapping(32 * 1024 * mib + 1, 192));

using vcftools_ng::resources::count_read_bytes;
static_assert(count_read_bytes(8 * 1024 * mib, 96) == mib / 4);
static_assert(count_read_bytes(8 * 1024 * mib + 1, 7) == mib);
static_assert(count_read_bytes(8 * 1024 * mib + 1, 8) == mib / 4);
static_assert(count_read_bytes(32 * 1024 * mib, 96) == mib / 4);
static_assert(count_read_bytes(32 * 1024 * mib + 1, 192) == mib);

using vcftools_ng::resources::short_count_readers;
static_assert(short_count_readers(0) == 0);
static_assert(short_count_readers(1) == 8);
static_assert(short_count_readers(16 * mib) == 8);
static_assert(short_count_readers(16 * mib + 1) == 9);
static_assert(short_count_readers(32 * mib) == 16);
static_assert(short_count_readers(64 * mib - 1) == 32);
static_assert(short_count_readers(64 * mib) == 32);
static_assert(short_count_readers(64 * mib + 1) == 33);
static_assert(short_count_readers(96 * mib) == 48);
static_assert(short_count_readers(256 * mib - 1) == 48);
static_assert(short_count_readers(256 * mib) == 0);
static_assert(short_count_readers(16 * 1024 * mib) == 0);

void require(bool condition, const char* message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void check_statistics_writers() {
    using vcftools_ng::output::StatisticsWriter;
    using vcftools_ng::resources::statistics_writers;
    for (unsigned readers = 1; readers <= 192; ++readers) {
        for (unsigned files = 0; files <= 5; ++files) {
            const auto writers = statistics_writers(readers, files);
            require(writers <= 2 && (writers == 0 || 2 * writers < files),
                    "invalid statistics file assignment");
            require(readers - writers >= std::min(readers, 64u),
                    "output scheduling removed required readers");
        }
    }
    require(statistics_writers(65, 5) == 1 && statistics_writers(95, 5) == 2,
            "wide scan did not reserve output CPUs");

    std::ostringstream left, right;
    StatisticsWriter writer(left, right);
    std::string expected;
    writer.submit({}, {});
    for (int i = 0; i < 1024; ++i) {
        expected += std::to_string(i) + "\n";
        writer.submit(std::to_string(i) + "\n", std::string(1, 'x'));
    }
    writer.finish();
    require(left.str() == expected && right.str() == std::string(1024, 'x'),
            "statistics writer reordered or lost data");

    for (bool exceptions : {false, true}) {
        std::ostringstream first;
        struct Broken : std::streambuf {} broken;
        std::ostream second(&broken);
        if (exceptions) {
            second.exceptions(std::ios::badbit | std::ios::failbit);
        }
        bool failed = false;
        try {
            StatisticsWriter fault(first, second);
            for (int i = 0; i < (exceptions ? 1 : 1024); ++i) {
                fault.submit("first", "second");
            }
            fault.finish();
        } catch (const std::exception&) {
            failed = true;
        }
        require(failed, "statistics writer did not report a failed stream");
    }
    StatisticsWriter cancelled(left, right);
    cancelled.submit("pending", "pending");
}

}  // namespace

int main() {
    check_statistics_writers();
    using vcftools_ng::resources::plan_fused_bgzf_recode;
    using vcftools_ng::resources::plan_generic_outputs;
    using vcftools_ng::resources::valid;

    using vcftools_ng::resources::index_workers;
    for (unsigned budget = 1; budget <= 256; ++budget) {
        for (unsigned active = 0; active <= budget + 1; ++active) {
            const unsigned room = budget > active + 3 ? budget - active - 3 : 0;
            require(index_workers(budget, active, true) == room,
                    "BCF indexing budget changed");
            require(index_workers(budget, active, false) == std::min(3u, room),
                    "VCF indexing exceeded useful parallelism or available slots");
        }
    }
    require(index_workers(2, UINT_MAX, false) == 0, "index planner wrapped");

    using vcftools_ng::resources::recode_reader_limit;
    constexpr std::size_t block = 64 * 1024;
    require(recode_reader_limit(96, 64, 96, 64 * block) == 32, "dense output failed to throttle");
    require(recode_reader_limit(96, 64, 32, 45 * block) == 32, "lost hysteresis");
    require(recode_reader_limit(96, 64, 32, 31 * block) == 96, "sparse output did not recover");
    require(recode_reader_limit(96, 94, 96, 94 * block) == 32, "wide reader floor changed");
    require(recode_reader_limit(96, 94, 32, 46 * block) == 96, "wide sparse output did not recover");
    require(recode_reader_limit(32, 64, 32, 64 * block) == 32, "small job throttled");
    require(recode_reader_limit(96, 0, 96, 64 * block) == 96, "plain job throttled");

    using vcftools_ng::resources::grow_bgzf_pool;
    require(!grow_bgzf_pool(0, 0, 0, 0, false), "synchronous writer spawned a worker");
    require(grow_bgzf_pool(0, 8, 0, 0, true), "empty writer cannot drain EOF");
    require(grow_bgzf_pool(1, 8, 1, 0, false), "no initial parallelism");
    require(!grow_bgzf_pool(1, 8, 1, 1, true), "grew pool for EOF");
    require(!grow_bgzf_pool(4, 8, 15, 2, false), "expanded before ramp threshold");
    require(!grow_bgzf_pool(4, 8, 16, 1, false), "expanded without backlog");
    require(grow_bgzf_pool(4, 8, 16, 2, false), "failed to absorb backlog");
    require(!grow_bgzf_pool(8, 8, 256, 24, false), "exceeded pool cap");
    require(!grow_bgzf_pool(7, 64, 4096, 0, false), "grew a sparse pool");
    require(!grow_bgzf_pool(32, 64, 2047, 0, false), "advanced before volume floor");
    require(grow_bgzf_pool(32, 64, 2048, 0, false), "large output stalled expansion");
    require(!grow_bgzf_pool(32, 64, 4096, 8, true), "expanded at EOF");
    require(!grow_bgzf_pool(64, 64, 4096, 48, false), "volume exceeded cap");
    constexpr std::array<unsigned, 23> budgets{
        0, 1, 2, 3, 4, 5, 6, 7, 8, 12, 16, 19, 20, 21, 24, 28, 32,
        64, 128, 256, 512, 1024, UINT_MAX};
    unsigned previous_compression = 0;
    unsigned previous_input = 0;
    unsigned previous_plain_compression = 0;
    unsigned previous_plain_input = 0;
    unsigned previous_bcf_pipeline = 0;
    unsigned previous_bcf_compression = 0;
    for (const unsigned requested : budgets) {
        const auto plan = plan_fused_bgzf_recode(requested);
        require(valid(plan), "invalid representative resource plan");
        require(
            plan.total_threads == (requested == 0 ? 1u : requested),
            "requested total was not preserved");
        require(
            plan.compression_threads >= previous_compression,
            "compression allocation is not monotonic");
        if (plan.total_threads >= 3) {
            require(
                plan.input_worker_threads >= previous_input,
                "input allocation is not monotonic");
        }
        previous_compression = plan.compression_threads;
        previous_input = plan.input_worker_threads;
        const auto plain = plan_fused_bgzf_recode(requested, true);
        require(valid(plain) && plain.total_threads == plan.total_threads,
                "invalid plain BGZF resource plan");
        require(plain.input_worker_threads >= previous_plain_input &&
                    plain.compression_threads >= previous_plain_compression,
                "plain BGZF allocation is not monotonic");
        previous_plain_compression = plain.compression_threads;
        previous_plain_input = plain.input_worker_threads;
        const auto converted = plan_generic_outputs(requested, true, false, true);
        require(valid(converted) && converted.total_threads == plan.total_threads &&
                converted.vcf_compression_threads >= previous_bcf_compression &&
                converted.pipeline_threads >= previous_bcf_pipeline,
                "BCF conversion budget must be monotonic");
        previous_bcf_compression = converted.vcf_compression_threads;
        previous_bcf_pipeline = converted.pipeline_threads;
    }

    previous_bcf_pipeline = previous_bcf_compression = 0;
    for (unsigned budget = 1; budget <= 65536; ++budget) {
        const auto plan = plan_fused_bgzf_recode(budget);
        require(valid(plan), "invalid exhaustive resource plan");
        const auto plain = plan_fused_bgzf_recode(budget, true);
        require(valid(plain) && plain.input_threads == budget &&
                    plain.compression_threads <= 94 &&
                    (budget < 34 || plain.compression_threads == std::min(94u, budget - 2)) &&
                    plain.grow_on_demand == (budget > 4) &&
                    !plan.grow_on_demand &&
                    !plan.queue.separate_writer &&
                    plain.queue.separate_writer == (budget >= 42) &&
                    plain.queue.blocks_per_job == (budget >= 32 ? 4u : 1u) &&
                    plain.queue.jobs_per_worker == (budget > 4 ? 4u : 2u),
                "incorrect plain BGZF pool or queue size");
        require(plan.input_threads == budget && plan.queue.blocks_per_job == 1 &&
                    plan.queue.jobs_per_worker == 2,
                "default input or queue allocation changed");
        const auto converted = plan_generic_outputs(budget, true, false, true);
        require(valid(converted) && converted.pipeline_threads * 4 >= budget &&
                    converted.vcf_compression_threads + converted.vcf_queue.separate_writer <= 72 &&
                    converted.grow_vcf == (budget > 4),
                "BCF conversion oversubscribed or starved its ordered pipeline");
        require(converted.pipeline_threads >= previous_bcf_pipeline &&
                    converted.vcf_compression_threads >= previous_bcf_compression,
                "BCF conversion shrank a pool at an adjacent budget");
        previous_bcf_pipeline = converted.pipeline_threads;
        previous_bcf_compression = converted.vcf_compression_threads;
        const auto output_slots = budget - converted.pipeline_threads;
        const auto compressed_sink = vcftools_ng::input::plan_ordered_stream_resources(
            converted.pipeline_threads, true, true, true, false, true, output_slots);
        require(compressed_sink.hts_io_threads != 1 &&
                    compressed_sink.hts_coordinator_threads ==
                        (compressed_sink.hts_io_threads > 0 ? 1u : 0u),
                "BCF to BGZF must avoid the single-inflater bottleneck");
        if (budget >= 24 && budget <= 32) {
            constexpr std::array<unsigned, 9> expected{6, 7, 8, 9, 9, 9, 9, 10, 10};
            require(converted.pipeline_threads == expected[budget - 24] &&
                        compressed_sink.compute_threads >= 4 &&
                        compressed_sink.hts_io_threads == (budget >= 27 ? 2u : 0u),
                    "unexpected BCF stream or compression split at the decoder transition");
        }
        const bool cooperative = budget >= 2 && budget <= 12;
        require(converted.vcf_queue.assist_on_wait == cooperative &&
                    !plain.queue.assist_on_wait && !plan.queue.assist_on_wait,
                "cooperative compression must be confined to small BCF streams");
        if (cooperative) {
            const auto slots = converted.vcf_queue.jobs_per_worker *
                               converted.vcf_compression_threads;
            require(!converted.vcf_queue.separate_writer &&
                        converted.vcf_queue.blocks_per_job == 1 &&
                        slots >= 128 && slots < 128 + converted.vcf_compression_threads,
                    "small BCF streams need a bounded queue between batches");
        }
        if (budget <= 4) {
            require(plain.compression_threads == plan.compression_threads,
                    "small BGZF allocation changed");
        }
        require(
            plan.stream_thread_budget == plan.total_threads,
            "fused stream did not receive the CPU budget");
        for (const bool vcf : {false, true}) {
            for (const bool bcf : {false, true}) {
                const auto generic =
                    plan_generic_outputs(budget, vcf, bcf);
                require(
                    valid(generic) && !generic.grow_vcf,
                    "invalid generic output resource plan");
            }
        }
        for (const bool compressed : {false, true}) {
            for (const bool bcf : {false, true}) {
                for (const bool filtered : {false, true}) {
                    const auto ordered =
                        vcftools_ng::input::plan_ordered_stream_resources(
                            budget, compressed, bcf, filtered);
                    const unsigned used = ordered.input_threads +
                        ordered.hts_io_threads +
                        ordered.hts_coordinator_threads +
                        ordered.compute_threads + (budget > 1 && !ordered.assisted_recode ? 1u : 0u);
                    const bool expect_assist =
                        compressed && bcf && filtered && budget > 1 && budget <= 3;
                    require(ordered.assisted_recode == expect_assist,
                            "wrong BCF recode worker mode");
                    if (expect_assist) {
                        require(ordered.hts_io_threads == 0 && ordered.hts_coordinator_threads == 0 &&
                                    ordered.input_threads == 1 && ordered.compute_threads == budget - 1,
                                "caller must both read and commit in assisted mode");
                    }
                    if (compressed && bcf && filtered && budget >= 4) {
                        require(ordered.input_threads == 1 &&
                                    ordered.hts_coordinator_threads == (budget >= 8 ? 1u : 0u) &&
                                    ordered.compute_threads >= 2,
                                "filtered BCF has too few workers or an unexpected coordinator");
                    }
                    if (compressed && bcf && filtered) {
                        constexpr std::array<unsigned, 21> decoders{
                            0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 5};
                        require(ordered.hts_io_threads == decoders[std::min(20u, budget)],
                                "wrong filtered BCF decoder count");
                    }
                    const bool limited =
                        compressed && bcf && filtered && budget > 24;
                    require(ordered.total_threads == budget &&
                                used == (limited ? 24u : budget),
                            "incorrect ordered stream budget");
                    if (limited) {
                        require(ordered.hts_io_threads == 5 &&
                                    ordered.compute_threads == 16,
                                "unexpected BCF filtered recode split");
                    }
                }
                using vcftools_ng::input::BcfStreamMode;
                for (const bool regular : {false, true}) {
                    const auto stats = vcftools_ng::input::plan_ordered_stream_resources(
                        budget, compressed, bcf, false, true, regular);
                    const bool ahead = stats.bcf_statistics == BcfStreamMode::read_ahead;
                    const bool direct = stats.bcf_statistics == BcfStreamMode::direct;
                    const auto used = stats.input_threads + stats.hts_io_threads +
                        stats.hts_coordinator_threads + stats.compute_threads +
                        (budget > 1 && !direct ? 1u : 0u);
                    require(stats.total_threads == budget && used <= budget,
                            "BCF statistics stream exceeded budget");
                    require(ahead == (regular && bcf && (budget == 2 ||
                                     (budget >= 5 && budget <= 7))),
                            "invalid stream read-ahead");
                    require((direct || ahead) == (bcf && budget <= 7),
                            "wrong low-width BCF mode");
                    if (bcf && budget >= 8) {
                        require(stats.bcf_statistics == BcfStreamMode::parallel &&
                                    used == std::min(20u, budget),
                                "parallel stream statistics split");
                    }
                }
                const auto stream =
                    vcftools_ng::input::plan_stream_resources(
                        budget, compressed, bcf);
                require(
                    stream.total_threads == budget,
                    "stream planner changed total budget");
                require(
                    stream.input_threads + stream.compute_threads +
                            stream.hts_io_threads +
                            stream.hts_coordinator_threads ==
                        budget,
                    "fused stream plan exceeds total budget");
            }
        }
    }
    std::cout << "RESOURCE_BUDGET_PASS\n";
}
