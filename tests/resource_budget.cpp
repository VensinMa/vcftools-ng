#include "resource_budget.h"
#include "input_source.h"

#include <array>
#include <climits>
#include <iostream>
#include <stdexcept>

namespace {

void require(bool condition, const char* message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

}  // namespace

int main() {
    using vcftools_ng::resources::plan_fused_bgzf_recode;
    using vcftools_ng::resources::plan_generic_outputs;
    using vcftools_ng::resources::valid;

    using vcftools_ng::resources::grow_bgzf_pool;
    require(!grow_bgzf_pool(0, 0, 0, 0, false), "synchronous writer spawned a worker");
    require(grow_bgzf_pool(0, 8, 0, 0, true), "empty writer cannot drain EOF");
    require(grow_bgzf_pool(1, 8, 1, 0, false), "no initial parallelism");
    require(!grow_bgzf_pool(1, 8, 1, 1, true), "grew pool for EOF");
    require(!grow_bgzf_pool(4, 8, 15, 2, false), "expanded before ramp threshold");
    require(!grow_bgzf_pool(4, 8, 16, 1, false), "expanded without backlog");
    require(grow_bgzf_pool(4, 8, 16, 2, false), "failed to absorb backlog");
    require(!grow_bgzf_pool(8, 8, 256, 24, false), "exceeded pool cap");
    constexpr std::array<unsigned, 23> budgets{
        0, 1, 2, 3, 4, 5, 6, 7, 8, 12, 16, 19, 20, 21, 24, 28, 32,
        64, 128, 256, 512, 1024, UINT_MAX};
    unsigned previous_compression = 0;
    unsigned previous_input = 0;
    unsigned previous_plain_compression = 0;
    unsigned previous_plain_input = 0;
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
    }

    for (unsigned budget = 1; budget <= 65536; ++budget) {
        const auto plan = plan_fused_bgzf_recode(budget);
        require(valid(plan), "invalid exhaustive resource plan");
        const auto plain = plan_fused_bgzf_recode(budget, true);
        require(valid(plain) && plain.input_threads == budget &&
                    plain.compression_threads <= 64 &&
                    plain.grow_on_demand == (budget > 4) &&
                    !plan.grow_on_demand &&
                    plain.blocks_per_worker == (budget > 4 ? 4u : 2u),
                "incorrect plain BGZF pool or queue size");
        require(plan.input_threads == budget && plan.blocks_per_worker == 2,
                "default input or queue allocation changed");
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
                    valid(generic),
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
