#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace vcftools_ng::resources {

// Full-file text scans feeding an ordered plain writer saturate here.
// Size the CPU group before narrowing the readers to the same width.
inline constexpr unsigned ordered_text_readers = 32;
inline constexpr std::uintmax_t automatic_mapping_bytes = 8ULL * 1024 * 1024 * 1024;

inline constexpr std::uintmax_t moderate_count_bytes = 32ULL * 1024 * 1024 * 1024;

// For a moderately large whole-file count a resident mapping can
// still pay off. For larger scans even a fully warm file can have
// widely varying latency, so keep explicit reads above this limit.
inline constexpr bool probe_count_mapping(std::uintmax_t bytes, unsigned readers) noexcept {
    return bytes > automatic_mapping_bytes && bytes <= moderate_count_bytes && readers >= 8;
}

// With a moderately large input, a smaller private buffer reduces
// cache pressure across readers. On very large scans it is worth
// amortising the additional pread calls over a larger window.
inline constexpr std::size_t count_read_bytes(std::uintmax_t bytes, unsigned readers) noexcept {
    return bytes <= moderate_count_bytes && readers >= 8 ? 256U * 1024 : 1024U * 1024;
}

// On short, mapped VCF count scans, thread setup dominates before
// the second socket is useful. A zero limit leaves the physical-core
// policy in charge. Use the same hint for placement and shard planning.
inline constexpr unsigned short_count_readers(std::uintmax_t bytes) noexcept {
    constexpr std::uintmax_t mib = 1024 * 1024;
    if (!bytes || bytes >= 256 * mib) {
        return 0;
    }
    // About 2 MiB per reader on short scans. A tiny input may have
    // fewer usable shards than the minimum width of the reservation.
    const auto readers = 1 + (bytes - 1) / (2 * mib);
    return std::clamp(static_cast<unsigned>(readers), 8u, 48u);
}

// The parent waits for bcftools. A parallel indexer has its own main
// thread, a BGZF queue coordinator, and the requested inflate workers.
// In VCF indexing one serial tabix parser consumes those blocks.
inline unsigned index_workers(unsigned total, unsigned active, bool is_bcf) noexcept {
    const auto free = total > active ? total - active : 0u;
    const auto workers = free > 3 ? free - 3 : 0u;
    return is_bcf ? workers : std::min(workers, 3u);
}

struct BgzfQueue {
    unsigned blocks_per_job = 1;
    unsigned jobs_per_worker = 2;
    bool separate_writer = false;
    bool assist_on_wait = false;
};

// Queue job counts and the number of independent BGZF blocks per job
// are separate. A wide pool amortizes wakeups over several blocks.
inline BgzfQueue bgzf_queue(unsigned workers, bool grow_on_demand) noexcept {
    if (!grow_on_demand) {
        return {};
    }
    return BgzfQueue{workers >= 32 ? 4u : 1u, 4, workers >= 40};
}

struct FusedBgzfRecodePlan {
    unsigned total_threads = 1;
    // Logical input concurrency shown to users.  At one thread this is the
    // calling thread; input_worker_threads counts only background workers.
    unsigned input_threads = 1;
    unsigned input_worker_threads = 0;
    // Budget passed to a sequential compressed-input pipeline.  That path
    // shares the caller between reading, committing, and ordered output.
    unsigned stream_thread_budget = 1;
    unsigned compression_threads = 0;
    BgzfQueue queue{};
    bool grow_on_demand = false;
    // Background coordinators.  The calling thread is the coordinator for
    // multi-thread plans but is not an additional thread at total_threads=1.
    unsigned coordinator_threads = 0;
};

// Both submitted and pending are in BGZF blocks. Exclude completed work
// waiting for ordered output. After a backlog has justified eight workers,
// allow one more per 64 blocks even if the queue briefly becomes empty.
// This prevents scheduling jitter from stalling expansion on large outputs.
inline bool grow_bgzf_pool(std::size_t workers, std::size_t limit,
                           std::size_t submitted, std::size_t pending,
                           bool eof) noexcept {
    if (workers >= limit) {
        return false;
    }
    if (workers == 0) {
        return true;
    }
    return !eof && (workers < 4 ||
                    (workers >= 8 && workers <= submitted / 64) ||
                    (workers - 4 < submitted / 16 && pending >= workers / 2));
}

// Once the indexed BCF scan has more than 64 readers, reserve one CPU
// for each pair of independent output files. Keep at least one file on
// the caller and never consume a CPU from the first 64 readers.
inline unsigned statistics_writers(unsigned readers, unsigned files) noexcept {
    if (readers <= 64 || files < 3) {
        return 0;
    }
    return std::min(readers - 64, (files - 1) / 2);
}

struct GenericOutputPlan {
    unsigned total_threads = 1;
    unsigned pipeline_threads = 1;
    unsigned vcf_compression_threads = 0;
    unsigned bcf_compression_threads = 0;
    unsigned bcf_serialization_threads = 0;
    bool grow_vcf = false;
    BgzfQueue vcf_queue{};
};

inline unsigned integer_sqrt(unsigned value) noexcept {
    unsigned root = 0;
    while (root < value &&
           root + 1u <= value / (root + 1u)) {
        ++root;
    }
    return root;
}

inline FusedBgzfRecodePlan plan_fused_bgzf_recode(
    unsigned requested_threads, bool parallel_to_bgzf_only = false) noexcept {
    const unsigned total_threads = std::max(1u, requested_threads);
    if (total_threads == 1) {
        return FusedBgzfRecodePlan{
            .total_threads = 1,
            .input_threads = 1,
            .input_worker_threads = 0,
            .stream_thread_budget = 1,
            .compression_threads = 0,
            .coordinator_threads = 0,
        };
    }

    // The input and compression pools share the N-CPU affinity enforced
    // by main(). Keep input parallelism when few sites pass the filters.
    // For parallel VCF readers feeding just BGZF, give deflate more workers and
    // queue depth to absorb differences in block compression times.
    const bool expand = parallel_to_bgzf_only && total_threads > 4;
    unsigned compression_threads;
    if (expand) {
        // Wide jobs can compress complete ranges of a finished shard
        // without a serial copy. Leave a lane for the producer and one
        // for ordered output. Stop growing at the tested 96-core width.
        compression_threads = total_threads <= 32
            ? total_threads
            : std::clamp(total_threads - 2u, 32u, 94u);
    } else {
        // Ordinary gzip and joint workloads retain the smaller pool.
        compression_threads = std::min(
            total_threads, std::max(1u, 2u * integer_sqrt(total_threads)));
    }
    return FusedBgzfRecodePlan{
        .total_threads = total_threads,
        .input_threads = total_threads,
        .input_worker_threads = total_threads,
        .stream_thread_budget = total_threads,
        .compression_threads = compression_threads,
        .queue = bgzf_queue(compression_threads, expand),
        .grow_on_demand = expand,
        .coordinator_threads = 1,
    };
}

inline unsigned busy_recode_readers(unsigned readers, unsigned compressors) noexcept {
    return std::min(readers, std::max(32u, readers - std::min(readers, compressors)));
}

// An eight-shard window supplying a full wave of BGZF blocks can keep
// the compressor busy. Restore full input parallelism below half that
// rate. The gap avoids oscillations near the crossover.
inline unsigned recode_reader_limit(unsigned readers, unsigned compressors,
                                    unsigned current, std::size_t bytes) noexcept {
    if (readers <= 32 || !compressors) {
        return readers;
    }
    const auto blocks = bytes / (64 * 1024);
    if (blocks >= compressors) {
        return busy_recode_readers(readers, compressors);
    }
    return blocks < compressors / 2 ? readers : current;
}

inline bool valid(const FusedBgzfRecodePlan& plan) noexcept {
    if (plan.total_threads == 0 || plan.input_threads == 0 ||
        plan.stream_thread_budget == 0) {
        return false;
    }
    if (plan.total_threads == 1) {
        return plan.input_worker_threads == 0 &&
               plan.compression_threads == 0 &&
               plan.coordinator_threads == 0 &&
               plan.stream_thread_budget == 1;
    }
    return plan.input_worker_threads == plan.total_threads &&
           plan.input_threads == plan.total_threads &&
           plan.queue.blocks_per_job > 0 && plan.queue.jobs_per_worker > 0 &&
           plan.stream_thread_budget == plan.total_threads &&
           plan.compression_threads > 0 &&
           plan.compression_threads + plan.queue.separate_writer <= plan.total_threads &&
           plan.coordinator_threads == 1;
}

inline GenericOutputPlan plan_generic_outputs(
    unsigned requested_threads, bool vcf_bgzf, bool bcf,
    bool bcf_to_bgzf = false) noexcept {
    const unsigned total_threads = std::max(1u, requested_threads);
    GenericOutputPlan plan{.total_threads = total_threads};
    if (!vcf_bgzf && !bcf) {
        plan.pipeline_threads = total_threads;
        return plan;
    }
    if (bcf_to_bgzf && vcf_bgzf && !bcf) {
        // One ordered BCF reader feeds parallel filtering and formatting.
        // For a single BGZF sink most of the CPU time is in compression.
        // Leave at least a quarter for the pipeline, including the caller.
        unsigned pipeline = total_threads / 4 + (total_threads % 4 != 0);
        if (total_threads > 24) {
            // At intermediate widths the reader, committer and HTSlib
            // coordinator otherwise crowd out the filtering workers. Once
            // 18 output slots are available, let each extra CPU first help
            // fill the pipeline towards three plus one fifth of the budget.
            // Both pools grow monotonically. The quarter share wins again
            // at large widths, leaving the 24/72 split at 96 unchanged.
            const unsigned stream = 3u + total_threads / 5 + (total_threads % 5 != 0);
            pipeline = std::max(pipeline, std::min(stream, total_threads - 18));
        }
        const auto output = std::min(72u, total_threads - pipeline);
        plan.pipeline_threads = total_threads - output;
        plan.grow_vcf = total_threads > 4;
        plan.vcf_queue = bgzf_queue(output, plan.grow_vcf);
        plan.vcf_compression_threads = output - plan.vcf_queue.separate_writer;
        if (output && plan.pipeline_threads <= 3) {
            // The assisted BCF stream alternates batch processing and
            // submission on the caller. Buffer about 8 MiB so compression
            // can overlap the next batch. Reuse the caller during waits.
            plan.vcf_queue.jobs_per_worker = (128u + output - 1u) / output;
            plan.vcf_queue.assist_on_wait = true;
        }
        return plan;
    }

    // BCF serialization feeds deterministic compression through a pipe when
    // the budget permits.  At one thread it uses a synchronous temporary
    // byte stream instead of creating a hidden reader thread.
    if (bcf && total_threads >= 2) {
        plan.bcf_serialization_threads = 1;
    }
    const unsigned reserved = 1 + plan.bcf_serialization_threads;
    const unsigned available =
        total_threads > reserved ? total_threads - reserved : 0;
    const unsigned sinks = static_cast<unsigned>(vcf_bgzf) +
                           static_cast<unsigned>(bcf);
    unsigned compression = sinks == 0
                               ? 0
                               : std::min(
                                     integer_sqrt(total_threads - 1),
                                     available);
    while (compression > 0) {
        if (vcf_bgzf &&
            (!bcf || plan.vcf_compression_threads <=
                         plan.bcf_compression_threads)) {
            ++plan.vcf_compression_threads;
        } else {
            ++plan.bcf_compression_threads;
        }
        --compression;
    }
    plan.pipeline_threads =
        total_threads - plan.bcf_serialization_threads -
        plan.vcf_compression_threads -
        plan.bcf_compression_threads;
    return plan;
}

inline bool valid(const GenericOutputPlan& plan) noexcept {
    return plan.total_threads > 0 && plan.pipeline_threads > 0 &&
           (!plan.vcf_queue.assist_on_wait ||
            (plan.vcf_compression_threads && !plan.vcf_queue.separate_writer)) &&
           plan.pipeline_threads + plan.vcf_compression_threads +
                   plan.vcf_queue.separate_writer +
                   plan.bcf_compression_threads +
                   plan.bcf_serialization_threads ==
               plan.total_threads;
}

}  // namespace vcftools_ng::resources
