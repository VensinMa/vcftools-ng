#pragma once

#include <htslib/vcf.h>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <set>
#include <span>
#include <string>
#include <vector>

namespace vcftools_ng::input {

struct RecordDeleter {
    void operator()(bcf1_t* record) const noexcept;
};

using RecordPtr = std::unique_ptr<bcf1_t, RecordDeleter>;

enum class Backend {
    automatic,
    stream,
    plain_ranges,
    indexed_regions,
};

enum class WorkloadProfile {
    general,
    compact_site_statistics,
    full_recode,
};

struct AvailableThreads {
    unsigned count = 1;
    std::string source;
};

// Stateless BCF streams can fuse formatting with consumption. An extra
// reader is useful only for small, regular-file scans with spare budget.
enum class BcfStreamMode { ordinary, direct, read_ahead, parallel };

struct ResourcePlan {
    unsigned total_threads = 1;
    unsigned input_threads = 0;
    unsigned compute_threads = 1;
    unsigned hts_io_threads = 0;
    unsigned hts_coordinator_threads = 0;
    unsigned statistics_writers = 0;
    BcfStreamMode bcf_statistics = BcfStreamMode::ordinary;
    // The caller reads, shares computation, and commits a single batch.
    bool assisted_recode = false;
    bool storage_profile_known = false;
    bool rotational_storage = false;
    bool page_cache_prefetched = false;
};

// Shared resource planner for ordered Plain/gzip/BGZF/BCF stream readers.
// The input reader, HTSlib queue coordinator, and workers are included in the
// total CPU budget.
// BCF uses a format-specific decode share; BGZF VCF retains its smaller
// compressed-text feeder allocation.
ResourcePlan plan_stream_resources(
    unsigned total_threads, bool compressed,
    bool bcf_stream = false);

class AutomaticCpu;
struct CheckedIndex;

struct SourceOptions {
    std::string path;
    Backend requested_backend = Backend::automatic;
    unsigned total_threads = 1;
    std::size_t target_batch_records = 2048;
    bool parallel_safe = true;
    WorkloadProfile workload = WorkloadProfile::general;
    bool dedicated_vcf_recode = false;
    bool project_ld_gt = false;
    bool bcf_site_stats = false;
    unsigned statistics_files = 0;
    std::string bcftools_path = "bcftools";
    // Background threads already alive in vcftools-ng while a synchronous
    // automatic-index child is running (for example BGZF output workers).
    unsigned active_background_threads = 0;
    unsigned output_workers = 0;
    std::string index_path;
    std::set<std::string> selected_contigs;
    int start_position = -1;
    int end_position = 0x7fffffff;
    AutomaticCpu* jobs = nullptr;
    std::shared_ptr<const CheckedIndex> checked_index{};
};

// Includes the reader and the calling committer in the stage budget.
ResourcePlan plan_ordered_stream_resources(
    unsigned total_threads, bool compressed, bool bcf_stream,
    bool dedicated_vcf_recode, bool bcf_site_stats = false,
    bool regular_file = false, unsigned output_workers = 0);

// The caller owns the selector and header until the input workers join.
// The sample map must be in ascending input order, as in bcf_hdr_subset.
struct TextSelection {
    std::function<bool(int, hts_pos_t)> keep_position;
    std::vector<int> samples;
    bcf_hdr_t* subset_header = nullptr;
    bool sample_filter = false;
    bool statistics = false;
    bool wide = false;
    bool need_dp = false;
    bool need_gq = false;

    bool active() const { return keep_position || sample_filter; }
};

struct SelectionCounts {
    std::size_t rejected_positions = 0;
    std::size_t projected_samples = 0;
    std::size_t largest_shard = 0;
    std::size_t empty_shards = 0;
    long double shard_squares = 0;
};

// Optional for stateless BCF jobs. The reader owns and reuses the
// bcf1_t. Only the finished block crosses to the ordered writer.
struct IndexedBlock {
    virtual ~IndexedBlock() = default;
    // Return the accumulated text size, including the appended record.
    virtual std::size_t append(bcf1_t* record) = 0;
    virtual void commit() = 0;
};
using BlockFactory = std::function<std::unique_ptr<IndexedBlock>(unsigned)>;

class OrderedShardSource {
public:
    virtual ~OrderedShardSource() = default;

    virtual bcf_hdr_t* header() const noexcept = 0;
    virtual std::vector<RecordPtr> next_batch(
        std::size_t maximum_records) = 0;
    virtual const ResourcePlan& resources() const noexcept = 0;
    virtual std::size_t planned_shards() const noexcept = 0;
    virtual std::string backend_name() const = 0;
    virtual std::string description() const = 0;
    // Called by the committer only after all compute slices have finished.
    // Sources that opt in must synchronize handoff to their reader.
    virtual void recycle_records(std::vector<RecordPtr>&) {}
    virtual void release_workers() noexcept {}
    virtual bool uses_blocks() const noexcept { return false; }
    virtual void run_blocks(const BlockFactory&) {}
    virtual bool projects_samples() const noexcept { return false; }
    // Read only after release_workers() joins all input threads.
    virtual SelectionCounts selection_counts() const noexcept { return {}; }
    virtual std::size_t projected_gt_records() const noexcept { return 0; }
};

// Keep VCF metadata verbatim and project only #CHROM. An empty span
// retains all columns. Selected names must be in input order.
std::string read_text_vcf_header(
    htsFile* input, const std::string& path,
    std::span<const std::string> selected = {});

// Read identical plain, gzip and BGZF position lists for both text kernels.
void for_each_position(
    const std::string& path,
    const std::function<void(const std::string&, int)>& visit);
AvailableThreads detect_available_threads();
void enforce_cpu_budget(unsigned maximum_cpus, const std::vector<unsigned>& selected = {});
Backend parse_backend(const std::string& value);
std::string describe_input_format(
    const std::string& path, std::shared_ptr<const CheckedIndex>* early = nullptr);
std::string describe_storage(const std::string& path);
// Choose one of a coordinate index, the first record's BGZF virtual
// offset for a parallel full scan, or (by default) a serial stream.
struct TextAccess {
    std::string path;
    std::int64_t data_start = -1;
};
TextAccess prepare_text_access(const SourceOptions& options);
std::unique_ptr<OrderedShardSource> make_ordered_source(
    const SourceOptions& options,
    const std::function<TextSelection(bcf_hdr_t*)>& prepare_selection = {});

}  // namespace vcftools_ng::input
