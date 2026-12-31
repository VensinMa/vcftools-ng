#include "input_source.h"
#include "indexed_density.h"
#include "cpu_layout.h"
#include "cpu_quota.h"
#include "reader_gate.h"
#include "resource_budget.h"
#include "thread_start.h"

#include <htslib/bgzf.h>
#include <htslib/hts.h>
#include <htslib/tbx.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <mutex>
#include <optional>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <thread>
#include <utility>

#include <fcntl.h>
#include <sched.h>
#include <sys/file.h>
#include <sys/resource.h>
#include <sys/stat.h>
#if defined(__linux__)
#include <sys/sysmacros.h>
#endif
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

namespace vcftools_ng::input {

// A single successful probe can be reused within this invocation. The
// automatic scheduler can run it while other commands are registering.
struct CheckedIndex {
    std::string path;
    bool is_bcf;
    struct stat input, index;
};

ResourcePlan plan_stream_resources(
    unsigned total_threads, bool compressed,
    bool bcf_stream) {
    ResourcePlan plan;
    plan.total_threads = std::max(1u, total_threads);
    if (plan.total_threads == 1) {
        // The caller executes read, compute, and commit serially.
        plan.input_threads = 1;
        plan.compute_threads = 0;
        return plan;
    }
    // HTSlib creates one queue/coordinator thread in addition to the count
    // passed to hts_set_threads(). The calling thread performs input and
    // ordered commit in this fused path, so reserve that hidden coordinator
    // before dividing the remaining strict budget.
    plan.input_threads = 1;
    if (bcf_stream && plan.total_threads > 2) {
        // BCF full scans spend substantially more time in HTSlib record
        // decoding than BGZF VCF text streams.  A quarter of the strict
        // budget was the stable knee across 4-32 threads on the locked real
        // BCF fixture.  Keep one reader and at least one compute worker, and
        // let the share grow on larger hosts instead of encoding a local
        // fixed worker ceiling.
        const unsigned decode_share =
            (plan.total_threads + 3u) / 4u;
        plan.hts_io_threads = std::min(
            decode_share, plan.total_threads - 3u);
    } else {
        plan.hts_io_threads =
            compressed && plan.total_threads > 3
                ? std::min(3u, plan.total_threads - 3)
                : 0;
    }
    plan.hts_coordinator_threads =
        plan.hts_io_threads > 0 ? 1u : 0u;
    plan.compute_threads =
        plan.total_threads - plan.input_threads -
        plan.hts_io_threads - plan.hts_coordinator_threads;
    return plan;
}

constexpr unsigned kBcfRecodeConcurrency = 24;
constexpr unsigned kBcfStatisticsConcurrency = 20;

ResourcePlan plan_ordered_stream_resources(
    unsigned total_threads, bool compressed, bool bcf_stream,
    bool dedicated_vcf_recode, bool bcf_site_stats,
    bool regular_file, unsigned output_workers) {
    ResourcePlan plan;
    plan.total_threads = std::max(1u, total_threads);
    plan.input_threads = 1;
    if (bcf_stream && bcf_site_stats && !dedicated_vcf_recode) {
        // At low widths avoid waking a compute pool for each tiny slice.
        // Account for the caller, optional record reader and the extra
        // HTSlib coordinator whenever parallel decompression is active.
        const auto n = plan.total_threads;
        if (n <= 7) {
            const bool ahead = regular_file && (n == 2 || n >= 5);
            plan.bcf_statistics = ahead ? BcfStreamMode::read_ahead
                                        : BcfStreamMode::direct;
            plan.compute_threads = 0;
            const unsigned reserved = ahead ? 3u : 2u;
            if (compressed && n > reserved) {
                plan.hts_io_threads = std::min(3u, n - reserved);
                plan.hts_coordinator_threads = 1;
            }
            return plan;
        }
        plan.bcf_statistics = BcfStreamMode::parallel;
    }
    if (plan.total_threads == 1) {
        // The calling thread reads, computes, and commits synchronously.
        plan.compute_threads = 0;
        return plan;
    }
    const bool bcf_recode = compressed && bcf_stream && dedicated_vcf_recode;
    if (bcf_recode && plan.total_threads <= 3) {
        // A separate reader and committer would leave at most one worker.
        // The caller shares computation with its assistants between
        // reading and committing each batch.
        plan.assisted_recode = true;
        plan.compute_threads = plan.total_threads - 1;
        return plan;
    }
    if (plan.total_threads == 2) {
        // Reader plus calling committer exhaust the budget. HTSlib parallel
        // decode would create both a queue coordinator and at least one
        // worker, so it remains synchronous here.
        plan.compute_threads = 0;
        return plan;
    }
    // Keep the requested CPU allowance for affinity and diagnostics.
    // Full BCF scans reach a throughput plateau before exhausting it.
    unsigned concurrency = plan.total_threads;
    if (bcf_recode) {
        concurrency = std::min(kBcfRecodeConcurrency, concurrency);
    } else if (plan.bcf_statistics == BcfStreamMode::parallel) {
        concurrency = std::min(kBcfStatisticsConcurrency, concurrency);
    }
    // One calling committer and one reader. For filtered BCF to plain
    // VCF, keep the small pools available for filtering and formatting.
    // Parallel decompression also costs a queue coordinator.
    const unsigned stage_budget = concurrency - 2;
    if (bcf_recode) {
        // With a separate compression pool, a single inflater adds a
        // coordinator but still leaves the whole input waiting on one
        // worker. Decode inline until we can afford two inflaters.
        if (concurrency >= (output_workers ? 9u : 8u)) {
            // Five decompressors keep up with 12 to 16 compute workers.
            plan.hts_io_threads = concurrency >= 20 ? 5u : (concurrency - 1u) / 4u;
        }
    } else if (bcf_stream && stage_budget > 2) {
        const unsigned decode_share = 1u + (concurrency - 1u) / 4u;
        plan.hts_io_threads = std::min(
            decode_share, stage_budget - 2u);
    } else if (compressed && stage_budget > 2) {
        plan.hts_io_threads = std::min(3u, stage_budget - 2u);
    }
    plan.hts_coordinator_threads =
        plan.hts_io_threads > 0 ? 1u : 0u;
    plan.compute_threads =
        stage_budget - plan.hts_io_threads -
        plan.hts_coordinator_threads;
    return plan;
}

namespace {

constexpr std::uint64_t kMib = 1024ULL * 1024ULL;
constexpr std::uint64_t kMinimumPlainShardBytes = 4ULL * kMib;
constexpr std::uint64_t kMinimumPlainTargetBytes = 32ULL * kMib;
constexpr std::uint64_t kTargetPlainShardBytes = 256ULL * kMib;
constexpr std::size_t kMaximumShards = 65536;
constexpr std::size_t kPlainStreamBufferBytes = 1ULL * 1024ULL * 1024ULL;

[[noreturn]] void fail(const std::string& message) {
    throw std::runtime_error(message);
}

std::optional<bool> detect_rotational_storage(
    const std::string& path) {
#if defined(__linux__)
    struct stat status {};
    if (::stat(path.c_str(), &status) != 0) {
        return std::nullopt;
    }
    const std::filesystem::path device_link =
        std::filesystem::path("/sys/dev/block") /
        (std::to_string(major(status.st_dev)) + ":" +
         std::to_string(minor(status.st_dev)));
    std::error_code error;
    std::filesystem::path device =
        std::filesystem::canonical(device_link, error);
    if (error) {
        return std::nullopt;
    }
    while (!device.empty() &&
           device != device.root_path()) {
        std::ifstream rotational(
            device / "queue" / "rotational");
        int value = -1;
        if (rotational >> value) {
            return value != 0;
        }
        device = device.parent_path();
    }
#else
    (void)path;
#endif
    return std::nullopt;
}

struct HtsFileDeleter {
    void operator()(htsFile* file) const noexcept {
        if (file != nullptr) {
            hts_close(file);
        }
    }
};

struct HeaderDeleter {
    void operator()(bcf_hdr_t* header) const noexcept {
        if (header != nullptr) {
            bcf_hdr_destroy(header);
        }
    }
};

struct IndexDeleter {
    void operator()(hts_idx_t* index) const noexcept {
        if (index != nullptr) {
            hts_idx_destroy(index);
        }
    }
};

struct IteratorDeleter {
    void operator()(hts_itr_t* iterator) const noexcept {
        if (iterator != nullptr) {
            hts_itr_destroy(iterator);
        }
    }
};

struct TbxDeleter {
    void operator()(tbx_t* index) const noexcept {
        if (index != nullptr) {
            tbx_destroy(index);
        }
    }
};

using HtsFilePtr = std::unique_ptr<htsFile, HtsFileDeleter>;
using HeaderPtr = std::unique_ptr<bcf_hdr_t, HeaderDeleter>;
using IndexPtr = std::unique_ptr<hts_idx_t, IndexDeleter>;
using IteratorPtr = std::unique_ptr<hts_itr_t, IteratorDeleter>;
using TbxPtr = std::unique_ptr<tbx_t, TbxDeleter>;

HeaderPtr read_header(htsFile* input, const std::string& path) {
    HeaderPtr header(bcf_hdr_read(input));
    if (!header) {
        fail("Could not read VCF/BCF header: " + path);
    }
    return header;
}

HeaderPtr duplicate_header(bcf_hdr_t* source) {
    HeaderPtr duplicate(bcf_hdr_dup(source));
    if (!duplicate) {
        fail("Could not duplicate VCF/BCF header");
    }
    return duplicate;
}

HtsFilePtr open_input(const std::string& path) {
    HtsFilePtr input(hts_open(path.c_str(), "r"));
    if (!input) {
        fail("Could not open input file: " + path);
    }
    return input;
}

bool path_entry_exists(const std::string& path) {
    std::error_code error;
    const auto status = std::filesystem::symlink_status(path, error);
    return !error &&
           status.type() != std::filesystem::file_type::not_found;
}

struct IndexValidation {
    bool valid = false;
    std::string reason;
};

struct KStringBuffer {
    kstring_t value{0, 0, nullptr};

    KStringBuffer() = default;
    KStringBuffer(const KStringBuffer&) = delete;
    KStringBuffer& operator=(const KStringBuffer&) = delete;
    KStringBuffer(KStringBuffer&& other) noexcept
        : value(std::exchange(other.value, kstring_t{})) {}

    ~KStringBuffer() {
        std::free(value.s);
    }
};

struct NameArrayDeleter {
    void operator()(const char** names) const noexcept {
        std::free(const_cast<char**>(names));
    }
};

IndexValidation validate_index_file(
    const std::string& data_path,
    const std::string& index_path, bool is_bcf,
    bcf_hdr_t* header) {
    if (!std::filesystem::is_regular_file(index_path)) {
        return {
            false,
            "not a readable regular file"};
    }

    std::error_code data_time_error;
    std::error_code index_time_error;
    const auto data_time =
        std::filesystem::last_write_time(
            data_path, data_time_error);
    const auto index_time =
        std::filesystem::last_write_time(
            index_path, index_time_error);
    if (!data_time_error && !index_time_error &&
        index_time < data_time) {
        return {
            false,
            "index is older than the data file"};
    }

    HtsFilePtr probe_input = open_input(data_path);
    if (is_bcf) {
        IndexPtr index(bcf_index_load2(
            data_path.c_str(), index_path.c_str()));
        if (!index) {
            return {
                false,
                "HTSlib could not load it as a BCF CSI index"};
        }
        const int indexed_sequences = hts_idx_nseq(index.get());
        if (indexed_sequences < 0 ||
            indexed_sequences > header->n[BCF_DT_CTG]) {
            return {
                false,
                "indexed sequence count is incompatible with "
                "the BCF header"};
        }
        for (int tid = 0; tid < indexed_sequences; ++tid) {
            std::uint64_t mapped = 0;
            std::uint64_t unmapped = 0;
            const bool has_stats = hts_idx_get_stat(
                index.get(), tid, &mapped, &unmapped) == 0;
            if (has_stats && mapped == 0) {
                continue;
            }
            IteratorPtr iterator(bcf_itr_queryi(
                index.get(), tid, 0, HTS_POS_MAX));
            RecordPtr record(bcf_init());
            if (!iterator || !record) {
                return {false, "could not create BCF index probe"};
            }
            const int status = bcf_itr_next(
                probe_input.get(), iterator.get(), record.get());
            // CSI can omit statistics for an empty contig between two
            // populated ones. Accept that case only on a clean iterator EOF.
            if (!has_stats) {
                if (status == -1) {
                    continue;
                }
                return {false, "could not read BCF index statistics"};
            }
            if (status < 0 || record->rid != tid) {
                return {
                    false,
                    "BCF index probe did not return the expected "
                    "contig"};
            }
        }
        return {true, {}};
    }

    TbxPtr index(tbx_index_load2(
        data_path.c_str(), index_path.c_str()));
    if (!index) {
        return {
            false,
            "HTSlib could not load it as a VCF TBI/CSI index"};
    }
    if ((index->conf.preset & 0xffff) != TBX_VCF) {
        return {
            false,
            "tabix preset is not VCF"};
    }
    int indexed_sequences = 0;
    std::unique_ptr<const char*, NameArrayDeleter> names(
        tbx_seqnames(index.get(), &indexed_sequences));
    if (indexed_sequences < 0 ||
        (indexed_sequences > 0 && !names)) {
        return {
            false,
            "could not read indexed VCF contig names"};
    }
    HeaderPtr probe_header = duplicate_header(header);
    KStringBuffer line;
    for (int tid = 0; tid < indexed_sequences; ++tid) {
        const char* name = names.get()[tid];
        const int expected_rid =
            name == nullptr
                ? -1
                : bcf_hdr_name2id(header, name);
        if (expected_rid < 0) {
            return {
                false,
                "indexed contig is absent from the VCF header"};
        }
        std::uint64_t mapped = 0;
        std::uint64_t unmapped = 0;
        if (hts_idx_get_stat(
                index->idx, tid, &mapped, &unmapped) != 0) {
            return {
                false,
                "could not read VCF index statistics"};
        }
        if (mapped == 0) {
            continue;
        }
        IteratorPtr iterator(tbx_itr_queryi(
            index.get(), tid, 0, HTS_POS_MAX));
        RecordPtr record(bcf_init());
        line.value.l = 0;
        if (!iterator || !record ||
            tbx_itr_next(
                probe_input.get(), index.get(), iterator.get(),
                &line.value) < 0 ||
            vcf_parse1(
                &line.value, probe_header.get(),
                record.get()) != 0 ||
            record->rid != expected_rid) {
            return {
                false,
                "VCF index probe did not return the expected "
                "contig"};
        }
    }
    return {true, {}};
}

struct SidecarInspection {
    bool any_present = false;
    std::string selected_path;
    std::vector<std::string> valid_paths;
    std::vector<std::string> invalid_paths;
    std::vector<std::string> invalid;
};

SidecarInspection inspect_sidecars(
    const std::string& data_path, bool is_bcf,
    bcf_hdr_t* header) {
    SidecarInspection result;
    for (const std::string extension : {".csi", ".tbi"}) {
        const std::string candidate = data_path + extension;
        if (!path_entry_exists(candidate)) {
            continue;
        }
        result.any_present = true;
        const IndexValidation validation =
            validate_index_file(
                data_path, candidate, is_bcf, header);
        if (validation.valid) {
            result.valid_paths.push_back(candidate);
            if (result.selected_path.empty()) {
                result.selected_path = candidate;
            }
        } else if (!validation.valid) {
            result.invalid_paths.push_back(candidate);
            result.invalid.push_back(
                candidate + ": " + validation.reason);
        }
    }
    return result;
}

// Only reuse a single, unchanged, validated sidecar. Mixed pairs and
// protected or newly installed files take the complete diagnostic path.
SidecarInspection initial_sidecars(
    const SourceOptions& options, bool is_bcf, bcf_hdr_t* header) {
#if defined(__linux__)
    const auto& check = options.checked_index;
    if (check && check->is_bcf == is_bcf) {
        const auto unchanged = [](const std::string& path, const struct stat& old) {
            struct stat s{};
            return stat(path.c_str(), &s) == 0 && s.st_dev == old.st_dev &&
                   s.st_ino == old.st_ino && s.st_size == old.st_size &&
                   s.st_ctim.tv_sec == old.st_ctim.tv_sec &&
                   s.st_ctim.tv_nsec == old.st_ctim.tv_nsec;
        };
        const bool tbi = check->path.ends_with(".tbi");
        const auto other = options.path + (tbi ? ".csi" : ".tbi");
        if (check->path == options.path + (tbi ? ".tbi" : ".csi") &&
            unchanged(options.path, check->input) && unchanged(check->path, check->index) &&
            !path_entry_exists(other)) {
            std::cerr << "Index probe: reused validation from CPU registration\n";
            return {true, check->path, {check->path}, {}, {}};
        }
    }
#endif
    return inspect_sidecars(options.path, is_bcf, header);
}

std::string invalid_sidecar_summary(
    const SidecarInspection& inspection) {
    std::string result;
    for (const auto& diagnostic : inspection.invalid) {
        if (!result.empty()) {
            result += "; ";
        }
        result += diagnostic;
    }
    return result;
}

class FileDescriptor {
public:
    explicit FileDescriptor(int descriptor = -1)
        : descriptor_(descriptor) {}

    ~FileDescriptor() {
        if (descriptor_ >= 0) {
            close(descriptor_);
        }
    }

    FileDescriptor(const FileDescriptor&) = delete;
    FileDescriptor& operator=(const FileDescriptor&) = delete;

    int get() const noexcept {
        return descriptor_;
    }

private:
    int descriptor_;
};

std::uint64_t available_memory_bytes() {
    std::ifstream memory("/proc/meminfo");
    std::string key;
    std::uint64_t value_kib = 0;
    std::string unit;
    while (memory >> key >> value_kib >> unit) {
        if (key == "MemAvailable:") {
            return value_kib * 1024ULL;
        }
    }
    return 0;
}

bool can_prefetch_to_page_cache(
    const std::string& path, unsigned threads) {
    if (threads < 4 ||
        !std::filesystem::is_regular_file(path)) {
        return false;
    }
    constexpr std::uint64_t maximum_prefetch =
        64ULL * 1024ULL * 1024ULL * 1024ULL;
    const std::uint64_t available = available_memory_bytes();
    if (available == 0) {
        return false;
    }
    const std::uint64_t bytes =
        std::filesystem::file_size(path);
    return bytes <= maximum_prefetch &&
           bytes <= available / 2;
}

bool prefetch_to_page_cache(const std::string& path) {
    FileDescriptor input(::open(path.c_str(), O_RDONLY));
    if (input.get() < 0) {
        std::cerr
            << "Storage prefetch warning: could not open "
            << path << ": " << std::strerror(errno) << "\n";
        return false;
    }
#if defined(POSIX_FADV_SEQUENTIAL)
    (void)::posix_fadvise(
        input.get(), 0, 0, POSIX_FADV_SEQUENTIAL);
#endif
    constexpr std::size_t buffer_bytes =
        16ULL * 1024ULL * 1024ULL;
    std::vector<char> buffer(buffer_bytes);
    const auto started = std::chrono::steady_clock::now();
    std::uint64_t total = 0;
    while (true) {
        const ssize_t count =
            ::read(input.get(), buffer.data(), buffer.size());
        if (count == 0) {
            break;
        }
        if (count < 0) {
            if (errno == EINTR) {
                continue;
            }
            std::cerr
                << "Storage prefetch warning: read failed: "
                << std::strerror(errno) << "\n";
            return false;
        }
        total += static_cast<std::uint64_t>(count);
    }
    const double seconds =
        std::chrono::duration<double>(
            std::chrono::steady_clock::now() - started)
            .count();
    std::cerr
        << "Storage prefetch: cached " << total
        << " bytes from rotational storage in "
        << seconds << " seconds\n";
    return true;
}

struct IndexBuildResult {
    bool success = false;
    std::string detail;
    std::string index_path;
    double seconds = 0.0;

    IndexBuildResult(
        bool succeeded, std::string message,
        std::string selected_index = {},
        double elapsed_seconds = 0.0)
        : success(succeeded),
          detail(std::move(message)),
          index_path(std::move(selected_index)),
          seconds(elapsed_seconds) {}
};

IndexBuildResult build_csi_index_impl(
    const SourceOptions& options, bool is_bcf,
    bcf_hdr_t* header) {
    const int input_descriptor =
        open(options.path.c_str(), O_RDONLY | O_CLOEXEC);
    if (input_descriptor < 0) {
        return {
            false,
            "could not open input for automatic indexing: " +
                std::string(std::strerror(errno))};
    }
    FileDescriptor input_lock(input_descriptor);
    if (flock(input_lock.get(), LOCK_EX) != 0) {
        return {
            false,
            "could not lock input for automatic indexing: " +
                std::string(std::strerror(errno))};
    }

    SidecarInspection current =
        inspect_sidecars(options.path, is_bcf, header);
    if (!current.selected_path.empty()) {
        return {
            true,
            "a valid index was created by another process while waiting",
            current.selected_path};
    }
    if (current.any_present) {
        return {
            false,
            "an unusable sidecar appeared while waiting; refusing "
            "to overwrite it: " +
                invalid_sidecar_summary(current)};
    }

    const std::string final_path = options.path + ".csi";
    const std::string temporary_path =
        final_path + ".vcftools-ng.tmp." +
        std::to_string(static_cast<long long>(getpid())) + "." +
        std::to_string(
            std::chrono::steady_clock::now()
                .time_since_epoch()
                .count());
    const unsigned background_threads = resources::index_workers(
        options.total_threads, options.active_background_threads, is_bcf);
    const std::string thread_count =
        std::to_string(background_threads);

    std::cerr
        << "Auto-index: no CSI/TBI sidecar found; running "
        << options.bcftools_path << " index --csi --threads "
        << thread_count << " for " << options.path << "\n";

    int child_stderr[2] {-1, -1};
    if (pipe(child_stderr) != 0) {
        return {
            false,
            "could not create bcftools diagnostic pipe: " +
                std::string(std::strerror(errno))};
    }
    const pid_t child = fork();
    if (child < 0) {
        close(child_stderr[0]);
        close(child_stderr[1]);
        return {
            false,
            "could not start bcftools: " +
                std::string(std::strerror(errno))};
    }
    if (child == 0) {
        close(child_stderr[0]);
        if (dup2(child_stderr[1], STDERR_FILENO) < 0) {
            _exit(126);
        }
        close(child_stderr[1]);
        close(input_lock.get());
        execlp(
            options.bcftools_path.c_str(),
            options.bcftools_path.c_str(),
            "index", "--csi", "--threads",
            thread_count.c_str(), "--output",
            temporary_path.c_str(), options.path.c_str(),
            static_cast<char*>(nullptr));
        dprintf(
            STDERR_FILENO,
            "vcftools-ng: could not execute %s: %s\n",
            options.bcftools_path.c_str(), std::strerror(errno));
        _exit(127);
    }

    close(child_stderr[1]);
    std::array<char, 4096> diagnostic_buffer {};
    while (true) {
        const ssize_t count = read(
            child_stderr[0], diagnostic_buffer.data(),
            diagnostic_buffer.size());
        if (count > 0) {
            std::cerr.write(
                diagnostic_buffer.data(), count);
            continue;
        }
        if (count < 0 && errno == EINTR) {
            continue;
        }
        break;
    }
    close(child_stderr[0]);

    int status = 0;
    pid_t waited = -1;
    do {
        waited = waitpid(child, &status, 0);
    } while (waited < 0 && errno == EINTR);
    if (waited < 0) {
        std::error_code ignored;
        std::filesystem::remove(temporary_path, ignored);
        return {
            false,
            "could not wait for bcftools: " +
                std::string(std::strerror(errno))};
    }
    if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        std::error_code ignored;
        std::filesystem::remove(temporary_path, ignored);
        const std::string outcome =
            WIFSIGNALED(status)
                ? "terminated by signal " +
                      std::to_string(WTERMSIG(status))
                : "exited with status " +
                      std::to_string(WEXITSTATUS(status));
        return {
            false,
            "bcftools index " + outcome};
    }

    const IndexValidation temporary_validation =
        validate_index_file(
            options.path, temporary_path, is_bcf, header);
    if (!temporary_validation.valid) {
        std::error_code ignored;
        std::filesystem::remove(temporary_path, ignored);
        return {
            false,
            "bcftools produced an unusable CSI: " +
                temporary_validation.reason};
    }

    current = inspect_sidecars(options.path, is_bcf, header);
    if (!current.selected_path.empty()) {
        std::error_code ignored;
        std::filesystem::remove(temporary_path, ignored);
        return {
            true,
            "a valid index was created by another process",
            current.selected_path};
    }
    if (current.any_present) {
        std::error_code ignored;
        std::filesystem::remove(temporary_path, ignored);
        return {
            false,
            "an unusable sidecar appeared during indexing; "
            "refusing to overwrite it: " +
                invalid_sidecar_summary(current)};
    }

    if (link(temporary_path.c_str(), final_path.c_str()) != 0) {
        const int publish_errno = errno;
        std::error_code ignored;
        std::filesystem::remove(temporary_path, ignored);
        if (publish_errno == EEXIST) {
            current =
                inspect_sidecars(options.path, is_bcf, header);
            if (!current.selected_path.empty()) {
                return {
                    true,
                    "a valid index was created by another process",
                    current.selected_path};
            }
        }
        return {
            false,
            "could not publish CSI index " + final_path +
                ": " + std::string(std::strerror(publish_errno))};
    }
    std::error_code cleanup_error;
    std::filesystem::remove(temporary_path, cleanup_error);
    if (cleanup_error) {
        std::cerr
            << "Auto-index warning: CSI was published but temporary "
            << "link could not be removed: "
            << cleanup_error.message() << "\n";
    }
    if (!std::filesystem::is_regular_file(final_path)) {
        return {
            false,
            "bcftools completed but CSI index was not created"};
    }

    std::cerr
        << "Auto-index: created " << final_path << "\n";
    return {
        true,
        "created CSI with " + thread_count +
            " requested bcftools threads",
        final_path};
}

IndexBuildResult build_csi_index(
    const SourceOptions& options, bool is_bcf,
    bcf_hdr_t* header) {
    const auto started = std::chrono::steady_clock::now();
    IndexBuildResult result =
        build_csi_index_impl(options, is_bcf, header);
    result.seconds =
        std::chrono::duration<double>(
            std::chrono::steady_clock::now() - started)
            .count();
    return result;
}

unsigned descriptor_limited_input_threads(unsigned requested);

std::optional<unsigned> stage_thread_override(
    const char* variable) {
    const char* text = std::getenv(variable);
    if (text == nullptr) {
        return std::nullopt;
    }
    errno = 0;
    char* end = nullptr;
    const unsigned long parsed = std::strtoul(text, &end, 10);
    if (errno != 0 || end == text || *end != '\0' || parsed == 0 ||
        parsed > std::numeric_limits<unsigned>::max()) {
        fail(
            std::string("Invalid development stage-thread override: ") +
            variable);
    }
    return static_cast<unsigned>(parsed);
}

ResourcePlan plan_resources(
    unsigned requested_threads, bool parallel_input,
    bool compressed_stream, bool text_parsing = false,
    std::optional<bool> rotational = std::nullopt,
    bool page_cache_prefetched = false,
    bool bcf_stream = false,
    bool dedicated_vcf_recode = false,
    bool bcf_site_stats = false, bool regular_file = false,
    unsigned output_workers = 0) {
    ResourcePlan plan;
    plan.total_threads = std::max(1u, requested_threads);
    plan.storage_profile_known = rotational.has_value();
    plan.rotational_storage = rotational.value_or(false);
    plan.page_cache_prefetched = page_cache_prefetched;
    if (parallel_input) {
        if (plan.total_threads <= 3) {
            // The caller consumes, computes, and commits synchronously.
            plan.input_threads = plan.total_threads - 1;
            plan.compute_threads = 0;
        } else if (plan.rotational_storage &&
            !plan.page_cache_prefetched) {
            plan.input_threads = 1;
            plan.compute_threads = plan.total_threads - 3;
        } else {
            // VCF range workers also decompress and parse text.  The
            // cross-thread sweep follows an approximately 80:20
            // input-to-compute curve; ceil(total/5) keeps compute growth
            // monotonic when extrapolated beyond the local 32-CPU host.
            const unsigned stage_budget = plan.total_threads - 2;
            plan.compute_threads =
                text_parsing
                    ? std::max(1u, (stage_budget + 4u) / 5u)
                    : std::max(1u, stage_budget / 3u);
            const unsigned input_budget =
                stage_budget - plan.compute_threads;
            plan.input_threads = std::min(
                input_budget,
                descriptor_limited_input_threads(input_budget));
        }
    } else {
        const ResourcePlan stream = plan_ordered_stream_resources(
            plan.total_threads, compressed_stream, bcf_stream,
            dedicated_vcf_recode, bcf_site_stats, regular_file, output_workers);
        plan.bcf_statistics = stream.bcf_statistics;
        plan.assisted_recode = stream.assisted_recode;
        plan.input_threads = stream.input_threads;
        plan.hts_io_threads = stream.hts_io_threads;
        plan.hts_coordinator_threads =
            stream.hts_coordinator_threads;
        plan.compute_threads = stream.compute_threads;
    }
    const auto input_override = stage_thread_override(
        "VCFTOOLS_NG_TEST_INPUT_THREADS");
    const auto compute_override = stage_thread_override(
        "VCFTOOLS_NG_TEST_COMPUTE_THREADS");
    const auto hts_io_override = stage_thread_override(
        "VCFTOOLS_NG_TEST_HTS_IO_THREADS");
    const bool any_override = input_override || compute_override ||
                              hts_io_override;
    if (any_override) {
        plan.bcf_statistics = BcfStreamMode::ordinary;
        plan.assisted_recode = false;
    }
    if (any_override &&
        (!compute_override ||
         input_override.has_value() == hts_io_override.has_value())) {
        fail(
            "Development stage overrides require compute plus exactly one "
            "of input or HTSlib I/O threads");
    }
    if (input_override) {
        if (!parallel_input ||
            *input_override > plan.total_threads ||
            *compute_override >
                plan.total_threads - *input_override) {
            fail("Invalid development input/compute thread split");
        }
        plan.input_threads = std::min(
            *input_override,
            descriptor_limited_input_threads(*input_override));
        plan.hts_io_threads = 0;
        plan.hts_coordinator_threads = 0;
        plan.compute_threads = *compute_override;
    } else if (hts_io_override) {
        if (parallel_input || !compressed_stream ||
            plan.total_threads <= 1 ||
            *hts_io_override >= plan.total_threads ||
            *compute_override >
                plan.total_threads - *hts_io_override - 1u) {
            fail("Invalid development HTSlib-I/O/compute thread split");
        }
        plan.input_threads = 0;
        plan.hts_io_threads = *hts_io_override;
        plan.hts_coordinator_threads = 1;
        plan.compute_threads = *compute_override;
    }
    return plan;
}

std::string storage_note(const ResourcePlan& plan) {
    if (!plan.storage_profile_known) {
        return "storage profile unknown";
    }
    if (plan.rotational_storage) {
        return plan.page_cache_prefetched
                   ? "rotational storage prefetched into page cache"
                   : "rotational storage, low-seek input";
    }
    return "non-rotational storage";
}

std::string input_format_label(const htsFormat& format) {
    if (format.format == bcf) {
        return "BCF";
    }
    if (format.format == vcf &&
        format.compression == no_compression) {
        return "Plain VCF";
    }
    if (format.format == vcf &&
        format.compression == bgzf) {
        return "BGZF VCF";
    }
    if (format.format == vcf) {
        return "gzip-compressed VCF";
    }
    return "unknown";
}

std::string backend_request_label(Backend backend) {
    switch (backend) {
        case Backend::automatic:
            return "automatic";
        case Backend::stream:
            return "forced stream";
        case Backend::plain_ranges:
            return "forced plain ranges";
        case Backend::indexed_regions:
            return "forced indexed regions";
    }
    return "unknown";
}

std::string workload_label(WorkloadProfile workload) {
    switch (workload) {
        case WorkloadProfile::general:
            return "general full scan";
        case WorkloadProfile::compact_site_statistics:
            return "compact site statistics";
        case WorkloadProfile::full_recode:
            return "full-file recode";
    }
    return "unknown";
}

void log_sidecar_inspection(
    const SidecarInspection& indexes) {
    if (!indexes.any_present) {
        std::cerr
            << "Existing sidecar: none\n"
            << "Index validation: not applicable\n";
        return;
    }
    for (const auto& path : indexes.valid_paths) {
        const std::string type =
            path.ends_with(".tbi") ? "TBI" : "CSI";
        std::cerr
            << "Existing sidecar: " << path << "\n"
            << "Index type: " << type << "\n"
            << "Index validation: PASS (" << path << ")\n";
    }
    for (std::size_t index = 0;
         index < indexes.invalid.size(); ++index) {
        std::cerr
            << "Existing sidecar: "
            << indexes.invalid_paths[index] << "\n"
            << "Index validation: FAIL ("
            << indexes.invalid[index] << ")\n";
    }
}

unsigned descriptor_limited_input_threads(unsigned requested) {
    requested = std::max(1u, requested);
    struct rlimit descriptor_limit {};
    if (::getrlimit(RLIMIT_NOFILE, &descriptor_limit) != 0 ||
        descriptor_limit.rlim_cur == RLIM_INFINITY) {
        return requested;
    }
    constexpr rlim_t reserved_descriptors = 64;
    constexpr rlim_t descriptors_per_input_worker = 2;
    if (descriptor_limit.rlim_cur <= reserved_descriptors) {
        return 1;
    }
    const rlim_t available_workers =
        (descriptor_limit.rlim_cur - reserved_descriptors) /
        descriptors_per_input_worker;
    const unsigned descriptor_cap = static_cast<unsigned>(
        std::min<rlim_t>(
            available_workers,
            std::numeric_limits<unsigned>::max()));
    return std::max(1u, std::min(requested, descriptor_cap));
}

// Discard FORMAT data only after checking every sample. Leave the original
// line intact for HTSlib on malformed fields, unusual ploidy, undeclared
// tags and layouts outside this small grammar.
enum class Projection { ld_gt, fixed_columns, samples, statistics, wide };

template <Projection mode = Projection::ld_gt>
bool project_text(std::string_view line, const bcf_hdr_t* header,
                  kstring_t& output, std::span<const int> selected = {},
                  bool need_dp = false, bool need_gq = false) {
    std::size_t start = 0;
    for (int column = 0; column < 8; ++column) {
        const auto tab = line.find('\t', start);
        if (tab == line.npos || tab == start) {
            return false;
        }
        start = tab + 1;
    }
    const auto tab = line.find('\t', start);
    if (tab == line.npos ||
        (!line.substr(start).starts_with("GT:") &&
         (mode == Projection::ld_gt || line.substr(start, tab - start) != "GT")) ||
        tab - start > 128 || bcf_hdr_nsamples(header) <= 0 ||
        line.find('\0') != line.npos) {
        return false;
    }

    // Validate the declaration and reject duplicate keys. Limit the subset
    // to small layouts with integer lists and short textual annotations.
    std::array<int, 16> ids;
    std::array<unsigned, 16> types;
    std::array<bool, 16> retain;
    std::array<char, 6> format;
    std::size_t retained = 0;
    std::size_t fields = 0;
    for (std::size_t pos = start; pos <= tab;) {
        const auto colon = line.substr(pos, tab - pos).find(':');
        const auto end = colon == line.npos ? tab : pos + colon;
        if (fields == types.size() || pos == end) {
            return false;
        }
        const std::string key(line.substr(pos, end - pos));
        // HTSlib uses FORMAT/LEN to infer the span of symbolic alleles.
        if (key == "LEN") {
            return false;
        }
        const int id = bcf_hdr_id2int(header, BCF_DT_ID, key.c_str());
        if (!bcf_hdr_idinfo_exists(header, BCF_HL_FMT, id) ||
            std::find(ids.begin(), ids.begin() + fields, id) !=
                ids.begin() + fields) {
            return false;
        }
        const auto type = bcf_hdr_id2type(header, BCF_HL_FMT, id);
        if (type != BCF_HT_STR && (fields == 0 || type != BCF_HT_INT)) {
            return false;
        }
        if constexpr (mode == Projection::statistics) {
            retain[fields] = (need_dp && key == "DP") || (need_gq && key == "GQ");
            if (retain[fields]) {
                if (type != BCF_HT_INT) {
                    return false;
                }
                // The two unique keys consume at most six bytes including colons.
                format[retained++] = ':';
                format[retained++] = key[0];
                format[retained++] = key[1];
            }
        }
        ids[fields] = id;
        types[fields++] = type;
        pos = end + 1;
    }

    const auto samples = static_cast<std::size_t>(bcf_hdr_nsamples(header));
    // Each accepted sample has at least one tab and three genotype bytes.
    if (samples > (line.size() - tab) / 4) {
        return false;
    }
    // Copy either the eight fixed fields, those fields plus GT, or all
    // nine columns up to the first sample. Never modify the fallback line.
    std::size_t prefix = start - 1;
    std::size_t capacity = prefix;
    if constexpr (mode == Projection::ld_gt) {
        prefix = start + 2;
        capacity = prefix + 4 * samples;
    } else if constexpr (mode == Projection::samples || mode == Projection::wide) {
        prefix = tab;
        capacity = line.size();
    } else if constexpr (mode == Projection::statistics) {
        prefix = start + 2;
        capacity = line.size();
    }
    if (ks_resize(&output, capacity + 1) < 0) {
        fail("Could not allocate VCF projection buffer");
    }
    std::memcpy(output.s, line.data(), prefix);
    char* dest = output.s + prefix;
    if constexpr (mode == Projection::statistics) {
        std::memcpy(dest, format.data(), retained);
        dest += retained;
    }
    std::size_t next = 0;
    const char* p = line.data() + tab;
    const char* const end = line.data() + line.size();
    const auto allele = [](char c) { return c == '0' || c == '1' || c == '.'; };
    for (std::size_t sample = 0; sample < samples; ++sample) {
        const auto* sample_start = p;
        if (end - p < 4 || p[0] != '\t' || !allele(p[1]) ||
            (p[2] != '/' && p[2] != '|') || !allele(p[3])) {
            return false;
        }
        if constexpr (mode == Projection::wide) {
            // HTSlib parses the retained columns verbatim. Validate the
            // omitted columns below even if no requested filter uses them.
            if (next < selected.size() && selected[next] == static_cast<int>(sample)) {
                p += 4;
                if (fields > 1) {
                    if (p == end || *p != ':') {
                        return false;
                    }
                    const auto* stop = static_cast<const char*>(std::memchr(p, '\t', end - p));
                    p = stop ? stop : end;
                }
                std::memcpy(dest, sample_start, p - sample_start);
                dest += p - sample_start;
                ++next;
                continue;
            }
        }
        if constexpr (mode == Projection::ld_gt) {
            std::memcpy(dest, p, 4);
            dest += 4;
        }
        bool keep = false;
        if constexpr (mode == Projection::statistics) {
            keep = next < selected.size() && selected[next] == static_cast<int>(sample);
            if (keep) {
                std::memcpy(dest, p, 4);
                dest += 4;
                ++next;
            }
        }
        p += 4;
        for (std::size_t col = 1; col < fields; ++col) {
            const char* field = p;
            if (end - p < 2 || *p++ != ':') {
                return false;
            }
            if (types[col] == BCF_HT_STR) {
                const auto letter = [](char c) {
                    return c == '.' || (c >= 'A' && c <= 'Z') ||
                           (c >= 'a' && c <= 'z');
                };
                if (!letter(*p++)) {
                    return false;
                }
                if (p < end && letter(*p)) {
                    ++p;
                }
                continue;
            }
            // Up to nine decimal digits cannot overflow HTSlib int32.
            for (int values = 0;; ++values) {
                if (p == end || values == 16) {
                    return false;
                }
                if (*p == '.') {
                    ++p;
                } else {
                    const char* begin = p;
                    while (p < end && *p >= '0' && *p <= '9') {
                        ++p;
                    }
                    if (p == begin || p - begin > 9) {
                        return false;
                    }
                }
                if (p == end || *p != ',') {
                    break;
                }
                ++p;
            }
            if constexpr (mode == Projection::statistics) {
                if (keep && retain[col]) {
                    std::memcpy(dest, field, p - field);
                    dest += p - field;
                }
            }
        }
        if constexpr (mode == Projection::samples) {
            if (next < selected.size() &&
                selected[next] == static_cast<int>(sample)) {
                std::memcpy(dest, sample_start, p - sample_start);
                dest += p - sample_start;
                ++next;
            }
        }
    }
    if (p != end || next != selected.size()) {
        return false;
    }
    output.l = dest - output.s;
    *dest = '\0';
    return true;
}

class StreamSource final : public OrderedShardSource {
public:
    StreamSource(
        const SourceOptions& options, std::string fallback_reason = {})
        : path_(options.path),
          input_(open_input(path_)) {
        const auto* format = hts_get_format(input_.get());
        const bool compressed =
            format != nullptr &&
            format->compression != no_compression;
        const bool bcf_stream =
            format != nullptr && format->format == bcf;
        if (!compressed &&
            hts_set_opt(
                input_.get(), HTS_OPT_BLOCK_SIZE,
                static_cast<int>(kPlainStreamBufferBytes)) != 0) {
            fail("Could not enlarge the Plain VCF stream buffer: " + path_);
        }
        std::error_code ec;
        const bool regular = bcf_stream && options.bcf_site_stats &&
            std::filesystem::is_regular_file(path_, ec);
        resources_ = plan_resources(
            options.total_threads, false, compressed, false,
            detect_rotational_storage(path_), false, bcf_stream,
            options.dedicated_vcf_recode, options.bcf_site_stats, regular,
            options.output_workers);
        // All stream workers, including HTSlib's decompression pool,
        // inherit this placement. Keep the user's CPU ceiling unchanged.
        if (bcf_stream && compressed && resources_.input_threads == 1 && options.jobs) {
            unsigned width = 0;
            if (options.dedicated_vcf_recode && !options.output_workers) {
                width = kBcfRecodeConcurrency;
            } else if (options.dedicated_vcf_recode &&
                       options.jobs->split_recode(resources_.total_threads, options.output_workers)) {
                std::cerr << "BCF stream CPUs on one NUMA node: " << resources_.total_threads
                          << "\nBGZF output CPU group: " << options.output_workers << '\n';
            } else if (regular && resources_.bcf_statistics == BcfStreamMode::parallel) {
                width = kBcfStatisticsConcurrency;
            }
            if (width && options.jobs->localize_stream(width)) {
                std::cerr << "BCF stream CPUs on one NUMA node: " << width << '\n';
            }
        }
        target_ = std::clamp<std::size_t>(options.target_batch_records, 1, 4096);
        if (resources_.hts_io_threads > 0 &&
            hts_set_threads(
                input_.get(),
                static_cast<int>(resources_.hts_io_threads)) != 0) {
            fail("Could not enable HTSlib input threads: " + path_);
        }
        header_ = read_header(input_.get(), path_);
        project_gt_ = options.project_ld_gt &&
                      format != nullptr && format->format == vcf;
        reuse_records_ = (bcf_stream && compressed && options.dedicated_vcf_recode) ||
            resources_.bcf_statistics == BcfStreamMode::read_ahead ||
            resources_.bcf_statistics == BcfStreamMode::parallel;
        fallback_reason_ = std::move(fallback_reason);
    }

    bcf_hdr_t* header() const noexcept override {
        return header_.get();
    }

    bool uses_blocks() const noexcept override {
        return resources_.bcf_statistics == BcfStreamMode::direct ||
               resources_.bcf_statistics == BcfStreamMode::read_ahead;
    }

    void run_blocks(const BlockFactory& factory) override {
        if (resources_.bcf_statistics == BcfStreamMode::read_ahead) {
            run_ahead(factory);
            release_workers();
            return;
        }
        RecordPtr record(bcf_init());
        if (!record) {
            fail("Could not allocate BCF statistics record");
        }
        std::unique_ptr<IndexedBlock> block;
        std::size_t count = 0;
        int status = 0;
        while ((status = bcf_read(input_.get(), header_.get(), record.get())) >= 0) {
            if (!block) {
                block = factory(0);
            }
            ++count;
            if (block->append(record.get()) >= kMib || count >= target_) {
                block->commit();
                block.reset();
                count = 0;
            }
        }
        if (status < -1) {
            fail("HTSlib reported a truncated, malformed, or unreadable variant stream: " + path_);
        }
        if (block) {
            block->commit();
        }
        release_workers();
    }

    std::vector<RecordPtr> next_batch(
        std::size_t maximum_records) override {
        std::vector<RecordPtr> records;
        if (reuse_records_) {
            std::lock_guard lock(recycle_mutex_);
            if (!recycled_.empty()) {
                records = std::move(recycled_.back());
                recycled_.pop_back();
            }
        }
        records.reserve(maximum_records);
        std::size_t count = 0;
        while (count < maximum_records) {
            if (count == records.size()) {
                records.emplace_back(bcf_init());
            }
            auto& record = records[count];
            if (!record) {
                fail("Could not allocate HTSlib input record");
            }
            const int status = project_gt_
                ? read_ld_line(record.get())
                : bcf_read(input_.get(), header_.get(), record.get());
            if (status == -1) {
                break;
            }
            if (status < -1) {
                fail(
                    "HTSlib reported a truncated, malformed, or unreadable "
                    "variant stream: " + path_);
            }
            ++count;
        }
        records.resize(count);
        return records;
    }

    void recycle_records(std::vector<RecordPtr>& records) override {
        if (reuse_records_) {
            // bcf_read resets each record while keeping its storage. The
            // pipeline limits the number of reusable batches to three.
            std::lock_guard lock(recycle_mutex_);
            recycled_.push_back(std::move(records));
        }
    }

    const ResourcePlan& resources() const noexcept override {
        return resources_;
    }

    std::size_t planned_shards() const noexcept override {
        return 0;
    }

    std::string backend_name() const override {
        return "stream";
    }

    std::string description() const override {
        std::string result =
            "HTSlib ordered stream, " +
            storage_note(resources_);
        if (!fallback_reason_.empty()) {
            result += " (fallback: " + fallback_reason_ + ")";
        }
        return result;
    }

    void release_workers() noexcept override {
        // The ordered pipeline has consumed EOF. Closing the handle also
        // joins HTSlib's decompression pool before output finalization or
        // LD/PCA post-processing reuse the thread budget.
        input_.reset();
    }

    std::size_t projected_gt_records() const noexcept override {
        return projected_;
    }

private:
    // At most one batch in the mailbox and one in each thread. Only the
    // caller touches the output transaction. Never read ahead on a pipe
    // where cancellation could leave the reader blocked indefinitely.
    void run_ahead(const BlockFactory& factory) {
        std::mutex mutex;
        std::condition_variable cv;
        std::vector<RecordPtr> slot;
        std::exception_ptr error;
        bool done = false;
        std::thread reader([&] {
            try {
                for (;;) {
                    auto batch = next_batch(std::min<std::size_t>(target_, 256));
                    std::unique_lock lock(mutex);
                    cv.wait(lock, [&] { return slot.empty() || done; });
                    if (done) {
                        return;
                    }
                    done = batch.empty();
                    slot.swap(batch);
                    cv.notify_one();
                    if (done) {
                        return;
                    }
                }
            } catch (...) {
                std::lock_guard lock(mutex);
                error = std::current_exception();
                done = true;
                cv.notify_one();
            }
        });
        try {
            for (;;) {
                std::vector<RecordPtr> records;
                {
                    std::unique_lock lock(mutex);
                    cv.wait(lock, [&] { return !slot.empty() || done; });
                    if (done) {
                        break;
                    }
                    records.swap(slot);
                    cv.notify_one();
                }
                std::unique_ptr<IndexedBlock> block;
                for (const auto& record : records) {
                    if (!block) {
                        block = factory(0);
                    }
                    if (block->append(record.get()) >= kMib) {
                        block->commit();
                        block.reset();
                    }
                }
                if (block) {
                    block->commit();
                }
                recycle_records(records);
            }
        } catch (...) {
            {
                std::lock_guard lock(mutex);
                done = true;
            }
            cv.notify_one();
            reader.join();
            throw;
        }
        reader.join();
        if (error) {
            std::rethrow_exception(error);
        }
    }

    int read_ld_line(bcf1_t* record) {
        auto& line = raw_.value;
        const int status = hts_getline(input_.get(), '\n', &line);
        if (status < 0) {
            return status;
        }
        kstring_t* parse = &line;
        if (line.l && project_text({line.s, line.l}, header_.get(),
                                    compact_.value)) {
            parse = &compact_.value;
            ++projected_;
        }
        return vcf_parse1(parse, header_.get(), record) == 0 ? 0 : -2;
    }

    bool project_gt_ = false;
    std::size_t projected_ = 0;
    KStringBuffer raw_;
    KStringBuffer compact_;
    std::string path_;
    HtsFilePtr input_;
    HeaderPtr header_;
    ResourcePlan resources_;
    std::string fallback_reason_;
    std::size_t target_ = 0;
    bool reuse_records_ = false;
    std::mutex recycle_mutex_;
    std::vector<std::vector<RecordPtr>> recycled_;
};

struct ShardSpec {
    std::size_t ordinal = 0;
    std::uint64_t byte_begin = 0;
    std::uint64_t byte_end = 0;
    int rid = -1;
    int index_tid = -1;
    hts_pos_t position_begin = 0;
    hts_pos_t position_end = HTS_POS_MAX;
};

struct RecordChunk {
    std::size_t shard_ordinal = 0;
    std::size_t chunk_ordinal = 0;
    bool final = false;
    std::vector<RecordPtr> records;
    std::size_t compact_record_bytes = 0;
    std::unique_ptr<IndexedBlock> block{};

    bool empty_marker = false;

    // Keep the old slot cost for general input. LD and indexed selections decode
    // smaller records, so a slot may hold up to eight compact chunks. Charge
    // in MiB using HTSlib buffer capacities, including full FORMAT fallbacks.
    // This is a scheduling estimate, not a limit on a single large record.
    static constexpr std::size_t full_cost = 8;
    std::size_t queue_cost() const noexcept {
        if (empty_marker) {
            return 0;
        }
        return compact_record_bytes == 0
                   ? full_cost
                   : std::min<std::size_t>(
                         full_cost, 1 + (compact_record_bytes - 1) / kMib);
    }
};

class ParallelShardSource : public OrderedShardSource {
public:
    ParallelShardSource(
        SourceOptions options, HeaderPtr header,
        std::vector<ShardSpec> shards, ResourcePlan resources,
        bool compact_selection = false)
        : compact_input_(options.project_ld_gt || compact_selection),
          options_(std::move(options)),
          header_(std::move(header)),
          shards_(std::move(shards)),
          resources_(resources),
          maximum_ahead_(
              std::max<std::size_t>(
                  2, static_cast<std::size_t>(
                         std::max(1u, resources_.input_threads)))),
          maximum_queue_units_(
              std::max<std::size_t>(
                  8, static_cast<std::size_t>(
                         std::max(1u, resources_.input_threads)) * 4) *
              RecordChunk::full_cost),
          gate_(options_.bcf_site_stats ? options_.jobs : nullptr, resources_.input_threads) {
        if (options_.bcf_site_stats) {
            // These workers keep one raw record per reader. Extra lookahead
            // lets them work around a dense shard near the front of the queue.
            maximum_ahead_ *= 3;
        }
        if (options_.project_ld_gt) {
            projected_.resize(std::max(1u, resources_.input_threads));
        }
    }

    ~ParallelShardSource() override {
        stop_workers();
    }

    bcf_hdr_t* header() const noexcept override {
        return header_.get();
    }

    std::vector<RecordPtr> next_batch(
        std::size_t maximum_records) override {
        std::vector<RecordPtr> batch;
        batch.reserve(maximum_records);
        while (batch.size() < maximum_records) {
            if (current_record_ < current_chunk_.records.size()) {
                batch.push_back(std::move(
                    current_chunk_.records[current_record_++]));
                continue;
            }
            current_chunk_.records.clear();
            current_record_ = 0;

            if (workers_.empty()) {
                std::optional<ShardSpec> shard;
                {
                    std::lock_guard lock(mutex_);
                    if (failure_) {
                        std::rethrow_exception(failure_);
                    }
                    if (next_to_assign_ < shards_.size()) {
                        shard = shards_[next_to_assign_++];
                    }
                }
                if (shard.has_value()) {
                    try {
                        read_shard(*shard, 0);
                    } catch (...) {
                        std::lock_guard lock(mutex_);
                        failure_ = std::current_exception();
                    }
                }
            }

            std::unique_lock lock(mutex_);
            const auto expected = std::pair{
                next_shard_to_consume_, next_chunk_to_consume_};
            completed_available_.wait(lock, [&] {
                return cancelled_ || failure_ ||
                       completed_.contains(expected) ||
                       next_shard_to_consume_ == shards_.size();
            });
            if (failure_) {
                std::rethrow_exception(failure_);
            }
            if (cancelled_ ||
                next_shard_to_consume_ == shards_.size()) {
                break;
            }
            auto found = completed_.find(expected);
            const bool queue_full = queued_units_ >= maximum_queue_units_;
            current_chunk_ = std::move(found->second);
            queued_units_ -= current_chunk_.queue_cost();
            completed_.erase(found);
            const bool empty = current_chunk_.empty_marker;
            if (empty) {
                --empty_shards_;
            }
            if (current_chunk_.final) {
                ++next_shard_to_consume_;
                next_chunk_to_consume_ = 0;
            } else {
                ++next_chunk_to_consume_;
            }
            lock.unlock();
            if (current_chunk_.final && !empty) {
                assignment_available_.notify_one();
            }
            if (current_chunk_.block) {
                gate_.poll();
                current_chunk_.block->commit();
                current_chunk_.block.reset();
            }
            if (queue_full) {
                // When full, the next expected chunk can still publish.
                // Waking just one arbitrary producer could strand it.
                chunk_slot_available_.notify_all();
            }
        }
        return batch;
    }

    const ResourcePlan& resources() const noexcept override {
        return resources_;
    }

    void release_workers() noexcept override {
        stop_workers();
    }

    std::size_t planned_shards() const noexcept override {
        return shards_.size();
    }

    std::size_t projected_gt_records() const noexcept override {
        std::size_t count = 0;
        for (auto n : projected_) {
            count += n;
        }
        return count;
    }

protected:
    const SourceOptions& options() const noexcept {
        return options_;
    }

    std::size_t chunk_record_target() const noexcept {
        return std::clamp<std::size_t>(
            options_.target_batch_records / 4, 256, 1024);
    }

    bool publish_chunk(RecordChunk chunk) {
        const auto key = std::pair{
            chunk.shard_ordinal, chunk.chunk_ordinal};
        // Sparse indexed scans may span many empty coordinate windows.
        // Keep their ordered end markers, but release the reserved record
        // storage and the look-ahead credit as soon as emptiness is proven.
        // Keep the original horizon for full FORMAT and BCF records:
        // starting too many large decoders at once stalls ordered delivery.
        const bool empty = compact_input_ && chunk.final &&
                           chunk.chunk_ordinal == 0 && chunk.records.empty();
        if (empty) {
            chunk.empty_marker = true;
            std::vector<RecordPtr>().swap(chunk.records);
        }
        const auto units = chunk.queue_cost();
        std::unique_lock lock(mutex_);
        chunk_slot_available_.wait(lock, [&] {
            const auto expected = std::pair{
                next_shard_to_consume_, next_chunk_to_consume_};
            return cancelled_ || failure_ || empty ||
                   queued_units_ < maximum_queue_units_ ||
                   (key == expected && !completed_.contains(key));
        });
        if (failure_) {
            std::rethrow_exception(failure_);
        }
        if (cancelled_) {
            return false;
        }
        const auto [position, inserted] =
            completed_.emplace(key, std::move(chunk));
        (void)position;
        if (!inserted) {
            fail("Duplicate ordered input chunk");
        }
        queued_units_ += units;
        if (empty) {
            ++empty_shards_;
        }
        const bool ready =
            key == std::pair{next_shard_to_consume_, next_chunk_to_consume_};
        lock.unlock();
        if (empty) {
            assignment_available_.notify_one();
        }
        if (ready) {
            completed_available_.notify_one();
        }
        return true;
    }

    void report_gate() const { gate_.report(); }

    void start_workers() {
        // Construction can fail before the derived destructor can stop us.
        // Join here before its worker contexts and handles are destroyed.
        const auto cancel = [this] {
            {
                std::lock_guard lock(mutex_);
                if (!failure_) {
                    failure_ = std::current_exception();
                }
                cancelled_ = true;
            }
            gate_.finish();
            completed_available_.notify_all();
            assignment_available_.notify_all();
            chunk_slot_available_.notify_all();
        };
        threads::start_pool(
            workers_, resources_.input_threads, "range", cancel,
            [this, cancel](unsigned worker) {
                try {
                    worker_loop(worker);
                } catch (...) {
                    cancel();
                }
            });
    }

    void stop_workers() noexcept {
        gate_.finish();
        {
            std::lock_guard lock(mutex_);
            cancelled_ = true;
        }
        completed_available_.notify_all();
        assignment_available_.notify_all();
        chunk_slot_available_.notify_all();
        for (auto& worker : workers_) {
            if (worker.joinable()) {
                worker.join();
            }
        }
        workers_.clear();
    }

    const bool compact_input_;

    // Each worker writes its own counter. Read only after release_workers().
    std::vector<std::size_t> projected_;

    virtual void read_shard(
        const ShardSpec& shard, unsigned worker) = 0;

private:
    void worker_loop(unsigned worker) {
        while (true) {
            gate_.admit(worker);
            ShardSpec shard;
            {
                std::unique_lock lock(mutex_);
                assignment_available_.wait(lock, [&] {
                    return cancelled_ ||
                           (next_to_assign_ < shards_.size() &&
                            next_to_assign_ <
                                next_shard_to_consume_ +
                                    maximum_ahead_ + empty_shards_);
                });
                if (cancelled_) {
                    return;
                }
                shard = shards_[next_to_assign_++];
            }

            read_shard(shard, worker);
        }
    }

    SourceOptions options_;
    HeaderPtr header_;
    std::vector<ShardSpec> shards_;
    ResourcePlan resources_;
    std::size_t maximum_ahead_;
    std::size_t maximum_queue_units_;
    ReaderGate gate_;
    std::size_t queued_units_ = 0;
    std::vector<std::thread> workers_;
    std::mutex mutex_;
    std::condition_variable completed_available_;
    std::condition_variable assignment_available_;
    std::condition_variable chunk_slot_available_;
    std::map<std::pair<std::size_t, std::size_t>, RecordChunk>
        completed_;
    std::size_t empty_shards_ = 0;
    std::size_t next_to_assign_ = 0;
    std::size_t next_shard_to_consume_ = 0;
    std::size_t next_chunk_to_consume_ = 0;
    bool cancelled_ = false;
    std::exception_ptr failure_;
    RecordChunk current_chunk_;
    std::size_t current_record_ = 0;
};

std::uint64_t find_plain_data_start(const std::string& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) {
        fail("Could not open plain VCF: " + path);
    }
    std::string line;
    while (std::getline(input, line)) {
        if (line.rfind("#CHROM", 0) == 0) {
            const auto position = input.tellg();
            if (position < 0) {
                fail("Could not find plain VCF data offset: " + path);
            }
            return static_cast<std::uint64_t>(position);
        }
        if (line.empty() || line[0] != '#') {
            fail("VCF data appeared before #CHROM header: " + path);
        }
    }
    return static_cast<std::uint64_t>(
        std::filesystem::file_size(path));
}

std::uint64_t align_plain_offset(
    std::ifstream& input, std::uint64_t offset,
    std::uint64_t data_start, std::uint64_t file_size) {
    if (offset <= data_start) {
        return data_start;
    }
    if (offset >= file_size) {
        return file_size;
    }
    input.clear();
    input.seekg(static_cast<std::streamoff>(offset - 1));
    char previous = '\0';
    input.get(previous);
    if (previous == '\n') {
        return offset;
    }
    input.seekg(static_cast<std::streamoff>(offset));
    std::string remainder;
    std::getline(input, remainder);
    const auto position = input.tellg();
    return position < 0
               ? file_size
               : static_cast<std::uint64_t>(position);
}

std::vector<ShardSpec> build_plain_shards(
    const SourceOptions& options, unsigned input_threads) {
    const std::uint64_t data_start =
        find_plain_data_start(options.path);
    const std::uint64_t file_size =
        std::filesystem::file_size(options.path);
    if (file_size <= data_start) {
        return {};
    }
    const std::uint64_t data_bytes = file_size - data_start;
    const std::uint64_t target_shard_bytes = std::clamp<std::uint64_t>(
        (2048ULL * kMib) /
            std::max<unsigned>(1, input_threads),
        kMinimumPlainTargetBytes,
        kTargetPlainShardBytes);
    const std::size_t by_threads =
        static_cast<std::size_t>(
            std::max(1u, input_threads)) *
        16;
    const std::size_t by_size = static_cast<std::size_t>(
        (data_bytes + target_shard_bytes - 1) /
        target_shard_bytes);
    const std::size_t maximum_useful =
        std::max<std::size_t>(
            1, static_cast<std::size_t>(
                   (data_bytes + kMinimumPlainShardBytes - 1) /
                   kMinimumPlainShardBytes));
    const std::size_t count = std::clamp<std::size_t>(
        std::max(by_threads, by_size), 1,
        std::min(kMaximumShards, maximum_useful));

    std::ifstream input(options.path, std::ios::binary);
    if (!input) {
        fail("Could not align plain VCF shards: " + options.path);
    }
    std::vector<std::uint64_t> boundaries(count + 1);
    boundaries.front() = data_start;
    boundaries.back() = file_size;
    for (std::size_t index = 1; index < count; ++index) {
        const std::uint64_t nominal =
            data_start + (data_bytes * index) / count;
        boundaries[index] = align_plain_offset(
            input, nominal, data_start, file_size);
    }

    std::vector<ShardSpec> shards;
    shards.reserve(count);
    for (std::size_t index = 0; index < count; ++index) {
        if (boundaries[index] == boundaries[index + 1]) {
            continue;
        }
        shards.push_back(ShardSpec{
            .ordinal = shards.size(),
            .byte_begin = boundaries[index],
            .byte_end = boundaries[index + 1],
        });
    }
    return shards;
}

class PlainRangeSource final : public ParallelShardSource {
public:
    PlainRangeSource(
        const SourceOptions& options, HeaderPtr header,
        ResourcePlan resources)
        : ParallelShardSource(
              options, std::move(header),
              build_plain_shards(
                  options, resources.input_threads),
              resources) {
        worker_contexts_.resize(std::max(1u, resources.input_threads));
        for (auto& context : worker_contexts_) {
            context.header = duplicate_header(this->header());
            context.descriptor =
                ::open(options.path.c_str(), O_RDONLY);
            if (context.descriptor < 0) {
                fail(
                    "Could not open plain VCF worker input: " +
                    std::string(std::strerror(errno)));
            }
        }
        start_workers();
    }

    ~PlainRangeSource() override {
        stop_workers();
    }

    std::string backend_name() const override {
        return "plain-ranges";
    }

    std::string description() const override {
        return "plain VCF aligned byte ranges, " +
               storage_note(resources());
    }

private:
    struct WorkerContext {
        HeaderPtr header;
        int descriptor = -1;
        kstring_t line{0, 0, nullptr};
        std::vector<char> read_buffer;
        std::string partial_line;

        WorkerContext() = default;
        WorkerContext(WorkerContext&& other) noexcept
            : header(std::move(other.header)),
              descriptor(other.descriptor),
              line(other.line),
              read_buffer(std::move(other.read_buffer)),
              partial_line(std::move(other.partial_line)) {
            other.descriptor = -1;
            other.line = {0, 0, nullptr};
        }
        WorkerContext& operator=(WorkerContext&& other) noexcept {
            if (this != &other) {
                std::free(line.s);
                if (descriptor >= 0) {
                    ::close(descriptor);
                }
                header = std::move(other.header);
                descriptor = other.descriptor;
                line = other.line;
                read_buffer = std::move(other.read_buffer);
                partial_line = std::move(other.partial_line);
                other.descriptor = -1;
                other.line = {0, 0, nullptr};
            }
            return *this;
        }
        WorkerContext(const WorkerContext&) = delete;
        WorkerContext& operator=(const WorkerContext&) = delete;
        ~WorkerContext() {
            std::free(line.s);
            if (descriptor >= 0) {
                ::close(descriptor);
            }
        }
    };

    void read_shard(
        const ShardSpec& shard, unsigned worker) override {
        auto& context = worker_contexts_[worker];
        const std::uint64_t shard_length =
            shard.byte_end - shard.byte_begin;
#if defined(POSIX_FADV_SEQUENTIAL)
        (void)::posix_fadvise(
            context.descriptor, static_cast<off_t>(shard.byte_begin),
            static_cast<off_t>(shard_length), POSIX_FADV_SEQUENTIAL);
#endif
        constexpr std::size_t read_block_size = 1U << 20;
        if (context.read_buffer.size() != read_block_size) {
            context.read_buffer.resize(read_block_size);
        }
        context.partial_line.clear();

        const std::size_t record_target = chunk_record_target();
        std::size_t chunk_ordinal = 0;
        RecordChunk chunk{
            .shard_ordinal = shard.ordinal,
            .chunk_ordinal = chunk_ordinal,
            .final = false,
            .records = {},
        };
        chunk.records.reserve(record_target);

        auto emit_record = [&](RecordPtr record) {
            chunk.records.push_back(std::move(record));
            if (chunk.records.size() == record_target) {
                publish_chunk(std::move(chunk));
                chunk = RecordChunk{
                    .shard_ordinal = shard.ordinal,
                    .chunk_ordinal = ++chunk_ordinal,
                    .final = false,
                    .records = {},
                };
                chunk.records.reserve(record_target);
            }
        };
        auto parse_line = [&](const char* data,
                              std::size_t length) {
            if (length > 0 && data[length - 1] == '\r') {
                --length;
            }
            if (length == 0) {
                return;
            }
            context.line.l = 0;
            if (!projected_.empty() &&
                project_text({data, length}, context.header.get(),
                              context.line)) {
                ++projected_[worker];
            } else if (kputsn(data, length, &context.line) < 0) {
                fail("Could not allocate plain VCF parse buffer");
            }
            RecordPtr record(bcf_init());
            if (!record ||
                vcf_parse1(
                    &context.line, context.header.get(),
                    record.get()) != 0) {
                fail(
                    "Could not parse plain VCF record in shard " +
                    std::to_string(shard.ordinal));
            }
            emit_record(std::move(record));
        };

        std::uint64_t read_total = 0;
        while (read_total < shard_length) {
            const std::size_t requested = static_cast<std::size_t>(
                std::min<std::uint64_t>(
                    context.read_buffer.size(),
                    shard_length - read_total));
            const ssize_t count = ::pread(
                context.descriptor, context.read_buffer.data(),
                requested,
                static_cast<off_t>(
                    shard.byte_begin + read_total));
            if (count < 0) {
                if (errno == EINTR) {
                    continue;
                }
                const std::string error = std::strerror(errno);
                fail("Could not read plain VCF shard: " + error);
            }
            if (count == 0) {
                fail("Plain VCF ended inside an aligned shard");
            }
            read_total += static_cast<std::uint64_t>(count);

            const char* bytes = context.read_buffer.data();
            std::size_t begin = 0;
            const std::size_t available =
                static_cast<std::size_t>(count);
            while (begin < available) {
                const void* newline = std::memchr(
                    bytes + begin, '\n', available - begin);
                if (newline == nullptr) {
                    context.partial_line.append(
                        bytes + begin, available - begin);
                    break;
                }
                const auto* end = static_cast<const char*>(newline);
                const std::size_t segment_length =
                    static_cast<std::size_t>(end - (bytes + begin));
                if (context.partial_line.empty()) {
                    parse_line(bytes + begin, segment_length);
                } else {
                    context.partial_line.append(
                        bytes + begin, segment_length);
                    parse_line(
                        context.partial_line.data(),
                        context.partial_line.size());
                    context.partial_line.clear();
                }
                begin = static_cast<std::size_t>(end - bytes) + 1;
            }
        }
        if (!context.partial_line.empty()) {
            parse_line(
                context.partial_line.data(),
                context.partial_line.size());
            context.partial_line.clear();
        }
        chunk.final = true;
        publish_chunk(std::move(chunk));
    }

    std::vector<WorkerContext> worker_contexts_;
};

struct IndexedLayout {
    ResourcePlan resources;
    IndexPtr bcf_index;
    TbxPtr tbx_index;
    std::vector<ShardSpec> shards;
};

hts_pos_t contig_length(bcf_hdr_t* header, int rid) {
    if (rid < 0 || rid >= header->n[BCF_DT_CTG] ||
        header->id[BCF_DT_CTG][rid].val == nullptr) {
        return HTS_POS_MAX;
    }
    const hts_pos_t length = static_cast<hts_pos_t>(
        header->id[BCF_DT_CTG][rid].val->info[0]);
    return length > 0 ? length : HTS_POS_MAX;
}

struct IndexedContig {
    std::string name;
    int rid = -1;
    int index_tid = -1;
    hts_pos_t length = HTS_POS_MAX;
    std::uint64_t mapped_records = 0;
};

std::vector<IndexedContig> indexed_contigs(
    const SourceOptions& options, bcf_hdr_t* header,
    bool is_bcf, IndexedLayout& layout) {
    std::vector<IndexedContig> result;
    if (is_bcf) {
        auto& index = layout.bcf_index;
        index.reset(bcf_index_load2(
            options.path.c_str(),
            options.index_path.c_str()));
        if (!index) {
            fail(
                "Could not load selected BCF CSI index: " +
                options.index_path);
        }
        for (int rid = 0; rid < header->n[BCF_DT_CTG]; ++rid) {
            const std::string name = bcf_hdr_id2name(header, rid);
            if (!options.selected_contigs.empty() &&
                !options.selected_contigs.contains(name)) {
                continue;
            }
            std::uint64_t mapped = 0;
            std::uint64_t unmapped = 0;
            (void)hts_idx_get_stat(
                index.get(), rid, &mapped, &unmapped);
            result.push_back(IndexedContig{
                .name = name,
                .rid = rid,
                .index_tid = rid,
                .length = contig_length(header, rid),
                .mapped_records = mapped,
            });
        }
        return result;
    }

    auto& index = layout.tbx_index;
    index.reset(tbx_index_load2(
        options.path.c_str(), options.index_path.c_str()));
    if (!index) {
        fail(
            "Could not load selected VCF TBI/CSI index: " +
            options.index_path);
    }
    int count = 0;
    const char** names = tbx_seqnames(index.get(), &count);
    if (count > 0 && names == nullptr) {
        fail("Could not read indexed VCF contig names");
    }
    for (int tid = 0; tid < count; ++tid) {
        const std::string name = names[tid];
        if (!options.selected_contigs.empty() &&
            !options.selected_contigs.contains(name)) {
            continue;
        }
        const int rid = bcf_hdr_name2id(header, name.c_str());
        if (rid < 0) {
            std::free(const_cast<char**>(names));
            fail("Indexed contig is absent from VCF header: " + name);
        }
        std::uint64_t mapped = 0;
        std::uint64_t unmapped = 0;
        (void)hts_idx_get_stat(
            index->idx, tid, &mapped, &unmapped);
        result.push_back(IndexedContig{
            .name = name,
            .rid = rid,
            .index_tid = tid,
            .length = contig_length(header, rid),
            .mapped_records = mapped,
        });
    }
    std::free(const_cast<char**>(names));
    return result;
}

// Estimate the occupied prefix from in-memory index chunks. A coarse
// bin, a long interval or stale metadata can distort the estimate. It
// affects only the spacing of cuts, never the last owned coordinate.
constexpr hts_pos_t kTabixTile = density::tile;

template<typename Index>
hts_pos_t indexed_prefix(Index* index, int tid, hts_pos_t length) {
    hts_pos_t lo = 0;
    hts_pos_t hi = 1 + (length - 1) / kTabixTile;
    while (hi - lo > 1) {
        const auto mid = lo + (hi - lo) / 2;
        IteratorPtr probe(density::query(index, tid, mid * kTabixTile, length));
        if (!probe) {
            return length;
        }
        if (probe->n_off > 0 && !probe->finished) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return std::min(length, hi * kTabixTile);
}

IndexedLayout build_indexed_layout(
    const SourceOptions& options, bcf_hdr_t* header,
    const htsFormat& format, ResourcePlan resources, bool sample_filter) {
    IndexedLayout layout;
    layout.resources = resources;
    const unsigned input_threads = resources.input_threads;
    if (format.format != bcf && format.format != vcf) {
        fail("Indexed regions require VCF or BCF input");
    }
    const auto contigs =
        indexed_contigs(options, header, format.format == bcf, layout);
    if (contigs.empty()) {
        return layout;
    }

    // A small indexed LD query may have far fewer records than a full
    // chromosome. Only use density for scheduling, never for ownership.
    const bool ld_region = options.project_ld_gt && format.format == vcf &&
        options.selected_contigs.size() == 1 && contigs.size() == 1 &&
        contigs.front().length != HTS_POS_MAX &&
        contigs.front().mapped_records > 0;
    const bool adaptive_ld = ld_region && input_threads >= 24 &&
        !std::getenv("VCFTOOLS_NG_TEST_INPUT_THREADS");
    const auto ld_shard_records = ld_region
        ? stage_thread_override("VCFTOOLS_NG_TEST_LD_SHARD_RECORDS")
        : std::nullopt;

    hts_pos_t known_total_length = 0;
    std::uint64_t known_total_records = 0;
    for (const auto& contig : contigs) {
        if (contig.length != HTS_POS_MAX &&
            known_total_length <= HTS_POS_MAX - contig.length) {
            known_total_length += contig.length;
        }
        known_total_records += contig.mapped_records;
    }
    const std::size_t minimum_record_target =
        std::min<std::size_t>(
            8192,
            std::max<std::size_t>(
                2048, options.target_batch_records));
    const std::size_t record_target =
        std::clamp<std::size_t>(
            65536 /
                std::max<unsigned>(1, input_threads),
            minimum_record_target,
            8192);
    const std::size_t by_records =
        known_total_records == 0
            ? 0
            : static_cast<std::size_t>(
                  (known_total_records + record_target - 1) /
                  record_target);
    const std::size_t target_shards = std::min<std::size_t>(
        kMaximumShards,
        std::max<std::size_t>(
            std::max(contigs.size(), by_records),
            static_cast<std::size_t>(
                std::max(1u, input_threads)) *
                8));

    std::size_t probes = std::getenv("VCFTOOLS_NG_TEST_UNIFORM")
        ? 0 : density::max_probes;
    std::size_t balanced = 0;
    for (const auto& contig : contigs) {
        hts_pos_t begin =
            options.start_position >= 1
                ? options.start_position - 1
                : 0;
        const bool open_ended =
            options.end_position ==
            std::numeric_limits<int>::max();
        hts_pos_t end =
            open_ended
                ? contig.length
                : options.end_position;
        if (end <= begin) {
            if (!open_ended) {
                continue;
            }
            // Length is a partitioning hint. POS=N+1 is a valid telomeric
            // record and may be the very first site requested by --from-bp.
            end = HTS_POS_MAX;
        }
        if (end == HTS_POS_MAX) {
            layout.shards.push_back(ShardSpec{
                .ordinal = layout.shards.size(),
                .rid = contig.rid,
                .index_tid = contig.index_tid,
                .position_begin = begin,
                .position_end = end,
            });
            continue;
        }
        const hts_pos_t span = end - begin;
        std::size_t windows = 1;
        if (known_total_records > 0 &&
            contig.mapped_records > 0) {
            std::uint64_t records_in_span =
                contig.mapped_records;
            if (contig.length != HTS_POS_MAX &&
                span < contig.length) {
                records_in_span = std::max<std::uint64_t>(
                    1,
                    static_cast<std::uint64_t>(
                        (static_cast<long double>(
                             contig.mapped_records) *
                         static_cast<long double>(span)) /
                        static_cast<long double>(
                            contig.length)));
            }
            const std::size_t record_windows =
                static_cast<std::size_t>(
                    (records_in_span + record_target - 1) /
                    record_target);
            const std::size_t balancing_windows =
                static_cast<std::size_t>(
                    (static_cast<long double>(target_shards) *
                     static_cast<long double>(records_in_span)) /
                    static_cast<long double>(
                        known_total_records));
            windows = std::max<std::size_t>(
                1, std::max(
                       record_windows, balancing_windows));
            if (adaptive_ld || ld_shard_records) {
                const std::uint64_t target = ld_shard_records.value_or(1024);
                windows = static_cast<std::size_t>(std::min<std::uint64_t>(
                    kMaximumShards, 1 + (records_in_span - 1) / target));
            }
        } else if (known_total_length > 0) {
            windows = std::max<std::size_t>(
                1, static_cast<std::size_t>(
                       (static_cast<long double>(
                            target_shards) *
                        static_cast<long double>(span)) /
                       static_cast<long double>(
                           known_total_length)));
        }
        const bool block_scan = options.bcf_site_stats && layout.bcf_index;
        if ((block_scan || (sample_filter && layout.tbx_index)) && open_ended &&
            begin == 0 && windows > 1 && contig.mapped_records) {
            // Tile bounds and virtual offsets guide scheduling only.
            // The final interval always owns the complete remaining tail.
            const auto plan_windows = [&](auto* idx) {
                end = indexed_prefix(idx, contig.index_tid, end);
                const std::size_t target = block_scan ? 512 : 1024;
                windows = std::min<std::size_t>(
                    windows, 1 + (contig.mapped_records - 1) / target);
                windows = std::min<std::size_t>(windows, 1 + (end - 1) / kTabixTile);
                return density::starts(idx, contig.index_tid, end, windows, probes, block_scan);
            };
            const auto starts = block_scan ? plan_windows(layout.bcf_index.get())
                                          : plan_windows(layout.tbx_index.get());
            const auto tiles = 1 + (end - 1) / kTabixTile;
            if (!starts.empty()) {
                ++balanced;
                windows = starts.size();
            }
            const auto cut = [&](std::size_t n) {
                return starts.empty()
                    ? static_cast<hts_pos_t>(tiles * n / windows) * kTabixTile
                    : starts[n];
            };
            for (std::size_t i = 0; i < windows; ++i) {
                layout.shards.push_back(ShardSpec{
                    .ordinal = layout.shards.size(),
                    .rid = contig.rid,
                    .index_tid = contig.index_tid,
                    .position_begin = cut(i),
                    .position_end = i + 1 == windows ? HTS_POS_MAX : cut(i + 1),
                });
            }
            continue;
        }
        windows = std::min<std::size_t>(
            windows, static_cast<std::size_t>(span));
        const hts_pos_t window =
            std::max<hts_pos_t>(
                1, (span + static_cast<hts_pos_t>(windows) - 1) /
                       static_cast<hts_pos_t>(windows));
        for (hts_pos_t start = begin; start < end;) {
            const hts_pos_t stop =
                std::min(end, start + window);
            const hts_pos_t owned_end =
                open_ended && stop == end
                    ? HTS_POS_MAX
                    : stop;
            layout.shards.push_back(ShardSpec{
                .ordinal = layout.shards.size(),
                .rid = contig.rid,
                .index_tid = contig.index_tid,
                .position_begin = start,
                .position_end = owned_end,
            });
            start = stop;
        }
    }
    if (sample_filter || options.bcf_site_stats) {
        std::cerr << "Density-balanced contigs: " << balanced << '\n';
    }
    if (options.bcf_site_stats) {
        // Do not launch every logical CPU for a file with few windows.
        // Keep enough independent windows per reader to amortize start-up.
        const auto windows = std::max<std::size_t>(1, layout.shards.size());
        const auto readers = std::min(windows, std::max<std::size_t>(4, (windows + 7) / 8));
        layout.resources.input_threads = std::min(input_threads, static_cast<unsigned>(readers));
        layout.resources.statistics_writers = resources::statistics_writers(
            layout.resources.input_threads, options.statistics_files);
        layout.resources.input_threads -= layout.resources.statistics_writers;
    }
    // Aim for eight windows per reader. Limit competing decoders and
    // compute wakeups once ordered output becomes the limiting stage.
    if (sample_filter && !std::getenv("VCFTOOLS_NG_TEST_INPUT_THREADS")) {
        const auto windows = std::max<std::size_t>(1, layout.shards.size());
        const auto readers = std::clamp<std::size_t>((windows + 7) / 8, 4, 72);
        layout.resources.input_threads = std::min(input_threads,
            static_cast<unsigned>(std::min(windows, readers)));
        layout.resources.compute_threads = std::min(
            resources.compute_threads,
            std::clamp((layout.resources.input_threads + 4) / 5, 4u, 12u));
    }
    if (adaptive_ld) {
        // Allocate file handles and writable parser headers only for useful
        // readers. Prefer two windows per reader to balance uneven density.
        const auto windows = std::max<std::size_t>(1, layout.shards.size());
        const auto readers = std::clamp<std::size_t>(
            (windows + 1) / 2, 4, 56);
        layout.resources.input_threads = std::min(
            input_threads,
            static_cast<unsigned>(std::min(windows, readers)));
        layout.resources.compute_threads = std::min(
            resources.compute_threads, 1 + layout.resources.input_threads / 4);
    }
    return layout;
}

// Narrow the calling thread's existing budget before spawning readers,
// compute workers and the committer. Restore it on fallback or teardown.
class SampleAffinity {
public:
    void configure(const ResourcePlan& plan, unsigned output_workers) {
#if defined(__linux__)
        const auto* policy = std::getenv("VCFTOOLS_NG_CPU_PLACEMENT");
        const auto active = plan.input_threads + plan.compute_threads + output_workers + 2;
        if ((policy && std::string_view(policy) != "auto") ||
            plan.total_threads < 32 || active >= plan.total_threads ||
            sched_getaffinity(0, sizeof(original_), &original_) != 0) {
            return;
        }
        std::vector<unsigned> allowed;
        for (unsigned i = 0; i < CPU_SETSIZE; ++i) {
            if (CPU_ISSET(i, &original_)) {
                allowed.push_back(i);
            }
        }
        const auto cores = balanced_cpus(allowed, allowed.size(), active);
        if (cores.size() >= allowed.size() || cores.size() < active) {
            return;
        }
        cpu_set_t mask;
        CPU_ZERO(&mask);
        for (unsigned cpu : cores) {
            CPU_SET(cpu, &mask);
        }
        if (sched_setaffinity(0, sizeof(mask), &mask) == 0) {
            changed_ = true;
            std::cerr << "Indexed sample physical CPUs: " << cores.size() << '\n';
        }
#else
        (void)plan;
        (void)output_workers;
#endif
    }

    ~SampleAffinity() {
#if defined(__linux__)
        if (changed_) {
            (void)sched_setaffinity(0, sizeof(original_), &original_);
        }
#endif
    }

private:
#if defined(__linux__)
    cpu_set_t original_{};
    bool changed_ = false;
#endif
};

class IndexedRegionSource final : public ParallelShardSource {
public:
    IndexedRegionSource(
        const SourceOptions& options, HeaderPtr header,
        const htsFormat& format, ResourcePlan resources, TextSelection selection)
        : IndexedRegionSource(
              options,
              duplicate_header(header.get()),
              build_indexed_layout(
                  options, header.get(), format, resources, selection.sample_filter),
              std::move(selection)) {}

    bool uses_blocks() const noexcept override {
        return options().bcf_site_stats;
    }

    void run_blocks(const BlockFactory& factory) override {
        factory_ = &factory;
        try {
            start_workers();
            // These shards only publish blocks. The ordinary queue drains
            // and commits them in order without returning any raw records.
            if (!next_batch(1).empty()) {
                fail("Unexpected raw record in indexed BCF block scan");
            }
        } catch (...) {
            stop_workers();
            factory_ = nullptr;
            throw;
        }
        stop_workers();
        factory_ = nullptr;
        report_gate();
    }

    bool projects_samples() const noexcept override {
        return selection_.subset_header != nullptr;
    }

    void recycle_records(std::vector<RecordPtr>& records) override {
        if (selection_.sample_filter && !records.empty()) {
            // The committer owns the batch after all its slices finish.
            // Transfer ownership in bulk; never return a live record.
            std::lock_guard lock(recycle_mutex_);
            if (records.size() <= 32768 - recycled_.size()) {
                for (auto& record : records) {
                    recycled_.push_back(std::move(record));
                }
            }
        }
    }

    SelectionCounts selection_counts() const noexcept override {
        SelectionCounts total;
        for (const auto& context : contexts_) {
            total.rejected_positions += context.counts.rejected_positions;
            total.projected_samples += context.counts.projected_samples;
        }
        for (auto n : shard_rows_) {
            total.largest_shard = std::max(total.largest_shard, n);
            total.empty_shards += n == 0;
            total.shard_squares += static_cast<long double>(n) * n;
        }
        return total;
    }

    ~IndexedRegionSource() override {
        stop_workers();
    }

    std::string backend_name() const override {
        return "indexed-regions";
    }

    std::string description() const override {
        const std::string adapter =
            bcf_index_
                ? "BCF CSI ordered regions"
                : "BGZF VCF TBI/CSI ordered regions";
        return adapter + " via " + options().index_path +
               ", " + storage_note(resources());
    }

private:
    IndexedRegionSource(
        const SourceOptions& options, HeaderPtr header,
        IndexedLayout layout, TextSelection&& selection)
        : ParallelShardSource(
              options, std::move(header),
              std::move(layout.shards), layout.resources, selection.active()),
          selection_(std::move(selection)),
          bcf_index_(std::move(layout.bcf_index)),
          tbx_index_(std::move(layout.tbx_index)) {
        // Reuse the index that supplied the layout. Queries have private
        // iterators and only look up already loaded contig names. As in
        // the fused indexed reader, no worker modifies the index.
        contexts_.resize(std::max(1u, layout.resources.input_threads));
        if (uses_blocks()) {
            // The callback depends on the validated sample map and outputs.
            // Delay worker launch until their owners have been constructed.
            return;
        }
        for (auto& context : contexts_) {
            context.input = open_input(options.path);
            // A fresh VCF header read can implicitly reload the tabix
            // index. Each text parser needs its own writable header.
            context.header = bcf_index_
                ? read_header(context.input.get(), options.path)
                : duplicate_header(this->header());
            if (projects_samples()) {
                context.subset = duplicate_header(selection_.subset_header);
            }
        }
        if (selection_.sample_filter) {
            shard_rows_.resize(planned_shards());
            affinity_.configure(layout.resources, options.output_workers);
        }
        start_workers();
    }

    struct WorkerContext {
        HtsFilePtr input;
        HeaderPtr header;
        HeaderPtr subset;
        KStringBuffer buffer;
        SelectionCounts counts;
        std::vector<RecordPtr> spare;
        unsigned until_refill = 0;
        RecordPtr current;
    };

    void read_blocks(const ShardSpec& shard, unsigned worker, WorkerContext& context) {
        // The validated CSI addresses the compressed stream directly.
        // bcf_itr_next does not depend on a per-handle header or subset.
        if (!context.input) {
            context.input = open_input(options().path);
            context.current.reset(bcf_init());
            if (!context.current) {
                fail("Could not allocate BCF statistics record");
            }
        }
        IteratorPtr iterator(bcf_itr_queryi(
            bcf_index_.get(), shard.index_tid, shard.position_begin, shard.position_end));
        if (!iterator) {
            fail("Could not query BCF statistics shard " + std::to_string(shard.ordinal));
        }
        RecordChunk chunk;
        chunk.shard_ordinal = shard.ordinal;
        const auto target = std::clamp<std::size_t>(options().target_batch_records, 256, 4096);
        auto* record = context.current.get();
        std::size_t count = 0;
        std::size_t ordinal = 0;
        int status = 0;
        while ((status = bcf_itr_next(context.input.get(), iterator.get(), record)) >= 0) {
            if (record->rid != shard.rid || record->pos < shard.position_begin ||
                record->pos >= shard.position_end) {
                continue;
            }
            if (!chunk.block) {
                chunk.block = (*factory_)(worker);
            }
            ++count;
            // Account for the text actually handed to the queue. A single
            // large allele can exceed the target even with a one-row block.
            const auto bytes = chunk.block->append(record);
            chunk.compact_record_bytes = std::max<std::size_t>(1, bytes);
            if (bytes >= kMib || count == target) {
                if (!publish_chunk(std::move(chunk))) {
                    return;
                }
                chunk = RecordChunk{};
                chunk.shard_ordinal = shard.ordinal;
                chunk.chunk_ordinal = ++ordinal;
                count = 0;
            }
        }
        if (status < -1) {
            fail("HTSlib failed while reading indexed BCF shard " + std::to_string(shard.ordinal));
        }
        chunk.final = true;
        if (!chunk.block) {
            chunk.compact_record_bytes = 1;
        }
        publish_chunk(std::move(chunk));
    }

    // vcf_parse1 clears the record while retaining its storage. Fetch
    // small blocks per reader and back off on a miss during initial fill.
    RecordPtr acquire_record(WorkerContext& context) {
        if (selection_.sample_filter) {
            if (context.spare.empty() && !context.until_refill) {
                std::lock_guard lock(recycle_mutex_);
                if (!recycled_.empty()) {
                    const auto count = std::min<std::size_t>(256, recycled_.size());
                    context.spare.resize(count);
                    const auto offset = recycled_.size() - count;
                    std::move(recycled_.begin() + offset, recycled_.end(),
                              context.spare.begin());
                    recycled_.resize(offset);
                } else {
                    context.until_refill = 128;
                }
            }
            if (!context.spare.empty()) {
                auto record = std::move(context.spare.back());
                context.spare.pop_back();
                return record;
            }
            --context.until_refill;
        }
        return RecordPtr(bcf_init());
    }

    void read_shard(
        const ShardSpec& shard, unsigned worker) override {
        auto& context = contexts_[worker];
        if (factory_) {
            read_blocks(shard, worker, context);
            return;
        }
        const auto rejected = context.counts.rejected_positions;
        const std::size_t record_target = chunk_record_target();
        std::size_t chunk_ordinal = 0;
        RecordChunk chunk{
            .shard_ordinal = shard.ordinal,
            .chunk_ordinal = chunk_ordinal,
            .final = false,
            .records = {},
        };
        chunk.records.reserve(record_target);
        auto emit_record = [&](RecordPtr record) {
            if (compact_input_) {
                chunk.compact_record_bytes +=
                    sizeof(bcf1_t) + record->shared.m + record->indiv.m;
            }
            chunk.records.push_back(std::move(record));
            if (chunk.records.size() == record_target) {
                publish_chunk(std::move(chunk));
                chunk = RecordChunk{
                    .shard_ordinal = shard.ordinal,
                    .chunk_ordinal = ++chunk_ordinal,
                    .final = false,
                    .records = {},
                };
                chunk.records.reserve(record_target);
            }
        };
        if (bcf_index_) {
            IteratorPtr iterator(bcf_itr_queryi(
                bcf_index_.get(), shard.index_tid,
                shard.position_begin, shard.position_end));
            if (!iterator) {
                fail(
                    "Could not query BCF indexed shard " +
                    std::to_string(shard.ordinal));
            }
            while (true) {
                RecordPtr record(bcf_init());
                if (!record) {
                    fail("Could not allocate indexed BCF record");
                }
                const int status = bcf_itr_next(
                    context.input.get(), iterator.get(),
                    record.get());
                if (status == -1) {
                    break;
                }
                if (status < -1) {
                    fail(
                        "HTSlib failed while reading indexed BCF shard " +
                        std::to_string(shard.ordinal));
                }
                if (record->rid == shard.rid &&
                    record->pos >= shard.position_begin &&
                    record->pos < shard.position_end) {
                    emit_record(std::move(record));
                }
            }
        } else {
            IteratorPtr iterator(tbx_itr_queryi(
                tbx_index_.get(), shard.index_tid,
                shard.position_begin, shard.position_end));
            if (!iterator) {
                fail(
                    "Could not query VCF indexed shard " +
                    std::to_string(shard.ordinal));
            }
            auto& line = context.buffer.value;
            KStringBuffer compact;
            RecordPtr record;
            const auto owned = [&] {
                return record->rid == shard.rid &&
                       record->pos >= shard.position_begin &&
                       record->pos < shard.position_end;
            };
            const auto parse = [&](kstring_t& text, bcf_hdr_t* header) {
                if (vcf_parse1(&text, header, record.get()) != 0) {
                    fail("Could not parse indexed VCF record in shard " +
                         std::to_string(shard.ordinal));
                }
            };
            int status = 0;
            while ((status = tbx_itr_next(
                        context.input.get(), tbx_index_.get(),
                        iterator.get(), &line)) >= 0) {
                if (!record) {
                    record = acquire_record(context);
                    if (!record) {
                        fail("Could not allocate indexed VCF record");
                    }
                }
                const std::string_view text(line.s, line.l);
                auto* header = context.header.get();
                // Tabix coordinates are a hint. Check the parsed POS and
                // shard ownership before dropping or counting any row.
                if (selection_.keep_position &&
                    !selection_.keep_position(shard.rid, iterator->curr_beg) &&
                    project_text<Projection::fixed_columns>(
                        text, header, compact.value)) {
                    record->max_unpack = BCF_UN_INFO;
                    parse(compact.value, header);
                    record->max_unpack = 0;
                    if (!owned()) {
                        continue;
                    }
                    if (!selection_.keep_position(record->rid, record->pos)) {
                        ++context.counts.rejected_positions;
                        continue;
                    }
                }
                const bool gt = !projected_.empty() &&
                    project_text(text, header, compact.value);
                const bool subset = context.subset &&
                    (selection_.statistics
                         ? project_text<Projection::statistics>(
                               text, header, compact.value, selection_.samples,
                               selection_.need_dp, selection_.need_gq)
                         : selection_.wide
                         ? project_text<Projection::wide>(
                               text, header, compact.value, selection_.samples)
                         : project_text<Projection::samples>(
                               text, header, compact.value, selection_.samples));
                parse(gt || subset ? compact.value : line,
                      subset ? context.subset.get() : header);
                if (!owned()) {
                    continue;
                }
                if (gt) {
                    ++projected_[worker];
                } else if (subset) {
                    ++context.counts.projected_samples;
                } else if (context.subset &&
                           bcf_subset(context.subset.get(), record.get(),
                                      static_cast<int>(selection_.samples.size()),
                                      selection_.samples.data()) != 0) {
                    fail("Could not subset indexed VCF record samples");
                }
                emit_record(std::move(record));
            }
            if (status < -1) {
                fail(
                    "HTSlib failed while reading indexed VCF shard " +
                    std::to_string(shard.ordinal));
            }
        }
        if (!shard_rows_.empty()) {
            // Each shard has one writer. Read only after all workers join.
            shard_rows_[shard.ordinal] = chunk_ordinal * record_target +
                chunk.records.size() + (context.counts.rejected_positions - rejected);
        }
        chunk.final = true;
        publish_chunk(std::move(chunk));
    }

    SampleAffinity affinity_;
    std::vector<std::size_t> shard_rows_;
    std::mutex recycle_mutex_;
    std::vector<RecordPtr> recycled_;
    TextSelection selection_;
    IndexPtr bcf_index_;
    TbxPtr tbx_index_;
    const BlockFactory* factory_ = nullptr;
    std::vector<WorkerContext> contexts_;
};

struct AdaptiveIndexPolicy {
    bool inspect_sidecars = false;
    bool build_missing = false;
    std::string reason;
};

bool has_selective_region(const SourceOptions& options) {
    return !options.selected_contigs.empty() ||
           options.start_position >= 1 ||
           options.end_position != 0x7fffffff;
}

AdaptiveIndexPolicy choose_index_policy(
    const SourceOptions& options, bool is_bcf, bool fused_text = false) {
    if (options.requested_backend == Backend::indexed_regions) {
        return {
            true, true,
            "forced indexed backend"};
    }
    if (options.requested_backend != Backend::automatic) {
        return {
            false, false,
            options.requested_backend == Backend::stream
                ? "forced stream backend"
                : "non-indexed backend requested"};
    }
    if (!options.parallel_safe) {
        return {
            false, false,
            "adaptive policy: output requires ordered streaming"};
    }
    if (has_selective_region(options)) {
        return {
            true, true,
            "adaptive policy: selective region query favors indexed access"};
    }

    if (is_bcf) {
        if (options.workload == WorkloadProfile::full_recode) {
            return {
                false, false,
                "adaptive policy: BCF full-file recode favors streaming"};
        }
        if (options.total_threads >= 4) {
            return {
                true, false,
                "adaptive policy: BCF full-scan statistics reuse an "
                "existing index from four threads"};
        }
        return {
            false, false,
            "adaptive policy: low-thread BCF full scan favors streaming"};
    }

    if (options.workload == WorkloadProfile::full_recode) {
        if (options.total_threads >= 2) {
            return {
                true, true,
                "adaptive policy: multi-thread BGZF recode favors indexed "
                "access"};
        }
        return {
            false, false,
            "adaptive policy: one-thread BGZF recode avoids index overhead"};
    }
    // A fused reader decodes and computes each shard by itself. With
    // two CPUs it can already use two independent inflaters. The ordered
    // pipeline still needs room for a separate compute stage.
    if (fused_text && options.total_threads >= 2) {
        return {
            true, false,
            "adaptive policy: parallel fused BGZF statistics"};
    }
    if (options.total_threads >= 4) {
        return {
            true, false,
            "adaptive policy: BGZF full-scan statistics reuse an existing "
            "index from four threads"};
    }
    return {
        false, false,
        "adaptive policy: low-thread BGZF full scan favors streaming"};
}

}  // namespace

void RecordDeleter::operator()(bcf1_t* record) const noexcept {
    if (record != nullptr) {
        bcf_destroy(record);
    }
}

std::string read_text_vcf_header(
    htsFile* input, const std::string& path,
    std::span<const std::string> selected) {
    KStringBuffer line;
    std::string header;
    int status = 0;
    while ((status = hts_getline(input, '\n', &line.value)) >= 0) {
        std::string_view text(line.value.s, line.value.l);
        if (!text.empty() && text.back() == '\r') {
            text.remove_suffix(1);
        }
        if (text.empty() || text.front() != '#') {
            fail("VCF data appeared before #CHROM header: " + path);
        }
        const bool columns = text.starts_with("#CHROM\t");
        if (columns && !selected.empty()) {
            // HTSlib's formatted header can add a PASS declaration or
            // move it ahead of the user's FILTER definitions. Keep the
            // original nine fixed columns, then copy the selected names.
            std::size_t offset = 0;
            for (int i = 0; i < 9; ++i) {
                const auto end = text.find('\t', offset);
                if (end == std::string_view::npos) {
                    fail("Missing sample columns in VCF header: " + path);
                }
                offset = end + 1;
            }
            header.append(text.substr(0, offset - 1));
            for (const auto& name : selected) {
                while (true) {
                    if (offset >= text.size()) {
                        fail("Selected sample absent from VCF header: " + path);
                    }
                    const auto end = text.find('\t', offset);
                    const auto field = text.substr(offset, end - offset);
                    offset = end == std::string_view::npos ? text.size() : end + 1;
                    if (field == name) {
                        header.push_back('\t');
                        header.append(field);
                        break;
                    }
                }
            }
        } else {
            header.append(text);
        }
        header.push_back('\n');
        if (columns) {
            return header;
        }
    }
    if (status < -1) {
        fail(
            "HTSlib failed while reading the VCF header: " + path);
    }
    fail("Could not find #CHROM header: " + path);
}

void for_each_position(
    const std::string& path,
    const std::function<void(const std::string&, int)>& visit) {
    if (path.empty()) {
        return;
    }
    HtsFilePtr file(hts_open(path.c_str(), "r"));
    if (!file) {
        fail("Could not open positions file: " + path);
    }
    KStringBuffer buffer;
    auto& line = buffer.value;
    int status = 0;
    while ((status = hts_getline(file.get(), '\n', &line)) >= 0) {
        if (line.l == 0 || line.s[0] == '#') {
            continue;
        }
        std::istringstream fields(std::string(line.s, line.l));
        std::string chromosome;
        int position = 0;
        if (!(fields >> chromosome >> position)) {
            fail("Invalid positions line in " + path);
        }
        visit(chromosome, position);
    }
    if (status < -1) {
        fail("Could not completely read positions file: " + path);
    }
}

AvailableThreads detect_available_threads() {
    if (const char* injected =
            std::getenv("VCFTOOLS_NG_TEST_AVAILABLE_THREADS");
        injected != nullptr && *injected != '\0') {
        char* end = nullptr;
        const unsigned long parsed = std::strtoul(injected, &end, 10);
        if (end != injected && *end == '\0' && parsed > 0 &&
            parsed <= std::numeric_limits<unsigned>::max()) {
            return {
                static_cast<unsigned>(parsed),
                "VCFTOOLS_NG_TEST_AVAILABLE_THREADS"};
        }
    }
    std::vector<AvailableThreads> limits;
    constexpr const char* scheduler_variables[] = {
        "SLURM_CPUS_PER_TASK",
        "PBS_NP",
        "NSLOTS",
        "LSB_DJOB_NUMPROC",
    };
    for (const char* variable : scheduler_variables) {
        const char* value = std::getenv(variable);
        if (value == nullptr || *value == '\0') {
            continue;
        }
        char* end = nullptr;
        const unsigned long parsed = std::strtoul(value, &end, 10);
        if (end != value && *end == '\0' && parsed > 0 &&
            parsed <= std::numeric_limits<unsigned>::max()) {
            limits.push_back({static_cast<unsigned>(parsed), variable});
        }
    }

#if defined(__linux__)
    cpu_set_t affinity;
    CPU_ZERO(&affinity);
    if (sched_getaffinity(
            0, sizeof(affinity), &affinity) == 0) {
        const int count = CPU_COUNT(&affinity);
        if (count > 0) {
            limits.push_back(
                {static_cast<unsigned>(count), "CPU affinity"});
        }
    }

    if (const auto quota_limit = cpu_quota::detect()) {
        limits.push_back({*quota_limit, "cgroup CPU quota"});
    }
#endif

    limits.push_back({
        std::max(1u, std::thread::hardware_concurrency()),
        "hardware_concurrency"});
    return *std::min_element(
        limits.begin(), limits.end(),
        [](const AvailableThreads& left, const AvailableThreads& right) {
            return left.count < right.count;
        });
}

void enforce_cpu_budget(unsigned maximum_cpus, const std::vector<unsigned>& selected) {
#if defined(__linux__)
    maximum_cpus = std::max(1u, maximum_cpus);
    long configured = sysconf(_SC_NPROCESSORS_CONF);
    if (configured < 1) {
        configured = 1;
    }
    const std::size_t capacity = std::max<std::size_t>(
        static_cast<std::size_t>(configured), maximum_cpus);
    const std::size_t bytes = CPU_ALLOC_SIZE(capacity);
    cpu_set_t* const current = CPU_ALLOC(capacity);
    cpu_set_t* const limited = CPU_ALLOC(capacity);
    if (current == nullptr || limited == nullptr) {
        CPU_FREE(current);
        CPU_FREE(limited);
        fail("Could not allocate dynamic CPU affinity sets");
    }
    CPU_ZERO_S(bytes, current);
    CPU_ZERO_S(bytes, limited);
    if (sched_getaffinity(0, bytes, current) != 0) {
        CPU_FREE(current);
        CPU_FREE(limited);
        fail(
            "Could not read CPU affinity for --threads enforcement: " +
            std::string(std::strerror(errno)));
    }
    std::vector<unsigned> allowed;
    for (std::size_t cpu = 0; cpu < capacity; ++cpu) {
        if (CPU_ISSET_S(cpu, bytes, current)) {
            allowed.push_back(static_cast<unsigned>(cpu));
        }
    }
    const char* policy = std::getenv("VCFTOOLS_NG_CPU_PLACEMENT");
    const std::string_view mode = policy ? policy : "auto";
    if (mode != "auto" && mode != "compact" && mode != "balanced") {
        CPU_FREE(current);
        CPU_FREE(limited);
        fail("VCFTOOLS_NG_CPU_PLACEMENT must be auto, compact or balanced");
    }
    const bool balance = mode == "balanced";
    // A short count scan may reserve fewer CPUs than its explicit ceiling.
    if (!selected.empty() && selected.size() <= maximum_cpus &&
        std::includes(allowed.begin(), allowed.end(), selected.begin(), selected.end())) {
        allowed = selected;
    } else if (allowed.size() > maximum_cpus) {
        if (balance) {
            allowed = balanced_cpus(allowed, maximum_cpus);
        } else {
            allowed.resize(maximum_cpus);
        }
    }
    for (unsigned cpu : allowed) {
        CPU_SET_S(cpu, bytes, limited);
    }
    if (!selected.empty()) {
        std::cerr << "CPU allocation: " << cpu_layout::format_list(allowed) << '\n';
    }
    std::cerr << "CPU placement: " << mode << '\n';
    if (allowed.empty() ||
        sched_setaffinity(0, bytes, limited) != 0) {
        const std::string detail = std::strerror(errno);
        CPU_FREE(current);
        CPU_FREE(limited);
        fail("Could not enforce --threads CPU affinity: " + detail);
    }
    CPU_FREE(current);
    CPU_FREE(limited);
#else
    (void)maximum_cpus;
    (void)selected;
#endif
}

Backend parse_backend(const std::string& value) {
    if (value == "auto") {
        return Backend::automatic;
    }
    if (value == "stream") {
        return Backend::stream;
    }
    if (value == "plain") {
        return Backend::plain_ranges;
    }
    if (value == "indexed") {
        return Backend::indexed_regions;
    }
    fail(
        "Unsupported --input-backend: " + value +
        " (use auto, stream, plain, or indexed)");
}

std::string describe_input_format(
    const std::string& path, std::shared_ptr<const CheckedIndex>* early) {
    auto input = open_input(path);
    const htsFormat* format = hts_get_format(input.get());
    if (format == nullptr) {
        fail("Could not inspect input format: " + path);
    }
    const auto label = input_format_label(*format);
    if (early && format->compression == bgzf &&
        (format->format == vcf || format->format == bcf)) {
        const bool csi = path_entry_exists(path + ".csi");
        const bool tbi = path_entry_exists(path + ".tbi");
        if (csi != tbi) {
            CheckedIndex check{path + (csi ? ".csi" : ".tbi"), format->format == bcf, {}, {}};
            if (stat(path.c_str(), &check.input) == 0 &&
                stat(check.path.c_str(), &check.index) == 0 && S_ISREG(check.index.st_mode)) {
                auto header = read_header(input.get(), path);
                if (validate_index_file(path, check.path, check.is_bcf, header.get()).valid) {
                    *early = std::make_shared<CheckedIndex>(std::move(check));
                }
            }
        }
    }
    return label;
}

std::string describe_storage(const std::string& path) {
    const auto rotational = detect_rotational_storage(path);
    if (!rotational.has_value()) {
        return "unknown";
    }
    return *rotational ? "rotational" : "non-rotational";
}

TextAccess prepare_text_access(const SourceOptions& options) {
    auto inspection = open_input(options.path);
    const htsFormat* format_pointer =
        hts_get_format(inspection.get());
    if (format_pointer == nullptr) {
        fail("Could not inspect input format: " + options.path);
    }
    const htsFormat format = *format_pointer;
    HeaderPtr header =
        read_header(inspection.get(), options.path);
    const bool is_bgzf_variant =
        (format.format == vcf || format.format == bcf) &&
        format.compression == bgzf;
    if (!is_bgzf_variant) {
        return {};
    }

    const AdaptiveIndexPolicy policy =
        choose_index_policy(options, format.format == bcf, true);
    const bool split = policy.inspect_sidecars &&
        format.format == vcf && options.requested_backend == Backend::automatic &&
        !has_selective_region(options) && std::filesystem::is_regular_file(options.path);
    auto* fp = split ? hts_get_bgzfp(inspection.get()) : nullptr;
    const std::int64_t data_start = fp ? bgzf_tell(fp) : -1;
    inspection.reset();
    std::cerr
        << "Index policy: "
        << backend_request_label(options.requested_backend) << "\n"
        << "Index workload: " << workload_label(options.workload) << "\n"
        << "Index decision reason: "
        << (split ? "adaptive policy: reuse a coordinate index or split BGZF blocks"
                  : policy.reason) << "; "
        << input_format_label(format) << ", "
        << options.total_threads << " effective threads\n";
    SidecarInspection indexes = initial_sidecars(options, format.format == bcf, header.get());
    log_sidecar_inspection(indexes);
    if (!policy.inspect_sidecars) {
        std::cerr
            << "Decision: preserve existing sidecars; "
               "do not build or use an index\n"
            << "Reason: " << policy.reason << "\n"
            << "Index used: no\n";
        return {};
    }

    for (const auto& diagnostic : indexes.invalid) {
        std::cerr
            << "Index warning: protected sidecar is unusable: "
            << diagnostic << "\n";
    }
    if (!indexes.selected_path.empty()) {
        std::cerr
            << "Decision: use existing index\n"
            << "Reason: " << policy.reason << "\n"
            << "Index used: yes\n";
        return {indexes.selected_path};
    }
    if (indexes.any_present) {
        const std::string message =
            "existing CSI/TBI sidecar is unusable; refusing to "
            "overwrite it: " +
            invalid_sidecar_summary(indexes);
        if (options.requested_backend == Backend::indexed_regions) {
            fail(message);
        }
        std::cerr << "Adaptive-index warning: " << message << "\n";
        std::cerr
            << "Decision: preserve unusable sidecar and use stream\n"
            << "Reason: protected sidecars are never overwritten\n"
            << "Index used: no\n";
        return {};
    }
    // Full scans do not need coordinate lookup. Only a completely absent
    // sidecar qualifies. Never bypass a protected index or a forced backend.
    if (data_start >= 0) {
        std::cerr << "Decision: scan BGZF blocks without a coordinate index\n"
                  << "Index used: no\n";
        return {{}, data_start};
    }
    if (!policy.build_missing ||
        !std::filesystem::is_regular_file(options.path)) {
        std::cerr << "Adaptive index: " << policy.reason
                  << "; no valid index available, using stream\n";
        std::cerr
            << "Decision: do not build an index\n"
            << "Reason: " << policy.reason << "\n"
            << "Index used: no\n";
        return {};
    }

    std::cerr
        << "Decision: build CSI\n"
        << "Reason: " << policy.reason << "; "
        << input_format_label(format) << ", full scan, "
        << options.total_threads << " effective threads\n"
        << "Index build threads: "
        << resources::index_workers(
               options.total_threads, options.active_background_threads, format.format == bcf)
        << " bcftools background (strict process-tree budget "
        << options.total_threads << "; "
        << options.active_background_threads
        << " vcftools-ng background already active)\n";
    const IndexBuildResult build = build_csi_index(
        options, format.format == bcf, header.get());
    std::cerr
        << "Index build time: " << build.seconds << " seconds\n";
    if (!build.success) {
        if (options.requested_backend == Backend::indexed_regions) {
            fail(
                "automatic CSI construction failed: " +
                build.detail);
        }
        std::cerr
            << "Adaptive-index warning: automatic CSI construction "
               "failed: "
            << build.detail << "\n";
        std::cerr << "Index used: no\n";
        return {};
    }
    std::cerr
        << "Index build result: PASS\n"
        << "Index path: " << build.index_path << "\n"
        << "Index type: CSI\n"
        << "Index validation: PASS (" << build.index_path << ")\n"
        << "Index used: yes\n";
    return {build.index_path};
}

std::unique_ptr<OrderedShardSource> make_ordered_source(
    const SourceOptions& options,
    const std::function<TextSelection(bcf_hdr_t*)>& prepare_selection) {
    SourceOptions prepared = options;
    auto inspection = open_input(options.path);
    const htsFormat* format_pointer =
        hts_get_format(inspection.get());
    if (format_pointer == nullptr) {
        fail("Could not inspect input format: " + options.path);
    }
    const htsFormat format = *format_pointer;
    HeaderPtr header =
        read_header(inspection.get(), options.path);
    inspection.reset();

    const bool is_plain_vcf =
        format.format == vcf &&
        format.compression == no_compression;
    const bool is_bgzf_variant =
        (format.format == vcf || format.format == bcf) &&
        format.compression == bgzf;
    const std::optional<bool> rotational =
        detect_rotational_storage(options.path);
    const bool plain_header_has_contigs =
        !is_plain_vcf || header->n[BCF_DT_CTG] > 0;
    const bool automatic_plain_ranges_worthwhile =
        options.parallel_safe && options.total_threads >= 3 &&
        plain_header_has_contigs;
    const AdaptiveIndexPolicy index_policy =
        is_plain_vcf &&
                options.requested_backend == Backend::automatic
            ? AdaptiveIndexPolicy{
                  false, false,
                  !plain_header_has_contigs
                      ? "adaptive policy: Plain VCF without declared "
                        "contigs requires an ordered HTSlib stream"
                  : automatic_plain_ranges_worthwhile
                      ? "adaptive policy: Plain VCF at three or more "
                        "threads favors aligned ranges"
                      : "adaptive policy: low-thread Plain VCF favors "
                        "streaming"}
            : !is_bgzf_variant &&
                      options.requested_backend == Backend::automatic
            ? AdaptiveIndexPolicy{
                  false, false,
                  "adaptive policy: non-BGZF VCF requires streaming"}
            : choose_index_policy(
                  options, format.format == bcf);
    std::cerr
        << "Index policy: "
        << backend_request_label(options.requested_backend) << "\n"
        << "Index workload: " << workload_label(options.workload) << "\n";
    std::string auto_index_failure;
    SidecarInspection indexes;
    if (is_bgzf_variant) {
        indexes = initial_sidecars(options, format.format == bcf, header.get());
        log_sidecar_inspection(indexes);
        if (index_policy.inspect_sidecars) {
            prepared.index_path = indexes.selected_path;
        }
        for (const auto& diagnostic : indexes.invalid) {
            std::cerr
                << "Index warning: protected sidecar is unusable: "
                << diagnostic << "\n";
        }
        if (index_policy.inspect_sidecars &&
            prepared.index_path.empty() &&
            indexes.any_present) {
            auto_index_failure =
                "existing CSI/TBI sidecar is unusable; refusing "
                "to overwrite it: " +
                invalid_sidecar_summary(indexes);
        } else if (
            index_policy.inspect_sidecars &&
            prepared.index_path.empty() &&
            index_policy.build_missing &&
            std::filesystem::is_regular_file(options.path)) {
            std::cerr
                << "Decision: build CSI\n"
                << "Reason: " << index_policy.reason << "; "
                << input_format_label(format) << ", full scan, "
                << options.total_threads << " effective threads\n"
                << "Index build threads: "
                << resources::index_workers(
                       options.total_threads, options.active_background_threads, format.format == bcf)
                << " bcftools background (strict process-tree budget "
                << options.total_threads << "; "
                << options.active_background_threads
                << " vcftools-ng background already active)\n";
            const IndexBuildResult build =
                build_csi_index(
                    options, format.format == bcf,
                    header.get());
            std::cerr
                << "Index build time: " << build.seconds
                << " seconds\n";
            if (build.success) {
                prepared.index_path = build.index_path;
                std::cerr
                    << "Index build result: PASS\n"
                    << "Index path: " << build.index_path << "\n"
                    << "Index type: CSI\n"
                    << "Index validation: PASS ("
                    << build.index_path << ")\n";
            } else {
                auto_index_failure =
                    "automatic CSI construction failed: " +
                    build.detail;
            }
        } else if (!index_policy.inspect_sidecars) {
            std::cerr
                << "Decision: preserve existing sidecars; "
                   "do not build or use an index\n";
        } else if (!prepared.index_path.empty()) {
            std::cerr << "Decision: use existing index\n";
        } else {
            std::cerr << "Decision: do not build an index\n";
        }
        if (!auto_index_failure.empty()) {
            std::cerr
                << "Adaptive-index warning: "
                << auto_index_failure << "\n";
        }
    } else {
        std::cerr
            << "Existing sidecar: none\n"
            << "Index validation: not applicable\n"
            << "Decision: "
            << (is_plain_vcf
                    ? "CSI/TBI is not applicable to Plain VCF"
                    : "do not build an index")
            << "\n";
    }
    std::cerr
        << "Reason: " << index_policy.reason << "; "
        << input_format_label(format) << ", "
        << workload_label(options.workload) << ", "
        << options.total_threads << " effective threads\n";
    const bool is_indexable =
        is_bgzf_variant && !prepared.index_path.empty();
    bool page_cache_prefetched = false;
    if (options.requested_backend == Backend::automatic &&
        options.parallel_safe &&
        rotational.value_or(false) &&
        (is_plain_vcf || is_indexable) &&
        can_prefetch_to_page_cache(
            options.path, options.total_threads)) {
        page_cache_prefetched =
            prefetch_to_page_cache(options.path);
    }

    Backend selected = options.requested_backend;
    if (selected == Backend::automatic) {
        if (automatic_plain_ranges_worthwhile && is_plain_vcf) {
            selected = Backend::plain_ranges;
        } else if (
            index_policy.inspect_sidecars &&
            is_indexable &&
            (!rotational.value_or(false) ||
             page_cache_prefetched)) {
            selected = Backend::indexed_regions;
        } else {
            selected = Backend::stream;
        }
    }
    if (selected == Backend::plain_ranges && !is_plain_vcf) {
        fail("--input-backend plain requires uncompressed VCF input");
    }
    if (selected == Backend::plain_ranges &&
        !plain_header_has_contigs) {
        fail(
            "--input-backend plain requires ##contig declarations for "
            "every chromosome; use --input-backend stream for a VCF "
            "without declared contigs");
    }
    if (selected == Backend::indexed_regions && !is_indexable) {
        if (!auto_index_failure.empty()) {
            fail(auto_index_failure);
        }
        fail(
            "--input-backend indexed requires BGZF VCF/BCF "
            "with a usable TBI/CSI sidecar; adaptive index "
            "construction was unavailable");
    }
    if ((selected == Backend::plain_ranges ||
         selected == Backend::indexed_regions) &&
        !options.parallel_safe) {
        fail(
            "The requested output currently requires the ordered "
            "stream backend");
    }

    if ((selected == Backend::plain_ranges ||
         selected == Backend::indexed_regions) &&
        options.total_threads <= 1) {
        std::cerr
            << "Selected backend: stream\n"
            << "Index used: no\n"
            << "Reason: strict one-thread budget uses the synchronous "
               "ordered stream; a range backend requires a background "
               "input worker\n";
        return std::make_unique<StreamSource>(
            prepared,
            "strict one-thread budget cannot create a range worker");
    }

    if (selected == Backend::plain_ranges) {
        std::cerr
            << "Selected backend: plain-ranges\n"
            << "Index used: no\n";
        ResourcePlan resources =
            plan_resources(
                options.total_threads, true, false, true,
                rotational, page_cache_prefetched);
        return std::make_unique<PlainRangeSource>(
            prepared, std::move(header), resources);
    }
    if (selected == Backend::indexed_regions) {
        ResourcePlan resources =
            plan_resources(
                options.total_threads, true, false,
                format.format == vcf, rotational,
                page_cache_prefetched);
        if (prepared.bcf_site_stats) {
            if (format.format != bcf || options.total_threads < 4 ||
                (rotational.value_or(false) && !page_cache_prefetched) ||
                std::getenv("VCFTOOLS_NG_TEST_INPUT_THREADS") ||
                std::getenv("VCFTOOLS_NG_TEST_COMPUTE_THREADS")) {
                prepared.bcf_site_stats = false;
            } else {
                const auto width = options.jobs && options.requested_backend == Backend::automatic
                    ? options.jobs->physical_readers(options.total_threads)
                    : options.total_threads;
                resources.input_threads = descriptor_limited_input_threads(
                    width - 1);
                resources.compute_threads = 0;
            }
        }
        // Invalid user selectors are not backend initialization failures.
        TextSelection selection;
        if (prepare_selection && format.format == vcf && !options.project_ld_gt) {
            selection = prepare_selection(header.get());
        }
        try {
            auto source = std::make_unique<IndexedRegionSource>(
                prepared, std::move(header), format, resources,
                std::move(selection));
            std::cerr
                << "Selected backend: indexed-regions\n"
                << "Index used: yes\n";
            return source;
        } catch (const std::exception& error) {
            if (options.requested_backend != Backend::automatic) {
                throw;
            }
            std::cerr
                << "Selected backend: stream\n"
                << "Index used: no\n"
                << "Reason: indexed backend initialization failed: "
                << error.what() << "\n";
            return std::make_unique<StreamSource>(
                prepared, error.what());
        }
    }
    std::string stream_reason = auto_index_failure;
    if (stream_reason.empty() &&
        options.requested_backend == Backend::automatic) {
        stream_reason = index_policy.reason;
        if (index_policy.inspect_sidecars && !is_indexable) {
            stream_reason += "; no valid index available";
        } else if (
            index_policy.inspect_sidecars && is_indexable &&
            rotational.value_or(false) &&
            !page_cache_prefetched) {
            stream_reason =
                "adaptive policy: rotational storage favors streaming";
        }
    }
    std::cerr
        << "Selected backend: stream\n"
        << "Index used: no\n";
    return std::make_unique<StreamSource>(
        prepared, std::move(stream_reason));
}

}  // namespace vcftools_ng::input
