#include <htslib/hts.h>
#include <htslib/bgzf.h>
#include <htslib/hfile.h>
#include <htslib/vcf.h>
#include <zlib.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <barrier>
#include <bit>
#include <cerrno>
#include <charconv>
#include <concepts>
#include <cmath>
#include <condition_variable>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <optional>
#include <set>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <unordered_set>
#include <utility>
#include <vector>

#include <unistd.h>
#ifdef VCFTOOLS_NG_LAPACK_SONAME
#include <dlfcn.h>
#endif

#include "automatic_cpu.h"
#include "fast_counts.h"
#include "exact_hwe.h"
#include "input_source.h"
#include "numeric_semantics.h"
#include "ordered_semantics.h"
#include "output_transaction.h"
#include "resource_budget.h"
#include "run_logger.h"
#include "statistics_writer.h"
#include "thread_start.h"
#include "version.h"

namespace {

using vcftools_ng::ExactHweProbabilities;
using vcftools_ng::exact_hwe_probabilities;
using vcftools_ng::exact_hwe_pvalue;

constexpr const char* kVersion = VCFTOOLS_NG_VERSION;
constexpr unsigned kAutomaticThreadCap = 128;

std::string default_bcftools_path() {
    const char* bundled = std::getenv("VCFTOOLS_NG_BCFTOOLS");
    return bundled != nullptr && *bundled != '\0'
               ? std::string(bundled)
               : std::string("bcftools");
}

struct Options {
    std::string input;
    std::string input_format;
    std::string storage;
    std::shared_ptr<const vcftools_ng::input::CheckedIndex> checked_index;
    bool input_bcf = false;
    std::string output_prefix = "out";
    std::string log_file;
    bool no_log_file = false;
    const vcftools_ng::input::AvailableThreads available =
        vcftools_ng::input::detect_available_threads();
    unsigned requested_threads = available.count;
    unsigned threads =
        std::min(kAutomaticThreadCap, requested_threads);
    bool threads_explicit = false;
    std::size_t batch_size = 2048;
    vcftools_ng::input::Backend input_backend =
        vcftools_ng::input::Backend::automatic;
    std::string bcftools_path = default_bcftools_path();

    bool output_freq = false;
    bool output_freq2 = false;
    bool output_counts = false;
    bool output_missing_site = false;
    bool output_site_depth = false;
    bool output_site_mean_depth = false;
    bool corrected_depth_arithmetic = false;
    bool output_individual_depth = false;
    bool output_individual_missingness = false;
    bool output_heterozygosity = false;
    bool output_hardy_weinberg = false;
    bool output_site_quality = false;
    bool output_site_pi = false;
    int pi_window_size = 0;
    int pi_window_step = 0;
    int tajima_window_size = 0;
    std::vector<std::string> fst_population_files;
    int fst_window_size = 0;
    int fst_window_step = 0;
    bool output_genotype_r2 = false;
    int ld_snp_window_size = std::numeric_limits<int>::max();
    int ld_snp_window_min = -1;
    int ld_bp_window_size = std::numeric_limits<int>::max();
    int ld_bp_window_min = -1;
    double min_r2 = -1.0;
    bool output_pca = false;
    bool pca_normalise = true;
    bool default_recode_requested = false;
    bool plain_recode_requested = false;
    bool bgzf_recode_requested = false;
    bool output_recode = false;
    bool output_recode_bcf = false;
    bool output_recode_vcf_gz = false;
    bool recode_info_all = false;
    bool output_stdout = false;
    std::string diff_input;
    bool output_diff_sites_in_files = false;
    bool output_diff_individuals_in_files = false;
    bool output_diff_site_discordance = false;
    bool output_diff_individual_discordance = false;

    std::set<std::string> chromosomes_to_keep;
    std::set<std::string> chromosomes_to_exclude;
    int start_position = -1;
    int end_position = std::numeric_limits<int>::max();
    std::string positions_file;
    std::string exclude_positions_file;
    std::string bed_file;
    bool bed_exclude = false;
    std::set<std::string, std::less<>> site_filters_to_keep;
    std::set<std::string, std::less<>> site_filters_to_remove;
    bool remove_all_filtered_sites = false;
    std::set<std::string, std::less<>> info_flags_to_keep;
    std::set<std::string, std::less<>> info_flags_to_remove;
    std::set<std::string, std::less<>> genotype_filters_to_remove;
    bool remove_all_filtered_genotypes = false;
    std::set<std::string> samples_to_keep;
    std::set<std::string> samples_to_exclude;
    std::vector<std::string> sample_keep_files;
    std::vector<std::string> sample_exclude_files;

    int min_alleles = -1;
    int max_alleles = std::numeric_limits<int>::max();
    bool remove_indels = false;
    bool keep_only_indels = false;
    double min_qual = -1.0;
    double min_gq = -1.0;
    int min_dp = -1;
    int max_dp = std::numeric_limits<int>::max();
    double min_mean_dp = -1.0;
    double max_mean_dp = std::numeric_limits<double>::max();
    double min_call_rate = 0.0;
    int max_missing_count = std::numeric_limits<int>::max();
    double min_maf = -1.0;
    double max_maf = std::numeric_limits<double>::max();
    int min_mac = -1;
    int max_mac = std::numeric_limits<int>::max();
    double min_hwe = -1.0;
    int thin_distance = -1;
    double min_non_ref_af = -1.0;
    double max_non_ref_af = std::numeric_limits<double>::max();
    double min_non_ref_af_any = -1.0;
    double max_non_ref_af_any = std::numeric_limits<double>::max();
    int min_non_ref_ac = -1;
    int max_non_ref_ac = std::numeric_limits<int>::max();
    int min_non_ref_ac_any = -1;
    int max_non_ref_ac_any = std::numeric_limits<int>::max();
};

struct QueryPlan {
    bool frequency_filter_active = false;
    bool genotype_filter_active = false;
    bool mean_depth_filter_active = false;
    bool need_gt = false;
    bool need_dp = false;
    bool need_gq = false;
    bool need_ft = false;
    bool need_chromosome = false;
    bool need_allele_strings = false;
    bool need_quality = false;
    bool need_recode = false;
    bool any_site_stat = false;
    bool fused_recode = false;
    bool fused_eligible = false;
    bool dedicated_vcf_recode = false;
    bool ld_dosage_only = false;
    std::string input_format;
    std::string fallback_reason;

    bool text_vcf() const noexcept {
        return input_format == "Plain VCF" ||
               input_format == "BGZF VCF" ||
               input_format == "gzip-compressed VCF";
    }
};

void inspect_input(Options& options, bool registering = false) {
    const bool overlap = registering &&
        options.input_backend == vcftools_ng::input::Backend::automatic &&
        options.diff_input.empty();
    options.input_format = vcftools_ng::input::describe_input_format(
        options.input, overlap ? &options.checked_index : nullptr);
    options.storage = vcftools_ng::input::describe_storage(options.input);
}

QueryPlan compile_query_plan(const Options& options) {
    QueryPlan plan;
    plan.input_format = options.input_format;
    plan.frequency_filter_active =
        options.min_maf > 0.0 || options.max_maf < 1.0 ||
        options.min_non_ref_af > 0.0 ||
        options.max_non_ref_af < 1.0 ||
        options.min_non_ref_af_any > 0.0 ||
        options.max_non_ref_af_any < 1.0 ||
        options.min_non_ref_ac > 0 ||
        options.max_non_ref_ac != std::numeric_limits<int>::max() ||
        options.min_non_ref_ac_any > 0 ||
        options.max_non_ref_ac_any !=
            std::numeric_limits<int>::max() ||
        options.min_mac > 0 ||
        options.max_mac != std::numeric_limits<int>::max() ||
        options.min_hwe > 0.0 || options.min_call_rate > 0.0 ||
        options.max_missing_count != std::numeric_limits<int>::max();
    plan.genotype_filter_active =
        options.min_gq > 0.0 || options.min_dp > 0 ||
        options.max_dp != std::numeric_limits<int>::max() ||
        options.remove_all_filtered_genotypes ||
        !options.genotype_filters_to_remove.empty();
    plan.mean_depth_filter_active =
        options.min_mean_dp > 0.0 ||
        options.max_mean_dp != std::numeric_limits<double>::max();
    plan.need_recode =
        options.output_recode || options.output_recode_bcf ||
        options.output_recode_vcf_gz;
    plan.need_gt =
        options.output_freq || options.output_freq2 ||
        options.output_counts || options.output_missing_site ||
        options.output_individual_missingness ||
        options.output_heterozygosity ||
        options.output_hardy_weinberg || options.output_site_pi ||
        options.pi_window_size > 0 || options.tajima_window_size > 0 ||
        !options.fst_population_files.empty() ||
        options.output_genotype_r2 || options.output_pca ||
        plan.frequency_filter_active ||
        (plan.need_recode && plan.genotype_filter_active);
    plan.need_dp =
        options.output_site_depth || options.output_site_mean_depth ||
        options.output_individual_depth ||
        plan.mean_depth_filter_active || options.min_dp > 0 ||
        options.max_dp != std::numeric_limits<int>::max();
    plan.need_gq = options.min_gq > 0.0;
    plan.need_ft =
        options.remove_all_filtered_genotypes ||
        !options.genotype_filters_to_remove.empty();
    plan.need_chromosome =
        options.thin_distance > 0 || options.output_freq ||
        options.output_freq2 || options.output_counts ||
        options.output_missing_site || options.output_site_depth ||
        options.output_site_mean_depth || options.output_site_quality ||
        options.output_site_pi || options.pi_window_size > 0 ||
        options.tajima_window_size > 0 ||
        !options.fst_population_files.empty() ||
        options.output_genotype_r2 || options.output_pca ||
        options.output_hardy_weinberg;
    plan.need_allele_strings =
        options.output_freq || options.output_counts;
    plan.need_quality = options.output_site_quality;
    plan.any_site_stat =
        options.output_freq || options.output_freq2 ||
        options.output_counts || options.output_missing_site ||
        options.output_site_depth || options.output_site_mean_depth ||
        options.output_site_quality || options.output_site_pi ||
        options.pi_window_size > 0 || options.tajima_window_size > 0 ||
        !options.fst_population_files.empty();
    plan.fused_recode =
        options.output_recode || options.output_recode_vcf_gz;
    plan.fused_eligible = true;
    const auto reject = [&](std::string reason) {
        if (plan.fused_eligible) {
            plan.fused_eligible = false;
            plan.fallback_reason = std::move(reason);
        }
    };

    if (!plan.text_vcf()) {
        reject("the fused parser supports text VCF input; detected " +
               plan.input_format);
    }
    if (!plan.any_site_stat && !plan.fused_recode) {
        reject("no fused site-statistics or VCF recode output was requested");
    }
    if (options.recode_info_all && !plan.fused_recode) {
        reject("--recode-INFO-all requires a VCF recode output");
    }
    const bool supported_outputs =
        !options.output_individual_depth &&
        !options.output_individual_missingness &&
        !options.output_heterozygosity &&
        !options.output_hardy_weinberg &&
        !options.output_genotype_r2 &&
        options.ld_snp_window_size ==
            std::numeric_limits<int>::max() &&
        options.ld_snp_window_min == -1 &&
        options.ld_bp_window_size ==
            std::numeric_limits<int>::max() &&
        options.ld_bp_window_min == -1 &&
        options.min_r2 == -1.0 &&
        !options.output_pca &&
        !options.output_recode_bcf &&
        options.diff_input.empty() &&
        !options.output_diff_sites_in_files &&
        !options.output_diff_individuals_in_files &&
        !options.output_diff_site_discordance &&
        !options.output_diff_individual_discordance;
    // Site selection and thinning still run in their usual stages. No
    // sample reductions or genotype filters may observe a projected row.
    const auto* generic_ld = std::getenv("VCFTOOLS_NG_TEST_LD_INPUT_GENERIC");
    plan.ld_dosage_only =
        options.output_genotype_r2 && !options.output_pca &&
        !plan.any_site_stat && !plan.need_recode &&
        !options.output_individual_depth &&
        !options.output_individual_missingness &&
        !options.output_heterozygosity && !options.output_hardy_weinberg &&
        !plan.frequency_filter_active && !plan.genotype_filter_active &&
        !plan.mean_depth_filter_active &&
        options.min_alleles == 2 && options.max_alleles == 2 &&
        !(generic_ld && std::strcmp(generic_ld, "1") == 0);
    plan.dedicated_vcf_recode = supported_outputs && !plan.any_site_stat &&
        ((options.output_recode && !options.output_recode_vcf_gz &&
          plan.genotype_filter_active) ||
         (plan.input_format == "BCF" && options.output_recode_vcf_gz &&
          !options.output_recode && options.input_backend == vcftools_ng::input::Backend::automatic &&
          options.chromosomes_to_keep.empty() && options.chromosomes_to_exclude.empty() &&
          options.start_position == -1 && options.end_position == std::numeric_limits<int>::max()));
    if (!supported_outputs) {
        reject("one or more requested analyses require the general "
               "compatibility pipeline");
    }
    const bool sample_selection_active =
        !options.samples_to_keep.empty() ||
        !options.samples_to_exclude.empty() ||
        !options.sample_keep_files.empty() ||
        !options.sample_exclude_files.empty();
    // A whole-contig selection can restrict the tabix planning pass.
    // Keep intersections with sample and position lists on the generic path.
    const bool indexed_chromosomes =
        plan.input_format == "BGZF VCF" && options.threads >= 4 &&
        !plan.need_recode && !sample_selection_active &&
        options.positions_file.empty() && options.exclude_positions_file.empty() &&
        !options.output_site_quality && !options.output_site_pi &&
        !plan.genotype_filter_active && !plan.frequency_filter_active &&
        !plan.mean_depth_filter_active;
    const bool supported_selection =
        (options.chromosomes_to_keep.empty() || indexed_chromosomes) &&
        options.chromosomes_to_exclude.empty() &&
        options.start_position == -1 &&
        options.end_position == std::numeric_limits<int>::max() &&
        options.bed_file.empty() &&
        (!plan.fused_recode ||
         (!sample_selection_active &&
          options.positions_file.empty() &&
          options.exclude_positions_file.empty()) ||
         plan.input_format == "Plain VCF");
    if (!supported_selection) {
        reject("the requested region, BED, position, or sample selection is "
               "not supported by this fused input backend");
    }
    if (options.thin_distance != -1) {
        reject("--thin requires ordered cross-record state in the general "
               "compatibility pipeline");
    }
    const bool backend_allows_fused_stream =
        options.input_backend ==
            vcftools_ng::input::Backend::automatic ||
        (options.threads <= 2 &&
         options.input_backend ==
             vcftools_ng::input::Backend::stream);
    if (!backend_allows_fused_stream) {
        reject("the explicitly selected input backend is incompatible with "
               "the fused text kernel at this thread count");
    }
    const bool advanced_backend_supported =
        (options.pi_window_size == 0 &&
         options.tajima_window_size == 0 &&
         options.fst_population_files.empty()) ||
        plan.input_format == "Plain VCF";
    if (!advanced_backend_supported) {
        reject("window pi, Tajima's D, and FST currently require the fused "
               "Plain VCF backend");
    }
    if (plan.fused_eligible) {
        plan.fallback_reason.clear();
    }
    return plan;
}

std::string join_execution_components(
    const std::vector<std::string>& components) {
    std::ostringstream joined;
    for (std::size_t index = 0; index < components.size(); ++index) {
        if (index != 0) {
            joined << ',';
        }
        joined << components[index];
    }
    return joined.str();
}

std::string execution_components(const Options& options) {
    std::vector<std::string> components;
    if (options.output_freq || options.output_freq2 ||
        options.output_counts || options.output_missing_site ||
        options.output_site_depth || options.output_site_mean_depth ||
        options.output_site_quality) {
        components.emplace_back("site-statistics");
    }
    if (options.output_individual_depth ||
        options.output_individual_missingness ||
        options.output_heterozygosity) {
        components.emplace_back("individual-reduction");
    }
    if (options.output_hardy_weinberg) {
        components.emplace_back("hardy-weinberg");
    }
    if (options.output_site_pi) {
        components.emplace_back("site-pi");
    }
    if (options.pi_window_size > 0) {
        components.emplace_back("window-pi");
    }
    if (options.tajima_window_size > 0) {
        components.emplace_back("tajima-d");
    }
    if (!options.fst_population_files.empty()) {
        components.emplace_back(
            options.fst_window_size > 0 ? "window-fst" : "site-fst");
    }
    if (options.output_genotype_r2) {
        components.emplace_back("ld");
    }
    if (options.output_pca) {
        components.emplace_back("pca");
    }
    if (options.output_recode || options.output_recode_vcf_gz) {
        components.emplace_back("vcf-recode");
    }
    if (options.output_recode_bcf) {
        components.emplace_back("bcf-recode");
    }
    if (!options.diff_input.empty()) {
        components.emplace_back("two-file-diff");
    }
    if (components.empty()) {
        components.emplace_back("filter-only");
    }
    return join_execution_components(components);
}

std::string fused_text_parser_policy() {
    const char* raw = std::getenv("VCFTOOLS_NG_TEST_PARSER");
    if (raw == nullptr || *raw == '\0' ||
        std::string_view(raw) == "auto") {
        return "adaptive specialized with generic fallback";
    }
    if (std::string_view(raw) == "generic") {
        return "generic forced by test override";
    }
    if (std::string_view(raw) == "specialized") {
        return "specialized preferred by test override";
    }
    return "invalid test override (will be rejected)";
}

std::string query_decode_fields(const QueryPlan& plan) {
    std::vector<std::string> fields;
    if (plan.need_gt) {
        fields.emplace_back("GT");
    }
    if (plan.need_dp) {
        fields.emplace_back("DP");
    }
    if (plan.need_gq) {
        fields.emplace_back("GQ");
    }
    if (plan.need_ft) {
        fields.emplace_back("FT");
    }
    return fields.empty() ? "none" : join_execution_components(fields);
}

void log_stage_time(
    const std::string& stage,
    std::chrono::steady_clock::time_point start) {
    const double seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
    std::ostringstream formatted;
    formatted << std::fixed << std::setprecision(3) << seconds;
    std::cerr << "Stage time [" << stage << "]: "
              << formatted.str() << " seconds\n";
}

[[noreturn]] void fail(const std::string& message) {
    throw std::runtime_error(message);
}

std::optional<std::uint64_t> test_fail_after(
    const char* variable) {
    const char* text = std::getenv(variable);
    if (text == nullptr || *text == '\0' || std::strcmp(text, "0") == 0) {
        return std::nullopt;
    }
    char* end = nullptr;
    errno = 0;
    const unsigned long long parsed = std::strtoull(text, &end, 10);
    if (errno != 0 || end == text || *end != '\0' || parsed == 0) {
        fail(std::string("Invalid test fault-injection value: ") + variable);
    }
    return static_cast<std::uint64_t>(parsed);
}

bool input_is_bcf(const std::string& path);

std::string require_value(int argc, char** argv, int& i) {
    if (i + 1 >= argc) {
        fail("Missing value for " + std::string(argv[i]));
    }
    return argv[++i];
}

bool preliminary_option_takes_value(
    const std::string& option) {
    static const std::unordered_set<std::string> options_with_values{
        "--vcf", "--gzvcf", "--bcf", "--input",
        "--out", "--log-file", "--threads", "-t",
        "--batch-size", "--compat", "--input-backend", "--bcftools",
        "--window-pi", "--window-pi-step", "--TajimaD",
        "--weir-fst-pop", "--fst-window-size", "--fst-window-step",
        "--ld-window", "--ld-window-min", "--ld-window-bp",
        "--ld-window-bp-min", "--min-r2",
        "--diff", "--gzdiff", "--diff-bcf",
        "--chr", "--not-chr", "--from-bp", "--to-bp",
        "--positions", "--exclude-positions", "--bed", "--exclude-bed",
        "--indv", "--remove-indv", "--keep", "--remove",
        "--min-alleles", "--max-alleles", "--minQ", "--minGQ",
        "--minDP", "--maxDP", "--min-meanDP", "--max-meanDP",
        "--max-missing", "--max-missing-count", "--maf", "--max-maf",
        "--mac", "--max-mac", "--hwe", "--thin",
        "--non-ref-af", "--max-non-ref-af",
        "--non-ref-af-any", "--max-non-ref-af-any",
        "--non-ref-ac", "--max-non-ref-ac",
        "--non-ref-ac-any", "--max-non-ref-ac-any",
        "--keep-filtered", "--remove-filtered",
        "--keep-INFO", "--remove-INFO", "--remove-filtered-geno",
    };
    return options_with_values.contains(option);
}

bool is_help_or_version_request(int argc, char** argv) {
    for (int index = 1; index < argc; ++index) {
        const std::string argument = argv[index];
        if (argument == "-h" || argument == "--help" ||
            argument == "--version") {
            return true;
        }
        if (preliminary_option_takes_value(argument) &&
            index + 1 < argc) {
            ++index;
        }
    }
    return false;
}

bool paths_refer_to_same_destination(
    const std::string& first, const std::string& second) {
    std::error_code first_error;
    std::error_code second_error;
    const auto first_absolute =
        std::filesystem::absolute(first, first_error)
            .lexically_normal();
    const auto second_absolute =
        std::filesystem::absolute(second, second_error)
            .lexically_normal();
    if (!first_error && !second_error &&
        first_absolute == second_absolute) {
        return true;
    }

    std::error_code equivalent_error;
    if (std::filesystem::exists(first) &&
        std::filesystem::exists(second) &&
        std::filesystem::equivalent(
            first, second, equivalent_error) &&
        !equivalent_error) {
        return true;
    }

    first_error.clear();
    second_error.clear();
    const auto first_canonical =
        std::filesystem::weakly_canonical(first, first_error);
    const auto second_canonical =
        std::filesystem::weakly_canonical(second, second_error);
    return !first_error && !second_error &&
           first_canonical == second_canonical;
}

std::optional<std::string> preliminary_log_path(
    int argc, char** argv) {
    std::string output_prefix = "out";
    std::string explicit_log;
    bool disabled = false;
    bool output_stdout = false;
    std::vector<std::string> protected_inputs;
    std::unordered_set<std::string> requested_options;
    static const std::unordered_set<std::string> file_inputs{
        "--vcf", "--gzvcf", "--bcf", "--input",
        "--diff", "--gzdiff", "--diff-bcf",
        "--positions", "--exclude-positions",
        "--bed", "--exclude-bed", "--keep", "--remove",
        "--weir-fst-pop", "--bcftools",
    };
    for (int index = 1; index < argc; ++index) {
        const std::string argument = argv[index];
        requested_options.insert(argument);
        if (argument == "--out" && index + 1 < argc) {
            output_prefix = argv[++index];
        } else if (
            argument == "--log-file" && index + 1 < argc) {
            explicit_log = argv[++index];
        } else if (argument == "--no-log-file") {
            disabled = true;
        } else if (argument == "--stdout") {
            output_stdout = true;
        } else if (
            file_inputs.contains(argument) &&
            index + 1 < argc) {
            protected_inputs.emplace_back(argv[++index]);
        } else if (
            preliminary_option_takes_value(argument) &&
            index + 1 < argc) {
            ++index;
        }
    }
    if (disabled) {
        return std::nullopt;
    }
    const std::string log_path =
        explicit_log.empty()
            ? output_prefix + ".log"
            : explicit_log;
    for (const auto& input : protected_inputs) {
        if (paths_refer_to_same_destination(log_path, input)) {
            throw std::runtime_error(
                "Log file must not overwrite an input file: " +
                log_path);
        }
    }

    const auto output_requested =
        [&](const std::string& option) {
            return requested_options.contains(option);
        };
    std::vector<std::string> output_suffixes;
    const auto add_suffix =
        [&](bool enabled, const std::string& suffix) {
            if (enabled) {
                output_suffixes.push_back(suffix);
            }
        };
    add_suffix(
        output_requested("--freq") ||
            output_requested("--freq2"),
        ".frq");
    add_suffix(output_requested("--counts"), ".frq.count");
    add_suffix(output_requested("--missing-site"), ".lmiss");
    add_suffix(output_requested("--site-depth"), ".ldepth");
    add_suffix(
        output_requested("--site-mean-depth"),
        ".ldepth.mean");
    add_suffix(output_requested("--depth"), ".idepth");
    add_suffix(output_requested("--missing-indv"), ".imiss");
    add_suffix(output_requested("--het"), ".het");
    add_suffix(output_requested("--hardy"), ".hwe");
    add_suffix(output_requested("--site-quality"), ".lqual");
    add_suffix(output_requested("--site-pi"), ".sites.pi");
    add_suffix(output_requested("--window-pi"), ".windowed.pi");
    add_suffix(output_requested("--TajimaD"), ".Tajima.D");
    add_suffix(
        output_requested("--weir-fst-pop"),
        output_requested("--fst-window-size")
            ? ".windowed.weir.fst"
            : ".weir.fst");
    add_suffix(output_requested("--geno-r2"), ".geno.ld");
    add_suffix(
        output_requested("--pca") ||
            output_requested("--pca-no-norm"),
        ".pca");
    add_suffix(
        output_requested("--recode-vcf") && !output_stdout,
        ".recode.vcf");
    add_suffix(
        (output_requested("--recode") && !output_stdout) ||
            output_requested("--recode-vcf-gz"),
        ".recode.vcf.gz");
    add_suffix(output_requested("--recode-bcf"), ".recode.bcf");
    add_suffix(
        output_requested("--diff-site"),
        ".diff.sites_in_files");
    add_suffix(
        output_requested("--diff-indv"),
        ".diff.indv_in_files");
    add_suffix(
        output_requested("--diff-site-discordance"),
        ".diff.sites");
    add_suffix(
        output_requested("--diff-indv-discordance"),
        ".diff.indv");
    for (const auto& suffix : output_suffixes) {
        const std::string output_path = output_prefix + suffix;
        if (paths_refer_to_same_destination(
                log_path, output_path)) {
            throw std::runtime_error(
                "Log file conflicts with output file: " +
                output_path);
        }
    }
    return log_path;
}

unsigned parse_unsigned(const std::string& value, const std::string& option) {
    std::size_t used = 0;
    const unsigned long parsed = std::stoul(value, &used);
    if (used != value.size() || parsed == 0 ||
        parsed > std::numeric_limits<unsigned>::max()) {
        fail("Invalid value for " + option + ": " + value);
    }
    return static_cast<unsigned>(parsed);
}

int parse_int(const std::string& value, const std::string& option) {
    std::size_t used = 0;
    const long parsed = std::stol(value, &used);
    if (used != value.size() || parsed < std::numeric_limits<int>::min() ||
        parsed > std::numeric_limits<int>::max()) {
        fail("Invalid value for " + option + ": " + value);
    }
    return static_cast<int>(parsed);
}

double parse_double(const std::string& value, const std::string& option) {
    std::size_t used = 0;
    double parsed = 0.0;
    try {
        parsed = std::stod(value, &used);
    } catch (const std::exception&) {
        fail("Invalid finite value for " + option + ": " + value);
    }
    if (used != value.size() || !std::isfinite(parsed)) {
        fail("Invalid finite value for " + option + ": " + value);
    }
    return parsed;
}

bool help_color_enabled() {
    if (std::getenv("NO_COLOR") != nullptr) {
        return false;
    }
    const char* force = std::getenv("CLICOLOR_FORCE");
    if (force != nullptr && std::strcmp(force, "0") != 0) {
        return true;
    }
    const char* term = std::getenv("TERM");
    if (term != nullptr && std::strcmp(term, "dumb") == 0) {
        return false;
    }
    return isatty(STDOUT_FILENO) == 1;
}

void emit_help(const std::string& plain) {
    if (!help_color_enabled()) {
        std::cout << plain;
        return;
    }

    constexpr const char* reset = "\033[0m";
    constexpr const char* title = "\033[1;36m";
    constexpr const char* heading = "\033[1;34m";
    constexpr const char* usage = "\033[1;33m";
    constexpr const char* option = "\033[32m";
    constexpr const char* example = "\033[36m";
    constexpr const char* warning = "\033[33m";
    constexpr const char* link = "\033[4;36m";

    std::istringstream input(plain);
    std::string line;
    bool first_line = true;
    while (std::getline(input, line)) {
        if (first_line) {
            std::cout << title << line << reset;
            first_line = false;
        } else if (
            !line.empty() && line.front() != ' ' &&
            line.back() == ':') {
            std::cout << heading << line << reset;
        } else if (line.rfind("Usage:", 0) == 0) {
            std::cout << usage << "Usage:" << reset
                      << line.substr(6);
        } else if (
            line.rfind("    vcftools-ng", 0) == 0 ||
            line.rfind("      --", 0) == 0 ||
            line.rfind("    bcftools ", 0) == 0) {
            std::cout << example << line << reset;
        } else if (line.rfind("  * ", 0) == 0) {
            std::cout << warning << line << reset;
        } else if (line.rfind("  http", 0) == 0) {
            std::cout << link << line << reset;
        } else if (line.rfind("  -", 0) == 0) {
            const std::size_t description = line.find("  ", 2);
            if (description != std::string::npos &&
                description <= 32) {
                std::cout
                    << line.substr(0, 2)
                    << option
                    << line.substr(2, description - 2)
                    << reset
                    << line.substr(description);
            } else {
                std::cout << line;
            }
        } else {
            std::cout << line;
        }
        std::cout << '\n';
    }
}

void print_help() {
    std::ostringstream help;
    help << "vcftools-ng " << kVersion << R"HELP(

High-performance, byte-compatible successor to VCFtools 0.1.17.
Adaptive VCF/BGZF/BCF input, shared statistics, exact recode, and filtering.

Usage: vcftools-ng INPUT [FILTERS] OUTPUT [OPTIONS]

Choose exactly one input and at least one output. Most single-file outputs can
be combined and are produced in one scan.

QUICK EXAMPLES:

  Filter and write an Original-compatible BGZF-compressed VCF:
    vcftools-ng --gzvcf input.vcf.gz --threads 16 \
      --min-alleles 2 --max-alleles 2 --minQ 30 --minGQ 10 \
      --min-meanDP 7 --max-missing 0.9 --maf 0.1 \
      --recode --recode-INFO-all --out filtered
    Output: filtered.recode.vcf.gz

  Filter and write BGZF VCF directly (vcftools-ng extension):
    vcftools-ng --gzvcf input.vcf.gz --threads 16 \
      --minQ 30 --max-missing 0.9 --maf 0.1 \
      --recode-vcf-gz --recode-INFO-all --out filtered
    Output: filtered.recode.vcf.gz

  Generate several compatible statistics in one scan:
    vcftools-ng --bcf input.bcf --threads 16 \
      --freq --counts --missing-site --site-mean-depth --out stats

  Query one region and count alleles:
    vcftools-ng --gzvcf input.vcf.gz --chr chr1 \
      --from-bp 1 --to-bp 1000000 --counts --out chr1

GENERAL OPTIONS:
  -h, --help                   Print this help and exit
  --version                    Print the vcftools-ng version and exit
  --out PREFIX                 Prefix for output files (default: out)
  --log-file FILE             Write the run log to FILE instead of PREFIX.log
                               (vcftools-ng extension)
  --no-log-file               Disable the log file; keep terminal diagnostics
                               (vcftools-ng extension)
  -t, --threads N              Strict shared CPU budget for all stages
                               (default: automatic within detected limits)
  --batch-size N               Records per pipeline batch (default: 2048)
  --compat exact               Exact VCFtools 0.1.17 compatibility mode
                               (default and currently the only mode)
  --input-backend MODE         auto|stream|plain|indexed (default: auto)
                               Advanced diagnostic/performance override
  --bcftools FILE              bcftools executable for profitable CSI builds
                               (default: bundled private copy, else PATH)

THREAD BUDGET:
  N is the maximum CPU concurrency for the complete process tree. On Linux,
  vcftools-ng restricts itself and automatic bcftools children to N CPUs.
  I/O and ordered-queue workers may overlap while blocked, but cannot execute
  on more than N cores. HTSlib decode, filtering/statistics, BGZF or BCF output,
  serialization, and coordination share this CPU budget. Automatic mode intersects
  scheduler, affinity, cgroup, and hardware limits. The usual automatic cap
  is 128. A single large BGZF --counts run on fast storage may use
  complete SMT pairs on Linux, up to 192 logical CPUs.
  On Linux, concurrent runs by the same user with the same inherited CPU
  set and allocation prefer separate physical cores and local NUMA nodes.
  Default jobs share the available budget. Parallel statistics can adapt at
  shard boundaries. No extra launcher or memory binding is required.
  Explicit N is not capped at 128 but is reduced to the effective allocation.
  Concurrent runs can change placement without reducing explicit budgets.
  An ordered writer can saturate before N readers are needed.
  Allocation grows conservatively on large hosts; useful scaling still
  depends on the input format, workload, and storage.

RUN LOGGING:
  Normal runs overwrite PREFIX.log by default. The terminal and file receive
  the same diagnostics. The log records command/environment metadata, input
  and output details, filters, adaptive index decisions, thread allocation,
  execution kernel/components, high-level stage times, sample/site counts,
  wall/CPU/RSS usage, warnings, errors, and exit status.
  --log-file changes the path. --no-log-file disables only the file.
  VCF written by --recode --stdout remains isolated on stdout.

INPUT OPTIONS (choose one):
  --vcf FILE                   Uncompressed VCF input
  --gzvcf FILE                 BGZF/gzip-compressed VCF input
  --bcf FILE                   BCF input
  --input FILE                 Auto-detect VCF, BGZF VCF, gzip VCF, or BCF
                               (vcftools-ng extension)

SITE STATISTICS OUTPUT:
  --freq                       Allele frequencies with allele labels (.frq)
  --freq2                      Frequencies in VCF allele order (.frq)
  --counts                     Allele counts (.frq.count)
  --missing-site               Per-site missingness (.lmiss)
  --site-depth                 Per-site total-depth statistics (.ldepth)
  --site-mean-depth            Per-site mean depth (.ldepth.mean)
  --corrected-depth-arithmetic Use checked 64-bit sums for the two site-depth
                               outputs instead of Original's 32-bit wrapping
                               (explicit vcftools-ng non-exact extension)
  --site-quality               Per-site QUAL value (.lqual)
  --hardy                      Per-site Hardy-Weinberg statistics (.hwe)

INDIVIDUAL STATISTICS OUTPUT:
  --depth                      Mean depth per individual (.idepth)
  --missing-indv               Missingness per individual (.imiss)
  --het                        Heterozygosity/inbreeding per individual (.het)

DIVERSITY AND POPULATION STATISTICS:
  --site-pi                    Nucleotide diversity per site (.sites.pi)
  --window-pi N                Nucleotide diversity in N-bp windows
                               (.windowed.pi)
  --window-pi-step N           Step size for --window-pi
  --TajimaD N                  Tajima's D in N-bp windows (.Tajima.D)
  --weir-fst-pop FILE          Population sample file for Weir-Cockerham FST;
                               repeat once per population
  --fst-window-size N          FST window size in bp (.windowed.weir.fst)
  --fst-window-step N          Step size for windowed FST

LD AND PCA OUTPUT:
  --geno-r2                    Genotype-correlation LD for biallelic sites
                               (.geno.ld)
  --ld-window N                Maximum SNP count in an LD window
  --ld-window-min N            Minimum SNP separation for LD pairs
  --ld-window-bp N             Maximum physical LD distance in bp
  --ld-window-bp-min N         Minimum physical LD distance in bp
  --min-r2 FLOAT               Report LD pairs with r2 >= FLOAT
  --pca                        Normalized-genotype PCA (.pca)
  --pca-no-norm                PCA without genotype normalization (.pca)

RECODE AND FORMAT OUTPUT:
  --recode                     Write deterministic BGZF VCF (.vcf.gz)
  --recode-vcf-gz              Explicit alias for BGZF VCF output
                               (PREFIX.recode.vcf.gz; vcftools-ng extension)
  --recode-vcf                 Write an uncompressed VCF
                               (PREFIX.recode.vcf; vcftools-ng extension)
  --recode-bcf                 Write BCF (PREFIX.recode.bcf)
  --recode-INFO-all            Retain all INFO fields in recoded output
  --stdout                     Send --recode/--recode-vcf as plain VCF stdout

  --recode-vcf and --recode-vcf-gz may be combined to write both files in one
  scan. --recode --stdout remains plain VCF for compatibility. vcftools-ng
  does not create an index for new output; run:
    bcftools index --tbi --threads N PREFIX.recode.vcf.gz

TWO-FILE COMPARISON:
  --diff FILE                  Compare with a second uncompressed VCF
  --gzdiff FILE                Compare with a second compressed VCF
  --diff-bcf FILE              Compare with a second BCF
  --diff-site                  Report site membership differences
  --diff-indv                  Report individual membership differences
  --diff-site-discordance      Report per-site genotype discordance
  --diff-indv-discordance      Report per-individual genotype discordance

CHROMOSOME, POSITION, AND BED FILTERS:
  --chr CHROM                  Keep CHROM; may be repeated
  --not-chr CHROM              Exclude CHROM; may be repeated
  --from-bp POS                Keep positions >= POS; requires exactly one --chr
  --to-bp POS                  Keep positions <= POS; requires exactly one --chr
  --positions FILE             Keep sites listed as CHROM and POS
  --exclude-positions FILE     Exclude sites listed as CHROM and POS
  --bed FILE                   Keep sites overlapping BED intervals
  --exclude-bed FILE           Exclude sites overlapping BED intervals
  --thin N                     Keep sites at least N bp apart

SAMPLE FILTERS:
  --indv SAMPLE                Keep one sample; may be repeated
  --remove-indv SAMPLE         Exclude one sample; may be repeated
  --keep FILE                  Keep samples listed in FILE; may be repeated
  --remove FILE                Exclude samples listed in FILE; may be repeated

ALLELE, QUALITY, DEPTH, AND MISSINGNESS FILTERS:
  --min-alleles N              Keep sites with at least N alleles
  --max-alleles N              Keep sites with at most N alleles
  --remove-indels              Exclude indels
  --keep-only-indels           Keep indels and exclude other variants
  --minQ FLOAT                 Keep sites with QUAL >= FLOAT
  --minGQ FLOAT                Mask genotypes with GQ < FLOAT
  --minDP N                    Mask genotypes with depth < N
  --maxDP N                    Mask genotypes with depth > N
  --min-meanDP FLOAT           Keep sites with mean depth >= FLOAT
  --max-meanDP FLOAT           Keep sites with mean depth <= FLOAT
  --max-missing FLOAT          Keep sites with call rate >= FLOAT
  --max-missing-count N        Keep sites with at most N missing genotypes

FREQUENCY, COUNT, AND HWE FILTERS:
  --maf FLOAT                  Keep sites with MAF >= FLOAT
  --max-maf FLOAT              Keep sites with MAF <= FLOAT
  --mac N                      Keep sites with minor-allele count >= N
  --max-mac N                  Keep sites with minor-allele count <= N
  --hwe FLOAT                  Keep biallelic sites with HWE p >= FLOAT
  --non-ref-af FLOAT           Minimum total non-reference allele frequency
  --max-non-ref-af FLOAT       Maximum total non-reference allele frequency
  --non-ref-af-any FLOAT       Minimum frequency of any non-reference allele
  --max-non-ref-af-any FLOAT   Maximum frequency of every non-reference allele
  --non-ref-ac N               Minimum total non-reference allele count
  --max-non-ref-ac N           Maximum total non-reference allele count
  --non-ref-ac-any N           Minimum count of any non-reference allele
  --max-non-ref-ac-any N       Maximum count of every non-reference allele

VCF FILTER, INFO, AND GENOTYPE FILTERS:
  --keep-filtered FLAG         Keep sites carrying FILTER FLAG; may be repeated
  --remove-filtered FLAG       Exclude sites carrying FILTER FLAG; repeatable
  --remove-filtered-all        Exclude every site whose FILTER is not PASS
  --keep-INFO FLAG             Keep sites carrying INFO flag FLAG; repeatable
  --remove-INFO FLAG           Exclude sites carrying INFO flag FLAG; repeatable
  --remove-filtered-geno FLAG  Mask genotypes carrying FORMAT/FT FLAG
  --remove-filtered-geno-all   Mask every genotype with non-PASS FORMAT/FT

ADAPTIVE INPUT AND INDEX POLICY (default --input-backend auto):
  Plain VCF       Stream at 1-2 threads; aligned byte ranges at 3+ threads.
                  Plain VCF cannot use CSI/TBI.
  BGZF recode     Stream at 1 thread; reuse/build TBI/CSI at 2+ threads.
  BCF recode      Stream for full-file recode even when CSI exists.
  Region query    Reuse/build a valid index for selective BGZF/BCF access.
  Full-scan stats Reuse an existing index from 4 threads; do not build a
                  one-use index.

  Existing .tbi/.csi sidecars are validated independently and never
  overwritten. If a protected sidecar is stale or invalid, automatic mode
  warns and falls back instead of replacing it.

IMPORTANT COMBINATION RULES:
  * --freq and --freq2 write the same artifact and cannot be combined.
  * Diff outputs cannot be combined with single-file outputs.
  * --chr and --not-chr cannot be used together.
  * --bed and --exclude-bed cannot be used together.
  * --remove-indels and --keep-only-indels cannot be used together.
  * Exact BCF recode rejects genotype masking where Original output is corrupt.
  * At least one output option is required.

COMPATIBILITY:
  VCFtools 0.1.17 is the exact-output oracle. Parameters described as
  compatible have real-data complete-file comparison gates. vcftools-ng-only
  extensions include --input, --threads, --input-backend, and
  --recode-vcf-gz, --recode-vcf, --log-file, and --no-log-file. The project
  does not yet implement every VCFtools option.

TERMINAL COLORS:
  Colors are enabled automatically on an interactive terminal.
  Set NO_COLOR=1 to disable or CLICOLOR_FORCE=1 to force colored help.

Documentation:
  https://github.com/VensinMa/vcftools-ng
  https://github.com/VensinMa/vcftools-ng/blob/master/docs/parameter-compatibility.md
)HELP";
    emit_help(help.str());
}

Options parse_options(int argc, char** argv) {
    Options options;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--help" || arg == "-h") {
            print_help();
            std::exit(0);
        } else if (arg == "--version") {
            std::cout << "vcftools-ng " << kVersion << '\n';
            std::exit(0);
        } else if (arg == "--vcf" || arg == "--gzvcf" || arg == "--bcf" ||
                   arg == "--input") {
            if (!options.input.empty()) {
                fail("Only one input file may be specified");
            }
            options.input = require_value(argc, argv, i);
            options.input_bcf = arg == "--bcf";
        } else if (arg == "--out") {
            options.output_prefix = require_value(argc, argv, i);
        } else if (arg == "--log-file") {
            options.log_file = require_value(argc, argv, i);
        } else if (arg == "--no-log-file") {
            options.no_log_file = true;
        } else if (arg == "--threads" || arg == "-t") {
            options.requested_threads =
                parse_unsigned(require_value(argc, argv, i), arg);
            options.threads = options.requested_threads;
            options.threads_explicit = true;
        } else if (arg == "--batch-size") {
            options.batch_size =
                parse_unsigned(require_value(argc, argv, i), arg);
        } else if (arg == "--compat") {
            const auto mode = require_value(argc, argv, i);
            if (mode != "exact") {
                fail("Only --compat exact is implemented");
            }
        } else if (arg == "--input-backend") {
            options.input_backend =
                vcftools_ng::input::parse_backend(
                    require_value(argc, argv, i));
        } else if (arg == "--bcftools") {
            options.bcftools_path =
                require_value(argc, argv, i);
        } else if (arg == "--freq") {
            options.output_freq = true;
        } else if (arg == "--freq2") {
            options.output_freq2 = true;
        } else if (arg == "--counts") {
            options.output_counts = true;
        } else if (arg == "--missing-site") {
            options.output_missing_site = true;
        } else if (arg == "--site-depth") {
            options.output_site_depth = true;
        } else if (arg == "--site-mean-depth") {
            options.output_site_mean_depth = true;
        } else if (arg == "--corrected-depth-arithmetic") {
            options.corrected_depth_arithmetic = true;
        } else if (arg == "--depth") {
            options.output_individual_depth = true;
        } else if (arg == "--missing-indv") {
            options.output_individual_missingness = true;
        } else if (arg == "--het") {
            options.output_heterozygosity = true;
        } else if (arg == "--hardy") {
            options.output_hardy_weinberg = true;
        } else if (arg == "--site-quality") {
            options.output_site_quality = true;
        } else if (arg == "--site-pi") {
            options.output_site_pi = true;
        } else if (arg == "--window-pi") {
            options.pi_window_size =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--window-pi-step") {
            options.pi_window_step =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--TajimaD") {
            options.tajima_window_size =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--weir-fst-pop") {
            const std::string path = require_value(argc, argv, i);
            options.fst_population_files.push_back(path);
            options.sample_keep_files.push_back(path);
        } else if (arg == "--fst-window-size") {
            options.fst_window_size =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--fst-window-step") {
            options.fst_window_step =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--geno-r2") {
            options.output_genotype_r2 = true;
            options.min_alleles = 2;
            options.max_alleles = 2;
        } else if (arg == "--ld-window") {
            options.ld_snp_window_size =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--ld-window-min") {
            options.ld_snp_window_min =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--ld-window-bp") {
            options.ld_bp_window_size =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--ld-window-bp-min") {
            options.ld_bp_window_min =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--min-r2") {
            options.min_r2 =
                parse_double(require_value(argc, argv, i), arg);
        } else if (arg == "--pca" || arg == "--pca-no-norm") {
            options.output_pca = true;
            options.pca_normalise = arg == "--pca";
            options.min_alleles = 2;
            options.max_alleles = 2;
        } else if (arg == "--recode") {
            options.default_recode_requested = true;
        } else if (arg == "--recode-vcf") {
            options.plain_recode_requested = true;
            options.output_recode = true;
        } else if (arg == "--recode-bcf") {
            options.output_recode_bcf = true;
        } else if (arg == "--recode-vcf-gz") {
            options.bgzf_recode_requested = true;
            options.output_recode_vcf_gz = true;
        } else if (arg == "--recode-INFO-all") {
            options.recode_info_all = true;
        } else if (arg == "--stdout") {
            options.output_stdout = true;
        } else if (
            arg == "--diff" || arg == "--gzdiff" ||
            arg == "--diff-bcf") {
            if (!options.diff_input.empty()) {
                fail("Only one diff input file may be specified");
            }
            options.diff_input = require_value(argc, argv, i);
        } else if (arg == "--diff-site") {
            options.output_diff_sites_in_files = true;
        } else if (arg == "--diff-indv") {
            options.output_diff_individuals_in_files = true;
        } else if (arg == "--diff-site-discordance") {
            options.output_diff_site_discordance = true;
        } else if (arg == "--diff-indv-discordance") {
            options.output_diff_individual_discordance = true;
        } else if (arg == "--chr") {
            options.chromosomes_to_keep.insert(
                require_value(argc, argv, i));
        } else if (arg == "--not-chr") {
            options.chromosomes_to_exclude.insert(
                require_value(argc, argv, i));
        } else if (arg == "--from-bp") {
            options.start_position =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--to-bp") {
            options.end_position =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--positions") {
            options.positions_file = require_value(argc, argv, i);
        } else if (arg == "--exclude-positions") {
            options.exclude_positions_file =
                require_value(argc, argv, i);
        } else if (arg == "--bed" || arg == "--exclude-bed") {
            if (!options.bed_file.empty()) {
                fail("Multiple --bed/--exclude-bed options cannot be used");
            }
            options.bed_file = require_value(argc, argv, i);
            options.bed_exclude = arg == "--exclude-bed";
        } else if (arg == "--keep-filtered") {
            options.site_filters_to_keep.insert(
                require_value(argc, argv, i));
        } else if (arg == "--remove-filtered") {
            options.site_filters_to_remove.insert(
                require_value(argc, argv, i));
        } else if (arg == "--remove-filtered-all") {
            options.remove_all_filtered_sites = true;
        } else if (arg == "--keep-INFO") {
            options.info_flags_to_keep.insert(
                require_value(argc, argv, i));
        } else if (arg == "--remove-INFO") {
            options.info_flags_to_remove.insert(
                require_value(argc, argv, i));
        } else if (arg == "--indv") {
            options.samples_to_keep.insert(
                require_value(argc, argv, i));
        } else if (arg == "--remove-indv") {
            options.samples_to_exclude.insert(
                require_value(argc, argv, i));
        } else if (arg == "--keep") {
            options.sample_keep_files.push_back(
                require_value(argc, argv, i));
        } else if (arg == "--remove") {
            options.sample_exclude_files.push_back(
                require_value(argc, argv, i));
        } else if (arg == "--min-alleles") {
            options.min_alleles =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--max-alleles") {
            options.max_alleles =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--remove-indels") {
            options.remove_indels = true;
        } else if (arg == "--keep-only-indels") {
            options.keep_only_indels = true;
        } else if (arg == "--minQ") {
            options.min_qual =
                parse_double(require_value(argc, argv, i), arg);
        } else if (arg == "--minGQ") {
            options.min_gq =
                parse_double(require_value(argc, argv, i), arg);
        } else if (arg == "--minDP") {
            options.min_dp = parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--maxDP") {
            options.max_dp = parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--remove-filtered-geno") {
            options.genotype_filters_to_remove.insert(
                require_value(argc, argv, i));
        } else if (arg == "--remove-filtered-geno-all") {
            options.remove_all_filtered_genotypes = true;
        } else if (arg == "--min-meanDP") {
            options.min_mean_dp =
                parse_double(require_value(argc, argv, i), arg);
        } else if (arg == "--max-meanDP") {
            options.max_mean_dp =
                parse_double(require_value(argc, argv, i), arg);
        } else if (arg == "--max-missing") {
            options.min_call_rate =
                parse_double(require_value(argc, argv, i), arg);
        } else if (arg == "--max-missing-count") {
            options.max_missing_count =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--maf") {
            options.min_maf =
                parse_double(require_value(argc, argv, i), arg);
        } else if (arg == "--max-maf") {
            options.max_maf =
                parse_double(require_value(argc, argv, i), arg);
        } else if (arg == "--mac") {
            options.min_mac =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--max-mac") {
            options.max_mac =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--hwe") {
            options.max_alleles = 2;
            options.min_hwe =
                parse_double(require_value(argc, argv, i), arg);
        } else if (arg == "--thin") {
            options.thin_distance =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--non-ref-af") {
            options.min_non_ref_af =
                parse_double(require_value(argc, argv, i), arg);
        } else if (arg == "--max-non-ref-af") {
            options.max_non_ref_af =
                parse_double(require_value(argc, argv, i), arg);
        } else if (arg == "--non-ref-af-any") {
            options.min_non_ref_af_any =
                parse_double(require_value(argc, argv, i), arg);
        } else if (arg == "--max-non-ref-af-any") {
            options.max_non_ref_af_any =
                parse_double(require_value(argc, argv, i), arg);
        } else if (arg == "--non-ref-ac") {
            options.min_non_ref_ac =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--max-non-ref-ac") {
            options.max_non_ref_ac =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--non-ref-ac-any") {
            options.min_non_ref_ac_any =
                parse_int(require_value(argc, argv, i), arg);
        } else if (arg == "--max-non-ref-ac-any") {
            options.max_non_ref_ac_any =
                parse_int(require_value(argc, argv, i), arg);
        } else {
            fail("Unsupported option in phase 1: " + arg);
        }
    }

    if (options.input.empty()) {
        fail("Input file required");
    }
    if (options.no_log_file && !options.log_file.empty()) {
        fail("--log-file and --no-log-file cannot be combined");
    }
    if (options.corrected_depth_arithmetic &&
        !options.output_site_depth &&
        !options.output_site_mean_depth) {
        fail(
            "--corrected-depth-arithmetic requires --site-depth or "
            "--site-mean-depth");
    }
    if (options.default_recode_requested) {
        if (options.output_stdout) {
            options.output_recode = true;
        } else {
            options.output_recode_vcf_gz = true;
        }
    }
    if (options.threads_explicit) {
        options.threads = std::min(
            options.requested_threads, options.available.count);
    }
    if (!(options.output_freq || options.output_freq2 ||
          options.output_counts ||
          options.output_missing_site || options.output_site_depth ||
          options.output_site_mean_depth ||
          options.output_individual_depth ||
          options.output_individual_missingness ||
          options.output_heterozygosity ||
          options.output_hardy_weinberg ||
          options.output_site_quality || options.output_site_pi ||
          options.pi_window_size > 0 ||
          options.tajima_window_size > 0 ||
          !options.fst_population_files.empty() ||
          options.output_genotype_r2 ||
          options.output_pca ||
          options.output_recode || options.output_recode_bcf ||
          options.output_recode_vcf_gz ||
          options.output_diff_sites_in_files ||
          options.output_diff_individuals_in_files ||
          options.output_diff_site_discordance ||
          options.output_diff_individual_discordance)) {
        fail("At least one output option is required");
    }
    const bool diff_output =
        options.output_diff_sites_in_files ||
        options.output_diff_individuals_in_files ||
        options.output_diff_site_discordance ||
        options.output_diff_individual_discordance;
    if (diff_output != !options.diff_input.empty()) {
        fail(
            "A diff input and at least one diff output option must be "
            "specified together");
    }
    const bool non_diff_output =
        options.output_freq || options.output_freq2 ||
        options.output_counts ||
        options.output_missing_site || options.output_site_depth ||
        options.output_site_mean_depth ||
        options.output_individual_depth ||
        options.output_individual_missingness ||
        options.output_heterozygosity ||
        options.output_hardy_weinberg ||
        options.output_site_quality || options.output_site_pi ||
        options.pi_window_size > 0 ||
        options.tajima_window_size > 0 ||
        !options.fst_population_files.empty() ||
        options.output_genotype_r2 || options.output_pca ||
        options.output_recode || options.output_recode_bcf ||
        options.output_recode_vcf_gz;
    if (diff_output && non_diff_output) {
        fail("Diff outputs cannot yet be combined with single-file outputs");
    }
    if (options.output_freq && options.output_freq2) {
        fail("--freq and --freq2 write the same artifact and cannot combine");
    }
    if (options.output_recode_bcf &&
        (options.min_gq > 0.0 || options.min_dp > 0 ||
         options.max_dp != std::numeric_limits<int>::max() ||
         options.remove_all_filtered_genotypes ||
         !options.genotype_filters_to_remove.empty())) {
        fail(
            "--recode-bcf exact mode does not support genotype masking: "
            "VCFtools 0.1.17 corrupts this BCF-input oracle path");
    }
    if (options.output_stdout &&
        (!options.output_recode ||
         options.output_recode_bcf ||
         options.output_recode_vcf_gz)) {
        fail(
            "--stdout is supported with plain --recode/--recode-vcf "
            "output only");
    }
    if (options.keep_only_indels && options.remove_indels) {
        fail("Cannot use --keep-only-indels and --remove-indels together");
    }
    if (!options.chromosomes_to_keep.empty() &&
        !options.chromosomes_to_exclude.empty()) {
        fail("Cannot specify chromosomes to keep and to exclude");
    }
    if (options.end_position < options.start_position) {
        fail("End position must be greater than start position");
    }
    if ((options.start_position != -1 ||
         options.end_position != std::numeric_limits<int>::max()) &&
        options.chromosomes_to_keep.size() != 1) {
        fail("A range requires exactly one --chr");
    }
    if (options.max_alleles < options.min_alleles) {
        fail("--max-alleles must not be less than --min-alleles");
    }
    if (options.max_dp < options.min_dp) {
        fail("--maxDP must not be less than --minDP");
    }
    if (options.pi_window_size < 0) {
        fail("Pi Window size must be > 0");
    }
    if (options.tajima_window_size < 0) {
        fail("Tajima D bin size must be > 0");
    }
    if (options.fst_window_size < 0) {
        fail("Fst window size must be > 0");
    }
    if (!options.fst_population_files.empty() &&
        options.fst_population_files.size() < 2) {
        fail("Require at least two populations to estimate Fst");
    }
    if (options.max_mean_dp < options.min_mean_dp) {
        fail("--max-meanDP must not be less than --min-meanDP");
    }
    if (options.max_maf < options.min_maf) {
        fail("--max-maf must not be less than --maf");
    }
    if (options.max_mac < options.min_mac) {
        fail("--max-mac must not be less than --mac");
    }
    if (options.max_non_ref_af < options.min_non_ref_af ||
        options.max_non_ref_af_any < options.min_non_ref_af_any) {
        fail("Maximum non-reference AF must not be less than its minimum");
    }
    if (options.max_non_ref_ac < options.min_non_ref_ac ||
        options.max_non_ref_ac_any < options.min_non_ref_ac_any) {
        fail("Maximum non-reference AC must not be less than its minimum");
    }
    if (options.min_call_rate < 0.0 || options.min_call_rate > 1.0) {
        fail("--max-missing must be between 0 and 1");
    }
    options.input_bcf = input_is_bcf(options.input);
    return options;
}

struct OutputArtifact {
    std::string label;
    std::string path;
    bool standard_output = false;
};

std::vector<OutputArtifact> output_artifacts(
    const Options& options) {
    std::vector<OutputArtifact> outputs;
    const auto add = [&](bool enabled, const std::string& label,
                         const std::string& suffix) {
        if (enabled) {
            outputs.push_back(
                {label, options.output_prefix + suffix, false});
        }
    };
    add(
        options.output_freq || options.output_freq2,
        "Frequency", ".frq");
    add(options.output_counts, "Allele counts", ".frq.count");
    add(options.output_missing_site, "Site missingness", ".lmiss");
    add(options.output_site_depth, "Site depth", ".ldepth");
    add(
        options.output_site_mean_depth,
        "Site mean depth", ".ldepth.mean");
    add(options.output_individual_depth, "Individual depth", ".idepth");
    add(
        options.output_individual_missingness,
        "Individual missingness", ".imiss");
    add(options.output_heterozygosity, "Heterozygosity", ".het");
    add(options.output_hardy_weinberg, "Hardy-Weinberg", ".hwe");
    add(options.output_site_quality, "Site quality", ".lqual");
    add(options.output_site_pi, "Site pi", ".sites.pi");
    add(options.pi_window_size > 0, "Window pi", ".windowed.pi");
    add(options.tajima_window_size > 0, "Tajima D", ".Tajima.D");
    if (!options.fst_population_files.empty()) {
        add(
            true,
            options.fst_window_size > 0 ? "Window FST" : "Site FST",
            options.fst_window_size > 0
                ? ".windowed.weir.fst"
                : ".weir.fst");
    }
    add(options.output_genotype_r2, "Genotype LD", ".geno.ld");
    add(options.output_pca, "PCA", ".pca");
    if (options.output_recode) {
        outputs.push_back(
            {"Recode VCF",
             options.output_stdout
                 ? "stdout"
                 : options.output_prefix + ".recode.vcf",
             options.output_stdout});
    }
    add(options.output_recode_vcf_gz, "Recode BGZF VCF", ".recode.vcf.gz");
    add(options.output_recode_bcf, "Recode BCF", ".recode.bcf");
    add(
        options.output_diff_sites_in_files,
        "Diff sites in files", ".diff.sites_in_files");
    add(
        options.output_diff_individuals_in_files,
        "Diff individuals in files", ".diff.indv_in_files");
    add(
        options.output_diff_site_discordance,
        "Diff site discordance", ".diff.sites");
    add(
        options.output_diff_individual_discordance,
        "Diff individual discordance", ".diff.indv");
    return outputs;
}

void validate_output_destinations(const Options& options) {
    const auto outputs = output_artifacts(options);
    std::vector<std::string> protected_inputs{options.input};
    const auto protect = [&](const std::string& path) {
        if (!path.empty()) {
            protected_inputs.push_back(path);
        }
    };
    protect(options.diff_input);
    protect(options.positions_file);
    protect(options.exclude_positions_file);
    protect(options.bed_file);
    protected_inputs.insert(
        protected_inputs.end(),
        options.sample_keep_files.begin(), options.sample_keep_files.end());
    protected_inputs.insert(
        protected_inputs.end(),
        options.sample_exclude_files.begin(),
        options.sample_exclude_files.end());

    for (std::size_t index = 0; index < outputs.size(); ++index) {
        if (outputs[index].standard_output) {
            continue;
        }
        for (const auto& input : protected_inputs) {
            if (paths_refer_to_same_destination(
                    outputs[index].path, input)) {
                fail(
                    "Scientific output must not overwrite an input file: " +
                    outputs[index].path);
            }
        }
        for (std::size_t other = index + 1;
             other < outputs.size(); ++other) {
            if (!outputs[other].standard_output &&
                paths_refer_to_same_destination(
                    outputs[index].path, outputs[other].path)) {
                fail(
                    "Scientific outputs resolve to the same destination: " +
                    outputs[index].path);
            }
        }
    }
}

void validate_log_destination(const Options& options) {
    if (options.no_log_file) {
        return;
    }
    const std::string log_path =
        options.log_file.empty()
            ? options.output_prefix + ".log"
            : options.log_file;
    if (paths_refer_to_same_destination(
            log_path, options.input)) {
        fail("Log file must not overwrite the input file: " + log_path);
    }
    if (!options.diff_input.empty() &&
        paths_refer_to_same_destination(
            log_path, options.diff_input)) {
        fail(
            "Log file must not overwrite the diff input file: " +
            log_path);
    }
    for (const auto& output : output_artifacts(options)) {
        if (!output.standard_output &&
            paths_refer_to_same_destination(
                log_path, output.path)) {
            fail(
                "Log file conflicts with output file: " +
                output.path);
        }
    }
}

std::string option_number(double value) {
    std::ostringstream output;
    output << value;
    return output.str();
}

std::string input_backend_option_name(
    vcftools_ng::input::Backend backend) {
    switch (backend) {
        case vcftools_ng::input::Backend::automatic:
            return "automatic";
        case vcftools_ng::input::Backend::stream:
            return "forced stream";
        case vcftools_ng::input::Backend::plain_ranges:
            return "forced plain ranges";
        case vcftools_ng::input::Backend::indexed_regions:
            return "forced indexed regions";
    }
    return "unknown";
}

std::vector<std::string> active_filters(
    const Options& options) {
    std::vector<std::string> filters;
    const auto add = [&](const std::string& option) {
        filters.push_back("  " + option);
    };
    for (const auto& chromosome : options.chromosomes_to_keep) {
        add("--chr " + chromosome);
    }
    for (const auto& chromosome : options.chromosomes_to_exclude) {
        add("--not-chr " + chromosome);
    }
    if (options.start_position != -1) {
        add("--from-bp " + std::to_string(options.start_position));
    }
    if (options.end_position != std::numeric_limits<int>::max()) {
        add("--to-bp " + std::to_string(options.end_position));
    }
    if (!options.positions_file.empty()) {
        add("--positions " + options.positions_file);
    }
    if (!options.exclude_positions_file.empty()) {
        add("--exclude-positions " + options.exclude_positions_file);
    }
    if (!options.bed_file.empty()) {
        add(
            std::string(options.bed_exclude ? "--exclude-bed " : "--bed ") +
            options.bed_file);
    }
    for (const auto& flag : options.site_filters_to_keep) {
        add("--keep-filtered " + flag);
    }
    for (const auto& flag : options.site_filters_to_remove) {
        add("--remove-filtered " + flag);
    }
    if (options.remove_all_filtered_sites) {
        add("--remove-filtered-all");
    }
    for (const auto& flag : options.info_flags_to_keep) {
        add("--keep-INFO " + flag);
    }
    for (const auto& flag : options.info_flags_to_remove) {
        add("--remove-INFO " + flag);
    }
    for (const auto& sample : options.samples_to_keep) {
        add("--indv " + sample);
    }
    for (const auto& sample : options.samples_to_exclude) {
        add("--remove-indv " + sample);
    }
    for (const auto& file : options.sample_keep_files) {
        if (std::find(
                options.fst_population_files.begin(),
                options.fst_population_files.end(),
                file) == options.fst_population_files.end()) {
            add("--keep " + file);
        }
    }
    for (const auto& file : options.sample_exclude_files) {
        add("--remove " + file);
    }
    if (options.min_alleles != -1) {
        add("--min-alleles " + std::to_string(options.min_alleles));
    }
    if (options.max_alleles != std::numeric_limits<int>::max()) {
        add("--max-alleles " + std::to_string(options.max_alleles));
    }
    if (options.remove_indels) {
        add("--remove-indels");
    }
    if (options.keep_only_indels) {
        add("--keep-only-indels");
    }
    if (options.min_qual != -1.0) {
        add("--minQ " + option_number(options.min_qual));
    }
    if (options.min_gq != -1.0) {
        add("--minGQ " + option_number(options.min_gq));
    }
    if (options.min_dp != -1) {
        add("--minDP " + std::to_string(options.min_dp));
    }
    if (options.max_dp != std::numeric_limits<int>::max()) {
        add("--maxDP " + std::to_string(options.max_dp));
    }
    for (const auto& flag : options.genotype_filters_to_remove) {
        add("--remove-filtered-geno " + flag);
    }
    if (options.remove_all_filtered_genotypes) {
        add("--remove-filtered-geno-all");
    }
    if (options.min_mean_dp != -1.0) {
        add("--min-meanDP " + option_number(options.min_mean_dp));
    }
    if (options.max_mean_dp != std::numeric_limits<double>::max()) {
        add("--max-meanDP " + option_number(options.max_mean_dp));
    }
    if (options.min_call_rate != 0.0) {
        add("--max-missing " + option_number(options.min_call_rate));
    }
    if (options.max_missing_count != std::numeric_limits<int>::max()) {
        add(
            "--max-missing-count " +
            std::to_string(options.max_missing_count));
    }
    if (options.min_maf != -1.0) {
        add("--maf " + option_number(options.min_maf));
    }
    if (options.max_maf != std::numeric_limits<double>::max()) {
        add("--max-maf " + option_number(options.max_maf));
    }
    if (options.min_mac != -1) {
        add("--mac " + std::to_string(options.min_mac));
    }
    if (options.max_mac != std::numeric_limits<int>::max()) {
        add("--max-mac " + std::to_string(options.max_mac));
    }
    if (options.min_hwe != -1.0) {
        add("--hwe " + option_number(options.min_hwe));
    }
    if (options.thin_distance != -1) {
        add("--thin " + std::to_string(options.thin_distance));
    }
    if (options.min_non_ref_af != -1.0) {
        add("--non-ref-af " + option_number(options.min_non_ref_af));
    }
    if (options.max_non_ref_af != std::numeric_limits<double>::max()) {
        add(
            "--max-non-ref-af " +
            option_number(options.max_non_ref_af));
    }
    if (options.min_non_ref_af_any != -1.0) {
        add(
            "--non-ref-af-any " +
            option_number(options.min_non_ref_af_any));
    }
    if (options.max_non_ref_af_any !=
        std::numeric_limits<double>::max()) {
        add(
            "--max-non-ref-af-any " +
            option_number(options.max_non_ref_af_any));
    }
    if (options.min_non_ref_ac != -1) {
        add("--non-ref-ac " + std::to_string(options.min_non_ref_ac));
    }
    if (options.max_non_ref_ac != std::numeric_limits<int>::max()) {
        add(
            "--max-non-ref-ac " +
            std::to_string(options.max_non_ref_ac));
    }
    if (options.min_non_ref_ac_any != -1) {
        add(
            "--non-ref-ac-any " +
            std::to_string(options.min_non_ref_ac_any));
    }
    if (options.max_non_ref_ac_any !=
        std::numeric_limits<int>::max()) {
        add(
            "--max-non-ref-ac-any " +
            std::to_string(options.max_non_ref_ac_any));
    }
    return filters;
}

std::vector<std::string> active_output_options(
    const Options& options) {
    std::vector<std::string> output_options;
    const auto flag = [&](bool enabled, const std::string& option) {
        if (enabled) {
            output_options.push_back("  " + option);
        }
    };
    flag(options.output_freq, "--freq");
    flag(options.output_freq2, "--freq2");
    flag(options.output_counts, "--counts");
    flag(options.output_missing_site, "--missing-site");
    flag(options.output_site_depth, "--site-depth");
    flag(options.output_site_mean_depth, "--site-mean-depth");
    flag(
        options.corrected_depth_arithmetic,
        "--corrected-depth-arithmetic (vcftools-ng non-exact extension)");
    flag(options.output_individual_depth, "--depth");
    flag(options.output_individual_missingness, "--missing-indv");
    flag(options.output_heterozygosity, "--het");
    flag(options.output_hardy_weinberg, "--hardy");
    flag(options.output_site_quality, "--site-quality");
    flag(options.output_site_pi, "--site-pi");
    if (options.pi_window_size > 0) {
        output_options.push_back(
            "  --window-pi " +
            std::to_string(options.pi_window_size));
    }
    if (options.pi_window_step > 0) {
        output_options.push_back(
            "  --window-pi-step " +
            std::to_string(options.pi_window_step));
    }
    if (options.tajima_window_size > 0) {
        output_options.push_back(
            "  --TajimaD " +
            std::to_string(options.tajima_window_size));
    }
    for (const auto& file : options.fst_population_files) {
        output_options.push_back("  --weir-fst-pop " + file);
    }
    if (options.fst_window_size > 0) {
        output_options.push_back(
            "  --fst-window-size " +
            std::to_string(options.fst_window_size));
    }
    if (options.fst_window_step > 0) {
        output_options.push_back(
            "  --fst-window-step " +
            std::to_string(options.fst_window_step));
    }
    flag(options.output_genotype_r2, "--geno-r2");
    if (options.ld_snp_window_size !=
        std::numeric_limits<int>::max()) {
        output_options.push_back(
            "  --ld-window " +
            std::to_string(options.ld_snp_window_size));
    }
    if (options.ld_snp_window_min != -1) {
        output_options.push_back(
            "  --ld-window-min " +
            std::to_string(options.ld_snp_window_min));
    }
    if (options.ld_bp_window_size !=
        std::numeric_limits<int>::max()) {
        output_options.push_back(
            "  --ld-window-bp " +
            std::to_string(options.ld_bp_window_size));
    }
    if (options.ld_bp_window_min != -1) {
        output_options.push_back(
            "  --ld-window-bp-min " +
            std::to_string(options.ld_bp_window_min));
    }
    if (options.min_r2 != -1.0) {
        output_options.push_back(
            "  --min-r2 " + option_number(options.min_r2));
    }
    flag(
        options.output_pca,
        options.pca_normalise ? "--pca" : "--pca-no-norm");
    flag(options.default_recode_requested, "--recode");
    flag(options.plain_recode_requested, "--recode-vcf");
    flag(options.bgzf_recode_requested, "--recode-vcf-gz");
    flag(options.output_recode_bcf, "--recode-bcf");
    flag(options.recode_info_all, "--recode-INFO-all");
    flag(options.output_stdout, "--stdout");
    if (!options.diff_input.empty()) {
        output_options.push_back("  Diff input: " + options.diff_input);
    }
    flag(options.output_diff_sites_in_files, "--diff-site");
    flag(options.output_diff_individuals_in_files, "--diff-indv");
    flag(
        options.output_diff_site_discordance,
        "--diff-site-discordance");
    flag(
        options.output_diff_individual_discordance,
        "--diff-indv-discordance");
    return output_options;
}

void log_run_plan(const Options& options) {
    std::error_code size_error;
    const auto input_size =
        std::filesystem::file_size(options.input, size_error);
    std::cerr << "Input: " << options.input << "\n"
              << "Input format: " << options.input_format << "\n"
              << "Input size: ";
    if (size_error) {
        std::cerr << "unavailable (" << size_error.message() << ")\n";
    } else {
        std::cerr << input_size << " bytes\n";
    }
    std::cerr
        << "Storage: " << options.storage << "\n"
        << "Requested threads: " << options.requested_threads << "\n"
        << "Effective threads: " << options.threads << "\n"
        << "Batch size: " << options.batch_size << "\n\n"
        << "Outputs:\n";
    for (const auto& output : output_artifacts(options)) {
        std::cerr << "  " << output.label << ": " << output.path << "\n";
    }
    std::cerr
        << "  Log: "
        << (options.no_log_file
                ? "disabled"
                : options.log_file.empty()
                ? options.output_prefix + ".log"
                : options.log_file)
        << "\n";
    if (options.recode_info_all) {
        std::cerr << "  INFO fields: all (--recode-INFO-all)\n";
    }
    std::cerr << "\nOutput parameters:\n";
    for (const auto& option : active_output_options(options)) {
        std::cerr << option << "\n";
    }
    const auto filters = active_filters(options);
    if (filters.empty()) {
        std::cerr << "\nFilters: none\n\n";
    } else {
        std::cerr << "\nFilters:\n";
        for (const auto& filter : filters) {
            std::cerr << filter << "\n";
        }
        std::cerr << "\n";
    }
}

void log_output_results(const Options& options, bool completed) {
    std::cerr << "\nOutput results:\n";
    for (const auto& output : output_artifacts(options)) {
        if (output.label == "Recode VCF") {
            std::cerr << "  Output format: Plain VCF\n";
        } else if (output.label == "Recode BGZF VCF") {
            std::cerr << "  Output format: BGZF VCF\n";
        } else if (output.label == "Recode BCF") {
            std::cerr << "  Output format: BCF\n";
        }
        std::cerr << "  " << output.label << ": " << output.path << "\n";
        if (output.standard_output) {
            std::cerr << "  Output bytes: not measured (stdout)\n";
            continue;
        }
        if (!completed) {
            std::cerr
                << "  Output status: not completed; any previous "
                   "destination was preserved\n";
            continue;
        }
        std::error_code size_error;
        const auto bytes =
            std::filesystem::file_size(output.path, size_error);
        if (size_error) {
            std::cerr << "  Output status: not created or unavailable\n";
        } else {
            std::cerr << "  Output bytes: " << bytes << "\n";
        }
        if (output.label == "Recode BGZF VCF") {
            std::cerr
                << "  Output index: none "
                   "(not created automatically)\n";
        }
    }
}

struct HtsFileDeleter {
    void operator()(htsFile* file) const {
        if (file != nullptr) {
            hts_close(file);
        }
    }
};

struct HeaderDeleter {
    void operator()(bcf_hdr_t* header) const {
        if (header != nullptr) {
            bcf_hdr_destroy(header);
        }
    }
};

struct RecordDeleter {
    void operator()(bcf1_t* record) const {
        if (record != nullptr) {
            bcf_destroy(record);
        }
    }
};

struct IndexDeleter {
    void operator()(hts_idx_t* index) const {
        if (index != nullptr) {
            hts_idx_destroy(index);
        }
    }
};

struct IteratorDeleter {
    void operator()(hts_itr_t* iterator) const {
        if (iterator != nullptr) {
            hts_itr_destroy(iterator);
        }
    }
};

using HtsFilePtr = std::unique_ptr<htsFile, HtsFileDeleter>;
using HeaderPtr = std::unique_ptr<bcf_hdr_t, HeaderDeleter>;
using RecordPtr = std::unique_ptr<bcf1_t, RecordDeleter>;
using IndexPtr = std::unique_ptr<hts_idx_t, IndexDeleter>;
using IteratorPtr = std::unique_ptr<hts_itr_t, IteratorDeleter>;

std::vector<uint8_t> read_raw_bcf_header(const std::string& path) {
    std::unique_ptr<BGZF, decltype(&bgzf_close)> input(
        bgzf_open(path.c_str(), "r"), &bgzf_close);
    if (!input) {
        fail("Could not open BCF input for exact header preservation: " +
             path);
    }
    std::array<uint8_t, 9> prefix{};
    if (bgzf_read(input.get(), prefix.data(), prefix.size()) !=
        static_cast<ssize_t>(prefix.size())) {
        fail("Could not read BCF header prefix: " + path);
    }
    const std::array<uint8_t, 5> bcf_magic{
        'B', 'C', 'F', 2, 2};
    if (!std::equal(
            bcf_magic.begin(), bcf_magic.end(), prefix.begin())) {
        fail(
            "--recode-bcf exact mode requires BCF input so the original "
            "header bytes can be preserved");
    }
    const uint32_t text_length =
        static_cast<uint32_t>(prefix[5]) |
        (static_cast<uint32_t>(prefix[6]) << 8) |
        (static_cast<uint32_t>(prefix[7]) << 16) |
        (static_cast<uint32_t>(prefix[8]) << 24);
    std::vector<uint8_t> header(prefix.begin(), prefix.end());
    header.resize(prefix.size() + text_length);
    std::size_t offset = prefix.size();
    while (offset < header.size()) {
        const ssize_t count = bgzf_read(
            input.get(), header.data() + offset, header.size() - offset);
        if (count <= 0) {
            fail("Truncated BCF header: " + path);
        }
        offset += static_cast<std::size_t>(count);
    }
    return header;
}

std::vector<std::string> split_original_header_field(
    const std::string& value, char delimiter) {
    std::vector<std::string> fields;
    std::istringstream input(value);
    std::string field;
    while (std::getline(input, field, delimiter)) {
        fields.push_back(field);
    }
    return fields;
}

std::optional<std::string> reprint_original_bcf_meta_line(
    const std::string& line) {
    if (line.starts_with("##fileformat=")) {
        return std::nullopt;
    }
    std::string kind;
    if (line.starts_with("##INFO=<")) {
        kind = "INFO";
    } else if (line.starts_with("##FILTER=<")) {
        kind = "FILTER";
    } else if (line.starts_with("##FORMAT=<")) {
        kind = "FORMAT";
    } else if (line.starts_with("##contig=<")) {
        kind = "contig";
    } else {
        return line;
    }

    const std::size_t begin = line.find('<');
    const std::size_t end = line.rfind('>');
    const std::string details =
        line.substr(
            begin + 1,
            end == std::string::npos
                ? std::string::npos
                : end - begin - 1);
    std::string id;
    std::string number;
    std::string type;
    std::string description;
    std::string source;
    std::string version;
    std::string length;
    std::string assembly;
    std::string other;
    for (const auto& token :
         split_original_header_field(details, ',')) {
        const auto pair =
            split_original_header_field(token, '=');
        if (pair.size() < 2) {
            continue;
        }
        const auto& key = pair[0];
        const auto& value = pair[1];
        if (key == "ID") {
            id = value;
        } else if (key == "Number") {
            number = value;
        } else if (key == "Type") {
            type = value;
        } else if (key == "Description") {
            description = value;
        } else if (key == "Source" && kind == "INFO") {
            source = value;
        } else if (key == "Version" && kind == "INFO") {
            version = value;
        } else if (key == "length" && kind == "contig") {
            length = value;
        } else if (key == "assembly" && kind == "contig") {
            assembly = value;
        } else if (key != "IDX" || kind == "contig") {
            if (!other.empty()) {
                other += ',';
            }
            other += token;
        }
    }
    if (kind == "FILTER" && id == "PASS") {
        return std::nullopt;
    }

    std::ostringstream output;
    output << "##" << kind << "=<";
    if (!id.empty()) {
        output << "ID=" << id;
    }
    if (!number.empty()) {
        output << ",Number=" << number;
    }
    if (!type.empty()) {
        output << ",Type=" << type;
    }
    if (!description.empty()) {
        output << ",Description=" << description;
    }
    if (!source.empty()) {
        output << ",Source=" << source;
    }
    if (!version.empty()) {
        output << ",Version=" << version;
    }
    if (!length.empty()) {
        output << ",Length=" << length;
    }
    if (!assembly.empty()) {
        output << ",Assembly=" << assembly;
    }
    if (!other.empty()) {
        output << ',' << other;
    }
    output << '>';
    return output.str();
}

bool input_is_bcf(const std::string& path) {
    HtsFilePtr input(hts_open(path.c_str(), "r"));
    if (!input) {
        fail("Could not inspect input format: " + path);
    }
    const htsFormat* format = hts_get_format(input.get());
    return format != nullptr && format->format == bcf;
}

std::string original_compatible_bcf_vcf_header(
    const std::string& path, bcf_hdr_t* output_header) {
    const auto raw = read_raw_bcf_header(path);
    std::string text(
        reinterpret_cast<const char*>(raw.data() + 9),
        raw.size() - 9);
    const std::size_t terminator = text.find('\0');
    if (terminator != std::string::npos) {
        text.resize(terminator);
    }
    const bool has_idx = text.find("IDX=") != std::string::npos;
    std::ostringstream output;
    std::istringstream lines(text);
    std::string line;
    while (std::getline(lines, line)) {
        if (!line.starts_with("##")) {
            continue;
        }
        if (has_idx) {
            const auto reprinted =
                reprint_original_bcf_meta_line(line);
            if (reprinted.has_value()) {
                output << *reprinted << '\n';
            }
        } else {
            output << line << '\n';
        }
    }
    output << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    const int samples = bcf_hdr_nsamples(output_header);
    if (samples > 0) {
        output << "\tFORMAT";
        for (int sample = 0; sample < samples; ++sample) {
            output << '\t' << output_header->samples[sample];
        }
    }
    output << '\n';
    return output.str();
}

class DeterministicBgzfWriter {
public:
    DeterministicBgzfWriter(
        const std::string& path, unsigned compression_threads,
        vcftools_ng::resources::BgzfQueue queue = {},
        bool grow_on_demand = false,
        const vcftools_ng::input::AutomaticCpu* placement = nullptr)
        : final_path_(path),
          output_(
              vcftools_ng::output::stage_path(path),
              std::ios::binary | std::ios::trunc),
          blocks_per_job_(queue.blocks_per_job),
          separate_writer_(queue.separate_writer),
          assist_on_wait_(queue.assist_on_wait),
          placement_(placement),
          slots_(compression_threads ? std::max<std::size_t>(
                     4, std::size_t{compression_threads} * queue.jobs_per_worker) : 1),
          compression_threads_(compression_threads) {
        if (!output_) {
            fail("Could not open BGZF output: " + path);
        }
        fail_compressor_after_jobs_ = test_fail_after(
            "VCFTOOLS_NG_TEST_FAIL_COMPRESSOR_AFTER_JOBS");
        fail_writer_after_blocks_ = test_fail_after(
            "VCFTOOLS_NG_TEST_FAIL_WRITER_AFTER_BLOCKS");
        try {
            if (compression_threads_ == 0) {
                synchronous_context_ =
                    std::make_unique<CompressionContext>();
            }
            workers_.reserve(compression_threads_);
            if (!grow_on_demand) {
                while (workers_.size() < compression_threads_) {
                    start_worker();
                }
            }
        } catch (...) {
            record_failure(std::current_exception());
            signal_producer_done();
            join_threads();
            output_.close();
            throw;
        }
    }

    DeterministicBgzfWriter(const DeterministicBgzfWriter&) = delete;
    DeterministicBgzfWriter& operator=(
        const DeterministicBgzfWriter&) = delete;

    ~DeterministicBgzfWriter() {
        if (!finished_) {
            cancel_and_join();
        }
    }

    std::size_t started_workers() const noexcept {
        return workers_.size();
    }

    unsigned started_writers() const noexcept {
        return writer_.has_value() ? 1 : 0;
    }

    void append(const void* data, std::size_t length) {
        rethrow_failure();
        const auto* bytes = static_cast<const uint8_t*>(data);
        const auto capacity = blocks_per_job_ * kBlockSize;
        while (length > 0) {
            if (current_.capacity() < capacity) {
                current_.reserve(capacity);
            }
            const std::size_t count =
                std::min(length, capacity - current_.size());
            current_.insert(
                current_.end(), bytes, bytes + count);
            bytes += count;
            length -= count;
            if (current_.size() == capacity) {
                enqueue_job();
            }
        }
    }

    // A wide pool can read whole jobs directly from the finished shard.
    // Keep block boundaries independent of the shard cuts by copying the
    // two partial ends through the ordinary accumulator.
    void append_batch(std::string& text) {
        const auto capacity = blocks_per_job_ * kBlockSize;
        const auto first = current_.empty() ? 0 : capacity - current_.size();
        // Avoid retaining large, mostly unused buffers for sparse filters.
        if (!separate_writer_ || text.size() < first + capacity ||
            text.capacity() / 4 > text.size()) {
            append(text.data(), text.size());
            return;
        }
        append(text.data(), first);
        auto owner = std::make_shared<const std::string>(std::move(text));
        auto pos = first;
        while (owner->size() - pos >= capacity) {
            enqueue_job(owner, pos);
            pos += capacity;
        }
        if (pos < owner->size()) {
            append(owner->data() + pos, owner->size() - pos);
        }
    }

    void finish() {
        if (finished_) {
            rethrow_failure();
            return;
        }
        finished_ = true;
        try {
            if (!current_.empty()) {
                enqueue_job();
            }
            enqueue_job();  // The empty BGZF terminator is ordered too.
            signal_producer_done();
            if (assist_on_wait_) {
                while (drain_one()) {}
            }
        } catch (...) {
            record_failure(std::current_exception());
            signal_producer_done();
        }
        join_threads();
        if (placement_skips_) {
            std::cerr << "BGZF output workers retaining inherited CPUs: "
                      << placement_skips_.load() << '\n';
        }
        while (next_write_id_ < next_job_id_) {
            drain_one();
        }
        output_.close();
        rethrow_failure();
        if (!output_) {
            fail("Could not finish BGZF output: " + final_path_);
        }
    }

private:
    static constexpr std::size_t kBlockSize = 0xff00;
    static constexpr std::size_t kMaximumBlockSize = 0x10000;

    // One producer publishes jobs. A slot belongs to one compressor until
    // it publishes a nonzero size. Exactly one ordered consumer writes it
    // before the producer may reuse it. Payloads grow on first use.
    struct alignas(64) Slot {
        std::vector<uint8_t> input;
        std::vector<uint8_t> output;
        std::shared_ptr<const std::string> owner;
        std::size_t offset = 0;
        std::size_t blocks = 0;
        std::size_t bytes = 0;
    };

    static void put_u16(uint8_t* output, uint16_t value) {
        output[0] = static_cast<uint8_t>(value);
        output[1] = static_cast<uint8_t>(value >> 8);
    }

    static void put_u32(uint8_t* output, uint32_t value) {
        output[0] = static_cast<uint8_t>(value);
        output[1] = static_cast<uint8_t>(value >> 8);
        output[2] = static_cast<uint8_t>(value >> 16);
        output[3] = static_cast<uint8_t>(value >> 24);
    }

    class CompressionContext {
    public:
        CompressionContext() {
            if (deflateInit2(
                    &stream_, Z_DEFAULT_COMPRESSION, Z_DEFLATED, -15, 8,
                    Z_DEFAULT_STRATEGY) != Z_OK) {
                fail("Could not initialise deterministic BGZF compression");
            }
            initialised_ = true;
        }

        CompressionContext(const CompressionContext&) = delete;
        CompressionContext& operator=(const CompressionContext&) = delete;

        ~CompressionContext() {
            if (initialised_) {
                deflateEnd(&stream_);
            }
        }

        z_stream& reset() {
            if (deflateReset(&stream_) != Z_OK) {
                fail("Could not reset deterministic BGZF compression");
            }
            return stream_;
        }

    private:
        z_stream stream_{};
        bool initialised_ = false;
    };

    static std::size_t compress_block(
        std::span<const uint8_t> input,
        CompressionContext& context, std::span<uint8_t> output) {
        static constexpr std::array<uint8_t, 18> header{
            31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0,
            66, 67, 2, 0, 0, 0};
        std::copy(header.begin(), header.end(), output.begin());

        z_stream& stream = context.reset();
        stream.next_in = const_cast<Bytef*>(
            reinterpret_cast<const Bytef*>(input.data()));
        stream.avail_in = static_cast<uInt>(input.size());
        stream.next_out = output.data() + header.size();
        stream.avail_out = static_cast<uInt>(
            output.size() - header.size() - 8);
        const int status = deflate(&stream, Z_FINISH);
        if (status != Z_STREAM_END) {
            fail("Could not compress deterministic BGZF block");
        }
        const std::size_t compressed_size =
            header.size() + stream.total_out + 8;
        if (compressed_size > kMaximumBlockSize) {
            fail("Deterministic BGZF block exceeded 64 KiB");
        }
        put_u16(
            output.data() + 16,
            static_cast<uint16_t>(compressed_size - 1));
        const uint32_t crc = crc32(
            crc32(0L, Z_NULL, 0),
            reinterpret_cast<const Bytef*>(input.data()),
            static_cast<uInt>(input.size()));
        put_u32(output.data() + compressed_size - 8, crc);
        put_u32(
            output.data() + compressed_size - 4,
            static_cast<uint32_t>(input.size()));
        return compressed_size;
    }

    static std::size_t block_count(std::size_t size) noexcept {
        // Even an empty job produces a block (the BGZF terminator).
        return std::max<std::size_t>(1, (size + kBlockSize - 1) / kBlockSize);
    }

    static std::size_t compress_job(
        std::span<const uint8_t> input, CompressionContext& context,
        std::vector<uint8_t>& output) {
        // Only scheduling is batched. Reset deflate, CRC and BSIZE at
        // each original boundary so the byte stream is independent of N.
        output.resize(block_count(input.size()) * kMaximumBlockSize);
        std::size_t written = 0;
        do {
            const auto n = std::min(input.size(), kBlockSize);
            written += compress_block(input.first(n), context,
                                      {output.data() + written, kMaximumBlockSize});
            input = input.subspan(n);
        } while (!input.empty());
        return written;
    }

    void enqueue_job(const std::shared_ptr<const std::string>& owner = {},
                     std::size_t offset = 0) {
        if (compression_threads_ == 0) {
            if (fail_compressor_after_jobs_ &&
                completed_compression_jobs_.fetch_add(
                    1, std::memory_order_relaxed) >=
                    *fail_compressor_after_jobs_) {
                fail("Injected BGZF compressor failure");
            }
            auto& output = slots_.front().output;
            const auto bytes = compress_job(current_, *synchronous_context_, output);
            write_job({output.data(), bytes}, block_count(current_.size()));
            current_.clear();
            return;
        }
        // For a short output the caller drains the ring at finish(). Only
        // a full ring on a wide pool warrants a separate output thread.
        if (!writer_ && next_job_id_ >= slots_.size()) {
            if (separate_writer_) {
                writer_.emplace([this] {
                    try {
                        // The optional writer owns the slot after the
                        // compressor budget, regardless of current growth.
                        place_output_worker(compression_threads_);
                        while (drain_one()) {}
                    } catch (...) {
                        record_failure(std::current_exception());
                    }
                });
            } else {
                drain_one();
            }
        }
        std::unique_lock lock(mutex_);
        if (writer_) {
            space_available_.wait(lock, [&] {
                return failure_ || next_job_id_ - next_write_id_ < slots_.size();
            });
        }
        if (failure_) {
            std::rethrow_exception(failure_);
        }
        const bool grow = vcftools_ng::resources::grow_bgzf_pool(
            workers_.size(), compression_threads_, next_job_id_ * blocks_per_job_,
            (next_job_id_ - next_compress_id_) * blocks_per_job_, !owner && current_.empty());
        auto& slot = slots_[next_job_id_++ % slots_.size()];
        if (owner) {
            slot.owner = owner;
            slot.offset = offset;
        } else {
            current_.swap(slot.input);
            current_.clear();
        }
        lock.unlock();
        work_available_.notify_one();
        // Only the producer modifies workers_. If a launch throws, finish()
        // or the writer destructor cancels and joins the partial pool.
        if (grow) {
            start_worker();
        }
    }

    void start_worker() {
        if (workers_.size() == 1) {
            const char* fault = std::getenv("VCFTOOLS_NG_TEST_FAIL_THREAD_START");
            if (fault && std::strcmp(fault, "bgzf") == 0) {
                fail("Injected thread startup failure in bgzf");
            }
        }
        workers_.emplace_back([this, ordinal = workers_.size()] {
            compression_worker(ordinal);
        });
    }

    void place_output_worker(std::size_t ordinal) noexcept {
        if (placement_ && !placement_->enter_output_group(ordinal)) {
            placement_skips_.fetch_add(1, std::memory_order_relaxed);
        }
    }

    // Each id is claimed under mutex_ by exactly one thread. Neither
    // deflate nor file I/O holds the queue mutex.
    void compress_slot(std::size_t id, CompressionContext& context) {
        if (fail_compressor_after_jobs_ &&
            completed_compression_jobs_.fetch_add(1, std::memory_order_relaxed) >=
                *fail_compressor_after_jobs_) {
            fail("Injected BGZF compressor failure");
        }
        auto& slot = slots_[id % slots_.size()];
        const auto input = slot.owner
            ? std::span<const uint8_t>(
                  reinterpret_cast<const uint8_t*>(slot.owner->data() + slot.offset),
                  blocks_per_job_ * kBlockSize)
            : std::span<const uint8_t>(slot.input);
        const auto bytes = compress_job(input, context, slot.output);
        const auto blocks = block_count(input.size());
        slot.owner.reset();
        bool ready;
        {
            std::lock_guard lock(mutex_);
            slot.blocks = blocks;
            slot.bytes = bytes;
            ready = id == next_write_id_;
        }
        if (ready) {
            completed_available_.notify_one();
        }
    }

    void compression_worker(std::size_t ordinal) {
        try {
            place_output_worker(ordinal);
            CompressionContext context;
            while (true) {
                std::size_t id;
                {
                    std::unique_lock lock(mutex_);
                    work_available_.wait(lock, [&] {
                        return failure_ != nullptr ||
                               next_compress_id_ < next_job_id_ || producer_done_;
                    });
                    if (failure_ || next_compress_id_ == next_job_id_) {
                        return;
                    }
                    id = next_compress_id_++;
                }
                compress_slot(id, context);
            }
        } catch (...) {
            record_failure(std::current_exception());
        }
    }

    void write_job(std::span<const uint8_t> block, std::size_t count) {
        if (fail_writer_after_blocks_ &&
            written_blocks_ + count > *fail_writer_after_blocks_) {
            fail("Injected BGZF writer failure");
        }
        output_.write(
            reinterpret_cast<const char*>(block.data()),
            static_cast<std::streamsize>(block.size()));
        if (!output_) {
            fail("Could not write deterministic BGZF block");
        }
        written_blocks_ += count;
    }

    bool drain_one() {
        std::unique_lock lock(mutex_);
        auto& slot = slots_[next_write_id_ % slots_.size()];
        // Only the producer calls drain_one in cooperative mode. While
        // waiting for the head, deflate one pending job with its own
        // context. The job must still be written in submission order.
        if (assist_on_wait_ && !slot.bytes && !failure_ && next_compress_id_ < next_job_id_) {
            const auto id = next_compress_id_++;
            lock.unlock();
            if (!synchronous_context_) {
                synchronous_context_ = std::make_unique<CompressionContext>();
            }
            compress_slot(id, *synchronous_context_);
            lock.lock();
        }
        completed_available_.wait(lock, [&] {
            return failure_ || slot.bytes != 0 ||
                   (producer_done_ && next_write_id_ == next_job_id_);
        });
        if (failure_) {
            std::rethrow_exception(failure_);
        }
        if (!slot.bytes) {
            return false;
        }
        lock.unlock();
        write_job({slot.output.data(), slot.bytes}, slot.blocks);
        lock.lock();
        slot.bytes = 0;
        ++next_write_id_;
        lock.unlock();
        space_available_.notify_one();
        return true;
    }

    void record_failure(std::exception_ptr failure) {
        {
            std::lock_guard lock(mutex_);
            if (!failure_) {
                failure_ = failure;
            }
        }
        work_available_.notify_all();
        completed_available_.notify_all();
        space_available_.notify_one();
    }

    void signal_producer_done() noexcept {
        {
            std::lock_guard lock(mutex_);
            producer_done_ = true;
        }
        work_available_.notify_all();
        completed_available_.notify_all();
    }

    void join_threads() noexcept {
        if (writer_ && writer_->joinable()) {
            writer_->join();
        }
        for (auto& worker : workers_) {
            if (worker.joinable()) {
                worker.join();
            }
        }
    }

    void cancel_and_join() noexcept {
        try {
            record_failure(std::make_exception_ptr(
                std::runtime_error("BGZF output cancelled")));
        } catch (...) {
            // std::make_exception_ptr may allocate.  The producer-done flag
            // still releases every waiter even if recording the reason fails.
        }
        signal_producer_done();
        join_threads();
        output_.close();
        finished_ = true;
    }

    void rethrow_failure() {
        std::lock_guard lock(mutex_);
        if (failure_) {
            std::rethrow_exception(failure_);
        }
    }

    std::string final_path_;
    std::ofstream output_;
    std::vector<uint8_t> current_;
    const std::size_t blocks_per_job_;
    const bool separate_writer_;
    const bool assist_on_wait_;
    const vcftools_ng::input::AutomaticCpu* const placement_;
    std::atomic<unsigned> placement_skips_{0};
    std::vector<Slot> slots_;
    std::mutex mutex_;
    std::condition_variable work_available_;
    std::condition_variable completed_available_;
    std::condition_variable space_available_;
    std::optional<std::thread> writer_;
    std::vector<std::thread> workers_;
    std::unique_ptr<CompressionContext> synchronous_context_;
    std::exception_ptr failure_;
    std::optional<std::uint64_t> fail_compressor_after_jobs_;
    std::optional<std::uint64_t> fail_writer_after_blocks_;
    std::atomic<std::uint64_t> completed_compression_jobs_{0};
    std::size_t next_job_id_ = 0;
    std::size_t next_compress_id_ = 0;
    std::size_t next_write_id_ = 0;
    std::size_t written_blocks_ = 0;
    unsigned compression_threads_ = 0;
    bool producer_done_ = false;
    bool finished_ = false;
};

class ExactBcfOutput {
public:
    ExactBcfOutput(
        const std::string& input_path, const std::string& output_path,
        unsigned compression_threads, bool asynchronous_serialization)
        : compressor_(output_path, compression_threads) {
        const auto header = read_raw_bcf_header(input_path);
        compressor_.append(header.data(), header.size());

        int write_descriptor = -1;
        if (asynchronous_serialization) {
            int descriptors[2]{-1, -1};
            if (pipe(descriptors) != 0) {
                fail("Could not create BCF record serialization pipe");
            }
            read_descriptor_ = descriptors[0];
            write_descriptor = descriptors[1];
        } else {
            std::string pattern =
                output_path + ".vcftools-ng.records.XXXXXX";
            std::vector<char> writable(pattern.begin(), pattern.end());
            writable.push_back('\0');
            write_descriptor = mkstemp(writable.data());
            if (write_descriptor < 0) {
                fail("Could not create synchronous BCF serialization file");
            }
            serialized_path_ = writable.data();
        }
        hFILE* stream = hdopen(write_descriptor, "w");
        if (!stream) {
            if (read_descriptor_ >= 0) {
                close(read_descriptor_);
                read_descriptor_ = -1;
            }
            close(write_descriptor);
            cleanup_serialized_file();
            fail("Could not open BCF record serialization stream");
        }
        record_output_.reset(
            hts_hopen(stream, "vcftools-ng-records.bcf", "wbu"));
        if (!record_output_) {
            const int close_status = hclose(stream);
            (void)close_status;
            if (read_descriptor_ >= 0) {
                close(read_descriptor_);
                read_descriptor_ = -1;
            }
            cleanup_serialized_file();
            fail("Could not initialise uncompressed BCF serializer");
        }
        if (asynchronous_serialization) {
            reader_ = std::thread([this] { read_serialized_records(); });
        }
    }

    ExactBcfOutput(const ExactBcfOutput&) = delete;
    ExactBcfOutput& operator=(const ExactBcfOutput&) = delete;

    ~ExactBcfOutput() {
        try {
            finish();
        } catch (...) {
        }
    }

    void write(bcf_hdr_t* header, bcf1_t* record) {
        if (bcf_write(record_output_.get(), header, record) != 0) {
            fail("Could not serialize BCF record");
        }
    }

    void finish() {
        if (finished_) {
            if (reader_failure_) {
                std::rethrow_exception(reader_failure_);
            }
            return;
        }
        finished_ = true;
        record_output_.reset();
        if (reader_.joinable()) {
            reader_.join();
        } else {
            read_serialized_file();
        }
        if (reader_failure_) {
            std::rethrow_exception(reader_failure_);
        }
        compressor_.finish();
    }

private:
    void cleanup_serialized_file() noexcept {
        if (serialized_path_.empty()) {
            return;
        }
        std::error_code ignored;
        std::filesystem::remove(serialized_path_, ignored);
        serialized_path_.clear();
    }

    void read_serialized_file() {
        try {
            std::ifstream input(serialized_path_, std::ios::binary);
            if (!input) {
                fail("Could not reopen serialized BCF records");
            }
            std::array<uint8_t, 1 << 16> buffer{};
            while (input) {
                input.read(
                    reinterpret_cast<char*>(buffer.data()),
                    static_cast<std::streamsize>(buffer.size()));
                const std::streamsize count = input.gcount();
                if (count > 0) {
                    compressor_.append(
                        buffer.data(), static_cast<std::size_t>(count));
                }
            }
            if (!input.eof()) {
                fail("Could not read serialized BCF records");
            }
            input.close();
            cleanup_serialized_file();
        } catch (...) {
            cleanup_serialized_file();
            throw;
        }
    }

    void read_serialized_records() {
        try {
            std::array<uint8_t, 1 << 16> buffer{};
            while (true) {
                const ssize_t count =
                    ::read(read_descriptor_, buffer.data(), buffer.size());
                if (count == 0) {
                    break;
                }
                if (count < 0) {
                    fail("Could not read serialized BCF records");
                }
                compressor_.append(
                    buffer.data(), static_cast<std::size_t>(count));
            }
            close(read_descriptor_);
            read_descriptor_ = -1;
        } catch (...) {
            reader_failure_ = std::current_exception();
            if (read_descriptor_ >= 0) {
                close(read_descriptor_);
                read_descriptor_ = -1;
            }
        }
    }

    DeterministicBgzfWriter compressor_;
    HtsFilePtr record_output_;
    int read_descriptor_ = -1;
    std::thread reader_;
    std::exception_ptr reader_failure_;
    std::string serialized_path_;
    bool finished_ = false;
};

class SampleSelection {
public:
    SampleSelection(const Options& options, bcf_hdr_t* input_header)
        : active_(
              !options.samples_to_keep.empty() ||
              !options.samples_to_exclude.empty() ||
              !options.sample_keep_files.empty() ||
              !options.sample_exclude_files.empty()) {
        population_count_ = options.fst_population_files.size();
        std::set<std::string> keep = options.samples_to_keep;
        std::set<std::string> exclude = options.samples_to_exclude;
        load_sample_files(options.sample_keep_files, keep);
        load_sample_files(options.sample_exclude_files, exclude);

        const bool has_keep_filter =
            !options.samples_to_keep.empty() ||
            !options.sample_keep_files.empty();
        const int sample_count = bcf_hdr_nsamples(input_header);
        population_memberships_.resize(sample_count);
        for (std::size_t population = 0;
             population < options.fst_population_files.size();
             ++population) {
            std::set<std::string> members;
            load_sample_files(
                {options.fst_population_files[population]}, members);
            for (int sample = 0; sample < sample_count; ++sample) {
                if (members.contains(input_header->samples[sample])) {
                    population_memberships_[sample].push_back(
                        static_cast<int>(population));
                }
            }
        }
        for (int sample = 0; sample < sample_count; ++sample) {
            const std::string name = input_header->samples[sample];
            if (has_keep_filter && !keep.contains(name)) {
                continue;
            }
            if (exclude.contains(name)) {
                continue;
            }
            indices_.push_back(sample);
        }
        if (indices_.empty()) {
            fail("Sample filters removed all individuals");
        }

        if (active_) {
            std::vector<char*> names;
            names.reserve(indices_.size());
            for (const int sample : indices_) {
                names.push_back(input_header->samples[sample]);
            }
            imap_.resize(indices_.size());
            output_header_.reset(bcf_hdr_subset(
                input_header, static_cast<int>(names.size()),
                names.data(), imap_.data()));
            if (!output_header_ ||
                bcf_hdr_nsamples(output_header_.get()) !=
                    static_cast<int>(indices_.size())) {
                fail("Could not construct sample-subset VCF header");
            }
        }
    }

    const std::vector<int>& indices() const {
        return indices_;
    }

    int count() const {
        return static_cast<int>(indices_.size());
    }

    bool active() const {
        return active_;
    }

    std::size_t population_count() const {
        return population_count_;
    }

    const std::vector<int>& populations_for_sample(int sample) const {
        return population_memberships_[sample];
    }

    bcf_hdr_t* output_header(bcf_hdr_t* input_header) const {
        return active_ ? output_header_.get() : input_header;
    }

    // Indexed VCF readers can deliver records in output sample order.
    void use_projected_input() {
        std::iota(indices_.begin(), indices_.end(), 0);
        imap_.clear();
    }

    void subset_record(
        bcf1_t* record, bcf_hdr_t* worker_output_header) const {
        if (imap_.empty()) {
            return;
        }
        if (bcf_subset(
                worker_output_header, record,
                static_cast<int>(imap_.size()),
                const_cast<int*>(imap_.data())) != 0) {
            fail("Could not subset VCF record samples");
        }
    }

private:
    static void load_sample_files(
        const std::vector<std::string>& paths,
        std::set<std::string>& names) {
        for (const auto& path : paths) {
            std::ifstream input(path);
            if (!input) {
                fail("Could not open sample file: " + path);
            }
            std::string line;
            while (std::getline(input, line)) {
                std::istringstream fields(line);
                std::string name;
                if (fields >> name) {
                    names.insert(name);
                }
            }
        }
    }

    bool active_;
    std::vector<int> indices_;
    std::vector<std::vector<int>> population_memberships_;
    std::size_t population_count_ = 0;
    std::vector<int> imap_;
    HeaderPtr output_header_;
};

class SiteSelector {
public:
    SiteSelector(const Options& options, bcf_hdr_t* header)
        : options_(options),
          active_(
              !options.chromosomes_to_keep.empty() ||
              !options.chromosomes_to_exclude.empty() ||
              options.start_position != -1 ||
              options.end_position !=
                  std::numeric_limits<int>::max() ||
              !options.positions_file.empty() ||
              !options.exclude_positions_file.empty() ||
              !options.bed_file.empty()) {
        load_positions(
            options.positions_file, header, positions_to_keep_);
        load_positions(
            options.exclude_positions_file, header,
            positions_to_exclude_);
        load_bed(options.bed_file, header);
    }

    bool listed(int rid, hts_pos_t pos) const {
        const auto key = make_key(rid, static_cast<int>(pos + 1));
        return (options_.positions_file.empty() ||
                positions_to_keep_.contains(key)) &&
               (options_.exclude_positions_file.empty() ||
                !positions_to_exclude_.contains(key));
    }

    bool keep(bcf1_t* record, bcf_hdr_t* header) const {
        if (!active_) {
            return true;
        }
        if (record->rid < 0) {
            return false;
        }
        const std::string chromosome =
            bcf_hdr_id2name(header, record->rid);
        const int position = record->pos + 1;

        if (!options_.chromosomes_to_keep.empty() &&
            options_.chromosomes_to_keep.find(chromosome) ==
                options_.chromosomes_to_keep.end()) {
            return false;
        }
        if (!options_.chromosomes_to_exclude.empty() &&
            options_.chromosomes_to_exclude.find(chromosome) !=
                options_.chromosomes_to_exclude.end()) {
            return false;
        }
        if (options_.start_position != -1 &&
            position < options_.start_position) {
            return false;
        }
        if (options_.end_position != std::numeric_limits<int>::max() &&
            position > options_.end_position) {
            return false;
        }

        if (!listed(record->rid, record->pos)) {
            return false;
        }
        if (!options_.bed_file.empty()) {
            bcf_unpack(record, BCF_UN_STR);
            int variant_end = position;
            for (int allele = 0; allele < record->n_allele; ++allele) {
                variant_end = std::max(
                    variant_end,
                    position +
                        static_cast<int>(
                            std::string(record->d.allele[allele]).size()) -
                        1);
            }
            const bool overlaps = overlaps_bed(
                record->rid, position, variant_end);
            if (overlaps == options_.bed_exclude) {
                return false;
            }
        }
        return true;
    }

private:
    static uint64_t make_key(int rid, int position) {
        return (static_cast<uint64_t>(static_cast<uint32_t>(rid)) << 32) |
               static_cast<uint32_t>(position);
    }

    static void load_positions(
        const std::string& path, bcf_hdr_t* header,
        std::unordered_set<uint64_t>& output) {
        vcftools_ng::input::for_each_position(
            path, [&](const std::string& chromosome, int position) {
                const int rid = bcf_hdr_name2id(header, chromosome.c_str());
                if (rid >= 0) {
                    output.insert(make_key(rid, position));
                }
            });
    }

    void load_bed(const std::string& path, bcf_hdr_t* header) {
        if (path.empty()) {
            return;
        }
        std::ifstream input(path);
        if (!input) {
            fail("Could not open BED file: " + path);
        }
        bed_intervals_.resize(header->n[BCF_DT_CTG]);
        bed_prefix_max_end_.resize(header->n[BCF_DT_CTG]);

        std::string line;
        std::getline(input, line);
        while (std::getline(input, line)) {
            std::istringstream fields(line);
            std::string chromosome;
            int start = 0;
            int end = 0;
            if (!(fields >> chromosome >> start >> end)) {
                continue;
            }
            const int rid = bcf_hdr_name2id(header, chromosome.c_str());
            if (rid >= 0) {
                bed_intervals_[rid].emplace_back(start, end);
            }
        }

        for (std::size_t rid = 0; rid < bed_intervals_.size(); ++rid) {
            auto& intervals = bed_intervals_[rid];
            std::sort(intervals.begin(), intervals.end());
            auto& prefix = bed_prefix_max_end_[rid];
            prefix.reserve(intervals.size());
            int maximum_end = std::numeric_limits<int>::min();
            for (const auto& interval : intervals) {
                maximum_end = std::max(maximum_end, interval.second);
                prefix.push_back(maximum_end);
            }
        }
    }

    bool overlaps_bed(int rid, int variant_start, int variant_end) const {
        if (rid < 0 ||
            static_cast<std::size_t>(rid) >= bed_intervals_.size()) {
            return false;
        }
        const auto& intervals = bed_intervals_[rid];
        const auto first_not_before_end = std::lower_bound(
            intervals.begin(), intervals.end(), variant_end,
            [](const std::pair<int, int>& interval, int end) {
                return interval.first < end;
            });
        if (first_not_before_end == intervals.begin()) {
            return false;
        }
        const std::size_t last_candidate =
            static_cast<std::size_t>(
                std::distance(intervals.begin(), first_not_before_end) - 1);
        return bed_prefix_max_end_[rid][last_candidate] >= variant_start;
    }

    const Options& options_;
    bool active_;
    std::unordered_set<uint64_t> positions_to_keep_;
    std::unordered_set<uint64_t> positions_to_exclude_;
    std::vector<std::vector<std::pair<int, int>>> bed_intervals_;
    std::vector<std::vector<int>> bed_prefix_max_end_;
};

struct Scratch {
    int32_t* gt = nullptr;
    int gt_capacity = 0;
    int32_t* dp = nullptr;
    int dp_capacity = 0;
    int32_t* gq = nullptr;
    int gq_capacity = 0;
    char** ft = nullptr;
    int ft_capacity = 0;
    std::vector<uint8_t> genotype_filtered;
    std::vector<std::vector<uint32_t>> population_homozygotes;
    std::vector<std::vector<uint32_t>> population_heterozygotes;
    kstring_t recode_buffer{0, 0, nullptr};

    ~Scratch() {
        std::free(gt);
        std::free(dp);
        std::free(gq);
        if (ft != nullptr) {
            std::free(ft[0]);
            std::free(ft);
        }
        std::free(recode_buffer.s);
    }
};

class AlleleCounts {
public:
    using value_type = uint32_t;
    using iterator = value_type*;
    using const_iterator = const value_type*;

    void assign(std::size_t count, value_type value) {
        size_ = count;
        if (count <= inline_values_.size()) {
            std::fill(
                inline_values_.begin(), inline_values_.end(), value);
            overflow_.clear();
        } else {
            overflow_.assign(count, value);
        }
    }

    std::size_t size() const noexcept {
        return size_;
    }

    value_type& operator[](std::size_t index) noexcept {
        return data()[index];
    }

    const value_type& operator[](std::size_t index) const noexcept {
        return data()[index];
    }

    iterator begin() noexcept {
        return data();
    }

    iterator end() noexcept {
        return data() + size_;
    }

    const_iterator begin() const noexcept {
        return data();
    }

    const_iterator end() const noexcept {
        return data() + size_;
    }

private:
    value_type* data() noexcept {
        return size_ <= inline_values_.size()
                   ? inline_values_.data()
                   : overflow_.data();
    }

    const value_type* data() const noexcept {
        return size_ <= inline_values_.size()
                   ? inline_values_.data()
                   : overflow_.data();
    }

    std::array<value_type, 2> inline_values_{};
    std::vector<value_type> overflow_;
    std::size_t size_ = 0;
};

struct SiteResult {
    bool kept = false;
    std::string chrom;
    int64_t pos = 0;
    std::vector<std::string> alleles;
    AlleleCounts allele_counts;
    uint32_t non_missing_chromosomes = 0;
    uint32_t n_data = 0;
    uint32_t n_genotype_filtered = 0;
    uint32_t n_missing = 0;
    vcftools_ng::DepthAccumulator depth_sums;
    double quality = -1.0;
    bool fully_diploid = true;
    bool heterozygosity_eligible = false;
    double expected_homozygosity = 0.0;
    uint32_t hwe_hom_ref = 0;
    uint32_t hwe_hets = 0;
    uint32_t hwe_hom_alt = 0;
    bool fst_eligible = false;
    double fst_sum_a = 0.0;
    double fst_sum_all = 0.0;
    double fst = std::numeric_limits<double>::quiet_NaN();
    bcf1_t* output_record = nullptr;
    std::string recode_line;
};

enum IndividualState : uint8_t {
    kGenotypeFiltered = 1U << 0,
    kFirstAlleleMissing = 1U << 1,
    kCompleteDiploidGenotype = 1U << 2,
    kObservedHomozygote = 1U << 3,
};

// Three bit planes per site: complete calls, one reference copy and
// two reference copies. The final word is zero padded in every plane.
void pack_ld_genotypes(std::vector<std::uint64_t>& bits,
                       const int8_t* dosage, std::size_t samples) {
    const std::size_t words = (samples + 63) / 64;
    bits.resize(words * 3);
    for (std::size_t word = 0; word < words; ++word) {
        std::uint64_t valid = 0, one = 0, two = 0;
        const std::size_t begin = word * 64;
        const std::size_t end = std::min(begin + 64, samples);
        for (std::size_t i = begin; i < end; ++i) {
            const auto shift = i - begin;
            valid |= std::uint64_t(dosage[i] >= 0) << shift;
            one |= std::uint64_t(dosage[i] == 1) << shift;
            two |= std::uint64_t(dosage[i] == 2) << shift;
        }
        bits[word] = valid;
        bits[words + word] = one;
        bits[words * 2 + word] = two;
    }
}

struct BatchAnalysisPayload {
    std::size_t sample_count = 0;
    std::vector<uint8_t> individual_state;
    std::vector<int32_t> individual_depth;
    std::vector<int8_t> genotype_dosage;
    std::vector<std::vector<std::uint64_t>> ld_bits;

    void reset(std::size_t row_count, std::size_t selected_samples,
               const Options& options) {
        sample_count = selected_samples;
        const std::size_t cell_count = row_count * sample_count;
        if (options.output_individual_missingness ||
            options.output_heterozygosity) {
            individual_state.assign(cell_count, 0);
        }
        if (options.output_individual_depth) {
            individual_depth.assign(cell_count, -1);
        }
        if (options.output_genotype_r2 || options.output_pca) {
            genotype_dosage.assign(cell_count, -1);
        }
    }

    uint8_t* state_row(std::size_t row) {
        return individual_state.empty()
                   ? nullptr
                   : individual_state.data() + row * sample_count;
    }

    int32_t* depth_row(std::size_t row) {
        return individual_depth.empty()
                   ? nullptr
                   : individual_depth.data() + row * sample_count;
    }

    int8_t* dosage_row(std::size_t row) {
        return genotype_dosage.empty()
                   ? nullptr
                   : genotype_dosage.data() + row * sample_count;
    }
};

class ThinSelector {
public:
    explicit ThinSelector(int minimum_distance)
        : minimum_distance_(minimum_distance) {}

    bool keep(const SiteResult& result) {
        if (minimum_distance_ < 1) {
            return true;
        }
        if (result.chrom == chromosome_ &&
            result.pos - position_ < minimum_distance_) {
            return false;
        }
        chromosome_ = result.chrom;
        position_ = result.pos;
        return true;
    }

private:
    int minimum_distance_;
    std::string chromosome_;
    int64_t position_ = 0;
};

int legacy_scalar_value(const int32_t* values, int count, int sample,
                        int sample_count) {
    if (count <= 0) {
        return -1;
    }
    const int stride = count / sample_count;
    if (stride <= 0) {
        return -1;
    }
    const int32_t value = values[sample * stride];
    if (value == bcf_int32_missing || value == bcf_int32_vector_end) {
        return -1;
    }
    return value;
}

bool passes_site_filter_flags(const Options& options, bcf_hdr_t* header,
                               bcf1_t* record) {
    if (!options.remove_all_filtered_sites &&
        options.site_filters_to_keep.empty() &&
        options.site_filters_to_remove.empty()) {
        return true;
    }

    if (!options.site_filters_to_keep.empty()) {
        bool keep = false;
        for (int index = 0; index < record->d.n_flt; ++index) {
            const char* name = bcf_hdr_int2id(
                header, BCF_DT_ID, record->d.flt[index]);
            if (name != nullptr &&
                options.site_filters_to_keep.contains(name)) {
                keep = true;
                break;
            }
        }
        if (!keep) {
            return false;
        }
    }

    if (record->d.n_flt > 0) {
        const char* first = bcf_hdr_int2id(
            header, BCF_DT_ID, record->d.flt[0]);
        if (first != nullptr && std::string_view(first) == "PASS") {
            return true;
        }
    }
    if (options.remove_all_filtered_sites && record->d.n_flt > 0) {
        return false;
    }
    for (int index = 0; index < record->d.n_flt; ++index) {
        const char* name = bcf_hdr_int2id(
            header, BCF_DT_ID, record->d.flt[index]);
        if (name != nullptr &&
            options.site_filters_to_remove.contains(name)) {
            return false;
        }
    }
    return true;
}

bool info_flag_present(bcf_hdr_t* header, bcf1_t* record,
                       const std::string& name) {
    return bcf_get_info(header, record, name.c_str()) != nullptr;
}

bool passes_info_flags(const Options& options, bcf_hdr_t* header,
                       bcf1_t* record) {
    if (!options.info_flags_to_keep.empty()) {
        bool keep = false;
        for (const auto& name : options.info_flags_to_keep) {
            if (info_flag_present(header, record, name)) {
                keep = true;
                break;
            }
        }
        if (!keep) {
            return false;
        }
    }
    for (const auto& name : options.info_flags_to_remove) {
        if (info_flag_present(header, record, name)) {
            return false;
        }
    }
    return true;
}

void validate_info_flag_filters(const Options& options, bcf_hdr_t* header) {
    const auto validate = [header](const std::string& name) {
        const int id = bcf_hdr_id2int(
            header, BCF_DT_ID, name.c_str());
        if (!bcf_hdr_idinfo_exists(header, BCF_HL_INFO, id) ||
            bcf_hdr_id2type(header, BCF_HL_INFO, id) != BCF_HT_FLAG) {
            fail("Using INFO flag filtering on non-Flag type " + name +
                 " will not work correctly");
        }
    };
    for (const auto& name : options.info_flags_to_keep) {
        validate(name);
    }
    for (const auto& name : options.info_flags_to_remove) {
        validate(name);
    }
}

bool genotype_filter_matches(
    std::string_view value,
    const std::set<std::string, std::less<>>& filters,
    bool remove_all) {
    std::string_view first;
    bool have_first = false;
    std::size_t start = 0;
    while (start <= value.size()) {
        const std::size_t end = value.find(';', start);
        const std::string_view token = value.substr(
            start, end == std::string_view::npos
                       ? value.size() - start
                       : end - start);
        if (!token.empty() && token != ".") {
            if (!have_first) {
                first = token;
                have_first = true;
            }
            if (!remove_all && filters.contains(token)) {
                return true;
            }
        }
        if (end == std::string_view::npos) {
            break;
        }
        start = end + 1;
    }
    return remove_all && have_first && first != "PASS";
}

bool is_legacy_indel(const bcf1_t* record) {
    const std::size_t ref_length = std::string(record->d.allele[0]).size();
    if (ref_length != 1) {
        return true;
    }
    for (int allele = 1; allele < record->n_allele; ++allele) {
        if (std::string(record->d.allele[allele]).size() != ref_length) {
            return true;
        }
    }
    return false;
}

struct FstContribution {
    double sum_a = 0.0;
    double sum_all = 0.0;
    double fst = std::numeric_limits<double>::quiet_NaN();
};

FstContribution calculate_fst(
    const std::vector<std::vector<uint32_t>>& homozygotes,
    const std::vector<std::vector<uint32_t>>& heterozygotes,
    std::size_t allele_count) {
    const std::size_t population_count = homozygotes.size();
    std::vector<double> n(population_count, 0.0);
    std::vector<std::vector<double>> p(
        population_count, std::vector<double>(allele_count, 0.0));
    std::vector<double> pbar(allele_count, 0.0);
    std::vector<double> hbar(allele_count, 0.0);
    std::vector<double> ssqr(allele_count, 0.0);
    double sum_nsqr = 0.0;

    for (std::size_t population = 0;
         population < population_count; ++population) {
        for (std::size_t allele = 0; allele < allele_count; ++allele) {
            n[population] +=
                homozygotes[population][allele] +
                0.5 * heterozygotes[population][allele];
            p[population][allele] =
                heterozygotes[population][allele] +
                2 * homozygotes[population][allele];
            pbar[allele] += p[population][allele];
            hbar[allele] +=
                heterozygotes[population][allele];
        }
        for (std::size_t allele = 0; allele < allele_count; ++allele) {
            p[population][allele] /= (2.0 * n[population]);
        }
        sum_nsqr += n[population] * n[population];
    }

    const double n_sum =
        std::accumulate(n.begin(), n.end(), 0.0);
    const double nbar = n_sum / population_count;
    for (std::size_t allele = 0; allele < allele_count; ++allele) {
        pbar[allele] /= (n_sum * 2.0);
        hbar[allele] /= n_sum;
    }
    for (std::size_t allele = 0; allele < allele_count; ++allele) {
        for (std::size_t population = 0;
             population < population_count; ++population) {
            ssqr[allele] +=
                n[population] *
                (p[population][allele] - pbar[allele]) *
                (p[population][allele] - pbar[allele]);
        }
        ssqr[allele] /=
            ((population_count - 1.0) * nbar);
    }
    const double nc =
        (n_sum - (sum_nsqr / n_sum)) /
        (population_count - 1.0);
    const double r = static_cast<double>(population_count);

    FstContribution result;
    for (std::size_t allele = 0; allele < allele_count; ++allele) {
        const double a =
            (ssqr[allele] -
             (pbar[allele] * (1.0 - pbar[allele]) -
              (((r - 1.0) * ssqr[allele]) / r) -
              (hbar[allele] / 4.0)) /
                 (nbar - 1.0)) *
            nbar / nc;
        const double b =
            (pbar[allele] * (1.0 - pbar[allele]) -
             (ssqr[allele] * (r - 1.0) / r) -
             hbar[allele] *
                 (((2.0 * nbar) - 1.0) / (4.0 * nbar))) *
            nbar / (nbar - 1.0);
        const double c = hbar[allele] / 2.0;
        if (!std::isnan(a) && !std::isnan(b) &&
            !std::isnan(c)) {
            result.sum_a += a;
            result.sum_all += a + b + c;
        }
    }
    result.fst = result.sum_a / result.sum_all;
    return result;
}

extern "C" void dgeev_(
    char* jobvl, char* jobvr, int* n, double* a, int* lda,
    double* wr, double* wi, double* vl, int* ldvl, double* vr,
    int* ldvr, double* work, int* lwork, int* info);

auto pca_solver() -> decltype(&dgeev_) {
#ifdef VCFTOOLS_NG_LAPACK_SONAME
    // Keep the runtime loaded for the lifetime of its function pointer.
    // No BLAS constructors can start a worker pool before main() this way.
    static const auto solve = [] {
        void* library = dlopen(VCFTOOLS_NG_LAPACK_SONAME, RTLD_NOW | RTLD_LOCAL);
        if (!library) {
            fail(std::string("Cannot load LAPACK for PCA: ") + dlerror());
        }
        dlerror();
        void* symbol = dlsym(library, "dgeev_");
        if (const char* error = dlerror()) {
            fail(std::string("Cannot resolve LAPACK dgeev_ for PCA: ") + error);
        }
        return reinterpret_cast<decltype(&dgeev_)>(symbol);
    }();
    return solve;
#else
    return &dgeev_;
#endif
}

struct EigenResult {
    std::vector<double> real;
    std::vector<double> imaginary;
    std::vector<double> vectors;
};

EigenResult legacy_dgeev(
    const std::vector<double>& row_major_matrix, int dimension) {
    EigenResult result{
        std::vector<double>(dimension),
        std::vector<double>(dimension),
        std::vector<double>(
            static_cast<std::size_t>(dimension) * dimension)};
    std::vector<double> column_major(
        static_cast<std::size_t>(dimension) * dimension);
    for (int row = 0; row < dimension; ++row) {
        for (int column = 0; column < dimension; ++column) {
            column_major[row + column * dimension] =
                row_major_matrix[
                    static_cast<std::size_t>(row) * dimension +
                    column];
        }
    }
    char jobvl = 'N';
    char jobvr = 'V';
    int leading_dimension = dimension;
    int left_leading_dimension = dimension;
    int right_leading_dimension = dimension;
    std::vector<double> left_vectors(
        static_cast<std::size_t>(dimension) * dimension);
    std::vector<double> work(
        static_cast<std::size_t>(4) * dimension);
    int work_size = 4 * dimension;
    int info = 0;
    pca_solver()(
        &jobvl, &jobvr, &dimension, column_major.data(),
        &leading_dimension, result.real.data(),
        result.imaginary.data(), left_vectors.data(),
        &left_leading_dimension, result.vectors.data(),
        &right_leading_dimension, work.data(), &work_size, &info);
    if (info != 0) {
        fail("LAPACK dgeev failed with status " + std::to_string(info));
    }

    std::vector<double> magnitude(dimension);
    for (int index = 0; index < dimension; ++index) {
        magnitude[index] =
            result.real[index] * result.real[index] +
            result.imaginary[index] * result.imaginary[index];
    }
    for (int pass = 0; pass < dimension; ++pass) {
        for (int index = 0; index < dimension - 1; ++index) {
            if (std::fabs(magnitude[index]) <
                std::fabs(magnitude[index + 1])) {
                std::swap(magnitude[index], magnitude[index + 1]);
                std::swap(result.real[index], result.real[index + 1]);
                std::swap(
                    result.imaginary[index],
                    result.imaginary[index + 1]);
                for (int row = 0; row < dimension; ++row) {
                    std::swap(
                        result.vectors[
                            row + index * dimension],
                        result.vectors[
                            row + (index + 1) * dimension]);
                }
            }
        }
    }
    return result;
}

void mask_filtered_genotypes(bcf_hdr_t* header, bcf1_t* record,
                             const std::vector<uint8_t>& genotype_filtered,
                             int32_t* genotypes, int genotype_count,
                             int sample_count, int max_ploidy) {
    if (genotype_count <= 0 || max_ploidy <= 0) {
        return;
    }
    for (int sample = 0; sample < sample_count; ++sample) {
        if (!genotype_filtered[sample]) {
            continue;
        }
        const int base = sample * max_ploidy;
        for (int copy = 0; copy < max_ploidy; ++copy) {
            if (genotypes[base + copy] == bcf_int32_vector_end) {
                break;
            }
            genotypes[base + copy] = bcf_gt_missing;
        }
    }
    if (bcf_update_genotypes(
            header, record, genotypes, genotype_count) != 0) {
        fail("Could not mask filtered genotypes");
    }
}

void remove_info_column(std::string& line) {
    std::size_t field_start = 0;
    for (int field = 0; field < 7; ++field) {
        field_start = line.find('\t', field_start);
        if (field_start == std::string::npos) {
            fail("Could not locate INFO column in recoded VCF record");
        }
        ++field_start;
    }
    const std::size_t field_end = line.find('\t', field_start);
    if (field_end == std::string::npos) {
        const std::size_t newline = line.find('\n', field_start);
        line.replace(
            field_start,
            (newline == std::string::npos ? line.size() : newline) -
                field_start,
            ".");
    } else {
        line.replace(field_start, field_end - field_start, ".");
    }
}

void sort_filter_column(std::string& line) {
    std::size_t field_start = 0;
    for (int field = 0; field < 6; ++field) {
        field_start = line.find('\t', field_start);
        if (field_start == std::string::npos) {
            fail("Could not locate FILTER column in recoded VCF record");
        }
        ++field_start;
    }
    const std::size_t field_end = line.find('\t', field_start);
    if (field_end == std::string::npos) {
        fail("Could not locate end of FILTER column");
    }
    const std::string_view filter(
        line.data() + field_start, field_end - field_start);
    if (filter == "." || filter.find(';') == std::string_view::npos) {
        return;
    }

    std::vector<std::string> names;
    std::size_t start = 0;
    while (start <= filter.size()) {
        const std::size_t end = filter.find(';', start);
        names.emplace_back(filter.substr(
            start, end == std::string_view::npos
                       ? filter.size() - start
                       : end - start));
        if (end == std::string_view::npos) {
            break;
        }
        start = end + 1;
    }
    std::sort(names.begin(), names.end());
    std::string sorted = names.front();
    for (std::size_t index = 1; index < names.size(); ++index) {
        sorted.push_back(';');
        sorted += names[index];
    }
    line.replace(field_start, field_end - field_start, sorted);
}

// Original prints the last byte of a generic BCF string and writes
// unmasked missing alleles in diploid GT fields as "-1". Preserve the
// order of these conversions, including NULs and varying FORMAT layouts.
std::size_t bcf_sample_start(std::string_view line) {
    std::size_t start = 0;
    for (int column = 0; column < 9; ++column) {
        const auto tab = line.find('\t', start);
        if (tab == std::string_view::npos) {
            return line.size();
        }
        start = tab + 1;
    }
    return start;
}

std::size_t bcf_field_end(std::string_view line, std::size_t start) {
    while (start < line.size() && line[start] != ':' &&
           line[start] != '\t' && line[start] != '\n') {
        ++start;
    }
    return start;
}

std::string apply_original_bcf_string_format_quirk(
    bcf_hdr_t* header, bcf1_t* record, std::string_view text) {
    bcf_unpack(record, BCF_UN_FMT);
    std::vector<const bcf_fmt_t*> formats(record->n_fmt, nullptr);
    bool any = false;
    for (int index = 0; index < record->n_fmt; ++index) {
        const int id = record->d.fmt[index].id;
        const char* name = bcf_hdr_int2id(header, BCF_DT_ID, id);
        if (name && std::strcmp(name, "GT") != 0 && std::strcmp(name, "FT") != 0 &&
            bcf_hdr_id2type(header, BCF_HL_FMT, id) == BCF_HT_STR) {
            formats[index] = &record->d.fmt[index];
            any = true;
        }
    }
    if (!any) {
        return std::string(text);
    }

    // Copy runs from the HTSlib buffer once. Replacing each sample in
    // place repeatedly moved the entire tail of wide records.
    std::string line;
    line.reserve(text.size());
    std::size_t copied = 0;
    std::size_t start = bcf_sample_start(text);
    int sample = 0;
    std::size_t field = 0;
    while (start < text.size() && sample < bcf_hdr_nsamples(header)) {
        const auto end = bcf_field_end(text, start);
        if (field < formats.size() && formats[field]) {
            const auto& format = *formats[field];
            char last = '\0';
            if (format.p && format.size > 0) {
                last = reinterpret_cast<const char*>(format.p)[
                    (static_cast<std::size_t>(sample) + 1) * format.size - 1];
            }
            line.append(text.data() + copied, start - copied);
            line.push_back(last);
            copied = end;
        }
        if (end == text.size() || text[end] == '\n') {
            break;
        }
        if (text[end] == ':') {
            ++field;
        } else {
            ++sample;
            field = 0;
        }
        start = end + 1;
    }
    line.append(text.data() + copied, text.size() - copied);
    return line;
}

void apply_original_bcf_missing_gt_quirk(
    bcf_hdr_t* header, bcf1_t* record,
    const std::vector<uint8_t>& genotype_filtered,
    const std::vector<int>& selected_samples,
    std::string& line) {
    int genotype_index = -1;
    for (int index = 0; index < record->n_fmt; ++index) {
        const char* name = bcf_hdr_int2id(
            header, BCF_DT_ID, record->d.fmt[index].id);
        if (name && std::strcmp(name, "GT") == 0) {
            genotype_index = index;
            break;
        }
    }
    if (genotype_index < 0) {
        return;
    }

    std::vector<std::size_t> missing_alleles;
    std::size_t start = bcf_sample_start(line);
    const auto stop = std::min(line.size(), line.find('\n', start));
    for (int sample : selected_samples) {
        if (start >= stop) {
            break;
        }
        if (!genotype_filtered[sample]) {
            int field = 0;
            while (field < genotype_index) {
                start = bcf_field_end(line, start);
                if (start >= stop || line[start] != ':') {
                    break;
                }
                ++start;
                ++field;
            }
            if (field == genotype_index) {
                const auto end = bcf_field_end(line, start);
                if (end - start > 1) {
                    for (auto pos = start; pos < end; ++pos) {
                        if (line[pos] == '.') {
                            missing_alleles.push_back(pos);
                        }
                    }
                }
            }
        }
        const auto tab = line.find('\t', start);
        if (tab >= stop) {
            break;
        }
        start = tab + 1;
    }
    if (missing_alleles.empty()) {
        return;
    }
    // Expand backwards once, even on sites missing hundreds of alleles.
    auto end = line.size();
    line.resize(end + missing_alleles.size());
    for (auto i = missing_alleles.size(); i > 0; --i) {
        const auto pos = missing_alleles[i - 1];
        std::memmove(line.data() + pos + 1 + i,
                     line.data() + pos + 1, end - pos - 1);
        line[pos + i - 1] = '-';
        line[pos + i] = '1';
        end = pos;
    }
}

std::string format_recode_line(const Options& options, bcf_hdr_t* header,
                               bcf1_t* record, Scratch& scratch,
                               const std::vector<uint8_t>& genotype_filtered,
                               const std::vector<int>& selected_samples) {
    scratch.recode_buffer.l = 0;
    if (vcf_format1(header, record, &scratch.recode_buffer) != 0) {
        fail("Could not format recoded VCF record");
    }
    const std::string_view text(scratch.recode_buffer.s, scratch.recode_buffer.l);
    std::string line = options.input_bcf
        ? apply_original_bcf_string_format_quirk(header, record, text)
        : std::string(text);
    if (record->d.n_flt > 1) {
        sort_filter_column(line);
    }
    if (options.input_bcf) {
        apply_original_bcf_missing_gt_quirk(
            header, record, genotype_filtered,
            selected_samples, line);
    }
    if (!options.recode_info_all) {
        remove_info_column(line);
    }
    if (line.empty() || line.back() != '\n') {
        line.push_back('\n');
    }
    return line;
}

void clear_info_fields(bcf_hdr_t* header, bcf1_t* record) {
    bcf_unpack(record, BCF_UN_INFO);
    std::vector<int> ids;
    ids.reserve(record->n_info);
    for (int index = 0; index < record->n_info; ++index) {
        ids.push_back(record->d.info[index].key);
    }
    for (const int id : ids) {
        const char* key = bcf_hdr_int2id(header, BCF_DT_ID, id);
        if (key == nullptr) {
            continue;
        }
        const int type =
            bcf_hdr_id2type(header, BCF_HL_INFO, id);
        if (bcf_update_info(
                header, record, key, nullptr, 0, type) != 0) {
            fail("Could not remove INFO field " + std::string(key));
        }
    }
}

// Count a verified, biallelic GT vector. Any other code, including
// vector-end padding for non-diploids, goes through the ordinary decoder.
// A phased missing second allele affects .lmiss but never allele counts.
bool diploid_counts(const int32_t* gt, int samples, bool legacy_missing, SiteResult& result) {
    std::uint32_t ref = 0, alt = 0, phased_missing = 0;
    unsigned invalid = 0;
    for (int i = 0; i < samples; ++i) {
        const auto a = static_cast<unsigned>(gt[i * 2]);
        const auto b = static_cast<unsigned>(gt[i * 2 + 1]);
        invalid |= (a > 5) | (b > 5);
        ref += ((a >> 1) == 1) + ((b >> 1) == 1);
        alt += ((a >> 1) == 2) + ((b >> 1) == 2);
        phased_missing += b == 1;
    }
    if (invalid) {
        return false;
    }
    result.allele_counts.assign(2, 0);
    result.allele_counts[0] = ref;
    result.allele_counts[1] = alt;
    result.non_missing_chromosomes = ref + alt;
    result.n_data = static_cast<std::uint32_t>(samples) * 2u -
                    (legacy_missing ? phased_missing : 0u);
    result.n_missing = result.n_data - result.non_missing_chromosomes;
    return true;
}

SiteResult process_site(const Options& options,
                        const QueryPlan& plan,
                        const SiteSelector& selector,
                        const SampleSelection& samples,
                        bcf_hdr_t* header,
                        bcf_hdr_t* worker_output_header,
                        bcf1_t* record,
                        Scratch& scratch,
                        uint8_t* individual_state,
                        int32_t* individual_depth,
                        int8_t* genotype_dosage, bool simple_bcf = false) {
    SiteResult result;
    if (!selector.keep(record, header)) {
        return result;
    }
    bcf_unpack(record, BCF_UN_STR | BCF_UN_FLT);

    if (!passes_site_filter_flags(options, header, record) ||
        !passes_info_flags(options, header, record)) {
        return result;
    }

    if (record->n_allele < options.min_alleles ||
        record->n_allele > options.max_alleles) {
        return result;
    }

    const bool indel = is_legacy_indel(record);
    if ((options.remove_indels && indel) ||
        (options.keep_only_indels && !indel)) {
        return result;
    }

    const double quality =
        bcf_float_is_missing(record->qual) ? -1.0 : record->qual;
    if (options.min_qual >= 0.0 && quality < options.min_qual) {
        return result;
    }

    const int sample_count = bcf_hdr_nsamples(header);
    int gt_count = -1;
    int max_ploidy = 0;
    if (plan.need_gt) {
        gt_count = bcf_get_genotypes(
            header, record, &scratch.gt, &scratch.gt_capacity);
        if (gt_count <= 0 || sample_count == 0 ||
            gt_count % sample_count != 0) {
            fail("GT field required at " +
                 std::string(bcf_hdr_id2name(header, record->rid)) + ":" +
                 std::to_string(record->pos + 1));
        }
        max_ploidy = gt_count / sample_count;
    }

    const auto set_position = [&] {
        const char* chromosome =
            record->rid >= 0
                ? bcf_hdr_id2name(header, record->rid)
                : nullptr;
        if (chromosome == nullptr) {
            fail(
                "Variant chromosome is absent from the parsed VCF/BCF "
                "header; use the ordered stream backend or add complete "
                "##contig declarations");
        }
        result.chrom = chromosome;
        result.pos = record->pos + 1;
    };

    // The LD bitsets use the count of reference copies for complete
    // diploids only. BatchAnalysisPayload initializes other dosages to -1.
    // Wider rows use the general ploidy checks, including selected samples.
    if (plan.ld_dosage_only && max_ploidy == 2 && genotype_dosage) {
        set_position();
        const auto& indices = samples.indices();
        for (std::size_t i = 0; i < indices.size(); ++i) {
            const int32_t* gt = scratch.gt + 2 * indices[i];
            if (gt[0] != bcf_int32_vector_end &&
                gt[1] != bcf_int32_vector_end &&
                !bcf_gt_is_missing(gt[0]) && !bcf_gt_is_missing(gt[1])) {
                genotype_dosage[i] = static_cast<int8_t>(
                    (bcf_gt_allele(gt[0]) == 0) + (bcf_gt_allele(gt[1]) == 0));
            }
        }
        result.kept = true;
        return result;
    }

    int dp_count = -1;
    if (plan.need_dp) {
        dp_count = bcf_get_format_int32(
            header, record, "DP", &scratch.dp, &scratch.dp_capacity);
    }

    if (simple_bcf && max_ploidy == 2 && record->n_allele == 2 &&
        record->n_sample == static_cast<unsigned>(sample_count) &&
        (!plan.need_dp || dp_count == sample_count) &&
        diploid_counts(scratch.gt, sample_count, options.output_missing_site, result)) {
        if (plan.need_dp) {
            for (int i = 0; i < sample_count; ++i) {
                const int32_t dp = scratch.dp[i];
                if (dp >= 0) {
                    result.depth_sums.add(static_cast<std::uint32_t>(dp));
                }
            }
        }
        set_position();
        if (plan.need_allele_strings) {
            result.alleles.reserve(2);
            result.alleles.emplace_back(record->d.allele[0]);
            result.alleles.emplace_back(record->d.allele[1]);
        }
        result.kept = true;
        return result;
    }
    int gq_count = -1;
    if (plan.need_gq) {
        gq_count = bcf_get_format_int32(
            header, record, "GQ", &scratch.gq, &scratch.gq_capacity);
    }

    int ft_count = -1;
    if (plan.need_ft) {
        ft_count = bcf_get_format_string(
            header, record, "FT", &scratch.ft, &scratch.ft_capacity);
    }

    if (plan.need_gt) {
        result.allele_counts.assign(record->n_allele, 0);
    }
    if (samples.population_count() > 0) {
        scratch.population_homozygotes.resize(
            samples.population_count());
        scratch.population_heterozygotes.resize(
            samples.population_count());
        for (std::size_t population = 0;
             population < samples.population_count(); ++population) {
            scratch.population_homozygotes[population].assign(
                record->n_allele, 0);
            scratch.population_heterozygotes[population].assign(
                record->n_allele, 0);
        }
    }
    scratch.genotype_filtered.assign(sample_count, 0);
    auto& genotype_filtered = scratch.genotype_filtered;

    double raw_depth_sum = 0.0;
    uint32_t total_ploidy_for_filter = 0;
    int hwe_hom_ref = 0;
    int hwe_hets = 0;
    int hwe_hom_alt = 0;
    result.fully_diploid = true;
    for (std::size_t selected_index = 0;
         selected_index < samples.indices().size(); ++selected_index) {
        const int sample = samples.indices()[selected_index];
        const int depth = plan.need_dp
                              ? legacy_scalar_value(
                                    scratch.dp, dp_count, sample,
                                    sample_count)
                              : -1;
        if (plan.mean_depth_filter_active && depth >= 0) {
            raw_depth_sum += depth;
        }
        if (options.min_gq > 0.0 && gq_count > 0) {
            const int quality_value = legacy_scalar_value(
                scratch.gq, gq_count, sample, sample_count);
            if (quality_value < options.min_gq) {
                genotype_filtered[sample] = true;
            }
        }

        if ((options.min_dp > 0 ||
             options.max_dp != std::numeric_limits<int>::max()) &&
            dp_count > 0) {
            if (depth < options.min_dp || depth > options.max_dp) {
                genotype_filtered[sample] = true;
            }
        }
        if (ft_count > sample && scratch.ft != nullptr &&
            genotype_filter_matches(
                scratch.ft[sample], options.genotype_filters_to_remove,
                options.remove_all_filtered_genotypes)) {
            genotype_filtered[sample] = true;
        }
        if (plan.need_dp && !genotype_filtered[sample] && depth >= 0) {
            if (individual_depth != nullptr) {
                individual_depth[selected_index] = depth;
            }
            result.depth_sums.add(static_cast<std::uint32_t>(depth));
        }
        if (!plan.need_gt) {
            continue;
        }

        const int base = sample * max_ploidy;
        int actual_ploidy = 0;
        for (int copy = 0; copy < max_ploidy; ++copy) {
            if (scratch.gt[base + copy] == bcf_int32_vector_end) {
                break;
            }
            ++actual_ploidy;
        }
        if (actual_ploidy > 2) {
            fail(
                "Polyploid genotype is not supported by "
                "VCFtools compatibility mode at " +
                std::string(
                    bcf_hdr_id2name(header, record->rid)) +
                ":" + std::to_string(record->pos + 1));
        }
        total_ploidy_for_filter += actual_ploidy;

        if (genotype_filtered[sample]) {
            ++result.n_genotype_filtered;
            if (individual_state != nullptr) {
                individual_state[selected_index] |=
                    kGenotypeFiltered;
            }
            continue;
        }
        if (actual_ploidy != 2) {
            result.fully_diploid = false;
        }

        const int legacy_copies = std::min(actual_ploidy, 2);
        result.n_data += legacy_copies;
        for (int copy = 0; copy < legacy_copies; ++copy) {
            const int32_t encoded = scratch.gt[base + copy];
            if (bcf_gt_is_missing(encoded)) {
                ++result.n_missing;
                continue;
            }
            const int allele = bcf_gt_allele(encoded);
            if (allele >= 0 && allele < record->n_allele) {
                ++result.allele_counts[allele];
                ++result.non_missing_chromosomes;
            }
        }
        if (options.output_missing_site && legacy_copies >= 2) {
            const int32_t second = scratch.gt[base + 1];
            if (bcf_gt_is_missing(second) &&
                bcf_gt_is_phased(second)) {
                // Original's .lmiss writer interprets a phased missing
                // second allele as its haploid sentinel (OVI-011). Keep the
                // quirk local to site-missingness counters: filters and
                // allele counts above retain the actual diploid encoding.
                --result.n_data;
                --result.n_missing;
            }
        }

        if (individual_state != nullptr &&
            (actual_ploidy == 0 ||
             bcf_gt_is_missing(scratch.gt[base]))) {
            individual_state[selected_index] |=
                kFirstAlleleMissing;
        }

        if (actual_ploidy >= 2) {
            const int32_t first = scratch.gt[base];
            const int32_t second = scratch.gt[base + 1];
            if (!bcf_gt_is_missing(first) &&
                !bcf_gt_is_missing(second)) {
                const int first_allele = bcf_gt_allele(first);
                const int second_allele = bcf_gt_allele(second);
                if (genotype_dosage != nullptr) {
                    genotype_dosage[selected_index] =
                        static_cast<int8_t>(
                            (first_allele == 0) +
                            (second_allele == 0));
                }
                if (individual_state != nullptr) {
                    individual_state[selected_index] |=
                        kCompleteDiploidGenotype;
                    if (first_allele == second_allele) {
                        individual_state[selected_index] |=
                            kObservedHomozygote;
                    }
                }
                if (record->n_allele == 2 &&
                    (options.min_hwe > 0.0 ||
                     options.output_hardy_weinberg ||
                     options.output_heterozygosity)) {
                    if (first_allele != second_allele) {
                        ++hwe_hets;
                    } else if (first_allele == 0) {
                        ++hwe_hom_ref;
                    } else if (first_allele == 1) {
                        ++hwe_hom_alt;
                    } else {
                        fail("Unknown allele in biallelic genotype");
                    }
                }
                for (const int population :
                     samples.populations_for_sample(sample)) {
                    if (first_allele == second_allele) {
                        ++scratch.population_homozygotes
                              [population][first_allele];
                    } else {
                        ++scratch.population_heterozygotes
                              [population][first_allele];
                        ++scratch.population_heterozygotes
                              [population][second_allele];
                    }
                }
            }
        }
    }

    if (plan.mean_depth_filter_active) {
        const double raw_mean = raw_depth_sum / samples.count();
        if (raw_mean < options.min_mean_dp ||
            raw_mean > options.max_mean_dp) {
            return result;
        }
    }

    if (plan.frequency_filter_active) {
        if (options.min_call_rate > 0.0) {
            const double call_rate =
                result.non_missing_chromosomes /
                static_cast<double>(total_ploidy_for_filter);
            if (call_rate < options.min_call_rate) {
                return result;
            }
        }
        if (options.max_missing_count != std::numeric_limits<int>::max() &&
            total_ploidy_for_filter - result.non_missing_chromosomes >
                static_cast<uint32_t>(options.max_missing_count)) {
            return result;
        }
        double maf = std::numeric_limits<double>::max();
        int failed_non_ref_af_any = 0;
        for (std::size_t allele = 0;
             allele < result.allele_counts.size(); ++allele) {
            const double frequency =
                result.allele_counts[allele] /
                static_cast<double>(result.non_missing_chromosomes);
            maf = std::min(maf, std::min(frequency, 1.0 - frequency));
            if (allele > 0 &&
                (frequency < options.min_non_ref_af ||
                 frequency > options.max_non_ref_af)) {
                return result;
            }
            if (allele > 0 &&
                (frequency < options.min_non_ref_af_any ||
                 frequency > options.max_non_ref_af_any)) {
                ++failed_non_ref_af_any;
            }
        }
        if ((options.min_non_ref_af > 0.0 ||
             options.max_non_ref_af < 1.0) &&
            failed_non_ref_af_any ==
                static_cast<int>(result.allele_counts.size()) - 1) {
            return result;
        }
        if (options.min_maf > 0.0 || options.max_maf < 1.0) {
            if (maf < options.min_maf || maf > options.max_maf) {
                return result;
            }
        }
        int failed_non_ref_ac_any = 0;
        for (std::size_t allele = 1;
             allele < result.allele_counts.size(); ++allele) {
            const int64_t count = result.allele_counts[allele];
            if (count < options.min_non_ref_ac ||
                count > options.max_non_ref_ac) {
                return result;
            }
            if (count < options.min_non_ref_ac_any ||
                count > options.max_non_ref_ac_any) {
                ++failed_non_ref_ac_any;
            }
        }
        if ((options.min_non_ref_ac_any > 0 ||
             options.max_non_ref_ac_any !=
                 std::numeric_limits<int>::max()) &&
            failed_non_ref_ac_any ==
                static_cast<int>(result.allele_counts.size()) - 1) {
            return result;
        }
        if (options.min_mac > 0 ||
            options.max_mac != std::numeric_limits<int>::max()) {
            if (record->n_allele <= 1 && options.min_mac > 0) {
                return result;
            }
            const uint32_t mac = *std::min_element(
                result.allele_counts.begin(), result.allele_counts.end());
            if (static_cast<int64_t>(mac) < options.min_mac ||
                static_cast<int64_t>(mac) > options.max_mac) {
                return result;
            }
        }
        if (options.min_hwe > 0.0 &&
            exact_hwe_pvalue(
                hwe_hets, hwe_hom_ref, hwe_hom_alt) < options.min_hwe) {
            return result;
        }
    }

    if (plan.need_chromosome) {
        set_position();
    }
    if (plan.need_quality) {
        result.quality = quality;
    }
    result.hwe_hom_ref = static_cast<uint32_t>(hwe_hom_ref);
    result.hwe_hets = static_cast<uint32_t>(hwe_hets);
    result.hwe_hom_alt = static_cast<uint32_t>(hwe_hom_alt);
    if (samples.population_count() > 0 && result.fully_diploid) {
        const auto fst = calculate_fst(
            scratch.population_homozygotes,
            scratch.population_heterozygotes,
            static_cast<std::size_t>(record->n_allele));
        result.fst_eligible = true;
        result.fst_sum_a = fst.sum_a;
        result.fst_sum_all = fst.sum_all;
        result.fst = fst.fst;
    }
    if (record->n_allele == 2 && result.fully_diploid &&
        result.non_missing_chromosomes > 0) {
        const double alt_frequency =
            result.allele_counts[1] /
            static_cast<double>(result.non_missing_chromosomes);
        if (alt_frequency > std::numeric_limits<double>::epsilon() &&
            1.0 - alt_frequency >
                std::numeric_limits<double>::epsilon()) {
            result.heterozygosity_eligible = true;
            result.expected_homozygosity =
                1.0 -
                (2.0 * alt_frequency * (1.0 - alt_frequency) *
                 (result.non_missing_chromosomes /
                  (result.non_missing_chromosomes - 1.0)));
        }
    }
    if (plan.need_allele_strings) {
        result.alleles.reserve(record->n_allele);
        for (int allele = 0; allele < record->n_allele; ++allele) {
            result.alleles.emplace_back(record->d.allele[allele]);
        }
    }
    if (plan.need_recode) {
        if (plan.genotype_filter_active) {
            mask_filtered_genotypes(
                header, record, genotype_filtered, scratch.gt, gt_count,
                sample_count, max_ploidy);
        }
        samples.subset_record(record, worker_output_header);
        if (!options.recode_info_all &&
            (options.output_recode_bcf ||
             options.output_recode_vcf_gz)) {
            clear_info_fields(
                worker_output_header, record);
        }
        if (options.output_recode ||
            options.output_recode_vcf_gz) {
            result.recode_line =
                format_recode_line(
                    options, worker_output_header, record,
                    scratch, genotype_filtered,
                    samples.indices());
        }
        if (options.output_recode_bcf) {
            result.output_record = record;
        }
    }
    result.kept = true;
    return result;
}

bool independent_bcf_statistics(const Options& o, const QueryPlan& plan) {
    return plan.input_format == "BCF" && plan.any_site_stat && !plan.need_recode &&
        !o.output_site_quality && !o.output_site_pi && !o.output_individual_depth &&
        !o.output_individual_missingness && !o.output_heterozygosity &&
        !o.output_hardy_weinberg && o.pi_window_size == 0 &&
        o.tajima_window_size == 0 && o.fst_population_files.empty() &&
        !o.output_genotype_r2 && !o.output_pca && o.thin_distance == -1;
}

// Estimate work from a regular file and any existing index. Never read a
// stream or create a sidecar to decide how many CPUs to request.
vcftools_ng::input::ReaderHints reader_hints(const Options& o) {
    if ((o.threads < 16 && !(o.input_format == "Plain VCF" && o.output_counts)) ||
        o.input_backend != vcftools_ng::input::Backend::automatic ||
        !o.chromosomes_to_keep.empty() || !o.chromosomes_to_exclude.empty() ||
        o.start_position != -1 || o.end_position != std::numeric_limits<int>::max() ||
        !o.positions_file.empty() || !o.exclude_positions_file.empty()) {
        return {};
    }
    // A balanced startup mask may leave neither node large enough for
    // the ordered text stage. Its later affinity can only shrink.
    constexpr auto local = vcftools_ng::resources::ordered_text_readers;
    const bool all_samples = o.samples_to_keep.empty() && o.samples_to_exclude.empty() &&
        o.sample_keep_files.empty() && o.sample_exclude_files.empty();
    const auto plan = compile_query_plan(o);
    const bool counts_only = o.output_counts && !plan.need_recode &&
        !o.output_freq && !o.output_freq2 && !o.output_missing_site && !o.output_site_depth &&
        !o.output_site_mean_depth && !o.output_site_quality && !o.output_site_pi &&
        o.pi_window_size == 0 && o.tajima_window_size == 0 && o.fst_population_files.empty();
    if (all_samples && plan.fused_eligible && o.pi_window_size == 0 &&
        o.tajima_window_size == 0 && o.fst_population_files.empty()) {
        if (o.threads > local && (o.input_format == "BGZF VCF" || o.input_format == "Plain VCF") &&
            o.output_recode && !o.output_recode_vcf_gz) {
            return {.local_width = local};
        }
        if (o.input_format == "Plain VCF" && counts_only) {
            std::error_code error;
            const auto size = std::filesystem::file_size(o.input, error);
            if (!error) {
                const auto n = vcftools_ng::resources::short_count_readers(size);
                return {.short_count_readers = n,
                        .mapped_counts = size && size <= vcftools_ng::resources::automatic_mapping_bytes,
                        .spread_counts = o.storage == "non-rotational" &&
                            size > vcftools_ng::resources::automatic_mapping_bytes,
                        .cache = o.storage == "non-rotational" && o.threads > 1
                            ? vcftools_ng::count_cache(o.input, size) : vcftools_ng::input::CountCache{}};
            }
        }
    }
    if (o.threads_explicit && o.threads < o.available.count) {
        return {};
    }
    // Repeated affinity changes on short scans cost more than they save.
    constexpr std::uintmax_t mib = 1024 * 1024;
    std::error_code ec;
    const auto bytes = std::filesystem::file_size(o.input, ec);
    if (ec || bytes == 0 || !std::filesystem::is_regular_file(o.input, ec)) {
        return {};
    }
    const bool indexed = std::filesystem::is_regular_file(o.input + ".tbi", ec) ||
                         std::filesystem::is_regular_file(o.input + ".csi", ec);
    if (!indexed && !o.output_counts) {
        return {};
    }
    const bool bgzf = plan.fused_eligible && !plan.need_recode &&
                      plan.input_format == "BGZF VCF";
    const bool smt = bgzf && o.available.count >= 64 && o.available.count <= 192 &&
        bytes >= 64 * mib * o.available.count && o.output_counts && !o.output_freq &&
        !o.output_freq2 && !o.output_missing_site && !o.output_site_quality &&
        !o.output_site_pi && all_samples &&
        !plan.need_dp && !plan.need_gq && !plan.need_ft && !plan.frequency_filter_active &&
        o.storage == "non-rotational";
    const bool adaptive = bgzf || (indexed && independent_bcf_statistics(o, plan));
    const bool elastic = adaptive && bytes >= 8 * mib * o.threads;
    const bool plan_count_ranges = bgzf && !indexed && !elastic && !o.threads_explicit &&
        bytes >= 64 * mib && all_samples && counts_only;
    return {.count_smt_budget = smt ? o.available.count : 0,
            .adaptive = adaptive, .elastic = elastic, .plan_count_ranges = plan_count_ranges};
}

struct SiteText {
    std::string bytes;
    SiteText& operator<<(char ch) {
        bytes.push_back(ch);
        return *this;
    }
    SiteText& operator<<(std::string_view value) {
        bytes.append(value);
        return *this;
    }
    template<std::integral Int>
    SiteText& operator<<(Int value) {
        char buf[32];
        const auto [ptr, ec] = std::to_chars(buf, buf + sizeof(buf), value);
        if (ec != std::errc{}) {
            fail("Could not format integer");
        }
        bytes.append(buf, ptr);
        return *this;
    }
    SiteText& operator<<(double value) {
        char buf[64];
        // Match the classic defaultfloat precision used by Outputs.
        const auto [ptr, ec] = std::to_chars(
            buf, buf + sizeof(buf), value, std::chars_format::general, 6);
        if (ec != std::errc{}) {
            fail("Could not format site statistic");
        }
        bytes.append(buf, ptr);
        return *this;
    }
};

template<typename Sink>
void write_statistics(const Options& options_, const SiteResult& result, Sink& freq_,
                      Sink& counts_, Sink& missing_, Sink& depth_, Sink& mean_depth_) {
    if (options_.output_freq || options_.output_freq2) {
        freq_ << result.chrom << '\t' << result.pos << '\t'
              << result.allele_counts.size() << '\t'
              << result.non_missing_chromosomes;
        for (std::size_t i = 0; i < result.allele_counts.size(); ++i) {
            const double frequency =
                result.allele_counts[i] /
                static_cast<double>(result.non_missing_chromosomes);
            freq_ << '\t';
            if (options_.output_freq) {
                freq_ << result.alleles[i] << ':';
            }
            freq_ << frequency;
        }
        freq_ << '\n';
    }
    if (options_.output_counts) {
        counts_ << result.chrom << '\t' << result.pos << '\t'
                << result.allele_counts.size() << '\t'
                << result.non_missing_chromosomes;
        for (std::size_t i = 0; i < result.alleles.size(); ++i) {
            counts_ << '\t' << result.alleles[i] << ':'
                    << result.allele_counts[i];
        }
        counts_ << '\n';
    }
    if (options_.output_missing_site) {
        missing_ << result.chrom << '\t' << result.pos << '\t'
                 << result.n_data << '\t'
                 << result.n_genotype_filtered << '\t'
                 << result.n_missing << '\t'
                 << result.n_missing /
                        static_cast<double>(result.n_data)
                 << '\n';
    }
    if (options_.output_site_depth) {
        depth_ << result.chrom << '\t' << result.pos << '\t'
               << (options_.corrected_depth_arithmetic
                       ? result.depth_sums.corrected_sum()
                       : result.depth_sums.legacy_sum())
               << '\t'
               << (options_.corrected_depth_arithmetic
                       ? result.depth_sums.corrected_sumsq()
                       : result.depth_sums.legacy_sumsq())
               << '\n';
    }
    if (options_.output_site_mean_depth) {
        const double sum = options_.corrected_depth_arithmetic
                               ? static_cast<double>(
                                     result.depth_sums.corrected_sum())
                               : static_cast<double>(
                                     result.depth_sums.legacy_sum());
        const double sumsq = options_.corrected_depth_arithmetic
                                 ? static_cast<double>(
                                       result.depth_sums.corrected_sumsq())
                                 : static_cast<double>(
                                       result.depth_sums.legacy_sumsq());
        const double count =
            static_cast<double>(result.depth_sums.count());
        const double mean = sum / count;
        const double variance =
            ((sumsq / count) - (mean * mean)) *
            count / (count - 1.0);
        mean_depth_ << result.chrom << '\t' << result.pos << '\t';
        if (std::isnan(mean)) {
            mean_depth_ << "-nan";
        } else {
            mean_depth_ << mean;
        }
        mean_depth_ << '\t';
        if (std::isnan(variance)) {
            mean_depth_ << "-nan";
        } else {
            mean_depth_ << variance;
        }
        mean_depth_ << '\n';
    }
}

struct SiteTextBlock {
    SiteText freq, counts, missing, depth, mean_depth;
    std::size_t kept = 0;
    void append(const Options& options, const SiteResult& result) {
        if (result.kept) {
            ++kept;
            write_statistics(options, result, freq, counts, missing, depth, mean_depth);
        }
    }
};

class Outputs {
public:
    Outputs(
        const Options& options, bcf_hdr_t* header,
        bool sample_selection_active,
        vcftools_ng::resources::GenericOutputPlan resources,
        unsigned statistics_writers,
        const vcftools_ng::input::AutomaticCpu* placement)
        : options_(options),
          output_header_(header),
          resources_(resources),
          selected_chromosome_count_(
              static_cast<uint64_t>(bcf_hdr_nsamples(header)) * 2) {
        const int selected_samples = bcf_hdr_nsamples(header);
        sample_names_.reserve(selected_samples);
        for (int sample = 0; sample < selected_samples; ++sample) {
            sample_names_.emplace_back(header->samples[sample]);
        }
        individual_depth_sum_.assign(selected_samples, 0.0);
        individual_depth_count_.assign(selected_samples, 0);
        individual_data_count_.assign(selected_samples, 0);
        individual_filtered_count_.assign(selected_samples, 0);
        individual_missing_count_.assign(selected_samples, 0);
        heterozygosity_sites_.assign(selected_samples, 0);
        observed_homozygotes_.assign(selected_samples, 0);
        expected_homozygotes_.assign(selected_samples, 0.0);

        if (options.output_freq || options.output_freq2) {
            freq_ = open(".frq");
            freq_
                << (options.output_freq
                        ? "CHROM\tPOS\tN_ALLELES\tN_CHR\t{ALLELE:FREQ}\n"
                        : "CHROM\tPOS\tN_ALLELES\tN_CHR\t{FREQ}\n");
        }
        if (options.output_counts) {
            counts_ = open(".frq.count");
            counts_ << "CHROM\tPOS\tN_ALLELES\tN_CHR\t{ALLELE:COUNT}\n";
        }
        if (options.output_missing_site) {
            missing_ = open(".lmiss");
            missing_
                << "CHR\tPOS\tN_DATA\tN_GENOTYPE_FILTERED\tN_MISS\tF_MISS\n";
        }
        if (options.output_site_depth) {
            depth_ = open(".ldepth");
            depth_ << "CHROM\tPOS\tSUM_DEPTH\tSUMSQ_DEPTH\n";
        }
        if (options.output_site_mean_depth) {
            mean_depth_ = open(".ldepth.mean");
            mean_depth_ << "CHROM\tPOS\tMEAN_DEPTH\tVAR_DEPTH\n";
        }
        // One owner per output stream. Headers are already in order.
        // The last one or two enabled files stay with the caller.
        const auto add = [&](std::ofstream& stream, SiteText SiteTextBlock::* field) {
            if (stream.is_open()) {
                statistics_[statistics_count_++] = {&stream, field};
            }
        };
        add(freq_, &SiteTextBlock::freq);
        add(counts_, &SiteTextBlock::counts);
        add(missing_, &SiteTextBlock::missing);
        add(depth_, &SiteTextBlock::depth);
        add(mean_depth_, &SiteTextBlock::mean_depth);
        if (2 * statistics_writers > statistics_count_) {
            fail("Invalid statistics writer allocation");
        }
        for (unsigned i = 0; i < statistics_writers; ++i) {
            statistics_writers_.push_back(
                std::make_unique<vcftools_ng::output::StatisticsWriter>(
                    *statistics_[2 * i].stream, *statistics_[2 * i + 1].stream));
        }
        if (options.output_individual_depth) {
            individual_depth_ = open(".idepth");
            individual_depth_ << "INDV\tN_SITES\tMEAN_DEPTH\n";
        }
        if (options.output_individual_missingness) {
            individual_missingness_ = open(".imiss");
            individual_missingness_
                << "INDV\tN_DATA\tN_GENOTYPES_FILTERED\tN_MISS\tF_MISS\n";
        }
        if (options.output_heterozygosity) {
            heterozygosity_ = open(".het");
            heterozygosity_
                << "INDV\tO(HOM)\tE(HOM)\tN_SITES\tF\n";
        }
        if (options.output_hardy_weinberg) {
            hardy_weinberg_ = open(".hwe");
            hardy_weinberg_
                << "CHR\tPOS\tOBS(HOM1/HET/HOM2)"
                << "\tE(HOM1/HET/HOM2)\tChiSq_HWE\tP_HWE"
                << "\tP_HET_DEFICIT\tP_HET_EXCESS\n";
        }
        if (options.output_site_quality) {
            site_quality_ = open(".lqual");
            site_quality_ << "CHROM\tPOS\tQUAL\n";
        }
        if (options.output_site_pi) {
            site_pi_ = open(".sites.pi");
            site_pi_ << "CHROM\tPOS\tPI\n";
        }
        if (options.pi_window_size > 0) {
            window_pi_ = open(".windowed.pi");
            window_pi_
                << "CHROM\tBIN_START\tBIN_END\tN_VARIANTS"
                << "\tN_MONOMORPHIC\tPI\n";
            pi_window_step_ =
                options.pi_window_step <= 0 ||
                        options.pi_window_step > options.pi_window_size
                    ? options.pi_window_size
                    : options.pi_window_step;
        }
        if (options.tajima_window_size > 0) {
            tajima_ = open(".Tajima.D");
            tajima_ << "CHROM\tBIN_START\tN_SNPS\tTajimaD\n";
            initialise_tajima_constants();
        }
        if (!options.fst_population_files.empty()) {
            if (options.fst_window_size > 0) {
                window_fst_ = open(".windowed.weir.fst");
                window_fst_
                    << "CHROM\tBIN_START\tBIN_END\tN_VARIANTS"
                    << "\tWEIGHTED_FST\tMEAN_FST\n";
                fst_window_step_ =
                    options.fst_window_step <= 0 ||
                            options.fst_window_step >
                                options.fst_window_size
                        ? options.fst_window_size
                        : options.fst_window_step;
            } else {
                site_fst_ = open(".weir.fst");
                site_fst_
                    << "CHROM\tPOS\tWEIR_AND_COCKERHAM_FST\n";
            }
        }
        if (options.output_genotype_r2) {
            genotype_ld_ = open(".geno.ld");
            genotype_ld_ << "CHR\tPOS1\tPOS2\tN_INDV\tR^2\n";
        }
        if (options.output_pca) {
            pca_ = open(".pca");
        }
        if (options.output_recode ||
            options.output_recode_vcf_gz) {
            std::string header_text;
            if (options.input_bcf) {
                header_text = original_compatible_bcf_vcf_header(
                    options.input, header);
            } else {
                HtsFilePtr input(hts_open(options.input.c_str(), "r"));
                if (!input) {
                    fail("Could not open VCF header: " + options.input);
                }
                header_text = vcftools_ng::input::read_text_vcf_header(
                    input.get(), options.input,
                    sample_selection_active
                        ? std::span<const std::string>(sample_names_)
                        : std::span<const std::string>{});
            }
            if (options.output_recode) {
                if (options.output_stdout) {
                    recode_stream_ = &std::cout;
                } else {
                    recode_ = open(".recode.vcf");
                    recode_stream_ = &recode_;
                }
                recode_stream_->write(
                    header_text.data(),
                    static_cast<std::streamsize>(header_text.size()));
            }
            if (options.output_recode_vcf_gz) {
                recode_vcf_gz_ =
                    std::make_unique<DeterministicBgzfWriter>(
                        options.output_prefix + ".recode.vcf.gz",
                        resources_.vcf_compression_threads,
                        resources_.vcf_queue,
                        resources_.grow_vcf, placement);
                recode_vcf_gz_->append(header_text.data(), header_text.size());
            }
            if (options.output_recode && !*recode_stream_) {
                fail("Could not write recoded VCF header");
            }
        }
        if (options.output_recode_bcf) {
            if (sample_selection_active) {
                fail(
                    "--recode-bcf exact mode does not yet support sample "
                    "subsetting because it changes the raw BCF header");
            }
            recode_bcf_ = std::make_unique<ExactBcfOutput>(
                options.input,
                options.output_prefix + ".recode.bcf",
                resources_.bcf_compression_threads,
                resources_.bcf_serialization_threads > 0);
        }
    }

    void begin_batch() {
        recode_batch_.clear();
    }

    void end_batch() {
        if (recode_batch_.empty()) {
            return;
        }
        if (options_.output_recode) {
            recode_stream_->write(
                recode_batch_.data(),
                static_cast<std::streamsize>(recode_batch_.size()));
            if (!*recode_stream_) {
                fail("Could not write recoded VCF batch");
            }
        }
        if (options_.output_recode_vcf_gz) {
            recode_vcf_gz_->append(
                recode_batch_.data(), recode_batch_.size());
        }
        recode_batch_.clear();
    }

    void write_block(SiteTextBlock& block) {
        const auto text = [&](std::size_t i) -> std::string& {
            return (block.*statistics_[i].field).bytes;
        };
        std::size_t i = 0;
        for (auto& writer : statistics_writers_) {
            writer->submit(std::move(text(i)), std::move(text(i + 1)));
            i += 2;
        }
        for (; i < statistics_count_; ++i) {
            const auto& data = text(i);
            if (!data.empty()) {
                auto& out = *statistics_[i].stream;
                out.write(data.data(), static_cast<std::streamsize>(data.size()));
                if (!out) {
                    fail("Could not write statistics block");
                }
            }
        }
    }

    void write(const SiteResult& result,
               const uint8_t* individual_state,
               const int32_t* individual_depth,
               const int8_t* genotype_dosage,
               std::vector<std::uint64_t>* packed) {
        if (!result.kept) {
            return;
        }
        if (options_.pi_window_size > 0 ||
            options_.tajima_window_size > 0 ||
            options_.fst_window_size > 0 ||
            options_.output_genotype_r2) {
            ordered_sites_.observe(result.chrom, result.pos);
        }
        write_statistics(options_, result, freq_, counts_, missing_, depth_, mean_depth_);
        if (options_.output_site_quality) {
            site_quality_ << result.chrom << '\t' << result.pos << '\t'
                          << result.quality << '\n';
        }
        if ((options_.output_site_pi || options_.pi_window_size > 0) &&
            result.fully_diploid) {
            uint64_t mismatches = 0;
            for (const uint32_t allele_count : result.allele_counts) {
                mismatches +=
                    static_cast<uint64_t>(allele_count) *
                    (result.non_missing_chromosomes - allele_count);
            }
            if (options_.output_site_pi) {
                const uint64_t pairs =
                    static_cast<uint64_t>(
                        result.non_missing_chromosomes) *
                    (result.non_missing_chromosomes - 1);
                site_pi_ << result.chrom << '\t' << result.pos << '\t'
                         << mismatches / static_cast<double>(pairs)
                         << '\n';
            }
            if (options_.pi_window_size > 0 && mismatches > 0) {
                consume_window_pi(result, mismatches);
            }
        }
        if (options_.tajima_window_size > 0 &&
            result.allele_counts.size() == 2 && result.fully_diploid) {
            consume_tajima(result);
        }
        if (result.fst_eligible) {
            if (options_.fst_window_size > 0) {
                if (!std::isnan(result.fst)) {
                    consume_window_fst(result);
                }
            } else if (!options_.fst_population_files.empty()) {
                site_fst_ << result.chrom << '\t' << result.pos << '\t'
                          << result.fst << '\n';
            }
        }
        if (options_.output_genotype_r2 || options_.output_pca) {
            LdSite site;
            site.chrom = result.chrom;
            site.pos = result.pos;
            if (options_.output_genotype_r2) {
                if (packed) {
                    site.genotype_bits = std::move(*packed);
                } else {
                    pack_ld_genotypes(site.genotype_bits, genotype_dosage,
                                      sample_names_.size());
                }
            }
            if (options_.output_pca) {
                site.dosage.assign(
                    genotype_dosage,
                    genotype_dosage + sample_names_.size());
                if (!result.fully_diploid) {
                    fail(
                        "PCA only works for fully diploid sites. "
                        "Non-diploid site at " +
                        result.chrom + ":" +
                        std::to_string(result.pos));
                }
                site.alt_frequency =
                    result.allele_counts[1] /
                    static_cast<double>(
                        result.non_missing_chromosomes);
                site.pca_eligible =
                    site.alt_frequency >
                        std::numeric_limits<double>::epsilon() &&
                    site.alt_frequency <
                        1.0 -
                            std::numeric_limits<double>::epsilon();
                if (site.pca_eligible &&
                    std::find(
                        site.dosage.begin(), site.dosage.end(),
                        static_cast<int8_t>(-1)) !=
                        site.dosage.end()) {
                    fail(
                        "PCA exact mode requires complete genotypes; "
                        "use --max-missing 1");
                }
            }
            ld_sites_.push_back(std::move(site));
        }
        if (options_.output_hardy_weinberg &&
            result.allele_counts.size() == 2 && result.fully_diploid) {
            const double total =
                result.hwe_hom_ref + result.hwe_hets +
                result.hwe_hom_alt;
            const double frequency =
                result.allele_counts[0] /
                static_cast<double>(result.non_missing_chromosomes);
            const double expected_hom_ref =
                frequency * frequency * total;
            const double expected_hets =
                2.0 * frequency * (1.0 - frequency) * total;
            const double expected_hom_alt =
                (1.0 - frequency) * (1.0 - frequency) * total;
            const double chi_square =
                ((result.hwe_hom_ref - expected_hom_ref) *
                 (result.hwe_hom_ref - expected_hom_ref)) /
                    expected_hom_ref +
                ((result.hwe_hets - expected_hets) *
                 (result.hwe_hets - expected_hets)) /
                    expected_hets +
                ((result.hwe_hom_alt - expected_hom_alt) *
                 (result.hwe_hom_alt - expected_hom_alt)) /
                    expected_hom_alt;
            const auto probabilities = exact_hwe_probabilities(
                result.hwe_hets, result.hwe_hom_ref,
                result.hwe_hom_alt);
            hardy_weinberg_ << result.chrom << '\t' << result.pos << '\t'
                            << result.hwe_hom_ref << '/'
                            << result.hwe_hets << '/'
                            << result.hwe_hom_alt;
            hardy_weinberg_.precision(2);
            hardy_weinberg_ << std::fixed << '\t' << expected_hom_ref
                            << '/' << expected_hets << '/'
                            << expected_hom_alt;
            hardy_weinberg_.precision(6);
            hardy_weinberg_ << std::scientific << '\t' << chi_square
                            << '\t' << probabilities.two_sided
                            << '\t'
                            << probabilities.heterozygote_deficit
                            << '\t'
                            << probabilities.heterozygote_excess
                            << '\n';
        }
        // These rows exist only when a per-individual output is requested.
        if (individual_state != nullptr || individual_depth != nullptr) {
            for (std::size_t sample = 0; sample < sample_names_.size();
                 ++sample) {
                if (options_.output_individual_depth &&
                    individual_depth[sample] >= 0) {
                    individual_depth_sum_[sample] +=
                        individual_depth[sample];
                    ++individual_depth_count_[sample];
                }
                if (options_.output_individual_missingness) {
                    const uint8_t state = individual_state[sample];
                    if ((state & kGenotypeFiltered) != 0) {
                        ++individual_filtered_count_[sample];
                    } else {
                        ++individual_data_count_[sample];
                        if ((state & kFirstAlleleMissing) != 0) {
                            ++individual_missing_count_[sample];
                        }
                    }
                }
                if (options_.output_heterozygosity &&
                    result.heterozygosity_eligible &&
                    (individual_state[sample] &
                     kCompleteDiploidGenotype) != 0) {
                    ++heterozygosity_sites_[sample];
                    if ((individual_state[sample] &
                         kObservedHomozygote) != 0) {
                        ++observed_homozygotes_[sample];
                    }
                    expected_homozygotes_[sample] +=
                        result.expected_homozygosity;
                }
            }
        }
        if (options_.output_recode || options_.output_recode_vcf_gz) {
            // The dedicated BCF-to-BGZF path already commits ordered rows.
            // Fill the wide compressor's accumulator without first copying
            // every line into a second, batch-sized string.
            if (resources_.vcf_queue.separate_writer && !options_.output_recode) {
                recode_vcf_gz_->append(result.recode_line.data(), result.recode_line.size());
            } else {
                recode_batch_.append(result.recode_line);
            }
        }
        if (options_.output_recode_bcf) {
            recode_bcf_->write(output_header_, result.output_record);
        }
    }

    void finish() {
        if (finished_) {
            return;
        }
        finished_ = true;
        for (auto& writer : statistics_writers_) {
            writer->finish();
        }
        for (std::size_t sample = 0; sample < sample_names_.size();
             ++sample) {
            if (options_.output_individual_depth) {
                const double mean =
                    individual_depth_sum_[sample] /
                    individual_depth_count_[sample];
                individual_depth_
                    << sample_names_[sample] << '\t'
                    << individual_depth_count_[sample] << '\t'
                    << mean << '\n';
            }
            if (options_.output_individual_missingness) {
                individual_missingness_
                    << sample_names_[sample] << '\t'
                    << individual_data_count_[sample] << '\t'
                    << individual_filtered_count_[sample] << '\t'
                    << individual_missing_count_[sample] << '\t'
                    << individual_missing_count_[sample] /
                           static_cast<double>(
                               individual_data_count_[sample])
                    << '\n';
            }
            if (options_.output_heterozygosity &&
                heterozygosity_sites_[sample] > 0) {
                const double inbreeding =
                    (observed_homozygotes_[sample] -
                     expected_homozygotes_[sample]) /
                    (heterozygosity_sites_[sample] -
                     expected_homozygotes_[sample]);
                heterozygosity_ << std::fixed
                                << sample_names_[sample] << '\t'
                                << observed_homozygotes_[sample] << '\t';
                heterozygosity_.precision(1);
                heterozygosity_ << expected_homozygotes_[sample] << '\t';
                heterozygosity_.precision(5);
                heterozygosity_ << heterozygosity_sites_[sample] << '\t'
                                << inbreeding << '\n';
            }
        }
        // Stop persistent output workers before CPU-heavy reductions reuse
        // the complete thread budget.
        if (recode_bcf_) {
            recode_bcf_->finish();
        }
        if (recode_vcf_gz_) {
            recode_vcf_gz_->finish();
            std::cerr << "Output compression threads: "
                      << recode_vcf_gz_->started_workers() << '\n'
                      << "BGZF writer threads: " << recode_vcf_gz_->started_writers() << '\n';
        }
        if (recode_stream_ != nullptr) {
            recode_stream_->flush();
            if (!*recode_stream_) {
                fail("Could not finish recoded VCF output");
            }
        }
        finish_window_pi();
        finish_tajima();
        finish_window_fst();
        finish_genotype_ld();
        finish_pca();
        finish(freq_, ".frq");
        finish(counts_, ".frq.count");
        finish(missing_, ".lmiss");
        finish(depth_, ".ldepth");
        finish(mean_depth_, ".ldepth.mean");
        finish(individual_depth_, ".idepth");
        finish(individual_missingness_, ".imiss");
        finish(heterozygosity_, ".het");
        finish(hardy_weinberg_, ".hwe");
        finish(site_quality_, ".lqual");
        finish(site_pi_, ".sites.pi");
        finish(window_pi_, ".windowed.pi");
        finish(tajima_, ".Tajima.D");
        finish(site_fst_, ".weir.fst");
        finish(window_fst_, ".windowed.weir.fst");
        finish(genotype_ld_, ".geno.ld");
        finish(pca_, ".pca");
        if (!options_.output_stdout) {
            finish(recode_, ".recode.vcf");
        }
    }

private:
    using PiWindow = std::array<uint64_t, 4>;

    struct LdSite {
        std::string chrom;
        int64_t pos = 0;
        std::vector<int8_t> dosage;
        std::vector<std::uint64_t> genotype_bits;
        double alt_frequency = 0.0;
        bool pca_eligible = false;
    };

    void consume_window_pi(
        const SiteResult& result, uint64_t mismatches) {
        const int first_unclamped = static_cast<int>(
            std::ceil(
                (result.pos - options_.pi_window_size) /
                static_cast<double>(pi_window_step_)));
        const int first = std::max(0, first_unclamped);
        const int last = static_cast<int>(
            std::ceil(
                result.pos / static_cast<double>(pi_window_step_)));
        if (result.chrom != previous_pi_chromosome_) {
            pi_chromosomes_.push_back(result.chrom);
            previous_pi_chromosome_ = result.chrom;
            pi_windows_[result.chrom].resize(1, PiWindow{0, 0, 0, 0});
        }
        auto& windows = pi_windows_[result.chrom];
        if (last >= static_cast<int>(windows.size())) {
            windows.resize(
                static_cast<std::size_t>(last + 1),
                PiWindow{0, 0, 0, 0});
        }
        const uint64_t comparisons =
            static_cast<uint64_t>(
                result.non_missing_chromosomes) *
            (result.non_missing_chromosomes - 1);
        for (int index = first; index < last; ++index) {
            auto& window = windows[static_cast<std::size_t>(index)];
            ++window[0];
            window[1] += comparisons;
            window[2] += mismatches;
            if (result.allele_counts[0] <
                result.non_missing_chromosomes) {
                ++window[3];
            }
        }
    }

    void finish_window_pi() {
        if (options_.pi_window_size <= 0) {
            return;
        }
        const uint64_t monomorphic_comparisons =
            selected_chromosome_count_ *
            (selected_chromosome_count_ - 1);
        for (const auto& chromosome : pi_chromosomes_) {
            const auto& windows = pi_windows_[chromosome];
            for (std::size_t index = 0; index < windows.size(); ++index) {
                const auto& window = windows[index];
                if (window[3] == 0 && window[2] == 0) {
                    continue;
                }
                const uint64_t monomorphic_sites =
                    static_cast<uint64_t>(options_.pi_window_size) -
                    window[0];
                const uint64_t pairs =
                    window[1] +
                    monomorphic_sites * monomorphic_comparisons;
                const double pi = window[2] / static_cast<double>(pairs);
                window_pi_
                    << chromosome << '\t'
                    << index * pi_window_step_ + 1 << '\t'
                    << index * pi_window_step_ +
                           options_.pi_window_size
                    << '\t' << window[3] << '\t'
                    << monomorphic_sites << '\t' << pi << '\n';
            }
        }
    }

    void initialise_tajima_constants() {
        const uint64_t n = selected_chromosome_count_;
        for (uint64_t index = 1; index < n; ++index) {
            tajima_a1_ += 1.0 / static_cast<double>(index);
            tajima_a2_ +=
                1.0 / static_cast<double>(index * index);
        }
        const double b1 =
            static_cast<double>(n + 1) / 3.0 /
            static_cast<double>(n - 1);
        const double b2 =
            2.0 * static_cast<double>(n * n + n + 3) / 9.0 /
            static_cast<double>(n) / static_cast<double>(n - 1);
        const double c1 = b1 - (1.0 / tajima_a1_);
        const double c2 =
            b2 -
            (static_cast<double>(n + 2) /
             static_cast<double>(tajima_a1_ * n)) +
            (tajima_a2_ / tajima_a1_ / tajima_a1_);
        tajima_e1_ = c1 / tajima_a1_;
        tajima_e2_ =
            c2 / ((tajima_a1_ * tajima_a1_) + tajima_a2_);
    }

    void consume_tajima(const SiteResult& result) {
        const double reciprocal_window =
            1.0 / static_cast<double>(options_.tajima_window_size);
        const std::size_t index = static_cast<std::size_t>(
            result.pos * reciprocal_window);
        auto& windows = tajima_windows_[result.chrom];
        if (index >= windows.size()) {
            windows.resize(index + 1, std::pair<int, double>{0, 0.0});
        }
        if (result.chrom != previous_tajima_chromosome_) {
            tajima_chromosomes_.push_back(result.chrom);
            previous_tajima_chromosome_ = result.chrom;
        }
        const double frequency =
            result.allele_counts[0] /
            static_cast<double>(result.non_missing_chromosomes);
        if (frequency > 0.0 && frequency < 1.0) {
            ++windows[index].first;
            windows[index].second +=
                frequency * (1.0 - frequency);
        }
    }

    void finish_tajima() {
        if (options_.tajima_window_size <= 0) {
            return;
        }
        const double n =
            static_cast<double>(selected_chromosome_count_);
        for (const auto& chromosome : tajima_chromosomes_) {
            bool output = false;
            const auto& windows = tajima_windows_[chromosome];
            for (std::size_t index = 0; index < windows.size(); ++index) {
                const int segregating_sites = windows[index].first;
                double tajima_d =
                    std::numeric_limits<double>::quiet_NaN();
                if (segregating_sites > 0) {
                    const double pi =
                        2.0 * windows[index].second * n / (n - 1.0);
                    const double theta =
                        segregating_sites / tajima_a1_;
                    const double variance =
                        tajima_e1_ * segregating_sites +
                        tajima_e2_ * segregating_sites *
                            (segregating_sites - 1);
                    tajima_d = (pi - theta) / std::sqrt(variance);
                    output = true;
                }
                if (output) {
                    tajima_
                        << chromosome << '\t'
                        << index * options_.tajima_window_size << '\t'
                        << segregating_sites << '\t'
                        << tajima_d << '\n';
                }
            }
        }
    }

    void consume_window_fst(const SiteResult& result) {
        if (result.chrom != previous_fst_chromosome_) {
            fst_chromosomes_.push_back(result.chrom);
            previous_fst_chromosome_ = result.chrom;
        }
        const int first_unclamped = static_cast<int>(
            std::ceil(
                (result.pos - options_.fst_window_size) /
                static_cast<double>(fst_window_step_)));
        const int first = std::max(0, first_unclamped);
        const int last = static_cast<int>(
            std::ceil(
                result.pos / static_cast<double>(fst_window_step_)));
        auto& windows = fst_windows_[result.chrom];
        for (int index = first; index < last; ++index) {
            if (index >= static_cast<int>(windows.size())) {
                windows.resize(
                    static_cast<std::size_t>(index + 1),
                    std::array<double, 4>{0.0, 0.0, 0.0, 0.0});
            }
            auto& window = windows[static_cast<std::size_t>(index)];
            window[0] += result.fst_sum_a;
            window[1] += result.fst_sum_all;
            window[2] += result.fst;
            ++window[3];
        }
    }

    void finish_window_fst() {
        if (options_.fst_window_size <= 0) {
            return;
        }
        for (const auto& chromosome : fst_chromosomes_) {
            const auto& windows = fst_windows_[chromosome];
            for (std::size_t index = 0; index < windows.size(); ++index) {
                const auto& window = windows[index];
                if (window[1] != 0.0 &&
                    !std::isnan(window[0]) &&
                    !std::isnan(window[1]) && window[3] > 0.0) {
                    const double weighted_fst =
                        window[0] / window[1];
                    const double mean_fst =
                        window[2] / window[3];
                    window_fst_
                        << chromosome << '\t'
                        << index * fst_window_step_ + 1 << '\t'
                        << index * fst_window_step_ +
                               options_.fst_window_size
                        << '\t' << window[3] << '\t'
                        << weighted_fst << '\t' << mean_fst << '\n';
                }
            }
        }
    }

    using LdMoments = std::array<std::uint64_t, 6>;

    // Inline the same integer loop into each target. Keep the floating-point
    // calculation and output formatting in the common baseline code.
#if (defined(__x86_64__) || defined(__i386__)) && \
    (defined(__GNUC__) || defined(__clang__))
    [[gnu::always_inline]]
#endif
    static inline LdMoments count_ld_bits(
        const LdSite& first, const LdSite& second) {
        std::uint64_t x_sum = 0;
        std::uint64_t x2_sum = 0;
        std::uint64_t y_sum = 0;
        std::uint64_t y2_sum = 0;
        std::uint64_t xy_sum = 0;
        std::uint64_t individual_count = 0;
        const std::size_t words = first.genotype_bits.size() / 3;
        const std::uint64_t* const first_valid =
            first.genotype_bits.data();
        const std::uint64_t* const first_one = first_valid + words;
        const std::uint64_t* const first_two = first_one + words;
        const std::uint64_t* const second_valid =
            second.genotype_bits.data();
        const std::uint64_t* const second_one = second_valid + words;
        const std::uint64_t* const second_two = second_one + words;
        for (std::size_t word = 0;
             word < words; ++word) {
            const std::uint64_t common =
                first_valid[word] & second_valid[word];
            const std::uint64_t first_one_common =
                first_one[word] & common;
            const std::uint64_t first_two_common =
                first_two[word] & common;
            const std::uint64_t second_one_common =
                second_one[word] & common;
            const std::uint64_t second_two_common =
                second_two[word] & common;
            const std::uint64_t count_first_one =
                std::popcount(first_one_common);
            const std::uint64_t count_first_two =
                std::popcount(first_two_common);
            const std::uint64_t count_second_one =
                std::popcount(second_one_common);
            const std::uint64_t count_second_two =
                std::popcount(second_two_common);
            individual_count += std::popcount(common);
            x_sum += count_first_one + 2 * count_first_two;
            x2_sum += count_first_one + 4 * count_first_two;
            y_sum += count_second_one + 2 * count_second_two;
            y2_sum += count_second_one + 4 * count_second_two;
            xy_sum +=
                std::popcount(first_one_common & second_one_common) +
                2 * std::popcount(
                        first_one_common & second_two_common) +
                2 * std::popcount(
                        first_two_common & second_one_common) +
                4 * std::popcount(
                        first_two_common & second_two_common);
        }
        return {x_sum, x2_sum, y_sum, y2_sum, xy_sum, individual_count};
    }

    static LdMoments ld_generic(
        const LdSite& first, const LdSite& second) {
        return count_ld_bits(first, second);
    }

#if (defined(__x86_64__) || defined(__i386__)) && \
    (defined(__GNUC__) || defined(__clang__))
    [[gnu::target("popcnt")]]
    static LdMoments ld_popcnt(
        const LdSite& first, const LdSite& second) {
        return count_ld_bits(first, second);
    }
#endif

    static std::pair<double, int> genotype_r2(const LdMoments& moments) {
        const auto& [x_sum, x2_sum, y_sum, y2_sum, xy_sum, individual_count] =
            moments;
        double x = static_cast<double>(x_sum);
        double x2 = static_cast<double>(x2_sum);
        double y = static_cast<double>(y_sum);
        double y2 = static_cast<double>(y2_sum);
        double xy = static_cast<double>(xy_sum);
        x /= individual_count;
        x2 /= individual_count;
        y /= individual_count;
        y2 /= individual_count;
        xy /= individual_count;
        const double variance_x = x2 - x * x;
        const double variance_y = y2 - y * y;
        const double covariance = xy - x * y;
        return {
            covariance * covariance /
                (variance_x * variance_y),
            static_cast<int>(individual_count)};
    }

    void finish_genotype_ld() {
        if (!options_.output_genotype_r2 || ld_sites_.size() < 2) {
            return;
        }
        auto count_pair = &ld_generic;
#if (defined(__x86_64__) || defined(__i386__)) && \
    (defined(__GNUC__) || defined(__clang__))
        // Dispatch once, outside both pair loops. Tests may disable hardware
        // dispatch, but can never force an instruction unavailable on the CPU.
        const char* generic = std::getenv("VCFTOOLS_NG_TEST_LD_GENERIC");
        if (__builtin_cpu_supports("popcnt") &&
            !(generic && std::strcmp(generic, "1") == 0)) {
            count_pair = &ld_popcnt;
        }
#endif
        std::cerr << "LD bit counts: "
                  << (count_pair == &ld_generic ? "generic" : "popcnt") << '\n';
        constexpr std::size_t kLeftSitesPerBlock = 64;
        const std::size_t left_count = ld_sites_.size() - 1;
        const std::size_t block_count =
            (left_count + kLeftSitesPerBlock - 1) /
            kLeftSitesPerBlock;
        std::vector<std::string> ordered_blocks(block_count);
        std::atomic<std::size_t> next_block{0};
        const std::size_t worker_count = std::min<std::size_t>(
            options_.threads > 1 ? options_.threads - 1 : 0,
            block_count);
        std::vector<std::thread> workers;
        const int minimum_snp_distance =
            std::max(1, options_.ld_snp_window_min);
        const auto process_blocks = [&] {
                while (true) {
                    const std::size_t block =
                        next_block.fetch_add(1);
                    if (block >= block_count) {
                        return;
                    }
                    const std::size_t begin =
                        block * kLeftSitesPerBlock;
                    const std::size_t end = std::min(
                        begin + kLeftSitesPerBlock, left_count);
                    std::ostringstream lines;
                    for (std::size_t left = begin; left < end; ++left) {
                        const auto& first = ld_sites_[left];
                        for (std::size_t right = left + 1;
                             right < ld_sites_.size(); ++right) {
                            if (static_cast<int>(right - left) >
                                options_.ld_snp_window_size) {
                                break;
                            }
                            if (right <
                                left +
                                    static_cast<std::size_t>(
                                        minimum_snp_distance)) {
                                continue;
                            }
                            const auto& second = ld_sites_[right];
                            if (first.chrom != second.chrom) {
                                continue;
                            }
                            const int64_t distance =
                                second.pos - first.pos;
                            if (distance < options_.ld_bp_window_min) {
                                continue;
                            }
                            if (distance > options_.ld_bp_window_size) {
                                break;
                            }
                            const auto [r2, individual_count] =
                                genotype_r2(count_pair(first, second));
                            if (options_.min_r2 > 0.0 &&
                                (r2 < options_.min_r2 ||
                                 std::isnan(r2))) {
                                continue;
                            }
                            lines << first.chrom << '\t' << first.pos
                                  << '\t' << second.pos << '\t'
                                  << individual_count << '\t' << r2
                                  << '\n';
                        }
                    }
                    ordered_blocks[block] = std::move(lines).str();
                }
        };
        if (worker_count == 0) {
            process_blocks();
        } else {
            vcftools_ng::threads::start_pool(
                workers, worker_count, "ld",
                [&] { next_block.store(block_count, std::memory_order_relaxed); },
                [&](std::size_t) { process_blocks(); });
        }
        for (auto& worker : workers) {
            worker.join();
        }
        for (const auto& lines : ordered_blocks) {
            genotype_ld_ << lines;
        }
    }

    void finish_pca() {
        if (!options_.output_pca) {
            return;
        }
        const int individual_count =
            static_cast<int>(sample_names_.size());
        const std::size_t site_count = static_cast<std::size_t>(
            std::count_if(
                ld_sites_.begin(), ld_sites_.end(),
                [](const LdSite& site) {
                    return site.pca_eligible;
                }));
        if (static_cast<std::size_t>(individual_count) >= site_count) {
            fail(
                "PCA computation requires that there are more sites "
                "than individuals");
        }

        const std::size_t individuals =
            static_cast<std::size_t>(individual_count);
        if (individuals > 0 &&
            individuals >
                std::numeric_limits<std::size_t>::max() / individuals) {
            fail("PCA covariance matrix exceeds addressable memory");
        }
        std::vector<double> matrix(
            individuals * individuals, 0.0);
        if (individuals > 0 &&
            site_count >
                std::numeric_limits<std::size_t>::max() / individuals) {
            fail("PCA dosage matrix exceeds addressable memory");
        }
        std::vector<const LdSite*> eligible_sites;
        eligible_sites.reserve(site_count);
        for (const auto& site : ld_sites_) {
            if (site.pca_eligible) {
                eligible_sites.push_back(&site);
            }
        }
        std::vector<double> pca_values(site_count * individuals);
        constexpr std::size_t kPcaSitesPerBlock = 256;
        std::atomic<std::size_t> next_site{0};
        const std::size_t normalise_worker_count =
            std::min<std::size_t>(
                options_.threads > 1 ? options_.threads - 1 : 0,
                (site_count + kPcaSitesPerBlock - 1) /
                    kPcaSitesPerBlock);
        std::vector<std::thread> normalise_workers;
        const auto normalise_sites = [&] {
                while (true) {
                    const std::size_t begin =
                        next_site.fetch_add(kPcaSitesPerBlock);
                    if (begin >= site_count) {
                        return;
                    }
                    const std::size_t end = std::min(
                        begin + kPcaSitesPerBlock, site_count);
                    for (std::size_t site_index = begin;
                         site_index < end; ++site_index) {
                        const auto& site = *eligible_sites[site_index];
                        const double mean =
                            site.alt_frequency * 2.0;
                        const double divisor =
                            options_.pca_normalise
                                ? 1.0 /
                                      std::sqrt(
                                          site.alt_frequency *
                                          (1.0 -
                                           site.alt_frequency))
                                : 1.0;
                        for (std::size_t individual = 0;
                             individual < individuals; ++individual) {
                            const double genotype =
                                2.0 - site.dosage[individual];
                            pca_values[
                                individual * site_count + site_index] =
                                (genotype - mean) * divisor;
                        }
                    }
                }
        };
        if (normalise_worker_count == 0) {
            normalise_sites();
        } else {
            vcftools_ng::threads::start_pool(
                normalise_workers, normalise_worker_count, "pca-sites",
                [&] { next_site.store(site_count, std::memory_order_relaxed); },
                [&](std::size_t) { normalise_sites(); });
        }
        for (auto& worker : normalise_workers) {
            worker.join();
        }
        std::atomic<std::size_t> next_row{0};
        const std::size_t worker_count = std::min<std::size_t>(
            options_.threads > 1 ? options_.threads - 1 : 0,
            individuals);
        std::vector<std::thread> workers;
        const auto compute_rows = [&] {
                while (true) {
                    const std::size_t row = next_row.fetch_add(1);
                    if (row >= individuals) {
                        return;
                    }
                    for (std::size_t column = row;
                         column < individuals; ++column) {
                        double sum = 0.0;
                        const double* const row_values =
                            pca_values.data() + row * site_count;
                        const double* const column_values =
                            pca_values.data() + column * site_count;
                        for (std::size_t site = 0;
                             site < site_count; ++site) {
                            sum += row_values[site] *
                                   column_values[site];
                        }
                        matrix[row * individuals + column] = sum;
                    }
                }
        };
        if (worker_count == 0) {
            compute_rows();
        } else {
            vcftools_ng::threads::start_pool(
                workers, worker_count, "pca-rows",
                [&] { next_row.store(individuals, std::memory_order_relaxed); },
                [&](std::size_t) { compute_rows(); });
        }
        for (auto& worker : workers) {
            worker.join();
        }
        for (int row = 0; row < individual_count; ++row) {
            for (int column = 0; column < row; ++column) {
                matrix[
                    static_cast<std::size_t>(row) *
                        individual_count +
                    column] =
                    matrix[
                        static_cast<std::size_t>(column) *
                            individual_count +
                        row];
            }
        }
        for (double& value : matrix) {
            value /= site_count;
        }

        const auto eigen = legacy_dgeev(matrix, individual_count);
        for (const double imaginary : eigen.imaginary) {
            if (imaginary != 0.0) {
                fail("Complex eigenvalue");
            }
        }
        pca_ << "INDV";
        for (int index = 0; index < individual_count; ++index) {
            pca_ << "\tEIG_" << index;
        }
        pca_ << '\n' << "EIGENVALUE";
        for (const double value : eigen.real) {
            pca_ << '\t' << value;
        }
        pca_ << '\n';
        for (int row = 0; row < individual_count; ++row) {
            pca_ << sample_names_[row];
            for (int column = 0; column < individual_count; ++column) {
                pca_ << '\t'
                     << eigen.vectors[
                            row + column * individual_count];
            }
            pca_ << '\n';
        }
    }

    std::ofstream open(const std::string& suffix) {
        const std::string path = options_.output_prefix + suffix;
        return vcftools_ng::output::open_stream(path);
    }

    void finish(std::ofstream& stream, const std::string& suffix) {
        vcftools_ng::output::finish_stream(
            stream, options_.output_prefix + suffix);
    }

    const Options& options_;
    bcf_hdr_t* output_header_;
    vcftools_ng::resources::GenericOutputPlan resources_;
    std::ofstream freq_;
    std::ofstream counts_;
    std::ofstream missing_;
    std::ofstream depth_;
    std::ofstream mean_depth_;
    std::ofstream individual_depth_;
    std::ofstream individual_missingness_;
    std::ofstream heterozygosity_;
    std::ofstream hardy_weinberg_;
    std::ofstream site_quality_;
    std::ofstream site_pi_;
    std::ofstream window_pi_;
    std::ofstream tajima_;
    std::ofstream site_fst_;
    std::ofstream window_fst_;
    std::ofstream genotype_ld_;
    std::ofstream pca_;
    std::ofstream recode_;
    std::ostream* recode_stream_ = nullptr;
    std::string recode_batch_;
    std::unique_ptr<ExactBcfOutput> recode_bcf_;
    std::unique_ptr<DeterministicBgzfWriter> recode_vcf_gz_;
    std::vector<std::string> sample_names_;
    std::vector<double> individual_depth_sum_;
    std::vector<uint64_t> individual_depth_count_;
    std::vector<uint64_t> individual_data_count_;
    std::vector<uint64_t> individual_filtered_count_;
    std::vector<uint64_t> individual_missing_count_;
    std::vector<uint64_t> heterozygosity_sites_;
    std::vector<uint64_t> observed_homozygotes_;
    std::vector<double> expected_homozygotes_;
    uint64_t selected_chromosome_count_ = 0;
    int pi_window_step_ = 0;
    std::map<std::string, std::vector<PiWindow>> pi_windows_;
    std::vector<std::string> pi_chromosomes_;
    std::string previous_pi_chromosome_;
    std::map<
        std::string, std::vector<std::pair<int, double>>>
        tajima_windows_;
    std::vector<std::string> tajima_chromosomes_;
    std::string previous_tajima_chromosome_;
    double tajima_a1_ = 0.0;
    double tajima_a2_ = 0.0;
    double tajima_e1_ = 0.0;
    double tajima_e2_ = 0.0;
    int fst_window_step_ = 0;
    std::map<
        std::string, std::vector<std::array<double, 4>>>
        fst_windows_;
    std::vector<std::string> fst_chromosomes_;
    std::string previous_fst_chromosome_;
    vcftools_ng::OrderedSiteValidator ordered_sites_;
    std::vector<LdSite> ld_sites_;
    bool finished_ = false;
    struct StatisticFile {
        std::ostream* stream;
        SiteText SiteTextBlock::* field;
    };
    std::array<StatisticFile, 5> statistics_{};
    std::size_t statistics_count_ = 0;
    // Destroy writers before their streams on cancellation.
    std::vector<std::unique_ptr<vcftools_ng::output::StatisticsWriter>> statistics_writers_;
};

struct PipelineSummary {
    uint64_t total = 0;
    uint64_t kept = 0;
};

class OrderedCommitter {
public:
    OrderedCommitter(
        const Options& options, bcf_hdr_t* output_header,
        bool sample_selection_active,
        vcftools_ng::resources::GenericOutputPlan resources,
        unsigned statistics_writers,
        const vcftools_ng::input::AutomaticCpu* placement)
        : outputs_(
              options, output_header, sample_selection_active,
              resources, statistics_writers, placement),
          thin_selector_(options.thin_distance) {}

    void commit(std::vector<SiteResult>& results,
                BatchAnalysisPayload& analysis) {
        outputs_.begin_batch();
        for (std::size_t row = 0; row < results.size(); ++row) {
            auto& result = results[row];
            if (result.kept && !thin_selector_.keep(result)) {
                result.kept = false;
            }
            outputs_.write(
                result, analysis.state_row(row),
                analysis.depth_row(row),
                analysis.dosage_row(row),
                analysis.ld_bits.empty() ? nullptr : &analysis.ld_bits[row]);
            ++summary_.total;
            summary_.kept += result.kept;
        }
        outputs_.end_batch();
    }

    void commit_block(SiteTextBlock& block, std::size_t records) {
        summary_.total += records;
        summary_.kept += block.kept;
        outputs_.write_block(block);
    }

    void finish() {
        outputs_.finish();
    }

    const PipelineSummary& summary() const {
        return summary_;
    }

private:
    Outputs outputs_;
    ThinSelector thin_selector_;
    PipelineSummary summary_;
};

bool simple_bcf_statistics(const QueryPlan& plan, const SampleSelection& samples) {
    return plan.need_gt && !samples.active() && !plan.frequency_filter_active &&
           !plan.genotype_filter_active && !plan.mean_depth_filter_active;
}

// Thread-local record decoding uses process_site just as in an ordinary
// compute slice. The only data handed to the committer are formatted bytes.
class BcfStatisticsBlock final : public vcftools_ng::input::IndexedBlock {
public:
    BcfStatisticsBlock(const Options& options, const QueryPlan& plan,
                       const SiteSelector& selector, const SampleSelection& samples,
                       bcf_hdr_t* header, Scratch& scratch, OrderedCommitter& committer)
        : options_(options), plan_(plan), selector_(selector), samples_(samples),
          header_(header), scratch_(scratch), committer_(committer),
          simple_(simple_bcf_statistics(plan, samples)) {}

    std::size_t append(bcf1_t* record) override {
        auto result = process_site(options_, plan_, selector_, samples_, header_,
                                   nullptr, record, scratch_, nullptr, nullptr, nullptr, simple_);
        block_.append(options_, result);
        ++records_;
        return block_.freq.bytes.size() + block_.counts.bytes.size() +
               block_.missing.bytes.size() + block_.depth.bytes.size() +
               block_.mean_depth.bytes.size();
    }
    void commit() override { committer_.commit_block(block_, records_); }
private:
    const Options& options_;
    const QueryPlan& plan_;
    const SiteSelector& selector_;
    const SampleSelection& samples_;
    bcf_hdr_t* header_;
    Scratch& scratch_;
    OrderedCommitter& committer_;
    bool simple_;
    SiteTextBlock block_;
    std::size_t records_ = 0;
};

struct PipelineBatch {
    std::size_t id = 0;
    std::vector<vcftools_ng::input::RecordPtr> records;
    std::vector<SiteResult> results;
    BatchAnalysisPayload analysis;
    std::atomic<std::size_t> remaining_slices{0};
};

struct PipelineSlice {
    std::shared_ptr<PipelineBatch> batch;
    std::size_t begin = 0;
    std::size_t end = 0;
};

struct PipelineState {
    std::mutex mutex;
    std::condition_variable work_available;
    std::condition_variable completed_available;
    std::condition_variable batch_slot_available;
    std::deque<PipelineSlice> ready_slices;
    std::map<std::size_t, std::shared_ptr<PipelineBatch>>
        completed_batches;
    std::size_t in_flight_batches = 0;
    std::size_t produced_batches = 0;
    bool reader_done = false;
    bool cancelled = false;
    std::exception_ptr error;
};

// At small CPU budgets the caller can process sites between reading
// a bounded batch and writing it in order. Workers reuse their HTSlib
// header and scratch space. The phase boundary protects the lifetime
// of all records, including exceptional exits and partial launches.
template <class Work>
class BatchAssistants {
    // Exceptions must be captured by the lane before the rendezvous.
    static_assert(noexcept(std::declval<Work&>()(0u)));

public:
    BatchAssistants(unsigned count, Work work)
        : work_(std::move(work)), phase_(count + 1) {
        vcftools_ng::threads::start_pool(
            workers_, count, "compute",
            [&] {
                for (auto i = workers_.size(); i < count; ++i) {
                    phase_.arrive_and_drop();
                }
                stop();
            },
            [this](unsigned worker) {
                for (;;) {
                    phase_.arrive_and_wait();
                    if (finished_) {
                        return;
                    }
                    work_(worker + 1);
                    phase_.arrive_and_wait();
                }
            });
    }

    ~BatchAssistants() {
        stop();
        for (auto& thread : workers_) {
            thread.join();
        }
    }

    void process() noexcept {
        phase_.arrive_and_wait();
        work_(0);
        phase_.arrive_and_wait();
    }

private:
    void stop() noexcept {
        finished_ = true;
        phase_.arrive_and_wait();
    }

    Work work_;
    std::barrier<> phase_;
    std::vector<std::thread> workers_;
    bool finished_ = false;
};

PipelineSummary run_ordered_pipeline(
    const Options& options, const SiteSelector& selector,
    const SampleSelection& samples, bcf_hdr_t* header,
    vcftools_ng::input::OrderedShardSource& source,
    unsigned compute_threads, OrderedCommitter& committer,
    const QueryPlan& execution_plan) {
    if (source.uses_blocks()) {
        // HTSlib resizes per-worker decode buffers. Keep their size and
        // pointer updates off the neighboring worker's cache line.
        struct alignas(64) WorkerScratch { Scratch scratch; };
        std::vector<WorkerScratch> work(source.resources().input_threads);
        source.run_blocks([&](unsigned worker) {
            return std::make_unique<BcfStatisticsBlock>(
                options, execution_plan, selector, samples, header, work[worker].scratch, committer);
        });
        return committer.summary();
    }
    const bool simple = source.resources().bcf_statistics ==
                            vcftools_ng::input::BcfStreamMode::parallel &&
                        simple_bcf_statistics(execution_plan, samples);
    constexpr std::size_t max_in_flight_batches = 3;
    const std::size_t slices_per_worker = 4;
    const std::size_t target_slice =
        options.batch_size /
        std::max<std::size_t>(
            1, static_cast<std::size_t>(compute_threads) *
                   slices_per_worker);
    const std::size_t slice_size =
        std::clamp<std::size_t>(target_slice, 64, 256);
    const auto fail_reader_after_batches = test_fail_after(
        "VCFTOOLS_NG_TEST_FAIL_READER_AFTER_BATCHES");
    const auto fail_worker_after_records = test_fail_after(
        "VCFTOOLS_NG_TEST_FAIL_WORKER_AFTER_RECORDS");
    std::atomic<std::uint64_t> processed_worker_records{0};
    if (compute_threads == 0 || source.resources().assisted_recode) {
        struct alignas(64) Lane {
            HeaderPtr output_header;
            Scratch scratch;
            std::exception_ptr error;
        };
        std::vector<Lane> lanes(compute_threads + 1);
        for (auto& lane : lanes) {
            lane.output_header.reset(bcf_hdr_dup(samples.output_header(header)));
            if (!lane.output_header) {
                fail("Could not duplicate output header");
            }
        }
        std::vector<vcftools_ng::input::RecordPtr> records;
        std::vector<SiteResult> results;
        BatchAnalysisPayload analysis;
        constexpr std::size_t chunk_size = 16;
        std::atomic<std::size_t> next{0};
        auto process = [&](unsigned index) noexcept {
            auto& lane = lanes[index];
            try {
                const auto chunk = compute_threads ? chunk_size : records.size();
                for (;;) {
                    const auto begin = next.fetch_add(chunk, std::memory_order_relaxed);
                    if (begin >= records.size()) {
                        break;
                    }
                    const auto end = std::min(begin + chunk, records.size());
                    for (auto i = begin; i < end; ++i) {
                        if (fail_worker_after_records && processed_worker_records.fetch_add(
                                1, std::memory_order_relaxed) >= *fail_worker_after_records) {
                            fail("Injected ordered-pipeline worker failure");
                        }
                        results[i] = process_site(
                            options, execution_plan, selector, samples, header,
                            lane.output_header.get(), records[i].get(), lane.scratch,
                            analysis.state_row(i), analysis.depth_row(i), analysis.dosage_row(i));
                    }
                }
            } catch (...) {
                lane.error = std::current_exception();
                next.store(records.size(), std::memory_order_relaxed);
            }
        };
        std::optional<BatchAssistants<decltype(process)>> assistants;
        std::uint64_t batches = 0;
        while (true) {
            records = source.next_batch(options.batch_size);
            if (records.empty()) {
                break;
            }
            if (fail_reader_after_batches && batches >= *fail_reader_after_batches) {
                fail("Injected ordered-pipeline reader failure");
            }
            ++batches;
            results.clear();
            results.resize(records.size());
            analysis.reset(records.size(), static_cast<std::size_t>(samples.count()), options);
            next.store(0, std::memory_order_relaxed);
            if (compute_threads && records.size() > chunk_size) {
                if (!assistants) {
                    assistants.emplace(compute_threads, process);
                }
                assistants->process();
            } else {
                process(0);
            }
            for (const auto& lane : lanes) {
                if (lane.error) {
                    std::rethrow_exception(lane.error);
                }
            }
            committer.commit(results, analysis);
            source.recycle_records(records);
        }
        source.release_workers();
        return committer.summary();
    }
    PipelineState state;
    std::vector<HeaderPtr> worker_output_headers;
    // The output header is used only in the recode branch of process_site.
    worker_output_headers.resize(compute_threads);
    for (unsigned worker = 0; execution_plan.need_recode &&
         worker < compute_threads; ++worker) {
        HeaderPtr duplicate(
            bcf_hdr_dup(samples.output_header(header)));
        if (!duplicate) {
            fail("Could not duplicate worker output header");
        }
        worker_output_headers[worker] = std::move(duplicate);
    }

    const auto record_failure = [&](std::exception_ptr error) {
        {
            std::lock_guard lock(state.mutex);
            if (!state.error) {
                state.error = error;
            }
            state.cancelled = true;
        }
        state.work_available.notify_all();
        state.completed_available.notify_all();
        state.batch_slot_available.notify_all();
    };

    std::thread reader([&] {
        try {
            bool eof = false;
            std::uint64_t reader_batches = 0;
            while (!eof) {
                {
                    std::unique_lock lock(state.mutex);
                    state.batch_slot_available.wait(lock, [&] {
                        return state.cancelled ||
                               state.in_flight_batches <
                                   max_in_flight_batches;
                    });
                    if (state.cancelled) {
                        return;
                    }
                }

                auto batch = std::make_shared<PipelineBatch>();
                batch->records =
                    source.next_batch(options.batch_size);
                eof = batch->records.empty();

                if (fail_reader_after_batches &&
                    reader_batches >= *fail_reader_after_batches) {
                    fail("Injected ordered-pipeline reader failure");
                }
                ++reader_batches;

                if (batch->records.empty()) {
                    std::lock_guard lock(state.mutex);
                    state.reader_done = true;
                    state.work_available.notify_all();
                    state.completed_available.notify_all();
                    return;
                }

                batch->results.resize(batch->records.size());
                batch->analysis.reset(
                    batch->records.size(),
                    static_cast<std::size_t>(samples.count()), options);
                // Allocate slots before publishing the batch. Each slice
                // owns disjoint rows until the ordered commit moves them.
                if (execution_plan.ld_dosage_only &&
                    options.thin_distance <= 0) {
                    batch->analysis.ld_bits.resize(batch->records.size());
                }
                const std::size_t slice_count =
                    (batch->records.size() + slice_size - 1) /
                    slice_size;
                batch->remaining_slices.store(
                    slice_count, std::memory_order_relaxed);
                {
                    std::lock_guard lock(state.mutex);
                    batch->id = state.produced_batches++;
                    ++state.in_flight_batches;
                    for (std::size_t begin = 0;
                         begin < batch->records.size();
                         begin += slice_size) {
                        state.ready_slices.push_back(PipelineSlice{
                            batch, begin,
                            std::min(
                                begin + slice_size,
                                batch->records.size())});
                    }
                    if (eof) {
                        state.reader_done = true;
                    }
                }
                state.work_available.notify_all();
                if (eof) {
                    state.completed_available.notify_all();
                    return;
                }
            }
        } catch (...) {
            record_failure(std::current_exception());
        }
    });

    std::vector<std::thread> workers;
    // The reader is already running. A failed reserve or thread launch
    // must release its batch-slot wait before any local state unwinds.
    vcftools_ng::threads::start_pool(
        workers, compute_threads, "compute",
        [&] {
            record_failure(std::current_exception());
            reader.join();
        },
        [&](unsigned worker_index) {
            Scratch scratch;
            bcf_hdr_t* worker_output_header =
                worker_output_headers[worker_index].get();
            try {
                while (true) {
                    PipelineSlice slice;
                    {
                        std::unique_lock lock(state.mutex);
                        state.work_available.wait(lock, [&] {
                            return state.cancelled ||
                                   !state.ready_slices.empty() ||
                                   state.reader_done;
                        });
                        if (state.cancelled) {
                            return;
                        }
                        if (state.ready_slices.empty()) {
                            if (state.reader_done) {
                                return;
                            }
                            continue;
                        }
                        slice = std::move(state.ready_slices.front());
                        state.ready_slices.pop_front();
                    }

                    for (std::size_t index = slice.begin;
                         index < slice.end; ++index) {
                        if (fail_worker_after_records &&
                            processed_worker_records.fetch_add(
                                1, std::memory_order_relaxed) >=
                                *fail_worker_after_records) {
                            fail("Injected ordered-pipeline worker failure");
                        }
                        slice.batch->results[index] = process_site(
                            options, execution_plan, selector, samples, header,
                            worker_output_header,
                            slice.batch->records[index].get(), scratch,
                            slice.batch->analysis.state_row(index),
                            slice.batch->analysis.depth_row(index),
                            slice.batch->analysis.dosage_row(index), simple);
                        auto& analysis = slice.batch->analysis;
                        if (!analysis.ld_bits.empty() &&
                            slice.batch->results[index].kept) {
                            pack_ld_genotypes(analysis.ld_bits[index],
                                              analysis.dosage_row(index),
                                              analysis.sample_count);
                        }
                    }
                    if (slice.batch->remaining_slices.fetch_sub(
                            1, std::memory_order_acq_rel) == 1) {
                        {
                            std::lock_guard lock(state.mutex);
                            state.completed_batches.emplace(
                                slice.batch->id, slice.batch);
                        }
                        state.completed_available.notify_one();
                    }
                }
            } catch (...) {
                record_failure(std::current_exception());
            }
        });

    std::size_t next_batch = 0;
    try {
        while (true) {
            std::shared_ptr<PipelineBatch> batch;
            {
                std::unique_lock lock(state.mutex);
                state.completed_available.wait(lock, [&] {
                    return state.cancelled ||
                           state.completed_batches.contains(next_batch) ||
                           (state.reader_done &&
                            next_batch == state.produced_batches);
                });
                if (state.cancelled) {
                    break;
                }
                if (state.reader_done &&
                    next_batch == state.produced_batches) {
                    break;
                }
                auto completed =
                    state.completed_batches.find(next_batch);
                batch = std::move(completed->second);
                state.completed_batches.erase(completed);
            }

            committer.commit(batch->results, batch->analysis);
            source.recycle_records(batch->records);
            ++next_batch;
            {
                std::lock_guard lock(state.mutex);
                --state.in_flight_batches;
            }
            state.batch_slot_available.notify_one();
        }
    } catch (...) {
        record_failure(std::current_exception());
    }

    reader.join();
    for (auto& worker : workers) {
        worker.join();
    }
    if (state.error) {
        std::rethrow_exception(state.error);
    }
    source.release_workers();
    return committer.summary();
}

bool has_unsupported_diff_filters(const Options& options) {
    return
        !options.site_filters_to_keep.empty() ||
        !options.site_filters_to_remove.empty() ||
        options.remove_all_filtered_sites ||
        !options.info_flags_to_keep.empty() ||
        !options.info_flags_to_remove.empty() ||
        !options.genotype_filters_to_remove.empty() ||
        options.remove_all_filtered_genotypes ||
        options.min_alleles != -1 ||
        options.max_alleles != std::numeric_limits<int>::max() ||
        options.remove_indels || options.keep_only_indels ||
        options.min_qual >= 0.0 || options.min_gq >= 0.0 ||
        options.min_dp >= 0 ||
        options.max_dp != std::numeric_limits<int>::max() ||
        options.min_mean_dp >= 0.0 ||
        options.max_mean_dp != std::numeric_limits<double>::max() ||
        options.min_call_rate > 0.0 ||
        options.max_missing_count != std::numeric_limits<int>::max() ||
        options.min_maf >= 0.0 ||
        options.max_maf != std::numeric_limits<double>::max() ||
        options.min_mac >= 0 ||
        options.max_mac != std::numeric_limits<int>::max() ||
        options.min_hwe >= 0.0 || options.thin_distance >= 0 ||
        options.min_non_ref_af >= 0.0 ||
        options.max_non_ref_af != std::numeric_limits<double>::max() ||
        options.min_non_ref_af_any >= 0.0 ||
        options.max_non_ref_af_any !=
            std::numeric_limits<double>::max() ||
        options.min_non_ref_ac >= 0 ||
        options.max_non_ref_ac != std::numeric_limits<int>::max() ||
        options.min_non_ref_ac_any >= 0 ||
        options.max_non_ref_ac_any != std::numeric_limits<int>::max();
}

class DiffRecordStream {
public:
    DiffRecordStream(
        const std::string& path, const Options& options,
        unsigned io_threads, std::optional<int> indexed_rid = std::nullopt)
        : path_(path),
          input_(hts_open(path.c_str(), "r")) {
        if (!input_) {
            fail("Could not open diff input: " + path);
        }
        if (io_threads > 0 &&
            hts_set_threads(
                input_.get(), static_cast<int>(io_threads)) != 0) {
            fail("Could not enable diff input threads: " + path);
        }
        header_.reset(bcf_hdr_read(input_.get()));
        if (!header_) {
            fail("Could not read diff input header: " + path);
        }
        selector_ =
            std::make_unique<SiteSelector>(options, header_.get());
        if (indexed_rid.has_value()) {
            index_.reset(bcf_index_load(path.c_str()));
            if (!index_) {
                fail("Could not load BCF index for parallel diff: " + path);
            }
            iterator_.reset(bcf_itr_queryi(
                index_.get(), *indexed_rid, 0, HTS_POS_MAX));
            if (!iterator_) {
                fail("Could not create BCF contig iterator for parallel diff");
            }
        }
        record_.reset(bcf_init());
        advance();
    }

    bool present() const {
        return present_;
    }

    bcf1_t* record() const {
        return record_.get();
    }

    bcf_hdr_t* header() const {
        return header_.get();
    }

    std::string chromosome() const {
        return bcf_hdr_id2name(header_.get(), record_->rid);
    }

    int position() const {
        return record_->pos + 1;
    }

    void advance() {
        present_ = false;
        while (true) {
            const int status = iterator_
                                   ? bcf_itr_next(
                                         input_.get(), iterator_.get(),
                                         record_.get())
                                   : bcf_read(
                                         input_.get(), header_.get(),
                                         record_.get());
            if (status == -1) {
                return;
            }
            if (status < -1) {
                fail("HTSlib failed while reading diff input: " + path_);
            }
            if (!selector_->keep(record_.get(), header_.get())) {
                continue;
            }
            bcf_unpack(record_.get(), BCF_UN_ALL);
            present_ = true;
            return;
        }
    }

private:
    std::string path_;
    HtsFilePtr input_;
    HeaderPtr header_;
    IndexPtr index_;
    IteratorPtr iterator_;
    std::unique_ptr<SiteSelector> selector_;
    RecordPtr record_;
    bool present_ = false;
};

struct DiffGenotypeScratch {
    int32_t* first = nullptr;
    int first_capacity = 0;
    int32_t* second = nullptr;
    int second_capacity = 0;

    ~DiffGenotypeScratch() {
        std::free(first);
        std::free(second);
    }
};

using DiffSampleMap =
    std::map<std::string, std::pair<int, int>>;

DiffSampleMap make_diff_sample_map(
    const SampleSelection& first_selection, bcf_hdr_t* first_header,
    const SampleSelection& second_selection, bcf_hdr_t* second_header) {
    DiffSampleMap samples;
    for (const int sample : first_selection.indices()) {
        samples[first_header->samples[sample]].first = sample;
        samples[first_header->samples[sample]].second = -1;
    }
    for (const int sample : second_selection.indices()) {
        const std::string name = second_header->samples[sample];
        const auto found = samples.find(name);
        if (found == samples.end()) {
            samples[name] = {-1, sample};
        } else {
            found->second.second = sample;
        }
    }
    return samples;
}

std::string reference_allele(bcf1_t* record) {
    return record->n_allele > 0 ? record->d.allele[0] : "";
}

std::string alternate_alleles(bcf1_t* record) {
    std::ostringstream output;
    for (int allele = 1; allele < record->n_allele; ++allele) {
        if (allele > 1) {
            output << ',';
        }
        output << record->d.allele[allele];
    }
    return output.str();
}

struct DiploidGenotype {
    int first = -1;
    int second = -1;

    bool fully_missing() const {
        return first < 0 && second < 0;
    }
};

DiploidGenotype get_diploid_genotype(
    const int32_t* genotypes, int count, int sample_count, int sample) {
    if (count <= 0 || sample_count <= 0) {
        return {};
    }
    const int ploidy = count / sample_count;
    if (ploidy < 2) {
        return {};
    }
    const int32_t first = genotypes[sample * ploidy];
    const int32_t second = genotypes[sample * ploidy + 1];
    const auto decode = [](int32_t value) {
        return value == bcf_int32_vector_end ||
                       bcf_gt_is_missing(value)
                   ? -1
                   : bcf_gt_allele(value);
    };
    return {decode(first), decode(second)};
}

bool same_unphased_genotype(
    const DiploidGenotype& first, const DiploidGenotype& second) {
    return
        (first.first == second.first &&
         first.second == second.second) ||
        (first.first == second.second &&
         first.second == second.first);
}

bool same_unphased_allele_strings(
    const DiploidGenotype& first, bcf1_t* first_record,
    const DiploidGenotype& second, bcf1_t* second_record) {
    const auto allele_string = [](bcf1_t* record, int allele) {
        return allele < 0
            ? std::string(".")
            : std::string(record->d.allele[allele]);
    };
    const std::string first_a =
        allele_string(first_record, first.first);
    const std::string first_b =
        allele_string(first_record, first.second);
    const std::string second_a =
        allele_string(second_record, second.first);
    const std::string second_b =
        allele_string(second_record, second.second);
    return
        (first_a == second_a && first_b == second_b) ||
        (first_a == second_b && first_b == second_a);
}

struct DiffSiteCounts {
    uint64_t common_called = 0;
    uint64_t discordant = 0;
};

DiffSiteCounts compare_site_genotypes(
    bcf_hdr_t* first_header, bcf1_t* first_record,
    bcf_hdr_t* second_header, bcf1_t* second_record,
    const DiffSampleMap& samples, DiffGenotypeScratch& scratch,
    std::map<std::string, DiffSiteCounts>* individual_counts) {
    const int first_count = bcf_get_genotypes(
        first_header, first_record, &scratch.first,
        &scratch.first_capacity);
    const int second_count = bcf_get_genotypes(
        second_header, second_record, &scratch.second,
        &scratch.second_capacity);
    const bool matching_alleles =
        reference_allele(first_record) ==
            reference_allele(second_record) &&
        alternate_alleles(first_record) ==
            alternate_alleles(second_record);

    DiffSiteCounts site;
    for (const auto& [name, indices] : samples) {
        if (indices.first < 0 || indices.second < 0) {
            continue;
        }
        const auto first = get_diploid_genotype(
            scratch.first, first_count,
            bcf_hdr_nsamples(first_header), indices.first);
        const auto second = get_diploid_genotype(
            scratch.second, second_count,
            bcf_hdr_nsamples(second_header), indices.second);
        if (first.fully_missing() || second.fully_missing()) {
            continue;
        }
        ++site.common_called;
        bool match = false;
        if (matching_alleles) {
            match = same_unphased_genotype(first, second);
        } else {
            match = same_unphased_allele_strings(
                first, first_record, second, second_record);
        }
        if (!match) {
            ++site.discordant;
        }
        if (individual_counts != nullptr) {
            auto& individual = (*individual_counts)[name];
            ++individual.common_called;
            individual.discordant += !match;
        }
    }
    return site;
}

void write_diff_individuals(
    const Options& options, const DiffSampleMap& samples) {
    const std::string path =
        options.output_prefix + ".diff.indv_in_files";
    std::ofstream output =
        vcftools_ng::output::open_stream(path);
    output << "INDV\tFILES\n";
    for (const auto& [name, indices] : samples) {
        output << name << '\t';
        if (indices.first >= 0 && indices.second >= 0) {
            output << 'B';
        } else if (indices.first >= 0) {
            output << '1';
        } else {
            output << '2';
        }
        output << '\n';
    }
    vcftools_ng::output::finish_stream(output, path);
}

struct ParallelDiffContigResult {
    std::string site_discordance;
    std::map<std::string, DiffSiteCounts> individual_counts;
    std::uint64_t common_sites = 0;
    std::uint64_t first_only = 0;
    std::uint64_t second_only = 0;
};

ParallelDiffContigResult compare_diff_contig(
    const Options& options, const std::string& chromosome,
    int first_rid, int second_rid, const DiffSampleMap& samples) {
    DiffRecordStream first(options.input, options, 0, first_rid);
    DiffRecordStream second(options.diff_input, options, 0, second_rid);
    ParallelDiffContigResult result;
    std::ostringstream site_discordance;
    DiffGenotypeScratch scratch;
    while (first.present() || second.present()) {
        int comparison = 0;
        if (!second.present()) {
            comparison = -1;
        } else if (!first.present()) {
            comparison = 1;
        } else {
            comparison =
                first.position() < second.position()
                    ? -1
                    : (first.position() > second.position() ? 1 : 0);
        }
        if (comparison < 0) {
            ++result.first_only;
            if (options.output_diff_site_discordance) {
                site_discordance
                    << chromosome << '\t' << first.position()
                    << "\t1\t0\t0\t0\t"
                    << std::numeric_limits<double>::quiet_NaN() << '\n';
            }
            first.advance();
            continue;
        }
        if (comparison > 0) {
            ++result.second_only;
            if (options.output_diff_site_discordance) {
                site_discordance
                    << chromosome << '\t' << second.position()
                    << "\t2\t0\t0\t0\t"
                    << std::numeric_limits<double>::quiet_NaN() << '\n';
            }
            second.advance();
            continue;
        }

        std::string first_ref = reference_allele(first.record());
        std::string second_ref = reference_allele(second.record());
        if (first_ref == "N" || first_ref == "." || first_ref.empty()) {
            first_ref = second_ref;
        }
        if (second_ref == "N" || second_ref == "." ||
            second_ref.empty()) {
            second_ref = first_ref;
        }
        if (first_ref != second_ref &&
            first_ref != "N" && second_ref != "N" &&
            first_ref != "." && second_ref != "." &&
            !first_ref.empty() && !second_ref.empty()) {
            first.advance();
            second.advance();
            continue;
        }

        ++result.common_sites;
        const bool matching_alleles =
            first_ref == second_ref &&
            alternate_alleles(first.record()) ==
                alternate_alleles(second.record());
        const auto counts = compare_site_genotypes(
            first.header(), first.record(),
            second.header(), second.record(), samples, scratch,
            options.output_diff_individual_discordance
                ? &result.individual_counts
                : nullptr);
        if (options.output_diff_site_discordance) {
            site_discordance
                << chromosome << '\t' << first.position()
                << "\tB\t" << matching_alleles << '\t'
                << counts.common_called << '\t' << counts.discordant
                << '\t'
                << counts.discordant /
                       static_cast<double>(counts.common_called)
                << '\n';
        }
        first.advance();
        second.advance();
    }
    result.site_discordance = std::move(site_discordance).str();
    return result;
}

bool usable_bcf_csi(const std::string& path) {
    if (!input_is_bcf(path) ||
        !std::filesystem::is_regular_file(path + ".csi")) {
        return false;
    }
    IndexPtr index(bcf_index_load(path.c_str()));
    return index != nullptr;
}

std::optional<int> run_parallel_indexed_diff(const Options& options) {
    if (options.threads <= 1 || options.output_diff_sites_in_files ||
        !(options.output_diff_site_discordance ||
          options.output_diff_individual_discordance) ||
        !usable_bcf_csi(options.input) ||
        !usable_bcf_csi(options.diff_input)) {
        return std::nullopt;
    }

    DiffRecordStream first_probe(options.input, options, 0);
    DiffRecordStream second_probe(options.diff_input, options, 0);
    if (first_probe.header()->n[BCF_DT_CTG] !=
        second_probe.header()->n[BCF_DT_CTG]) {
        return std::nullopt;
    }
    const int contig_count = first_probe.header()->n[BCF_DT_CTG];
    std::vector<std::string> chromosomes;
    chromosomes.reserve(static_cast<std::size_t>(contig_count));
    for (int rid = 0; rid < contig_count; ++rid) {
        const std::string first_name =
            bcf_hdr_id2name(first_probe.header(), rid);
        const std::string second_name =
            bcf_hdr_id2name(second_probe.header(), rid);
        if (first_name != second_name) {
            return std::nullopt;
        }
        chromosomes.push_back(first_name);
    }
    SampleSelection first_selection(options, first_probe.header());
    SampleSelection second_selection(options, second_probe.header());
    const auto samples = make_diff_sample_map(
        first_selection, first_probe.header(),
        second_selection, second_probe.header());

    if (options.output_diff_individuals_in_files) {
        write_diff_individuals(options, samples);
    }
    std::vector<std::optional<ParallelDiffContigResult>> results(
        chromosomes.size());
    std::atomic<std::size_t> next_contig{0};
    std::atomic<bool> cancelled{false};
    std::mutex error_mutex;
    std::exception_ptr error;
    const std::size_t worker_count = std::min<std::size_t>(
        options.threads > 1 ? options.threads - 1 : 1,
        std::max<std::size_t>(1, chromosomes.size()));
    std::vector<std::thread> workers;
    vcftools_ng::threads::start_pool(
        workers, worker_count, "diff",
        [&] { cancelled.store(true, std::memory_order_relaxed); },
        [&](std::size_t) {
            try {
                while (!cancelled.load(std::memory_order_relaxed)) {
                    const std::size_t rid =
                        next_contig.fetch_add(1, std::memory_order_relaxed);
                    if (rid >= chromosomes.size()) {
                        return;
                    }
                    results[rid] = compare_diff_contig(
                        options, chromosomes[rid],
                        static_cast<int>(rid), static_cast<int>(rid),
                        samples);
                }
            } catch (...) {
                std::lock_guard lock(error_mutex);
                if (!error) {
                    error = std::current_exception();
                }
                cancelled.store(true, std::memory_order_relaxed);
            }
        });
    for (auto& worker : workers) {
        worker.join();
    }
    if (error) {
        std::rethrow_exception(error);
    }

    std::ofstream site_discordance;
    if (options.output_diff_site_discordance) {
        site_discordance = vcftools_ng::output::open_stream(
            options.output_prefix + ".diff.sites");
        site_discordance
            << "CHROM\tPOS\tFILES\tMATCHING_ALLELES"
            << "\tN_COMMON_CALLED\tN_DISCORD\tDISCORDANCE\n";
    }
    std::map<std::string, DiffSiteCounts> individual_counts;
    std::uint64_t common_sites = 0;
    std::uint64_t first_only = 0;
    std::uint64_t second_only = 0;
    for (auto& result : results) {
        if (!result.has_value()) {
            fail("Parallel diff contig result is missing");
        }
        if (options.output_diff_site_discordance) {
            site_discordance << result->site_discordance;
        }
        for (const auto& [name, counts] : result->individual_counts) {
            individual_counts[name].common_called += counts.common_called;
            individual_counts[name].discordant += counts.discordant;
        }
        common_sites += result->common_sites;
        first_only += result->first_only;
        second_only += result->second_only;
    }
    if (options.output_diff_individual_discordance) {
        const std::string path = options.output_prefix + ".diff.indv";
        std::ofstream output = vcftools_ng::output::open_stream(path);
        output << "INDV\tN_COMMON_CALLED\tN_DISCORD\tDISCORDANCE\n";
        for (const auto& [name, indices] : samples) {
            (void)indices;
            const auto counts = individual_counts[name];
            output << name << '\t' << counts.common_called << '\t'
                   << counts.discordant << '\t'
                   << counts.discordant /
                          static_cast<double>(counts.common_called)
                   << '\n';
        }
        vcftools_ng::output::finish_stream(output, path);
    }
    if (options.output_diff_site_discordance) {
        vcftools_ng::output::finish_stream(
            site_discordance, options.output_prefix + ".diff.sites");
    }
    std::cerr << "Diff backend: indexed-contig-parallel\n"
              << "Diff workers: " << worker_count << "\n"
              << "Diff common sites: " << common_sites << "\n"
              << "Diff sites only in first: " << first_only << "\n"
              << "Diff sites only in second: " << second_only << "\n";
    return 0;
}

int run_diff(const Options& options) {
    if (has_unsupported_diff_filters(options)) {
        fail(
            "This v0.11 diff engine currently supports chromosome, "
            "position, BED and sample selection filters; other filters "
            "must be applied before comparison");
    }
    if (options.output_diff_sites_in_files &&
        (options.output_diff_site_discordance ||
         options.output_diff_individual_discordance)) {
        fail(
            "--diff-site cannot yet share a scan with discordance outputs "
            "when overlapping indels are present");
    }
    if (const auto parallel = run_parallel_indexed_diff(options);
        parallel.has_value()) {
        return *parallel;
    }

    // Each hts_set_threads(k) pool creates k workers plus one hidden queue
    // coordinator.  Both inputs are live concurrently with the caller, so
    // 1 + 2 * (k + 1) must fit inside the strict process budget.
    const unsigned io_threads =
        options.threads >= 5
            ? std::min(4u, (options.threads - 3u) / 2u)
            : 0;
    std::cerr << "Diff HTSlib I/O threads per input: "
              << io_threads << "\n"
              << "Diff HTSlib coordinator threads: "
              << (io_threads > 0 ? 2 : 0) << "\n"
              << "Diff total HTSlib I/O threads: "
              << io_threads * 2u << "\n";
    DiffRecordStream first(options.input, options, io_threads);
    DiffRecordStream second(options.diff_input, options, io_threads);
    SampleSelection first_selection(options, first.header());
    SampleSelection second_selection(options, second.header());
    const auto samples = make_diff_sample_map(
        first_selection, first.header(),
        second_selection, second.header());

    if (options.output_diff_individuals_in_files) {
        write_diff_individuals(options, samples);
    }
    const bool needs_site_scan =
        options.output_diff_sites_in_files ||
        options.output_diff_site_discordance ||
        options.output_diff_individual_discordance;
    if (!needs_site_scan) {
        return 0;
    }

    std::ofstream sites_in_files;
    if (options.output_diff_sites_in_files) {
        sites_in_files = vcftools_ng::output::open_stream(
            options.output_prefix + ".diff.sites_in_files");
        sites_in_files
            << "CHROM\tPOS1\tPOS2\tIN_FILE"
            << "\tREF1\tREF2\tALT1\tALT2\n";
    }
    std::ofstream site_discordance;
    if (options.output_diff_site_discordance) {
        site_discordance = vcftools_ng::output::open_stream(
            options.output_prefix + ".diff.sites");
        site_discordance
            << "CHROM\tPOS\tFILES\tMATCHING_ALLELES"
            << "\tN_COMMON_CALLED\tN_DISCORD\tDISCORDANCE\n";
    }

    std::map<std::string, int> chromosome_order;
    for (int rid = 0;
         rid < first.header()->n[BCF_DT_CTG]; ++rid) {
        chromosome_order.emplace(
            bcf_hdr_id2name(first.header(), rid), rid);
    }
    std::map<std::string, DiffSiteCounts> individual_counts;
    DiffGenotypeScratch scratch;
    uint64_t common_sites = 0;
    uint64_t first_only = 0;
    uint64_t second_only = 0;

    while (first.present() || second.present()) {
        int comparison = 0;
        if (!second.present()) {
            comparison = -1;
        } else if (!first.present()) {
            comparison = 1;
        } else if (first.chromosome() == second.chromosome()) {
            comparison =
                first.position() < second.position()
                    ? -1
                    : (first.position() > second.position() ? 1 : 0);
        } else {
            const auto first_rank =
                chromosome_order.find(first.chromosome());
            const auto second_rank =
                chromosome_order.find(second.chromosome());
            if (first_rank == chromosome_order.end() ||
                second_rank == chromosome_order.end()) {
                fail(
                    "Both diff inputs must use the same chromosome "
                    "ordering");
            }
            comparison =
                first_rank->second < second_rank->second ? -1 : 1;
        }

        if (comparison < 0 && options.output_diff_sites_in_files &&
            second.present() &&
            first.chromosome() == second.chromosome() &&
            second.position() <
                first.position() +
                    static_cast<int>(
                        reference_allele(first.record()).size())) {
            sites_in_files
                << first.chromosome() << '\t' << first.position()
                << '\t' << second.position() << "\tO\t"
                << reference_allele(first.record()) << '\t'
                << reference_allele(second.record()) << '\t'
                << alternate_alleles(first.record()) << '\t'
                << alternate_alleles(second.record()) << '\n';
            first.advance();
            second.advance();
            continue;
        }
        if (comparison > 0 && options.output_diff_sites_in_files &&
            first.present() &&
            first.chromosome() == second.chromosome() &&
            first.position() <
                second.position() +
                    static_cast<int>(
                        reference_allele(second.record()).size())) {
            sites_in_files
                << first.chromosome() << '\t' << first.position()
                << '\t' << second.position() << "\tO\t"
                << reference_allele(first.record()) << '\t'
                << reference_allele(second.record()) << '\t'
                << alternate_alleles(first.record()) << '\t'
                << alternate_alleles(second.record()) << '\n';
            first.advance();
            second.advance();
            continue;
        }

        if (comparison < 0) {
            ++first_only;
            if (options.output_diff_sites_in_files) {
                sites_in_files
                    << first.chromosome() << '\t' << first.position()
                    << "\t.\t1\t"
                    << reference_allele(first.record()) << "\t.\t"
                    << alternate_alleles(first.record()) << "\t.\n";
            }
            if (options.output_diff_site_discordance) {
                site_discordance
                    << first.chromosome() << '\t' << first.position()
                    << "\t1\t0\t0\t0\t"
                    << std::numeric_limits<double>::quiet_NaN()
                    << '\n';
            }
            first.advance();
            continue;
        }
        if (comparison > 0) {
            ++second_only;
            if (options.output_diff_sites_in_files) {
                sites_in_files
                    << second.chromosome() << "\t.\t"
                    << second.position() << "\t2\t.\t"
                    << reference_allele(second.record()) << "\t.\t"
                    << alternate_alleles(second.record()) << '\n';
            }
            if (options.output_diff_site_discordance) {
                site_discordance
                    << second.chromosome() << '\t' << second.position()
                    << "\t2\t0\t0\t0\t"
                    << std::numeric_limits<double>::quiet_NaN()
                    << '\n';
            }
            second.advance();
            continue;
        }

        std::string first_ref = reference_allele(first.record());
        std::string second_ref = reference_allele(second.record());
        if (first_ref == "N" || first_ref == "." || first_ref.empty()) {
            first_ref = second_ref;
        }
        if (second_ref == "N" || second_ref == "." ||
            second_ref.empty()) {
            second_ref = first_ref;
        }
        if (first_ref != second_ref &&
            first_ref != "N" && second_ref != "N" &&
            first_ref != "." && second_ref != "." &&
            !first_ref.empty() && !second_ref.empty()) {
            if (options.output_diff_sites_in_files) {
                sites_in_files
                    << first.chromosome() << '\t' << first.position()
                    << '\t' << second.position() << "\tO\t"
                    << first_ref << '\t' << second_ref << '\t'
                    << alternate_alleles(first.record()) << '\t'
                    << alternate_alleles(second.record()) << '\n';
            }
            first.advance();
            second.advance();
            continue;
        }

        ++common_sites;
        const bool matching_alleles =
            first_ref == second_ref &&
            alternate_alleles(first.record()) ==
                alternate_alleles(second.record());
        if (options.output_diff_sites_in_files) {
            sites_in_files
                << first.chromosome() << '\t' << first.position()
                << '\t' << second.position() << "\tB\t"
                << first_ref << '\t' << second_ref << '\t'
                << alternate_alleles(first.record()) << '\t'
                << alternate_alleles(second.record()) << '\n';
        }
        if (options.output_diff_site_discordance ||
            options.output_diff_individual_discordance) {
            const auto counts = compare_site_genotypes(
                first.header(), first.record(),
                second.header(), second.record(), samples, scratch,
                options.output_diff_individual_discordance
                    ? &individual_counts
                    : nullptr);
            if (options.output_diff_site_discordance) {
                site_discordance
                    << first.chromosome() << '\t' << first.position()
                    << "\tB\t" << matching_alleles << '\t'
                    << counts.common_called << '\t'
                    << counts.discordant << '\t'
                    << counts.discordant /
                           static_cast<double>(counts.common_called)
                    << '\n';
            }
        }
        first.advance();
        second.advance();
    }

    if (options.output_diff_individual_discordance) {
        const std::string path = options.output_prefix + ".diff.indv";
        std::ofstream output =
            vcftools_ng::output::open_stream(path);
        output
            << "INDV\tN_COMMON_CALLED\tN_DISCORD\tDISCORDANCE\n";
        for (const auto& [name, indices] : samples) {
            (void)indices;
            const auto counts = individual_counts[name];
            output << name << '\t' << counts.common_called << '\t'
                   << counts.discordant << '\t'
                   << counts.discordant /
                          static_cast<double>(counts.common_called)
                   << '\n';
        }
        vcftools_ng::output::finish_stream(output, path);
    }

    vcftools_ng::output::finish_stream(
        sites_in_files,
        options.output_prefix + ".diff.sites_in_files");
    vcftools_ng::output::finish_stream(
        site_discordance,
        options.output_prefix + ".diff.sites");

    std::cerr << "Diff common sites: " << common_sites << "\n"
              << "Diff sites only in first: " << first_only << "\n"
              << "Diff sites only in second: " << second_only << "\n";
    return 0;
}

int run(const Options& options, vcftools_ng::input::AutomaticCpu* jobs) {
    if (!options.diff_input.empty()) {
        std::cerr << "Execution kernel: two-file-diff\n"
                  << "Execution components: "
                  << execution_components(options) << "\n"
                  << "Fused text fast path: not applicable\n";
        return run_diff(options);
    }
    const QueryPlan query_plan = compile_query_plan(options);
    if (query_plan.fused_eligible) {
        const std::string& input_format = query_plan.input_format;
        const bool text_vcf = query_plan.text_vcf();
        if (text_vcf) {
            std::cerr
                << "Execution kernel: "
                << (options.output_recode ||
                            options.output_recode_vcf_gz
                        ? "fused-text-filter-recode"
                        : "fused-text-site-statistics")
                << "\n"
                << "Execution components: "
                << execution_components(options) << "\n"
                << "Fused text fast path: selected\n"
                << "Parser policy: "
                << fused_text_parser_policy() << "\n"
                << "Decode fields: "
                << query_decode_fields(query_plan) << "\n";
        }
        if (input_format == "Plain VCF" ||
            input_format == "gzip-compressed VCF") {
            std::cerr
                << "Index policy: "
                << input_backend_option_name(
                       options.input_backend)
                << "\n"
                << "Index workload: "
                << (options.output_recode ||
                            options.output_recode_vcf_gz
                        ? "full recode\n"
                        : "compact site statistics\n")
                << "Existing sidecar: none\n"
                << "Index validation: not applicable\n"
                << "Decision: "
                << (input_format == "Plain VCF"
                        ? "CSI/TBI is not applicable to Plain VCF"
                        : "CSI/TBI requires BGZF compression")
                << "\n"
                << "Reason: direct fused " << input_format
                << (options.output_recode ||
                            options.output_recode_vcf_gz
                        ? " filtering/recode path; "
                        : " site-statistics path; ")
                << options.threads << " effective threads\n";
        }
        vcftools_ng::input::SourceOptions fast_options{
            .path = options.input,
            .requested_backend = options.input_backend,
            .total_threads = options.threads,
            .target_batch_records = options.batch_size,
            .parallel_safe = true,
            .workload =
                options.output_recode ||
                        options.output_recode_vcf_gz
                    ? vcftools_ng::input::WorkloadProfile::
                          full_recode
                    : vcftools_ng::input::WorkloadProfile::
                          compact_site_statistics,
            .bcftools_path = options.bcftools_path,
            .active_background_threads = 0,
            .index_path = {},
            .selected_contigs = options.chromosomes_to_keep,
            .start_position = -1,
            .end_position = std::numeric_limits<int>::max(),
            .jobs = jobs,
            .checked_index = options.checked_index,
        };
        std::ofstream fast_recode_plain;
        std::ostream* fast_recode_stream = nullptr;
        std::unique_ptr<DeterministicBgzfWriter> fast_recode_bgzf;
        std::optional<
            vcftools_ng::resources::FusedBgzfRecodePlan>
            fused_bgzf_resources;
        if (text_vcf && options.output_recode) {
            if (options.output_stdout) {
                fast_recode_stream = &std::cout;
            } else {
                fast_recode_plain =
                    vcftools_ng::output::open_stream(
                        options.output_prefix + ".recode.vcf");
                fast_recode_stream = &fast_recode_plain;
            }
        }
        if (text_vcf && options.output_recode_vcf_gz) {
            const bool parallel_to_bgzf_only =
                (input_format == "Plain VCF" || input_format == "BGZF VCF") &&
                !options.output_recode &&
                !query_plan.any_site_stat;
            // Select CPUs before creating the writer so its workers inherit
            // the same physical-core mask as the parallel readers.
            if (parallel_to_bgzf_only && jobs &&
                options.input_backend == vcftools_ng::input::Backend::automatic) {
                fast_options.total_threads = jobs->physical_readers(options.threads);
            }
            fused_bgzf_resources =
                vcftools_ng::resources::plan_fused_bgzf_recode(
                    fast_options.total_threads, parallel_to_bgzf_only);
            fast_options.active_background_threads =
                fused_bgzf_resources->compression_threads +
                fused_bgzf_resources->queue.separate_writer;
            const bool spread = parallel_to_bgzf_only && jobs &&
                options.input_backend == vcftools_ng::input::Backend::automatic &&
                fused_bgzf_resources->queue.separate_writer &&
                jobs->spread_text_output(fast_options.active_background_threads);
            if (spread) {
                std::cerr << "BGZF text output CPU targets: "
                          << fast_options.active_background_threads << '\n';
            }
            fast_recode_bgzf =
                std::make_unique<DeterministicBgzfWriter>(
                    options.output_prefix + ".recode.vcf.gz",
                    fused_bgzf_resources->compression_threads,
                    fused_bgzf_resources->queue,
                    fused_bgzf_resources->grow_on_demand,
                    spread ? jobs : nullptr);
        }
        const auto fast_recode_sink =
            [&](std::string& text) {
                if (fast_recode_stream != nullptr) {
                    fast_recode_stream->write(
                        text.data(),
                        static_cast<std::streamsize>(text.size()));
                    if (!*fast_recode_stream) {
                        fail("Could not write fast recoded VCF");
                    }
                }
                if (fast_recode_bgzf) {
                    fast_recode_bgzf->append_batch(text);
                }
        };
        const std::uint16_t fast_capabilities =
            static_cast<std::uint16_t>(
                (query_plan.need_gt
                     ? vcftools_ng::capability_mask(
                           vcftools_ng::FastCapability::need_gt)
                     : 0U) |
                (query_plan.need_dp
                     ? vcftools_ng::capability_mask(
                           vcftools_ng::FastCapability::need_dp)
                     : 0U) |
                (query_plan.need_gq
                     ? vcftools_ng::capability_mask(
                           vcftools_ng::FastCapability::need_gq)
                     : 0U) |
                (query_plan.need_ft
                     ? vcftools_ng::capability_mask(
                           vcftools_ng::FastCapability::need_ft)
                     : 0U) |
                (query_plan.frequency_filter_active
                     ? vcftools_ng::capability_mask(
                           vcftools_ng::FastCapability::frequency_filter)
                     : 0U) |
                (query_plan.mean_depth_filter_active
                     ? vcftools_ng::capability_mask(
                           vcftools_ng::FastCapability::mean_depth_filter)
                     : 0U));
        const vcftools_ng::FastSiteStatPlan fast_plan{
            .freq = options.output_freq,
            .freq2 = options.output_freq2,
            .counts = options.output_counts,
            .missing_site = options.output_missing_site,
            .site_depth = options.output_site_depth,
            .site_mean_depth = options.output_site_mean_depth,
            .corrected_depth_arithmetic =
                options.corrected_depth_arithmetic,
            .site_quality = options.output_site_quality,
            .site_pi = options.output_site_pi,
            .pi_window_size = options.pi_window_size,
            .pi_window_step = options.pi_window_step,
            .tajima_window_size = options.tajima_window_size,
            .fst_population_files = options.fst_population_files,
            .fst_window_size = options.fst_window_size,
            .fst_window_step = options.fst_window_step,
            .recode =
                options.output_recode ||
                options.output_recode_vcf_gz,
            .recode_info_all = options.recode_info_all,
            .recode_sink = fast_recode_sink,
            .input_worker_budget =
                fused_bgzf_resources.has_value()
                    ? std::optional<unsigned>(
                          fused_bgzf_resources->input_worker_threads)
                    : std::nullopt,
            .stream_thread_budget =
                fused_bgzf_resources.has_value()
                    ? std::optional<unsigned>(
                          fused_bgzf_resources->stream_thread_budget)
                    : std::nullopt,
            .compression_worker_budget =
                fused_bgzf_resources && fused_bgzf_resources->grow_on_demand
                    ? fused_bgzf_resources->compression_threads : 0u,
            .positions_file = options.positions_file,
            .exclude_positions_file =
                options.exclude_positions_file,
            .positions_to_keep = {},
            .positions_to_exclude = {},
            .samples_to_keep = options.samples_to_keep,
            .samples_to_exclude = options.samples_to_exclude,
            .sample_keep_files = options.sample_keep_files,
            .sample_exclude_files =
                options.sample_exclude_files,
            .population_memberships = {},
            .population_roles = {},
            .site_filters_to_keep = options.site_filters_to_keep,
            .site_filters_to_remove = options.site_filters_to_remove,
            .remove_all_filtered_sites =
                options.remove_all_filtered_sites,
            .info_flags_to_keep = options.info_flags_to_keep,
            .info_flags_to_remove = options.info_flags_to_remove,
            .genotype_filters_to_remove =
                options.genotype_filters_to_remove,
            .remove_all_filtered_genotypes =
                options.remove_all_filtered_genotypes,
            .min_alleles = options.min_alleles,
            .max_alleles = options.max_alleles,
            .remove_indels = options.remove_indels,
            .keep_only_indels = options.keep_only_indels,
            .min_quality = options.min_qual,
            .min_genotype_quality = options.min_gq,
            .min_genotype_depth = options.min_dp,
            .max_genotype_depth = options.max_dp,
            .min_mean_depth = options.min_mean_dp,
            .max_mean_depth = options.max_mean_dp,
            .min_call_rate = options.min_call_rate,
            .max_missing_count = options.max_missing_count,
            .min_maf = options.min_maf,
            .max_maf = options.max_maf,
            .min_mac = options.min_mac,
            .max_mac = options.max_mac,
            .min_hwe = options.min_hwe,
            .min_non_ref_af = options.min_non_ref_af,
            .max_non_ref_af = options.max_non_ref_af,
            .min_non_ref_af_any = options.min_non_ref_af_any,
            .max_non_ref_af_any = options.max_non_ref_af_any,
            .min_non_ref_ac = options.min_non_ref_ac,
            .max_non_ref_ac = options.max_non_ref_ac,
            .min_non_ref_ac_any = options.min_non_ref_ac_any,
            .max_non_ref_ac_any = options.max_non_ref_ac_any,
        };
        const auto fused_start = std::chrono::steady_clock::now();
        const auto fast = vcftools_ng::run_fast_text_site_stats(
            options.output_prefix, fast_options, fast_plan,
            fast_capabilities);
        if (fast.has_value()) {
            log_stage_time("fused scan/filter/output", fused_start);
            const auto finalization_start =
                std::chrono::steady_clock::now();
            if (fast_recode_bgzf) {
                fast_recode_bgzf->finish();
            }
            if (fast_recode_stream != nullptr &&
                !options.output_stdout) {
                vcftools_ng::output::finish_stream(
                    fast_recode_plain,
                    options.output_prefix + ".recode.vcf");
            }
            log_stage_time("output finalization", finalization_start);
            const auto& detected_threads = options.available;
            std::cerr
                << "Selected backend: " << fast->backend << "\n"
                << "Index used: "
                << (fast->backend.find("indexed") !=
                            std::string::npos
                        ? "yes"
                        : "no")
                << "\n"
                << "Input backend: " << fast->backend
                << " (" << fast->description << ")\n"
                << "Samples: " << fast->samples << "\n"
                << "Threads: " << options.threads
                << (options.threads_explicit &&
                            options.requested_threads != options.threads
                        ? " (capped from user request " +
                              std::to_string(
                                  options.requested_threads) +
                              " by " + detected_threads.source + ")"
                        : options.threads_explicit
                        ? " (user specified)"
                        : " (auto from " +
                              detected_threads.source +
                              (options.threads > kAutomaticThreadCap
                                   ? ", full SMT for large BGZF counts)"
                                   : detected_threads.count > kAutomaticThreadCap
                                   ? ", capped at 128)"
                                   : ")"))
                << "\n"
                << "CPU affinity budget: " << options.threads
                << " CPUs\n"
                << "Worker policy: overlap I/O-waiting input and output "
                   "pools within CPU affinity\n"
                << "Stage concurrency: input "
                << fast->input_threads
                << ", HTSlib I/O " << fast->hts_io_threads
                << ", HTSlib coordinator "
                << fast->hts_coordinator_threads
                << ", compute "
                << (fast->compute_threads > 0
                        ? std::to_string(fast->compute_threads)
                        : "fused")
                << ", output compression "
                << (fast_recode_bgzf ? fast_recode_bgzf->started_workers() : 0)
                << ", coordinator "
                << (fused_bgzf_resources.has_value()
                        ? fused_bgzf_resources->coordinator_threads
                        : 1)
                << "\n"
                << "Input threads: " << fast->input_threads << "\n"
                << "HTSlib I/O threads: "
                << fast->hts_io_threads << "\n"
                << "HTSlib coordinator threads: "
                << fast->hts_coordinator_threads << "\n"
                << "Compute threads: "
                << (fast->compute_threads > 0
                        ? std::to_string(fast->compute_threads)
                        : "fused")
                << "\n"
                << "Output compression threads: "
                << (fast_recode_bgzf ? fast_recode_bgzf->started_workers() : 0)
                << "\n"
                << "BGZF writer threads: "
                << (fast_recode_bgzf ? fast_recode_bgzf->started_writers() : 0)
                << "\n"
                << "Coordinator threads: "
                << (fused_bgzf_resources.has_value()
                        ? fused_bgzf_resources->coordinator_threads
                        : 1)
                << "\n"
                << "Planned input shards: "
                << fast->planned_shards << "\n"
                << "Selected samples: " << fast->samples << "\n"
                << "Scheduler: adaptive fused text "
                << (options.output_recode
                            || options.output_recode_vcf_gz
                        ? "filter/recode\n"
                        : "site statistics\n")
                << "After filtering, kept " << fast->kept
                << " out of " << fast->total << " sites\n"
                << "Kept sites: " << fast->kept << "\n"
                << "Total sites: " << fast->total << "\n";
            return 0;
        }
    }
    std::cerr << "Execution kernel: generic-ordered-pipeline\n"
              << "Execution components: "
              << execution_components(options) << "\n"
              << "Parser policy: HTSlib general decoder\n"
              << "Decode fields: "
              << query_decode_fields(query_plan) << "\n"
              << "Fused text fast path: not selected\n"
              << "Fast-path reason: "
              << query_plan.fallback_reason << "\n";
    const auto input_planning_start =
        std::chrono::steady_clock::now();
    const bool bcf_to_bgzf = query_plan.dedicated_vcf_recode && options.output_recode_vcf_gz;
    const auto output_budget = bcf_to_bgzf && jobs
        ? jobs->physical_readers(options.threads) : options.threads;
    const auto output_resources = vcftools_ng::resources::plan_generic_outputs(
        output_budget, options.output_recode_vcf_gz, options.output_recode_bcf, bcf_to_bgzf);
    vcftools_ng::input::SourceOptions source_options{
        .path = options.input,
        .requested_backend = options.input_backend,
        .total_threads = output_resources.pipeline_threads,
        .target_batch_records = options.batch_size,
        .parallel_safe = true,
        .workload =
            options.output_recode ||
                    options.output_recode_bcf ||
                    options.output_recode_vcf_gz
                ? vcftools_ng::input::WorkloadProfile::full_recode
                : vcftools_ng::input::WorkloadProfile::general,
        .dedicated_vcf_recode = query_plan.dedicated_vcf_recode,
        .project_ld_gt = query_plan.ld_dosage_only && query_plan.text_vcf(),
        .bcf_site_stats = independent_bcf_statistics(options, query_plan) &&
                          !std::getenv("VCFTOOLS_NG_TEST_FAIL_READER_AFTER_BATCHES") &&
                          !std::getenv("VCFTOOLS_NG_TEST_FAIL_WORKER_AFTER_RECORDS"),
        .statistics_files = static_cast<unsigned>(options.output_freq || options.output_freq2) +
                            options.output_counts + options.output_missing_site +
                            options.output_site_depth + options.output_site_mean_depth,
        .bcftools_path = options.bcftools_path,
        .active_background_threads = 0,
        .index_path = {},
        .selected_contigs = options.chromosomes_to_keep,
        .start_position = options.start_position,
        .end_position = options.end_position,
        .jobs = jobs,
        .checked_index = options.checked_index,
    };
    source_options.output_workers = output_budget - source_options.total_threads;
    // Keep the selectors alive until the source joins all workers, including
    // on pipeline errors. Build them once even if auto falls back to stream.
    std::optional<SiteSelector> sites;
    std::optional<SampleSelection> selection;
    const auto prepare_selection = [&](bcf_hdr_t* hdr) {
        vcftools_ng::input::TextSelection plan;
        if (options.output_genotype_r2 || options.output_pca ||
            options.output_recode_bcf || !options.fst_population_files.empty()) {
            return plan;
        }
        if (!options.positions_file.empty()) {
            sites.emplace(options, hdr);
            plan.keep_position = [&](int rid, hts_pos_t pos) {
                return sites->listed(rid, pos);
            };
        }
        const bool text_recode = options.output_recode || options.output_recode_vcf_gz;
        if ((text_recode || !query_plan.need_recode) &&
            (!options.samples_to_keep.empty() || !options.sample_keep_files.empty() ||
             !options.samples_to_exclude.empty() || !options.sample_exclude_files.empty())) {
            selection.emplace(options, hdr);
            // For half to four fifths of the samples, retain whole
            // columns and let HTSlib validate them during parsing. Wider
            // recodes gain little from constructing a second text row.
            const std::int64_t kept = selection->count();
            const std::int64_t width = bcf_hdr_nsamples(hdr);
            plan.sample_filter = true;
            plan.statistics = !query_plan.need_recode && !query_plan.need_ft;
            plan.wide = text_recode && !query_plan.need_ft &&
                        kept * 2 >= width && kept * 5 <= width * 4;
            if (plan.statistics || kept * 2 <= width || plan.wide) {
                plan.samples = selection->indices();
                plan.subset_header = selection->output_header(hdr);
                plan.need_dp = query_plan.need_dp;
                plan.need_gq = query_plan.need_gq;
            }
        }
        return plan;
    };
    const auto& detected_threads = options.available;
    auto source = vcftools_ng::input::make_ordered_source(
        source_options, prepare_selection);
    log_stage_time("input/index planning", input_planning_start);
    bcf_hdr_t* header = source->header();
    validate_info_flag_filters(options, header);
    const auto& resources = source->resources();

    const auto compute_label = source->uses_blocks()
        ? "fused" : std::to_string(resources.compute_threads);
    std::cerr << "Input backend: " << source->backend_name()
              << " (" << source->description() << ")\n"
              << "Samples: " << bcf_hdr_nsamples(header) << "\n"
              << "Threads: " << options.threads
              << (options.threads_explicit &&
                          options.requested_threads != options.threads
                      ? " (capped from user request " +
                            std::to_string(options.requested_threads) +
                            " by " + detected_threads.source + ")"
                      : options.threads_explicit
                      ? " (user specified)"
                      : " (auto from " +
                            detected_threads.source +
                            (options.threads > kAutomaticThreadCap
                                 ? ", full SMT for large BGZF counts)"
                                 : detected_threads.count > kAutomaticThreadCap
                                 ? ", capped at 128)"
                                 : ")"))
              << "\n"
              << "CPU affinity budget: " << options.threads
              << " CPUs\n"
              << "Worker policy: stage workers stay within the process CPU budget\n"
              << "Stage concurrency: input "
              << resources.input_threads
              << ", HTSlib I/O " << resources.hts_io_threads
              << ", HTSlib coordinator "
              << resources.hts_coordinator_threads
              << ", compute " << compute_label
              << ", VCF compression "
              << output_resources.vcf_compression_threads
              << ", BCF compression "
              << output_resources.bcf_compression_threads
              << ", BCF serialization "
              << output_resources.bcf_serialization_threads << "\n"
              << "Input threads: " << resources.input_threads << "\n"
              << "HTSlib I/O threads: "
              << resources.hts_io_threads << "\n"
              << "HTSlib coordinator threads: "
              << resources.hts_coordinator_threads << "\n"
              << "Compute threads: "
              << compute_label << "\n"
              << "Planned input shards: "
              << source->planned_shards() << "\n"
              << "Batch size: " << options.batch_size << "\n";

    const auto pipeline_setup_start =
        std::chrono::steady_clock::now();
    if (!sites) {
        sites.emplace(options, header);
    }
    if (!selection) {
        selection.emplace(options, header);
    }
    auto& selector = *sites;
    auto& samples = *selection;
    if (source->projects_samples()) {
        header = samples.output_header(header);
        samples.use_projected_input();
    }
    std::cerr << "Selected samples: " << samples.count() << "\n";
    OrderedCommitter committer(
        options, samples.output_header(header), samples.active(),
        output_resources, resources.statistics_writers, bcf_to_bgzf ? jobs : nullptr);
    log_stage_time("pipeline setup", pipeline_setup_start);
    if (source->uses_blocks()) {
        const auto mode = resources.bcf_statistics;
        std::cerr << "Statistics writer budget: " << resources.statistics_writers << '\n';
        std::cerr << "Scheduler: "
                  << (mode == vcftools_ng::input::BcfStreamMode::ordinary ? "indexed" : "streaming")
                  << " BCF statistics blocks with ordered commit\n";
        if (mode == vcftools_ng::input::BcfStreamMode::read_ahead) {
            std::cerr << "BCF read-ahead: one queued batch\n";
        }
    } else if (resources.assisted_recode) {
        std::cerr << "Scheduler: caller-assisted BCF recode (one batch)\n";
    } else {
        std::cerr << "Scheduler: bounded ordered pipeline (3 batches)\n";
    }
    const auto pipeline_start = std::chrono::steady_clock::now();
    PipelineSummary summary = run_ordered_pipeline(
        options, selector, samples, header, *source,
        resources.compute_threads, committer, query_plan);
    log_stage_time("ordered input/compute/commit", pipeline_start);
    const auto counts = source->selection_counts();
    summary.total += counts.rejected_positions;
    if (counts.largest_shard && summary.total) {
        const auto cv2 = counts.shard_squares * source->planned_shards() /
                         summary.total / summary.total - 1;
        std::cerr << "Indexed sample empty shards: " << counts.empty_shards
                  << "\nIndexed sample largest shard: " << counts.largest_shard
                  << "\nIndexed sample shard CV: " << std::sqrt(std::max(0.L, cv2)) << '\n';
    }
    if (counts.rejected_positions || source->projects_samples()) {
        std::cerr << "Indexed VCF positions rejected before FORMAT decoding: "
                  << counts.rejected_positions << '\n'
                  << "Indexed VCF sample-projected records: "
                  << counts.projected_samples << '\n';
    }
    if (source_options.project_ld_gt) {
        std::cerr << "LD GT-only projected records: "
                  << source->projected_gt_records() << '\n';
    }
    const auto finalization_start =
        std::chrono::steady_clock::now();
    committer.finish();
    log_stage_time("output finalization", finalization_start);

    std::cerr << "After filtering, kept " << summary.kept << " out of "
              << summary.total
              << " sites\n"
              << "Kept sites: " << summary.kept << "\n"
              << "Total sites: " << summary.total << "\n";
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    const auto steady_start =
        std::chrono::steady_clock::now();
    const auto wall_start =
        std::chrono::system_clock::now();
    if (is_help_or_version_request(argc, argv)) {
        try {
            std::locale::global(std::locale::classic());
            (void)parse_options(argc, argv);
            return 0;
        } catch (const std::exception& error) {
            std::cerr << "Error: " << error.what() << '\n';
            return 1;
        }
    }
    std::unique_ptr<vcftools_ng::RunLogger> logger;
    try {
        std::locale::global(std::locale::classic());
        logger = std::make_unique<vcftools_ng::RunLogger>(
            preliminary_log_path(argc, argv),
            kVersion, argc, argv, steady_start, wall_start);
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
    try {
        Options options = parse_options(argc, argv);
        vcftools_ng::input::AutomaticCpu allocation;
        const auto cpus = allocation.allocate_with_hints(
            options.threads, options.available.count, options.threads_explicit, [&] {
                std::error_code error;
                if (!std::filesystem::is_regular_file(options.input, error)) {
                    return vcftools_ng::input::ReaderHints{};
                }
                inspect_input(options, true);
                return reader_hints(options);
            });
        if (!options.threads_explicit && !cpus.empty()) {
            options.threads = static_cast<unsigned>(cpus.size());
        }
        vcftools_ng::input::enforce_cpu_budget(options.threads, cpus);
        // vcftools-ng parallelises PCA normalization and covariance itself.
        // Keep vendor BLAS/LAPACK runtimes serial so a BLIS/OpenBLAS/MKL/OpenMP
        // pool cannot silently exceed --threads during the final eigen solve.
        for (const char* variable : {
                 "BLIS_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS", "OMP_NUM_THREADS"}) {
            if (setenv(variable, "1", 1) != 0) {
                fail(
                    std::string("Could not enforce serial BLAS runtime: ") +
                    variable);
            }
        }
        validate_output_destinations(options);
        validate_log_destination(options);
        try {
            if (options.input_format.empty()) {
                inspect_input(options);
            }
            log_run_plan(options);
            const int result = run(options, &allocation);
            if (result == 0) {
                vcftools_ng::output::commit_all();
            } else {
                vcftools_ng::output::abandon_all();
            }
            log_output_results(options, result == 0);
            logger->finish(result == 0 ? "success" : "failed");
            return result;
        } catch (const std::exception& error) {
            vcftools_ng::output::abandon_all();
            std::cerr << "Error: " << error.what() << '\n';
            log_output_results(options, false);
            logger->finish("failed");
            return 1;
        }
    } catch (const std::exception& error) {
        vcftools_ng::output::abandon_all();
        std::cerr << "Error: " << error.what() << '\n';
        logger->finish("failed");
        return 1;
    }
}
