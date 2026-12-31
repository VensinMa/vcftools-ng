#!/usr/bin/env bash
set -euo pipefail

ng=${1:?vcftools-ng executable required}
bcftools=${2:?bcftools executable required}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-thread-budget.XXXXXX")
cleanup() {
    rm -rf -- "$work"
}
trap cleanup EXIT INT TERM

# Keep the process alive long enough for /proc sampling while remaining a
# small, generated CI fixture. Distinct positions provide many indexed shards.
plain="$work/input.vcf"
awk 'BEGIN {
    print "##fileformat=VCFv4.2"
    print "##contig=<ID=chr1,length=300000>"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    print "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"
    for (i = 1; i <= 300000; ++i) {
        print "chr1\t" i "\t.\tA\tG\t30\tPASS\t.\tGT\t0/1"
    }
}' >"$plain"

"$ng" --vcf "$plain" --threads 1 --recode --out "$work/source" \
    >"$work/source.stdout" 2>"$work/source.stderr"
input="$work/source.recode.vcf.gz"
"$bcftools" index --tbi "$input"
gzip -c "$plain" >"$work/input.vcf.gz"
"$bcftools" view --no-version -Ob -o "$work/input.bcf" "$plain"
"$bcftools" index --csi "$work/input.bcf"

gzip -dc "$work/source.recode.vcf.gz" >"$work/source.vcf"

# The strict budget is the number of CPUs on which the complete process tree
# may run. I/O and ordered-queue workers may overlap while blocked, but every
# thread and child must stay within the N-CPU allocation. Cover the text-input
# shapes because their caller/worker sharing differs.
sampler="$(dirname "${BASH_SOURCE[0]}")/sample_thread_budget.py"
python_bin=${PYTHON:-python3}
available_cpus=$("$python_bin" -c 'import os; print(len(os.sched_getaffinity(0)))')
if [[ ! "$available_cpus" =~ ^[1-9][0-9]*$ ]]; then
    echo "Could not determine the test process CPU allocation" >&2
    exit 1
fi

effective_budget() {
    local requested=$1
    if ((requested < available_cpus)); then
        printf '%s\n' "$requested"
    else
        printf '%s\n' "$available_cpus"
    fi
}

dump_failure() {
    local message=$1
    local stderr_file=$2
    echo "$message" >&2
    echo "Test allocation: $available_cpus CPU(s)" >&2
    if [[ -s "$stderr_file" ]]; then
        echo "--- vcftools-ng stderr ---" >&2
        sed -n '1,240p' "$stderr_file" >&2
    fi
}

sample_command() {
    local budget=$1 scenario=$2 prefix=$3
    shift 3
    local effective
    effective=$(effective_budget "$budget")
    local -a options=()
    if [[ "$scenario" == auto-index ]] && ((effective > 1)); then
        options+=(--expect-child)
    fi
    if ! "$python_bin" "$sampler" "${options[@]}" "$effective" "$prefix" \
        "$ng" "$@" --threads "$budget" --out "$prefix"; then
        dump_failure \
            "Thread budget check failed: scenario=$scenario requested=$budget effective=$effective" \
            "$prefix.stderr"
        return 1
    fi
    if ! grep -Fxq "Requested threads: $budget" "$prefix.stderr" ||
       ! grep -Fxq "Effective threads: $effective" "$prefix.stderr"; then
        dump_failure \
            "Missing thread-budget diagnostic: scenario=$scenario requested=$budget effective=$effective" \
            "$prefix.stderr"
        return 1
    fi
}

run_and_sample() {
    local budget=$1 scenario=$2
    shift 2
    local prefix="$work/${scenario}-$budget"
    sample_command "$budget" "$scenario" "$prefix" "$@" --recode
    if ! grep -Fq 'Output compression threads:' "$prefix.stderr"; then
        grep -Fq 'VCF compression ' "$prefix.stderr"
    fi
    if ! grep -Fq 'Coordinator threads:' "$prefix.stderr"; then
        grep -Fq 'BCF serialization ' "$prefix.stderr"
    fi
    if [[ "$scenario" == plain ]]; then
        # The reference was written synchronously with default shard sizes.
        # Compare block boundaries, headers and EOF as well as decoded rows.
        cmp "$input" "$prefix.recode.vcf.gz"
    fi
    gzip -dc "$prefix.recode.vcf.gz" >"$prefix.vcf"
    if [[ "$scenario" == general-bgzf ]]; then
        if ((budget == 1)); then
            cp "$prefix.vcf" "$work/general-reference.vcf"
        else
            cmp "$work/general-reference.vcf" "$prefix.vcf"
        fi
    else
        cmp "$work/source.vcf" "$prefix.vcf"
    fi
}

run_and_sample_output() {
    local budget=$1 scenario=$2 suffix=$3
    shift 3
    local prefix="$work/${scenario}-$budget"
    sample_command "$budget" "$scenario" "$prefix" "$@"
    if ((budget == 1)); then
        cp "$prefix$suffix" "$work/$scenario.reference"
    else
        cmp "$work/$scenario.reference" "$prefix$suffix"
    fi
}

for budget in 1 2 4 8; do
    # Automatic BGZF is a stream at one thread and indexed at two or more,
    # covering the real adaptive transitions without forcing the general
    # compatibility pipeline.
    run_and_sample "$budget" adaptive-bgzf --gzvcf "$input"
    # Ordinary gzip can only stream and therefore exercises the fused
    # HTSlib-reader/compute/output allocation at every budget.
    run_and_sample "$budget" gzip-stream --gzvcf "$work/input.vcf.gz"
    VCFTOOLS_NG_TEST_PLAIN_SHARD_BYTES=65536 \
        run_and_sample "$budget" plain --vcf "$plain"
done

# A full unindexed BGZF recode can use block ranges. A regional recode
# still invokes bcftools. Include it in the same whole-workflow budget.
for budget in 1 2 4 8; do
    cp "$input" "$work/auto-index-$budget.vcf.gz"
    run_and_sample_output "$budget" auto-block \
        .recode.vcf.gz \
        --gzvcf "$work/auto-index-$budget.vcf.gz" --recode
    test ! -e "$work/auto-index-$budget.vcf.gz.csi"
    cmp "$input" "$work/auto-block-$budget.recode.vcf.gz"
    budget_effective=$(effective_budget "$budget")
    if ((budget_effective > 1)); then
        sample_command "$budget" auto-index "$work/auto-index-$budget" \
            --gzvcf "$work/auto-index-$budget.vcf.gz" --recode --chr chr1
        test -s "$work/auto-index-$budget.vcf.gz.csi"
        cmp "$input" "$work/auto-index-$budget.recode.vcf.gz"
    fi
done

# Force the general HTSlib pipeline and its output allocator. Sample
# selection deliberately makes compressed text recode ineligible for the
# fused parser, exercising reader/input/compute/compression coordination.
printf 'S1\n' >"$work/keep.txt"
for budget in 1 2 4 8; do
    run_and_sample "$budget" general-bgzf \
        --gzvcf "$input" --keep "$work/keep.txt"
done


# Exercise output serialization/compression, two-input comparison, and the
# post-scan LD/PCA pools. Their one-thread outputs are independent goldens;
# every higher budget must preserve exact bytes while never exceeding N
# runnable CPUs across the process tree.
for budget in 1 2 4 8; do
    run_and_sample_output "$budget" bcf-output .recode.bcf \
        --bcf "$work/input.bcf" --recode-bcf --recode-INFO-all
    run_and_sample_output "$budget" bcf-diff .diff.sites \
        --bcf "$work/input.bcf" --diff-bcf "$work/input.bcf" \
        --diff-site-discordance
    run_and_sample_output "$budget" genotype-ld .geno.ld \
        --bcf "$work/input.bcf" --geno-r2 --ld-window 2
    run_and_sample_output "$budget" pca .pca \
        --bcf "$work/input.bcf" --pca
done

# Observe the same ordered BCF stream at both fused and parallel widths.
for budget in 1 2 3 4 5 6 7 8; do
    run_and_sample_output "$budget" bcf-stream-stats .frq.count \
        --bcf "$work/input.bcf" --input-backend stream --counts
    run_and_sample_output "$budget" bcf-filter-plain .recode.vcf \
        --bcf "$work/input.bcf" --input-backend stream --minGQ 10 --recode-vcf
    run_and_sample_output "$budget" bcf-filter-bgzf .recode.vcf.gz \
        --bcf "$work/input.bcf" --minGQ 10 --recode
    gzip -dc "$work/bcf-filter-bgzf-$budget.recode.vcf.gz" |
        cmp "$work/bcf-filter-plain-$budget.recode.vcf" -
    cmp "$work/bcf-filter-bgzf-1.recode.vcf.gz" "$work/bcf-filter-bgzf-$budget.recode.vcf.gz"
done

# Keep the compressed bytes and inherited CPU ceiling intact as the BCF
# reader goes from inline decoding to the parallel HTSlib queue.
for budget in 26 27 29 32; do
    run_and_sample_output "$budget" bcf-filter-bgzf .recode.vcf.gz \
        --bcf "$work/input.bcf" --minGQ 10 --recode
    if grep -Fxq 'HTSlib I/O threads: 1' "$work/bcf-filter-bgzf-$budget.stderr"; then
        dump_failure "BCF compression used a single queued decoder" \
            "$work/bcf-filter-bgzf-$budget.stderr"
        exit 1
    fi
done

# Exercise both draining a full ring and finishing the last partial ring.
# Either the producer or a worker can claim a job. Failed work must never
# replace the successfully published output.
for fault in VCFTOOLS_NG_TEST_FAIL_COMPRESSOR_AFTER_JOBS=4 \
             VCFTOOLS_NG_TEST_FAIL_WRITER_AFTER_BLOCKS=130; do
    if env "$fault" "$ng" --bcf "$work/input.bcf" --threads 2 --minGQ 10 --recode \
        --out "$work/bcf-filter-bgzf-2" 2>"$work/failed-small.stderr"; then
        echo "Small BCF compression ignored $fault" >&2
        exit 1
    fi
    grep -Eq 'Injected BGZF (compressor|writer) failure' "$work/failed-small.stderr"
    cmp "$work/bcf-filter-bgzf-1.recode.vcf.gz" "$work/bcf-filter-bgzf-2.recode.vcf.gz"
done

# The wide BCF stream can feed individual ordered rows to the compressor.
# Exercise both sides of a batch boundary and rollback during compression.
if ((available_cpus >= 64)); then
    # A cgroup quota can be below the visible affinity count. Observe
    # the command's upper bound even on hosts that cannot split the job.
    "$python_bin" "$sampler" "$(effective_budget 96)" "$work/bcf-groups" \
        "$ng" --bcf "$work/input.bcf" --threads 96 --minGQ 10 --recode --out "$work/bcf-groups"
    cmp "$work/bcf-filter-bgzf-1.recode.vcf.gz" "$work/bcf-groups.recode.vcf.gz"
    if grep -q 'BGZF output workers retaining inherited CPUs:' "$work/bcf-groups.stderr"; then
        dump_failure "BGZF output group placement failed" "$work/bcf-groups.stderr"
        exit 1
    fi
fi
for batch in 127 2048; do
    VCFTOOLS_NG_TEST_AVAILABLE_THREADS=96 "$ng" --bcf "$work/input.bcf" \
        --minGQ 10 --threads 96 --batch-size "$batch" --recode --out "$work/bcf-wide"
    cmp "$work/bcf-filter-bgzf-1.recode.vcf.gz" "$work/bcf-wide.recode.vcf.gz"
done
if VCFTOOLS_NG_TEST_AVAILABLE_THREADS=96 VCFTOOLS_NG_TEST_FAIL_COMPRESSOR_AFTER_JOBS=3 \
    "$ng" --bcf "$work/input.bcf" --minGQ 10 --threads 96 --recode --out "$work/bcf-wide" \
    2>"$work/failed-wide.stderr"; then
    echo "Wide BCF compression ignored the injected error" >&2
    exit 1
fi
grep -Fq 'Injected BGZF compressor failure' "$work/failed-wide.stderr"
cmp "$work/bcf-filter-bgzf-1.recode.vcf.gz" "$work/bcf-wide.recode.vcf.gz"

# With no surviving records the writer only needs to compress the header.
VCFTOOLS_NG_TEST_AVAILABLE_THREADS=96 "$ng" --bcf "$work/input.bcf" \
    --minQ 100 --threads 96 --recode --out "$work/bcf-header"
grep -Fxq 'Output compression threads: 1' "$work/bcf-header.log"
grep -Fxq 'BGZF writer threads: 0' "$work/bcf-header.log"
grep -Fxq 'Kept sites: 0' "$work/bcf-header.log"

echo THREAD_BUDGET_PASS
