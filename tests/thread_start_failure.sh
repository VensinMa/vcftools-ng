#!/usr/bin/env bash
# The second thread creation fails after one joinable worker exists.
set -euo pipefail
ng=${1:?vcftools-ng executable required}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-startup.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
export VCFTOOLS_NG_TEST_AVAILABLE_THREADS=8
export VCFTOOLS_NG_TEST_PLAIN_SHARD_BYTES=8192
awk 'BEGIN {
    OFS="\t"
    print "##fileformat=VCFv4.2"
    print "##contig=<ID=chr1,length=20000>"
    print "##contig=<ID=chr2,length=20000>"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    print "#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT","A","B","C"
    for (c=1; c<=2; ++c)
        for (i=1; i<=8192; ++i)
            print "chr" c,i,".","A","G",40,"PASS",".","GT","0/1","0/0","1/1"
}' > "$work/input.vcf"

check_failure() {
    local pool=$1 suffix=$2
    shift 2
    local prefix="$work/$pool" status=0
    printf 'previous result\n' > "$prefix.$suffix"
    VCFTOOLS_NG_TEST_FAIL_THREAD_START="$pool" \
        timeout 15s "$ng" --threads 8 --out "$prefix" "$@" \
        2>"$prefix.stderr" || status=$?
    if [[ $status != 1 ]]; then
        echo "$pool expected a clean exit 1, got $status" >&2
        cat "$prefix.stderr" >&2
        exit 1
    fi
    grep -Fq "Injected thread startup failure in $pool" "$prefix.stderr"
    grep -Fxq 'Exit status: failed' "$prefix.stderr"
    printf 'previous result\n' | cmp - "$prefix.$suffix"
    test -z "$(find "$work" -name '*.vcftools-ng.tmp.*' -print -quit)"
}

# Force a second input worker even on a rotational filesystem.
VCFTOOLS_NG_TEST_INPUT_THREADS=2 VCFTOOLS_NG_TEST_COMPUTE_THREADS=1 \
    check_failure range frq.count --vcf "$work/input.vcf" --input-backend plain --counts
check_failure plain recode.vcf --vcf "$work/input.vcf" --recode-vcf --recode-INFO-all

# Grow during submission, fail the fixed pool during construction, then
# trigger the second launch only when finish() submits a short final block.
check_failure bgzf recode.vcf.gz --vcf "$work/input.vcf" --recode
check_failure bgzf recode.vcf.gz --vcf "$work/input.vcf" --recode --counts
sed -n '1,2000p' "$work/input.vcf" >"$work/partial.vcf"
size=$(wc -c <"$work/partial.vcf")
(( size > 65280 && size < 130560 ))
check_failure bgzf recode.vcf.gz --vcf "$work/partial.vcf" --recode

# A live synchronous stream reader may be waiting for a free batch slot.
check_failure compute frq.count --vcf "$work/input.vcf" --input-backend stream \
    --counts --batch-size 32
gzip -c "$work/input.vcf" > "$work/gzip.vcf.gz"
check_failure compressed frq.count --gzvcf "$work/gzip.vcf.gz" --counts

bcftools=${BCFTOOLS:-$(command -v bcftools || true)}
if [[ -n $bcftools ]]; then
    "$bcftools" view --no-version -Oz -o "$work/tbi.vcf.gz" "$work/input.vcf"
    "$bcftools" index --tbi "$work/tbi.vcf.gz"
    check_failure indexed frq.count --gzvcf "$work/tbi.vcf.gz" --counts
    VCFTOOLS_NG_TEST_INPUT_THREADS=2 VCFTOOLS_NG_TEST_COMPUTE_THREADS=1 \
        check_failure range frq.count --gzvcf "$work/tbi.vcf.gz" --input-backend indexed --counts
fi

# Fail before post-processing completes. Neither PCA case needs the eigensolver.
check_failure ld geno.ld --vcf "$work/input.vcf" --geno-r2 --ld-window 5
check_failure pca-sites pca --vcf "$work/input.vcf" --pca
check_failure pca-rows pca --vcf "$work/input.vcf" --pca
if [[ -n $bcftools ]]; then
    "$bcftools" view --no-version -Ob -o "$work/a.bcf" "$work/input.vcf"
    "$bcftools" index --csi "$work/a.bcf"
    cp "$work/a.bcf" "$work/b.bcf"
    cp "$work/a.bcf.csi" "$work/b.bcf.csi"
    check_failure diff diff.sites --bcf "$work/a.bcf" --diff-bcf "$work/b.bcf" \
        --diff-site-discordance
fi
