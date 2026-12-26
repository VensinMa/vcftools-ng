#!/usr/bin/env bash
set -euo pipefail

ng=${1:?vcftools-ng executable required}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-plain-queue.XXXXXX")
trap 'rm -rf -- "$work"' EXIT

# Several complete turns of the admission window, even on small CI runners.
# Some ranges produce no output. Unique positions expose reordering or loss.
export VCFTOOLS_NG_TEST_AVAILABLE_THREADS=8
export VCFTOOLS_NG_TEST_PLAIN_SHARD_BYTES=65536
awk 'BEGIN {
    OFS="\t"
    print "##fileformat=VCFv4.2"
    print "##contig=<ID=chr1,length=50000>"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    print "#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT","S1"
    for (i=1; i<=50000; ++i) {
        q = (i>=10000 && i<18000) ? 10 : 40
        print "chr1",i,".","A","G",q,"PASS",".","GT","0/1"
    }
}' >"$work/input.vcf"

# Derive the complete expected bytes independently of the queue implementation.
awk '/^#/ || $6>=30' "$work/input.vcf" >"$work/expected.recode.vcf"
awk 'BEGIN { OFS="\t"; print "CHROM","POS","N_ALLELES","N_CHR","{ALLELE:COUNT}" }
     !/^#/ { print $1,$2,2,2,"A:1","G:1" }' \
    "$work/expected.recode.vcf" >"$work/expected.frq.count"
awk 'BEGIN { OFS="\t" } $2==31000 { $2="invalid" } { print }' \
    "$work/input.vcf" >"$work/bad.vcf"
printf 'previous output\n' >"$work/previous"

for mode in mmap pread; do
    export VCFTOOLS_NG_TEST_PLAIN_ACCESS="$mode"
    access="fused aligned byte ranges"
    if [[ $mode == mmap ]]; then access="zero-copy mapped aligned ranges"; fi
    for task in counts recode; do
        if [[ $task == counts ]]; then
            options=(--counts)
            suffix=frq.count
            backend=fast-counts-plain
        else
            options=(--recode-vcf --recode-INFO-all)
            suffix=recode.vcf
            backend=fast-filter-recode-plain
        fi
        for workers in 3 8; do
            prefix="$work/$mode-$task-$workers"
            timeout 15s "$ng" --vcf "$work/input.vcf" --threads "$workers" \
                --minQ 30 "${options[@]}" --out "$prefix"
            grep -Fxq "Selected backend: $backend" "$prefix.log"
            grep -Fq "Input backend: $backend ($access" "$prefix.log"
            grep -Fxq "Input threads: $workers" "$prefix.log"
            shards=$(awk '/^Planned input shards:/ {print $4}' "$prefix.log")
            (( shards > 2 * workers ))
            cmp "$work/expected.$suffix" "$prefix.$suffix"
        done

        # Fail a producer after earlier shards were processed. A hang must
        # fail the test, and the transaction must preserve existing results.
        prefix="$work/reject-$mode-$task"
        cp "$work/previous" "$prefix.$suffix"
        status=0
        timeout 15s "$ng" --vcf "$work/bad.vcf" --threads 5 --minQ 30 \
            "${options[@]}" --out "$prefix" 2>"$prefix.stderr" || status=$?
        test "$status" -eq 1
        grep -Fq 'Invalid POS value in VCF record' "$prefix.stderr"
        grep -Fxq 'Exit status: failed' "$prefix.stderr"
        cmp "$work/previous" "$prefix.$suffix"
    done
done

# Fail the ordered consumer during a shard write while producers can be waiting.
if [[ -c /dev/full ]]; then
    status=0
    timeout 15s "$ng" --vcf "$work/input.vcf" --threads 5 \
        --recode --recode-INFO-all --stdout --out "$work/full" \
        >/dev/full 2>"$work/full.stderr" || status=$?
    test "$status" -eq 1
    grep -Fq 'Could not write fast recoded VCF' "$work/full.stderr"
    grep -Fxq 'Exit status: failed' "$work/full.stderr"
fi
test -z "$(find "$work" -name '*.vcftools-ng.*' -print -quit)"
