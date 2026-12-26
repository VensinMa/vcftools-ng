#!/usr/bin/env bash
# Exercise bounded ordered delivery of dense chunks separated by empty shards.
set -euo pipefail
ng=${1:?vcftools-ng executable required}
bcftools=${2:?bcftools executable required}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-shard-queue.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
export VCFTOOLS_NG_TEST_AVAILABLE_THREADS=6

# chr1 starts with 64 full 256-record chunks (32 at 512), then an empty
# final marker. Its last range has 19 extra records. chr8 through chr10 are empty.
# Repeated coordinates carry distinct counts so order is observable.
awk 'BEGIN {
    OFS="\t"
    print "##fileformat=VCFv4.2"
    for (c=1; c<=12; ++c) print "##contig=<ID=chr" c ",length=1000000>"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    print "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">"
    print "#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT","A","B","C","D"
    for (c=1; c<=12; ++c) {
        if (c>=8 && c<=10) continue
        head=(c==1 ? 16384 : 256)
        n=head+(c==1 ? 16403 : 512)
        for (i=0; i<n; ++i) {
            pos=(i<head ? 1+int(i/2) : 1000000-int((n-1-i)/2))
            print "chr" c,pos,".","A","G",40,"PASS",".","GT:DP",
                  "0/0:8","0/1:9","1/1:7",(i%2 ? "1/1:6" : "0/0:6")
        }
    }
}' >"$work/input.vcf"
"$bcftools" view --no-version -Oz -o "$work/input.vcf.gz" "$work/input.vcf"
"$bcftools" index --tbi "$work/input.vcf.gz"
"$bcftools" view --no-version -Ob -o "$work/input.bcf" "$work/input.vcf"
"$bcftools" index --csi "$work/input.bcf"

# Two input workers give an eight-full-chunk queue and a two-shard lookahead.
# Keep the split independent of rotational-storage and CI CPU detection.
indexed() {
    VCFTOOLS_NG_TEST_INPUT_THREADS=2 VCFTOOLS_NG_TEST_COMPUTE_THREADS=1 \
        timeout 20s "$ng" --threads 6 --input-backend indexed "$@"
}

for kind in tbi bcf; do
    input=(--gzvcf "$work/input.vcf.gz")
    if [[ $kind == bcf ]]; then input=(--bcf "$work/input.bcf"); fi
    for task in counts ld; do
        args=(--counts)
        suffix=frq.count
        batches=(1024 2048)
        # 38,931 sites on nine non-empty contigs. LD emits n-1 pairs per contig.
        lines=38932
        if [[ $task == ld ]]; then
            args=(--geno-r2 --ld-window 1)
            suffix=geno.ld
            batches=(1024)
            lines=38923
        fi
        ref="$work/$kind-$task-stream"
        timeout 20s "$ng" "${input[@]}" --input-backend stream --threads 4 \
            "${args[@]}" --out "$ref"
        grep -Fxq 'Selected backend: stream' "$ref.log"
        test "$(wc -l <"$ref.$suffix")" -eq "$lines"
        for batch in "${batches[@]}"; do
            out="$work/$kind-$task-$batch"
            indexed "${input[@]}" "${args[@]}" --batch-size "$batch" --out "$out"
            grep -Fxq 'Selected backend: indexed-regions' "$out.log"
            grep -Fxq 'Input threads: 2' "$out.log"
            awk '/^Planned input shards:/ {n=$4} END {exit !(n>12)}' "$out.log"
            cmp "$ref.$suffix" "$out.$suffix"
        done
    done

    # Stop the downstream consumer during the first dense range. Pending
    # producers must exit and no partial file may replace the prior result.
    out="$work/$kind-cancel"
    printf 'previous output\n' >"$out.frq.count"
    status=0
    VCFTOOLS_NG_TEST_FAIL_WORKER_AFTER_RECORDS=2051 \
        indexed "${input[@]}" --counts --batch-size 1024 --out "$out" \
        2>"$out.stderr" || status=$?
    test "$status" -eq 1
    grep -Fq 'Injected ordered-pipeline worker failure' "$out.stderr"
    printf 'previous output\n' | cmp - "$out.frq.count"
done
test -z "$(find "$work" -name '*.vcftools-ng.tmp.*' -print -quit)"
