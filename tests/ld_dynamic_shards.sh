#!/usr/bin/env bash
set -euo pipefail
ng=${1:?vcftools-ng executable required}
bcftools=${2:?bcftools executable required}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-ld-shards.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
export VCFTOOLS_NG_TEST_AVAILABLE_THREADS=32
unset VCFTOOLS_NG_TEST_LD_INPUT_GENERIC VCFTOOLS_NG_TEST_LD_SHARD_RECORDS
unset VCFTOOLS_NG_TEST_INPUT_THREADS VCFTOOLS_NG_TEST_COMPUTE_THREADS

# A deletion crosses the midpoint. The first two records on its right
# share POS but have different genotypes. The last site is telomeric.
awk 'BEGIN {
    OFS="\t"
    print "##fileformat=VCFv4.2"
    print "##contig=<ID=chr1,length=65536>"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    print "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">"
    print "#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT","A","B","C","D"
    for (i=0; i<16384; ++i) {
        pos=(i==16383 ? 65537 : (i==8193 ? 32769 : 1+4*i))
        ref=(i==8191 ? "CCCCCCCCCCCC" : "A")
        print "chr1",pos,".",ref,"C",40,"PASS",".","GT:DP",
              "0/0:8","0/1:9","1/1:7",(i==8201 ? "1:6" : i%2 ? "1/1:6" : "0/0:6")
    }
}' >"$work/input.vcf"
"$bcftools" view --no-version -Oz -o "$work/input.vcf.gz" "$work/input.vcf"
"$bcftools" index --tbi "$work/input.vcf.gz"

compare_region() {
    local name=$1 count=$2
    shift 2
    local out="$work/$name"
    local args=(--geno-r2 --ld-window 2 --chr chr1 "$@")
    VCFTOOLS_NG_TEST_LD_INPUT_GENERIC=1 "$ng" --vcf "$work/input.vcf" \
        --input-backend stream --threads 1 "${args[@]}" --out "$out-ref"
    "$ng" --gzvcf "$work/input.vcf.gz" --input-backend indexed --threads 32 \
        "${args[@]}" --out "$out"
    grep -Fxq 'Selected backend: indexed-regions' "$out.log"
    grep -Fxq "Kept sites: $count" "$out.log"
    cmp "$out-ref.geno.ld" "$out.geno.ld"
}

compare_region whole 16384
compare_region bounded 8192 --from-bp 16385 --to-bp 49152
compare_region thin 64 --thin 1025
compare_region narrow 3 --from-bp 32765 --to-bp 32769
compare_region tail 1 --from-bp 65537

# Low descriptor limits and seek-sensitive disks intentionally use the
# original input plan. On other hosts a tiny interval needs one reader.
limit=$(ulimit -n)
if [[ $limit == unlimited || $limit -ge 112 ]] &&
   ! grep -Fq 'rotational storage, low-seek input' "$work/whole.log"; then
    grep -Fxq 'Planned input shards: 16' "$work/whole.log"
    grep -Fxq 'Planned input shards: 8' "$work/bounded.log"
    grep -Fxq 'Input threads: 1' "$work/narrow.log"
    grep -Fxq 'Compute threads: 1' "$work/narrow.log"
    grep -Fxq 'Input threads: 1' "$work/tail.log"
fi

# Keep explicit stage budgets independent of the adaptive policy.
VCFTOOLS_NG_TEST_INPUT_THREADS=2 VCFTOOLS_NG_TEST_COMPUTE_THREADS=1 \
    VCFTOOLS_NG_TEST_LD_SHARD_RECORDS=512 "$ng" --gzvcf "$work/input.vcf.gz" \
    --input-backend indexed --threads 8 --geno-r2 --ld-window 2 \
    --chr chr1 --out "$work/forced"
grep -Fxq 'Input threads: 2' "$work/forced.log"
grep -Fxq 'Compute threads: 1' "$work/forced.log"
grep -Fxq 'Planned input shards: 32' "$work/forced.log"
cmp "$work/whole-ref.geno.ld" "$work/forced.geno.ld"
