#!/usr/bin/env bash
set -euo pipefail
ng=${1:?vcftools-ng required}
bcftools=${2:?bcftools required}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-recode-shards.XXXXXX")
trap 'rm -r -- "$work"' EXIT

# One wide contig, adjacent equal starts and differently sized filtered chunks.
# The genotype count is large enough to add windows even with two readers.
awk 'BEGIN {
    print "##fileformat=VCFv4.2"
    print "##contig=<ID=wide,length=12000000>"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    print "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">"
    print "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">"
    print "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">"
    printf "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
    for (i=1; i<=256; ++i) {
        printf "\ts%d", i
        high=high (i%9 ? "\t0/1:18:8,10:17" : "\t1|.:14:0,14:0")
        low=low (i%2 ? "\t1/1:9:0,9:5" : "\t0/0:16:16,0:44")
    }
    print ""
    for (i=0; i<20000; ++i) {
        q=(int(i/1100)%3==1 ? 5 : 50)
        printf "wide\t%d\tr%d\tA\tC\t%d\tPASS\t.\tGT:DP:AD:GQ%s\n", 1+int(i/2)*1200, i, q, (i%3 ? high : low)
    }
}' | "$bcftools" view --no-version -Oz -o "$work/sites.vcf.gz" -

file="$work/sites.vcf.gz"
opts=(--gzvcf "$file" --minGQ 10 --recode-vcf --recode-INFO-all --counts)
for q in 20 60; do
    "$ng" "${opts[@]}" --minQ "$q" --threads 1 --out "$work/ref$q" 2>"$work/ref$q.stderr"
done
test "$(grep -vc '^#' "$work/ref20.recode.vcf")" -gt 10000
test "$(grep -vc '^#' "$work/ref60.recode.vcf" || true)" = 0
for kind in tbi csi; do
    if [[ $kind == tbi ]]; then
        "$bcftools" index --tbi "$file"
    else
        rm "$file.tbi"
        "$bcftools" index --csi "$file"
    fi
    for q in 20 60; do
        out="$work/$kind$q"
        # The two-reader scan adds windows by genotype count. Four readers
        # already plan 32 windows for the completely filtered scan.
        threads=2
        if [[ $q == 60 ]]; then threads=4; fi
        "$ng" "${opts[@]}" --minQ "$q" --threads "$threads" --out "$out" 2>"$out.stderr"
        for suffix in recode.vcf frq.count; do
            cmp "$work/ref$q.$suffix" "$out.$suffix"
        done
        if grep -Fxq "Effective threads: $threads" "$out.log"; then
            grep -Fxq 'Selected backend: fast-filter-recode-indexed-bgzf' "$out.log"
            shards=$(awk '/^Planned input shards:/ { print $4 }' "$out.log")
            test "$shards" -gt 16
        fi
    done
done
