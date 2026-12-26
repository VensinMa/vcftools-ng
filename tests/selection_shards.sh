#!/usr/bin/env bash
# Verify sample-filtered tabix windows with dense prefixes, dense tails
# separated from sparse records by a large gap, and telomeric records.
set -euo pipefail
ng=${1:?vcftools-ng executable required}
bcftools=${2:?bcftools executable required}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-selection-shards.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
export VCFTOOLS_NG_TEST_AVAILABLE_THREADS=8
unset VCFTOOLS_NG_TEST_INPUT_THREADS VCFTOOLS_NG_TEST_COMPUTE_THREADS
unset VCFTOOLS_NG_TEST_SAMPLE_TARGET VCFTOOLS_NG_TEST_UNIFORM

# On chr1 duplicate the first POS of every 16,384-base tile after the
# first. A long REF crosses the fourth cut.
awk '
function tail_record(p,id,ref,alt) {
    print "chr3",p,id,ref,alt,40,"PASS",".","GT:DP",
          "0/0:2","0|1:" (p%23),"0/1:5","0/0:6","1/1:1","0/1:2","0/1:4",(alt=="C" ? "1/1:9" : "0/0:8")
}
BEGIN {
    OFS="\t"
    print "##fileformat=VCFv4.2"
    print "##contig=<ID=chr1,length=134217728>"
    print "##contig=<ID=chr2,length=32768>"
    print "##contig=<ID=chr3,length=268435456>"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    print "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">"
    print "#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT","A","B","C","D","E","F","G","H"
    for (i=0; i<128; ++i) deletion=deletion "A"
    for (i=0; i<8192; ++i) {
        p=1+16*i
        print "chr1",p,"a" p,(p==65521 ? deletion : "A"),(p==65521 ? "A" : "C"),40,"PASS",".","GT:DP",
              "0/0:2","0|1:8","0/1:5","0/0:6","1/1:1","0/1:2","0/1:4","1/1:9"
        if (i && i%1024==0)
            print "chr1",p,"d" p,"A","G",40,"PASS",".","GT","0/0","1/1","0/0","1/1","0/0","0/0","1/1","0/0"
    }
    for (p=1; p<=32769; p+=16)
        print "chr2",p,"b" p,"T","G",40,"PASS",".","GT","0/1","0/0","0/1","1/1","0/0","0/1","0/0","1|0"

    # 64 sparse sites, a gap of over 250 Mb, then 20 dense tiles.
    # Put distinct duplicate records on both sides of each tile boundary.
    for (i=0; i<64; ++i) tail_record(1+131072*i,"s" i,"A","G")
    for (i=0; i<20; ++i) {
        edge=268435456-(20-i)*16384
        tail_record(edge,"left" i,"A","G")
        tail_record(edge,"cross" i,(i==8 ? deletion : "A"),(i==8 ? "A" : "C"))
        tail_record(edge+1,"right" i,"A","T")
        for (j=0; j<1024; ++j)
            tail_record(edge+1+j*16,"h" i "_" j,"A","C")
    }
    tail_record(268435457,"telomere","A","G")
}' > "$work/input.vcf"
printf 'H\nB\n' > "$work/keep"
printf 'chr2 32769\nchr1 65537\nchr1 65521\nchr1 16385\nchr1 131057\nchr1 1\nchr1 65537\nchr1 65522\nchr2 1\n' > "$work/positions"
printf 'chr3 %s\n' 268435457 268419073 1 268107777 268107776 268419072 100000000 268419073 > "$work/edges"

compare_region() {
    local name=$1 total=$2 kept=$3
    shift 3
    local out="$work/$index-$name"
    local args=(--gzvcf "$vcf" --keep "$work/keep" --threads 8 --batch-size 127
                --counts --recode-vcf --recode-INFO-all "$@")
    "$ng" "${args[@]}" --input-backend stream --out "$out-ref"
    "$ng" "${args[@]}" --input-backend indexed --out "$out"
    grep -Fxq 'Selected backend: stream' "$out-ref.log"
    grep -Fxq 'Selected backend: indexed-regions' "$out.log"
    grep -Fxq 'Selected samples: 2' "$out.log"
    grep -Fxq "Total sites: $total" "$out.log"
    grep -Fxq "Kept sites: $kept" "$out.log"
    cmp "$out-ref.recode.vcf" "$out.recode.vcf"
    cmp "$out-ref.frq.count" "$out.frq.count"
}

# Full-sample tabix statistics select whole contigs in index order.
# Other selectors still require the generic implementation.
compare_stats() {
    local name=$1 total=$2 backend=$3
    shift 3
    local out="$work/$index-stats-$name" suffix
    local opts=(--gzvcf "$vcf" --counts --freq --site-depth --site-mean-depth --missing-site "$@")
    "$ng" "${opts[@]}" --threads 1 --input-backend stream --out "$out-ref"
    "$ng" "${opts[@]}" --threads 8 --out "$out"
    grep -Fxq "Selected backend: $backend" "$out.log"
    grep -Fxq "Total sites: $total" "$out.log"
    for suffix in frq.count frq ldepth ldepth.mean lmiss; do
        cmp "$out-ref.$suffix" "$out.$suffix"
    done
}

"$bcftools" view --no-version -Oz -o "$work/input.vcf.gz" "$work/input.vcf"
for index in tbi csi; do
    # Separate names ensure the other index cannot be used accidentally.
    vcf="$work/$index.vcf.gz"
    cp "$work/input.vcf.gz" "$vcf"
    "$bcftools" index "--$index" "$vcf"
    fused=fast-site-stats-indexed-bgzf
    compare_stats hotspot 20605 "$fused" --chr chr3
    compare_stats ordered 28804 "$fused" --chr chr3 --chr chr1 --chr chr3
    compare_stats end 2049 "$fused" --chr chr2
    compare_stats absent 0 "$fused" --chr absent
    compare_stats range 4 indexed-regions --chr chr1 --from-bp 65521 --to-bp 65553
    compare_stats keep 8199 indexed-regions --chr chr1 --keep "$work/keep"
    compare_stats positions 8199 indexed-regions --chr chr1 --positions "$work/positions"

    compare_region whole 30853 30853
    compare_region prefix 8199 8199 --chr chr1
    compare_region telomere 2049 2049 --chr chr2
    compare_region positions 30853 9 --positions "$work/positions"
    compare_region bounded 4 4 --chr chr1 --from-bp 65521 --to-bp 65553
    compare_region overlap 0 0 --chr chr1 --from-bp 65522 --to-bp 65536
    compare_region duplicate 3 2 --chr chr1 --from-bp 65537 --to-bp 65553 --positions "$work/positions"
    compare_region tail 1 1 --chr chr2 --from-bp 32769
    compare_region hotspot 20605 20605 --chr chr3
    compare_region edges 20605 10 --chr chr3 --positions "$work/edges"
    compare_region gap 0 0 --chr chr3 --from-bp 10000000 --to-bp 250000000
    compare_region crossing 2 2 --chr chr3 --from-bp 268238849 --to-bp 268238849

    # With fewer requested cuts, the long REF spanning two tiles still
    # leaves enough distinct index offsets for density-aware scheduling.
    # At a higher budget the same coarse bins can trigger the fallback.
    out="$work/$index-density"
    "$ng" --gzvcf "$vcf" --chr chr3 --keep "$work/keep" --threads 2 \
        --input-backend indexed --counts --recode-vcf --recode-INFO-all --out "$out"
    grep -Fxq 'Density-balanced contigs: 1' "$out.log"
    grep -Fxq 'Indexed sample empty shards: 0' "$out.log"
    awk '/^Planned input shards:/ {n=$NF} END {exit n<2}' "$out.log"
    cmp "$work/$index-hotspot-ref.recode.vcf" "$out.recode.vcf"
    cmp "$work/$index-hotspot-ref.frq.count" "$out.frq.count"

    # Full-sample fused counts must also preserve duplicate positions,
    # long overlapping records, and a terminal POS beyond the declared end.
    out="$work/$index-all"
    "$ng" --gzvcf "$vcf" --threads 1 --counts --out "$out-ref"
    "$ng" --gzvcf "$vcf" --threads 8 --counts --out "$out"
    grep -Fxq 'Selected backend: fast-counts-indexed-bgzf' "$out.log"
    grep -Eq '^Density-balanced contigs: [1-9]' "$out.log"
    cmp "$out-ref.frq.count" "$out.frq.count"

    # Require multiple windows and verify every chr3 record against the
    # original text, independently of both backends.
    awk '/^Planned input shards:/ {n=$NF} END {exit n<2 || n>8}' "$work/$index-prefix.log"
    awk '/^Planned input shards:/ {n=$NF} END {exit n<2}' "$work/$index-hotspot.log"
    awk '!/^#/ {print $3}' "$work/$index-hotspot.recode.vcf" |
        cmp - <(awk '$1=="chr3" {print $3}' "$work/input.vcf")
    awk '!/^#/ {print $3}' "$work/$index-edges.recode.vcf" |
        cmp - <(printf '%s\n' s0 left0 cross0 right0 h0_0 left19 cross19 right19 h19_0 telomere)
    awk '/^#CHROM/ {print $10,$11,NF} !/^#/ {print $3}' "$work/$index-positions.recode.vcf" |
        cmp - <(printf '%s\n' 'B H 11' a1 a16385 d16385 a65521 a65537 d65537 a131057 b1 b32769)
done

# A broken sidecar must not silently remove the --chr predicate, and
# must not be replaced even when the full scan falls back to streaming.
vcf="$work/protected.vcf.gz"
cp "$work/input.vcf.gz" "$vcf"
printf 'not a valid index\n' > "$vcf.tbi"
index=protected
compare_stats fallback 30853 stream --chr chr2
printf 'not a valid index\n' | cmp - "$vcf.tbi"
