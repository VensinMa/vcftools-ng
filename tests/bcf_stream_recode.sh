#!/usr/bin/env bash
# Check the real planner dispatch, including mixed and projected outputs.
set -euo pipefail
ng=${1:?vcftools-ng executable required}
bcftools=${2:?bcftools executable required}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-stream-recode.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
export VCFTOOLS_NG_TEST_AVAILABLE_THREADS=32
awk 'BEGIN {
    OFS="\t"
    print "##fileformat=VCFv4.2"
    print "##contig=<ID=chr1,length=1200>"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    print "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">"
    print "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">"
    print "#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT","A","B","C"
    for (i=1; i<=1200; ++i)
        print "chr1",i,".","A","C",40,"PASS",".","GT:GQ:DP","0/1:20:9",
              (i%3 ? "0/0:15:8" : "0/0:5:7"), (i%7 ? "1/1:18:6" : "./.:.:.")
}' > "$work/source.vcf"
"$bcftools" view --no-version -Ob -o "$work/source.bcf" "$work/source.vcf"
"$bcftools" index --csi "$work/source.bcf"

for mode in filtered unfiltered combined; do
    args=(--bcf "$work/source.bcf" --recode-vcf --recode-INFO-all --batch-size 96)
    if [[ $mode != unfiltered ]]; then args+=(--minGQ 10); fi
    if [[ $mode == combined ]]; then
        args+=(--depth --missing-indv --het)
    fi
    for n in 1 32; do
        out="$work/$mode-$n"
        "$ng" "${args[@]}" --threads "$n" --out "$out" 2>"$out.stderr"
        grep -Fxq 'Selected backend: stream' "$out.log"
        grep -Fxq "Effective threads: $n" "$out.log"
        grep -Fxq 'Kept sites: 1200' "$out.log"
    done
    cmp "$work/$mode-1.recode.vcf" "$work/$mode-32.recode.vcf"
    if [[ $mode == filtered ]]; then
        grep -Fxq 'HTSlib I/O threads: 4' "$out.log"
        grep -Fxq 'Compute threads: 9' "$out.log"
    else
        grep -Fxq 'HTSlib I/O threads: 8' "$out.log"
        grep -Fxq 'Compute threads: 21' "$out.log"
    fi
done
cmp "$work/filtered-32.recode.vcf" "$work/combined-32.recode.vcf"
for suffix in idepth imiss het; do
    cmp "$work/combined-1.$suffix" "$work/combined-32.$suffix"
    test "$(wc -l < "$work/combined-32.$suffix")" -eq 4
done

# Each individual reducer uses one of two optional payloads. Check both
# separately against the combined run so that a missing row cannot skip work.
for option in depth missing-indv; do
    suffix=idepth
    if [[ $option == missing-indv ]]; then suffix=imiss; fi
    "$ng" --bcf "$work/source.bcf" --minGQ 10 --threads 8 --batch-size 96 \
        --recode-vcf --recode-INFO-all "--$option" --out "$work/$option" \
        2>"$work/$option.stderr"
    cmp "$work/combined-1.$suffix" "$work/$option.$suffix"
    cmp "$work/combined-1.recode.vcf" "$work/$option.recode.vcf"
done

# Reuse BCF storage across changing field lengths and absent FORMAT/INFO.
# The seven-row pattern rotates between batches. 2,304 records fill 18
# batches of 128 exactly, or 18 batches of 127 plus an 18-record tail.
awk 'BEGIN {
    OFS="\t"
    print "##fileformat=VCFv4.2"
    print "##contig=<ID=chr1,length=1200>"
    print "##contig=<ID=chr2,length=1200>"
    print "##INFO=<ID=TXT,Number=1,Type=String,Description=\"Variable text\">"
    print "##INFO=<ID=V,Number=.,Type=Integer,Description=\"Variable array\">"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    print "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">"
    print "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">"
    print "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">"
    print "#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT","A","B","C","D"
    for (i=1; i<=2304; ++i) {
        chr=i<=1152 ? "chr1" : "chr2"
        pos=(i-1)%1152+1
        k=i%7
        printf "%s\t%d\tid%d\tA\t%s\t40\tPASS\t",chr,pos,i,(k==1 ? "C,G" : "C")
        if (k==1)
            print "TXT=" sprintf("%0320d",i) ";V=1,.,65536,2","GT:AD:DP:GQ",
                  "0/2:7,0,6:13:22","./.:.:.:.","1|2:0,4,8:12:9","0/.:3,.,.:3:."
        else if (k==2)
            print ".","GT","./1","0|1","1/.","./."
        else if (k==3)
            print "V=4","GT:GQ","0/1:18","1/1:.","0/0:7","0|.:20"
        else if (k==4)
            print "TXT=short","GT:DP","0/0:300","0/1:.","./.:.","1/1:2"
        else if (k==5)
            print "V=.,7,70000","GT:GQ:DP:AD","0/1:8:16:10,6","./.:.:.:.",
                  "1/1:40:9:0,9","0/0:15:8:8,0"
        else if (k==6)
            print ".","GT:DP:GQ","0/1:.:.","0/0:2:3","1/1:5:90","./1:3:9"
        else
            print "TXT=x;V=.","GT","1/1","./.","0/0","0/1"
    }
}' >"$work/varied.vcf"
"$bcftools" view --no-version -Ob -o "$work/varied.bcf" "$work/varied.vcf"
printf 'D\nA\n' >"$work/keep"
awk '!/^#/ {print $1,$2,$3}' "$work/varied.vcf" >"$work/order"

for mode in all selected; do
    args=(--bcf "$work/varied.bcf" --input-backend stream --recode-vcf --minGQ 10 --minDP 4)
    if [[ $mode == selected ]]; then
        args+=(--keep "$work/keep")
    else
        args+=(--recode-INFO-all)
    fi

    # A combined individual statistic always uses fresh records.
    ref="$work/$mode-reference"
    "$ng" "${args[@]}" --depth --batch-size 128 --threads 1 --out "$ref" 2>"$ref.stderr"
    awk '!/^#/ {print $1,$2,$3}' "$ref.recode.vcf" >"$ref.order"
    cmp "$work/order" "$ref.order"
    for batch in 128 127; do
        for n in 1 8 32; do
            out="$work/$mode-b$batch-t$n"
            "$ng" "${args[@]}" --batch-size "$batch" --threads "$n" --out "$out" 2>"$out.stderr"
            grep -Fxq 'Kept sites: 2304' "$out.log"
            if [[ $mode == selected ]]; then
                grep -Fxq 'Selected samples: 2' "$out.log"
            fi
            cmp "$ref.recode.vcf" "$out.recode.vcf"
        done
    done
done
