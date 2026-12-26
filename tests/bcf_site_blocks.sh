#!/usr/bin/env bash
# Exercise the same ordered BCF block scan with short and long data,
# stateful fallbacks and early cancellation.
set -euo pipefail
ng=${1:?vcftools-ng binary required}
bcftools=${2:?bcftools required}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-blocks.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export VCFTOOLS_NG_TEST_AVAILABLE_THREADS=8
awk 'BEGIN {
    OFS="\t"
    print "##fileformat=VCFv4.2"
    print "##contig=<ID=chr1,length=100000000>"
    print "##contig=<ID=chr2,length=100000000>"
    print "##contig=<ID=empty,length=100>"
    print "##FILTER=<ID=q10,Description=\"Low\">"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    print "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">"
    print "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">"
    print "##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Filter\">"
    print "#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT","A","B","C","D","E"
    for (c=1;c<=2;++c) {
        for (i=1;i<=15121;++i) {
            chrom="chr" c
            p=(i<=5000 ? i*13 : 65000000+i*21)
            # The extra row at the same POS deliberately crosses tile boundaries.
            if (i==512) {
                ref=sprintf("%050001d",0)
                gsub(/0/,"A",ref)
                print chrom,p,"long",ref,"A",60,"PASS",".","GT:DP","0/1:0","0/1:1","1/1:2","0/1:3","0|.:4"
            }
            filter=(i%19?"PASS":"q10")
            pre=chrom OFS p OFS "." OFS "A"
            if (i%211==0)
                print pre,"C,G",60,filter,".","GT:DP","0/2:50","1/1:1","2|2:3","0/1:4","0|.:2"
            else if (i%149==0)
                print pre,"T",60,filter,".","GT","1","0|1",".","0/0","1/1"
            else if (i%37==0)
                print pre,"G",60,filter,".","GT:DP","./.:.",".|.:.",".|.:.","./.:.",".|.:."
            else if (i%23==0)
                print pre,"G",60,filter,".","GT:DP","0|.:65536","1/1:70000","0/1:255","0/0:4","0|1:5"
            else if (i%17==0)
                print pre,"G",60,filter,".","GT:DP","1/1:.",".|0:8","0/1:.","0/0:.","0|1:."
            else if (i%13==0)
                print pre,"G",60,filter,".","GT:DP:GQ:FT","0|.:.:20:PASS","1/1:2:10:q10","0/1:8:40:PASS","0/0:3:4:PASS","0|1:0:45:PASS"
            else
                print pre,"G",60,filter,".","GT:DP","0|.:5","1/1:1","0/1:10","0/0:7","0|1:."
        }
        print chrom,100000001,"telomere","A","G",60,"PASS",".","GT:DP","1|.:.","0/1:1","0|0:0","1/1:0","1|0:2"
    }
}' > "$work/base.vcf"
printf 'E\nB\n' > "$work/keep"
printf 'chr1 13\nchr1 6656\nchr2 100000001\n' > "$work/positions"

encode() {
    "$bcftools" view --no-version -Ob -o "$work/$1.bcf" "$work/$1.vcf"
    "$bcftools" index --csi "$work/$1.bcf"
}
encode base

stats=(--counts --freq --site-depth --site-mean-depth --missing-site)
check() {
    local name=$1 want=$2
    shift 2
    local ref="$work/$name-ref" result="$work/$name-test" n file suffix
    "$ng" --bcf "$work/base.bcf" --threads 1 --input-backend stream "$@" --out "$ref" 2>"$ref.stderr"
    for n in 4 8; do
        timeout 30s "$ng" --bcf "$work/base.bcf" --threads "$n" --input-backend indexed "$@" --out "$result" 2>"$result.stderr"
        grep -Fxq 'Selected backend: indexed-regions' "$result.log"
        if [[ $want == blocks ]]; then
            grep -Fq 'Scheduler: indexed BCF statistics blocks' "$result.log"
        else
            grep -Fq 'Scheduler: bounded ordered pipeline' "$result.log"
        fi
        for file in "$ref".*; do
            suffix=${file#"$ref".}
            if [[ $suffix != log && $suffix != stderr ]]; then
                test -s "$file"
                cmp "$file" "$result.$suffix"
            fi
        done
        cmp <(grep -E '^(Selected samples|Kept sites):' "$ref.log") \
            <(grep -E '^(Selected samples|Kept sites):' "$result.log")
        # Stream reads both complete contigs. Indexed total is the
        # number of starts encountered inside the requested interval.
        if [[ $name == regional ]]; then
            grep -Fxq 'Total sites: 238' "$result.log"
            grep -Fxq 'Total sites: 30246' "$ref.log"
        else
            cmp <(grep '^Total sites:' "$ref.log") <(grep '^Total sites:' "$result.log")
        fi
    done
}
check all blocks "${stats[@]}"
test "$(wc -l < "$work/all-test.frq.count")" = 30247
check corrected blocks "${stats[@]}" --corrected-depth-arithmetic
check freq2 blocks --freq2 --counts
check depth blocks --site-depth --site-mean-depth
check subset blocks "${stats[@]}" --keep "$work/keep"
check remove blocks "${stats[@]}" --remove "$work/keep"
check pos blocks "${stats[@]}" --positions "$work/positions"
check filters blocks "${stats[@]}" --minDP 2 --minGQ 15 --remove-filtered-geno-all --max-missing 0.4 --maf 0.01
check regional blocks "${stats[@]}" --chr chr1 --from-bp 65090 --to-bp 65110000
check narrow blocks --counts --batch-size 1 --remove-filtered-all
check thin fallback --counts --thin 50
check mixed fallback --counts --site-pi --missing-indv
check masked fallback --counts --recode-vcf --minDP 2

# A worker error must stop the producers, preserve the previous file,
# and roll back every new artifact, including when a block was already written.
awk 'BEGIN{FS=OFS="\t"} !/^#/ && $3=="telomere" && $1=="chr2" {$NF="1/0/1:1"} {print}' \
    "$work/base.vcf" > "$work/bad.vcf"
encode bad
for mode in bad range output; do
    file=base
    envargs=()
    case $mode in
        bad) file=bad; message='Polyploid genotype' ;;
        range) envargs+=(VCFTOOLS_NG_TEST_FAIL_THREAD_START=range); message='Injected thread startup failure in range' ;;
        output) envargs+=(VCFTOOLS_NG_TEST_FAIL_OUTPUT_COMMIT_AFTER=1); message='Injected' ;;
    esac
    prefix="$work/failed-$mode"
    printf 'prior\n' > "$prefix.frq.count"
    rc=0
    env "${envargs[@]}" timeout 20s "$ng" --threads 8 --bcf "$work/$file.bcf" --input-backend indexed \
        "${stats[@]}" --out "$prefix" 2>"$prefix.stderr" || rc=$?
    test "$rc" -eq 1
    grep -Fq "$message" "$prefix.stderr"
    printf 'prior\n' | cmp - "$prefix.frq.count"
    test ! -e "$prefix.ldepth"
    test ! -e "$prefix.frq"
done
test -z "$(find "$work" -name '*.vcftools-ng.tmp.*' -print -quit)"
