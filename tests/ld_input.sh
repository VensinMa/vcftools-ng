#!/usr/bin/env bash
# Differential checks for plain VCF genotype LD input and generic fallbacks.
set -euo pipefail
ng=${1:?vcftools-ng executable required}
previous=${2:-}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-ld-input.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
export VCFTOOLS_NG_TEST_AVAILABLE_THREADS=8
unset VCFTOOLS_NG_TEST_LD_INPUT_GENERIC

# Two partial final windows and three 64-left-site blocks. Both contigs
# reuse coordinates, so crossing the contig boundary would add extra pairs.
make_input() {
    awk -v n="$1" -v mode="$2" 'BEGIN {
        OFS="\t"
        print "##fileformat=VCFv4.2"
        print "##contig=<ID=chr1,length=1000>"
        print "##contig=<ID=chr2,length=1000>"
        print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
        print "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">"
        printf "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
        for (i=1; i<=n; ++i) printf "\tS%d",i
        print ""
        split("0/0 1|0 1/1 0|0 0/1 1|1 ./1 1/. 0|. .|1 ./. .|. 0 1 .",gt," ")
        for (c=1; c<=2; ++c) {
            for (p=1; p<=(c==1 ? 71 : 65); ++p) {
                fmt = (mode=="gt" ? "GT" : (mode=="late" ? "DP:GT" : "GT:DP"))
                printf "chr%d\t%d\t.\tA\tC\t%d\tPASS\t.\t%s",c,p*3,(p%5 ? 40 : 10),fmt
                for (i=1; i<=n; ++i) {
                    call=gt[1+((p*i+int(i/3)+c)%(mode=="gt" ? 6 : 15))]
                    if (p<=3) call=gt[1+(i%3)]
                    if (mode!="gt" && p==3 && i==n) call="1|."
                    if (mode!="gt" && p==4) call="./."
                    if (mode!="gt" && p==5) call=(i%2 ? "1" : "0")
                    dp=(i+p)%17
                    if (fmt=="GT:DP") call=call ":" dp
                    if (fmt=="DP:GT") call=dp ":" call
                    printf "\t%s",call
                }
                print ""
            }
        }
    }'
}

# Assert the expected status as well as comparing against the old path.
# A shared rejection of a valid file must never count as a passing comparison.
check_case() {
    local name=$1 input=$2 expected=$3
    shift 3
    local ref="$work/$name-generic" out status run suffix
    local args=(--vcf "$input" --geno-r2 "$@")
    local suffixes=(geno.ld)
    if [[ $name == combined ]]; then suffixes+=(frq.count lmiss); fi
    local runs=(generic 1 5)
    if [[ -n $previous ]]; then runs+=(previous); fi
    for run in "${runs[@]}"; do
        out="$work/$name-$run"
        status=0
        case "$run" in
            generic)
                VCFTOOLS_NG_TEST_LD_INPUT_GENERIC=1 "$ng" "${args[@]}" \
                    --threads 1 --out "$out" 2>"$out.stderr" || status=$? ;;
            previous)
                "$previous" "${args[@]}" --threads 1 --out "$out" \
                    2>"$out.stderr" || status=$? ;;
            *)
                "$ng" "${args[@]}" --threads "$run" --out "$out" \
                    2>"$out.stderr" || status=$? ;;
        esac
        if ((status != expected)); then
            echo "$name/$run: expected exit $expected, got $status" >&2
            cat "$out.stderr" >&2
            exit 1
        fi
        for suffix in "${suffixes[@]}"; do
            if ((expected != 0)); then
                test ! -e "$out.$suffix"
            elif [[ $run == generic ]]; then
                test -s "$ref.$suffix"
            else
                cmp "$ref.$suffix" "$out.$suffix"
            fi
        done
    done
}

for n in 63 64 65; do
    make_input "$n" gt >"$work/gt.vcf"
    make_input "$n" mixed >"$work/mixed.vcf"
    check_case "gt-$n" "$work/gt.vcf" 0 --ld-window 9
    check_case "mixed-$n" "$work/mixed.vcf" 0 --ld-window 9
    # Independently check final-word masking, missing calls and window tails.
    awk -v n="$n" '
        NR==1 {next}
        $2==3 && $3==6 && $4==n && $5==1 {++same}
        $2==3 && $3==9 && $4==n-1 && $5==1 {++partial}
        $2==3 && $3==12 && $4==0 {++missing}
        $2==3 && $3==15 && $4==0 {++haploid}
        $1=="chr1" {++first}
        $1=="chr2" {++second}
        END {
            if (same!=2 || partial!=2 || missing!=2 || haploid!=2 ||
                first!=71*9-45 || second!=65*9-45) exit 1
        }' "$work/mixed-$n-generic.geno.ld"
done

# Keep the 65-sample fixture for dispatch, projection and failure cases.
input="$work/mixed.vcf"
check_case unbounded "$work/gt.vcf" 0
check_case windows "$input" 0 --ld-window 11 --ld-window-min 2 \
    --ld-window-bp 24 --ld-window-bp-min 9 --min-r2 0.25 --batch-size 17
make_input 65 late >"$work/late.vcf"
check_case late "$work/late.vcf" 0 --ld-window 7
printf 'S65\nS1\nS32\nS64\nS8\n' >"$work/keep"
check_case selection "$input" 0 --ld-window 7 --keep "$work/keep"
check_case region "$input" 0 --ld-window 7 --chr chr2 --from-bp 30 --to-bp 180
check_case filtered "$input" 0 --ld-window 7 --minQ 30 --minDP 5
check_case combined "$input" 0 --ld-window 7 --counts --missing-site

# Fail after the first contig. Partial LD outputs must never be published.
for defect in absent triploid unsorted; do
    awk -v defect="$defect" 'BEGIN { OFS="\t" }
        $1=="chr2" && $2==99 {
            if (defect=="absent") {
                $9="DP"
                for (i=10; i<=NF; ++i) $i=12
            } else if (defect=="triploid") {
                $NF="0/1/1:9"
            } else {
                $2=1
            }
        }
        {print}' "$input" >"$work/$defect.vcf"
    check_case "$defect" "$work/$defect.vcf" 1 --ld-window 7
done
test -z "$(find "$work" -name '*.vcftools-ng.tmp.*' -print -quit)"

# A fully declared, all-diploid line should take the projection path. Vary
# the fallback rows between eligible ones so partial buffer writes are tested.
awk 'BEGIN {OFS="\t"}
    /^#CHROM/ {
        print "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">"
        print "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">"
        print "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">"
        print "##FORMAT=<ID=RNC,Number=2,Type=Character,Description=\"No call reason\">"
    }
    !/^#/ {
        $9="GT:DP:AD:GQ:PL:RNC"
        for (i=10;i<=NF;++i) $i=$i ":12:4,8:27:27,0,44:.."
        if ($2==9) $NF="0/1:1234567890:1,2:.:.:.."
        if ($2==12) $NF="0:7:.,.:.:.:II"
        if ($2==15) $NF="0/1"
    }
    { print }
' "$work/gt.vcf" >"$work/numeric.vcf"
check_case numeric "$work/numeric.vcf" 0 --ld-window 9
for n in 1 5; do
    grep -Fxq 'LD GT-only projected records: 130' "$work/numeric-$n.log"
    grep -Fxq 'LD GT-only projected records: 0' "$work/late-$n.log"
    if grep -q '^LD GT-only projected records:' "$work/combined-$n.log" \
            "$work/filtered-$n.log"; then
        echo 'Projection used with other outputs or depth filtering' >&2
        exit 1
    fi
done

# Invalid unneeded fields must reach HTSlib even in an unselected sample.
printf 'S1\nS2\n' >"$work/two"
for defect in integer extra short; do
    awk -v defect="$defect" 'BEGIN {OFS="\t"}
        $1=="chr2" && $2==99 {
            if (defect=="short") NF--
            else if (defect=="integer") $NF="0/1:12x:4,8:27:27,0,44:.."
            else $NF=$NF ":0"
        }
        {print}
    ' "$work/numeric.vcf" >"$work/bad-$defect.vcf"
    check_case "bad-$defect" "$work/bad-$defect.vcf" 1 --keep "$work/two"
done
