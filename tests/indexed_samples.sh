#!/usr/bin/env bash
# Subsetting a small fraction of the columns must preserve HTSlib parsing,
# output order and the original sample indices used by genotype filters.
set -euo pipefail
ng=${1:?vcftools-ng executable required}
bcftools=${2:?bcftools executable required}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-indexed-samples.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
export VCFTOOLS_NG_TEST_AVAILABLE_THREADS=8

# Both contigs start with unusual FORMAT rows. The remaining rows are
# GT-only on chr1 and six fields on chr2, except for a mask case at 64.
awk 'BEGIN {
    print "##fileformat=VCFv4.2"
    print "##contig=<ID=chr1,length=128>"
    print "##contig=<ID=chr2,length=128>"
    print "##INFO=<ID=K,Number=1,Type=Integer,Description=\"Label\">"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    print "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">"
    print "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">"
    print "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">"
    print "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">"
    print "##FORMAT=<ID=RNC,Number=2,Type=Character,Description=\"No call reason\">"
    printf "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
    for (i=1; i<=20; ++i) printf "\tS%d",i
    print ""
    full="GT:DP:AD:GQ:PL:RNC"
    for (c=1; c<=2; ++c) for (p=1; p<=128; ++p) {
        fmt=(c==1 ? "GT" : full)
        if (p<=12 || p==64) fmt=full
        if (p==1 || p==7 || p==9 || p==11 || p==12) fmt="GT"
        if (p==5) fmt="DP:GT"
        if (p==6) fmt="DP"
        alt=(p==11 ? "C,G,T,AA,AC,AG,AT,CA,CC,CG" : "C")
        qual=(p<=12 ? 20 : fmt=="GT" ? 30 : 40)
        printf "chr%d\t%d\t.\tA\t%s\t%d\tPASS\tK=%d\t%s",c,p,alt,qual,p,fmt
        for (i=1; i<=20; ++i) {
            gt=(i==2 ? "0|1" : i==11 ? "0/0" : i==17 ? "1/1" : "1|0")
            if (p==3) gt=(i==2 ? "1" : i==11 ? "./1" : "0|.")
            if (p==7 && i==2) gt="0/1/1"
            if (p==9) gt=(i==2 ? "." : i==11 ? "./." : ".|.")
            if (p==11 && i==17) gt="10/1"
            if (p==12 && i==20) gt="0/1/1/0"
            value=gt
            if (fmt==full) {
                dp=(p==64 && i==2 ? 3 : 12)
                gq=(p==64 && i==11 ? 5 : 35)
                value=gt ":" dp ":4,8:" gq ":9,0,12:.."
                if (p==4) value=gt ":0012:04,008:035:09,0,012:II"
                if (p==8 && i==11) value=gt ":.:.,.:.:.:.."
                if (p==10 && i==2) value=gt
                if (p==10 && i==17) value=gt ":7:3,4"
            }
            if (p==5) value="08:" gt
            if (p==6) value=i
            printf "\t%s",value
        }
        print ""
    }
}' > "$work/input.vcf"

# Keep noncanonical numbers and omitted trailing FORMAT fields in the raw text.
bgzip=${BGZIP:-$(dirname "$bcftools")/bgzip}
if [[ ! -x $bgzip ]]; then bgzip=bgzip; fi
if command -v "$bgzip" >/dev/null; then
    "$bgzip" -c "$work/input.vcf" > "$work/input.vcf.gz"
else
    "$bcftools" view --no-version -Oz -o "$work/input.vcf.gz" "$work/input.vcf"
fi
"$bcftools" index --tbi "$work/input.vcf.gz"
"$bcftools" view --no-version -Ob -o "$work/input.bcf" "$work/input.vcf"
"$bcftools" index --csi "$work/input.bcf"

printf 'S17\nS2\nS11\n' > "$work/keep"
printf 'S17\nS11\nS5\n' > "$work/union"
printf 'S5\n' > "$work/remove"
printf 'chr2\t64\nchr1\t1\nchr1\t2\nchr1\t12\nchr1\t64\nchr1\t64\n' > "$work/positions"
printf 'chr2\t64\n' > "$work/exclude"

check_case() {
    local name=$1 kept=$2 names=$3
    shift 3
    local backend selected prefix suffix
    local suffixes=(recode.vcf)
    if [[ $name == stats ]]; then suffixes+=(frq frq.count lmiss ldepth ldepth.mean); fi
    for backend in stream indexed; do
        prefix="$work/$kind-$name-$backend"
        selected=stream
        if [[ $backend == indexed ]]; then selected=indexed-regions; fi
        "$ng" "${input[@]}" --threads 8 --input-backend "$backend" --batch-size 7 \
            --recode-vcf "$@" --out "$prefix"
        grep -Fxq "Selected backend: $selected" "$prefix.log"
        grep -Fxq 'Total sites: 256' "$prefix.log"
        grep -Fxq "Kept sites: $kept" "$prefix.log"
        awk -v names="$names" -v kept="$kept" '
            /^#CHROM/ {
                for (i=10; i<=NF; ++i) header=header (i==10 ? "" : " ") $i
                width=NF
            }
            !/^#/ {++rows; if (NF!=width) bad=1}
            END {exit bad || header!=names || rows!=kept}' "$prefix.recode.vcf"
    done
    for suffix in "${suffixes[@]}"; do
        cmp "$work/$kind-$name-stream.$suffix" "$work/$kind-$name-indexed.$suffix"
    done
}

for kind in tbi bcf; do
    input=(--gzvcf "$work/input.vcf.gz")
    if [[ $kind == bcf ]]; then input=(--bcf "$work/input.bcf"); fi
    check_case all 256 'S2 S11 S17' --keep "$work/keep" --recode-INFO-all
    check_case edges 256 'S1 S20' --indv S20 --indv S1
    check_case positions 4 'S2 S17' --keep "$work/keep" --remove-indv S11 \
        --positions "$work/positions" --exclude-positions "$work/exclude" --recode-INFO-all
    check_case mask 5 'S2 S11 S17' --keep "$work/keep" --positions "$work/positions" \
        --minGQ 20 --minDP 5 --maxDP 30 --recode-INFO-all
    check_case stats 115 'S2 S11 S17' --keep "$work/union" --indv S2 --indv S14 \
        --remove "$work/remove" --remove-indv S14 --min-alleles 2 --max-alleles 2 \
        --remove-indels --minQ 40 --minGQ 20 --minDP 5 --maxDP 30 --min-meanDP 10 \
        --max-missing 0.9 --maf 0.1 --freq --counts --missing-site --site-depth \
        --site-mean-depth --recode-INFO-all
done

# Check full and compact records in one query, both with and without recode.
grep -Fxq 'Indexed VCF sample-projected records: 240' "$work/tbi-all-indexed.log"
for backend in stream indexed; do
    "$ng" --gzvcf "$work/input.vcf.gz" --threads 8 --input-backend "$backend" \
        --keep "$work/keep" --minQ 40 --freq --missing-indv --depth \
        --out "$work/stats-$backend"
done
grep -Fxq 'Indexed VCF sample-projected records: 240' "$work/stats-indexed.log"
for suffix in frq imiss idepth; do
    cmp "$work/stats-stream.$suffix" "$work/stats-indexed.$suffix"
done

# Independent checks on the original sample numbers, normalization and masks.
awk '$1=="chr1" && ($2==1 || $2==4 || $2==5 || $2==6 || $2==7 || $2==11) {
        print $2,$10,$11,$12
     }' "$work/tbi-all-indexed.recode.vcf" | cmp - <(cat <<'ROWS'
1 0|1 0/0 1/1
4 0|1:12:4,8:35:9,0,12:II 0/0:12:4,8:35:9,0,12:II 1/1:12:4,8:35:9,0,12:II
5 8:0|1 8:0/0 8:1/1
6 2 11 17
7 0/1/1 0/0 1/1
11 0|1 0/0 10/1
ROWS
)
awk '$2==64 && $10=="./.:3:4,8:35:9,0,12:.." &&
               $11=="./.:12:4,8:5:9,0,12:.." && $12=="1/1:12:4,8:35:9,0,12:.." {++n}
     END {exit n!=2}' "$work/tbi-mask-indexed.recode.vcf"

check_error() {
    local name=$1 file=$2 message=$3
    shift 3
    local backend out status expected
    for backend in stream indexed; do
        out="$work/$name-$backend"
        status=0
        printf 'previous result\n' > "$out.recode.vcf"
        "$ng" --gzvcf "$file" --input-backend "$backend" --threads 8 \
            --keep "$work/keep" --recode-vcf --recode-INFO-all --out "$out" "$@" \
            2>"$out.stderr" || status=$?
        test "$status" -eq 1
        expected=stream
        if [[ $backend == indexed ]]; then expected=indexed-regions; fi
        grep -Fxq "Selected backend: $expected" "$out.log"
        if [[ $message == parse ]]; then
            if [[ $backend == indexed ]]; then
                grep -Fq 'Error: Could not parse indexed VCF record in shard' "$out.log"
            else
                grep -Fq 'Error: HTSlib reported a truncated, malformed, or unreadable' "$out.log"
            fi
        else
            grep -Fq "Error: $message" "$out.log"
        fi
        printf 'previous result\n' | cmp - "$out.recode.vcf"
        test -z "$(find "$work" -name '*.vcftools-ng.tmp.*' -print -quit)"
    done
}

# A pure recode preserves the GT-less and triploid records above. A filter
# requiring GT must still reject each one at the selected coordinate.
printf 'chr1\t6\n' > "$work/no-gt"
printf 'chr1\t7\n' > "$work/triploid"
check_error missing "$work/input.vcf.gz" 'GT field required at chr1:6' \
    --positions "$work/no-gt" --minDP 5
check_error ploidy "$work/input.vcf.gz" 'Polyploid genotype is not supported' \
    --positions "$work/triploid" --minDP 5

# Damage S20 (after the last selected column) or S8 (between selected
# columns). Tabix can index these lines without parsing the genotypes.
if ! command -v "$bgzip" >/dev/null; then
    echo 'Skipping malformed TBI cases: bgzip unavailable' >&2
    exit 0
fi
for defect in gt full-gt depth omitted; do
    file="$work/$defect.vcf.gz"
    awk -v defect="$defect" 'BEGIN {FS=OFS="\t"}
        $1==(defect=="gt" ? "chr1" : "chr2") && $2==120 {
            if (defect=="gt") $NF="0/x"
            if (defect=="full-gt") $NF="0/x:12:4,8:35:9,0,12:.."
            if (defect=="depth") $17="1|0:12x:4,8:35:9,0,12:.."
            if (defect=="omitted") NF=NF-1
            ++changed
        }
        {print}
        END {if (changed!=1) exit 1}' "$work/input.vcf" | "$bgzip" -c > "$file"
    "$bcftools" index --tbi "$file"
    check_error "$defect" "$file" parse
done

# HTSlib can recover contig names from a TBI without ##contig lines.
# Auto creates the selectors before reader startup. A partial startup
# failure must leave the original column map intact for stream fallback.
sed '/^##contig=/d' "$work/input.vcf" | "$bgzip" -c > "$work/no-contigs.vcf.gz"
"$bcftools" index --tbi "$work/no-contigs.vcf.gz"
for mode in stream auto fallback; do
    backend=$mode
    inject=
    if [[ $mode == fallback ]]; then
        if grep -Fxq 'Input threads: 1' "$work/auto.log"; then continue; fi
        backend=auto
        inject=range
    fi
    VCFTOOLS_NG_TEST_FAIL_THREAD_START="$inject" "$ng" --gzvcf "$work/no-contigs.vcf.gz" \
        --keep "$work/keep" --positions "$work/positions" --threads 8 \
        --input-backend "$backend" --recode-vcf --recode-INFO-all --out "$work/$mode"
    grep -Fxq 'Kept sites: 5' "$work/$mode.log"
    grep -Fxq 'Total sites: 256' "$work/$mode.log"
    if [[ $mode != stream ]]; then cmp "$work/stream.recode.vcf" "$work/$mode.recode.vcf"; fi
    if [[ $mode == fallback ]]; then
        grep -Fq 'Injected thread startup failure in range' "$work/$mode.log"
        grep -Fxq 'Selected backend: stream' "$work/$mode.log"
    fi
done
